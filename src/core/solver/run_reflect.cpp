#include "internal.hpp"
#include "logging.hpp"
#include "run.hpp"
#include "solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pwe {
namespace detail {
namespace {

// Разложение точечного значения активной (уточнённой) сетки на базовую
// сетку — то же консервативное усреднение, что и downsampleSourceConservative,
// но без обхода всей сетки: ненулевых точек в слое источника обычно сотни,
// а не ny·nz.
void addSparseDownsample(size_t fineIdx, int sNy, int sNz, int dNy, int dNz, const Complex& value,
                         std::unordered_map<size_t, Complex>& acc)
{
    if (sNy == dNy && sNz == dNz) {
        acc[fineIdx] += value;
        return;
    }
    if (dNy <= 0 || dNz <= 0 || sNy % dNy != 0 || sNz % dNz != 0)
        return;
    const int fy = sNy / dNy;
    const int fz = sNz / dNz;
    const int jf = static_cast<int>(fineIdx / static_cast<size_t>(sNz));
    const int mf = static_cast<int>(fineIdx % static_cast<size_t>(sNz));
    const bool evenY = (fy % 2 == 0);
    const bool evenZ = (fz % 2 == 0);
    const int halfY = fy / 2;
    const int halfZ = fz / 2;
    const double invNorm = 1.0 / (static_cast<double>(fy) * static_cast<double>(fz));

    auto floorDiv = [](int a, int b) {
        int q = a / b;
        if ((a % b != 0) && ((a < 0) != (b < 0)))
            --q;
        return q;
    };
    const int jStart = std::max(0, floorDiv(jf - halfY, fy));
    const int jEnd = std::min(dNy - 1, floorDiv(jf + halfY, fy));
    const int mStart = std::max(0, floorDiv(mf - halfZ, fz));
    const int mEnd = std::min(dNz - 1, floorDiv(mf + halfZ, fz));
    for (int j = jStart; j <= jEnd; ++j) {
        const int a = jf - j * fy;
        if (std::abs(a) > halfY)
            continue;
        const double wy = (evenY && (a == -halfY || a == halfY)) ? 0.5 : 1.0;
        for (int m = mStart; m <= mEnd; ++m) {
            const int b = mf - m * fz;
            if (std::abs(b) > halfZ)
                continue;
            const double wz = (evenZ && (b == -halfZ || b == halfZ)) ? 0.5 : 1.0;
            acc[static_cast<size_t>(j) * static_cast<size_t>(dNz) + static_cast<size_t>(m)] +=
                value * (wy * wz * invNorm);
        }
    }
}

} // namespace

bool SolverRun::reflectionEventCacheUsable() const
{
    // На плоском рельефе физическая высота узлов z = h + m·dz = m·dz не
    // зависит от x, поэтому пересечения луча с объектом и нормали к его
    // поверхности можно посчитать один раз на проход. С фундаментом по
    // рельефу или неровной землёй геометрия зависит от x — идём прежним
    // путём.
    if (cfg.terrain.kind != TerrainKind::Flat)
        return false;
    for (const ObjectGeometry& o : objects) {
        if (o.terrainFoundation)
            return false;
    }
    return true;
}

void SolverRun::ensureReflectionEvents(bool internal, GridBlock& blk)
{
    ReflectionEventCache& cache = internal ? reflectInternalCache : reflectExternalCache;
    if (cache.valid && cache.internal == internal && cache.passIndex == passIndex &&
        cache.backward == passBackward && cache.ny == blk.ny && cache.nz == blk.nz &&
        cache.dy == blk.dy && cache.dz == blk.dz)
        return;

    cache.valid = false;
    cache.internal = internal;
    cache.passIndex = passIndex;
    cache.backward = passBackward;
    cache.ny = blk.ny;
    cache.nz = blk.nz;
    cache.dy = blk.dy;
    cache.dz = blk.dz;
    cache.events.clear();

    const int ny = blk.ny;
    const int nz = blk.nz;
    const double dy = blk.dy;
    const double dz = blk.dz;
    const double oy = 0.25 * dy;
    const double oz = 0.25 * dz;
    const Vec3 incidentDir = passBackward ? Vec3{-1.0, 0.0, 0.0} : Vec3{1.0, 0.0, 0.0};
    const double centerJ = static_cast<double>(ny / 2);
    const int workers = std::max(1, liveWorkerCount(cfg, ny, nz));

    for (const ObjectGeometry& obj : objects) {
        if (internal) {
            if (!obj.enabled || obj.opaque || std::norm(obj.n2minus1) == 0.0)
                continue;
        }
        if (!objectNeedsPass(obj, passIndex))
            continue;
        const int jMin = std::max(1, static_cast<int>(std::ceil(centerJ + (obj.minY - oy) / dy)));
        const int jMax =
            std::min(ny - 2, static_cast<int>(std::floor(centerJ + (obj.maxY + oy) / dy)));
        if (jMin > jMax)
            continue;
        const int mMin = std::max(0, static_cast<int>(std::ceil((obj.minZ - oz) / dz)));
        const int mMax = std::min(nz - 2, static_cast<int>(std::floor((obj.maxZ + oz) / dz)));
        if (mMin > mMax)
            continue;

        std::vector<std::vector<ReflectionEvent>> locals(static_cast<size_t>(workers));
#pragma omp parallel num_threads(workers) if (workers > 1)
        {
            const int tid = (workers == 1) ? 0 : workerIndex();
            std::vector<ReflectionEvent>& out = locals[static_cast<size_t>(tid)];
#pragma omp for schedule(static)
            for (int j = jMin; j <= jMax; ++j) {
                const double y = (j - ny / 2) * dy;
                const double ysSub[2] = {y - oy, y + oy};
                const size_t row = static_cast<size_t>(j) * static_cast<size_t>(nz);
                for (int m = mMin; m <= mMax; ++m) {
                    const double z = m * dz;
                    for (int iy = 0; iy < 2; ++iy) {
                        const double ys = ysSub[iy];
                        for (int iz = 0; iz < 2; ++iz) {
                            const double zs = z + (iz == 0 ? -oz : oz);
                            const ObjectXIntervals intervals = objectXIntervals(obj, ys, zs, 0.0);
                            for (int ii = 0; ii < intervals.count; ++ii) {
                                const ObjectXInterval& iv = intervals.items[ii];
                                if (obj.shape == ObjectShape::Tower) {
                                    if (internal) {
                                        if (!passBackward && ii != intervals.count - 1)
                                            continue;
                                        if (passBackward && ii != 0)
                                            continue;
                                    } else {
                                        if (!passBackward && ii != 0)
                                            continue;
                                        if (passBackward && ii != intervals.count - 1)
                                            continue;
                                    }
                                }
                                double xHit = 0.0;
                                if (internal)
                                    xHit = passBackward ? iv.x0 : iv.x1;
                                else
                                    xHit = passBackward ? iv.x1 : iv.x0;
                                const Vec3 nrm = objectNormal(obj, xHit, ys, zs, 0.0);
                                const Complex refl =
                                    internal
                                        ? objectInternalReflectionCoeffAt(
                                              obj, xHit, ys, zs, 0.0, cfg.polarization, nrm,
                                              incidentDir)
                                        : objectReflectionCoeffAt(obj, xHit, ys, zs, 0.0,
                                                                  cfg.polarization, nrm, incidentDir);
                                if (std::norm(refl) == 0.0)
                                    continue;
                                const Complex phaseFactor =
                                    !passBackward
                                        ? reflectionPhaseForwardToBackward(k0, cfg.xMax, xHit)
                                        : reflectionPhaseBackwardToForward(k0, cfg.xMax, xHit);
                                const Complex coef = 0.25 * refl * phaseFactor;
                                if (std::norm(coef) == 0.0)
                                    continue;
                                out.push_back(ReflectionEvent{xHit, row + static_cast<size_t>(m),
                                                              coef});
                            }
                        }
                    }
                }
            }
        }
        size_t extra = 0;
        for (const auto& v : locals)
            extra += v.size();
        if (extra > 0) {
            cache.events.reserve(cache.events.size() + extra);
            for (auto& v : locals)
                cache.events.insert(cache.events.end(), v.begin(), v.end());
        }
    }
    std::sort(cache.events.begin(), cache.events.end(),
              [](const ReflectionEvent& a, const ReflectionEvent& b) { return a.x < b.x; });
    cache.valid = true;
}

void SolverRun::processCachedReflectionEvents(bool internal, GridBlock& blk, double xStart,
                                              double step, bool stepOnFine)
{
    ensureReflectionEvents(internal, blk);
    const ReflectionEventCache& cache = internal ? reflectInternalCache : reflectExternalCache;
    if (!passNextSources)
        return;

    const double xStartPhys = passPhysX(x);
    const double xEndPhys = passPhysX(x + step);
    const double stepLo = std::min(xStartPhys, xEndPhys);
    const double stepHi = std::max(xStartPhys, xEndPhys);
    const double stepWidth = std::max(stepHi - stepLo, 1.0e-12);
    const int subCount =
        std::clamp(static_cast<int>(std::ceil(stepWidth / (res.wavelength / 24.0))), 1, 8);

    std::vector<std::unordered_map<size_t, Complex>> perBin(static_cast<size_t>(subCount));
    std::vector<double> binWeight(static_cast<size_t>(subCount), 0.0);
    std::vector<double> binXWeight(static_cast<size_t>(subCount), 0.0);
    std::vector<char> binUsed(static_cast<size_t>(subCount), 0);

    const std::vector<Complex>& field = internal ? un : u;
    const double rangeLo = stepLo - 2.0 * epsX;
    const double rangeHi = stepHi + 2.0 * epsX;
    auto it = std::lower_bound(
        cache.events.begin(), cache.events.end(), rangeLo,
        [](const ReflectionEvent& e, double v) { return e.x < v; });
    const auto itEnd = std::upper_bound(
        it, cache.events.end(), rangeHi,
        [](double v, const ReflectionEvent& e) { return v < e.x; });
    for (; it != itEnd; ++it) {
        const double bound = it->x;
        bool include = false;
        if (internal) {
            if (!passBackward)
                include = (bound > stepLo + epsX && bound <= stepHi + epsX);
            else
                include = (bound >= stepLo - epsX && bound < stepHi - epsX);
        } else {
            if (!passBackward)
                include = (bound >= stepLo - epsX && bound < stepHi - epsX);
            else
                include = (bound > stepLo + epsX && bound <= stepHi + epsX);
        }
        if (!include)
            continue;
        const double xHit = std::clamp(bound, stepLo, stepHi);
        const Complex val = it->coef * field[it->idx];
        if (std::norm(val) == 0.0)
            continue;
        const int b =
            std::clamp(static_cast<int>((xHit - stepLo) / stepWidth * subCount), 0, subCount - 1);
        const size_t ub = static_cast<size_t>(b);
        const Complex stored = wideReflectCorr ? it->coef : val;
        perBin[ub][it->idx] += stored;
        binUsed[ub] = 1;
        const double w = std::abs(val);
        binWeight[ub] += w;
        binXWeight[ub] += w * xHit;
    }

    const int workers = std::max(1, liveWorkerCount(cfg, blk.ny, blk.nz));
    std::vector<Complex> shiftedShared;
    const std::vector<Complex>* sharedInc = &field;
    if (internal && wideReflectCorr && wideAccum + step > 0.0) {
        shiftedShared = field;
        blk.applyWideAngleSourceShift(shiftedShared, wideAccum + step, workers);
        sharedInc = &shiftedShared;
    }

    for (int b = 0; b < subCount; ++b) {
        const size_t ub = static_cast<size_t>(b);
        if (!binUsed[ub] || perBin[ub].empty())
            continue;
        const double middle = stepLo + (b + 0.5) * stepWidth / subCount;
        const double xLayerPhys = binWeight[ub] > 0.0 ? binXWeight[ub] / binWeight[ub] : middle;
        std::unordered_map<size_t, Complex> baseAcc;
        if (wideReflectCorr) {
            const std::vector<Complex>* inc = sharedInc;
            std::vector<Complex> shifted;
            if (!internal) {
                const double sNode = xStart;
                const double sLayer = passBackward ? (cfg.xMax - xLayerPhys) : xLayerPhys;
                const double dist = sLayer - sNode;
                const double shiftDist = dist + wideAccum;
                if (shiftDist > 0.0) {
                    shifted = field;
                    blk.applyWideAngleSourceShift(shifted, shiftDist, workers);
                    inc = &shifted;
                } else {
                    inc = &field;
                }
            }
            for (const auto& kv : perBin[ub]) {
                const Complex v = (*inc)[kv.first] * kv.second;
                if (std::norm(v) == 0.0)
                    continue;
                if (stepOnFine)
                    addSparseDownsample(kv.first, fineBlock.ny, fineBlock.nz, baseBlock.ny,
                                        baseBlock.nz, v, baseAcc);
                else
                    baseAcc[kv.first] += v;
            }
        } else {
            for (const auto& kv : perBin[ub]) {
                if (std::norm(kv.second) == 0.0)
                    continue;
                if (stepOnFine)
                    addSparseDownsample(kv.first, fineBlock.ny, fineBlock.nz, baseBlock.ny,
                                        baseBlock.nz, kv.second, baseAcc);
                else
                    baseAcc[kv.first] += kv.second;
            }
        }
        SourceLayer layer;
        layer.injectS = passBackward ? xLayerPhys : (cfg.xMax - xLayerPhys);
        layer.entries.reserve(baseAcc.size());
        for (const auto& kv : baseAcc) {
            if (std::norm(kv.second) > 0.0)
                layer.entries.emplace_back(kv.first, kv.second);
        }
        if (!layer.entries.empty()) {
            std::sort(layer.entries.begin(), layer.entries.end(),
                      [](const auto& a, const auto& b) { return a.first < b.first; });
            passNextSources->push_back(std::move(layer));
        }
    }
}

void SolverRun::collectReflectionSources(GridBlock& blk, double xMidPhys, double xStart,
                                         double step, bool stepOnFine)
{
    if (reflectionEventCacheUsable() &&
        (!stepOnFine ||
         (baseBlock.ny > 0 && baseBlock.nz > 0 && fineBlock.ny % baseBlock.ny == 0 &&
          fineBlock.nz % baseBlock.nz == 0))) {
        processCachedReflectionEvents(false, blk, xStart, step, stepOnFine);
        return;
    }
    const int bNy = blk.ny;
    const int bNz = blk.nz;
    const double dy = blk.dy;
    const double dz = blk.dz;
    const size_t cells = static_cast<size_t>(bNy) * static_cast<size_t>(bNz);
    const double xStartPhys = passPhysX(x);
    const double xEndPhys = passPhysX(x + step);
    const double stepLo = std::min(xStartPhys, xEndPhys);
    const double stepHi = std::max(xStartPhys, xEndPhys);
    const double stepWidth = std::max(stepHi - stepLo, 1.0e-12);
    // Внутри одного шага поля источник может лежать в разных
    // точках X. Раскладываем его по подслоям с шагом не крупнее
    // λ/24, чтобы и фаза, и координата впрыска в обратном
    // проходе соответствовали реальной границе.
    const int subCount =
        std::clamp(static_cast<int>(std::ceil(stepWidth / (res.wavelength / 24.0))), 1, 8);
    std::vector<std::vector<Complex>> srcSub(static_cast<size_t>(subCount));
    std::vector<double> binWeight(static_cast<size_t>(subCount), 0.0);
    std::vector<double> binXWeight(static_cast<size_t>(subCount), 0.0);
    std::vector<bool> binUsed(static_cast<size_t>(subCount), false);
    const double oy = 0.25 * dy;
    const double oz = 0.25 * dz;
    const Vec3 incidentDir = passBackward ? Vec3{-1.0, 0.0, 0.0} : Vec3{1.0, 0.0, 0.0};
    const double centerJ = static_cast<double>(bNy / 2);
    for (const ObjectGeometry& obj : objects) {
        if (!objectNeedsPass(obj, passIndex))
            continue;
        if (stepHi < obj.minX - epsX || stepLo > obj.maxX + epsX)
            continue;
        const int jMin = std::max(1, static_cast<int>(std::ceil(centerJ + (obj.minY - oy) / dy)));
        const int jMax =
            std::min(bNy - 2, static_cast<int>(std::floor(centerJ + (obj.maxY + oy) / dy)));
        if (jMin > jMax)
            continue;
        for (int j = jMin; j <= jMax; ++j) {
            const double y = (j - bNy / 2) * dy;
            const double h = blk.hNode[static_cast<size_t>(j)];
            const double ysSub[2] = {y - oy, y + oy};
            // Для фундамента по рельефу высота земли в
            // подвыборке (xMid, ys) может отличаться от
            // h в центре ячейки по Y; берём локальную.
            double hGeomSub[2] = {h, h};
            if (obj.terrainFoundation) {
                for (int iy = 0; iy < 2; ++iy)
                    hGeomSub[iy] = sampleTerrain(cfg.terrain, xMidPhys, ysSub[iy]).h;
            }
            const double zBottom = obj.terrainFoundation ? (h + obj.terrainGapM) : obj.minZ;
            const double zTop = obj.terrainFoundation ? obj.zTop : obj.maxZ;
            const int mMin = std::max(0, static_cast<int>(std::ceil((zBottom - h - oz) / dz)));
            const int mMax = std::min(bNz - 2, static_cast<int>(std::floor((zTop - h + oz) / dz)));
            if (mMin > mMax)
                continue;
            const size_t row = static_cast<size_t>(j) * static_cast<size_t>(bNz);
            for (int m = mMin; m <= mMax; ++m) {
                const size_t idx = row + static_cast<size_t>(m);
                // До прихода волны (нулевое поле) источник не
                // создаём: отражённый проход ещё не дошёл сюда.
                if (std::norm(u[idx]) == 0.0)
                    continue;
                const double z = h + m * dz;
                for (int iy = 0; iy < 2; ++iy) {
                    const double ys = ysSub[iy];
                    const double hGeom = hGeomSub[iy];
                    for (int iz = 0; iz < 2; ++iz) {
                        const double zs = z + (iz == 0 ? -oz : oz);
                        const ObjectXIntervals intervals = objectXIntervals(obj, ys, zs, hGeom);
                        for (int ii = 0; ii < intervals.count; ++ii) {
                            const ObjectXInterval& iv = intervals.items[ii];
                            // У МКД «свечка» несколько оболочек вдоль
                            // луча (передняя и задняя стены). Внешнее
                            // отражение берём только с первой входной
                            // границы, а не с внутренних стен.
                            if (obj.shape == ObjectShape::Tower) {
                                if (!passBackward && ii != 0)
                                    continue;
                                if (passBackward && ii != intervals.count - 1)
                                    continue;
                            }
                            double xHit = 0.0;
                            if (!passBackward) {
                                // Шаг идёт по +X: вход — левая
                                // граница интервала. Шаг полуоткрытый
                                // [stepLo, stepHi), поэтому общая
                                // граница шагов учитывается один раз.
                                if (iv.x0 < stepLo - epsX || iv.x0 >= stepHi - epsX)
                                    continue;
                                xHit = std::clamp(iv.x0, stepLo, stepHi);
                            } else {
                                // Шаг идёт по −X: вход — правая
                                // граница интервала, шаг (stepLo, stepHi].
                                if (iv.x1 <= stepLo + epsX || iv.x1 > stepHi + epsX)
                                    continue;
                                xHit = std::clamp(iv.x1, stepLo, stepHi);
                            }
                            TerrainSample tsHit{};
                            if (obj.terrainFoundation) {
                                // Точка пересечения ищется с
                                // высотой рельефа в самой точке
                                // входа, а не в середине шага:
                                // пара итераций неподвижной точки
                                // уточняют границу на склоне.
                                double xRef = xHit;
                                for (int it = 0; it < 2; ++it) {
                                    const double hRef = sampleTerrain(cfg.terrain, xRef, ys).h;
                                    const ObjectXIntervals refined =
                                        objectXIntervals(obj, ys, zs, hRef);
                                    double bestBound = xRef;
                                    double bestDist = 1.0e30;
                                    for (int ri = 0; ri < refined.count; ++ri) {
                                        const ObjectXInterval& riv = refined.items[ri];
                                        const double bound = passBackward ? riv.x1 : riv.x0;
                                        const double d = std::abs(bound - xRef);
                                        if (d < bestDist) {
                                            bestDist = d;
                                            bestBound = bound;
                                        }
                                    }
                                    if (!std::isfinite(bestBound) || bestDist > stepWidth)
                                        break;
                                    if (std::abs(bestBound - xRef) <= 1.0e-12) {
                                        xRef = bestBound;
                                        break;
                                    }
                                    xRef = bestBound;
                                }
                                const bool refinedInStep =
                                    passBackward ? (xRef > stepLo - epsX && xRef <= stepHi + epsX)
                                                 : (xRef >= stepLo - epsX && xRef < stepHi - epsX);
                                if (refinedInStep)
                                    xHit = std::clamp(xRef, stepLo, stepHi);
                                tsHit = sampleTerrain(cfg.terrain, xHit, ys);
                            }
                            const Vec3 nrm =
                                obj.terrainFoundation
                                    ? objectNormal(obj, xHit, ys, zs, tsHit.h, tsHit.hx, tsHit.hy)
                                    : objectNormal(obj, xHit, ys, zs, h);
                            const Complex refl = objectReflectionCoeffAt(
                                obj, xHit, ys, zs, obj.terrainFoundation ? tsHit.h : h,
                                cfg.polarization, nrm, incidentDir);
                            if (std::norm(refl) == 0.0)
                                continue;
                            const Complex phaseFactor =
                                !passBackward
                                    ? reflectionPhaseForwardToBackward(k0, cfg.xMax, xHit)
                                    : reflectionPhaseBackwardToForward(k0, cfg.xMax, xHit);
                            const Complex coef =
                                wideReflectCorr ? (0.25 * refl * phaseFactor) : Complex(0.0, 0.0);
                            const Complex val = wideReflectCorr
                                                    ? coef * u[idx]
                                                    : (0.25 * refl * u[idx]) * phaseFactor;
                            if (std::norm(val) > 0.0) {
                                const int b = std::clamp(
                                    static_cast<int>((xHit - stepLo) / stepWidth * subCount), 0,
                                    subCount - 1);
                                if (srcSub[b].empty())
                                    srcSub[b].assign(cells, Complex(0.0, 0.0));
                                // При широкоугольной поправке
                                // храним коэффициент при
                                // поле узла: сам перенос
                                // поля делается спектрально
                                // после раскладки по подслоям.
                                srcSub[b][idx] += wideReflectCorr ? coef : val;
                                binUsed[b] = true;
                                const double w = std::abs(val);
                                binWeight[b] += w;
                                binXWeight[b] += w * xHit;
                            }
                        }
                    }
                }
            }
        }
    }
    for (int b = 0; b < subCount; ++b) {
        if (!binUsed[b] || srcSub[b].empty())
            continue;
        SourceLayer layer;
        const double middle = stepLo + (b + 0.5) * stepWidth / subCount;
        const double xLayerPhys = binWeight[b] > 0.0 ? binXWeight[b] / binWeight[b] : middle;
        layer.injectS = passBackward ? xLayerPhys : (cfg.xMax - xLayerPhys);
        std::vector<Complex> dense;
        if (wideReflectCorr) {
            // Поле в точке границы внутри шага получаем
            // широкоугольным переносом поля узла на расстояние
            // от узла марша до плоскости подслоя. Сам источник
            // при этом остаётся раскладочным коэффициентом:
            // так поправка действует на гладкое поле падающей
            // волны, а не на несущую фазу наклонной грани.
            const double sNode = xStart;
            const double sLayer = passBackward ? (cfg.xMax - xLayerPhys) : xLayerPhys;
            const double dist = sLayer - sNode;
            // Если коррекция за предыдущие шаги ещё накоплена и не
            // применена к u, перенос к границе включает и её.
            const double shiftDist = dist + wideAccum;
            const std::vector<Complex>* inc = &u;
            std::vector<Complex> shifted;
            if (shiftDist > 0.0) {
                shifted = u;
                blk.applyWideAngleSourceShift(shifted, shiftDist, std::max(1, liveWorkers()));
                inc = &shifted;
            }
            std::vector<Complex> srcField(cells);
            for (size_t i = 0; i < cells; ++i)
                srcField[i] = (*inc)[i] * srcSub[b][i];
            if (stepOnFine) {
                downsampleSourceConservative(srcField, fineBlock.ny, fineBlock.nz, dense,
                                             baseBlock.ny, baseBlock.nz);
            } else {
                dense = std::move(srcField);
            }
        } else if (stepOnFine) {
            // Источник с тонкой границы объекта переносим
            // на базовую сетку консервативным усреднением:
            // спектральное обрезание давало звон Гиббса по
            // всей плоскости на уровне −40…−50 дБ.
            downsampleSourceConservative(srcSub[b], fineBlock.ny, fineBlock.nz, dense, baseBlock.ny,
                                         baseBlock.nz);
        } else {
            dense = std::move(srcSub[b]);
        }
        for (size_t i = 0; i < dense.size(); ++i) {
            if (std::norm(dense[i]) > 0.0)
                layer.entries.emplace_back(i, dense[i]);
        }
        if (!layer.entries.empty())
            passNextSources->push_back(std::move(layer));
    }
}

void SolverRun::emitInternalReflection(GridBlock& blk, double xMidPhys, double step,
                                       bool stepOnFine)
{
    if (reflectionEventCacheUsable() &&
        (!stepOnFine ||
         (baseBlock.ny > 0 && baseBlock.nz > 0 && fineBlock.ny % baseBlock.ny == 0 &&
          fineBlock.nz % baseBlock.nz == 0))) {
        processCachedReflectionEvents(true, blk, x, step, stepOnFine);
        return;
    }
    const int bNy = blk.ny;
    const int bNz = blk.nz;
    const double dyLocal = blk.dy;
    const double dzLocal = blk.dz;
    const size_t cells = static_cast<size_t>(bNy) * static_cast<size_t>(bNz);
    const double xStartPhys = passPhysX(x);
    const double xEndPhys = passPhysX(x + step);
    const double stepLo = std::min(xStartPhys, xEndPhys);
    const double stepHi = std::max(xStartPhys, xEndPhys);
    const double stepWidth = std::max(stepHi - stepLo, 1.0e-12);
    const int subCount =
        std::clamp(static_cast<int>(std::ceil(stepWidth / (res.wavelength / 24.0))), 1, 8);
    std::vector<std::vector<Complex>> srcSub(static_cast<size_t>(subCount));
    std::vector<double> binWeight(static_cast<size_t>(subCount), 0.0);
    std::vector<double> binXWeight(static_cast<size_t>(subCount), 0.0);
    std::vector<bool> binUsed(static_cast<size_t>(subCount), false);
    const double oy = 0.25 * dyLocal;
    const double oz = 0.25 * dzLocal;
    const Vec3 incidentDir = passBackward ? Vec3{-1.0, 0.0, 0.0} : Vec3{1.0, 0.0, 0.0};
    const double centerJ = static_cast<double>(bNy / 2);
    for (const ObjectGeometry& obj : objects) {
        if (!obj.enabled || obj.opaque || std::norm(obj.n2minus1) == 0.0)
            continue;
        if (!objectNeedsPass(obj, passIndex))
            continue;
        if (stepHi < obj.minX - epsX || stepLo > obj.maxX + epsX)
            continue;
        const int jMin =
            std::max(1, static_cast<int>(std::ceil(centerJ + (obj.minY - oy) / dyLocal)));
        const int jMax =
            std::min(bNy - 2, static_cast<int>(std::floor(centerJ + (obj.maxY + oy) / dyLocal)));
        if (jMin > jMax)
            continue;
        for (int j = jMin; j <= jMax; ++j) {
            const double y = (j - bNy / 2) * dyLocal;
            const double h = blk.hNode[static_cast<size_t>(j)];
            const double ysSub[2] = {y - oy, y + oy};
            double hGeomSub[2] = {h, h};
            if (obj.terrainFoundation) {
                for (int iy = 0; iy < 2; ++iy)
                    hGeomSub[iy] = sampleTerrain(cfg.terrain, xMidPhys, ysSub[iy]).h;
            }
            const double zBottom = obj.terrainFoundation ? (h + obj.terrainGapM) : obj.minZ;
            const double zTop = obj.terrainFoundation ? obj.zTop : obj.maxZ;
            const int mMin = std::max(0, static_cast<int>(std::ceil((zBottom - h - oz) / dzLocal)));
            const int mMax =
                std::min(bNz - 2, static_cast<int>(std::floor((zTop - h + oz) / dzLocal)));
            if (mMin > mMax)
                continue;
            const size_t row = static_cast<size_t>(j) * static_cast<size_t>(bNz);
            for (int m = mMin; m <= mMax; ++m) {
                const size_t idx = row + static_cast<size_t>(m);
                // Для внутреннего отражения поле берём на конце
                // шага (un): шаг уже прошёл через диэлектрик и
                // принёс фазу/поглощение материала.
                if (std::norm(un[idx]) == 0.0)
                    continue;
                const double z = h + m * dzLocal;
                for (int iy = 0; iy < 2; ++iy) {
                    const double ys = ysSub[iy];
                    const double hGeom = hGeomSub[iy];
                    for (int iz = 0; iz < 2; ++iz) {
                        const double zs = z + (iz == 0 ? -oz : oz);
                        const ObjectXIntervals intervals = objectXIntervals(obj, ys, zs, hGeom);
                        for (int ii = 0; ii < intervals.count; ++ii) {
                            const ObjectXInterval& iv = intervals.items[ii];
                            // У МКД внутреннее отражение берём с
                            // противоположной внешней оболочки.
                            if (obj.shape == ObjectShape::Tower) {
                                if (!passBackward && ii != intervals.count - 1)
                                    continue;
                                if (passBackward && ii != 0)
                                    continue;
                            }
                            double xHit = 0.0;
                            if (!passBackward) {
                                // Выход из объекта вперёд — правая
                                // граница интервала; шаг заканчивается
                                // на ней: (stepLo, stepHi].
                                if (iv.x1 <= stepLo + epsX || iv.x1 > stepHi + epsX)
                                    continue;
                                xHit = std::clamp(iv.x1, stepLo, stepHi);
                            } else {
                                // Выход из объекта назад — левая
                                // граница; шаг заканчивается на ней:
                                // [stepLo, stepHi).
                                if (iv.x0 < stepLo - epsX || iv.x0 >= stepHi - epsX)
                                    continue;
                                xHit = std::clamp(iv.x0, stepLo, stepHi);
                            }
                            const TerrainSample tsHit = sampleTerrain(cfg.terrain, xHit, ys);
                            const Vec3 nrm =
                                obj.terrainFoundation
                                    ? objectNormal(obj, xHit, ys, zs, tsHit.h, tsHit.hx, tsHit.hy)
                                    : objectNormal(obj, xHit, ys, zs, h);
                            const Complex refl = objectInternalReflectionCoeffAt(
                                obj, xHit, ys, zs, tsHit.h, cfg.polarization, nrm, incidentDir);
                            if (std::norm(refl) == 0.0)
                                continue;
                            const Complex phaseFactor =
                                !passBackward
                                    ? reflectionPhaseForwardToBackward(k0, cfg.xMax, xHit)
                                    : reflectionPhaseBackwardToForward(k0, cfg.xMax, xHit);
                            const Complex coef =
                                wideReflectCorr ? (0.25 * refl * phaseFactor) : Complex(0.0, 0.0);
                            const Complex val = wideReflectCorr
                                                    ? coef * un[idx]
                                                    : (0.25 * refl * un[idx]) * phaseFactor;
                            if (std::norm(val) == 0.0)
                                continue;
                            const int b =
                                std::clamp(static_cast<int>((xHit - stepLo) / stepWidth * subCount),
                                           0, subCount - 1);
                            if (srcSub[static_cast<size_t>(b)].empty())
                                srcSub[static_cast<size_t>(b)].assign(cells, Complex(0.0, 0.0));
                            srcSub[static_cast<size_t>(b)][idx] += wideReflectCorr ? coef : val;
                            binUsed[static_cast<size_t>(b)] = true;
                            const double w = std::abs(val);
                            binWeight[static_cast<size_t>(b)] += w;
                            binXWeight[static_cast<size_t>(b)] += w * xHit;
                        }
                    }
                }
            }
        }
    }
    // Широкоугольную поправку к полю на конце шага (un)
    // переносим один раз для всех подслоёв этого шага.
    std::vector<Complex> shiftedUn;
    const std::vector<Complex>* inc = &un;
    if (wideReflectCorr && wideAccum + step > 0.0) {
        shiftedUn = un;
        blk.applyWideAngleSourceShift(shiftedUn, wideAccum + step, std::max(1, liveWorkers()));
        inc = &shiftedUn;
    }
    for (int b = 0; b < subCount; ++b) {
        const size_t ub = static_cast<size_t>(b);
        if (!binUsed[ub] || srcSub[ub].empty())
            continue;
        SourceLayer layer;
        const double middle = stepLo + (b + 0.5) * stepWidth / subCount;
        const double xLayerPhys = binWeight[ub] > 0.0 ? binXWeight[ub] / binWeight[ub] : middle;
        layer.injectS = passBackward ? xLayerPhys : (cfg.xMax - xLayerPhys);
        std::vector<Complex> dense;
        if (wideReflectCorr) {
            std::vector<Complex> srcField(cells);
            for (size_t i = 0; i < cells; ++i)
                srcField[i] = (*inc)[i] * srcSub[ub][i];
            if (stepOnFine) {
                downsampleSourceConservative(srcField, fineBlock.ny, fineBlock.nz, dense,
                                             baseBlock.ny, baseBlock.nz);
            } else {
                dense = std::move(srcField);
            }
        } else if (stepOnFine) {
            downsampleSourceConservative(srcSub[ub], fineBlock.ny, fineBlock.nz, dense,
                                         baseBlock.ny, baseBlock.nz);
        } else {
            dense = std::move(srcSub[ub]);
        }
        for (size_t i = 0; i < dense.size(); ++i) {
            if (std::norm(dense[i]) > 0.0)
                layer.entries.emplace_back(i, dense[i]);
        }
        if (!layer.entries.empty())
            passNextSources->push_back(std::move(layer));
    }
}

} // namespace detail
} // namespace pwe
