#include "internal.hpp"
#include "logging.hpp"
#include "run.hpp"
#include "solver.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace pwe {
namespace detail {

void SolverRun::collectReflectionSources(GridBlock& blk, double xMidPhys, double xStart,
                                         double step, bool stepOnFine)
{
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
