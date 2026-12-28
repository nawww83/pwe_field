#include "solver_internal.hpp"
#include "solver_mg.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace pwe {
namespace detail {

namespace {

const Complex kI(0.0, 1.0);

// Поперечный член hy/(1+hx²+hy²)·∂y'u в условии Леонтовича. Включён по
// умолчанию; выключатель оставлен для проверки вклада на наклонном рельефе.
constexpr bool kTransverseBC = true;

} // namespace

PmlAxis makePmlAxis(int n, double step, int width, double strength, bool lowerEdge, bool upperEdge)
{
    PmlAxis axis;
    axis.invS.assign(static_cast<size_t>(n), Complex(1.0, 0.0));
    axis.invS2.assign(static_cast<size_t>(n), Complex(1.0, 0.0));
    axis.g.assign(static_cast<size_t>(n), Complex(0.0, 0.0));
    axis.amp.assign(static_cast<size_t>(n), 0.0);
    axis.damp.assign(static_cast<size_t>(n), 0.0);
    if (width <= 0 || !(strength > 0.0) || !(step > 0.0))
        return axis;

    for (int i = 0; i < n; ++i) {
        double d = 0.0;
        double sign = 0.0;
        if (lowerEdge && i < width) {
            d = static_cast<double>(width - i) / width;
            sign = -1.0; // к внешнему краю (i = 0) растяжение растёт
        } else if (upperEdge && i >= n - width) {
            d = static_cast<double>(i - (n - width - 1)) / width;
            sign = 1.0;
        } else {
            continue;
        }
        const double a = strength * d * d * d;
        const Complex s(1.0, a);
        axis.invS[static_cast<size_t>(i)] = 1.0 / s;
        axis.invS2[static_cast<size_t>(i)] = 1.0 / (s * s);
        // da/di = sign·3·strength·d²/width, da/dξ = (da/di)/step.
        // s' = i·a', поэтому в члене −(s'/s³)u_ξ появляется мнимая единица.
        const double damdi = sign * 3.0 * strength * d * d / width;
        const double dadx = damdi / step;
        axis.amp[static_cast<size_t>(i)] = a;
        axis.damp[static_cast<size_t>(i)] = damdi;
        axis.g[static_cast<size_t>(i)] = Complex(0.0, dadx) / (2.0 * step * s * s * s);
    }
    return axis;
}

double mixedFadeFactor(const Complex& invS)
{
    // a = −Im(1/s)/Re(1/s): растяжение в той же нормировке, что в makePmlAxis.
    if (!(invS.real() > 0.0))
        return 1.0;
    const double a = -invS.imag() / invS.real();
    const double r = a / kMixedFadeA;
    return 1.0 / (1.0 + r * r);
}

double mixedSlopeWeight(const Complex& invSy, const Complex& invSz)
{
    return mixedFadeFactor(invSy) * mixedFadeFactor(invSz);
}

PmlStretch makePmlStretch(const SolverConfig& cfg, int ny, int nz)
{
    PmlStretch pml;
    pml.y = makePmlAxis(ny, cfg.grid.dy, cfg.pmlWidth, cfg.pmlStrength, true, true);
    // Снизу — физическая земля, там PML не ставится; растягивается только
    // верхняя граница.
    pml.z.base = makePmlAxis(nz, cfg.grid.dz, cfg.pmlWidth, cfg.pmlStrength, false, true);
    pml.z.ny = ny;
    pml.z.nz = nz;
    pml.z.stripe = 0;

    // Веса гашения смешанного члена: по Y на строку и по Z на узел. Пустые,
    // если гашение выключено — тогда горячий цикл берёт вес 1 без ветвлений
    // по полю (см. PmlZ::mixedWeightAt).
    if (cfg.mixedFadeInPml) {
        pml.z.mixedFaded = true;
        pml.z.wY.resize(static_cast<size_t>(ny));
        for (int j = 0; j < ny; ++j)
            pml.z.wY[static_cast<size_t>(j)] = mixedFadeFactor(pml.y.invS[static_cast<size_t>(j)]);
        pml.z.wZ.resize(static_cast<size_t>(nz));
        for (int m = 0; m < nz; ++m)
            pml.z.wZ[static_cast<size_t>(m)] =
                mixedFadeFactor(pml.z.base.invS[static_cast<size_t>(m)]);
    }

    const int width = cfg.pmlWidth;
    if (!cfg.cornerPml || width <= 0 || !(cfg.pmlStrength > 0.0))
        return pml;
    if (2 * width >= ny)
        return pml;

    // Приземлённое затухание в боковых полосах. Амплитуда берётся из того же
    // профиля, что и боковое растяжение (a_y(j)), а по высоте задаётся
    // плавным «горбом» sin³(π·m/(nz−1)): он равен нулю и на земле, и у
    // верхней границы. У земли вместе с производными он сохраняет условие
    // Леонтовича в узле m = 1 физическим (остаётся поправка порядка
    // (π/(nz−1))³), у верхней границы затухание уступает верхнему PML, и
    // профиль нигде не складывается с ним в двойную силу.
    const double dz = cfg.grid.dz;
    pml.z.stripe = width;
    const size_t cols = static_cast<size_t>(width) * static_cast<size_t>(nz);
    pml.z.sInvS.assign(cols, Complex(1.0, 0.0));
    pml.z.sInvS2.assign(cols, Complex(1.0, 0.0));
    pml.z.sG.assign(cols, Complex(0.0, 0.0));
    if (pml.z.mixedFaded)
        pml.z.sWZ.assign(cols, 1.0);

    const double span = std::max(1, nz - 1);
    for (int j = 0; j < ny; ++j) {
        if (j >= width && j < ny - width)
            continue;
        const double ampCol = pml.y.amp[static_cast<size_t>(j)];
        const size_t off = pml.z.offset(j);
        for (int m = 0; m < nz; ++m) {
            const double arg = kPi * m / span;
            const double sn = std::sin(arg);
            const double w = sn * sn * sn;
            const double dw = 3.0 * sn * sn * std::cos(arg) * kPi / span;
            // Насыщение ampCol·w → ampCol·w/(1 + ampCol·w) ограничивает
            // растяжение единицей: скорость поглощения в параболическом
            // уравнении максимальна при a ≈ 0.6 и падает как a/(1+a²)², так
            // что большие значения только добавляют дискретных ошибок.
            const double x = ampCol * w;
            const double a2 = x / (1.0 + x);
            const double d2 = ampCol * dw / ((1.0 + x) * (1.0 + x));
            const double a = pml.z.base.amp[static_cast<size_t>(m)] + a2;
            const double damp = pml.z.base.damp[static_cast<size_t>(m)] + d2;
            const Complex s(1.0, a);
            const Complex invS = 1.0 / s;
            pml.z.sInvS[off + static_cast<size_t>(m)] = invS;
            pml.z.sInvS2[off + static_cast<size_t>(m)] = invS * invS;
            if (pml.z.mixedFaded)
                pml.z.sWZ[off + static_cast<size_t>(m)] = mixedFadeFactor(invS);
            // g = s'/(2·dz²·s³): та же величина, что в makePmlAxis, но для
            // суммы двух профилей.
            const Complex ds(0.0, damp);
            pml.z.sG[off + static_cast<size_t>(m)] = ds / (2.0 * dz * dz * s * s * s);
        }
    }
    return pml;
}

BoundaryCoefficients boundaryCoefficients(const SolverConfig& cfg, double k0, double dz, double dy,
                                          const PmlStretch& pml, Complex eta, double hx, double hy,
                                          int j)
{
    // Нормаль к наклонной поверхности z' = 0:
    //   ∂n u = [(1+hx²+hy²)∂z'u − hx·∂x u − hy·∂y u]/√(1+hx²+hy²).
    // С ∂x u ≈ i·k0·u (медленная огибающая) и ∂n u = −i·k0·η·u:
    //   ∂z'u = −i·k0·(η/√(1+hx²+hy²) − hx/(1+hx²+hy²))·u
    //          + [hy/(1+hx²+hy²)]·∂y u.
    // В коде bc = ∂z'u/u для локальной части; знак минус перед kI
    // принципиален (с плюсом отражение от пассивной почвы усиливалось бы).
    const double norm2 = 1.0 + hx * hx + hy * hy;
    const double norm = std::sqrt(norm2);
    const Complex bc = -kI * k0 * (eta / norm - hx / norm2);
    const Complex bcDen = 3.0 + 2.0 * dz * bc;

    BoundaryCoefficients out;
    out.alpha = 4.0 / bcDen;
    out.beta = -1.0 / bcDen;
    if (kTransverseBC) {
        // В боковом PML у поперечного члена нет физического смысла, а на
        // крутых изломах по Y он мог бы раскачивать итерацию — гасим его по
        // растяжению invSy (в рабочей области invSy = 1, вес строго 1).
        const Complex invSy = pml.y.invS[static_cast<size_t>(j)];
        const double lateralFade = cfg.mixedFadeInPml ? mixedFadeFactor(invSy) : 1.0;
        out.gamma = (-2.0 * dz / bcDen) * (hy / norm2) * invSy * lateralFade / (2.0 * dy);
    }
    return out;
}

void applyGroundBoundary(const SolverConfig& cfg, double k0, const PmlStretch& pml, Complex eta,
                         const std::vector<double>& hx, const std::vector<double>& hy,
                         std::vector<Complex>& u)
{
    const int ny = cfg.grid.ny;
    const int nz = cfg.grid.nz;
    const double dz = cfg.grid.dz;
    const double dy = cfg.grid.dy;
    if (static_cast<int>(hx.size()) != ny || static_cast<int>(hy.size()) != ny)
        throw std::invalid_argument("applyGroundBoundary: профиль наклона не совпадает с ny");
    if (static_cast<int>(u.size()) != ny * nz)
        throw std::invalid_argument("applyGroundBoundary: размер поля не совпадает с сеткой");

    for (int j = 1; j < ny - 1; ++j) {
        const BoundaryCoefficients c = boundaryCoefficients(
            cfg, k0, dz, dy, pml, eta, hx[static_cast<size_t>(j)], hy[static_cast<size_t>(j)], j);
        const size_t row = static_cast<size_t>(j) * nz;
        const Complex transverse = c.gamma * (u[row + nz] - u[row - nz]);
        u[row] = c.alpha * u[row + 1] + c.beta * u[row + 2] + transverse;
    }
}

/**
 * Один шаг Кранка-Николсона с продольно-строчной релаксацией (line SOR).
 *
 * Сильная связь по Z (малый шаг dz) решается точно трёхдиагональной прогонкой
 * вдоль каждой линии y = const; затем выполняется симметричный проход по
 * линиям x = const (неявно по Y). Смешанная производная берётся с текущей
 * итерации. Такая схема устойчива при больших dx/(k0 dz^2), где точечный SOR
 * расходится.
 *
 * Член −2ik0 hx ∂u/∂z' (наклон рельефа вдоль трассы) входит в ту же
 * трёхдиагональную матрицу по Z, что и производные по z', поэтому не меняет
 * структуру прогонки.
 *
 * Возвращает число выполненных итераций.
 */

int sorStep(const SolverConfig& cfg, double k0, double dx, const std::vector<double>& hx,
            const std::vector<double>& hy, const std::vector<double>& hyy, const PmlStretch& pml,
            Complex eta, const std::vector<Complex>& u, std::vector<Complex>& un,
            double& maxFieldAbs, bool& converged, Profile& prof, SorScratch& scratch,
            const std::atomic_bool* pause, const std::atomic_bool* cancel,
            const std::vector<ObjectGeometry>& objects, const std::vector<double>* hNode,
            double xMid)
{
    const int ny = cfg.grid.ny;
    const int nz = cfg.grid.nz;
    const double dy = cfg.grid.dy;
    const double dz = cfg.grid.dz;
    ++prof.sorCalls;

    // Флаг — выходной: шаг мог сойтись на предыдущей, более крупной попытке
    // (см. дробление в solver.cpp). Тот факт, что прежний вызов сошёлся, к
    // этой попытке не относится: если итерации здесь исчерпают лимит или
    // оборвутся по росту поправки, шаг не решён.
    converged = false;

    const Complex a(0.0, dx / (4.0 * k0));
    const double beta = 0.5 * dx;

    // Рефракция: модифицированный индекс m(z') = 1 + (M0 + z'/R_eff·10^6)·10^-6.
    // В уравнении u_x = (i/2k0)·∇²u + i·k0·(m−1)·u это даёт член
    // i·k0·(M0·10^-6 + z'/R_eff), то есть диагональ шага зависит от z' = m·dz.
    //
    // Постоянная часть M0·10^-6 — общий для всех узлов множитель
    // exp(i·k0·M0·10^-6·x): он не меняет |u|, поэтому в разностную схему не
    // вводится. Если добавить его в матрицу шага, из-за комплексных ГУ
    // (импеданс почвы, PML) схема Кранка–Николсона перестаёт быть унитарной
    // и даёт паразитный набег амплитуды порядка 0.4 дБ на 600 м при M0 = 315
    // (проверено в pwe_core_test). M0 остаётся в конфигурации и в сведениях
    // о расчёте: он задаёт уровень профиля M(z'), а не его наклон.
    const double curve =
        (cfg.earthRadiusFactor > 0.0) ? k0 / (cfg.earthRadiusFactor * kEarthRadius) : 0.0;

    const double invDy2 = 1.0 / (dy * dy);
    const double invDz2 = 1.0 / (dz * dz);
    const double inv4Dydz = 1.0 / (4.0 * dy * dz);
    const double inv2Dz = 1.0 / (2.0 * dz);

    const double tol = cfg.sorTol;
    const double tol2 = tol * tol;
    const double omega = cfg.sorOmega;

    // Число потоков может смениться на ходу: перечитываем liveThreads на
    // каждой итерации и не выходим за заранее выделенное число буферов.
    // Уменьшение или увеличение действует со следующей итерации, а на паузе —
    // сразу после продолжения.
    const auto currentWorkers = [&]() {
        return std::min(liveWorkerCount(cfg, ny, nz), scratch.maxWorkers);
    };
    int workers = currentWorkers();

    // Крупный объект: на этом шаге поле в точке (xMid, y_j, h + z') умножает
    // либо объёмный член V = k0²·(n²−1) (диэлектрик), либо доля ячейки,
    // занятая непрозрачным объектом. Буферы общие для всех шагов; при
    // выключенном объекте не выделяются и не читаются.
    bool objectHere = false;
    bool hasOpaqueObject = false;
    bool hasDielectricObject = false;
    for (const ObjectGeometry& obj : objects) {
        if (obj.enabled && xMid >= obj.minX && xMid <= obj.maxX) {
            objectHere = true;
            if (obj.opaque) {
                hasOpaqueObject = true;
            } else if (std::norm(obj.n2minus1) > 0.0) {
                hasDielectricObject = true;
            }
        }
    }
    std::vector<Complex>& objectV = scratch.objectV;
    std::vector<float>& objectMask = scratch.objectMask;
    std::vector<float>& objectFrac = scratch.objectFrac;
    if (objectHere) {
        const size_t cells = static_cast<size_t>(ny) * static_cast<size_t>(nz);
        if (objectFrac.size() != cells)
            objectFrac.resize(cells);
        if (objectMask.size() != cells)
            objectMask.resize(cells);
        if (objectV.size() != cells)
            objectV.resize(cells);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
        for (size_t i = 0; i < cells; ++i) {
            objectFrac[i] = 0.0f;
            objectMask[i] = 0.0f;
            objectV[i] = Complex(0.0, 0.0);
        }
        for (const ObjectGeometry& obj : objects) {
            if (!obj.enabled || xMid < obj.minX || xMid > obj.maxX)
                continue;
            const double yLo = obj.minY - 0.25 * dy;
            const double yHi = obj.maxY + 0.25 * dy;
            const double centerJ = static_cast<double>(ny / 2);
            const int jMin = std::max(1, static_cast<int>(std::ceil(centerJ + yLo / dy)));
            const int jMax = std::min(ny - 2, static_cast<int>(std::floor(centerJ + yHi / dy)));
            const Complex scale = a * (obj.k0 * obj.k0);
#pragma omp parallel for schedule(dynamic, 4) num_threads(workers) if (workers > 1)
            for (int j = jMin; j <= jMax; ++j) {
                const double y = (j - ny / 2) * dy;
                const double h = hNode ? (*hNode)[static_cast<size_t>(j)] : 0.0;
                // Фундамент по рельефу: низ в этой строке идёт по местной
                // земле (h + baseZ), а верх остаётся горизонтальным на zTop
                // (у тоннеля до земли наращиваются или укорачиваются только
                // вертикальные стены, свод не деформируется).
                const double zBottom = obj.terrainFoundation ? (h + obj.terrainGapM) : obj.minZ;
                const double zTop = obj.terrainFoundation ? obj.zTop : obj.maxZ;
                const int mMin =
                    std::max(0, static_cast<int>(std::ceil((zBottom - h - 0.25 * dz) / dz)));
                const int mMax =
                    std::min(nz - 2, static_cast<int>(std::floor((zTop - h + 0.25 * dz) / dz)));
                if (mMin > mMax)
                    continue;
                const size_t row = static_cast<size_t>(j) * static_cast<size_t>(nz);
                for (int m = mMin; m <= mMax; ++m) {
                    const size_t idx = row + static_cast<size_t>(m);
                    const ObjectCellSample sample =
                        objectCellSample(obj, xMid, y, h, m * dz, dy, dz);
                    const double frac = sample.frac;
                    if (frac <= 0.0)
                        continue;
                    if (obj.reflectionPasses == kReflectionPassesAuto || obj.reflectionPasses > 1) {
                        const double oldFrac = static_cast<double>(objectFrac[idx]);
                        objectFrac[idx] = static_cast<float>(1.0 - (1.0 - oldFrac) * (1.0 - frac));
                    }
                    if (obj.opaque) {
                        const double oldMask = static_cast<double>(objectMask[idx]);
                        objectMask[idx] = static_cast<float>(1.0 - (1.0 - oldMask) * (1.0 - frac));
                    } else {
                        objectV[idx] += scale * sample.n2minus1Sum;
                    }
                }
            }
        }
        // Перекрытие диэлектрика с непрозрачной маской: внутри маски поле
        // равно нулю, объёмный член там не нужен.
        if (hasOpaqueObject) {
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (size_t i = 0; i < cells; ++i) {
                const double f = static_cast<double>(objectMask[i]);
                if (f > 0.0)
                    objectV[i] *= 1.0 - f;
            }
        }
    }

    // Смешанный член ∂²/∂y∂z в комплексно-растянутых координатах получает
    // действительную часть: для половины сеточных мод она даёт рост, и шаг
    // КН его не гасит. Поэтому в слое он берётся с весом mixedWeightAt,
    // который собран вместе с профилем PML (см. mixedSlopeWeight).

    // Масштаб для критерия сходимости берём по полю на входе шага, а не по
    // текущей итерации: если итерация расходится, её норма растёт и критерий
    // «поправка мала по сравнению с полем» выполняется сам собой — шаг
    // объявлялся сошедшимся, хотя поле уже улетело на сотни дБ.
    double ref2 = 0.0;
    const size_t refCount = u.size();
#pragma omp parallel for schedule(static) num_threads(workers) \
    reduction(max : ref2) if (workers > 1)
    for (size_t i = 0; i < refCount; ++i) {
        const double v2 = std::norm(u[i]);
        if (std::isfinite(v2) && v2 > ref2)
            ref2 = v2;
    }
    const double scale2 = std::max(1.0, ref2);

    // Матрица шага не меняется между итерациями, поэтому коэффициенты
    // прогонки (cp, 1/denom) вычисляем один раз на шаг по X. Буферы
    // переиспользуются между шагами (см. SorScratch).
    std::vector<Complex>& cpZ = scratch.cpZ;
    std::vector<Complex>& invZ = scratch.invZ;
    std::vector<Complex>& AcoefZ = scratch.AcoefZ;
    std::vector<Complex>& alphaBC = scratch.alphaBC;
    std::vector<Complex>& betaBC = scratch.betaBC;
    std::vector<Complex>& gammaBC = scratch.gammaBC;
    std::vector<Complex>& AcoefBC = scratch.AcoefBC;

    const auto tCoef = Clock::now();
#pragma omp parallel for schedule(static) num_threads(workers)
    for (int j = 1; j < ny - 1; ++j) {
        const double hxv = hx[j];
        const double hyv = hy[j];
        const double hyyv = hyy[j];
        const double oneHy2 = 1.0 + hyv * hyv;
        // При спектральном наклоне член уходит из прогонки в отдельный шаг.
        const double axv = cfg.spectralSlope ? 0.0 : dx * hxv / (4.0 * dz);
        const Complex invSy2 = pml.y.invS2[static_cast<size_t>(j)];
        const size_t row = static_cast<size_t>(j) * nz;
        const Complex* zinS = pml.z.invSrow(j);
        const Complex* zinS2 = pml.z.invS2row(j);
        const Complex* zg = pml.z.grow(j);

        // Коэффициенты нижнего ГУ Леонтовича (локальная часть и поперечный
        // член) считаются в boundaryCoefficients: та же формула применяется
        // к начальному полю источника (см. applyGroundBoundary).
        const BoundaryCoefficients c = boundaryCoefficients(cfg, k0, dz, dy, pml, eta, hxv, hyv, j);
        alphaBC[static_cast<size_t>(j)] = c.alpha;
        betaBC[static_cast<size_t>(j)] = c.beta;
        gammaBC[static_cast<size_t>(j)] = c.gamma;

        Complex cpPrev(0.0, 0.0);
        for (int m = 1; m <= nz - 2; ++m) {
            const size_t idx = row + m;
            const Complex invSz = zinS[m];
            const Complex invSz2 = zinS2[m];
            const Complex gz = zg[m];

            const Complex D = -2.0 * invSy2 * invDy2 - 2.0 * oneHy2 * invSz2 * invDz2;
            const Complex aD = a * D;
            const Complex Az = a * oneHy2 * invSz2 * invDz2;
            const Complex Ah = a * hyyv * inv2Dz * invSz;
            Complex A = -(Az + Ah) - a * oneHy2 * gz;
            Complex C = -(Az - Ah) + a * oneHy2 * gz;
            Complex diagX(0.0, 0.0);
            // Upwind по z' для члена −2ik0 hx ∂u/∂z'. Центральная разность
            // неустойчива при k0 |hx| dz > 2 (число Пекле больше двух).
            if (hxv > 0.0) {
                C -= 2.0 * axv * invSz;
                diagX = 2.0 * axv * invSz;
            } else if (hxv < 0.0) {
                A += 2.0 * axv * invSz;
                diagX = -2.0 * axv * invSz;
            }
            Complex B = 1.0 - aD + diagX + Complex(0.0, -beta * curve * m * dz);
            if (objectHere) {
                B -= objectV[idx];
                const double f = static_cast<double>(objectMask[idx]);
                if (f > 0.0) {
                    // Смесь уравнения с жёстким условием u = 0: доля f
                    // ячейки внутри непрозрачного объекта, w = 1 − f — вне
                    // его.
                    const double w = 1.0 - f;
                    A *= w;
                    C *= w;
                    B = w * B + f;
                }
            }
            if (m == 1) {
                // Исключаем u_0 с помощью нижнего ГУ Леонтовича. Коэффициент
                // при u_0 запоминаем: он же умножает поперечную поправку γ
                // в правой части (см. solveZLine). Для непрозрачной маски
                // значение у земли ослаблено долей w0 вне объекта:
                // u_0 = w0·(α·u_1 + β·u_2 + γ).
                const double w0 = objectHere ? 1.0 - static_cast<double>(objectMask[row]) : 1.0;
                A *= w0;
                AcoefBC[static_cast<size_t>(j)] = A;
                B += A * alphaBC[static_cast<size_t>(j)];
                C += A * betaBC[static_cast<size_t>(j)];
                A = Complex(0.0, 0.0);
            }
            if (m == nz - 2)
                C = Complex(0.0, 0.0); // u_{nz-1} = 0

            const Complex denom = B - A * cpPrev;
            cpZ[idx] = C / denom;
            invZ[idx] = Complex(1.0, 0.0) / denom;
            AcoefZ[idx] = A;
            cpPrev = cpZ[idx];
        }
    }

    // Коэффициенты прогонки для линий Y. У растянутой координаты
    // поддиагональ и наддиагональ различаются (профиль PML несимметричен
    // относительно узла), поэтому прогонка хранит их отдельно.
    std::vector<Complex>& cpY = scratch.cpY;
    std::vector<Complex>& invY = scratch.invY;
    std::vector<Complex>& AySub = scratch.AySub;
    std::vector<Complex>& AySup = scratch.AySup;
    for (int j = 1; j < ny - 1; ++j) {
        const Complex invSy2 = pml.y.invS2[static_cast<size_t>(j)];
        const Complex gy = pml.y.g[static_cast<size_t>(j)];
        AySub[static_cast<size_t>(j)] = -a * (invSy2 * invDy2 + gy);
        AySup[static_cast<size_t>(j)] = -a * (invSy2 * invDy2 - gy);
    }
#pragma omp parallel for schedule(static) num_threads(workers)
    for (int m = 1; m < nz - 1; ++m) {
        Complex cpPrev(0.0, 0.0);
        for (int j = 1; j < ny - 1; ++j) {
            const double hxv = hx[j];
            const double hyv = hy[j];
            const double oneHy2 = 1.0 + hyv * hyv;
            // При спектральном наклоне член уходит из прогонки в отдельный шаг.
            const double axv = cfg.spectralSlope ? 0.0 : dx * hxv / (4.0 * dz);
            const Complex invSy2 = pml.y.invS2[static_cast<size_t>(j)];
            const Complex invSz = pml.z.invSAt(j, m);
            const Complex invSz2 = pml.z.invS2At(j, m);
            const Complex D = -2.0 * invSy2 * invDy2 - 2.0 * oneHy2 * invSz2 * invDz2;
            const Complex aD = a * D;
            const size_t idx = static_cast<size_t>(j) * nz + m;

            Complex diagX(0.0, 0.0);
            if (hxv > 0.0)
                diagX = 2.0 * axv * invSz;
            else if (hxv < 0.0)
                diagX = -2.0 * axv * invSz;

            Complex B = 1.0 - aD + diagX + Complex(0.0, -beta * curve * m * dz);
            Complex Asub = AySub[static_cast<size_t>(j)];
            Complex Asup = AySup[static_cast<size_t>(j)];
            if (objectHere) {
                B -= objectV[idx];
                const double f = static_cast<double>(objectMask[idx]);
                if (f > 0.0) {
                    const double w = 1.0 - f;
                    Asub *= w;
                    Asup *= w;
                    B = w * B + f;
                }
            }
            const Complex denom = B - Asub * cpPrev;
            cpY[idx] = Asup / denom;
            invY[idx] = Complex(1.0, 0.0) / denom;
            cpPrev = cpY[idx];
        }
    }
    prof.coef += since(tCoef);

    // Диэлектрический объект: стационарный Line-SOR теряет устойчивость на
    // положительном Re(n²−1) (объёмный член даёт положительную обратную
    // связь в диагонали CN). Решаем точную CN-систему BiCGSTAB с
    // геометрическим multigrid-предобусловливателем: V-цикл на грубых сетках
    // забирает и жёсткость dx/h², и потенциал объекта.
    if (objectHere && hasDielectricObject) {
        const auto tMg = Clock::now();
        if (!scratch.mg)
            scratch.mg = std::make_shared<MgWorkspace>();
        bool mgConverged = false;
        long mgIters = 0;
        double mgMaxAbs = 0.0;
        scratch.mg->solveDielectricStep(cfg, k0, dx, hx, hy, hyy, pml, eta, u, un, objectV,
                                        objectMask, hasDielectricObject, hasOpaqueObject, scratch,
                                        scratch.maxWorkers, mgMaxAbs, mgConverged, mgIters, pause,
                                        cancel);
        maxFieldAbs = mgMaxAbs;
        prof.iters += mgIters;
        prof.yPass += since(tMg);
        converged = mgConverged;
        return static_cast<int>(mgIters);
    }

    // Рабочие буферы прогонок — свои у каждого потока, иначе параллельные
    // линии затирали бы друг другу правые части и решения. Буферы
    // переиспользуются между шагами.
    std::vector<std::vector<Complex>>& dpBuf = scratch.dpBuf;
    std::vector<std::vector<Complex>>& lineBuf = scratch.lineBuf;
    std::vector<std::vector<Complex>>& dpYBuf = scratch.dpYBuf;
    std::vector<std::vector<Complex>>& lineYBuf = scratch.lineYBuf;

    // Максимумы невязки и поля по одной линии; объединяются после прохода.
    struct LineStats {
        double delta2 = 0.0;
        double val2 = 0.0;
    };

    int iter = 0;
    double fieldAbsMax = 0.0;
    // Поправка и признак её роста: расходящуюся итерацию нет смысла гонять до
    // лимита, по ней шаг всё равно будет дробиться.
    double prevDelta2 = 0.0;
    int growthRun = 0;
    for (; iter < cfg.sorMaxIter; ++iter) {
        // Пауза проверяется на границе итерации: все потоки проходят её
        // вместе, вне параллельных проходов, поэтому поле не меняется, пока
        // счёт стоит. На типичной сетке задержка реакции — доли секунды.
        // Отмена проверяется здесь же: иначе на паузе пришлось бы ждать, пока
        // истекут все итерации шага, которые всё равно не будут приняты.
        if (cancel && cancel->load(std::memory_order_relaxed))
            break;
        if (!waitWhilePaused(pause, cancel))
            break;
        // Смена числа потоков применяется к следующей итерации: все потоки
        // предыдущей уже прошли барьер, поле согласовано.
        workers = currentWorkers();
        double maxDelta2 = 0.0;
        double maxVal2 = 0.0;

        const auto tZPass = Clock::now();

        // --- Проход по линиям Z (неявно по Z). ---
        // Тело одной линии вынесено в лямбду. Последовательный режим идёт по
        // строкам сверху вниз, как раньше. Параллельный — красно-чёрными
        // полупроходами: строка j связана только с j±1 (противоположная
        // чётность), поэтому строки одной чётности независимы. Результат от
        // числа потоков не зависит: каждая линия считает свои данные, а
        // соседи берутся из непересекающегося набора.
        auto solveZLine = [&](int j, std::vector<Complex>& dp,
                              std::vector<Complex>& line) -> LineStats {
            LineStats stats;
            const double hxv = hx[j];
            const double hyv = hy[j];
            const double hyyv = hyy[j];
            const double oneHy2 = 1.0 + hyv * hyv;
            // Смешанная производная ∂²/∂y∂z (см. SolverConfig::mixedSlope).
            const double mixedOn = cfg.mixedSlope ? 1.0 : 0.0;
            // При спектральном наклоне член уходит из прогонки в отдельный шаг.
            const double axv = cfg.spectralSlope ? 0.0 : dx * hxv / (4.0 * dz);
            const Complex invSy = pml.y.invS[static_cast<size_t>(j)];
            const Complex invSy2 = pml.y.invS2[static_cast<size_t>(j)];
            const Complex gy = pml.y.g[static_cast<size_t>(j)];
            const size_t row = static_cast<size_t>(j) * nz;
            const Complex* zinS = pml.z.invSrow(j);
            const Complex* zinS2 = pml.z.invS2row(j);
            const Complex* zg = pml.z.grow(j);

            dp[0] = Complex(0.0, 0.0);

            // Поперечная поправка к u₀ (см. ниже, в правой части m = 1).
            // Производную по y берём с предыдущего шага по X, поэтому в
            // пределах одной итерации это постоянная γ.
            const Complex gammaTrans =
                gammaBC[static_cast<size_t>(j)] * (u[row + nz] - u[row - nz]);

            // Прямой ход прогонки для m = 1 .. nz-2.
            for (int m = 1; m <= nz - 2; ++m) {
                const size_t idx = row + m;
                const Complex invSz = zinS[m];
                const Complex invSz2 = zinS2[m];
                const Complex gz = zg[m];

                const Complex D = -2.0 * invSy2 * invDy2 - 2.0 * oneHy2 * invSz2 * invDz2;
                const Complex aD = a * D;

                // Вклад соседних строк и смешанной производной — с текущей итерации.
                const Complex yNew = invSy2 * (un[idx + nz] + un[idx - nz]) * invDy2 -
                                     gy * (un[idx + nz] - un[idx - nz]) -
                                     mixedOn * pml.z.mixedWeightAt(j, m) * 2.0 * hyv *
                                         (un[idx + nz + 1] - un[idx + nz - 1] - un[idx - nz + 1] +
                                          un[idx - nz - 1]) *
                                         inv4Dydz * invSy * invSz;

                const Complex oCurr =
                    invSy2 * (u[idx + nz] + u[idx - nz]) * invDy2 -
                    gy * (u[idx + nz] - u[idx - nz]) +
                    oneHy2 * (invSz2 * (u[idx + 1] + u[idx - 1]) * invDz2 -
                              gz * (u[idx + 1] - u[idx - 1])) -
                    mixedOn * pml.z.mixedWeightAt(j, m) * 2.0 * hyv *
                        (u[idx + nz + 1] - u[idx + nz - 1] - u[idx - nz + 1] + u[idx - nz - 1]) *
                        inv4Dydz * invSy * invSz -
                    hyyv * (u[idx + 1] - u[idx - 1]) * inv2Dz * invSz;

                Complex explX(0.0, 0.0);
                if (hxv > 0.0)
                    explX = 2.0 * axv * invSz * (u[idx + 1] - u[idx]);
                else if (hxv < 0.0)
                    explX = 2.0 * axv * invSz * (u[idx] - u[idx - 1]);

                Complex rhs = u[idx] * (Complex(1.0, beta * curve * m * dz) + aD) + a * oCurr +
                              a * yNew + explX;
                if (objectHere) {
                    rhs += objectV[idx] * u[idx];
                    const double f = static_cast<double>(objectMask[idx]);
                    if (f > 0.0)
                        rhs *= 1.0 - f;
                }
                // Поперечная поправка к u₀: u₀ = α·u₁ + β·u₂ + γ, поэтому при
                // подстановке в уравнение m = 1 (A·u₀ + … = rhs) в правую
                // часть уходит −A·γ. Та же γ добавляется к граничному
                // значению u₀ в обратном ходе; иначе уравнение m = 1 и
                // граничная строка противоречат друг другу и SOR перестаёт
                // сходиться (проверено: при любом hy ≠ 0 шаг упирался в лимит
                // итераций).
                const Complex rhsBC =
                    (m == 1) ? -AcoefBC[static_cast<size_t>(j)] * gammaTrans : Complex(0.0, 0.0);

                const Complex A = AcoefZ[idx];
                dp[static_cast<size_t>(m)] =
                    (rhs + rhsBC - A * dp[static_cast<size_t>(m - 1)]) * invZ[idx];
            }

            // Обратный ход.
            line[static_cast<size_t>(nz - 2)] = dp[static_cast<size_t>(nz - 2)];
            for (int m = nz - 3; m >= 1; --m)
                line[static_cast<size_t>(m)] =
                    dp[static_cast<size_t>(m)] -
                    cpZ[row + static_cast<size_t>(m)] * line[static_cast<size_t>(m + 1)];
            line[0] = alphaBC[static_cast<size_t>(j)] * line[1] +
                      betaBC[static_cast<size_t>(j)] * line[2] + gammaTrans;
            if (objectHere) {
                const double f = static_cast<double>(objectMask[row]);
                if (f > 0.0)
                    line[0] *= 1.0 - f;
            }
            line[static_cast<size_t>(nz - 1)] = Complex(0.0, 0.0);

            // Релаксация вдоль линии.
            for (int m = 0; m < nz; ++m) {
                const size_t idx = row + m;
                const Complex delta = line[static_cast<size_t>(m)] - un[idx];
                un[idx] += omega * delta;

                const double delta2 = std::norm(delta);
                const double val2 = std::norm(un[idx]);
                if (!std::isfinite(delta2))
                    stats.delta2 = std::numeric_limits<double>::infinity();
                else
                    stats.delta2 = std::max(stats.delta2, delta2);
                if (!std::isfinite(val2))
                    stats.val2 = std::numeric_limits<double>::infinity();
                else
                    stats.val2 = std::max(stats.val2, val2);
            }
            return stats;
        };

        if (workers == 1) {
            auto& dp = dpBuf[0];
            auto& line = lineBuf[0];
            for (int j = 1; j < ny - 1; ++j) {
                const LineStats s = solveZLine(j, dp, line);
                maxDelta2 = std::max(maxDelta2, s.delta2);
                maxVal2 = std::max(maxVal2, s.val2);
            }
        } else {
            for (int color = 0; color < 2; ++color) {
#pragma omp parallel for schedule(static) num_threads(workers) reduction(max : maxDelta2) \
    reduction(max : maxVal2)
                for (int j = 1 + color; j < ny - 1; j += 2) {
                    const size_t tid = static_cast<size_t>(workerIndex());
                    const LineStats s = solveZLine(j, dpBuf[tid], lineBuf[tid]);
                    maxDelta2 = std::max(maxDelta2, s.delta2);
                    maxVal2 = std::max(maxVal2, s.val2);
                }
            }
        }

        prof.zPass += since(tZPass);
        const auto tYPass = Clock::now();

        // --- Симметричный проход по линиям Y (неявно по Y). ---
        // То же самое по столбцам m: столбец связан только с m±1. В
        // последовательном режиме порядок прежний, в параллельном — две
        // чётности по половине столбцов.
        auto solveYLine = [&](int m, std::vector<Complex>& dpY,
                              std::vector<Complex>& lineY) -> LineStats {
            LineStats stats;
            dpY[0] = Complex(0.0, 0.0);

            for (int j = 1; j < ny - 1; ++j) {
                const double hxv = hx[j];
                const double hyv = hy[j];
                const double hyyv = hyy[j];
                const double oneHy2 = 1.0 + hyv * hyv;
                // Смешанная производная ∂²/∂y∂z (см. SolverConfig::mixedSlope).
                const double mixedOn = cfg.mixedSlope ? 1.0 : 0.0;
                // При спектральном наклоне член уходит из прогонки в отдельный шаг.
                const double axv = cfg.spectralSlope ? 0.0 : dx * hxv / (4.0 * dz);
                const Complex invSy = pml.y.invS[static_cast<size_t>(j)];
                const Complex invSy2 = pml.y.invS2[static_cast<size_t>(j)];
                const Complex gy = pml.y.g[static_cast<size_t>(j)];
                const Complex invSz = pml.z.invSAt(j, m);
                const Complex invSz2 = pml.z.invS2At(j, m);
                const Complex gz = pml.z.gAt(j, m);
                const Complex D = -2.0 * invSy2 * invDy2 - 2.0 * oneHy2 * invSz2 * invDz2;
                const Complex aD = a * D;
                const size_t idx = static_cast<size_t>(j) * nz + m;

                const Complex oCurr =
                    invSy2 * (u[idx + nz] + u[idx - nz]) * invDy2 -
                    gy * (u[idx + nz] - u[idx - nz]) +
                    oneHy2 * (invSz2 * (u[idx + 1] + u[idx - 1]) * invDz2 -
                              gz * (u[idx + 1] - u[idx - 1])) -
                    mixedOn * pml.z.mixedWeightAt(j, m) * 2.0 * hyv *
                        (u[idx + nz + 1] - u[idx + nz - 1] - u[idx - nz + 1] + u[idx - nz - 1]) *
                        inv4Dydz * invSy * invSz -
                    hyyv * (u[idx + 1] - u[idx - 1]) * inv2Dz * invSz;

                Complex oNextZc = oneHy2 * (invSz2 * (un[idx + 1] + un[idx - 1]) * invDz2 -
                                            gz * (un[idx + 1] - un[idx - 1])) -
                                  mixedOn * pml.z.mixedWeightAt(j, m) * 2.0 * hyv *
                                      (un[idx + nz + 1] - un[idx + nz - 1] - un[idx - nz + 1] +
                                       un[idx - nz - 1]) *
                                      inv4Dydz * invSy * invSz -
                                  hyyv * (un[idx + 1] - un[idx - 1]) * inv2Dz * invSz;

                if (!cfg.spectralSlope) {
                    if (hxv > 0.0)
                        oNextZc += Complex(0.0, -2.0 * k0 * hxv / dz) * invSz * un[idx + 1];
                    else if (hxv < 0.0)
                        oNextZc += Complex(0.0, 2.0 * k0 * hxv / dz) * invSz * un[idx - 1];
                }

                Complex explX(0.0, 0.0);
                if (hxv > 0.0)
                    explX = 2.0 * axv * invSz * (u[idx + 1] - u[idx]);
                else if (hxv < 0.0)
                    explX = 2.0 * axv * invSz * (u[idx] - u[idx - 1]);

                const double w = objectHere ? 1.0 - static_cast<double>(objectMask[idx]) : 1.0;
                Complex rhs = u[idx] * (Complex(1.0, beta * curve * m * dz) + aD) + a * oCurr +
                              a * oNextZc + explX;
                if (objectHere) {
                    rhs += objectV[idx] * u[idx];
                    rhs *= w;
                }

                dpY[static_cast<size_t>(j)] =
                    (rhs - AySub[static_cast<size_t>(j)] * w * dpY[static_cast<size_t>(j - 1)]) *
                    invY[idx];
            }

            lineY[static_cast<size_t>(ny - 2)] = dpY[static_cast<size_t>(ny - 2)];
            for (int j = ny - 3; j >= 1; --j)
                lineY[static_cast<size_t>(j)] =
                    dpY[static_cast<size_t>(j)] -
                    cpY[static_cast<size_t>(j) * nz + m] * lineY[static_cast<size_t>(j + 1)];
            lineY[0] = Complex(0.0, 0.0);
            lineY[static_cast<size_t>(ny - 1)] = Complex(0.0, 0.0);

            for (int j = 1; j < ny - 1; ++j) {
                const size_t idx = static_cast<size_t>(j) * nz + m;
                const Complex delta = lineY[static_cast<size_t>(j)] - un[idx];
                un[idx] += omega * delta;

                const double delta2 = std::norm(delta);
                const double val2 = std::norm(un[idx]);
                if (!std::isfinite(delta2))
                    stats.delta2 = std::numeric_limits<double>::infinity();
                else
                    stats.delta2 = std::max(stats.delta2, delta2);
                if (!std::isfinite(val2))
                    stats.val2 = std::numeric_limits<double>::infinity();
                else
                    stats.val2 = std::max(stats.val2, val2);
            }
            return stats;
        };

        if (workers == 1) {
            auto& dpY = dpYBuf[0];
            auto& lineY = lineYBuf[0];
            for (int m = 1; m < nz - 1; ++m) {
                const LineStats s = solveYLine(m, dpY, lineY);
                maxDelta2 = std::max(maxDelta2, s.delta2);
                maxVal2 = std::max(maxVal2, s.val2);
            }
        } else {
            for (int color = 0; color < 2; ++color) {
#pragma omp parallel for schedule(static) num_threads(workers) reduction(max : maxDelta2) \
    reduction(max : maxVal2)
                for (int m = 1 + color; m < nz - 1; m += 2) {
                    const size_t tid = static_cast<size_t>(workerIndex());
                    const LineStats s = solveYLine(m, dpYBuf[tid], lineYBuf[tid]);
                    maxDelta2 = std::max(maxDelta2, s.delta2);
                    maxVal2 = std::max(maxVal2, s.val2);
                }
            }
        }

        prof.yPass += since(tYPass);
        const auto tEdges = Clock::now();

        // Жёсткие нули на внешних краях.
        for (int m = 0; m < nz; ++m) {
            un[m] = Complex(0.0, 0.0);
            un[static_cast<size_t>(ny - 1) * nz + m] = Complex(0.0, 0.0);
        }
        for (int j = 0; j < ny; ++j)
            un[static_cast<size_t>(j) * nz + (nz - 1)] = Complex(0.0, 0.0);
        prof.edges += since(tEdges);

        // Для контроля шага берём максимум последней итерации, а не по всем
        // итерациям: транзиентный выброс в ранней итерации не должен отвергать
        // шаг, который затем сошёлся.
        fieldAbsMax = std::sqrt(maxVal2);
        // Рост поправки пять итераций подряд — признак расходимости.
        if (!std::isfinite(maxDelta2) || maxDelta2 > 4.0 * prevDelta2) {
            if (++growthRun >= 5)
                break;
        } else {
            growthRun = 0;
        }
        prevDelta2 = maxDelta2;
        if (std::isfinite(maxDelta2) && maxDelta2 <= tol2 * scale2) {
            ++iter;
            converged = true;
            break;
        }
    }
    maxFieldAbs = fieldAbsMax;
    prof.iters += iter;
    return iter;
}

} // namespace detail

} // namespace pwe
