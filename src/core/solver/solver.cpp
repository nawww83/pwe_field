#include "solver.hpp"

#include "fft2.hpp"
#include "logging.hpp"
#include "solver_grid.hpp"
#include "solver_internal.hpp"
#include "solver_slice.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace pwe {
namespace {

using detail::describeFieldPeak;
using detail::GridBlock;
using detail::resampleGridField;
using detail::SliceBuilder;
using detail::zeroFieldEdges;

const char* terrainKindKey(TerrainKind kind)
{
    switch (kind) {
    case TerrainKind::Flat:
        return "flat";
    case TerrainKind::Sinusoid:
        return "sinusoid";
    case TerrainKind::GaussianHill:
        return "hill";
    case TerrainKind::Rough:
        return "rough";
    case TerrainKind::Sea:
        return "sea";
    case TerrainKind::Wedge:
        return "wedge";
    case TerrainKind::GaussianBump:
        return "bump";
    case TerrainKind::Pyramid:
        return "pyramid";
    case TerrainKind::RidgeAngle:
        return "ridge";
    case TerrainKind::Sinusoid2D:
        return "sinusoid2d";
    case TerrainKind::Plane:
        return "plane";
    case TerrainKind::HeightFile:
        return "file";
    }
    return "?";
}

} // namespace

namespace detail {

Complex groundImpedance(const SolverConfig& cfg)
{
    // Наша конвенция — e^{−iωt}, огибающая e^{+ik0x}. В ней условие
    // Леонтовича имеет вид ∂u/∂n = −i·k0·η·u (см. docs/model.md, §5.8).
    // Для горизонтальной поляризации (s-волна) η = √(ε−1); для
    // вертикальной (p-волна) в параксиальном пределе
    // η = √(ε−1)/ε = √n2/ε — это предел точного q_g/ε при малых углах
    // скольжения, где q_g ≈ k0·√(ε−1). Прежняя формула 1/√n2 давала
    // √(ε−1)/ε, умноженное на ε/(ε−1): на ε = 15 ошибка ~7 %, на ε = 5 —
    // 25 %, на ε = 2 — вдвое.
    const double omega = 2.0 * kPi * cfg.frequencyHz;
    const Complex epsG(cfg.epsR, cfg.sigma / (omega * kEps0));
    const Complex n2 = epsG - 1.0;
    if (std::abs(n2) < 1.0e-12)
        throw std::invalid_argument("Недопустимые параметры почвы (eps_r слишком близко к 1)");
    return (cfg.polarization == Polarization::Horizontal) ? std::sqrt(n2) : std::sqrt(n2) / epsG;
}

} // namespace detail

using namespace detail;

namespace {

// Слой источников отражённого прохода: разреженное поле на базовой сетке,
// которое добавляется к полю следующего прохода в локальной координате
// injectS (локальная координата следующего прохода: для обратного — xMax − x,
// для прямого — x). Источник рождается на границе объекта, поэтому после
// понижения сетки ненулевых точек остаются сотни, а не ny·nz: плотный массив
// на каждый шаг марша внутри крупного объекта (тоннель под углом, МКД) давал
// гигабайты памяти уже на первом проходе.
struct SourceLayer {
    double injectS = 0.0;
    std::vector<std::pair<size_t, Complex>> entries;
};

} // namespace

SolverResult PweSolver::run(const SolverConfig& cfgIn, const std::atomic_bool* cancel,
                            const ProgressFn& progress, const LiveFn& live,
                            const std::atomic_bool* pause, std::atomic<double>* currentX,
                            const ProgressInfoFn& progressInfo) const
{
    SolverResult res;
    const auto tStart = std::chrono::steady_clock::now();
    const auto publishX = [&](double xPhys) {
        if (currentX)
            currentX->store(xPhys, std::memory_order_relaxed);
    };

    Profile prof;
    prof.on = (std::getenv("PWE_PROFILE") != nullptr);

    // Рабочая копия: автонастройка PML подменяет только её поля, исходный
    // конфиг остаётся неизменным.
    SolverConfig cfg = cfgIn;

    try {
        SolverConfig validationCfg = cfgIn;
        if (validationCfg.autoPml)
            validationCfg.pmlWidth = 0;
        validate(validationCfg);

        PmlAutoResult pmlInfo;
        if (cfg.autoPml) {
            pmlInfo = tunePml(cfg);
            cfg.pmlWidth = pmlInfo.width;
            cfg.pmlStrength = pmlInfo.strength;
            cfg.cornerPml = pmlInfo.corner;
            cfg.cropMargin = pmlInfo.cropMargin;
        } else {
            pmlInfo.enabled = false;
            pmlInfo.width = cfg.pmlWidth;
            pmlInfo.strength = cfg.pmlStrength;
            pmlInfo.corner = cfg.cornerPml;
            pmlInfo.cropMargin = (cfg.cropMargin >= 0) ? cfg.cropMargin : cfg.pmlWidth;
        }
        res.pml = pmlInfo;
        validate(cfg);

        // Геометрия крупных объектов привязана к рельефу в их центрах, поэтому
        // готовится один раз перед маршем (см. src/core/object.cpp).
        std::vector<ObjectGeometry> objects;
        for (const ObjectConfig& oc : enabledObjectConfigs(cfg)) {
            ObjectGeometry g = prepareObject(oc, cfg.terrain, cfg.frequencyHz);
            if (g.enabled)
                objects.push_back(g);
        }
        const bool hasObjects = !objects.empty();

        // План авто-уточнения поперечной сетки внутри объектов (если оно
        // требуется и помещается в пределы памяти).
        const ObjectRefinement refinePlan = planObjectRefinement(cfg, objects);

        const int ny = cfg.grid.ny;
        const int nz = cfg.grid.nz;
        const double dy = cfg.grid.dy;
        const double dz = cfg.grid.dz;
        // Число потоков может меняться на ходу: liveThreads читается заново
        // перед каждым параллельным участком. res.threads — стартовое
        // значение для журнала и калибровки оценки времени.
        const auto liveWorkers = [&]() {
            return liveWorkerCount(cfg, ny, nz);
        };
        res.threads = liveWorkers();

        // Авторежим на гибридном CPU: привязываем потоки решателя к быстрым
        // ядрам. Явно заданные threads или OMP_NUM_THREADS не трогаем — там
        // размещением распоряжается пользователь.
        const CpuTopology& topo = cpuTopology();
        const bool autoThreads = cfg.threads <= 0 && std::getenv("OMP_NUM_THREADS") == nullptr;
        const bool bindFast =
            autoThreads && topo.hybrid && res.threads <= static_cast<int>(topo.fastCpus.size());
        const FastCoreAffinity affinity(bindFast ? &topo.fastCpus : nullptr);

        const double k0 = 2.0 * kPi * cfg.frequencyHz / kSpeedOfLight;
        GridConfig grid = cfg.grid;
        grid.k0 = k0;
        res.wavelength = 2.0 * kPi / k0;

        {
            // Всё, что определяет прогон: по журналу после долгого расчёта
            // видно, на какой сетке и с каким рельефом он шёл, и можно
            // отличить перезапуск от нового запуска.
            std::ostringstream os;
            os << "Решатель: старт; сетка " << ny << "×" << nz << ", dy=" << dy << " м, dz=" << dz
               << " м, dx=" << cfg.dx << " м, xMax=" << cfg.xMax << " м, λ=" << res.wavelength
               << " м, рельеф=" << terrainKindKey(cfg.terrain.kind)
               << " (A=" << cfg.terrain.amplitude << ", cx=" << cfg.terrain.hillCenterX
               << ", cy=" << cfg.terrain.hillCenterY << ", wx=" << cfg.terrain.hillWidthX
               << ", wy=" << cfg.terrain.hillWidth;
            if (cfg.terrain.kind == TerrainKind::Wedge)
                os << ", top=" << cfg.terrain.wedgeTopHalf << ", base=" << cfg.terrain.wedgeBaseHalf
                   << ", angle=" << cfg.terrain.wedgeAngleDeg << ", R=" << cfg.terrain.roundRadius;
            if (cfg.terrain.kind == TerrainKind::Pyramid)
                os << ", topFraction=" << cfg.terrain.pyramidTopFraction
                   << ", R=" << cfg.terrain.roundRadius;
            if (cfg.terrain.kind == TerrainKind::Sea)
                os << ", L=" << cfg.terrain.period << ", dir=" << cfg.terrain.seaDirectionDeg
                   << ", spread=" << cfg.terrain.seaSpreadDeg << ", modes=" << cfg.terrain.seaModes;
            os << "), PML=" << res.pml.width << (res.pml.enabled ? " (авто)" : "")
               << ", потоков=" << res.threads << ", срезов=" << cfg.sliceRanges.size()
               << ", wideAngle=" << (cfg.wideAngle ? 1 : 0)
               << ", spectralSlope=" << (cfg.spectralSlope ? 1 : 0)
               << ", exactReference=" << (cfg.exactReference ? 1 : 0);
            if (hasObjects) {
                os << ", объектов=" << objects.size();
                for (size_t oi = 0; oi < objects.size(); ++oi) {
                    const ObjectGeometry& object = objects[oi];
                    const char* shapeName =
                        object.shape == ObjectShape::Sphere
                            ? "сфера"
                            : (object.shape == ObjectShape::Tunnel
                                   ? "тоннель"
                                   : (object.shape == ObjectShape::Tower ? "МКД свечка"
                                                                         : "параллелепипед"));
                    os << (oi == 0 ? ": " : "; ") << shapeName
                       << (object.opaque ? " (непрозрачный)" : "") << ", центр=(" << object.centerX
                       << ", " << object.centerY << "), zBase=" << object.zBase;
                    if (object.terrainFoundation)
                        os << " (фундамент по рельефу)";
                    if (object.shape == ObjectShape::Sphere)
                        os << ", R=" << object.radius;
                    else if (object.shape == ObjectShape::Tunnel)
                        os << ", L=" << object.tunnelLength << ", ширина арки=" << object.archWidth
                           << ", высота=" << object.tunnelHeight
                           << ", высота арки=" << object.archHeight
                           << ", толщина стен=" << object.wallThickness;
                    else if (object.shape == ObjectShape::Tower)
                        os << ", этажей=" << object.floors
                           << ", высота потолка=" << object.ceilingHeight
                           << ", толщина стен/перекрытий=" << object.wallThickness
                           << ", высота=" << (2.0 * object.halfZ)
                           << ", оконных стен=" << object.windowWalls
                           << ", остекление=" << object.glazing;
                    else
                        os << ", размеры=" << (2.0 * object.halfX) << "×" << (2.0 * object.halfY)
                           << "×" << (2.0 * object.halfZ);
                    if (!object.opaque)
                        os << ", epsR=" << object.epsR << ", sigma=" << object.sigma;
                }
                if (refinePlan.active)
                    os << ", автоуточнение сетки в объектах=×" << refinePlan.scale << " (сетка "
                       << (ny * refinePlan.scale) << "×" << (nz * refinePlan.scale)
                       << ", dy=" << (dy / refinePlan.scale) << " м, dz=" << (dz / refinePlan.scale)
                       << " м)";
                else if (refinePlan.limited)
                    os << ", автоуточнение сетки ограничено (нужно ×" << refinePlan.requiredScale
                       << ")";
            }
            pwe::logging::event(os.str());
        }

        const auto tSource = Clock::now();
        Fft2D fft(std::max(ny, nz), res.threads);

        // Физическая высота источника: антенна задана над рельефом в точке
        // (x0, 0), поэтому её фазовый центр стоит на h(x0,0) + h_a, а не на
        // h_a. Опорное (свободное) поле должно строиться для того же
        // источника: иначе на плоской террасе постоянной высоты F показывал бы
        // десятки дБ ложного ослабления, хотя поле в координатах z' от
        // постоянного подъёма поверхности не зависит вовсе. Учитываем это
        // вертикальным сдвигом спектра опорного поля на sourceTerrainH.
        const double sourceTerrainH = sampleTerrain(cfg.terrain, cfg.x0, 0.0).h;
        if (sourceTerrainH < -1.0e-9)
            throw std::invalid_argument("Рельеф h(x,y) должен быть неотрицательным");

        // Рельеф в плоскости источника: апертура физически горизонтальна, а
        // z' = z − h(x0,y) следует за землёй. Поэтому в координатах z' центр
        // апертуры в колонке y стоит на h_a + h(x0,0) − h(x0,y) — на столько
        // и сдвигаем колонку. При плоском рельефе сдвиг нулевой.
        std::vector<double> sourceShift(static_cast<size_t>(ny), 0.0);
        for (int j = 0; j < ny; ++j) {
            const double y = (j - ny / 2) * dy;
            sourceShift[static_cast<size_t>(j)] =
                sourceTerrainH - sampleTerrain(cfg.terrain, cfg.x0, y).h;
        }
        const SourceField source = buildSource(cfg.antenna, grid, cfg.pmlWidth, fft, &sourceShift);

        // Опорное поле считается аналитически по угловому спектру источника
        // (обратное БПФ), а БПФ периодично. На дальней границе луч уже шире
        // области: у демо на 180 м полуширина по Y ≈ 19 м при области 25.6 м.
        // Тогда периодические «копии» луча (на 25.6 м в стороне) складываются
        // с основным лучом и дают интерференционные полосы с периодом
        // λ·x/L ≈ 2 м и амплитудой до ±10 дБ. В F это выглядело как
        // положительные выбросы +20…+30 дБ у нижней границы и у краёв, где
        // опорное поле слабое. Поэтому опорное поле строим на сетке вдвое
        // больше по каждой оси: копии уходят на 2L, где луч уже < −60 дБ.
        const int refNy = 2 * ny;
        const int refNz = 2 * nz;
        GridConfig refGrid = grid;
        refGrid.ny = refNy;
        refGrid.nz = refNz;
        Fft2D refFft(std::max(refNy, refNz), res.threads);
        // Храним только спектр: само стартовое поле на увеличенной сетке
        // (ещё одна копия 4·Ny·Nz) больше не нужно и зря занимало бы память.
        std::vector<Complex> refSpectrum;
        {
            SourceField refSource = buildSource(cfg.antenna, refGrid, cfg.pmlWidth, refFft);
            refSpectrum = std::move(refSource.spectrum);
        }
        prof.source += since(tSource);

        const auto tSetup = Clock::now();

        // Поперечные волновые числа для опорного (свободного) поля —
        // на увеличенной сетке.
        const double refDky = 2.0 * kPi / (static_cast<double>(refNy) * dy);
        const double refDkz = 2.0 * kPi / (static_cast<double>(refNz) * dz);
        std::vector<double> refKPerp2(static_cast<size_t>(refNy) * refNz, 0.0);
        for (int j = 0; j < refNy; ++j) {
            const int jj = (j < refNy / 2) ? j : j - refNy;
            const double ky = jj * refDky;
            for (int m = 0; m < refNz; ++m) {
                const int mm = (m < refNz / 2) ? m : m - refNz;
                const double kz = mm * refDkz;
                refKPerp2[static_cast<size_t>(j) * refNz + m] = ky * ky + kz * kz;
            }
        }

        res.objectRefineFactor = refinePlan.scale;
        res.objectRefineLimited = refinePlan.limited;

        // Комплексный импеданс почвы для условия Леонтовича (см.
        // detail::groundImpedance и docs/model.md, §5.8).
        const Complex eta = groundImpedance(cfg);

        // Базовый блок — сетка, выбранная пользователем/авто-сеткой (она не
        // зависит от объекта). Уточнённый блок строится по плану и живёт
        // только пока марш находится в диапазоне x объекта.
        bool anyOpaque = false;
        bool anyDielectric = false;
        for (const ObjectGeometry& object : objects) {
            if (object.opaque)
                anyOpaque = true;
            else
                anyDielectric = true;
        }
        GridBlock baseBlock;
        baseBlock.setup(cfg, 1, anyOpaque, anyDielectric, k0);
        GridBlock fineBlock;
        if (refinePlan.active)
            fineBlock.setup(cfg, refinePlan.scale, anyOpaque, anyDielectric, k0);

        // Эффективное число проходов: без объектов отражений нет, поэтому
        // остаётся только прямой проход. При нескольких объектах каждый
        // может задать своё число проходов — берём максимальное, а участие
        // конкретного объекта в источнике следующего прохода проверяется по
        // его reflectionPasses. Значение 0 включает авто-режим: проходы
        // чередуются до сходимости, но не более kAutoReflectionMaxPasses.
        bool autoPasses = false;
        int requestedPasses = 1;
        for (const ObjectGeometry& object : objects) {
            if (object.reflectionPasses == kReflectionPassesAuto) {
                autoPasses = true;
                requestedPasses = std::max(requestedPasses, kAutoReflectionMaxPasses);
            } else if (object.reflectionPasses > requestedPasses) {
                requestedPasses = std::min(object.reflectionPasses, kReflectionManualMaxPasses);
            }
        }
        const bool multiPass = requestedPasses > 1;
        // Участвует ли объект в сборе источников на проходе passIndex (для
        // следующего прохода passIndex+1). В ручном режиме — пока
        // passIndex < reflectionPasses, в авто — до верхнего предела.
        auto objectNeedsPass = [](const ObjectGeometry& o, int passIndex) {
            if (!o.enabled)
                return false;
            if (o.reflectionPasses == kReflectionPassesAuto)
                return passIndex < kAutoReflectionMaxPasses;
            return passIndex < o.reflectionPasses;
        };
        // Широкоугольная фазовая поправка к источникам отражённых проходов
        // (§ 9.1): поле в точке границы внутри шага берётся не в узле шага, а
        // переносится на расстояние от узла до подслоя. При выключенной
        // широкоугольной коррекции (или для отладки) расчёт остаётся прежним.
        const bool wideReflectCorr =
            cfg.wideAngle && std::getenv("PWE_NO_WIDE_REFLECT_CORR") == nullptr;

        // Есть ли тройной проход: у одиночной выпуклой фигуры обратная волна
        // встречает грань с n_x > 0 только у повёрнутого параллелепипеда.
        // С несколькими объектами такая грань есть и у объекта, стоящего
        // впереди другого (между отражающими объектами и источником).
        auto objectPairAllowsPass3 = [&]() {
            for (size_t a = 0; a < objects.size(); ++a) {
                const ObjectGeometry& ga = objects[a];
                // Диэлектрик с чистыми внутренними отражениями: волна,
                // вернувшаяся от задней грани, отражается от передней и
                // снова идёт вперёд (проход 3). Это работает и для
                // одиночного параллелепипеда/сферы впереди источника.
                if (!ga.opaque && std::norm(ga.n2minus1) > 0.0 && objectNeedsPass(ga, 2))
                    return true;
                if (ga.shape == ObjectShape::Tunnel)
                    return true;
                if (ga.shape == ObjectShape::Box && std::abs(ga.sinYaw) > 1.0e-6)
                    return true;
                for (size_t b = 0; b < objects.size(); ++b) {
                    if (a == b)
                        continue;
                    if (ga.maxX < objects[b].minX)
                        return true;
                }
            }
            return false;
        };
        const bool pass3Possible = objectPairAllowsPass3();
        // Если по геометрии третий проход заведомо не возникает (одиночный
        // выпуклый непрозрачный объект впереди источника), авто-режим
        // заканчивается на двух проходах и не резервирует веса до предела.
        if (autoPasses && !pass3Possible && requestedPasses > 2)
            requestedPasses = 2;

        // Веса проходов для доли прогресса и оценки остатка. Стоимость метра
        // на базовой сетке вне объектов принята за единицу. Внутри объекта
        // первого прохода она умножается на уплотнение поперечной сетки
        // (refineScale²), число шагов по X из-за фазового лимита диэлектрика
        // и/или кривизны поверхности и стоимость шага BiCGSTAB+MG. Поэтому
        // прогресс линеен по вычислительной стоимости, а не по длине
        // трассы: вход в тоннель больше не обрушивает темп с обещанием
        // «Осталось ~15 с». Отражённые проходы идут по базовой сетке без
        // диэлектрика и уточнения, поэтому их вес — та же единица на метр.
        std::vector<double> passWeight(static_cast<size_t>(requestedPasses) + 1, 0.0);
        // Участки по X первого прохода и накопленная на них стоимость.
        // Нужны не только для суммарного веса, но и для доли прогресса
        // внутри прохода: шаг в тоннеле должен сдвигать полосу на его
        // вычислительную стоимость, а не на долю длины трассы.
        std::vector<double> pass1WorkCuts;
        std::vector<double> pass1WorkCum;
        {
            std::vector<double> cuts;
            cuts.reserve(2 + 2 * objects.size());
            cuts.push_back(cfg.x0);
            cuts.push_back(cfg.xMax);
            for (const ObjectGeometry& object : objects) {
                if (object.maxX <= cfg.x0 + 1.0e-9 || object.minX >= cfg.xMax - 1.0e-9)
                    continue;
                cuts.push_back(std::clamp(object.minX, cfg.x0, cfg.xMax));
                cuts.push_back(std::clamp(object.maxX, cfg.x0, cfg.xMax));
            }
            std::sort(cuts.begin(), cuts.end());
            cuts.erase(std::unique(cuts.begin(), cuts.end(),
                                   [](double a, double b) { return std::abs(a - b) < 1.0e-12; }),
                       cuts.end());
            pass1WorkCuts = cuts;
            pass1WorkCum.assign(cuts.size(), 0.0);
            const double refineScale = refinePlan.active ? refinePlan.scale : 1.0;
            for (size_t k = 1; k < cuts.size(); ++k) {
                const double a = cuts[k - 1];
                const double b = cuts[k];
                double intervalWork = 0.0;
                if (b > a) {
                    const double mid = 0.5 * (a + b);
                    intervalWork = (b - a) * objectMarchWorkFactor(objects, mid, res.wavelength,
                                                                   cfg.dx, refineScale, multiPass,
                                                                   cfg.grid.qualityDiv);
                }
                pass1WorkCum[k] = pass1WorkCum[k - 1] + intervalWork;
            }
            passWeight[1] = std::max(pass1WorkCum.back(), 1.0e-9);
        }
        auto pass1WorkDone = [&](double xPhys) {
            if (pass1WorkCuts.size() < 2)
                return 0.0;
            const double x = std::clamp(xPhys, cfg.x0, cfg.xMax);
            const auto it = std::upper_bound(pass1WorkCuts.begin(), pass1WorkCuts.end(), x);
            const size_t hi = static_cast<size_t>(it - pass1WorkCuts.begin());
            if (hi == 0)
                return 0.0;
            if (hi >= pass1WorkCuts.size())
                return pass1WorkCum.back();
            const size_t lo = hi - 1;
            const double a = pass1WorkCuts[lo];
            const double b = pass1WorkCuts[hi];
            const double inner = (b > a) ? std::clamp((x - a) / (b - a), 0.0, 1.0) : 0.0;
            return pass1WorkCum[lo] + inner * (pass1WorkCum[hi] - pass1WorkCum[lo]);
        };
        auto pass1WorkFraction = [&](double xPhys) {
            const double total = (pass1WorkCuts.size() >= 2) ? pass1WorkCum.back() : 0.0;
            if (!(total > 0.0))
                return 0.0;
            return std::clamp(pass1WorkDone(xPhys) / total, 0.0, 1.0);
        };
        if (multiPass) {
            // Стоимость отражённого прохода на физическом отрезке [lo, hi]:
            // вне объектов это длина, внутри диэлектрика — с учётом числа
            // шагов по X и стоимости BiCGSTAB+MG (та же функция, что у
            // прохода 1). Для непрозрачных отражённых проходов отрезок лежит
            // вне объекта, поэтому вес остаётся длиной.
            auto reflectedWork = [&](double lo, double hi) {
                if (!(hi > lo))
                    return 0.0;
                std::vector<double> cuts = {lo, hi};
                for (const ObjectGeometry& object : objects) {
                    if (object.maxX <= lo || object.minX >= hi)
                        continue;
                    cuts.push_back(std::clamp(object.minX, lo, hi));
                    cuts.push_back(std::clamp(object.maxX, lo, hi));
                }
                std::sort(cuts.begin(), cuts.end());
                cuts.erase(
                    std::unique(cuts.begin(), cuts.end(),
                                [](double a, double b) { return std::abs(a - b) < 1.0e-12; }),
                    cuts.end());
                double work = 0.0;
                for (size_t k = 1; k < cuts.size(); ++k) {
                    const double a = cuts[k - 1];
                    const double b = cuts[k];
                    if (b > a)
                        work += (b - a) * objectMarchWorkFactor(objects, 0.5 * (a + b),
                                                                res.wavelength, cfg.dx, 1.0, false,
                                                                cfg.grid.qualityDiv);
                }
                return work;
            };
            // Вес каждого отражённого прохода: чётные идут назад от
            // максимального (диэлектрик) или минимального (непрозрачный)
            // старта к x0, нечётные — вперёд от минимального (диэлектрик)
            // или максимального (непрозрачный) старта к xMax. Для ручного
            // прохода 3 сохраняем прежнее правило: если pass3Possible=false,
            // вес третьего прохода не учитывается (источников не будет).
            for (int passIdx = 2; passIdx <= requestedPasses; ++passIdx) {
                if (!autoPasses && passIdx == 3 && !pass3Possible)
                    continue;
                const bool backward = (passIdx % 2 == 0);
                double reflStart = backward ? cfg.x0 : cfg.xMax;
                bool any = false;
                for (const ObjectGeometry& object : objects) {
                    if (!objectNeedsPass(object, passIdx - 1))
                        continue;
                    // У диэлектрика обратный проход начинается с внутреннего
                    // отражения от задней грани (x = maxX), у непрозрачного —
                    // с внешнего отражения от передней (x = minX). На прямом
                    // проходе наоборот: внутреннее отражение от передней
                    // грани (minX) или внешнее от задней (maxX).
                    const bool dielectric = !object.opaque && std::norm(object.n2minus1) > 0.0;
                    const double candidate = backward ? (dielectric ? object.maxX : object.minX)
                                                      : (dielectric ? object.minX : object.maxX);
                    const double sx = std::clamp(candidate, cfg.x0, cfg.xMax);
                    if (!any || (backward ? (sx > reflStart) : (sx < reflStart))) {
                        reflStart = sx;
                        any = true;
                    }
                }
                if (!any)
                    continue;
                passWeight[static_cast<size_t>(passIdx)] = backward
                                                               ? reflectedWork(cfg.x0, reflStart)
                                                               : reflectedWork(reflStart, cfg.xMax);
            }
        }
        double totalPassWeight = 0.0;
        for (int k = 1; k <= requestedPasses; ++k)
            totalPassWeight += passWeight[static_cast<size_t>(k)];
        auto refreshTotalPassWeight = [&]() {
            totalPassWeight = 0.0;
            for (int k = 1; k <= requestedPasses; ++k)
                totalPassWeight += passWeight[static_cast<size_t>(k)];
        };
        auto weightedFraction = [&](int idx, double localFrac) {
            double done = 0.0;
            for (int k = 1; k < idx; ++k)
                done += passWeight[k];
            if (passWeight[idx] > 0.0)
                done += passWeight[idx] * std::clamp(localFrac, 0.0, 1.0);
            return std::clamp(done / std::max(totalPassWeight, 1.0e-12), 0.0, 1.0);
        };

        std::vector<Complex> u = source.field;
        std::vector<Complex> un = u;
        // Поле на базовой сетке для срезов и живой карты: после каждого
        // принятого шага синхронизируется с активной сеткой (внутри объекта
        // — понижением уточнённого поля). prev/curr — на xPrev/x.
        // На уточнённой сетке синхронизация ленивая: baseCurrValid показывает,
        // что baseCurr соответствует полю на текущей x (иначе его нужно
        // пересчитать из сохранённого поля предыдущего шага un).
        std::vector<Complex> basePrev = u;
        std::vector<Complex> baseCurr = u;
        bool baseCurrValid = true;
        prof.setup += since(tSetup);

        // Состояние переключения сетки. adaptive — уточнение включено;
        // enterS/exitS — границы (в локальной координате прохода) участка,
        // где марш идёт на fineBlock.
        const bool adaptive = refinePlan.active;
        // Уточнение сетки внутри объекта нужно только на первом проходе:
        // в отражённых проходах (2, 3) объект для поля прозрачен, а
        // источники SourceLayer уже перенесены на базовую сетку.
        bool passAdaptive = adaptive;
        bool fineActive = false;
        GridBlock* active = &baseBlock;
        int objectRefineSteps = 0;

        // Дальности срезов.
        std::vector<double> targets;
        for (double r : cfg.sliceRanges) {
            if (r >= cfg.x0 - 1.0e-9 && r <= cfg.xMax + 1.0e-9)
                targets.push_back(std::clamp(r, cfg.x0, cfg.xMax));
        }
        if (targets.empty())
            targets.push_back(cfg.xMax);
        std::sort(targets.begin(), targets.end());
        targets.erase(std::unique(targets.begin(), targets.end()), targets.end());

        const int crop = (cfg.cropMargin >= 0) ? cfg.cropMargin : cfg.pmlWidth;
        if (2 * crop >= ny || crop >= nz)
            throw std::invalid_argument("Обрезка PML при выводе не помещается в сетку");

        const int cny = ny - 2 * crop;
        const int cnz = nz - crop;

        size_t nextTarget = 0;
        double x = cfg.x0;
        int steps = 0;
        double totalIterations = 0.0;
        const double epsX = 1.0e-9;

        // --- Состояние многопроходного расчёта (отражения от объекта) ---
        // Каждый проход маршируется в своей локальной координате s:
        // прямой (1, 3) — s = x, обратный (2) — s = xMax − x. Физическая
        // координата для выборки рельефа и объекта — passPhysX(s).
        std::vector<SourceLayer> reflectionSourcesA;
        std::vector<SourceLayer> reflectionSourcesB;
        std::vector<SourceLayer>* pendingSources = nullptr;
        double firstReflectionNorm = 0.0;
        int passesPerformed = 1;
        auto sourceLayersNorm = [](const std::vector<SourceLayer>& layers) {
            double sum = 0.0;
            for (const SourceLayer& layer : layers)
                for (const std::pair<size_t, Complex>& e : layer.entries)
                    sum += std::norm(e.second);
            return std::sqrt(sum);
        };
        int passIndex = 1;
        bool passBackward = false;
        bool passCollectNext = false;
        double passSStart = cfg.x0;
        double passSEnd = cfg.xMax;
        std::vector<SourceLayer>* passNextSources = nullptr;
        const std::vector<SourceLayer>* passInjLayers = nullptr;
        size_t passInjIdx = 0;
        // Куски и накопленная вычислительная работа текущего прохода в его
        // локальной координате s. В проходе 1 это pass1WorkCuts/Cum; в
        // отражённых проходах к границам объектов добавляются координаты
        // впрыска слоёв-источников: каждый слой заставляет марш сделать
        // отдельный шаг по X, поэтому стоимость прохода растёт с числом
        // слоёв, а не только с длиной трассы. По этой же шкале считается
        // доля текущего прохода passFraction (для оценки остатка времени).
        std::vector<double> passWorkCuts;
        std::vector<double> passWorkCum;
        // Оценка числа проходов после текущего в авто-режиме. До получения
        // первой нормы отражения (после прохода 2) считаем, что впереди ещё
        // пара типичных проходов; дальше оценка уточняется по спаду нормы.
        int autoEstimatedLeft = 2;
        double autoPrevRatio = 0.0;
        auto tPassWall = Clock::now();
        auto emitProgress = [&](double fraction, const std::string& message, double passFraction) {
            const double f = std::clamp(fraction, 0.0, 1.0);
            const double pf = std::clamp(passFraction, 0.0, 1.0);
            if (progress)
                progress(f, message);
            if (progressInfo) {
                SolverProgressInfo info;
                info.fraction = f;
                info.passIndex = passIndex;
                info.passCount = requestedPasses;
                info.autoPasses = autoPasses;
                info.passFraction = pf;
                info.passElapsedSec =
                    std::chrono::duration<double>(Clock::now() - tPassWall).count();
                const int left = autoPasses ? autoEstimatedLeft : requestedPasses - passIndex;
                info.estimatedPassesLeft =
                    std::clamp(left, 0, std::max(0, requestedPasses - passIndex));
                progressInfo(info, message);
            }
        };
        // Объекты для шага SOR в текущем проходе. В прямом проходе это все
        // включённые объекты. В отражённых проходах (2 и 3) объекты для поля
        // прозрачны: источник стоит у их поверхности, и маска/объёмный член
        // погасили бы только что родившуюся волну. На проходе 2 остаются
        // только объекты, которым нужен проход 3: их objectFrac заполняется
        // для сбора источников повторного отражения. На проходе 3 объектов нет.
        std::vector<ObjectGeometry> passObjects;
        std::vector<bool> passTargetDone;
        // Сколько проходов дали вклад в каждый запрошенный срез: при
        // расходимости строим срезы только по реально достигнутым дальностям.
        std::vector<int> targetContrib;
        auto passPhysX = [&](double s) {
            return passBackward ? (cfg.xMax - s) : s;
        };
        // Доля текущего прохода по его вычислительной стоимости. В первом
        // проходе — интеграл objectMarchWorkFactor, в отражённых — та же
        // шкала с учётом шагов-границ на впрыске слоёв-источников.
        auto passLocalFraction = [&](int idx, double localX) {
            if (idx == 1)
                return pass1WorkFraction(localX);
            if (passWorkCuts.size() < 2)
                return (passSEnd > passSStart)
                           ? std::clamp((localX - passSStart) / (passSEnd - passSStart), 0.0, 1.0)
                           : 1.0;
            const double total = passWorkCum.back();
            if (!(total > 0.0))
                return 0.0;
            const double x = std::clamp(localX, passWorkCuts.front(), passWorkCuts.back());
            const auto it = std::upper_bound(passWorkCuts.begin(), passWorkCuts.end(), x);
            const size_t hi = static_cast<size_t>(it - passWorkCuts.begin());
            if (hi == 0)
                return 0.0;
            if (hi >= passWorkCuts.size())
                return 1.0;
            const size_t lo = hi - 1;
            const double a = passWorkCuts[lo];
            const double b = passWorkCuts[hi];
            const double inner = (b > a) ? std::clamp((x - a) / (b - a), 0.0, 1.0) : 0.0;
            const double done = passWorkCum[lo] + inner * (passWorkCum[hi] - passWorkCum[lo]);
            return std::clamp(done / total, 0.0, 1.0);
        };
        // Накопленное комплексное поле на каждой запрошенной дальности
        // (базовая сетка): сумма вкладов всех проходов.
        std::vector<std::vector<Complex>> accumFields;
        if (multiPass) {
            accumFields.assign(targets.size(), std::vector<Complex>(
                                                   static_cast<size_t>(baseBlock.ny) * baseBlock.nz,
                                                   Complex(0.0, 0.0)));
            targetContrib.assign(targets.size(), 0);
        }

        // Переключение активной сетки в границах x объекта. Поле переносится
        // между сетками через спектр (нулевое дополнение/усечение), поэтому
        // физическая область и PML сохраняются, а поле базовой сетки
        // остаётся согласованным до и после уточнённого участка.
        auto switchToFine = [&]() {
            const auto tSwitch = Clock::now();
            const int workers = std::max(1, liveWorkers());
            std::vector<Complex> fine;
            resampleGridField(u, baseBlock.ny, baseBlock.nz, fine, fineBlock.ny, fineBlock.nz,
                              workers);
            zeroFieldEdges(fine, fineBlock.ny, fineBlock.nz);
            // Нижняя строка m = 0 после интерполяции на новую сетку должна
            // удовлетворять дискретному условию Леонтовича с шагом fineBlock.dz.
            fineBlock.sampleStepTerrain(passPhysX(x), prof);
            if (passBackward) {
                for (double& hxv : fineBlock.hx)
                    hxv = -hxv;
            }
            detail::applyGroundBoundary(fineBlock.cfg, k0, fineBlock.pml, eta, fineBlock.hx,
                                        fineBlock.hy, fine);
            u.swap(fine);
            un = u;
            basePrev = baseCurr;
            active = &fineBlock;
            fineActive = true;
            {
                std::ostringstream os;
                os << "Решатель: уточнение сетки включено на x=" << passPhysX(x)
                   << " м: " << fineBlock.ny << "×" << fineBlock.nz << ", dy=" << fineBlock.dy
                   << " м, dz=" << fineBlock.dz << " м (фактор ×" << refinePlan.scale << ")";
                pwe::logging::event(os.str());
            }
            prof.setup += since(tSwitch);
        };
        auto switchToBase = [&]() {
            const auto tSwitch = Clock::now();
            const int workers = std::max(1, liveWorkers());
            if (!baseCurrValid) {
                resampleGridField(u, fineBlock.ny, fineBlock.nz, baseCurr, baseBlock.ny,
                                  baseBlock.nz, workers, k0, baseBlock.dy, baseBlock.dz);
                zeroFieldEdges(baseCurr, baseBlock.ny, baseBlock.nz);
                baseCurrValid = true;
            }
            // На шаге выхода из объекта baseCurr уже совпадает с пониженным
            // полем на текущей x — второй спектральный перенос не нужен.
            std::vector<Complex> base = baseCurr;
            u.swap(base);
            un = u;
            active = &baseBlock;
            fineActive = false;
            {
                std::ostringstream os;
                os << "Решатель: возврат на базовую сетку " << baseBlock.ny << "×" << baseBlock.nz
                   << " на x=" << passPhysX(x) << " м (после объекта)";
                pwe::logging::event(os.str());
            }
            prof.setup += since(tSwitch);
        };

        // Границы объектов в локальной координате текущего прохода.
        auto localObjectSpan = [&](const ObjectGeometry& o) {
            double a = passBackward ? (cfg.xMax - o.maxX) : o.minX;
            double b = passBackward ? (cfg.xMax - o.minX) : o.maxX;
            a = std::clamp(a, passSStart, passSEnd);
            b = std::clamp(b, passSStart, passSEnd);
            return std::pair<double, double>(a, b);
        };
        auto insidePassObject = [&](double xx) {
            for (const ObjectGeometry& o : passObjects) {
                const auto [a, b] = localObjectSpan(o);
                if (xx >= a - epsX && xx < b - epsX)
                    return true;
            }
            return false;
        };
        // Допустимый поворот нормали в пределах одного шага по X для
        // искривлённого объекта. Для шара R шаг ограничен дугой, на которой
        // нормаль поворачивается не более чем на этот угол:
        //   R·(1 − cos θmax) ≈ R·θmax²/2.
        // Для слабо искривлённых и плоских поверхностей ограничение не
        // накладывается; снизу шаг ограничен λ/30, чтобы очень малые радиусы
        // не дробили марш бесконечно.
        constexpr double kCurvatureAnglePerStep = 0.22;
        auto curvedStepLimit = [&](double xx) {
            double limit = std::numeric_limits<double>::infinity();
            for (const ObjectGeometry& o : objects) {
                if (!objectNeedsPass(o, passIndex))
                    continue;
                const auto [a, b] = localObjectSpan(o);
                if (xx < a - epsX || xx >= b - epsX)
                    continue;
                const double radius = objectCurvatureRadiusAlongX(o);
                if (!std::isfinite(radius) || !(radius > 0.0))
                    continue;
                double stepCurv = radius * (1.0 - std::cos(kCurvatureAnglePerStep));
                stepCurv = std::max(stepCurv, res.wavelength / 30.0);
                limit = std::min(limit, stepCurv);
            }
            return limit;
        };
        // Внутри диэлектрика объёмный член CN даёт фазовый набег
        // k0·|n²−1|/2·dx. При крупном dx (например, 2λ у «Черновика») это
        // десятки радиан на шаг, что портит фазу и усиливает жёсткость
        // матрицы. Ограничиваем шаг по допуску пресета (objectAxialStepLimit).
        auto dielectricAxialStepLimit = [&](double xx) {
            double limit = std::numeric_limits<double>::infinity();
            for (const ObjectGeometry& o : passObjects) {
                if (!o.enabled || o.opaque)
                    continue;
                const auto [a, b] = localObjectSpan(o);
                if (xx < a - epsX || xx >= b - epsX)
                    continue;
                limit =
                    std::min(limit, objectAxialStepLimit(o, res.wavelength, cfg.grid.qualityDiv));
            }
            return limit;
        };
        // Шаги выравниваются по границам всех объектов (и в отражённых
        // проходах тоже) — так вход в объект не перескакивается одним шагом.
        auto nextObjectBoundary = [&](double xx) {
            double dist = 1.0e30;
            for (const ObjectGeometry& o : objects) {
                const auto [a, b] = localObjectSpan(o);
                if (a > xx + epsX)
                    dist = std::min(dist, a - xx);
                if (b > xx + epsX)
                    dist = std::min(dist, b - xx);
            }
            return dist;
        };
        auto hasOpaquePassObject = [&]() {
            for (const ObjectGeometry& o : passObjects) {
                if (o.opaque)
                    return true;
            }
            return false;
        };
        auto fieldObjectAt = [&](double xPhys) {
            for (const ObjectGeometry& o : passObjects) {
                if (xPhys >= o.minX && xPhys <= o.maxX)
                    return true;
            }
            return false;
        };
        auto sourceObjectAt = [&](double xPhys) {
            for (const ObjectGeometry& o : objects) {
                if (objectNeedsPass(o, passIndex) && xPhys >= o.minX && xPhys <= o.maxX)
                    return true;
            }
            return false;
        };

        // Порог предупреждения о сильном поле. |u| нормировано на источник,
        // поэтому +30 дБ (|u| = 30) — уже много, но ещё не приговор:
        // интерференционный или каустический пик бывает физическим и зависит
        // от разрешения сетки (на мелкой сетке он выше, потому что меньше
        // численного смазывания). Поэтому такой шаг ПРИНИМАЕТСЯ, а в журнал
        // пишется предупреждение с координатами пика — по ним видно,
        // физическая это каустика или мусор в одной ячейке.
        constexpr double kMaxFieldAbs = 30.0;
        // Жёсткий предел 10^4 (80 дБ к источнику) — заведомо счётный разгон.
        // Только он останавливает трассу, и то после попыток продолжить с
        // меньшим шагом.
        constexpr double kRunawayFieldAbs = 1.0e4;
        constexpr int kMaxRefinements = 2;
        // Одиночный шаг дробится не мельче dx/8: если и это не помогло,
        // уменьшаем номинальный шаг и продолжаем с последнего удачного места
        // (см. ниже), а не пересчитываем трассу с нуля.
        constexpr int kMaxSubdiv = 3;
        // Предохранитель пассивности PML: разгон внутри слоя гасится в слое,
        // строка входа (край рабочей области) не меняется, а обратная связь
        // «слой → рабочая область» рвётся, и разгон не выходит в карту.
        // Пороги и профиль гашения — в detail::applyPmlGuard.
        double lastPmlGuardX = cfg.x0 - 1.0e9;
        // Живая карта во время счёта: кадр примерно через каждый метр, но не
        // больше kMaxLiveFrames на прогон. На длинной трассе (километры) метр
        // дал бы тысячи кадров, а пользы от них нет: анимация всё равно не
        // успевает их показать.
        constexpr int kMaxLiveFrames = 600;
        double maxSlopeX = 0.0;
        double maxFieldSeen = 0.0;
        double failedStep = 0.0;
        int sorFailures = 0;
        // Отдельно от SOR: шаг сошёлся, но |u| превысило предел. Это не
        // несходимость итераций, и сообщение должно называть настоящую
        // причину.
        int fieldFailures = 0;
        // Причина последнего отказа марша — от неё зависит сообщение.
        enum class MarchFailure {
            None,
            Sor,
            Field
        };
        MarchFailure lastFailure = MarchFailure::None;
        double lastFailureX = cfg.x0;
        // Где был максимум поля на отказном шаге и лежал ли он в PML. По
        // этому видно, виноват рельеф или поглощающий слой.
        std::string lastPeakDesc;
        bool lastPeakInPml = false;

        // Буфер опорного поля среза. Кадры живой карты идут подряд, поэтому
        // переиспользуем память: assign копирует спектр в уже выделенный
        // вектор, а не выделяет 4·Ny·Nz комплексных чисел на каждый кадр.
        std::vector<Complex> refScratch;

        SliceBuilder sliceBuilder(cfg, ny, nz, dy, dz, crop, cny, cnz, refKPerp2, refNy, refNz,
                                  refDkz, sourceTerrainH, k0, refSpectrum, refFft, basePrev,
                                  baseCurr, refScratch, prof);

        // Срез на запрошенную дальность: со статистикой, в список результата.
        // Опорное поле считаем всегда — по нему переключается режим вывода
        // без повторного счёта.
        // Максимальный наклон рельефа вдоль трассы по всей трассе. Нужен
        // только для сообщения о расходимости: он не зависит от того, докуда
        // марш успел дойти, и называет причину, а не следствие.
        {
            constexpr int kSamplesX = 200;
            const int strideY = std::max(1, ny / 16);
            for (int i = 0; i <= kSamplesX; ++i) {
                const double xs = cfg.x0 + (cfg.xMax - cfg.x0) * i / kSamplesX;
                for (int j = 0; j < ny; j += strideY)
                    maxSlopeX = std::max(
                        maxSlopeX, std::abs(sampleTerrain(cfg.terrain, xs, (j - ny / 2) * dy).hx));
            }
        }

        // Марш по X с номинальным шагом dxStep. Шаг, на котором итерации SOR
        // не сошлись, дробится на месте: крутой наклон рельефа вдоль трассы
        // (поперечный гребень, обрыв) делает матрицу шага сильно
        // несимметричной, и мелкий шаг нужен только там, где этот наклон есть.
        // Уточнение с начала трассы остаётся крайней мерой (см. ниже).
        // Возвращает true, если не помогло и дробление.
        // Для динамического учёта живой карты в прогрессе: начало прохода
        // (tPassWall объявлен выше для passElapsedSec) и число кадров, которые
        // будут построены (заполняются в цикле проходов).
        bool passHasLive = false;
        long passLiveFramesTotal = 0;
        auto march = [&](double dxStep) -> bool {
            // Крутой участок тянется несколько шагов, поэтому размер удачного
            // шага переходит в следующий: иначе каждый шаг сначала тратил бы
            // итерации на заведомо несходящийся крупный шаг. Раз в несколько
            // шагов пробуем вернуться к номинальному.
            double stepHint = dxStep;
            int okRun = 0;
            lastFailure = MarchFailure::None;
            // Предупреждение о сильном поле — не чаще раза в 10 м трассы.
            double lastFieldWarnX = x - 1.0e9;
            // Чтобы журнал не тонул в событиях, дробление на соседних шагах
            // пишем не чаще, чем раз в 10 м трассы.
            double lastSubdivLogX = passSStart - 1.0e9;

            // Живая карта: следующий кадр и его шаг. При продолжении трассы
            // с последнего удачного места отсчёт начинается от текущего x,
            // а не с начала: уже показанные кадры повторять незачем.
            const double liveSpan = passSEnd - passSStart;
            const double liveStep =
                (live && liveSpan > 0.0) ? std::max(1.0, liveSpan / kMaxLiveFrames) : 0.0;
            double nextLive = x + liveStep;

            // Накопленная широкоугольная коррекция. Внутри объекта шаг по X
            // дробится до микрошагов (и идёт на уточнённой сетке), поэтому
            // дешевле накапливать пройденное расстояние и применять фазовую
            // поправку одним БПФ-переносом, сбрасывая её перед событиями,
            // которым нужно актуальное поле.
            double wideAccum = 0.0;
            const double wideBatchMax = std::min(dxStep, 0.5 * res.wavelength);
            auto flushWideAngle = [&]() {
                if (cfg.wideAngle && wideAccum > 0.0) {
                    active->applyWideAngle(u, wideAccum, prof);
                    wideAccum = 0.0;
                    // На базовой сетке baseCurr хранит поле на текущем узле x:
                    // после сброса оно должно совпадать с уже скорректированным u.
                    if (active == &baseBlock && baseCurrValid && baseCurr.size() == u.size())
                        baseCurr = u;
                }
            };
            // Пересечение шагом запрошенного среза или метки живой карты:
            // на таком шаге поле базовой сетки должно быть актуальным.
            auto targetOrLiveCrossAt = [&](double xEnd) {
                bool cross = false;
                if (!multiPass) {
                    cross = nextTarget < targets.size() && xEnd >= targets[nextTarget] - epsX;
                } else {
                    const double pPrev = passPhysX(x);
                    const double pNew = passPhysX(xEnd);
                    const double lo = std::min(pPrev, pNew);
                    const double hi = std::max(pPrev, pNew);
                    for (size_t k = 0; k < targets.size(); ++k) {
                        if (passTargetDone[k])
                            continue;
                        const double t = targets[k];
                        if (t >= lo - epsX && t <= hi + epsX) {
                            cross = true;
                            break;
                        }
                    }
                }
                if (!cross && live && liveStep > 0.0 &&
                    (!multiPass || (passIndex == 1 && !passBackward)) &&
                    nextLive < passSEnd - epsX && nextLive <= xEnd + epsX)
                    cross = true;
                return cross;
            };
            auto baseSyncNeededAt = [&](double xEnd, bool onFine) {
                const bool cross = targetOrLiveCrossAt(xEnd);
                if (onFine)
                    return cross ||
                           (passAdaptive && xEnd < passSEnd - epsX && !insidePassObject(xEnd));
                return cross;
            };

            // Впрыск источников отражённого прохода в текущей локальной
            // координате: слои разреженные, собираются в переиспользуемый
            // плотный буфер; сглаживание линейно, поэтому все слои,
            // попавшие на один узел, сглаживаются один раз.
            std::vector<Complex> injectBase(static_cast<size_t>(baseBlock.ny) *
                                                static_cast<size_t>(baseBlock.nz),
                                            Complex(0.0, 0.0));
            std::vector<Complex> injectFine;
            auto injectAtCurrent = [&]() {
                if (!multiPass || !passInjLayers)
                    return;
                if (passInjIdx < passInjLayers->size() &&
                    (*passInjLayers)[passInjIdx].injectS <= x + epsX)
                    flushWideAngle();
                bool any = false;
                while (passInjIdx < passInjLayers->size() &&
                       (*passInjLayers)[passInjIdx].injectS <= x + epsX) {
                    if (!any) {
                        std::fill(injectBase.begin(), injectBase.end(), Complex(0.0, 0.0));
                        any = true;
                    }
                    const SourceLayer& layer = (*passInjLayers)[passInjIdx];
                    for (const std::pair<size_t, Complex>& e : layer.entries)
                        injectBase[e.first] += e.second;
                    ++passInjIdx;
                }
                if (!any)
                    return;
                smoothSourceField(injectBase, baseBlock.ny, baseBlock.nz);
                zeroFieldEdges(injectBase, baseBlock.ny, baseBlock.nz);
                if (fineActive) {
                    resampleGridField(injectBase, baseBlock.ny, baseBlock.nz, injectFine,
                                      fineBlock.ny, fineBlock.nz, std::max(1, liveWorkers()));
                    zeroFieldEdges(injectFine, fineBlock.ny, fineBlock.nz);
                    for (size_t i = 0; i < u.size(); ++i)
                        u[i] += injectFine[i];
                } else {
                    for (size_t i = 0; i < u.size(); ++i)
                        u[i] += injectBase[i];
                }
                for (size_t i = 0; i < baseCurr.size(); ++i)
                    baseCurr[i] += injectBase[i];
                if (x <= passSStart + epsX) {
                    for (size_t i = 0; i < basePrev.size(); ++i)
                        basePrev[i] += injectBase[i];
                }
            };

            // Начальное поле источника — свободная апертура; на земле оно не
            // обязано удовлетворять условию Леонтовича. Согласуем строку
            // m = 0 сразу, иначе под первым узлом возникает скачок, который
            // возбуждает слабо затухающую приземную моду (итерации формально
            // сходятся, но поле у земли помнит начальное значение). Это не
            // Дирихле: значение берётся из того же дискретного ГУ, что и в
            // sorStep, с локальными наклонами рельефа. При повторном заходе
            // после дробления шага поле уже продолжается с текущего x, и
            // перетирать его строку ГУ для x0 нельзя.
            if (x <= passSStart + epsX) {
                // Сначала впрыскиваем слои, попавшие ровно на начало прохода
                // (у обратного прохода начало — это xMax), затем согласуем ГУ.
                injectAtCurrent();
                active->sampleStepTerrain(passPhysX(x), prof);
                if (passBackward) {
                    for (double& hxv : active->hx)
                        hxv = -hxv;
                }
                detail::applyGroundBoundary(active->cfg, k0, active->pml, eta, active->hx,
                                            active->hy, u);
                if (fineActive) {
                    std::vector<Complex> base;
                    resampleGridField(u, fineBlock.ny, fineBlock.nz, base, baseBlock.ny,
                                      baseBlock.nz, std::max(1, liveWorkers()), k0, baseBlock.dy,
                                      baseBlock.dz);
                    zeroFieldEdges(base, baseBlock.ny, baseBlock.nz);
                    baseCurr.swap(base);
                    basePrev = baseCurr;
                    baseCurrValid = true;
                }
            }

            while (x < passSEnd - epsX) {
                if (!waitWhilePaused(pause, cancel)) {
                    flushWideAngle();
                    res.canceled = true;
                    res.error = "Расчёт отменён";
                    return false;
                }
                if (cancel && cancel->load()) {
                    flushWideAngle();
                    res.canceled = true;
                    res.error = "Расчёт отменён";
                    return false;
                }

                // Переключение сетки на границах x объектов: внутри любого
                // объекта марш идёт на уточнённом блоке, вне — на базовом.
                // Накопленную коррекцию сбрасываем до переноса поля на другую
                // сетку, чтобы она применилась на той сетке, где шли шаги.
                if (passAdaptive) {
                    if (!fineActive && insidePassObject(x)) {
                        flushWideAngle();
                        switchToFine();
                    } else if (fineActive && !insidePassObject(x)) {
                        flushWideAngle();
                        switchToBase();
                    }
                }
                injectAtCurrent();
                GridBlock& blk = *active;

                const double xPrev = x;
                double stepMax = std::min(dxStep, passSEnd - x);
                // Внутри искривлённого объекта при учёте отражений шаг по X
                // адаптивный: плоские грани идут номинальным шагом, а на
                // дуге ограничиваем поворот нормали (см. curvedStepLimit).
                if (multiPass)
                    stepMax = std::min(stepMax, curvedStepLimit(x));
                stepMax = std::min(stepMax, dielectricAxialStepLimit(x));
                double step = std::min(stepHint, stepMax);
                // Шаги выравниваются по границам объектов, чтобы переход
                // сетки приходился точно на узел марша, а в многопроходном
                // расчёте и внутри диэлектрика — чтобы вход в объект не
                // перескакивался одним шагом.
                if (passAdaptive || multiPass || anyDielectric) {
                    const double toBoundary = nextObjectBoundary(x);
                    if (toBoundary < 1.0e29)
                        step = std::min(step, toBoundary);
                }
                // И на координаты впрыска источников отражённого прохода.
                if (multiPass && passInjLayers && passInjIdx < passInjLayers->size()) {
                    const double nextS = (*passInjLayers)[passInjIdx].injectS;
                    if (nextS > x + epsX)
                        step = std::min(step, nextS - x);
                }
                const bool stepOnFine = fineActive;
                // Если на этом шаге понадобится поле базовой сетки (срез,
                // живая карта, выход из объекта), сбрасываем накопленную
                // широкоугольную коррекцию до SOR: тогда предыдущее поле un
                // (basePrev) тоже окажется уже скорректированным.
                if (cfg.wideAngle && wideAccum > 0.0 && baseSyncNeededAt(x + step, stepOnFine))
                    flushWideAngle();
                double maxAbs = 0.0;
                bool converged = false;
                int iters = 0;
                int subdiv = 0;

                for (;;) {
                    const double xMidLocal = x + 0.5 * step;
                    const double xMidPhys = passPhysX(xMidLocal);
                    blk.sampleStepTerrain(xMidPhys, prof);
                    if (passBackward) {
                        for (double& hxv : blk.hx)
                            hxv = -hxv;
                    }
                    un = u;
                    maxAbs = 0.0;
                    iters = sorStep(blk.cfg, k0, step, blk.hx, blk.hy, blk.hyy, blk.pml, eta, u, un,
                                    maxAbs, converged, prof, blk.scratch, pause, cancel,
                                    passObjects, &blk.hNode, xMidPhys);
                    // Отмена могла прийти во время итераций: шаг не принят,
                    // и дробить его, чтобы потом всё равно остановиться,
                    // незачем.
                    if (cancel && cancel->load()) {
                        flushWideAngle();
                        res.canceled = true;
                        res.error = "Расчёт отменён";
                        return false;
                    }
                    if (converged) {
                        // Шаг решён. Сильное поле само по себе — не ошибка
                        // (см. kMaxFieldAbs): принимаем шаг и только пишем
                        // предупреждение с координатами пика.
                        if (maxAbs > kRunawayFieldAbs) {
                            ++fieldFailures;
                            lastFailure = MarchFailure::Field;
                            lastFailureX = x + step;
                            maxFieldSeen = std::max(maxFieldSeen, maxAbs);
                            failedStep = step;
                            lastPeakDesc = describeFieldPeak(blk, un, lastPeakInPml);
                            const double xAtPhys = passPhysX(x + step);
                            std::ostringstream os;
                            os << "Поле на " << xAtPhys
                               << " м: |u| = " << (20.0 * std::log10(maxAbs)) << " дБ, "
                               << lastPeakDesc << "; счётный разгон, шаг не принят";
                            pwe::logging::warn(os.str());
                            flushWideAngle();
                            return true;
                        }
                        if (maxAbs > kMaxFieldAbs && (x + step) - lastFieldWarnX >= 10.0) {
                            bool inPmlFlag = false;
                            const double xAtPhys = passPhysX(x + step);
                            std::ostringstream os;
                            os << "Поле на " << xAtPhys
                               << " м: |u| = " << (20.0 * std::log10(maxAbs)) << " дБ, "
                               << describeFieldPeak(blk, un, inPmlFlag)
                               << "; шаг принят (сильное поле может быть физическим)";
                            pwe::logging::warn(os.str());
                            lastFieldWarnX = x + step;
                        }
                        break;
                    }

                    // Итерации не сошлись: результат шага — не решение.
                    // sorStep входное поле не меняет, поэтому шаг можно
                    // повторить с того же места и вдвое мельче.
                    if (subdiv >= kMaxSubdiv) {
                        ++sorFailures;
                        lastFailure = MarchFailure::Sor;
                        lastFailureX = x + step;
                        maxFieldSeen = std::max(maxFieldSeen, maxAbs);
                        failedStep = step;
                        flushWideAngle();
                        return true;
                    }
                    // Пауза могла быть нажата во время длинного шага: не
                    // начинаем следующую попытку, пока расчёт приостановлен.
                    // Отмена во время паузы тоже обрабатывается здесь.
                    if (!waitWhilePaused(pause, cancel)) {
                        flushWideAngle();
                        res.canceled = true;
                        res.error = "Расчёт отменён";
                        return false;
                    }
                    step *= 0.5;
                    ++subdiv;
                }

                if (subdiv > 0) {
                    stepHint = step;
                    okRun = 0;
                } else if (stepHint < dxStep && ++okRun >= 8) {
                    stepHint = std::min(dxStep, step * 2.0);
                    okRun = 0;
                }

                const double xMidLocal = x + 0.5 * step;
                const double xMidPhys = passPhysX(xMidLocal);

                // Сбор источников для следующего (отражённого) прохода.
                // Источник привязывается к реальной точке пересечения луча
                // (2×2 подвыборки ячейки) с границей объекта внутри шага:
                // фаза 2k·x_s и нормаль берутся на поверхности, а не в
                // середине шага X. Так устраняется фазовая ошибка квантования
                // границы по шагам марша (особенно заметная на сфере и
                // косо повёрнутых объектах).
                if (multiPass && passCollectNext && sourceObjectAt(xMidPhys) && passNextSources) {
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
                    const int subCount = std::clamp(
                        static_cast<int>(std::ceil(stepWidth / (res.wavelength / 24.0))), 1, 8);
                    std::vector<std::vector<Complex>> srcSub(static_cast<size_t>(subCount));
                    std::vector<double> binWeight(static_cast<size_t>(subCount), 0.0);
                    std::vector<double> binXWeight(static_cast<size_t>(subCount), 0.0);
                    std::vector<bool> binUsed(static_cast<size_t>(subCount), false);
                    const double oy = 0.25 * dy;
                    const double oz = 0.25 * dz;
                    const Vec3 incidentDir =
                        passBackward ? Vec3{-1.0, 0.0, 0.0} : Vec3{1.0, 0.0, 0.0};
                    const double centerJ = static_cast<double>(bNy / 2);
                    for (const ObjectGeometry& obj : objects) {
                        if (!objectNeedsPass(obj, passIndex))
                            continue;
                        if (stepHi < obj.minX - epsX || stepLo > obj.maxX + epsX)
                            continue;
                        const int jMin = std::max(
                            1, static_cast<int>(std::ceil(centerJ + (obj.minY - oy) / dy)));
                        const int jMax = std::min(
                            bNy - 2, static_cast<int>(std::floor(centerJ + (obj.maxY + oy) / dy)));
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
                                    hGeomSub[iy] =
                                        sampleTerrain(cfg.terrain, xMidPhys, ysSub[iy]).h;
                            }
                            const double zBottom =
                                obj.terrainFoundation ? (h + obj.terrainGapM) : obj.minZ;
                            const double zTop = obj.terrainFoundation ? obj.zTop : obj.maxZ;
                            const int mMin =
                                std::max(0, static_cast<int>(std::ceil((zBottom - h - oz) / dz)));
                            const int mMax = std::min(
                                bNz - 2, static_cast<int>(std::floor((zTop - h + oz) / dz)));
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
                                        const ObjectXIntervals intervals =
                                            objectXIntervals(obj, ys, zs, hGeom);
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
                                                    const double hRef =
                                                        sampleTerrain(cfg.terrain, xRef, ys).h;
                                                    const ObjectXIntervals refined =
                                                        objectXIntervals(obj, ys, zs, hRef);
                                                    double bestBound = xRef;
                                                    double bestDist = 1.0e30;
                                                    for (int ri = 0; ri < refined.count; ++ri) {
                                                        const ObjectXInterval& riv =
                                                            refined.items[ri];
                                                        const double bound =
                                                            passBackward ? riv.x1 : riv.x0;
                                                        const double d = std::abs(bound - xRef);
                                                        if (d < bestDist) {
                                                            bestDist = d;
                                                            bestBound = bound;
                                                        }
                                                    }
                                                    if (!std::isfinite(bestBound) ||
                                                        bestDist > stepWidth)
                                                        break;
                                                    if (std::abs(bestBound - xRef) <= 1.0e-12) {
                                                        xRef = bestBound;
                                                        break;
                                                    }
                                                    xRef = bestBound;
                                                }
                                                const bool refinedInStep =
                                                    passBackward ? (xRef > stepLo - epsX &&
                                                                    xRef <= stepHi + epsX)
                                                                 : (xRef >= stepLo - epsX &&
                                                                    xRef < stepHi - epsX);
                                                if (refinedInStep)
                                                    xHit = std::clamp(xRef, stepLo, stepHi);
                                                tsHit = sampleTerrain(cfg.terrain, xHit, ys);
                                            }
                                            const Vec3 nrm =
                                                obj.terrainFoundation
                                                    ? objectNormal(obj, xHit, ys, zs, tsHit.h,
                                                                   tsHit.hx, tsHit.hy)
                                                    : objectNormal(obj, xHit, ys, zs, h);
                                            const Complex refl = objectReflectionCoeffAt(
                                                obj, xHit, ys, zs,
                                                obj.terrainFoundation ? tsHit.h : h,
                                                cfg.polarization, nrm, incidentDir);
                                            if (std::norm(refl) == 0.0)
                                                continue;
                                            const Complex phaseFactor =
                                                !passBackward
                                                    ? reflectionPhaseForwardToBackward(k0, cfg.xMax,
                                                                                       xHit)
                                                    : reflectionPhaseBackwardToForward(k0, cfg.xMax,
                                                                                       xHit);
                                            const Complex coef = wideReflectCorr
                                                                     ? (0.25 * refl * phaseFactor)
                                                                     : Complex(0.0, 0.0);
                                            const Complex val =
                                                wideReflectCorr
                                                    ? coef * u[idx]
                                                    : (0.25 * refl * u[idx]) * phaseFactor;
                                            if (std::norm(val) > 0.0) {
                                                const int b = std::clamp(
                                                    static_cast<int>((xHit - stepLo) / stepWidth *
                                                                     subCount),
                                                    0, subCount - 1);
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
                        const double xLayerPhys =
                            binWeight[b] > 0.0 ? binXWeight[b] / binWeight[b] : middle;
                        layer.injectS = passBackward ? xLayerPhys : (cfg.xMax - xLayerPhys);
                        std::vector<Complex> dense;
                        if (wideReflectCorr) {
                            // Поле в точке границы внутри шага получаем
                            // широкоугольным переносом поля узла на расстояние
                            // от узла марша до плоскости подслоя. Сам источник
                            // при этом остаётся раскладочным коэффициентом:
                            // так поправка действует на гладкое поле падающей
                            // волны, а не на несущую фазу наклонной грани.
                            const double sNode = x;
                            const double sLayer =
                                passBackward ? (cfg.xMax - xLayerPhys) : xLayerPhys;
                            const double dist = sLayer - sNode;
                            // Если коррекция за предыдущие шаги ещё накоплена и не
                            // применена к u, перенос к границе включает и её.
                            const double shiftDist = dist + wideAccum;
                            const std::vector<Complex>* inc = &u;
                            std::vector<Complex> shifted;
                            if (shiftDist > 0.0) {
                                shifted = u;
                                blk.applyWideAngleSourceShift(shifted, shiftDist,
                                                              std::max(1, liveWorkers()));
                                inc = &shifted;
                            }
                            std::vector<Complex> srcField(cells);
                            for (size_t i = 0; i < cells; ++i)
                                srcField[i] = (*inc)[i] * srcSub[b][i];
                            if (stepOnFine) {
                                downsampleSourceConservative(srcField, fineBlock.ny, fineBlock.nz,
                                                             dense, baseBlock.ny, baseBlock.nz);
                            } else {
                                dense = std::move(srcField);
                            }
                        } else if (stepOnFine) {
                            // Источник с тонкой границы объекта переносим
                            // на базовую сетку консервативным усреднением:
                            // спектральное обрезание давало звон Гиббса по
                            // всей плоскости на уровне −40…−50 дБ.
                            downsampleSourceConservative(srcSub[b], fineBlock.ny, fineBlock.nz,
                                                         dense, baseBlock.ny, baseBlock.nz);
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

                // Внутреннее отражение на выходной границе диэлектрика.
                // Прямой проход 1 подсвечивает волну, дошедшую до задней
                // грани; она частично отражается обратно в материал (r21)
                // и распространяется обратным проходом 2 уже внутри
                // диэлектрика. На передней грани волна снова частично
                // отражается внутрь — это даёт источник для прохода 3 и
                // учитывает первый цикл многократных отражений (Фабри–Перо).
                // Непрозрачные объекты внутреннего отражения не имеют.
                if (multiPass && passCollectNext && sourceObjectAt(xMidPhys) && passNextSources) {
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
                    const int subCount = std::clamp(
                        static_cast<int>(std::ceil(stepWidth / (res.wavelength / 24.0))), 1, 8);
                    std::vector<std::vector<Complex>> srcSub(static_cast<size_t>(subCount));
                    std::vector<double> binWeight(static_cast<size_t>(subCount), 0.0);
                    std::vector<double> binXWeight(static_cast<size_t>(subCount), 0.0);
                    std::vector<bool> binUsed(static_cast<size_t>(subCount), false);
                    const double oy = 0.25 * dyLocal;
                    const double oz = 0.25 * dzLocal;
                    const Vec3 incidentDir =
                        passBackward ? Vec3{-1.0, 0.0, 0.0} : Vec3{1.0, 0.0, 0.0};
                    const double centerJ = static_cast<double>(bNy / 2);
                    for (const ObjectGeometry& obj : objects) {
                        if (!obj.enabled || obj.opaque || std::norm(obj.n2minus1) == 0.0)
                            continue;
                        if (!objectNeedsPass(obj, passIndex))
                            continue;
                        if (stepHi < obj.minX - epsX || stepLo > obj.maxX + epsX)
                            continue;
                        const int jMin = std::max(
                            1, static_cast<int>(std::ceil(centerJ + (obj.minY - oy) / dyLocal)));
                        const int jMax = std::min(
                            bNy - 2,
                            static_cast<int>(std::floor(centerJ + (obj.maxY + oy) / dyLocal)));
                        if (jMin > jMax)
                            continue;
                        for (int j = jMin; j <= jMax; ++j) {
                            const double y = (j - bNy / 2) * dyLocal;
                            const double h = blk.hNode[static_cast<size_t>(j)];
                            const double ysSub[2] = {y - oy, y + oy};
                            double hGeomSub[2] = {h, h};
                            if (obj.terrainFoundation) {
                                for (int iy = 0; iy < 2; ++iy)
                                    hGeomSub[iy] =
                                        sampleTerrain(cfg.terrain, xMidPhys, ysSub[iy]).h;
                            }
                            const double zBottom =
                                obj.terrainFoundation ? (h + obj.terrainGapM) : obj.minZ;
                            const double zTop = obj.terrainFoundation ? obj.zTop : obj.maxZ;
                            const int mMin = std::max(
                                0, static_cast<int>(std::ceil((zBottom - h - oz) / dzLocal)));
                            const int mMax = std::min(
                                bNz - 2, static_cast<int>(std::floor((zTop - h + oz) / dzLocal)));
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
                                        const ObjectXIntervals intervals =
                                            objectXIntervals(obj, ys, zs, hGeom);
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
                                            const TerrainSample tsHit =
                                                sampleTerrain(cfg.terrain, xHit, ys);
                                            const Vec3 nrm =
                                                obj.terrainFoundation
                                                    ? objectNormal(obj, xHit, ys, zs, tsHit.h,
                                                                   tsHit.hx, tsHit.hy)
                                                    : objectNormal(obj, xHit, ys, zs, h);
                                            const Complex refl = objectInternalReflectionCoeffAt(
                                                obj, xHit, ys, zs, tsHit.h, cfg.polarization, nrm,
                                                incidentDir);
                                            if (std::norm(refl) == 0.0)
                                                continue;
                                            const Complex phaseFactor =
                                                !passBackward
                                                    ? reflectionPhaseForwardToBackward(k0, cfg.xMax,
                                                                                       xHit)
                                                    : reflectionPhaseBackwardToForward(k0, cfg.xMax,
                                                                                       xHit);
                                            const Complex coef = wideReflectCorr
                                                                     ? (0.25 * refl * phaseFactor)
                                                                     : Complex(0.0, 0.0);
                                            const Complex val =
                                                wideReflectCorr
                                                    ? coef * un[idx]
                                                    : (0.25 * refl * un[idx]) * phaseFactor;
                                            if (std::norm(val) == 0.0)
                                                continue;
                                            const int b =
                                                std::clamp(static_cast<int>((xHit - stepLo) /
                                                                            stepWidth * subCount),
                                                           0, subCount - 1);
                                            if (srcSub[static_cast<size_t>(b)].empty())
                                                srcSub[static_cast<size_t>(b)].assign(
                                                    cells, Complex(0.0, 0.0));
                                            srcSub[static_cast<size_t>(b)][idx] +=
                                                wideReflectCorr ? coef : val;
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
                        blk.applyWideAngleSourceShift(shiftedUn, wideAccum + step,
                                                      std::max(1, liveWorkers()));
                        inc = &shiftedUn;
                    }
                    for (int b = 0; b < subCount; ++b) {
                        const size_t ub = static_cast<size_t>(b);
                        if (!binUsed[ub] || srcSub[ub].empty())
                            continue;
                        SourceLayer layer;
                        const double middle = stepLo + (b + 0.5) * stepWidth / subCount;
                        const double xLayerPhys =
                            binWeight[ub] > 0.0 ? binXWeight[ub] / binWeight[ub] : middle;
                        layer.injectS = passBackward ? xLayerPhys : (cfg.xMax - xLayerPhys);
                        std::vector<Complex> dense;
                        if (wideReflectCorr) {
                            std::vector<Complex> srcField(cells);
                            for (size_t i = 0; i < cells; ++i)
                                srcField[i] = (*inc)[i] * srcSub[ub][i];
                            if (stepOnFine) {
                                downsampleSourceConservative(srcField, fineBlock.ny, fineBlock.nz,
                                                             dense, baseBlock.ny, baseBlock.nz);
                            } else {
                                dense = std::move(srcField);
                            }
                        } else if (stepOnFine) {
                            downsampleSourceConservative(srcSub[ub], fineBlock.ny, fineBlock.nz,
                                                         dense, baseBlock.ny, baseBlock.nz);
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

                u.swap(un);
                if (cfg.spectralSlope)
                    blk.applySlopeShear(u, step, prof);

                const double xNew = x + step;
                const bool targetOrLiveCross = targetOrLiveCrossAt(xNew);
                const bool needBase =
                    stepOnFine && (targetOrLiveCross || (passAdaptive && xNew < passSEnd - epsX &&
                                                         !insidePassObject(xNew)));

                if (cfg.wideAngle) {
                    wideAccum += step;
                    bool flushNow = wideAccum >= wideBatchMax - epsX || xNew >= passSEnd - epsX;
                    if (!flushNow && (stepOnFine ? needBase : targetOrLiveCross))
                        flushNow = true;
                    if (!flushNow && subdiv > 0)
                        flushNow = true;
                    if (!flushNow && multiPass && passInjLayers &&
                        passInjIdx < passInjLayers->size() &&
                        (*passInjLayers)[passInjIdx].injectS <= xNew + epsX)
                        flushNow = true;
                    if (!flushNow && nextObjectBoundary(x) <= step + epsX)
                        flushNow = true;
                    if (flushNow)
                        flushWideAngle();
                }
                const int pmlW = std::max(0, blk.pmlWidth);
                const int pmlTopZ = blk.nz - pmlW;
                // Сеточная «шахматка» в верхнем PML: короткие моды
                // гасятся пятиточечным фильтром внутри поглощающего слоя.
                detail::filterPmlCheckerboard(u, blk.ny, blk.nz, pmlW, blk.pmlFilterBuf);
                // Предохранитель пассивности PML: гасит разгон в слое, не
                // трогая рабочую область (см. detail::applyPmlGuard). Размеры
                // сетки он проверяет сам и молчит, если слоя нет.
                const detail::PmlGuardStats gs =
                    detail::applyPmlGuard(u, blk.ny, blk.nz, pmlW, pmlTopZ);
                if (gs.columns > 0) {
                    ++res.pmlGuardEvents;
                    res.pmlGuardHits += gs.columns;
                }
                if (gs.columns > 0 && (x + step) - lastPmlGuardX >= 10.0) {
                    const double xAtPhys = passPhysX(x + step);
                    std::ostringstream os;
                    os << "PML на " << xAtPhys << " м: ";
                    if (gs.nonFinite)
                        os << "нечисловое поле в слое обнулено";
                    else
                        os << "разгон в слое: поле в слое выше максимума рабочей линии на "
                           << (20.0 * std::log10(gs.worstRatio)) << " дБ (×" << gs.worstRatio
                           << ")";
                    os << " в столбцах: " << gs.columns
                       << " — избыток погашен в слое, рабочая область не тронута";
                    if (gs.floored)
                        os << " (опора — нижний предел: вход в столбцах ниже порога)";
                    pwe::logging::warn(os.str());
                    lastPmlGuardX = x + step;
                }

                // Непрозрачный объект: спектральные поправки и предохранитель
                // могли внести поле внутрь маски; полностью занятые ячейки
                // обнуляем, чтобы тень оставалась чистой в срезах и на
                // следующем шаге. Дробные пограничные ячейки не трогаем:
                // их уже учла смешанная строка схемы, а повторное умножение
                // на (1−f) каждый шаг работало бы как лишнее поглощение.
                // Маска актуальна только для шага, середина которого внутри
                // объекта (вне объекта буфер мог остаться с прошлого шага).
                if (fieldObjectAt(xMidPhys) && hasOpaquePassObject() &&
                    !blk.scratch.objectMask.empty()) {
                    const int bNy = blk.ny;
                    const int bNz = blk.nz;
                    const std::vector<float>& objectMask = blk.scratch.objectMask;
                    for (int j = 1; j < bNy - 1; ++j) {
                        const size_t row = static_cast<size_t>(j) * bNz;
                        for (int m = 0; m <= bNz - 2; ++m) {
                            const size_t idx = row + static_cast<size_t>(m);
                            if (objectMask[idx] >= 1.0f - 1.0e-6f)
                                u[idx] = Complex(0.0, 0.0);
                        }
                    }
                }

                // Синхронизация поля базовой сетки для срезов и живой карты.
                // Внутри объекта шаг по X сильно дробится, а перенос с
                // уточнённой сетки через БПФ дорог, поэтому на уточнённой
                // сетке понижаем поле лениво — только когда шаг пересекает
                // метку среза, кадр живой карты или границу выхода из объекта.
                if (stepOnFine) {
                    ++objectRefineSteps;
                    if (needBase) {
                        const int workers = std::max(1, liveWorkers());
                        if (baseCurrValid) {
                            basePrev = baseCurr;
                        } else {
                            resampleGridField(un, fineBlock.ny, fineBlock.nz, basePrev,
                                              baseBlock.ny, baseBlock.nz, workers, k0, baseBlock.dy,
                                              baseBlock.dz);
                            zeroFieldEdges(basePrev, baseBlock.ny, baseBlock.nz);
                        }
                        resampleGridField(u, fineBlock.ny, fineBlock.nz, baseCurr, baseBlock.ny,
                                          baseBlock.nz, workers, k0, baseBlock.dy, baseBlock.dz);
                        zeroFieldEdges(baseCurr, baseBlock.ny, baseBlock.nz);
                        baseCurrValid = true;
                    } else {
                        baseCurrValid = false;
                    }
                } else {
                    basePrev = un;
                    baseCurr = u;
                    baseCurrValid = true;
                }

                x += step;
                publishX(passPhysX(x));
                ++steps;
                res.minDx = std::min(res.minDx, step);
                // Слой, пришедшийся ровно на новый узел x, впрыскиваем до
                // накопления срезов: иначе срез на этой дальности запомнил бы
                // поле без только что добавленного источника.
                injectAtCurrent();
                totalIterations += iters;
                if (subdiv > 0) {
                    res.refinedSteps += subdiv;
                    res.minDx = std::min(res.minDx, step);
                    if (x - lastSubdivLogX >= 10.0) {
                        const double xPrevPhys = passPhysX(xPrev);
                        std::ostringstream os;
                        os << "Дробление шага по X на " << xPrevPhys << " м: " << subdiv
                           << " раз(а), шаг " << step << " м (номинал " << dxStep << " м)";
                        pwe::logging::warn(os.str());
                        lastSubdivLogX = x;
                    }
                }

                if (!multiPass) {
                    while (nextTarget < targets.size() && x >= targets[nextTarget] - epsX) {
                        // Вес текущего шага для среза: 1 — срез ровно на узле,
                        // 0 — срез ровно на предыдущем узле.
                        const double w = std::clamp(
                            (targets[nextTarget] - xPrev) / std::max(x - xPrev, 1.0e-12), 0.0, 1.0);
                        sliceBuilder.capture(res, targets[nextTarget], w);
                        ++nextTarget;
                    }
                } else {
                    const double xPrevPhys = passPhysX(xPrev);
                    const double xCurrPhys = passPhysX(x);
                    const double denom = xCurrPhys - xPrevPhys;
                    const double lo = std::min(xPrevPhys, xCurrPhys);
                    const double hi = std::max(xPrevPhys, xCurrPhys);
                    for (size_t k = 0; k < targets.size(); ++k) {
                        if (passTargetDone[k])
                            continue;
                        const double t = targets[k];
                        if (t < lo - epsX || t > hi + epsX)
                            continue;
                        const double w = (std::abs(denom) > 1.0e-15)
                                             ? std::clamp((t - xPrevPhys) / denom, 0.0, 1.0)
                                             : 1.0;
                        Complex factor(1.0, 0.0);
                        if (passBackward)
                            factor = reflectionPhaseBackwardSlice(k0, cfg.xMax, t);
                        std::vector<Complex>& acc = accumFields[k];
                        for (size_t idx = 0; idx < acc.size(); ++idx) {
                            const Complex v = (1.0 - w) * basePrev[idx] + w * baseCurr[idx];
                            acc[idx] += factor * v;
                        }
                        ++targetContrib[k];
                        passTargetDone[k] = true;
                    }
                }

                if (live && liveStep > 0.0 && (!multiPass || (passIndex == 1 && !passBackward))) {
                    // Живая карта: отдаём срез на каждой метке, которую прошёл
                    // шаг. Поле интерполируется внутри шага, поэтому карта
                    // движется плавно, даже если dx крупнее метки.
                    // Опорное поле для кадра не нужно, если режим вывода его
                    // не использует (см. SolverConfig::skipLiveReference).
                    const bool liveReference =
                        !cfg.skipLiveReference ||
                        !cfg.skipLiveReference->load(std::memory_order_relaxed);
                    while (nextLive < passSEnd - epsX && nextLive <= x + epsX) {
                        const double w =
                            std::clamp((nextLive - xPrev) / std::max(x - xPrev, 1.0e-12), 0.0, 1.0);
                        const auto tLive = Clock::now();
                        live(std::make_shared<const FieldSlice>(
                            sliceBuilder.build(nextLive, w, false, liveReference)));
                        prof.live += since(tLive);
                        ++prof.liveFrames;
                        nextLive += liveStep;
                    }
                }

                if (progress || progressInfo) {
                    // Динамический вес кадров живой карты: измеряем темп
                    // не-живых шагов на единицу статической работы и
                    // переводим потраченное/оставшееся время кадров в те же
                    // единицы. Так доля прогресса остаётся пропорциональна
                    // реальному времени и при разном числе потоков (кадры
                    // масштабируются хуже SOR), и при разных dx/сетке.
                    double liveWorkNow = 0.0;
                    double liveWorkTotal = 0.0;
                    if (passHasLive && prof.liveFrames > 0 && prof.live > 0.0) {
                        const double wDone1 = pass1WorkDone(x);
                        const double wallSec =
                            std::chrono::duration<double>(Clock::now() - tPassWall).count();
                        const double nonLiveSec = wallSec - prof.live;
                        if (wDone1 > 0.0 && nonLiveSec > 0.0) {
                            const double secPerWork = nonLiveSec / wDone1;
                            if (secPerWork > 0.0) {
                                const long framesTotal =
                                    std::max<long>(passLiveFramesTotal, prof.liveFrames);
                                const double livePerFrame =
                                    prof.live / static_cast<double>(prof.liveFrames);
                                liveWorkNow = prof.live / secPerWork;
                                liveWorkTotal = livePerFrame * framesTotal / secPerWork;
                            }
                        }
                    }
                    char note[224];
                    const double avgIter = (steps > 0) ? totalIterations / steps : 0.0;
                    const double localFrac = passLocalFraction(passIndex, x);
                    if (!multiPass) {
                        double fraction = pass1WorkFraction(x);
                        if (liveWorkTotal > 0.0 || liveWorkNow > 0.0) {
                            const double wDone1 = pass1WorkDone(x);
                            const double total = passWeight[1] + liveWorkTotal;
                            fraction = (wDone1 + liveWorkNow) / std::max(total, 1.0e-12);
                        }
                        std::snprintf(note, sizeof(note),
                                      "Марш по X: %.1f м, поле %.1f дБ, ср. %.0f итер./шаг", x,
                                      20.0 * std::log10(std::max(maxAbs, 1.0e-30)), avgIter);
                        emitProgress(fraction, note, localFrac);
                    } else {
                        double fraction;
                        if (passIndex == 1 && (liveWorkTotal > 0.0 || liveWorkNow > 0.0)) {
                            const double wDone1 = pass1WorkDone(x);
                            const double total = totalPassWeight + liveWorkTotal;
                            fraction = (wDone1 + liveWorkNow) / std::max(total, 1.0e-12);
                        } else {
                            fraction = weightedFraction(passIndex, localFrac);
                        }
                        const double xNote = passPhysX(x);
                        if (autoPasses)
                            std::snprintf(
                                note, sizeof(note),
                                "Проход %d/авто: %.1f м, поле %.1f дБ, ср. %.0f итер./шаг",
                                passIndex, xNote, 20.0 * std::log10(std::max(maxAbs, 1.0e-30)),
                                avgIter);
                        else
                            std::snprintf(note, sizeof(note),
                                          "Проход %d/%d: %.1f м, поле %.1f дБ, ср. %.0f итер./шаг",
                                          passIndex, requestedPasses, xNote,
                                          20.0 * std::log10(std::max(maxAbs, 1.0e-30)), avgIter);
                        emitProgress(fraction, note, localFrac);
                    }
                }
            }

            flushWideAngle();
            if (!multiPass) {
                while (nextTarget < targets.size()) {
                    sliceBuilder.capture(res, targets[nextTarget], 1.0);
                    ++nextTarget;
                }
            } else {
                injectAtCurrent();
                for (size_t k = 0; k < targets.size(); ++k) {
                    if (passTargetDone[k])
                        continue;
                    Complex factor(1.0, 0.0);
                    if (passBackward)
                        factor = reflectionPhaseBackwardSlice(k0, cfg.xMax, targets[k]);
                    std::vector<Complex>& acc = accumFields[k];
                    for (size_t idx = 0; idx < acc.size(); ++idx)
                        acc[idx] += factor * baseCurr[idx];
                    ++targetContrib[k];
                    passTargetDone[k] = true;
                }
            }
            return false;
        };

        if (multiPass) {
            std::ostringstream os;
            if (autoPasses) {
                os << "Решатель: учёт отражений от объекта включён; режим авто (до "
                   << requestedPasses << " проходов, порог нормы источников "
                   << (kAutoReflectionNormRatio * 100.0) << "% от первого отражения)";
            } else {
                os << "Решатель: учёт отражений от объекта включён; проходов=" << requestedPasses
                   << (requestedPasses >= 2 ? " (прямой + обратный" : "")
                   << (requestedPasses >= 3 ? " + прямой)" : (requestedPasses >= 2 ? ")" : ""));
            }
            pwe::logging::event(os.str());
        }

        // Если и восьмой доли шага не хватило, уменьшаем номинальный шаг
        // (до двух раз) и продолжаем с последнего удачного места: поле,
        // срезы и прогресс сохраняются — терять уже посчитанное незачем,
        // а уменьшать шаг по X с самого начала бессмысленно, если проблема
        // в одном участке трассы.
        bool diverged = false;
        int totalStepsAll = 0;
        double totalIterAll = 0.0;
        double minDxAll = cfg.dx;
        double effectiveDxAll = cfg.dx;
        int totalSorFailures = 0;
        // Работа кадров живой карты в тех же единицах, что и passWeight, по
        // факту замера (кадры равномерны по трассе, но их стоимость меняется
        // с числом потоков и сеткой). Добавляется к весу первого прохода после
        // его окончания, чтобы отражённые проходы не «прыгали» по прогрессу.
        double pass1LiveWork = 0.0;
        for (passIndex = 1; passIndex <= requestedPasses; ++passIndex) {
            passBackward = (passIndex % 2 == 0);
            passAdaptive = adaptive && (passIndex == 1);
            passSStart = passBackward ? 0.0 : cfg.x0;
            passSEnd = passBackward ? (cfg.xMax - cfg.x0) : cfg.xMax;
            passCollectNext = multiPass && passIndex < requestedPasses;
            passNextSources = nullptr;
            passInjLayers = nullptr;
            passInjIdx = 0;
            if (multiPass) {
                if (passIndex == 1) {
                    reflectionSourcesA.clear();
                    passNextSources = &reflectionSourcesA;
                } else {
                    if (!pendingSources || pendingSources->empty())
                        break;
                    std::sort(pendingSources->begin(), pendingSources->end(),
                              [](const SourceLayer& a, const SourceLayer& b) {
                                  return a.injectS < b.injectS;
                              });
                    passSStart = std::max(passSStart, pendingSources->front().injectS);
                    passInjLayers = pendingSources;
                    if (passIndex < requestedPasses) {
                        std::vector<SourceLayer>* next = (pendingSources == &reflectionSourcesA)
                                                             ? &reflectionSourcesB
                                                             : &reflectionSourcesA;
                        next->clear();
                        passNextSources = next;
                    }
                }
            }

            active = &baseBlock;
            fineActive = false;
            passObjects.clear();
            if (!multiPass || passIndex == 1) {
                passObjects = objects;
            } else {
                // В отражённых проходах диэлектрик остаётся средой для шага
                // поля: внутренняя волна распространяется в нём с фазой,
                // поглощением и преломлением (это нужно для многократных
                // отражений внутри объекта). Непрозрачные объекты для шага
                // поля по-прежнему прозрачны — их вклад задаётся источником
                // на границе, который должен беспрепятственно выйти наружу.
                for (const ObjectGeometry& o : objects) {
                    if (!o.opaque && std::norm(o.n2minus1) > 0.0) {
                        passObjects.push_back(o);
                    } else if (passIndex < requestedPasses && objectNeedsPass(o, passIndex)) {
                        ObjectGeometry transparent = o;
                        transparent.opaque = false;
                        transparent.n2minus1 = Complex(0.0, 0.0);
                        passObjects.push_back(transparent);
                    }
                }
            }
            // Стоимость отражённого прохода по участкам: каждая точка
            // впрыска слоя-источника заставляет марш сделать отдельный шаг,
            // даже если соседние слои стоят ближе фазового лимита dx. Без
            // этого веса проходы 2…N с тысячами слоёв выглядели в прогрессе
            // в разы дешевле реального времени и ETA уезжала на десятки
            // минут. Первый проход уже взвешен своим pass1WorkCum.
            if (passIndex > 1) {
                passWorkCuts.clear();
                passWorkCum.clear();
                std::vector<double> cuts;
                cuts.reserve(2 + 2 * objects.size() + (passInjLayers ? passInjLayers->size() : 0));
                cuts.push_back(passSStart);
                cuts.push_back(passSEnd);
                for (const ObjectGeometry& o : objects) {
                    if (!o.enabled)
                        continue;
                    double a = passBackward ? (cfg.xMax - o.maxX) : o.minX;
                    double b = passBackward ? (cfg.xMax - o.minX) : o.maxX;
                    a = std::clamp(a, passSStart, passSEnd);
                    b = std::clamp(b, passSStart, passSEnd);
                    if (a > passSStart + epsX && a < passSEnd - epsX)
                        cuts.push_back(a);
                    if (b > passSStart + epsX && b < passSEnd - epsX)
                        cuts.push_back(b);
                }
                if (passInjLayers) {
                    for (const SourceLayer& layer : *passInjLayers) {
                        const double s = layer.injectS;
                        if (s > passSStart + epsX && s < passSEnd - epsX)
                            cuts.push_back(s);
                    }
                }
                std::sort(cuts.begin(), cuts.end());
                cuts.erase(
                    std::unique(cuts.begin(), cuts.end(),
                                [](double a, double b) { return std::abs(a - b) < 1.0e-12; }),
                    cuts.end());
                passWorkCuts = cuts;
                passWorkCum.assign(cuts.size(), 0.0);
                const auto reflectedStepLimit = [&](double xPhys) {
                    double lim = cfg.dx;
                    for (const ObjectGeometry& o : objects) {
                        if (!o.enabled || o.opaque || !(std::norm(o.n2minus1) > 0.0))
                            continue;
                        if (xPhys < o.minX - 1.0e-9 || xPhys > o.maxX + 1.0e-9)
                            continue;
                        lim = std::min(
                            lim, objectAxialStepLimit(o, res.wavelength, cfg.grid.qualityDiv));
                    }
                    if (multiPass) {
                        for (const ObjectGeometry& o : objects) {
                            if (!o.enabled || !objectNeedsPass(o, passIndex))
                                continue;
                            if (xPhys < o.minX - 1.0e-9 || xPhys > o.maxX + 1.0e-9)
                                continue;
                            const double radius = objectCurvatureRadiusAlongX(o);
                            if (!std::isfinite(radius) || !(radius > 0.0))
                                continue;
                            double stepCurv = radius * (1.0 - std::cos(0.22));
                            stepCurv = std::max(stepCurv, res.wavelength / 30.0);
                            lim = std::min(lim, stepCurv);
                        }
                    }
                    return std::max(lim, 1.0e-12);
                };
                for (size_t k = 1; k < passWorkCuts.size(); ++k) {
                    const double a = passWorkCuts[k - 1];
                    const double b = passWorkCuts[k];
                    const double length = b - a;
                    double work = 0.0;
                    if (length > 0.0) {
                        const double xPhys = passPhysX(0.5 * (a + b));
                        const double stepLimit = reflectedStepLimit(xPhys);
                        const double factor =
                            objectMarchWorkFactor(objects, xPhys, res.wavelength, cfg.dx, 1.0,
                                                  multiPass, cfg.grid.qualityDiv);
                        work = std::max(length, stepLimit) * factor;
                    }
                    passWorkCum[k] = passWorkCum[k - 1] + work;
                }
            }

            x = passSStart;
            publishX(passPhysX(x));
            steps = 0;
            totalIterations = 0.0;
            nextTarget = 0;
            passTargetDone.assign(targets.size(), false);
            if (multiPass && passIndex > 1) {
                if (passBackward) {
                    // Обратный проход начинается с первого источника и идёт в
                    // сторону уменьшения физической x: срезы правее начала
                    // (за объектом по дальности) он не пересечёт — вклад нулевой.
                    const double startPhys = passPhysX(passSStart);
                    for (size_t k = 0; k < targets.size(); ++k) {
                        if (startPhys < targets[k] - epsX) {
                            passTargetDone[k] = true;
                            ++targetContrib[k];
                        }
                    }
                } else {
                    // Прямой отражённый проход начинается с первого источника:
                    // срезы левее начала в его марш не попадают.
                    for (size_t k = 0; k < targets.size(); ++k) {
                        if (targets[k] < passSStart - epsX) {
                            passTargetDone[k] = true;
                            ++targetContrib[k];
                        }
                    }
                }
            }
            if (passIndex == 1) {
                u = source.field;
            } else {
                u.assign(static_cast<size_t>(baseBlock.ny) * static_cast<size_t>(baseBlock.nz),
                         Complex(0.0, 0.0));
            }
            un = u;
            basePrev = u;
            baseCurr = u;
            baseCurrValid = true;
            lastFailure = MarchFailure::None;
            lastFailureX = passSStart;
            lastPmlGuardX = passSStart - 1.0e9;
            maxFieldSeen = 0.0;
            failedStep = 0.0;
            sorFailures = 0;
            fieldFailures = 0;
            lastPeakDesc.clear();
            lastPeakInPml = false;

            // Начальное переключение сетки, если объект начинается у начала
            // прохода.
            if (passAdaptive && !fineActive && x <= passSStart + epsX && insidePassObject(x))
                switchToFine();

            // Начало прохода — отдельная строка журнала: между «проход N
            // завершён» и первым «Прогресс ...» следующего прохода может
            // пройти заметное время (сортировка источников, марш внутри
            // диэлектрика до первого изменения доли прогресса), и без неё
            // журнал выглядит так, будто расчёт завис.
            {
                std::ostringstream os;
                os << "Решатель: проход " << passIndex;
                if (autoPasses)
                    os << " (авто)";
                else if (requestedPasses > 1)
                    os << "/" << requestedPasses;
                os << " начат: " << (passBackward ? "обратный" : "прямой") << ", x "
                   << passPhysX(passSStart) << " → " << passPhysX(passSEnd) << " м";
                if (passInjLayers) {
                    size_t points = 0;
                    for (const SourceLayer& layer : *passInjLayers)
                        points += layer.entries.size();
                    os << "; слоёв-источников=" << passInjLayers->size() << " (точек=" << points
                       << ")";
                }
                pwe::logging::event(os.str());
            }

            // Живая карта строится только в прямом первом проходе. Считаем
            // полное число кадров и время прохода, чтобы доля прогресса
            // включала их реальную стоимость, а не только шаги SOR.
            tPassWall = Clock::now();
            passHasLive =
                live && (!multiPass || (passIndex == 1 && !passBackward)) && passSEnd > passSStart;
            passLiveFramesTotal = 0;
            if (passHasLive) {
                const double liveStep = std::max(1.0, (passSEnd - passSStart) / kMaxLiveFrames);
                for (double nx = passSStart + liveStep; nx < passSEnd - epsX; nx += liveStep)
                    ++passLiveFramesTotal;
            }

            diverged = false;
            res.effectiveDx = cfg.dx;
            res.minDx = cfg.dx;
            for (int attempt = 0;; ++attempt) {
                diverged = march(res.effectiveDx);
                if (!diverged || res.canceled)
                    break;
                if (attempt >= kMaxRefinements)
                    break;

                const double failedAtLocal = lastFailureX;
                const double failedAt = passPhysX(failedAtLocal);
                const double failedLocalFrac = passLocalFraction(passIndex, failedAtLocal);
                const double failedFraction = weightedFraction(passIndex, failedLocalFrac);
                {
                    std::ostringstream os;
                    if (lastFailure == MarchFailure::Field) {
                        os << "Поле на " << failedAt
                           << " м: |u| = " << (20.0 * std::log10(std::max(maxFieldSeen, 1.0e-30)))
                           << " дБ превысило жёсткий предел "
                           << (20.0 * std::log10(kRunawayFieldAbs)) << " дБ";
                        if (!lastPeakDesc.empty())
                            os << " (" << lastPeakDesc << ")";
                    } else {
                        os << "Шаг по X не сошёлся на " << failedAt << " м даже после дробления ("
                           << res.refinedSteps << " дроблений, последний шаг " << failedStep
                           << " м, minDx=" << res.minDx << " м)";
                    }
                    os << "; продолжаю с этого места с шагом " << (res.effectiveDx * 0.5)
                       << " м (пройдено " << (failedFraction * 100.0) << "%)";
                    pwe::logging::warn(os.str());
                }

                // Поле u и срез уже стоят на x: меняем только шаг.
                res.effectiveDx *= 0.5;
                res.minDx = res.effectiveDx;
                sorFailures = 0;
                fieldFailures = 0;
                maxFieldSeen = 0.0;

                if (progress || progressInfo) {
                    char note[192];
                    if (!multiPass) {
                        std::snprintf(note, sizeof(note),
                                      "Шаг по X уменьшен до %.3f м, продолжаю с %.1f м",
                                      res.effectiveDx, failedAt);
                    } else if (autoPasses) {
                        std::snprintf(
                            note, sizeof(note),
                            "Проход %d/авто: шаг по X уменьшен до %.3f м, продолжаю с %.1f м",
                            passIndex, res.effectiveDx, failedAt);
                    } else {
                        std::snprintf(
                            note, sizeof(note),
                            "Проход %d/%d: шаг по X уменьшен до %.3f м, продолжаю с %.1f м",
                            passIndex, requestedPasses, res.effectiveDx, failedAt);
                    }
                    emitProgress(failedFraction, note, failedLocalFrac);
                }
            }

            // Замер работы живой карты за первый проход переносим в вес
            // прохода для многопроходного расчёта: остаток после него будет
            // считаться от уже накопленной доли без скачка.
            if (passIndex == 1 && passHasLive && prof.liveFrames > 0 && prof.live > 0.0 &&
                passWeight[1] > 0.0) {
                const double wallSec =
                    std::chrono::duration<double>(Clock::now() - tPassWall).count();
                const double nonLiveSec = wallSec - prof.live;
                if (nonLiveSec > 0.0) {
                    const double secPerWork = nonLiveSec / passWeight[1];
                    if (secPerWork > 0.0) {
                        const long framesTotal =
                            std::max<long>(passLiveFramesTotal, prof.liveFrames);
                        const double livePerFrame =
                            prof.live / static_cast<double>(prof.liveFrames);
                        pass1LiveWork = livePerFrame * framesTotal / secPerWork;
                    }
                }
            }

            totalStepsAll += steps;
            totalIterAll += totalIterations;
            minDxAll = std::min(minDxAll, res.minDx);
            effectiveDxAll = std::min(effectiveDxAll, res.effectiveDx);
            totalSorFailures += sorFailures;
            passesPerformed = passIndex;

            if (multiPass) {
                std::vector<SourceLayer>* outgoing = passNextSources;
                const size_t generated = outgoing ? outgoing->size() : 0;
                std::ostringstream os;
                os << "Решатель: проход " << passIndex;
                if (autoPasses)
                    os << " (авто)";
                else
                    os << "/" << requestedPasses;
                os << " завершён";
                if (passCollectNext)
                    os << "; слоёв-источников=" << generated;
                if (autoPasses && passIndex >= 2 && outgoing && !outgoing->empty() &&
                    firstReflectionNorm > 0.0) {
                    const double ratio = sourceLayersNorm(*outgoing) / firstReflectionNorm;
                    os << "; норма следующих=" << (ratio * 100.0) << "% от первого отражения";
                }
                pwe::logging::event(os.str());

                if (passCollectNext && outgoing && outgoing->empty()) {
                    if (passIndex == 1) {
                        pwe::logging::event("Решатель: источников отражения не возникло; "
                                            "отражённые проходы пропущены");
                        for (int k = 2; k <= requestedPasses; ++k)
                            passWeight[static_cast<size_t>(k)] = 0.0;
                        refreshTotalPassWeight();
                        emitProgress(1.0, "Отражения: источников не возникло", 1.0);
                    } else {
                        std::ostringstream skip;
                        skip << "Решатель: источников следующего отражения не возникло; проход "
                             << (passIndex + 1) << " пропущен";
                        if (autoPasses)
                            skip << " (авто-режим завершён)";
                        pwe::logging::event(skip.str());
                        for (int k = passIndex + 1; k <= requestedPasses; ++k)
                            passWeight[static_cast<size_t>(k)] = 0.0;
                        refreshTotalPassWeight();
                        if (autoPasses)
                            emitProgress(1.0, "Авто: источников отражения больше нет", 1.0);
                        else if (passIndex == 2 && requestedPasses == 3)
                            emitProgress(1.0, "Повторное отражение: источников не возникло", 1.0);
                        else
                            emitProgress(1.0, "Отражения: источников не возникло", 1.0);
                    }
                    break;
                }
                if (passIndex == 1) {
                    firstReflectionNorm = sourceLayersNorm(reflectionSourcesA);
                } else if (autoPasses && passCollectNext && outgoing && !outgoing->empty()) {
                    const double nextNorm = sourceLayersNorm(*outgoing);
                    const double ratio =
                        (firstReflectionNorm > 0.0) ? nextNorm / firstReflectionNorm : 0.0;
                    if (ratio <= kAutoReflectionNormRatio) {
                        std::ostringstream stopped;
                        stopped << "Решатель: авто-проходы остановлены после прохода " << passIndex
                                << ": норма источников следующего прохода " << (ratio * 100.0)
                                << "% от первого отражения (порог "
                                << (kAutoReflectionNormRatio * 100.0) << "%)";
                        pwe::logging::event(stopped.str());
                        for (int k = passIndex + 1; k <= requestedPasses; ++k)
                            passWeight[static_cast<size_t>(k)] = 0.0;
                        refreshTotalPassWeight();
                        autoEstimatedLeft = 0;
                        emitProgress(1.0, "Авто: отражения сошлись", 1.0);
                        break;
                    }
                    // Оценка числа оставшихся проходов по спаду нормы
                    // источников. После прохода 2 спада ещё не с чем
                    // сравнить, поэтому берём типичный шаг ~0,25; дальше
                    // отношение соседних норм уточняется по факту. Это
                    // только подсказка для ETA: расчёт по-прежнему идёт до
                    // порога 2 % или предела проходов.
                    double q = 0.25;
                    if (autoPrevRatio > 0.0 && ratio > 0.0) {
                        q = std::clamp(ratio / autoPrevRatio, 0.05, 0.95);
                    }
                    int m = 1;
                    if (ratio > kAutoReflectionNormRatio) {
                        const double v = std::log(kAutoReflectionNormRatio / ratio) / std::log(q);
                        m = std::max(1, static_cast<int>(std::ceil(v - 1.0e-12)));
                    }
                    const int remainingPasses = std::max(0, requestedPasses - passIndex);
                    m = std::clamp(m, 1, std::max(1, remainingPasses));
                    // m — сколько ещё проходов включая ближайший; после
                    // ближайшего останется m - 1.
                    autoEstimatedLeft = std::max(0, m - 1);
                    autoPrevRatio = ratio;
                }
                if (autoPasses && passIndex == requestedPasses) {
                    std::ostringstream cap;
                    if (requestedPasses < kAutoReflectionMaxPasses)
                        cap << "Решатель: авто-режим завершён после " << requestedPasses
                            << " проходов (дальнейшие отражения для данной геометрии "
                               "не возникают)";
                    else
                        cap << "Решатель: авто-режим достиг предела " << requestedPasses
                            << " проходов; дальнейшие отражения не учитываются";
                    pwe::logging::event(cap.str());
                }
                pendingSources = passNextSources;
            }
            if (passIndex == 1 && pass1LiveWork > 0.0) {
                passWeight[1] += pass1LiveWork;
                refreshTotalPassWeight();
            }
            if (diverged || res.canceled)
                break;
        }

        res.steps = totalStepsAll;
        res.reflectionPassesUsed = passesPerformed;
        res.wideAngleCalls = prof.wideCalls;
        res.wideAngleSec = prof.wide;
        res.liveSec = prof.live;
        res.liveFrames = prof.liveFrames;
        res.objectRefineSteps = objectRefineSteps;
        res.avgSorIterations = (totalStepsAll > 0) ? totalIterAll / totalStepsAll : 0.0;
        res.sorFailures = totalSorFailures;
        res.effectiveDx = effectiveDxAll;
        res.minDx = minDxAll;
        res.ok = !res.canceled;

        // Итоговые срезы многопроходного расчёта: поле уже просуммировано
        // по пройденным проходам с нужными фазовыми множителями. При остановке
        // (как и при расходимости) отдаём срезы, до которых марш успел дойти:
        // иначе пользователь после долгого счёта получал бы только последний
        // живой кадр, хотя поля на пройденных дальностях уже накоплены.
        if (multiPass) {
            for (size_t k = 0; k < targets.size(); ++k) {
                if (targetContrib[k] == 0)
                    continue;
                const auto tCap = Clock::now();
                res.slices.push_back(
                    sliceBuilder.build(targets[k], 0.0, true, true, &accumFields[k]));
                res.fieldExcessDb = std::max(res.fieldExcessDb, res.slices.back().fieldExcessDb);
                prof.capture += since(tCap);
                ++prof.captures;
            }
        }

        if (diverged) {
            res.ok = false;
            // Срезы до места отказа уже посчитаны и достоверны: отдаём их как
            // частичный результат, а не выбрасываем. Иначе после двух часов
            // счёта пользователь не видит вообще ничего.
            res.fieldExcessDb = -1.0e300;
            const double failurePhysX = passPhysX(lastFailureX);
            char msg[768];
            if (lastFailure == MarchFailure::Field) {
                // Итерации сошлись, но поле выросло до заведомо счётного
                // разгона: это не несходимость SOR и уже не каустика.
                const double seenDb = (maxFieldSeen > 0.0) ? 20.0 * std::log10(maxFieldSeen) : 0.0;
                if (lastPeakInPml) {
                    std::snprintf(msg, sizeof(msg),
                                  "Поле разошлось на дальности %.0f м: |u| достигло %.0f дБ. "
                                  "Пик — в поглощающем слое PML, то есть это счётная "
                                  "неустойчивость границы области, а не рельеф. Трасса "
                                  "остановлена, срезы до этого места сохранены. Попробуйте "
                                  "уменьшить «Шаг по X» ещё вдвое или увеличить ширину PML.",
                                  failurePhysX, seenDb);
                } else {
                    const double capDb = 20.0 * std::log10(kRunawayFieldAbs);
                    std::snprintf(msg, sizeof(msg),
                                  "Поле разошлось на дальности %.0f м: |u| достигло %.0f дБ "
                                  "(жёсткий предел %.0f дБ к пику источника). Трасса остановлена "
                                  "после попыток продолжить с меньшим шагом, срезы до этого места "
                                  "сохранены. Проверьте амплитуду и полуширину препятствия: для "
                                  "количественных оценок нужен |dh/dy| не больше 0.5.",
                                  failurePhysX, seenDb, capDb);
                }
            } else if (lastFailure == MarchFailure::Sor) {
                // Итерации SOR не сошлись даже на восьмой доле шага: решение
                // шага не найдено, поэтому говорить «поле выросло до N дБ»
                // бессмысленно.
                std::snprintf(msg, sizeof(msg),
                              "Итерации SOR не сходятся на дальности %.0f м даже при шаге по X = "
                              "%.3g мм (номинальный шаг %.2f м): наклон рельефа вдоль трассы "
                              "%.2f для такой сетки слишком крут. Уменьшите «Шаг по X» или "
                              "увеличьте полуширину препятствия.",
                              failurePhysX, failedStep * 1000.0, res.effectiveDx, maxSlopeX);
            } else {
                const double excessDb =
                    (maxFieldSeen > 0.0) ? 20.0 * std::log10(maxFieldSeen) : 0.0;
                std::snprintf(msg, sizeof(msg),
                              "Поле разошлось: |u| выросло до %.0f дБ на дальности %.0f м при "
                              "шаге по X = %.3f м (номинальный %.2f м). Наклон рельефа вдоль "
                              "трассы достигает %.2f. Уменьшите «Шаг по X» или увеличьте "
                              "полуширину препятствия.",
                              excessDb, failurePhysX, failedStep, res.effectiveDx, maxSlopeX);
            }
            std::string text = msg;
            if (!lastPeakDesc.empty())
                text += " Пик поля: " + lastPeakDesc + ".";
            res.error = text;
        }
    } catch (const std::exception& e) {
        res.ok = false;
        res.error = e.what();
    } catch (...) {
        res.ok = false;
        res.error = "Неизвестная ошибка расчёта";
    }

    const auto tEnd = std::chrono::steady_clock::now();
    res.elapsedSec = std::chrono::duration<double>(tEnd - tStart).count();

    if (prof.on) {
        const double work = prof.coef + prof.alloc + prof.zPass + prof.yPass + prof.edges +
                            prof.terrain + prof.live + prof.capture + prof.source + prof.setup +
                            prof.wide + prof.slope;
        std::fprintf(
            stderr,
            "[PWE_PROFILE] %.2f с: SOR %.2f (коэф. %.2f, буферы %.2f, Z %.2f, "
            "Y %.2f, края %.2f) | рельеф %.2f | анимация %.2f (%ld кадров) | "
            "срезы %.2f (%ld: БПФ %.2f, ячейки %.2f) | "
            "широкоугольная коррекция %.2f | наклон (спектр) %.2f | источник %.2f | прочее %.2f | "
            "итераций %ld, вызовов SOR %ld, сетка %dx%d, потоков %d\n",
            res.elapsedSec, prof.coef + prof.alloc + prof.zPass + prof.yPass + prof.edges,
            prof.coef, prof.alloc, prof.zPass, prof.yPass, prof.edges, prof.terrain, prof.live,
            prof.liveFrames, prof.capture, prof.captures, prof.refFft, prof.cells, prof.wide,
            prof.slope, prof.source, res.elapsedSec - work, prof.iters, prof.sorCalls, cfg.grid.ny,
            cfg.grid.nz, res.threads);
        std::fflush(stderr);
    }

    {
        std::ostringstream os;
        os << "Решатель: завершён; ok=" << (res.ok ? 1 : 0)
           << ", отменён=" << (res.canceled ? 1 : 0) << ", шагов=" << res.steps
           << ", SOR=" << res.avgSorIterations << " итер./шаг"
           << ", дроблений=" << res.refinedSteps << ", minDx=" << res.minDx
           << " м, effectiveDx=" << res.effectiveDx << " м, срезов=" << res.slices.size()
           << ", время=" << res.elapsedSec << " с";
        if (res.pmlGuardEvents > 0)
            os << ", PML-предохранитель: " << res.pmlGuardEvents << " шаг(ов), " << res.pmlGuardHits
               << " гашений столбцов/полос";
        if (!res.ok && !res.error.empty())
            os << "; ошибка: " << res.error;
        pwe::logging::write(res.ok ? "INFO" : "WARN", os.str());
    }
    return res;
}

} // namespace pwe
