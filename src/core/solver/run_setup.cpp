#include "fft2.hpp"
#include "grid.hpp"
#include "internal.hpp"
#include "logging.hpp"
#include "run.hpp"
#include "slice.hpp"
#include "solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pwe {
namespace detail {
namespace {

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

void SolverRun::prepare()
{
    preparePmlAndObjects();
    logStart();
    buildSourceAndReference();
    const auto tSetup = Clock::now();
    prepareReferenceGrid();
    setupBlocksAndPasses();
    prepareField();
    prof.setup += since(tSetup);
    prepareMarchState();
}

void SolverRun::preparePmlAndObjects()
{
    SolverConfig validationCfg = cfgIn;
    if (validationCfg.autoPml)
        validationCfg.pmlWidth = 0;
    validate(validationCfg);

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
    for (const ObjectConfig& oc : enabledObjectConfigs(cfg)) {
        ObjectGeometry g = prepareObject(oc, cfg.terrain, cfg.frequencyHz);
        if (g.enabled)
            objects.push_back(g);
    }
    hasObjects = !objects.empty();

    // План авто-уточнения поперечной сетки внутри объектов (если оно
    // требуется и помещается в пределы памяти).
    refinePlan = planObjectRefinement(cfg, objects);

    ny = cfg.grid.ny;
    nz = cfg.grid.nz;
    dy = cfg.grid.dy;
    dz = cfg.grid.dz;
    // Число потоков может меняться на ходу: liveThreads читается заново
    // перед каждым параллельным участком. res.threads — стартовое
    // значение для журнала и калибровки оценки времени.
    res.threads = liveWorkers();

    // Авторежим на гибридном CPU: привязываем потоки решателя к быстрым
    // ядрам. Явно заданные threads или OMP_NUM_THREADS не трогаем — там
    // размещением распоряжается пользователь.
    const CpuTopology& topo = cpuTopology();
    const bool autoThreads = cfg.threads <= 0 && std::getenv("OMP_NUM_THREADS") == nullptr;
    const bool bindFast =
        autoThreads && topo.hybrid && res.threads <= static_cast<int>(topo.fastCpus.size());
    affinity = std::make_unique<FastCoreAffinity>(bindFast ? &topo.fastCpus : nullptr);

    k0 = 2.0 * kPi * cfg.frequencyHz / kSpeedOfLight;
    grid = cfg.grid;
    grid.k0 = k0;
    res.wavelength = 2.0 * kPi / k0;
}

void SolverRun::logStart()
{
    // Всё, что определяет прогон: по журналу после долгого расчёта
    // видно, на какой сетке и с каким рельефом он шёл, и можно
    // отличить перезапуск от нового запуска.
    std::ostringstream os;
    os << "Решатель: старт; сетка " << ny << "×" << nz << ", dy=" << dy << " м, dz=" << dz
       << " м, dx=" << cfg.dx << " м, xMax=" << cfg.xMax << " м, λ=" << res.wavelength
       << " м, рельеф=" << terrainKindKey(cfg.terrain.kind) << " (A=" << cfg.terrain.amplitude
       << ", cx=" << cfg.terrain.hillCenterX << ", cy=" << cfg.terrain.hillCenterY
       << ", wx=" << cfg.terrain.hillWidthX << ", wy=" << cfg.terrain.hillWidth;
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
                           : (object.shape == ObjectShape::Tower
                                  ? "МКД свечка"
                                  : (object.shape == ObjectShape::Pyramid ? "пирамида"
                                                                          : "параллелепипед")));
            os << (oi == 0 ? ": " : "; ") << shapeName << (object.opaque ? " (непрозрачный)" : "")
               << ", центр=(" << object.centerX << ", " << object.centerY
               << "), zBase=" << object.zBase;
            if (object.terrainFoundation)
                os << " (фундамент по рельефу)";
            if (object.shape == ObjectShape::Sphere)
                os << ", R=" << object.radius;
            else if (object.shape == ObjectShape::Tunnel)
                os << ", L=" << object.tunnelLength << ", ширина арки=" << object.archWidth
                   << ", высота=" << object.tunnelHeight << ", высота арки=" << object.archHeight
                   << ", толщина стен=" << object.wallThickness;
            else if (object.shape == ObjectShape::Tower)
                os << ", этажей=" << object.floors << ", высота потолка=" << object.ceilingHeight
                   << ", толщина стен/перекрытий=" << object.wallThickness
                   << ", высота=" << (2.0 * object.halfZ) << ", оконных стен=" << object.windowWalls
                   << ", остекление=" << object.glazing;
            else if (object.shape == ObjectShape::Pyramid)
                os << ", основание=" << (2.0 * object.halfX) << "×" << (2.0 * object.halfY)
                   << ", высота=" << (2.0 * object.halfZ)
                   << ", усечение=" << object.pyramidTopFraction * 100.0
                   << " %, скругление=" << object.roundRadius << " м";
            else
                os << ", размеры=" << (2.0 * object.halfX) << "×" << (2.0 * object.halfY) << "×"
                   << (2.0 * object.halfZ);
            if (!object.opaque)
                os << ", epsR=" << object.epsR << ", sigma=" << object.sigma;
        }
        if (refinePlan.active)
            os << ", автоуточнение сетки в объектах=×" << refinePlan.scale << " (сетка "
               << (ny * refinePlan.scale) << "×" << (nz * refinePlan.scale)
               << ", dy=" << (dy / refinePlan.scale) << " м, dz=" << (dz / refinePlan.scale)
               << " м)";
        else if (refinePlan.limited)
            os << ", автоуточнение сетки ограничено (нужно ×" << refinePlan.requiredScale << ")";
    }
    pwe::logging::event(os.str());
}

void SolverRun::buildSourceAndReference()
{
    const auto tSource = Clock::now();
    Fft2D fft(std::max(ny, nz), res.threads);

    // Физическая высота источника: антенна задана над рельефом в точке
    // (x0, 0), поэтому её фазовый центр стоит на h(x0,0) + h_a, а не на
    // h_a. Опорное (свободное) поле должно строиться для того же
    // источника: иначе на плоской террасе постоянной высоты F показывал бы
    // десятки дБ ложного ослабления, хотя поле в координатах z' от
    // постоянного подъёма поверхности не зависит вовсе. Учитываем это
    // вертикальным сдвигом спектра опорного поля на sourceTerrainH.
    sourceTerrainH = sampleTerrain(cfg.terrain, cfg.x0, 0.0).h;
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
    source = buildSource(cfg.antenna, grid, cfg.pmlWidth, fft, &sourceShift);

    // Опорное поле считается аналитически по угловому спектру источника
    // (обратное БПФ), а БПФ периодично. На дальней границе луч уже шире
    // области: у демо на 180 м полуширина по Y ≈ 19 м при области 25.6 м.
    // Тогда периодические «копии» луча (на 25.6 м в стороне) складываются
    // с основным лучом и дают интерференционные полосы с периодом
    // λ·x/L ≈ 2 м и амплитудой до ±10 дБ. В F это выглядело как
    // положительные выбросы +20…+30 дБ у нижней границы и у краёв, где
    // опорное поле слабое. Поэтому опорное поле строим на сетке вдвое
    // больше по каждой оси: копии уходят на 2L, где луч уже < −60 дБ.
    refNy = 2 * ny;
    refNz = 2 * nz;
    GridConfig refGrid = grid;
    refGrid.ny = refNy;
    refGrid.nz = refNz;
    refFft = std::make_unique<Fft2D>(std::max(refNy, refNz), res.threads);
    // Храним только спектр: само стартовое поле на увеличенной сетке
    // (ещё одна копия 4·Ny·Nz) больше не нужно и зря занимало бы память.
    {
        SourceField refSource = buildSource(cfg.antenna, refGrid, cfg.pmlWidth, *refFft);
        refSpectrum = std::move(refSource.spectrum);
    }
    prof.source += since(tSource);
}

void SolverRun::prepareReferenceGrid()
{
    // Поперечные волновые числа для опорного (свободного) поля —
    // на увеличенной сетке.
    refDky = 2.0 * kPi / (static_cast<double>(refNy) * dy);
    refDkz = 2.0 * kPi / (static_cast<double>(refNz) * dz);
    refKPerp2.assign(static_cast<size_t>(refNy) * refNz, 0.0);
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
    eta = groundImpedance(cfg);
}

void SolverRun::setupBlocksAndPasses()
{
    // Базовый блок — сетка, выбранная пользователем/авто-сеткой (она не
    // зависит от объекта). Уточнённый блок строится по плану и живёт
    // только пока марш находится в диапазоне x объекта.
    for (const ObjectGeometry& object : objects) {
        if (object.opaque)
            anyOpaque = true;
        else
            anyDielectric = true;
    }
    baseBlock.setup(cfg, 1, anyOpaque, anyDielectric, k0);
    if (refinePlan.active)
        fineBlock.setup(cfg, refinePlan.scale, anyOpaque, anyDielectric, k0);

    // Эффективное число проходов: без объектов отражений нет, поэтому
    // остаётся только прямой проход. При нескольких объектах каждый
    // может задать своё число проходов — берём максимальное, а участие
    // конкретного объекта в источнике следующего прохода проверяется по
    // его reflectionPasses. Значение 0 включает авто-режим: проходы
    // чередуются до сходимости, но не более kAutoReflectionMaxPasses.
    for (const ObjectGeometry& object : objects) {
        if (object.reflectionPasses == kReflectionPassesAuto) {
            autoPasses = true;
            requestedPasses = std::max(requestedPasses, kAutoReflectionMaxPasses);
        } else if (object.reflectionPasses > requestedPasses) {
            requestedPasses = std::min(object.reflectionPasses, kReflectionManualMaxPasses);
        }
    }
    multiPass = requestedPasses > 1;
    // Широкоугольная фазовая поправка к источникам отражённых проходов
    // (§ 9.1): поле в точке границы внутри шага берётся не в узле шага, а
    // переносится на расстояние от узла до подслоя. При выключенной
    // широкоугольной коррекции (или для отладки) расчёт остаётся прежним.
    wideReflectCorr = cfg.wideAngle && std::getenv("PWE_NO_WIDE_REFLECT_CORR") == nullptr;

    pass3Possible = objectPairAllowsPass3();
    // Если по геометрии третий проход заведомо не возникает (одиночный
    // выпуклый непрозрачный объект впереди источника), авто-режим
    // заканчивается на двух проходах и не резервирует веса до предела.
    if (autoPasses && !pass3Possible && requestedPasses > 2)
        requestedPasses = 2;

    computePassWeights();
}

void SolverRun::prepareField()
{
    u = source.field;
    un = u;
    // Поле на базовой сетке для срезов и живой карты: после каждого
    // принятого шага синхронизируется с активной сеткой (внутри объекта
    // — понижением уточнённого поля). prev/curr — на xPrev/x.
    // На уточнённой сетке синхронизация ленивая: baseCurrValid показывает,
    // что baseCurr соответствует полю на текущей x (иначе его нужно
    // пересчитать из сохранённого поля предыдущего шага un).
    basePrev = u;
    baseCurr = u;
    baseCurrValid = true;
}

void SolverRun::prepareMarchState()
{
    // Состояние переключения сетки. adaptive — уточнение включено;
    // enterS/exitS — границы (в локальной координате прохода) участка,
    // где марш идёт на fineBlock.
    adaptive = refinePlan.active;
    // Уточнение сетки внутри объекта нужно только на первом проходе:
    // в отражённых проходах (2, 3) объект для поля прозрачен, а
    // источники SourceLayer уже перенесены на базовую сетку.
    passAdaptive = adaptive;
    fineActive = false;
    active = &baseBlock;
    objectRefineSteps = 0;

    // Дальности срезов.
    for (double r : cfg.sliceRanges) {
        if (r >= cfg.x0 - 1.0e-9 && r <= cfg.xMax + 1.0e-9)
            targets.push_back(std::clamp(r, cfg.x0, cfg.xMax));
    }
    if (targets.empty())
        targets.push_back(cfg.xMax);
    std::sort(targets.begin(), targets.end());
    targets.erase(std::unique(targets.begin(), targets.end()), targets.end());

    crop = (cfg.cropMargin >= 0) ? cfg.cropMargin : cfg.pmlWidth;
    if (2 * crop >= ny || crop >= nz)
        throw std::invalid_argument("Обрезка PML при выводе не помещается в сетку");

    cny = ny - 2 * crop;
    cnz = nz - crop;

    nextTarget = 0;
    x = cfg.x0;
    steps = 0;
    totalIterations = 0.0;

    // --- Состояние многопроходного расчёта (отражения от объекта) ---
    // Каждый проход маршируется в своей локальной координате s:
    // прямой (1, 3) — s = x, обратный (2) — s = xMax − x. Физическая
    // координата для выборки рельефа и объекта — passPhysX(s).
    reflectionSourcesA.clear();
    reflectionSourcesB.clear();
    pendingSources = nullptr;
    firstReflectionNorm = 0.0;
    passesPerformed = 1;
    passIndex = 1;
    passBackward = false;
    passCollectNext = false;
    passSStart = cfg.x0;
    passSEnd = cfg.xMax;
    passNextSources = nullptr;
    passInjLayers = nullptr;
    passInjIdx = 0;
    // Куски и накопленная вычислительная работа текущего прохода в его
    // локальной координате s. В проходе 1 это pass1WorkCuts/Cum; в
    // отражённых проходах к границам объектов добавляются координаты
    // впрыска слоёв-источников: каждый слой заставляет марш сделать
    // отдельный шаг по X, поэтому стоимость прохода растёт с числом
    // слоёв, а не только с длиной трассы. По этой же шкале считается
    // доля текущего прохода passFraction (для оценки остатка времени).
    passWorkCuts.clear();
    passWorkCum.clear();
    // Оценка числа проходов после текущего в авто-режиме. До получения
    // первой нормы отражения (после прохода 2) считаем, что впереди ещё
    // пара типичных проходов; дальше оценка уточняется по спаду нормы.
    autoEstimatedLeft = 2;
    autoPrevRatio = 0.0;
    tPassWall = Clock::now();
    // Объекты для шага SOR в текущем проходе. В прямом проходе это все
    // включённые объекты. В отражённых проходах (2 и 3) объекты для поля
    // прозрачны: источник стоит у их поверхности, и маска/объёмный член
    // погасили бы только что родившуюся волну. На проходе 2 остаются
    // только объекты, которым нужен проход 3: их objectFrac заполняется
    // для сбора источников повторного отражения. На проходе 3 объектов нет.
    passObjects.clear();
    passTargetDone.clear();
    targetContrib.clear();

    // Накопленное комплексное поле на каждой запрошенной дальности
    // (базовая сетка): сумма вкладов всех проходов.
    accumFields.clear();
    if (multiPass) {
        accumFields.assign(targets.size(),
                           std::vector<Complex>(static_cast<size_t>(baseBlock.ny) * baseBlock.nz,
                                                Complex(0.0, 0.0)));
        targetContrib.assign(targets.size(), 0);
    }

    // Порог предупреждения о сильном поле. |u| нормировано на источник,
    // поэтому +30 дБ (|u| = 30) — уже много, но ещё не приговор:
    // интерференционный или каустический пик бывает физическим и зависит
    // от разрешения сетки (на мелкой сетке он выше, потому что меньше
    // численного смазывания). Поэтому такой шаг ПРИНИМАЕТСЯ, а в журнал
    // пишется предупреждение с координатами пика — по ним видно,
    // физическая это каустика или мусор в одной ячейке.
    //
    // Жёсткий предел 10^4 (80 дБ к источнику) — заведомо счётный разгон.
    // Только он останавливает трассу, и то после попыток продолжить с
    // меньшим шагом.
    //
    // Одиночный шаг дробится не мельче dx/8: если и это не помогло,
    // уменьшаем номинальный шаг и продолжаем с последнего удачного места
    // (см. ниже), а не пересчитываем трассу с нуля.
    //
    // Предохранитель пассивности PML: разгон внутри слоя гасится в слое,
    // строка входа (край рабочей области) не меняется, а обратная связь
    // «слой → рабочая область» рвётся, и разгон не выходит в карту.
    // Пороги и профиль гашения — в detail::applyPmlGuard.
    lastPmlGuardX = cfg.x0 - 1.0e9;
    // Живая карта во время счёта: кадр примерно через каждый метр, но не
    // больше kMaxLiveFrames на прогон. На длинной трассе (километры) метр
    // дал бы тысячи кадров, а пользы от них нет: анимация всё равно не
    // успевает их показать.
    maxSlopeX = 0.0;
    maxFieldSeen = 0.0;
    failedStep = 0.0;
    sorFailures = 0;
    // Отдельно от SOR: шаг сошёлся, но |u| превысило предел. Это не
    // несходимость итераций, и сообщение должно называть настоящую
    // причину.
    fieldFailures = 0;
    lastFailure = MarchFailure::None;
    lastFailureX = cfg.x0;
    // Где был максимум поля на отказном шаге и лежал ли он в PML. По
    // этому видно, виноват рельеф или поглощающий слой.
    lastPeakDesc.clear();
    lastPeakInPml = false;

    // Буфер опорного поля среза. Кадры живой карты идут подряд, поэтому
    // переиспользуем память: assign копирует спектр в уже выделенный
    // вектор, а не выделяет 4·Ny·Nz комплексных чисел на каждый кадр.
    refScratch.clear();

    sliceBuilder = std::make_unique<SliceBuilder>(
        cfg, ny, nz, dy, dz, crop, cny, cnz, refKPerp2, refNy, refNz, refDkz, sourceTerrainH, k0,
        refSpectrum, *refFft, basePrev, baseCurr, refScratch, prof);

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

    passHasLive = false;
    passLiveFramesTotal = 0;
    wideAccum = 0.0;
    wideBatchMax = 0.0;
    liveStep = 0.0;
    nextLive = 0.0;
    stepHint = 0.0;
    okRun = 0;
    lastFieldWarnX = 0.0;
    lastSubdivLogX = 0.0;
    injectBase.clear();
    injectFine.clear();
    pass1LiveWork = 0.0;
    diverged = false;
    totalStepsAll = 0;
    totalIterAll = 0.0;
    minDxAll = cfg.dx;
    effectiveDxAll = cfg.dx;
    totalSorFailures = 0;
}

// Участвует ли объект в сборе источников на проходе passIndex (для
// следующего прохода passIndex+1). В ручном режиме — пока
// passIndex < reflectionPasses, в авто — до верхнего предела.
bool SolverRun::objectNeedsPass(const ObjectGeometry& o, int passIndex)
{
    if (!o.enabled)
        return false;
    if (o.reflectionPasses == kReflectionPassesAuto)
        return passIndex < kAutoReflectionMaxPasses;
    return passIndex < o.reflectionPasses;
}

// Есть ли тройной проход: у одиночной выпуклой фигуры обратная волна
// встречает грань с n_x > 0 только у повёрнутого параллелепипеда.
// С несколькими объектами такая грань есть и у объекта, стоящего
// впереди другого (между отражающими объектами и источником).
bool SolverRun::objectPairAllowsPass3() const
{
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
        if ((ga.shape == ObjectShape::Box || ga.shape == ObjectShape::Pyramid) &&
            std::abs(ga.sinYaw) > 1.0e-6)
            return true;
        for (size_t b = 0; b < objects.size(); ++b) {
            if (a == b)
                continue;
            if (ga.maxX < objects[b].minX)
                return true;
        }
    }
    return false;
}

// Веса проходов для доли прогресса и оценки остатка. Стоимость метра
// на базовой сетке вне объектов принята за единицу. Внутри объекта
// первого прохода она умножается на уплотнение поперечной сетки
// (refineScale²), число шагов по X из-за фазового лимита диэлектрика
// и/или кривизны поверхности и стоимость шага BiCGSTAB+MG. Поэтому
// прогресс линеен по вычислительной стоимости, а не по длине
// трассы: вход в тоннель больше не обрушивает темп с обещанием
// «Осталось ~15 с». Отражённые проходы идут по базовой сетке без
// диэлектрика и уточнения, поэтому их вес — та же единица на метр.
void SolverRun::computePassWeights()
{
    passWeight.assign(static_cast<size_t>(requestedPasses) + 1, 0.0);
    // Участки по X первого прохода и накопленная на них стоимость.
    // Нужны не только для суммарного веса, но и для доли прогресса
    // внутри прохода: шаг в тоннеле должен сдвигать полосу на его
    // вычислительную стоимость, а не на долю длины трассы.
    pass1WorkCuts.clear();
    pass1WorkCum.clear();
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
                intervalWork =
                    (b - a) * objectMarchWorkFactor(objects, mid, res.wavelength, cfg.dx,
                                                    refineScale, multiPass, cfg.grid.qualityDiv);
            }
            pass1WorkCum[k] = pass1WorkCum[k - 1] + intervalWork;
        }
        passWeight[1] = std::max(pass1WorkCum.back(), 1.0e-9);
    }
    if (multiPass) {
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
            passWeight[static_cast<size_t>(passIdx)] =
                backward ? reflectedWork(cfg.x0, reflStart) : reflectedWork(reflStart, cfg.xMax);
        }
    }
    totalPassWeight = 0.0;
    for (int k = 1; k <= requestedPasses; ++k)
        totalPassWeight += passWeight[static_cast<size_t>(k)];
}

// Стоимость отражённого прохода на физическом отрезке [lo, hi]:
// вне объектов это длина, внутри диэлектрика — с учётом числа
// шагов по X и стоимости BiCGSTAB+MG (та же функция, что у
// прохода 1). Для непрозрачных отражённых проходов отрезок лежит
// вне объекта, поэтому вес остаётся длиной.
double SolverRun::reflectedWork(double lo, double hi) const
{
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
    cuts.erase(std::unique(cuts.begin(), cuts.end(),
                           [](double a, double b) { return std::abs(a - b) < 1.0e-12; }),
               cuts.end());
    double work = 0.0;
    for (size_t k = 1; k < cuts.size(); ++k) {
        const double a = cuts[k - 1];
        const double b = cuts[k];
        if (b > a)
            work += (b - a) * objectMarchWorkFactor(objects, 0.5 * (a + b), res.wavelength, cfg.dx,
                                                    1.0, false, cfg.grid.qualityDiv);
    }
    return work;
}

double SolverRun::pass1WorkDone(double xPhys) const
{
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
}

double SolverRun::pass1WorkFraction(double xPhys) const
{
    const double total = (pass1WorkCuts.size() >= 2) ? pass1WorkCum.back() : 0.0;
    if (!(total > 0.0))
        return 0.0;
    return std::clamp(pass1WorkDone(xPhys) / total, 0.0, 1.0);
}

void SolverRun::refreshTotalPassWeight()
{
    totalPassWeight = 0.0;
    for (int k = 1; k <= requestedPasses; ++k)
        totalPassWeight += passWeight[static_cast<size_t>(k)];
}

double SolverRun::weightedFraction(int idx, double localFrac) const
{
    double done = 0.0;
    for (int k = 1; k < idx; ++k)
        done += passWeight[k];
    if (passWeight[idx] > 0.0)
        done += passWeight[idx] * std::clamp(localFrac, 0.0, 1.0);
    return std::clamp(done / std::max(totalPassWeight, 1.0e-12), 0.0, 1.0);
}

double SolverRun::sourceLayersNorm(const std::vector<SourceLayer>& layers)
{
    double sum = 0.0;
    for (const SourceLayer& layer : layers)
        for (const std::pair<size_t, Complex>& e : layer.entries)
            sum += std::norm(e.second);
    return std::sqrt(sum);
}

void SolverRun::emitProgress(double fraction, const std::string& message, double passFraction) const
{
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
        info.passElapsedSec = std::chrono::duration<double>(Clock::now() - tPassWall).count();
        const int left = autoPasses ? autoEstimatedLeft : requestedPasses - passIndex;
        info.estimatedPassesLeft = std::clamp(left, 0, std::max(0, requestedPasses - passIndex));
        progressInfo(info, message);
    }
}

// Доля текущего прохода по его вычислительной стоимости. В первом
// проходе — интеграл objectMarchWorkFactor, в отражённых — та же
// шкала с учётом шагов-границ на впрыске слоёв-источников.
double SolverRun::passLocalFraction(int idx, double localX) const
{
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
}

// Стоимость отражённого прохода по участкам: каждая точка
// впрыска слоя-источника заставляет марш сделать отдельный шаг,
// даже если соседние слои стоят ближе фазового лимита dx. Без
// этого веса проходы 2…N с тысячами слоёв выглядели в прогрессе
// в разы дешевле реального времени и ETA уезжала на десятки
// минут. Первый проход уже взвешен своим pass1WorkCum.
void SolverRun::computeReflectedPassWork()
{
    if (passIndex <= 1)
        return;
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
    cuts.erase(std::unique(cuts.begin(), cuts.end(),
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
            lim = std::min(lim, objectAxialStepLimit(o, res.wavelength, cfg.grid.qualityDiv));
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
            const double factor = objectMarchWorkFactor(objects, xPhys, res.wavelength, cfg.dx, 1.0,
                                                        multiPass, cfg.grid.qualityDiv);
            work = std::max(length, stepLimit) * factor;
        }
        passWorkCum[k] = passWorkCum[k - 1] + work;
    }
}

} // namespace detail
} // namespace pwe
