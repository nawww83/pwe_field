#include "solver/solver.hpp"
#include "terrain.hpp"

#include <algorithm>
#include <cmath>

// Оценка «что включить» до расчёта. Все величины — приближённые, но
// построены на тех же моделях, что и сами опции: численная диффузия
// разности против потока (точный наклон) и фазовая ошибка параксиального
// приближения (широкоугольная коррекция). Поэтому подсказка согласована с
// документацией и с результатами pwe_bench slope.

namespace pwe {
namespace {

// Полуширина луча в вертикальной плоскости, °, по уровню 1/e по полю. У
// гауссовой ДН поле «Ширина луча» — это уже полуширина по 1/e; у косинусной
// задаётся показатель q (F = cos^q θ), и ту же полуширину даёт
// arccos(e^(−1/q)) — так же, как её считает авто-сетка.
double halfBeamDeg(const AntennaConfig& a)
{
    if (a.pattern == AntennaPattern::CosinePower)
        return cosineHalfWidthRad(a.cosinePower) * 180.0 / kPi;
    return std::max(a.beamWidthYDeg, a.beamWidthZDeg);
}

// Наклон рельефа вдоль трассы и поперёк неё: максимум |h_x|, |h_y| и полный
// сдвиг по z′ (∫|h_x| dx) по худшей линии Y. Сдвиг — это расстояние, на
// которое разность против потока переносит поле за трассу; именно он вместе с
// шагом сетки задаёт численное гашение.
struct SlopeStats {
    double maxSlopeX = 0.0;
    double maxSlopeY = 0.0;
    double shearM = 0.0;
};

SlopeStats slopeStats(const SolverConfig& cfg)
{
    constexpr int kSamplesX = 400;
    SlopeStats out;
    if (!(cfg.xMax > cfg.x0) || !(cfg.grid.dy > 0.0))
        return out;

    const int ny = std::max(cfg.grid.ny, 1);
    const int strideY = std::max(1, ny / 32);
    const double dx = (cfg.xMax - cfg.x0) / static_cast<double>(kSamplesX);
    for (int j = 0; j < ny; j += strideY) {
        const double y = (j - ny / 2) * cfg.grid.dy;
        double shear = 0.0;
        for (int i = 0; i < kSamplesX; ++i) {
            const double x = cfg.x0 + (i + 0.5) * dx;
            const TerrainSample s = sampleTerrain(cfg.terrain, x, y);
            const double ax = std::abs(s.hx);
            shear += ax * dx;
            out.maxSlopeX = std::max(out.maxSlopeX, ax);
            out.maxSlopeY = std::max(out.maxSlopeY, std::abs(s.hy));
        }
        out.shearM = std::max(out.shearM, shear);
    }
    return out;
}

} // namespace

TerrainSlopes estimateTerrainSlopes(const TerrainConfig& terrain, double x0, double xMax,
                                    double halfY, int samplesX, int samplesY)
{
    TerrainSlopes out;
    if (!(xMax > x0) || !(halfY > 0.0))
        return out;

    samplesX = std::max(samplesX, 2);
    samplesY = std::max(samplesY, 1);
    const double dx = (xMax - x0) / static_cast<double>(samplesX);
    const double dy = 2.0 * halfY / static_cast<double>(samplesY);

    // Семплируем с запасом по обеим осям: узкое препятствие (гребень 5–10 м)
    // не должно проскочить между узлами, иначе авто-сетка не заметит наклон.
    for (int j = 0; j <= samplesY; ++j) {
        const double y = -halfY + j * dy;
        for (int i = 0; i <= samplesX; ++i) {
            const double x = x0 + i * dx;
            const TerrainSample s = sampleTerrain(terrain, x, y);
            out.maxSlopeX = std::max(out.maxSlopeX, std::abs(s.hx));
            out.maxSlopeY = std::max(out.maxSlopeY, std::abs(s.hy));
        }
    }
    return out;
}

double reflectionTimeMultiplier(int passes, bool enabled)
{
    if (!enabled || passes == 1)
        return 1.0;
    // Отражённые проходы начинаются от первого источника на объекте и идут
    // по базовой сетке и без уточнения внутри объекта. Замер на «Черновике»:
    // проход 1/2 — 83 с, проход 2/2 — 16 с (длина ~половины трассы), поэтому
    // вклад дополнительного прохода берём как половину прямого. Для авто
    // (passes == 0) это верхняя оценка до kAutoReflectionMaxPasses проходов.
    const int effective = (passes == kReflectionPassesAuto) ? kAutoReflectionMaxPasses : passes;
    if (effective <= 1)
        return 1.0;
    return 1.0 + 0.5 * static_cast<double>(effective - 1);
}

SolverAdvice adviseSolver(const SolverConfig& cfg)
{
    SolverAdvice adv;

    const double lambda = kSpeedOfLight / std::max(cfg.frequencyHz, 1.0e-9);
    const double k0 = 2.0 * kPi / lambda;
    const double path = std::max(cfg.xMax - cfg.x0, 0.0);
    const double dz = std::max(cfg.grid.dz, 1.0e-9);

    // --- Точный наклон рельефа -------------------------------------------
    //
    // Разность против потока гасит моду, идущую вдоль склона, на
    // (1 − cos(k_z·dz)) неперов за ячейку сдвига, k_z = k0·sin(β). Полный
    // сдвиг — ∫|h_x| dx. Отсюда потери за трассу; 1 дБ уже заметно, 10 дБ —
    // это ошибка того же порядка, что и сам рельеф.
    const SlopeStats slope = slopeStats(cfg);
    adv.maxSlopeDeg = std::atan(slope.maxSlopeX) * 180.0 / kPi;
    adv.maxSlopeYDeg = std::atan(slope.maxSlopeY) * 180.0 / kPi;
    adv.slopeShearM = slope.shearM;

    const double kz = k0 * std::sin(std::atan(slope.maxSlopeX));
    const double kzDz = std::min(kz * dz, kPi); // за Найквистом косинус не считаем
    const double dampPerCell = 1.0 - std::cos(kzDz);
    adv.slopeLossDb = 8.685889638 * (slope.shearM / dz) * dampPerCell;
    adv.spectralSlopeNeeded = adv.slopeLossDb > 1.0;
    adv.spectralSlopeCritical = adv.slopeLossDb > 10.0;

    // --- Широкоугольная коррекция ----------------------------------------
    //
    // Параксиальная модель ошибается в продольном волновом числе на
    // k0·θ⁴/24 (следующий член разложения √(k0²−κ²)). За трассу это даёт
    // фазу k0·L·θ⁴/24; поперечный снос луча — L·(tan θ − sin θ).
    // Порог 45° фазы (λ/8) — та же граница, при которой ошибка становится
    // видимой; снос сравниваем с размером луча на конце трассы.
    const double beamDeg = halfBeamDeg(cfg.antenna);
    const double steerDeg = std::hypot(cfg.antenna.elevationDeg, cfg.antenna.azimuthDeg);
    adv.maxAngleDeg = std::min(80.0, steerDeg + beamDeg + adv.maxSlopeDeg);
    const double theta = adv.maxAngleDeg * kPi / 180.0;
    adv.phaseErrorDeg = k0 * path * std::pow(theta, 4) / 24.0 * 180.0 / kPi;
    adv.rayShiftM =
        path * std::sin(theta) * (1.0 - std::cos(theta)) / std::max(std::cos(theta), 0.05);
    const double footprint =
        path * std::tan(beamDeg * kPi / 180.0) + 0.5 * std::sqrt(lambda * path);
    adv.wideAngleNeeded = adv.phaseErrorDeg > 45.0 || adv.rayShiftM > 0.25 * footprint;
    adv.wideAngleCritical = adv.phaseErrorDeg > 180.0 || adv.rayShiftM > footprint;

    // --- PML --------------------------------------------------------------
    //
    // Отражение считаем той же функцией, что и автонастройка (по Im(1/s) =
    // a/(1+a²) для фактического профиля), а не по «∫a»: при strength ≫ 1
    // последняя завышает подавление на десятки дБ. Считаем по фактическим
    // параметрам: при автонастройке — по подобранным.
    const PmlAutoResult tuned = tunePml(cfg);
    adv.pmlAuto = cfg.autoPml;
    adv.pmlWidth = cfg.autoPml ? tuned.width : cfg.pmlWidth;
    adv.pmlStrength = cfg.autoPml ? tuned.strength : cfg.pmlStrength;
    adv.pmlAngleDeg = tuned.designAngleDeg;
    adv.pmlWidthTuned = tuned.width;
    adv.pmlStrengthTuned = tuned.strength;
    adv.pmlTunedDb = tuned.expectedDb;

    const double h = std::min(cfg.grid.dy, cfg.grid.dz);
    adv.pmlSuppressionDb =
        pmlReflectionDb(adv.pmlWidth, adv.pmlStrength, h, tuned.designAngleDeg, cfg.frequencyHz);
    adv.pmlWeak = adv.pmlSuppressionDb > -20.0;
    adv.pmlCritical = adv.pmlSuppressionDb > -10.0;

    // --- Перетяжка источника и физическая область -------------------------
    // Угловой спектр задаёт не только ширину луча в дальней зоне, но и
    // перетяжку у источника: для полуширины θ по уровню 1/e поле на апертуре
    // имеет полуширину w0 = λ/(π·θ). Узкий луч требует широкой апертуры,
    // поэтому проверять надо именно её, а не θ·x на конце трассы.
    // У косинусной ДН поля «Ширина луча» не задаются: полуширина по 1/e
    // считается из q, как и в авто-сетке. Это та же величина, что у гауссовой
    // ДН, поэтому оценка апертуры для обеих моделей сопоставима.
    double halfYRad = 0.0;
    double halfZRad = 0.0;
    if (cfg.antenna.pattern == AntennaPattern::CosinePower) {
        halfYRad = halfZRad = cosineHalfWidthRad(cfg.antenna.cosinePower);
    } else {
        halfYRad = std::max(cfg.antenna.beamWidthYDeg, 1.0e-3) * kPi / 180.0;
        halfZRad = std::max(cfg.antenna.beamWidthZDeg, 1.0e-3) * kPi / 180.0;
    }
    adv.sourceApertureHalfYM = lambda / (kPi * halfYRad);
    adv.sourceApertureHalfZM = lambda / (kPi * halfZRad);

    const int crop = (cfg.cropMargin >= 0) ? cfg.cropMargin : adv.pmlWidth;
    adv.physicalHalfYM = std::max(
        0.0, (static_cast<double>(cfg.grid.ny) / 2.0 - static_cast<double>(crop)) * cfg.grid.dy);
    adv.physicalTopZM =
        std::max(0.0, (static_cast<double>(cfg.grid.nz) - crop - 1.0) * cfg.grid.dz);
    const double sourceTerrainH = sampleTerrain(cfg.terrain, cfg.x0, 0.0).h;
    // Верх апертуры задан в Z′ — над местным рельефом. В столбце y источник
    // смещён на sourceTerrainH − h(x0, y) (см. sourceShift в solver.cpp),
    // поэтому абсолютная высота sourceTerrainH не должна прибавляться к Z′
    // целиком: на ровном поднятом рельефе это дало бы ложную обрезку.
    double sourceShiftMax = 0.0;
    {
        const int ny = std::max(cfg.grid.ny, 1);
        const int stride = std::max(1, ny / 32);
        for (int j = 0; j < ny; j += stride) {
            const double y = (j - ny / 2) * cfg.grid.dy;
            sourceShiftMax =
                std::max(sourceShiftMax, sourceTerrainH - sampleTerrain(cfg.terrain, cfg.x0, y).h);
        }
    }
    adv.sourceApertureTopZM = cfg.antenna.height + 2.0 * adv.sourceApertureHalfZM + sourceShiftMax;
    // Запас 2·w0: на этом расстоянии поле гауссова пучка падает до exp(−4)
    // (≈ −35 дБ по мощности), и боковой PML уже не режет его хвост.
    adv.sourceApertureClippedY = 2.0 * adv.sourceApertureHalfYM > adv.physicalHalfYM;
    adv.sourceApertureClippedZ = adv.sourceApertureTopZM > adv.physicalTopZM;

    // Луч на конце трассы. По Y — полуширина с зоной Френеля и смещением по
    // азимуту. По Z′ — верх луча: центр луча по абсолютной высоте не меняется,
    // поэтому из полной высоты вычитаем минимальную высоту рельефа на конце
    // трассы — за холмом, на низине, луч окажется выше в Z′.
    const double azRad = cfg.antenna.azimuthDeg * kPi / 180.0;
    const double upTiltRad = std::max(0.0, cfg.antenna.elevationDeg) * kPi / 180.0;
    const double fresnel = 0.5 * std::sqrt(lambda * path);
    double terrainEndMin = sampleTerrain(cfg.terrain, cfg.xMax, 0.0).h;
    {
        const int nyEnd = std::max(cfg.grid.ny, 1);
        const int strideEnd = std::max(1, nyEnd / 32);
        for (int j = 0; j < nyEnd; j += strideEnd) {
            const double y = (j - nyEnd / 2) * cfg.grid.dy;
            terrainEndMin = std::min(terrainEndMin, sampleTerrain(cfg.terrain, cfg.xMax, y).h);
        }
    }
    // Угол в tan ограничен: у почти изотропной косинусной ДН (малый q)
    // полуширина по 1/e подходит к 90°, а upTilt + halfZ может её превысить.
    // Тогда tan уходит в бесконечность или меняет знак, и оценка луча на
    // конце трассы становится бессмысленной. 80° — тот же предел, что у
    // adv.maxAngleDeg; дальше луч просто считается «шире области».
    constexpr double kMaxTanRad = 80.0 * kPi / 180.0;
    const double steerYRad = std::min(std::fabs(azRad), kMaxTanRad);
    const double spreadYRad = std::min(halfYRad, kMaxTanRad);
    const double spreadZRad = std::min(upTiltRad + halfZRad, kMaxTanRad);
    adv.beamHalfYM = path * std::tan(steerYRad) + path * std::tan(spreadYRad) + fresnel;
    adv.beamTopZM =
        sourceTerrainH + cfg.antenna.height + path * std::tan(spreadZRad) + fresnel - terrainEndMin;
    adv.beamClippedY = adv.beamHalfYM > adv.physicalHalfYM + 1.0e-9;
    adv.beamClippedZ = adv.beamTopZM > adv.physicalTopZM + 1.0e-9;

    // --- Крупный объект ----------------------------------------------------
    // Поперечный шаг должен разрешать геометрию объекта и λ/(k·n) внутри
    // диэлектрика (k зависит от качества сетки). Шаг по X внутри
    // диэлектрика ограничивается отдельно по фазовому набегу объёмного члена
    // (см. objectAxialStepLimit), чтобы схема Кранка–Николсона не давала
    // большой фазовой ошибки при крупном dx.
    {
        std::vector<ObjectGeometry> objects;
        for (const ObjectConfig& oc : enabledObjectConfigs(cfg)) {
            ObjectGeometry g = prepareObject(oc, cfg.terrain, cfg.frequencyHz);
            if (!g.enabled)
                continue;
            objects.push_back(g);
        }
        adv.objectCount = static_cast<int>(objects.size());
        if (!objects.empty()) {
            const ObjectRefinement refine = planObjectRefinement(cfg, objects);
            adv.objectAutoRefineRequired = refine.requiredScale;
            adv.objectAutoRefineFactor = refine.scale;
            adv.objectAutoRefineLimited = refine.limited;

            const double hCell = std::max(cfg.grid.dy, cfg.grid.dz);
            const double physYMin = (static_cast<double>(crop) - cfg.grid.ny / 2.0) * cfg.grid.dy;
            const double physYMax =
                (static_cast<double>(cfg.grid.ny - crop - 1) - cfg.grid.ny / 2.0) * cfg.grid.dy;

            bool anyOutside = false;
            bool anyPml = false;
            bool anyAutoPasses = false;
            int maxPasses = 1;
            for (const ObjectGeometry& g : objects) {
                if (g.reflectionPasses == kReflectionPassesAuto)
                    anyAutoPasses = true;
                else
                    maxPasses = std::max(maxPasses, g.reflectionPasses);
                const double limit = objectResolvingStepLimit(g, lambda, cfg.grid.qualityDiv);
                if (std::isfinite(limit) && limit > 0.0) {
                    if (adv.objectCellLimitM <= 0.0)
                        adv.objectCellLimitM = limit;
                    else
                        adv.objectCellLimitM = std::min(adv.objectCellLimitM, limit);
                    if (hCell > limit * (1.0 + 1.0e-9))
                        adv.objectResolutionLow = true;
                }
                const double hCenter = sampleTerrain(cfg.terrain, g.centerX, g.centerY).h;
                const bool overlapsX = g.maxX > cfg.x0 && g.minX < cfg.xMax;
                const bool overlapsY = g.maxY > physYMin && g.minY < physYMax;
                const bool belowGround = g.maxZ < 0.0;
                const bool aboveTop = g.minZ > hCenter + adv.physicalTopZM + 1.0e-9;
                const bool outside = !overlapsX || !overlapsY || belowGround || aboveTop;
                if (outside)
                    anyOutside = true;
                const bool sideInPml = overlapsY && (g.minY < physYMin || g.maxY > physYMax);
                const bool topInPml = g.maxZ > hCenter + adv.physicalTopZM + 1.0e-9;
                if (!outside && (sideInPml || topInPml))
                    anyPml = true;
            }
            adv.objectOutsidePhysical = anyOutside;
            adv.objectInPml = anyPml;
            adv.objectReflectionAuto = anyAutoPasses;
            adv.objectReflectionPasses =
                anyAutoPasses
                    ? kReflectionPassesAuto
                    : ((maxPasses > 1) ? std::min(maxPasses, kReflectionManualMaxPasses) : 1);
            adv.objectReflectionTimeMultiplier =
                reflectionTimeMultiplier(adv.objectReflectionPasses, true);
            // Крупный объект в области расчёта рекомендует широкоугольную
            // коррекцию даже над плоской землёй и при узком луче: дифракция
            // на гранях и отражения создают волны под большими углами, а
            // коррекция также подавляет высокоугловые сеточные моды. Это
            // мягкая рекомендация — critical по углу/рельефу не поднимаем.
            if (!anyOutside)
                adv.wideAngleNeeded = true;
        }
    }

    return adv;
}

} // namespace pwe
