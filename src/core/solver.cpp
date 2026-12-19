#include "solver.hpp"

#include "fft2.hpp"
#include "logging.hpp"
#include "solver_internal.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace pwe {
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

SolverResult PweSolver::run(const SolverConfig& cfgIn, const std::atomic_bool* cancel,
                            const ProgressFn& progress, const LiveFn& live,
                            const std::atomic_bool* pause) const
{
    SolverResult res;
    const auto tStart = std::chrono::steady_clock::now();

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

        // Поперечное волновое число по Y — для широкоугольной коррекции.
        // По Z коррекция работает на расширенной сетке, поэтому шаг по k_z
        // считается там, где создаётся буфер (dkzWide).
        const double dky = 2.0 * kPi / (static_cast<double>(ny) * dy);

        // Комплексный импеданс почвы для условия Леонтовича (см.
        // detail::groundImpedance и docs/model.md, §5.8).
        const Complex eta = groundImpedance(cfg);

        const PmlStretch pml = makePmlStretch(cfg, ny, nz);

        std::vector<Complex> u = source.field;
        std::vector<Complex> un = u;
        prof.setup += since(tSetup);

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

        std::vector<double> hx(ny), hy(ny), hyy(ny);
        std::vector<double> hNode(ny);
        std::vector<double> hSmooth(ny);
        std::vector<double> hxSmooth(ny);
        size_t nextTarget = 0;
        double x = cfg.x0;
        int steps = 0;
        double totalIterations = 0.0;
        const double epsX = 1.0e-9;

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

        auto buildSlice = [&](double xAt, double w, bool withStats,
                              bool needReference) -> FieldSlice {
            // Поле на срезе: линейная интерполяция между двумя шагами марша,
            // чтобы срез стоял ровно на запрошенной дальности. Иначе при
            // dx = 0.7 м срез «40 м» попадал бы на 40.6 м (первый узел за
            // целью), и подпись обещала бы не то, что посчитано.
            auto fieldAt = [&](size_t idx) -> Complex {
                return (1.0 - w) * un[idx] + w * u[idx];
            };

            // Опорное поле в свободном пространстве: аналитическое
            // распространение того же углового спектра и обратное БПФ.
            // Кадру живой карты в режиме «Поле» оно не нужно — это БПФ на
            // каждый кадр, и его пропуск заметно ускоряет анимацию.
            const auto tRef = Clock::now();
            std::vector<Complex>& ref = refScratch;
            double refMax = 0.0;
            if (needReference) {
                refFft.setThreads(liveWorkers());
                ref.assign(refSpectrum.begin(), refSpectrum.end());
                const double dxRef = xAt - cfg.x0;
                for (size_t idx = 0; idx < ref.size(); ++idx) {
                    // Вертикальный сдвиг источника на его физическую высоту
                    // h(x0,0): exp(−i·kz·h0) в спектре. В координатах z'
                    // реальный источник стоит на h_a, а свободное поле должно
                    // быть полем того же источника на высоте h_a + h(x0,0).
                    const int mIdx = static_cast<int>(idx % static_cast<size_t>(refNz));
                    const int mm = (mIdx < refNz / 2) ? mIdx : mIdx - refNz;
                    const double kzShift = mm * refDkz * sourceTerrainH;
                    const double kp2 = refKPerp2[idx];
                    if (cfg.exactReference || cfg.wideAngle) {
                        // Точный закон распространения свободного поля:
                        // kx = √(k0² − κ²). Затухающие (κ > k0) компоненты
                        // экспоненциально убывают, а не осциллируют.
                        if (kp2 <= k0 * k0) {
                            const double phase = (std::sqrt(k0 * k0 - kp2) - k0) * dxRef - kzShift;
                            ref[idx] *= Complex(std::cos(phase), std::sin(phase));
                        } else {
                            const double phase = -k0 * dxRef - kzShift;
                            ref[idx] *= std::exp(-std::sqrt(kp2 - k0 * k0) * dxRef) *
                                        Complex(std::cos(phase), std::sin(phase));
                        }
                    } else {
                        const double phase = -kp2 * dxRef / (2.0 * k0) - kzShift;
                        ref[idx] *= Complex(std::cos(phase), std::sin(phase));
                    }
                }
                refFft.inverse(ref, refNy, refNz);
                for (const Complex& v : ref)
                    refMax = std::max(refMax, std::abs(v));
            }
            prof.refFft += since(tRef);

            FieldSlice slice;
            slice.x = xAt;
            slice.hasReference = needReference;
            slice.refMaxDb = needReference ? 20.0 * std::log10(std::max(refMax, 1.0e-30)) : 0.0;
            slice.ny = cny;
            slice.nz = cnz;
            slice.dy = dy;
            slice.dz = dz;
            slice.yMin = (crop - ny / 2) * dy;
            slice.yMax = (ny - crop - 1 - ny / 2) * dy;
            slice.zMin = 0.0;
            slice.zMax = (nz - crop - 1) * dz;
            slice.values.resize(static_cast<size_t>(cny) * cnz);
            if (needReference)
                slice.refDb.assign(static_cast<size_t>(cny) * cnz, -1.0e30f);
            slice.terrain.resize(cny);

            double statsMin = 1.0e300;
            double statsMax = -1.0e300;
            // Численный ноль опорного поля: ниже него |u_free| уже не
            // отличимо от нуля. Порог, при котором F = поле − опорное
            // осмыслен, задаётся при выводе (FieldBackend::dynamicRangeDb):
            // он зависит от того, что показывать, а не от счёта.
            const double refFloor = needReference ? std::max(1.0e-12, 1.0e-9 * refMax) : 1.0;
            // Насколько поле превышает максимум свободного поля (см.
            // FieldSlice::fieldExcessDb). Формула не зависит от опорного
            // поля в точке, поэтому считаем по всем ячейкам.
            double fieldExcess = -1.0e300;

            const auto tCells = Clock::now();
            for (int j = crop; j < ny - crop; ++j) {
                const int cj = j - crop;
                const TerrainSample t = sampleTerrain(cfg.terrain, xAt, (j - ny / 2) * dy);
                slice.terrain[cj] = t.h;

                // Приёмник в точке z' находится на физической высоте
                // z = h(x,y) + z'. Опорное поле свободного пространства
                // берём на той же высоте, иначе над приподнятым рельефом
                // отношение |u|/|u_free| завышается на десятки дБ. Источник
                // опорного поля уже стоит на своей физической высоте
                // h(x0,0) + h_a (вертикальный сдвиг спектра выше), поэтому
                // сдвиг равен h(x,y), а не h(x,y) − h(x0,0).
                const double shift = t.h / dz;
                const int shiftLo = static_cast<int>(std::floor(shift));
                const double shiftFrac = shift - shiftLo;
                // Строка увеличенной сетки, соответствующая y_j = (j − ny/2)·dy:
                // (jr − refNy/2)·dy = (j − ny/2)·dy → jr = j + refNy/2 − ny/2.
                const int jr = j + refNy / 2 - ny / 2;
                const size_t refRow = static_cast<size_t>(jr) * refNz;
                // Верхняя граница сетки опорного поля: выше неё поля нет.
                // Раньше недостающая точка интерполяции считалась нулём, и
                // ячейка у самой границы получала опорное поле на десятки дБ
                // ниже настоящего — F раздувался до +20…+30 дБ. Теперь такие
                // ячейки честно уходят в «нет данных».
                auto refAbs = [&](int mRef) -> double {
                    if (mRef < 0 || mRef >= refNz)
                        return 0.0;
                    return std::abs(ref[refRow + static_cast<size_t>(mRef)]);
                };

                for (int m = 0; m < cnz; ++m) {
                    const size_t full = static_cast<size_t>(j) * nz + m;
                    const double amp = std::abs(fieldAt(full));
                    const size_t idx = static_cast<size_t>(cj) * cnz + m;

                    // Храним обе величины сразу: поле (оно от режима не
                    // зависит) и опорное поле. Множитель F = values - refDb,
                    // поэтому переключение режима в интерфейсе не требует
                    // повторного счёта. У кадра без опорного поля refDb пуст.
                    const double fieldDb = 20.0 * std::log10(std::max(amp, 1.0e-30));
                    slice.values[idx] = fieldDb;

                    if (needReference) {
                        // Сдвиг приёмника на h(x,y)/dz. Интерполяция нужна,
                        // только если сдвиг дробный; при целом сдвиге второй
                        // отсчёт не используется (и может быть за сеткой).
                        const int mRefLo = m + shiftLo;
                        const bool haveLo = mRefLo >= 0 && mRefLo < refNz;
                        const bool needHi = shiftFrac > 1.0e-12;
                        const bool haveHi = mRefLo + 1 < refNz;
                        const bool refKnown = haveLo && (!needHi || haveHi);
                        double refAmp = 0.0;
                        if (refKnown) {
                            refAmp = (1.0 - shiftFrac) * refAbs(mRefLo);
                            if (needHi)
                                refAmp += shiftFrac * refAbs(mRefLo + 1);
                        }
                        if (!refKnown || refAmp < refFloor)
                            slice.refDb[idx] = -1.0e30f;
                        else
                            slice.refDb[idx] = static_cast<float>(20.0 * std::log10(refAmp));

                        fieldExcess =
                            std::max(fieldExcess, 20.0 * std::log10(std::max(amp, refFloor) /
                                                                    std::max(refMax, 1.0e-30)));
                    }

                    if (withStats) {
                        const double v = std::clamp(fieldDb, -120.0, 40.0);
                        statsMin = std::min(statsMin, v);
                        statsMax = std::max(statsMax, v);
                    }
                }
            }

            slice.fieldExcessDb = fieldExcess;
            prof.cells += since(tCells);

            if (withStats && statsMin <= statsMax) {
                slice.minDb = statsMin;
                slice.maxDb = statsMax;
            }

            return slice;
        };

        // Срез на запрошенную дальность: со статистикой, в список результата.
        // Опорное поле считаем всегда — по нему переключается режим вывода
        // без повторного счёта.
        auto capture = [&](double xAt, double w) {
            const auto tCap = Clock::now();
            res.slices.push_back(buildSlice(xAt, w, true, true));
            res.fieldExcessDb = std::max(res.fieldExcessDb, res.slices.back().fieldExcessDb);
            prof.capture += since(tCap);
            ++prof.captures;
        };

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

        // Производные рельефа по Y берём из того же сеточного профиля h(y),
        // который видит схема, а не из аналитических формул типа рельефа. На
        // изломе (вершина и подошва клина, гребень) наклон меняется скачком:
        // аналитическая h_yy там равна нулю, хотя для сетки это дельта
        // кривизны. Пропущенная дельта делает разностный оператор
        // несамосопряжённым, и на крутых изломах поле экспоненциально растёт
        // вдоль X — у клина по умолчанию это давало +100 дБ над вершиной.
        // Конечные разности по h дают согласованные h_y и h_yy: рост исчезает,
        // а на гладком рельефе результат не меняется.
        auto sampleStepTerrain = [&](double xMid) {
            const auto tTerrain = Clock::now();
            for (int j = 0; j < ny; ++j) {
                const TerrainSample t = sampleTerrain(cfg.terrain, xMid, (j - ny / 2) * dy);
                if (t.h < -1.0e-9)
                    throw std::invalid_argument("Рельеф h(x,y) должен быть неотрицательным");
                hx[j] = t.hx;
                hNode[j] = t.h;
            }

            // Сглаживаем h(y) на масштабе пары ячеек, прежде чем считать
            // производные. Математический излом (острие и подошва клина,
            // гребень) на сетке выглядит как дельта-кривизна в одном узле:
            // её спектр — broadband, вплоть до шага сетки. Схема Кранка–
            // Николсона такие поперечные волны не затухает, и вдоль трассы
            // остаются «зубчики» с периодом 2–4 узла. Гауссово ядро
            // (σ ≈ 2·dy, радиус 4 узла) размазывает дельту по девяти узлам:
            // геометрия склона не меняется, а сеточный источник исчезает.
            // Радиус 3σ важен: обрезанное по ±2 ячейки ядро само даёт
            // высокочастотные боковые лепестки и почти не помогает.
            // h, hy и hyy берутся из одного сглаженного профиля, поэтому
            // разностный оператор остаётся согласованным.
            constexpr double w0 = 0.20416;
            constexpr double w1 = 0.18017;
            constexpr double w2 = 0.12383;
            constexpr double w3 = 0.06628;
            constexpr double w4 = 0.02763;
            for (int j = 0; j < ny; ++j) {
                const int jm1 = std::max(0, j - 1);
                const int jp1 = std::min(ny - 1, j + 1);
                const int jm2 = std::max(0, j - 2);
                const int jp2 = std::min(ny - 1, j + 2);
                const int jm3 = std::max(0, j - 3);
                const int jp3 = std::min(ny - 1, j + 3);
                const int jm4 = std::max(0, j - 4);
                const int jp4 = std::min(ny - 1, j + 4);
                hSmooth[j] = w0 * hNode[j] + w1 * (hNode[jm1] + hNode[jp1]) +
                             w2 * (hNode[jm2] + hNode[jp2]) + w3 * (hNode[jm3] + hNode[jp3]) +
                             w4 * (hNode[jm4] + hNode[jp4]);
                // Наклон вдоль трассы тоже сглаживаем по Y: у повёрнутого
                // клина линия излома пересекает сетку, и hx(y) меняется
                // скачком. В согласовании hy/hyy он не участвует, поэтому
                // отдельное сглаживание не ломает самосопряжённость.
                hxSmooth[j] = w0 * hx[j] + w1 * (hx[jm1] + hx[jp1]) + w2 * (hx[jm2] + hx[jp2]) +
                              w3 * (hx[jm3] + hx[jp3]) + w4 * (hx[jm4] + hx[jp4]);
            }
            for (int j = 0; j < ny; ++j)
                hx[j] = hxSmooth[j];

            for (int j = 0; j < ny; ++j) {
                const int jm = std::max(0, j - 1);
                const int jp = std::min(ny - 1, j + 1);
                hy[j] = (hSmooth[jp] - hSmooth[jm]) / ((jp - jm) * dy);
                hyy[j] = (jp > j && j > jm)
                             ? (hSmooth[jp] - 2.0 * hSmooth[j] + hSmooth[jm]) / (dy * dy)
                             : 0.0;
            }
            prof.terrain += since(tTerrain);
        };

        // Широкоугольная коррекция: недостающая фаза точного распространения
        // добавляется не в схему шага, а отдельным спектральным множителем
        // после него. Для моды с поперечным волновым числом κ:
        //   точная фаза за шаг      exp(i·dx·(√(k0²−κ²) − k0)),
        //   параксиальный шаг       exp(−i·dx·κ_d²/(2k0)),
        // поэтому коррекция       exp(i·dx·[(√(k0²−κ²) − k0) + κ_d²/(2k0)]),
        // где κ_d² — символ дискретного лапласиана на сетке. Второе слагаемое
        // попутно убирает поперечную сеточную дисперсию в свободном поле;
        // на рельефе и в PML оператор не диагонален, и это приближение.
        //
        // Куда именно применяется коррекция, решает wideAnglePmlMask. По
        // умолчанию (true) внутри PML она не применяется вовсе: там координата
        // растянута, и свободная фаза неверна. Резкая граница «коррекция
        // есть / нет» — это скачок фазы на несколько радиан за шаг для крутых
        // мод, то есть отражающая поверхность (именно она давала ложные
        // отражения у верхнего края карты), поэтому коррекция плавно
        // выключается ещё в физической области — на smootherstep-переходе
        // шириной до 2·PML узлов (см. wideMask ниже). При
        // wideAnglePmlMask = false коррекция применяется ко всему полю,
        // включая PML; это оставлено только для сравнения и на практике даёт
        // паразитные волны у границ.
        std::vector<double> wideMask;
        if (cfg.wideAngle && cfg.wideAnglePmlMask && cfg.pmlWidth > 0) {
            wideMask.assign(static_cast<size_t>(ny) * nz, 1.0);
            // Плавная ступень C² (smootherstep): нулевые первая и вторая
            // производные на концах. Обычный smoothstep C¹ оставляет излом
            // второй производной, и тот на крутых углах даёт слабую рябь у
            // верхнего края.
            auto smooth = [](double t) {
                t = std::clamp(t, 0.0, 1.0);
                return t * t * t * (t * (t * 6.0 - 15.0) + 10.0);
            };
            // Переход растянут на 2·PML узлов в физической области, где поле
            // у границы уже мало (почему нельзя резать резко — см. выше).
            const int pmlWidth = cfg.pmlWidth;
            // Ширина перехода — до 2·PML, но не больше четверти физической
            // ширины: иначе встречные пожелания с боков накладываются друг
            // на друга, и коррекция оказывается неполной в середине области
            // (важно для узких сеток).
            const int rampSide = std::clamp((ny - 2 * pmlWidth) / 4, 1, std::max(1, 2 * pmlWidth));
            const int rampTop = std::clamp((nz - pmlWidth) / 4, 1, std::max(1, 2 * pmlWidth));
            auto sideWeight = [&](int i, int n) {
                if (i < pmlWidth || i >= n - pmlWidth)
                    return 0.0;
                if (i < pmlWidth + rampSide)
                    return smooth(static_cast<double>(i - pmlWidth) / rampSide);
                if (i > n - pmlWidth - rampSide)
                    return smooth(static_cast<double>(n - pmlWidth - i) / rampSide);
                return 1.0;
            };
            // По Z PML только сверху: снизу физическая земля.
            auto topWeight = [&](int m) {
                if (m >= nz - pmlWidth)
                    return 0.0;
                if (m > nz - pmlWidth - rampTop)
                    return smooth(static_cast<double>(nz - pmlWidth - m) / rampTop);
                return 1.0;
            };
            for (int j = 0; j < ny; ++j)
                for (int m = 0; m < nz; ++m)
                    wideMask[static_cast<size_t>(j) * nz + m] = sideWeight(j, ny) * topWeight(m);
        }
        std::vector<Complex> wideOrig;
        if (!wideMask.empty())
            wideOrig.resize(static_cast<size_t>(ny) * nz);

        // Буфер фильтра сеточных мод внутри PML (см. ниже). Размер — по
        // слою и двум строкам запаса; выделяется один раз на прогон.
        std::vector<Complex> pmlFilterBuf;

        // Широкоугольная коррекция считается на расширенной по Z сетке, как и
        // сдвиг по наклону. БПФ периодично, а поле на верхней границе (PML и
        // жёсткий ноль) совсем не равно полю у земли. Без запаса сильное поле
        // в PML при каждом шаге «заворачивалось» бы к земле: замер на узком
        // пакете у стенки даёт −46 дБ от его амплитуды прямо в рабочей
        // области. Запас — максимум сдвига за подшаг по Z, как в
        // applySlopeShear; сверху и снизу дополняем нулём.
        std::unique_ptr<Fft2D> wideFft;
        std::vector<Complex> wideBuf;
        int wideNz = 0;
        int widePad = 0;

        // Точный наклон рельефа вдоль трассы: член −2ik0 hx ∂u/∂z' в
        // выпрямленных координатах — это перенос поля по z' со скоростью hx.
        // В спектре по z' он диагонален (exp(i·hx·k_z·dx)) и унитарен, поэтому
        // не накладывает ограничений ни на шаг, ни на крутизну склона.
        // В прогонке при spectralSlope этот член выключен, иначе он вошёл бы
        // в расчёт дважды.
        //
        // Сдвиг считается на расширенной по z' сетке: снизу поле продолжено
        // постоянным (земля), сверху — нулём (PML). Без этого БПФ периодично,
        // и сильное поле у земли при сдвиге вниз заворачивалось бы наверх,
        // создавая ложные отражения у верхнего края. Запас по краям больше
        // максимального сдвига за один подшаг. Буфер выделяется при первом
        // реальном сдвиге: на плоском рельефе и гребне вдоль X (hx = 0)
        // платить за него не нужно.
        std::unique_ptr<Fft2D> shearFft;
        std::vector<Complex> shearBuf;
        int shearNz = 0;
        int shearPad = 0;

        auto applySlopeShear = [&](std::vector<Complex>& field, double step) {
            bool any = false;
            for (int j = 0; j < ny; ++j) {
                if (hx[static_cast<size_t>(j)] != 0.0) {
                    any = true;
                    break;
                }
            }
            if (!any)
                return;

            const int workers = liveWorkers();
            if (!shearFft) {
                const int padNeeded = std::max(16, nz / 8 + 8);
                int nzp = 16;
                while (nzp < nz + 2 * padNeeded)
                    nzp <<= 1;
                shearNz = nzp;
                shearPad = (shearNz - nz) / 2;
                shearFft = std::make_unique<Fft2D>(shearNz, workers);
                shearBuf.assign(static_cast<size_t>(ny) * shearNz, Complex(0.0, 0.0));
            }
            shearFft->setThreads(workers);

            // Сдвиг за подшаг не должен выходить за запас расширения; при
            // экстремальных dx/dz и наклоне дробим сдвиг на части.
            const int limit = std::max(1, nz / 8);
            int maxCells = 0;
            for (int j = 0; j < ny; ++j)
                maxCells = std::max(
                    maxCells,
                    static_cast<int>(std::ceil(std::abs(hx[static_cast<size_t>(j)]) * step / dz)));
            const int parts = std::max(1, (maxCells + limit - 1) / limit);
            const double sub = step / static_cast<double>(parts);
            const double dkzP = 2.0 * kPi / (static_cast<double>(shearNz) * dz);
            // Сеточные моды по Z′ нужно гасить: сдвиг унитарен, и, в отличие
            // от разности против потока, не вносит численной диффузии. Без
            // неё изломы рельефа (вершина и подошва клина, гребень) возбуждают
            // моды с периодом 2–4 узла, и те тянутся вдоль трассы полосами.
            // Окно s⁸ действует только у шага сетки: при s = 0.5 (κ_z ≈ k0)
            // оно даёт ~0.4 % за шаг, а ниже 0.4 — практически ноль, поэтому
            // распространяющиеся волны не страдают. Гашение пропорционально
            // наклону: шум рождается там, где он есть.
            const double sNyq = 0.5 * static_cast<double>(shearNz);
            constexpr double kShearDamp = 40.0;

            for (int part = 0; part < parts; ++part) {
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
                for (int j = 0; j < ny; ++j) {
                    const size_t row = static_cast<size_t>(j) * nz;
                    const size_t prow = static_cast<size_t>(j) * shearNz;
                    const Complex ground = field[row];
                    for (int k = 0; k < shearPad; ++k)
                        shearBuf[prow + static_cast<size_t>(k)] = ground;
                    for (int m = 0; m < nz; ++m)
                        shearBuf[prow + static_cast<size_t>(shearPad + m)] =
                            field[row + static_cast<size_t>(m)];
                    for (int k = shearPad + nz; k < shearNz; ++k)
                        shearBuf[prow + static_cast<size_t>(k)] = Complex(0.0, 0.0);
                }
                shearFft->forwardAlongZ(shearBuf, ny, shearNz);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
                for (int j = 0; j < ny; ++j) {
                    const double hxv = hx[static_cast<size_t>(j)];
                    if (hxv == 0.0)
                        continue;
                    const size_t prow = static_cast<size_t>(j) * shearNz;
                    for (int m = 0; m < shearNz; ++m) {
                        const int mm = (m < shearNz / 2) ? m : m - shearNz;
                        const double phase = mm * dkzP * hxv * sub;
                        Complex shift(std::cos(phase), std::sin(phase));
                        const double s = std::abs(mm) / sNyq;
                        if (s > 0.4) {
                            const double s2 = s * s;
                            const double s8 = s2 * s2 * s2 * s2;
                            shift *= std::exp(-kShearDamp * std::abs(hxv) * sub * s8);
                        }
                        shearBuf[prow + static_cast<size_t>(m)] *= shift;
                    }
                }
                shearFft->inverseAlongZ(shearBuf, ny, shearNz);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
                for (int j = 0; j < ny; ++j) {
                    const size_t row = static_cast<size_t>(j) * nz;
                    const size_t prow = static_cast<size_t>(j) * shearNz;
                    for (int m = 0; m < nz; ++m)
                        field[row + static_cast<size_t>(m)] =
                            shearBuf[prow + static_cast<size_t>(shearPad + m)];
                }
            }
        };

        auto applyWideAngle = [&](std::vector<Complex>& field, double step) {
            // Скорость поглощения высокоугловых мод у κ = k0 в единицах k0:
            // exp(−step·kHighAngleK0·k0) на шаге. Физические волны до 47.7°
            // (κ ≤ 0.74·k0) не затрагиваются вовсе.
            constexpr double kHighAngleK0 = 0.5;
            const int workers = liveWorkers();
            const std::ptrdiff_t cells = static_cast<std::ptrdiff_t>(field.size());
            if (!wideMask.empty()) {
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
                for (std::ptrdiff_t i = 0; i < cells; ++i)
                    wideOrig[static_cast<size_t>(i)] = field[static_cast<size_t>(i)];
            }

            if (!wideFft) {
                const int padNeeded = std::max(16, nz / 8 + 8);
                int nzp = 16;
                while (nzp < nz + 2 * padNeeded)
                    nzp <<= 1;
                wideNz = nzp;
                widePad = (wideNz - nz) / 2;
                // forward()/inverse() — двумерные: движок должен уметь и ny, и
                // wideNz. У широкой по Y сетки (например, 2048×512) запас по
                // Z′ даёт wideNz = 1024 < ny, и maxN = wideNz ронял первый же
                // шаг с «transform is larger than maxN».
                wideFft = std::make_unique<Fft2D>(std::max(ny, wideNz), workers);
                wideBuf.assign(static_cast<size_t>(ny) * wideNz, Complex(0.0, 0.0));
            }
            wideFft->setThreads(workers);

            // Копия с запасом: снизу и сверху — нули. Поле у земли в рабочей
            // области не продолжается вниз, а PML сверху и так почти нулевое
            // на границе; маска всё равно гасит коррекцию у обоих краёв.
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (int j = 0; j < ny; ++j) {
                const size_t row = static_cast<size_t>(j) * nz;
                const size_t prow = static_cast<size_t>(j) * wideNz;
                for (int k = 0; k < widePad; ++k)
                    wideBuf[prow + static_cast<size_t>(k)] = Complex(0.0, 0.0);
                for (int m = 0; m < nz; ++m)
                    wideBuf[prow + static_cast<size_t>(widePad + m)] = field[row + m];
                for (int k = widePad + nz; k < wideNz; ++k)
                    wideBuf[prow + static_cast<size_t>(k)] = Complex(0.0, 0.0);
            }

            wideFft->forward(wideBuf, ny, wideNz);
            const double dkzWide = 2.0 * kPi / (static_cast<double>(wideNz) * dz);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (int j = 0; j < ny; ++j) {
                const int jj = (j < ny / 2) ? j : j - ny;
                const double ky = jj * dky;
                const double sy = std::sin(0.5 * ky * dy);
                const double kd2y = 4.0 * sy * sy / (dy * dy);
                const size_t prow = static_cast<size_t>(j) * wideNz;
                for (int m = 0; m < wideNz; ++m) {
                    const int mm = (m < wideNz / 2) ? m : m - wideNz;
                    const double kz = mm * dkzWide;
                    const double kp2 = ky * ky + kz * kz;
                    Complex& v = wideBuf[prow + static_cast<size_t>(m)];
                    const double kappa = std::sqrt(kp2);
                    const double kCut0 = 0.74 * k0;
                    const double kCut1 = 0.93 * k0;
                    // Высокоугловую часть спектра мягко поглощаем. У самой
                    // границы полосы пропускания дискретный оператор и PML
                    // уже плохо описывают моду, и большая фазовая поправка
                    // превращает рассеянное поле в паразитные полосы. Изломы
                    // рельефа (подошва и вершина клина) возбуждают сеточные
                    // моды с периодом 3–4 узла у κ ≈ 0.75–1.0·k0: CN-шаг
                    // унитарен, PML их внутри рабочей области не трогает, и
                    // с широкоугольной коррекцией они тянутся вдоль трассы
                    // до верха карты полосой −105…−120 дБ. Скорость гашения
                    // растёт гладко (3u²−2u³) от нуля на 0.74·k0 (47.7°) до
                    // kHighAngleK0·k0 при κ = k0; волны до 47.7° не
                    // затрагиваются. Для затухающих компонент (κ ≥ k0) к
                    // этому добавляется точное exp(−step·√(κ²−k0²)).
                    const double u = std::clamp((kappa - kCut0) / (k0 - kCut0), 0.0, 1.0);
                    const double highAngleRate =
                        kHighAngleK0 * k0 * u * u * (3.0 - 2.0 * u);
                    if (kp2 >= k0 * k0) {
                        v *= std::exp(-step * (highAngleRate + std::sqrt(kp2 - k0 * k0)));
                        continue;
                    }
                    const double sz = std::sin(0.5 * kz * dz);
                    const double kd2 = kd2y + 4.0 * sz * sz / (dz * dz);
                    // Шаг Кранка–Николсона поворачивает фазу моды на
                    // −2·atan(dx·κ_d²/(4k0)), а не на −dx·κ_d²/(2k0): при
                    // больших κ второе уже далеко от истины. Поэтому
                    // компенсируем именно арктангенс.
                    const double s = step * kd2 / (4.0 * k0);
                    double phase = step * (std::sqrt(k0 * k0 - kp2) - k0) + 2.0 * std::atan(s);
                    // Фазовая поправка полная до 47.7° и плавно сходит на
                    // нет к 68.5° (0.93·k0).
                    if (kappa > kCut0) {
                        const double t = std::clamp((kappa - kCut0) / (kCut1 - kCut0), 0.0, 1.0);
                        phase *= 0.5 * (1.0 + std::cos(kPi * t));
                    }
                    if (highAngleRate > 0.0)
                        v *= std::exp(-step * highAngleRate);
                    v *= Complex(std::cos(phase), std::sin(phase));
                }
            }
            wideFft->inverse(wideBuf, ny, wideNz);
            // Смешиваем с исходным полем по маске: в PML и у его края
            // остаётся то, что дал шаг (там растянутая координата, и
            // свободная фаза неверна), внутри — скорректированное поле.
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (int j = 0; j < ny; ++j) {
                const size_t row = static_cast<size_t>(j) * nz;
                const size_t prow = static_cast<size_t>(j) * wideNz;
                if (wideMask.empty()) {
                    for (int m = 0; m < nz; ++m)
                        field[row + static_cast<size_t>(m)] =
                            wideBuf[prow + static_cast<size_t>(widePad + m)];
                } else {
                    for (int m = 0; m < nz; ++m) {
                        const size_t k = row + static_cast<size_t>(m);
                        const Complex corrected = wideBuf[prow + static_cast<size_t>(widePad + m)];
                        field[k] = wideOrig[k] + wideMask[k] * (corrected - wideOrig[k]);
                    }
                }
            }
        };

        // Скрчатч-буферы SOR: выделяем один раз на прогон, а не на каждый шаг.
        SorScratch scratch;
        {
            const auto tAlloc = Clock::now();
            // Буферы прогонок — по одному набору на возможный поток. Даже если
            // потоков на ходу станет больше, перевыделять память в горячем
            // цикле не придётся; текущее число ограничивается maxWorkers.
            const int maxWorkers = std::max(res.threads, workerCount(kMaxLiveThreads, ny, nz));
            const size_t cells = static_cast<size_t>(ny) * nz;
            scratch.maxWorkers = maxWorkers;
            scratch.cpZ.resize(cells);
            scratch.invZ.resize(cells);
            scratch.AcoefZ.resize(cells);
            scratch.alphaBC.resize(static_cast<size_t>(ny));
            scratch.betaBC.resize(static_cast<size_t>(ny));
            scratch.gammaBC.resize(static_cast<size_t>(ny));
            scratch.AcoefBC.resize(static_cast<size_t>(ny));
            scratch.cpY.resize(cells);
            scratch.invY.resize(cells);
            scratch.AySub.resize(static_cast<size_t>(ny));
            scratch.AySup.resize(static_cast<size_t>(ny));
            scratch.dpBuf.assign(static_cast<size_t>(maxWorkers),
                                 std::vector<Complex>(static_cast<size_t>(nz)));
            scratch.lineBuf.assign(static_cast<size_t>(maxWorkers),
                                   std::vector<Complex>(static_cast<size_t>(nz)));
            scratch.dpYBuf.assign(static_cast<size_t>(maxWorkers),
                                  std::vector<Complex>(static_cast<size_t>(ny)));
            scratch.lineYBuf.assign(static_cast<size_t>(maxWorkers),
                                    std::vector<Complex>(static_cast<size_t>(ny)));
            prof.alloc += since(tAlloc);
        }

        // Краткое описание максимума поля для журнала и сообщения об отказе.
        // Отдельно считаем максимум вне PML: если весь рост сидит в
        // поглощающем слое, ссылаться на крутизну рельефа бессмысленно — это
        // счётная неустойчивость границы.
        const int pmlW = std::max(0, cfg.pmlWidth);
        const int pmlTopZ = nz - pmlW;
        auto inPml = [&](int j, int m) {
            if (pmlW <= 0)
                return false;
            return j < pmlW || j >= ny - pmlW || m >= pmlTopZ;
        };
        auto describePeak = [&](const std::vector<Complex>& f, bool& inPmlFlag) {
            int peakJ = 0;
            int peakM = 0;
            double peak2 = 0.0;
            for (int j = 1; j < ny - 1; ++j)
                for (int m = 1; m < nz - 1; ++m) {
                    const double a2 = std::norm(f[static_cast<size_t>(j) * nz + m]);
                    if (a2 > peak2) {
                        peak2 = a2;
                        peakJ = j;
                        peakM = m;
                    }
                }
            // Ширина по уровню −3 дБ: широкое пятно — многолучевая
            // интерференция, одна-две ячейки — счётный выброс.
            int cells3Db = 0;
            for (int j = 1; j < ny - 1; ++j)
                for (int m = 1; m < nz - 1; ++m)
                    if (std::norm(f[static_cast<size_t>(j) * nz + m]) > 0.5 * peak2)
                        ++cells3Db;

            int outJ = 0;
            int outM = 0;
            double out2 = 0.0;
            for (int j = 1; j < ny - 1; ++j)
                for (int m = 1; m < nz - 1; ++m) {
                    if (inPml(j, m))
                        continue;
                    const double a2 = std::norm(f[static_cast<size_t>(j) * nz + m]);
                    if (a2 > out2) {
                        out2 = a2;
                        outJ = j;
                        outM = m;
                    }
                }

            inPmlFlag = inPml(peakJ, peakM);
            const char* where = "в физической области";
            if (pmlW > 0 && peakM >= pmlTopZ)
                where = "в верхнем PML";
            else if (inPmlFlag)
                where = "в боковом PML";

            std::ostringstream os;
            os << "максимум при y = " << ((peakJ - ny / 2) * dy) << " м, z = " << (peakM * dz)
               << " м (" << where << "), ячеек в пределах 3 дБ: " << cells3Db;
            if (pmlW > 0) {
                if (out2 > 0.0)
                    os << ", вне PML максимум " << (10.0 * std::log10(out2))
                       << " дБ при y = " << ((outJ - ny / 2) * dy) << " м, z = " << (outM * dz)
                       << " м";
                else
                    os << ", вне PML поля нет";
            }
            return os.str();
        };

        // Марш по X с номинальным шагом dxStep. Шаг, на котором итерации SOR
        // не сошлись, дробится на месте: крутой наклон рельефа вдоль трассы
        // (поперечный гребень, обрыв) делает матрицу шага сильно
        // несимметричной, и мелкий шаг нужен только там, где этот наклон есть.
        // Уточнение с начала трассы остаётся крайней мерой (см. ниже).
        // Возвращает true, если не помогло и дробление.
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
            double lastSubdivLogX = cfg.x0 - 1.0e9;

            // Живая карта: следующий кадр и его шаг. При продолжении трассы
            // с последнего удачного места отсчёт начинается от текущего x,
            // а не с начала: уже показанные кадры повторять незачем.
            const double liveSpan = cfg.xMax - cfg.x0;
            const double liveStep =
                (live && liveSpan > 0.0) ? std::max(1.0, liveSpan / kMaxLiveFrames) : 0.0;
            double nextLive = x + liveStep;

            // Начальное поле источника — свободная апертура; на земле оно не
            // обязано удовлетворять условию Леонтовича. Согласуем строку
            // m = 0 сразу, иначе под первым узлом возникает скачок, который
            // возбуждает слабо затухающую приземную моду (итерации формально
            // сходятся, но поле у земли помнит начальное значение). Это не
            // Дирихле: значение берётся из того же дискретного ГУ, что и в
            // sorStep, с локальными наклонами рельефа. При повторном заходе
            // после дробления шага поле уже продолжается с текущего x, и
            // перетирать его строку ГУ для x0 нельзя.
            if (x <= cfg.x0 + epsX) {
                sampleStepTerrain(cfg.x0);
                detail::applyGroundBoundary(cfg, k0, pml, eta, hx, hy, u);
            }

            while (x < cfg.xMax - epsX) {
                if (!waitWhilePaused(pause, cancel)) {
                    res.canceled = true;
                    res.error = "Расчёт отменён";
                    return false;
                }
                if (cancel && cancel->load()) {
                    res.canceled = true;
                    res.error = "Расчёт отменён";
                    return false;
                }

                const double xPrev = x;
                const double stepMax = std::min(dxStep, cfg.xMax - x);
                double step = std::min(stepHint, stepMax);
                double maxAbs = 0.0;
                bool converged = false;
                int iters = 0;
                int subdiv = 0;

                for (;;) {
                    sampleStepTerrain(x + 0.5 * step);
                    un = u;
                    maxAbs = 0.0;
                    iters = sorStep(cfg, k0, step, hx, hy, hyy, pml, eta, u, un, maxAbs, converged,
                                    prof, scratch, pause, cancel);
                    // Отмена могла прийти во время итераций: шаг не принят,
                    // и дробить его, чтобы потом всё равно остановиться,
                    // незачем.
                    if (cancel && cancel->load()) {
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
                            lastPeakDesc = describePeak(un, lastPeakInPml);
                            std::ostringstream os;
                            os << "Поле на " << (x + step)
                               << " м: |u| = " << (20.0 * std::log10(maxAbs)) << " дБ, "
                               << lastPeakDesc << "; счётный разгон, шаг не принят";
                            pwe::logging::warn(os.str());
                            return true;
                        }
                        if (maxAbs > kMaxFieldAbs && (x + step) - lastFieldWarnX >= 10.0) {
                            bool inPmlFlag = false;
                            std::ostringstream os;
                            os << "Поле на " << (x + step)
                               << " м: |u| = " << (20.0 * std::log10(maxAbs)) << " дБ, "
                               << describePeak(un, inPmlFlag)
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
                        return true;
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

                u.swap(un);
                if (cfg.spectralSlope) {
                    const auto tSlope = Clock::now();
                    applySlopeShear(u, step);
                    prof.slope += since(tSlope);
                }
                if (cfg.wideAngle) {
                    const auto tWide = Clock::now();
                    applyWideAngle(u, step);
                    prof.wide += since(tWide);
                }
                // Сеточная «шахматка» в верхнем PML. Сдвиг по наклону
                // рельефа на дробное число узлов даёт у кромок «звон», а в
                // слое моды периода 2–4 узла не поглощают: после пирамиды
                // поле в слое вырастало на десятки дБ выше входа, и
                // предохранителю приходилось его срезать. Слой — поглотитель,
                // поэтому лишнее затухание коротких мод на карту не влияет, а
                // пятиточечный фильтр u − g·Δ²u/16 почти не трогает волны
                // длиной в 10+ узлов (g·F ≤ 0.005 за шаг) и снимает до
                // половины «шахматки» за шаг. Вес g растёт от нуля на входе в
                // слой, поэтому резкой границы у фильтра нет.
                if (pmlW > 0 && nz > 8) {
                    const int first = std::max(1, pmlTopZ);
                    const int last = nz - 2;
                    const int base = std::max(0, first - 2);
                    const int count = nz - base;
                    const size_t need = static_cast<size_t>(ny) * static_cast<size_t>(count);
                    if (pmlFilterBuf.size() != need)
                        pmlFilterBuf.assign(need, Complex(0.0, 0.0));
                    for (int j = 0; j < ny; ++j) {
                        const size_t src = static_cast<size_t>(j) * nz;
                        const size_t dst = static_cast<size_t>(j) * count;
                        for (int m = base; m < nz; ++m)
                            pmlFilterBuf[dst + static_cast<size_t>(m - base)] =
                                u[src + static_cast<size_t>(m)];
                    }
                    auto at = [&](int j, int m) -> const Complex& {
                        return pmlFilterBuf[static_cast<size_t>(j) * count +
                                            static_cast<size_t>(m - base)];
                    };
                    const double rows = std::max(1, nz - first);
                    for (int m = first; m <= last; ++m) {
                        const double t = static_cast<double>(m - first + 1) / rows;
                        const double g = 0.5 * t * t;
                        const int m0 = std::max(base, m - 2);
                        const int m1 = std::max(base, m - 1);
                        const int m2 = std::min(nz - 1, m + 1);
                        const int m3 = std::min(nz - 1, m + 2);
                        for (int j = 1; j < ny - 1; ++j) {
                            const size_t idx = static_cast<size_t>(j) * nz + m;
                            const Complex v = u[idx];
                            const Complex f = (at(j, m0) - 4.0 * at(j, m1) + 6.0 * v -
                                               4.0 * at(j, m2) + at(j, m3)) /
                                              16.0;
                            u[idx] = v - g * f;
                        }
                    }
                }
                // Предохранитель пассивности PML: гасит разгон в слое, не
                // трогая рабочую область (см. detail::applyPmlGuard). Размеры
                // сетки он проверяет сам и молчит, если слоя нет.
                const detail::PmlGuardStats gs = detail::applyPmlGuard(u, ny, nz, pmlW, pmlTopZ);
                if (gs.columns > 0) {
                    ++res.pmlGuardEvents;
                    res.pmlGuardHits += gs.columns;
                }
                if (gs.columns > 0 && (x + step) - lastPmlGuardX >= 10.0) {
                    std::ostringstream os;
                    os << "PML на " << (x + step) << " м: ";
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

                x += step;
                ++steps;
                totalIterations += iters;
                if (subdiv > 0) {
                    res.refinedSteps += subdiv;
                    res.minDx = std::min(res.minDx, step);
                    if (x - lastSubdivLogX >= 10.0) {
                        std::ostringstream os;
                        os << "Дробление шага по X на " << xPrev << " м: " << subdiv
                           << " раз(а), шаг " << step << " м (номинал " << dxStep << " м)";
                        pwe::logging::warn(os.str());
                        lastSubdivLogX = x;
                    }
                }

                while (nextTarget < targets.size() && x >= targets[nextTarget] - epsX) {
                    // Вес текущего шага для среза: 1 — срез ровно на узле,
                    // 0 — срез ровно на предыдущем узле.
                    const double w = std::clamp(
                        (targets[nextTarget] - xPrev) / std::max(x - xPrev, 1.0e-12), 0.0, 1.0);
                    capture(targets[nextTarget], w);
                    ++nextTarget;
                }

                if (live && liveStep > 0.0) {
                    // Живая карта: отдаём срез на каждой метке, которую прошёл
                    // шаг. Поле интерполируется внутри шага, поэтому карта
                    // движется плавно, даже если dx крупнее метки.
                    // Опорное поле для кадра не нужно, если режим вывода его
                    // не использует (см. SolverConfig::skipLiveReference).
                    const bool liveReference =
                        !cfg.skipLiveReference ||
                        !cfg.skipLiveReference->load(std::memory_order_relaxed);
                    while (nextLive < cfg.xMax - epsX && nextLive <= x + epsX) {
                        const double w =
                            std::clamp((nextLive - xPrev) / std::max(x - xPrev, 1.0e-12), 0.0, 1.0);
                        const auto tLive = Clock::now();
                        live(std::make_shared<const FieldSlice>(
                            buildSlice(nextLive, w, false, liveReference)));
                        prof.live += since(tLive);
                        ++prof.liveFrames;
                        nextLive += liveStep;
                    }
                }

                if (progress) {
                    const double fraction = (x - cfg.x0) / (cfg.xMax - cfg.x0);
                    char note[192];
                    std::snprintf(note, sizeof(note), "Марш по X: %d м, поле %.1f дБ",
                                  static_cast<int>(std::lround(x)),
                                  20.0 * std::log10(std::max(maxAbs, 1.0e-30)));
                    progress(std::clamp(fraction, 0.0, 1.0), note);
                }
            }

            while (nextTarget < targets.size()) {
                capture(targets[nextTarget], 1.0);
                ++nextTarget;
            }
            return false;
        };

        // Если и восьмой доли шага не хватило, уменьшаем номинальный шаг
        // (до двух раз) и продолжаем с последнего удачного места: поле,
        // срезы и прогресс сохраняются — терять уже посчитанное незачем,
        // а уменьшать шаг по X с самого начала бессмысленно, если проблема
        // в одном участке трассы.
        bool diverged = false;
        res.effectiveDx = cfg.dx;
        res.minDx = cfg.dx;
        for (int attempt = 0;; ++attempt) {
            diverged = march(res.effectiveDx);
            if (!diverged || res.canceled)
                break;
            if (attempt >= kMaxRefinements)
                break;

            const double failedAt = lastFailureX;
            const double failedFraction =
                (cfg.xMax > cfg.x0) ? (failedAt - cfg.x0) / (cfg.xMax - cfg.x0) : 0.0;
            {
                std::ostringstream os;
                if (lastFailure == MarchFailure::Field) {
                    os << "Поле на " << failedAt
                       << " м: |u| = " << (20.0 * std::log10(std::max(maxFieldSeen, 1.0e-30)))
                       << " дБ превысило жёсткий предел " << (20.0 * std::log10(kRunawayFieldAbs))
                       << " дБ";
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

            if (progress) {
                char note[192];
                std::snprintf(note, sizeof(note), "Шаг по X уменьшен до %.3f м, продолжаю с %.1f м",
                              res.effectiveDx, failedAt);
                progress(std::clamp(failedFraction, 0.0, 1.0), note);
            }
        }

        res.steps = steps;
        res.avgSorIterations = (steps > 0) ? totalIterations / steps : 0.0;
        res.sorFailures = sorFailures;
        res.ok = !res.canceled;

        if (diverged) {
            res.ok = false;
            // Срезы до места отказа уже посчитаны и достоверны: отдаём их как
            // частичный результат, а не выбрасываем. Иначе после двух часов
            // счёта пользователь не видит вообще ничего.
            res.fieldExcessDb = -1.0e300;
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
                                  lastFailureX, seenDb);
                } else {
                    const double capDb = 20.0 * std::log10(kRunawayFieldAbs);
                    std::snprintf(msg, sizeof(msg),
                                  "Поле разошлось на дальности %.0f м: |u| достигло %.0f дБ "
                                  "(жёсткий предел %.0f дБ к пику источника). Трасса остановлена "
                                  "после попыток продолжить с меньшим шагом, срезы до этого места "
                                  "сохранены. Проверьте амплитуду и полуширину препятствия: для "
                                  "количественных оценок нужен |dh/dy| не больше 0.5.",
                                  lastFailureX, seenDb, capDb);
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
                              lastFailureX, failedStep * 1000.0, res.effectiveDx, maxSlopeX);
            } else {
                const double excessDb =
                    (maxFieldSeen > 0.0) ? 20.0 * std::log10(maxFieldSeen) : 0.0;
                std::snprintf(msg, sizeof(msg),
                              "Поле разошлось: |u| выросло до %.0f дБ на дальности %.0f м при "
                              "шаге по X = %.3f м (номинальный %.2f м). Наклон рельефа вдоль "
                              "трассы достигает %.2f. Уменьшите «Шаг по X» или увеличьте "
                              "полуширину препятствия.",
                              excessDb, lastFailureX, failedStep, res.effectiveDx, maxSlopeX);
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
