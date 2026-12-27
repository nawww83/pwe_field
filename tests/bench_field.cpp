// Измеритель времени расчёта.
//
// Запускает решатель на двух конфигурациях того же луча — «как по умолчанию»
// и «черновая авто-сетка» — и печатает время и разбивку по этапам (её выводит
// сам решатель при PWE_PROFILE=1, см. src/core/solver/solver.cpp).
//
//   pwe_bench            оба сценария
//   pwe_bench default    только сценарий по умолчанию
//   pwe_bench auto       только авто-сетка
//
// Число потоков можно задать вторым аргументом: pwe_bench default 1.

#include "solver/solver.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

// Текст пути для сообщений: u8string хранит UTF-8 и на Windows, и на POSIX,
// поэтому вывод не зависит от локали и кодировки учётной записи.
std::string pathText(const std::filesystem::path& path)
{
    const std::u8string text = path.u8string();
    return std::string(reinterpret_cast<const char*>(text.data()), text.size());
}

// Каталог для диагностических PGM: системный временный каталог плюс pwe_bench.
// Раньше путь был жёстко зашит под одну учётную запись Windows: на Linux и в
// чужом профиле срезы просто не писались.
std::filesystem::path pgmDir()
{
    std::error_code ec;
    const std::filesystem::path dir = std::filesystem::temp_directory_path(ec) / "pwe_bench";
    if (ec)
        return std::filesystem::path("pwe_bench");
    std::filesystem::create_directories(dir, ec);
    return ec ? std::filesystem::path("pwe_bench") : dir;
}

pwe::SolverConfig baseConfig()
{
    pwe::SolverConfig cfg;
    cfg.grid.ny = 256;
    cfg.grid.nz = 256;
    cfg.grid.dy = 0.1;
    cfg.grid.dz = 0.1;

    cfg.frequencyHz = 1.0e9;
    cfg.x0 = 0.0;
    cfg.xMax = 180.0;
    cfg.dx = 1.0;

    cfg.antenna.height = 10.0;
    cfg.antenna.elevationDeg = 0.0;
    cfg.antenna.azimuthDeg = 0.0;
    cfg.antenna.beamWidthYDeg = 6.0;
    cfg.antenna.beamWidthZDeg = 4.0;
    cfg.antenna.cosinePower = 2.0;
    cfg.antenna.pattern = pwe::AntennaPattern::Gaussian;

    // Гребень вдоль X сбоку от оси луча — сценарий по умолчанию.
    cfg.terrain.kind = pwe::TerrainKind::GaussianHill;
    cfg.terrain.amplitude = 5.0;
    cfg.terrain.hillCenterY = 6.0;
    cfg.terrain.hillCenterX = 0.0;
    cfg.terrain.hillWidth = 6.0;
    cfg.terrain.hillWidthX = 45.0;

    cfg.epsR = 15.0;
    cfg.sigma = 0.005;
    cfg.polarization = pwe::Polarization::Horizontal;

    cfg.pmlWidth = 16;
    cfg.pmlStrength = 8.0;
    cfg.sorOmega = 1.0;
    cfg.sorMaxIter = 80;
    cfg.sorTol = 1.0e-5;
    cfg.threads = 0;

    cfg.sliceRanges = {40.0, 90.0, 180.0};
    cfg.mode = pwe::DisplayMode::FieldDb;
    return cfg;
}

void runCase(const char* name, const pwe::SolverConfig& cfg)
{
    int frames = 0;
    const pwe::SolverResult res = pwe::PweSolver().run(
        cfg, nullptr, {}, [&frames](std::shared_ptr<const pwe::FieldSlice>) { ++frames; });

    std::printf("%-8s %s: шагов %d, SOR %.1f итер./шаг, кадров %d, время %.2f с\n", name,
                res.ok ? "готово" : "ОШИБКА", res.steps, res.avgSorIterations, frames,
                res.elapsedSec);
    if (!res.ok)
        std::printf("         %s\n", res.error.c_str());
    std::fflush(stdout);
}

// Угловой диапазон параксиальной модели: куда приходит узкий луч, наклонённый
// на заданный угол, и насколько его пик отличается от точного свободного поля.
// Опорное поле — точное (exactReference), иначе F был бы нулевым по
// определению и ошибка модели не была бы видна.
struct AngleResult {
    bool ok = false;
    double peakDb = 0.0;
    double peakF = 0.0;
    double z = 0.0;
    double sec = 0.0;
    double sor = 0.0;
    int steps = 0;
    std::string error;
};

AngleResult runAngle(double deg, double beamDeg, double xMax, int nz, double height, bool wide)
{
    pwe::SolverConfig cfg = baseConfig();
    cfg.grid.nz = nz;
    cfg.antenna.height = height;
    cfg.antenna.elevationDeg = deg;
    cfg.antenna.beamWidthYDeg = beamDeg;
    cfg.antenna.beamWidthZDeg = beamDeg;
    cfg.terrain.kind = pwe::TerrainKind::Flat;
    cfg.xMax = xMax;
    cfg.dx = 1.0;
    cfg.sliceRanges = {xMax};
    cfg.exactReference = true;
    cfg.wideAngle = wide;

    AngleResult out;
    const pwe::SolverResult r = pwe::PweSolver().run(cfg);
    out.ok = r.ok;
    out.error = r.error;
    out.sec = r.elapsedSec;
    out.sor = r.avgSorIterations;
    out.steps = r.steps;
    if (!r.ok || r.slices.empty())
        return out;

    const pwe::FieldSlice& s = r.slices.back();
    size_t best = 0;
    for (size_t i = 1; i < s.values.size(); ++i)
        if (s.values[i] > s.values[best])
            best = i;
    out.peakDb = s.values[best];
    out.peakF = (s.refDb[best] > -1.0e29) ? s.values[best] - s.refDb[best] : -1.0e30;
    out.z = s.zMin + static_cast<int>(best % static_cast<size_t>(s.nz)) * s.dz;
    return out;
}

void runAngleStudy()
{
    const double xMax = 30.0;
    // Антенна высоко над землёй, а поле высокое: наклонный луч не должен
    // задевать землю, иначе пик на срезе — это уже интерференция с отражением,
    // а не ошибка угла.
    const double height = 30.0;
    const int nz = 1024; // 102.4 м по высоте
    const double beam = 2.0;

    std::printf("%5s %9s %8s %8s %8s %8s\n", "угол", "z точн.", "z паракс.", "z Padé", "F паракс.",
                "F Padé");
    for (double deg : {0.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 45.0}) {
        const AngleResult par = runAngle(deg, beam, xMax, nz, height, false);
        const AngleResult wid = runAngle(deg, beam, xMax, nz, height, true);
        const double exactZ = height + xMax * std::tan(deg * pwe::kPi / 180.0);
        const double paraxialZ = height + xMax * std::sin(deg * pwe::kPi / 180.0);
        std::printf("%4.0f° %9.2f %8.2f %8.2f %8.2f %8.2f\n", deg, exactZ, par.ok ? par.z : -1.0,
                    wid.ok ? wid.z : -1.0, par.ok ? par.peakF : -999.0,
                    wid.ok ? wid.peakF : -999.0);
        if (!par.ok)
            std::printf("       параксиальная: %s\n", par.error.c_str());
        if (!wid.ok)
            std::printf("       Padé: %s\n", wid.error.c_str());
        std::printf("       ожидание параксиальной модели z = %.2f м; время %.1f / %.1f с\n",
                    paraxialZ, par.sec, wid.sec);
    }
    std::fflush(stdout);
}

// Диагностика артефактов широкоугольной коррекции: тот же срез, что виден в
// интерфейсе (x = 40 м, авто-сетка), с коррекцией и без. Пишем PGM, чтобы
// можно было посмотреть глазами.
void dumpSlicePgm(const pwe::FieldSlice& s, const std::filesystem::path& path)
{
    std::ofstream f(path, std::ios::binary);
    if (!f) {
        std::printf("  не удалось записать %s\n", pathText(path).c_str());
        return;
    }
    f << "P5\n" << s.nz << ' ' << s.ny << "\n255\n";
    const double lo = -120.0, hi = -10.0;
    for (int j = 0; j < s.ny; ++j) {
        for (int m = 0; m < s.nz; ++m) {
            const double v = s.values[static_cast<size_t>(j) * s.nz + m];
            const double t = std::clamp((v - lo) / (hi - lo), 0.0, 1.0);
            const unsigned char b = static_cast<unsigned char>(std::lround(t * 255.0));
            f.put(static_cast<char>(b));
        }
    }
    f.close();
    if (!f) {
        std::printf("  не удалось записать %s\n", pathText(path).c_str());
        return;
    }
    std::printf("  записан %s\n", pathText(path).c_str());
}

void runSpikeStudy()
{
    pwe::SolverConfig base = baseConfig();
    base.grid.ny = 512;
    base.grid.nz = 512;
    base.grid.dy = 0.095;
    base.grid.dz = 0.066;
    base.xMax = 40.0;
    base.dx = 0.15;
    base.sliceRanges = {40.0};
    const std::filesystem::path dir = pgmDir();

    for (int wide = 0; wide <= 1; ++wide) {
        pwe::SolverConfig cfg = base;
        cfg.wideAngle = (wide != 0);
        const pwe::SolverResult r = pwe::PweSolver().run(cfg);
        std::printf("%s: %s, шагов %d, SOR %.1f, %.1f с\n", wide ? "wide" : "paraxial",
                    r.ok ? "готово" : "ОШИБКА", r.steps, r.avgSorIterations, r.elapsedSec);
        if (!r.ok) {
            std::printf("  %s\n", r.error.c_str());
            continue;
        }
        dumpSlicePgm(r.slices.back(), dir / (wide ? "spike_wide.pgm" : "spike_par.pgm"));

        // Насколько сильны остатки выше луча и у верхней границы (там, где
        // артефакт был заметнее всего).
        const pwe::FieldSlice& s = r.slices.back();
        double topMax = -1.0e300, edgeMax = -1.0e300;
        int topY = 0, topZ = 0;
        for (int j = 0; j < s.ny; ++j) {
            for (int m = 0; m < s.nz; ++m) {
                const double v = s.values[static_cast<size_t>(j) * s.nz + m];
                const double z = s.zMin + m * s.dz;
                if (z > 26.0 && v > topMax) {
                    topMax = v;
                    topY = j;
                    topZ = m;
                }
                if (z > s.zMax - 3.0)
                    edgeMax = std::max(edgeMax, v);
            }
        }
        std::printf("  выше 26 м: макс %.1f дБ (y=%.1f, z=%.1f); у верхней границы %.1f дБ\n",
                    topMax, s.yMin + topY * s.dy, s.zMin + topZ * s.dz, edgeMax);
    }
    std::fflush(stdout);
}

// Насколько точно модель ведёт луч вдоль наклонной плоскости. Луч пускается
// параллельно склону на высоте 15 м: в выпрямленных координатах он должен
// идти на постоянном z' = 15 м и не касаться земли. Тогда ошибка видна
// напрямую — по уходу высоты, по ширине и по уровню, без отражения и без
// влияния широкоугольной коррекции (поперечный спектр луча в этой системе
// почти нулевой). Сравниваются обычная схема (upwind по члену hx·u_z) и
// спектральный сдвиг (spectralSlope).
struct SlopeResult {
    bool ok = false;
    double z = 0.0;
    double db = 0.0;
    double width = 0.0;
    double F = 0.0;
    double refZ = 0.0;
    double refDb = 0.0;
    double terrainH = 0.0;
    double sec = 0.0;
    int steps = 0;
    std::string error;
};

SlopeResult runParallelSlope(double betaDeg, bool spectral, bool wide = true)
{
    pwe::SolverConfig cfg = baseConfig();
    cfg.grid.ny = 128;
    cfg.grid.dy = 0.3;
    cfg.grid.nz = 512;
    cfg.grid.dz = 0.1;
    cfg.xMax = 45.0;
    cfg.dx = 0.5;
    cfg.antenna.height = 15.0;
    cfg.antenna.elevationDeg = betaDeg;
    cfg.antenna.beamWidthYDeg = 4.0;
    cfg.antenna.beamWidthZDeg = 2.0;
    cfg.terrain.kind = pwe::TerrainKind::Plane;
    cfg.terrain.amplitude = 0.0;
    cfg.terrain.slopeX = std::tan(betaDeg * pwe::kPi / 180.0);
    cfg.terrain.slopeY = 0.0;
    cfg.sliceRanges = {45.0};
    cfg.exactReference = true;
    // Без широкоугольной коррекции параксиальная модель сама по себе уводит
    // луч наклонной трассы вниз на O(β³) (при 30° это ~9 м на 120 м), и это
    // не имеет отношения к члену наклона. Поэтому сравниваем обе схемы с
    // включённой коррекцией — тогда остаётся только ошибка самого наклона.
    cfg.wideAngle = wide;
    cfg.spectralSlope = spectral;

    SlopeResult out;
    const pwe::SolverResult r = pwe::PweSolver().run(cfg);
    out.ok = r.ok;
    out.error = r.error;
    out.sec = r.elapsedSec;
    out.steps = r.steps;
    if (!r.ok || r.slices.empty())
        return out;

    const pwe::FieldSlice& s = r.slices.back();
    int pj = 0, pm = 0;
    double peak = -1.0e300;
    for (int j = 0; j < s.ny; ++j) {
        for (int m = 0; m < s.nz; ++m) {
            const double v = s.values[static_cast<size_t>(j) * s.nz + m];
            if (v > peak) {
                peak = v;
                pj = j;
                pm = m;
            }
        }
    }
    out.z = s.zMin + pm * s.dz;
    out.db = peak;
    const double ref = s.refDb[static_cast<size_t>(pj) * s.nz + pm];
    out.F = (ref > -1.0e29) ? peak - ref : -1.0e30;

    // Ширина по уровню −3 дБ вдоль Z в строке пика.
    int lo = pm, hi = pm;
    while (lo > 0 && s.values[static_cast<size_t>(pj) * s.nz + lo - 1] > peak - 3.0)
        --lo;
    while (hi + 1 < s.nz && s.values[static_cast<size_t>(pj) * s.nz + hi + 1] > peak - 3.0)
        ++hi;
    out.width = (hi - lo + 1) * s.dz;

    // Где максимум опорного поля в той же строке — для диагностики F.
    int rm = 0;
    double rbest = -1.0e300;
    for (int m = 0; m < s.nz; ++m) {
        const double v = s.refDb[static_cast<size_t>(pj) * s.nz + m];
        if (v > rbest) {
            rbest = v;
            rm = m;
        }
    }
    out.refZ = s.zMin + rm * s.dz;
    out.refDb = rbest;
    out.terrainH = s.terrain[static_cast<size_t>(pj)];
    return out;
}

void runSlopeStudy()
{
    std::printf("%5s | %8s %8s %8s %9s %8s\n", "угол", "z', м", "ширина", "уровень", "F, дБ",
                "время");
    for (double beta : {0.0, 10.0, 20.0, 30.0}) {
        const SlopeResult up = runParallelSlope(beta, false);
        const SlopeResult sp = runParallelSlope(beta, true);
        const SlopeResult px = runParallelSlope(beta, true, false);
        std::printf("%4.0f° | %8.2f %8.2f %8.1f %9.2f %6.1f с  (upwind)\n", beta, up.z, up.width,
                    up.db, up.F, up.sec);
        std::printf("      | %8.2f %8.2f %8.1f %9.2f %6.1f с  (спектр; h=%.1f, опорн. пик z=%.1f → "
                    "z абс. %.1f)\n",
                    sp.z, sp.width, sp.db, sp.F, sp.sec, sp.terrainH, sp.refZ,
                    sp.terrainH + sp.refZ);
        std::printf("      | %8.2f %8.2f %8.1f %9.2f %6.1f с  (спектр без широкоуг.)\n", px.z,
                    px.width, px.db, px.F, px.sec);
        if (!up.ok)
            std::printf("      upwind: %s\n", up.error.c_str());
        if (!sp.ok)
            std::printf("      спектр: %s\n", sp.error.c_str());
    }
    std::fflush(stdout);
}

// Отражение от наклонной плоскости: горизонтальный луч падает на склон под
// углом β и должен уйти под углом 2β к горизонту. В выпрямленных координатах
// это z' = h_a + (x − x_пад)(tan 2β − tan β). Проверяем положение и уровень
// отражённого лепестка при обычной схеме и при спектральном наклоне.
struct ReflectResult {
    bool ok = false;
    double z = 0.0;
    double db = 0.0;
    double width = 0.0;
    double sec = 0.0;
    std::string error;
};

ReflectResult runReflect(double betaDeg, bool spectral, double xMax, bool wide = true)
{
    pwe::SolverConfig cfg = baseConfig();
    cfg.grid.ny = 64;
    cfg.grid.dy = 0.3;
    cfg.grid.nz = 512;
    cfg.grid.dz = 0.1;
    cfg.xMax = xMax;
    cfg.dx = 0.5;
    cfg.antenna.height = 15.0;
    cfg.antenna.elevationDeg = 0.0;
    cfg.antenna.beamWidthYDeg = 4.0;
    cfg.antenna.beamWidthZDeg = 2.0;
    cfg.terrain.kind = pwe::TerrainKind::Plane;
    cfg.terrain.amplitude = 0.0;
    cfg.terrain.slopeX = std::tan(betaDeg * pwe::kPi / 180.0);
    cfg.terrain.slopeY = 0.0;
    cfg.sliceRanges = {xMax};
    cfg.wideAngle = wide;
    cfg.spectralSlope = spectral;

    ReflectResult out;
    const pwe::SolverResult r = pwe::PweSolver().run(cfg);
    out.ok = r.ok;
    out.error = r.error;
    out.sec = r.elapsedSec;
    if (!r.ok || r.slices.empty())
        return out;

    const pwe::FieldSlice& s = r.slices.back();
    int pj = 0, pm = 0;
    double peak = -1.0e300;
    for (int j = 0; j < s.ny; ++j) {
        for (int m = 0; m < s.nz; ++m) {
            const double v = s.values[static_cast<size_t>(j) * s.nz + m];
            if (v > peak) {
                peak = v;
                pj = j;
                pm = m;
            }
        }
    }
    out.z = s.zMin + pm * s.dz;
    out.db = peak;
    int lo = pm, hi = pm;
    while (lo > 0 && s.values[static_cast<size_t>(pj) * s.nz + lo - 1] > peak - 3.0)
        --lo;
    while (hi + 1 < s.nz && s.values[static_cast<size_t>(pj) * s.nz + hi + 1] > peak - 3.0)
        ++hi;
    out.width = (hi - lo + 1) * s.dz;
    return out;
}

void runReflectStudy()
{
    const double xMax = 100.0;
    for (double beta : {15.0, 20.0}) {
        const double h = std::tan(beta * pwe::kPi / 180.0);
        const double h2 = std::tan(2.0 * beta * pwe::kPi / 180.0);
        const double xHit = 15.0 / h;
        // Точка отражения лежит на поверхности (z' = 0), поэтому подъём
        // считается от неё, а не от высоты антенны.
        const double expected = (xMax - xHit) * (h2 - h);
        const ReflectResult up = runReflect(beta, false, xMax);
        const ReflectResult sp = runReflect(beta, true, xMax);
        const ReflectResult px = runReflect(beta, true, xMax, false);
        std::printf("%4.0f°: ожидается z' = %5.1f м (отражение %4.0f°)\n", beta, expected,
                    2.0 * beta);
        std::printf("      upwind: z' = %5.1f, %6.1f дБ, ширина %4.1f, %5.1f с\n", up.z, up.db,
                    up.width, up.sec);
        std::printf("      спектр: z' = %5.1f, %6.1f дБ, ширина %4.1f, %5.1f с\n", sp.z, sp.db,
                    sp.width, sp.sec);
        std::printf("      спектр без широкоуг.: z' = %5.1f, %6.1f дБ\n", px.z, px.db);
        if (!up.ok)
            std::printf("      upwind: %s\n", up.error.c_str());
        if (!sp.ok)
            std::printf("      спектр: %s\n", sp.error.c_str());
    }
    std::fflush(stdout);
}

// Диагностика сценария с повёрнутым клином (example_1.pwe.json): что даёт
// верхняя часть карты при разных учетаx наклона и широкоугольной коррекции.
// Срезы пишутся в PGM, чтобы на них можно было посмотреть глазами, и
// печатается максимум выше 20 м — там видны паразитные отражения.
void runWedgeStudy(const std::string& only = std::string(), double xMax = 120.0)
{
    pwe::SolverConfig base = baseConfig();
    base.grid.ny = 512;
    base.grid.nz = 512;
    base.grid.dy = 0.0945;
    base.grid.dz = 0.0691;
    base.xMax = xMax;
    base.dx = 0.15;
    base.earthRadiusFactor = 4.0 / 3.0;
    base.refractivityM0 = 315.0;
    base.terrain.kind = pwe::TerrainKind::Wedge;
    base.terrain.amplitude = 7.5;
    base.terrain.hillCenterX = 90.0;
    base.terrain.hillCenterY = 6.0;
    base.terrain.wedgeBaseHalf = 20.0;
    base.terrain.wedgeTopHalf = 0.0;
    base.terrain.wedgeAngleDeg = 45.0;
    base.sliceRanges = {xMax};
    const std::filesystem::path dir = pgmDir();

    struct Variant {
        const char* name;
        bool wide;
        bool slope;
        bool flat;
        int pml;
        double strength;
        std::filesystem::path file;
    };
    const Variant variants[] = {
        {"paraxial", false, false, false, 16, 8.0, dir / "wedge_par.pgm"},
        {"wide", true, false, false, 16, 8.0, dir / "wedge_wide.pgm"},
        {"wide+slope", true, true, false, 16, 8.0, dir / "wedge_wide_slope.pgm"},
        {"slope-only", false, true, false, 16, 8.0, dir / "wedge_slope.pgm"},
        {"flat+wide", true, false, true, 16, 8.0, dir / "wedge_flat_wide.pgm"},
        {"wide pml32", true, false, false, 32, 8.0, dir / "wedge_wide_pml32.pgm"},
        {"wide str16", true, false, false, 16, 16.0, dir / "wedge_wide_str16.pgm"},
    };

    for (const Variant& v : variants) {
        if (!only.empty() && only != v.name)
            continue;
        pwe::SolverConfig cfg = base;
        cfg.wideAngle = v.wide;
        cfg.spectralSlope = v.slope;
        cfg.pmlWidth = v.pml;
        cfg.pmlStrength = v.strength;
        if (v.flat) {
            cfg.terrain.kind = pwe::TerrainKind::Flat;
            cfg.terrain.amplitude = 0.0;
            cfg.terrain.slopeX = 0.0;
            cfg.terrain.slopeY = 0.0;
        }
        cfg.exactReference = v.wide;

        const pwe::SolverResult r = pwe::PweSolver().run(cfg);
        if (!r.ok || r.slices.empty()) {
            std::printf("%-12s ОШИБКА: %s\n", v.name, r.error.c_str());
            continue;
        }
        const pwe::FieldSlice& s = r.slices.back();
        double top20 = -1.0e300, top25 = -1.0e300, maxAll = -1.0e300;
        int top20z = 0, top25z = 0, maxZ = 0, maxY = 0;
        for (int j = 0; j < s.ny; ++j) {
            for (int m = 0; m < s.nz; ++m) {
                const double val = s.values[static_cast<size_t>(j) * s.nz + m];
                const double z = s.zMin + m * s.dz;
                if (val > maxAll) {
                    maxAll = val;
                    maxZ = m;
                    maxY = j;
                }
                if (z > 20.0 && val > top20) {
                    top20 = val;
                    top20z = m;
                }
                if (z > 25.0 && val > top25) {
                    top25 = val;
                    top25z = m;
                }
            }
        }
        std::printf("%-12s max %.1f дБ (y=%.1f, z=%.1f); выше 20 м: %.1f (z=%.1f); "
                    "выше 25 м: %.1f (z=%.1f); %.1f с\n",
                    v.name, maxAll, s.yMin + maxY * s.dy, s.zMin + maxZ * s.dz, top20,
                    s.zMin + top20z * s.dz, top25, s.zMin + top25z * s.dz, r.elapsedSec);
        dumpSlicePgm(s, v.file);
        std::fflush(stdout);
    }
}
// Влияние приземлённого затухания в боковых полосах PML на сценарии с
// клином: тот же расчёт с выключенным и включённым флагом cornerPml.
void runCornerStudy(double xMax = 90.0)
{
    pwe::SolverConfig base = baseConfig();
    base.grid.ny = 512;
    base.grid.nz = 512;
    base.grid.dy = 0.0945;
    base.grid.dz = 0.0691;
    base.xMax = xMax;
    base.dx = 0.15;
    base.earthRadiusFactor = 4.0 / 3.0;
    base.refractivityM0 = 315.0;
    base.terrain.kind = pwe::TerrainKind::Wedge;
    base.terrain.amplitude = 7.5;
    base.terrain.hillCenterX = 90.0;
    base.terrain.hillCenterY = 6.0;
    base.terrain.wedgeBaseHalf = 20.0;
    base.terrain.wedgeTopHalf = 0.0;
    base.terrain.wedgeAngleDeg = 45.0;
    base.sliceRanges = {xMax};
    const std::filesystem::path dir = pgmDir();

    for (int pass = 0; pass < 2; ++pass) {
        pwe::SolverConfig cfg = base;
        cfg.wideAngle = true;
        cfg.exactReference = true;
        cfg.cornerPml = (pass == 1);
        cfg.cropMargin = 0; // срез вместе с полосами PML

        const pwe::SolverResult r = pwe::PweSolver().run(cfg);
        const char* name = (pass == 0) ? "без corner" : "corner";
        if (!r.ok || r.slices.empty()) {
            std::printf("%-12s ОШИБКА: %s\n", name, r.error.c_str());
            continue;
        }
        const pwe::FieldSlice& s = r.slices.back();
        double top20 = -1.0e300, top25 = -1.0e300, maxAll = -1.0e300;
        double band[3] = {0.0, 0.0, 0.0};
        int bandN[3] = {0, 0, 0};
        double work = 0.0;
        int workN = 0;
        for (int j = 0; j < s.ny; ++j) {
            int b = -1;
            if (j < 16)
                b = (j < 5) ? 0 : (j < 11 ? 1 : 2);
            else if (j >= s.ny - 16)
                b = (j >= s.ny - 5) ? 0 : (j >= s.ny - 11 ? 1 : 2);
            for (int m = 0; m < s.nz; ++m) {
                const double val = s.values[static_cast<size_t>(j) * s.nz + m];
                const double lin = std::pow(10.0, val / 10.0);
                if (b >= 0) {
                    band[b] += lin;
                    ++bandN[b];
                    continue;
                }
                work += lin;
                ++workN;
                const double z = s.zMin + m * s.dz;
                if (val > maxAll)
                    maxAll = val;
                if (z > 20.0 && val > top20)
                    top20 = val;
                if (z > 25.0 && val > top25)
                    top25 = val;
            }
        }
        const auto powerDb = [](double sum, int n) {
            return 10.0 * std::log10(sum / std::max(1, n));
        };
        std::printf("%-12s max %.1f; выше 20 м: %.1f; выше 25 м: %.1f; "
                    "рабочая %.2f; полосы 0..5 %.1f, 5..11 %.1f, 11..16 %.1f; "
                    "SOR %.1f; %.1f с\n",
                    name, maxAll, top20, top25, powerDb(work, workN), powerDb(band[0], bandN[0]),
                    powerDb(band[1], bandN[1]), powerDb(band[2], bandN[2]), r.avgSorIterations,
                    r.elapsedSec);
        dumpSlicePgm(s, pass == 0 ? dir / "wedge_nocorner.pgm" : dir / "wedge_corner.pgm");
        std::fflush(stdout);
    }
}
// Верификация расчёта с объектом «Шар»: дифракция непрозрачного шара
// (формула Бабине/Френеля для круглого диска при плоской волне) и отражение
// от шара (геометрическая оптика: выпуклое зеркало радиуса a). Широкоугольная
// коррекция и два прохода (прямой и обратный) включены. Падающая волна —
// практически плоская: угловая ширина ДН меньше шага по поперечной
// пространственной частоте, поэтому в спектре остаётся только центральная
// гармоника ky = kz = 0.
struct SphereSample {
    double y = 0.0;
    double z = 0.0;
    double fieldDb = -1.0e300;
    double refDb = -1.0e300;
    double fDb = -1.0e300;
};

SphereSample sampleSlice(const pwe::FieldSlice& s, double y, double z)
{
    SphereSample out;
    const int j = static_cast<int>(std::lround((y - s.yMin) / s.dy));
    const int m = static_cast<int>(std::lround((z - s.zMin) / s.dz));
    if (j < 0 || j >= s.ny || m < 0 || m >= s.nz)
        return out;
    out.y = s.yMin + j * s.dy;
    out.z = s.zMin + m * s.dz;
    const size_t idx = static_cast<size_t>(j) * s.nz + static_cast<size_t>(m);
    out.fieldDb = s.values[idx];
    out.refDb = s.refDb.empty() ? -1.0e300 : s.refDb[idx];
    out.fDb = out.fieldDb - out.refDb;
    return out;
}

// Функции Бесселя для верификации шара. Стандартные C++17-функции
// std::cyl_bessel_j/std::sph_bessel/std::sph_neumann есть не во всех
// стандартных библиотеках (в частности, их нет в libc++ из llvm-mingw),
// поэтому считаем их локально, чтобы pwe_bench собирался тем же тулчейном.

double besselJ0(double x)
{
    x = std::abs(x);
    if (x < 12.0) {
        const double y = 0.25 * x * x;
        double term = 1.0;
        double sum = 1.0;
        for (int k = 1; k < 200; ++k) {
            term *= -y / (static_cast<double>(k) * static_cast<double>(k));
            sum += term;
            if (std::abs(term) < 1.0e-16 * std::abs(sum))
                break;
        }
        return sum;
    }
    // Асимптотическое разложение (Numerical Recipes) для больших x.
    const double z = 8.0 / x;
    const double y = z * z;
    const double xx = x - 0.785398164;
    const double p1 = 1.0 + y * (-0.1098628627e-2 +
                                 y * (0.2734510407e-4 +
                                      y * (-0.2073370639e-5 + y * 0.2093887211e-6)));
    const double p2 = -0.1562499995e-1 +
                      y * (0.1430488765e-3 +
                           y * (-0.6911147651e-5 +
                                y * (0.7621095161e-6 - y * 0.934945152e-7)));
    return std::sqrt(0.636619772 / x) * (std::cos(xx) * p1 - z * std::sin(xx) * p2);
}

void sphericalBesselFunctions(unsigned lmax, double x,
                              std::vector<double>& j, std::vector<double>& y)
{
    j.assign(lmax + 1, 0.0);
    y.assign(lmax + 1, 0.0);
    if (x <= 0.0) {
        j[0] = 1.0;
        return;
    }

    // j_l: обратная рекурсия (алгоритм Миллера) устойчива в отличие от
    // прямой, которая при l > x накапливает доминирующее решение y_l.
    const int L = static_cast<int>(lmax) + 60;
    std::vector<double> tmp(static_cast<size_t>(L) + 2, 0.0);
    tmp[static_cast<size_t>(L)] = 1.0;
    for (int l = L; l >= 1; --l) {
        tmp[static_cast<size_t>(l - 1)] =
            (2.0 * l + 1.0) / x * tmp[static_cast<size_t>(l)] -
            tmp[static_cast<size_t>(l + 1)];
        if (std::abs(tmp[static_cast<size_t>(l - 1)]) > 1.0e250) {
            for (int k = l - 1; k <= L; ++k)
                tmp[static_cast<size_t>(k)] *= 1.0e-250;
        }
    }
    const double j0Exact =
        x < 1.0e-4 ? 1.0 - x * x / 6.0 : std::sin(x) / x;
    const double scale = j0Exact / tmp[0];
    for (unsigned l = 0; l <= lmax; ++l)
        j[l] = tmp[l] * scale;

    // y_l: прямая рекурсия устойчива, так как y_l — доминирующее решение.
    y[0] = -std::cos(x) / x;
    if (lmax >= 1)
        y[1] = -std::cos(x) / (x * x) - std::sin(x) / x;
    for (unsigned l = 1; l < lmax; ++l) {
        y[l + 1] = (2.0 * l + 1.0) / x * y[l] - y[l - 1];
    }
}

// Поле за непрозрачным круглым диском радиуса a при плоской волне вдоль X
// в приближении Френеля (Бабине: U_диск = U_своб − U_отверстие).
// Возвращает 20·log10|U_диск/U_своб| в точке на расстоянии zObs за диском
// на поперечном расстоянии rho от оси.
double opaqueDiskFresnelDb(double a, double zObs, double rho, double k0, double lambda)
{
    const int n = 4000;
    const double dr = a / n;
    std::complex<double> integral(0.0, 0.0);
    for (int i = 0; i < n; ++i) {
        const double r = (i + 0.5) * dr;
        const double phase = k0 * r * r / (2.0 * zObs);
        const double j0 = besselJ0(k0 * r * rho / zObs);
        const double w = r * dr * j0;
        integral += w * std::complex<double>(std::cos(phase), std::sin(phase));
    }
    const std::complex<double> prefactor =
        std::exp(std::complex<double>(0.0, k0 * rho * rho / (2.0 * zObs))) *
        (2.0 * pwe::kPi / std::complex<double>(0.0, lambda * zObs));
    const std::complex<double> uAperture = prefactor * integral;
    const std::complex<double> disk = std::complex<double>(1.0, 0.0) - uAperture;
    return 20.0 * std::log10(std::max(std::abs(disk), 1.0e-30));
}

// Точное скалярное поле за непрозрачным («мягким», граничное условие Дирихле)
// шаром радиуса a при плоской волне вдоль X — ряд Ми по сферическим
// гармоникам. Возвращает 20·log10|ψ_total| на расстоянии zObs за центром шара
// на поперечном расстоянии rho от оси (|ψ_inc| = 1).
double sphereSoftMieDb(double a, double zObs, double rho, double k0)
{
    const double r = std::hypot(zObs, rho);
    const double cosTheta = zObs / r;
    const double ka = k0 * a;
    const double kr = k0 * r;
    const unsigned lmax = static_cast<unsigned>(std::ceil(kr)) + 80;
    const unsigned lmaxSphere =
        std::min(lmax, static_cast<unsigned>(std::ceil(ka + 4.0 * std::cbrt(ka) + 10.0)));

    std::vector<double> jSphere, ySphere;
    sphericalBesselFunctions(lmaxSphere, ka, jSphere, ySphere);
    std::vector<std::complex<double>> ratio(lmaxSphere + 1);
    for (unsigned l = 0; l <= lmaxSphere; ++l) {
        const std::complex<double> h(jSphere[l], ySphere[l]);
        ratio[l] =
            h == std::complex<double>(0.0, 0.0) ? std::complex<double>(0.0, 0.0) : jSphere[l] / h;
    }

    std::vector<double> jR, yR;
    sphericalBesselFunctions(lmax, kr, jR, yR);

    // P_l(cosθ) по рекуррентной формуле Лежандра.
    std::vector<double> legendre(lmax + 1);
    legendre[0] = 1.0;
    if (lmax >= 1)
        legendre[1] = cosTheta;
    for (unsigned l = 2; l <= lmax; ++l) {
        legendre[l] = ((2.0 * l - 1.0) * cosTheta * legendre[l - 1] -
                       static_cast<double>(l - 1) * legendre[l - 2]) /
                      static_cast<double>(l);
    }

    std::complex<double> total(0.0, 0.0);
    std::complex<double> il(1.0, 0.0);
    for (unsigned l = 0; l <= lmax; ++l) {
        const double jr = jR[l];
        const double yr = yR[l];
        const std::complex<double> hr(jr, yr);
        const std::complex<double> hPart =
            l <= lmaxSphere ? ratio[l] * hr : std::complex<double>(0.0, 0.0);
        total += static_cast<double>(2 * l + 1) * il * legendre[l] *
                 (std::complex<double>(jr, 0.0) - hPart);
        il *= std::complex<double>(0.0, 1.0);
    }
    return 20.0 * std::log10(std::max(std::abs(total), 1.0e-30));
}

void runSphereStudy()
{
    pwe::SolverConfig base = baseConfig();
    // λ ≈ 0.6 м, сетка 512×512 с шагом λ/10: шар R = 1 м занимает ~17 ячеек
    // по радиусу, рабочая область 30.72×30.72 м; PML 48 узлов (2.88 м).
    base.frequencyHz = 5.0e8;
    base.grid.ny = 512;
    base.grid.nz = 512;
    base.grid.dy = 0.06;
    base.grid.dz = 0.06;
    base.xMax = 37.0;
    base.dx = 0.5;
    base.autoPml = false;
    base.pmlWidth = 48;
    base.pmlStrength = 8.0;

    const double lambda = 299792458.0 / base.frequencyHz;
    const double k0 = 2.0 * pwe::kPi / lambda;
    const double radius = 1.0;
    const double xCenter = 10.0;
    const double zCenter = 0.5 * base.grid.nz * base.grid.dz;
    // Угловая ширина ДН много меньше шага dky/k0 ≈ 1.68°: в спектре только ky=kz=0.
    const double beamDeg = 0.05;
    const std::vector<double> diffractionX = {25.0, 30.0, 35.0};
    const std::vector<double> reflectionL = {2.0, 4.0, 5.0, 6.0, 8.0};

    base.antenna.height = zCenter;
    base.antenna.elevationDeg = 0.0;
    base.antenna.azimuthDeg = 0.0;
    base.antenna.beamWidthYDeg = beamDeg;
    base.antenna.beamWidthZDeg = beamDeg;
    base.terrain.kind = pwe::TerrainKind::Flat;
    base.terrain.amplitude = 0.0;
    base.wideAngle = true;
    base.exactReference = true;
    base.sorMaxIter = 80;
    base.sorTol = 1.0e-5;
    base.threads = 0;

    base.sliceRanges = diffractionX;
    for (double L : reflectionL) {
        const double x0 = xCenter - radius - L;
        for (int i = 0; i <= 8; ++i)
            base.sliceRanges.push_back(x0 + i * lambda / 16.0);
    }
    std::sort(base.sliceRanges.begin(), base.sliceRanges.end());
    base.sliceRanges.erase(std::unique(base.sliceRanges.begin(), base.sliceRanges.end()),
                           base.sliceRanges.end());

    const pwe::SolverResult freeRes = pwe::PweSolver().run(base);
    if (!freeRes.ok) {
        std::printf("Шар: свободный расчёт не удался: %s\n", freeRes.error.c_str());
        return;
    }

    auto findSlice = [](const pwe::SolverResult& r, double x) -> const pwe::FieldSlice* {
        for (const pwe::FieldSlice& s : r.slices)
            if (std::abs(s.x - x) < 1.0e-6)
                return &s;
        return nullptr;
    };

    // Свободное поле против точного опорного: F должно быть около нуля.
    for (double xObs : diffractionX) {
        const pwe::FieldSlice* s = findSlice(freeRes, xObs);
        if (!s)
            continue;
        std::printf("  свободный F x=%.0f:", xObs);
        for (double y : {0.0, 1.0, 2.0, 3.0, 4.0, 5.0})
            std::printf(" %.2f", sampleSlice(*s, y, zCenter).fDb);
        std::printf("\n");
    }

    pwe::SolverConfig cfg = base;
    cfg.object.enabled = true;
    cfg.object.shape = pwe::ObjectShape::Sphere;
    cfg.object.centerX = xCenter;
    cfg.object.centerY = 0.0;
    cfg.object.baseZ = zCenter - radius;
    cfg.object.radius = radius;
    cfg.object.opaque = true;
    cfg.object.reflectionPasses = 2;
    const pwe::SolverResult res = pwe::PweSolver().run(cfg);
    std::printf("\n=== Шар непрозрачный, R=%.1f м, x=%.1f м, λ=%.2f м, "
                "широкоугольная + 2 прохода: %s ===\n",
                radius, xCenter, lambda, res.ok ? "готово" : "ОШИБКА");
    if (!res.ok) {
        std::printf("  %s\n", res.error.c_str());
        return;
    }
    std::printf("  время %.1f с, SOR %.1f, шагов %d, уточнение ×%d\n", res.elapsedSec,
                res.avgSorIterations, res.steps, res.objectRefineFactor);

    // Дифракция за шаром: профиль вдоль Y на высоте центра.
    for (double xObs : diffractionX) {
        const pwe::FieldSlice* s = findSlice(res, xObs);
        if (!s)
            continue;
        const double zObs = xObs - xCenter;
        const pwe::FieldSlice* sf = findSlice(freeRes, xObs);
        std::printf("  дифракция x=%.0f (z=%.0f м):\n", xObs, zObs);
        std::printf("    %6s %10s %10s %10s %10s %10s %10s\n", "y,м", "F числ.,дБ", "F своб.,дБ",
                    "F Ми,дБ", "разн.Ми", "F Френель", "разн.Фр.");
        for (double y : {0.0, 1.0, 2.0, 3.0, 4.0, 5.0}) {
            const SphereSample smp = sampleSlice(*s, y, zCenter);
            const double freeF = sf ? sampleSlice(*sf, y, zCenter).fDb : 0.0;
            const double numCorr = smp.fDb - freeF;
            const double rho = std::hypot(smp.y, smp.z - zCenter);
            const double mie = sphereSoftMieDb(radius, zObs, rho, k0);
            const double fresnel = opaqueDiskFresnelDb(radius, zObs, y, k0, lambda);
            std::printf("    %6.1f %10.2f %10.2f %10.2f %10.2f %10.2f %10.2f\n", y, smp.fDb, freeF,
                        mie, numCorr - mie, fresnel, numCorr - fresnel);
        }
    }

    // Отражение перед шаром: на оси ищем амплитуду и фазу отражённой волны
    // по интерференции с прямым полем на срезе.
    // u_отр/u_своб = C·e^{−2ikx}, где для плоской волны и выпуклого зеркала
    // |C| = |R|·a/(2L+a) и arg C = arg(R) + 2k·x_front.
    auto reportReflection = [&](const pwe::SolverResult& r, const std::complex<double>& refl,
                                const char* label) {
        const double xFront = xCenter - radius;
        double expectedPhase = std::arg(refl) + 2.0 * k0 * xFront;
        while (expectedPhase > pwe::kPi)
            expectedPhase -= 2.0 * pwe::kPi;
        while (expectedPhase < -pwe::kPi)
            expectedPhase += 2.0 * pwe::kPi;
        std::printf("  отражение %s (R = %.3f + %.3fi, |R| = %.3f):\n", label, refl.real(),
                    refl.imag(), std::abs(refl));
        std::printf("    %6s %10s %10s %10s %10s\n", "L,м", "|ρ| числ.", "|ρ| ГО", "фаза числ.",
                    "фаза ГО");
        for (double L : reflectionL) {
            const double x0 = xFront - L;
            // r² = |u_total|²/|u_free|² = 1 + |C|² + 2 Re(C e^{−2ikx}).
            // Берём 9 отсчётов на период λ/2 и подгоняем синусоиду МНК.
            double sum1 = 0.0, sumC = 0.0, sumS = 0.0;
            double sumCC = 0.0, sumSS = 0.0, sumCS = 0.0;
            double sumY = 0.0, sumYC = 0.0, sumYS = 0.0;
            int n = 0;
            for (int i = 0; i <= 8; ++i) {
                const double x = x0 + i * lambda / 16.0;
                const pwe::FieldSlice* sl = findSlice(r, x);
                const pwe::FieldSlice* sf = findSlice(freeRes, x);
                if (!sl || !sf)
                    continue;
                const SphereSample a = sampleSlice(*sl, 0.0, zCenter);
                const SphereSample b = sampleSlice(*sf, 0.0, zCenter);
                const double ratio = std::pow(10.0, (a.fieldDb - b.fieldDb) / 20.0);
                const double yv = ratio * ratio;
                const double ph = -2.0 * k0 * x;
                const double c = std::cos(ph);
                const double sn = std::sin(ph);
                sum1 += 1.0;
                sumC += c;
                sumS += sn;
                sumCC += c * c;
                sumSS += sn * sn;
                sumCS += c * sn;
                sumY += yv;
                sumYC += yv * c;
                sumYS += yv * sn;
                ++n;
            }
            if (n < 5)
                continue;
            // Решаем нормальные уравнения для y = a0 + aC cos + aS sin.
            const double m[3][3] = {{sum1, sumC, sumS}, {sumC, sumCC, sumCS}, {sumS, sumCS, sumSS}};
            const double rhs[3] = {sumY, sumYC, sumYS};
            auto det3 = [](const double a[3][3]) {
                return a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) -
                       a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
                       a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
            };
            const double d = det3(m);
            double sol[3] = {0.0, 0.0, 0.0};
            if (std::abs(d) > 1.0e-15) {
                for (int col = 0; col < 3; ++col) {
                    double mm[3][3];
                    for (int rr = 0; rr < 3; ++rr)
                        for (int c = 0; c < 3; ++c)
                            mm[rr][c] = (c == col) ? rhs[rr] : m[rr][c];
                    sol[col] = det3(mm) / d;
                }
            }
            const double amp = 0.5 * std::hypot(sol[1], sol[2]);
            const double phase = std::atan2(-sol[2], sol[1]);
            const double expAmp = std::abs(refl) * radius / (2.0 * L + radius);
            double phaseWrapped = phase;
            while (phaseWrapped - expectedPhase > pwe::kPi)
                phaseWrapped -= 2.0 * pwe::kPi;
            while (phaseWrapped - expectedPhase < -pwe::kPi)
                phaseWrapped += 2.0 * pwe::kPi;
            std::printf("    %6.1f %10.4f %10.4f %10.3f %10.3f\n", L, amp, expAmp, phaseWrapped,
                        expectedPhase);
        }
    };
    reportReflection(res, std::complex<double>(-1.0, 0.0), "непрозрачный");

    if (std::getenv("PWE_SPHERE_DIELECTRIC")) {
        pwe::SolverConfig die = cfg;
        die.object.opaque = false;
        die.object.epsR = 4.0;
        die.object.sigma = 0.0;
        const pwe::SolverResult dieRes = pwe::PweSolver().run(die);
        std::printf("\n=== Шар диэлектрический (εr=4), R=%.1f м, x=%.1f м, λ=%.2f м, "
                    "широкоугольная + 2 прохода: %s ===\n",
                    radius, xCenter, lambda, dieRes.ok ? "готово" : "ОШИБКА");
        if (!dieRes.ok) {
            std::printf("  %s\n", dieRes.error.c_str());
            return;
        }
        std::printf("  время %.1f с, SOR %.1f, шагов %d, уточнение ×%d\n", dieRes.elapsedSec,
                    dieRes.avgSorIterations, dieRes.steps, dieRes.objectRefineFactor);
        const double n = 2.0;
        reportReflection(dieRes, std::complex<double>((1.0 - n) / (1.0 + n), 0.0), "диэлектрик");
    }
    std::fflush(stdout);
}

// Насколько широкоугольная коррекция меняет результат на обычном сценарии:
// поле (values) и множитель F, при одинаковом (точном) опорном поле.
void runWideCompare(const pwe::SolverConfig& base)
{
    pwe::SolverConfig par = base;
    par.exactReference = true;
    par.wideAngle = false;
    pwe::SolverConfig wid = base;
    wid.exactReference = true;
    wid.wideAngle = true;

    const pwe::SolverResult a = pwe::PweSolver().run(par);
    const pwe::SolverResult b = pwe::PweSolver().run(wid);

    std::printf("параксиальная: %s, %.2f с, SOR %.1f\n", a.ok ? "готово" : "ОШИБКА", a.elapsedSec,
                a.avgSorIterations);
    std::printf("широкоугольная: %s, %.2f с, SOR %.1f\n", b.ok ? "готово" : "ОШИБКА", b.elapsedSec,
                b.avgSorIterations);
    if (!a.ok || !b.ok || a.slices.size() != b.slices.size()) {
        std::printf("сравнить не удалось\n");
        return;
    }

    double worstField = 0.0;
    double worstLit = 0.0;
    double worstPeak = 0.0;
    double worstF = 0.0;
    for (size_t s = 0; s < a.slices.size(); ++s) {
        const pwe::FieldSlice& x = a.slices[s];
        const pwe::FieldSlice& y = b.slices[s];
        if (x.values.size() != y.values.size())
            continue;
        double sliceMax = -1.0e300;
        size_t peak = 0;
        for (size_t i = 0; i < x.values.size(); ++i) {
            if (x.values[i] > sliceMax) {
                sliceMax = x.values[i];
                peak = i;
            }
        }
        worstPeak = std::max(
            worstPeak,
            std::abs(static_cast<double>(x.values[peak]) - y.values[peak]));
        for (size_t i = 0; i < x.values.size(); ++i) {
            const double d =
                std::abs(static_cast<double>(x.values[i]) - y.values[i]);
            worstField = std::max(worstField, d);
            // Вне луча и в нулях ДН разница может быть сколь угодно большой:
            // там одно и то же поле просто попадает в разные численные нули.
            if (x.values[i] >= sliceMax - 20.0 && y.values[i] >= sliceMax - 20.0)
                worstLit = std::max(worstLit, d);
            const double fx = (x.refDb[i] > -1.0e29)
                                  ? static_cast<double>(x.values[i]) - x.refDb[i]
                                  : -120.0;
            const double fy = (y.refDb[i] > -1.0e29)
                                  ? static_cast<double>(y.values[i]) - y.refDb[i]
                                  : -120.0;
            worstF = std::max(worstF, std::abs(fx - fy));
        }
    }
    std::printf("Δ в пике %.3f дБ, в пределах 20 дБ от максимума %.3f дБ, "
                "по всему срезу %.3f дБ, по F %.3f дБ\n",
                worstPeak, worstLit, worstField, worstF);
    std::fflush(stdout);
}

// Насколько результат зависит от точности итераций SOR: если ошибка итераций
// копится вдоль марша, разница между допусками 1e-5 и 1e-9 будет заметной.
void runTolStudy(const pwe::SolverConfig& base)
{
    const double tols[] = {1.0e-5, 1.0e-7, 1.0e-9};
    std::vector<pwe::SolverResult> res;
    for (double tol : tols) {
        pwe::SolverConfig cfg = base;
        cfg.sorTol = tol;
        res.push_back(pwe::PweSolver().run(cfg));
        const pwe::SolverResult& r = res.back();
        std::printf("tol %.0e: %s, шагов %d, SOR %.1f итер./шаг, время %.2f с\n", tol,
                    r.ok ? "готово" : "ОШИБКА", r.steps, r.avgSorIterations, r.elapsedSec);
        std::fflush(stdout);
    }

    // Эталон — самый строгий допуск.
    const pwe::SolverResult& ref = res.back();
    for (size_t k = 0; k + 1 < res.size(); ++k) {
        const pwe::SolverResult& r = res[k];
        if (!r.ok || !ref.ok || r.slices.size() != ref.slices.size()) {
            std::printf("tol %.0e: сравнить не удалось\n", tols[k]);
            continue;
        }
        for (size_t s = 0; s < r.slices.size(); ++s) {
            const auto& a = r.slices[s];
            const auto& b = ref.slices[s];
            if (a.values.size() != b.values.size())
                continue;

            double sliceMax = -1.0e300;
            for (double v : b.values)
                sliceMax = std::max(sliceMax, v);

            double worst = 0.0, worstLit = 0.0;
            size_t worstIdx = 0, worstLitIdx = 0;
            for (size_t i = 0; i < a.values.size(); ++i) {
                const double d =
                    std::abs(static_cast<double>(a.values[i]) - b.values[i]);
                if (d > worst) {
                    worst = d;
                    worstIdx = i;
                }
                // «Освещённая» часть — в пределах 60 дБ от максимума среза:
                // там разница действительно видна на карте.
                if (b.values[i] >= sliceMax - 60.0 && d > worstLit) {
                    worstLit = d;
                    worstLitIdx = i;
                }
            }

            const int j = static_cast<int>(worstIdx / static_cast<size_t>(b.nz));
            const int m = static_cast<int>(worstIdx % static_cast<size_t>(b.nz));
            const double y = b.yMin + j * b.dy;
            const double z = b.zMin + m * b.dz;
            const int jl = static_cast<int>(worstLitIdx / static_cast<size_t>(b.nz));
            const int ml = static_cast<int>(worstLitIdx % static_cast<size_t>(b.nz));
            const double yl = b.yMin + jl * b.dy;
            const double zl = b.zMin + ml * b.dz;

            std::printf("  x = %5.1f м, tol %.0e: макс %.3f дБ в (y=%+.1f, z=%.1f), "
                        "поле там %.1f дБ (макс среза %.1f); в освещённой части %.3f дБ "
                        "в (y=%+.1f, z=%.1f)\n",
                        b.x, tols[k], worst, y, z, b.values[worstIdx], sliceMax, worstLit, yl, zl);
        }
    }
    std::fflush(stdout);
}

} // namespace

int main(int argc, char** argv)
{
    const std::string which = (argc > 1) ? argv[1] : "both";
    const int threads = (argc > 2) ? std::atoi(argv[2]) : 0;

    if (which == "tol") {
        pwe::SolverConfig cfg = baseConfig();
        cfg.threads = threads;
        runTolStudy(cfg);
        return 0;
    }

    if (which == "angle") {
        runAngleStudy();
        return 0;
    }

    if (which == "wide") {
        pwe::SolverConfig cfg = baseConfig();
        cfg.threads = threads;
        runWideCompare(cfg);
        return 0;
    }

    if (which == "spike") {
        runSpikeStudy();
        return 0;
    }

    if (which == "wedge") {
        runWedgeStudy();
        return 0;
    }

    if (which == "wedgewide") {
        runWedgeStudy("wide", 90.0);
        return 0;
    }

    if (which == "wedgewide180") {
        runWedgeStudy("wide", 180.0);
        return 0;
    }

    if (which == "wedgepar") {
        runWedgeStudy("paraxial", 90.0);
        return 0;
    }

    if (which == "wedgeflat") {
        runWedgeStudy("flat+wide", 90.0);
        return 0;
    }

    if (which == "wedgepml") {
        runWedgeStudy("wide pml32", 90.0);
        return 0;
    }

    if (which == "wedgestr") {
        runWedgeStudy("wide str16", 90.0);
        return 0;
    }

    if (which == "wedgecorner") {
        runCornerStudy(90.0);
        return 0;
    }

    if (which == "wedgeslope") {
        runWedgeStudy("wide+slope", 90.0);
        return 0;
    }

    if (which == "wedgeslopeonly") {
        runWedgeStudy("slope-only", 90.0);
        return 0;
    }

    if (which == "slope") {
        runSlopeStudy();
        return 0;
    }

    if (which == "reflect") {
        runReflectStudy();
        return 0;
    }

    if (which == "sphere") {
        runSphereStudy();
        return 0;
    }

    if (which == "slopetime") {
        pwe::SolverConfig cfg = baseConfig();
        cfg.threads = threads;
        cfg.spectralSlope = true;
        runCase("slope-on", cfg);
        return 0;
    }

    if (which != "auto") {
        pwe::SolverConfig cfg = baseConfig();
        cfg.threads = threads;
        runCase("default", cfg);
    }

    if (which != "default") {
        // Черновая авто-сетка для того же луча: ячейки мельче, шаг по X
        // 0.15 м, поэтому шагов в восемь раз больше.
        pwe::SolverConfig cfg = baseConfig();
        cfg.grid.ny = 512;
        cfg.grid.nz = 512;
        cfg.grid.dy = 0.095;
        cfg.grid.dz = 0.066;
        cfg.dx = 0.15;
        cfg.threads = threads;
        runCase("auto", cfg);
    }
    return 0;
}
