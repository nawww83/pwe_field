#include "antenna.hpp"
#include "fft2.hpp"
#include "logging.hpp"
#include "solver/grid.hpp"
#include "solver/internal.hpp"
#include "solver/solver.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace pwe;

namespace {

int g_failures = 0;

void check(bool condition, const std::string& name, const std::string& detail = {})
{
    std::cout << (condition ? "[ OK ] " : "[FAIL] ") << name;
    if (!detail.empty())
        std::cout << " — " << detail;
    std::cout << '\n';
    if (!condition)
        ++g_failures;
}

// Тяжёлые прогоны по умолчанию идут на облегчённых сетках, чтобы обычная
// проверка не занимала десятки секунд. PWE_FULL_TESTS=1 возвращает полные
// конфигурации для CI/релизного прогона.
bool fullTestsEnabled()
{
    const char* v = std::getenv("PWE_FULL_TESTS");
    return v != nullptr && *v != '\0' && std::string(v) != "0";
}

struct Peak {
    int j = 0;
    int m = 0;
    double value = -1e300;
};

Peak findPeak(const FieldSlice& slice)
{
    Peak peak;
    for (int j = 0; j < slice.ny; ++j) {
        for (int m = 0; m < slice.nz; ++m) {
            const double v = slice.values[static_cast<size_t>(j) * slice.nz + m];
            if (v > peak.value) {
                peak.value = v;
                peak.j = j;
                peak.m = m;
            }
        }
    }
    return peak;
}

SolverConfig baseConfig()
{
    SolverConfig cfg;
    cfg.grid.ny = 256;
    cfg.grid.nz = 128;
    cfg.grid.dy = 0.10;
    cfg.grid.dz = 0.10;
    cfg.frequencyHz = 1.0e9;
    cfg.xMax = 300.0;
    cfg.dx = 1.0;
    cfg.antenna.height = 5.0;
    cfg.antenna.elevationDeg = 2.0;
    cfg.antenna.beamWidthYDeg = 3.0;
    cfg.antenna.beamWidthZDeg = 3.0;
    cfg.terrain.kind = TerrainKind::Flat;
    cfg.pmlWidth = 16;
    cfg.sorMaxIter = 80;
    cfg.sorTol = 1.0e-5;
    cfg.sliceRanges = {100.0, 200.0, 300.0};
    cfg.mode = DisplayMode::AttenuationDb;
    return cfg;
}

// ---------------------------------------------------------------------------
// Коэффициент отражения плоской волны от плоской земли.
//
// Проверяется само граничное условие Леонтовича, а не только период
// интерференционных лепестков: плоская волна с поперечным числом q падает на
// землю под углом θ = asin(q/k0), маршируется тем же шагом sorStep, что и в
// решателе, и раскладывается в окне над землёй на падающую (e^{−iqz}) и
// отражённую (e^{+iqz}) волны. Отношение амплитуд даёт R.
//
// Импеданс берётся из detail::groundImpedance, то есть ровно тот, что
// использует рабочий прогон. Ожидаемое R считается независимо:
// R = (q − k0·η)/(q + k0·η), где η — физический импеданс для выбранной
// поляризации. Так ловятся и ошибка знака (с плюсом |R| > 1), и ошибка
// формулы вертикального импеданса (другая фаза и величина).
// ---------------------------------------------------------------------------
struct FlatReflection {
    bool ok = false;
    Complex measured{};
    Complex expected{};
    std::string error;
};

FlatReflection measureFlatReflection(const SolverConfig& cfg, double thetaDeg)
{
    FlatReflection out;
    const int ny = cfg.grid.ny;
    const int nz = cfg.grid.nz;
    const double dz = cfg.grid.dz;
    const int pml = cfg.pmlWidth;
    const double k0 = 2.0 * kPi * cfg.frequencyHz / kSpeedOfLight;
    const double q = k0 * std::sin(thetaDeg * kPi / 180.0);

    // Физический импеданс — независимо от detail::groundImpedance.
    const double omega = 2.0 * kPi * cfg.frequencyHz;
    const Complex epsG(cfg.epsR, cfg.sigma / (omega * kEps0));
    const Complex n2 = epsG - 1.0;
    if (std::abs(n2) < 1.0e-12) {
        out.error = "eps_r слишком близко к 1";
        return out;
    }
    const Complex etaPhys =
        (cfg.polarization == Polarization::Horizontal) ? std::sqrt(n2) : std::sqrt(n2) / epsG;
    out.expected = (q - k0 * etaPhys) / (q + k0 * etaPhys);

    const Complex eta = detail::groundImpedance(cfg);

    std::vector<double> hx(static_cast<size_t>(ny), 0.0);
    std::vector<double> hy(static_cast<size_t>(ny), 0.0);
    std::vector<double> hyy(static_cast<size_t>(ny), 0.0);

    const detail::PmlStretch pmlStretch = detail::makePmlStretch(cfg, ny, nz);
    detail::SorScratch scratch;
    {
        const size_t cells = static_cast<size_t>(ny) * nz;
        scratch.maxWorkers = 1;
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
        scratch.dpBuf.assign(1, std::vector<Complex>(static_cast<size_t>(nz)));
        scratch.lineBuf.assign(1, std::vector<Complex>(static_cast<size_t>(nz)));
        scratch.dpYBuf.assign(1, std::vector<Complex>(static_cast<size_t>(ny)));
        scratch.lineYBuf.assign(1, std::vector<Complex>(static_cast<size_t>(ny)));
    }

    std::vector<Complex> u(static_cast<size_t>(ny) * nz);
    std::vector<Complex> un = u;
    for (int j = 0; j < ny; ++j)
        for (int m = 0; m < nz; ++m) {
            const double z = m * dz;
            u[static_cast<size_t>(j) * nz + m] = Complex(std::cos(-q * z), std::sin(-q * z));
        }

    detail::Profile prof;
    const int steps = fullTestsEnabled() ? 100 : 90;
    const double dx = 0.04;
    for (int s = 0; s < steps; ++s) {
        double maxAbs = 0.0;
        bool converged = false;
        un = u;
        detail::sorStep(cfg, k0, dx, hx, hy, hyy, pmlStretch, eta, u, un, maxAbs, converged, prof,
                        scratch, nullptr, nullptr);
        u = un;
        if (!converged) {
            out.error = "шаг SOR не сошёлся";
            return out;
        }
        // Падающую волну держим постоянной: верхний PML иначе поглощает и её,
        // и амплитуда A проседает за время марша.
        for (int j = 0; j < ny; ++j)
            for (int m = nz - pml; m < nz; ++m) {
                const double z = m * dz;
                u[static_cast<size_t>(j) * nz + m] = Complex(std::cos(-q * z), std::sin(-q * z));
            }
    }

    // Комплексный МНК по окну ниже верхнего PML. Окно задаётся физической
    // высотой 0.2…2.4 м и не зависит от шага сетки. До верхней границы
    // оставляем не меньше 2.4 м: там падающая волна поддерживается
    // принудительно, и её стык с отражённой даёт добавочные моды. Если окно
    // доходит до верхнего PML, двухмодовый МНК видит эти моды и завышает |R|
    // (на грубой сетке вертикальная поляризация давала 0.16–0.17 вместо
    // 0.125). Короткое окно в 2.2 м — это 7 длин волн, для МНК достаточно.
    const int j = ny / 2;
    const int m0 = std::max(1, static_cast<int>(std::lround(0.2 / dz)));
    const int m1 = std::min(nz - pml - 10, static_cast<int>(std::lround(2.4 / dz)));
    Complex s00(0.0), s01(0.0), s11(0.0), r0(0.0), r1(0.0);
    for (int m = m0; m <= m1; ++m) {
        const double z = m * dz;
        const Complex down(std::cos(-q * z), std::sin(-q * z));
        const Complex up(std::cos(q * z), std::sin(q * z));
        const Complex v = u[static_cast<size_t>(j) * nz + m];
        s00 += std::conj(down) * down;
        s11 += std::conj(up) * up;
        s01 += std::conj(down) * up;
        r0 += std::conj(down) * v;
        r1 += std::conj(up) * v;
    }
    const Complex det = s00 * s11 - s01 * std::conj(s01);
    if (std::abs(det) < 1.0e-30) {
        out.error = "вырожденная система для A и B";
        return out;
    }
    const Complex A = (s11 * r0 - s01 * r1) / det;
    const Complex B = (s00 * r1 - std::conj(s01) * r0) / det;
    if (std::abs(A) < 1.0e-12) {
        out.error = "падающая волна не найдена";
        return out;
    }
    out.measured = B / A;
    out.ok = true;
    return out;
}

// Прогон в свободном поле (плоская земля далеко внизу) для заданной ширины
// луча: F в максимуме и на краю луча по Z′ и по Y.
struct FreeFieldF {
    bool ok = false;
    std::string error;
    double peakF = 0.0;
    double edgeZF = 0.0;
    double edgeYF = 0.0;
    bool foundZ = false;
    bool foundY = false;
};

FreeFieldF freeFieldF(double beamDeg)
{
    SolverConfig cfg = baseConfig();
    cfg.grid.nz = 256; // 25.6 м — край луча до 8° помещается
    cfg.antenna.height = 10.0;
    cfg.antenna.elevationDeg = 0.0;
    cfg.antenna.beamWidthYDeg = beamDeg;
    cfg.antenna.beamWidthZDeg = beamDeg;
    cfg.terrain.kind = TerrainKind::Flat;
    cfg.xMax = 60.0;
    cfg.sliceRanges = {60.0};
    cfg.sorMaxIter = 60;

    FreeFieldF out;
    PweSolver solver;
    const SolverResult result = solver.run(cfg);
    out.ok = result.ok;
    out.error = result.error;
    if (!result.ok || result.slices.empty())
        return out;

    const FieldSlice& slice = result.slices.back();
    const Peak peak = findPeak(slice);

    auto F_at = [&](int j, int m) -> double {
        const size_t i = static_cast<size_t>(j) * slice.nz + m;
        const double ref = slice.refDb[i];
        return (ref > -1.0e29) ? slice.values[i] - ref : -1.0e30;
    };

    out.peakF = F_at(peak.j, peak.m);

    // F обязан быть ≈ 0 не только в пике: опорное поле строится из того же
    // углового спектра, поэтому ДН сокращается. Если бы опорное поле было
    // изотропным, на краю луча было бы −10 дБ.
    const double edge = peak.value - 10.0;

    int mEdge = peak.m;
    while (mEdge + 1 < slice.nz &&
           slice.values[static_cast<size_t>(peak.j) * slice.nz + mEdge + 1] > edge)
        ++mEdge;
    out.foundZ = (mEdge + 1 < slice.nz);
    out.edgeZF = F_at(peak.j, mEdge);

    int jEdge = peak.j;
    while (jEdge + 1 < slice.ny &&
           slice.values[static_cast<size_t>(jEdge + 1) * slice.nz + peak.m] > edge)
        ++jEdge;
    out.foundY = (jEdge + 1 < slice.ny);
    out.edgeYF = F_at(jEdge, peak.m);
    return out;
}

} // namespace

void runFftAndSource()
{
    // ------------------------------------------------------------------
    // 1. Круговой обход 2D БПФ
    // ------------------------------------------------------------------
    {
        const int ny = 64;
        const int nz = 32;
        Fft2D fft(128);

        std::vector<Complex> a(static_cast<size_t>(ny) * nz);
        for (int j = 0; j < ny; ++j) {
            for (int m = 0; m < nz; ++m) {
                const double re = std::sin(0.31 * j + 0.17 * m) + 0.5 * std::cos(0.07 * j * m);
                const double im = std::cos(0.23 * j - 0.11 * m);
                a[static_cast<size_t>(j) * nz + m] = Complex(re, im);
            }
        }

        std::vector<Complex> b = a;
        fft.forward(b, ny, nz);
        fft.inverse(b, ny, nz);

        double maxErr = 0.0;
        for (size_t i = 0; i < a.size(); ++i)
            maxErr = std::max(maxErr, std::abs(a[i] - b[i]));

        check(maxErr < 1.0e-9, "FFT2 forward+inverse", "max error = " + std::to_string(maxErr));

        // Параллельные строки и столбцы должны давать тот же результат, что
        // последовательные: каждый поток считает независимую линию.
        Fft2D parallel(128, 4);
        std::vector<Complex> c = a;
        parallel.forward(c, ny, nz);
        parallel.inverse(c, ny, nz);
        double parallelErr = 0.0;
        for (size_t i = 0; i < a.size(); ++i)
            parallelErr = std::max(parallelErr, std::abs(a[i] - c[i]));
        check(parallelErr < 1.0e-9, "FFT2 параллельно = последовательно",
              "max error = " + std::to_string(parallelErr));
    }

    // ------------------------------------------------------------------
    // 1b. Малые сетки и сетки меньше тайла транспонирования (16 × 16)
    //
    // Столбцы теперь идут через блочное транспонирование: границы блоков
    // обрезаются по ny/nz, а при размерах меньше тайла блок всего один.
    // Круговой обход обязан остаться тождеством на всех таких размерах.
    // ------------------------------------------------------------------
    {
        const struct {
            int ny;
            int nz;
            int threads;
        } small[] = {{8, 8, 1}, {8, 8, 4}, {8, 64, 1}, {64, 8, 4}, {16, 16, 2}};
        for (const auto& sc : small) {
            Fft2D smallFft(64, sc.threads);
            std::vector<Complex> src(static_cast<size_t>(sc.ny) * sc.nz);
            for (int j = 0; j < sc.ny; ++j) {
                for (int m = 0; m < sc.nz; ++m) {
                    src[static_cast<size_t>(j) * sc.nz + m] =
                        Complex(std::sin(0.31 * j + 0.17 * m), 0.5 * std::cos(0.23 * j - 0.11 * m));
                }
            }
            std::vector<Complex> dst = src;
            smallFft.forward(dst, sc.ny, sc.nz);
            smallFft.inverse(dst, sc.ny, sc.nz);
            double err = 0.0;
            for (size_t i = 0; i < src.size(); ++i)
                err = std::max(err, std::abs(dst[i] - src[i]));
            check(err < 1.0e-12,
                  "FFT2 малая сетка " + std::to_string(sc.ny) + "×" + std::to_string(sc.nz) +
                      ", потоков " + std::to_string(sc.threads),
                  "max error = " + std::to_string(err));
        }
    }

    // ------------------------------------------------------------------
    // 1б. Смешанные размеры 2^k · 3^l (l <= 3): разложение Кули–Тьюки
    // ------------------------------------------------------------------
    {
        const int smoothSizes[] = {24, 48, 96, 144, 192, 288, 384, 432, 576, 768, 1152, 1536, 27};
        const bool sizesOk =
            isSmoothFftSize(27) && isSmoothFftSize(24) && isSmoothFftSize(48) &&
            isSmoothFftSize(144) && isSmoothFftSize(432) && isSmoothFftSize(1536) &&
            !isSmoothFftSize(81) && !isSmoothFftSize(100) && isSmoothGridSize(144) &&
            isSmoothGridSize(192) && isSmoothGridSize(432) && isSmoothGridSize(768) &&
            !isSmoothGridSize(24) && !isSmoothGridSize(27) &&
            nextSmoothGridSize(400, 16, 8192) == 432 && nextSmoothGridSize(384, 16, 8192) == 384 &&
            nextSmoothGridSize(16, 16, 8192) == 16 && nextSmoothGridSize(10000, 16, 8192) == 8192;
        check(sizesOk, "FFT2: допустимые размеры 2^k · 3^l и подбор сетки");

        bool rejected81 = false;
        try {
            Fft2D bad(81);
        } catch (const std::invalid_argument&) {
            rejected81 = true;
        }
        check(rejected81, "FFT2: размер 81 (3^4) отвергается при l ≤ 3");

        // 1D: сравнение с эталонным ДПФ и обратное преобразование.
        double maxRefErr = 0.0;
        double maxRt1 = 0.0;
        double maxRt4 = 0.0;
        int worstSize = 0;
        for (int n : smoothSizes) {
            std::vector<Complex> x(static_cast<size_t>(n));
            for (int j = 0; j < n; ++j)
                x[static_cast<size_t>(j)] =
                    Complex(std::sin(0.37 * j + 0.1), std::cos(0.23 * j - 0.07));
            std::vector<Complex> roots(static_cast<size_t>(n));
            for (int k = 0; k < n; ++k)
                roots[static_cast<size_t>(k)] =
                    std::polar(1.0, -2.0 * kPi * static_cast<double>(k) / n);

            Fft2D fft(n);
            std::vector<Complex> y = x;
            fft.forwardAlongZ(y, 1, n);
            for (int q = 0; q < n; ++q) {
                Complex sum(0.0, 0.0);
                for (int j = 0; j < n; ++j) {
                    const long long idx = static_cast<long long>(j) * q % n;
                    sum += x[static_cast<size_t>(j)] * roots[static_cast<size_t>(idx)];
                }
                const double e = std::abs(y[static_cast<size_t>(q)] - sum);
                if (e > maxRefErr) {
                    maxRefErr = e;
                    worstSize = n;
                }
            }
            std::vector<Complex> z = y;
            fft.inverseAlongZ(z, 1, n);
            for (int j = 0; j < n; ++j)
                maxRt1 = std::max(maxRt1,
                                  std::abs(z[static_cast<size_t>(j)] - x[static_cast<size_t>(j)]));

            // Параллельные строки: тот же размер, threads = 4.
            Fft2D fft4(n, 4);
            std::vector<Complex> rows(static_cast<size_t>(4) * n);
            for (int r = 0; r < 4; ++r)
                for (int j = 0; j < n; ++j)
                    rows[static_cast<size_t>(r) * n + j] =
                        x[static_cast<size_t>(j)] * Complex(1.0, 0.1 * r);
            const std::vector<Complex> rows0 = rows;
            fft4.forwardAlongZ(rows, 4, n);
            fft4.inverseAlongZ(rows, 4, n);
            for (size_t i = 0; i < rows.size(); ++i)
                maxRt4 = std::max(maxRt4, std::abs(rows[i] - rows0[i]));
        }
        check(maxRefErr < 1.0e-9, "FFT2 1D смешанные размеры: совпадение с эталонным ДПФ",
              "макс ошибка " + std::to_string(maxRefErr) + " при N = " + std::to_string(worstSize));
        check(maxRt1 < 1.0e-13 && maxRt4 < 1.0e-13,
              "FFT2 1D смешанные размеры: inverse(forward(x)) при 1 и 4 потоках",
              "ошибки " + std::to_string(maxRt1) + " / " + std::to_string(maxRt4));

        // 2D: эталонное сепарабельное ДПФ на небольших смешанных сетках.
        struct Pair {
            int ny;
            int nz;
        };
        auto fill2d = [](int ny, int nz) {
            std::vector<Complex> a(static_cast<size_t>(ny) * nz);
            for (int j = 0; j < ny; ++j)
                for (int m = 0; m < nz; ++m)
                    a[static_cast<size_t>(j) * nz + m] =
                        Complex(std::sin(0.31 * j + 0.17 * m) + 0.25 * std::cos(0.07 * j * m),
                                0.5 * std::cos(0.23 * j - 0.11 * m));
            return a;
        };
        const Pair refPairs[] = {{24, 48}, {48, 96}, {96, 144}, {144, 192}, {27, 27}, {24, 27}};
        double max2dRef = 0.0;
        for (const Pair& p : refPairs) {
            const std::vector<Complex> src = fill2d(p.ny, p.nz);
            Fft2D fft(std::max(p.ny, p.nz));
            std::vector<Complex> got = src;
            fft.forward(got, p.ny, p.nz);

            std::vector<Complex> rootsY(static_cast<size_t>(p.ny));
            std::vector<Complex> rootsZ(static_cast<size_t>(p.nz));
            for (int k = 0; k < p.ny; ++k)
                rootsY[static_cast<size_t>(k)] =
                    std::polar(1.0, -2.0 * kPi * static_cast<double>(k) / p.ny);
            for (int k = 0; k < p.nz; ++k)
                rootsZ[static_cast<size_t>(k)] =
                    std::polar(1.0, -2.0 * kPi * static_cast<double>(k) / p.nz);

            std::vector<Complex> rowsRef(src.size());
            for (int j = 0; j < p.ny; ++j) {
                for (int qz = 0; qz < p.nz; ++qz) {
                    Complex sum(0.0, 0.0);
                    for (int m = 0; m < p.nz; ++m) {
                        const long long idx = static_cast<long long>(m) * qz % p.nz;
                        sum += src[static_cast<size_t>(j) * p.nz + m] *
                               rootsZ[static_cast<size_t>(idx)];
                    }
                    rowsRef[static_cast<size_t>(j) * p.nz + qz] = sum;
                }
            }
            for (int qy = 0; qy < p.ny; ++qy) {
                for (int qz = 0; qz < p.nz; ++qz) {
                    Complex sum(0.0, 0.0);
                    for (int j = 0; j < p.ny; ++j) {
                        const long long idx = static_cast<long long>(j) * qy % p.ny;
                        sum += rowsRef[static_cast<size_t>(j) * p.nz + qz] *
                               rootsY[static_cast<size_t>(idx)];
                    }
                    max2dRef = std::max(max2dRef,
                                        std::abs(got[static_cast<size_t>(qy) * p.nz + qz] - sum));
                }
            }
        }
        check(max2dRef < 1.0e-9, "FFT2 2D смешанные размеры: совпадение с эталонным ДПФ",
              "макс ошибка " + std::to_string(max2dRef));

        // 2D: круговой обход на всех смешанных размерах, 1 и 4 потока.
        const Pair rtPairs[] = {{24, 48},    {48, 96},     {96, 144},  {144, 192}, {192, 256},
                                {192, 288},  {288, 384},   {384, 432}, {432, 576}, {576, 768},
                                {768, 1152}, {1152, 1536}, {27, 27},   {24, 27}};
        double max2dRt1 = 0.0;
        double max2dRt4 = 0.0;
        for (const Pair& p : rtPairs) {
            const std::vector<Complex> src = fill2d(p.ny, p.nz);
            for (int threads : {1, 4}) {
                Fft2D fft(std::max(p.ny, p.nz), threads);
                std::vector<Complex> work = src;
                fft.forward(work, p.ny, p.nz);
                fft.inverse(work, p.ny, p.nz);
                double err = 0.0;
                for (size_t i = 0; i < src.size(); ++i)
                    err = std::max(err, std::abs(work[i] - src[i]));
                if (threads == 1)
                    max2dRt1 = std::max(max2dRt1, err);
                else
                    max2dRt4 = std::max(max2dRt4, err);
            }
        }
        check(max2dRt1 < 1.0e-13 && max2dRt4 < 1.0e-13,
              "FFT2 2D смешанные размеры: inverse(forward(x)) при 1 и 4 потоках",
              "ошибки " + std::to_string(max2dRt1) + " / " + std::to_string(max2dRt4));
    }

    // ------------------------------------------------------------------
    // 2. Формирование источника через БПФ
    // ------------------------------------------------------------------
    {
        GridConfig grid;
        grid.ny = 256;
        grid.nz = 128;
        grid.dy = 0.10;
        grid.dz = 0.10;
        grid.k0 = 2.0 * kPi / 0.3;

        AntennaConfig antenna;
        antenna.height = 5.0;
        antenna.elevationDeg = 0.0;
        antenna.beamWidthYDeg = 4.0;
        antenna.beamWidthZDeg = 4.0;

        Fft2D fft(256);
        const SourceField source = buildSource(antenna, grid, 16, fft);

        Peak peak;
        for (int j = 0; j < grid.ny; ++j) {
            for (int m = 0; m < grid.nz; ++m) {
                const double v = std::abs(source.field[static_cast<size_t>(j) * grid.nz + m]);
                if (v > peak.value) {
                    peak.value = v;
                    peak.j = j;
                    peak.m = m;
                }
            }
        }

        const double peakY = (peak.j - grid.ny / 2) * grid.dy;
        const double peakZ = peak.m * grid.dz;
        check(std::abs(peakZ - antenna.height) < 0.5, "Источник: максимум на высоте антенны",
              "z = " + std::to_string(peakZ) + " м");
        check(std::abs(peakY) < 1.0, "Источник: максимум по центру Y",
              "y = " + std::to_string(peakY) + " м");
        // В режиме «Поле» за 0 дБ принят именно пик апертуры в плоскости
        // источника, а не изотропный излучатель и не пик на текущем срезе.
        check(std::abs(peak.value - 1.0) < 1.0e-9, "Источник: пик апертуры нормирован на 0 дБ",
              "|u|max = " + std::to_string(peak.value));
    }

    // ------------------------------------------------------------------
    // 2a. Косинусная ДН: полуширина и проверка конфига
    // ------------------------------------------------------------------
    {
        const double half2 = cosineHalfWidthRad(2.0) * 180.0 / kPi;
        const double half10 = cosineHalfWidthRad(10.0) * 180.0 / kPi;
        const double minus3 = std::acos(std::pow(2.0, -0.25)) * 180.0 / kPi;
        const bool widthsOk =
            std::abs(half2 - 52.66) < 0.1 && std::abs(half10 - 25.18) < 0.1 && half2 > minus3;
        check(widthsOk, "Косинусная ДН: полуширина по 1/e больше, чем по −3 дБ",
              "q=2: " + std::to_string(half2) + "°, q=10: " + std::to_string(half10) + "°");

        SolverConfig cfg = baseConfig();
        cfg.antenna.pattern = AntennaPattern::CosinePower;
        cfg.antenna.beamWidthYDeg = 0.0;
        cfg.antenna.beamWidthZDeg = 0.0;
        bool cosineAccepted = true;
        try {
            detail::validate(cfg);
        } catch (const std::exception&) {
            cosineAccepted = false;
        }
        check(cosineAccepted, "Косинусная ДН: скрытые ширины луча не проверяются");

        cfg.antenna.pattern = AntennaPattern::Gaussian;
        bool gaussianRejected = false;
        try {
            detail::validate(cfg);
        } catch (const std::invalid_argument&) {
            gaussianRejected = true;
        }
        check(gaussianRejected, "Гауссова ДН: нулевая ширина луча отвергается");
    }

    // ------------------------------------------------------------------
    // 2б. Сдвиг колонок источника при неровном рельефе — спектральный, а не
    // линейная интерполяция.
    //
    // Линейная интерполяция в пространстве оставляет на каждом узле изломы
    // второй производной и заводит сеточные моды до 0.75…1·k0 на уровне
    // примерно −80 дБ от пика апертуры. Параксиальный шаг их разносит по
    // фазе, а широкоугольная коррекция превращает в поперечные «крылышки»,
    // видимые уже на первых метрах трассы. Проверяем, что после спектрального
    // сдвига высокоугловой части спектра источника нет (было −79 дБ).
    // ------------------------------------------------------------------
    {
        GridConfig grid;
        grid.ny = 256;
        grid.nz = 256;
        grid.dy = 0.10;
        grid.dz = 0.10;
        const double lambda = 0.3;
        grid.k0 = 2.0 * kPi / lambda;
        AntennaConfig antenna;
        antenna.height = 5.0;
        antenna.beamWidthYDeg = 6.0;
        antenna.beamWidthZDeg = 4.0;
        Fft2D fft(256);

        // Постоянный сдвиг: знак должен быть «вверх» на +s, как и у
        // линейной интерполяции (g(z) = f(z − s)).
        std::vector<double> constantShift(static_cast<size_t>(grid.ny), 2.0);
        const SourceField shifted = buildSource(antenna, grid, 16, fft, &constantShift);
        Peak constPeak;
        for (int j = 0; j < grid.ny; ++j) {
            for (int m = 0; m < grid.nz; ++m) {
                const double v = std::abs(shifted.field[static_cast<size_t>(j) * grid.nz + m]);
                if (v > constPeak.value) {
                    constPeak.value = v;
                    constPeak.j = j;
                    constPeak.m = m;
                }
            }
        }
        const double constZ = constPeak.m * grid.dz;
        check(std::abs(constZ - (antenna.height + 2.0)) < 0.3,
              "Источник: спектральный сдвиг колонок направлен вверх",
              "z = " + std::to_string(constZ) + " м");

        // Профиль сдвига от типового холма (как в сеансе example_5).
        TerrainConfig hill;
        hill.kind = TerrainKind::GaussianHill;
        hill.amplitude = 5.0;
        hill.hillWidth = 6.0;
        hill.hillWidthX = 45.0;
        hill.hillCenterX = 0.0;
        hill.hillCenterY = 0.0;
        const double h0 = sampleTerrain(hill, 0.0, 0.0).h;
        std::vector<double> hillShift(static_cast<size_t>(grid.ny), 0.0);
        for (int j = 0; j < grid.ny; ++j) {
            const double y = (j - grid.ny / 2) * grid.dy;
            hillShift[static_cast<size_t>(j)] = h0 - sampleTerrain(hill, 0.0, y).h;
        }
        const SourceField source = buildSource(antenna, grid, 32, fft, &hillShift);

        const double dky = 2.0 * kPi / (static_cast<double>(grid.ny) * grid.dy);
        const double dkz = 2.0 * kPi / (static_cast<double>(grid.nz) * grid.dz);
        double maxAll = 0.0;
        double maxHigh = 0.0;
        for (int j = 0; j < grid.ny; ++j) {
            const int jj = (j < grid.ny / 2) ? j : j - grid.ny;
            const double ky = jj * dky;
            for (int m = 0; m < grid.nz; ++m) {
                const int mm = (m < grid.nz / 2) ? m : m - grid.nz;
                const double kz = mm * dkz;
                const double kappa = std::sqrt(ky * ky + kz * kz);
                const double a = std::abs(source.spectrum[static_cast<size_t>(j) * grid.nz + m]);
                maxAll = std::max(maxAll, a);
                if (kappa > 0.75 * grid.k0)
                    maxHigh = std::max(maxHigh, a);
            }
        }
        const double highDb =
            20.0 * std::log10(std::max(maxHigh, 1.0e-300) / std::max(maxAll, 1.0e-300));
        check(highDb < -140.0, "Источник: сдвиг под рельеф не создаёт сеточных мод (k > 0.75·k0)",
              std::to_string(highDb) + " дБ (линейная интерполяция давала ≈ −79 дБ)");

        // Отрицательный сдвиг (источник ниже местного рельефа) раньше
        // обрабатывался линейной интерполяцией и давал те же сеточные моды.
        // Теперь это спектральный сдвиг с нулевым дополнением сверху: поле
        // опускается без заворота на верхнюю границу и без высоких мод.
        AntennaConfig highAntenna = antenna;
        highAntenna.height = 10.0;
        std::vector<double> negativeShift(static_cast<size_t>(grid.ny), -2.0);
        const SourceField negSource = buildSource(highAntenna, grid, 32, fft, &negativeShift);
        Peak negPeak;
        for (int j = 0; j < grid.ny; ++j) {
            for (int m = 0; m < grid.nz; ++m) {
                const double v = std::abs(negSource.field[static_cast<size_t>(j) * grid.nz + m]);
                if (v > negPeak.value) {
                    negPeak.value = v;
                    negPeak.j = j;
                    negPeak.m = m;
                }
            }
        }
        const double negZ = negPeak.m * grid.dz;
        check(std::abs(negZ - (highAntenna.height - 2.0)) < 0.3,
              "Источник: отрицательный спектральный сдвиг направлен вниз",
              "z = " + std::to_string(negZ) + " м");

        double negMaxAll = 0.0;
        double negMaxHigh = 0.0;
        for (int j = 0; j < grid.ny; ++j) {
            const int jj = (j < grid.ny / 2) ? j : j - grid.ny;
            const double ky = jj * dky;
            for (int m = 0; m < grid.nz; ++m) {
                const int mm = (m < grid.nz / 2) ? m : m - grid.nz;
                const double kz = mm * dkz;
                const double kappa = std::sqrt(ky * ky + kz * kz);
                const double a = std::abs(negSource.spectrum[static_cast<size_t>(j) * grid.nz + m]);
                negMaxAll = std::max(negMaxAll, a);
                if (kappa > 0.75 * grid.k0)
                    negMaxHigh = std::max(negMaxHigh, a);
            }
        }
        const double negHighDb =
            20.0 * std::log10(std::max(negMaxHigh, 1.0e-300) / std::max(negMaxAll, 1.0e-300));
        check(negHighDb < -140.0,
              "Источник: отрицательный сдвиг не создаёт сеточных мод (k > 0.75·k0)",
              std::to_string(negHighDb) + " дБ");

        // Узкий луч — широкая апертура — у низкой антенны и яма по бокам:
        // при высоте h < 4·λ/(π·θ_z) хвост апертуры до сдвига заходит под
        // z' = 0 и на периодической сетке заворачивается наверх; после
        // сдвига колонки вниз он оказывался ложным пучком в середине поля.
        // Теперь апертура строится на защитной высоте, а сдвиг вниз идёт с
        // нулевым дополнением, поэтому в верхней половине колонки пусто.
        {
            AntennaConfig narrow = antenna;
            narrow.height = 1.0;
            narrow.beamWidthYDeg = 2.0;
            narrow.beamWidthZDeg = 2.0;
            std::vector<double> dip(static_cast<size_t>(grid.ny), 0.0);
            for (int j = 0; j < grid.ny; ++j) {
                const double y = (j - grid.ny / 2) * grid.dy;
                dip[static_cast<size_t>(j)] =
                    -5.0 * std::exp(-std::pow((std::abs(y) - 3.0) / 1.0, 2.0));
            }
            const SourceField narrowSource = buildSource(narrow, grid, 32, fft, &dip);
            const int jDip = grid.ny / 2 + 30; // y = 3 м, сдвиг ≈ −5 м
            double upperGhost = 0.0;
            for (int m = grid.nz / 2; m < grid.nz; ++m) {
                upperGhost =
                    std::max(upperGhost,
                             std::abs(narrowSource.field[static_cast<size_t>(jDip) * grid.nz + m]));
            }
            check(upperGhost < 1.0e-3,
                  "Источник: сдвиг колонки вниз не заворачивает хвост апертуры наверх",
                  "макс. |u| в верхней половине колонки = " + std::to_string(upperGhost));
        }

        // Сдвиг больше домена: колонка целиком уходит за пределы Z′, её
        // нельзя заворачивать периодическим сдвигом обратно в поле.
        {
            AntennaConfig high = antenna;
            high.height = 10.0;
            std::vector<double> farShift(static_cast<size_t>(grid.ny), 0.0);
            for (int j = grid.ny / 2; j < grid.ny; ++j)
                farShift[static_cast<size_t>(j)] = -40.0;
            const SourceField farSource = buildSource(high, grid, 32, fft, &farShift);
            double farMax = 0.0;
            for (int j = grid.ny / 2; j < grid.ny; ++j) {
                for (int m = 0; m < grid.nz; ++m)
                    farMax = std::max(
                        farMax, std::abs(farSource.field[static_cast<size_t>(j) * grid.nz + m]));
            }
            check(farMax < 1.0e-12,
                  "Источник: колонка со сдвигом больше домена обнуляется, а не заворачивается",
                  "макс. |u| = " + std::to_string(farMax));
        }
    }

    // ------------------------------------------------------------------
    // 1в. Валидация: размеры сетки должны быть вида 2^k · 3^l
    // ------------------------------------------------------------------
    {
        SolverConfig badGrid = baseConfig();
        badGrid.grid.ny = 100;
        bool nonPow2Rejected = false;
        try {
            detail::validate(badGrid);
        } catch (const std::invalid_argument&) {
            nonPow2Rejected = true;
        }
        check(nonPow2Rejected, "Валидация: недопустимый размер сетки отвергается");

        // PweSolver::run не пробрасывает исключение наружу, а возвращает
        // неуспешный результат с тем же текстом ошибки.
        const SolverResult badRes = PweSolver().run(badGrid);
        check(!badRes.ok && !badRes.error.empty(),
              "Валидация: некорректная сетка отклоняется до расчёта", badRes.error);

        SolverConfig lossyEps1 = baseConfig();
        lossyEps1.epsR = 1.0;
        lossyEps1.sigma = 0.005;
        bool lossyEps1Accepted = true;
        try {
            detail::validate(lossyEps1);
            (void)detail::groundImpedance(lossyEps1);
        } catch (const std::exception&) {
            lossyEps1Accepted = false;
        }
        check(lossyEps1Accepted, "Валидация: почва εr=1 с потерями допустима");

        SolverConfig losslessEps1 = lossyEps1;
        losslessEps1.sigma = 0.0;
        bool losslessEps1Rejected = false;
        try {
            detail::validate(losslessEps1);
            (void)detail::groundImpedance(losslessEps1);
        } catch (const std::invalid_argument&) {
            losslessEps1Rejected = true;
        }
        check(losslessEps1Rejected, "Валидация: почва εr=1 без потерь отвергается");
    }

    // ------------------------------------------------------------------
    // 1г. Решатель на смешанных сетках 2^k · 3^l:
    //     широкая коррекция (192 × 144) и диэлектрик через Multigrid
    //     (384 × 288).
    // ------------------------------------------------------------------
    {
        SolverConfig wideCfg = baseConfig();
        wideCfg.grid.ny = 192;
        wideCfg.grid.nz = 144;
        wideCfg.grid.dy = 0.1;
        wideCfg.grid.dz = 0.1;
        wideCfg.xMax = 12.0;
        wideCfg.dx = 1.0;
        wideCfg.pmlWidth = 12;
        wideCfg.antenna.height = 6.0;
        wideCfg.antenna.elevationDeg = 15.0;
        wideCfg.antenna.beamWidthYDeg = 15.0;
        wideCfg.antenna.beamWidthZDeg = 15.0;
        wideCfg.sliceRanges = {12.0};
        wideCfg.wideAngle = true;
        wideCfg.sorMaxIter = 60;
        const SolverResult wideRes = PweSolver().run(wideCfg);
        bool wideFinite = wideRes.ok && wideRes.slices.size() == 1 && wideRes.wideAngleCalls > 0;
        if (wideFinite) {
            for (double v : wideRes.slices[0].values)
                wideFinite = wideFinite && std::isfinite(v);
        }
        check(wideFinite, "Решатель: широкая коррекция на сетке 192 × 144 (2^k · 3^l)",
              wideRes.error + ", вызовов коррекции=" + std::to_string(wideRes.wideAngleCalls));

        SolverConfig dielCfg = baseConfig();
        dielCfg.frequencyHz = 3.0e8; // λ = 1 м
        dielCfg.grid.ny = 384;
        dielCfg.grid.nz = 288;
        dielCfg.grid.dy = 0.1;
        dielCfg.grid.dz = 0.1;
        dielCfg.xMax = 3.0;
        dielCfg.dx = 1.0;
        dielCfg.pmlWidth = 16;
        dielCfg.antenna.height = 8.0;
        dielCfg.antenna.elevationDeg = 0.0;
        dielCfg.antenna.beamWidthYDeg = 12.0;
        dielCfg.antenna.beamWidthZDeg = 12.0;
        dielCfg.sliceRanges = {3.0};
        dielCfg.sorMaxIter = 60;
        dielCfg.sorTol = 1.0e-3;
        // Отключаем авто-уточнение сетки внутри объекта, чтобы шаг шёл по
        // базовой смешанной сетке 384 × 288 и диэлектрик считался MgWorkspace.
        dielCfg.maxCells = static_cast<long long>(dielCfg.grid.ny) * dielCfg.grid.nz;
        dielCfg.object.enabled = true;
        dielCfg.object.shape = ObjectShape::Box;
        dielCfg.object.centerX = 1.5;
        dielCfg.object.centerY = 0.0;
        dielCfg.object.baseZ = 6.0;
        dielCfg.object.sizeX = 0.4;
        dielCfg.object.sizeY = 4.0;
        dielCfg.object.sizeZ = 4.0;
        dielCfg.object.opaque = false;
        dielCfg.object.epsR = 1.5;
        dielCfg.object.sigma = 0.001;
        dielCfg.object.reflectionPasses = 1;
        const SolverResult dielRes = PweSolver().run(dielCfg);
        bool dielFinite = dielRes.ok && dielRes.slices.size() == 1;
        if (dielFinite) {
            for (double v : dielRes.slices[0].values)
                dielFinite = dielFinite && std::isfinite(v);
        }
        check(dielFinite, "Решатель: диэлектрик (Multigrid) на сетке 384 × 288 (2^k · 3^l)",
              dielRes.error);

        // Спектральный перенос поля между смешанными сетками (база и
        // автоуточнение ×2) должен сохранять постоянное поле.
        std::vector<Complex> baseField(static_cast<size_t>(192) * 144, Complex(1.0, -0.5));
        std::vector<Complex> upField;
        std::vector<Complex> backField;
        detail::resampleGridField(baseField, 192, 144, upField, 384, 288, 2);
        detail::resampleGridField(upField, 384, 288, backField, 192, 144, 2);
        double resampleErr = 0.0;
        if (backField.size() == baseField.size()) {
            for (size_t i = 0; i < baseField.size(); ++i)
                resampleErr = std::max(resampleErr, std::abs(backField[i] - baseField[i]));
        } else {
            resampleErr = 1.0e30;
        }
        check(upField.size() == static_cast<size_t>(384) * 288 && resampleErr < 1.0e-9,
              "Перенос поля между смешанными сетками 192×144 и 384×288",
              "макс ошибка " + std::to_string(resampleErr));
    }
}

void runTerrainAndMarching()
{
    // ------------------------------------------------------------------
    // 2b. Производные рельефа h(x, y): аналитика против конечных разностей
    // ------------------------------------------------------------------
    {
        auto relClose = [](double a, double b, double tol) {
            return std::abs(a - b) <= tol * std::max(1.0, std::max(std::abs(a), std::abs(b)));
        };

        struct Case {
            const char* name;
            TerrainConfig cfg;
            double x;
            double y;
        };

        std::vector<Case> cases;

        {
            TerrainConfig c;
            c.kind = TerrainKind::GaussianBump;
            c.amplitude = 15.0;
            c.hillCenterX = 20.0;
            c.hillCenterY = 5.0;
            c.hillWidthX = 15.0;
            c.hillWidth = 8.0;
            cases.push_back({"GaussianBump", c, 30.0, 10.0});
        }
        {
            // Пирамида: точка на грани вдоль X, вдали от рёбер и вершины.
            TerrainConfig c;
            c.kind = TerrainKind::Pyramid;
            c.amplitude = 10.0;
            c.hillCenterX = 20.0;
            c.hillCenterY = 5.0;
            c.hillWidthX = 15.0;
            c.hillWidth = 8.0;
            cases.push_back({"Pyramid", c, 30.0, 10.0});
        }
        {
            // Усечённая пирамида: точка на грани вдоль X, вдали от рёбер и
            // площадки. Наклон A/(bx·(1−t)) = 10/(15·0.5).
            TerrainConfig c;
            c.kind = TerrainKind::Pyramid;
            c.amplitude = 10.0;
            c.hillCenterX = 20.0;
            c.hillCenterY = 5.0;
            c.hillWidthX = 15.0;
            c.hillWidth = 8.0;
            c.pyramidTopFraction = 0.5;
            cases.push_back({"Pyramid truncated", c, 30.0, 10.0});
        }
        {
            TerrainConfig c;
            c.kind = TerrainKind::RidgeAngle;
            c.amplitude = 12.0;
            c.hillCenterX = 0.0;
            c.hillCenterY = 0.0;
            c.hillWidth = 5.0;
            c.ridgeAngleDeg = 25.0;
            cases.push_back({"RidgeAngle", c, 30.0, 12.0});
        }
        {
            TerrainConfig c;
            c.kind = TerrainKind::Sinusoid2D;
            c.amplitude = 6.0;
            c.periodX = 80.0;
            c.period = 60.0;
            cases.push_back({"Sinusoid2D", c, 17.0, 23.0});
        }
        {
            // Та же синусоида со сдвигом фаз: производные не меняются,
            // меняется только положение гребней.
            TerrainConfig c;
            c.kind = TerrainKind::Sinusoid2D;
            c.amplitude = 6.0;
            c.periodX = 80.0;
            c.period = 60.0;
            c.phaseXDeg = 90.0;
            c.phaseYDeg = -135.0;
            cases.push_back({"Sinusoid2D phased", c, 17.0, 23.0});
        }
        {
            TerrainConfig c;
            c.kind = TerrainKind::Plane;
            c.amplitude = 20.0;
            c.slopeX = 0.1;
            c.slopeY = -0.05;
            cases.push_back({"Plane", c, 30.0, 10.0});
        }
        {
            // Шероховатость — сумма одномерных гармоник по Y.
            TerrainConfig c;
            c.kind = TerrainKind::Rough;
            c.amplitude = 8.0;
            c.period = 40.0;
            c.roughModes = 4;
            cases.push_back({"Rough", c, 30.0, 10.0});
        }
        {
            // Морское волнение — сумма направленных компонент в секторе.
            TerrainConfig c;
            c.kind = TerrainKind::Sea;
            c.amplitude = 3.0;
            c.period = 50.0;
            c.seaDirectionDeg = 25.0;
            c.seaSpreadDeg = 30.0;
            c.seaModes = 4;
            cases.push_back({"Sea", c, 30.0, 10.0});
        }
        {
            // Клин — трапеция: точка на середине склона.
            TerrainConfig c;
            c.kind = TerrainKind::Wedge;
            c.amplitude = 10.0;
            c.hillCenterY = 0.0;
            c.wedgeBaseHalf = 20.0;
            c.wedgeTopHalf = 5.0;
            cases.push_back({"Wedge", c, 30.0, 12.0});
        }
        {
            // Повёрнутый клин: ось под 25° к трассе, точка на середине склона.
            TerrainConfig c;
            c.kind = TerrainKind::Wedge;
            c.amplitude = 10.0;
            c.hillCenterX = 0.0;
            c.hillCenterY = 0.0;
            c.wedgeBaseHalf = 20.0;
            c.wedgeTopHalf = 5.0;
            c.wedgeAngleDeg = 25.0;
            const double a = 25.0 * 3.14159265358979323846 / 180.0;
            const double x = 3.0;
            const double y = (10.0 + x * std::sin(a)) / std::cos(a);
            cases.push_back({"Wedge 25°", c, x, y});
        }

        bool allOk = true;
        const double e = 1.0e-3;
        for (const Case& tc : cases) {
            const TerrainSample s = sampleTerrain(tc.cfg, tc.x, tc.y);
            const double hxp = sampleTerrain(tc.cfg, tc.x + e, tc.y).h;
            const double hxm = sampleTerrain(tc.cfg, tc.x - e, tc.y).h;
            const double hyp = sampleTerrain(tc.cfg, tc.x, tc.y + e).h;
            const double hym = sampleTerrain(tc.cfg, tc.x, tc.y - e).h;

            const double hx = (hxp - hxm) / (2.0 * e);
            const double hy = (hyp - hym) / (2.0 * e);
            const double hxx = (hxp - 2.0 * s.h + hxm) / (e * e);
            const double hyy = (hyp - 2.0 * s.h + hym) / (e * e);
            const double hxy = (sampleTerrain(tc.cfg, tc.x + e, tc.y + e).h -
                                sampleTerrain(tc.cfg, tc.x + e, tc.y - e).h -
                                sampleTerrain(tc.cfg, tc.x - e, tc.y + e).h +
                                sampleTerrain(tc.cfg, tc.x - e, tc.y - e).h) /
                               (4.0 * e * e);

            const bool ok = relClose(s.hx, hx, 1.0e-4) && relClose(s.hy, hy, 1.0e-4) &&
                            relClose(s.hxx, hxx, 1.0e-3) && relClose(s.hyy, hyy, 1.0e-3) &&
                            relClose(s.hxy, hxy, 1.0e-3);
            allOk = allOk && ok;
            if (!ok) {
                std::cout << "  " << tc.name << ": hx " << s.hx << " vs " << hx << ", hy " << s.hy
                          << " vs " << hy << ", hxx " << s.hxx << " vs " << hxx << ", hyy " << s.hyy
                          << " vs " << hyy << ", hxy " << s.hxy << " vs " << hxy << '\n';
            }
        }
        check(allOk, "Рельеф h(x,y): производные совпадают с конечными разностями");

        // Скругление кромок клина и пирамиды: профиль должен быть C¹ —
        // аналитические hx/hy по обе стороны кромки совпадают. У острого
        // клина/пирамиды на кромке скачок производной, у скруглённого его нет.
        {
            auto jumpY = [](const TerrainConfig& c, double x0, double y0, double eps) {
                return std::abs(sampleTerrain(c, x0, y0 - eps).hy -
                                sampleTerrain(c, x0, y0 + eps).hy);
            };
            auto jumpX = [](const TerrainConfig& c, double x0, double y0, double eps) {
                return std::abs(sampleTerrain(c, x0 - eps, y0).hx -
                                sampleTerrain(c, x0 + eps, y0).hx);
            };

            TerrainConfig sharpW;
            sharpW.kind = TerrainKind::Wedge;
            sharpW.amplitude = 10.0;
            sharpW.hillCenterY = 0.0;
            sharpW.wedgeBaseHalf = 20.0;
            sharpW.wedgeTopHalf = 0.0;
            TerrainConfig roundW = sharpW;
            roundW.roundRadius = 2.0;

            const double eps = 1.0e-4;
            const double jumpWSharp = jumpY(sharpW, 0.0, 20.0, eps);
            const double jumpWRound = jumpY(roundW, 0.0, 20.0, eps);
            check(jumpWSharp > 0.3 && jumpWRound < 0.01,
                  "Wedge: скругление убирает скачок наклона у подошвы",
                  "скачок " + std::to_string(jumpWSharp) + " → " + std::to_string(jumpWRound));

            TerrainConfig sharpP;
            sharpP.kind = TerrainKind::Pyramid;
            sharpP.amplitude = 10.0;
            sharpP.hillCenterX = 20.0;
            sharpP.hillCenterY = 0.0;
            sharpP.hillWidthX = 15.0;
            sharpP.hillWidth = 15.0;
            TerrainConfig roundP = sharpP;
            roundP.roundRadius = 2.0;

            // Остриё: наклон меняет знак; у скруглённой пирамиды переход
            // гладкий.
            const double jumpPSharp = jumpX(sharpP, 20.0, 0.0, eps);
            const double jumpPRound = jumpX(roundP, 20.0, 0.0, eps);
            check(jumpPSharp > 0.5 && jumpPRound < 0.02,
                  "Pyramid: скругление убирает скачок наклона у вершины",
                  "скачок " + std::to_string(jumpPSharp) + " → " + std::to_string(jumpPRound));

            // Вне кромок скругление не меняет высоту: на середине грани
            // гладкая и острая пирамиды совпадают.
            const double xMid = 20.0 + 0.5 * 15.0;
            const double hSharp = sampleTerrain(sharpP, xMid, 0.0).h;
            const double hRound = sampleTerrain(roundP, xMid, 0.0).h;
            check(std::abs(hSharp - hRound) < 0.05,
                  "Pyramid: скругление не меняет высоту вдали от кромок",
                  "h " + std::to_string(hSharp) + " vs " + std::to_string(hRound));
        }

        // Стыки дуг с горизонталями и гранями: профиль обязан быть C¹.
        // Ошибка в геометрии касания проявляется по-разному — забытое
        // слагаемое k·t у узкой вершины даёт скачок высоты, неверная точка
        // касания — скачок наклона. Проверяем три режима вершины (остриё
        // t = 0, узкая площадка 0 < t < r·tan(θ/2), широкая t > r·tan(θ/2))
        // на нескольких радиусах, а затем сплошным сканом профиля: нигде
        // приращение высоты не должно превышать наклон грани.
        {
            // Радиус после ограничений roundedTrapezoid: по длине склона,
            // высоте и положению подошвы.
            const auto effectiveRadius = [](double A, double b, double t, double R) {
                const double run = b - t;
                const double k = A / run;
                const double theta = std::atan(k);
                const double tanHalf = std::tan(0.5 * theta);
                const double cosT = std::cos(theta);
                const double sinT = std::sin(theta);
                double r = R;
                r = std::min(r, 0.98 * run / (2.0 * tanHalf * cosT + 1.0e-12));
                r = std::min(r, 0.98 * b / (sinT + tanHalf * cosT + 1.0e-12));
                r = std::min(r, 0.98 * A);
                if (cosT < 1.0 - 1.0e-9)
                    r = std::min(r, 0.95 * A * cosT / (1.0 - cosT));
                return r;
            };
            // Точки стыка дуги с горизонтом вершины, со склоном у вершины и у
            // подошвы. Формулы те же, что в roundedTrapezoid.
            const auto junctions = [&](double A, double b, double t, double R) {
                const double k = A / (b - t);
                const double theta = std::atan(k);
                const double tanHalf = std::tan(0.5 * theta);
                const double cosT = std::cos(theta);
                const double sinT = std::sin(theta);
                const double r = effectiveRadius(A, b, t, R);
                std::vector<double> d;
                if (t < r * tanHalf) {
                    // Дуги вершины слились: один стык со склоном.
                    d.push_back(r * sinT);
                } else {
                    d.push_back(t - r * tanHalf);
                    d.push_back(t + r * tanHalf * cosT);
                }
                d.push_back(b - r * tanHalf * cosT);
                d.push_back(b + r * tanHalf);
                return d;
            };

            const double eps = 1.0e-5;
            // Скачок наклона при ε и ε/20: у C¹-функции меньший шаг даёт
            // почти в 20 раз меньшее расхождение, у разрыва производной —
            // такое же. Возвращает скачок при ε, меньший пишет в small.
            const auto slopeJump = [&](const TerrainConfig& c, double x, double y, bool alongX,
                                       double& small) {
                const auto slopeAt = [&](double s) {
                    return alongX ? sampleTerrain(c, x + s, y).hx : sampleTerrain(c, x, y + s).hy;
                };
                const double big = std::abs(slopeAt(-eps) - slopeAt(eps));
                small = std::abs(slopeAt(-eps / 20.0) - slopeAt(eps / 20.0));
                return big;
            };

            // --- Клин: профиль вдоль Y задан точно (u = y − cy). ---
            struct WedgeCase {
                const char* name;
                double topHalf;
                double radius;
            };
            const WedgeCase wedges[] = {{"остриё (t = 0)", 0.0, 1.0},
                                        {"узкая вершина (0 < t < r·tan θ/2)", 0.1, 1.0},
                                        {"широкая вершина (t > r·tan θ/2)", 5.0, 1.0},
                                        {"широкая вершина, R = 3", 5.0, 3.0}};
            for (const WedgeCase& wc : wedges) {
                TerrainConfig cfg;
                cfg.kind = TerrainKind::Wedge;
                cfg.amplitude = 10.0;
                cfg.hillCenterY = 0.0;
                cfg.wedgeBaseHalf = 20.0;
                cfg.wedgeTopHalf = wc.topHalf;
                cfg.roundRadius = wc.radius;

                bool ok = true;
                std::string worst;
                for (const double d : junctions(cfg.amplitude, cfg.wedgeBaseHalf, cfg.wedgeTopHalf,
                                                cfg.roundRadius)) {
                    const double hJump = std::abs(sampleTerrain(cfg, 0.0, d + eps).h -
                                                  sampleTerrain(cfg, 0.0, d - eps).h);
                    double small = 0.0;
                    const double big = slopeJump(cfg, 0.0, d, false, small);
                    if (!(hJump <= 1.0e-4 && small <= 0.25 * big + 1.0e-10)) {
                        ok = false;
                        worst = "d=" + std::to_string(d) + ": Δh=" + std::to_string(hJump) +
                                ", Δhy " + std::to_string(big) + " → " + std::to_string(small);
                    }
                }
                check(ok, std::string("Wedge: C¹ на стыках дуг, ") + wc.name, worst);

                // Сплошной скан через все стыки: max|Δh| ≤ k·Δy.
                const double span = cfg.wedgeBaseHalf + 3.0;
                const int n = 20000;
                const double step = 2.0 * span / n;
                const double kmax = cfg.amplitude / (cfg.wedgeBaseHalf - cfg.wedgeTopHalf);
                double prev = sampleTerrain(cfg, 0.0, -span).h;
                double maxStep = 0.0;
                for (int i = 1; i <= n; ++i) {
                    const double y = -span + step * i;
                    const double h = sampleTerrain(cfg, 0.0, y).h;
                    maxStep = std::max(maxStep, std::abs(h - prev));
                    prev = h;
                }
                check(maxStep <= kmax * step * (1.0 + 1.0e-9) + 1.0e-9,
                      std::string("Wedge: без скачков высоты, ") + wc.name,
                      "Δh=" + std::to_string(maxStep) + " при k·Δy=" + std::to_string(kmax * step));
            }

            // --- Пирамида: профиль идёт по u = max(|x|/bx, |y|/by). ---
            struct PyCase {
                const char* name;
                double topFraction;
                double radius;
                double yOffset; // линия скана в долях by — вдали от вершины
                bool exactJunctions; // стыки вне полосы сглаживания рёбер
            };
            const PyCase pyramids[] = {{"трапеция", 0.5, 2.0, 0.1, true},
                                       {"узкая площадка", 0.2, 1.0, 0.02, true},
                                       {"слившиеся дуги", 0.05, 2.0, 0.05, false}};
            for (const PyCase& pc : pyramids) {
                TerrainConfig cfg;
                cfg.kind = TerrainKind::Pyramid;
                cfg.amplitude = 10.0;
                cfg.hillCenterX = 20.0;
                cfg.hillCenterY = 0.0;
                cfg.hillWidthX = 15.0;
                cfg.hillWidth = 15.0;
                cfg.pyramidTopFraction = pc.topFraction;
                cfg.roundRadius = pc.radius;

                const double scale = 0.5 * (cfg.hillWidthX + cfg.hillWidth);
                const double t = std::clamp(cfg.pyramidTopFraction, 0.0, 0.95);
                const double y = cfg.hillCenterY + cfg.hillWidth * pc.yOffset;

                if (pc.exactJunctions) {
                    bool ok = true;
                    std::string worst;
                    // В u-единицах пирамиды база равна 1, радиус — R/scale.
                    for (const double d :
                         junctions(cfg.amplitude, 1.0, t, cfg.roundRadius / scale)) {
                        const double x = cfg.hillCenterX + cfg.hillWidthX * d;
                        const double hJump = std::abs(sampleTerrain(cfg, x + eps, y).h -
                                                      sampleTerrain(cfg, x - eps, y).h);
                        double small = 0.0;
                        const double big = slopeJump(cfg, x, y, true, small);
                        if (!(hJump <= 1.0e-4 && small <= 0.25 * big + 1.0e-10)) {
                            ok = false;
                            worst = "d=" + std::to_string(d) + ": Δh=" + std::to_string(hJump) +
                                    ", Δhx " + std::to_string(big) + " → " + std::to_string(small);
                        }
                    }
                    check(ok, std::string("Pyramid: C¹ на стыках дуг, ") + pc.name, worst);
                }

                // Сплошной скан вдоль X: мягкий максимум рёбер не добавляет
                // наклона сверх грани, поэтому max|Δh| ≤ k·Δx.
                const double spanX = cfg.hillWidthX * 1.6;
                const int n = 20000;
                const double step = spanX / n;
                const double kmax = cfg.amplitude / (cfg.hillWidthX * (1.0 - t));
                double prev = sampleTerrain(cfg, cfg.hillCenterX, y).h;
                double maxStep = 0.0;
                for (int i = 1; i <= n; ++i) {
                    const double x = cfg.hillCenterX + step * i;
                    const double h = sampleTerrain(cfg, x, y).h;
                    maxStep = std::max(maxStep, std::abs(h - prev));
                    prev = h;
                }
                check(maxStep <= kmax * step * (1.0 + 1.0e-9) + 1.0e-9,
                      std::string("Pyramid: без скачков высоты, ") + pc.name,
                      "Δh=" + std::to_string(maxStep) + " при k·Δx=" + std::to_string(kmax * step));
            }
        }

        // Фазы синусоиды 2D сдвигают рябь вдоль своей оси, не меняя период:
        // φx = 90° ставит в x = 0 максимум sin (Sx = 1), φy = −90° — ноль
        // (Sy = 0, h = 0).
        {
            TerrainConfig c;
            c.kind = TerrainKind::Sinusoid2D;
            c.amplitude = 8.0;
            c.periodX = 80.0;
            c.period = 60.0;
            c.phaseXDeg = 90.0;
            const TerrainSample peak = sampleTerrain(c, 0.0, 0.0);
            c.phaseYDeg = -90.0;
            const TerrainSample zero = sampleTerrain(c, 0.0, 0.0);
            check(std::abs(peak.h - 4.0) < 1.0e-12 && std::abs(peak.hx) < 1.0e-9 && zero.h == 0.0,
                  "Синусоида 2D: фазы сдвигают рябь по X и Y",
                  "h " + std::to_string(peak.h) + " → " + std::to_string(zero.h));
        }

        // Рельеф из файла: строки сетки — снизу вверх, интерполяция
        // билинейная, за пределами — постоянное продолжение края.
        {
            auto field = std::make_shared<HeightField>();
            field->nx = 3;
            field->ny = 2;
            field->x0 = 0.0;
            field->y0 = -1.0;
            field->dx = 1.0;
            field->dy = 2.0;
            field->h = {0.0, 1.0, 2.0, 10.0, 11.0, 12.0};
            field->maxHeight = 12.0;

            TerrainConfig file;
            file.kind = TerrainKind::HeightFile;
            file.heightField = field;

            const TerrainSample mid = sampleTerrain(file, 0.5, 0.0);
            check(std::abs(mid.h - 5.5) < 1.0e-12 && std::abs(mid.hx - 1.0) < 1.0e-12 &&
                      std::abs(mid.hy - 5.0) < 1.0e-12 && mid.hxx == 0.0 && mid.hyy == 0.0 &&
                      mid.hxy == 0.0,
                  "HeightFile: билинейная интерполяция и наклоны",
                  "h " + std::to_string(mid.h) + ", hx " + std::to_string(mid.hx) + ", hy " +
                      std::to_string(mid.hy));

            const TerrainSample corner = sampleTerrain(file, -5.0, -5.0);
            const TerrainSample farCorner = sampleTerrain(file, 100.0, 100.0);
            check(corner.h == 0.0 && corner.hx == 0.0 && corner.hy == 0.0 && farCorner.h == 12.0 &&
                      farCorner.hx == 0.0 && farCorner.hy == 0.0,
                  "HeightFile: за пределами сетки высота продолжается краем");

            TerrainConfig empty;
            empty.kind = TerrainKind::HeightFile;
            check(sampleTerrain(empty, 0.0, 0.0).h == 0.0,
                  "HeightFile без данных: ровная земля вместо падения");
        }

        TerrainConfig hill;
        hill.kind = TerrainKind::GaussianHill;
        hill.amplitude = 15.0;
        hill.hillCenterY = 6.0;
        hill.hillWidth = 2.5;
        const TerrainSample h1 = sampleTerrain(hill, 10.0, 8.0);
        const TerrainSample h2 = sampleTerrain(hill, 100.0, 8.0);
        check(h1.hx == 0.0 && h1.hxx == 0.0 && h1.hxy == 0.0 && std::abs(h1.h - h2.h) < 1.0e-12,
              "GaussianHill: h не зависит от x");

        // «Шероховатый» — тоже двумерный рельеф (гребни вдоль трассы), но из
        // набора гармоник: проверяем и отсутствие зависимости от x, и то, что
        // веса гармоник нормированы (h остаётся в [0, A]).
        TerrainConfig rough;
        rough.kind = TerrainKind::Rough;
        rough.amplitude = 8.0;
        rough.period = 40.0;
        rough.roughModes = 5;

        bool roughX = true;
        double roughMin = 1.0e300;
        double roughMax = -1.0e300;
        for (int i = 0; i <= 800; ++i) {
            const double y = -20.0 + 0.05 * i;
            const TerrainSample a = sampleTerrain(rough, 0.0, y);
            const TerrainSample b = sampleTerrain(rough, 123.0, y);
            roughX = roughX && std::abs(a.h - b.h) < 1.0e-12 && a.hx == 0.0 && a.hxx == 0.0 &&
                     a.hxy == 0.0;
            roughMin = std::min(roughMin, a.h);
            roughMax = std::max(roughMax, a.h);
        }
        check(roughX, "Rough: h не зависит от x (гребни вдоль трассы)");
        check(roughMin > -1.0e-12 && roughMax <= rough.amplitude + 1.0e-12,
              "Rough: 0 <= h <= A (веса гармоник нормированы)",
              "h_min " + std::to_string(roughMin) + ", h_max " + std::to_string(roughMax) +
                  " при A " + std::to_string(rough.amplitude));

        // «Морская поверхность»: направленное волнение. Проверяем границы
        // высоты (сумма компонент нормирована), а также два вырожденных
        // случая: одна компонента без разброса — обычная бегущая волна
        // вдоль выбранного направления.
        TerrainConfig sea;
        sea.kind = TerrainKind::Sea;
        sea.amplitude = 4.0;
        sea.period = 30.0;
        sea.seaDirectionDeg = 20.0;
        sea.seaSpreadDeg = 25.0;
        sea.seaModes = 5;

        double seaMin = 1.0e300;
        double seaMax = -1.0e300;
        double seaXDiff = 0.0;
        double seaYDiff = 0.0;
        for (int i = 0; i <= 120; ++i) {
            const double x = 1.5 * i;
            for (int j = 0; j <= 60; ++j) {
                const double y = -12.0 + 0.4 * j;
                const TerrainSample s = sampleTerrain(sea, x, y);
                seaMin = std::min(seaMin, s.h);
                seaMax = std::max(seaMax, s.h);
            }
            seaXDiff = std::max(seaXDiff, std::abs(sampleTerrain(sea, x, 0.0).h -
                                                   sampleTerrain(sea, x + 0.5, 0.0).h));
            seaYDiff = std::max(seaYDiff, std::abs(sampleTerrain(sea, 20.0, -12.0 + 0.5 * i).h -
                                                   sampleTerrain(sea, 20.0, -11.5 + 0.5 * i).h));
        }
        check(seaMin >= -1.0e-12 && seaMax <= sea.amplitude + 1.0e-12,
              "Sea: 0 <= h <= A (веса компонент нормированы)",
              "h_min " + std::to_string(seaMin) + ", h_max " + std::to_string(seaMax) + " при A " +
                  std::to_string(sea.amplitude));
        check(seaXDiff > 1.0e-6 && seaYDiff > 1.0e-6, "Sea: волнение зависит и от x, и от y");

        TerrainConfig seaX;
        seaX.kind = TerrainKind::Sea;
        seaX.amplitude = 4.0;
        seaX.period = 20.0;
        seaX.seaDirectionDeg = 0.0;
        seaX.seaSpreadDeg = 0.0;
        seaX.seaModes = 1;
        const double kSea = 2.0 * 3.14159265358979323846 / seaX.period;
        const double phaseSea = 0.73;
        const double hAtZero = 0.5 * seaX.amplitude * (1.0 + std::sin(phaseSea));
        check(std::abs(sampleTerrain(seaX, 0.0, -7.0).h - sampleTerrain(seaX, 0.0, 11.0).h) <
                      1.0e-12 &&
                  std::abs(sampleTerrain(seaX, 0.0, 0.0).h - hAtZero) < 1.0e-12 &&
                  std::abs(sampleTerrain(seaX, 0.0, 0.0).hx -
                           0.5 * seaX.amplitude * kSea * std::cos(phaseSea)) < 1.0e-12,
              "Sea 0°: одна компонента без разброса — волна вдоль X");

        TerrainConfig seaY = seaX;
        seaY.seaDirectionDeg = 90.0;
        check(std::abs(sampleTerrain(seaY, 3.0, 0.0).h - sampleTerrain(seaY, 17.0, 0.0).h) <
                      1.0e-12 &&
                  std::abs(sampleTerrain(seaY, 3.0, 0.0).hy) > 1.0e-6,
              "Sea 90°: волна идёт вдоль Y, h не зависит от x");

        // «Клин» — трапеция: вершина A при |y−cy| ≤ top, линейные склоны
        // до нуля на |y−cy| = base.
        TerrainConfig wedge;
        wedge.kind = TerrainKind::Wedge;
        wedge.amplitude = 12.0;
        wedge.hillCenterY = 5.0;
        wedge.wedgeBaseHalf = 20.0;
        wedge.wedgeTopHalf = 4.0;

        check(std::abs(sampleTerrain(wedge, 0.0, 5.0).h - 12.0) < 1.0e-12 &&
                  std::abs(sampleTerrain(wedge, 77.0, 5.0).h - 12.0) < 1.0e-12,
              "Wedge: вершина на высоте A, h не зависит от x");
        check(std::abs(sampleTerrain(wedge, 0.0, 9.0).h - 12.0) < 1.0e-12 &&
                  std::abs(sampleTerrain(wedge, 0.0, 1.0).h - 12.0) < 1.0e-12,
              "Wedge: плоская вершина шириной 2·topHalf");
        check(std::abs(sampleTerrain(wedge, 0.0, 17.0).h - 6.0) < 1.0e-12 &&
                  std::abs(sampleTerrain(wedge, 0.0, 17.0).hy + 0.75) < 1.0e-12,
              "Wedge: середина склона — A/2, наклон A/(base−top)");
        check(sampleTerrain(wedge, 0.0, 25.0).h == 0.0 && sampleTerrain(wedge, 0.0, -15.0).h == 0.0,
              "Wedge: за подошвой h = 0");

        TerrainConfig stepWedge = wedge;
        stepWedge.wedgeTopHalf = 40.0; // больше основания — зажимается
        check(std::abs(sampleTerrain(stepWedge, 0.0, 24.5).h - 12.0) < 1.0e-12 &&
                  sampleTerrain(stepWedge, 0.0, 25.5).h == 0.0,
              "Wedge: topHalf > baseHalf даёт прямоугольный уступ");

        // Поворот на 90° ставит клин поперёк трассы: профиль идёт вдоль X,
        // h перестаёт зависеть от Y, а наклон появляется по X.
        TerrainConfig acrossWedge = wedge;
        acrossWedge.wedgeAngleDeg = 90.0;
        const TerrainSample across = sampleTerrain(acrossWedge, 5.0, 0.0);
        check(std::abs(across.h - 11.25) < 1.0e-12 && std::abs(across.hx + 0.75) < 1.0e-12 &&
                  std::abs(across.hy) < 1.0e-12 &&
                  std::abs(sampleTerrain(acrossWedge, 5.0, 40.0).h - across.h) < 1.0e-12,
              "Wedge 90°: клин повёрнут поперёк, h зависит от x");

        // «Пирамида»: прямоугольное основание 2·bx × 2·by, линейные грани,
        // вершина A над центром; вне основания h = 0.
        TerrainConfig pyr;
        pyr.kind = TerrainKind::Pyramid;
        pyr.amplitude = 9.0;
        pyr.hillCenterX = 40.0;
        pyr.hillCenterY = -5.0;
        pyr.hillWidthX = 20.0;
        pyr.hillWidth = 10.0;

        const TerrainSample pyrTop = sampleTerrain(pyr, 40.0, -5.0);
        check(std::abs(pyrTop.h - 9.0) < 1.0e-12 && std::abs(pyrTop.hx) < 1.0e-12 &&
                  std::abs(pyrTop.hy) < 1.0e-12,
              "Pyramid: вершина A над центром основания");

        const TerrainSample pyrFaceX = sampleTerrain(pyr, 50.0, -5.0);
        check(std::abs(pyrFaceX.h - 4.5) < 1.0e-12 &&
                  std::abs(pyrFaceX.hx + 9.0 / 20.0) < 1.0e-12 && std::abs(pyrFaceX.hy) < 1.0e-12,
              "Pyramid: грань вдоль X линейна, наклон A/bx");

        const TerrainSample pyrFaceY = sampleTerrain(pyr, 40.0, 0.0);
        check(std::abs(pyrFaceY.h - 4.5) < 1.0e-12 &&
                  std::abs(pyrFaceY.hy + 9.0 / 10.0) < 1.0e-12 && std::abs(pyrFaceY.hx) < 1.0e-12,
              "Pyramid: грань вдоль Y линейна, наклон A/by");

        check(sampleTerrain(pyr, 60.0, -5.0).h == 0.0 && sampleTerrain(pyr, 40.0, 5.0).h == 0.0 &&
                  sampleTerrain(pyr, 40.0, -16.0).h == 0.0,
              "Pyramid: вне основания h = 0");

        // Усечённая пирамида: срез параллелен основанию, поэтому площадка
        // остаётся на высоте A, а грани становятся круче в 1/(1 − t) раз.
        TerrainConfig pyrCut = pyr;
        pyrCut.pyramidTopFraction = 0.5;
        const TerrainSample cutTop = sampleTerrain(pyrCut, 45.0, -3.0);
        check(std::abs(cutTop.h - 9.0) < 1.0e-12 && std::abs(cutTop.hx) < 1.0e-12 &&
                  std::abs(cutTop.hy) < 1.0e-12,
              "Pyramid truncated: плоская площадка на высоте A");

        const TerrainSample cutFaceX = sampleTerrain(pyrCut, 55.0, -5.0);
        check(std::abs(cutFaceX.h - 4.5) < 1.0e-12 &&
                  std::abs(cutFaceX.hx + 9.0 / 10.0) < 1.0e-12 && std::abs(cutFaceX.hy) < 1.0e-12,
              "Pyramid truncated: наклон вдоль X равен A/(bx·(1−t))");

        const TerrainSample cutFaceY = sampleTerrain(pyrCut, 40.0, 2.5);
        check(std::abs(cutFaceY.h - 4.5) < 1.0e-12 && std::abs(cutFaceY.hy + 9.0 / 5.0) < 1.0e-12 &&
                  std::abs(cutFaceY.hx) < 1.0e-12,
              "Pyramid truncated: наклон вдоль Y равен A/(by·(1−t))");

        check(sampleTerrain(pyrCut, 65.0, -5.0).h == 0.0 &&
                  sampleTerrain(pyrCut, 40.0, 7.5).h == 0.0,
              "Pyramid truncated: вне основания h = 0");

        // «Гребень под углом»: d — расстояние по нормали к линии гребня,
        // поэтому профиль поперёк гребня одинаков при любом угле, включая ±90°.
        // Прежняя запись d = (y−cy) − tgθ (x−cx) давала полуширину w·cosθ:
        // при 89° она падала с 5 м до 0.09 м, и гребень вырождался в нитку.
        {
            const double angles[] = {0.0, 30.0, 45.0, 60.0, 80.0, 89.0, 90.0, -89.0, -90.0};
            bool crestOk = true;
            bool widthOk = true;
            double worstCrest = 0.0;
            double worstWidth = 0.0;

            for (double angle : angles) {
                TerrainConfig c;
                c.kind = TerrainKind::RidgeAngle;
                c.amplitude = 10.0;
                c.hillCenterX = 40.0;
                c.hillCenterY = 2.0;
                c.hillWidth = 5.0;
                c.ridgeAngleDeg = angle;

                const double a = angle * kPi / 180.0;
                const double ca = std::cos(a);
                const double sa = std::sin(a);
                // h в точке (along, across) в осях гребня: along — вдоль него,
                // across — по нормали.
                const auto at = [&](double along, double across) {
                    return sampleTerrain(c, c.hillCenterX + along * ca - across * sa,
                                         c.hillCenterY + along * sa + across * ca)
                        .h;
                };

                const double crest =
                    std::max(std::max(at(-60.0, 0.0), at(0.0, 0.0)), at(60.0, 0.0));
                worstCrest = std::max(worstCrest, std::abs(crest - c.amplitude));
                crestOk = crestOk && std::abs(crest - c.amplitude) < 1.0e-9;

                // На расстоянии w по нормали h = A/e при любом угле.
                const double expected = c.amplitude * std::exp(-1.0);
                const double plus = at(0.0, c.hillWidth);
                const double minus = at(0.0, -c.hillWidth);
                worstWidth = std::max(
                    worstWidth, std::max(std::abs(plus - expected), std::abs(minus - expected)));
                widthOk = widthOk && std::abs(plus - expected) < 1.0e-9 &&
                          std::abs(minus - expected) < 1.0e-9;
            }

            check(crestOk, "RidgeAngle: h = A на оси гребня при любом угле, включая ±90°",
                  "макс. отклонение " + std::to_string(worstCrest));
            check(widthOk, "RidgeAngle: полуширина по нормали не зависит от угла",
                  "макс. отклонение " + std::to_string(worstWidth));
        }
    }

    // ------------------------------------------------------------------
    // 2c. Поперечный гребень (угол 90°): крутой наклон вдоль трассы и шаг по X
    //
    // Гребень поперёк трассы — типовой сценарий «препятствие на пути». Наклон
    // h_x меняет знак на длине порядка шага по X, и при крупном шаге итерации
    // шага расходятся: поле начинает расти вдоль трассы вместо тени — вместо
    // −20 дБ за гребнем получалось +500 дБ (A = 10 м, w = 5 м, dx = 1 м).
    // Решатель дробит шаг только там, где не сходится. Проверяем: (а) шаг
    // действительно дробится, (б) номинальный шаг при этом сохраняется,
    // (в) результат совпадает с расчётом на половинном шаге, (г) за гребнем
    // тень, а не рост поля, (д) даже заведомо грубый dx = 4 м даёт тот же
    // ответ, а не мусор.
    // ------------------------------------------------------------------
    {
        auto transverseRidge = [](double dx) {
            SolverConfig cfg = baseConfig();
            cfg.grid.ny = 128;
            cfg.grid.nz = 128;
            cfg.xMax = 90.0;
            cfg.dx = dx;
            cfg.antenna.height = 10.0;
            cfg.antenna.elevationDeg = 0.0;
            cfg.antenna.beamWidthYDeg = 6.0;
            cfg.antenna.beamWidthZDeg = 4.0;
            cfg.terrain.kind = TerrainKind::RidgeAngle;
            cfg.terrain.amplitude = 10.0;
            cfg.terrain.hillCenterX = 45.0;
            cfg.terrain.hillCenterY = 0.0;
            cfg.terrain.hillWidth = 5.0;
            cfg.terrain.ridgeAngleDeg = 90.0;
            cfg.sliceRanges = {40.0, 45.0, 65.0};
            cfg.mode = DisplayMode::FieldDb;
            cfg.sorMaxIter = 100;

            PweSolver solver;
            return solver.run(cfg);
        };

        auto compareWith = [](const SolverResult& a, const SolverResult& b) {
            if (a.slices.size() != b.slices.size() || a.slices.empty())
                return -1.0;
            double worst = 0.0;
            for (size_t i = 0; i < a.slices.size(); ++i)
                worst = std::max(worst,
                                 std::abs(a.slices[i].fieldExcessDb - b.slices[i].fieldExcessDb));
            return worst;
        };

        const SolverResult coarse = transverseRidge(1.0);
        const SolverResult fine = transverseRidge(0.5);

        check(coarse.ok, "Поперечный гребень, dx = 1 м: расчёт завершён", coarse.error);
        check(coarse.refinedSteps > 0 && coarse.minDx < 0.75,
              "Поперечный гребень, dx = 1 м: шаг дроблён там, где не сходится",
              "дроблений " + std::to_string(coarse.refinedSteps) + ", мелкий шаг " +
                  std::to_string(coarse.minDx) + " м");
        check(std::abs(coarse.effectiveDx - 1.0) < 1.0e-12,
              "Поперечный гребень: номинальный шаг по X сохранён",
              "номинальный шаг " + std::to_string(coarse.effectiveDx) + " м");

        const double diffFine = compareWith(coarse, fine);
        check(diffFine >= 0.0 && diffFine < 0.5,
              "Поперечный гребень: дроблённый шаг даёт тот же результат, что dx/2",
              "макс. расхождение " + std::to_string(diffFine) + " дБ");

        double maxExcess = -1.0e300;
        double behind = -1.0e300;
        for (const FieldSlice& s : coarse.slices) {
            maxExcess = std::max(maxExcess, s.fieldExcessDb);
            if (s.x > 50.0)
                behind = std::max(behind, s.fieldExcessDb);
        }
        check(maxExcess < 6.0 && behind < 0.0,
              "Поперечный гребень: за препятствием тень, а не рост поля",
              "макс. превышение " + std::to_string(maxExcess) + " дБ, за гребнем " +
                  std::to_string(behind) + " дБ");

        // dx = 4 м: задача решается, но только за счёт дробления шага —
        // мусора в срезах быть не должно.
        const SolverResult rough = transverseRidge(4.0);
        const double diffRough = compareWith(rough, fine);
        check(rough.ok && rough.minDx <= 1.0 && diffRough >= 0.0 && diffRough < 1.0,
              "Поперечный гребень, dx = 4 м: дроблённый шаг спасает результат",
              "мелкий шаг " + std::to_string(rough.minDx) + " м, расхождение с dx/2 " +
                  std::to_string(diffRough) + " дБ");
    }

    // ------------------------------------------------------------------
    // 2d. Срез стоит ровно на заданной дальности при любом шаге по X
    //
    // Шаг марша не обязан делить дальность среза нацело (dx = 0.7 м,
    // срез 41.3 м). Поле на срезе — линейная интерполяция между двумя
    // соседними шагами, поэтому подпись «x = 41.3 м» соответствует
    // посчитанному полю, а не первому узлу за целью.
    // ------------------------------------------------------------------
    {
        auto sliceRun = [](double dx) {
            SolverConfig cfg = baseConfig();
            cfg.grid.ny = 64;
            cfg.grid.nz = 64;
            cfg.xMax = 180.0;
            cfg.dx = dx;
            cfg.mode = DisplayMode::FieldDb;
            cfg.terrain.kind = TerrainKind::Flat;
            cfg.sliceRanges = {41.3, 179.4};

            PweSolver solver;
            return solver.run(cfg);
        };

        const SolverResult coarse = sliceRun(0.7);
        const SolverResult finer = sliceRun(0.35);

        double worstX = 0.0;
        double worstDb = 0.0;
        bool positionsOk =
            coarse.ok && coarse.slices.size() == 2 && finer.slices.size() == coarse.slices.size();
        if (positionsOk) {
            for (size_t i = 0; i < coarse.slices.size(); ++i) {
                worstX = std::max(worstX, std::abs(coarse.slices[i].x - finer.slices[i].x));
                worstDb =
                    std::max(worstDb, std::abs(coarse.slices[i].maxDb - finer.slices[i].maxDb));
            }
        }
        check(positionsOk && worstX < 1.0e-9, "Срезы: точная дальность при шаге, не кратном срезу",
              "макс. отклонение " + std::to_string(worstX) + " м");
        check(positionsOk && worstDb < 0.7, "Срезы: интерполяция не искажает поле",
              "расхождение с вдвое меньшим шагом " + std::to_string(worstDb) + " дБ");
    }

    // ------------------------------------------------------------------
    // 3. Наклон луча: максимум поля должен подниматься по X
    // ------------------------------------------------------------------
    {
        const bool full = fullTestsEnabled();
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = full ? 256 : 64;
        cfg.grid.nz = full ? 512 : 256; // до 51 м по высоте
        cfg.grid.dz = full ? 0.10 : 0.20;
        cfg.antenna.height = 20.0;
        cfg.antenna.elevationDeg = 10.0;
        cfg.antenna.beamWidthYDeg = 2.0;
        cfg.antenna.beamWidthZDeg = 2.0;
        cfg.terrain.kind = TerrainKind::Flat;
        cfg.xMax = full ? 100.0 : 80.0;
        cfg.dx = 1.0;
        cfg.sliceRanges = {cfg.xMax};
        cfg.mode = DisplayMode::FieldDb;
        cfg.sorMaxIter = 60;

        PweSolver solver;
        const SolverResult result = solver.run(cfg);
        check(result.ok, "Наклонный луч: расчёт завершён", result.error);
        if (result.ok && !result.slices.empty()) {
            const FieldSlice& slice = result.slices.back();
            const Peak peak = findPeak(slice);
            const double y = slice.yMin + peak.j * slice.dy;
            const double z = slice.zMin + peak.m * slice.dz;
            const double expectedZ = cfg.antenna.height + cfg.xMax * std::tan(10.0 * kPi / 180.0);

            check(std::abs(z - expectedZ) < 3.0, "Наклонный луч: положение максимума",
                  "z = " + std::to_string(z) + " м, ожидалось " + std::to_string(expectedZ) + " м");
            check(std::abs(y) < 1.5, "Наклонный луч: максимум по центру Y",
                  "y = " + std::to_string(y) + " м");
        }
    }

    // ------------------------------------------------------------------
    // 4. Свободное поле: F ≈ 0 дБ по всему лучу и не зависит от ДН
    // ------------------------------------------------------------------
    {
        const FreeFieldF narrow = freeFieldF(2.0);
        check(narrow.ok, "Свободное поле: расчёт завершён", narrow.error);
        check(std::abs(narrow.peakF) < 3.0, "Свободное поле: F в максимуме пучка",
              "F = " + std::to_string(narrow.peakF) + " дБ");
        check(narrow.foundZ && std::abs(narrow.edgeZF) < 3.0,
              "Свободное поле: F на краю луча по Z′",
              "F = " + std::to_string(narrow.edgeZF) + " дБ");
        check(narrow.foundY && std::abs(narrow.edgeYF) < 3.0, "Свободное поле: F на краю луча по Y",
              "F = " + std::to_string(narrow.edgeYF) + " дБ");

        // Главное свойство множителя ослабления: ДН в числителе и в
        // опорном поле — общий множитель, поэтому ширина луча не должна
        // проявляться в F. Проверяем на луче вчетверо шире.
        const FreeFieldF wide = freeFieldF(8.0);
        check(wide.ok, "Свободное поле (8°): расчёт завершён", wide.error);
        check(std::abs(wide.peakF) < 3.0 && std::abs(wide.peakF - narrow.peakF) < 1.0,
              "Свободное поле: F не зависит от ширины ДН",
              "2°: F = " + std::to_string(narrow.peakF) +
                  " дБ, 8°: F = " + std::to_string(wide.peakF) + " дБ");
    }

    // ------------------------------------------------------------------
    // 4. Опорное поле на длинной трассе: БПФ не должно «заворачивать» луч.
    //
    // Опорное поле считается аналитически через обратное БПФ, а БПФ
    // периодично. На 180 м луч шириной 4–6° уже шире области 25.6 м, и без
    // запаса его периодические копии складываются с основным лучом: в
    // опорном поле появляются полосы с периодом λ·x/L ≈ 2 м и амплитудой до
    // ±10 дБ. В F это давало +20…+30 дБ над лучом и у нижней границы, хотя
    // поле там свободное. Опорное поле строится на сетке вдвое больше по
    // каждой оси, поэтому проверяем гладкость F над лучом: при плоской земле
    // там должно быть ≈ 0 дБ.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg;
        cfg.grid.ny = 128;
        cfg.grid.nz = 128;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.2;
        cfg.frequencyHz = 1000.0e6;
        cfg.xMax = 180.0;
        cfg.dx = 2.0;
        cfg.sliceRanges = {180.0};
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 6.0;
        cfg.antenna.beamWidthZDeg = 4.0;
        cfg.terrain.kind = TerrainKind::Flat;
        cfg.pmlWidth = 16;
        cfg.autoPml = true;
        cfg.pmlTargetDb = -60.0;
        cfg.sorMaxIter = 60;
        cfg.spectralSlope = true;
        cfg.mode = DisplayMode::AttenuationDb;

        const SolverResult res = PweSolver().run(cfg);
        check(res.ok, "Длинная трасса: расчёт завершён", res.error);
        if (res.ok && !res.slices.empty()) {
            const FieldSlice& s = res.slices.back();
            double fMin = 1.0e300;
            double fMax = -1.0e300;
            int cells = 0;
            for (int j = 0; j < s.ny; ++j) {
                const double y = s.yMin + j * s.dy;
                if (std::abs(y) > 6.0)
                    continue;
                for (int m = 0; m < s.nz; ++m) {
                    const double z = s.zMin + m * s.dz;
                    if (z < 16.0 || z > 20.0)
                        continue;
                    const size_t i = static_cast<size_t>(j) * s.nz + m;
                    const double ref = s.refDb[i];
                    if (!(ref > -1.0e29) || ref < s.refMaxDb - 20.0)
                        continue;
                    const double f = s.values[i] - ref;
                    fMin = std::min(fMin, f);
                    fMax = std::max(fMax, f);
                    ++cells;
                }
            }
            check(cells > 100, "Длинная трасса: есть ячейки над лучом",
                  "ячеек: " + std::to_string(cells));
            check(fMin > -0.5 && fMax < 0.5, "Длинная трасса: F над лучом без полос БПФ",
                  std::to_string(fMin) + "…" + std::to_string(fMax) + " дБ");
        }
    }

    // ------------------------------------------------------------------
    // 4. Источник поля: поперечный профиль рельефа в плоскости X = 0.
    //
    // Физическая апертура плоская и горизонтальная, а координата z' следует
    // за землёй. Поэтому в плоскости источника центр апертуры в колонке y
    // должен стоять на h_a + h(x0,0) − h(x0,y). Раньше профиль h(x0,y) при
    // построении источника не учитывался: над склоном по Y луч запускался
    // параллельно земле, а не горизонтально, и F уже у источника уходил на
    // ±3 дБ при наклоне 0.5. Здесь срез берётся ровно при x = 0: реальное
    // поле и опорное — это одна и та же физическая апертура, поэтому F = 0.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg;
        cfg.grid.ny = 128;
        cfg.grid.nz = 128;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.2;
        cfg.frequencyHz = 1000.0e6;
        cfg.xMax = 1.0;
        cfg.dx = 1.0;
        cfg.sliceRanges = {0.0};
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 6.0;
        cfg.antenna.beamWidthZDeg = 4.0;
        cfg.terrain.kind = TerrainKind::Plane;
        cfg.terrain.amplitude = 20.0;
        cfg.terrain.slopeX = 0.0;
        cfg.terrain.slopeY = 0.5;
        cfg.pmlWidth = 16;
        cfg.autoPml = true;
        cfg.pmlTargetDb = -60.0;
        cfg.sorMaxIter = 60;
        cfg.spectralSlope = true;
        cfg.mode = DisplayMode::AttenuationDb;

        const SolverResult res = PweSolver().run(cfg);
        check(res.ok, "Источник: расчёт со склоном завершён", res.error);
        if (res.ok && !res.slices.empty()) {
            const FieldSlice& s = res.slices.back();
            double fMin = 1.0e300;
            double fMax = -1.0e300;
            int cells = 0;
            for (int j = 0; j < s.ny; ++j) {
                const double y = s.yMin + j * s.dy;
                if (std::abs(y) > 4.0)
                    continue;
                for (int m = 0; m < s.nz; ++m) {
                    const double z = s.zMin + m * s.dz;
                    if (z < 4.0 || z > 16.0)
                        continue;
                    const size_t i = static_cast<size_t>(j) * s.nz + m;
                    const double ref = s.refDb[i];
                    if (!(ref > -1.0e29) || ref < s.refMaxDb - 10.0)
                        continue;
                    const double f = s.values[i] - ref;
                    fMin = std::min(fMin, f);
                    fMax = std::max(fMax, f);
                    ++cells;
                }
            }
            check(cells > 100, "Источник: есть ячейки апертуры", "ячеек: " + std::to_string(cells));
            check(fMin > -0.1 && fMax < 0.1, "Источник: F в плоскости X = 0 равен нулю на склоне",
                  std::to_string(fMin) + "…" + std::to_string(fMax) + " дБ");

            // Та же апертура — это и есть точка отсчёта режима «Поле»:
            // максимум |u| в плоскости источника равен 1, то есть 0 дБ.
            double fieldMax = -1.0e300;
            for (double v : s.values)
                fieldMax = std::max(fieldMax, v);
            check(std::abs(fieldMax) < 0.05,
                  "Источник: уровень поля отсчитывается от пика апертуры",
                  "макс. поля на срезе = " + std::to_string(fieldMax) + " дБ");
        }
    }

    // ------------------------------------------------------------------
    // 4в. Плоская терраса: постоянный подъём поверхности не меняет поле.
    //
    // В выпрямленных координатах z' постоянная высота h(x,y) = H не входит
    // в уравнение (hx = hy = 0), поэтому поле обязано совпасть с полем над
    // плоской землёй. Опорное поле тоже должно браться в той же физической
    // точке: источник свободного поля стоит на высоте h(x0,0) + h_a.
    // Раньше сдвиг брался как h(x,y) без учёта h(x0,0), и терраса высотой
    // 5 м показывала F ≈ +8.7 дБ при том же самом поле.
    // ------------------------------------------------------------------
    {
        auto runTerrace = [](double height) {
            SolverConfig cfg = baseConfig();
            cfg.grid.ny = 128;
            cfg.grid.nz = 256;
            cfg.grid.dy = 0.25;
            cfg.grid.dz = 0.10;
            cfg.xMax = 60.0;
            cfg.dx = 0.5;
            cfg.antenna.height = 10.0;
            cfg.antenna.elevationDeg = 0.0;
            cfg.antenna.beamWidthYDeg = 2.0;
            cfg.antenna.beamWidthZDeg = 2.0;
            cfg.terrain.kind = TerrainKind::Plane;
            cfg.terrain.amplitude = height;
            cfg.terrain.slopeX = 0.0;
            cfg.terrain.slopeY = 0.0;
            cfg.sliceRanges = {60.0};
            cfg.sorMaxIter = 60;
            return PweSolver().run(cfg);
        };

        const SolverResult flat = runTerrace(0.0);
        const SolverResult terrace = runTerrace(5.0);
        check(flat.ok && terrace.ok, "Терраса: расчёты завершены", flat.error + terrace.error);
        if (flat.ok && terrace.ok && !flat.slices.empty() && !terrace.slices.empty()) {
            const FieldSlice& sf = flat.slices.back();
            const FieldSlice& st = terrace.slices.back();
            double maxFieldDiff = 0.0;
            double maxFDiff = 0.0;
            bool fDefined = false;
            for (size_t i = 0; i < sf.values.size(); ++i) {
                maxFieldDiff = std::max(maxFieldDiff,
                                        std::abs(static_cast<double>(sf.values[i]) - st.values[i]));
                if (sf.refDb[i] > -1.0e29 && st.refDb[i] > -1.0e29) {
                    const double ff = sf.values[i] - sf.refDb[i];
                    const double ft = st.values[i] - st.refDb[i];
                    maxFDiff = std::max(maxFDiff, std::abs(ff - ft));
                    fDefined = true;
                }
            }
            check(maxFieldDiff < 1.0e-6, "Терраса: поле совпадает с плоской землёй",
                  "максимальное расхождение " + std::to_string(maxFieldDiff) + " дБ");

            const Peak peak = findPeak(st);
            const size_t pi = static_cast<size_t>(peak.j) * st.nz + peak.m;
            const double peakF = (st.refDb[pi] > -1.0e29) ? st.values[pi] - st.refDb[pi] : -1.0e30;
            check(fDefined && std::abs(peakF) < 0.5, "Терраса: F в максимуме ≈ 0",
                  "F = " + std::to_string(peakF) + " дБ");
            check(fDefined && maxFDiff < 0.01, "Терраса: F совпадает с плоской землёй",
                  "максимальное расхождение " + std::to_string(maxFDiff) + " дБ");
        }
    }

    // ------------------------------------------------------------------
    // 5. Тень за холмом (гребень вдоль трассы, смещённый по Y)
    // ------------------------------------------------------------------
    {
        const bool full = fullTestsEnabled();
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = full ? 256 : 128;
        cfg.grid.nz = full ? 256 : 128;
        cfg.grid.dy = full ? 0.1 : 0.2;
        cfg.grid.dz = full ? 0.1 : 0.2;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 6.0;
        cfg.antenna.beamWidthZDeg = 6.0;
        cfg.terrain.kind = TerrainKind::GaussianHill;
        cfg.terrain.amplitude = 15.0;
        cfg.terrain.hillCenterY = 6.0; // гребень сбоку от антенны (y = 0)
        cfg.terrain.hillWidth = 2.5;
        cfg.xMax = full ? 180.0 : 120.0;
        cfg.sliceRanges = {cfg.xMax};
        cfg.mode = DisplayMode::AttenuationDb;
        cfg.sorMaxIter = 60;

        PweSolver solver;
        const SolverResult hill = solver.run(cfg);

        cfg.terrain.kind = TerrainKind::Flat;
        const SolverResult flat = solver.run(cfg);

        check(hill.ok && flat.ok, "Тень за холмом: расчёты завершены", hill.error + flat.error);

        if (hill.ok && flat.ok && !hill.slices.empty() && !flat.slices.empty()) {
            const FieldSlice& hs = hill.slices.back();
            const FieldSlice& fs = flat.slices.back();

            // Точка на земле за гребнем (y = 10 м), среднее по высоте до 1.5 м.
            const double targetY = 10.0;
            auto columnMean = [&](const FieldSlice& s) {
                int cj = static_cast<int>(std::lround((targetY - s.yMin) / s.dy));
                cj = std::clamp(cj, 0, s.ny - 1);
                double sum = 0.0;
                int count = 0;
                for (int m = 1; m < s.nz && m * s.dz <= 1.5 + 1.0e-9; ++m) {
                    sum += s.values[static_cast<size_t>(cj) * s.nz + m];
                    ++count;
                }
                return count > 0 ? sum / count : 0.0;
            };

            const double hVal = columnMean(hs);
            const double fVal = columnMean(fs);

            check(hVal < fVal - 6.0, "Тень за холмом: ослабление у земли",
                  "холм " + std::to_string(hVal) + " дБ, плоскость " + std::to_string(fVal) +
                      " дБ");
        }
    }

    // ------------------------------------------------------------------
    // 6. Продольная тень: холм h(x,y), который трасса пересекает
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 128;
        cfg.grid.nz = 128;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.2;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 6.0;
        cfg.antenna.beamWidthZDeg = 6.0;
        cfg.terrain.kind = TerrainKind::GaussianBump;
        cfg.terrain.amplitude = 15.0;
        cfg.terrain.hillCenterX = 90.0;
        cfg.terrain.hillCenterY = 0.0;
        cfg.terrain.hillWidthX = 20.0;
        cfg.terrain.hillWidth = 6.0;
        cfg.xMax = 180.0;
        cfg.sliceRanges = {180.0};
        cfg.mode = DisplayMode::AttenuationDb;
        cfg.sorMaxIter = 60;

        PweSolver solver;
        const SolverResult bump = solver.run(cfg);

        cfg.terrain.kind = TerrainKind::Flat;
        const SolverResult flat = solver.run(cfg);

        check(bump.ok && flat.ok, "Продольная тень: расчёты завершены", bump.error + flat.error);

        if (bump.ok && flat.ok && !bump.slices.empty() && !flat.slices.empty()) {
            const FieldSlice& bs = bump.slices.back();
            const FieldSlice& fs = flat.slices.back();

            const double targetY = 0.0;
            auto columnMean = [&](const FieldSlice& s) {
                int cj = static_cast<int>(std::lround((targetY - s.yMin) / s.dy));
                cj = std::clamp(cj, 0, s.ny - 1);
                double sum = 0.0;
                int count = 0;
                for (int m = 1; m <= 8 && m < s.nz; ++m) {
                    sum += s.values[static_cast<size_t>(cj) * s.nz + m];
                    ++count;
                }
                return count > 0 ? sum / count : 0.0;
            };

            const double bVal = columnMean(bs);
            const double fVal = columnMean(fs);
            check(bVal < fVal - 6.0, "Продольная тень: ослабление за холмом",
                  "холм " + std::to_string(bVal) + " дБ, плоскость " + std::to_string(fVal) +
                      " дБ");

            TerrainConfig probe;
            probe.kind = TerrainKind::GaussianBump;
            probe.amplitude = 15.0;
            probe.hillCenterX = 90.0;
            probe.hillCenterY = 0.0;
            probe.hillWidthX = 20.0;
            probe.hillWidth = 6.0;
            const TerrainSample atHill = sampleTerrain(probe, 90.0, 0.0);
            const TerrainSample behind = sampleTerrain(probe, 180.0, 0.0);
            check(atHill.h > 10.0 && behind.h < 0.01, "Холм h(x,y): высота зависит от x",
                  "h(90) = " + std::to_string(atHill.h) +
                      " м, h(180) = " + std::to_string(behind.h) + " м");
        }
    }
}

// Крупный объект: геометрия, доля ячейки, тень непрозрачного объекта,
// диэлектрическое включение, валидация и подсказки.
void runObject()
{
    // ------------------------------------------------------------------
    // Геометрия объекта: параллелепипед, поворот, сфера, привязка к рельефу
    // ------------------------------------------------------------------
    {
        TerrainConfig flat;
        flat.kind = TerrainKind::Flat;

        ObjectConfig oc;
        oc.enabled = true;
        oc.shape = ObjectShape::Box;
        oc.centerX = 90.0;
        oc.centerY = 0.0;
        oc.baseZ = 0.0;
        oc.sizeX = 10.0;
        oc.sizeY = 8.0;
        oc.sizeZ = 6.0;
        oc.yawDeg = 0.0;
        oc.epsR = 4.0;
        oc.sigma = 0.004;
        const double freq = 1.0e9;
        const double omega = 2.0 * kPi * freq;
        const double expectImag = oc.sigma / (omega * kEps0);

        const ObjectGeometry g = prepareObject(oc, flat, freq);
        check(g.enabled && std::abs(g.minX - 85.0) < 1.0e-9 && std::abs(g.maxX - 95.0) < 1.0e-9 &&
                  std::abs(g.minY + 4.0) < 1.0e-9 && std::abs(g.maxY - 4.0) < 1.0e-9 &&
                  std::abs(g.minZ) < 1.0e-9 && std::abs(g.maxZ - 6.0) < 1.0e-9,
              "Объект: габариты параллелепипеда");
        check(std::abs(g.n2minus1.real() - 3.0) < 1.0e-12 &&
                  std::abs(g.n2minus1.imag() - expectImag) < 1.0e-12 * std::max(1.0, expectImag),
              "Объект: n²−1 = (εr−1) + i·σ/(ωε₀)");
        check(objectContains(g, 90.0, 0.0, 3.0) && !objectContains(g, 90.0, 0.0, 6.5) &&
                  !objectContains(g, 80.0, 0.0, 3.0),
              "Объект: точка внутри/снаружи параллелепипеда");
        const ObjectXIntervals boxXi = objectXIntervals(g, 0.0, 3.0, 0.0);
        check(boxXi.size() == 1 && std::abs(boxXi[0].x0 - 85.0) < 1.0e-9 &&
                  std::abs(boxXi[0].x1 - 95.0) < 1.0e-9,
              "Объект: интервал X параллелепипеда совпадает с гранями");
        const double fIn = objectFraction(g, 90.0, 0.0, 0.0, 3.0, 0.2, 0.2);
        const double fBase = objectFraction(g, 90.0, 0.0, 0.0, 0.0, 0.2, 0.2);
        const double fOut = objectFraction(g, 80.0, 0.0, 0.0, 3.0, 0.2, 0.2);
        check(std::abs(fIn - 1.0) < 1.0e-12 && std::abs(fBase - 0.5) < 1.0e-12 &&
                  std::abs(fOut) < 1.0e-12,
              "Объект: доля ячейки — 1 внутри, 0.5 на границе земли, 0 снаружи",
              "f=" + std::to_string(fIn) + "/" + std::to_string(fBase) + "/" +
                  std::to_string(fOut));

        // Поворот на 90°: продольная ось становится поперечной.
        ObjectConfig rot = oc;
        rot.sizeY = 2.0;
        rot.yawDeg = 90.0;
        const ObjectGeometry gr = prepareObject(rot, flat, freq);
        check(objectContains(gr, 90.0, 3.0, 3.0) && !objectContains(gr, 93.0, 0.0, 3.0) &&
                  std::abs(gr.minX - 89.0) < 1.0e-9 && std::abs(gr.maxY - 5.0) < 1.0e-9,
              "Объект: поворот на 90° меняет оси местами");
        const ObjectXIntervals rotXi = objectXIntervals(gr, 3.0, 3.0, 0.0);
        check(rotXi.size() == 1 && std::abs(rotXi[0].x0 - 89.0) < 1.0e-9 &&
                  std::abs(rotXi[0].x1 - 91.0) < 1.0e-9,
              "Объект: интервал X повёрнутого параллелепипеда");

        // Сфера: baseZ — высота нижней точки над рельефом.
        ObjectConfig sp;
        sp.enabled = true;
        sp.shape = ObjectShape::Sphere;
        sp.centerX = 50.0;
        sp.centerY = 10.0;
        sp.baseZ = 2.0;
        sp.radius = 4.0;
        const ObjectGeometry gs = prepareObject(sp, flat, freq);
        check(gs.enabled && std::abs(gs.minZ - 2.0) < 1.0e-9 && std::abs(gs.maxZ - 10.0) < 1.0e-9 &&
                  objectContains(gs, 50.0, 10.0, 6.0) && objectContains(gs, 50.0, 10.0, 2.01) &&
                  !objectContains(gs, 50.0, 10.0, 1.99) && !objectContains(gs, 54.01, 10.0, 6.0),
              "Объект: геометрия сферы (низ на baseZ над рельефом)");
        const ObjectXIntervals sphXi = objectXIntervals(gs, 10.0, 6.0, 0.0);
        const ObjectXIntervals sphOff = objectXIntervals(gs, 12.0, 6.0, 0.0);
        const double sphHalf = std::sqrt(16.0 - 4.0);
        check(sphXi.size() == 1 && std::abs(sphXi[0].x0 - 46.0) < 1.0e-9 &&
                  std::abs(sphXi[0].x1 - 54.0) < 1.0e-9 && sphOff.size() == 1 &&
                  std::abs(sphOff[0].x0 - (50.0 - sphHalf)) < 1.0e-9 &&
                  std::abs(sphOff[0].x1 - (50.0 + sphHalf)) < 1.0e-9,
              "Объект: интервалы X сферы по хорде");
        check(std::abs(objectCurvatureRadiusAlongX(gs) - 4.0) < 1.0e-12 &&
                  !std::isfinite(objectCurvatureRadiusAlongX(g)) &&
                  !std::isfinite(objectCurvatureRadiusAlongX(gr)),
              "Объект: радиус кривизны сферы; плоские грани его не задают");

        // Пирамида: прямоугольное основание sizeX × sizeY, высота sizeZ,
        // вершина в центре, усечение и скругление — как у одноимённого
        // рельефа «Пирамида».
        ObjectConfig pc;
        pc.enabled = true;
        pc.shape = ObjectShape::Pyramid;
        pc.centerX = 50.0;
        pc.centerY = 10.0;
        pc.baseZ = 0.0;
        pc.sizeX = 20.0;
        pc.sizeY = 10.0;
        pc.sizeZ = 6.0;
        pc.pyramidTopFraction = 0.0;
        pc.roundRadius = 0.0;
        const ObjectGeometry gp = prepareObject(pc, flat, freq);
        check(gp.enabled && std::abs(gp.minX - 40.0) < 1.0e-9 &&
                  std::abs(gp.maxX - 60.0) < 1.0e-9 && std::abs(gp.minY - 5.0) < 1.0e-9 &&
                  std::abs(gp.maxY - 15.0) < 1.0e-9 && std::abs(gp.minZ) < 1.0e-9 &&
                  std::abs(gp.maxZ - 6.0) < 1.0e-9,
              "Объект: габариты пирамиды");
        check(objectContains(gp, 50.0, 10.0, 5.9) && !objectContains(gp, 50.0, 10.0, 6.05) &&
                  objectContains(gp, 45.0, 10.0, 1.0) && !objectContains(gp, 45.0, 10.0, 3.2) &&
                  !objectContains(gp, 40.0, 10.0, 0.1) && !objectContains(gp, 50.0, 16.0, 0.1),
              "Объект: точка внутри/снаружи пирамиды");
        const ObjectXIntervals pyXi = objectXIntervals(gp, 10.0, 3.0, 0.0);
        check(pyXi.size() == 1 && std::abs(pyXi[0].x0 - 45.0) < 1.0e-9 &&
                  std::abs(pyXi[0].x1 - 55.0) < 1.0e-9,
              "Объект: сечение пирамиды на высоте — подобный основанию прямоугольник");
        const Vec3 nPy = objectNormal(gp, 45.0, 10.0, 3.0, 0.0);
        check(nPy.x < -0.4 && std::abs(nPy.y) < 1.0e-9 && nPy.z > 0.8,
              "Объект: нормаль боковой грани пирамиды наклонена наружу");
        const double fPyBase = objectFraction(gp, 50.0, 10.0, 0.0, 0.0, 0.2, 0.2);
        check(std::abs(fPyBase - 0.5) < 1.0e-12,
              "Объект: доля ячейки пирамиды на земле");

        ObjectConfig pct = pc;
        pct.pyramidTopFraction = 0.5;
        pct.roundRadius = 0.5;
        const ObjectGeometry gpt = prepareObject(pct, flat, freq);
        check(std::abs(gpt.pyramidTopFraction - 0.5) < 1.0e-12 &&
                  std::abs(gpt.roundRadius - 0.5) < 1.0e-12 && objectContains(gpt, 54.0, 10.0, 5.9) &&
                  !objectContains(gpt, 54.0, 10.0, 6.2) && objectContains(gpt, 50.0, 10.0, 5.99),
              "Объект: усечённая и скруглённая пирамида");
        // Совпадение поверхности объекта со скруглением и рельефа «Пирамида»
        // при одинаковых параметрах.
        TerrainConfig pyTerr = flat;
        pyTerr.kind = TerrainKind::Pyramid;
        pyTerr.amplitude = 6.0;
        pyTerr.hillCenterX = 50.0;
        pyTerr.hillCenterY = 10.0;
        pyTerr.hillWidthX = 10.0;
        pyTerr.hillWidth = 5.0;
        pyTerr.pyramidTopFraction = 0.5;
        pyTerr.roundRadius = 0.5;
        bool pyrMatches = true;
        for (double px : {43.0, 47.5, 50.0, 53.0, 57.0}) {
            for (double py : {7.0, 10.0, 12.0}) {
                const double hTer = sampleTerrain(pyTerr, px, py).h;
                const bool inObj = objectContains(gpt, px, py, hTer - 0.01);
                const bool above = !objectContains(gpt, px, py, hTer + 0.01);
                pyrMatches = pyrMatches && (hTer <= 0.0 ? !inObj : (inObj && above));
            }
        }
        check(pyrMatches, "Объект: поверхность пирамиды совпадает с рельефом");

        // Тоннель: полая арочная оболочка постоянного сечения вдоль X.
        // a = 3, t = 0.5, H = 6, h_арки = 2.5 → пятa на 3.5, свод 6/6.5.
        ObjectConfig tc;
        tc.enabled = true;
        tc.shape = ObjectShape::Tunnel;
        tc.centerX = 50.0;
        tc.centerY = 0.0;
        tc.baseZ = 1.0;
        tc.tunnelLength = 20.0;
        tc.archWidth = 6.0;
        tc.archHeight = 2.5;
        tc.tunnelHeight = 6.0;
        tc.wallThickness = 0.5;
        tc.yawDeg = 0.0;
        const ObjectGeometry gt = prepareObject(tc, flat, freq);
        check(gt.enabled && std::abs(gt.minX - 40.0) < 1.0e-9 &&
                  std::abs(gt.maxX - 60.0) < 1.0e-9 && std::abs(gt.minY + 3.5) < 1.0e-9 &&
                  std::abs(gt.minZ - 1.0) < 1.0e-9 && std::abs(gt.maxZ - 7.5) < 1.0e-9,
              "Объект: габариты тоннеля");
        check(objectContains(gt, 50.0, 3.25, 2.0) && !objectContains(gt, 50.0, 0.0, 3.0) &&
                  objectContains(gt, 50.0, 0.0, 7.2) && !objectContains(gt, 50.0, 0.0, 6.0) &&
                  !objectContains(gt, 60.1, 3.25, 2.0),
              "Объект: тоннель содержит оболочку и полый просвет");
        const ObjectXIntervals wallXi = objectXIntervals(gt, 3.25, 2.0, 0.0);
        const ObjectXIntervals voidXi = objectXIntervals(gt, 0.0, 3.0, 0.0);
        check(wallXi.size() == 1 && std::abs(wallXi[0].x0 - 40.0) < 1.0e-9 &&
                  std::abs(wallXi[0].x1 - 60.0) < 1.0e-9 && voidXi.empty(),
              "Объект: интервал X тоннеля в стенке и в просвете");
        check(!std::isfinite(objectCurvatureRadiusAlongX(gt)),
              "Объект: тоннель вдоль X не требует дробления шага по кривизне");
        const Vec3 nOuterSide = objectNormal(gt, 50.0, 3.5, 2.0, 0.0);
        const Vec3 nInnerSide = objectNormal(gt, 50.0, 3.0, 2.0, 0.0);
        const Vec3 nOuterCrown = objectNormal(gt, 50.0, 0.0, 7.5, 0.0);
        const Vec3 nInnerCrown = objectNormal(gt, 50.0, 0.0, 7.0, 0.0);
        // Точки внутри материала у самой грани: нормаль должна выбираться по
        // ближайшей поверхности, а не по противоположной стороне стенки.
        const Vec3 nNearOuter = objectNormal(gt, 50.0, 3.45, 2.0, 0.0);
        const Vec3 nNearInner = objectNormal(gt, 50.0, 3.05, 2.0, 0.0);
        const Vec3 nNearOuterCrown = objectNormal(gt, 50.0, 0.0, 7.45, 0.0);
        const Vec3 nArchOuter = objectNormal(gt, 50.0, 3.4, 4.6, 0.0);
        check(nOuterSide.y > 0.99 && nInnerSide.y < -0.99 && nOuterCrown.z > 0.99 &&
                  nInnerCrown.z < -0.99 && nNearOuter.y > 0.99 && nNearInner.y < -0.99 &&
                  nNearOuterCrown.z > 0.99 && nArchOuter.y > 0.9 && nArchOuter.z > 0.0,
              "Объект: нормали наружной и внутренней сторон тоннеля",
              "nSide=" + std::to_string(nOuterSide.y) + "/" + std::to_string(nInnerSide.y) +
                  ", nCrown=" + std::to_string(nOuterCrown.z) + "/" +
                  std::to_string(nInnerCrown.z) + ", nNear=" + std::to_string(nNearOuter.y) + "/" +
                  std::to_string(nNearInner.y) + "/" + std::to_string(nNearOuterCrown.z) +
                  ", nArch=" + std::to_string(nArchOuter.y) + "/" + std::to_string(nArchOuter.z));

        ObjectConfig tcRot = tc;
        tcRot.yawDeg = 90.0;
        const ObjectGeometry gtr = prepareObject(tcRot, flat, freq);
        check(std::abs(gtr.minX - 46.5) < 1.0e-9 && std::abs(gtr.maxX - 53.5) < 1.0e-9 &&
                  std::abs(gtr.minY + 10.0) < 1.0e-9 && std::abs(gtr.maxY - 10.0) < 1.0e-9 &&
                  objectContains(gtr, 53.25, 2.0, 2.0) && !objectContains(gtr, 50.0, 2.0, 3.0) &&
                  !objectContains(gtr, 50.0, 10.1, 2.0),
              "Объект: поворот тоннеля на 90° направляет длину вдоль Y");
        const ObjectXIntervals trXi = objectXIntervals(gtr, 2.0, 2.0, 0.0);
        check(trXi.size() == 2 && std::abs(trXi[0].x0 - 46.5) < 1.0e-9 &&
                  std::abs(trXi[0].x1 - 47.0) < 1.0e-9 && std::abs(trXi[1].x0 - 53.0) < 1.0e-9 &&
                  std::abs(trXi[1].x1 - 53.5) < 1.0e-9,
              "Объект: повёрнутый тоннель даёт два интервала X (две стенки)");
        const double tunnelR = objectCurvatureRadiusAlongX(gtr);
        const double tunnelRExpected = std::min(9.0 / 2.5, 6.25 / 3.0);
        ObjectConfig tc30 = tcRot;
        tc30.yawDeg = 30.0;
        const ObjectGeometry gt30 = prepareObject(tc30, flat, freq);
        const double tunnelR30 = objectCurvatureRadiusAlongX(gt30);
        const double sin30 = std::sin(30.0 * kPi / 180.0);
        check(std::abs(tunnelR - tunnelRExpected) < 1.0e-9 &&
                  std::abs(tunnelR30 - tunnelRExpected / sin30) < 1.0e-9,
              "Объект: радиус кривизны повёрнутого тоннеля по минимальному радиусу арки",
              "R90=" + std::to_string(tunnelR) + ", R30=" + std::to_string(tunnelR30));

        SolverConfig refineCfg = baseConfig();
        refineCfg.grid.dy = 0.1;
        refineCfg.grid.dz = 0.1;
        const ObjectRefinement tref = planObjectRefinement(refineCfg, gt);
        check(tref.scale >= 2, "Объект: тонкая стенка тоннеля требует уточнения сетки",
              "scale=" + std::to_string(tref.scale));

        // МКД «свечка»: полый многоэтажный дом из стен и перекрытий той же
        // толщины, высота вычисляется по этажности и потолку, окна
        // раскладываются автоматически на выбранных фасадах.
        ObjectConfig tw;
        tw.enabled = true;
        tw.shape = ObjectShape::Tower;
        tw.centerX = 90.0;
        tw.centerY = 0.0;
        tw.baseZ = 0.0;
        tw.sizeX = 10.0;
        tw.sizeY = 8.0;
        tw.yawDeg = 0.0;
        tw.floors = 5;
        tw.ceilingHeight = 3.0;
        tw.wallThickness = 0.3;
        tw.glazing = kTowerGlazingDouble;
        tw.windowWalls = 2;
        tw.epsR = 4.0;
        tw.sigma = 0.001;
        const ObjectGeometry gw = prepareObject(tw, flat, freq);
        const double towerH = 5.0 * 3.0 + 6.0 * 0.3;
        check(gw.enabled && std::abs(gw.minX - 85.0) < 1.0e-9 &&
                  std::abs(gw.maxX - 95.0) < 1.0e-9 && std::abs(gw.minZ) < 1.0e-9 &&
                  std::abs(gw.maxZ - towerH) < 1.0e-9 && std::abs(2.0 * gw.halfZ - towerH) < 1.0e-9,
              "Объект: габариты МКД и высота по этажам/потолку/перекрытиям");
        check(objectContains(gw, 85.15, 0.0, 1.5) && !objectContains(gw, 90.0, 0.0, 1.5) &&
                  objectContains(gw, 90.0, 0.0, 0.15) &&
                  objectContains(gw, 90.0, 0.0, towerH - 0.1),
              "Объект: МКД — полая оболочка, стены и плиты заняты, внутри воздух");
        const ObjectXIntervals towerXi = objectXIntervals(gw, 0.0, 1.5, 0.0);
        const ObjectXIntervals towerSlabXi = objectXIntervals(gw, 0.0, 0.15, 0.0);
        check(towerXi.size() == 2 && std::abs(towerXi[0].x0 - 85.0) < 1.0e-9 &&
                  std::abs(towerXi[0].x1 - 85.3) < 1.0e-9 &&
                  std::abs(towerXi[1].x0 - 94.7) < 1.0e-9 &&
                  std::abs(towerXi[1].x1 - 95.0) < 1.0e-9 && towerSlabXi.size() == 1 &&
                  std::abs(towerSlabXi[0].x0 - 85.0) < 1.0e-9 &&
                  std::abs(towerSlabXi[0].x1 - 95.0) < 1.0e-9,
              "Объект: МКД — два интервала X через помещение, один через перекрытие");

        const std::vector<TowerWindowRect> winRects = towerWindows(gw);
        int frontWindows = 0;
        for (const TowerWindowRect& r : winRects)
            if (r.facade == 0)
                ++frontWindows;
        const bool hasOtherFacade =
            std::any_of(winRects.begin(), winRects.end(),
                        [](const TowerWindowRect& r) { return r.facade != 0 && r.facade != 1; });
        check(!winRects.empty() && !hasOtherFacade && frontWindows == 15 &&
                  std::abs(winRects.front().z0 - (0.3 + 0.9)) < 1.0e-9,
              "Объект: МКД — окна только на выбранных фасадах и по этажам",
              "всего=" + std::to_string(winRects.size()) +
                  ", передних=" + std::to_string(frontWindows));

        if (!winRects.empty()) {
            const TowerWindowRect& rw = winRects.front();
            const double yWin = 0.5 * (rw.along0 + rw.along1);
            const double zWin = 0.5 * (rw.z0 + rw.z1);
            Complex nWall(0.0, 0.0);
            Complex nGlass(0.0, 0.0);
            bool op = false;
            const bool wallOk = objectMaterialAt(gw, 85.15, -3.9, zWin, 0.0, nWall, op);
            const bool glassOk = objectMaterialAt(gw, 85.15, yWin, zWin, 0.0, nGlass, op);
            check(wallOk && glassOk && nWall.real() > nGlass.real() + 0.5 &&
                      std::abs(nGlass.real() - 0.22) < 0.05,
                  "Объект: МКД — стекло окна является эквивалентным слоем, отличным от стены",
                  "nWall=" + std::to_string(nWall.real()) +
                      ", nGlass=" + std::to_string(nGlass.real()));
            const Vec3 nFront{-1.0, 0.0, 0.0};
            const Vec3 inc{1.0, 0.0, 0.0};
            const Complex rWall = objectReflectionCoeffAt(gw, 85.0, -3.9, zWin, 0.0,
                                                          Polarization::Horizontal, nFront, inc);
            const Complex rGlass = objectReflectionCoeffAt(gw, 85.0, yWin, zWin, 0.0,
                                                           Polarization::Horizontal, nFront, inc);
            check(std::abs(rWall) > std::abs(rGlass) + 0.05,
                  "Объект: МКД — отражение от стены сильнее отражения от окна");
            const ObjectMaterialClass wallCls = objectMaterialClassAt(gw, 85.15, -3.9, zWin, 0.0);
            const ObjectMaterialClass glassCls = objectMaterialClassAt(gw, 85.15, yWin, zWin, 0.0);
            const ObjectMaterialClass airCls = objectMaterialClassAt(gw, 90.0, 0.0, 1.5, 0.0);
            check(wallCls == ObjectMaterialClass::Main && glassCls == ObjectMaterialClass::Glass &&
                      airCls == ObjectMaterialClass::Outside,
                  "Объект: МКД — класс материала различает бетон, стекло и воздух");
        }

        ObjectConfig twOne = tw;
        twOne.windowWalls = 1;
        twOne.glazing = kTowerGlazingSingle;
        const ObjectGeometry gwOne = prepareObject(twOne, flat, freq);
        const std::vector<TowerWindowRect> winOne = towerWindows(gwOne);
        const bool oneFacade =
            !winOne.empty() && std::all_of(winOne.begin(), winOne.end(),
                                           [](const TowerWindowRect& r) { return r.facade == 0; });
        check(oneFacade && winOne.size() * 2 == winRects.size(),
              "Объект: МКД — число стен с окнами и одинарное остекление");
        const ObjectRefinement twRef = planObjectRefinement(refineCfg, gw);
        check(twRef.scale >= 2, "Объект: МКД — тонкая стена требует уточнения сетки",
              "scale=" + std::to_string(twRef.scale));

        // Предел поперечного шага согласован с качеством сетки: для εr=4
        // черновик требует λ/(4·n), обычная λ/(6·n), точная λ/(8·n), а не
        // всегда λ/(10·n). Геометрия даёт minExt/6.
        ObjectConfig dielObj = oc;
        dielObj.enabled = true;
        dielObj.opaque = false;
        dielObj.epsR = 4.0;
        dielObj.sigma = 0.0;
        const ObjectGeometry gd = prepareObject(dielObj, flat, freq);
        const double lam = kSpeedOfLight / freq;
        const double nDiel = 2.0;
        const double l4 = objectResolvingStepLimit(gd, lam, 4.0);
        const double l6 = objectResolvingStepLimit(gd, lam, 6.0);
        const double l10 = objectResolvingStepLimit(gd, lam, 10.0);
        check(std::abs(l4 - lam / (4.0 * nDiel)) < 1.0e-12 &&
                  std::abs(l6 - lam / (6.0 * nDiel)) < 1.0e-12 &&
                  std::abs(l10 - lam / (8.0 * nDiel)) < 1.0e-12,
              "Объект: делитель λ/n согласован с качеством сетки",
              "l4=" + std::to_string(l4) + ", l6=" + std::to_string(l6) +
                  ", l10=" + std::to_string(l10));
        const double dm = std::abs(gd.n2minus1);
        const double axial = objectAxialStepLimit(gd, lam);
        const double axialDraft = objectAxialStepLimit(gd, lam, 4.0);
        const double axialFine = objectAxialStepLimit(gd, lam, 10.0);
        const double expectedAxial = 0.75 * lam / (kPi * dm);
        check(std::abs(axial - expectedAxial) < 1.0e-12 &&
                  std::abs(axialDraft - lam / (kPi * dm)) < 1.0e-12 &&
                  std::abs(axialFine - 0.5 * lam / (kPi * dm)) < 1.0e-12,
              "Объект: шаг по X в диэлектрике ограничен набегом фазы по пресету",
              "draft=" + std::to_string(axialDraft) + ", normal=" + std::to_string(axial) +
                  ", fine=" + std::to_string(axialFine));
        const std::vector<ObjectGeometry> workObjects{gd};
        const double dxWork = 4.0 * lam;
        const double insideWork =
            objectMarchWorkFactor(workObjects, gd.centerX, lam, dxWork, 2.0, false);
        const double expectedWork =
            4.0 * std::max(1.0, dxWork / axial) * kObjectDielectricSolverCost;
        const double outsideWork =
            objectMarchWorkFactor(workObjects, gd.minX - 1.0, lam, dxWork, 2.0, false);
        check(std::abs(insideWork - expectedWork) < 1.0e-9 && std::abs(outsideWork - 1.0) < 1.0e-12,
              "Объект: стоимость метра внутри диэлектрика учитывает сетку, шаг и MG",
              "inside=" + std::to_string(insideWork) + ", expected=" +
                  std::to_string(expectedWork) + ", outside=" + std::to_string(outsideWork));

        // Привязка к рельефу в точке центра.
        TerrainConfig bump;
        bump.kind = TerrainKind::GaussianBump;
        bump.amplitude = 10.0;
        bump.hillCenterX = 90.0;
        bump.hillCenterY = 0.0;
        bump.hillWidthX = 20.0;
        bump.hillWidth = 10.0;
        const ObjectGeometry gb = prepareObject(oc, bump, freq);
        const double hC = sampleTerrain(bump, 90.0, 0.0).h;
        check(hC > 1.0 && std::abs(gb.minZ - hC) < 1.0e-12 &&
                  std::abs(gb.maxZ - (hC + 6.0)) < 1.0e-12,
              "Объект: низ привязан к рельефу в точке центра", "hC=" + std::to_string(hC));

        // Фундамент по рельефу: низ следует местной земле, верх горизонтальный.
        // Наклонная плоскость h = 10 + 0.2·y: в центре 10, при y = +3 выше
        // (10.6), при y = -3 ниже (9.4).
        TerrainConfig plane;
        plane.kind = TerrainKind::Plane;
        plane.amplitude = 10.0;
        plane.slopeX = 0.0;
        plane.slopeY = 0.2;
        ObjectConfig fc = oc;
        fc.terrainFoundation = true;
        const ObjectGeometry gbSlope = prepareObject(oc, plane, freq);
        const ObjectGeometry gf = prepareObject(fc, plane, freq);
        const double hCenterPlane = sampleTerrain(plane, 90.0, 0.0).h;
        const double hLow = sampleTerrain(plane, 90.0, -3.0).h;
        const double hHigh = sampleTerrain(plane, 90.0, 3.0).h;
        const double fRegLow = objectFraction(gbSlope, 90.0, -3.0, hLow, 0.0, 0.2, 0.2);
        const double fFoundLow = objectFraction(gf, 90.0, -3.0, hLow, 0.0, 0.2, 0.2);
        const double fRegHigh = objectFraction(gbSlope, 90.0, 3.0, hHigh, 0.0, 0.2, 0.2);
        const double fFoundHigh = objectFraction(gf, 90.0, 3.0, hHigh, 0.0, 0.2, 0.2);
        check(gf.enabled && gf.terrainFoundation &&
                  std::abs(gf.zTop - (hCenterPlane + 6.0)) < 1.0e-12 &&
                  std::abs(gf.maxZ - (hCenterPlane + 6.0)) < 1.0e-12 &&
                  gf.minZ < hCenterPlane - 0.5 && fRegLow == 0.0 && fFoundLow > 0.0 &&
                  std::abs(fRegHigh - 1.0) < 1.0e-12 && std::abs(fFoundHigh - 0.5) < 1.0e-12,
              "Объект: фундамент следует рельефу, верх остаётся горизонтальным",
              "minZ=" + std::to_string(gf.minZ) + ", fLow=" + std::to_string(fRegLow) + "/" +
                  std::to_string(fFoundLow) + ", fHigh=" + std::to_string(fRegHigh) + "/" +
                  std::to_string(fFoundHigh));
        ObjectConfig spf = sp;
        spf.terrainFoundation = true;
        const ObjectGeometry gsf = prepareObject(spf, flat, freq);
        check(!gsf.terrainFoundation, "Объект: фундамент по рельефу не применяется к сфере");

        // Фундамент тоннеля: нижние кромки стен следуют рельефу, наружный
        // свод остаётся на горизонтальной отметке центра, а форма и толщина
        // арочного свода не меняются — удлиняются или укорачиваются только
        // вертикальные стены.
        ObjectConfig tcf = tc;
        tcf.terrainFoundation = true;
        TerrainConfig planeX = plane;
        planeX.slopeX = 0.2;
        planeX.slopeY = 0.0;
        const ObjectGeometry gtf = prepareObject(tcf, planeX, freq);
        const ObjectGeometry gtSlope = prepareObject(tc, planeX, freq);
        const double hCenterX = sampleTerrain(planeX, tc.centerX, tc.centerY).h;
        const double tunnelTop = hCenterX + tc.baseZ + tc.tunnelHeight + tc.wallThickness;
        const double hLowX = sampleTerrain(planeX, 47.0, 0.0).h;
        const double hHighX = sampleTerrain(planeX, 53.0, 0.0).h;
        const double lowBottom = hLowX + tc.baseZ;
        const bool tunnelLowReg = objectContains(gtSlope, 47.0, -3.25, lowBottom + 0.05, hLowX);
        const bool tunnelLowFound = objectContains(gtf, 47.0, -3.25, lowBottom + 0.05, hLowX);
        const bool tunnelCrownFound = objectContains(gtf, 53.0, 0.0, tunnelTop - 0.05, hHighX);
        check(gtf.enabled && gtf.terrainFoundation && std::abs(gtf.zTop - tunnelTop) < 1.0e-12 &&
                  std::abs(gtf.maxZ - tunnelTop) < 1.0e-12 &&
                  gtf.minZ < hCenterX + tc.baseZ - 0.5 && !tunnelLowReg && tunnelLowFound &&
                  tunnelCrownFound,
              "Объект: фундамент тоннеля следует рельефу, свод остаётся горизонтальным",
              "minZ=" + std::to_string(gtf.minZ) + ", low=" + std::to_string(tunnelLowReg) + "/" +
                  std::to_string(tunnelLowFound) + ", crown=" + std::to_string(tunnelCrownFound));
        const Vec3 nTunnelSlope = objectNormal(gtf, 47.0, -3.25, lowBottom + 1.0, hLowX);
        check(nTunnelSlope.y < -0.99 && std::abs(nTunnelSlope.z) < 1.0e-9,
              "Объект: нормаль боковой стенки тоннеля с фундаментом");

        // Наклон рельефа должен поворачивать нормаль нижней грани
        // параллелепипеда и нижней кромки/свода тоннеля с фундаментом.
        // Нижняя грань повторяет z = h(x,y) + gap, её нормаль —
        // (h_x, h_y, −1)/√(1 + h_x² + h_y²).
        const double invSlopeNorm = 1.0 / std::sqrt(1.0 + 0.2 * 0.2);
        const Vec3 nBoxSlope = objectNormal(gf, 90.0, -3.0, hLow, hLow, 0.0, 0.2);
        check(std::abs(nBoxSlope.x) < 1.0e-12 &&
                  std::abs(nBoxSlope.y - 0.2 * invSlopeNorm) < 1.0e-9 &&
                  std::abs(nBoxSlope.z + invSlopeNorm) < 1.0e-9,
              "Объект: нормаль нижней грани параллелепипеда на склоне",
              "n=(" + std::to_string(nBoxSlope.x) + ", " + std::to_string(nBoxSlope.y) + ", " +
                  std::to_string(nBoxSlope.z) + ")");

        const ObjectGeometry gtfY = prepareObject(tcf, plane, freq);
        const double tunnelLowY = sampleTerrain(plane, tc.centerX, -3.25).h;
        const double tunnelBottomY = tunnelLowY + tc.baseZ;
        const Vec3 nTunnelBottom =
            objectNormal(gtfY, tc.centerX, -3.25, tunnelBottomY, tunnelLowY, 0.0, 0.2);
        check(std::abs(nTunnelBottom.x) < 1.0e-12 &&
                  std::abs(nTunnelBottom.y - 0.2 * invSlopeNorm) < 1.0e-9 &&
                  std::abs(nTunnelBottom.z + invSlopeNorm) < 1.0e-9,
              "Объект: нормаль нижней кромки тоннеля на склоне",
              "n=(" + std::to_string(nTunnelBottom.x) + ", " + std::to_string(nTunnelBottom.y) +
                  ", " + std::to_string(nTunnelBottom.z) + ")");

        // Фундамент по рельефу для тоннеля: удлиняются или укорачиваются
        // только вертикальные стены до местной земли, арочный свод сохраняет
        // постоянную форму и толщину wallThickness. Нормаль свода не зависит
        // от склона, а нормаль нижней кромки стены повторяет наклон грунта.
        {
            TerrainConfig slopeCfg;
            slopeCfg.kind = TerrainKind::Plane;
            slopeCfg.amplitude = 4.0;
            slopeCfg.slopeX = 0.12;
            slopeCfg.slopeY = -0.18;

            ObjectConfig tfCfg = tc;
            tfCfg.terrainFoundation = true;
            tfCfg.baseZ = 0.0;
            const ObjectGeometry tf = prepareObject(tfCfg, slopeCfg, freq);
            const double zSpring = tf.zBase + (tf.tunnelHeight - tf.archHeight);
            const double zTop = zSpring + tf.archHeight + tf.wallThickness;

            // Точка на склоне, где земля ниже центра: x = 48, y = 3.25,
            // h = 4 + 0.12·48 − 0.18·3.25 = 9.175 м < h(50, 0) = 10 м.
            const double px = 48.0;
            const double py = 3.25;
            const TerrainSample ts = sampleTerrain(slopeCfg, px, py);
            check(objectContains(tf, px, py, ts.h + 0.05, ts.h) &&
                      !objectContains(tf, px, py, ts.h - 0.05, ts.h),
                  "Фундамент тоннеля: стена продлена вниз до склона и не уходит ниже земли");

            // На высокой стороне склона стена укорачивается до местной земли.
            const double pxHigh = 52.0;
            const double pyHigh = -3.25;
            const TerrainSample tsHigh = sampleTerrain(slopeCfg, pxHigh, pyHigh);
            check(objectContains(tf, pxHigh, pyHigh, tsHigh.h + 0.05, tsHigh.h) &&
                      !objectContains(tf, pxHigh, pyHigh, tsHigh.h - 0.05, tsHigh.h),
                  "Фундамент тоннеля: стена укорочена до поднятого склона");

            // Толщина свода в замке (y = 0) на склоне строго равна wallThickness:
            // чуть ниже внутреннего свода — пустота, внутри толщины свода —
            // материал. Внутренний свод остаётся на прежней абсолютной высоте.
            const TerrainSample tsCenter = sampleTerrain(slopeCfg, px, 0.0);
            check(!objectContains(tf, px, 0.0, zTop - tf.wallThickness - 0.02, tsCenter.h) &&
                      objectContains(tf, px, 0.0, zTop - 0.5 * tf.wallThickness, tsCenter.h),
                  "Фундамент тоннеля: просвет арки и толщина свода сохраняются на склоне");

            // Нормаль на своде не искажается наклоном рельефа: в замке она
            // смотрит строго вверх, а на боковой части эллипса совпадает с
            // нормалью недеформированного эллипса.
            const Vec3 nCrown =
                objectNormal(tf, px, 0.0, zTop, tsCenter.h, tsCenter.hx, tsCenter.hy);
            const double vArch = 2.0;
            const double aO = 0.5 * tf.archWidth + tf.wallThickness;
            const double bO = tf.archHeight + tf.wallThickness;
            const double dzArch = bO * std::sqrt(std::max(0.0, 1.0 - (vArch / aO) * (vArch / aO)));
            const TerrainSample tArch = sampleTerrain(slopeCfg, px, vArch);
            const Vec3 nArch =
                objectNormal(tf, px, vArch, zSpring + dzArch, tArch.h, tArch.hx, tArch.hy);
            const double ey = vArch / (aO * aO);
            const double ez = dzArch / (bO * bO);
            const double elen = std::sqrt(ey * ey + ez * ez);
            check(std::abs(nCrown.x) < 1.0e-6 && std::abs(nCrown.y) < 1.0e-6 &&
                      std::abs(nCrown.z - 1.0) < 1.0e-6 && std::abs(nArch.x) < 1.0e-9 &&
                      std::abs(nArch.y - ey / elen) < 1.0e-9 &&
                      std::abs(nArch.z - ez / elen) < 1.0e-9,
                  "Фундамент тоннеля: свод не деформируется и его нормаль не зависит от склона",
                  "nCrown=(" + std::to_string(nCrown.x) + ", " + std::to_string(nCrown.y) + ", " +
                      std::to_string(nCrown.z) + ")");

            // Нормаль на нижней кромке фундамента стены совпадает с нормалью
            // склона (hx, hy, −1)/√(hx² + hy² + 1).
            const Vec3 nFoot = objectNormal(tf, px, py, ts.h + 1.0e-4, ts.h, ts.hx, ts.hy);
            const double invLen = 1.0 / std::sqrt(ts.hx * ts.hx + ts.hy * ts.hy + 1.0);
            check(std::abs(nFoot.x - ts.hx * invLen) < 1.0e-4 &&
                      std::abs(nFoot.y - ts.hy * invLen) < 1.0e-4 &&
                      std::abs(nFoot.z + invLen) < 1.0e-4,
                  "Фундамент тоннеля: нормаль нижней кромки стены повторяет наклон рельефа");
        }

        // Торец тоннеля с допуском на округление xHit: точка чуть за
        // торцом должна давать осевую нормаль, а не нормаль боковой стенки.
        const Vec3 nEndTol = objectNormal(gt, 40.0 - 1.0e-10, 3.25, 2.0, 0.0);
        check(nEndTol.x < -0.99 && std::abs(nEndTol.y) < 1.0e-12 && std::abs(nEndTol.z) < 1.0e-12,
              "Объект: нормаль торца тоннеля не подменяется стенкой у кромки",
              "n=(" + std::to_string(nEndTol.x) + ", " + std::to_string(nEndTol.y) + ", " +
                  std::to_string(nEndTol.z) + ")");

        ObjectConfig off = oc;
        off.enabled = false;
        const ObjectGeometry go = prepareObject(off, flat, freq);
        check(!go.enabled && objectFraction(go, 90.0, 0.0, 0.0, 3.0, 0.2, 0.2) == 0.0 &&
                  objectXIntervals(go, 0.0, 3.0, 0.0).empty(),
              "Объект: выключенный не занимает ячеек");
    }

    // ------------------------------------------------------------------
    // Решатель: непрозрачный объект даёт тень, диэлектрик возмущает поле
    // ------------------------------------------------------------------
    {
        SolverConfig base = baseConfig();
        base.grid.ny = 128;
        base.grid.nz = 128;
        base.grid.dy = 0.2;
        base.grid.dz = 0.2;
        base.antenna.height = 10.0;
        base.antenna.elevationDeg = 0.0;
        base.antenna.beamWidthYDeg = 8.0;
        base.antenna.beamWidthZDeg = 8.0;
        // Трасса начинается за 40 м до объекта и заканчивается через 30 м
        // после него: пустой марш до источника не тратит время теста.
        base.x0 = 80.0;
        base.xMax = 150.0;
        base.sliceRanges = {120.0, 150.0};
        base.sorMaxIter = 80;
        // Здесь проверяется физика включения на базовой сетке; предел по
        // памяти отключает авто-уточнение (иначе сильный диэлектрик при
        // dx = 1 м дробит шаг и тест идёт очень долго). Авто-уточнение
        // проверяется отдельным блоком ниже.
        base.maxCells = static_cast<long long>(base.grid.ny) * base.grid.nz;

        const SolverResult free = PweSolver().run(base);
        check(free.ok && free.slices.size() == 2, "Объект: фоновый расчёт завершён", free.error);

        // Включённый, но выключенный флагом объект не меняет результат.
        SolverConfig disabledCfg = base;
        disabledCfg.object.enabled = false;
        disabledCfg.object.centerX = 120.0;
        const SolverResult disabled = PweSolver().run(disabledCfg);
        bool identical = disabled.ok && free.ok && disabled.slices.size() == free.slices.size();
        if (identical) {
            for (size_t i = 0; i < disabled.slices.size() && identical; ++i)
                identical = disabled.slices[i].values == free.slices[i].values;
        }
        check(identical, "Объект: выключенный объект не меняет поле");

        SolverConfig opaqueCfg = base;
        opaqueCfg.object.enabled = true;
        opaqueCfg.object.shape = ObjectShape::Box;
        opaqueCfg.object.centerX = 120.0;
        opaqueCfg.object.centerY = 0.0;
        opaqueCfg.object.baseZ = 0.0;
        opaqueCfg.object.sizeX = 10.0;
        opaqueCfg.object.sizeY = 16.0;
        opaqueCfg.object.sizeZ = 16.0;
        opaqueCfg.object.opaque = true;
        const SolverResult opaque = PweSolver().run(opaqueCfg);
        check(opaque.ok && opaque.slices.size() == 2, "Объект: непрозрачный расчёт завершён",
              opaque.error);

        if (free.ok && opaque.ok && free.slices.size() == 2 && opaque.slices.size() == 2) {
            const FieldSlice& fs180 = free.slices[1];
            const FieldSlice& os180 = opaque.slices[1];

            auto regionMeanDb = [](const FieldSlice& s, double y0, double y1, double z0,
                                   double z1) {
                double sum = 0.0;
                int count = 0;
                for (int j = 0; j < s.ny; ++j) {
                    const double y = s.yMin + j * s.dy;
                    if (y < y0 || y > y1)
                        continue;
                    for (int m = 0; m < s.nz; ++m) {
                        const double z = s.zMin + m * s.dz;
                        if (z < z0 || z > z1)
                            continue;
                        sum += s.values[static_cast<size_t>(j) * s.nz + m];
                        ++count;
                    }
                }
                return count > 0 ? sum / count : -600.0;
            };
            const double shadowFree = regionMeanDb(fs180, -3.0, 3.0, 2.0, 12.0);
            const double shadowOpaque = regionMeanDb(os180, -3.0, 3.0, 2.0, 12.0);
            check(shadowOpaque < shadowFree - 6.0, "Объект: непрозрачный объект даёт тень за собой",
                  "поле " + std::to_string(shadowFree) + " → " + std::to_string(shadowOpaque) +
                      " дБ");

            // Внутри непрозрачного объекта поле равно нулю (в дБ — нижний
            // предел 1e-30). Срез x = 120 проходит через центр объекта.
            const FieldSlice& os120 = opaque.slices[0];
            const double inside = regionMeanDb(os120, -4.0, 4.0, 2.0, 14.0);
            check(inside < -200.0, "Объект: внутри непрозрачного поля нет",
                  "внутри " + std::to_string(inside) + " дБ");
        }

        // Диэлектрическое включение (εr = 4 без потерь): расчёт сходится,
        // поле внутри не обнуляется, а за объектом отличается от свободного.
        SolverConfig dielCfg = opaqueCfg;
        dielCfg.object.opaque = false;
        dielCfg.object.epsR = 4.0;
        dielCfg.object.sigma = 0.0;
        if (!fullTestsEnabled()) {
            dielCfg.object.sizeX = 4.0;
            dielCfg.object.epsR = 2.5;
        }
        const SolverResult diel = PweSolver().run(dielCfg);
        check(diel.ok && diel.slices.size() == 2, "Объект: диэлектрический расчёт завершён",
              diel.error);
        if (diel.ok && free.ok && diel.slices.size() == 2 && free.slices.size() == 2) {
            const FieldSlice& ds120 = diel.slices[0];
            const FieldSlice& ds180 = diel.slices[1];
            const FieldSlice& fs180 = free.slices[1];

            double insideMax = -1.0e300;
            for (int j = 0; j < ds120.ny; ++j) {
                const double y = ds120.yMin + j * ds120.dy;
                if (std::abs(y) > 4.0)
                    continue;
                for (int m = 0; m < ds120.nz; ++m) {
                    const double z = ds120.zMin + m * ds120.dz;
                    if (z < 2.0 || z > 14.0)
                        continue;
                    insideMax = std::max(
                        insideMax,
                        static_cast<double>(ds120.values[static_cast<size_t>(j) * ds120.nz + m]));
                }
            }
            check(insideMax > -100.0, "Объект: диэлектрик не обнуляет поле внутри",
                  "макс внутри " + std::to_string(insideMax) + " дБ");

            double maxDiff = 0.0;
            for (int j = 0; j < ds180.ny; ++j) {
                const double y = ds180.yMin + j * ds180.dy;
                if (std::abs(y) > 4.0)
                    continue;
                for (int m = 0; m < ds180.nz; ++m) {
                    const double z = ds180.zMin + m * ds180.dz;
                    if (z < 2.0 || z > 12.0)
                        continue;
                    const size_t idx = static_cast<size_t>(j) * ds180.nz + m;
                    maxDiff = std::max(maxDiff, std::abs(static_cast<double>(ds180.values[idx]) -
                                                         fs180.values[idx]));
                }
            }
            check(maxDiff > 0.5, "Объект: диэлектрик меняет поле за собой",
                  "макс изменение " + std::to_string(maxDiff) + " дБ");
        }
    }

    // ------------------------------------------------------------------
    // Фундамент на склоне: непрозрачный объект доходит до местной земли,
    // поэтому у земли под ним поле обнулено; без фундамента там щель.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 64;
        cfg.grid.nz = 64;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.2;
        cfg.xMax = 30.0;
        cfg.dx = 1.0;
        cfg.pmlWidth = 8;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 20.0;
        cfg.antenna.beamWidthZDeg = 20.0;
        cfg.sliceRanges = {15.0};
        cfg.terrain.kind = TerrainKind::Plane;
        cfg.terrain.amplitude = 5.0;
        cfg.terrain.slopeX = 0.0;
        cfg.terrain.slopeY = 0.5;
        cfg.sorMaxIter = 60;
        cfg.object.enabled = true;
        cfg.object.shape = ObjectShape::Box;
        cfg.object.centerX = 15.0;
        cfg.object.centerY = 0.0;
        cfg.object.baseZ = 0.0;
        cfg.object.sizeX = 4.0;
        cfg.object.sizeY = 4.0;
        cfg.object.sizeZ = 6.0;
        cfg.object.opaque = true;

        SolverConfig withFoundation = cfg;
        withFoundation.object.terrainFoundation = true;
        const SolverResult regular = PweSolver().run(cfg);
        const SolverResult founded = PweSolver().run(withFoundation);
        check(regular.ok && founded.ok && regular.slices.size() == 1 && founded.slices.size() == 1,
              "Объект: расчёт с фундаментом на склоне завершён",
              regular.error + " / " + founded.error);
        if (regular.ok && founded.ok && regular.slices.size() == 1 && founded.slices.size() == 1) {
            auto regionMeanDb = [](const FieldSlice& s, double y0, double y1, double z0,
                                   double z1) {
                double sum = 0.0;
                int count = 0;
                for (int j = 0; j < s.ny; ++j) {
                    const double y = s.yMin + j * s.dy;
                    if (y < y0 || y > y1)
                        continue;
                    for (int m = 0; m < s.nz; ++m) {
                        const double z = s.zMin + m * s.dz;
                        if (z < z0 || z > z1)
                            continue;
                        sum += s.values[static_cast<size_t>(j) * s.nz + m];
                        ++count;
                    }
                }
                return count > 0 ? sum / count : -600.0;
            };
            // y < 0 — подветренная сторона склона, где без фундамента между
            // низом объекта и землёй есть зазор.
            const double regDb = regionMeanDb(regular.slices[0], -3.0, -1.0, 0.05, 0.9);
            const double foundDb = regionMeanDb(founded.slices[0], -3.0, -1.0, 0.05, 0.9);
            check(foundDb < -150.0 && regDb > foundDb + 20.0,
                  "Объект: фундамент заполняет зазор у земли на склоне",
                  "без фундамента " + std::to_string(regDb) + " дБ, с фундаментом " +
                      std::to_string(foundDb) + " дБ");
        }
    }

    // ------------------------------------------------------------------
    // Авто-уточнение поперечной сетки внутри объекта и возврат на базовую
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 32;
        cfg.grid.nz = 32;
        cfg.grid.dy = 0.4;
        cfg.grid.dz = 0.4;
        cfg.frequencyHz = 1.0e8;
        cfg.dx = 0.4;
        cfg.x0 = 45.0;
        cfg.xMax = 53.0;
        cfg.pmlWidth = 4;
        cfg.antenna.height = 20.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 20.0;
        cfg.antenna.beamWidthZDeg = 20.0;
        cfg.sliceRanges = {50.0, 53.0};
        cfg.object.enabled = true;
        cfg.object.shape = ObjectShape::Box;
        cfg.object.centerX = 50.0;
        cfg.object.centerY = 0.0;
        cfg.object.baseZ = 0.0;
        cfg.object.sizeX = 2.0;
        cfg.object.sizeY = 8.0;
        cfg.object.sizeZ = 8.0;
        cfg.object.epsR = 2.0;
        cfg.object.sigma = 0.0;
        const long long baseCells = 32LL * 32LL;

        // Без ограничения: нужен фактор 2 (λ/(6·n) при dy=dz=0.4 и epsR=2).
        const SolverResult full = PweSolver().run(cfg);
        check(full.ok && full.objectRefineFactor == 2 && !full.objectRefineLimited &&
                  full.objectRefineSteps >= 5,
              "Авто-сетка: объект уточняет сетку ×2 и возвращается на базовую",
              "ok=" + std::to_string(full.ok ? 1 : 0) +
                  ", factor=" + std::to_string(full.objectRefineFactor) +
                  ", steps=" + std::to_string(full.objectRefineSteps) + ", err=" + full.error);
        if (full.ok && full.slices.size() == 2) {
            check(full.slices[0].ny == 32 - 2 * 4 && full.slices[0].nz == 32 - 4 &&
                      std::abs(full.slices[0].dy - 0.4) < 1.0e-12 &&
                      std::abs(full.slices[0].dz - 0.4) < 1.0e-12,
                  "Авто-сетка: срезы остаются на базовой сетке");
            bool finite = true;
            for (double v : full.slices[1].values)
                finite = finite && std::isfinite(v);
            check(finite, "Авто-сетка: поле после выхода с объекта конечно");
        }

        // Ленивая синхронизация базовой сетки внутри объекта (только на шагах
        // среза, кадра живой карты или выхода из объекта) не меняет поле:
        // прогон с кадрами обязан дать побитово те же срезы.
        {
            std::vector<double> frameX;
            const SolverResult withLive =
                PweSolver().run(cfg, nullptr, {}, [&](std::shared_ptr<const FieldSlice> s) {
                    frameX.push_back(s->x);
                });
            bool same = full.ok && withLive.ok && full.steps == withLive.steps &&
                        full.slices.size() == withLive.slices.size();
            if (same) {
                for (size_t i = 0; i < full.slices.size() && same; ++i)
                    same = full.slices[i].values == withLive.slices[i].values;
            }
            check(same && !frameX.empty(),
                  "Авто-сетка: живая карта на уточнённой сетке не меняет срезы",
                  "кадров " + std::to_string(frameX.size()));
        }

        // Предел памяти не вмещает ×2: фактор урезан до ×1, предупреждение
        // (objectRefineLimited) выставлено.
        SolverConfig cap = cfg;
        cap.maxCells = baseCells + 2LL * baseCells;
        const SolverResult capped = PweSolver().run(cap);
        check(capped.ok && capped.objectRefineFactor == 1 && capped.objectRefineLimited &&
                  capped.objectRefineSteps == 0,
              "Авто-сетка: предел памяти отключает уточнение ×2",
              "factor=" + std::to_string(capped.objectRefineFactor) +
                  ", limited=" + std::to_string(capped.objectRefineLimited ? 1 : 0) +
                  ", steps=" + std::to_string(capped.objectRefineSteps));

        // Уточнение не помещается вовсе: марш идёт на базовой сетке.
        SolverConfig none = cfg;
        none.maxCells = baseCells;
        const SolverResult notFit = PweSolver().run(none);
        check(notFit.ok && notFit.objectRefineFactor == 1 && notFit.objectRefineLimited &&
                  notFit.objectRefineSteps == 0,
              "Авто-сетка: при нехватке памяти остаётся базовая сетка",
              "factor=" + std::to_string(notFit.objectRefineFactor) +
                  ", steps=" + std::to_string(notFit.objectRefineSteps));

        // Геометрическое разрешение работает и для непрозрачного объекта:
        // поперечник 1.6 м на шаге 0.4 м — около 2.7 ячейки, нужно ×2.
        SolverConfig opq = cfg;
        opq.object.opaque = true;
        opq.object.sizeY = 1.6;
        opq.object.sizeZ = 1.6;
        const SolverResult opqRes = PweSolver().run(opq);
        check(opqRes.ok && opqRes.objectRefineFactor == 2 && !opqRes.objectRefineLimited,
              "Авто-сетка: мелкий непрозрачный объект тоже уточняет сетку",
              "factor=" + std::to_string(opqRes.objectRefineFactor) + ", err=" + opqRes.error);
    }

    // ------------------------------------------------------------------
    // Широкоугольная коррекция на микрошагах диэлектрика.
    //
    // Внутри диэлектрика шаг марша дробится по фазовому набегу, и коррекция
    // раньше применялась на каждом микрошаге, хотя поле меняется плавно.
    // Накопленная коррекция применяется реже (пакетом), но на срезах внутри
    // и сразу после объекта должна совпадать с эталоном, где dx равен
    // предельному шагу в диэлектрике (wideBatchMax == dxStep, коррекция на
    // каждом шаге). Сравниваем значимую область в пределах 30 дБ от пика:
    // глубокие хвосты в дБ дают большую разность при почти нулевой энергии.
    // ------------------------------------------------------------------
    {
        const double freq = 1.0e8;
        auto makeCfg = [&](double dx) {
            SolverConfig cfg = baseConfig();
            cfg.grid.ny = 32;
            cfg.grid.nz = 32;
            cfg.grid.dy = 0.5;
            cfg.grid.dz = 0.5;
            cfg.frequencyHz = freq;
            cfg.dx = dx;
            cfg.x0 = 3.4;
            cfg.xMax = 6.6;
            cfg.pmlWidth = 6;
            cfg.antenna.height = 6.0;
            cfg.antenna.elevationDeg = 0.0;
            cfg.antenna.beamWidthYDeg = 25.0;
            cfg.antenna.beamWidthZDeg = 25.0;
            cfg.sliceRanges = {5.0, 6.55};
            cfg.mode = DisplayMode::AttenuationDb;
            cfg.threads = 2;
            cfg.wideAngle = true;
            cfg.terrain.kind = TerrainKind::Flat;
            cfg.object.enabled = true;
            cfg.object.shape = ObjectShape::Box;
            cfg.object.centerX = 5.0;
            cfg.object.centerY = 0.0;
            cfg.object.baseZ = 0.0;
            cfg.object.sizeX = 3.0;
            cfg.object.sizeY = 100.0;
            cfg.object.sizeZ = 100.0;
            cfg.object.epsR = 4.0;
            cfg.object.sigma = 0.0;
            return cfg;
        };

        const SolverConfig coarseCfg = makeCfg(0.5);
        const ObjectGeometry geom =
            prepareObject(coarseCfg.object, coarseCfg.terrain, coarseCfg.frequencyHz);
        const double lambda = kSpeedOfLight / freq;
        const double dxRef = objectAxialStepLimit(geom, lambda, coarseCfg.grid.qualityDiv);
        const SolverConfig refCfg = makeCfg(dxRef);

        const SolverResult coarse = PweSolver().run(coarseCfg);
        const SolverResult ref = PweSolver().run(refCfg);
        check(coarse.ok && ref.ok && coarse.slices.size() == 2 && ref.slices.size() == 2 &&
                  coarse.objectRefineFactor == 2 && ref.objectRefineFactor == 2 &&
                  coarse.objectRefineSteps > 0,
              "Пакетная широкоугольная коррекция: расчёт с диэлектриком завершён",
              "ok=" + std::to_string(coarse.ok ? 1 : 0) + "/" + std::to_string(ref.ok ? 1 : 0) +
                  ", срезов " + std::to_string(coarse.slices.size()) + "/" +
                  std::to_string(ref.slices.size()) + ", err=" + coarse.error + ref.error);

        if (coarse.ok && ref.ok && coarse.slices.size() == 2 && ref.slices.size() == 2) {
            double worst30 = 0.0;
            double worstPeak = 0.0;
            for (size_t si = 0; si < 2; ++si) {
                const FieldSlice& a = coarse.slices[si];
                const FieldSlice& b = ref.slices[si];
                double maxA = -1.0e300;
                double maxB = -1.0e300;
                for (double v : a.values)
                    maxA = std::max(maxA, v);
                for (double v : b.values)
                    maxB = std::max(maxB, v);
                worstPeak = std::max(worstPeak, std::abs(maxA - maxB));
                const double lim = std::max(maxA, maxB) - 30.0;
                for (size_t k = 0; k < a.values.size() && k < b.values.size(); ++k) {
                    if (std::max(static_cast<double>(a.values[k]),
                                 static_cast<double>(b.values[k])) >= lim)
                        worst30 = std::max(
                            worst30, std::abs(static_cast<double>(a.values[k]) - b.values[k]));
                }
            }
            check(
                worst30 < 0.1,
                "Пакетная широкоугольная коррекция: срезы в/после диэлектрика совпадают с эталоном",
                "макс. расхождение в значимой области (30 дБ) " + std::to_string(worst30) +
                    " дБ, по пику " + std::to_string(worstPeak) + " дБ");
            check(coarse.wideAngleCalls > 0 && coarse.wideAngleCalls < ref.wideAngleCalls &&
                      coarse.wideAngleCalls * 3 <= ref.wideAngleCalls * 2,
                  "Пакетная широкоугольная коррекция: вызовов меньше, чем шагов",
                  "пакет " + std::to_string(coarse.wideAngleCalls) + ", эталон " +
                      std::to_string(ref.wideAngleCalls));
            check(coarse.wideAngleSec > 0.0 && ref.wideAngleSec > 0.0 &&
                      coarse.wideAngleSec < ref.wideAngleSec * 0.85,
                  "Пакетная широкоугольная коррекция: время коррекции заметно меньше",
                  "пакет " + std::to_string(coarse.wideAngleSec * 1.0e3) + " мс, эталон " +
                      std::to_string(ref.wideAngleSec * 1.0e3) + " мс");
        }
    }

    // ------------------------------------------------------------------
    // Валидация параметров объекта
    // ------------------------------------------------------------------
    {
        auto badResult = [](const SolverConfig& cfg) {
            return PweSolver().run(cfg);
        };
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 32;
        cfg.grid.nz = 32;
        cfg.xMax = 10.0;
        cfg.sliceRanges = {10.0};
        cfg.sorMaxIter = 5;
        cfg.object.enabled = true;

        SolverConfig negRadius = cfg;
        negRadius.object.shape = ObjectShape::Sphere;
        negRadius.object.radius = 0.0;
        check(!badResult(negRadius).ok, "Объект: нулевой радиус отклоняется");

        SolverConfig negSize = cfg;
        negSize.object.shape = ObjectShape::Box;
        negSize.object.sizeX = -1.0;
        check(!badResult(negSize).ok, "Объект: отрицательный размер отклоняется");

        SolverConfig negEps = cfg;
        negEps.object.epsR = 0.0;
        check(!badResult(negEps).ok, "Объект: εr ≤ 0 отклоняется");

        SolverConfig negSigma = cfg;
        negSigma.object.sigma = -0.1;
        check(!badResult(negSigma).ok, "Объект: отрицательная проводимость отклоняется");

        SolverConfig negBase = cfg;
        negBase.object.baseZ = -1.0;
        check(!badResult(negBase).ok, "Объект: низ ниже рельефа отклоняется");

        SolverConfig badPassNeg = cfg;
        badPassNeg.object.reflectionPasses = -1;
        check(!badResult(badPassNeg).ok, "Объект: отрицательное число проходов отклоняется");

        SolverConfig badPass4 = cfg;
        badPass4.object.reflectionPasses = 4;
        check(!badResult(badPass4).ok, "Объект: 4 прохода отражения отклоняются");

        SolverConfig badList = cfg;
        badList.objects = {cfg.object};
        badList.objects[0].sizeY = -2.0;
        check(!badResult(badList).ok, "Объект: неверный размер в списке отклоняется");

        SolverConfig badTunnelArch = cfg;
        badTunnelArch.object.shape = ObjectShape::Tunnel;
        badTunnelArch.object.archHeight = 9.0;
        badTunnelArch.object.tunnelHeight = 8.0;
        check(!badResult(badTunnelArch).ok,
              "Объект: высота арки больше высоты тоннеля отклоняется");

        SolverConfig badTunnelWall = cfg;
        badTunnelWall.object.shape = ObjectShape::Tunnel;
        badTunnelWall.object.wallThickness = 0.0;
        check(!badResult(badTunnelWall).ok, "Объект: нулевая толщина стен тоннеля отклоняется");

        SolverConfig badTowerFloors = cfg;
        badTowerFloors.object.shape = ObjectShape::Tower;
        badTowerFloors.object.floors = 0;
        check(!badResult(badTowerFloors).ok, "Объект: нулевая этажность МКД отклоняется");

        SolverConfig badTowerCeiling = cfg;
        badTowerCeiling.object.shape = ObjectShape::Tower;
        badTowerCeiling.object.ceilingHeight = 0.0;
        check(!badResult(badTowerCeiling).ok, "Объект: нулевая высота потолка МКД отклоняется");

        SolverConfig badTowerWall = cfg;
        badTowerWall.object.shape = ObjectShape::Tower;
        badTowerWall.object.sizeX = 10.0;
        badTowerWall.object.sizeY = 8.0;
        badTowerWall.object.wallThickness = 4.0;
        check(!badResult(badTowerWall).ok, "Объект: слишком толстая стена МКД отклоняется");

        SolverConfig badTowerWalls = cfg;
        badTowerWalls.object.shape = ObjectShape::Tower;
        badTowerWalls.object.windowWalls = 5;
        check(!badResult(badTowerWalls).ok, "Объект: число стен МКД с окнами > 4 отклоняется");

        SolverConfig badTowerGlazing = cfg;
        badTowerGlazing.object.shape = ObjectShape::Tower;
        badTowerGlazing.object.glazing = 3;
        check(!badResult(badTowerGlazing).ok, "Объект: неизвестный тип остекления МКД отклоняется");

        SolverConfig badPyramidSize = cfg;
        badPyramidSize.object.shape = ObjectShape::Pyramid;
        badPyramidSize.object.sizeZ = 0.0;
        check(!badResult(badPyramidSize).ok, "Объект: нулевая высота пирамиды отклоняется");

        SolverConfig badPyramidTop = cfg;
        badPyramidTop.object.shape = ObjectShape::Pyramid;
        badPyramidTop.object.pyramidTopFraction = 0.99;
        check(!badResult(badPyramidTop).ok, "Объект: усечение пирамиды > 95 % отклоняется");

        SolverConfig badPyramidRound = cfg;
        badPyramidRound.object.shape = ObjectShape::Pyramid;
        badPyramidRound.object.roundRadius = -0.5;
        check(!badResult(badPyramidRound).ok,
              "Объект: отрицательное скругление кромок пирамиды отклоняется");

        // Нормали и коэффициент отражения: непрозрачная передняя грань
        // даёт R = −1 при падении на неё и 0 для уходящей волны; диэлектрик
        // при нормальном падении — R = (1 − √ε)/(1 + √ε).
        SolverConfig reflCfg = baseConfig();
        reflCfg.frequencyHz = 1.0e9;
        reflCfg.object.enabled = true;
        reflCfg.object.shape = ObjectShape::Box;
        reflCfg.object.centerX = 15.0;
        reflCfg.object.centerY = 0.0;
        reflCfg.object.baseZ = 0.0;
        reflCfg.object.sizeX = 4.0;
        reflCfg.object.sizeY = 10.0;
        reflCfg.object.sizeZ = 12.0;
        reflCfg.object.epsR = 4.0;
        reflCfg.object.sigma = 0.0;
        reflCfg.object.opaque = true;
        const ObjectGeometry rg =
            prepareObject(reflCfg.object, reflCfg.terrain, reflCfg.frequencyHz);
        const Vec3 nFront = objectNormal(rg, 13.0, 0.0, 5.0, 0.0);
        const Vec3 nBack = objectNormal(rg, 17.0, 0.0, 5.0, 0.0);
        const Complex rOpaque =
            objectReflectionCoeff(rg, Polarization::Horizontal, nFront, Vec3{1.0, 0.0, 0.0});
        const Complex rAway =
            objectReflectionCoeff(rg, Polarization::Horizontal, nBack, Vec3{1.0, 0.0, 0.0});
        check(std::abs(nFront.x + 1.0) < 1.0e-12 && std::abs(nFront.y) < 1.0e-12 &&
                  std::abs(nFront.z) < 1.0e-12 &&
                  std::abs(rOpaque - Complex(-1.0, 0.0)) < 1.0e-12 && std::abs(rAway) < 1.0e-12,
              "Объект: нормаль и R = −1 непрозрачной грани");
        ObjectConfig diel = reflCfg.object;
        diel.opaque = false;
        const ObjectGeometry dg = prepareObject(diel, reflCfg.terrain, reflCfg.frequencyHz);
        const Complex rDiel =
            objectReflectionCoeff(dg, Polarization::Vertical, nFront, Vec3{1.0, 0.0, 0.0});
        check(std::abs(rDiel - Complex(-1.0 / 3.0, 0.0)) < 1.0e-12,
              "Объект: R диэлектрика при нормальном падении");
        // Внутреннее отражение (диэлектрик → воздух): при нормальном
        // падении r21 = (n − 1)/(n + 1) = +1/3, обратно по знаку r12.
        const Complex rInternalH =
            objectInternalReflectionCoeff(dg, Polarization::Horizontal, nBack, Vec3{1.0, 0.0, 0.0});
        const Complex rInternalV =
            objectInternalReflectionCoeff(dg, Polarization::Vertical, nBack, Vec3{1.0, 0.0, 0.0});
        const Complex rInternalWrong = objectInternalReflectionCoeff(dg, Polarization::Horizontal,
                                                                     nBack, Vec3{-1.0, 0.0, 0.0});
        const Complex rInternalOpaque =
            objectInternalReflectionCoeff(rg, Polarization::Horizontal, nBack, Vec3{1.0, 0.0, 0.0});
        const Vec3 sOblique{std::sqrt(0.5), std::sqrt(0.5), 0.0};
        const Complex rTirH =
            objectInternalReflectionCoeff(dg, Polarization::Horizontal, nBack, sOblique);
        const Complex rTirV =
            objectInternalReflectionCoeff(dg, Polarization::Vertical, nBack, sOblique);
        ObjectConfig lossyCfg = diel;
        lossyCfg.sigma = 0.01;
        const ObjectGeometry lgg = prepareObject(lossyCfg, reflCfg.terrain, reflCfg.frequencyHz);
        const Complex rLossy =
            objectInternalReflectionCoeff(lgg, Polarization::Horizontal, nBack, sOblique);
        check(std::abs(rInternalH - Complex(1.0 / 3.0, 0.0)) < 1.0e-12 &&
                  std::abs(rInternalV - Complex(1.0 / 3.0, 0.0)) < 1.0e-12 &&
                  std::abs(rInternalWrong) < 1.0e-12 && std::abs(rInternalOpaque) < 1.0e-12 &&
                  std::abs(std::abs(rTirH) - 1.0) < 1.0e-9 &&
                  std::abs(std::abs(rTirV) - 1.0) < 1.0e-9 && std::abs(rLossy) < 1.0 + 1.0e-9,
              "Объект: внутреннее отражение r21, ПВО и пассивность поглощающей среды");
        ObjectConfig sph = reflCfg.object;
        sph.shape = ObjectShape::Sphere;
        sph.radius = 5.0;
        const ObjectGeometry sg = prepareObject(sph, reflCfg.terrain, reflCfg.frequencyHz);
        const Vec3 nSphere = objectNormal(sg, sg.centerX + sg.radius, sg.centerY, sg.zBase, 0.0);
        check(std::abs(nSphere.x - 1.0) < 1.0e-12 && std::abs(nSphere.y) < 1.0e-12 &&
                  std::abs(nSphere.z) < 1.0e-12,
              "Объект: нормаль сферы — радиус-вектор");
    }

    // ------------------------------------------------------------------
    // Подсказки по объекту
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.xMax = 300.0;
        cfg.dx = 1.0;
        cfg.object.enabled = true;
        cfg.object.shape = ObjectShape::Box;
        cfg.object.centerX = 90.0;
        cfg.object.centerY = 0.0;
        cfg.object.baseZ = 0.0;
        cfg.object.sizeX = 20.0;
        cfg.object.sizeY = 16.0;
        cfg.object.sizeZ = 15.0;
        cfg.object.epsR = 4.0;
        cfg.object.sigma = 0.0;
        const SolverAdvice a = adviseSolver(cfg);
        check(a.objectResolutionLow, "Объект: подсказка замечает грубую поперечную сетку",
              "ячейка " + std::to_string(a.objectCellLimitM) + " м");

        // Непрозрачному объекту разрешение диэлектрика не нужно.
        SolverConfig opq = cfg;
        opq.object.opaque = true;
        const SolverAdvice ao = adviseSolver(opq);
        check(!ao.objectResolutionLow,
              "Объект: для непрозрачного разрешение диэлектрика не проверяется");

        // Мелкий шаг и низкая частота: предупреждений о разрешении нет.
        SolverConfig fine = cfg;
        fine.frequencyHz = 1.0e8;
        fine.dx = 0.1;
        fine.object.sizeZ = 6.0;
        const SolverAdvice af = adviseSolver(fine);
        check(!af.objectResolutionLow && !af.objectOutsidePhysical && !af.objectInPml,
              "Объект: корректная сетка и положение без предупреждений",
              "ячейка " + std::to_string(af.objectCellLimitM) + " м");

        // Подсказка сообщает запланированный фактор авто-уточнения и его
        // ограничение памятью.
        const SolverAdvice aa = adviseSolver(cfg);
        check(aa.objectAutoRefineRequired > 1 && aa.objectAutoRefineFactor > 1 &&
                  aa.objectAutoRefineLimited ==
                      (aa.objectAutoRefineRequired > aa.objectAutoRefineFactor),
              "Объект: подсказка сообщает фактор авто-уточнения",
              "нужно ×" + std::to_string(aa.objectAutoRefineRequired) + ", фактор ×" +
                  std::to_string(aa.objectAutoRefineFactor) +
                  ", ограничено=" + std::to_string(aa.objectAutoRefineLimited ? 1 : 0));
        SolverConfig limited = cfg;
        limited.maxCells = static_cast<long long>(limited.grid.ny) * limited.grid.nz;
        const SolverAdvice al = adviseSolver(limited);
        check(al.objectAutoRefineFactor == 1 && al.objectAutoRefineLimited,
              "Объект: подсказка замечает нехватку памяти для авто-уточнения");

        SolverConfig out = cfg;
        out.object.centerY = 100.0;
        check(adviseSolver(out).objectOutsidePhysical, "Объект: вне области по Y помечается");

        SolverConfig far = cfg;
        far.object.centerX = 1000.0;
        check(adviseSolver(far).objectOutsidePhysical, "Объект: за пределами xMax помечается");

        SolverConfig pml = fine;
        pml.object.centerY = 10.0;
        pml.object.sizeY = 8.0;
        const SolverAdvice ap = adviseSolver(pml);
        check(!ap.objectOutsidePhysical && ap.objectInPml,
              "Объект: заход в боковой PML помечается");

        SolverConfig refl = cfg;
        refl.object.reflectionPasses = 3;
        const SolverAdvice ar = adviseSolver(refl);
        check(ar.objectReflectionPasses == 3,
              "Объект: подсказка получает эффективное число проходов",
              "проходов=" + std::to_string(ar.objectReflectionPasses));
        check(std::abs(ar.objectReflectionTimeMultiplier - 2.0) < 1.0e-12,
              "Объект: множитель времени для трёх проходов ≈ ×2",
              "множитель=" + std::to_string(ar.objectReflectionTimeMultiplier));
        SolverConfig refl2 = refl;
        refl2.object.reflectionPasses = 2;
        const SolverAdvice ar2 = adviseSolver(refl2);
        check(std::abs(ar2.objectReflectionTimeMultiplier - 1.5) < 1.0e-12,
              "Объект: множитель времени для двух проходов ≈ ×1,5",
              "множитель=" + std::to_string(ar2.objectReflectionTimeMultiplier));
        SolverConfig reflAuto = cfg;
        reflAuto.object.reflectionPasses = 0;
        const SolverAdvice ara = adviseSolver(reflAuto);
        check(ara.objectReflectionAuto && ara.objectReflectionPasses == 0 &&
                  std::abs(ara.objectReflectionTimeMultiplier -
                           (1.0 + 0.5 * (kAutoReflectionMaxPasses - 1))) < 1.0e-12,
              "Объект: подсказка распознаёт авто-режим проходов",
              "авто=" + std::to_string(ara.objectReflectionAuto ? 1 : 0) +
                  ", проходов=" + std::to_string(ara.objectReflectionPasses) +
                  ", множитель=" + std::to_string(ara.objectReflectionTimeMultiplier));
        SolverConfig reflOff = refl;
        reflOff.object.enabled = false;
        const SolverAdvice aro = adviseSolver(reflOff);
        check(aro.objectReflectionPasses == 1 &&
                  std::abs(aro.objectReflectionTimeMultiplier - 1.0) < 1.0e-12,
              "Объект: без объекта эффективно один проход",
              "множитель=" + std::to_string(aro.objectReflectionTimeMultiplier));

        // Крупный объект в области расчёта рекомендует широкоугольную
        // коррекцию даже на плоской земле с узким лучом и нулевым углом
        // места, но это мягкая рекомендация, а не критическое предупреждение.
        SolverConfig flat = baseConfig();
        flat.antenna.elevationDeg = 0.0;
        flat.antenna.beamWidthYDeg = 3.0;
        flat.antenna.beamWidthZDeg = 3.0;
        flat.object.enabled = false;
        const SolverAdvice flatAdv = adviseSolver(flat);
        check(!flatAdv.wideAngleNeeded,
              "Объект: на плоской земле без объектов широкоугольная коррекция не нужна",
              "угол " + std::to_string(flatAdv.maxAngleDeg) + "°");

        SolverConfig withObj = flat;
        withObj.object.enabled = true;
        const SolverAdvice objAdv = adviseSolver(withObj);
        check(objAdv.wideAngleNeeded && !objAdv.wideAngleCritical,
              "Объект: включённый объект в области рекомендует широкоугольную коррекцию",
              "угол " + std::to_string(objAdv.maxAngleDeg) +
                  "°, критично=" + std::to_string(objAdv.wideAngleCritical ? 1 : 0));

        SolverConfig objOff = withObj;
        objOff.object.enabled = false;
        check(!adviseSolver(objOff).wideAngleNeeded,
              "Объект: выключенный объект не даёт лишней рекомендации");

        SolverConfig objOutY = withObj;
        objOutY.object.centerY = 100.0;
        const SolverAdvice outYAdv = adviseSolver(objOutY);
        check(outYAdv.objectOutsidePhysical && !outYAdv.wideAngleNeeded,
              "Объект: объект вне области по Y не даёт рекомендации коррекции");

        SolverConfig objOutX = withObj;
        objOutX.object.centerX = 1000.0;
        const SolverAdvice outXAdv = adviseSolver(objOutX);
        check(outXAdv.objectOutsidePhysical && !outXAdv.wideAngleNeeded,
              "Объект: объект за пределами xMax не даёт рекомендации коррекции");
    }

    // ------------------------------------------------------------------
    // Отражения от объекта: один, два и три прохода
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 64;
        cfg.grid.nz = 64;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.2;
        cfg.xMax = 30.0;
        cfg.dx = 1.0;
        cfg.pmlWidth = 8;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 12.0;
        cfg.antenna.beamWidthZDeg = 12.0;
        cfg.sorMaxIter = 80;
        cfg.sliceRanges = {11.0};
        cfg.object.enabled = true;
        cfg.object.shape = ObjectShape::Box;
        cfg.object.centerX = 15.0;
        cfg.object.centerY = 0.0;
        cfg.object.baseZ = 0.0;
        cfg.object.sizeX = 4.0;
        cfg.object.sizeY = 10.0;
        cfg.object.sizeZ = 12.0;
        cfg.object.opaque = true;

        const SolverConfig oneCfg = cfg;
        const SolverResult one = PweSolver().run(oneCfg);
        SolverConfig explicitOne = cfg;
        explicitOne.object.reflectionPasses = 1;
        const SolverResult oneExplicit = PweSolver().run(explicitOne);
        bool oneSame = one.ok && oneExplicit.ok && one.slices.size() == 1 &&
                       oneExplicit.slices.size() == 1 &&
                       one.slices[0].values == oneExplicit.slices[0].values;
        check(oneSame, "Отражения: один проход не меняет расчёт",
              one.error + " / " + oneExplicit.error);

        // Два прохода на плоской земле: перед вертикальной непрозрачной
        // стенкой прямая и отражённая волны образуют стоячую волну с
        // периодом λ/2 ≈ 15 см.
        SolverConfig twoCfg = cfg;
        twoCfg.object.reflectionPasses = 2;
        const double lambda = 299792458.0 / 1.0e9;
        const double halfLambda = 0.5 * lambda;
        const double sampleStep = lambda / 16.0;
        twoCfg.sliceRanges.clear();
        for (int i = 0; i < 33; ++i)
            twoCfg.sliceRanges.push_back(11.0 + i * sampleStep);
        const SolverResult two = PweSolver().run(twoCfg);
        check(two.ok && two.slices.size() == 33, "Отражения: два прохода завершены", two.error);

        // Авто-режим на одиночном непрозрачном объекте: источников 2→3 нет,
        // поэтому он останавливается после двух проходов, а не упирается в
        // верхний предел.
        {
            SolverConfig autoCfg = cfg;
            autoCfg.object.reflectionPasses = 0;
            autoCfg.sliceRanges = {15.0};
            const SolverResult ra = PweSolver().run(autoCfg);
            check(ra.ok && ra.slices.size() == 1 && ra.reflectionPassesUsed == 2,
                  "Отражения: авто-режим одиночной непрозрачной стенки — 2 прохода",
                  "проходов=" + std::to_string(ra.reflectionPassesUsed) + " / " + ra.error);
        }

        // Структурированный прогресс для ETA: сообщает номер прохода, его
        // собственную долю и оценку числа проходов после текущего. В авто-
        // режиме до первой нормы отражения закладывается типичный запас, а
        // на одиночной непрозрачной стенке requestedPasses = 2, поэтому
        // после прохода 1 остаётся 1, после начала прохода 2 — 0.
        {
            SolverConfig infoCfg = cfg;
            infoCfg.object.reflectionPasses = 0;
            infoCfg.sliceRanges = {15.0};
            bool seen1 = false;
            bool seen2 = false;
            bool fieldsOk = true;
            bool passFracOk = true;
            double lastPf = 0.0;
            int lastPass = 0;
            int left1 = -1;
            int left2 = -1;
            const SolverResult infoRun = PweSolver().run(
                infoCfg, nullptr, {}, {}, nullptr, nullptr,
                [&](const SolverProgressInfo& info, const std::string&) {
                    if (info.passIndex != lastPass) {
                        lastPass = info.passIndex;
                        lastPf = 0.0;
                    }
                    if (info.passFraction + 1.0e-12 < lastPf)
                        passFracOk = false;
                    lastPf = info.passFraction;
                    if (info.passFraction < -1.0e-12 || info.passFraction > 1.0 + 1.0e-12)
                        fieldsOk = false;
                    if (!info.autoPasses || info.passCount != 2 || info.passIndex < 1 ||
                        info.passIndex > 2)
                        fieldsOk = false;
                    if (info.passIndex == 1) {
                        seen1 = true;
                        left1 = info.estimatedPassesLeft;
                    } else if (info.passIndex == 2) {
                        seen2 = true;
                        left2 = info.estimatedPassesLeft;
                    }
                });
            check(infoRun.ok && seen1 && seen2 && fieldsOk && passFracOk && left1 == 1 &&
                      left2 == 0,
                  "Отражения: структурированный прогресс сообщает проход и остаток",
                  "проход1=" + std::to_string(seen1 ? 1 : 0) +
                      ", проход2=" + std::to_string(seen2 ? 1 : 0) +
                      ", left1=" + std::to_string(left1) + ", left2=" + std::to_string(left2) +
                      ", поля=" + std::to_string(fieldsOk ? 1 : 0) +
                      ", доля=" + std::to_string(passFracOk ? 1 : 0));
        }

        // Доля прогресса взвешена по стоимости проходов: второй проход
        // короче (13 м от источника до начала трассы против 30 м первого) и
        // стоит как обычный метр базовой сетки, поэтому после первого шага
        // второго прохода доля около 31/43 ≈ 0.72, а не 0.5.
        {
            SolverConfig progCfg = twoCfg;
            progCfg.sliceRanges = {11.0};
            double pass2Start = -1.0;
            double prevFraction = -1.0;
            bool monotonic = true;
            const SolverResult progRun =
                PweSolver().run(progCfg, nullptr, [&](double fraction, const std::string& msg) {
                    if (prevFraction >= 0.0 && fraction + 1.0e-12 < prevFraction)
                        monotonic = false;
                    prevFraction = fraction;
                    if (pass2Start < 0.0 && msg.find("Проход 2/2") != std::string::npos)
                        pass2Start = fraction;
                });
            check(progRun.ok && monotonic && pass2Start > 0.60 && pass2Start < 0.80,
                  "Отражения: прогресс многопроходного марша взвешен по стоимости проходов",
                  "старт прохода 2/2 на " + std::to_string(pass2Start) +
                      ", монотонно=" + (monotonic ? "да" : "нет"));
        }

        if (two.ok && two.slices.size() == 33) {
            std::vector<double> vals;
            vals.reserve(two.slices.size());
            for (const FieldSlice& s : two.slices) {
                int j0 = static_cast<int>(std::lround((0.0 - s.yMin) / s.dy));
                int m0 = static_cast<int>(std::lround((10.0 - s.zMin) / s.dz));
                j0 = std::clamp(j0, 0, s.ny - 1);
                m0 = std::clamp(m0, 0, s.nz - 1);
                vals.push_back(s.values[static_cast<size_t>(j0) * s.nz + m0]);
            }
            double vmin = *std::min_element(vals.begin(), vals.end());
            double vmax = *std::max_element(vals.begin(), vals.end());
            // Ищем максимумы по выборке с шагом λ/16 и проверяем, что
            // соседние максимумы отстоят на λ/2 (8 отсчётов).
            std::vector<int> maxima;
            for (int i = 1; i + 1 < static_cast<int>(vals.size()); ++i) {
                if (vals[i] >= vals[i - 1] && vals[i] > vals[i + 1] && vals[i] > vmax - 3.0)
                    maxima.push_back(i);
            }
            bool periodOk = maxima.size() >= 2;
            for (size_t i = 1; i < maxima.size() && periodOk; ++i) {
                const int d = maxima[i] - maxima[i - 1];
                if (std::abs(d - 8) > 1)
                    periodOk = false;
            }
            check(vmax - vmin > 1.0 && periodOk,
                  "Отражения: стоячая волна перед стенкой имеет период λ/2",
                  "размах " + std::to_string(vmax - vmin) + " дБ, максимумов " +
                      std::to_string(maxima.size()) + ", λ/2=" + std::to_string(halfLambda));
        }

        // Остановка многопроходного расчёта на пройденной дальности:
        // накопленные срезы (включая прямой проход) должны остаться
        // доступными, а не подменяться одним последним живым кадром.
        {
            SolverConfig stopCfg = cfg;
            stopCfg.xMax = 24.0;
            stopCfg.sliceRanges = {5.0, 10.0, 15.0, 20.0, 24.0};
            stopCfg.object.reflectionPasses = 2;
            std::atomic_bool cancelStop{false};
            const SolverResult stopped = PweSolver().run(
                stopCfg, &cancelStop, {}, [&](const std::shared_ptr<const FieldSlice>& frame) {
                    if (frame && frame->x >= 18.0 - 1.0e-9)
                        cancelStop.store(true);
                });
            bool xsOk = stopped.canceled && !stopped.ok && stopped.slices.size() == 3;
            if (xsOk) {
                for (size_t i = 0; i < stopped.slices.size(); ++i) {
                    const FieldSlice& s = stopped.slices[i];
                    xsOk = xsOk && std::abs(s.x - (5.0 + 5.0 * static_cast<double>(i))) < 1.0e-9 &&
                           !s.values.empty();
                    for (double v : s.values)
                        xsOk = xsOk && std::isfinite(v);
                }
            }
            check(xsOk, "Отражения: остановка сохраняет срезы до пройденной дальности",
                  "отменён=" + std::to_string(stopped.canceled ? 1 : 0) +
                      ", срезов=" + std::to_string(stopped.slices.size()));
        }

        // Непрозрачная сфера: доля ячейки по X в каждой поперечной трубке
        // набирает не больше единицы, поэтому сумма Δf ≤ 1.
        {
            SolverConfig sc = cfg;
            sc.object.shape = ObjectShape::Sphere;
            sc.object.radius = 5.0;
            sc.object.sizeX = sc.object.sizeY = sc.object.sizeZ = 0.0;
            sc.object.reflectionPasses = 2;
            const SolverResult sr = PweSolver().run(sc);
            check(sr.ok, "Отражения: два прохода для сферы завершены", sr.error);

            ObjectConfig oc = sc.object;
            const ObjectGeometry g = prepareObject(oc, sc.terrain, sc.frequencyHz);
            bool sumOk = true;
            double maxSum = 0.0;
            for (double y : {-2.0, 0.0, 2.0}) {
                for (double z : {3.0, 8.0}) {
                    double prev = 0.0;
                    double sum = 0.0;
                    for (double x = sc.x0; x <= sc.xMax; x += 0.25) {
                        const double f = objectFraction(g, x, y, 0.0, z, sc.grid.dy, sc.grid.dz);
                        sum += std::max(0.0, f - prev);
                        prev = f;
                    }
                    maxSum = std::max(maxSum, sum);
                    if (sum > 1.0 + 1.0e-9)
                        sumOk = false;
                }
            }
            check(sumOk, "Отражения: сфера не даёт двойного счёта Δf",
                  "макс сумма Δf = " + std::to_string(maxSum));
        }

        // Перенос источника отражения с уточнённой сетки на базовую:
        // спектральное обрезание давало звон Гиббса от тонкого кольцевого
        // источника по всей плоскости, поэтому источник переносится
        // консервативным локальным усреднением без хвостов на периферии.
        {
            const int fn = 64;
            const int cn = 32;
            std::vector<Complex> fine(static_cast<size_t>(fn) * fn, Complex(0.0, 0.0));
            for (int j = 20; j <= 21; ++j)
                for (int m = 20; m <= 21; ++m)
                    fine[static_cast<size_t>(j) * fn + m] = Complex(1.0, 0.5);
            std::vector<Complex> coarse;
            detail::downsampleSourceConservative(fine, fn, fn, coarse, cn, cn);
            bool local = true;
            double sumFine = 0.0;
            double sumCoarse = 0.0;
            for (int j = 0; j < fn; ++j)
                for (int m = 0; m < fn; ++m)
                    sumFine += std::abs(fine[static_cast<size_t>(j) * fn + m]);
            for (int j = 0; j < cn; ++j) {
                for (int m = 0; m < cn; ++m) {
                    const Complex v = coarse[static_cast<size_t>(j) * cn + m];
                    sumCoarse += std::abs(v);
                    if (std::abs(v) > 0.0 && ((j != 10 && j != 11) || (m != 10 && m != 11)))
                        local = false;
                }
            }
            check(local, "Отражения: перенос источника не даёт хвостов по плоскости");
            check(std::abs(sumCoarse * 4.0 - sumFine) < 1.0e-12,
                  "Отражения: перенос источника сохраняет интегральную амплитуду",
                  "сумма " + std::to_string(sumCoarse * 4.0) + " вместо " +
                      std::to_string(sumFine));

            std::vector<Complex> imp(static_cast<size_t>(cn) * cn, Complex(0.0, 0.0));
            imp[10 * cn + 10] = Complex(1.0, 0.0);
            detail::smoothSourceField(imp, cn, cn);
            check(std::abs(imp[10 * cn + 10] - Complex(0.25, 0.0)) < 1.0e-12 &&
                      std::abs(imp[10 * cn + 11] - Complex(0.125, 0.0)) < 1.0e-12 &&
                      std::abs(imp[11 * cn + 11] - Complex(0.0625, 0.0)) < 1.0e-12 &&
                      std::abs(imp[5 * cn + 5]) == 0.0,
                  "Отражения: сглаживание источника — биномиальное ядро 3×3");

            // Понижение поля с уточнённой сетки на базовую: резкое спектральное
            // обрезание даёт звон Гиббса от мелкомасштабной структуры в объекте
            // (на срезе — «крест» вдоль осей Y и Z на уровне −50…−60 дБ).
            // Плавный спад на краю полосы оставляет поле вне объекта гладким.
            // Проверяем также S = 4, несимметричные сетки (dNy != dNz) и
            // понижение только по одной оси.
            {
                auto fillDiskField = [](std::vector<Complex>& f, int fny, int fnz, double width,
                                        double radius, double phase) {
                    f.assign(static_cast<size_t>(fny) * fnz, Complex(0.0, 0.0));
                    for (int j = 0; j < fny; ++j) {
                        for (int m = 0; m < fnz; ++m) {
                            const double y = j - fny / 2;
                            const double z = m - fnz / 2;
                            double re = std::exp(-(y * y + z * z) / (width * width));
                            double im = 0.0;
                            const double r2 = y * y + z * z;
                            if (r2 <= radius * radius) {
                                const double ph =
                                    phase * std::sqrt(std::max(radius * radius - r2, 0.0)) / radius;
                                const double c = std::cos(ph);
                                const double s = std::sin(ph);
                                const double nr = re * c;
                                im = re * s;
                                re = nr;
                            }
                            f[static_cast<size_t>(j) * fnz + m] = Complex(re, im);
                        }
                    }
                };

                auto checkResample = [&](const std::string& label, int fny, int fnz, int cny,
                                         int cnz, double width, double radius, double phase,
                                         double maxRatio) {
                    std::vector<Complex> fine;
                    fillDiskField(fine, fny, fnz, width, radius, phase);
                    std::vector<Complex> coarse;
                    detail::resampleGridField(fine, fny, fnz, coarse, cny, cnz, 1);
                    double peak = 0.0;
                    for (const Complex& v : coarse)
                        peak = std::max(peak, std::abs(v));
                    double periph = 0.0;
                    for (int j = 0; j < cny; ++j) {
                        for (int m = 0; m < cnz; ++m) {
                            const double ny =
                                std::abs((j - cny / 2) / (0.5 * static_cast<double>(cny)));
                            const double nz =
                                std::abs((m - cnz / 2) / (0.5 * static_cast<double>(cnz)));
                            if (std::max(ny, nz) >= 0.75)
                                periph = std::max(
                                    periph, std::abs(coarse[static_cast<size_t>(j) * cnz + m]));
                        }
                    }
                    const double ratio = (peak > 0.0) ? periph / peak : 1.0;
                    check(ratio < maxRatio,
                          "Объект: понижение сетки (" + label + ") не даёт звона Гиббса «крестом»",
                          "хвост " + std::to_string(20.0 * std::log10(std::max(ratio, 1.0e-30))) +
                              " дБ");

                    // Плавный край полосы не должен искажать гладкое поле,
                    // разрешённое базовой сеткой: результат совпадает с отсчётами
                    // мелкого поля в узлах грубой сетки.
                    for (int j = 0; j < fny; ++j) {
                        for (int m = 0; m < fnz; ++m) {
                            const double y = j - fny / 2;
                            const double z = m - fnz / 2;
                            fine[static_cast<size_t>(j) * fnz + m] =
                                Complex(std::exp(-(y * y + z * z) / (width * width)), 0.0);
                        }
                    }
                    detail::resampleGridField(fine, fny, fnz, coarse, cny, cnz, 1);
                    const int sy = fny / cny;
                    const int sz = fnz / cnz;
                    double smoothErr = 0.0;
                    for (int j = 0; j < cny; ++j)
                        for (int m = 0; m < cnz; ++m)
                            smoothErr = std::max(
                                smoothErr,
                                std::abs(coarse[static_cast<size_t>(j) * cnz + m] -
                                         fine[static_cast<size_t>(sy * j) * fnz + sz * m]));
                    // Окно спада начинается с 0.55 новой частоты Найквиста,
                    // поэтому допуск учитывает лёгкое ослабление хвоста
                    // гауссова спектра (ошибка порядка 1e-4…3e-4).
                    check(smoothErr < 5.0e-4,
                          "Объект: понижение сетки (" + label + ") сохраняет гладкое поле",
                          "ошибка " + std::to_string(smoothErr));
                };

                checkResample("×2", 64, 64, 32, 32, 10.0, 4.0, 20.0, 0.006);
                checkResample("S=4", 128, 128, 32, 32, 20.0, 8.0, 20.0, 0.006);
                checkResample("S=4, 128×64→32×16, несимметричная", 128, 64, 32, 16, 10.0, 8.0, 20.0,
                              0.04);
                checkResample("Y×4, Z без изменения, 64×64→16×64", 64, 64, 16, 64, 10.0, 4.0, 20.0,
                              0.03);
            }

            // Чётное продолжение по Z при повышении сетки: поле на земле
            // m = 0 (ненулевое значение и ненулевая производная) не должно
            // давать разрыва с верхней границей и краевого звона Гиббса.
            // На кратных узлах значения совпадают точно, а в приземных
            // промежуточных узлах интерполяция близка к аналитической.
            for (int S : {2, 4}) {
                const int cNy = 64;
                const int cNz = 64;
                const double dy = 0.2;
                const double dz = 0.2;
                const double w = 8.0 * dy;
                const double alpha = 0.2;
                const double beta = 1.5;
                auto analytic = [&](double y, double z) {
                    const double env = std::exp(-(y * y) / (w * w)) * std::exp(-alpha * z);
                    return env * Complex(std::cos(beta * z), std::sin(beta * z));
                };
                std::vector<Complex> coarse(static_cast<size_t>(cNy) * cNz);
                for (int j = 0; j < cNy; ++j) {
                    const double y = (j - cNy / 2) * dy;
                    for (int m = 0; m < cNz; ++m)
                        coarse[static_cast<size_t>(j) * cNz + m] = analytic(y, m * dz);
                }
                const int fNy = cNy * S;
                const int fNz = cNz * S;
                const double fdy = dy / S;
                const double fdz = dz / S;
                std::vector<Complex> fine;
                detail::resampleGridField(coarse, cNy, cNz, fine, fNy, fNz, 1);
                double nodeErr = 0.0;
                for (int j = 0; j < cNy; ++j)
                    for (int m = 0; m < cNz; ++m)
                        nodeErr = std::max(nodeErr,
                                           std::abs(fine[static_cast<size_t>(S * j) * fNz + S * m] -
                                                    coarse[static_cast<size_t>(j) * cNz + m]));
                check(nodeErr < 1.0e-9,
                      "Объект: повышение сетки ×" + std::to_string(S) +
                          " сохраняет узлы поля у земли",
                      "ошибка " + std::to_string(nodeErr));
                double nearErr = 0.0;
                double nearMax = 0.0;
                for (int j = 0; j < fNy; ++j) {
                    const double y = (j - fNy / 2) * fdy;
                    for (int m = 1; m <= 4 * S && m < fNz; ++m) {
                        const double z = m * fdz;
                        const Complex v = fine[static_cast<size_t>(j) * fNz + m];
                        nearErr = std::max(nearErr, std::abs(v - analytic(y, z)));
                        nearMax = std::max(nearMax, std::abs(v));
                    }
                }
                check(nearErr < 0.05 && nearMax < 1.05,
                      "Объект: повышение сетки ×" + std::to_string(S) +
                          " не даёт краевого звона Гиббса у земли",
                      "ошибка " + std::to_string(nearErr) +
                          ", макс |u|=" + std::to_string(nearMax));
            }

            // Понижение сетки с физическими параметрами: изотропный
            // радиальный срез по κ подавляет осевые лучи «креста» от
            // локализованного волнового пакета.
            {
                const int fNy = 256;
                const int fNz = 256;
                const int cNy = 64;
                const int cNz = 64;
                const double fdy = 0.125;
                const double fdz = 0.125;
                const double dy = 0.5;
                const double dz = 0.5;
                const double k0 = 4.0;
                const double sigma = 1.2;
                const double kyCarrier = 0.8;
                std::vector<Complex> fine(static_cast<size_t>(fNy) * fNz);
                for (int j = 0; j < fNy; ++j) {
                    const double y = (j - fNy / 2) * fdy;
                    for (int m = 0; m < fNz; ++m) {
                        const double z = (m - fNz / 2) * fdz;
                        const double env = std::exp(-(y * y + z * z) / (2.0 * sigma * sigma));
                        const double ph = kyCarrier * y;
                        fine[static_cast<size_t>(j) * fNz + m] =
                            env * Complex(std::cos(ph), std::sin(ph));
                    }
                }
                std::vector<Complex> coarse;
                detail::resampleGridField(fine, fNy, fNz, coarse, cNy, cNz, 1, k0, dy, dz);
                double peak = 0.0;
                for (const Complex& v : coarse)
                    peak = std::max(peak, std::abs(v));
                const int jc = cNy / 2;
                const int mc = cNz / 2;
                double periph = 0.0;
                for (int m = 0; m < cNz; ++m)
                    if (std::abs(m - mc) >= 12)
                        periph =
                            std::max(periph, std::abs(coarse[static_cast<size_t>(jc) * cNz + m]));
                for (int j = 0; j < cNy; ++j)
                    if (std::abs(j - jc) >= 12)
                        periph =
                            std::max(periph, std::abs(coarse[static_cast<size_t>(j) * cNz + mc]));
                const double ratio = peak > 0.0 ? periph / peak : 1.0;
                const double db = 20.0 * std::log10(std::max(ratio, 1.0e-30));
                check(db < -70.0,
                      "Объект: радиальный срез подавляет осевой «крест» при понижении сетки",
                      "фон " + std::to_string(db) + " дБ от пика");
            }

            // Многопоточный перенос поля должен совпадать с однопоточным.
            {
                const int fNy = 128;
                const int fNz = 128;
                const int cNy = 32;
                const int cNz = 32;
                const double fdy = 0.1;
                const double fdz = 0.1;
                const double dy = 0.4;
                const double dz = 0.4;
                std::vector<Complex> fine(static_cast<size_t>(fNy) * fNz);
                for (int j = 0; j < fNy; ++j) {
                    const double y = (j - fNy / 2) * fdy;
                    for (int m = 0; m < fNz; ++m) {
                        const double z = m * fdz;
                        const double env = std::exp(-(y * y + z * z) / (2.0 * 0.8 * 0.8));
                        const double ph = 2.0 * y + z;
                        fine[static_cast<size_t>(j) * fNz + m] =
                            env * Complex(std::cos(ph), std::sin(ph));
                    }
                }
                std::vector<Complex> down1;
                std::vector<Complex> down4;
                detail::resampleGridField(fine, fNy, fNz, down1, cNy, cNz, 1, 3.0, dy, dz);
                detail::resampleGridField(fine, fNy, fNz, down4, cNy, cNz, 4, 3.0, dy, dz);
                double diffDown = 0.0;
                for (size_t i = 0; i < down1.size(); ++i)
                    diffDown = std::max(diffDown, std::abs(down1[i] - down4[i]));
                check(diffDown < 1.0e-12, "Объект: понижение сетки не зависит от числа потоков",
                      "макс разность " + std::to_string(diffDown));

                std::vector<Complex> up1;
                std::vector<Complex> up4;
                detail::resampleGridField(fine, fNy, fNz, up1, 2 * fNy, 2 * fNz, 1);
                detail::resampleGridField(fine, fNy, fNz, up4, 2 * fNy, 2 * fNz, 4);
                double diffUp = 0.0;
                for (size_t i = 0; i < up1.size(); ++i)
                    diffUp = std::max(diffUp, std::abs(up1[i] - up4[i]));
                check(diffUp < 1.0e-12, "Объект: повышение сетки не зависит от числа потоков",
                      "макс разность " + std::to_string(diffUp));
            }
        }

        // Диэлектрическая сфера с автоуточнением и двумя проходами:
        // сочетание уточнённой сетки внутри объекта и сбора отражений.
        {
            SolverConfig gc = cfg;
            gc.antenna.height = 7.0;
            gc.antenna.beamWidthYDeg = 3.0;
            gc.antenna.beamWidthZDeg = 3.0;
            gc.object.shape = ObjectShape::Sphere;
            gc.object.radius = 3.0;
            gc.object.baseZ = 3.5;
            gc.object.opaque = false;
            gc.object.epsR = 4.0;
            gc.object.sigma = 0.0;
            gc.object.reflectionPasses = 2;
            gc.x0 = 10.0;
            gc.xMax = 19.0;
            gc.sliceRanges = {11.0, 15.0};
            if (!fullTestsEnabled()) {
                gc.object.radius = 1.5;
                gc.object.epsR = 2.5;
                gc.x0 = 12.0;
                gc.xMax = 17.5;
                gc.sliceRanges = {12.5, 15.0};
            }
            const SolverResult gr = PweSolver().run(gc);
            bool finiteVals = gr.ok && gr.objectRefineFactor >= 2 && gr.slices.size() == 2;
            if (finiteVals) {
                for (const FieldSlice& sl : gr.slices)
                    for (double v : sl.values)
                        finiteVals = finiteVals && std::isfinite(v);
            }
            check(finiteVals, "Отражения: сфера с автоуточнением и двумя проходами завершена",
                  gr.error + ", фактор=" + std::to_string(gr.objectRefineFactor));
            if (finiteVals) {
                // Срез 15 м лежит внутри сферы, а кадры живой карты приходятся
                // на уточнённый участок: ленивая синхронизация базовой сетки
                // должна дать те же срезы, что и прогон без кадров. Живая
                // карта работает только на первом проходе, поэтому проверяем
                // однопроходную копию.
                SolverConfig gcLive = gc;
                gcLive.object.reflectionPasses = 1;
                const SolverResult ref = PweSolver().run(gcLive);
                std::vector<double> frameX;
                const SolverResult withLive =
                    PweSolver().run(gcLive, nullptr, {}, [&](std::shared_ptr<const FieldSlice> s) {
                        frameX.push_back(s->x);
                    });
                bool same = ref.ok && withLive.ok && ref.steps == withLive.steps &&
                            ref.slices.size() == withLive.slices.size();
                if (same) {
                    for (size_t i = 0; i < ref.slices.size() && same; ++i)
                        same = ref.slices[i].values == withLive.slices[i].values;
                }
                check(same && !frameX.empty(),
                      "Отражения: живая карта на уточнённой сетке сферы не меняет срезы",
                      "кадров " + std::to_string(frameX.size()));
            }
        }

        // Три прохода: расчёт устойчив, срезы конечны. На обратном проходе
        // волна идёт вдоль −x, поэтому отражают только грани с n_x > 0.
        // У одиночной выпуклой стенки впереди источника таких граней на пути
        // обратной волны нет: она уходит от передней стенки (n_x < 0), и
        // проход 3 не должен получать ложных источников с передней грани.
        SolverConfig twoCmpCfg = cfg;
        twoCmpCfg.object.reflectionPasses = 2;
        twoCmpCfg.sliceRanges = {11.0, 20.0};
        const SolverResult twoCmp = PweSolver().run(twoCmpCfg);

        SolverConfig threeCfg = cfg;
        threeCfg.object.reflectionPasses = 3;
        threeCfg.sliceRanges = {11.0, 20.0};
        const SolverResult three = PweSolver().run(threeCfg);
        bool finite =
            three.ok && three.slices.size() == 2 && twoCmp.ok && twoCmp.slices.size() == 2;
        if (finite) {
            for (const FieldSlice& s : three.slices) {
                for (double v : s.values)
                    if (!std::isfinite(v))
                        finite = false;
            }
        }
        check(finite, "Отражения: три прохода устойчивы", three.error + " / " + twoCmp.error);

        if (finite) {
            auto sliceMaxDiff = [](const FieldSlice& a, const FieldSlice& b) {
                if (a.values.size() != b.values.size())
                    return 1.0e300;
                double d = 0.0;
                for (size_t i = 0; i < a.values.size(); ++i)
                    d = std::max(d, std::abs(static_cast<double>(a.values[i]) - b.values[i]));
                return d;
            };
            const double frontDiff = sliceMaxDiff(three.slices[0], twoCmp.slices[0]);
            const double behindDiff = sliceMaxDiff(three.slices[1], twoCmp.slices[1]);
            check(frontDiff < 1.0e-6 && behindDiff < 1.0e-6,
                  "Отражения: обратная волна не переотражается от передней стенки",
                  "разница 2/3 проходов: перед объектом " + std::to_string(frontDiff) +
                      " дБ, за объектом " + std::to_string(behindDiff) + " дБ");

            // Направление падения на обратном проходе: волна идёт вдоль −x
            // и отражает грань с n_x > 0, а не переднюю с n_x < 0.
            const ObjectGeometry rg = prepareObject(cfg.object, cfg.terrain, cfg.frequencyHz);
            const Complex rBackFace = objectReflectionCoeff(
                rg, Polarization::Horizontal, Vec3{1.0, 0.0, 0.0}, Vec3{-1.0, 0.0, 0.0});
            const Complex rFrontFace = objectReflectionCoeff(
                rg, Polarization::Horizontal, Vec3{-1.0, 0.0, 0.0}, Vec3{-1.0, 0.0, 0.0});
            check(std::abs(rBackFace - Complex(-1.0, 0.0)) < 1.0e-12 &&
                      std::abs(rFrontFace) < 1.0e-12,
                  "Отражения: обратная волна отражается от грани с n_x > 0",
                  "R(n_x=+1)=" + std::to_string(std::abs(rBackFace)) +
                      ", R(n_x=−1)=" + std::to_string(std::abs(rFrontFace)));

            // Фазовые множители проходов: инъекция 1→2 и 2→3 в одной точке
            // взаимно сопряжены, а произведение с множителем среза обратного
            // прохода даёт набег 2·k0·(x_inj − x) — путь туда и обратно.
            const double k0 = 2.0 * kPi * cfg.frequencyHz / kSpeedOfLight;
            const double xInj = 13.5;
            const double xSlice = 11.0;
            const Complex ph12 = reflectionPhaseForwardToBackward(k0, cfg.xMax, xInj);
            const Complex ph23 = reflectionPhaseBackwardToForward(k0, cfg.xMax, xInj);
            const Complex phSlice = reflectionPhaseBackwardSlice(k0, cfg.xMax, xSlice);
            const Complex roundTrip =
                Complex(std::cos(2.0 * k0 * (xInj - xSlice)), std::sin(2.0 * k0 * (xInj - xSlice)));
            check(std::abs(ph12 * ph23 - Complex(1.0, 0.0)) < 1.0e-12 &&
                      std::abs(ph12 * phSlice - roundTrip) < 1.0e-12,
                  "Отражения: фазовые множители проходов согласованы");
        }

        // Диэлектрический параллелепипед: внутреннее отражение от задней
        // грани возвращает волну в обратный проход, а повторное отражение
        // от передней даёт вклад в проход 3 ЗА объектом. В отличие от
        // непрозрачной стенки, здесь проход 3 меняет поле за объектом.
        {
            SolverConfig dc = cfg;
            dc.sliceRanges = {8.0, 20.0};
            dc.xMax = 24.0;
            dc.antenna.height = 10.0;
            dc.antenna.beamWidthYDeg = 20.0;
            dc.antenna.beamWidthZDeg = 20.0;
            dc.maxCells = static_cast<long long>(dc.grid.ny) * dc.grid.nz;
            dc.object.opaque = false;
            dc.object.epsR = 4.0;
            dc.object.sigma = 0.0;
            dc.object.sizeZ = 14.0;
            dc.object.centerX = 14.0;
            dc.object.sizeX = 2.0;
            dc.object.sizeY = 8.0;

            SolverConfig d1 = dc;
            d1.object.reflectionPasses = 1;
            SolverConfig d2 = dc;
            d2.object.reflectionPasses = 2;
            SolverConfig d3 = dc;
            d3.object.reflectionPasses = 3;
            const SolverResult r1 = PweSolver().run(d1);
            const SolverResult r2 = PweSolver().run(d2);
            const SolverResult r3 = PweSolver().run(d3);
            SolverConfig dAuto = dc;
            dAuto.object.reflectionPasses = 0;
            const SolverResult rAuto = PweSolver().run(dAuto);
            bool finite = r1.ok && r2.ok && r3.ok && rAuto.ok && r1.slices.size() == 2 &&
                          r2.slices.size() == 2 && r3.slices.size() == 2 &&
                          rAuto.slices.size() == 2;
            if (finite) {
                for (const SolverResult* rr : {&r1, &r2, &r3, &rAuto}) {
                    for (const FieldSlice& sl : rr->slices) {
                        for (double v : sl.values)
                            finite = finite && std::isfinite(v);
                    }
                }
            }
            auto valAt = [](const FieldSlice& sl, double y, double z) {
                int j =
                    std::clamp(static_cast<int>(std::lround((y - sl.yMin) / sl.dy)), 0, sl.ny - 1);
                int m =
                    std::clamp(static_cast<int>(std::lround((z - sl.zMin) / sl.dz)), 0, sl.nz - 1);
                return static_cast<double>(sl.values[static_cast<size_t>(j) * sl.nz + m]);
            };
            double upDiff = 0.0;
            double behindDiff = 0.0;
            if (finite) {
                upDiff = std::abs(valAt(r2.slices[0], 0.0, 10.0) - valAt(r1.slices[0], 0.0, 10.0));
                behindDiff =
                    std::abs(valAt(r3.slices[1], 0.0, 10.0) - valAt(r2.slices[1], 0.0, 10.0));
            }
            check(finite && upDiff > 0.05 && behindDiff > 0.01,
                  "Отражения: диэлектрик даёт внутреннее отражение и вклад за объектом",
                  "разница перед объектом " + std::to_string(upDiff) + " дБ, за объектом " +
                      std::to_string(behindDiff) + " дБ (" + r1.error + " / " + r2.error + " / " +
                      r3.error + ")");
            check(finite && rAuto.reflectionPassesUsed > 3 &&
                      rAuto.reflectionPassesUsed <= kAutoReflectionMaxPasses,
                  "Отражения: авто-режим диэлектрика продолжает циклы Фабри–Перо",
                  "проходов=" + std::to_string(rAuto.reflectionPassesUsed) + " / " + rAuto.error);
        }
    }

    // ------------------------------------------------------------------
    // Несколько крупных объектов в одной области: поле считается со всеми,
    // список главнее одиночного object, подсказка видит оба и берёт максимум
    // проходов отражения.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 64;
        cfg.grid.nz = 64;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.2;
        cfg.xMax = 40.0;
        cfg.dx = 1.0;
        cfg.antenna.height = 8.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 20.0;
        cfg.antenna.beamWidthZDeg = 20.0;
        cfg.sorMaxIter = 80;
        cfg.sliceRanges = {35.0};
        cfg.maxCells = static_cast<long long>(cfg.grid.ny) * cfg.grid.nz;

        ObjectConfig a;
        a.enabled = true;
        a.shape = ObjectShape::Box;
        a.centerX = 12.0;
        a.centerY = 0.0;
        a.baseZ = 0.0;
        a.sizeX = 4.0;
        a.sizeY = 8.0;
        a.sizeZ = 10.0;
        a.opaque = true;
        ObjectConfig b;
        b.enabled = true;
        b.shape = ObjectShape::Box;
        b.centerX = 26.0;
        b.centerY = 0.0;
        b.baseZ = 0.0;
        b.sizeX = 4.0;
        b.sizeY = 6.0;
        b.sizeZ = 8.0;
        b.epsR = 4.0;
        b.sigma = 0.0;
        b.opaque = false;

        cfg.objects = {a, b};
        const SolverResult both = PweSolver().run(cfg);
        cfg.objects = {a};
        const SolverResult one = PweSolver().run(cfg);
        double diff = 0.0;
        if (both.ok && one.ok && both.slices.size() == 1 && one.slices.size() == 1 &&
            both.slices[0].values.size() == one.slices[0].values.size()) {
            for (size_t i = 0; i < both.slices[0].values.size(); ++i)
                diff = std::max(diff, std::abs(static_cast<double>(both.slices[0].values[i]) -
                                               one.slices[0].values[i]));
        }
        check(both.ok && one.ok && both.slices.size() == 1 && one.slices.size() == 1 &&
                  diff > 1.0e-6,
              "Объекты: расчёт со списком из двух объектов учитывает оба",
              "разница=" + std::to_string(diff) + " / " + both.error);

        b.reflectionPasses = 2;
        a.reflectionPasses = 1;
        cfg.objects = {a, b};
        const SolverAdvice adv = adviseSolver(cfg);
        check(adv.objectCount == 2 && adv.objectReflectionPasses == 2 &&
                  std::abs(adv.objectReflectionTimeMultiplier - 1.5) < 1.0e-12,
              "Объекты: подсказка агрегирует число объектов и проходы отражения",
              "объектов=" + std::to_string(adv.objectCount) +
                  ", проходов=" + std::to_string(adv.objectReflectionPasses));

        // Расчёт с тоннелем как непрозрачной арочной оболочкой: поле проходит
        // в просвет и отличается от расчёта без объекта.
        ObjectConfig tunnel;
        tunnel.enabled = true;
        tunnel.shape = ObjectShape::Tunnel;
        tunnel.centerX = 12.0;
        tunnel.centerY = 0.0;
        tunnel.baseZ = 0.0;
        tunnel.tunnelLength = 16.0;
        tunnel.archWidth = 6.0;
        tunnel.archHeight = 2.5;
        tunnel.tunnelHeight = 6.0;
        tunnel.wallThickness = 0.5;
        tunnel.opaque = true;
        cfg.maxCells = 200000;
        cfg.objects = {tunnel};
        const SolverResult tunRes = PweSolver().run(cfg);
        cfg.objects.clear();
        cfg.object.enabled = false;
        const SolverResult emptyRes = PweSolver().run(cfg);
        double tunDiff = 0.0;
        if (tunRes.ok && emptyRes.ok && tunRes.slices.size() == 1 && emptyRes.slices.size() == 1 &&
            tunRes.slices[0].values.size() == emptyRes.slices[0].values.size()) {
            for (size_t i = 0; i < tunRes.slices[0].values.size(); ++i)
                tunDiff =
                    std::max(tunDiff, std::abs(static_cast<double>(tunRes.slices[0].values[i]) -
                                               emptyRes.slices[0].values[i]));
        }
        check(tunRes.ok && emptyRes.ok && tunRes.objectRefineFactor >= 2 && tunDiff > 1.0e-6,
              "Объекты: расчёт с тоннелем учитывает оболочку и уточняет сетку",
              "разница=" + std::to_string(tunDiff) +
                  ", factor=" + std::to_string(tunRes.objectRefineFactor) + " / " + tunRes.error);

        // МКД «свечка»: полый дом с перекрытиями и стеклянными окнами
        // проходит тот же шаг поля, что и остальные диэлектрические объекты.
        SolverConfig twCfg = baseConfig();
        twCfg.grid.ny = 64;
        twCfg.grid.nz = 64;
        twCfg.grid.dy = 0.2;
        twCfg.grid.dz = 0.2;
        twCfg.xMax = 40.0;
        twCfg.dx = 1.0;
        twCfg.antenna.height = 8.0;
        twCfg.antenna.elevationDeg = 0.0;
        twCfg.antenna.beamWidthYDeg = 20.0;
        twCfg.antenna.beamWidthZDeg = 20.0;
        twCfg.sorMaxIter = 80;
        twCfg.sliceRanges = {35.0};
        twCfg.frequencyHz = 5.0e8;
        twCfg.maxCells = twCfg.grid.ny * twCfg.grid.nz;
        ObjectConfig towerObj;
        towerObj.enabled = true;
        towerObj.shape = ObjectShape::Tower;
        towerObj.centerX = 20.0;
        towerObj.centerY = 0.0;
        towerObj.baseZ = 0.0;
        towerObj.sizeX = 6.0;
        towerObj.sizeY = 6.0;
        towerObj.floors = 4;
        towerObj.ceilingHeight = 2.5;
        towerObj.wallThickness = 0.3;
        towerObj.glazing = kTowerGlazingDouble;
        towerObj.windowWalls = 2;
        towerObj.epsR = 2.0;
        towerObj.sigma = 0.001;
        twCfg.objects = {towerObj};
        const SolverResult twRes = PweSolver().run(twCfg);
        twCfg.objects.clear();
        twCfg.object.enabled = false;
        const SolverResult twEmpty = PweSolver().run(twCfg);
        double twDiff = 0.0;
        if (twRes.ok && twEmpty.ok && twRes.slices.size() == 1 && twEmpty.slices.size() == 1 &&
            twRes.slices[0].values.size() == twEmpty.slices[0].values.size()) {
            for (size_t i = 0; i < twRes.slices[0].values.size(); ++i)
                twDiff = std::max(twDiff, std::abs(static_cast<double>(twRes.slices[0].values[i]) -
                                                   twEmpty.slices[0].values[i]));
        }
        check(twRes.ok && twEmpty.ok && twDiff > 1.0e-6,
              "Объекты: расчёт с МКД «свечка» учитывает стены, перекрытия и окна",
              "разница=" + std::to_string(twDiff) + " / " + twRes.error);

        // Отражения от тоннеля с фундаментом на наклонном рельефе:
        // проверяем уточнение точки входа xHit и нормали с наклоном земли
        // в многопроходном расчёте (прямой + обратный + прямой проходы).
        SolverConfig tunRefl = baseConfig();
        tunRefl.grid.ny = 64;
        tunRefl.grid.nz = 64;
        tunRefl.grid.dy = 0.25;
        tunRefl.grid.dz = 0.25;
        tunRefl.x0 = 10.0;
        tunRefl.xMax = 26.0;
        tunRefl.dx = 1.0;
        tunRefl.pmlWidth = 8;
        tunRefl.antenna.height = 8.0;
        tunRefl.antenna.elevationDeg = 0.0;
        tunRefl.antenna.beamWidthYDeg = 15.0;
        tunRefl.antenna.beamWidthZDeg = 15.0;
        tunRefl.terrain.kind = TerrainKind::Plane;
        tunRefl.terrain.amplitude = 2.0;
        tunRefl.terrain.slopeX = 0.15;
        tunRefl.terrain.slopeY = 0.1;
        tunRefl.sliceRanges = {11.0, 18.0};
        tunRefl.sorMaxIter = 80;

        ObjectConfig tf = tunnel;
        tf.centerX = 18.0;
        tf.tunnelLength = 10.0;
        tf.yawDeg = 25.0;
        tf.terrainFoundation = true;
        tf.opaque = false;
        tf.epsR = 5.0;
        tf.sigma = 0.01;
        tf.reflectionPasses = 3;
        if (!fullTestsEnabled()) {
            tf.tunnelLength = 4.0;
            tf.epsR = 2.5;
            tunRefl.x0 = 13.5;
            tunRefl.xMax = 22.5;
            tunRefl.sliceRanges = {14.0, 18.0};
        }
        tunRefl.objects = {tf};

        const SolverResult r3 = PweSolver().run(tunRefl);
        bool valsFinite = r3.ok && r3.slices.size() == 2;
        if (valsFinite) {
            for (const FieldSlice& s : r3.slices)
                for (double v : s.values)
                    valsFinite = valsFinite && std::isfinite(v);
        }
        check(valsFinite, "Объекты: многопроходные отражения от тоннеля с фундаментом на склоне",
              r3.error);
    }
}

void runWideAngleAndSlope()
{
    // ------------------------------------------------------------------
    // 4а. Широкоугольная коррекция (split-step)
    //
    // Без коррекции луч 30° уходит вниз: параксиальная модель даёт групповой
    // угол arctan(sin 30°) ≈ 26.6°, да ещё поперечная сетка добавляет ошибку.
    // С коррекцией луч должен прийти ровно в z = h + x·tan 30°, а F в пике
    // (относительно точного свободного поля) — остаться около нуля. Ошибка
    // расщепления копится вдоль трассы и падает квадратично с шагом по X: при
    // dx = 1 м к 30 м набегает +0.55 дБ, при dx = 0.25 м — +0.37 дБ.
    // По умолчанию число узлов по Z вдвое меньше (128×512, 51.2 м) и трасса
    // укорочена до 20 м; полная 128×1024 и 30 м — при PWE_FULL_TESTS=1.
    // Дальнейшее огрубление сетки по Y, Z или dx уводит F в пике к 0.5–0.6 дБ
    // и не проходит порог.
    // ------------------------------------------------------------------
    {
        const bool full = fullTestsEnabled();
        const double xMax = full ? 30.0 : 20.0;
        auto runAt30 = [full, xMax](bool wide) {
            SolverConfig cfg = baseConfig();
            cfg.grid.ny = 128;
            cfg.grid.dy = 0.1;
            cfg.grid.nz = full ? 1024 : 512; // 51.2 м: луч 30° не задевает верхнюю PML
            cfg.grid.dz = 0.1;
            cfg.antenna.height = 30.0;
            cfg.antenna.elevationDeg = 30.0;
            cfg.antenna.beamWidthYDeg = 2.0;
            cfg.antenna.beamWidthZDeg = 2.0;
            cfg.terrain.kind = TerrainKind::Flat;
            cfg.xMax = xMax;
            cfg.dx = 0.25;
            cfg.sliceRanges = {xMax};
            cfg.exactReference = true;
            cfg.wideAngle = wide;
            return PweSolver().run(cfg);
        };

        const SolverResult par = runAt30(false);
        const SolverResult wid = runAt30(true);
        check(par.ok && wid.ok, "Широкоугольная коррекция: расчёты завершены",
              par.error + wid.error);

        const double expected = 30.0 + xMax * std::tan(30.0 * kPi / 180.0);
        auto peakOf = [](const SolverResult& r, double& z, double& f) {
            if (!r.ok || r.slices.empty())
                return;
            const FieldSlice& s = r.slices.back();
            const Peak p = findPeak(s);
            z = s.zMin + p.m * s.dz;
            const double ref = s.refDb[static_cast<size_t>(p.j) * s.nz + p.m];
            f = (ref > -1.0e29) ? p.value - ref : -1.0e30;
        };

        double zPar = 0.0, fPar = 0.0, zWid = 0.0, fWid = 0.0;
        peakOf(par, zPar, fPar);
        peakOf(wid, zWid, fWid);

        check(std::abs(zPar - expected) > 3.0, "Без коррекции луч 30° заметно уходит вниз",
              "z = " + std::to_string(zPar) + " м, ожидалось " + std::to_string(expected));
        check(std::abs(zWid - expected) < 0.3,
              "Широкоугольная коррекция: луч 30° приходит в расчётную точку",
              "z = " + std::to_string(zWid) + " м, ожидалось " + std::to_string(expected));
        check(std::abs(fWid) < 0.5, "Широкоугольная коррекция: F в пике ≈ 0",
              "F = " + std::to_string(fWid) + " дБ");
    }

    // ------------------------------------------------------------------
    // 4а1. Широкоугольная коррекция на сетке, широкой по Y
    //
    // Коррекция считается на расширенной по Z′ сетке: к nz добавляется запас
    // (не менее 16 узлов с каждой стороны), и размер БПФ по Z′ заметно
    // меньше ny. Раньше преобразование создавалось с maxN = wideNz, и при
    // ny > wideNz (например, 2048×512) расчёт падал на первом шаге с
    // «transform is larger than maxN» ещё до первого среза.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 512;
        cfg.grid.dy = 0.05;
        cfg.grid.nz = 128;
        cfg.grid.dz = 0.10;
        cfg.antenna.height = 3.0;
        cfg.xMax = 2.0;
        cfg.dx = 1.0;
        cfg.sliceRanges = {2.0};
        cfg.wideAngle = true;
        const SolverResult r = PweSolver().run(cfg);
        check(r.ok && !r.slices.empty(),
              "Широкоугольная коррекция: сетка шире по Y, чем расширенная по Z′",
              r.ok ? "срезов: " + std::to_string(r.slices.size()) : r.error);
    }

    // ------------------------------------------------------------------
    // 4а2. Спектральный учёт наклона рельефа
    //
    // Луч, параллельный плоскости, должен идти на постоянной высоте z' = 15 м.
    // Обычная разность против потока гасит его (на 20° — больше чем на 20 дБ
    // уже через 30 м), спектральный сдвиг — нет.
    // ------------------------------------------------------------------
    {
        const bool full = fullTestsEnabled();
        auto runParallel = [full](bool spectral) {
            SolverConfig cfg = baseConfig();
            cfg.grid.ny = full ? 64 : 32;
            cfg.grid.dy = full ? 0.3 : 0.6;
            cfg.pmlWidth = full ? 16 : 8;
            cfg.grid.nz = full ? 512 : 256;
            cfg.grid.dz = full ? 0.1 : 0.15;
            cfg.xMax = full ? 45.0 : 30.0;
            cfg.dx = 0.5;
            cfg.antenna.height = 15.0;
            cfg.antenna.elevationDeg = 20.0;
            cfg.antenna.beamWidthYDeg = 4.0;
            cfg.antenna.beamWidthZDeg = 2.0;
            cfg.terrain.kind = TerrainKind::Plane;
            cfg.terrain.amplitude = 0.0;
            cfg.terrain.slopeX = std::tan(20.0 * kPi / 180.0);
            cfg.terrain.slopeY = 0.0;
            cfg.sliceRanges = {cfg.xMax};
            cfg.exactReference = true;
            cfg.wideAngle = true;
            cfg.spectralSlope = spectral;
            return PweSolver().run(cfg);
        };

        const SolverResult up = runParallel(false);
        const SolverResult sp = runParallel(true);
        check(up.ok && sp.ok, "Наклон рельефа: расчёты завершены", up.error + sp.error);

        auto peakAt = [](const SolverResult& r, double& z, double& f) {
            if (!r.ok || r.slices.empty())
                return;
            const FieldSlice& s = r.slices.back();
            const Peak p = findPeak(s);
            z = s.zMin + p.m * s.dz;
            const double ref = s.refDb[static_cast<size_t>(p.j) * s.nz + p.m];
            f = (ref > -1.0e29) ? p.value - ref : -1.0e30;
        };
        double zUp = 0.0, fUp = 0.0, zSp = 0.0, fSp = 0.0;
        peakAt(up, zUp, fUp);
        peakAt(sp, zSp, fSp);

        check(std::abs(zSp - 15.0) < 0.5, "Спектральный наклон: луч идёт на постоянной высоте",
              "z' = " + std::to_string(zSp) + " м, ожидалось 15");
        check(std::abs(fSp) < 0.5, "Спектральный наклон: уровень на склоне сохраняется",
              "F = " + std::to_string(fSp) + " дБ");
        check(fUp < -20.0, "Без спектрального наклона луч на склоне гаснет",
              "F = " + std::to_string(fUp) + " дБ");
    }

    // ------------------------------------------------------------------
    // 7. Наклонная плоскость: устойчивость члена hx при постоянном наклоне
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 128;
        cfg.grid.nz = 128;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.2;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 6.0;
        cfg.antenna.beamWidthZDeg = 6.0;
        cfg.terrain.kind = TerrainKind::Plane;
        cfg.terrain.amplitude = 50.0;
        cfg.terrain.slopeX = 0.05;
        cfg.terrain.slopeY = 0.0;
        cfg.xMax = 100.0;
        cfg.sliceRanges = {100.0};
        cfg.mode = DisplayMode::AttenuationDb;
        cfg.sorMaxIter = 40;

        PweSolver solver;
        const SolverResult up = solver.run(cfg);

        cfg.terrain.slopeX = -0.05;
        const SolverResult down = solver.run(cfg);

        check(up.ok && down.ok, "Наклонная плоскость: расчёты завершены", up.error + down.error);
        if (up.ok && down.ok && !up.slices.empty() && !down.slices.empty()) {
            const FieldSlice& us = up.slices.back();
            const FieldSlice& ds = down.slices.back();
            check(us.maxDb < 30.0 && ds.maxDb < 30.0, "Наклонная плоскость: поле конечно",
                  "вверх " + std::to_string(us.minDb) + ".." + std::to_string(us.maxDb) +
                      " дБ, вниз " + std::to_string(ds.minDb) + ".." + std::to_string(ds.maxDb) +
                      " дБ");
        }
    }

    // ------------------------------------------------------------------
    // 7б. Излом рельефа: наклон и кривизна берутся по сеточному профилю
    //     h(y). На изломе клина (вершина, подошва) аналитическая h_yy
    //     равна нулю, хотя для сетки это дельта кривизны. Без неё
    //     разностный оператор теряет самосопряжённость, и на крутых
    //     изломах поле экспоненциально растёт вдоль X.
    //     Конфигурация намеренно дешёвая (128², 60 шагов): до исправления
    //     здесь было +11.0 дБ и превышение 30.1 дБ над свободным полем,
    //     после — −16.8 дБ и 2.2 дБ.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 128;
        cfg.grid.nz = 128;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.2;
        cfg.xMax = 120.0;
        cfg.dx = 2.0;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 6.0;
        cfg.antenna.beamWidthZDeg = 4.0;
        cfg.terrain.kind = TerrainKind::Wedge;
        cfg.terrain.amplitude = 10.0;
        cfg.terrain.hillCenterY = 6.0;
        cfg.terrain.wedgeBaseHalf = 10.0;
        cfg.terrain.wedgeTopHalf = 0.0;
        cfg.sliceRanges = {120.0};
        cfg.mode = DisplayMode::FieldDb;
        cfg.sorMaxIter = 80;

        PweSolver solver;
        const SolverResult result = solver.run(cfg);
        check(result.ok, "Клин с изломом: расчёт завершён", result.error);
        if (result.ok && !result.slices.empty()) {
            const FieldSlice& slice = result.slices.back();
            check(slice.maxDb < 6.0, "Клин с изломом: поле не растёт вдоль X",
                  "макс " + std::to_string(slice.maxDb) + " дБ");
            check(slice.fieldExcessDb < 12.0, "Клин с изломом: превышение над свободным полем",
                  std::to_string(slice.fieldExcessDb) + " дБ");
        }
    }

    // ------------------------------------------------------------------
    // 7г. Сеточные моды от точного наклона рельефа.
    //
    // Клин, повёрнутый на 40°, на сетке λ/3–λ/4 возбуждает моды с периодом
    // 2–4 узла. Точный сдвиг по наклону унитарен и их не гасит (в отличие от
    // разности против потока с её численной диффузией), поэтому вдоль трассы
    // остаются «полосы»; у верхнего края карты они выглядят как отражение от
    // границы. Гашение сеточных мод в спектре сдвига должно убрать их, не
    // меняя основной лепесток: до него «зубчатость» была ~71 %, после — <1 %.
    // По умолчанию по Y вдвое меньше узлов при том же физическом диапазоне
    // (dy×2); dx и dz сохраняются: их огрубление поднимает «зубчатость» выше 5 %.
    // ------------------------------------------------------------------
    {
        const bool full = fullTestsEnabled();
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = full ? 256 : 128;
        cfg.grid.nz = 512;
        cfg.grid.dy = full ? 0.09450389438279896 : 2.0 * 0.09450389438279896;
        cfg.grid.dz = 0.07004113430470048;
        cfg.xMax = 30.0;
        cfg.dx = 0.15;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 6.0;
        cfg.antenna.beamWidthZDeg = 4.0;
        cfg.terrain.kind = TerrainKind::Wedge;
        cfg.terrain.amplitude = 8.0;
        cfg.terrain.hillCenterX = 30.0;
        cfg.terrain.hillCenterY = 6.0;
        cfg.terrain.wedgeBaseHalf = 15.0;
        cfg.terrain.wedgeTopHalf = 0.0;
        cfg.terrain.wedgeAngleDeg = 40.0;
        cfg.spectralSlope = true;
        cfg.sliceRanges = {30.0};
        cfg.mode = DisplayMode::FieldDb;

        const SolverResult result = PweSolver().run(cfg);
        check(result.ok && !result.slices.empty(), "Сеточные моды: расчёт завершён", result.error);
        if (result.ok && !result.slices.empty()) {
            const FieldSlice& s = result.slices.back();
            // «Зубчатость» по Y в верхней половине среза: невязка второго
            // разностного оператора, отнесённая к амплитуде поля.
            double hi = 0.0, lo = 0.0;
            const int m0 = s.nz / 2;
            for (int m = m0; m < s.nz; ++m)
                for (int j = 1; j < s.ny - 1; ++j) {
                    auto amp = [&](int jj) {
                        return std::pow(10.0, s.values[static_cast<size_t>(jj) * s.nz + m] / 20.0);
                    };
                    const double d = amp(j) - 0.5 * (amp(j - 1) + amp(j + 1));
                    hi += d * d;
                    lo += amp(j) * amp(j);
                }
            const double tooth = 100.0 * std::sqrt(hi / std::max(lo, 1.0e-300));
            check(tooth < 5.0, "Сеточные моды: полосы у верхнего края подавлены",
                  "зубчатость " + std::to_string(tooth) + " %");
            check(s.maxDb < 6.0, "Сеточные моды: поле остаётся конечным",
                  "макс " + std::to_string(s.maxDb) + " дБ");
        }
    }

    // ------------------------------------------------------------------
    // 7б. Сценарий по умолчанию из интерфейса
    //
    // Эти же значения поперечного сечения стоят в Main.qml при запуске:
    // гребень вдоль X высотой 5 м и полушириной 6 м, антенна 10 м, сетка
    // 256×256 с dy = dz = 0.1 м. Для скорости трасса укорочена до 30 м
    // (профиль вдоль X постоянен), полные 180 м — при PWE_FULL_TESTS=1.
    // Тест страхует от того, что «Рассчитать» сразу после запуска снова
    // начнёт расходиться (при высоте 10 м наклон 1.4 — за пределами модели).
    // ------------------------------------------------------------------
    {
        const bool full = fullTestsEnabled();
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 256;
        cfg.grid.nz = 256;
        cfg.grid.dy = 0.1;
        cfg.grid.dz = 0.1;
        cfg.frequencyHz = 1.0e9;
        cfg.xMax = full ? 180.0 : 30.0;
        cfg.dx = 1.0;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.azimuthDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 6.0;
        cfg.antenna.beamWidthZDeg = 4.0;
        cfg.terrain.kind = TerrainKind::GaussianHill;
        cfg.terrain.amplitude = 5.0;
        cfg.terrain.hillCenterY = 6.0;
        cfg.terrain.hillWidth = 6.0;
        cfg.pmlWidth = 16;
        cfg.pmlStrength = 8.0;
        cfg.sorOmega = 1.0;
        cfg.sorMaxIter = 80;
        cfg.sorTol = 1.0e-5;
        if (full)
            cfg.sliceRanges = {40.0, 90.0, 180.0};
        else
            cfg.sliceRanges = {15.0, 30.0};
        cfg.mode = DisplayMode::FieldDb;

        const SolverResult result = PweSolver().run(cfg);
        check(result.ok, "Сценарий по умолчанию: расчёт завершён", result.error);
        if (result.ok && !result.slices.empty()) {
            double worstExcess = -1.0e300;
            for (const FieldSlice& slice : result.slices)
                worstExcess = std::max(worstExcess, slice.fieldExcessDb);
            check(worstExcess < 6.0,
                  "Сценарий по умолчанию: поле не превышает свободное больше 6 дБ",
                  std::to_string(worstExcess) + " дБ");
        }
    }

    // ------------------------------------------------------------------
    // 7в. Пустой список срезов
    //
    // Если пользователь не задал дальности, после расчёта должен остаться
    // один срез — на максимальной дальности. Это поведение backend
    // (parseSlices) и решателя; здесь проверяем решатель.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 64;
        cfg.grid.nz = 64;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.2;
        cfg.xMax = 30.0;
        cfg.dx = 1.0;
        cfg.terrain.kind = TerrainKind::Flat;
        cfg.sliceRanges.clear();

        const SolverResult result = PweSolver().run(cfg);
        const bool atXMax =
            result.slices.size() == 1 && std::abs(result.slices.front().x - cfg.xMax) < 1.0e-9;
        std::string detail = result.error;
        if (detail.empty()) {
            detail = "срезов " + std::to_string(result.slices.size());
            if (!result.slices.empty())
                detail += ", первый x = " + std::to_string(result.slices.front().x);
        }
        check(result.ok && atXMax, "Пустой список срезов: остаётся срез на xMax", detail);
    }

    // ------------------------------------------------------------------
    // 7г. Затухающие моды в точном опорном поле (κ > k0)
    //
    // При распространении в огибающей множитель равен
    // exp(−√(κ²−k0²)·dx) · exp(−i·k0·dx), а не чисто вещественному
    // затуханию без фазы. При dx = λ/2 фазовый множитель равен −1.
    // ------------------------------------------------------------------
    {
        SolverConfig ev = baseConfig();
        ev.grid.ny = 16;
        ev.grid.nz = 16;
        ev.grid.dy = 0.05; // шаг < λ/2, в спектре есть моды с κ > k0
        ev.grid.dz = 0.05;
        ev.frequencyHz = 1.0e9; // λ = 0.3 м
        ev.xMax = 0.15;         // ровно λ/2: exp(−i·k0·Δx) = −1
        ev.dx = 0.15;
        ev.sliceRanges = {0.15};
        ev.pmlWidth = 4; // сетка 16×16 требует PML ≤ 4 узлов
        ev.antenna.height = 0.2;
        ev.exactReference = true;
        ev.wideAngle = true;
        const SolverResult res = PweSolver().run(ev);
        check(res.ok && !res.slices.empty(),
              "Опорное поле: расчёт на сетке с затухающими модами завершён", res.error);
    }

    // ------------------------------------------------------------------
    // 7д. Сеточные моды от излома рельефа при широкоугольной коррекции.
    //
    // Клин поперёк трассы (angle = 90°) с подошвой на X = 70 м и срезом
    // через 3 м после неё: излом возбуждает высокоугловые моды у
    // κ ≈ 0.75–1.0·k0. Шаг Кранка–Николсона унитарен, PML в рабочей
    // области их не гасит, а широкоугольная коррекция разносит их к верху
    // карты: без поглощения высокоугловой части вверху по центру остаётся
    // полоса −105…−120 дБ (на 103 дБ ниже максимума) с зубчатой рябью.
    // После поглощения хвост спадает гладко, а верх карты (z' > 31 м)
    // уходит ниже −110 дБ от максимума. Сетка облегчена по Y и ширине
    // луча: клин поперёк трассы от Y не зависит, а артефакт по Z сохраняется.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 128;
        cfg.grid.nz = 512;
        cfg.grid.dy = 0.2;
        cfg.grid.dz = 0.0878146;
        cfg.frequencyHz = 1.0e9;
        cfg.x0 = 55.0;
        cfg.xMax = 73.001;
        cfg.dx = 0.895522;
        cfg.earthRadiusFactor = 0.0;
        cfg.refractivityM0 = 0.0;
        cfg.epsR = 15.0;
        cfg.sigma = 0.005;
        cfg.polarization = Polarization::Horizontal;
        cfg.autoPml = true;
        cfg.pmlTargetDb = -60.0;
        cfg.sorOmega = 1.0;
        cfg.sorMaxIter = 80;
        cfg.sorTol = 1.0e-5;
        cfg.sliceRanges = {73.0};
        cfg.mode = DisplayMode::FieldDb;
        cfg.wideAngle = true;
        cfg.spectralSlope = true;
        cfg.exactReference = false;
        cfg.antenna.pattern = AntennaPattern::Gaussian;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.azimuthDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 2.0;
        cfg.antenna.beamWidthZDeg = 4.0;
        cfg.antenna.cosinePower = 2.0;
        cfg.terrain.kind = TerrainKind::Wedge;
        cfg.terrain.amplitude = 10.0;
        cfg.terrain.hillCenterX = 90.0;
        cfg.terrain.hillCenterY = 0.0;
        cfg.terrain.hillWidthX = 45.0;
        cfg.terrain.hillWidth = 6.0;
        cfg.terrain.wedgeBaseHalf = 20.0;
        cfg.terrain.wedgeTopHalf = 0.0;
        cfg.terrain.wedgeAngleDeg = 90.0;
        cfg.terrain.roundRadius = 0.0;

        const SolverResult result = PweSolver().run(cfg);
        check(result.ok && !result.slices.empty(),
              "Излом под широкоугольной коррекцией: расчёт завершён", result.error);
        if (result.ok && !result.slices.empty()) {
            const FieldSlice& s = result.slices.back();
            double topMax = -1.0e300;
            for (int j = 0; j < s.ny; ++j)
                for (int m = 0; m < s.nz; ++m) {
                    const double z = s.zMin + m * s.dz;
                    if (z > 31.0)
                        topMax = std::max(topMax, static_cast<double>(
                                                      s.values[static_cast<size_t>(j) * s.nz + m]));
                }
            const double relTop = topMax - s.maxDb;
            check(relTop < -110.0,
                  "Излом под широкоугольной коррекцией: верх карты свободен от сеточных мод",
                  std::to_string(relTop) + " дБ от максимума (до гашения ≈ −103 дБ)");

            // Зубчатость хвоста вдоль Z′ на центральной линии (z' = 29…36 м):
            // вторая разность по узлам у мод с периодом 3–4 узла на порядок
            // больше, чем у гладкого спада.
            const int jc = s.ny / 2;
            double diff2 = 0.0;
            int count = 0;
            for (int m = 1; m + 1 < s.nz; ++m) {
                const double z = s.zMin + m * s.dz;
                if (z < 29.0 || z > 36.0)
                    continue;
                const double a = s.values[static_cast<size_t>(jc) * s.nz + m - 1];
                const double b = s.values[static_cast<size_t>(jc) * s.nz + m];
                const double c = s.values[static_cast<size_t>(jc) * s.nz + m + 1];
                const double d = a - 2.0 * b + c;
                diff2 += d * d;
                ++count;
            }
            const double rough = std::sqrt(diff2 / std::max(1, count));
            check(rough < 10.0, "Излом под широкоугольной коррекцией: рябь хвоста подавлена",
                  "среднеквадр. вторая разность " + std::to_string(rough) +
                      " дБ (до гашения ≈ 18.5 дБ)");
        }
    }

    // ------------------------------------------------------------------
    // 4г. Широкоугольная фазовая поправка к источнику отражённого прохода
    // ------------------------------------------------------------------
    {
        // Спектральный перенос на расстояние dist должен умножать
        // поперечную гармонику κ на exp(i·Δkx·dist), Δkx = √(k0²−κ²)−k0,
        // и чистить внешние края сетки.
        SolverConfig wc = baseConfig();
        wc.frequencyHz = 1.0e9;
        wc.grid.ny = 64;
        wc.grid.nz = 64;
        wc.grid.dy = 0.1;
        wc.grid.dz = 0.1;
        wc.wideAngle = true;
        wc.pmlWidth = 8;
        const double k0 = 2.0 * kPi * wc.frequencyHz / kSpeedOfLight;
        detail::GridBlock blk;
        blk.setup(wc, 1, false, false, k0);
        const int ny = blk.ny;
        const int nz = blk.nz;
        const double dy = blk.dy;
        const double dz = blk.dz;
        const int jMode = 3;
        const double ky = 2.0 * kPi * static_cast<double>(jMode) / (static_cast<double>(ny) * dy);
        const double dist = 0.5;
        const double expectedPhase = dist * (std::sqrt(k0 * k0 - ky * ky) - k0);
        const double zCenter = 0.5 * static_cast<double>(nz) * dz;
        const double width = 0.7;
        std::vector<Complex> field(static_cast<size_t>(ny) * static_cast<size_t>(nz),
                                   Complex(0.0, 0.0));
        for (int j = 0; j < ny; ++j) {
            const double y = (j - ny / 2) * dy;
            const Complex carrier(std::cos(ky * y), std::sin(ky * y));
            for (int m = 0; m < nz; ++m) {
                const double z = m * dz;
                const double w = std::exp(-std::pow((z - zCenter) / width, 2.0));
                field[static_cast<size_t>(j) * nz + m] = carrier * w;
            }
        }
        const std::vector<Complex> before = field;
        blk.applyWideAngleSourceShift(field, dist, 2);
        bool edgesZero = true;
        for (int m = 0; m < nz; ++m)
            edgesZero = edgesZero && std::norm(field[static_cast<size_t>(m)]) == 0.0 &&
                        std::norm(field[static_cast<size_t>(ny - 1) * nz + m]) == 0.0;
        for (int j = 0; j < ny; ++j)
            edgesZero =
                edgesZero && std::norm(field[static_cast<size_t>(j) * nz + (nz - 1)]) == 0.0;
        check(edgesZero, "Широкоугольный перенос источника: внешние края обнулены");
        const int jc = ny / 2;
        const int mc = nz / 2;
        const Complex ratio =
            field[static_cast<size_t>(jc) * nz + mc] / before[static_cast<size_t>(jc) * nz + mc];
        double phaseDiff = std::arg(ratio) - expectedPhase;
        while (phaseDiff > kPi)
            phaseDiff -= 2.0 * kPi;
        while (phaseDiff < -kPi)
            phaseDiff += 2.0 * kPi;
        check(std::abs(phaseDiff) < 0.05 && std::abs(std::abs(ratio) - 1.0) < 0.05,
              "Широкоугольный перенос источника: фаза гармоники совпадает с Δkx·d",
              "фаза " + std::to_string(phaseDiff) +
                  " рад, |ratio|=" + std::to_string(std::abs(ratio)));

        // Конечный сценарий: наклонённый непрозрачный параллелепипед и
        // наклонное падение с широкоугольной коррекцией.
        SolverConfig rc = baseConfig();
        rc.frequencyHz = 1.0e8;
        rc.grid.ny = 64;
        rc.grid.nz = 64;
        rc.grid.dy = 0.4;
        rc.grid.dz = 0.4;
        rc.terrain.kind = TerrainKind::Flat;
        rc.pmlWidth = 8;
        rc.xMax = 20.0;
        rc.dx = 2.0;
        rc.antenna.height = 6.0;
        rc.antenna.elevationDeg = 25.0;
        rc.antenna.beamWidthYDeg = 20.0;
        rc.antenna.beamWidthZDeg = 20.0;
        rc.sliceRanges = {3.0};
        rc.wideAngle = true;
        rc.maxCells = static_cast<long long>(rc.grid.ny) * rc.grid.nz;
        rc.object.enabled = true;
        rc.object.shape = ObjectShape::Box;
        rc.object.centerX = 12.0;
        rc.object.centerY = 0.0;
        rc.object.baseZ = 0.0;
        rc.object.sizeX = 1.0;
        rc.object.sizeY = 18.0;
        rc.object.sizeZ = 18.0;
        rc.object.yawDeg = 20.0;
        rc.object.opaque = true;
        rc.object.reflectionPasses = 2;
        const SolverResult rr = PweSolver().run(rc);
        bool finite = rr.ok && rr.slices.size() == 1;
        if (finite) {
            for (double v : rr.slices[0].values)
                finite = finite && std::isfinite(v);
        }
        check(finite, "Отражения: широкоугольная поправка на наклонной грани устойчива", rr.error);
    }
}

void runBoundaryAndPolarization()
{
    // ------------------------------------------------------------------
    // 4b. Плоская земля: фаза опорного поля и отражения от границы.
    //     Прямой и отражённый лучи складываются с разностью хода 2·z·h/x,
    //     поэтому F осциллирует по высоте с периодом λx/(2h), а максимумы
    //     стоят на z = λx(2n+1)/(4h). Это независимая проверка: опорное
    //     поле должно иметь нулевую фазу в точке, а отражение — правильный
    //     знак и фазу.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.frequencyHz = 3.0e8; // λ = 1 м
        cfg.grid.ny = 128;       // 32 м
        cfg.grid.nz = 128;       // 32 м
        cfg.grid.dy = 0.25;      // λ/4
        cfg.grid.dz = 0.25;
        cfg.xMax = 60.0;
        cfg.dx = 1.0;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 4.0;
        cfg.antenna.beamWidthZDeg = 12.0;
        cfg.terrain.kind = TerrainKind::Flat;
        cfg.sliceRanges = {60.0};
        cfg.pmlWidth = 16;
        cfg.sorMaxIter = 60;

        PweSolver solver;
        const SolverResult result = solver.run(cfg);
        check(result.ok, "Плоская земля: расчёт завершён", result.error);
        if (result.ok && !result.slices.empty()) {
            const FieldSlice& slice = result.slices.back();
            const Peak peak = findPeak(slice);

            // F вдоль вертикали в центре луча. Берём только ячейки, где
            // определено и опорное поле, и само поле: у самой земли и в
            // глубокой тени F = шум/шум и никакого отношения к лепесткам
            // не имеет.
            std::vector<double> f(static_cast<size_t>(slice.nz), -1.0e30);
            double fMin = 1.0e300;
            double fMax = -1.0e300;
            for (int m = 0; m < slice.nz; ++m) {
                const size_t i = static_cast<size_t>(peak.j) * slice.nz + m;
                const double ref = slice.refDb[i];
                const double field = slice.values[i];
                if (ref > -1.0e29 && ref > slice.refMaxDb - 40.0 && field > slice.refMaxDb - 50.0) {
                    f[static_cast<size_t>(m)] = field - ref;
                    fMin = std::min(fMin, f[static_cast<size_t>(m)]);
                    fMax = std::max(fMax, f[static_cast<size_t>(m)]);
                }
            }

            // Локальные максимумы с заметным превышением над окрестностью.
            // Выше 12 м отражённый луч уходит из ДН (угол (z+h)/x > 18°),
            // лепестки слабее 1 дБ и не отличимы от численных биений —
            // в проверку их не берём.
            constexpr double zLimit = 12.0;
            std::vector<double> zMax;
            for (int m = 2; m + 2 < slice.nz; ++m) {
                if (slice.zMin + m * slice.dz > zLimit)
                    break;
                const double a = f[static_cast<size_t>(m - 1)];
                const double b = f[static_cast<size_t>(m)];
                const double c = f[static_cast<size_t>(m + 1)];
                if (!(a > -1.0e29 && b > -1.0e29 && c > -1.0e29))
                    continue;
                double near = b;
                for (int k = std::max(0, m - 4); k <= std::min(slice.nz - 1, m + 4); ++k)
                    if (f[static_cast<size_t>(k)] > -1.0e29)
                        near = std::min(near, f[static_cast<size_t>(k)]);
                if (b >= a && b > c && b - near >= 1.0)
                    zMax.push_back(slice.zMin + m * slice.dz);
            }

            check(fMax - fMin > 4.0, "Плоская земля: лепестки видны",
                  "контраст " + std::to_string(fMax - fMin) + " дБ");
            check(zMax.size() >= 3, "Плоская земля: найдены максимумы",
                  "найдено " + std::to_string(zMax.size()));

            if (zMax.size() >= 2) {
                double gapSum = 0.0;
                for (size_t k = 1; k < zMax.size(); ++k)
                    gapSum += zMax[k] - zMax[k - 1];
                const double period = gapSum / static_cast<double>(zMax.size() - 1);
                const double expected = result.wavelength * cfg.xMax / (2.0 * cfg.antenna.height);
                check(std::abs(period - expected) < 0.15 * expected,
                      "Плоская земля: период лепестков λx/(2h)",
                      "период " + std::to_string(period) + " м, ожидалось " +
                          std::to_string(expected) + " м");

                const double firstExpected = 0.5 * expected;
                check(std::abs(zMax.front() - firstExpected) < 0.5 * expected,
                      "Плоская земля: первый максимум на λx/(4h)",
                      "z = " + std::to_string(zMax.front()) + " м, ожидалось " +
                          std::to_string(firstExpected) + " м");
            }
        }
    }

    // ------------------------------------------------------------------
    // 4b2. Коэффициент отражения от плоской земли (знак и величина
    //      импеданса). Период лепестков в 4b проверяет только фазу ≈ 180°,
    //      общую для обоих знаков при скользящем падении. Здесь измеряется
    //      сама амплитуда R: у пассивной почвы |R| < 1 и на εr = 2, θ = 40°
    //      горизонтальная и вертикальная поляризации дают разный знак
    //      (вертикальная — без переворота фазы).
    // ------------------------------------------------------------------
    {
        SolverConfig cfg;
        cfg.frequencyHz = 1.0e9;
        cfg.grid.ny = fullTestsEnabled() ? 8 : 4;
        cfg.grid.nz = 256;
        cfg.grid.dy = 0.1;
        cfg.grid.dz = 0.02;
        cfg.pmlWidth = 16;
        cfg.pmlStrength = 8.0;
        cfg.sorOmega = 1.3;
        cfg.sorMaxIter = 2000;
        cfg.sorTol = 1.0e-7;
        cfg.threads = 1;
        cfg.epsR = 2.0;
        cfg.sigma = 0.0;

        auto relativeError = [](const Complex& a, const Complex& b) {
            return std::abs(a - b) / std::max(std::abs(b), 1.0e-12);
        };
        auto phaseDiffDeg = [](const Complex& a, const Complex& b) {
            double d = std::arg(a) - std::arg(b);
            while (d > kPi)
                d -= 2.0 * kPi;
            while (d < -kPi)
                d += 2.0 * kPi;
            return std::abs(d) * 180.0 / kPi;
        };

        cfg.polarization = Polarization::Horizontal;
        const FlatReflection rh = measureFlatReflection(cfg, 40.0);
        check(rh.ok, "Отражение: горизонтальная — расчёт завершён", rh.error);
        if (rh.ok) {
            check(std::abs(rh.measured) < 1.0, "Отражение: горизонтальная |R| < 1 (пассивность)",
                  "|R| = " + std::to_string(std::abs(rh.measured)));
            check(relativeError(rh.measured, rh.expected) < 0.20,
                  "Отражение: горизонтальная |R| по Френелю",
                  "|R| = " + std::to_string(std::abs(rh.measured)) + ", ожидалось " +
                      std::to_string(std::abs(rh.expected)));
            check(phaseDiffDeg(rh.measured, rh.expected) < 15.0,
                  "Отражение: горизонтальная фаза (переворот)",
                  "arg = " + std::to_string(std::arg(rh.measured) * 180.0 / kPi) + "°, ожидалось " +
                      std::to_string(std::arg(rh.expected) * 180.0 / kPi) + "°");
        }

        cfg.polarization = Polarization::Vertical;
        const FlatReflection rv = measureFlatReflection(cfg, 40.0);
        check(rv.ok, "Отражение: вертикальная — расчёт завершён", rv.error);
        if (rv.ok) {
            check(std::abs(rv.measured) < 1.0, "Отражение: вертикальная |R| < 1 (пассивность)",
                  "|R| = " + std::to_string(std::abs(rv.measured)));
            check(relativeError(rv.measured, rv.expected) < 0.20,
                  "Отражение: вертикальная |R| = √(ε−1)/ε",
                  "|R| = " + std::to_string(std::abs(rv.measured)) + ", ожидалось " +
                      std::to_string(std::abs(rv.expected)));
            check(phaseDiffDeg(rv.measured, rv.expected) < 15.0,
                  "Отражение: вертикальная фаза (без переворота на εr = 2)",
                  "arg = " + std::to_string(std::arg(rv.measured) * 180.0 / kPi) + "°, ожидалось " +
                      std::to_string(std::arg(rv.expected) * 180.0 / kPi) + "°");
        }

        // Прямая проверка формулы импеданса: горизонтальная √(ε−1),
        // вертикальная √(ε−1)/ε, а не 1/√(ε−1).
        const double omega = 2.0 * kPi * cfg.frequencyHz;
        const Complex epsG(cfg.epsR, cfg.sigma / (omega * kEps0));
        const Complex n2 = epsG - 1.0;
        cfg.polarization = Polarization::Horizontal;
        const Complex etaH = detail::groundImpedance(cfg);
        check(std::abs(etaH - std::sqrt(n2)) < 1.0e-12, "Импеданс: горизонтальный √(ε−1)");
        cfg.polarization = Polarization::Vertical;
        const Complex etaV = detail::groundImpedance(cfg);
        check(std::abs(etaV - std::sqrt(n2) / epsG) < 1.0e-12, "Импеданс: вертикальный √(ε−1)/ε",
              "η = " + std::to_string(std::abs(etaV)) + ", ожидалось " +
                  std::to_string(std::abs(std::sqrt(n2) / epsG)));
        check(std::abs(etaV - Complex(1.0) / std::sqrt(n2)) > 1.0e-6,
              "Импеданс: вертикальный не 1/√(ε−1)");
    }

    // ------------------------------------------------------------------
    // 4b3. Геометрический множитель и поперечный член в ГУ Леонтовича.
    //
    // Проверяются сами коэффициенты дискретного условия на наклонной
    // плоскости, без длинного марша: после одного шага sorStep в
    // alphaBC/betaBC зашито bc = −i·k0·(η/√(1+hx²+hy²) − hx/(1+hx²+hy²)),
    // а в gammaBC — поперечный член hy·∂y u/(1+hx²+hy²). Прежняя запись
    // η·√(1+hx²+hy²) − hx на склоне 0.3/0.2 отличается на проценты —
    // тест её ловит.
    // ------------------------------------------------------------------
    {
        SolverConfig bc;
        bc.frequencyHz = 1.0e9;
        bc.grid.ny = 8;
        bc.grid.nz = 16;
        bc.grid.dy = 0.1;
        bc.grid.dz = 0.05;
        bc.pmlWidth = 2;
        bc.pmlStrength = 8.0;
        bc.sorOmega = 1.2;
        bc.sorMaxIter = 1;
        bc.sorTol = 1.0e-9;
        bc.threads = 1;
        bc.epsR = 15.0;
        bc.sigma = 0.005;
        bc.polarization = Polarization::Horizontal;

        const int ny = bc.grid.ny;
        const int nz = bc.grid.nz;
        const double dz = bc.grid.dz;
        const double dy = bc.grid.dy;
        const double k0 = 2.0 * kPi * bc.frequencyHz / kSpeedOfLight;
        const double hxVal = 0.3;
        const double hyVal = 0.2;

        std::vector<double> hx(static_cast<size_t>(ny), hxVal);
        std::vector<double> hy(static_cast<size_t>(ny), hyVal);
        std::vector<double> hyy(static_cast<size_t>(ny), 0.0);

        const detail::PmlStretch pmlStretch = detail::makePmlStretch(bc, ny, nz);
        detail::SorScratch scratch;
        const size_t cells = static_cast<size_t>(ny) * nz;
        scratch.maxWorkers = 1;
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
        scratch.dpBuf.assign(1, std::vector<Complex>(static_cast<size_t>(nz)));
        scratch.lineBuf.assign(1, std::vector<Complex>(static_cast<size_t>(nz)));
        scratch.dpYBuf.assign(1, std::vector<Complex>(static_cast<size_t>(ny)));
        scratch.lineYBuf.assign(1, std::vector<Complex>(static_cast<size_t>(ny)));

        std::vector<Complex> u(cells, Complex(1.0, 0.0));
        std::vector<Complex> un = u;
        double maxAbs = 0.0;
        bool converged = false;
        detail::Profile prof;
        detail::sorStep(bc, k0, 0.01, hx, hy, hyy, pmlStretch, detail::groundImpedance(bc), u, un,
                        maxAbs, converged, prof, scratch, nullptr, nullptr);

        const double norm2 = 1.0 + hxVal * hxVal + hyVal * hyVal;
        const double norm = std::sqrt(norm2);
        const Complex bcExpected =
            -Complex(0.0, 1.0) * k0 * (detail::groundImpedance(bc) / norm - hxVal / norm2);
        // Внутренние строки (PML шириной 2): invSy = 1, гашение не действует.
        bool bcOk = true;
        bool gammaOk = true;
        double worstBc = 0.0;
        double worstGamma = 0.0;
        for (int j = 2; j < ny - 2; ++j) {
            const Complex alpha = scratch.alphaBC[static_cast<size_t>(j)];
            const Complex beta = scratch.betaBC[static_cast<size_t>(j)];
            const Complex bcMeasured = (4.0 / alpha - 3.0) / (2.0 * dz);
            worstBc = std::max(worstBc, std::abs(bcMeasured - bcExpected));
            bcOk = bcOk && std::abs(bcMeasured - bcExpected) < 1.0e-9 * std::abs(bcExpected);
            // beta = −1/D, alpha = 4/D → beta должен быть −alpha/4.
            bcOk = bcOk && std::abs(beta + alpha / 4.0) < 1.0e-14;

            const Complex D = 4.0 / alpha;
            const Complex gammaExpected = (-2.0 * dz / D) * (hyVal / norm2) * (1.0 / (2.0 * dy));
            const Complex gammaMeasured = scratch.gammaBC[static_cast<size_t>(j)];
            const double gammaScale = std::max(std::abs(gammaExpected), 1.0e-30);
            worstGamma = std::max(worstGamma, std::abs(gammaMeasured - gammaExpected) / gammaScale);
            gammaOk = gammaOk && std::abs(gammaMeasured - gammaExpected) < 1.0e-9 * gammaScale;
        }
        check(bcOk, "ГУ Леонтовича: множитель η/√(1+hx²+hy²) − hx/(1+hx²+hy²)",
              "невязка " + std::to_string(worstBc));
        check(gammaOk, "ГУ Леонтовича: поперечный член hy/(1+hx²+hy²)·∂y u",
              "отн. невязка " + std::to_string(worstGamma));

        // Поперечный член обязан обнуляться на плоской земле (hy = 0).
        std::fill(hy.begin(), hy.end(), 0.0);
        std::fill(un.begin(), un.end(), Complex(1.0, 0.0));
        u.assign(cells, Complex(1.0, 0.0));
        detail::sorStep(bc, k0, 0.01, hx, hy, hyy, pmlStretch, detail::groundImpedance(bc), u, un,
                        maxAbs, converged, prof, scratch, nullptr, nullptr);
        bool zeroOnFlat = true;
        for (int j = 2; j < ny - 2; ++j)
            zeroOnFlat = zeroOnFlat && std::abs(scratch.gammaBC[static_cast<size_t>(j)]) < 1.0e-30;
        check(zeroOnFlat, "ГУ Леонтовича: поперечный член на плоской земле равен нулю");
    }

    // ------------------------------------------------------------------
    // 4b4. Источник: строка m = 0 согласуется с условием Леонтовича, а не
    //      обнуляется. Жёсткий ноль задавал бы на земле значение, не
    //      согласованное с ГУ; итерации формально сходятся, но приземная мода
    //      помнит начальное значение (проверено: два разных u₀ дают разное
    //      поле у земли даже после «сходимости»). Проверяем на низкой антенне
    //      над морской водой при вертикальной поляризации, что после
    //      applyGroundBoundary значение ненулевое и удовлетворяет тому же
    //      дискретному соотношению.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg;
        cfg.frequencyHz = 1.0e9;
        cfg.grid.ny = 16;
        cfg.grid.nz = 64;
        cfg.grid.dy = 0.1;
        cfg.grid.dz = 0.02;
        cfg.pmlWidth = 3;
        cfg.pmlStrength = 8.0;
        cfg.sorOmega = 1.3;
        cfg.sorMaxIter = 500;
        cfg.sorTol = 1.0e-11;
        cfg.threads = 1;
        cfg.epsR = 80.0;
        cfg.sigma = 4.0;
        cfg.polarization = Polarization::Vertical;

        const int ny = cfg.grid.ny;
        const int nz = cfg.grid.nz;
        const double k0 = 2.0 * kPi * cfg.frequencyHz / kSpeedOfLight;

        GridConfig grid;
        grid.ny = ny;
        grid.nz = nz;
        grid.dy = cfg.grid.dy;
        grid.dz = cfg.grid.dz;
        grid.k0 = k0;

        AntennaConfig antenna;
        antenna.height = 0.5 * kSpeedOfLight / cfg.frequencyHz;
        antenna.elevationDeg = 0.0;
        antenna.beamWidthYDeg = 10.0;
        antenna.beamWidthZDeg = 10.0;

        Fft2D fft(std::max(ny, nz));
        const SourceField source = buildSource(antenna, grid, cfg.pmlWidth, fft);

        const detail::PmlStretch pmlStretch = detail::makePmlStretch(cfg, ny, nz);
        const Complex eta = detail::groundImpedance(cfg);
        std::vector<double> hx(static_cast<size_t>(ny), 0.0);
        std::vector<double> hy(static_cast<size_t>(ny), 0.0);

        std::vector<Complex> u = source.field;
        const int jc = ny / 2;
        const Complex before = u[static_cast<size_t>(jc) * nz];
        detail::applyGroundBoundary(cfg, k0, pmlStretch, eta, hx, hy, u);
        const Complex after = u[static_cast<size_t>(jc) * nz];

        check(std::abs(after) > 1.0e-3, "Источник: u на земле не обнуляется (вертикальная, море)",
              "|u₀| = " + std::to_string(std::abs(after)));
        check(std::abs(after - before) > 1.0e-6, "Источник: ГУ меняет начальное значение на земле",
              "до " + std::to_string(std::abs(before)) + ", после " +
                  std::to_string(std::abs(after)));

        const detail::BoundaryCoefficients c = detail::boundaryCoefficients(
            cfg, k0, cfg.grid.dz, cfg.grid.dy, pmlStretch, eta, 0.0, 0.0, jc);
        const size_t row = static_cast<size_t>(jc) * nz;
        const Complex expected = c.alpha * u[row + 1] + c.beta * u[row + 2];
        check(std::abs(after - expected) < 1.0e-12,
              "Источник: начальное u на земле удовлетворяет ГУ",
              "невязка " + std::to_string(std::abs(after - expected)));
    }
}

void runThreadingAndPerf()
{
    // ------------------------------------------------------------------
    // 8. Производительность типового прогона
    //
    // Абсолютный порог ничего не говорит о машине: «60 с» — круглое число из
    // первого коммита, а один и тот же прогон занимал здесь 33 с на свободной
    // машине и 71 с под нагрузкой, из-за чего проверка мигала. Поэтому меряем
    // относительную стоимость: опорный прогон на той же сетке, шаге и рельефе,
    // но в 10 раз короче, даёт секунды на «ячейку × итерацию SOR» на этой
    // машине прямо сейчас. Типовой прогон обязан уложиться в тот же порядок —
    // это ловит лишние итерации, проходы и копирование, но не зависит от
    // скорости и загрузки машины.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.terrain.kind = TerrainKind::Sinusoid;
        cfg.terrain.amplitude = 4.0;
        cfg.terrain.period = 120.0;
        cfg.xMax = 150.0;
        cfg.sliceRanges = {150.0};

        PweSolver solver;
        const SolverResult result = solver.run(cfg);

        check(result.ok, "Типовой прогон", result.error);
        std::cout << "       λ = " << result.wavelength << " м, шагов = " << result.steps
                  << ", SOR = " << result.avgSorIterations
                  << " итер./шаг, время = " << result.elapsedSec << " с\n";

        // Опорный прогон: те же сетка и шаг, но 15 шагов вместо 150. Стоимость
        // одного шага та же, поэтому отношение «секунда на ячейку·итерацию»
        // показывает, не подорожал ли сам марш на этой машине.
        SolverConfig ref = cfg;
        ref.xMax = 15.0;
        ref.sliceRanges = {15.0};
        const SolverResult refRun = PweSolver().run(ref);

        const double cells = static_cast<double>(cfg.grid.ny) * cfg.grid.nz;
        const double work = cells * result.steps * std::max(1.0, result.avgSorIterations);
        const double refWork = cells * refRun.steps * std::max(1.0, refRun.avgSorIterations);
        const double ratio = (work > 0.0 && refWork > 0.0 && refRun.elapsedSec > 0.0)
                                 ? (result.elapsedSec / work) / (refRun.elapsedSec / refWork)
                                 : 0.0;

        std::cout << "       опорный прогон: шагов = " << refRun.steps
                  << ", SOR = " << refRun.avgSorIterations << ", время = " << refRun.elapsedSec
                  << " с, стоимость ×" << ratio << "\n";

        check(refRun.ok, "Опорный прогон", refRun.error);
        // ×3 — запас на неравномерную загрузку: марш измеряется дважды на той
        // же машине, поэтому скорость и число потоков сокращаются. Реальное
        // замедление (лишний проход, удвоение итераций) даёт заметно больше.
        check(ratio > 0.0 && ratio < 3.0, "Типовой прогон не дороже опорного на ячейку·итерацию",
              "×" + std::to_string(ratio));
    }

    // ------------------------------------------------------------------
    // 8а. Многопоточность
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 128;
        cfg.grid.nz = 64;
        cfg.xMax = 16.0;
        cfg.dx = 1.0;
        cfg.sliceRanges = {8.0, 16.0};

        cfg.threads = 2;
        const SolverResult two = PweSolver().run(cfg);
        cfg.threads = 4;
        const SolverResult four = PweSolver().run(cfg);
        cfg.threads = 1;
        const SolverResult one = PweSolver().run(cfg);

        // Параллельные прогоны должны совпадать побитово: красно-чёрный
        // порядок детерминирован, а каждый поток считает свои линии.
        bool same =
            two.ok && four.ok && two.slices.size() == four.slices.size() && two.steps == four.steps;
        if (same) {
            for (size_t i = 0; i < two.slices.size() && same; ++i) {
                const FieldSlice& a = two.slices[i];
                const FieldSlice& b = four.slices[i];
                same = a.values.size() == b.values.size();
                for (size_t k = 0; same && k < a.values.size(); ++k)
                    same = std::abs(a.values[k] - b.values[k]) < 1.0e-9;
            }
        }
        check(same, "Многопоточность: 2 и 4 потока дают одинаковое поле");

        // Последовательный режим идёт в прежнем порядке (лексикографическом),
        // поэтому промежуточные итерации отличаются; после сходимости поля
        // совпадают с точностью допуска, накопленного по трассе.
        double maxDiff = 0.0;
        bool close = one.ok && four.ok && one.slices.size() == four.slices.size();
        if (close) {
            for (size_t i = 0; i < one.slices.size(); ++i) {
                const FieldSlice& a = one.slices[i];
                const FieldSlice& b = four.slices[i];
                if (a.values.size() != b.values.size()) {
                    close = false;
                    break;
                }
                for (size_t k = 0; k < a.values.size(); ++k)
                    maxDiff =
                        std::max(maxDiff, std::abs(static_cast<double>(a.values[k]) - b.values[k]));
            }
            // Сравнение по значениям имеет смысл, только если наборы ячеек
            // совпали: иначе maxDiff остался бы нулём и замаскировал разницу.
            if (close)
                close = maxDiff < 0.2;
        }
        check(close, "Многопоточность: последовательный и параллельный режимы близки",
              std::to_string(maxDiff) + " дБ");
        std::cout << "       потоков: " << two.threads << " / " << four.threads << ", SOR "
                  << two.avgSorIterations << " / " << four.avgSorIterations << ", |Δ| = " << maxDiff
                  << " дБ\n";

        // Переключение на ходу: начали с 2 потоков, на середине марша
        // поставили 4. Поле должно совпасть с прогоном сразу на 4 потоках:
        // результат от числа потоков не зависит.
        cfg.threads = 2;
        cfg.liveThreads = std::make_shared<std::atomic<int>>(2);
        std::atomic_bool switched{false};
        const SolverResult liveThreadsRun =
            PweSolver().run(cfg, nullptr, [&](double fraction, const std::string&) {
                if (fraction >= 0.5 && !switched.exchange(true))
                    cfg.liveThreads->store(4, std::memory_order_relaxed);
            });

        bool liveSame = liveThreadsRun.ok && liveThreadsRun.slices.size() == four.slices.size();
        if (liveSame) {
            for (size_t i = 0; i < liveThreadsRun.slices.size() && liveSame; ++i) {
                const FieldSlice& a = liveThreadsRun.slices[i];
                const FieldSlice& b = four.slices[i];
                liveSame = a.values.size() == b.values.size();
                for (size_t k = 0; liveSame && k < a.values.size(); ++k)
                    liveSame = std::abs(a.values[k] - b.values[k]) < 1.0e-9;
            }
        }
        check(liveSame, "Переключение потоков на ходу: поле как при 4 потоках",
              "старт " + std::to_string(liveThreadsRun.threads) + " потоков, итог 4");
    }

    // ------------------------------------------------------------------
    // 8б. Живая карта: промежуточные срезы во время марша
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.grid.ny = 128;
        cfg.grid.nz = 64;
        cfg.grid.dy = 0.5;
        cfg.grid.dz = 0.5;
        cfg.xMax = 8.0;
        cfg.dx = 1.0;
        cfg.sliceRanges = {4.0, 8.0};
        cfg.threads = 1;

        std::vector<double> frameX;
        std::vector<std::pair<int, int>> frameSize;
        const SolverResult live =
            PweSolver().run(cfg, nullptr, {}, [&](std::shared_ptr<const FieldSlice> s) {
                frameX.push_back(s->x);
                frameSize.emplace_back(s->ny, s->nz);
            });
        check(live.ok, "Живая карта: расчёт с промежуточными кадрами", live.error);

        bool ordered = !frameX.empty();
        for (size_t i = 1; i < frameX.size(); ++i)
            ordered = ordered && frameX[i] > frameX[i - 1] + 1.0e-9;
        check(ordered, "Живая карта: кадры идут по X по возрастанию");

        // xMax = 8 м, шаг кадров 1 м: кадры на 1…7 м, последний — за метр
        // до конца трассы (на xMax уже есть итоговый срез).
        bool everyMeter = frameX.size() == 7;
        for (size_t i = 0; i < frameX.size(); ++i)
            everyMeter = everyMeter && std::abs(frameX[i] - static_cast<double>(i + 1)) < 1.0e-6;
        check(everyMeter, "Живая карта: кадр через каждый метр",
              "кадров: " + std::to_string(frameX.size()));

        bool geometry = !frameSize.empty();
        for (const auto& sz : frameSize)
            geometry = geometry && sz.first > 0 && sz.second > 0;
        check(geometry && !live.slices.empty() &&
                  frameSize.front().first == live.slices.front().ny &&
                  frameSize.front().second == live.slices.front().nz,
              "Живая карта: кадр уже обрезан по PML, как готовый срез");

        // Кадры не должны влиять на счёт: тот же прогон без них обязан дать
        // побитово те же срезы.
        const SolverResult plain = PweSolver().run(cfg);
        bool same = live.ok && plain.ok && live.slices.size() == plain.slices.size() &&
                    live.steps == plain.steps;
        if (same) {
            for (size_t i = 0; i < live.slices.size() && same; ++i)
                same = live.slices[i].values == plain.slices[i].values;
        }
        check(same, "Живая карта не меняет результат расчёта");

        // Опорное поле для кадров можно не считать: в режиме «Поле» кадр его
        // не использует, а обратное БПФ на каждый кадр — заметная работа.
        // Итоговые срезы опорное поле содержат всегда: по нему без повторного
        // счёта переключается режим вывода.
        std::atomic_bool skipRef{true};
        SolverConfig skipCfg = cfg;
        skipCfg.skipLiveReference = &skipRef;
        size_t framesWithRef = 0;
        size_t framesWithoutRef = 0;
        const SolverResult noRef =
            PweSolver().run(skipCfg, nullptr, {}, [&](std::shared_ptr<const FieldSlice> s) {
                if (s->hasReference)
                    ++framesWithRef;
                else
                    ++framesWithoutRef;
            });
        bool slicesHaveRef = noRef.ok && !noRef.slices.empty();
        for (const FieldSlice& s : noRef.slices)
            slicesHaveRef = slicesHaveRef && s.hasReference && !s.refDb.empty();
        check(noRef.ok && framesWithoutRef > 0 && framesWithRef == 0 && slicesHaveRef,
              "Живая карта: БПФ кадра пропускается, у срезов опорное поле есть");
    }
}

void runPmlAndAdvice()
{
    // ------------------------------------------------------------------
    // 9. Рефракция в стандартной атмосфере
    //
    // Модифицированный индекс m(z′) = 1 + (M₀ + z′/R_eff·10⁶)·10⁻⁶ даёт в
    // уравнении член i·k0·(z′/R_eff + M₀·10⁻⁶): наклон по высоте поднимает
    // луч над плоской землёй с радиусом R_eff, то есть на дальности x он
    // уходит вверх на x²/(2R_eff) (в реальных координатах это соответствует
    // искривлению вниз). Постоянная часть M₀ — общий фазовый набег, |u| от
    // неё не зависит (проверяется ниже).
    // Проверяем это по положению коллимированного луча: чтобы подъём был
    // заметен на короткой трассе, в тесте берётся искусственно малый
    // эффективный радиус (R_eff = 63.7 км); проверяется та же формула
    // x²/(2·R_eff), что и для стандартной атмосферы. Заодно проверяем, что
    // при earthRadiusFactor = 0 луч остаётся горизонтальным.
    // ------------------------------------------------------------------
    {
        auto run = [](double factor, double m0 = 0.0) {
            SolverConfig cfg = baseConfig();
            cfg.grid.ny = 16;
            cfg.grid.nz = 512;
            cfg.grid.dy = 4.0;
            cfg.grid.dz = 1.0;
            cfg.xMax = 600.0;
            cfg.dx = 2.0;
            cfg.antenna.height = 150.0;
            cfg.antenna.elevationDeg = 0.0;
            // Вертикальная апертура луча ≈ λ/(π·θz) ≈ 100 м: за 600 м луч
            // расплывается на ~2 м, а провис — 2.8 м, то есть меряется именно
            // рефракция. Шаг dx = 2 м держит фазу члена рефракции за шаг
            // малой (k0·z/R_eff·dx ≈ 0.1), иначе схема Кранка–Николсона сама
            // искажает набег фазы.
            cfg.antenna.beamWidthYDeg = 3.0;
            cfg.antenna.beamWidthZDeg = 0.11;
            cfg.terrain.kind = TerrainKind::Flat;
            cfg.pmlWidth = 4;
            cfg.sorMaxIter = 80;
            cfg.sliceRanges = {600.0};
            cfg.earthRadiusFactor = factor;
            cfg.refractivityM0 = m0;
            return PweSolver().run(cfg);
        };

        auto peakHeight = [](const SolverResult& res) {
            const FieldSlice& s = res.slices.front();
            const int jc = s.ny / 2;
            int mBest = 0;
            double best = -1.0e300;
            for (int m = 0; m < s.nz; ++m) {
                const double v = s.values[static_cast<size_t>(jc) * s.nz + m];
                if (v > best) {
                    best = v;
                    mBest = m;
                }
            }
            // Вершина параболы по трём точкам: точность лучше шага dz.
            double offset = 0.0;
            if (mBest > 0 && mBest + 1 < s.nz) {
                const size_t row = static_cast<size_t>(jc) * s.nz;
                const double ym = s.values[row + mBest - 1];
                const double y0 = s.values[row + mBest];
                const double yp = s.values[row + mBest + 1];
                const double den = ym - 2.0 * y0 + yp;
                if (std::abs(den) > 1.0e-9)
                    offset = std::clamp(0.5 * (ym - yp) / den, -0.5, 0.5);
            }
            return s.zMin + (mBest + offset) * s.dz;
        };

        constexpr double kFactor = 1.0e-2;
        const SolverResult flat = run(0.0);
        const SolverResult curved = run(kFactor);
        check(flat.ok && curved.ok && !flat.slices.empty() && !curved.slices.empty(),
              "Рефракция: оба расчёта завершены", curved.error + " / " + flat.error);

        if (flat.ok && curved.ok && !flat.slices.empty() && !curved.slices.empty()) {
            const double zFlat = peakHeight(flat);
            const double zCurved = peakHeight(curved);
            const double rise = zCurved - zFlat;
            const double expected = 600.0 * 600.0 / (2.0 * kFactor * kEarthRadius);

            check(std::abs(zFlat - 150.0) < 1.0,
                  "Рефракция выключена: луч остаётся на высоте запуска",
                  "z = " + std::to_string(zFlat) + " м");
            check(std::abs(rise - expected) < 0.2,
                  "Рефракция: подъём луча над плоской Землёй равен x²/(2R_eff)",
                  "подъём " + std::to_string(rise) + " м, ожидалось " + std::to_string(expected) +
                      " м");

            // M0 — постоянная часть модифицированного индекса
            // M(z') = M0 + z'/R_eff·10^6. В уравнении это общий фазовый
            // множитель exp(i·k0·M0·10^-6·x), поэтому в схему он не входит и
            // карта ослабления от M0 зависеть не должна. Проверяем по
            // стандартному M0 = 315 M-ед.
            const SolverResult withM0 = run(kFactor, 315.0);
            check(withM0.ok && !withM0.slices.empty(),
                  "Рефракция: расчёт с M₀ = 315 M-ед. завершён", withM0.error);

            if (withM0.ok && !withM0.slices.empty()) {
                const FieldSlice& a = curved.slices.front();
                const FieldSlice& b = withM0.slices.front();
                const int count = std::min(a.ny * a.nz, b.ny * b.nz);
                double maxDiff = 0.0;
                for (int i = 0; i < count; ++i)
                    maxDiff = std::max(
                        maxDiff, std::abs(static_cast<double>(a.values[static_cast<size_t>(i)]) -
                                          b.values[static_cast<size_t>(i)]));
                check(maxDiff < 1.0e-9, "M₀ не меняет |u|: карта совпадает с M₀ = 0",
                      "макс. отличие " + std::to_string(maxDiff) + " дБ");
            }
        }
    }

    // ------------------------------------------------------------------
    // Диагностика: вертикальные профили F(z) для параметров GUI по умолчанию.
    // Включается переменной окружения PWE_PROFILE.
    // ------------------------------------------------------------------
    if (std::getenv("PWE_PROFILE")) {
        SolverConfig cfg;
        cfg.grid.ny = 256;
        cfg.grid.nz = 256;
        cfg.grid.dy = 0.1;
        cfg.grid.dz = 0.1;
        cfg.frequencyHz = 1.0e9;
        cfg.xMax = 180.0;
        cfg.dx = 1.0;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 6.0;
        cfg.antenna.beamWidthZDeg = 4.0;
        cfg.terrain.kind = TerrainKind::GaussianHill;
        cfg.terrain.amplitude = 15.0;
        cfg.terrain.hillCenterY = 6.0;
        cfg.terrain.hillWidth = 2.5;
        cfg.pmlWidth = 16;
        cfg.sliceRanges = {40.0, 90.0, 180.0};

        PweSolver solver;
        const SolverResult result = solver.run(cfg);
        for (const FieldSlice& slice : result.slices) {
            for (double yProfile : {0.0, 10.0}) {
                int jc = static_cast<int>(std::lround((yProfile - slice.yMin) / slice.dy));
                jc = std::clamp(jc, 0, slice.ny - 1);
                std::cout << "[profile] x = " << slice.x << " м, y = " << yProfile
                          << " м, h = " << slice.terrain[jc] << " м\n";
                for (int m = 0; m < slice.nz; m += 10) {
                    std::cout << "  z' = " << std::fixed << std::setw(6)
                              << (slice.zMin + m * slice.dz) << "  F = " << std::setw(8)
                              << slice.values[static_cast<size_t>(jc) * slice.nz + m] << " дБ\n";
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // 11. Боковой PML: широкий луч над плоской землёй не должен давать
    //     полос по Y от отражения на боковой границе. У Gauss-луча профиль
    //     на фиксированной высоте — гладкая симметричная кривая; отражение
    //     от PML добавило бы осцилляции.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.frequencyHz = 3.0e8; // λ = 1 м
        cfg.grid.ny = 128;       // 32 м
        cfg.grid.nz = 128;
        cfg.grid.dy = 0.25;
        cfg.grid.dz = 0.25;
        cfg.xMax = 60.0;
        cfg.dx = 1.0;
        cfg.antenna.height = 10.0;
        cfg.antenna.elevationDeg = 0.0;
        cfg.antenna.beamWidthYDeg = 10.0;
        cfg.antenna.beamWidthZDeg = 8.0;
        cfg.terrain.kind = TerrainKind::Flat;
        cfg.sliceRanges = {60.0};
        cfg.pmlWidth = 16;
        cfg.sorMaxIter = 80;

        const SolverResult result = PweSolver().run(cfg);
        check(result.ok, "Боковой PML: расчёт завершён", result.error);
        if (result.ok && !result.slices.empty()) {
            const FieldSlice& s = result.slices.back();
            const int m = std::clamp(static_cast<int>(std::lround(10.0 / s.dz)), 0, s.nz - 1);
            const auto fieldAt = [&](int j) {
                return static_cast<double>(s.values[static_cast<size_t>(j) * s.nz + m]);
            };
            const int jc =
                std::clamp(static_cast<int>(std::lround((0.0 - s.yMin) / s.dy)), 0, s.ny - 1);

            double maxAsym = 0.0;
            for (int d = 1; jc - d >= 1 && jc + d < s.ny - 1; ++d)
                maxAsym = std::max(maxAsym, std::abs(fieldAt(jc - d) - fieldAt(jc + d)));

            double maxCurv = 0.0;
            for (int j = 1; j < s.ny - 1; ++j) {
                if (std::abs(s.yMin + j * s.dy) > 10.0)
                    continue;
                maxCurv =
                    std::max(maxCurv, std::abs(fieldAt(j + 1) - 2.0 * fieldAt(j) + fieldAt(j - 1)));
            }

            check(maxAsym < 1.0, "Боковой PML: профиль по Y симметричен",
                  "макс. асимметрия " + std::to_string(maxAsym) + " дБ");
            check(maxCurv < 1.0, "Боковой PML: нет полос по Y",
                  "макс. вторая разность " + std::to_string(maxCurv) + " дБ");
        }
    }

    // ------------------------------------------------------------------
    // 11а. Приземлённое затухание в боковых полосах PML.
    //
    // Боковой слой растягивает только Y, поэтому составляющая с малым k_y
    // гасится слабо, а рассеянная рельефом энергия может вернуться в рабочую
    // область. Дополнительное растяжение по Z привязано к земле: на
    // поверхности оно равно нулю, поэтому условие Леонтовича не меняется, и
    // растёт с высотой. Проверяем, что рабочая область не меняется, а в
    // полосах остаётся меньше энергии.
    // ------------------------------------------------------------------
    {
        auto runCorner = [](bool corner) {
            SolverConfig cfg = baseConfig();
            cfg.frequencyHz = 3.0e8;
            cfg.grid.ny = 128; // 32 м
            cfg.grid.nz = 128;
            cfg.grid.dy = 0.25;
            cfg.grid.dz = 0.25;
            cfg.xMax = 60.0;
            cfg.dx = 1.0;
            cfg.antenna.height = 10.0;
            cfg.antenna.elevationDeg = 2.0;
            cfg.antenna.beamWidthYDeg = 6.0;
            cfg.antenna.beamWidthZDeg = 6.0;
            // Волнистая поверхность вдоль Y: рассеивает вбок, в полосы.
            cfg.terrain.kind = TerrainKind::Sinusoid;
            cfg.terrain.amplitude = 1.5;
            cfg.terrain.period = 8.0;
            cfg.sliceRanges = {60.0};
            cfg.pmlWidth = 16;
            cfg.cropMargin = 0; // срезы вместе с полосами PML
            cfg.cornerPml = corner;
            return PweSolver().run(cfg);
        };

        const SolverResult off = runCorner(false);
        const SolverResult on = runCorner(true);
        check(off.ok && on.ok, "Приземлённый PML: расчёты завершены", off.error + on.error);

        if (off.ok && on.ok && !off.slices.empty() && !on.slices.empty()) {
            const FieldSlice& a = off.slices.back();
            const FieldSlice& b = on.slices.back();
            const int width = 16;

            // Рабочая область: суммарная мощность не должна измениться, а
            // точки в пределах 30 дБ от максимума — сдвинуться заметно.
            // Ячейки у самого стыка с полосами не сравниваем: там поле уже
            // определяется остатком поглощения, а не задачей.
            const int jIn = width + 4;
            const int jOut = a.ny - width - 4;
            const int mTop = a.nz - width - 4;
            double maxPhysDb = -1.0e300;
            for (int j = jIn; j < jOut; ++j)
                for (int m = 2; m < mTop; ++m)
                    maxPhysDb =
                        std::max(maxPhysDb,
                                 static_cast<double>(a.values[static_cast<size_t>(j) * a.nz + m]));

            const double floorDb = maxPhysDb - 30.0;
            double maxDiff = 0.0;
            int djMax = 0, dmMax = 0;
            double vaMax = 0.0, vbMax = 0.0;
            for (int j = jIn; j < jOut; ++j) {
                for (int m = 2; m < mTop; ++m) {
                    const size_t idx = static_cast<size_t>(j) * a.nz + m;
                    if (a.values[idx] < floorDb && b.values[idx] < floorDb)
                        continue;
                    const double d = std::abs(a.values[idx] - b.values[idx]);
                    if (d > maxDiff) {
                        maxDiff = d;
                        djMax = j;
                        dmMax = m;
                        vaMax = a.values[idx];
                        vbMax = b.values[idx];
                    }
                }
            }

            const auto meanPower = [&](const FieldSlice& s) {
                double sum = 0.0;
                int n = 0;
                for (int j = jIn; j < jOut; ++j)
                    for (int m = 2; m < mTop; ++m) {
                        sum += std::pow(10.0, s.values[static_cast<size_t>(j) * s.nz + m] / 10.0);
                        ++n;
                    }
                return 10.0 * std::log10(sum / std::max(1, n));
            };
            // Полосы по толщине: 0 — внешний край, width — стык с рабочей
            // областью. Приземлённое затухание работает в средней и внешней
            // части, у стыка оно по построению равно нулю.
            const auto bandPower = [&](const FieldSlice& s, int j0, int j1) {
                double sum = 0.0;
                int n = 0;
                for (int jj = j0; jj < j1; ++jj) {
                    for (int side = 0; side < 2; ++side) {
                        const int j = (side == 0) ? jj : s.ny - 1 - jj;
                        for (int m = 0; m < s.nz; ++m) {
                            sum +=
                                std::pow(10.0, s.values[static_cast<size_t>(j) * s.nz + m] / 10.0);
                            ++n;
                        }
                    }
                }
                return 10.0 * std::log10(sum / std::max(1, n));
            };

            const double physOff = meanPower(a);
            const double physOn = meanPower(b);
            const double stripeOff = bandPower(a, 0, width / 2);
            const double stripeOn = bandPower(b, 0, width / 2);

            std::cout << "       PML-полоса 0..5 " << bandPower(a, 0, 5) << " / "
                      << bandPower(b, 0, 5) << ", 5..11 " << bandPower(a, 5, 11) << " / "
                      << bandPower(b, 5, 11) << ", 11..16 " << bandPower(a, 11, 16) << " / "
                      << bandPower(b, 11, 16) << " дБ\n";

            check(maxDiff < 0.5 && std::abs(physOn - physOff) < 0.02,
                  "Приземлённый PML: рабочая область не меняется",
                  "макс. отличие " + std::to_string(maxDiff) +
                      " дБ в j = " + std::to_string(djMax) + ", m = " + std::to_string(dmMax) +
                      " (" + std::to_string(vaMax) + " / " + std::to_string(vbMax) +
                      " дБ), средняя мощность " + std::to_string(physOn) + " против " +
                      std::to_string(physOff) + " дБ");
            // Порог 0.5 дБ: после того как источник стал учитывать профиль
            // рельефа в плоскости X = 0, рассеяние в полосы на этом сценарии
            // слабее, и выигрыш углового PML на внешней половине полосы —
            // около 0.7 дБ. Значим сам эффект, а не его точная величина.
            check(stripeOn < stripeOff - 0.5, "Приземлённый PML: в боковых полосах меньше энергии",
                  "внешняя половина полосы " + std::to_string(stripeOn) + " дБ против " +
                      std::to_string(stripeOff) + " дБ без него");
        }
    }

    // ------------------------------------------------------------------
    // Автонастройка PML
    // ------------------------------------------------------------------
    {
        SolverConfig cfg = baseConfig();
        cfg.autoPml = true;
        const PmlAutoResult autoPml = tunePml(cfg);
        check(autoPml.enabled, "Авто PML: результат помечен как авто");
        const int widthCap = pmlMaxWidth(cfg.grid.ny, cfg.grid.nz);
        check(autoPml.width >= 8 && autoPml.width <= widthCap,
              "Авто PML: ширина в разумных пределах",
              "ширина " + std::to_string(autoPml.width) + " из " + std::to_string(widthCap) +
                  " узлов");
        check(autoPml.strength > 0.5 && autoPml.strength <= 4.0,
              "Авто PML: сила в эффективной зоне", "сила " + std::to_string(autoPml.strength));
        // Ожидаемое подавление считается по тому же профилю, что построится
        // (Im(1/s) = a/(1+a²)), а не по «∫a»: числа обязаны совпадать.
        const double expected =
            pmlReflectionDb(autoPml.width, autoPml.strength, std::min(cfg.grid.dy, cfg.grid.dz),
                            autoPml.designAngleDeg, cfg.frequencyHz);
        check(std::abs(expected - autoPml.expectedDb) < 0.05,
              "Авто PML: ожидаемое подавление совпадает с профилем",
              std::to_string(autoPml.expectedDb) + " вместо " + std::to_string(expected) + " дБ");
        check(autoPml.cropMargin == autoPml.width, "Авто PML: обрезка среза равна ширине слоя");

        // Толщина слоя задаётся физически, поэтому на мелкой сетке узлов
        // должно быть больше, а подавление — примерно тем же. Иначе результат
        // зависит от режима авто-сетки (черновик/обычная/точная).
        SolverConfig gridCfg = cfg;
        gridCfg.terrain.kind = TerrainKind::Flat;
        gridCfg.antenna.elevationDeg = 10.0;
        gridCfg.antenna.beamWidthYDeg = 3.0;
        gridCfg.antenna.beamWidthZDeg = 3.0;
        gridCfg.wideAngle = false;
        SolverConfig coarseCfg = gridCfg;
        coarseCfg.grid.ny = 512;
        coarseCfg.grid.nz = 512;
        coarseCfg.grid.dy = 0.1;
        coarseCfg.grid.dz = 0.1;
        SolverConfig fineCfg = gridCfg;
        fineCfg.grid.ny = 4096;
        fineCfg.grid.nz = 2048;
        fineCfg.grid.dy = 0.02;
        fineCfg.grid.dz = 0.02;
        const PmlAutoResult coarsePml = tunePml(coarseCfg);
        const PmlAutoResult finePml = tunePml(fineCfg);
        check(finePml.width > coarsePml.width, "Авто PML: на мелкой сетке слой шире (в узлах)",
              "черновик " + std::to_string(coarsePml.width) + ", точная " +
                  std::to_string(finePml.width));
        check(std::abs(finePml.expectedDb - coarsePml.expectedDb) < 8.0,
              "Авто PML: подавление не зависит от режима сетки",
              "черновик " + std::to_string(coarsePml.expectedDb) + " дБ, точная " +
                  std::to_string(finePml.expectedDb) + " дБ");

        // Расчётный угол авто-PML должен совпадать с реальной полушириной ДН:
        // у гауссовой поле «Ширина луча» — это уже 1/e-полуширина, у
        // косинусной полуширина считается из q, а не из скрытых полей.
        SolverConfig gaussian = cfg;
        gaussian.terrain.kind = TerrainKind::Flat;
        gaussian.antenna.elevationDeg = 0.0;
        gaussian.antenna.beamWidthYDeg = 10.0;
        gaussian.antenna.beamWidthZDeg = 10.0;
        const PmlAutoResult gaussianPml = tunePml(gaussian);
        check(std::abs(gaussianPml.designAngleDeg - 10.0) < 1.0e-9,
              "Авто PML: расчётный угол гауссовой ДН равен 1/e-полуширине",
              "угол " + std::to_string(gaussianPml.designAngleDeg) + "°");

        SolverConfig cosine = cfg;
        cosine.terrain.kind = TerrainKind::Flat;
        cosine.antenna.elevationDeg = 0.0;
        cosine.antenna.pattern = AntennaPattern::CosinePower;
        cosine.antenna.cosinePower = 2.0;
        cosine.antenna.beamWidthYDeg = 90.0;
        cosine.antenna.beamWidthZDeg = 90.0;
        const PmlAutoResult cosinePml = tunePml(cosine);
        const double cosineHalf = cosineHalfWidthRad(2.0) * 180.0 / 3.14159265358979323846;
        check(std::abs(cosinePml.designAngleDeg - cosineHalf) < 1.0e-9,
              "Авто PML: расчётный угол косинусной ДН равен 1/e-полуширине",
              "угол " + std::to_string(cosinePml.designAngleDeg) + "° вместо " +
                  std::to_string(cosineHalf) + "°");

        // Плоский рельеф и явно выключенный угловой PML — авто не включает его.
        SolverConfig flat = cfg;
        flat.terrain.kind = TerrainKind::Flat;
        flat.cornerPml = false;
        const PmlAutoResult flatPml = tunePml(flat);
        check(!flatPml.corner, "Авто PML: плоский рельеф не требует углового слоя");

        // Шероховатый рельеф — угловой PML включается.
        SolverConfig rough = cfg;
        rough.terrain.kind = TerrainKind::Rough;
        rough.terrain.amplitude = 3.0;
        rough.cornerPml = false;
        const PmlAutoResult roughPml = tunePml(rough);
        check(roughPml.corner, "Авто PML: шероховатый рельеф включает угловой слой");

        // Морское волнение и двумерная синусоида рассеивают энергию вбок
        // даже при пологом профиле: уклон ниже порога 0.05, но боковые
        // лепестки всё равно уходят в PML, поэтому угловой слой нужен.
        // Наклон проверяется по самой функции рельефа — тест не должен
        // проходить «за счёт» случайно крутого склона.
        const auto maxSlope = [](const TerrainConfig& terrain, const SolverConfig& c) {
            double worst = 0.0;
            const double halfY = 0.5 * static_cast<double>(c.grid.ny) * c.grid.dy;
            for (int i = 0; i <= 32; ++i) {
                const double x = c.xMax * static_cast<double>(i) / 32.0;
                for (int j = -32; j <= 32; ++j) {
                    const double y = halfY * static_cast<double>(j) / 32.0;
                    const TerrainSample s = sampleTerrain(terrain, x, y);
                    worst = std::max(worst, std::hypot(s.hx, s.hy));
                }
            }
            return worst;
        };

        SolverConfig sea = cfg;
        sea.terrain.kind = TerrainKind::Sea;
        sea.terrain.amplitude = 0.2;
        sea.terrain.period = 200.0;
        sea.terrain.seaModes = 4;
        sea.cornerPml = false;
        const double seaSlope = maxSlope(sea.terrain, sea);
        const PmlAutoResult seaPml = tunePml(sea);
        check(seaSlope < 0.05 && seaPml.corner,
              "Авто PML: морское волнение включает угловой слой при пологом уклоне",
              "наклон " + std::to_string(seaSlope) + ", угловой слой " +
                  (seaPml.corner ? "включён" : "выключен"));

        SolverConfig sine2d = cfg;
        sine2d.terrain.kind = TerrainKind::Sinusoid2D;
        sine2d.terrain.amplitude = 0.2;
        sine2d.terrain.period = 200.0;
        sine2d.terrain.periodX = 200.0;
        sine2d.cornerPml = false;
        const double sineSlope = maxSlope(sine2d.terrain, sine2d);
        const PmlAutoResult sinePml = tunePml(sine2d);
        check(sineSlope < 0.05 && sinePml.corner,
              "Авто PML: двумерная синусоида включает угловой слой при пологом уклоне",
              "наклон " + std::to_string(sineSlope) + ", угловой слой " +
                  (sinePml.corner ? "включён" : "выключен"));

        // Расчёт с авто-PML завершается и сообщает фактические параметры.
        SolverConfig run = baseConfig();
        run.autoPml = true;
        run.grid.ny = 64;
        run.grid.nz = 64;
        run.grid.dy = 0.2;
        run.grid.dz = 0.2;
        run.xMax = 20.0;
        run.dx = 2.0;
        run.sliceRanges = {20.0};
        run.sorMaxIter = 20;
        const SolverResult res = PweSolver().run(run);
        check(res.ok && !res.slices.empty(), "Авто PML: расчёт завершён", res.error);
        check(res.pml.enabled && res.pml.width > 0 && res.pml.strength > 0.0,
              "Авто PML: результат содержит параметры слоя",
              "ширина " + std::to_string(res.pml.width) + ", сила " +
                  std::to_string(res.pml.strength));
    }

    // ------------------------------------------------------------------
    // Подсказка о настройках: необходимость опций и качество PML
    //
    // Оценка идёт по геометрии, а не по полю: наклон рельефа и полный сдвиг
    // по z′ дают потери без точного наклона, угол луча — фазовую ошибку
    // параксиальной модели, а параметры слоя — ожидаемое подавление PML.
    // ------------------------------------------------------------------
    {
        // Плоская земля, узкий луч, нулевой угол места: обе опции не нужны,
        // PML по умолчанию (16 узлов, сила 8) достаточно силён.
        SolverConfig flat = baseConfig();
        flat.antenna.elevationDeg = 0.0;
        flat.antenna.beamWidthYDeg = 3.0;
        flat.antenna.beamWidthZDeg = 3.0;
        const SolverAdvice plain = adviseSolver(flat);
        check(!plain.spectralSlopeNeeded, "Подсказка: плоской земле точный наклон не нужен",
              "потери " + std::to_string(plain.slopeLossDb) + " дБ");
        check(!plain.wideAngleNeeded, "Подсказка: узкому лучу коррекция не нужна",
              "угол " + std::to_string(plain.maxAngleDeg) + "°");
        // Тонкий слой в 16 узлов при скользящем угле 3° поглощает всего
        // несколько дБ: Im(1/s) = a/(1+a²) даёт мало при sinθ → 0. Это правда,
        // и подсказка обязана её показать, а не рапортовать «−60 дБ» по
        // прежней формуле «∫a».
        check(plain.pmlWeak, "Подсказка: тонкий PML при скользящем угле отмечен слабым",
              "подавление " + std::to_string(plain.pmlSuppressionDb) + " дБ");

        // Азимутальный наклон луча: угол падения на боковой PML растёт
        // вместе с azimuthDeg, а не только с elevationDeg.
        SolverConfig azim = flat;
        azim.antenna.elevationDeg = 0.0;
        azim.antenna.azimuthDeg = 25.0;
        azim.antenna.beamWidthYDeg = 3.0;
        azim.antenna.beamWidthZDeg = 3.0;
        const PmlAutoResult azimPml = tunePml(azim);
        const SolverAdvice azimAdv = adviseSolver(azim);
        check(std::abs(azimPml.designAngleDeg - 28.0) < 1.0e-9,
              "Авто PML: азимут учитывается в расчётном угле",
              "угол " + std::to_string(azimPml.designAngleDeg) + "°");
        check(azimAdv.wideAngleNeeded && std::abs(azimAdv.maxAngleDeg - 28.0) < 1.0e-9,
              "Подсказка: азимут учитывается в угле для широкоугольной коррекции",
              "угол " + std::to_string(azimAdv.maxAngleDeg) + "°");

        // Клин 40° вдоль трассы: без точного наклона поле на склоне гибнет,
        // а угол выходит далеко за пределы параксиальной модели.
        SolverConfig wedge = flat;
        wedge.terrain.kind = TerrainKind::Wedge;
        wedge.terrain.amplitude = 12.6;
        wedge.terrain.wedgeBaseHalf = 15.0;
        wedge.terrain.wedgeTopHalf = 0.0;
        wedge.terrain.wedgeAngleDeg = 90.0;
        const SolverAdvice w = adviseSolver(wedge);
        check(w.spectralSlopeNeeded && w.spectralSlopeCritical,
              "Подсказка: клин 40° требует точный наклон",
              "наклон " + std::to_string(w.maxSlopeDeg) + "°, потери " +
                  std::to_string(w.slopeLossDb) + " дБ");
        check(std::abs(w.maxSlopeYDeg) < 1.0e-9, "Подсказка: у клина 90° поперечного наклона нет",
              "наклон по Y " + std::to_string(w.maxSlopeYDeg) + "°");
        check(w.wideAngleNeeded, "Подсказка: клин 40° требует широкоугольную коррекцию",
              "угол " + std::to_string(w.maxAngleDeg) + "°, фаза " +
                  std::to_string(w.phaseErrorDeg) + "°");

        // Тот же клин вдоль трассы: максимальный наклон теперь по Y, а не по X.
        SolverConfig wedgeY = wedge;
        wedgeY.terrain.wedgeAngleDeg = 0.0;
        const SolverAdvice wy = adviseSolver(wedgeY);
        check(std::abs(wy.maxSlopeDeg) < 1.0e-9 && std::abs(wy.maxSlopeYDeg - 40.0) < 0.1,
              "Подсказка: у клина 0° наклон считается по Y",
              "наклон по X " + std::to_string(wy.maxSlopeDeg) + "°, по Y " +
                  std::to_string(wy.maxSlopeYDeg) + "°");

        // Большой угол места на плоской земле: нужна только коррекция.
        SolverConfig steep = flat;
        steep.antenna.elevationDeg = 30.0;
        const SolverAdvice s = adviseSolver(steep);
        check(s.wideAngleNeeded && s.wideAngleCritical,
              "Подсказка: луч 30° требует широкоугольную коррекцию",
              "угол " + std::to_string(s.maxAngleDeg) + "°");
        check(!s.spectralSlopeNeeded, "Подсказка: при 30° на плоской земле наклон не нужен");

        // Почти изотропная косинусная ДН (q = 0.2): 1/e-полуширина близка к
        // 90°, а с углом места сумма upTilt + halfZ превышает π/2. Без
        // ограничения tan давал бы бесконечность или отрицательное число — и
        // оценка луча на конце трассы теряла смысл. Угол в tan ограничен 80°.
        SolverConfig isotropic = flat;
        isotropic.antenna.pattern = AntennaPattern::CosinePower;
        isotropic.antenna.cosinePower = 0.2;
        isotropic.antenna.elevationDeg = 20.0;
        isotropic.xMax = 100.0;
        const SolverAdvice iso = adviseSolver(isotropic);
        const double isoPath = std::max(isotropic.xMax - isotropic.x0, 0.0);
        const double isoLambda = kSpeedOfLight / isotropic.frequencyHz;
        const double isoTanCap = std::tan(80.0 * kPi / 180.0);
        const double isoExpectedHalfY = isoPath * isoTanCap + 0.5 * std::sqrt(isoLambda * isoPath);
        check(std::isfinite(iso.beamHalfYM) && iso.beamHalfYM > 0.0 &&
                  std::isfinite(iso.beamTopZM) && iso.beamTopZM > 0.0,
              "Подсказка: почти изотропная ДН даёт конечный луч",
              "beamHalfY " + std::to_string(iso.beamHalfYM) + " м, beamTopZ " +
                  std::to_string(iso.beamTopZM) + " м");
        check(std::abs(iso.beamHalfYM - isoExpectedHalfY) < 1.0e-6 * isoExpectedHalfY,
              "Подсказка: угол луча по Y ограничен 80°",
              std::to_string(iso.beamHalfYM) + " м вместо " + std::to_string(isoExpectedHalfY) +
                  " м");

        // Слабый PML: 8 узлов и сила 2 дают единицы дБ подавления — этого
        // мало, отражения будут сопоставимы с дальними лепестками.
        SolverConfig weak = flat;
        weak.pmlWidth = 8;
        weak.pmlStrength = 2.0;
        const SolverAdvice p = adviseSolver(weak);
        check(p.pmlWeak && p.pmlCritical, "Подсказка: слабый PML отмечен",
              "подавление " + std::to_string(p.pmlSuppressionDb) + " дБ");

        // Автонастройка подбирает слой заметно сильнее ручных 8/2 — это и
        // должно быть видно по честной оценке. «Совсем не слабым» на
        // скользящем угле его сделать нельзя: толщины не хватает физически.
        SolverConfig autoCfg = weak;
        autoCfg.autoPml = true;
        const SolverAdvice pa = adviseSolver(autoCfg);
        check(pa.pmlSuppressionDb < p.pmlSuppressionDb - 3.0,
              "Подсказка: автонастройка PML сильнее ручных 8/2",
              "авто " + std::to_string(pa.pmlSuppressionDb) + " дБ против " +
                  std::to_string(p.pmlSuppressionDb) + " дБ");

        // Апертура задана в Z′ над рельефом, поэтому ровный поднятый рельеф
        // не должен выглядеть как обрезка сверху: абсолютная высота земли
        // сокращается вместе с такой же поправкой в координате.
        SolverConfig elevated = flat;
        elevated.terrain.kind = TerrainKind::GaussianHill;
        elevated.terrain.amplitude = 100.0;
        elevated.terrain.hillCenterY = 0.0;
        elevated.terrain.hillWidth = 1000.0;
        const SolverAdvice e = adviseSolver(elevated);
        check(!e.sourceApertureClippedZ,
              "Подсказка: поднятый рельеф не обрезает апертуру источника по Z",
              "верх апертуры " + std::to_string(e.sourceApertureTopZM) + " м при видимом " +
                  std::to_string(e.physicalTopZM) + " м");
    }

    // ------------------------------------------------------------------
    // Сброс флага сходимости в sorStep
    //
    // solver.cpp передаёт флаг по ссылке и переиспользует его между
    // попытками одного шага: крупный шаг сошёлся, но поле превысило предел —
    // следующая (более мелкая) попытка получает «сошлось» от предыдущей.
    // sorStep обязан сбрасывать флаг на входе, иначе исчерпавший лимит шаг
    // будет принят как решённый.
    // ------------------------------------------------------------------
    {
        SolverConfig cfg;
        cfg.grid.ny = 32;
        cfg.grid.nz = 32;
        cfg.grid.dy = 0.1;
        cfg.grid.dz = 0.1;
        cfg.pmlWidth = 4;
        cfg.pmlStrength = 8.0;
        cfg.cornerPml = false;
        cfg.sorMaxIter = 1;
        cfg.sorTol = 1.0e-16;
        cfg.terrain.kind = TerrainKind::Flat;

        const int ny = cfg.grid.ny;
        const int nz = cfg.grid.nz;
        std::vector<double> hx(static_cast<size_t>(ny), 0.0);
        std::vector<double> hy(static_cast<size_t>(ny), 0.0);
        std::vector<double> hyy(static_cast<size_t>(ny), 0.0);
        const detail::PmlStretch pml = detail::makePmlStretch(cfg, ny, nz);

        std::vector<Complex> u(static_cast<size_t>(ny) * nz, Complex(0.0, 0.0));
        for (int j = 8; j < ny - 8; ++j)
            u[static_cast<size_t>(j) * nz + 8] = Complex(1.0, 0.0);
        std::vector<Complex> un = u;

        detail::SorScratch scratch;
        const size_t cells = static_cast<size_t>(ny) * nz;
        scratch.maxWorkers = 1;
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
        scratch.dpBuf.assign(1, std::vector<Complex>(static_cast<size_t>(nz)));
        scratch.lineBuf.assign(1, std::vector<Complex>(static_cast<size_t>(nz)));
        scratch.dpYBuf.assign(1, std::vector<Complex>(static_cast<size_t>(ny)));
        scratch.lineYBuf.assign(1, std::vector<Complex>(static_cast<size_t>(ny)));

        detail::Profile prof;
        double maxAbs = 0.0;
        // Именно так выглядит состояние после сошедшейся, но «улетевшей»
        // попытки в solver.cpp.
        bool converged = true;
        const int iters =
            detail::sorStep(cfg, cfg.grid.k0, 1.0, hx, hy, hyy, pml, Complex(1.0, 0.0), u, un,
                            maxAbs, converged, prof, scratch, nullptr, nullptr);
        check(iters >= 1 && !converged, "SOR: флаг сходимости не наследуется от прошлой попытки",
              std::to_string(iters) + " итер., tol не достигнут");

        // Отмена должна прекращать итерации шага, а не ждать лимита: иначе
        // после «Остановить» решатель ещё отрабатывает весь шаг.
        std::atomic_bool cancel{true};
        double cancelMaxAbs = 0.0;
        bool cancelConverged = true;
        const int cancelIters =
            detail::sorStep(cfg, cfg.grid.k0, 1.0, hx, hy, hyy, pml, Complex(1.0, 0.0), u, un,
                            cancelMaxAbs, cancelConverged, prof, scratch, nullptr, &cancel);
        check(cancelIters == 0 && !cancelConverged, "SOR: отмена прекращает итерации шага",
              std::to_string(cancelIters) + " итер.");
    }

    // ------------------------------------------------------------------
    // 14. Гашение смешанного члена ∂²/∂y∂z в PML.
    //
    // В комплексно-растянутой координате у метрики появляется действительная
    // часть. Смешанный член в прогонку не входит (он связывает (j±1, m±1)) и
    // берётся с текущей итерации; при большой метрике это раскачивает
    // сеточные моды: на пирамиде с hy ≈ 1.2 поле в верхнем PML росло примерно
    // на 0.7 дБ за шаг, тогда как рабочая область стояла ровно. Член гасится
    // по локальной величине растяжения a = −Im(1/s)/Re(1/s). В рабочей
    // области Im = 0 и вес строго равен 1 — решение там не меняется; в глубине
    // слоя (a ≳ 1) член практически выключен.
    // ------------------------------------------------------------------
    {
        const Complex one(1.0, 0.0);
        check(detail::mixedSlopeWeight(one, one) == 1.0,
              "PML: вне слоя смешанный член берётся целиком");

        // Профиль как в «Точной»: 205 узлов, сила 3.
        const int n = 1024;
        const int width = 205;
        const detail::PmlAxis axis =
            detail::makePmlAxis(n, 0.03318462965235024, width, 3.0, false, true);
        const int mEnter = n - width;

        double prevW = 1.0;
        bool monotone = true;
        for (int m = mEnter; m < n; ++m) {
            const double w = detail::mixedSlopeWeight(one, axis.invS[static_cast<size_t>(m)]);
            if (w > prevW + 1.0e-12)
                monotone = false;
            prevW = w;
        }
        check(monotone, "PML: вес смешанного члена не растёт с глубиной слоя");

        const double wEnter = detail::mixedSlopeWeight(one, axis.invS[static_cast<size_t>(mEnter)]);
        check(wEnter > 0.999, "PML: на входе в слой смешанный член сохраняется",
              "вес " + std::to_string(wEnter));

        // Пик разгона в «Точной» сидел на ~73 % толщины слоя (a ≈ 1.2); там
        // член ослаблен примерно в 20 раз.
        const int mPeak = mEnter + static_cast<int>(std::lround(0.73 * (width - 1)));
        const double wPeak = detail::mixedSlopeWeight(one, axis.invS[static_cast<size_t>(mPeak)]);
        check(wPeak < 0.05, "PML: на глубине пика смешанный член ослаблен",
              "вес " + std::to_string(wPeak) +
                  " при a = " + std::to_string(axis.amp[static_cast<size_t>(mPeak)]));

        const double wDeep = detail::mixedSlopeWeight(one, axis.invS[static_cast<size_t>(n - 1)]);
        check(wDeep < 0.01, "PML: у внешнего края слоя член почти выключен",
              "вес " + std::to_string(wDeep));

        // Веса, собранные вместе с профилем, должны совпадать с формулой:
        // горячий цикл берёт их из PmlZ, а не считает заново.
        SolverConfig cfg = baseConfig();
        cfg.pmlWidth = width;
        cfg.pmlStrength = 3.0;
        cfg.grid.nz = n;
        cfg.grid.dz = 0.03318462965235024;
        cfg.cornerPml = true;
        const detail::PmlStretch pml = detail::makePmlStretch(cfg, 512, n);

        const int jInner = 256;
        const int jStripe = 5;
        double maxDiff = 0.0;
        bool physicalOne = true;
        for (int m = 0; m < n; ++m) {
            const double a = pml.z.mixedWeightAt(jInner, m);
            const double b = detail::mixedSlopeWeight(pml.y.invS[static_cast<size_t>(jInner)],
                                                      pml.z.invSAt(jInner, m));
            maxDiff = std::max(maxDiff, std::abs(a - b));
            if (m < mEnter && a != 1.0)
                physicalOne = false;
            const double c = pml.z.mixedWeightAt(jStripe, m);
            const double d = detail::mixedSlopeWeight(pml.y.invS[static_cast<size_t>(jStripe)],
                                                      pml.z.invSAt(jStripe, m));
            maxDiff = std::max(maxDiff, std::abs(c - d));
        }
        check(maxDiff < 1.0e-12, "PML: таблица весов совпадает с формулой в узле",
              "макс. расхождение " + std::to_string(maxDiff));
        check(physicalOne, "PML: в рабочей области вес равен единице");

        SolverConfig off = cfg;
        off.mixedFadeInPml = false;
        const detail::PmlStretch pmlOff = detail::makePmlStretch(off, 512, n);
        bool allOne = true;
        for (int m = 0; m < n; ++m)
            if (pmlOff.z.mixedWeightAt(jInner, m) != 1.0 ||
                pmlOff.z.mixedWeightAt(jStripe, m) != 1.0)
                allOne = false;
        check(allOne, "PML: при выключенном гашении вес всюду единица");
    }

    // ------------------------------------------------------------------
    // 15. Предохранитель пассивности PML.
    //
    // Тёмный столбец (вся рабочая линия ниже нижнего предела) с разгоном в слое
    // раньше просто пропускался: на «Точной» сетке пик разгона сидел в столбце
    // с входом −102 дБ при пороге −80 дБ. Теперь опора ограничена порогом,
    // и такой столбец гасится — при этом строка входа и рабочая область
    // остаются нетронутыми. Опора берётся по всей рабочей линии столбца,
    // поэтому тёмным считается столбец, тёмный по всей высоте.
    // ------------------------------------------------------------------
    {
        const int ny = 32;
        const int nz = 32;
        const int pmlW = 4;
        const int pmlTopZ = 24;
        const auto at = [nz](int j, int m) {
            return static_cast<size_t>(j) * nz + m;
        };

        std::vector<Complex> u(static_cast<size_t>(ny) * nz, Complex(0.0, 0.0));
        for (int j = 0; j < ny; ++j)
            for (int m = 1; m < pmlTopZ; ++m)
                u[at(j, m)] = Complex(1.0, 0.0);

        const int jDark = 16;
        for (int m = 1; m < pmlTopZ; ++m)
            u[at(jDark, m)] = Complex(1.0e-6, 0.0); // −120 дБ при пороге −80
        for (int m = pmlTopZ; m < nz - 1; ++m)
            u[at(jDark, m)] = Complex(100.0, 0.0);

        const Complex entranceBefore = u[at(jDark, pmlTopZ - 1)];
        const Complex workBefore = u[at(3, 5)];
        const auto columnMax = [&]() {
            double mx = 0.0;
            for (int m = pmlTopZ; m < nz - 1; ++m)
                mx = std::max(mx, std::abs(u[at(jDark, m)]));
            return mx;
        };

        const detail::PmlGuardStats s1 = detail::applyPmlGuard(u, ny, nz, pmlW, pmlTopZ);
        check(s1.columns == 1, "PML-предохранитель: тёмный столбец с разгоном погашен",
              "столбцов " + std::to_string(s1.columns) + ", максимум ×" +
                  std::to_string(s1.worstRatio));
        check(s1.floored, "PML-предохранитель: опора взята по нижнему пределу");
        check(u[at(jDark, pmlTopZ - 1)] == entranceBefore,
              "PML-предохранитель: строка входа не меняется");
        check(u[at(3, 5)] == workBefore, "PML-предохранитель: рабочая область не меняется");
        check(columnMax() < 100.0, "PML-предохранитель: поле в слое уменьшилось",
              "максимум " + std::to_string(columnMax()));

        // За несколько шагов избыток уходит ниже порога значимости (−60 дБ
        // от рабочего поля), после чего предохранитель перестаёт срабатывать.
        // Слой в этом тесте тонкий (7 узлов), поэтому полный масштаб набирается
        // на втором узле, а у входа гасится половина избытка за шаг: шагов
        // нужно больше, чем при скачке на всю глубину сразу.
        for (int i = 0; i < 200; ++i)
            detail::applyPmlGuard(u, ny, nz, pmlW, pmlTopZ);
        check(columnMax() < 1.0e-3, "PML-предохранитель: разгон погашен за несколько шагов",
              "максимум " + std::to_string(columnMax()));
        check(detail::applyPmlGuard(u, ny, nz, pmlW, pmlTopZ).columns == 0,
              "PML-предохранитель: ниже порога значимости не срабатывает");
    }

    // ------------------------------------------------------------------
    // 16. Предохранитель пассивности PML: масштаб нарастает по глубине слоя.
    //
    // Скачок масштаба ровно на границе слоя сам излучал бы в рабочую область,
    // поэтому узел, соседний со входом, гасится слабее глубоких. На тонком
    // слое (меньше восьми узлов) полный масштаб набирается на втором узле,
    // а не на четверти глубины: иначе первый же узел гасился бы целиком.
    // ------------------------------------------------------------------
    {
        const int ny = 40;
        const int nz = 48;
        const int pmlW = 16;
        const int pmlTopZ = nz - pmlW; // 32, толщина верхнего слоя 15 узлов
        const auto at = [nz](int j, int m) {
            return static_cast<size_t>(j) * nz + m;
        };

        std::vector<Complex> u(static_cast<size_t>(ny) * nz, Complex(0.0, 0.0));
        for (int j = 0; j < ny; ++j)
            for (int m = 1; m < pmlTopZ; ++m)
                u[at(j, m)] = Complex(1.0, 0.0);

        const int jRun = 20;
        for (int m = pmlTopZ; m < nz - 1; ++m)
            u[at(jRun, m)] = Complex(100.0, 0.0);

        const Complex entranceBefore = u[at(jRun, pmlTopZ - 1)];
        const detail::PmlGuardStats s1 = detail::applyPmlGuard(u, ny, nz, pmlW, pmlTopZ);
        check(s1.columns == 1 && !s1.floored,
              "PML-предохранитель: разгон в слое погашен без нижнего предела",
              "столбцов " + std::to_string(s1.columns));
        check(u[at(jRun, pmlTopZ - 1)] == entranceBefore,
              "PML-предохранитель: строка входа не меняется");

        // Отношение «после / до» по глубине слоя: у входа слабее, в глубине полное.
        const auto scale = [&](int m) {
            return std::abs(u[at(jRun, m)]) / 100.0;
        };
        const double first = scale(pmlTopZ);
        const double second = scale(pmlTopZ + 1);
        const double deep = scale(nz - 2);
        check(first < 1.0 && first > deep,
              "PML-предохранитель: узел у входа гасится слабее глубоких",
              "масштаб у входа " + std::to_string(first) + ", в глубине " + std::to_string(deep));
        check(first > second && second > deep,
              "PML-предохранитель: масштаб нарастает по глубине слоя",
              "масштабы " + std::to_string(first) + " / " + std::to_string(second) + " / " +
                  std::to_string(deep));
        check(std::abs(deep - 0.75) < 0.01,
              "PML-предохранитель: в глубине слоя гасится четверть избытка",
              "масштаб " + std::to_string(deep));
    }

    // ------------------------------------------------------------------
    // 17. Предохранитель пассивности PML: боковая полоса гасится с рампой.
    //
    // Узел полосы, соседний с рабочей областью, гасится слабее дальних —
    // по тем же причинам, что и в верхнем слое. Разгон взят во всей полосе,
    // включая узлы у самой рабочей области: окно опоры теперь берётся только
    // по рабочим колонкам, поэтому разгон в полосе опору не поднимает.
    // ------------------------------------------------------------------
    {
        const int ny = 40;
        const int nz = 48;
        const int pmlW = 16;
        const int pmlTopZ = nz - pmlW;
        const int mRun = 10;
        const auto at = [nz](int j, int m) {
            return static_cast<size_t>(j) * nz + m;
        };

        std::vector<Complex> u(static_cast<size_t>(ny) * nz, Complex(0.0, 0.0));
        for (int j = 0; j < ny; ++j)
            for (int m = 1; m < pmlTopZ; ++m)
                u[at(j, m)] = Complex(1.0, 0.0);

        for (int j = 1; j < pmlW; ++j)
            u[at(j, mRun)] = Complex(100.0, 0.0);

        const Complex workBefore = u[at(pmlW, mRun)];
        const detail::PmlGuardStats s1 = detail::applyPmlGuard(u, ny, nz, pmlW, pmlTopZ);
        check(s1.columns == 1,
              "PML-предохранитель: разгон в боковой полосе погашен, опора — рабочая область",
              "полос " + std::to_string(s1.columns));
        check(u[at(pmlW, mRun)] == workBefore,
              "PML-предохранитель: рабочая колонка у полосы не меняется");

        const auto scale = [&](int j) {
            return std::abs(u[at(j, mRun)]) / 100.0;
        };
        const double near = scale(pmlW - 1); // глубина 1
        const double mid = scale(pmlW - 2);  // глубина 2
        const double far = scale(pmlW - 3);  // глубина 3 — полный масштаб
        check(near < 1.0 && near > far,
              "PML-предохранитель: узел полосы у рабочей области гасится слабее",
              "масштаб у рабочей области " + std::to_string(near) + ", в глубине " +
                  std::to_string(far));
        check(near > mid && mid > far, "PML-предохранитель: масштаб в полосе нарастает по глубине",
              "масштабы " + std::to_string(near) + " / " + std::to_string(mid) + " / " +
                  std::to_string(far));
    }

    // ------------------------------------------------------------------
    // 18. Предохранитель пассивности PML: опора углов — рабочая колонка.
    //
    // В угловом столбце (боковая полоса + верхний слой) строки опоры лежат
    // внутри бокового PML. Раньше опора бралась по ним же, и разгон в углу
    // поднимал её вместе с собой — предохранитель не срабатывал. Теперь опора
    // берётся по ближайшей рабочей колонке.
    // ------------------------------------------------------------------
    {
        const int ny = 40;
        const int nz = 48;
        const int pmlW = 16;
        const int pmlTopZ = nz - pmlW;
        const int jCorner = 2;
        const auto at = [nz](int j, int m) {
            return static_cast<size_t>(j) * nz + m;
        };

        std::vector<Complex> u(static_cast<size_t>(ny) * nz, Complex(0.0, 0.0));
        for (int j = 0; j < ny; ++j)
            for (int m = 1; m < pmlTopZ; ++m)
                u[at(j, m)] = Complex(1.0, 0.0);

        // Разгон в углу: и строки опоры, и сам слой.
        for (int m = pmlTopZ - 4; m < nz - 1; ++m)
            u[at(jCorner, m)] = Complex(100.0, 0.0);

        const auto cornerMax = [&]() {
            double mx = 0.0;
            for (int m = pmlTopZ; m < nz - 1; ++m)
                mx = std::max(mx, std::abs(u[at(jCorner, m)]));
            return mx;
        };

        const detail::PmlGuardStats s1 = detail::applyPmlGuard(u, ny, nz, pmlW, pmlTopZ);
        check(s1.columns > 0, "PML-предохранитель: разгон в углу замечен",
              "столбцов " + std::to_string(s1.columns));
        check(cornerMax() < 100.0,
              "PML-предохранитель: угловой столбец погашен по опоре рабочей колонки",
              "максимум " + std::to_string(cornerMax()));
    }

    // ------------------------------------------------------------------
    // 19. Предохранитель пассивности PML: нечисловое поле в слое.
    //
    // Сравнения с NaN всегда ложны, поэтому разгон, ушедший в NaN, предохранитель
    // молча пропускал. Теперь такой столбец обнуляется и помечается в статистике.
    // ------------------------------------------------------------------
    {
        const int ny = 40;
        const int nz = 48;
        const int pmlW = 16;
        const int pmlTopZ = nz - pmlW;
        const int jBad = 20;
        const int mBad = 10;
        const auto at = [nz](int j, int m) {
            return static_cast<size_t>(j) * nz + m;
        };

        std::vector<Complex> u(static_cast<size_t>(ny) * nz, Complex(0.0, 0.0));
        for (int j = 0; j < ny; ++j)
            for (int m = 1; m < pmlTopZ; ++m)
                u[at(j, m)] = Complex(1.0, 0.0);

        const double nan = std::nan("");
        u[at(jBad, pmlTopZ + 3)] = Complex(nan, 0.0); // верхний слой
        u[at(3, mBad)] = Complex(0.0, nan);           // левая полоса

        const Complex entranceBefore = u[at(jBad, pmlTopZ - 1)];
        const detail::PmlGuardStats s1 = detail::applyPmlGuard(u, ny, nz, pmlW, pmlTopZ);
        check(s1.nonFinite, "PML-предохранитель: нечисловое поле в слое замечено");
        check(s1.columns == 2, "PML-предохранитель: нечисловые столбец и полоса обнулены",
              "столбцов " + std::to_string(s1.columns));

        bool topZero = true;
        for (int m = pmlTopZ; m < nz - 1; ++m)
            if (u[at(jBad, m)] != Complex(0.0, 0.0))
                topZero = false;
        check(topZero, "PML-предохранитель: слой в нечисловом столбце обнулён");

        bool sideZero = true;
        for (int j = 1; j < pmlW; ++j)
            if (u[at(j, mBad)] != Complex(0.0, 0.0))
                sideZero = false;
        check(sideZero, "PML-предохранитель: нечисловая полоса обнулена");

        check(u[at(jBad, pmlTopZ - 1)] == entranceBefore,
              "PML-предохранитель: строка входа не меняется");
        check(detail::applyPmlGuard(u, ny, nz, pmlW, pmlTopZ).columns == 0,
              "PML-предохранитель: после обнуления не срабатывает");
    }
}

// ---------------------------------------------------------------------------
// Журнал: чистка каталога не трогает файлы работающих процессов и свежие
// журналы, но удаляет самые старые сверх лимита.
// ---------------------------------------------------------------------------
void runLogging()
{
    namespace fs = std::filesystem;
    const std::string own = logging::fileName();
    const size_t dash1 = own.find('-');
    const size_t dash2 = own.find('-', dash1 + 1);
    const std::string ownPid = own.substr(dash1 + 1, dash2 - dash1 - 1);
    const fs::path dir =
        fs::temp_directory_path() / ("pwe_field_logging_test_" + own.substr(0, own.size() - 4));
    struct Cleanup {
        fs::path dir;
        ~Cleanup()
        {
            std::error_code ec;
            fs::remove_all(dir, ec);
        }
    } cleanup{dir};
    std::error_code ec;
    fs::remove_all(dir, ec);
    ec.clear();
    fs::create_directories(dir, ec);
    check(!ec, "Журнал: временный каталог создан", ec.message());
    if (ec)
        return;

    auto makeLog = [&](const std::string& name, int ageHours) {
        const fs::path p = dir / name;
        {
            std::ofstream f(p, std::ios::binary | std::ios::trunc);
            f << "test\n";
        }
        if (ageHours > 0) {
            std::error_code timeEc;
            fs::last_write_time(p, fs::file_time_type::clock::now() - std::chrono::hours(ageHours),
                                timeEc);
        }
    };

    const std::string deadPid = "4000000000";
    std::vector<std::string> oldNames;
    for (int i = 0; i < 12; ++i) {
        char buf[96];
        std::snprintf(buf, sizeof(buf), "pwe_field-%s-20200101-0000%02d.log", deadPid.c_str(), i);
        oldNames.push_back(buf);
        makeLog(oldNames.back(), 40 + i);
    }
    const std::string recentName = "pwe_field-4000000001-20261214-000000.log";
    makeLog(recentName, 0);
    const std::string liveName = "pwe_field-" + ownPid + "-19990101-000000.log";
    makeLog(liveName, 100);

    const bool opened = logging::openInDirectory(dir.string());
    logging::close();
    check(opened, "Журнал: openInDirectory открыл файл");
    check(fs::exists(dir / own), "Журнал: файл процесса создан");
    check(fs::exists(dir / liveName), "Журнал: файл живого процесса не удалён");
    check(fs::exists(dir / recentName), "Журнал: свежий файл не удалён");
    check(!fs::exists(dir / oldNames[11]), "Журнал: самый старый файл удалён при чистке");
    check(fs::exists(dir / oldNames[0]), "Журнал: более новые из разрешённых остались");

    std::size_t count = 0;
    for (const auto& entry : fs::directory_iterator(dir)) {
        (void)entry;
        ++count;
    }
    check(count == 10, "Журнал: в каталоге держится лимит 10 файлов",
          "файлов: " + std::to_string(count));

    std::ifstream f(dir / own, std::ios::binary);
    std::string text, line;
    while (std::getline(f, line))
        text += line;
    check(text.find("журнал открыт") != std::string::npos &&
              text.find("журнал закрыт") != std::string::npos,
          "Журнал: в файле есть строки открытия и закрытия");
}

int main(int argc, char** argv)
{
    std::cout << std::fixed << std::setprecision(3);

    const std::string group = (argc > 1) ? argv[1] : std::string();
    const bool all = group.empty();
    const char* names[] = {"fft_and_source",
                           "terrain_and_marching",
                           "object",
                           "wide_angle_and_slope",
                           "boundary_and_polarization",
                           "pml_and_advice",
                           "threading_and_perf",
                           "logging"};
    bool known = all;
    for (const char* name : names)
        known = known || group == name;
    if (!known) {
        std::cerr << "Неизвестная группа «" << group << "». Доступны:";
        for (const char* name : names)
            std::cerr << ' ' << name;
        std::cerr << '\n';
        return 2;
    }
    const auto wanted = [&](const char* name) {
        return all || group == name;
    };

    if (wanted("fft_and_source"))
        runFftAndSource();
    if (wanted("terrain_and_marching"))
        runTerrainAndMarching();
    if (wanted("object"))
        runObject();
    if (wanted("wide_angle_and_slope"))
        runWideAngleAndSlope();
    if (wanted("boundary_and_polarization"))
        runBoundaryAndPolarization();
    if (wanted("pml_and_advice"))
        runPmlAndAdvice();
    if (wanted("threading_and_perf"))
        runThreadingAndPerf();
    if (wanted("logging"))
        runLogging();

    std::cout << '\n';
    if (g_failures == 0)
        std::cout << "Все проверки пройдены.\n";
    else
        std::cout << "Провалено проверок: " << g_failures << '\n';

    return g_failures == 0 ? 0 : 1;
}
