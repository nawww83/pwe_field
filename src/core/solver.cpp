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
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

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

namespace {

// ---------------------------------------------------------------------------
// Сеточный блок марша: всё, что зависит от поперечной сетки (ny, nz, dy, dz,
// PML, производные рельефа, буферы SOR и спектральных поправок). Марш обычно
// идёт на базовом блоке; внутри крупного объекта он переключается на
// уточнённый блок (та же физическая область, шаги dy/S, dz/S, размеры
// ny·S, nz·S, толщина PML в узлах тоже ×S) и возвращается на базовый после
// выхода из объекта. См. planObjectRefinement и MarchGrid.
// ---------------------------------------------------------------------------
struct GridBlock {
    SolverConfig cfg; // копия конфига с подменёнными grid и pmlWidth
    int ny = 0;
    int nz = 0;
    double dy = 0.0;
    double dz = 0.0;
    int pmlWidth = 0;

    PmlStretch pml;
    std::vector<double> hx, hy, hyy, hNode, hSmooth, hxSmooth;
    SorScratch scratch;

    std::vector<double> wideMask;
    std::vector<Complex> wideOrig;
    std::vector<Complex> wideBuf;
    std::unique_ptr<Fft2D> wideFft;
    int wideNz = 0;
    int widePad = 0;

    std::unique_ptr<Fft2D> shearFft;
    std::vector<Complex> shearBuf;
    int shearNz = 0;
    int shearPad = 0;

    std::vector<Complex> pmlFilterBuf;

    double k0Block = 0.0;

    // s — целочисленный фактор уточнения (1 — базовая сетка). objectHere —
    // будет ли этот блок считать шаги внутри объекта (тогда заранее
    // выделяются буферы объекта).
    void setup(const SolverConfig& base, int s, bool objectHere, double k0)
    {
        k0Block = k0;
        cfg = base;
        ny = base.grid.ny * s;
        nz = base.grid.nz * s;
        dy = base.grid.dy / static_cast<double>(s);
        dz = base.grid.dz / static_cast<double>(s);
        pmlWidth = base.pmlWidth * s;
        cfg.grid.ny = ny;
        cfg.grid.nz = nz;
        cfg.grid.dy = dy;
        cfg.grid.dz = dz;
        cfg.pmlWidth = pmlWidth;

        hx.assign(static_cast<size_t>(ny), 0.0);
        hy.assign(static_cast<size_t>(ny), 0.0);
        hyy.assign(static_cast<size_t>(ny), 0.0);
        hNode.assign(static_cast<size_t>(ny), 0.0);
        hSmooth.assign(static_cast<size_t>(ny), 0.0);
        hxSmooth.assign(static_cast<size_t>(ny), 0.0);

        pml = makePmlStretch(cfg, ny, nz);

        // Скрчатч-буферы SOR — один набор на возможный поток.
        {
            const int wLive = liveWorkerCount(cfg, ny, nz);
            const int wMax = workerCount(kMaxLiveThreads, ny, nz);
            const int maxWorkers = std::max(wLive, wMax);
            const size_t cells = static_cast<size_t>(ny) * static_cast<size_t>(nz);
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
            if (objectHere) {
                if (cfg.object.opaque)
                    scratch.objectMask.assign(cells, 0.0f);
                else
                    scratch.objectV.assign(cells, Complex(0.0, 0.0));
                scratch.objectFrac.assign(cells, 0.0f);
            }
        }

        // Маска широкоугольной коррекции у PML.
        wideMask.clear();
        wideOrig.clear();
        if (cfg.wideAngle && cfg.wideAnglePmlMask && pmlWidth > 0) {
            wideMask.assign(static_cast<size_t>(ny) * nz, 1.0);
            auto smooth = [](double t) {
                t = std::clamp(t, 0.0, 1.0);
                return t * t * t * (t * (t * 6.0 - 15.0) + 10.0);
            };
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
            wideOrig.resize(static_cast<size_t>(ny) * nz);
        }
    }

    // Производные рельефа по Y на текущем шаге марша (как в исходном
    // решателе): сглаживание h(y), затем hy и hyy конечными разностями.
    void sampleStepTerrain(double xMid, Profile& prof)
    {
        const auto tTerrain = Clock::now();
        for (int j = 0; j < ny; ++j) {
            const TerrainSample t = sampleTerrain(cfg.terrain, xMid, (j - ny / 2) * dy);
            if (t.h < -1.0e-9)
                throw std::invalid_argument("Рельеф h(x,y) должен быть неотрицательным");
            hx[static_cast<size_t>(j)] = t.hx;
            hNode[static_cast<size_t>(j)] = t.h;
        }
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
            hSmooth[static_cast<size_t>(j)] =
                w0 * hNode[static_cast<size_t>(j)] +
                w1 * (hNode[static_cast<size_t>(jm1)] + hNode[static_cast<size_t>(jp1)]) +
                w2 * (hNode[static_cast<size_t>(jm2)] + hNode[static_cast<size_t>(jp2)]) +
                w3 * (hNode[static_cast<size_t>(jm3)] + hNode[static_cast<size_t>(jp3)]) +
                w4 * (hNode[static_cast<size_t>(jm4)] + hNode[static_cast<size_t>(jp4)]);
            hxSmooth[static_cast<size_t>(j)] =
                w0 * hx[static_cast<size_t>(j)] +
                w1 * (hx[static_cast<size_t>(jm1)] + hx[static_cast<size_t>(jp1)]) +
                w2 * (hx[static_cast<size_t>(jm2)] + hx[static_cast<size_t>(jp2)]) +
                w3 * (hx[static_cast<size_t>(jm3)] + hx[static_cast<size_t>(jp3)]) +
                w4 * (hx[static_cast<size_t>(jm4)] + hx[static_cast<size_t>(jp4)]);
        }
        for (int j = 0; j < ny; ++j)
            hx[static_cast<size_t>(j)] = hxSmooth[static_cast<size_t>(j)];
        for (int j = 0; j < ny; ++j) {
            const int jm = std::max(0, j - 1);
            const int jp = std::min(ny - 1, j + 1);
            hy[static_cast<size_t>(j)] =
                (hSmooth[static_cast<size_t>(jp)] - hSmooth[static_cast<size_t>(jm)]) /
                ((jp - jm) * dy);
            hyy[static_cast<size_t>(j)] =
                (jp > j && j > jm)
                    ? (hSmooth[static_cast<size_t>(jp)] - 2.0 * hSmooth[static_cast<size_t>(j)] +
                       hSmooth[static_cast<size_t>(jm)]) /
                          (dy * dy)
                    : 0.0;
        }
        prof.terrain += since(tTerrain);
    }

    // Спектральный сдвиг по наклону рельефа вдоль трассы (точный наклон).
    void applySlopeShear(std::vector<Complex>& field, double step, Profile& prof)
    {
        const auto tSlope = Clock::now();
        bool any = false;
        for (int j = 0; j < ny; ++j) {
            if (hx[static_cast<size_t>(j)] != 0.0) {
                any = true;
                break;
            }
        }
        if (!any) {
            prof.slope += since(tSlope);
            return;
        }

        const int workers = std::max(1, liveWorkerCount(cfg, ny, nz));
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

        const int limit = std::max(1, nz / 8);
        int maxCells = 0;
        for (int j = 0; j < ny; ++j)
            maxCells = std::max(maxCells, static_cast<int>(std::ceil(
                                              std::abs(hx[static_cast<size_t>(j)]) * step / dz)));
        const int parts = std::max(1, (maxCells + limit - 1) / limit);
        const double sub = step / static_cast<double>(parts);
        const double dkzP = 2.0 * kPi / (static_cast<double>(shearNz) * dz);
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
        prof.slope += since(tSlope);
    }

    // Широкоугольная коррекция (split-step) в поперечном спектре.
    void applyWideAngle(std::vector<Complex>& field, double step, Profile& prof)
    {
        const auto tWide = Clock::now();
        constexpr double kHighAngleK0 = 0.5;
        const int workers = std::max(1, liveWorkerCount(cfg, ny, nz));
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
            wideFft = std::make_unique<Fft2D>(std::max(ny, wideNz), workers);
            wideBuf.assign(static_cast<size_t>(ny) * wideNz, Complex(0.0, 0.0));
        }
        wideFft->setThreads(workers);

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
        const double dky = 2.0 * kPi / (static_cast<double>(ny) * dy);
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
                const double kCut0 = 0.74 * k0Block;
                const double kCut1 = 0.93 * k0Block;
                const double u = std::clamp((kappa - kCut0) / (k0Block - kCut0), 0.0, 1.0);
                const double highAngleRate = kHighAngleK0 * k0Block * u * u * (3.0 - 2.0 * u);
                if (kp2 >= k0Block * k0Block) {
                    v *= std::exp(-step * (highAngleRate + std::sqrt(kp2 - k0Block * k0Block)));
                    continue;
                }
                const double sz = std::sin(0.5 * kz * dz);
                const double kd2 = kd2y + 4.0 * sz * sz / (dz * dz);
                const double s = step * kd2 / (4.0 * k0Block);
                double phase =
                    step * (std::sqrt(k0Block * k0Block - kp2) - k0Block) + 2.0 * std::atan(s);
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
        prof.wide += since(tWide);
    }
};

// Перенос поля между сетками одной физической области (обе — степени
// двойки) через спектр: повышение — дополнение спектра нулями (с делением
// найквистовской моды), понижение — отбрасывание частот выше новой
// найквистовой. Такой перенос точен для полей, разрешённых базовой сеткой.
struct FreqBins {
    int dst[2] = {0, 0};
    double w[2] = {0.0, 0.0};
    int count = 0;
    void add(int d, double weight)
    {
        if (count < 2) {
            dst[count] = d;
            w[count] = weight;
            ++count;
        }
    }
};

std::vector<FreqBins> freqBinMap(int srcN, int dstN)
{
    std::vector<FreqBins> map(static_cast<size_t>(srcN));
    if (srcN == dstN) {
        for (int a = 0; a < srcN; ++a)
            map[static_cast<size_t>(a)].add(a, 1.0);
        return map;
    }
    if (dstN > srcN) {
        for (int a = 0; a < srcN; ++a) {
            FreqBins& b = map[static_cast<size_t>(a)];
            if (a == srcN / 2) {
                // Найквистовская мода: половина на +N/2, половина на -N/2.
                b.add(srcN / 2, 0.5);
                b.add(dstN - srcN / 2, 0.5);
            } else if (a < srcN / 2) {
                b.add(a, 1.0);
            } else {
                b.add(dstN - (srcN - a), 1.0);
            }
        }
        return map;
    }
    for (int a = 0; a < srcN; ++a) {
        const int fa = (a < srcN / 2) ? a : a - srcN;
        if (fa >= 0 && fa < dstN / 2)
            map[static_cast<size_t>(a)].add(fa, 1.0);
        else if (fa < 0 && fa > -(dstN / 2))
            map[static_cast<size_t>(a)].add(dstN + fa, 1.0);
    }
    return map;
}

void resampleGridField(const std::vector<Complex>& src, int sNy, int sNz, std::vector<Complex>& dst,
                       int dNy, int dNz, int threads)
{
    dst.assign(static_cast<size_t>(dNy) * static_cast<size_t>(dNz), Complex(0.0, 0.0));
    if (sNy == dNy && sNz == dNz) {
        dst = src;
        return;
    }
    std::vector<Complex> spec = src;
    Fft2D fft(std::max(std::max(sNy, sNz), std::max(dNy, dNz)), std::max(1, threads));
    fft.forward(spec, sNy, sNz);
    const std::vector<FreqBins> jm = freqBinMap(sNy, dNy);
    const std::vector<FreqBins> mm = freqBinMap(sNz, dNz);
    const double scale = (static_cast<double>(dNy) * dNz) / (static_cast<double>(sNy) * sNz);
    for (int j = 0; j < sNy; ++j) {
        const FreqBins& jb = jm[static_cast<size_t>(j)];
        if (jb.count == 0)
            continue;
        for (int m = 0; m < sNz; ++m) {
            const FreqBins& mb = mm[static_cast<size_t>(m)];
            if (mb.count == 0)
                continue;
            const Complex v = spec[static_cast<size_t>(j) * sNz + m] * scale;
            for (int ij = 0; ij < jb.count; ++ij)
                for (int im = 0; im < mb.count; ++im)
                    dst[static_cast<size_t>(jb.dst[ij]) * dNz + mb.dst[im]] +=
                        v * (jb.w[ij] * mb.w[im]);
        }
    }
    fft.inverse(dst, dNy, dNz);
}

void zeroFieldEdges(std::vector<Complex>& f, int ny, int nz)
{
    for (int m = 0; m < nz; ++m) {
        f[static_cast<size_t>(m)] = Complex(0.0, 0.0);
        f[static_cast<size_t>(ny - 1) * nz + m] = Complex(0.0, 0.0);
    }
    for (int j = 0; j < ny; ++j)
        f[static_cast<size_t>(j) * nz + (nz - 1)] = Complex(0.0, 0.0);
}

} // namespace

namespace detail {

// Консервативное понижение сетки источника отражённого прохода.
// Источник на тонкой границе объекта (сфера, наклонная стенка) — почти
// дельта-функция по контуру, и спектральное обрезание resampleGridField
// даёт от него звон Гиббса (sinc-хвосты) по всей поперечной плоскости на
// уровне −40…−50 дБ. Здесь каждая грубая ячейка получает взвешенное среднее
// мелких ячеек, накрывающих её площадь (для чётного фактора крайние узлы
// входят с половинным весом): суммарная амплитуда сохраняется, а носитель
// остаётся локальным — без ряби и фона на периферии.
void downsampleSourceConservative(const std::vector<Complex>& src, int sNy, int sNz,
                                  std::vector<Complex>& dst, int dNy, int dNz)
{
    dst.assign(static_cast<size_t>(dNy) * static_cast<size_t>(dNz), Complex(0.0, 0.0));
    if (sNy == dNy && sNz == dNz) {
        dst = src;
        return;
    }
    if (dNy <= 0 || dNz <= 0 || sNy % dNy != 0 || sNz % dNz != 0) {
        // Нецелочисленное отношение (сейчас не встречается: фактор
        // уточнения — степень двойки) — оставляем спектральный перенос.
        resampleGridField(src, sNy, sNz, dst, dNy, dNz, 1);
        return;
    }
    const int fy = sNy / dNy;
    const int fz = sNz / dNz;
    const bool evenY = (fy % 2 == 0);
    const bool evenZ = (fz % 2 == 0);
    const int halfY = fy / 2;
    const int halfZ = fz / 2;
    const double normY = static_cast<double>(fy);
    const double normZ = static_cast<double>(fz);
    for (int j = 0; j < dNy; ++j) {
        const int centerY = j * fy;
        for (int m = 0; m < dNz; ++m) {
            const int centerZ = m * fz;
            Complex sum(0.0, 0.0);
            for (int a = -halfY; a <= halfY; ++a) {
                const int jf = centerY + a;
                if (jf < 0 || jf >= sNy)
                    continue;
                const double wy = (evenY && (a == -halfY || a == halfY)) ? 0.5 : 1.0;
                for (int b = -halfZ; b <= halfZ; ++b) {
                    const int mf = centerZ + b;
                    if (mf < 0 || mf >= sNz)
                        continue;
                    const double wz = (evenZ && (b == -halfZ || b == halfZ)) ? 0.5 : 1.0;
                    sum += src[static_cast<size_t>(jf) * sNz + mf] * (wy * wz);
                }
            }
            dst[static_cast<size_t>(j) * dNz + m] = sum / (normY * normZ);
        }
    }
}

// Лёгкое сглаживание слоя источника по поперечной сетке: биномиальное
// ядро [0.25, 0.5, 0.25] по каждой оси подавляет высокочастотные гармоники
// ступенчатой границы объекта, почти не ослабляя основной луч (для
// поперечных мод в пределах главного лепестка — доли дБ).
void smoothSourceField(std::vector<Complex>& f, int ny, int nz)
{
    if (ny < 3 || nz < 3)
        return;
    std::vector<Complex> tmp(f.size(), Complex(0.0, 0.0));
    for (int j = 0; j < ny; ++j) {
        const size_t row = static_cast<size_t>(j) * nz;
        for (int m = 1; m < nz - 1; ++m) {
            tmp[row + m] = 0.25 * f[row + m - 1] + 0.5 * f[row + m] + 0.25 * f[row + m + 1];
        }
    }
    for (int j = 1; j < ny - 1; ++j) {
        const size_t row = static_cast<size_t>(j) * nz;
        const size_t up = static_cast<size_t>(j - 1) * nz;
        const size_t down = static_cast<size_t>(j + 1) * nz;
        for (int m = 1; m < nz - 1; ++m) {
            f[row + m] = 0.25 * tmp[up + m] + 0.5 * tmp[row + m] + 0.25 * tmp[down + m];
        }
    }
    for (int m = 0; m < nz; ++m) {
        f[static_cast<size_t>(m)] = Complex(0.0, 0.0);
        f[static_cast<size_t>(ny - 1) * nz + m] = Complex(0.0, 0.0);
    }
    for (int j = 0; j < ny; ++j)
        f[static_cast<size_t>(j) * nz + (nz - 1)] = Complex(0.0, 0.0);
}

} // namespace detail

namespace {

// Слой источников отражённого прохода: поле на базовой сетке, которое
// добавляется к полю следующего прохода в локальной координате injectS
// (локальная координата следующего прохода: для обратного — xMax − x,
// для прямого — x).
struct SourceLayer {
    double injectS = 0.0;
    std::vector<Complex> field;
};

} // namespace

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

        // Геометрия крупного объекта привязана к рельефу в его центре, поэтому
        // готовится один раз перед маршем (см. src/core/object.cpp).
        const ObjectGeometry object = prepareObject(cfg.object, cfg.terrain, cfg.frequencyHz);

        // План авто-уточнения поперечной сетки внутри объекта (если она
        // требуется и помещается в пределы памяти).
        const ObjectRefinement refinePlan = planObjectRefinement(cfg, object);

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
            if (object.enabled) {
                os << ", объект="
                   << (object.shape == ObjectShape::Sphere ? "сфера" : "параллелепипед")
                   << (object.opaque ? " (непрозрачный)" : "") << ", центр=(" << object.centerX
                   << ", " << object.centerY << "), zBase=" << object.zBase;
                if (object.terrainFoundation)
                    os << " (фундамент по рельефу)";
                if (object.shape == ObjectShape::Sphere)
                    os << ", R=" << object.radius;
                else
                    os << ", размеры=" << (2.0 * object.halfX) << "×" << (2.0 * object.halfY) << "×"
                       << (2.0 * object.halfZ);
                if (!object.opaque)
                    os << ", epsR=" << object.epsR << ", sigma=" << object.sigma;
                if (refinePlan.active)
                    os << ", автоуточнение сетки в объекте=×" << refinePlan.scale << " (сетка "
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
        GridBlock baseBlock;
        baseBlock.setup(cfg, 1, cfg.object.enabled && !refinePlan.active, k0);
        GridBlock fineBlock;
        if (refinePlan.active)
            fineBlock.setup(cfg, refinePlan.scale, true, k0);

        // Эффективное число проходов: без объекта отражений нет, поэтому
        // остаётся только прямой проход.
        const int requestedPasses =
            (object.enabled && cfg.object.reflectionPasses > 1) ? cfg.object.reflectionPasses : 1;
        const bool multiPass = requestedPasses > 1;

        // Веса проходов для доли прогресса и оценки остатка. Первый проход
        // идёт по всей трассе (с уточнённой сеткой внутри объекта и под
        // наклон), отражённые — только от первого источника до начала
        // трассы, по базовой сетке и без уточнения. Замер на «Черновике»:
        // проход 1/2 — 83 с, проход 2/2 — 16 с при длине ~половины трассы,
        // поэтому стоимость метра отражённого прохода — 0.4 от первого.
        double passWeight[4] = {0.0, 0.0, 0.0, 0.0};
        passWeight[1] = std::max(cfg.xMax - cfg.x0, 1.0e-9);
        if (multiPass) {
            constexpr double kReflMeterCost = 0.4;
            if (requestedPasses >= 2) {
                const double reflStart = std::clamp(object.minX, cfg.x0, cfg.xMax);
                passWeight[2] = kReflMeterCost * std::max(0.0, reflStart - cfg.x0);
            }
            if (requestedPasses >= 3) {
                // Проход 3 рождается на грани с n_x > 0. У сферы и у
                // неповёрнутого параллелепипеда впереди источника таких
                // граней на пути обратной волны нет, и проход пропускается —
                // вес для него не резервируем.
                const bool pass3Possible =
                    object.shape == ObjectShape::Box && std::abs(object.sinYaw) > 1.0e-6;
                if (pass3Possible) {
                    const double reflEnd = std::clamp(object.maxX, cfg.x0, cfg.xMax);
                    passWeight[3] = kReflMeterCost * std::max(0.0, cfg.xMax - reflEnd);
                }
            }
        }
        double totalPassWeight = passWeight[1] + passWeight[2] + passWeight[3];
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
        std::vector<Complex> basePrev = u;
        std::vector<Complex> baseCurr = u;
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
        std::vector<SourceLayer> sourcesPass1To2;
        std::vector<SourceLayer> sourcesPass2To3;
        int passIndex = 1;
        bool passBackward = false;
        bool passCollectNext = false;
        double passSStart = cfg.x0;
        double passSEnd = cfg.xMax;
        double enterS = std::clamp(object.minX, cfg.x0, cfg.xMax);
        double exitS = std::clamp(object.maxX, cfg.x0, cfg.xMax);
        std::vector<SourceLayer>* passNextSources = nullptr;
        const std::vector<SourceLayer>* passInjLayers = nullptr;
        size_t passInjIdx = 0;
        // Объект для шага SOR в текущем проходе. В отражённых проходах
        // (2 и 3) источник стоит у поверхности объекта (внутри его габарита);
        // чтобы ни непрозрачная маска, ни объёмный член диэлектрика не гасили
        // только что родившуюся волну до выхода наружу, объект для поля в этих
        // проходах прозрачен (objectFrac при этом всё равно заполняется для
        // сбора источников следующего прохода). Для одиночного объекта это
        // осознанное упрощение: на проходе 2 волна уходит от объекта к
        // источнику, а проход 3 при отсутствии встречной грани не рождается.
        ObjectGeometry passObject = object;
        std::vector<float> prevObjectFrac;
        std::vector<bool> passTargetDone;
        // Сколько проходов дали вклад в каждый запрошенный срез: при
        // расходимости строим срезы только по реально достигнутым дальностям.
        std::vector<int> targetContrib;
        auto passPhysX = [&](double s) {
            return passBackward ? (cfg.xMax - s) : s;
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
            u.swap(fine);
            un = u;
            basePrev = baseCurr;
            active = &fineBlock;
            fineActive = true;
            if (multiPass)
                prevObjectFrac.assign(static_cast<size_t>(fineBlock.ny) * fineBlock.nz, 0.0f);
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
            std::vector<Complex> base;
            resampleGridField(u, fineBlock.ny, fineBlock.nz, base, baseBlock.ny, baseBlock.nz,
                              workers);
            zeroFieldEdges(base, baseBlock.ny, baseBlock.nz);
            u.swap(base);
            un = u;
            baseCurr = u;
            active = &baseBlock;
            fineActive = false;
            if (multiPass)
                prevObjectFrac.assign(static_cast<size_t>(baseBlock.ny) * baseBlock.nz, 0.0f);
            {
                std::ostringstream os;
                os << "Решатель: возврат на базовую сетку " << baseBlock.ny << "×" << baseBlock.nz
                   << " на x=" << passPhysX(x) << " м (после объекта)";
                pwe::logging::event(os.str());
            }
            prof.setup += since(tSwitch);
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

        auto buildSlice = [&](double xAt, double w, bool withStats, bool needReference,
                              const std::vector<Complex>* fixedField = nullptr) -> FieldSlice {
            // Поле на срезе: линейная интерполяция между двумя шагами марша,
            // чтобы срез стоял ровно на запрошенной дальности. Иначе при
            // dx = 0.7 м срез «40 м» попадал бы на 40.6 м (первый узел за
            // целью), и подпись обещала бы не то, что посчитано. В
            // многопроходном расчёте поле на срезе уже просуммировано и
            // передаётся готовым массивом fixedField.
            auto fieldAt = [&](size_t idx) -> Complex {
                if (fixedField)
                    return (*fixedField)[idx];
                return (1.0 - w) * basePrev[idx] + w * baseCurr[idx];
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

        // Краткое описание максимума поля для журнала и сообщения об отказе.
        // Отдельно считаем максимум вне PML: если весь рост сидит в
        // поглощающем слое, ссылаться на крутизну рельефа бессмысленно — это
        // счётная неустойчивость границы.
        auto describePeak = [&](const GridBlock& blk, const std::vector<Complex>& f,
                                bool& inPmlFlag) {
            const int bny = blk.ny;
            const int bnz = blk.nz;
            const double bdy = blk.dy;
            const double bdz = blk.dz;
            const int pmlW = std::max(0, blk.pmlWidth);
            const int pmlTopZ = bnz - pmlW;
            auto inPml = [&](int j, int m) {
                if (pmlW <= 0)
                    return false;
                return j < pmlW || j >= bny - pmlW || m >= pmlTopZ;
            };
            int peakJ = 0;
            int peakM = 0;
            double peak2 = 0.0;
            for (int j = 1; j < bny - 1; ++j)
                for (int m = 1; m < bnz - 1; ++m) {
                    const double a2 = std::norm(f[static_cast<size_t>(j) * bnz + m]);
                    if (a2 > peak2) {
                        peak2 = a2;
                        peakJ = j;
                        peakM = m;
                    }
                }
            // Ширина по уровню −3 дБ: широкое пятно — многолучевая
            // интерференция, одна-две ячейки — счётный выброс.
            int cells3Db = 0;
            for (int j = 1; j < bny - 1; ++j)
                for (int m = 1; m < bnz - 1; ++m)
                    if (std::norm(f[static_cast<size_t>(j) * bnz + m]) > 0.5 * peak2)
                        ++cells3Db;

            int outJ = 0;
            int outM = 0;
            double out2 = 0.0;
            for (int j = 1; j < bny - 1; ++j)
                for (int m = 1; m < bnz - 1; ++m) {
                    if (inPml(j, m))
                        continue;
                    const double a2 = std::norm(f[static_cast<size_t>(j) * bnz + m]);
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
            os << "максимум при y = " << ((peakJ - bny / 2) * bdy) << " м, z = " << (peakM * bdz)
               << " м (" << where << "), ячеек в пределах 3 дБ: " << cells3Db;
            if (pmlW > 0) {
                if (out2 > 0.0)
                    os << ", вне PML максимум " << (10.0 * std::log10(out2))
                       << " дБ при y = " << ((outJ - bny / 2) * bdy) << " м, z = " << (outM * bdz)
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
            double lastSubdivLogX = passSStart - 1.0e9;

            // Живая карта: следующий кадр и его шаг. При продолжении трассы
            // с последнего удачного места отсчёт начинается от текущего x,
            // а не с начала: уже показанные кадры повторять незачем.
            const double liveSpan = passSEnd - passSStart;
            const double liveStep =
                (live && liveSpan > 0.0) ? std::max(1.0, liveSpan / kMaxLiveFrames) : 0.0;
            double nextLive = x + liveStep;

            // Впрыск источников отражённого прохода в текущей локальной
            // координате: слои приходят с базовой сетки, при активной
            // уточнённой — переносятся на неё спектрально.
            auto injectAtCurrent = [&]() {
                if (!multiPass || !passInjLayers)
                    return;
                while (passInjIdx < passInjLayers->size() &&
                       (*passInjLayers)[passInjIdx].injectS <= x + epsX) {
                    const SourceLayer& layer = (*passInjLayers)[passInjIdx];
                    const std::vector<Complex>& baseSrc = layer.field;
                    if (fineActive) {
                        std::vector<Complex> fineSrc;
                        resampleGridField(baseSrc, baseBlock.ny, baseBlock.nz, fineSrc,
                                          fineBlock.ny, fineBlock.nz, std::max(1, liveWorkers()));
                        zeroFieldEdges(fineSrc, fineBlock.ny, fineBlock.nz);
                        for (size_t i = 0; i < u.size(); ++i)
                            u[i] += fineSrc[i];
                    } else {
                        for (size_t i = 0; i < u.size(); ++i)
                            u[i] += baseSrc[i];
                    }
                    for (size_t i = 0; i < baseCurr.size(); ++i)
                        baseCurr[i] += baseSrc[i];
                    if (x <= passSStart + epsX) {
                        for (size_t i = 0; i < basePrev.size(); ++i)
                            basePrev[i] += baseSrc[i];
                    }
                    ++passInjIdx;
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
                                      baseBlock.nz, std::max(1, liveWorkers()));
                    zeroFieldEdges(base, baseBlock.ny, baseBlock.nz);
                    baseCurr.swap(base);
                    basePrev = baseCurr;
                }
            }

            while (x < passSEnd - epsX) {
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

                // Переключение сетки на границах x объекта: внутри объекта
                // марш идёт на уточнённом блоке, вне — на базовом.
                if (passAdaptive) {
                    if (!fineActive && x >= enterS - epsX && x < exitS - epsX)
                        switchToFine();
                    else if (fineActive && x >= exitS - epsX)
                        switchToBase();
                }
                injectAtCurrent();
                GridBlock& blk = *active;

                const double xPrev = x;
                double stepMax = std::min(dxStep, passSEnd - x);
                // Внутри искривлённого/повёрнутого объекта при учёте
                // отражений шаг по X не крупнее λ/6: нормаль и коэффициент
                // отражения меняются вдоль границы плавно.
                if (multiPass && object.enabled) {
                    const bool curved =
                        object.shape == ObjectShape::Sphere ||
                        (object.shape == ObjectShape::Box && std::abs(object.sinYaw) > 1.0e-6);
                    if (curved && x >= enterS - epsX && x < exitS - epsX)
                        stepMax = std::min(stepMax, res.wavelength / 6.0);
                }
                double step = std::min(stepHint, stepMax);
                // Шаги выравниваются по границам объекта, чтобы переход
                // сетки приходился точно на узел марша, а в многопроходном
                // расчёте — чтобы вход в объект не перескакивался одним шагом.
                if (passAdaptive || (multiPass && object.enabled)) {
                    if (x < enterS - epsX)
                        step = std::min(step, enterS - x);
                    else if (x < exitS - epsX)
                        step = std::min(step, exitS - x);
                }
                // И на координаты впрыска источников отражённого прохода.
                if (multiPass && passInjLayers && passInjIdx < passInjLayers->size()) {
                    const double nextS = (*passInjLayers)[passInjIdx].injectS;
                    if (nextS > x + epsX)
                        step = std::min(step, nextS - x);
                }
                const bool stepOnFine = fineActive;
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
                                    maxAbs, converged, prof, blk.scratch, pause, cancel, passObject,
                                    &blk.hNode, xMidPhys);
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
                            lastPeakDesc = describePeak(blk, un, lastPeakInPml);
                            const double xAtPhys = passPhysX(x + step);
                            std::ostringstream os;
                            os << "Поле на " << xAtPhys
                               << " м: |u| = " << (20.0 * std::log10(maxAbs)) << " дБ, "
                               << lastPeakDesc << "; счётный разгон, шаг не принят";
                            pwe::logging::warn(os.str());
                            return true;
                        }
                        if (maxAbs > kMaxFieldAbs && (x + step) - lastFieldWarnX >= 10.0) {
                            bool inPmlFlag = false;
                            const double xAtPhys = passPhysX(x + step);
                            std::ostringstream os;
                            os << "Поле на " << xAtPhys
                               << " м: |u| = " << (20.0 * std::log10(maxAbs)) << " дБ, "
                               << describePeak(blk, un, inPmlFlag)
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

                const double xMidLocal = x + 0.5 * step;
                const double xMidPhys = passPhysX(xMidLocal);
                const bool objectAtStep =
                    object.enabled && xMidPhys >= object.minX && xMidPhys <= object.maxX;

                // Сбор источников для следующего (отражённого) прохода.
                // Δf = max(0, f_curr − f_prev) по каждой ячейке: вход волны в
                // объект учитывается один раз и не двоится на следующих шагах.
                // Берём поле ДО шага (u) — это падающая волна на границе
                // объекта; после шага внутри непрозрачной маски поле уже
                // обнулено, и среднее (u+un)/2 занизило бы источник вдвое.
                if (multiPass && passCollectNext && objectAtStep && passNextSources) {
                    const int bNy = blk.ny;
                    const int bNz = blk.nz;
                    const size_t cells = static_cast<size_t>(bNy) * static_cast<size_t>(bNz);
                    const std::vector<float>& fracNow = blk.scratch.objectFrac;
                    if (fracNow.size() == cells) {
                        if (prevObjectFrac.size() != cells)
                            prevObjectFrac.assign(cells, 0.0f);
                        std::vector<Complex> src(cells, Complex(0.0, 0.0));
                        bool anyDelta = false;
                        // Фаза инъекции: для прямого прохода (1→2) xInj —
                        // физическая координата; для обратного (2→3) локальная
                        // координата прохода даёт xInj = x_max − s.
                        const double xInjPhys = passPhysX(xMidLocal);
                        const Complex phaseFactor =
                            (passIndex == 1)
                                ? reflectionPhaseForwardToBackward(k0, cfg.xMax, xInjPhys)
                                : reflectionPhaseBackwardToForward(k0, cfg.xMax, xInjPhys);
                        // Направление падения: прямой проход идёт вдоль +x,
                        // обратный (passIndex == 2) — вдоль −x. Условие
                        // cosθ = −(n·s) > 0 на обратном проходе отбирает
                        // грани с n_x > 0, обращённые навстречу обратной
                        // волне; иначе отражение ошибочно собиралось бы с
                        // передней стенки (n_x < 0), от которой волна уходит.
                        const Vec3 incidentDir =
                            passBackward ? Vec3{-1.0, 0.0, 0.0} : Vec3{1.0, 0.0, 0.0};
                        for (int j = 0; j < bNy; ++j) {
                            const double y = (j - bNy / 2) * blk.dy;
                            const double h = blk.hNode[static_cast<size_t>(j)];
                            const size_t row = static_cast<size_t>(j) * bNz;
                            for (int m = 0; m < bNz; ++m) {
                                const size_t idx = row + static_cast<size_t>(m);
                                const double curr = static_cast<double>(fracNow[idx]);
                                const double prev = static_cast<double>(prevObjectFrac[idx]);
                                if (curr == 0.0 && prev == 0.0)
                                    continue;
                                // До прихода волны (нулевое поле) долю не
                                // запоминаем: иначе пройденный с нулём объём
                                // объекта «съест» Δf на входе отражённой волны.
                                if (std::norm(u[idx]) == 0.0)
                                    continue;
                                const double df = std::max(0.0, curr - prev);
                                prevObjectFrac[idx] = static_cast<float>(curr);
                                if (df <= 0.0)
                                    continue;
                                const double z = h + m * blk.dz;
                                const Vec3 nrm = objectNormal(object, xMidPhys, y, z, h);
                                const Complex refl = objectReflectionCoeff(object, cfg.polarization,
                                                                           nrm, incidentDir);
                                const Complex val = (df * refl * u[idx]) * phaseFactor;
                                if (std::norm(val) > 0.0) {
                                    src[idx] = val;
                                    anyDelta = true;
                                }
                            }
                        }
                        if (anyDelta) {
                            SourceLayer layer;
                            layer.injectS = cfg.xMax - xMidLocal;
                            if (stepOnFine) {
                                // Источник с тонкой границы объекта переносим
                                // на базовую сетку консервативным усреднением:
                                // спектральное обрезание давало звон Гиббса по
                                // всей плоскости на уровне −40…−50 дБ.
                                downsampleSourceConservative(src, fineBlock.ny, fineBlock.nz,
                                                             layer.field, baseBlock.ny,
                                                             baseBlock.nz);
                            } else {
                                layer.field = std::move(src);
                            }
                            smoothSourceField(layer.field, baseBlock.ny, baseBlock.nz);
                            zeroFieldEdges(layer.field, baseBlock.ny, baseBlock.nz);
                            passNextSources->push_back(std::move(layer));
                        }
                    }
                }

                u.swap(un);
                if (cfg.spectralSlope)
                    blk.applySlopeShear(u, step, prof);
                if (cfg.wideAngle)
                    blk.applyWideAngle(u, step, prof);
                const int pmlW = std::max(0, blk.pmlWidth);
                const int pmlTopZ = blk.nz - pmlW;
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
                if (pmlW > 0 && blk.nz > 8) {
                    const int bNy = blk.ny;
                    const int bNz = blk.nz;
                    const int first = std::max(1, pmlTopZ);
                    const int last = bNz - 2;
                    const int base = std::max(0, first - 2);
                    const int count = bNz - base;
                    const size_t need = static_cast<size_t>(bNy) * static_cast<size_t>(count);
                    std::vector<Complex>& pmlFilterBuf = blk.pmlFilterBuf;
                    if (pmlFilterBuf.size() != need)
                        pmlFilterBuf.assign(need, Complex(0.0, 0.0));
                    for (int j = 0; j < bNy; ++j) {
                        const size_t src = static_cast<size_t>(j) * bNz;
                        const size_t dst = static_cast<size_t>(j) * count;
                        for (int m = base; m < bNz; ++m)
                            pmlFilterBuf[dst + static_cast<size_t>(m - base)] =
                                u[src + static_cast<size_t>(m)];
                    }
                    auto at = [&](int j, int m) -> const Complex& {
                        return pmlFilterBuf[static_cast<size_t>(j) * count +
                                            static_cast<size_t>(m - base)];
                    };
                    const double rows = std::max(1, bNz - first);
                    for (int m = first; m <= last; ++m) {
                        const double t = static_cast<double>(m - first + 1) / rows;
                        const double g = 0.5 * t * t;
                        const int m0 = std::max(base, m - 2);
                        const int m1 = std::max(base, m - 1);
                        const int m2 = std::min(bNz - 1, m + 1);
                        const int m3 = std::min(bNz - 1, m + 2);
                        for (int j = 1; j < bNy - 1; ++j) {
                            const size_t idx = static_cast<size_t>(j) * bNz + m;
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
                if (objectAtStep && passObject.opaque && !blk.scratch.objectMask.empty()) {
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
                if (stepOnFine) {
                    basePrev = baseCurr;
                    std::vector<Complex> base;
                    resampleGridField(u, fineBlock.ny, fineBlock.nz, base, baseBlock.ny,
                                      baseBlock.nz, std::max(1, liveWorkers()));
                    zeroFieldEdges(base, baseBlock.ny, baseBlock.nz);
                    baseCurr.swap(base);
                    ++objectRefineSteps;
                } else {
                    basePrev = un;
                    baseCurr = u;
                }

                x += step;
                ++steps;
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
                        capture(targets[nextTarget], w);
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
                        if (passIndex == 2)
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
                            buildSlice(nextLive, w, false, liveReference)));
                        prof.live += since(tLive);
                        ++prof.liveFrames;
                        nextLive += liveStep;
                    }
                }

                if (progress) {
                    char note[192];
                    if (!multiPass) {
                        const double fraction = (x - cfg.x0) / (cfg.xMax - cfg.x0);
                        std::snprintf(note, sizeof(note), "Марш по X: %d м, поле %.1f дБ",
                                      static_cast<int>(std::lround(x)),
                                      20.0 * std::log10(std::max(maxAbs, 1.0e-30)));
                        progress(std::clamp(fraction, 0.0, 1.0), note);
                    } else {
                        const double localFrac =
                            (passSEnd > passSStart)
                                ? std::clamp((x - passSStart) / (passSEnd - passSStart), 0.0, 1.0)
                                : 1.0;
                        const double fraction = weightedFraction(passIndex, localFrac);
                        const double xNote = passPhysX(x);
                        std::snprintf(note, sizeof(note), "Проход %d/%d: %d м, поле %.1f дБ",
                                      passIndex, requestedPasses,
                                      static_cast<int>(std::lround(xNote)),
                                      20.0 * std::log10(std::max(maxAbs, 1.0e-30)));
                        progress(std::clamp(fraction, 0.0, 1.0), note);
                    }
                }
            }

            if (!multiPass) {
                while (nextTarget < targets.size()) {
                    capture(targets[nextTarget], 1.0);
                    ++nextTarget;
                }
            } else {
                injectAtCurrent();
                for (size_t k = 0; k < targets.size(); ++k) {
                    if (passTargetDone[k])
                        continue;
                    Complex factor(1.0, 0.0);
                    if (passIndex == 2)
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
            os << "Решатель: учёт отражений от объекта включён; проходов=" << requestedPasses
               << (requestedPasses >= 2 ? " (прямой + обратный" : "")
               << (requestedPasses >= 3 ? " + прямой)" : (requestedPasses >= 2 ? ")" : ""));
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
        for (passIndex = 1; passIndex <= requestedPasses; ++passIndex) {
            passBackward = (passIndex == 2);
            passAdaptive = adaptive && (passIndex == 1);
            passSStart = passBackward ? 0.0 : cfg.x0;
            passSEnd = passBackward ? (cfg.xMax - cfg.x0) : cfg.xMax;
            const double sObjMin = passBackward ? (cfg.xMax - object.maxX) : object.minX;
            const double sObjMax = passBackward ? (cfg.xMax - object.minX) : object.maxX;
            enterS = std::clamp(sObjMin, passSStart, passSEnd);
            exitS = std::clamp(sObjMax, passSStart, passSEnd);
            passCollectNext = multiPass && passIndex < requestedPasses;
            passNextSources = nullptr;
            passInjLayers = nullptr;
            passInjIdx = 0;
            if (multiPass) {
                if (passIndex == 1) {
                    passNextSources = &sourcesPass1To2;
                } else if (passIndex == 2) {
                    if (sourcesPass1To2.empty())
                        break;
                    std::sort(sourcesPass1To2.begin(), sourcesPass1To2.end(),
                              [](const SourceLayer& a, const SourceLayer& b) {
                                  return a.injectS < b.injectS;
                              });
                    passSStart = std::max(passSStart, sourcesPass1To2.front().injectS);
                    passInjLayers = &sourcesPass1To2;
                    if (passIndex < requestedPasses)
                        passNextSources = &sourcesPass2To3;
                } else if (passIndex == 3) {
                    if (sourcesPass2To3.empty())
                        break;
                    std::sort(sourcesPass2To3.begin(), sourcesPass2To3.end(),
                              [](const SourceLayer& a, const SourceLayer& b) {
                                  return a.injectS < b.injectS;
                              });
                    passSStart = std::max(passSStart, sourcesPass2To3.front().injectS);
                    passInjLayers = &sourcesPass2To3;
                }
            }

            active = &baseBlock;
            fineActive = false;
            passObject = object;
            if (multiPass && passIndex > 1) {
                passObject.opaque = false;
                passObject.n2minus1 = Complex(0.0, 0.0);
            }
            x = passSStart;
            steps = 0;
            totalIterations = 0.0;
            nextTarget = 0;
            passTargetDone.assign(targets.size(), false);
            if (multiPass && passIndex == 2) {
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
            } else if (multiPass && passIndex == 3) {
                // Прямой проход 3 начинается с первого источника повторного
                // отражения: срезы левее начала в его марш не попадают.
                for (size_t k = 0; k < targets.size(); ++k) {
                    if (targets[k] < passSStart - epsX) {
                        passTargetDone[k] = true;
                        ++targetContrib[k];
                    }
                }
            }
            if (multiPass)
                prevObjectFrac.assign(
                    static_cast<size_t>(baseBlock.ny) * static_cast<size_t>(baseBlock.nz), 0.0f);
            if (passIndex == 1) {
                u = source.field;
            } else {
                u.assign(static_cast<size_t>(baseBlock.ny) * static_cast<size_t>(baseBlock.nz),
                         Complex(0.0, 0.0));
            }
            un = u;
            basePrev = u;
            baseCurr = u;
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
            if (passAdaptive && !fineActive && x <= passSStart + epsX && enterS <= x + epsX &&
                x < exitS - epsX) {
                switchToFine();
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
                const double failedLocalFrac =
                    (passSEnd > passSStart)
                        ? std::clamp((failedAtLocal - passSStart) / (passSEnd - passSStart), 0.0,
                                     1.0)
                        : 1.0;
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

                if (progress) {
                    char note[192];
                    if (!multiPass) {
                        std::snprintf(note, sizeof(note),
                                      "Шаг по X уменьшен до %.3f м, продолжаю с %.1f м",
                                      res.effectiveDx, failedAt);
                    } else {
                        std::snprintf(
                            note, sizeof(note),
                            "Проход %d/%d: шаг по X уменьшен до %.3f м, продолжаю с %.1f м",
                            passIndex, requestedPasses, res.effectiveDx, failedAt);
                    }
                    progress(std::clamp(failedFraction, 0.0, 1.0), note);
                }
            }

            totalStepsAll += steps;
            totalIterAll += totalIterations;
            minDxAll = std::min(minDxAll, res.minDx);
            effectiveDxAll = std::min(effectiveDxAll, res.effectiveDx);
            totalSorFailures += sorFailures;

            if (multiPass) {
                const size_t generated = passNextSources ? passNextSources->size() : 0;
                std::ostringstream os;
                os << "Решатель: проход " << passIndex << "/" << requestedPasses << " завершён";
                if (passCollectNext)
                    os << "; слоёв-источников=" << generated;
                pwe::logging::event(os.str());
                if (passIndex == 1 && sourcesPass1To2.empty()) {
                    pwe::logging::event(
                        "Решатель: источников отражения не возникло; отражённые проходы пропущены");
                    if (progress)
                        progress(1.0, "Отражения: источников не возникло");
                    break;
                }
                if (passIndex == 2 && requestedPasses == 3 && sourcesPass2To3.empty()) {
                    pwe::logging::event(
                        "Решатель: источников повторного отражения не возникло; проход 3 пропущен");
                    if (progress)
                        progress(1.0, "Повторное отражение: источников не возникло");
                    break;
                }
            }
            if (diverged || res.canceled)
                break;
        }

        res.steps = totalStepsAll;
        res.objectRefineSteps = objectRefineSteps;
        res.avgSorIterations = (totalStepsAll > 0) ? totalIterAll / totalStepsAll : 0.0;
        res.sorFailures = totalSorFailures;
        res.effectiveDx = effectiveDxAll;
        res.minDx = minDxAll;
        res.ok = !res.canceled;

        // Итоговые срезы многопроходного расчёта: поле уже просуммировано
        // по всем проходам с нужными фазовыми множителями.
        if (multiPass && !res.canceled) {
            for (size_t k = 0; k < targets.size(); ++k) {
                if (targetContrib[k] == 0)
                    continue;
                const auto tCap = Clock::now();
                res.slices.push_back(buildSlice(targets[k], 0.0, true, true, &accumFields[k]));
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
