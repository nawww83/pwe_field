#include "solver_grid.hpp"

#include "fft2.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <vector>

namespace pwe {
namespace detail {

void GridBlock::setup(const SolverConfig& base, int s, bool withOpaque, bool withDielectric,
                      double k0)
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

    // Рабочие (scratch) буферы SOR — один набор на возможный поток.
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
        if (withOpaque || withDielectric) {
            scratch.objectMask.assign(cells, 0.0f);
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

void GridBlock::sampleStepTerrain(double xMid, Profile& prof)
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
        hyy[static_cast<size_t>(j)] = (jp > j && j > jm) ? (hSmooth[static_cast<size_t>(jp)] -
                                                            2.0 * hSmooth[static_cast<size_t>(j)] +
                                                            hSmooth[static_cast<size_t>(jm)]) /
                                                               (dy * dy)
                                                         : 0.0;
    }
    prof.terrain += since(tTerrain);
}

void GridBlock::applySlopeShear(std::vector<Complex>& field, double step, Profile& prof)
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
        maxCells =
            std::max(maxCells,
                     static_cast<int>(std::ceil(std::abs(hx[static_cast<size_t>(j)]) * step / dz)));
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

void GridBlock::applyWideAngle(std::vector<Complex>& field, double step, Profile& prof)
{
    const auto tWide = Clock::now();
    ++prof.wideCalls;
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

void GridBlock::applyWideAngleSourceShift(std::vector<Complex>& field, double distance,
                                          int workers)
{
    if (!(distance > 0.0) || ny <= 0 || nz <= 0 ||
        static_cast<size_t>(ny) * static_cast<size_t>(nz) != field.size())
        return;
    workers = std::max(1, workers);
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
    const double k0sq = k0Block * k0Block;
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int j = 0; j < ny; ++j) {
        const int jj = (j < ny / 2) ? j : j - ny;
        const double ky = jj * dky;
        const size_t prow = static_cast<size_t>(j) * wideNz;
        for (int m = 0; m < wideNz; ++m) {
            const int mm = (m < wideNz / 2) ? m : m - wideNz;
            const double kz = mm * dkzWide;
            const double kp2 = ky * ky + kz * kz;
            Complex& v = wideBuf[prow + static_cast<size_t>(m)];
            if (kp2 >= k0sq) {
                v *= std::exp(-distance * std::sqrt(kp2 - k0sq));
                continue;
            }
            const double phase = distance * (std::sqrt(k0sq - kp2) - k0Block);
            v *= Complex(std::cos(phase), std::sin(phase));
        }
    }
    wideFft->inverse(wideBuf, ny, wideNz);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int j = 0; j < ny; ++j) {
        const size_t row = static_cast<size_t>(j) * nz;
        const size_t prow = static_cast<size_t>(j) * wideNz;
        for (int m = 0; m < nz; ++m)
            field[row + static_cast<size_t>(m)] = wideBuf[prow + static_cast<size_t>(widePad + m)];
    }
    // Как и в рабочем шаге марша, не оставляем периодический след на внешних
    // краях: нижняя строка m = 0 (земля) сохраняется, верх и боковины чистятся.
    zeroFieldEdges(field, ny, nz);
}

// Перенос поля между сетками одной физической области (обе — допустимые
// размеры 2^k · 3^l) через спектр: повышение — дополнение спектра нулями (с делением
// найквистовской моды), понижение — мягкое 1D-окно по краям полосы и
// изотропный радиальный срез по κ (см. resampleGridField). По оси Z
// используется чётное продолжение, чтобы земля m = 0 не образовывала разрыв
// с верхней границей при периодическом БПФ.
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

namespace {

int signedFreqIndex(int idx, int n)
{
    return (idx <= n / 2) ? idx : idx - n;
}

// Мягкое 1D-окно при понижении сетки: до 0.55 новой частоты Найквиста
// спектр переносится без искажений, дальше плавно гасится косинусом до нуля
// на самой частоте Найквиста. При повышении сетки окно не нужно.
std::vector<double> makeTaperTable(int srcN, int dstN)
{
    std::vector<double> table;
    if (dstN >= srcN)
        return table;
    constexpr double kKeep = 0.55;
    table.resize(static_cast<size_t>(srcN));
    for (int a = 0; a < srcN; ++a) {
        const int fa = signedFreqIndex(a, srcN);
        const double norm = std::abs(static_cast<double>(fa)) / (0.5 * dstN);
        if (norm <= kKeep)
            table[static_cast<size_t>(a)] = 1.0;
        else if (norm >= 1.0)
            table[static_cast<size_t>(a)] = 0.0;
        else {
            const double t = (norm - kKeep) / (1.0 - kKeep);
            table[static_cast<size_t>(a)] = 0.5 * (1.0 + std::cos(kPi * t));
        }
    }
    return table;
}

// Блочное транспонирование row-major матрицы ny × nz в матрицу nz × ny.
void transposeField(const std::vector<Complex>& src, std::vector<Complex>& dst, int ny, int nz,
                    int threads)
{
    dst.resize(static_cast<size_t>(ny) * static_cast<size_t>(nz));
    constexpr int kTile = 16;
    const int tilesY = (ny + kTile - 1) / kTile;
    const int tilesZ = (nz + kTile - 1) / kTile;
#pragma omp parallel for collapse(2) schedule(static) num_threads(threads) if (threads > 1)
    for (int ty = 0; ty < tilesY; ++ty) {
        for (int tz = 0; tz < tilesZ; ++tz) {
            const int j0 = ty * kTile;
            const int m0 = tz * kTile;
            const int jEnd = std::min(j0 + kTile, ny);
            const int mEnd = std::min(m0 + kTile, nz);
            for (int j = j0; j < jEnd; ++j) {
                const Complex* srow = src.data() + static_cast<size_t>(j) * nz;
                for (int m = m0; m < mEnd; ++m)
                    dst[static_cast<size_t>(m) * ny + j] = srow[m];
            }
        }
    }
}

// Рабочий контекст переноса поля между сетками: кэш БПФ и переиспользуемые
// буферы. Как и TransposePool в fft2.cpp, это пул, а не thread_local:
// resampleGridField может вызываться из разных потоков, а внутри параллельных
// областей thread_local распался бы на независимые копии. Пул выдаёт контекст
// на время вызова и возвращает его после.
struct ResampleContext {
    std::unique_ptr<Fft2D> fft;
    std::vector<Complex> zSrc;
    std::vector<Complex> zDst;
    std::vector<Complex> transposed;
    std::vector<Complex> yDst;
    std::vector<Complex> spec;
    std::vector<Complex> spatialY;
};

class ResamplePool {
public:
    static std::unique_ptr<ResampleContext> take()
    {
        std::lock_guard<std::mutex> lock(mutex());
        std::vector<std::unique_ptr<ResampleContext>>& pool = contexts();
        if (pool.empty())
            return std::make_unique<ResampleContext>();
        std::unique_ptr<ResampleContext> ctx = std::move(pool.back());
        pool.pop_back();
        return ctx;
    }

    static void give(std::unique_ptr<ResampleContext> ctx)
    {
        std::lock_guard<std::mutex> lock(mutex());
        contexts().push_back(std::move(ctx));
    }

private:
    static std::mutex& mutex()
    {
        static std::mutex m;
        return m;
    }
    static std::vector<std::unique_ptr<ResampleContext>>& contexts()
    {
        static std::vector<std::unique_ptr<ResampleContext>> pool;
        return pool;
    }
};

// RAII-обёртка: контекст возвращается в пул при любом выходе из функции.
struct ResampleLease {
    std::unique_ptr<ResampleContext> ctx;
    ResampleLease()
        : ctx(ResamplePool::take())
    {}
    ~ResampleLease() { ResamplePool::give(std::move(ctx)); }
    ResampleLease(const ResampleLease&) = delete;
    ResampleLease& operator=(const ResampleLease&) = delete;
    ResampleContext* operator->() const { return ctx.get(); }
    ResampleContext& operator*() const { return *ctx; }
};

} // namespace

void resampleGridField(const std::vector<Complex>& src, int sNy, int sNz, std::vector<Complex>& dst,
                       int dNy, int dNz, int threads, double k0, double dDy, double dDz)
{
    dst.assign(static_cast<size_t>(dNy) * static_cast<size_t>(dNz), Complex(0.0, 0.0));
    if (sNy == dNy && sNz == dNz) {
        dst = src;
        return;
    }
    threads = std::max(1, threads);
    const int srcExt = 2 * sNz;
    const int dstExt = 2 * dNz;
    const int maxN = std::max({sNy, dNy, srcExt, dstExt});
    ResampleLease lease;
    ResampleContext& ctx = *lease;
    if (!ctx.fft || ctx.fft->maxSize() < maxN)
        ctx.fft = std::make_unique<Fft2D>(maxN, threads);
    else
        ctx.fft->setThreads(threads);
    Fft2D& fft = *ctx.fft;

    const bool downsampling = (dNy < sNy) || (dNz < sNz);
    const bool radialFilter = downsampling && k0 > 0.0 && dDy > 0.0 && dDz > 0.0;
    const bool needYTransform = (sNy != dNy) || radialFilter;

    // Этап 1: чётное продолжение вдоль Z, БПФ, перенос спектра и (без
    // радиального фильтра) обратное БПФ с извлечением первых dNz отсчётов.
    //
    // Фаза полушага уже содержится в спектре чётного продолжения:
    // X[k] = 2·exp(iπk/(2N))·C[k]. Поэтому перенос X[k] с масштабом dNz/sNz
    // без дополнительного фазового множителя точно сохраняет физические узлы
    // z_fine(S·m) = z_coarse(m) (включая m = 0); дополнительный множитель
    // exp(iπk(1/(2·sNz)−1/(2·dNz))) сдвинул бы их на полшага новой сетки.
    std::vector<Complex>& zSrc = ctx.zSrc;
    zSrc.resize(static_cast<size_t>(sNy) * static_cast<size_t>(srcExt));
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
    for (int j = 0; j < sNy; ++j) {
        const Complex* srow = src.data() + static_cast<size_t>(j) * sNz;
        Complex* vrow = zSrc.data() + static_cast<size_t>(j) * srcExt;
        for (int m = 0; m < sNz; ++m) {
            vrow[m] = srow[m];
            vrow[srcExt - 1 - m] = srow[m];
        }
    }
    fft.forwardAlongZ(zSrc, sNy, srcExt);

    const std::vector<FreqBins> mm = freqBinMap(srcExt, dstExt);
    const std::vector<double> mTaper = makeTaperTable(srcExt, dstExt);
    const double zScale = static_cast<double>(dNz) / static_cast<double>(sNz);
    std::vector<Complex>& zDst = ctx.zDst;
    const size_t zDstSize = static_cast<size_t>(sNy) * static_cast<size_t>(dstExt);
    zDst.resize(zDstSize);
    std::fill(zDst.begin(), zDst.end(), Complex(0.0, 0.0));
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
    for (int j = 0; j < sNy; ++j) {
        const Complex* srow = zSrc.data() + static_cast<size_t>(j) * srcExt;
        Complex* drow = zDst.data() + static_cast<size_t>(j) * dstExt;
        for (int a = 0; a < srcExt; ++a) {
            const FreqBins& b = mm[static_cast<size_t>(a)];
            if (b.count == 0)
                continue;
            const double w = mTaper.empty() ? 1.0 : mTaper[static_cast<size_t>(a)];
            if (w == 0.0)
                continue;
            const Complex v = srow[a] * (zScale * w);
            for (int i = 0; i < b.count; ++i)
                drow[b.dst[i]] += v * b.w[i];
        }
    }

    const std::vector<FreqBins> jm = freqBinMap(sNy, dNy);
    const std::vector<double> jTaper = makeTaperTable(sNy, dNy);
    const double yScale = static_cast<double>(dNy) / static_cast<double>(sNy);

    if (!radialFilter) {
        fft.inverseAlongZ(zDst, sNy, dstExt);
        // Извлекаем первые dNz отсчётов прямо в dst: при переносе по Y он
        // временно служит промежуточным буфером, а transposeField в конце
        // перезаписывает его результатом.
        dst.resize(static_cast<size_t>(sNy) * static_cast<size_t>(dNz));
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
        for (int j = 0; j < sNy; ++j) {
            const Complex* srow = zDst.data() + static_cast<size_t>(j) * dstExt;
            Complex* drow = dst.data() + static_cast<size_t>(j) * dNz;
            for (int m = 0; m < dNz; ++m)
                drow[m] = srow[m];
        }
        if (!needYTransform)
            return;
        // Этап 2: перенос вдоль Y (транспонирование → БПФ по строкам).
        std::vector<Complex>& transposed = ctx.transposed;
        transposeField(dst, transposed, sNy, dNz, threads);
        fft.forwardAlongZ(transposed, dNz, sNy);
        std::vector<Complex>& yDst = ctx.yDst;
        const size_t yDstSize = static_cast<size_t>(dNz) * static_cast<size_t>(dNy);
        yDst.resize(yDstSize);
        std::fill(yDst.begin(), yDst.end(), Complex(0.0, 0.0));
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
        for (int m = 0; m < dNz; ++m) {
            const Complex* srow = transposed.data() + static_cast<size_t>(m) * sNy;
            Complex* drow = yDst.data() + static_cast<size_t>(m) * dNy;
            for (int a = 0; a < sNy; ++a) {
                const FreqBins& b = jm[static_cast<size_t>(a)];
                if (b.count == 0)
                    continue;
                const double w = jTaper.empty() ? 1.0 : jTaper[static_cast<size_t>(a)];
                if (w == 0.0)
                    continue;
                const Complex v = srow[a] * (yScale * w);
                for (int i = 0; i < b.count; ++i)
                    drow[b.dst[i]] += v * b.w[i];
            }
        }
        fft.inverseAlongZ(yDst, dNz, dNy);
        transposeField(yDst, dst, dNz, dNy, threads);
        return;
    }

    // Понижение сетки с физическими параметрами: оставляем спектр по Z,
    // переводим в спектр по Y, применяем изотропный радиальный срез по κ и
    // только затем выполняем обратные БПФ по обеим осям.
    std::vector<Complex>& transposed = ctx.transposed;
    transposeField(zDst, transposed, sNy, dstExt, threads);
    fft.forwardAlongZ(transposed, dstExt, sNy);
    std::vector<Complex>& spec = ctx.spec;
    const size_t specSize = static_cast<size_t>(dstExt) * static_cast<size_t>(dNy);
    spec.resize(specSize);
    std::fill(spec.begin(), spec.end(), Complex(0.0, 0.0));
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
    for (int r = 0; r < dstExt; ++r) {
        const Complex* srow = transposed.data() + static_cast<size_t>(r) * sNy;
        Complex* drow = spec.data() + static_cast<size_t>(r) * dNy;
        for (int a = 0; a < sNy; ++a) {
            const FreqBins& b = jm[static_cast<size_t>(a)];
            if (b.count == 0)
                continue;
            const double w = jTaper.empty() ? 1.0 : jTaper[static_cast<size_t>(a)];
            if (w == 0.0)
                continue;
            const Complex v = srow[a] * (yScale * w);
            for (int i = 0; i < b.count; ++i)
                drow[b.dst[i]] += v * b.w[i];
        }
    }

    const double dky = 2.0 * kPi / (static_cast<double>(dNy) * dDy);
    const double dkz = 2.0 * kPi / (static_cast<double>(dstExt) * dDz);
    const double kLo = 0.85 * k0;
    const double kHi = 1.05 * k0;
    const double kBand = kHi - kLo;
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
    for (int r = 0; r < dstExt; ++r) {
        const int mf = signedFreqIndex(r, dstExt);
        const double kz = static_cast<double>(mf) * dkz;
        Complex* row = spec.data() + static_cast<size_t>(r) * dNy;
        for (int c = 0; c < dNy; ++c) {
            const int jf = signedFreqIndex(c, dNy);
            const double ky = static_cast<double>(jf) * dky;
            const double kappa = std::sqrt(ky * ky + kz * kz);
            double w = 1.0;
            if (kappa >= kHi) {
                w = 0.0;
            } else if (kappa > kLo) {
                const double t = (kappa - kLo) / kBand;
                w = 0.5 * (1.0 + std::cos(kPi * t));
            }
            if (w != 1.0)
                row[c] *= w;
        }
    }

    fft.inverseAlongZ(spec, dstExt, dNy);
    std::vector<Complex>& spatialY = ctx.spatialY;
    transposeField(spec, spatialY, dstExt, dNy, threads);
    fft.inverseAlongZ(spatialY, dNy, dstExt);
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
    for (int j = 0; j < dNy; ++j) {
        const Complex* srow = spatialY.data() + static_cast<size_t>(j) * dstExt;
        Complex* drow = dst.data() + static_cast<size_t>(j) * dNz;
        for (int m = 0; m < dNz; ++m)
            drow[m] = srow[m];
    }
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
        // уточнения — целая степень двойки) — оставляем спектральный перенос.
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
} // namespace pwe
