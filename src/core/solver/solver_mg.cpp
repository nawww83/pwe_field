#include "solver_mg.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace pwe {
namespace detail {
namespace {

using Clock = std::chrono::steady_clock;
constexpr double kMgOmega = 0.5;
constexpr int kMgPreSweeps = 1;
constexpr int kMgPostSweeps = 1;
constexpr int kMgCoarseSweeps = 12;
constexpr int kMgMaxLevels = 8;

struct MgLevel {
    int level = 0;
    int ny = 0;
    int nz = 0;
    double dy = 0.0;
    double dz = 0.0;
    double invDy2 = 0.0;
    double invDz2 = 0.0;
    double inv2Dz = 0.0;
    double inv4Dydz = 0.0;
    double k0 = 0.0;
    double dx = 0.0;
    double curve = 0.0;
    Complex a{};
    Complex beta{};
    Complex eta{};

    SolverConfig cfg;
    const PmlStretch* pml = nullptr;
    std::unique_ptr<PmlStretch> ownedPml;

    std::vector<double> hx;
    std::vector<double> hy;
    std::vector<double> hyy;

    // Предвычисленные коэффициенты оператора A (размер ny×nz). Заполняются
    // один раз на шаг по X в buildLevelCoefficients; V-цикл и BiCGSTAB читают
    // их напрямую вместо повторного вызова nodeCoef.
    std::vector<Complex> coefDiag;
    std::vector<Complex> coefZsub;
    std::vector<Complex> coefZsup;
    std::vector<Complex> coefYsub;
    std::vector<Complex> coefYsup;
    std::vector<Complex> coefMix;
    std::vector<double> coefW;
    bool hasMixed = false;

    // Коэффициенты нижнего ГУ (по строкам j) и исключения земли для линий Z.
    std::vector<Complex> alphaBC;
    std::vector<Complex> betaBC;
    std::vector<Complex> gammaBC;
    std::vector<Complex> AcoefBC;
    std::vector<Complex> ArawGround;
    std::vector<double> w0Ground;

    // Факторы прогонок. Для нулевого уровня это указатели на SorScratch,
    // для грубых уровней — собственные массивы.
    const std::vector<Complex>* cpZ = nullptr;
    const std::vector<Complex>* invZ = nullptr;
    const std::vector<Complex>* AcoefZ = nullptr;
    const std::vector<Complex>* cpY = nullptr;
    const std::vector<Complex>* invY = nullptr;
    const std::vector<Complex>* AySub = nullptr;
    const std::vector<Complex>* AySup = nullptr;
    std::vector<Complex> ownCpZ, ownInvZ, ownAcoefZ, ownCpY, ownInvY, ownAySub, ownAySup;

    // Объект на уровне. Для нулевого уровня — указатели на SorScratch,
    // для грубых — собственные осреднённые массивы.
    const std::vector<Complex>* objectV = nullptr;
    const std::vector<float>* objectMask = nullptr;
    std::vector<Complex> ownObjectV;
    std::vector<float> ownMask;
    bool hasObject = false;
    bool hasMask = false;
    bool objectHere = false;

    // Буферы V-цикла и BiCGSTAB для уровня.
    std::vector<Complex> b;
    std::vector<Complex> x;
    std::vector<Complex> r;
};

struct NodeCoef {
    Complex diag{};
    Complex zsub{};
    Complex zsup{};
    Complex ysub{};
    Complex ysup{};
    Complex mix{};
    double w = 1.0;
};

inline NodeCoef nodeCoef(const MgLevel& L, int j, int m)
{
    const size_t idx = static_cast<size_t>(j) * static_cast<size_t>(L.nz) + static_cast<size_t>(m);
    const double hyv = L.hy[static_cast<size_t>(j)];
    const double hyyv = L.hyy[static_cast<size_t>(j)];
    const double hxv = L.hx[static_cast<size_t>(j)];
    const double oneHy2 = 1.0 + hyv * hyv;
    const Complex invSy = L.pml->y.invS[static_cast<size_t>(j)];
    const Complex invSy2 = L.pml->y.invS2[static_cast<size_t>(j)];
    const Complex gy = L.pml->y.g[static_cast<size_t>(j)];
    const Complex invSz = L.pml->z.invSAt(j, m);
    const Complex invSz2 = L.pml->z.invS2At(j, m);
    const Complex gz = L.pml->z.gAt(j, m);

    const Complex Ddiag = -2.0 * invSy2 * L.invDy2 - 2.0 * oneHy2 * invSz2 * L.invDz2;
    Complex LsubZ = oneHy2 * invSz2 * L.invDz2 + hyyv * L.inv2Dz * invSz + oneHy2 * gz;
    Complex LsupZ = oneHy2 * invSz2 * L.invDz2 - hyyv * L.inv2Dz * invSz - oneHy2 * gz;
    const Complex LsubY = invSy2 * L.invDy2 + gy;
    const Complex LsupY = invSy2 * L.invDy2 - gy;
    Complex Ldiag = Ddiag + 2.0 * L.k0 * L.curve * m * L.dz;

    if (!L.cfg.spectralSlope) {
        const Complex slope = Complex(0.0, 2.0 * L.k0 * hxv / L.dz) * invSz;
        if (hxv > 0.0) {
            Ldiag += slope;
            LsupZ -= slope;
        } else if (hxv < 0.0) {
            Ldiag -= slope;
            LsubZ += slope;
        }
    }

    Complex Lmix(0.0, 0.0);
    if (L.cfg.mixedSlope) {
        const double mw = L.pml->z.mixedWeightAt(j, m);
        Lmix = -(mw * 2.0 * hyv * L.inv4Dydz * invSy * invSz);
    }

    const double f = L.hasMask && L.objectMask ? static_cast<double>((*L.objectMask)[idx]) : 0.0;
    const double w = 1.0 - f;
    const Complex V = L.hasObject && L.objectV ? (*L.objectV)[idx] : Complex(0.0, 0.0);

    NodeCoef c;
    c.w = w;
    c.diag = Complex(1.0, 0.0) - w * (L.a * Ldiag + V);
    c.zsub = -L.a * w * LsubZ;
    c.zsup = -L.a * w * LsupZ;
    c.ysub = -L.a * w * LsubY;
    c.ysup = -L.a * w * LsupY;
    c.mix = -L.a * w * Lmix;
    return c;
}

void buildLevelCoefficients(MgLevel& L, int workers)
{
    const int ny = L.ny;
    const int nz = L.nz;
    const size_t N = static_cast<size_t>(ny) * static_cast<size_t>(nz);
    if (L.coefDiag.size() != N) {
        L.coefDiag.assign(N, Complex(0.0, 0.0));
        L.coefZsub.assign(N, Complex(0.0, 0.0));
        L.coefZsup.assign(N, Complex(0.0, 0.0));
        L.coefYsub.assign(N, Complex(0.0, 0.0));
        L.coefYsup.assign(N, Complex(0.0, 0.0));
        L.coefMix.assign(N, Complex(0.0, 0.0));
        L.coefW.assign(N, 1.0);
    }
    bool hasMixed = false;
    if (L.cfg.mixedSlope) {
        for (int j = 0; j < ny; ++j) {
            if (L.hy[static_cast<size_t>(j)] != 0.0) {
                hasMixed = true;
                break;
            }
        }
    }
    L.hasMixed = hasMixed;
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int j = 1; j < ny - 1; ++j) {
        const size_t row = static_cast<size_t>(j) * static_cast<size_t>(nz);
        for (int m = 1; m < nz - 1; ++m) {
            const size_t idx = row + static_cast<size_t>(m);
            const NodeCoef c = nodeCoef(L, j, m);
            L.coefDiag[idx] = c.diag;
            L.coefZsub[idx] = c.zsub;
            L.coefZsup[idx] = c.zsup;
            L.coefYsub[idx] = c.ysub;
            L.coefYsup[idx] = c.ysup;
            L.coefMix[idx] = c.mix;
            L.coefW[idx] = c.w;
        }
    }
}

void restrictComplex2x(const std::vector<Complex>& src, int sNy, int sNz, std::vector<Complex>& dst,
                       int dNy, int dNz, int workers)
{
    dst.assign(static_cast<size_t>(dNy) * static_cast<size_t>(dNz), Complex(0.0, 0.0));
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int j = 0; j < dNy; ++j) {
        const int cy = 2 * j;
        int iy[3];
        double wy[3];
        int ny = 0;
        double sy = 0.0;
        for (int a = -1; a <= 1; ++a) {
            const int ii = cy + a;
            if (ii < 0 || ii >= sNy)
                continue;
            iy[ny] = ii;
            wy[ny] = (a == 0) ? 0.5 : 0.25;
            sy += wy[ny];
            ++ny;
        }
        for (int k = 0; k < ny; ++k)
            wy[k] /= sy;
        const size_t drow = static_cast<size_t>(j) * static_cast<size_t>(dNz);
        for (int m = 0; m < dNz; ++m) {
            const int cz = 2 * m;
            int iz[3];
            double wz[3];
            int nz = 0;
            double sz = 0.0;
            for (int b = -1; b <= 1; ++b) {
                const int mm = cz + b;
                if (mm < 0 || mm >= sNz)
                    continue;
                iz[nz] = mm;
                wz[nz] = (b == 0) ? 0.5 : 0.25;
                sz += wz[nz];
                ++nz;
            }
            for (int k = 0; k < nz; ++k)
                wz[k] /= sz;
            Complex sum(0.0, 0.0);
            for (int a = 0; a < ny; ++a) {
                const size_t srow = static_cast<size_t>(iy[a]) * static_cast<size_t>(sNz);
                for (int b = 0; b < nz; ++b)
                    sum += src[srow + static_cast<size_t>(iz[b])] * (wy[a] * wz[b]);
            }
            dst[drow + static_cast<size_t>(m)] = sum;
        }
    }
}

void restrictMask2x(const std::vector<float>& src, int sNy, int sNz, std::vector<float>& dst,
                    int dNy, int dNz, int workers)
{
    dst.assign(static_cast<size_t>(dNy) * static_cast<size_t>(dNz), 0.0f);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int j = 0; j < dNy; ++j) {
        const int cy = 2 * j;
        int iy[3];
        double wy[3];
        int ny = 0;
        double sy = 0.0;
        for (int a = -1; a <= 1; ++a) {
            const int ii = cy + a;
            if (ii < 0 || ii >= sNy)
                continue;
            iy[ny] = ii;
            wy[ny] = (a == 0) ? 0.5 : 0.25;
            sy += wy[ny];
            ++ny;
        }
        for (int k = 0; k < ny; ++k)
            wy[k] /= sy;
        const size_t drow = static_cast<size_t>(j) * static_cast<size_t>(dNz);
        for (int m = 0; m < dNz; ++m) {
            const int cz = 2 * m;
            int iz[3];
            double wz[3];
            int nz = 0;
            double sz = 0.0;
            for (int b = -1; b <= 1; ++b) {
                const int mm = cz + b;
                if (mm < 0 || mm >= sNz)
                    continue;
                iz[nz] = mm;
                wz[nz] = (b == 0) ? 0.5 : 0.25;
                sz += wz[nz];
                ++nz;
            }
            for (int k = 0; k < nz; ++k)
                wz[k] /= sz;
            double sum = 0.0;
            for (int a = 0; a < ny; ++a) {
                const size_t srow = static_cast<size_t>(iy[a]) * static_cast<size_t>(sNz);
                for (int b = 0; b < nz; ++b)
                    sum += static_cast<double>(src[srow + static_cast<size_t>(iz[b])]) *
                           (wy[a] * wz[b]);
            }
            dst[drow + static_cast<size_t>(m)] = static_cast<float>(sum);
        }
    }
}

void prolongateAdd2x(const std::vector<Complex>& coarse, int cNy, int cNz,
                     std::vector<Complex>& fine, int fNy, int fNz, int workers)
{
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int iy = 1; iy < fNy - 1; ++iy) {
        const int j0 = iy >> 1;
        const int j1 = (iy & 1) ? (j0 + 1) : j0;
        const double wy0 = (iy & 1) ? 0.5 : 1.0;
        const double wy1 = (iy & 1) ? 0.5 : 0.0;
        const size_t frow = static_cast<size_t>(iy) * static_cast<size_t>(fNz);
        for (int iz = 0; iz < fNz - 1; ++iz) {
            const int m0 = iz >> 1;
            const int m1 = (iz & 1) ? (m0 + 1) : m0;
            const double wz0 = (iz & 1) ? 0.5 : 1.0;
            const double wz1 = (iz & 1) ? 0.5 : 0.0;
            Complex v(0.0, 0.0);
            const size_t r0 = static_cast<size_t>(j0) * static_cast<size_t>(cNz);
            v += coarse[r0 + static_cast<size_t>(m0)] * (wy0 * wz0);
            if (wz1 != 0.0)
                v += coarse[r0 + static_cast<size_t>(m1)] * (wy0 * wz1);
            if (j1 < cNy) {
                const size_t r1 = static_cast<size_t>(j1) * static_cast<size_t>(cNz);
                v += coarse[r1 + static_cast<size_t>(m0)] * (wy1 * wz0);
                if (wz1 != 0.0)
                    v += coarse[r1 + static_cast<size_t>(m1)] * (wy1 * wz1);
            }
            fine[frow + static_cast<size_t>(iz)] += v;
        }
    }
}

void applyA(const MgLevel& L, const std::vector<Complex>& x, std::vector<Complex>& y, int workers)
{
    const int ny = L.ny;
    const int nz = L.nz;
    const size_t N = static_cast<size_t>(ny) * static_cast<size_t>(nz);
    y.resize(N);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int j = 0; j < ny; ++j) {
        const size_t row = static_cast<size_t>(j) * static_cast<size_t>(nz);
        if (j == 0 || j == ny - 1) {
            for (int m = 0; m < nz; ++m)
                y[row + static_cast<size_t>(m)] = x[row + static_cast<size_t>(m)];
            continue;
        }
        const double w0 =
            1.0 - (L.hasMask && L.objectMask ? static_cast<double>((*L.objectMask)[row]) : 0.0);
        const Complex alpha = L.alphaBC[static_cast<size_t>(j)];
        const Complex beta = L.betaBC[static_cast<size_t>(j)];
        const Complex gamma = L.gammaBC[static_cast<size_t>(j)];
        y[row] = x[row] - w0 * (alpha * x[row + 1] + beta * x[row + 2] +
                                gamma * (x[row + nz] - x[row - nz]));
        for (int m = 1; m < nz - 1; ++m) {
            const size_t idx = row + static_cast<size_t>(m);
            Complex v = L.coefDiag[idx] * x[idx] + L.coefZsub[idx] * x[idx - 1] +
                        L.coefZsup[idx] * x[idx + 1] + L.coefYsub[idx] * x[idx - nz] +
                        L.coefYsup[idx] * x[idx + nz];
            if (L.hasMixed) {
                const Complex diff =
                    x[idx + nz + 1] - x[idx + nz - 1] - x[idx - nz + 1] + x[idx - nz - 1];
                v += L.coefMix[idx] * diff;
            }
            y[idx] = v;
        }
        y[row + static_cast<size_t>(nz - 1)] = Complex(0.0, 0.0);
    }
}

void buildRhs(const MgLevel& L, const std::vector<Complex>& u, std::vector<Complex>& b, int workers)
{
    const int ny = L.ny;
    const int nz = L.nz;
    const size_t N = static_cast<size_t>(ny) * static_cast<size_t>(nz);
    b.assign(N, Complex(0.0, 0.0));
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int j = 1; j < ny - 1; ++j) {
        const size_t row = static_cast<size_t>(j) * static_cast<size_t>(nz);
        for (int m = 1; m < nz - 1; ++m) {
            const size_t idx = row + static_cast<size_t>(m);
            Complex ax = L.coefDiag[idx] * u[idx] + L.coefZsub[idx] * u[idx - 1] +
                         L.coefZsup[idx] * u[idx + 1] + L.coefYsub[idx] * u[idx - nz] +
                         L.coefYsup[idx] * u[idx + nz];
            if (L.hasMixed) {
                const Complex diff =
                    u[idx + nz + 1] - u[idx + nz - 1] - u[idx - nz + 1] + u[idx - nz - 1];
                ax += L.coefMix[idx] * diff;
            }
            b[idx] = (1.0 + L.coefW[idx]) * u[idx] - ax;
        }
    }
}

void buildCoarseFactors(MgLevel& L, int workers)
{
    const int ny = L.ny;
    const int nz = L.nz;
    const size_t N = static_cast<size_t>(ny) * static_cast<size_t>(nz);
    L.alphaBC.assign(static_cast<size_t>(ny), Complex(0.0, 0.0));
    L.betaBC.assign(static_cast<size_t>(ny), Complex(0.0, 0.0));
    L.gammaBC.assign(static_cast<size_t>(ny), Complex(0.0, 0.0));
    L.AcoefBC.assign(static_cast<size_t>(ny), Complex(0.0, 0.0));
    L.ArawGround.assign(static_cast<size_t>(ny), Complex(0.0, 0.0));
    L.w0Ground.assign(static_cast<size_t>(ny), 1.0);
    L.ownCpZ.assign(N, Complex(0.0, 0.0));
    L.ownInvZ.assign(N, Complex(0.0, 0.0));
    L.ownAcoefZ.assign(N, Complex(0.0, 0.0));
    L.ownCpY.assign(N, Complex(0.0, 0.0));
    L.ownInvY.assign(N, Complex(0.0, 0.0));
    L.ownAySub.assign(static_cast<size_t>(ny), Complex(0.0, 0.0));
    L.ownAySup.assign(static_cast<size_t>(ny), Complex(0.0, 0.0));

#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int j = 1; j < ny - 1; ++j) {
        const BoundaryCoefficients bc =
            boundaryCoefficients(L.cfg, L.k0, L.dz, L.dy, *L.pml, L.eta,
                                 L.hx[static_cast<size_t>(j)], L.hy[static_cast<size_t>(j)], j);
        L.alphaBC[static_cast<size_t>(j)] = bc.alpha;
        L.betaBC[static_cast<size_t>(j)] = bc.beta;
        L.gammaBC[static_cast<size_t>(j)] = bc.gamma;
        const Complex invSy2 = L.pml->y.invS2[static_cast<size_t>(j)];
        const Complex gy = L.pml->y.g[static_cast<size_t>(j)];
        L.ownAySub[static_cast<size_t>(j)] = -L.a * (invSy2 * L.invDy2 + gy);
        L.ownAySup[static_cast<size_t>(j)] = -L.a * (invSy2 * L.invDy2 - gy);
    }

    // Факторы прогонки по Z (с исключением земли через alpha/beta).
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int j = 1; j < ny - 1; ++j) {
        const size_t row = static_cast<size_t>(j) * static_cast<size_t>(nz);
        const Complex alpha = L.alphaBC[static_cast<size_t>(j)];
        const Complex beta = L.betaBC[static_cast<size_t>(j)];
        Complex cpPrev(0.0, 0.0);
        const double w0 =
            1.0 - (L.hasMask && L.objectMask ? static_cast<double>((*L.objectMask)[row]) : 0.0);
        L.w0Ground[static_cast<size_t>(j)] = w0;
        for (int m = 1; m <= nz - 2; ++m) {
            const size_t idx = row + static_cast<size_t>(m);
            Complex Arow = L.coefZsub[idx];
            Complex C = L.coefZsup[idx];
            Complex B = L.coefDiag[idx];
            if (m == 1) {
                const Complex Araw = Arow;
                const Complex Abc = Araw * w0;
                L.ArawGround[static_cast<size_t>(j)] = Araw;
                L.AcoefBC[static_cast<size_t>(j)] = Abc;
                B += Abc * alpha;
                C += Abc * beta;
                Arow = Complex(0.0, 0.0);
            }
            if (m == nz - 2)
                C = Complex(0.0, 0.0);
            const Complex denom = B - Arow * cpPrev;
            const Complex cp = C / denom;
            L.ownCpZ[idx] = cp;
            L.ownInvZ[idx] = Complex(1.0, 0.0) / denom;
            L.ownAcoefZ[idx] = Arow;
            cpPrev = cp;
        }
    }

    // Факторы прогонки по Y.
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int m = 1; m <= nz - 2; ++m) {
        Complex cpPrev(0.0, 0.0);
        for (int j = 1; j < ny - 1; ++j) {
            const size_t idx =
                static_cast<size_t>(j) * static_cast<size_t>(nz) + static_cast<size_t>(m);
            const double w = L.coefW[idx];
            const Complex Asub = L.ownAySub[static_cast<size_t>(j)] * w;
            const Complex Asup = L.ownAySup[static_cast<size_t>(j)] * w;
            const Complex denom = L.coefDiag[idx] - Asub * cpPrev;
            const Complex cp = Asup / denom;
            L.ownCpY[idx] = cp;
            L.ownInvY[idx] = Complex(1.0, 0.0) / denom;
            cpPrev = cp;
        }
    }

    L.cpZ = &L.ownCpZ;
    L.invZ = &L.ownInvZ;
    L.AcoefZ = &L.ownAcoefZ;
    L.cpY = &L.ownCpY;
    L.invY = &L.ownInvY;
    L.AySub = &L.ownAySub;
    L.AySup = &L.ownAySup;
}

struct MgImpl {
    std::vector<MgLevel> levels;
    int maxWorkers = 0;

    std::vector<std::vector<Complex>> zDp;
    std::vector<std::vector<Complex>> zLine;
    std::vector<std::vector<Complex>> yDp;
    std::vector<std::vector<Complex>> yLine;

    std::vector<Complex> bicgB, bicgR, bicgRhat, bicgP, bicgV, bicgS, bicgT;
    std::vector<Complex> bicgPHat, bicgSHat;

    int sigNy = 0, sigNz = 0;
    double sigDy = 0.0, sigDz = 0.0;
    double sigK0 = 0.0;
    int sigPmlWidth = 0;
    double sigPmlStrength = 0.0;
    bool sigCorner = false;
};

void ensureLineBuffers(MgImpl& im, int workers, int maxNy, int maxNz)
{
    const int w = std::max(1, workers);
    if (static_cast<int>(im.zDp.size()) < w) {
        im.zDp.resize(static_cast<size_t>(w));
        im.zLine.resize(static_cast<size_t>(w));
        im.yDp.resize(static_cast<size_t>(w));
        im.yLine.resize(static_cast<size_t>(w));
    }
    for (int t = 0; t < w; ++t) {
        if (static_cast<int>(im.zDp[static_cast<size_t>(t)].size()) < maxNz) {
            im.zDp[static_cast<size_t>(t)].resize(static_cast<size_t>(maxNz));
            im.zLine[static_cast<size_t>(t)].resize(static_cast<size_t>(maxNz));
        }
        if (static_cast<int>(im.yDp[static_cast<size_t>(t)].size()) < maxNy) {
            im.yDp[static_cast<size_t>(t)].resize(static_cast<size_t>(maxNy));
            im.yLine[static_cast<size_t>(t)].resize(static_cast<size_t>(maxNy));
        }
    }
}

void smoothLevel(MgLevel& L, std::vector<Complex>& x, const std::vector<Complex>& b, int workers,
                 MgImpl& im)
{
    const int ny = L.ny;
    const int nz = L.nz;
    const int maxWorkers = std::max(1, workers);
    ensureLineBuffers(im, maxWorkers, ny, nz);
    const std::vector<Complex>& cpZ = *L.cpZ;
    const std::vector<Complex>& invZ = *L.invZ;
    const std::vector<Complex>& AcoefZ = *L.AcoefZ;
    const std::vector<Complex>& cpY = *L.cpY;
    const std::vector<Complex>& invY = *L.invY;
    const std::vector<Complex>& AySub = *L.AySub;
    const std::vector<Complex>& AySup = *L.AySup;

    // --- Z-линии: красно-чёрные полупроходы. ---
    for (int color = 0; color < 2; ++color) {
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
        for (int j = 1 + color; j < ny - 1; j += 2) {
            const size_t tid = (workers == 1) ? 0 : static_cast<size_t>(workerIndex());
            std::vector<Complex>& dp = im.zDp[tid];
            std::vector<Complex>& line = im.zLine[tid];
            const size_t row = static_cast<size_t>(j) * static_cast<size_t>(nz);
            const Complex alpha = L.alphaBC[static_cast<size_t>(j)];
            const Complex beta = L.betaBC[static_cast<size_t>(j)];
            const Complex gamma = L.gammaBC[static_cast<size_t>(j)];
            const Complex gammaTrans =
                gamma * (x[row + static_cast<size_t>(nz)] - x[row - static_cast<size_t>(nz)]);
            const Complex r0 = b[row];
            const Complex Araw = L.ArawGround[static_cast<size_t>(j)];
            const Complex Abc = L.AcoefBC[static_cast<size_t>(j)];
            dp[0] = Complex(0.0, 0.0);
            for (int m = 1; m <= nz - 2; ++m) {
                const size_t idx = row + static_cast<size_t>(m);
                Complex rhs = b[idx] - L.coefYsub[idx] * x[idx - nz] -
                              L.coefYsup[idx] * x[idx + nz];
                if (L.hasMixed) {
                    const Complex diff =
                        x[idx + nz + 1] - x[idx + nz - 1] - x[idx - nz + 1] + x[idx - nz - 1];
                    rhs -= L.coefMix[idx] * diff;
                }
                if (m == 1)
                    rhs -= Araw * r0 + Abc * gammaTrans;
                dp[static_cast<size_t>(m)] =
                    (rhs - AcoefZ[idx] * dp[static_cast<size_t>(m - 1)]) * invZ[idx];
            }
            line[static_cast<size_t>(nz - 2)] = dp[static_cast<size_t>(nz - 2)];
            for (int m = nz - 3; m >= 1; --m)
                line[static_cast<size_t>(m)] =
                    dp[static_cast<size_t>(m)] -
                    cpZ[row + static_cast<size_t>(m)] * line[static_cast<size_t>(m + 1)];
            line[0] = r0 + L.w0Ground[static_cast<size_t>(j)] *
                               (alpha * line[1] + beta * line[2] + gammaTrans);
            for (int m = 0; m <= nz - 2; ++m) {
                const size_t idx = row + static_cast<size_t>(m);
                x[idx] += kMgOmega * (line[static_cast<size_t>(m)] - x[idx]);
            }
        }
    }

    // --- Y-линии: красно-чёрные полупроходы по столбцам m. ---
    // На грубых уровнях шаг по Z растёт как 2^level, матрица становится
    // слабо анизотропной, и полный Y-проход только удорожает V-цикл:
    // оставляем один красно-чёрный Z-проход.
    if (L.level == 0) {
        for (int color = 0; color < 2; ++color) {
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (int m = 1 + color; m < nz - 1; m += 2) {
                const size_t tid = (workers == 1) ? 0 : static_cast<size_t>(workerIndex());
                std::vector<Complex>& dp = im.yDp[tid];
                std::vector<Complex>& line = im.yLine[tid];
                dp[0] = Complex(0.0, 0.0);
                for (int j = 1; j < ny - 1; ++j) {
                    const size_t idx =
                        static_cast<size_t>(j) * static_cast<size_t>(nz) + static_cast<size_t>(m);
                    const double w = L.coefW[idx];
                    const Complex Asub = AySub[static_cast<size_t>(j)] * w;
                    Complex rhs = b[idx] - L.coefZsub[idx] * x[idx - 1] -
                                  L.coefZsup[idx] * x[idx + 1];
                    if (L.hasMixed) {
                        const Complex diff = x[idx + nz + 1] - x[idx + nz - 1] -
                                             x[idx - nz + 1] + x[idx - nz - 1];
                        rhs -= L.coefMix[idx] * diff;
                    }
                    dp[static_cast<size_t>(j)] =
                        (rhs - Asub * dp[static_cast<size_t>(j - 1)]) * invY[idx];
                }
                line[static_cast<size_t>(ny - 2)] = dp[static_cast<size_t>(ny - 2)];
                for (int j = ny - 3; j >= 1; --j) {
                    const size_t idx = static_cast<size_t>(j) * static_cast<size_t>(nz) +
                                       static_cast<size_t>(m);
                    line[static_cast<size_t>(j)] =
                        dp[static_cast<size_t>(j)] - cpY[idx] * line[static_cast<size_t>(j + 1)];
                }
                line[0] = Complex(0.0, 0.0);
                line[static_cast<size_t>(ny - 1)] = Complex(0.0, 0.0);
                for (int j = 1; j < ny - 1; ++j) {
                    const size_t idx = static_cast<size_t>(j) * static_cast<size_t>(nz) +
                                       static_cast<size_t>(m);
                    x[idx] += kMgOmega * (line[static_cast<size_t>(j)] - x[idx]);
                }
            }
        }
    }
}

void mgCycle(MgImpl& im, int level, int workers)
{
    MgLevel& L = im.levels[static_cast<size_t>(level)];
    const int last = static_cast<int>(im.levels.size()) - 1;
    if (level == last) {
        for (int s = 0; s < kMgCoarseSweeps; ++s)
            smoothLevel(L, L.x, L.b, workers, im);
        return;
    }
    for (int s = 0; s < kMgPreSweeps; ++s)
        smoothLevel(L, L.x, L.b, workers, im);
    applyA(L, L.x, L.r, workers);
    const size_t N = L.b.size();
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (size_t i = 0; i < N; ++i)
        L.r[i] = L.b[i] - L.r[i];
    MgLevel& C = im.levels[static_cast<size_t>(level + 1)];
    restrictComplex2x(L.r, L.ny, L.nz, C.b, C.ny, C.nz, workers);
    std::fill(C.x.begin(), C.x.end(), Complex(0.0, 0.0));
    mgCycle(im, level + 1, workers);
    prolongateAdd2x(C.x, C.ny, C.nz, L.x, L.ny, L.nz, workers);
    for (int s = 0; s < kMgPostSweeps; ++s)
        smoothLevel(L, L.x, L.b, workers, im);
}

void mgApply(MgImpl& im, const std::vector<Complex>& rhs, std::vector<Complex>& out, int workers)
{
    MgLevel& L0 = im.levels[0];
    L0.b = rhs;
    std::fill(L0.x.begin(), L0.x.end(), Complex(0.0, 0.0));
    mgCycle(im, 0, workers);
    out = L0.x;
}

Complex dotConj(const std::vector<Complex>& a, const std::vector<Complex>& b, int workers)
{
    double re = 0.0;
    double im = 0.0;
    const size_t n = a.size();
#pragma omp parallel for schedule(static) num_threads(workers) reduction(+ : re, im) \
    if (workers > 1)
    for (size_t i = 0; i < n; ++i) {
        const Complex prod = std::conj(a[i]) * b[i];
        re += prod.real();
        im += prod.imag();
    }
    return Complex(re, im);
}

double norm2(const std::vector<Complex>& a, int workers)
{
    double sum = 0.0;
    const size_t n = a.size();
#pragma omp parallel for schedule(static) num_threads(workers) reduction(+ : sum) if (workers > 1)
    for (size_t i = 0; i < n; ++i)
        sum += std::norm(a[i]);
    return sum;
}

void buildGeometry(MgImpl& im, const SolverConfig& cfg, double k0, double dx, Complex eta,
                   int maxWorkers)
{
    im.levels.clear();
    im.maxWorkers = std::max(1, maxWorkers);
    MgLevel L0;
    L0.level = 0;
    L0.ny = cfg.grid.ny;
    L0.nz = cfg.grid.nz;
    L0.dy = cfg.grid.dy;
    L0.dz = cfg.grid.dz;
    L0.cfg = cfg;
    L0.k0 = k0;
    L0.dx = dx;
    L0.eta = eta;
    L0.invDy2 = 1.0 / (L0.dy * L0.dy);
    L0.invDz2 = 1.0 / (L0.dz * L0.dz);
    L0.inv2Dz = 1.0 / (2.0 * L0.dz);
    L0.inv4Dydz = 1.0 / (4.0 * L0.dy * L0.dz);
    L0.curve = (cfg.earthRadiusFactor > 0.0) ? k0 / (cfg.earthRadiusFactor * kEarthRadius) : 0.0;
    L0.a = Complex(0.0, dx / (4.0 * k0));
    L0.beta = Complex(0.5 * dx, 0.0);
    im.levels.push_back(std::move(L0));

    int prevNy = cfg.grid.ny;
    int prevNz = cfg.grid.nz;
    double prevDy = cfg.grid.dy;
    double prevDz = cfg.grid.dz;
    int prevPml = cfg.pmlWidth;
    for (int l = 1; l < kMgMaxLevels; ++l) {
        if ((prevNy % 2) != 0 || (prevNz % 2) != 0 || prevNy / 2 < 8 || prevNz / 2 < 8)
            break;
        MgLevel C;
        C.level = l;
        C.ny = prevNy / 2;
        C.nz = prevNz / 2;
        C.dy = prevDy * 2.0;
        C.dz = prevDz * 2.0;
        C.cfg = cfg;
        C.cfg.grid.ny = C.ny;
        C.cfg.grid.nz = C.nz;
        C.cfg.grid.dy = C.dy;
        C.cfg.grid.dz = C.dz;
        C.cfg.pmlWidth = prevPml / 2;
        C.k0 = k0;
        C.dx = dx;
        C.eta = eta;
        C.invDy2 = 1.0 / (C.dy * C.dy);
        C.invDz2 = 1.0 / (C.dz * C.dz);
        C.inv2Dz = 1.0 / (2.0 * C.dz);
        C.inv4Dydz = 1.0 / (4.0 * C.dy * C.dz);
        C.curve = (cfg.earthRadiusFactor > 0.0) ? k0 / (cfg.earthRadiusFactor * kEarthRadius) : 0.0;
        C.a = Complex(0.0, dx / (4.0 * k0));
        C.beta = Complex(0.5 * dx, 0.0);
        C.ownedPml = std::make_unique<PmlStretch>(makePmlStretch(C.cfg, C.ny, C.nz));
        C.pml = C.ownedPml.get();
        C.hx.assign(static_cast<size_t>(C.ny), 0.0);
        C.hy.assign(static_cast<size_t>(C.ny), 0.0);
        C.hyy.assign(static_cast<size_t>(C.ny), 0.0);
        C.ownObjectV.assign(static_cast<size_t>(C.ny) * static_cast<size_t>(C.nz),
                            Complex(0.0, 0.0));
        C.ownMask.assign(static_cast<size_t>(C.ny) * static_cast<size_t>(C.nz), 0.0f);
        const size_t N = static_cast<size_t>(C.ny) * static_cast<size_t>(C.nz);
        C.b.assign(N, Complex(0.0, 0.0));
        C.x.assign(N, Complex(0.0, 0.0));
        C.r.assign(N, Complex(0.0, 0.0));
        C.coefDiag.assign(N, Complex(0.0, 0.0));
        C.coefZsub.assign(N, Complex(0.0, 0.0));
        C.coefZsup.assign(N, Complex(0.0, 0.0));
        C.coefYsub.assign(N, Complex(0.0, 0.0));
        C.coefYsup.assign(N, Complex(0.0, 0.0));
        C.coefMix.assign(N, Complex(0.0, 0.0));
        C.coefW.assign(N, 1.0);
        prevNy = C.ny;
        prevNz = C.nz;
        prevDy = C.dy;
        prevDz = C.dz;
        prevPml = C.cfg.pmlWidth;
        im.levels.push_back(std::move(C));
    }
    {
        MgLevel& L = im.levels[0];
        const size_t N = static_cast<size_t>(L.ny) * static_cast<size_t>(L.nz);
        L.b.assign(N, Complex(0.0, 0.0));
        L.x.assign(N, Complex(0.0, 0.0));
        L.r.assign(N, Complex(0.0, 0.0));
        L.hx.assign(static_cast<size_t>(L.ny), 0.0);
        L.hy.assign(static_cast<size_t>(L.ny), 0.0);
        L.hyy.assign(static_cast<size_t>(L.ny), 0.0);
        L.coefDiag.assign(N, Complex(0.0, 0.0));
        L.coefZsub.assign(N, Complex(0.0, 0.0));
        L.coefZsup.assign(N, Complex(0.0, 0.0));
        L.coefYsub.assign(N, Complex(0.0, 0.0));
        L.coefYsup.assign(N, Complex(0.0, 0.0));
        L.coefMix.assign(N, Complex(0.0, 0.0));
        L.coefW.assign(N, 1.0);
    }
    const size_t N0 = static_cast<size_t>(cfg.grid.ny) * static_cast<size_t>(cfg.grid.nz);
    im.bicgB.assign(N0, Complex(0.0, 0.0));
    im.bicgR.assign(N0, Complex(0.0, 0.0));
    im.bicgRhat.assign(N0, Complex(0.0, 0.0));
    im.bicgP.assign(N0, Complex(0.0, 0.0));
    im.bicgV.assign(N0, Complex(0.0, 0.0));
    im.bicgS.assign(N0, Complex(0.0, 0.0));
    im.bicgT.assign(N0, Complex(0.0, 0.0));
    im.bicgPHat.assign(N0, Complex(0.0, 0.0));
    im.bicgSHat.assign(N0, Complex(0.0, 0.0));
    im.sigNy = cfg.grid.ny;
    im.sigNz = cfg.grid.nz;
    im.sigDy = cfg.grid.dy;
    im.sigDz = cfg.grid.dz;
    im.sigK0 = k0;
    im.sigPmlWidth = cfg.pmlWidth;
    im.sigPmlStrength = cfg.pmlStrength;
    im.sigCorner = cfg.cornerPml;
}

void updateLevels(MgImpl& im, const SolverConfig& cfg, double k0, double dx,
                  const std::vector<double>& hx, const std::vector<double>& hy,
                  const std::vector<double>& hyy, const PmlStretch& pml, Complex eta,
                  const std::vector<Complex>& objectV, const std::vector<float>& objectMask,
                  bool hasObject, bool hasMask, const SorScratch& scratch, int workers)
{
    // Уровень 0: геометрия и факторы берутся из текущего шага и SorScratch.
    MgLevel& L0 = im.levels[0];
    L0.pml = &pml;
    L0.cfg = cfg;
    L0.k0 = k0;
    L0.dx = dx;
    L0.eta = eta;
    L0.invDy2 = 1.0 / (L0.dy * L0.dy);
    L0.invDz2 = 1.0 / (L0.dz * L0.dz);
    L0.inv2Dz = 1.0 / (2.0 * L0.dz);
    L0.inv4Dydz = 1.0 / (4.0 * L0.dy * L0.dz);
    L0.curve = (cfg.earthRadiusFactor > 0.0) ? k0 / (cfg.earthRadiusFactor * kEarthRadius) : 0.0;
    L0.a = Complex(0.0, dx / (4.0 * k0));
    L0.beta = Complex(0.5 * dx, 0.0);
    L0.hx = hx;
    L0.hy = hy;
    L0.hyy = hyy;
    L0.cpZ = &scratch.cpZ;
    L0.invZ = &scratch.invZ;
    L0.AcoefZ = &scratch.AcoefZ;
    L0.cpY = &scratch.cpY;
    L0.invY = &scratch.invY;
    L0.AySub = &scratch.AySub;
    L0.AySup = &scratch.AySup;
    L0.alphaBC = scratch.alphaBC;
    L0.betaBC = scratch.betaBC;
    L0.gammaBC = scratch.gammaBC;
    L0.AcoefBC = scratch.AcoefBC;
    L0.objectV = &objectV;
    L0.objectMask = &objectMask;
    L0.hasObject = hasObject;
    L0.hasMask = hasMask;
    L0.objectHere = true;
    buildLevelCoefficients(L0, workers);
    L0.ArawGround.assign(static_cast<size_t>(L0.ny), Complex(0.0, 0.0));
    L0.w0Ground.assign(static_cast<size_t>(L0.ny), 1.0);
    for (int j = 1; j < L0.ny - 1; ++j) {
        const size_t row = static_cast<size_t>(j) * static_cast<size_t>(L0.nz);
        const double w0 = 1.0 - (hasMask ? static_cast<double>(objectMask[row]) : 0.0);
        L0.w0Ground[static_cast<size_t>(j)] = w0;
        L0.ArawGround[static_cast<size_t>(j)] = L0.coefZsub[row + 1];
    }

    const int baseNy = L0.ny;
    const int baseNz = L0.nz;
    for (size_t li = 1; li < im.levels.size(); ++li) {
        MgLevel& L = im.levels[li];
        L.k0 = k0;
        L.dx = dx;
        L.eta = eta;
        L.a = Complex(0.0, dx / (4.0 * k0));
        L.beta = Complex(0.5 * dx, 0.0);
        L.curve = (cfg.earthRadiusFactor > 0.0) ? k0 / (cfg.earthRadiusFactor * kEarthRadius) : 0.0;
        const int stride = 1 << L.level;
        for (int j = 0; j < L.ny; ++j) {
            const int jf = std::min(baseNy - 1, j * stride);
            L.hx[static_cast<size_t>(j)] = hx[static_cast<size_t>(jf)];
            L.hy[static_cast<size_t>(j)] = hy[static_cast<size_t>(jf)];
            L.hyy[static_cast<size_t>(j)] = hyy[static_cast<size_t>(jf)];
        }
        L.hasObject = hasObject;
        L.hasMask = hasMask;
        L.objectHere = true;
        if (hasObject) {
            if (li == 1)
                restrictComplex2x(objectV, baseNy, baseNz, L.ownObjectV, L.ny, L.nz, workers);
            else {
                const MgLevel& prev = im.levels[li - 1];
                const std::vector<Complex>& src =
                    (li == 2) ? im.levels[1].ownObjectV : prev.ownObjectV;
                restrictComplex2x(src, prev.ny, prev.nz, L.ownObjectV, L.ny, L.nz, workers);
            }
            L.objectV = &L.ownObjectV;
        } else {
            L.objectV = nullptr;
        }
        if (hasMask) {
            if (li == 1)
                restrictMask2x(objectMask, baseNy, baseNz, L.ownMask, L.ny, L.nz, workers);
            else {
                const MgLevel& prev = im.levels[li - 1];
                const std::vector<float>& src = (li == 2) ? im.levels[1].ownMask : prev.ownMask;
                restrictMask2x(src, prev.ny, prev.nz, L.ownMask, L.ny, L.nz, workers);
            }
            L.objectMask = &L.ownMask;
        } else {
            L.objectMask = nullptr;
        }
        buildLevelCoefficients(L, workers);
        buildCoarseFactors(L, workers);
    }
}

} // namespace

struct MgWorkspace::Impl {
    MgImpl im;
};

MgWorkspace::MgWorkspace()
    : m_impl(std::make_unique<Impl>())
{}

MgWorkspace::~MgWorkspace() = default;

bool MgWorkspace::solveDielectricStep(const SolverConfig& cfg, double k0, double dx,
                                      const std::vector<double>& hx, const std::vector<double>& hy,
                                      const std::vector<double>& hyy, const PmlStretch& pml,
                                      Complex eta, const std::vector<Complex>& u,
                                      std::vector<Complex>& un, const std::vector<Complex>& objectV,
                                      const std::vector<float>& objectMask, bool hasObject,
                                      bool hasMask, const SorScratch& scratch, int maxWorkers,
                                      double& maxFieldAbs, bool& converged, long& iterations,
                                      const std::atomic_bool* pause, const std::atomic_bool* cancel)
{
    converged = false;
    iterations = 0;
    MgImpl& im = m_impl->im;
    const int workers =
        std::max(1, std::min(maxWorkers, liveWorkerCount(cfg, cfg.grid.ny, cfg.grid.nz)));

    const bool needBuild =
        im.sigNy != cfg.grid.ny || im.sigNz != cfg.grid.nz ||
        std::abs(im.sigDy - cfg.grid.dy) > 1.0e-15 || std::abs(im.sigDz - cfg.grid.dz) > 1.0e-15 ||
        std::abs(im.sigK0 - k0) > 1.0e-15 || im.sigPmlWidth != cfg.pmlWidth ||
        std::abs(im.sigPmlStrength - cfg.pmlStrength) > 1.0e-15 || im.sigCorner != cfg.cornerPml;
    if (needBuild)
        buildGeometry(im, cfg, k0, dx, eta, maxWorkers);
    updateLevels(im, cfg, k0, dx, hx, hy, hyy, pml, eta, objectV, objectMask, hasObject, hasMask,
                 scratch, workers);

    MgLevel& L0 = im.levels[0];
    const size_t N = static_cast<size_t>(L0.ny) * static_cast<size_t>(L0.nz);
    ensureLineBuffers(im, workers, L0.ny, L0.nz);

    buildRhs(L0, u, im.bicgB, workers);
    std::vector<Complex>& x = un;
    if (x.size() != N)
        x.assign(N, Complex(0.0, 0.0));

    applyA(L0, x, im.bicgV, workers);
    im.bicgR.resize(N);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (size_t i = 0; i < N; ++i)
        im.bicgR[i] = im.bicgB[i] - im.bicgV[i];
    const double bnorm = std::sqrt(std::max(0.0, norm2(im.bicgB, workers)));
    const double tolAbs = std::max(cfg.sorTol * bnorm, 1.0e-300);
    double rnorm = std::sqrt(std::max(0.0, norm2(im.bicgR, workers)));
    if (rnorm <= tolAbs) {
        converged = true;
        iterations = 0;
    }

    im.bicgRhat = im.bicgR;
    std::fill(im.bicgP.begin(), im.bicgP.end(), Complex(0.0, 0.0));
    std::fill(im.bicgV.begin(), im.bicgV.end(), Complex(0.0, 0.0));
    Complex rhoPrev(1.0, 0.0);
    Complex alpha(1.0, 0.0);
    Complex omega(1.0, 0.0);
    const int maxIter = std::max(1, cfg.sorMaxIter);

    for (int it = 1; it <= maxIter && !converged; ++it) {
        if (cancel && cancel->load(std::memory_order_relaxed))
            break;
        if (!waitWhilePaused(pause, cancel))
            break;
        const Complex rho = dotConj(im.bicgRhat, im.bicgR, workers);
        if (!std::isfinite(std::abs(rho)) || std::abs(rho) < 1.0e-300)
            break;
        if (it == 1) {
            im.bicgP = im.bicgR;
        } else {
            if (std::abs(omega) < 1.0e-300)
                break;
            const Complex beta = (rho / rhoPrev) * (alpha / omega);
            const size_t n = im.bicgP.size();
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (size_t i = 0; i < n; ++i)
                im.bicgP[i] = im.bicgR[i] + beta * (im.bicgP[i] - omega * im.bicgV[i]);
        }
        mgApply(im, im.bicgP, im.bicgPHat, workers);
        applyA(L0, im.bicgPHat, im.bicgV, workers);
        const Complex denom = dotConj(im.bicgRhat, im.bicgV, workers);
        if (!std::isfinite(std::abs(denom)) || std::abs(denom) < 1.0e-300)
            break;
        alpha = rho / denom;
        {
            const size_t n = im.bicgS.size();
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (size_t i = 0; i < n; ++i)
                im.bicgS[i] = im.bicgR[i] - alpha * im.bicgV[i];
        }
        const double snorm = std::sqrt(std::max(0.0, norm2(im.bicgS, workers)));
        if (snorm <= tolAbs) {
            const size_t n = x.size();
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (size_t i = 0; i < n; ++i)
                x[i] += alpha * im.bicgPHat[i];
            im.bicgR = im.bicgS;
            converged = true;
            iterations = it;
            break;
        }
        mgApply(im, im.bicgS, im.bicgSHat, workers);
        applyA(L0, im.bicgSHat, im.bicgT, workers);
        const Complex tt = dotConj(im.bicgT, im.bicgT, workers);
        if (!std::isfinite(std::abs(tt)) || std::abs(tt) < 1.0e-300)
            break;
        omega = dotConj(im.bicgT, im.bicgS, workers) / tt;
        if (!std::isfinite(std::abs(omega)))
            break;
        {
            const size_t n = x.size();
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (size_t i = 0; i < n; ++i)
                x[i] += alpha * im.bicgPHat[i] + omega * im.bicgSHat[i];
        }
        {
            const size_t n = im.bicgR.size();
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
            for (size_t i = 0; i < n; ++i)
                im.bicgR[i] = im.bicgS[i] - omega * im.bicgT[i];
        }
        rnorm = std::sqrt(std::max(0.0, norm2(im.bicgR, workers)));
        iterations = it;
        if (!std::isfinite(rnorm))
            break;
        if (rnorm <= tolAbs) {
            converged = true;
            break;
        }
        rhoPrev = rho;
    }

    double maxNorm = 0.0;
#pragma omp parallel for schedule(static) num_threads(workers) reduction(max : maxNorm) \
    if (workers > 1)
    for (size_t i = 0; i < N; ++i) {
        const double v = std::norm(x[i]);
        if (std::isfinite(v) && v > maxNorm)
            maxNorm = v;
    }
    maxFieldAbs = std::sqrt(maxNorm);
    return converged;
}

} // namespace detail
} // namespace pwe
