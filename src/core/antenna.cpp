#include "antenna.hpp"

#include "fft2.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <vector>

namespace pwe {
namespace {

double deg2rad(double deg)
{
    return deg * kPi / 180.0;
}

double smoothstep(double t)
{
    t = std::clamp(t, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

// Мягкое окно в поперечном направлении: 0 на краю, 1 внутри физической зоны.
double sideTaper(int index, int n, int pmlWidth)
{
    if (pmlWidth <= 0)
        return 1.0;
    if (index < pmlWidth)
        return smoothstep(static_cast<double>(index) / pmlWidth);
    if (index >= n - pmlWidth)
        return smoothstep(static_cast<double>(n - 1 - index) / pmlWidth);
    return 1.0;
}

double antennaPattern(const AntennaConfig& cfg, double thetaY, double thetaZ)
{
    const double centerY = deg2rad(cfg.azimuthDeg);
    const double centerZ = deg2rad(cfg.elevationDeg);

    switch (cfg.pattern) {
    case AntennaPattern::Gaussian: {
        const double wy = std::max(deg2rad(cfg.beamWidthYDeg), 1e-6);
        const double wz = std::max(deg2rad(cfg.beamWidthZDeg), 1e-6);
        const double ay = (thetaY - centerY) / wy;
        const double az = (thetaZ - centerZ) / wz;
        return std::exp(-(ay * ay + az * az));
    }
    case AntennaPattern::CosinePower: {
        const double dy = thetaY - centerY;
        const double dz = thetaZ - centerZ;
        if (std::abs(dy) >= 0.5 * kPi || std::abs(dz) >= 0.5 * kPi)
            return 0.0;
        const double q = std::max(cfg.cosinePower, 0.1);
        return std::pow(std::cos(dy) * std::cos(dz), q);
    }
    }

    return 0.0;
}

} // namespace

SourceField buildSource(const AntennaConfig& antenna, const GridConfig& grid, int pmlWidth,
                        Fft2D& fft, const std::vector<double>* columnShiftMeters)
{
    const int ny = grid.ny;
    const int nz = grid.nz;
    const double k0 = grid.k0;
    const double dky = 2.0 * kPi / (static_cast<double>(ny) * grid.dy);
    const double dkz = 2.0 * kPi / (static_cast<double>(nz) * grid.dz);

    const bool hasColumnShift = columnShiftMeters != nullptr;
    if (hasColumnShift && static_cast<int>(columnShiftMeters->size()) != ny)
        throw std::invalid_argument("buildSource: профиль сдвига не совпадает с ny");

    // Высота, на которой строится исходная апертура. При сдвиге колонок
    // (неровный рельеф в плоскости x0) поле удобно сначала поднять на
    // защитную высоту, чтобы его хвост под землёй не завернулся на верхнюю
    // границу периодической сетки. Иначе при низкой антенне и узком луче
    // (широкой апертуре) этот завернувшийся хвост после сдвига вниз
    // оказывается в середине области и даёт ложный пучок.
    double hBase = antenna.height;
    std::vector<double> effectiveShift;
    if (hasColumnShift) {
        const double lambda = 2.0 * kPi / k0;
        double halfZRad = 0.0;
        if (antenna.pattern == AntennaPattern::CosinePower)
            halfZRad = cosineHalfWidthRad(antenna.cosinePower);
        else
            halfZRad = std::max(deg2rad(antenna.beamWidthZDeg), 1.0e-6);
        // Полуширина апертуры по уровню 1/e: λ/(π·θ_z). Четыре таких
        // полуширины дают хвост e^(−16) ≈ 10^(−7) — это уже численный ноль.
        const double guard = 4.0 * lambda / (kPi * halfZRad);
        if (hBase < guard) {
            const double middle = 0.5 * static_cast<double>(nz) * grid.dz;
            if (middle > hBase)
                hBase = std::min(guard, middle);
        }
        const double baseOffset = hBase - antenna.height;
        effectiveShift.resize(static_cast<size_t>(ny));
        for (int j = 0; j < ny; ++j)
            effectiveShift[static_cast<size_t>(j)] =
                (*columnShiftMeters)[static_cast<size_t>(j)] - baseOffset;
    }

    // Ось Y центрирована: y_j = (j - ny/2) * dy. Сдвигаем апертуру
    // фазовой линейкой в центр сетки, чтобы источник не касался PML.
    const double yCenter = 0.5 * static_cast<double>(ny) * grid.dy;

    std::vector<Complex> field(static_cast<size_t>(ny) * nz, Complex(0.0, 0.0));

    // 1. Угловой спектр.
    for (int j = 0; j < ny; ++j) {
        const int jj = (j < ny / 2) ? j : j - ny;
        const double ky = jj * dky;

        for (int m = 0; m < nz; ++m) {
            const int mm = (m < nz / 2) ? m : m - nz;
            const double kz = mm * dkz;

            if (ky * ky + kz * kz > k0 * k0)
                continue;

            const double thetaY = std::asin(std::clamp(ky / k0, -1.0, 1.0));
            const double thetaZ = std::asin(std::clamp(kz / k0, -1.0, 1.0));
            const double amplitude = antennaPattern(antenna, thetaY, thetaZ);
            if (amplitude == 0.0)
                continue;

            // Сдвиг апертуры на высоту антенны и в центр по Y:
            // IFFT[A * exp(-i (ky*yCenter + kz*h))] даёт поле,
            // сосредоточенное около y = 0, z' = hBase.
            const double phase = -kz * hBase - ky * yCenter;
            const Complex shift(std::cos(phase), std::sin(phase));

            field[static_cast<size_t>(j) * nz + m] = amplitude * shift;
        }
    }

    // 2. Обратное 2D БПФ: спектр -> поле на плоскости X = 0.
    fft.inverse(field, ny, nz);

    // 2а. Перенос апертуры в координаты z' = z − h(x0, y). Физическая
    // апертура плоская и идёт с постоянной высоты h_a + h(x0,0); на срезе
    // z' её центр оказывается на h_a + h(x0,0) − h(x0,y). Без этого
    // поперечный профиль рельефа в плоскости источника не учитывался бы:
    // над склоном по Y луч запускался бы параллельно земле, а не
    // горизонтально, и F у источника уходил бы на единицы дБ.
    if (hasColumnShift) {
        struct ActiveColumn {
            int j;
            double shift;
        };
        std::vector<ActiveColumn> active;
        active.reserve(static_cast<size_t>(ny));
        double maxAbsCells = 0.0;
        for (int j = 0; j < ny; ++j) {
            const double shift = effectiveShift[static_cast<size_t>(j)];
            if (std::abs(shift) <= 1.0e-12)
                continue;
            const double cells = shift / grid.dz;
            if (std::abs(cells) >= static_cast<double>(nz)) {
                // Сдвиг больше домена: вся колонка уходит за пределы Z′, а не
                // должна заворачиваться периодическим сдвигом обратно в поле.
                const size_t row = static_cast<size_t>(j) * nz;
                for (int m = 0; m < nz; ++m)
                    field[row + static_cast<size_t>(m)] = Complex(0.0, 0.0);
                continue;
            }
            active.push_back({j, shift});
            maxAbsCells = std::max(maxAbsCells, std::abs(cells));
        }
        if (!active.empty()) {
            // Сдвиг колонок делаем фазовым множителем exp(-i·k_z·s) в спектре
            // по Z′, а не линейной интерполяцией в пространстве: линейная
            // интерполяция оставляет на каждом узле излом второй производной,
            // заводит сеточные моды с k_z вплоть до Найквиста (≈ −80 дБ от
            // пика) и «крылышки» на трассе.
            //
            // Обе стороны сдвига считаем на буфере с нулевым дополнением
            // сверху и обрезаем результат к первым nz узлам. Дополнение нужно
            // в обе стороны: при отрицательном сдвиге оно не даёт ушедшему
            // под z′ = 0 полю завернуться на верхнюю границу, при
            // положительном — не даёт ушедшей выше границы части завернуться
            // к поверхности. Длина буфера выбирается по максимальному |s|
            // среди колонок; более длинные сдвиги обнулены выше.
            const int padCells = static_cast<int>(std::ceil(maxAbsCells));
            int padNz = nz;
            while (padNz < nz + padCells)
                padNz <<= 1;

            const int count = static_cast<int>(active.size());
            std::vector<Complex> padBuf(static_cast<size_t>(count) * padNz, Complex(0.0, 0.0));
            for (int i = 0; i < count; ++i) {
                const int j = active[static_cast<size_t>(i)].j;
                const size_t srcRow = static_cast<size_t>(j) * nz;
                const size_t dstRow = static_cast<size_t>(i) * padNz;
                for (int m = 0; m < nz; ++m)
                    padBuf[dstRow + static_cast<size_t>(m)] = field[srcRow + static_cast<size_t>(m)];
            }

            std::unique_ptr<Fft2D> localFft;
            Fft2D* zfft = &fft;
            if (padNz > fft.maxSize()) {
                localFft = std::make_unique<Fft2D>(padNz, 1);
                zfft = localFft.get();
            }
            zfft->forwardAlongZ(padBuf, count, padNz);
            const double dkzPad = 2.0 * kPi / (static_cast<double>(padNz) * grid.dz);
            for (int i = 0; i < count; ++i) {
                const double shift = active[static_cast<size_t>(i)].shift;
                const size_t row = static_cast<size_t>(i) * padNz;
                for (int m = 0; m < padNz; ++m) {
                    const int mm = (m < padNz / 2) ? m : m - padNz;
                    const double phase = -mm * dkzPad * shift;
                    padBuf[row + static_cast<size_t>(m)] *=
                        Complex(std::cos(phase), std::sin(phase));
                }
            }
            zfft->inverseAlongZ(padBuf, count, padNz);
            for (int i = 0; i < count; ++i) {
                const int j = active[static_cast<size_t>(i)].j;
                const size_t dstRow = static_cast<size_t>(j) * nz;
                const size_t srcRow = static_cast<size_t>(i) * padNz;
                for (int m = 0; m < nz; ++m)
                    field[dstRow + static_cast<size_t>(m)] =
                        padBuf[srcRow + static_cast<size_t>(m)];
            }
        }
    }

    double maxAbs = 0.0;
    for (const Complex& v : field)
        maxAbs = std::max(maxAbs, std::abs(v));

    if (!(maxAbs > 0.0) || !std::isfinite(maxAbs))
        throw std::runtime_error("ДН антенны не попала в область распространяющихся волн");

    const double invMax = 1.0 / maxAbs;
    for (Complex& v : field)
        v *= invMax;

    // 3. Плавное гашение в PML по бокам и сверху. На земле (m = 0) значение
    // не обнуляется: в марше первый же шаг sorStep выставляет его по условию
    // Леонтовича, а в опорном поле свободного пространства обнуление дало бы
    // искусственную «выемку» у поверхности (заметную для низкой антенны).
    for (int j = 0; j < ny; ++j) {
        const double fy = sideTaper(j, ny, pmlWidth);
        for (int m = 0; m < nz; ++m) {
            double fz = 1.0;
            if (pmlWidth > 0 && m >= nz - pmlWidth)
                fz = smoothstep(static_cast<double>(nz - 1 - m) / pmlWidth);

            Complex& v = field[static_cast<size_t>(j) * nz + m];
            v *= fy * fz;
        }
    }

    SourceField out;
    out.spectrum = field;
    fft.forward(out.spectrum, ny, nz);
    out.field = std::move(field);
    return out;
}

} // namespace pwe
