#pragma once

#include <complex>
#include <cstddef>
#include <numbers>

namespace pwe {

using Complex = std::complex<double>;

inline constexpr double kPi = std::numbers::pi;
inline constexpr double kSpeedOfLight = 299792458.0; // м/с
inline constexpr double kEps0 = 8.8541878128e-12;    // Ф/м
inline constexpr double kEarthRadius = 6371000.0;    // м, средний радиус Земли

// Поперечная сетка и волновое число. Ось X направлена вдоль трассы,
// Y — горизонтальная поперечная ось, Z — вертикаль.
struct GridConfig {
    int ny = 256;                // число узлов по Y (степень двойки)
    int nz = 128;                // число узлов по Z (степень двойки)
    double dy = 0.10;            // шаг по Y, м
    double dz = 0.10;            // шаг по Z, м
    double k0 = 2.0 * kPi / 0.3; // волновое число, 1/м
};

inline bool isPowerOfTwo(int n)
{
    return n >= 2 && (n & (n - 1)) == 0;
}

} // namespace pwe
