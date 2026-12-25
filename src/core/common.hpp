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
    // Качество поперечной сетки в долях λ (4 — черновик, 6 — обычная,
    // 10 — точная). Используется для согласования требования к объекту с
    // выбранной точностью: внутри диэлектрика шаг ограничивается λ/(k·n),
    // а не всегда λ/(10·n). 0 — взять значение по умолчанию (обычная).
    double qualityDiv = 6.0;
};

inline bool isPowerOfTwo(int n)
{
    return n >= 2 && (n & (n - 1)) == 0;
}

} // namespace pwe
