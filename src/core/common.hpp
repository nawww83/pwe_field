#pragma once

#include <algorithm>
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
    int ny = 256;                // число узлов по Y (2^k · 3^l, l <= 3)
    int nz = 128;                // число узлов по Z (2^k · 3^l, l <= 3)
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

// Допустимый размер одномерного БПФ: N = 2^k · 3^l, 0 <= l <= 3
// (множитель 3^l равен 1, 3, 9 или 27). Такие размеры дают более плотную
// лестницу, чем степени двойки, и поддерживаются разложением Кули–Тьюки
// поверх radix-2/4 движка.
inline bool isSmoothFftSize(int n)
{
    if (n <= 0)
        return false;
    int k = n;
    int l = 0;
    while (l < 3 && k % 3 == 0) {
        k /= 3;
        ++l;
    }
    return k > 0 && (k & (k - 1)) == 0;
}

// Допустимый размер поперечной сетки решателя: не меньше 16, кратен 16
// (гарантирует чётность для найквистовской моды и не менее четырёх уровней
// деления пополам в Multigrid) и является допустимым размером БПФ.
inline bool isSmoothGridSize(int n)
{
    return n >= 16 && n % 16 == 0 && isSmoothFftSize(n);
}

// Наименьший допустимый размер сетки >= max(wanted, minVal) и <= maxVal.
// Если в пределах [minVal, maxVal] такого размера нет (wanted близок к
// пределу), возвращается наибольший допустимый размер <= maxVal.
inline int nextSmoothGridSize(int wanted, int minVal = 16, int maxVal = 8192)
{
    if (maxVal < minVal)
        return maxVal;
    const int start = std::max(wanted, minVal);
    const int from = std::max(start, 16);
    for (int n = from; n <= maxVal; ++n) {
        if (isSmoothGridSize(n))
            return n;
    }
    for (int n = maxVal; n >= minVal; --n) {
        if (isSmoothGridSize(n))
            return n;
    }
    return std::max(minVal, 16);
}

} // namespace pwe
