#pragma once

#include <QRgb>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace colormap {

namespace detail {

// Полиномиальное приближение палитры Google Turbo (t in [0, 1]).
inline QRgb turboExact(double t)
{
    t = std::clamp(t, 0.0, 1.0);

    auto poly = [t](double c0, double c1, double c2, double c3, double c4, double c5) {
        return c0 + t * (c1 + t * (c2 + t * (c3 + t * (c4 + t * c5))));
    };

    const double r =
        poly(0.13572138, 4.61539260, -42.66032258, 132.13108234, -152.94239396, 59.28637943);
    const double g = poly(0.09140261, 2.19418839, 4.84296658, -14.18503333, 4.27729857, 2.82956604);
    const double b =
        poly(0.10667330, 12.64194608, -60.58204836, 110.36276771, -89.90310912, 27.34824973);

    return qRgb(static_cast<int>(std::lround(std::clamp(r, 0.0, 1.0) * 255.0)),
                static_cast<int>(std::lround(std::clamp(g, 0.0, 1.0) * 255.0)),
                static_cast<int>(std::lround(std::clamp(b, 0.0, 1.0) * 255.0)));
}

// В 8-битном канале 256 градаций, а уровней таблицы 1024: шаг заведомо
// мельче кванта канала, поэтому подмена полинома таблицей на глаз незаметна.
constexpr int kTurboLutSize = 1024;

inline const std::array<QRgb, kTurboLutSize>& turboLut()
{
    // Локальная статика в inline-функции: одна таблица на программу,
    // инициализация потокобезопасна (C++11).
    static const std::array<QRgb, kTurboLutSize> table = [] {
        std::array<QRgb, kTurboLutSize> t{};
        for (int i = 0; i < kTurboLutSize; ++i)
            t[static_cast<size_t>(i)] =
                turboExact(static_cast<double>(i) / static_cast<double>(kTurboLutSize - 1));
        return t;
    }();
    return table;
}

} // namespace detail

// Цвет палитры. Карта и легенда запрашивают его на каждый пиксель, поэтому
// горячий путь идёт через таблицу (см. turboLut), а полином остаётся для её
// построения.
inline QRgb turboRgb(double t)
{
    if (!std::isfinite(t))
        return detail::turboLut().front();
    t = std::clamp(t, 0.0, 1.0);
    const int index =
        static_cast<int>(std::llround(t * static_cast<double>(detail::kTurboLutSize - 1)));
    return detail::turboLut()[static_cast<size_t>(index)];
}

} // namespace colormap
