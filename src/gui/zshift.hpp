#pragma once

#include <QImage>

#include <algorithm>
#include <cmath>
#include <vector>

// Сдвиг колонок растра на дробное число строк вверх: так поле, посчитанное в
// координатах Z′ (над местным рельефом), переносится в абсолютные высоты Z.
//
// shifts[j] — на сколько строк поднять колонку j; значение обрезается по
// [0, height]. Дробный сдвиг читается линейной интерполяцией двух соседних
// строк: округление до целой строки сдвигало колонку целиком и давало на карте
// вертикальные полосы со швом на каждом переходе рельефа через строку сетки.
// Ячейки «нет данных» (прозрачные пиксели) не размываются: если определена
// только одна из двух строк, берётся она, а не смесь с прозрачным фоном.
inline QImage shiftColumnsByRows(const QImage& src, const std::vector<double>& shifts)
{
    QImage out(src.width(), src.height(), QImage::Format_ARGB32);
    out.fill(Qt::transparent);
    if (src.isNull() || src.format() != QImage::Format_ARGB32)
        return out;

    const int w = src.width();
    const int h = src.height();
    if (w <= 0 || h <= 0 || shifts.size() < static_cast<size_t>(w))
        return out;

    auto mix = [](int from, int to, double t) {
        return static_cast<int>(std::lround(from + (to - from) * t));
    };
    auto blend = [&mix](QRgb a, QRgb b, double t) {
        return qRgba(mix(qRed(a), qRed(b), t), mix(qGreen(a), qGreen(b), t),
                     mix(qBlue(a), qBlue(b), t), mix(qAlpha(a), qAlpha(b), t));
    };

    for (int j = 0; j < w; ++j) {
        // Нечисловой сдвиг (рельеф без данных) не должен ронять выборку строк:
        // оставляем колонку на месте, как и раньше при пустом рельефе.
        const double raw = shifts[static_cast<size_t>(j)];
        const double shift =
            std::isfinite(raw) ? std::clamp(raw, 0.0, static_cast<double>(h)) : 0.0;
        const int shiftLo = static_cast<int>(std::floor(shift));
        const double frac = shift - static_cast<double>(shiftLo);

        for (int row = 0; row < h; ++row) {
            // Строка row результата читается из дробной строки row + shift
            // источника. Верхние строки источника (поле выше сетки) срезаются,
            // нижние остаются прозрачными — там под полем рельеф.
            const int srcLo = row + shiftLo;
            if (srcLo < 0)
                continue;
            if (srcLo >= h)
                break;

            QRgb* dst = reinterpret_cast<QRgb*>(out.scanLine(row));
            const QRgb lo = reinterpret_cast<const QRgb*>(src.constScanLine(srcLo))[j];
            const bool haveLo = qAlpha(lo) != 0;
            QRgb color = lo;
            if (frac > 1.0e-9) {
                if (srcLo + 1 < h) {
                    const QRgb hi = reinterpret_cast<const QRgb*>(src.constScanLine(srcLo + 1))[j];
                    const bool haveHi = qAlpha(hi) != 0;
                    if (haveLo && haveHi)
                        color = blend(lo, hi, frac);
                    else if (haveHi)
                        color = hi;
                } else {
                    // Нижняя кромка растра: следующей строки источника нет,
                    // она осталась за краем. Дробный сдвиг означает, что
                    // кромка приходится на долю frac ниже последней строки,
                    // поэтому альфа гаснет на (1 − frac), а не обрывается
                    // ступенькой в целый пиксель. RGB не трогаем: цвет
                    // остаётся цветом поля, а не смесью с фоном.
                    color = qRgba(qRed(lo), qGreen(lo), qBlue(lo),
                                  static_cast<int>(std::lround(qAlpha(lo) * (1.0 - frac))));
                }
            }
            dst[j] = color;
        }
    }

    return out;
}
