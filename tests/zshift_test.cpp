// Проверка переноса растра в абсолютные высоты Z: сдвиг колонок на дробное
// число строк. Раньше сдвиг округлялся до целой строки, и колонка целиком
// прыгала на полстроки — на карте это выглядело вертикальными полосами со
// швом на каждом переходе рельефа через строку сетки.
#include "zshift.hpp"

#include <QImage>

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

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

// Плавный растр: яркость строки равна 2·row, поэтому шаг интерполяции в
// полстроки виден в 8-битной яркости как ровно одна единица.
QImage rampImage(int w, int h)
{
    QImage image(w, h, QImage::Format_ARGB32);
    for (int row = 0; row < h; ++row) {
        const int level = 2 * row;
        for (int col = 0; col < w; ++col)
            image.setPixel(col, row, qRgb(level, level, level));
    }
    return image;
}

int levelAt(const QImage& image, int col, int row)
{
    return qRed(image.pixel(col, row));
}

} // namespace

int main()
{
    const std::vector<double> shiftByHalf(4, 0.5);

    // 1. Нулевой сдвиг ничего не меняет.
    {
        const QImage src = rampImage(4, 64);
        const QImage dst = shiftColumnsByRows(src, std::vector<double>(4, 0.0));
        bool same = !dst.isNull() && dst.size() == src.size();
        for (int row = 0; same && row < src.height(); ++row)
            for (int col = 0; same && col < src.width(); ++col)
                same = dst.pixel(col, row) == src.pixel(col, row);
        check(same, "Сдвиг 0: растр не меняется");
    }

    // 2. Целый сдвиг совпадает с ручным переносом строк: колонка поднимается
    //    на k строк, верхние k строк источника срезаются, нижние прозрачны.
    {
        const QImage src = rampImage(3, 32);
        const QImage dst = shiftColumnsByRows(src, std::vector<double>(3, 3.0));
        bool ok = !dst.isNull();
        for (int row = 0; ok && row < src.height(); ++row) {
            for (int col = 0; ok && col < src.width(); ++col) {
                if (row < src.height() - 3)
                    ok = dst.pixel(col, row) == src.pixel(col, row + 3);
                else
                    ok = qAlpha(dst.pixel(col, row)) == 0;
            }
        }
        check(ok, "Целый сдвиг 3: строки перенесены, низ прозрачен");
    }

    // 3. Дробный сдвиг интерполируется: полстроки — ровно середина между
    //    двумя строками. При округлении до целой строки получилась бы
    //    яркость 2·row или 2·row + 2, то есть ошибка в целую строку.
    {
        const QImage dst = shiftColumnsByRows(rampImage(4, 128), shiftByHalf);
        int maxErr = 0;
        bool ok = !dst.isNull();
        for (int row = 0; ok && row < dst.height() - 2; ++row)
            for (int col = 0; col < dst.width(); ++col) {
                // Ожидание: яркость строки row + 0.5 → 2·row + 1.
                maxErr = std::max(maxErr, std::abs(levelAt(dst, col, row) - (2 * row + 1)));
                ok = ok && qAlpha(dst.pixel(col, row)) == 255;
            }
        check(ok && maxErr <= 1, "Дробный сдвиг 0.5: полстро­ки, а не ступенька",
              "макс. ошибка яркости = " + std::to_string(maxErr));
    }

    // 4. Между соседними колонками с плавно меняющимся сдвигом нет шва:
    //    смещение строки растёт вместе со сдвигом, а не прыгает на строку.
    //    Сдвиг колонки восстанавливаем по яркости строки 40 (2 единицы на
    //    строку), соседние колонки отличаются на четверть строки.
    {
        const int w = 24;
        std::vector<double> shifts(static_cast<size_t>(w));
        for (int col = 0; col < w; ++col)
            shifts[static_cast<size_t>(col)] = 0.25 * col;
        const QImage dst = shiftColumnsByRows(rampImage(w, 128), shifts);

        int maxStepRows = 0;
        int fractionalSteps = 0;
        bool ok = !dst.isNull();
        for (int col = 1; ok && col < w; ++col) {
            const double here = (levelAt(dst, col, 40) - 80) / 2.0;
            const double prev = (levelAt(dst, col - 1, 40) - 80) / 2.0;
            const double step = std::abs(here - prev);
            maxStepRows = std::max(maxStepRows, static_cast<int>(std::lround(step * 1000.0)));
            if (step > 0.1 && step < 0.9)
                ++fractionalSteps;
        }
        // Плавный сдвиг: шаг между колонками — четверть строки плюс-минус
        // округление яркости, то есть заметно меньше строки. При округлении
        // сдвига до целой строки шаг был бы ровно в строку (шов).
        check(ok && maxStepRows <= 900 && fractionalSteps >= w / 2,
              "Плавный сдвиг: между колонками нет шва",
              "макс. шаг = " + std::to_string(maxStepRows) +
                  " тыс. строк, дробных шагов = " + std::to_string(fractionalSteps));
    }

    // 5. Ячейки «нет данных» не размываются: на границе поля с прозрачным
    //    фоном не появляется полупрозрачных или затемнённых пикселей.
    {
        QImage src(4, 32, QImage::Format_ARGB32);
        src.fill(Qt::transparent);
        for (int row = 0; row < 10; ++row)
            for (int col = 0; col < src.width(); ++col)
                src.setPixel(col, row, qRgb(255, 0, 0));
        const QImage dst = shiftColumnsByRows(src, shiftByHalf);

        bool ok = !dst.isNull();
        int opaqueRows = 0;
        for (int row = 0; ok && row < dst.height(); ++row) {
            const QRgb px = dst.pixel(0, row);
            if (qAlpha(px) != 0) {
                ++opaqueRows;
                ok = px == qRgb(255, 0, 0);
            }
        }
        // 10 непрозрачных строк источника при сдвиге в полстроки: граница
        // остаётся целой строкой, промежуточного цвета нет.
        check(ok && opaqueRows == 10, "«Нет данных» не размывается",
              "непрозрачных строк = " + std::to_string(opaqueRows));
    }

    // 6. Нечисловой сдвиг не роняет выборку: колонка остаётся на месте.
    {
        const QImage src = rampImage(4, 32);
        std::vector<double> shifts(4, 0.0);
        shifts[1] = std::nan("");
        const QImage dst = shiftColumnsByRows(src, shifts);
        bool ok = !dst.isNull();
        for (int row = 0; ok && row < src.height(); ++row)
            ok = dst.pixel(1, row) == src.pixel(1, row);
        check(ok, "Нечисловой сдвиг: колонка не портится");
    }

    // 7. Нижняя кромка растра при дробном сдвиге гаснет плавно. У самой
    //    нижней строки следующей строки источника нет — без гашения альфы
    //    кромка обрывалась бы ступенькой в целый пиксель, хотя сдвиг дробный,
    //    и вдоль кромки земли появлялась бы «лесенка» высотой в пиксель.
    {
        QImage src(3, 8, QImage::Format_ARGB32);
        for (int row = 0; row < src.height(); ++row)
            for (int col = 0; col < src.width(); ++col)
                src.setPixel(col, row, qRgb(200, 100, 50));
        const double frac = 0.5;
        const QImage dst = shiftColumnsByRows(src, std::vector<double>(3, frac));
        const QRgb bottom = dst.pixel(0, dst.height() - 1);
        // Альфа кромки — (1 − frac) от исходной, RGB сохраняется.
        const int expected = static_cast<int>(std::lround(255.0 * (1.0 - frac)));
        bool ok = !dst.isNull() && qAlpha(bottom) == expected && qRed(bottom) == 200 &&
                  qGreen(bottom) == 100 && qBlue(bottom) == 50;
        // Строка над кромкой ещё читается из двух полных строк и остаётся
        // непрозрачной: гасится только край.
        const QRgb above = dst.pixel(0, dst.height() - 2);
        ok = ok && qAlpha(above) == 255;
        check(ok, "Дробный сдвиг: нижняя кромка гаснет плавно",
              "альфа кромки = " + std::to_string(qAlpha(bottom)) + " (ожидалось " +
                  std::to_string(expected) + "), строка выше = " +
                  std::to_string(qAlpha(above)));
    }

    std::cout << '\n';
    if (g_failures == 0)
        std::cout << "Все проверки пройдены.\n";
    else
        std::cout << "Провалено проверок: " << g_failures << '\n';

    return g_failures == 0 ? 0 : 1;
}
