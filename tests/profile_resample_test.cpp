// Модульная проверка 1D PCHIP-ресемплирования профилей.
//
// Проверяем:
//   * точное прохождение кривой через исходные узлы (включая сетку не из
//     степени двойки — типичную после обрезки PML и рельефа);
//   * отсутствие выбросов («звона») на резком интерференционном провале;
//   * сохранение линейной функции без искажений;
//   * вырожденные случаи N < 3 и разрывы по неопределённым точкам.
#include "profile_resample.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <utility>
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

double maxAbsDiff(double a, double b)
{
    return std::abs(a - b);
}

} // namespace

int main()
{
    // 1. Точное прохождение через исходные узлы на не-степенной-двойки N.
    {
        const std::vector<double> xs{0.0, 0.35, 1.1, 2.4, 3.75, 5.2};
        const std::vector<double> ys{-1.0, -7.5, -2.0, -18.0, -4.0, -0.5};
        const int factor = 4;
        const auto out = resampleProfilePchip(xs, ys, factor);
        const size_t expected = xs.size() + (xs.size() - 1) * static_cast<size_t>(factor - 1);
        check(out.size() == expected, "число точек = factor подшагов на интервал",
              std::to_string(out.size()) + " из " + std::to_string(expected));
        bool allNodesExact = true;
        for (size_t i = 0; i < xs.size(); ++i) {
            const size_t idx = i * static_cast<size_t>(factor);
            if (idx >= out.size() || maxAbsDiff(out[idx].first, xs[i]) > 1.0e-12 ||
                maxAbsDiff(out[idx].second, ys[i]) > 1.0e-12) {
                allNodesExact = false;
            }
        }
        check(allNodesExact, "кривая точно проходит через исходные узлы");
    }

    // 2. Резкий провал (лепесток Ллойда): никакого выхода за пределы
    //    соседних значений, в том числе ниже -45 дБ.
    {
        const std::vector<double> xs{0.0, 1.0, 2.0, 3.0, 4.0};
        const std::vector<double> ys{0.0, -5.0, -45.0, -4.0, 0.0};
        const int factor = 8;
        const auto out = resampleProfilePchip(xs, ys, factor);
        bool noOvershoot = true;
        double minValue = 0.0;
        for (const auto& p : out) {
            minValue = std::min(minValue, p.second);
            // Находим интервал по исходным xs и проверяем локальные границы.
            for (size_t i = 0; i + 1 < xs.size(); ++i) {
                if (p.first >= xs[i] - 1.0e-12 && p.first <= xs[i + 1] + 1.0e-12) {
                    const double lo = std::min(ys[i], ys[i + 1]);
                    const double hi = std::max(ys[i], ys[i + 1]);
                    if (p.second < lo - 1.0e-10 || p.second > hi + 1.0e-10)
                        noOvershoot = false;
                }
            }
        }
        check(noOvershoot, "нет выбросов за пределы соседних узлов на провале",
              "минимум " + std::to_string(minValue) + " дБ");
    }

    // 3. Линейная функция y = a x + b сохраняется без искажений.
    {
        const std::vector<double> xs{0.0, 0.3, 1.7, 2.2, 4.9};
        const double a = -2.5;
        const double b = 1.25;
        std::vector<double> ys;
        ys.reserve(xs.size());
        for (double x : xs)
            ys.push_back(a * x + b);
        const auto out = resampleProfilePchip(xs, ys, 5);
        double maxErr = 0.0;
        for (const auto& p : out)
            maxErr = std::max(maxErr, std::abs(p.second - (a * p.first + b)));
        check(maxErr < 1.0e-10, "линейная функция сохраняется",
              "макс. ошибка " + std::to_string(maxErr));
    }

    // 4. Вырожденные случаи N < 3.
    {
        const auto empty = resampleProfilePchip({}, {}, 4);
        check(empty.empty(), "пустой профиль даёт пустой результат");

        const auto one = resampleProfilePchip({2.5}, {-12.0}, 4);
        check(one.size() == 1 && maxAbsDiff(one[0].first, 2.5) < 1.0e-12 &&
                  maxAbsDiff(one[0].second, -12.0) < 1.0e-12,
              "одна точка возвращается как есть");

        const auto two = resampleProfilePchip({0.0, 3.0}, {0.0, -9.0}, 4);
        const bool twoOk = two.size() == 5 && maxAbsDiff(two.front().second, 0.0) < 1.0e-12 &&
                           maxAbsDiff(two.back().second, -9.0) < 1.0e-12;
        bool linearTwo = twoOk;
        for (const auto& p : two) {
            const double expected = -3.0 * p.first;
            if (maxAbsDiff(p.second, expected) > 1.0e-12)
                linearTwo = false;
        }
        check(twoOk && linearTwo, "две точки интерполируются линейно (N = 2)");
    }

    // 5. Разрыв по неопределённой точке (-1e30): сегменты не соединяются,
    //    и каждый из них интерполируется независимо.
    {
        std::vector<double> xs{0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        std::vector<double> ys{0.0, -10.0, kProfileUndefined, -5.0, -5.0, kProfileUndefined, 2.0};
        const auto out = resampleProfilePchip(xs, ys, 2);
        int sentinels = 0;
        bool noBridge = true;
        for (const auto& p : out) {
            if (p.second <= kProfileValidThreshold) {
                ++sentinels;
                continue;
            }
            if (std::abs(p.first - 3.0) < 1.0e-12 && p.second < -5.0 - 1.0e-10)
                noBridge = false;
        }
        const bool hasSegments = out.size() >= 2;
        check(sentinels == 2 && noBridge && hasSegments,
              "разрывы делят профиль на независимые сегменты",
              "разделителей " + std::to_string(sentinels) + ", точек " +
                  std::to_string(out.size()));
    }

    // 6. Адаптивный множитель: в разумных пределах, не больше 8 подшагов.
    {
        const int fSmall = profilePchipFactor(40);
        const int fMid = profilePchipFactor(256);
        const int fBig = profilePchipFactor(2048);
        check(fSmall >= 1 && fSmall <= 8 && fMid >= 1 && fMid <= 8 && fBig >= 1 &&
                  fBig <= 8,
              "адаптивный factor ограничен диапазоном 1…8",
              std::to_string(fSmall) + ", " + std::to_string(fMid) + ", " +
                  std::to_string(fBig));
    }

    std::cout << '\n';
    if (g_failures == 0)
        std::cout << "Все проверки пройдены.\n";
    else
        std::cout << "Провалено проверок: " << g_failures << '\n';
    return g_failures == 0 ? 0 : 1;
}
