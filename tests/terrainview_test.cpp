// Ориентация 3D-вида поверхности: она должна совпадать с картой поля.
//
// На карте Y растёт вправо, Z — вверх, а дальность X уходит вглубь экрана.
// В 3D-виде, если встать со стороны антенны (дальность +X вглубь экрана),
// +Y тоже обязан быть справа, а не слева: иначе гребень, уходящий на карте
// вправо, на поверхности уезжает влево и поверхность кажется зеркальной.
#include "terrainprojection.hpp"

#include <cmath>
#include <iostream>
#include <string>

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

constexpr double kPi = 3.14159265358979323846;

} // namespace

int main()
{
    // 1. Взгляд от антенны вдоль +X: +Y справа, дальность уходит вглубь.
    {
        const double yaw = kPi; // камера за антенной, смотрит вдоль +X
        const auto left = terrainview::project(yaw, 0.6, -1.0, -1.0, 0.0);
        const auto right = terrainview::project(yaw, 0.6, -1.0, 1.0, 0.0);
        check(right.sx > left.sx, "Взгляд от антенны: +Y справа");

        const auto nearEnd = terrainview::project(yaw, 0.6, -1.0, 0.0, 0.0);
        const auto farEnd = terrainview::project(yaw, 0.6, 1.0, 0.0, 0.0);
        check(farEnd.depth < nearEnd.depth, "Взгляд от антенны: +X уходит вглубь экрана");
        check(farEnd.sy > nearEnd.sy, "Взгляд от антенны: дальняя часть выше ближней");
    }

    // 2. Начальный вид (со стороны антенны, чуть сбоку) сохраняет то же
    //    правило: у края антенны +Y правее −Y.
    {
        const auto left = terrainview::project(terrainview::kDefaultYaw,
                                               terrainview::kDefaultPitch, -1.0, -1.0, 0.0);
        const auto right = terrainview::project(terrainview::kDefaultYaw,
                                                terrainview::kDefaultPitch, -1.0, 1.0, 0.0);
        check(right.sx > left.sx, "Начальный вид: +Y справа");
    }

    // 3. Высота растёт вверх, а дальность не перевёрнута: дальний край лежит
    //    глубже ближнего (иначе вид развёрнут на 180°).
    {
        const auto low = terrainview::project(terrainview::kDefaultYaw,
                                              terrainview::kDefaultPitch, 0.0, 0.0, 0.0);
        const auto high = terrainview::project(terrainview::kDefaultYaw,
                                               terrainview::kDefaultPitch, 0.0, 0.0, 1.0);
        check(high.sy > low.sy, "Высота Z растёт вверх");

        const auto nearEnd = terrainview::project(terrainview::kDefaultYaw,
                                                  terrainview::kDefaultPitch, -1.0, 0.0, 0.0);
        const auto farEnd = terrainview::project(terrainview::kDefaultYaw,
                                                 terrainview::kDefaultPitch, 1.0, 0.0, 0.0);
        check(farEnd.depth < nearEnd.depth, "Начальный вид: дальность растёт вглубь");
    }

    // 4. Наклон гребня по Y виден с той же стороны, что и на карте: точка с
    //    большим y правее при любом x.
    {
        const double yaw = kPi;
        for (const double x : {-1.0, 0.0, 1.0}) {
            const auto minus = terrainview::project(yaw, 0.6, x, -0.5, 0.0);
            const auto plus = terrainview::project(yaw, 0.6, x, 0.5, 0.0);
            check(plus.sx > minus.sx, "Знак Y не зависит от дальности X");
        }
    }

    if (g_failures == 0)
        std::cout << "Все проверки пройдены\n";
    return g_failures == 0 ? 0 : 1;
}
