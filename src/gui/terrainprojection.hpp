#pragma once

#include <cmath>

// Ортогональная проекция поверхности рельефа на экран. Вынесена из
// TerrainViewItem отдельной функцией без Qt, чтобы соглашение о знаках можно
// было проверить тестом: перепутанное направление оси Y не видно в коде, но
// сразу заметно на картинке.

namespace terrainview {

// sx, sy — экранные координаты (sy растёт вверх), depth — насколько точка
// ближе к наблюдателю (сортировка закраски идёт по возрастанию depth).
struct Projected {
    double sx = 0.0;
    double sy = 0.0;
    double depth = 0.0;
};

// Соглашение о знаках — как у карты поля: если встать со стороны антенны и
// направить дальность +X вглубь экрана, то +Y уходит вправо, +Z — вверх.
// Такой взгляд в правой системе дал бы sx = −x·sin(yaw) + y·cos(yaw) и +Y
// слева; карта же рисует +Y справа, поэтому здесь знак sx обратный:
// sx = x·sin(yaw) − y·cos(yaw). При yaw = π (взгляд от антенны вдоль +X)
// получается sx = +y, а depth убывает с ростом x — дальняя часть уходит
// вглубь экрана.
inline Projected project(double yaw, double pitch, double x, double y, double z)
{
    const double sa = std::sin(yaw);
    const double ca = std::cos(yaw);
    const double se = std::sin(pitch);
    const double ce = std::cos(pitch);

    Projected p;
    p.sx = x * sa - y * ca;
    p.sy = -x * se * ca - y * se * sa + z * ce;
    p.depth = x * ce * ca + y * ce * sa + z * se;
    return p;
}

// Начальный угол обзора — взгляд со стороны антенны: π + 0.55. При π
// дальность +X уходит вглубь экрана и +Y оказывается справа, добавка 0.55
// поворачивает вид так, чтобы поверхность была видна в плане, а не в профиль.
constexpr double kDefaultYaw = 3.14159265358979323846 + 0.55;
constexpr double kDefaultPitch = 0.62;

} // namespace terrainview
