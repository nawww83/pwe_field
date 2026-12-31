#pragma once

#include <memory>
#include <vector>

namespace pwe {

enum class TerrainKind {
    Flat,
    Sinusoid,     // h(y), не зависит от x
    GaussianHill, // гауссов гребень вдоль x, h(y)
    Rough,        // шероховатость вдоль y, не зависит от x
    Sea,          // направленное морское волнение h(x, y)
    Wedge, // клин/трапеция, ось поворачивается в плане: пьедестал со склонами
    GaussianBump, // полноценный 3D-холм h(x, y)
    Pyramid, // прямоугольная пирамида с линейными гранями h(x, y)
    RidgeAngle, // гребень под углом к трассе
    Sinusoid2D, // двумерная синусоида h(x, y)
    Plane,      // наклонная плоскость h = base + sx*x + sy*y
    HeightFile  // поверхность из файла высот (HeightField)
};

// Регулярная сетка высот, загруженная из файла. Строка 0 — нижний край
// (минимальный y), столбец 0 — x0. Высоты в метрах, неотрицательные.
struct HeightField {
    int nx = 0;            // число столбцов вдоль X
    int ny = 0;            // число строк вдоль Y
    double x0 = 0.0;       // x первого столбца, м
    double y0 = 0.0;       // y нижней строки, м
    double dx = 1.0;       // шаг между столбцами, м
    double dy = 1.0;       // шаг между строками, м
    std::vector<double> h; // nx*ny, h[row*nx + col]

    double minHeight = 0.0; // минимум после сдвига к h >= 0
    double maxHeight = 0.0; // максимум после сдвига к h >= 0
};

struct TerrainConfig {
    TerrainKind kind = TerrainKind::Sinusoid;

    double amplitude = 4.0; // м, высота неровностей (для Plane — базовая высота)
    double period = 120.0;  // м, характерный период вдоль Y
    double periodX = 120.0; // м, характерный период вдоль X (Sinusoid2D)
    // Фазы двумерной синусоиды (Sinusoid2D), °: сдвигают рябь вдоль своей
    // оси. 0 — прежний вид h = A·Sx·Sy без сдвига; 360° — полный период.
    double phaseXDeg = 0.0;
    double phaseYDeg = 0.0;
    double hillCenterY = 0.0; // м, центр холма/гребня/пирамиды по Y
    double hillCenterX = 0.0; // м, центр холма/гребня/пирамиды по X
    double hillWidth = 45.0; // м, полуширина по Y (Pyramid — полуразмер основания)
    double hillWidthX = 45.0; // м, полуширина по X (GaussianBump; Pyramid — полуразмер основания)
    // Доля полуразмеров основания на плоской вершине пирамиды: 0 — остриё,
    // 0.5 — площадка вдвое меньше основания. Высота площадки равна amplitude.
    double pyramidTopFraction = 0.0;
    double ridgeAngleDeg = 0.0; // °, угол гребня к оси X (RidgeAngle)
    double slopeX = 0.0;        // dH/dX для Plane
    double slopeY = 0.0;        // dH/dY для Plane
    // Морское волнение (Sea): направление распространения волн к оси X, °,
    // полуширина сектора направлений и число волновых компонент. Длина
    // основной волны — period, высота — amplitude.
    double seaDirectionDeg = 0.0;
    double seaSpreadDeg = 30.0;
    int seaModes = 4;
    int roughModes = 4;         // число гармоник для Rough
    double roughness = 1.0;     // показатель спада амплитуд гармоник
    double wedgeBaseHalf = 15.0; // м, полуширина основания клина (Wedge)
    double wedgeTopHalf = 0.0; // м, полуширина плоской вершины клина (0 — остриё)
    double wedgeAngleDeg = 0.0; // °, поворот оси клина к оси X (Wedge)
    // Радиус скругления кромок клина и пирамиды, м. 0 — прежняя геометрия с
    // изломами. Скругление — не усечение: профиль остаётся C¹-гладким, без
    // скачков наклона, поэтому в поле нет возбуждения сеточных мод.
    double roundRadius = 0.0;

    // Заполняется только для TerrainKind::HeightFile. Общая неизменяемая
    // сетка: конфигурация копируется в поток расчёта, а сами высоты — нет.
    std::shared_ptr<const HeightField> heightField;
};

// Высота рельефа h(x, y) и её первые/вторые производные.
// h(x, y) должна быть неотрицательной: z' = 0 — самая низкая точка рельефа.
struct TerrainSample {
    double h = 0.0;
    double hx = 0.0;
    double hxx = 0.0;
    double hy = 0.0;
    double hyy = 0.0;
    double hxy = 0.0;
};

TerrainSample sampleTerrain(const TerrainConfig& cfg, double x, double y);

// Высота C¹-пирамиды с прямоугольным основанием 2·bx × 2·by и вершиной в
// центре (cx, cy) — та же поверхность, что у рельефа «Пирамида». Нужна и
// объекту «Пирамида», чтобы форма объекта и рельефа совпадала. amplitude —
// высота вершины/площадки, topFraction — доля полуразмеров основания на
// плоской вершине (0…0.95), roundRadius — радиус скругления кромок, м
// (0 — изломы).
TerrainSample samplePyramidSurface(double amplitude, double x, double y, double cx, double cy,
                                   double bx, double by, double topFraction, double roundRadius);

} // namespace pwe
