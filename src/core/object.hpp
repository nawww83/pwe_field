#pragma once

#include "common.hpp"
#include "terrain.hpp"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <vector>

namespace pwe {

// Поляризация объявлена в solver.hpp; для коэффициента отражения достаточно
// предварительного объявления, чтобы не замыкать include.
enum class Polarization;

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

// Крупный объект в области расчёта (здание, сооружение, облако и т. п.).
//
// В отличие от рельефа, объект — объёмное включение с заданными
// электрофизическими свойствами, а не граничное условие на поверхности:
//   ε = ε_r + i·σ/(ω·ε0)   (конвенция e^{−iωt}, как у почвы),
//   V = k0²·(n² − 1),      n² = ε.
// В параболическом уравнении ему отвечает член V·u, который вносится в
// неявную схему Кранка–Николсона на каждом шаге по X (см. step.cpp).
// Непрозрачный объект (opaque) задаётся жёстким нулём поля внутри (u = 0):
// это модель идеальной тени/идеально проводящего препятствия.
enum class ObjectShape {
    Box,     // параллелепипед (здание): размеры sizeX × sizeY × sizeZ
    Sphere,  // сфера радиуса radius
    Tunnel,  // арочный тоннель: оболочка постоянного сечения вдоль оси X
    Tower,   // МКД «свечка»: полый многоэтажный дом с окнами
    Pyramid  // пирамида с прямоугольным основанием: sizeX × sizeY × sizeZ
};

// Тип остекления МКД: 0 — без окон, 1 — одинарное стекло, 2 — двойное.
inline constexpr int kTowerGlazingNone = 0;
inline constexpr int kTowerGlazingSingle = 1;
inline constexpr int kTowerGlazingDouble = 2;

struct ObjectConfig {
    bool enabled = false;
    ObjectShape shape = ObjectShape::Box;

    // Положение в физических координатах: центр в плане (x, y), м. Для
    // параллелепипеда baseZ — высота нижней грани над рельефом в точке
    // (centerX, centerY); для сферы — высота низа сферы над тем же рельефом.
    double centerX = 90.0;
    double centerY = 0.0;
    double baseZ = 0.0;

    // Фундамент по рельефу (параллелепипед и тоннель). Если включено, низ
    // в каждой точке (x, y) следует местному рельефу: z_низ = h(x,y) + baseZ,
    // а верх остаётся горизонтальным на абсолютной высоте
    // h(centerX,centerY) + baseZ + высота объекта. На склоне объект не висит
    // над землёй и не уходит в неё; на подъёме выше верха просто отсутствует.
    // У тоннеля низ вертикальных стен следует рельефу: стены удлиняются или
    // укорачиваются до него, а форма и толщина арочного свода остаются
    // постоянными.
    bool terrainFoundation = false;

    // Параллелепипед и пирамида: полные размеры вдоль собственных осей, м, и
    // поворот вокруг вертикальной оси (yaw, °). При yaw = 0 оси совпадают с
    // X и Y. У пирамиды размеры основания — sizeX × sizeY, высота — sizeZ.
    double sizeX = 20.0;
    double sizeY = 16.0;
    double sizeZ = 15.0;
    double yawDeg = 0.0;

    // Сфера: радиус, м.
    double radius = 8.0;

    // Пирамида: доля полуразмеров основания на плоской вершине (0 — остриё,
    // 0.5 — площадка вдвое меньше основания, до 0.95) и радиус C¹-гладкого
    // скругления кромок, м (0 — изломы). Геометрия совпадает с одноимённым
    // рельефом «Пирамида»; вершина находится в центре (centerX, centerY),
    // основание — на высоте baseZ над рельефом в центре.
    double pyramidTopFraction = 0.0;
    double roundRadius = 0.0;

    // Тоннель (арочная оболочка без пола): ось вдоль собственной оси X,
    // поворот вокруг вертикали задаётся yawDeg. Внутренний просвет имеет
    // ширину archWidth и полную высоту tunnelHeight; верхняя часть —
    // эллиптическая арка высотой archHeight (от пят до свода), ниже идут
    // прямые стенки. wallThickness — толщина стен и арочного свода наружу.
    double tunnelLength = 30.0;
    double tunnelHeight = 8.0;
    double archWidth = 6.0;
    double archHeight = 3.0;
    // Толщина стен и перекрытий: у тоннеля — оболочки, у МКД — стен,
    // полов, потолков и кровли.
    double wallThickness = 0.5;

    // МКД «свечка»: этажность, высота потолка, остекление и число стен с
    // окнами. Полная высота вычисляется как
    // floors·ceilingHeight + (floors + 1)·wallThickness.
    int floors = 9;
    double ceilingHeight = 3.0;
    int glazing = kTowerGlazingDouble;
    int windowWalls = 2; // 0…4; порядок фасадов −X, +X, −Y, +Y

    // Электрофизические свойства материала.
    double epsR = 4.0;
    double sigma = 0.001; // См/м

    // Непрозрачный объект: поле внутри принудительно равно нулю, а не
    // подчиняется уравнению с комплексным ε.
    bool opaque = false;

    // Число проходов для учёта отражений от объекта:
    //   0 — авто: проходы чередуются до сходимости (норма источников
    //       следующего прохода ниже kAutoReflectionNormRatio от первого
    //       отражения) или до kAutoReflectionMaxPasses;
    //   1 — только прямой проход (без отражений);
    //   2 — прямой + обратный проход (внешнее отражение и внутреннее
    //       отражение диэлектрика от задней грани);
    //   3 — прямой + обратный + прямой (повторное внутреннее отражение
    //       диэлектрика / внешнее переотражение).
    int reflectionPasses = 1;
};

// Служебные значения числа проходов отражения. Ноль в ObjectConfig —
// «авто»; ручной режим ограничен тремя проходами, авто — жёстким пределом.
inline constexpr int kReflectionPassesAuto = 0;
inline constexpr int kReflectionManualMaxPasses = 3;
inline constexpr int kAutoReflectionMaxPasses = 8;
// Порог остановки авто-режима: L2-норма источников следующего прохода
// относительно источников первого отражения (2% по амплитуде, −34 дБ).
inline constexpr double kAutoReflectionNormRatio = 0.02;

// Геометрия объекта, приведённая к абсолютным координатам (z = z' + h).
// Готовится один раз перед маршем: центр по высоте привязан к рельефу в
// точке (centerX, centerY), поэтому при подъёме/опускании рельефа объект
// остаётся на той же высоте над своим центром.
struct ObjectGeometry {
    bool enabled = false;
    ObjectShape shape = ObjectShape::Box;

    double centerX = 0.0;
    double centerY = 0.0;
    double zBase = 0.0; // Box: абсолютная нижняя грань в центре; Sphere: центр по Z

    // Фундамент по рельефу (Box, Tunnel): низ в точке (x,y) равен
    // h(x,y)+terrainGapM, верх — горизонтальная плоскость на zTop. minZ —
    // самый низкий возможный низ под пятном объекта (для подсказок и
    // габаритов), maxZ = zTop. У тоннеля меняется только нижняя граница
    // вертикальных стен; пята, свод и его толщина остаются на месте.
    bool terrainFoundation = false;
    double terrainGapM = 0.0; // baseZ — зазор над местным рельефом
    double zTop = 0.0;        // абсолютная высота верха

    double halfX = 0.0;
    double halfY = 0.0;
    double halfZ = 0.0;
    double radius = 0.0;
    // Пирамида: усечение вершины (доля полуразмеров основания) и скругление
    // кромок, м.
    double pyramidTopFraction = 0.0;
    double roundRadius = 0.0;

    // Тоннель: длина вдоль оси u, внутренний просвет и толщина оболочки, м.
    double tunnelLength = 0.0;
    double tunnelHeight = 0.0;
    double archWidth = 0.0;
    double archHeight = 0.0;
    double wallThickness = 0.0;
    // МКД «свечка»: этажность, высота потолка, тип остекления и число
    // фасадов с окнами. glassN2minus1 — эффективный материал эквивалентного
    // стеклянного слоя в пределах толщины стены.
    int floors = 0;
    double ceilingHeight = 0.0;
    int glazing = kTowerGlazingNone;
    int windowWalls = 0;
    Complex glassN2minus1{0.0, 0.0};
    double cosYaw = 1.0;
    double sinYaw = 0.0;
    double yawDeg = 0.0;

    // Габариты в абсолютных физических координатах, м.
    double minX = 0.0;
    double maxX = 0.0;
    double minY = 0.0;
    double maxY = 0.0;
    double minZ = 0.0;
    double maxZ = 0.0;

    // V/k0² = n² − 1 = (ε_r − 1) + i·σ/(ω·ε0).
    Complex n2minus1{0.0, 0.0};
    double k0 = 0.0;
    double epsR = 1.0;
    double sigma = 0.0;
    bool opaque = false;
    int reflectionPasses = 1;
};

// Подготовить геометрию объекта по конфигурации и рельефу. Если объект
// выключен или параметры не задают объём, возвращает enabled = false.
ObjectGeometry prepareObject(const ObjectConfig& obj, const TerrainConfig& terrain,
                             double frequencyHz);

// Принадлежит ли физическая точка (x, y, z) объекту (двоичный тест). Для
// тоннеля это точки материала оболочки: внутри наружного контура и вне
// внутреннего арочного просвета (в просвете поле считается воздухом).
// Для объекта с фундаментом по рельефу нужна высота рельефа в (x, y);
// вариант с terrainH использует её, а вариант без неё считает рельеф плоским
// на высоте центра (z = h_center).
bool objectContains(const ObjectGeometry& g, double x, double y, double z);
bool objectContains(const ObjectGeometry& g, double x, double y, double z, double terrainH);

// Доля ячейки (в плоскости Y–Z′) в узле (j, m), занятая объектом:
// усреднение 2×2 подвыборок по y и z′. Физическая высота точки —
// z = h + z′ (h — рельеф в этой строке на текущем шаге по X). Усреднение
// убирает ступеньку на границе и даёт дробное заполнение пограничных ячеек,
// чтобы на границе объекта не возбуждались сеточные моды.
double objectFraction(const ObjectGeometry& g, double x, double y, double h, double zPrime,
                      double dy, double dz);

// Материал в точке объекта: доля занятой ячейки и сумма n²−1 по 2×2
// подвыборкам. Для обычных объектов материал один, для МКД «свечка» в
// одной геометрии сочетаются бетон стен/перекрытий и стекло окон.
struct ObjectCellSample {
    double frac = 0.0;
    Complex n2minus1Sum{0.0, 0.0};
};
ObjectCellSample objectCellSample(const ObjectGeometry& g, double x, double y, double h,
                                  double zPrime, double dy, double dz);

// Материал объекта в физической точке. Возвращает false вне материала;
// для МКД различает стены/перекрытия и окна. Используется в том числе для
// коэффициентов отражения на границе нужного материала.
bool objectMaterialAt(const ObjectGeometry& g, double x, double y, double z, double terrainH,
                      Complex& n2minus1, bool& opaque);

// Класс материала объекта в точке для визуализации сечения: вне объекта,
// основной материал (бетон/диэлектрик/непрозрачная маска) или оконное стекло
// МКД. Позволяет рисовать бетон и окна разными стилями на 2D-срезе.
enum class ObjectMaterialClass {
    Outside = 0,
    Main = 1,
    Glass = 2
};
ObjectMaterialClass objectMaterialClassAt(const ObjectGeometry& g, double x, double y, double z,
                                          double terrainH);

// Интервалы по X, на которых луч (y, z) при фиксированной высоте рельефа
// terrainH находится внутри объекта. Интервалы упорядочены по возрастанию X и
// не пересекаются. Нужны для привязки источника отражения к реальной границе
// внутри шага марша, а не к его середине. Для новых форм объекта достаточно
// добавить аналитическую ветку в objectXIntervals; общий численный путь ниже
// служит только страховкой.
struct ObjectXInterval {
    double x0 = 0.0;
    double x1 = 0.0;
};

// Результат пересечения луча с объектом хранится на стеке: аналитические
// ветви сферы, параллелепипеда и тоннеля дают не более двух интервалов, а
// численная страховка для новых форм укладывается в запас 8 элементов.
struct ObjectXIntervals {
    static constexpr int kCapacity = 8;
    ObjectXInterval items[kCapacity];
    int count = 0;

    bool empty() const { return count == 0; }
    int size() const { return count; }
    const ObjectXInterval& operator[](int i) const { return items[i]; }
    ObjectXInterval& operator[](int i) { return items[i]; }
    const ObjectXInterval* begin() const { return items; }
    const ObjectXInterval* end() const { return items + count; }
    ObjectXInterval* begin() { return items; }
    ObjectXInterval* end() { return items + count; }

    void push(const ObjectXInterval& iv)
    {
        if (count < kCapacity) {
            items[count++] = iv;
            return;
        }
        // Переполнение возможно только в численном фолбэке для формы без
        // аналитической ветки: расширяем последний интервал, не выходя за
        // границы буфера.
        items[count - 1].x1 = std::max(items[count - 1].x1, iv.x1);
    }
};

ObjectXIntervals objectXIntervals(const ObjectGeometry& g, double y, double z, double terrainH);

// Максимальный поперечный шаг сетки, при котором объект разрешён без
// внутреннего автоуточнения: min(λ/(k·n) для диэлектрика, minExt/6 для
// геометрии; у тоннеля в minExt входит толщина стен). Делитель k берётся из
// качества сетки qualityDiv: 4 для черновика, 6 для обычной, 8 для точной
// (качество выше 8 не требует ещё более мелкого шага по диэлектрику).
// Возвращает бесконечность, если ограничений нет (непрозрачный объект без
// поперечного размера).
double objectResolvingStepLimit(const ObjectGeometry& g, double lambda, double qualityDiv = 6.0);

// Максимальный шаг марша по X внутри диэлектрического объекта, при котором
// фазовый набег объёмного члена за шаг остаётся в пределах допуска,
// согласованного с качеством сетки qualityDiv (1.0 рад для черновика,
// 0.75 рад для обычной, 0.5 рад для точной):
//   k0·|n²−1|/2 · dx ≤ Δφ_max  ⇒  dx ≤ Δφ_max·λ / (π·|n²−1|).
// Для непрозрачных и «прозрачных» объектов (n²−1 = 0) ограничения нет.
double objectAxialStepLimit(const ObjectGeometry& g, double lambda, double qualityDiv = 6.0);

// Относительная стоимость полного шага с BiCGSTAB+MG в диэлектрике против
// полного шага Line-SOR на том же числе ячеек. Одна итерация MG дороже
// итерации SOR, но на шаг их заметно меньше, чем у SOR, поэтому на ячейку
// шаг MG выходит дешевле. Калибровка на реальных трассах 180 м (256²,
// dy = dz = 0.1 м, dx = 1 м, объект 20×16×15, εr = 4, «Черновик»,
// автоуточнение ×2): без живой карты отношение «шаг MG на 512² / шаг SOR на
// 256² / 4» составляет ~0.45–0.55 на 4…16 потоках. Берём 0.50; прежние 0.16
// занижали стоимость объекта в 3 раза, из-за чего доля прогресса внутри
// объекта проходила слишком быстро, а «Осталось» ошибалась на 40–140 %.
// Стоимость кадров живой карты (она равномерна по трассе, но зависит от числа
// потоков) учитывается отдельно и динамически в весах прогресса решателя,
// чтобы отношение «объект / фон» оставалось верным при любой конфигурации.
// Именно эта величина нужна весам прогресса и предварительной оценке времени,
// где базовой единицей служит целый шаг SOR, а не одна его итерация.
inline constexpr double kObjectDielectricSolverCost = 0.50;

// Относительная стоимость одного метра марша в точке xPhys внутри объектов:
// произведение уплотнения поперечной сетки (refineScale²), дробления шага по
// X из-за фазового лимита диэлектрика и/или кривизны поверхности (при
// includeCurvature) и стоимости шага BiCGSTAB+MG в диэлектрике. Вне объектов
// возвращает 1 — стоимость метра на базовой сетке с обычным SOR. Общая для
// весов прогресса решателя и предварительной оценки времени авто-сетки.
double objectMarchWorkFactor(const std::vector<ObjectGeometry>& objects, double xPhys,
                             double lambda, double dx, double refineScale, bool includeCurvature,
                             double qualityDiv = 6.0);

// Эффективный радиус кривизны поверхности объекта в направлении изменения
// физической координаты X (нужен для адаптивного шага марша при отражениях).
// Для плоских граней (параллелепипед, не повёрнутый тоннель) возвращает
// бесконечность. Для сферы — радиус, для повёрнутого тоннеля — минимальный
// радиус кривизны арочного свода с учётом наклона оси. Новые формы при
// необходимости добавляют ветку сюда.
double objectCurvatureRadiusAlongX(const ObjectGeometry& g);

// Внешняя единичная нормаль к поверхности объекта в точке (x, y, z).
// Для сферы — радиус-вектор от центра; для параллелепипеда — нормаль
// ближайшей из шести граней в собственных осях (u, v, z), повёрнутая назад
// на yaw. terrainH нужна для объекта с фундаментом по рельефу (низ в этой
// точке равен terrainH + terrainGapM). Вариант с terrainHx/terrainHy
// учитывает наклон рельефа: у нижней грани параллелепипеда и у нижней кромки
// стен тоннеля нормаль совпадает с нормалью склона (без градиента считается
// плоский рельеф). Арочный свод тоннеля не деформируется рельефом, поэтому
// его нормаль от склона не зависит.
Vec3 objectNormal(const ObjectGeometry& g, double x, double y, double z, double terrainH);
Vec3 objectNormal(const ObjectGeometry& g, double x, double y, double z, double terrainH,
                  double terrainHx, double terrainHy);

// Прямоугольник окна МКД для 3D-вида и проверок: номер фасада (0…3),
// интервал вдоль фасада в локальных координатах и абсолютные отметки Z.
struct TowerWindowRect {
    int facade = 0;
    double along0 = 0.0;
    double along1 = 0.0;
    double z0 = 0.0;
    double z1 = 0.0;
};
std::vector<TowerWindowRect> towerWindows(const ObjectGeometry& g);

// Коэффициент отражения от поверхности объекта для падающей волны с
// направлением incidentDir (единичный вектор распространения). Конвенция
// e^{−iωt}: cosθ = −(n·s); если cosθ ≤ 0 (волна уходит от поверхности),
// возвращается 0. Непрозрачный объект — идеальный отражатель: −1.
// Диэлектрик — формулы Френеля с ветвью Im√(ε−sin²θ) ≥ 0; для заданной
// поляризации коэффициенты R_⊥ и R_∥ взвешиваются по ориентации плоскости
// падения относительно поляризации волны.
Complex objectReflectionCoeff(const ObjectGeometry& g, Polarization polarization,
                              const Vec3& normal, const Vec3& incidentDir);
// То же с выбором материала в точке (x, y, z): для МКД «свечка» окна и
// стены имеют разные коэффициенты Френеля.
Complex objectReflectionCoeffAt(const ObjectGeometry& g, double x, double y, double z,
                                double terrainH, Polarization polarization, const Vec3& normal,
                                const Vec3& incidentDir);

// Коэффициент отражения на границе диэлектрик → воздух для волны,
// распространяющейся изнутри объекта наружу (например, отражение от задней
// грани параллелепипеда обратно в материал). Нормаль normal направлена
// наружу из объекта, incidentDir — направление распространения падающей
// волны внутри диэлектрика; отражение учитывается только при (n·s) > 0.
// Для непрозрачного объекта и при cosθ ≤ 0 возвращается 0. При углах
// больше критического (sinθ_t = n·sinθ_i > 1) для диэлектрика без потерь
// учитывается полное внутреннее отражение (|R| = 1); для поглощающей среды
// берётся ветвь Re cosθ_t ≥ 0, дающая пассивный |R| ≤ 1.
Complex objectInternalReflectionCoeff(const ObjectGeometry& g, Polarization polarization,
                                      const Vec3& normal, const Vec3& incidentDir);
Complex objectInternalReflectionCoeffAt(const ObjectGeometry& g, double x, double y, double z,
                                        double terrainH, Polarization polarization,
                                        const Vec3& normal, const Vec3& incidentDir);

} // namespace pwe
