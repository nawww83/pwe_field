#pragma once

#include "common.hpp"
#include "terrain.hpp"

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
// неявную схему Кранка–Николсона на каждом шаге по X (см. solver_step.cpp).
// Непрозрачный объект (opaque) задаётся жёстким нулём поля внутри (u = 0):
// это модель идеальной тени/идеально проводящего препятствия.
enum class ObjectShape {
    Box,    // параллелепипед (здание): размеры sizeX × sizeY × sizeZ
    Sphere, // сфера радиуса radius
    Tunnel // арочный тоннель: оболочка постоянного сечения вдоль оси X
};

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
    // У тоннеля вертикальный размер сечения пересчитывается между местным
    // низом и горизонтальным сводом.
    bool terrainFoundation = false;

    // Параллелепипед: полные размеры вдоль собственных осей, м, и поворот
    // вокруг вертикальной оси (yaw, °). При yaw = 0 оси совпадают с X и Y.
    double sizeX = 20.0;
    double sizeY = 16.0;
    double sizeZ = 15.0;
    double yawDeg = 0.0;

    // Сфера: радиус, м.
    double radius = 8.0;

    // Тоннель (арочная оболочка без пола): ось вдоль собственной оси X,
    // поворот вокруг вертикали задаётся yawDeg. Внутренний просвет имеет
    // ширину archWidth и полную высоту tunnelHeight; верхняя часть —
    // эллиптическая арка высотой archHeight (от пят до свода), ниже идут
    // прямые стенки. wallThickness — толщина стен и арочного свода наружу.
    double tunnelLength = 30.0;
    double tunnelHeight = 8.0;
    double archWidth = 6.0;
    double archHeight = 3.0;
    double wallThickness = 0.5;

    // Электрофизические свойства материала.
    double epsR = 4.0;
    double sigma = 0.001; // См/м

    // Непрозрачный объект: поле внутри принудительно равно нулю, а не
    // подчиняется уравнению с комплексным ε.
    bool opaque = false;

    // Число проходов для учёта отражений от объекта:
    //   1 — только прямой проход (без отражений);
    //   2 — прямой + обратный проход (однократное отражение);
    //   3 — прямой + обратный + прямой (двукратное отражение).
    int reflectionPasses = 1;
};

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
    // габаритов), maxZ = zTop.
    bool terrainFoundation = false;
    double terrainGapM = 0.0; // baseZ — зазор над местным рельефом
    double zTop = 0.0;        // абсолютная высота верха

    double halfX = 0.0;
    double halfY = 0.0;
    double halfZ = 0.0;
    double radius = 0.0;

    // Тоннель: длина вдоль оси u, внутренний просвет и толщина оболочки, м.
    double tunnelLength = 0.0;
    double tunnelHeight = 0.0;
    double archWidth = 0.0;
    double archHeight = 0.0;
    double wallThickness = 0.0;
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

// Внешняя единичная нормаль к поверхности объекта в точке (x, y, z).
// Для сферы — радиус-вектор от центра; для параллелепипеда — нормаль
// ближайшей из шести граней в собственных осях (u, v, z), повёрнутая назад
// на yaw. terrainH нужна для объекта с фундаментом по рельефу (низ в этой
// точке равен terrainH + terrainGapM).
Vec3 objectNormal(const ObjectGeometry& g, double x, double y, double z, double terrainH);

// Коэффициент отражения от поверхности объекта для падающей волны с
// направлением incidentDir (единичный вектор распространения). Конвенция
// e^{−iωt}: cosθ = −(n·s); если cosθ ≤ 0 (волна уходит от поверхности),
// возвращается 0. Непрозрачный объект — идеальный отражатель: −1.
// Диэлектрик — формулы Френеля с ветвью Im√(ε−sin²θ) ≥ 0; для заданной
// поляризации коэффициенты R_⊥ и R_∥ взвешиваются по ориентации плоскости
// падения относительно поляризации волны.
Complex objectReflectionCoeff(const ObjectGeometry& g, Polarization polarization,
                              const Vec3& normal, const Vec3& incidentDir);

} // namespace pwe
