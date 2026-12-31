#include "object.hpp"

#include "solver/solver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace pwe {
namespace {

bool pointInBoxFootprint(const ObjectGeometry& g, double x, double y)
{
    if (x < g.minX || x > g.maxX || y < g.minY || y > g.maxY)
        return false;
    const double du = x - g.centerX;
    const double dv = y - g.centerY;
    const double u = g.cosYaw * du + g.sinYaw * dv;
    const double v = -g.sinYaw * du + g.cosYaw * dv;
    return std::abs(u) <= g.halfX && std::abs(v) <= g.halfY;
}

bool pointInsideBox(const ObjectGeometry& g, double x, double y, double z)
{
    if (!pointInBoxFootprint(g, x, y))
        return false;
    return z >= g.zBase && z <= g.zBase + 2.0 * g.halfZ;
}

bool pointInsideSphere(const ObjectGeometry& g, double x, double y, double z)
{
    const double dx = x - g.centerX;
    const double dy = y - g.centerY;
    const double dz = z - g.zBase; // для сферы zBase — центр по Z
    return dx * dx + dy * dy + dz * dz <= g.radius * g.radius;
}

void objectLocalXY(const ObjectGeometry& g, double x, double y, double& u, double& v)
{
    const double du = x - g.centerX;
    const double dv = y - g.centerY;
    u = g.cosYaw * du + g.sinYaw * dv;
    v = -g.sinYaw * du + g.cosYaw * dv;
}

// Высота пирамиды над основанием в точке (x, y) и её градиент в собственных
// осях (hu, hv). Возвращает false вне пятна основания. Форма поверхности —
// та же, что у рельефа «Пирамида» (samplePyramidSurface).
bool pyramidHeightLocal(const ObjectGeometry& g, double x, double y, double& height, double& hu,
                        double& hv)
{
    double u = 0.0;
    double v = 0.0;
    objectLocalXY(g, x, y, u, v);
    if (std::abs(u) > g.halfX + 1.0e-9 || std::abs(v) > g.halfY + 1.0e-9)
        return false;
    const double amplitude = g.maxZ - g.minZ;
    const TerrainSample s = samplePyramidSurface(amplitude, u, v, 0.0, 0.0, g.halfX, g.halfY,
                                                  g.pyramidTopFraction, g.roundRadius);
    height = s.h;
    hu = s.hx;
    hv = s.hy;
    return true;
}

bool pointInsidePyramid(const ObjectGeometry& g, double x, double y, double z)
{
    if (z < g.zBase - 1.0e-12 || z > g.maxZ + 1.0e-12)
        return false;
    double height = 0.0;
    double hu = 0.0;
    double hv = 0.0;
    if (!pyramidHeightLocal(g, x, y, height, hu, hv))
        return false;
    return z <= g.zBase + height + 1.0e-12;
}

void tunnelLocal(const ObjectGeometry& g, double x, double y, double& u, double& v)
{
    const double du = x - g.centerX;
    const double dv = y - g.centerY;
    u = g.cosYaw * du + g.sinYaw * dv;
    v = -g.sinYaw * du + g.cosYaw * dv;
}

// Абсолютная отметка пяты арки: она фиксирована относительно центра
// тоннеля и не зависит от местного рельефа. Ниже пяты идут вертикальные
// стены, выше — арочный свод с полуосями (aI, hA) и (aO, hO).
double tunnelSpringZ(const ObjectGeometry& g)
{
    return g.zBase + (g.tunnelHeight - g.archHeight);
}

bool pointInsideTunnel(const ObjectGeometry& g, double x, double y, double z, double terrainH)
{
    double u = 0.0;
    double v = 0.0;
    tunnelLocal(g, x, y, u, v);
    if (std::abs(u) > g.halfX + 1.0e-12)
        return false;

    const double t = g.wallThickness;
    const double aI = 0.5 * g.archWidth;
    const double aO = aI + t;
    if (std::abs(v) > aO + 1.0e-12)
        return false;

    const double zAbs = z;
    const double zSpring = tunnelSpringZ(g);
    const double bottom = g.terrainFoundation ? (terrainH + g.terrainGapM) : g.zBase;
    if (zAbs < bottom - 1.0e-12 || zAbs > g.zTop + 1.0e-12)
        return false;

    const double w = zAbs - zSpring;
    const double bI = g.archHeight;
    const double bO = bI + t;

    // Стены существуют между местной землёй и пятой арки; просвет внутри
    // них открыт. С фундаментом низ стен следует рельефу, а их верхняя
    // граница (пята) остаётся на месте.
    if (w <= 0.0)
        return std::abs(v) >= aI;

    if (!(aO > 0.0) || !(bO > 0.0))
        return false;
    const double qO = (v / aO) * (v / aO) + (w / bO) * (w / bO);
    if (qO > 1.0)
        return false;
    if (bI > 0.0 && aI > 0.0) {
        const double qI = (v / aI) * (v / aI) + (w / bI) * (w / bI);
        if (qI < 1.0)
            return false;
    }
    return true;
}

Vec3 tunnelNormal(const ObjectGeometry& g, double x, double y, double z, double terrainH,
                  double terrainHx, double terrainHy)
{
    double u = 0.0;
    double v = 0.0;
    tunnelLocal(g, x, y, u, v);

    const double t = g.wallThickness;
    const double aI = 0.5 * g.archWidth;
    const double aO = aI + t;
    const double bI = g.archHeight;
    const double bO = bI + t;

    const double zSpring = tunnelSpringZ(g);
    const double zTop = zSpring + bO;
    const double bottom = g.terrainFoundation ? (terrainH + g.terrainGapM) : g.zBase;
    if (bottom >= zTop - 1.0e-6)
        return Vec3{0.0, 0.0, 1.0};

    const double w = z - zSpring;
    const double wBottom = bottom - zSpring;

    // Точка на торце (в пределах машинной погрешности) всегда получает
    // осевую нормаль: у угла торца и стенки расстояние до обеих граней
    // равно нулю, и без явного приоритета боковая грань могла перебить
    // торец. Допуск чуть больше 1e-12, чтобы округление xHit на границе
    // шага не превращало торец в боковую стенку.
    const double endTol = 1.0e-9 * std::max(1.0, g.halfX);
    if (g.halfX > 0.0 && std::abs(u) >= g.halfX - endTol) {
        const double su = u >= 0.0 ? 1.0 : -1.0;
        return Vec3{g.cosYaw * su, g.sinYaw * su, 0.0};
    }

    double best = 1.0e30;
    double nu = 0.0;
    double nv = 0.0;
    double nw = 1.0;
    bool bottomHit = false;
    auto consider = [&](double dist, double cu, double cv, double cw, bool isBottom = false) {
        if (dist < best) {
            best = dist;
            nu = cu;
            nv = cv;
            nw = cw;
            bottomHit = isBottom;
        }
    };

    // Торцы тоннеля.
    if (g.halfX > 0.0 && std::abs(u) <= g.halfX + endTol)
        consider(std::max(0.0, g.halfX - std::abs(u)), u >= 0.0 ? 1.0 : -1.0, 0.0, 0.0);

    if (w <= 0.0) {
        // Вертикальные стенки между местным низом и пятой арки. Точка
        // внутри материала может лежать между aI и aO, поэтому расстояние
        // до обеих плоскостей берётся по модулю. Нижняя кромка стены при
        // фундаменте следует грунту и получает его нормаль.
        const double signV = v >= 0.0 ? 1.0 : -1.0;
        consider(std::abs(aO - std::abs(v)), 0.0, signV, 0.0);
        consider(std::abs(std::abs(v) - aI), 0.0, -signV, 0.0);
        consider(std::abs(w - wBottom), 0.0, 0.0, -1.0, true);
    } else {
        // Арочный свод: наружный и внутренний эллипсы с полуосями (aO, bO)
        // и (aI, bI). Форма свода фиксирована и от рельефа не зависит.
        // Нормаль наружного свода — +grad q (наружу от оси), внутреннего —
        // −grad q (из материала в просвет).
        auto considerArch = [&](double A, double B, bool outer) {
            if (!(A > 1.0e-12) || !(B > 1.0e-12))
                return;
            const double q = std::sqrt((v / A) * (v / A) + (w / B) * (w / B));
            const double denom = std::max(q, 1.0e-12);
            double gv = (v / (A * A)) / denom;
            double gw = (w / (B * B)) / denom;
            const double gn = std::sqrt(gv * gv + gw * gw);
            if (!(gn > 1.0e-15))
                return;
            gv /= gn;
            gw /= gn;
            const double dist = std::abs(q - 1.0) / gn;
            const double sign = outer ? 1.0 : -1.0;
            consider(dist, 0.0, sign * gv, sign * gw);
        };
        considerArch(aO, bO, true);
        if (aI > 0.0 && bI > 0.0)
            considerArch(aI, bI, false);
        // Если рельеф поднялся выше пяты арки (wBottom > 0), снизу свод
        // обрезается грунтом; эта кромка тоже получает нормаль склона.
        if (wBottom > 0.0)
            consider(std::abs(w - wBottom), 0.0, 0.0, -1.0, true);
    }

    if (bottomHit && g.terrainFoundation) {
        const double inv = 1.0 / std::sqrt(terrainHx * terrainHx + terrainHy * terrainHy + 1.0);
        return Vec3{terrainHx * inv, terrainHy * inv, -inv};
    }

    const double nx = g.cosYaw * nu - g.sinYaw * nv;
    const double ny = g.sinYaw * nu + g.cosYaw * nv;
    const double nlen = std::sqrt(nx * nx + ny * ny + nw * nw);
    if (!(nlen > 1.0e-15))
        return Vec3{0.0, 0.0, 1.0};
    return Vec3{nx / nlen, ny / nlen, nw / nlen};
}

// Параметры автоматической раскладки окон МКД «свечка». Типовое окно
// 1,5 × 1,5 м с подоконником 0,9 м; шаг между окнами 0,6 м; отступ от
// углов не меньше толщины стены. Горизонтальная и вертикальная раскладка
// детерминированы и одинаковы для расчёта, 3D-вида и проверок.
constexpr double kTowerWindowWidth = 1.5;
constexpr double kTowerWindowHeight = 1.5;
constexpr double kTowerWindowSill = 0.9;
constexpr double kTowerWindowSpacing = 0.6;
constexpr double kTowerWindowHeadMargin = 0.3;
constexpr double kTowerWindowMinHeight = 0.4;
constexpr double kTowerGlassEpsR = 6.5;
constexpr double kTowerGlassSigma = 0.001;
constexpr double kTowerGlassPaneThickness = 0.006;

struct TowerWindowRow {
    bool valid = false;
    int count = 0;
    double winW = kTowerWindowWidth;
    double first = 0.0;
    double totalSpan = 0.0;
    double z0 = 0.0;
    double z1 = 0.0;
};

double towerPitch(const ObjectGeometry& g)
{
    return g.ceilingHeight + g.wallThickness;
}

bool towerSlabAt(const ObjectGeometry& g, double zRel)
{
    if (g.floors <= 0 || !(g.ceilingHeight > 0.0) || !(g.wallThickness >= 0.0))
        return false;
    const double pitch = towerPitch(g);
    if (!(pitch > 0.0))
        return false;
    const double total = g.floors * g.ceilingHeight + (g.floors + 1) * g.wallThickness;
    if (zRel < -1.0e-9 || zRel > total + 1.0e-9)
        return false;
    const int k = static_cast<int>(std::floor(zRel / pitch + 1.0e-12));
    if (k < 0 || k > g.floors)
        return false;
    const double local = zRel - k * pitch;
    return local >= -1.0e-9 && local <= g.wallThickness + 1.0e-9;
}

// Раскладка одного ряда окон на фасаде facade (0 — −X, 1 — +X, 2 — −Y,
// 3 — +Y) для этажа floor (0…floors−1).
TowerWindowRow towerWindowRow(const ObjectGeometry& g, int facade, int floor)
{
    TowerWindowRow row;
    if (!g.enabled || g.shape != ObjectShape::Tower || g.glazing == kTowerGlazingNone)
        return row;
    if (facade < 0 || facade >= g.windowWalls || facade < 0 || facade > 3)
        return row;
    if (floor < 0 || floor >= g.floors || !(g.ceilingHeight > 0.0))
        return row;

    const double facadeLength = (facade <= 1) ? 2.0 * g.halfY : 2.0 * g.halfX;
    const double margin = std::max(g.wallThickness, 0.1);
    const double usable = facadeLength - 2.0 * margin;
    if (usable < kTowerWindowWidth - 1.0e-9)
        return row;
    const double pitchStep = kTowerWindowWidth + kTowerWindowSpacing;
    int count = static_cast<int>(std::floor((usable + kTowerWindowSpacing) / pitchStep + 1.0e-9));
    if (count < 1)
        return row;

    const double winH =
        std::min(kTowerWindowHeight, g.ceilingHeight - kTowerWindowSill - kTowerWindowHeadMargin);
    if (winH < kTowerWindowMinHeight)
        return row;

    row.winW = kTowerWindowWidth;
    row.count = count;
    row.totalSpan = count * row.winW + (count - 1) * kTowerWindowSpacing;
    // Ряд центрируется в пределах доступной ширины фасада.
    row.first = -usable * 0.5 + (usable - row.totalSpan) * 0.5;
    const double roomBottomRel = floor * towerPitch(g) + g.wallThickness;
    row.z0 = roomBottomRel + kTowerWindowSill;
    row.z1 = row.z0 + winH;
    row.valid = true;
    return row;
}

bool towerWindowAt(const ObjectGeometry& g, int facade, int floor, double along, double zRel)
{
    const TowerWindowRow row = towerWindowRow(g, facade, floor);
    if (!row.valid)
        return false;
    if (zRel < row.z0 - 1.0e-9 || zRel > row.z1 + 1.0e-9)
        return false;
    const double local = along - row.first;
    if (local < -1.0e-9 || local > row.totalSpan + 1.0e-9)
        return false;
    const double step = row.winW + kTowerWindowSpacing;
    int idx = static_cast<int>(std::floor(local / step + 1.0e-12));
    if (idx < 0)
        idx = 0;
    if (idx >= row.count)
        idx = row.count - 1;
    const double offset = local - idx * step;
    return offset >= -1.0e-9 && offset <= row.winW + 1.0e-9;
}

// Материал МКД в точке: 0 — воздух, 1 — стены/перекрытия, 2 — окно
// (эквивалентный стеклянный слой). Заполняет оптические свойства материала.
int towerMaterialClassAt(const ObjectGeometry& g, double x, double y, double z, double terrainH,
                         Complex& n2minus1, bool& opaque)
{
    if (!g.enabled || g.shape != ObjectShape::Tower)
        return 0;
    const double bottom = g.terrainFoundation ? (terrainH + g.terrainGapM) : g.zBase;
    if (z < bottom - 1.0e-9 || z > g.zTop + 1.0e-9)
        return 0;

    const double du = x - g.centerX;
    const double dv = y - g.centerY;
    const double u = g.cosYaw * du + g.sinYaw * dv;
    const double v = -g.sinYaw * du + g.cosYaw * dv;
    if (std::abs(u) > g.halfX + 1.0e-9 || std::abs(v) > g.halfY + 1.0e-9)
        return 0;

    const double zRel = z - g.zBase;
    // Горизонтальные плиты полов, перекрытий и кровли.
    if (towerSlabAt(g, zRel)) {
        n2minus1 = g.n2minus1;
        opaque = g.opaque;
        return 1;
    }

    const double t = g.wallThickness;
    if (!(t > 0.0))
        return 0;
    const bool frontBack = std::abs(u) >= g.halfX - t - 1.0e-9;
    const bool side = std::abs(v) >= g.halfY - t - 1.0e-9;
    if (!frontBack && !side)
        return 0;

    int facade = 0;
    double along = 0.0;
    if (frontBack) {
        facade = (u < 0.0) ? 0 : 1;
        along = v;
    } else {
        facade = (v < 0.0) ? 2 : 3;
        along = u;
    }

    const double pitch = towerPitch(g);
    if (pitch > 0.0) {
        const int floor = static_cast<int>(std::floor((zRel - t) / pitch + 1.0e-9));
        if (floor >= 0 && floor < g.floors && towerWindowAt(g, facade, floor, along, zRel)) {
            n2minus1 = g.glassN2minus1;
            opaque = g.opaque;
            return 2;
        }
    }
    n2minus1 = g.n2minus1;
    opaque = g.opaque;
    return 1;
}

// Материал МКД в точке: стены/перекрытия — основной материал объекта,
// окна — эквивалентный стеклянный слой, внутренние помещения — воздух.
bool towerMaterialAt(const ObjectGeometry& g, double x, double y, double z, double terrainH,
                     Complex& n2minus1, bool& opaque)
{
    return towerMaterialClassAt(g, x, y, z, terrainH, n2minus1, opaque) != 0;
}

} // namespace

ObjectGeometry prepareObject(const ObjectConfig& obj, const TerrainConfig& terrain,
                             double frequencyHz)
{
    ObjectGeometry g;
    if (!obj.enabled)
        return g;

    g.enabled = true;
    g.shape = obj.shape;
    g.centerX = obj.centerX;
    g.centerY = obj.centerY;
    g.epsR = obj.epsR;
    g.sigma = obj.sigma;
    g.opaque = obj.opaque;
    g.reflectionPasses = obj.reflectionPasses;

    const double f = (std::isfinite(frequencyHz) && frequencyHz > 0.0) ? frequencyHz : 1.0;
    const double k0 = 2.0 * kPi * f / kSpeedOfLight;
    g.k0 = k0;
    const double omega = 2.0 * kPi * f;
    g.n2minus1 = Complex(obj.epsR - 1.0, obj.sigma / (omega * kEps0));

    const double hCenter = sampleTerrain(terrain, obj.centerX, obj.centerY).h;

    if (obj.shape == ObjectShape::Pyramid) {
        const double height = std::max(obj.sizeZ, 0.0);
        g.halfX = 0.5 * std::max(obj.sizeX, 0.0);
        g.halfY = 0.5 * std::max(obj.sizeY, 0.0);
        g.halfZ = 0.5 * height;
        g.pyramidTopFraction = std::clamp(obj.pyramidTopFraction, 0.0, 0.95);
        g.roundRadius = std::max(obj.roundRadius, 0.0);
        const double yaw = obj.yawDeg * kPi / 180.0;
        g.yawDeg = obj.yawDeg;
        g.cosYaw = std::cos(yaw);
        g.sinYaw = std::sin(yaw);
        g.zBase = hCenter + obj.baseZ;
        g.zTop = g.zBase + height;
        g.maxZ = g.zTop;
        g.minZ = g.zBase;
        // Проекция повёрнутого прямоугольника основания на оси X и Y.
        const double ex = std::abs(g.cosYaw) * g.halfX + std::abs(g.sinYaw) * g.halfY;
        const double ey = std::abs(g.sinYaw) * g.halfX + std::abs(g.cosYaw) * g.halfY;
        g.minX = g.centerX - ex;
        g.maxX = g.centerX + ex;
        g.minY = g.centerY - ey;
        g.maxY = g.centerY + ey;
        // Фундамент по рельефу к пирамиде не применяется: её основание
        // горизонтальное и привязано к рельефу в точке центра.
        g.terrainFoundation = false;
        return g;
    }

    if (obj.shape == ObjectShape::Tunnel) {
        g.tunnelLength = std::max(obj.tunnelLength, 0.0);
        g.tunnelHeight = std::max(obj.tunnelHeight, 0.0);
        g.archWidth = std::max(obj.archWidth, 0.0);
        g.archHeight = std::min(std::max(obj.archHeight, 0.0), g.tunnelHeight);
        g.wallThickness = std::max(obj.wallThickness, 0.0);
        g.halfX = 0.5 * g.tunnelLength;
        const double outerHalfY = 0.5 * g.archWidth + g.wallThickness;
        const double outerHeight = g.tunnelHeight + g.wallThickness;
        g.halfY = outerHalfY;
        g.halfZ = 0.5 * outerHeight;
        const double yaw = obj.yawDeg * kPi / 180.0;
        g.yawDeg = obj.yawDeg;
        g.cosYaw = std::cos(yaw);
        g.sinYaw = std::sin(yaw);
        g.zBase = hCenter + obj.baseZ;
        g.zTop = g.zBase + outerHeight;
        g.maxZ = g.zTop;
        const double ex = std::abs(g.cosYaw) * g.halfX + std::abs(g.sinYaw) * outerHalfY;
        const double ey = std::abs(g.sinYaw) * g.halfX + std::abs(g.cosYaw) * outerHalfY;
        g.minX = g.centerX - ex;
        g.maxX = g.centerX + ex;
        g.minY = g.centerY - ey;
        g.maxY = g.centerY + ey;
        g.terrainFoundation = obj.terrainFoundation;
        g.terrainGapM = obj.baseZ;
        if (g.terrainFoundation) {
            // Самый низкий рельеф под повёрнутым основанием тоннеля — для
            // габаритов и подсказок; расчёт берёт местную землю построчно.
            double hMin = hCenter;
            constexpr int kSamples = 4;
            for (int iu = -kSamples; iu <= kSamples; ++iu) {
                for (int iv = -kSamples; iv <= kSamples; ++iv) {
                    const double u = g.halfX * static_cast<double>(iu) / kSamples;
                    const double v = outerHalfY * static_cast<double>(iv) / kSamples;
                    const double x = g.centerX + g.cosYaw * u - g.sinYaw * v;
                    const double y = g.centerY + g.sinYaw * u + g.cosYaw * v;
                    hMin = std::min(hMin, sampleTerrain(terrain, x, y).h);
                }
            }
            g.minZ = hMin + obj.baseZ;
        } else {
            g.minZ = g.zBase;
        }
        return g;
    }

    if (obj.shape == ObjectShape::Sphere) {
        g.radius = std::max(obj.radius, 0.0);
        // Нижняя точка сферы — на baseZ над рельефом в центре.
        g.zBase = hCenter + obj.baseZ + g.radius; // центр сферы по Z
        g.minZ = g.zBase - g.radius;
        g.maxZ = g.zBase + g.radius;
        g.minX = g.centerX - g.radius;
        g.maxX = g.centerX + g.radius;
        g.minY = g.centerY - g.radius;
        g.maxY = g.centerY + g.radius;
        return g;
    }

    double height = std::max(obj.sizeZ, 0.0);
    if (obj.shape == ObjectShape::Tower) {
        g.floors = std::max(obj.floors, 1);
        g.ceilingHeight = std::max(obj.ceilingHeight, 0.01);
        g.wallThickness = std::max(obj.wallThickness, 0.0);
        g.glazing = std::clamp(obj.glazing, kTowerGlazingNone, kTowerGlazingDouble);
        g.windowWalls = std::clamp(obj.windowWalls, 0, 4);
        height = g.floors * g.ceilingHeight + (g.floors + 1) * g.wallThickness;

        // Эквивалентный стеклянный слой в пределах толщины стены: стекло
        // (одно или два) плюс воздушный зазор двойного стеклопакета.
        double paneTotal = 0.0;
        if (g.glazing == kTowerGlazingSingle)
            paneTotal = kTowerGlassPaneThickness;
        else if (g.glazing == kTowerGlazingDouble)
            paneTotal = 2.0 * kTowerGlassPaneThickness;
        double glassFraction = 0.0;
        if (g.wallThickness > 1.0e-9)
            glassFraction = std::clamp(paneTotal / g.wallThickness, 0.0, 1.0);
        const double epsGlassEff = 1.0 + (kTowerGlassEpsR - 1.0) * glassFraction;
        const double sigmaGlassEff = kTowerGlassSigma * glassFraction;
        g.glassN2minus1 = Complex(epsGlassEff - 1.0, sigmaGlassEff / (omega * kEps0));
    }
    g.halfX = 0.5 * std::max(obj.sizeX, 0.0);
    g.halfY = 0.5 * std::max(obj.sizeY, 0.0);
    g.halfZ = 0.5 * height;
    const double yaw = obj.yawDeg * kPi / 180.0;
    g.yawDeg = obj.yawDeg;
    g.cosYaw = std::cos(yaw);
    g.sinYaw = std::sin(yaw);
    g.zBase = hCenter + obj.baseZ; // абсолютная нижняя грань в центре
    g.zTop = g.zBase + 2.0 * g.halfZ;
    g.maxZ = g.zTop;
    // Проекция повёрнутого прямоугольника на оси X и Y.
    const double ex = std::abs(g.cosYaw) * g.halfX + std::abs(g.sinYaw) * g.halfY;
    const double ey = std::abs(g.sinYaw) * g.halfX + std::abs(g.cosYaw) * g.halfY;
    g.minX = g.centerX - ex;
    g.maxX = g.centerX + ex;
    g.minY = g.centerY - ey;
    g.maxY = g.centerY + ey;

    g.terrainFoundation = obj.terrainFoundation;
    g.terrainGapM = obj.baseZ;
    if (g.terrainFoundation) {
        // Габарит по низу: самый низкий рельеф под пятном объекта. Нужен для
        // подсказок и оценки поперечного размера, сам расчёт берёт h(x,y)
        // построчно. Сэмплируем сетку 9×9 по повёрнутому основанию.
        double hMin = hCenter;
        constexpr int kSamples = 4;
        for (int iu = -kSamples; iu <= kSamples; ++iu) {
            for (int iv = -kSamples; iv <= kSamples; ++iv) {
                const double u = g.halfX * static_cast<double>(iu) / kSamples;
                const double v = g.halfY * static_cast<double>(iv) / kSamples;
                const double x = g.centerX + g.cosYaw * u - g.sinYaw * v;
                const double y = g.centerY + g.sinYaw * u + g.cosYaw * v;
                hMin = std::min(hMin, sampleTerrain(terrain, x, y).h);
            }
        }
        g.minZ = hMin + obj.baseZ;
    } else {
        g.minZ = g.zBase;
    }
    return g;
}

bool objectContains(const ObjectGeometry& g, double x, double y, double z)
{
    if (!g.enabled)
        return false;
    if (g.shape == ObjectShape::Tower) {
        Complex n2;
        bool opaque = false;
        return towerMaterialAt(g, x, y, z, g.zBase - g.terrainGapM, n2, opaque);
    }
    if (g.terrainFoundation)
        return objectContains(g, x, y, z, g.zBase - g.terrainGapM);
    if (x < g.minX || x > g.maxX || y < g.minY || y > g.maxY || z < g.minZ || z > g.maxZ)
        return false;
    if (g.shape == ObjectShape::Sphere)
        return pointInsideSphere(g, x, y, z);
    if (g.shape == ObjectShape::Pyramid)
        return pointInsidePyramid(g, x, y, z);
    if (g.shape == ObjectShape::Tunnel)
        return pointInsideTunnel(g, x, y, z, g.zBase - g.terrainGapM);
    return pointInsideBox(g, x, y, z);
}

bool objectContains(const ObjectGeometry& g, double x, double y, double z, double terrainH)
{
    if (!g.enabled)
        return false;
    if (g.shape == ObjectShape::Tower) {
        Complex n2;
        bool opaque = false;
        return towerMaterialAt(g, x, y, z, terrainH, n2, opaque);
    }
    if (!g.terrainFoundation)
        return objectContains(g, x, y, z);
    if (g.shape == ObjectShape::Tunnel)
        return pointInsideTunnel(g, x, y, z, terrainH);
    if (g.shape != ObjectShape::Box)
        return objectContains(g, x, y, z);
    if (!pointInBoxFootprint(g, x, y))
        return false;
    const double bottom = terrainH + g.terrainGapM;
    return z >= bottom - 1.0e-12 && z <= g.zTop + 1.0e-12;
}

bool objectMaterialAt(const ObjectGeometry& g, double x, double y, double z, double terrainH,
                      Complex& n2minus1, bool& opaque)
{
    if (!g.enabled)
        return false;
    if (g.shape == ObjectShape::Tower)
        return towerMaterialAt(g, x, y, z, terrainH, n2minus1, opaque);
    // Для простых форм материал один; проверка входит в объект по обычной
    // геометрии. Точка на самой границе тоже считается материалом.
    if (!objectContains(g, x, y, z, terrainH))
        return false;
    n2minus1 = g.n2minus1;
    opaque = g.opaque;
    return true;
}

ObjectMaterialClass objectMaterialClassAt(const ObjectGeometry& g, double x, double y, double z,
                                          double terrainH)
{
    if (!g.enabled)
        return ObjectMaterialClass::Outside;
    if (g.shape == ObjectShape::Tower) {
        Complex n2;
        bool opaque = false;
        const int cls = towerMaterialClassAt(g, x, y, z, terrainH, n2, opaque);
        if (cls == 2)
            return ObjectMaterialClass::Glass;
        if (cls == 1)
            return ObjectMaterialClass::Main;
        return ObjectMaterialClass::Outside;
    }
    // Для простых форм материал один; проверка входит в объект по обычной
    // геометрии. Точка на самой границе тоже считается материалом.
    return objectContains(g, x, y, z, terrainH) ? ObjectMaterialClass::Main
                                                : ObjectMaterialClass::Outside;
}

namespace {

ObjectRefinement planSingleObjectRefinement(const SolverConfig& cfg, const ObjectGeometry& g)
{
    ObjectRefinement out;
    if (!g.enabled)
        return out;
    // Вне диапазона марша по X объект не встречается: уточнять нечего.
    if (!(g.maxX > cfg.x0 && g.minX < cfg.xMax))
        return out;

    const double hmax = std::max(cfg.grid.dy, cfg.grid.dz);
    if (!(hmax > 0.0))
        return out;

    const double lambda = kSpeedOfLight / std::max(cfg.frequencyHz, 1.0e-9);
    const double limit = objectResolvingStepLimit(g, lambda, cfg.grid.qualityDiv);
    double req = 1.0;
    if (std::isfinite(limit) && limit > 0.0 && hmax > limit)
        req = std::max(req, hmax / limit);

    int need = 1;
    while (static_cast<double>(need) < req * (1.0 - 1.0e-9) && need < 64)
        need <<= 1;
    out.requiredScale = need;
    if (need <= 1)
        return out;

    // Не больше двух раз по каждой оси: этого достаточно, чтобы разрешить
    // стенку и диэлектрик при базовой сетке, согласованной с качеством, а
    // рост числа ячеек в 4 раза (а не в 16) сохраняет расчёт практичным.
    // Фактический фактор дополнительно ограничивается памятью.
    constexpr int kMaxRefineScale = 2;
    int s = std::min(need, kMaxRefineScale);
    const long long baseCells =
        static_cast<long long>(cfg.grid.ny) * static_cast<long long>(cfg.grid.nz);
    auto fits = [&](int cand) {
        if (cand <= 1)
            return true;
        const long long fny = static_cast<long long>(cfg.grid.ny) * cand;
        const long long fnz = static_cast<long long>(cfg.grid.nz) * cand;
        if (cfg.maxGridNy > 0 && fny > cfg.maxGridNy)
            return false;
        if (cfg.maxGridNz > 0 && fnz > cfg.maxGridNz)
            return false;
        if (cfg.maxCells > 0 && baseCells + fny * fnz > cfg.maxCells)
            return false;
        return true;
    };
    while (s > 1 && !fits(s))
        s >>= 1;
    out.scale = s;
    out.limited = (s < out.requiredScale);
    out.active = (s > 1);
    return out;
}

} // namespace

ObjectRefinement planObjectRefinement(const SolverConfig& cfg, const ObjectGeometry& g)
{
    return planSingleObjectRefinement(cfg, g);
}

ObjectRefinement planObjectRefinement(const SolverConfig& cfg,
                                      const std::vector<ObjectGeometry>& objects)
{
    ObjectRefinement out;
    std::vector<ObjectGeometry> active;
    for (const ObjectGeometry& g : objects) {
        if (!g.enabled)
            continue;
        if (!(g.maxX > cfg.x0 && g.minX < cfg.xMax))
            continue;
        active.push_back(g);
        const ObjectRefinement one = planSingleObjectRefinement(cfg, g);
        out.requiredScale = std::max(out.requiredScale, one.requiredScale);
    }
    if (active.empty() || out.requiredScale <= 1)
        return out;

    // Один уточнённый блок используется на всех объектах, поэтому фактор
    // общий — максимальный из требуемых. Проверка пределов та же, что для
    // одиночного объекта (см. planSingleObjectRefinement).
    constexpr int kMaxRefineScale = 2;
    int s = std::min(out.requiredScale, kMaxRefineScale);
    const long long baseCells =
        static_cast<long long>(cfg.grid.ny) * static_cast<long long>(cfg.grid.nz);
    auto fits = [&](int cand) {
        if (cand <= 1)
            return true;
        const long long fny = static_cast<long long>(cfg.grid.ny) * cand;
        const long long fnz = static_cast<long long>(cfg.grid.nz) * cand;
        if (cfg.maxGridNy > 0 && fny > cfg.maxGridNy)
            return false;
        if (cfg.maxGridNz > 0 && fnz > cfg.maxGridNz)
            return false;
        if (cfg.maxCells > 0 && baseCells + fny * fnz > cfg.maxCells)
            return false;
        return true;
    };
    while (s > 1 && !fits(s))
        s >>= 1;
    out.scale = s;
    out.limited = (s < out.requiredScale);
    out.active = (s > 1);
    return out;
}

ObjectXIntervals objectXIntervals(const ObjectGeometry& g, double y, double z, double terrainH)
{
    ObjectXIntervals out;
    if (!g.enabled)
        return out;

    constexpr double eps = 1.0e-12;

    // Пересечь интервал [tLo,tHi] с условием |c*t + d| <= H.
    auto clipAbs = [&](double& tLo, double& tHi, double c, double d, double H) {
        if (std::abs(c) <= 1.0e-14)
            return std::abs(d) <= H + eps;
        double a = (-H - d) / c;
        double b = (H - d) / c;
        if (a > b)
            std::swap(a, b);
        tLo = std::max(tLo, a);
        tHi = std::min(tHi, b);
        return tLo <= tHi + eps;
    };

    if (g.shape == ObjectShape::Tower) {
        const double zBottom = g.terrainFoundation ? (terrainH + g.terrainGapM) : g.zBase;
        if (z < zBottom - eps || z > g.zTop + eps)
            return out;
        const double zRel = z - g.zBase;
        const double dv = y - g.centerY;
        auto addLocalBox = [&](double u0, double u1, double v0, double v1) {
            double tLo = -std::numeric_limits<double>::infinity();
            double tHi = std::numeric_limits<double>::infinity();
            const double uc = 0.5 * (u0 + u1);
            const double uh = 0.5 * (u1 - u0);
            if (!clipAbs(tLo, tHi, g.cosYaw, g.sinYaw * dv - uc, uh))
                return;
            const double vc = 0.5 * (v0 + v1);
            const double vh = 0.5 * (v1 - v0);
            if (!clipAbs(tLo, tHi, -g.sinYaw, g.cosYaw * dv - vc, vh))
                return;
            if (!(tLo <= tHi + eps) || !std::isfinite(tLo) || !std::isfinite(tHi))
                return;
            double x0 = g.centerX + tLo;
            double x1 = g.centerX + tHi;
            if (x1 < g.minX - eps || x0 > g.maxX + eps)
                return;
            x0 = std::max(x0, g.minX);
            x1 = std::min(x1, g.maxX);
            if (x1 >= x0 - eps)
                out.push(ObjectXInterval{std::min(x0, x1), std::max(x0, x1)});
        };

        if (towerSlabAt(g, zRel)) {
            addLocalBox(-g.halfX, g.halfX, -g.halfY, g.halfY);
        } else if (g.wallThickness > 0.0 && z >= zBottom - eps) {
            const double t = g.wallThickness;
            addLocalBox(g.halfX - t, g.halfX, -g.halfY, g.halfY);
            addLocalBox(-g.halfX, -g.halfX + t, -g.halfY, g.halfY);
            addLocalBox(-g.halfX, g.halfX, g.halfY - t, g.halfY);
            addLocalBox(-g.halfX, g.halfX, -g.halfY, -g.halfY + t);
        }

        std::sort(out.items, out.items + out.count,
                  [](const ObjectXInterval& a, const ObjectXInterval& b) { return a.x0 < b.x0; });
        int mergedCount = 0;
        for (int i = 0; i < out.count; ++i) {
            const ObjectXInterval iv = out.items[i];
            if (mergedCount > 0 && iv.x0 <= out.items[mergedCount - 1].x1 + 1.0e-9)
                out.items[mergedCount - 1].x1 = std::max(out.items[mergedCount - 1].x1, iv.x1);
            else
                out.items[mergedCount++] = iv;
        }
        out.count = mergedCount;
        return out;
    }

    if (g.shape == ObjectShape::Sphere) {
        const double dy = y - g.centerY;
        const double dz = z - g.zBase; // для сферы zBase — центр по Z
        const double rr = g.radius * g.radius - dy * dy - dz * dz;
        if (rr < -eps * std::max(1.0, g.radius * g.radius))
            return out;
        const double half = std::sqrt(std::max(0.0, rr));
        out.push(ObjectXInterval{g.centerX - half, g.centerX + half});
        return out;
    }

    if (g.shape == ObjectShape::Box) {
        const double zBottom = g.terrainFoundation ? (terrainH + g.terrainGapM) : g.zBase;
        const double zTop = g.terrainFoundation ? g.zTop : (g.zBase + 2.0 * g.halfZ);
        if (z < zBottom - eps || z > zTop + eps)
            return out;

        // В собственных осях: u = cosYaw·t + sinYaw·dv,
        // v = −sinYaw·t + cosYaw·dv, где t = x − centerX.
        double tLo = -std::numeric_limits<double>::infinity();
        double tHi = std::numeric_limits<double>::infinity();
        const double dv = y - g.centerY;
        if (!clipAbs(tLo, tHi, g.cosYaw, g.sinYaw * dv, g.halfX))
            return out;
        if (!clipAbs(tLo, tHi, -g.sinYaw, g.cosYaw * dv, g.halfY))
            return out;
        if (!(tLo <= tHi + eps) || !std::isfinite(tLo) || !std::isfinite(tHi))
            return out;

        double x0 = g.centerX + tLo;
        double x1 = g.centerX + tHi;
        if (x1 < g.minX - eps || x0 > g.maxX + eps)
            return out;
        x0 = std::max(x0, g.minX);
        x1 = std::min(x1, g.maxX);
        if (x1 >= x0 - eps)
            out.push(ObjectXInterval{std::min(x0, x1), std::max(x0, x1)});
        return out;
    }

    if (g.shape == ObjectShape::Tunnel) {
        const double zSpring = tunnelSpringZ(g);
        const double bottom = g.terrainFoundation ? (terrainH + g.terrainGapM) : g.zBase;
        if (z < bottom - eps || z > g.zTop + eps)
            return out;

        const double w = z - zSpring;
        const double t = g.wallThickness;
        const double aI = 0.5 * g.archWidth;
        const double aO = aI + t;
        const double bI = g.archHeight;
        const double bO = bI + t;

        // Сечение оболочки при фиксированной высоте w относительно пяты:
        // ниже пяты — две боковые стенки, выше — наружный эллипс без
        // внутреннего просвета. С фундаментом нижняя граница стен задаётся
        // не центром, а местным рельефом (проверка z >= bottom выше).
        double vMin = 0.0;
        double vMax = 0.0;
        if (w <= 0.0) {
            vMin = aI;
            vMax = aO;
        } else {
            if (!(aO > 0.0) || !(bO > 0.0))
                return out;
            const double tO = 1.0 - (w / bO) * (w / bO);
            if (tO < -eps)
                return out;
            vMax = aO * std::sqrt(std::max(0.0, tO));
            if (bI > 0.0 && w < bI) {
                const double tI = 1.0 - (w / bI) * (w / bI);
                vMin = (tI > 0.0) ? aI * std::sqrt(tI) : 0.0;
            } else {
                vMin = 0.0;
            }
        }
        if (vMax < vMin - eps)
            return out;

        std::pair<double, double> vSpans[2];
        int vSpanCount = 0;
        if (vMin <= eps) {
            vSpans[vSpanCount++] = {-vMax, vMax};
        } else if (vMax > vMin + eps) {
            vSpans[vSpanCount++] = {-vMax, -vMin};
            vSpans[vSpanCount++] = {vMin, vMax};
        }
        if (vSpanCount == 0)
            return out;

        // Ограничение по длине тоннеля: |u| <= halfX.
        double tLo = -std::numeric_limits<double>::infinity();
        double tHi = std::numeric_limits<double>::infinity();
        const double dv = y - g.centerY;
        if (!clipAbs(tLo, tHi, g.cosYaw, g.sinYaw * dv, g.halfX))
            return out;

        // В поперечном сечении v = −sinYaw·t + cosYaw·dv.
        const double c = -g.sinYaw;
        const double d = g.cosYaw * dv;
        for (int si = 0; si < vSpanCount; ++si) {
            const std::pair<double, double>& span = vSpans[si];
            double lo = tLo;
            double hi = tHi;
            if (std::abs(c) > 1.0e-14) {
                double a = (span.first - d) / c;
                double b = (span.second - d) / c;
                if (a > b)
                    std::swap(a, b);
                lo = std::max(lo, a);
                hi = std::min(hi, b);
            } else if (d < span.first - eps || d > span.second + eps) {
                continue;
            }
            if (!(lo <= hi + eps) || !std::isfinite(lo) || !std::isfinite(hi))
                continue;
            double x0 = std::max(g.minX, g.centerX + lo);
            double x1 = std::min(g.maxX, g.centerX + hi);
            if (x1 >= x0 - eps)
                out.push(ObjectXInterval{std::min(x0, x1), std::max(x0, x1)});
        }

        std::sort(out.items, out.items + out.count,
                  [](const ObjectXInterval& a, const ObjectXInterval& b) { return a.x0 < b.x0; });
        int mergedCount = 0;
        for (int i = 0; i < out.count; ++i) {
            const ObjectXInterval iv = out.items[i];
            if (mergedCount > 0 && iv.x0 <= out.items[mergedCount - 1].x1 + 1.0e-9)
                out.items[mergedCount - 1].x1 = std::max(out.items[mergedCount - 1].x1, iv.x1);
            else
                out.items[mergedCount++] = iv;
        }
        out.count = mergedCount;
        return out;
    }

    if (g.shape == ObjectShape::Pyramid && g.roundRadius <= 1.0e-9) {
        if (z < g.zBase - eps || z > g.zTop + eps)
            return out;
        const double amplitude = g.zTop - g.zBase;
        if (!(amplitude > 0.0))
            return out;
        const double zRel = std::clamp(z - g.zBase, 0.0, amplitude);
        // Сечение пирамиды без скругления на высоте zRel — прямоугольник,
        // подобный основанию: полуразмеры умножаются на
        // uMax = 1 − (zRel/A)·(1 − t). Скруглённые кромки уходят в численную
        // страховку ниже.
        const double uMax =
            std::max(0.0, 1.0 - (zRel / amplitude) * (1.0 - g.pyramidTopFraction));
        const double hx = g.halfX * uMax;
        const double hy = g.halfY * uMax;
        if (!(hx > 0.0) && !(hy > 0.0))
            return out;
        double tLo = -std::numeric_limits<double>::infinity();
        double tHi = std::numeric_limits<double>::infinity();
        const double dv = y - g.centerY;
        if (!clipAbs(tLo, tHi, g.cosYaw, g.sinYaw * dv, hx))
            return out;
        if (!clipAbs(tLo, tHi, -g.sinYaw, g.cosYaw * dv, hy))
            return out;
        if (!(tLo <= tHi + eps) || !std::isfinite(tLo) || !std::isfinite(tHi))
            return out;
        double x0 = g.centerX + tLo;
        double x1 = g.centerX + tHi;
        if (x1 < g.minX - eps || x0 > g.maxX + eps)
            return out;
        x0 = std::max(x0, g.minX);
        x1 = std::min(x1, g.maxX);
        if (x1 >= x0 - eps)
            out.push(ObjectXInterval{std::min(x0, x1), std::max(x0, x1)});
        return out;
    }

    // Форма без аналитической ветки: численная страховка по objectContains.
    // Для сложных объектов желательно добавить точную ветку выше.
    constexpr int kSamples = 128;
    if (!(g.maxX > g.minX))
        return out;
    auto inside = [&](double x) {
        return objectContains(g, x, y, z, terrainH);
    };
    double xPrev = g.minX;
    bool inPrev = inside(xPrev);
    double enterOpen = g.minX;
    bool open = inPrev;
    for (int i = 1; i <= kSamples; ++i) {
        const double xCurr = g.minX + (g.maxX - g.minX) * static_cast<double>(i) / kSamples;
        const bool inCurr = inside(xCurr);
        if (!inPrev && inCurr) {
            double a = xPrev;
            double b = xCurr;
            for (int k = 0; k < 48; ++k) {
                const double mid = 0.5 * (a + b);
                if (inside(mid))
                    b = mid;
                else
                    a = mid;
            }
            enterOpen = b;
            open = true;
        } else if (inPrev && !inCurr) {
            double a = xPrev;
            double b = xCurr;
            for (int k = 0; k < 48; ++k) {
                const double mid = 0.5 * (a + b);
                if (inside(mid))
                    a = mid;
                else
                    b = mid;
            }
            if (open)
                out.push(ObjectXInterval{enterOpen, b});
            open = false;
        }
        xPrev = xCurr;
        inPrev = inCurr;
    }
    if (open)
        out.push(ObjectXInterval{enterOpen, g.maxX});
    return out;
}

double objectCurvatureRadiusAlongX(const ObjectGeometry& g)
{
    if (!g.enabled)
        return std::numeric_limits<double>::infinity();

    if (g.shape == ObjectShape::Sphere)
        return g.radius > 0.0 ? g.radius : std::numeric_limits<double>::infinity();

    if (g.shape == ObjectShape::Box)
        return std::numeric_limits<double>::infinity();

    if (g.shape == ObjectShape::Pyramid) {
        // Грани пирамиды плоские; только скругление кромок задаёт конечный
        // радиус кривизны (порядка roundRadius).
        return (g.roundRadius > 0.0) ? g.roundRadius : std::numeric_limits<double>::infinity();
    }

    if (g.shape == ObjectShape::Tunnel) {
        const double sinYaw = std::abs(g.sinYaw);
        if (sinYaw <= 1.0e-6)
            return std::numeric_limits<double>::infinity();
        // Арочный свод — полуэллипс с полуосями a (по v) и b (по w).
        // Минимальный радиус кривизны эллипса достигается в одной из вершин:
        // min(a²/b, b²/a). При повороте тоннеля на угол yaw вдоль X
        // поперечная координата меняется со скоростью |sinYaw|, поэтому
        // эффективный радиус вдоль X равен R_сечения / |sinYaw|.
        double minRadius = std::numeric_limits<double>::infinity();
        auto considerArch = [&](double a, double b) {
            if (!(a > 1.0e-12) || !(b > 1.0e-12))
                return;
            minRadius = std::min(minRadius, std::min(a * a / b, b * b / a));
        };
        const double aInner = 0.5 * g.archWidth;
        const double bInner = g.archHeight;
        considerArch(aInner, bInner);
        considerArch(aInner + g.wallThickness, bInner + g.wallThickness);
        if (!std::isfinite(minRadius) || !(minRadius > 0.0))
            return std::numeric_limits<double>::infinity();
        return minRadius / sinYaw;
    }

    return std::numeric_limits<double>::infinity();
}

double objectResolvingStepLimit(const ObjectGeometry& g, double lambda, double qualityDiv)
{
    if (!g.enabled)
        return std::numeric_limits<double>::infinity();
    double limit = std::numeric_limits<double>::infinity();
    if (!g.opaque) {
        // Внутри диэлектрика поперечный масштаб сжимается в n раз, но
        // требовать всегда 10 точек на λ/n избыточно: в параксиальной и
        // широкоугольной области поперечная длина волны длиннее, а тонкая
        // стенка вообще не успевает набрать многомодовый резонанс. Поэтому
        // делитель согласован с выбранным качеством сетки (4/6/8, не выше
        // 10 у «Точной»): черновик не уточняет εr=4 на 1 ГГц до ×4.
        // n берётся по модулю комплексной ε, чтобы потери тоже учитывались.
        const Complex eps = g.n2minus1 + Complex(1.0, 0.0);
        const double n = std::sqrt(std::max(std::abs(eps), 1.0e-12));
        const double div = std::clamp(qualityDiv > 0.0 ? qualityDiv : 6.0, 4.0, 8.0);
        limit = std::min(limit, lambda / (div * n));
    }
    // Геометрическое разрешение: хотя бы 6 ячеек по меньшему поперечному
    // размеру объекта. Это нужно и непрозрачной маске, чтобы её граница не
    // была ступенькой в одну ячейку (2×2 подвыборки фракции достаточно);
    // у тоннеля дополнительно учитывается толщина стен и свода. Для тонкой
    // стенки этот предел сам становится определяющим вместо λ/(k·n).
    const double extY = g.maxY - g.minY;
    const double extZ = g.maxZ - g.minZ;
    double minExt = std::min(extY, extZ);
    if (g.shape == ObjectShape::Tunnel || g.shape == ObjectShape::Tower)
        minExt = std::min(minExt, g.wallThickness);
    if (minExt > 1.0e-9)
        limit = std::min(limit, minExt / 6.0);
    return limit;
}

double objectAxialStepLimit(const ObjectGeometry& g, double lambda, double qualityDiv)
{
    if (!g.enabled || g.opaque)
        return std::numeric_limits<double>::infinity();
    const double dm = std::abs(g.n2minus1);
    if (!(dm > 1.0e-12) || !(lambda > 0.0))
        return std::numeric_limits<double>::infinity();
    // Схема Кранка–Николсона второго порядка допускает набег фазы до ~1 рад
    // на шаг (ошибка ~Δφ³/12 ≈ 0.08 рад), но на более точных пресетах
    // оставляем запас по фазе: черновик — 1.0 рад, обычная — 0.75 рад,
    // точная — 0.5 рад. Так качество сетки управляет не только поперечным
    // шагом, но и дроблением шага по X внутри диэлектрика.
    const double maxPhaseRad = (qualityDiv <= 4.5) ? 1.0 : (qualityDiv <= 7.0) ? 0.75 : 0.5;
    // k0·|n²−1|/2 · dx ≤ maxPhaseRad, k0 = 2π/λ.
    return maxPhaseRad * lambda / (kPi * dm);
}

namespace {
constexpr double kCurvatureAnglePerStep = 0.22;
} // namespace

double objectMarchWorkFactor(const std::vector<ObjectGeometry>& objects, double xPhys,
                             double lambda, double dx, double refineScale, bool includeCurvature,
                             double qualityDiv)
{
    bool insideAny = false;
    bool insideDielectric = false;
    double stepLimit = std::numeric_limits<double>::infinity();
    for (const ObjectGeometry& g : objects) {
        if (!g.enabled)
            continue;
        if (xPhys < g.minX - 1.0e-9 || xPhys > g.maxX + 1.0e-9)
            continue;
        insideAny = true;
        if (!g.opaque && std::norm(g.n2minus1) > 0.0) {
            insideDielectric = true;
            stepLimit = std::min(stepLimit, objectAxialStepLimit(g, lambda, qualityDiv));
        }
        if (includeCurvature &&
            (g.reflectionPasses == kReflectionPassesAuto || g.reflectionPasses > 1)) {
            const double radius = objectCurvatureRadiusAlongX(g);
            if (std::isfinite(radius) && radius > 0.0) {
                const double curved =
                    std::max(radius * (1.0 - std::cos(kCurvatureAnglePerStep)), lambda / 30.0);
                stepLimit = std::min(stepLimit, curved);
            }
        }
    }

    double factor = 1.0;
    if (insideAny && refineScale > 1.0)
        factor *= refineScale * refineScale;
    if (std::isfinite(stepLimit) && stepLimit > 0.0 && dx > 0.0)
        factor *= std::max(1.0, dx / stepLimit);
    if (insideDielectric)
        factor *= kObjectDielectricSolverCost;
    return factor;
}

double objectFraction(const ObjectGeometry& g, double x, double y, double h, double zPrime,
                      double dy, double dz)
{
    if (!g.enabled)
        return 0.0;

    // 2×2 подвыборки в пределах ячейки вокруг узла: граница объекта
    // пересекает ячейку, и доля занятого объёма получается дробной.
    const double oy = 0.25 * dy;
    const double oz = 0.25 * dz;
    const double ys[2] = {y - oy, y + oy};
    const double zs[2] = {zPrime - oz, zPrime + oz};
    int hit = 0;
    for (int iy = 0; iy < 2; ++iy)
        for (int iz = 0; iz < 2; ++iz)
            if (objectContains(g, x, ys[iy], h + zs[iz], h))
                ++hit;
    return 0.25 * static_cast<double>(hit);
}

ObjectCellSample objectCellSample(const ObjectGeometry& g, double x, double y, double h,
                                  double zPrime, double dy, double dz)
{
    ObjectCellSample out;
    if (!g.enabled)
        return out;
    if (g.shape != ObjectShape::Tower) {
        out.frac = objectFraction(g, x, y, h, zPrime, dy, dz);
        if (!g.opaque)
            out.n2minus1Sum = g.n2minus1 * out.frac;
        return out;
    }

    const double oy = 0.25 * dy;
    const double oz = 0.25 * dz;
    const double ys[2] = {y - oy, y + oy};
    const double zs[2] = {zPrime - oz, zPrime + oz};
    int hit = 0;
    Complex sum(0.0, 0.0);
    for (int iy = 0; iy < 2; ++iy) {
        for (int iz = 0; iz < 2; ++iz) {
            Complex n2(0.0, 0.0);
            bool opaque = false;
            if (towerMaterialAt(g, x, ys[iy], h + zs[iz], h, n2, opaque)) {
                ++hit;
                if (!opaque)
                    sum += n2;
            }
        }
    }
    out.frac = 0.25 * static_cast<double>(hit);
    out.n2minus1Sum = sum * 0.25;
    return out;
}

std::vector<TowerWindowRect> towerWindows(const ObjectGeometry& g)
{
    std::vector<TowerWindowRect> out;
    if (!g.enabled || g.shape != ObjectShape::Tower || g.glazing == kTowerGlazingNone)
        return out;
    for (int facade = 0; facade < g.windowWalls && facade < 4; ++facade) {
        for (int floor = 0; floor < g.floors; ++floor) {
            const TowerWindowRow row = towerWindowRow(g, facade, floor);
            if (!row.valid)
                continue;
            for (int i = 0; i < row.count; ++i) {
                TowerWindowRect r;
                r.facade = facade;
                r.along0 = row.first + i * (row.winW + kTowerWindowSpacing);
                r.along1 = r.along0 + row.winW;
                r.z0 = g.zBase + row.z0;
                r.z1 = g.zBase + row.z1;
                out.push_back(r);
            }
        }
    }
    return out;
}

namespace {

double vecDot(const Vec3& a, const Vec3& b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

Vec3 vecCross(const Vec3& a, const Vec3& b)
{
    return Vec3{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

double vecNorm(const Vec3& a)
{
    return std::sqrt(vecDot(a, a));
}

Vec3 vecNormalize(const Vec3& a)
{
    const double n = vecNorm(a);
    if (!(n > 1.0e-15))
        return Vec3{0.0, 0.0, 1.0};
    return Vec3{a.x / n, a.y / n, a.z / n};
}

} // namespace

Vec3 objectNormal(const ObjectGeometry& g, double x, double y, double z, double terrainH)
{
    return objectNormal(g, x, y, z, terrainH, 0.0, 0.0);
}

Vec3 objectNormal(const ObjectGeometry& g, double x, double y, double z, double terrainH,
                  double terrainHx, double terrainHy)
{
    if (!g.enabled)
        return Vec3{0.0, 0.0, 1.0};

    if (g.shape == ObjectShape::Sphere) {
        const double dx = x - g.centerX;
        const double dy = y - g.centerY;
        const double dz = z - g.zBase; // для сферы zBase — центр по Z
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (!(r > 1.0e-12))
            return Vec3{0.0, 0.0, 1.0};
        return Vec3{dx / r, dy / r, dz / r};
    }
    if (g.shape == ObjectShape::Tunnel)
        return tunnelNormal(g, x, y, z, terrainH, terrainHx, terrainHy);
    if (g.shape == ObjectShape::Pyramid) {
        double height = 0.0;
        double hu = 0.0;
        double hv = 0.0;
        if (!pyramidHeightLocal(g, x, y, height, hu, hv))
            return Vec3{0.0, 0.0, 1.0};
        // Нормаль поверхности z = zBase + h(u, v) наружу (вверх):
        // (−h_u, −h_v, 1) в собственных осях (u, v, z).
        const double len = std::sqrt(hu * hu + hv * hv + 1.0);
        const double lu = -hu / len;
        const double lv = -hv / len;
        return Vec3{g.cosYaw * lu - g.sinYaw * lv, g.sinYaw * lu + g.cosYaw * lv, 1.0 / len};
    }

    const double du = x - g.centerX;
    const double dv = y - g.centerY;
    const double u = g.cosYaw * du + g.sinYaw * dv;
    const double v = -g.sinYaw * du + g.cosYaw * dv;
    const double zBottom = g.terrainFoundation ? (terrainH + g.terrainGapM) : g.zBase;
    const double zTop = g.terrainFoundation ? g.zTop : (g.zBase + 2.0 * g.halfZ);
    const double zc = 0.5 * (zBottom + zTop);
    const double hz = 0.5 * (zTop - zBottom);
    const double w = z - zc;

    const double dX = g.halfX - std::abs(u);
    const double dY = g.halfY - std::abs(v);
    const double dZ = hz - std::abs(w);
    Vec3 local{0.0, 0.0, 1.0};
    bool bottomFace = false;
    if (dX <= dY && dX <= dZ)
        local = Vec3{(u >= 0.0) ? 1.0 : -1.0, 0.0, 0.0};
    else if (dY <= dX && dY <= dZ)
        local = Vec3{0.0, (v >= 0.0) ? 1.0 : -1.0, 0.0};
    else {
        bottomFace = (w < 0.0);
        local = Vec3{0.0, 0.0, (w >= 0.0) ? 1.0 : -1.0};
    }

    // Нижняя грань с фундаментом по рельефу повторяет h(x,y) + gap,
    // поэтому её нормаль наклонена: (h_x, h_y, −1)/√(1 + h_x² + h_y²).
    if (bottomFace && g.terrainFoundation)
        return vecNormalize(Vec3{terrainHx, terrainHy, -1.0});

    // Поворот из собственных осей (u, v, z) обратно в физические (x, y, z).
    return Vec3{g.cosYaw * local.x - g.sinYaw * local.y, g.sinYaw * local.x + g.cosYaw * local.y,
                local.z};
}

Complex reflectionCoeffN2(const Complex& n2minus1, bool opaque, Polarization polarization,
                          const Vec3& normal, const Vec3& incidentDir)
{
    const Vec3 n = vecNormalize(normal);
    const Vec3 s = vecNormalize(incidentDir);
    const double cosTheta = -vecDot(n, s);
    if (!(cosTheta > 0.0))
        return Complex(0.0, 0.0);
    if (opaque)
        return Complex(-1.0, 0.0);

    const double sin2 = std::max(0.0, 1.0 - cosTheta * cosTheta);
    const Complex eps = n2minus1 + Complex(1.0, 0.0);
    Complex q = std::sqrt(eps - sin2);
    if (q.imag() < 0.0)
        q = -q; // ветвь Im√(ε − sin²θ) ≥ 0

    const Complex rPerp = (cosTheta - q) / (cosTheta + q);
    const Complex rPar = (q - eps * cosTheta) / (q + eps * cosTheta);

    Vec3 eTe = vecCross(s, n);
    if (vecNorm(eTe) < 1.0e-12)
        return rPerp;
    eTe = vecNormalize(eTe);
    const Vec3 eTm = vecNormalize(vecCross(eTe, s));

    Vec3 eH = vecCross(Vec3{0.0, 0.0, 1.0}, s);
    if (vecNorm(eH) < 1.0e-9)
        eH = Vec3{0.0, 1.0, 0.0};
    eH = vecNormalize(eH);
    Vec3 ePol;
    if (polarization == Polarization::Horizontal)
        ePol = eH;
    else
        ePol = vecNormalize(vecCross(s, eH));

    const double aTe = vecDot(ePol, eTe);
    const double aTm = vecDot(ePol, eTm);
    const double wTe = aTe * aTe;
    const double wTm = aTm * aTm;
    return rPerp * wTe + rPar * wTm;
}

Complex internalReflectionCoeffN2(const Complex& n2minus1, bool opaque, Polarization polarization,
                                  const Vec3& normal, const Vec3& incidentDir)
{
    if (opaque)
        return Complex(0.0, 0.0);
    const Vec3 n = vecNormalize(normal);
    const Vec3 s = vecNormalize(incidentDir);
    const double cosI = vecDot(n, s);
    if (!(cosI > 0.0))
        return Complex(0.0, 0.0);

    const Complex eps = n2minus1 + Complex(1.0, 0.0);
    const Complex nMat = std::sqrt(eps);
    const double sin2I = std::max(0.0, 1.0 - cosI * cosI);
    Complex cosT = std::sqrt(Complex(1.0, 0.0) - eps * sin2I);
    if (cosT.real() < 0.0 || (cosT.real() == 0.0 && cosT.imag() < 0.0))
        cosT = -cosT;

    const Complex rPerp = (nMat * cosI - cosT) / (nMat * cosI + cosT);
    const Complex rPar = (nMat * cosT - cosI) / (nMat * cosT + cosI);

    Vec3 eTe = vecCross(s, n);
    if (vecNorm(eTe) < 1.0e-12)
        return rPerp;
    eTe = vecNormalize(eTe);
    const Vec3 eTm = vecNormalize(vecCross(eTe, s));

    Vec3 eH = vecCross(Vec3{0.0, 0.0, 1.0}, s);
    if (vecNorm(eH) < 1.0e-9)
        eH = Vec3{0.0, 1.0, 0.0};
    eH = vecNormalize(eH);
    Vec3 ePol;
    if (polarization == Polarization::Horizontal)
        ePol = eH;
    else
        ePol = vecNormalize(vecCross(s, eH));

    const double aTe = vecDot(ePol, eTe);
    const double aTm = vecDot(ePol, eTm);
    const double wTe = aTe * aTe;
    const double wTm = aTm * aTm;
    return rPerp * wTe + rPar * wTm;
}

Complex objectReflectionCoeff(const ObjectGeometry& g, Polarization polarization,
                              const Vec3& normal, const Vec3& incidentDir)
{
    if (!g.enabled)
        return Complex(0.0, 0.0);
    return reflectionCoeffN2(g.n2minus1, g.opaque, polarization, normal, incidentDir);
}

Complex objectReflectionCoeffAt(const ObjectGeometry& g, double x, double y, double z,
                                double terrainH, Polarization polarization, const Vec3& normal,
                                const Vec3& incidentDir)
{
    if (!g.enabled)
        return Complex(0.0, 0.0);
    if (g.shape == ObjectShape::Tower) {
        Complex n2 = g.n2minus1;
        bool opaque = g.opaque;
        if (!objectMaterialAt(g, x, y, z, terrainH, n2, opaque))
            return Complex(0.0, 0.0);
        return reflectionCoeffN2(n2, opaque, polarization, normal, incidentDir);
    }
    return objectReflectionCoeff(g, polarization, normal, incidentDir);
}

Complex objectInternalReflectionCoeff(const ObjectGeometry& g, Polarization polarization,
                                      const Vec3& normal, const Vec3& incidentDir)
{
    if (!g.enabled || g.opaque)
        return Complex(0.0, 0.0);
    return internalReflectionCoeffN2(g.n2minus1, g.opaque, polarization, normal, incidentDir);
}

Complex objectInternalReflectionCoeffAt(const ObjectGeometry& g, double x, double y, double z,
                                        double terrainH, Polarization polarization,
                                        const Vec3& normal, const Vec3& incidentDir)
{
    if (!g.enabled || g.opaque)
        return Complex(0.0, 0.0);
    if (g.shape == ObjectShape::Tower) {
        Complex n2 = g.n2minus1;
        bool opaque = g.opaque;
        if (!objectMaterialAt(g, x, y, z, terrainH, n2, opaque))
            return Complex(0.0, 0.0);
        return internalReflectionCoeffN2(n2, opaque, polarization, normal, incidentDir);
    }
    return objectInternalReflectionCoeff(g, polarization, normal, incidentDir);
}

} // namespace pwe
