#include "object.hpp"

#include "solver.hpp"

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

void tunnelLocal(const ObjectGeometry& g, double x, double y, double& u, double& v)
{
    const double du = x - g.centerX;
    const double dv = y - g.centerY;
    u = g.cosYaw * du + g.sinYaw * dv;
    v = -g.sinYaw * du + g.cosYaw * dv;
}

// Контуры поперечного сечения тоннеля в собственных координатах (v, w),
// где w = z − zBase. Внутренний просвет и наружный контур — прямые стенки
// до пят арки и полуэллипс выше. Возвращает полуширину контура на высоте w
// или отрицательное число, если высота вне контура.
double tunnelHalfWidthAt(const ObjectGeometry& g, double w, bool outer)
{
    const double t = g.wallThickness;
    const double a = 0.5 * g.archWidth + (outer ? t : 0.0);
    const double hA = std::max(g.archHeight + (outer ? t : 0.0), 1.0e-9);
    const double total = g.tunnelHeight - g.archHeight + hA;
    if (w < -1.0e-12 || w > total + 1.0e-12)
        return -1.0;
    const double spring = g.tunnelHeight - g.archHeight;
    if (w <= spring + 1.0e-12)
        return a;
    const double q = (w - spring) / hA;
    if (q >= 1.0)
        return q <= 1.0 + 1.0e-12 ? 0.0 : -1.0;
    return a * std::sqrt(std::max(0.0, 1.0 - q * q));
}

bool tunnelInsideOutline(const ObjectGeometry& g, double v, double w, bool outer)
{
    const double half = tunnelHalfWidthAt(g, w, outer);
    return half >= 0.0 && std::abs(v) <= half + 1.0e-12;
}

double tunnelOuterHeight(const ObjectGeometry& g)
{
    return g.tunnelHeight + g.wallThickness;
}

// Высота w в системе координат сечения тоннеля. Без фундамента сечение
// жёсткое (w = z − zBase). С фундаментом низ в точке (x,y) равен
// terrainH + terrainGapM, а наружный свод остаётся на горизонтальной
// отметке zTop, поэтому по высоте сечение линейно сжимается/растягивается.
bool tunnelLocalW(const ObjectGeometry& g, double z, double terrainH, double& w, double& zScale)
{
    if (g.terrainFoundation) {
        const double outerHeight = tunnelOuterHeight(g);
        const double bottom = terrainH + g.terrainGapM;
        const double span = g.zTop - bottom;
        if (!(outerHeight > 1.0e-12) || !(span > 1.0e-12))
            return false;
        zScale = span / outerHeight;
        w = (z - bottom) / zScale;
    } else {
        zScale = 1.0;
        w = z - g.zBase;
    }
    return true;
}

bool pointInsideTunnel(const ObjectGeometry& g, double x, double y, double z, double terrainH)
{
    double u = 0.0;
    double v = 0.0;
    tunnelLocal(g, x, y, u, v);
    if (std::abs(u) > g.halfX + 1.0e-12)
        return false;
    double w = 0.0;
    double zScale = 1.0;
    if (!tunnelLocalW(g, z, terrainH, w, zScale))
        return false;
    if (w < -1.0e-12)
        return false;
    return tunnelInsideOutline(g, v, w, true) && !tunnelInsideOutline(g, v, w, false);
}

Vec3 tunnelNormal(const ObjectGeometry& g, double x, double y, double z, double terrainH,
                  double terrainHx, double terrainHy)
{
    double u = 0.0;
    double v = 0.0;
    tunnelLocal(g, x, y, u, v);
    double w = 0.0;
    double zScale = 1.0;
    if (!tunnelLocalW(g, z, terrainH, w, zScale))
        return Vec3{0.0, 0.0, 1.0};
    const double t = g.wallThickness;
    const double aI = 0.5 * g.archWidth;
    const double aO = aI + t;
    const double hA = std::max(g.archHeight, 1.0e-9);
    const double hO = hA + t;
    const double spring = g.tunnelHeight - g.archHeight;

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
    auto consider = [&](double dist, double cu, double cv, double cw) {
        if (dist < best) {
            best = dist;
            nu = cu;
            nv = cv;
            nw = cw;
        }
    };

    // Торцы тоннеля.
    if (g.halfX > 0.0 && std::abs(u) <= g.halfX + endTol)
        consider(std::max(0.0, g.halfX - std::abs(u)), u >= 0.0 ? 1.0 : -1.0, 0.0, 0.0);
    // Нижняя грань стен (пол у тоннеля открыт).
    if (w >= 0.0)
        consider(w, 0.0, 0.0, -1.0);

    // Вертикальные стенки существуют до пяты арки. Точка внутри материала
    // может лежать между внутренней и наружной стенкой (aI <= |v| <= aO),
    // поэтому расстояние до обеих плоскостей берётся по модулю.
    const double signV = v >= 0.0 ? 1.0 : -1.0;
    if (w <= spring + 1.0e-12) {
        consider(std::abs(aO - std::abs(v)), 0.0, signV, 0.0);
        consider(std::abs(std::abs(v) - aI), 0.0, -signV, 0.0);
    }

    // Арочный свод: наружный и внутренний эллипсы с полуосями (aO, hO) и
    // (aI, hA). Для точек ниже пяты свод не рассматриваем: там контур
    // вертикальной стенки уже задан выше, а совпадающее продолжение эллипса
    // давало бы ту же плоскость с машинной погрешностью и могло перебить
    // нормаль стенки. Нормаль наружного свода — +grad q (наружу от оси),
    // внутреннего — −grad q (из материала в просвет).
    if (w > spring + 1.0e-12) {
        const double dzArch = w - spring;
        auto considerArch = [&](double A, double B, bool outer) {
            const double q = std::sqrt((v / A) * (v / A) + (dzArch / B) * (dzArch / B));
            const double denom = std::max(q, 1.0e-12);
            double gv = (v / (A * A)) / denom;
            double gw = (dzArch / (B * B)) / denom;
            const double gn = std::sqrt(gv * gv + gw * gw);
            if (!(gn > 1.0e-15))
                return;
            gv /= gn;
            gw /= gn;
            const double dist = std::abs(q - 1.0) / gn;
            const double sign = outer ? 1.0 : -1.0;
            consider(dist, 0.0, sign * gv, sign * gw);
        };
        considerArch(aO, hO, true);
        considerArch(aI, hA, false);
    }

    // При фундаменте сечение растянуто/сжато по вертикали между местным
    // низом bottom = h(x,y) + gap и горизонтальным верхом zTop:
    //   w = (z − bottom)·H_out / (zTop − bottom),
    // поэтому физический градиент w имеет не только z-компоненту 1/zScale,
    // но и горизонтальные компоненты из-за наклона рельефа:
    //   ∂w/∂x = −(1 − w/H_out)/zScale · h_x,
    //   ∂w/∂y = −(1 − w/H_out)/zScale · h_y.
    // Без них на склоне нормаль свода и нижней кромки смотрела бы не по
    // нормали к деформированной поверхности.
    if (g.terrainFoundation && zScale > 1.0e-12) {
        const double outerHeight = tunnelOuterHeight(g);
        if (outerHeight > 1.0e-12) {
            const double factor = -(1.0 - w / outerHeight) / zScale;
            const double hu = g.cosYaw * terrainHx + g.sinYaw * terrainHy;
            const double hv = -g.sinYaw * terrainHx + g.cosYaw * terrainHy;
            nu += nw * factor * hu;
            nv += nw * factor * hv;
            nw /= zScale;
        }
    }
    const double nlen = std::sqrt(nu * nu + nv * nv + nw * nw);
    if (nlen > 1.0e-15) {
        nu /= nlen;
        nv /= nlen;
        nw /= nlen;
    }

    // Неиспользованные локальные компоненты (1, 0) и (0, 1) — оси u и v.
    return Vec3{g.cosYaw * nu - g.sinYaw * nv, g.sinYaw * nu + g.cosYaw * nv, nw};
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

    g.halfX = 0.5 * std::max(obj.sizeX, 0.0);
    g.halfY = 0.5 * std::max(obj.sizeY, 0.0);
    g.halfZ = 0.5 * std::max(obj.sizeZ, 0.0);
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
    if (g.terrainFoundation)
        return objectContains(g, x, y, z, g.zBase - g.terrainGapM);
    if (x < g.minX || x > g.maxX || y < g.minY || y > g.maxY || z < g.minZ || z > g.maxZ)
        return false;
    if (g.shape == ObjectShape::Sphere)
        return pointInsideSphere(g, x, y, z);
    if (g.shape == ObjectShape::Tunnel)
        return pointInsideTunnel(g, x, y, z, g.zBase - g.terrainGapM);
    return pointInsideBox(g, x, y, z);
}

bool objectContains(const ObjectGeometry& g, double x, double y, double z, double terrainH)
{
    if (!g.enabled)
        return false;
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

std::vector<ObjectXInterval> objectXIntervals(const ObjectGeometry& g, double y, double z,
                                              double terrainH)
{
    std::vector<ObjectXInterval> out;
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

    if (g.shape == ObjectShape::Sphere) {
        const double dy = y - g.centerY;
        const double dz = z - g.zBase; // для сферы zBase — центр по Z
        const double rr = g.radius * g.radius - dy * dy - dz * dz;
        if (rr < -eps * std::max(1.0, g.radius * g.radius))
            return out;
        const double half = std::sqrt(std::max(0.0, rr));
        out.push_back(ObjectXInterval{g.centerX - half, g.centerX + half});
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
            out.push_back(ObjectXInterval{std::min(x0, x1), std::max(x0, x1)});
        return out;
    }

    if (g.shape == ObjectShape::Tunnel) {
        double w = 0.0;
        double zScale = 1.0;
        if (!tunnelLocalW(g, z, terrainH, w, zScale) || w < -eps)
            return out;
        const double aO = tunnelHalfWidthAt(g, w, true);
        if (aO < -eps)
            return out;
        const double outer = std::max(0.0, aO);
        const double aI = tunnelHalfWidthAt(g, w, false);

        // Сечение оболочки при фиксированном w: либо всё наружное сечение
        // (выше внутреннего свода), либо две боковые стенки без просвета.
        std::vector<std::pair<double, double>> vSpans;
        if (aI <= eps) {
            vSpans.push_back({-outer, outer});
        } else {
            const double inner = std::min(aI, outer);
            if (outer > inner + eps) {
                vSpans.push_back({-outer, -inner});
                vSpans.push_back({inner, outer});
            }
        }
        if (vSpans.empty())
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
        for (const auto& span : vSpans) {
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
                out.push_back(ObjectXInterval{std::min(x0, x1), std::max(x0, x1)});
        }

        std::sort(out.begin(), out.end(),
                  [](const ObjectXInterval& a, const ObjectXInterval& b) { return a.x0 < b.x0; });
        std::vector<ObjectXInterval> merged;
        for (const ObjectXInterval& iv : out) {
            if (!merged.empty() && iv.x0 <= merged.back().x1 + 1.0e-9)
                merged.back().x1 = std::max(merged.back().x1, iv.x1);
            else
                merged.push_back(iv);
        }
        return merged;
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
                out.push_back(ObjectXInterval{enterOpen, b});
            open = false;
        }
        xPrev = xCurr;
        inPrev = inCurr;
    }
    if (open)
        out.push_back(ObjectXInterval{enterOpen, g.maxX});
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
    if (g.shape == ObjectShape::Tunnel)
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
        if (includeCurvature && g.reflectionPasses > 1) {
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

Complex objectReflectionCoeff(const ObjectGeometry& g, Polarization polarization,
                              const Vec3& normal, const Vec3& incidentDir)
{
    if (!g.enabled)
        return Complex(0.0, 0.0);
    const Vec3 n = vecNormalize(normal);
    const Vec3 s = vecNormalize(incidentDir);
    const double cosTheta = -vecDot(n, s);
    if (!(cosTheta > 0.0))
        return Complex(0.0, 0.0);
    if (g.opaque)
        return Complex(-1.0, 0.0);

    const double sin2 = std::max(0.0, 1.0 - cosTheta * cosTheta);
    const Complex eps = g.n2minus1 + Complex(1.0, 0.0);
    Complex q = std::sqrt(eps - sin2);
    if (q.imag() < 0.0)
        q = -q; // ветвь Im√(ε − sin²θ) ≥ 0

    const Complex rPerp = (cosTheta - q) / (cosTheta + q);
    const Complex rPar = (q - eps * cosTheta) / (q + eps * cosTheta);

    // Базис поляризаций в плоскости, перпендикулярной направлению
    // распространения: e_te — перпендикулярно плоскости падения (s-волна),
    // e_tm — в плоскости падения (p-волна).
    Vec3 eTe = vecCross(s, n);
    if (vecNorm(eTe) < 1.0e-12)
        return rPerp; // нормальное падение: R_⊥ = R_∥
    eTe = vecNormalize(eTe);
    const Vec3 eTm = vecNormalize(vecCross(eTe, s));

    Vec3 eH = vecCross(Vec3{0.0, 0.0, 1.0}, s);
    if (vecNorm(eH) < 1.0e-9)
        eH = Vec3{0.0, 1.0, 0.0};
    eH = vecNormalize(eH);
    Vec3 ePol;
    if (polarization == Polarization::Horizontal) {
        // Горизонтальная поляризация: E перпендикулярно вертикальной
        // плоскости распространения (для волны вдоль X — вдоль Y).
        ePol = eH;
    } else {
        ePol = vecNormalize(vecCross(s, eH));
    }

    const double aTe = vecDot(ePol, eTe);
    const double aTm = vecDot(ePol, eTm);
    const double wTe = aTe * aTe;
    const double wTm = aTm * aTm;
    return rPerp * wTe + rPar * wTm;
}

} // namespace pwe
