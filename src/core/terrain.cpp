#include "terrain.hpp"

#include "common.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace pwe {
namespace {

// Гладкая неотрицательная синусоида: (1 + sin)/2 in [0, 1].
TerrainSample sinusoid(double amplitude, double period, double y, double phase)
{
    const double k = 2.0 * kPi / std::max(period, 1e-9);
    const double s = std::sin(k * y + phase);
    const double c = std::cos(k * y + phase);

    TerrainSample out;
    out.h = 0.5 * amplitude * (1.0 + s);
    out.hy = 0.5 * amplitude * k * c;
    out.hyy = -0.5 * amplitude * k * k * s;
    return out;
}

// Гауссов холм h = A exp(-((x-cx)/wx)^2 - ((y-cy)/wy)^2).
TerrainSample gaussianBump(double amplitude, double x, double y, double cx, double cy, double wx,
                           double wy)
{
    const double wxv = std::max(wx, 1e-9);
    const double wyv = std::max(wy, 1e-9);
    const double tx = (x - cx) / wxv;
    const double ty = (y - cy) / wyv;
    const double e = std::exp(-(tx * tx + ty * ty));

    TerrainSample out;
    out.h = amplitude * e;
    out.hx = -2.0 * tx / wxv * out.h;
    out.hy = -2.0 * ty / wyv * out.h;
    out.hxx = (4.0 * tx * tx / (wxv * wxv) - 2.0 / (wxv * wxv)) * out.h;
    out.hyy = (4.0 * ty * ty / (wyv * wyv) - 2.0 / (wyv * wyv)) * out.h;
    out.hxy = 4.0 * tx * ty / (wxv * wyv) * out.h;
    return out;
}

// Гребень под углом: h = A exp(-(d/w)^2),
// d = (y - cy) cos θ - (x - cx) sin θ — расстояние по нормали от линии
// гребня, идущей под углом θ к оси X. Именно нормаль, а не
// (y - cy) - tan θ (x - cx): у той записи ширина по нормали равна w cos θ
// и при θ → 90° схлопывается в ноль (гребень вырождается в нитку).
TerrainSample ridgeAngle(double amplitude, double x, double y, double cx, double cy, double width,
                         double angleDeg)
{
    const double w = std::max(width, 1e-9);
    const double a = angleDeg * kPi / 180.0;
    const double c = std::cos(a);
    const double s = std::sin(a);
    const double u = ((y - cy) * c - (x - cx) * s) / w;
    const double e = std::exp(-u * u);
    const double h = amplitude * e;
    const double q = 2.0 * u * u - 1.0;

    TerrainSample out;
    out.h = h;
    out.hx = 2.0 * s * u * h / w;
    out.hy = -2.0 * c * u * h / w;
    out.hxx = 2.0 * s * s * q * h / (w * w);
    out.hyy = 2.0 * c * c * q * h / (w * w);
    out.hxy = -2.0 * s * c * q * h / (w * w);
    return out;
}

// Двумерная синусоида: h = A * Sx(x) * Sy(y),
// где Sx = (1 + sin(kx x + φx))/2, Sy = (1 + sin(ky y + φy))/2.
// Фазы φ сдвигают рябь вдоль соответствующей оси, не меняя её периода.
TerrainSample sinusoid2d(double amplitude, double periodX, double periodY, double x, double y,
                         double phaseX, double phaseY)
{
    const double kx = 2.0 * kPi / std::max(periodX, 1e-9);
    const double ky = 2.0 * kPi / std::max(periodY, 1e-9);
    const double sx = 0.5 * (1.0 + std::sin(kx * x + phaseX));
    const double sy = 0.5 * (1.0 + std::sin(ky * y + phaseY));
    const double cx = 0.5 * kx * std::cos(kx * x + phaseX);
    const double cy = 0.5 * ky * std::cos(ky * y + phaseY);
    const double sxx = -0.5 * kx * kx * std::sin(kx * x + phaseX);
    const double syy = -0.5 * ky * ky * std::sin(ky * y + phaseY);

    TerrainSample out;
    out.h = amplitude * sx * sy;
    out.hx = amplitude * cx * sy;
    out.hy = amplitude * sx * cy;
    out.hxx = amplitude * sxx * sy;
    out.hyy = amplitude * sx * syy;
    out.hxy = amplitude * cx * cy;
    return out;
}

// Направленное морское волнение: сумма волновых компонент с длинами
// period/m и сектором направлений ±spread вокруг θ. Каждая компонента
// расщеплена на симметричную пару θ±δ_m: среднее направление остаётся θ,
// а интерференция пар даёт поперечную модуляцию гребней. Веса m^(−1)
// нормированы, поэтому 0 ≤ h ≤ A, как у остального рельефа.
TerrainSample sea(double amplitude, double period, double directionDeg, double spreadDeg, int modes,
                  double x, double y)
{
    const int n = std::clamp(modes, 1, 12);
    const double k0 = 2.0 * kPi / std::max(period, 1e-9);
    const double theta = directionDeg * kPi / 180.0;
    const double spread = std::clamp(spreadDeg, 0.0, 90.0) * kPi / 180.0;

    double weightSum = 0.0;
    for (int m = 1; m <= n; ++m)
        weightSum += 1.0 / static_cast<double>(m);
    if (weightSum <= 0.0)
        weightSum = 1.0;

    double s = 0.0;
    double sx = 0.0;
    double sy = 0.0;
    double sxx = 0.0;
    double syy = 0.0;
    double sxy = 0.0;

    for (int m = 1; m <= n; ++m) {
        const double w = 1.0 / (static_cast<double>(m) * weightSum);
        const double k = k0 * static_cast<double>(m);
        // Фазы фиксированы, а не случайны: расчёт воспроизводим без seed.
        const double phase = 0.73 * static_cast<double>(m) * static_cast<double>(m);
        // Середины равных секторов внутри ±spread: пара симметрична,
        // поэтому взвешенное среднее направление в точности θ.
        const double delta =
            spread * (2.0 * static_cast<double>(m) - 1.0) / (2.0 * static_cast<double>(n));

        for (int sign = -1; sign <= 1; sign += 2) {
            const double a = theta + static_cast<double>(sign) * delta;
            const double ca = std::cos(a);
            const double sa = std::sin(a);
            const double arg = k * (x * ca + y * sa) + phase;
            const double sn = std::sin(arg);
            const double cs = std::cos(arg);
            const double w2 = 0.5 * w;

            s += w2 * sn;
            sx += w2 * k * ca * cs;
            sy += w2 * k * sa * cs;
            sxx -= w2 * k * k * ca * ca * sn;
            syy -= w2 * k * k * sa * sa * sn;
            sxy -= w2 * k * k * ca * sa * sn;
        }
    }

    TerrainSample out;
    const double half = 0.5 * amplitude;
    out.h = half * (1.0 + s);
    out.hx = half * sx;
    out.hy = half * sy;
    out.hxx = half * sxx;
    out.hyy = half * syy;
    out.hxy = half * sxy;
    return out;
}

struct Profile1D {
    double h = 0.0;
    double dh = 0.0; // dh/dd, d ≥ 0
};

// Трапеция с круговыми скруглениями радиуса R у вершины и подошвы.
// A — высота, t — полуширина плоской вершины, b — полуширина основания.
// Вне [0, b] профиль нулевой. Дуги окружности радиуса R касаются грани и
// плоской части, поэтому первые производные непрерывны (C¹), а максимальный
// наклон не превышает наклона грани A/(b − t) — в отличие от кубического
// перехода, который давал бы перегиб до 4/3.
Profile1D roundedTrapezoid(double d, double A, double t, double b, double R)
{
    Profile1D out;
    const double run = b - t;

    // Отвесная стенка (t = b): дуга в поле высот невозможна, делаем C¹-
    // переход шириной R на верхней кромке.
    if (run <= 1.0e-9) {
        if (R <= 1.0e-9 || b <= 1.0e-9) {
            out.h = (d < b) ? A : 0.0;
            return out;
        }
        const double r = std::min(R, 0.95 * b);
        if (d <= b - r) {
            out.h = A;
            return out;
        }
        if (d >= b)
            return out;
        const double z = (d - (b - r)) / r;
        const double step = z * z * (3.0 - 2.0 * z);
        out.h = A * (1.0 - step);
        out.dh = -A * 6.0 * z * (1.0 - z) / r;
        return out;
    }

    const double k = A / run;
    const double theta = std::atan(k);
    const double tanHalf = std::tan(0.5 * theta);
    const double cosT = std::cos(theta);
    const double sinT = std::sin(theta);

    // Радиус ограничен, чтобы дуги вершины и подошвы не перекрывались
    // (2·r·tan(θ/2)·cos θ ≤ run для плоской вершины; r·(sin θ +
    // tan(θ/2)·cos θ) ≤ b для острия), не выходили за высоту и чтобы
    // остриё не опустилось ниже нуля.
    double r = R;
    r = std::min(r, 0.98 * run / (2.0 * tanHalf * cosT + 1.0e-12));
    r = std::min(r, 0.98 * b / (sinT + tanHalf * cosT + 1.0e-12));
    r = std::min(r, 0.98 * A);
    if (cosT < 1.0 - 1.0e-9)
        r = std::min(r, 0.95 * A * cosT / (1.0 - cosT));
    if (r <= 1.0e-9) {
        if (d <= t) {
            out.h = A;
        } else if (d < b) {
            out.h = A * (b - d) / run;
            out.dh = -k;
        }
        return out;
    }

    // Верхняя кромка. Если плоская вершина уже скругления (t < r·tan(θ/2)),
    // две дуги сливаются в одну с центром на оси симметрии (d = 0). Такая
    // дуга касается склона h(d) = A − k(d − t), поэтому её центр стоит на
    // topH = A + k·t − r/cos θ: расстояние до склона, измеренное по нормали,
    // равно ровно r. Без слагаемого k·t высота на стыке со склоном
    // скачком менялась бы на k·t (при t = 0 оно исчезает, поэтому ошибка
    // проявлялась только при 0 < t < r·tan(θ/2)).
    double dTopFlat = 0.0;
    double dTopSlope = 0.0;
    double topC = 0.0;
    double topH = 0.0;
    if (t < r * tanHalf) {
        dTopFlat = 0.0;
        // Нормаль к склону наклонена на θ к вертикали: точка касания
        // отстоит от центра по горизонтали на r·sin θ.
        dTopSlope = r * sinT;
        topC = 0.0;
        topH = A + k * t - r / cosT;
    } else {
        // Касание горизонтали и склона: центр отстоит от угла (t, A) на
        // r·tan(θ/2) влево, а проекция точки касания склона на горизонталь
        // равна r·tan(θ/2)·cos θ = r·sin θ − r·tan(θ/2).
        dTopFlat = t - r * tanHalf;
        dTopSlope = t + r * tanHalf * cosT;
        topC = dTopFlat;
        topH = A - r;
    }

    // Нижняя кромка: дуга касается склона и земли.
    const double dBaseSlope = b - r * tanHalf * cosT;
    const double dBaseGround = b + r * tanHalf;

    if (d < dTopFlat) {
        out.h = A;
        return out;
    }
    if (d <= dTopSlope) {
        const double dd = d - topC;
        const double q = std::max(r * r - dd * dd, 0.0);
        out.h = topH + std::sqrt(q);
        out.dh = -dd / std::max(std::sqrt(q), 1.0e-12);
        return out;
    }
    if (d < dBaseSlope) {
        out.h = A * (b - d) / run;
        out.dh = -k;
        return out;
    }
    if (d <= dBaseGround) {
        const double dd = d - dBaseGround;
        const double q = std::max(r * r - dd * dd, 0.0);
        out.h = r - std::sqrt(q);
        out.dh = dd / std::max(std::sqrt(q), 1.0e-12);
        return out;
    }
    return out;
}

// C¹-гладкий максимум с полосой шириной w. Вне полосы |a−b| ≥ w совпадает с
// max; внутри приподнят не более чем на w/4. Для пирамиды h убывает с ростом
// u = max(ux, uy), поэтому подъём u как раз скругляет выпуклое ребро.
// da, db — частные производные результата по a и b.
double smoothMax(double a, double b, double w, double* da, double* db)
{
    constexpr double kEps = 1.0e-12;
    w = std::max(w, kEps);
    const double delta = a - b;
    const double ad = std::abs(delta);
    if (ad >= w) {
        if (da)
            *da = (a >= b) ? 1.0 : 0.0;
        if (db)
            *db = (b >= a) ? 1.0 : 0.0;
        return std::max(a, b);
    }
    // G(u) = w/2 + u²/(2w); max ≈ (a+b)/2 + G/2.
    const double G = 0.5 * w + ad * ad / (2.0 * w);
    const double Gp = ad / w;
    const double s = (delta >= 0.0) ? 1.0 : -1.0;
    if (da)
        *da = 0.5 + 0.5 * Gp * s;
    if (db)
        *db = 0.5 - 0.5 * Gp * s;
    return 0.5 * (a + b) + 0.5 * G;
}

// C¹-гладкое |v| с шириной w: вне полосы |v| ≥ w совпадает с |v| (грани
// пирамиды не сдвигаются), в нуле равно w/2. Нужно для острия пирамиды:
// max(|x|,|y|) без этого имеет излом в центре, и hx меняет знак скачком.
double softAbs(double v, double w)
{
    const double a = std::abs(v);
    if (w <= 1.0e-12 || a >= w)
        return a;
    return a * a / (2.0 * w) + 0.5 * w;
}

double softAbsDeriv(double v, double w)
{
    if (w <= 1.0e-12)
        return (v > 0.0) ? 1.0 : (v < 0.0 ? -1.0 : 0.0);
    const double a = std::abs(v);
    if (a >= w)
        return (v > 0.0) ? 1.0 : (v < 0.0 ? -1.0 : 0.0);
    return v / w;
}

// Клин: трапеция, ось которой повёрнута на угол θ к оси X (θ = 0 — вдоль
// трассы, 90° — поперёк). В поперечном к оси направлении:
// |u| ≤ t — плоская вершина на высоте A, t < |u| < b — линейные склоны до
// нуля. При t = 0 — остриё (треугольник), при t = b — прямоугольный уступ.
// roundRadius > 0 скругляет кромки: у вершины и подошвы появляются C¹-
// переходы шириной R по u.
TerrainSample wedge(double amplitude, double x, double y, double cx, double cy, double topHalf,
                    double baseHalf, double angleDeg, double roundRadius)
{
    const double b = std::max(baseHalf, 0.0);
    const double t = std::clamp(topHalf, 0.0, b);
    const double a = angleDeg * kPi / 180.0;
    const double c = std::cos(a);
    const double s = std::sin(a);
    // u — расстояние по нормали к оси клина; ось идёт под углом θ к X.
    const double u = (y - cy) * c - (x - cx) * s;
    const double d = std::abs(u);
    const double sign = (u > 0.0) ? 1.0 : (u < 0.0 ? -1.0 : 0.0);

    // Профиль по нормали к оси: трапеция с круговыми скруглениями радиуса R.
    const Profile1D p = roundedTrapezoid(d, amplitude, t, b, roundRadius);

    TerrainSample out;
    out.h = p.h;
    // dh/dd → dh/dx, dh/dy по нормали (−sin θ, cos θ) с учётом знака u.
    out.hx = p.dh * (-sign * s);
    out.hy = p.dh * (sign * c);
    return out;
}

// Пирамида: прямоугольное основание 2·bx × 2·by с вершиной в центре.
// u = max(|x − cx|/bx, |y − cy|/by). При topFraction = t на площадке
// u ≤ t высота равна A, дальше линейно спадает до нуля на основании:
// h = A·min(1, max(0, (1 − u)/(1 − t))). Грани плоские: наклон постоянен на каждой
// грани и равен A/(bx·(1−t)) или A/(by·(1−t)), на рёбрах — излом. Вне
// основания высота и наклон нулевые; t = 0 — острая пирамида.
// roundRadius > 0 скругляет рёбра (smoothMax по u) и профиль вдоль грани
// (круговые дуги радиуса R); поверхность становится C¹-гладкой.
TerrainSample pyramid(double amplitude, double x, double y, double cx, double cy, double bx,
                      double by, double topFraction, double roundRadius)
{
    const double bxv = std::max(bx, 1e-9);
    const double byv = std::max(by, 1e-9);
    const double t = std::clamp(topFraction, 0.0, 0.95);
    const double ux = std::abs(x - cx) / bxv;
    const double uy = std::abs(y - cy) / byv;
    const double run = 1.0 - t;
    const double sx = (x > cx) ? 1.0 : (x < cx ? -1.0 : 0.0);
    const double sy = (y > cy) ? 1.0 : (y < cy ? -1.0 : 0.0);

    TerrainSample out;
    if (roundRadius <= 1.0e-9) {
        const double u = std::max(ux, uy);
        if (u >= 1.0)
            return out;
        if (u <= t) {
            out.h = amplitude;
            return out;
        }
        if (ux >= uy) {
            out.h = amplitude * (1.0 - ux) / run;
            out.hx = -amplitude / (bxv * run) * sx;
        } else {
            out.h = amplitude * (1.0 - uy) / run;
            out.hy = -amplitude / (byv * run) * sy;
        }
        return out;
    }

    // Скругляем и сами оси: max(|x|,|y|) в центре имеет излом, из-за
    // которого hx менял бы знак скачком. softAbs равно |x| вне радиуса,
    // поэтому грани не сдвигаются.
    const double ax = softAbs(x - cx, roundRadius);
    const double ay = softAbs(y - cy, roundRadius);
    const double usx = ax / bxv;
    const double usy = ay / byv;

    // Ширина скругления рёбер в нормированных u. За характерный размер
    // берём среднее полуразмеров основания: при bx ≈ by радиус R
    // соответствует ширине перехода R в метрах.
    const double scale = 0.5 * (bxv + byv);
    const double wu = std::min(roundRadius / scale, 0.45);

    double du_da = 0.0;
    double du_db = 0.0;
    const double u = smoothMax(usx, usy, wu, &du_da, &du_db);

    // Профиль вдоль нормали к грани: трапеция в u с круговыми
    // скруглениями; радиус R переводится в единицы u делением на scale.
    const Profile1D p = roundedTrapezoid(u, amplitude, t, 1.0, roundRadius / scale);

    const double dux_dx = softAbsDeriv(x - cx, roundRadius) / bxv;
    const double duy_dy = softAbsDeriv(y - cy, roundRadius) / byv;
    out.h = p.h;
    out.hx = p.dh * du_da * dux_dx;
    out.hy = p.dh * du_db * duy_dy;
    return out;
}

// Билинейная интерполяция по загруженной сетке высот. За пределами сетки
// высота и наклон продолжаются постоянными (крайние узлы), чтобы трасса и
// окно Y, которые могут быть чуть шире файла, не обрывались. Производные
// внутри ячейки постоянны — это согласовано с линейной интерполяцией h.
TerrainSample heightFieldSample(const HeightField& f, double x, double y)
{
    TerrainSample out;
    if (f.nx <= 0 || f.ny <= 0 ||
        f.h.size() < static_cast<size_t>(f.nx) * static_cast<size_t>(f.ny))
        return out;

    const int nx = f.nx;
    const int ny = f.ny;

    double gx = (f.dx > 0.0) ? (x - f.x0) / f.dx : 0.0;
    double gy = (f.dy > 0.0) ? (y - f.y0) / f.dy : 0.0;
    const bool insideX = f.dx > 0.0 && gx >= 0.0 && gx <= static_cast<double>(nx - 1);
    const bool insideY = f.dy > 0.0 && gy >= 0.0 && gy <= static_cast<double>(ny - 1);
    gx = std::clamp(gx, 0.0, static_cast<double>(nx - 1));
    gy = std::clamp(gy, 0.0, static_cast<double>(ny - 1));

    int i0 = static_cast<int>(std::floor(gx));
    int j0 = static_cast<int>(std::floor(gy));
    i0 = std::clamp(i0, 0, nx - 1);
    j0 = std::clamp(j0, 0, ny - 1);
    const int i1 = std::min(i0 + 1, nx - 1);
    const int j1 = std::min(j0 + 1, ny - 1);
    // За пределами сетки высота постоянна, поэтому и наклон там нулевой.
    const double tx = (insideX && i1 > i0) ? (gx - i0) : 0.0;
    const double ty = (insideY && j1 > j0) ? (gy - j0) : 0.0;

    auto at = [&](int i, int j) {
        return f.h[static_cast<size_t>(j) * static_cast<size_t>(nx) + static_cast<size_t>(i)];
    };

    const double h00 = at(i0, j0);
    const double h10 = at(i1, j0);
    const double h01 = at(i0, j1);
    const double h11 = at(i1, j1);

    out.h = (1.0 - tx) * (1.0 - ty) * h00 + tx * (1.0 - ty) * h10 + (1.0 - tx) * ty * h01 +
            tx * ty * h11;
    if (insideX && i1 > i0)
        out.hx = ((1.0 - ty) * (h10 - h00) + ty * (h11 - h01)) / f.dx;
    if (insideY && j1 > j0)
        out.hy = ((1.0 - tx) * (h01 - h00) + tx * (h11 - h10)) / f.dy;
    return out;
}

} // namespace

TerrainSample samplePyramidSurface(double amplitude, double x, double y, double cx, double cy,
                                   double bx, double by, double topFraction, double roundRadius)
{
    return pyramid(amplitude, x, y, cx, cy, bx, by, topFraction, roundRadius);
}

TerrainSample sampleTerrain(const TerrainConfig& cfg, double x, double y)
{
    switch (cfg.kind) {
    case TerrainKind::Flat:
        return {};

    case TerrainKind::Sinusoid:
        return sinusoid(cfg.amplitude, cfg.period, y, 0.0);

    case TerrainKind::GaussianHill: {
        const double w = std::max(cfg.hillWidth, 1e-9);
        const double t = (y - cfg.hillCenterY) / w;
        const double e = std::exp(-t * t);

        TerrainSample out;
        out.h = cfg.amplitude * e;
        out.hy = -2.0 * t / w * out.h;
        out.hyy = (4.0 * t * t / (w * w) - 2.0 / (w * w)) * out.h;
        return out;
    }

    case TerrainKind::Rough: {
        const int modes = std::clamp(cfg.roughModes, 1, 12);

        // Веса гармоник зависят только от (modes, roughness), а sampleTerrain
        // вызывается на каждую точку сетки. Кэшируем их в thread_local:
        // решатель зовёт функцию из нескольких потоков.
        static thread_local int cachedModes = -1;
        static thread_local double cachedRoughness = 0.0;
        static thread_local std::array<double, 12> cachedWeights{};
        static thread_local double cachedWeightSum = 0.0;
        if (cachedModes != modes || cachedRoughness != cfg.roughness) {
            cachedWeightSum = 0.0;
            for (int m = 1; m <= modes; ++m) {
                cachedWeights[static_cast<size_t>(m - 1)] =
                    std::pow(static_cast<double>(m), -cfg.roughness);
                cachedWeightSum += cachedWeights[static_cast<size_t>(m - 1)];
            }
            if (cachedWeightSum <= 0.0)
                cachedWeightSum = 1.0;
            cachedModes = modes;
            cachedRoughness = cfg.roughness;
        }

        TerrainSample out;
        for (int m = 1; m <= modes; ++m) {
            const double weight = cachedWeights[static_cast<size_t>(m - 1)] / cachedWeightSum;
            const double amp = cfg.amplitude * weight;
            const double period = std::max(cfg.period / static_cast<double>(m), 1e-6);
            const double phase = 0.73 * m * m;

            const TerrainSample s = sinusoid(amp, period, y, phase);
            out.h += s.h;
            out.hy += s.hy;
            out.hyy += s.hyy;
        }
        return out;
    }

    case TerrainKind::Sea:
        return sea(cfg.amplitude, cfg.period, cfg.seaDirectionDeg, cfg.seaSpreadDeg, cfg.seaModes,
                   x, y);

    case TerrainKind::Wedge:
        return wedge(cfg.amplitude, x, y, cfg.hillCenterX, cfg.hillCenterY, cfg.wedgeTopHalf,
                     cfg.wedgeBaseHalf, cfg.wedgeAngleDeg, cfg.roundRadius);

    case TerrainKind::GaussianBump:
        return gaussianBump(cfg.amplitude, x, y, cfg.hillCenterX, cfg.hillCenterY, cfg.hillWidthX,
                            cfg.hillWidth);

    case TerrainKind::Pyramid:
        return pyramid(cfg.amplitude, x, y, cfg.hillCenterX, cfg.hillCenterY, cfg.hillWidthX,
                       cfg.hillWidth, cfg.pyramidTopFraction, cfg.roundRadius);

    case TerrainKind::RidgeAngle:
        return ridgeAngle(cfg.amplitude, x, y, cfg.hillCenterX, cfg.hillCenterY, cfg.hillWidth,
                          cfg.ridgeAngleDeg);

    case TerrainKind::Sinusoid2D:
        return sinusoid2d(cfg.amplitude, cfg.periodX, cfg.period, x, y, cfg.phaseXDeg * kPi / 180.0,
                          cfg.phaseYDeg * kPi / 180.0);

    case TerrainKind::Plane: {
        TerrainSample out;
        out.h = cfg.amplitude + cfg.slopeX * x + cfg.slopeY * y;
        out.hx = cfg.slopeX;
        out.hy = cfg.slopeY;
        return out;
    }

    case TerrainKind::HeightFile:
        return cfg.heightField ? heightFieldSample(*cfg.heightField, x, y) : TerrainSample{};
    }

    return {};
}

} // namespace pwe
