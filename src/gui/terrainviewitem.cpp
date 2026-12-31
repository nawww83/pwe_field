#include "terrainviewitem.h"

#include "colormap.hpp"
#include "object.hpp"
#include "terrain.hpp"
#include "terrainfile.h"
#include "terrainparams.h"

#include <QFont>
#include <QFontMetricsF>
#include <QMouseEvent>
#include <QPainter>
#include <QPolygonF>
#include <QWheelEvent>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace {

const QColor kBg(16, 18, 22);
const QColor kPanel(26, 29, 34);
const QColor kBorder(58, 64, 74);
const QColor kText(230, 232, 236);
const QColor kTextDim(154, 163, 175);
const QColor kGrid(255, 255, 255, 26);

constexpr int kCols = 120;
constexpr int kRows = 64;
constexpr double kPi = 3.14159265358979323846;

using Projected = terrainview::Projected;

// Точка в плане (физические координаты x, y, м).
struct PlanPoint {
    double x = 0.0;
    double y = 0.0;
};

// Попадает ли точка (x, y) в проекцию (пятно) объекта на горизонтальную
// плоскость. Для параллелепипеда, МКД и тоннеля берегутся собственные оси
// с учётом поворота; для сферы — круг радиуса radius.
bool footprintContains(const pwe::ObjectGeometry& g, double x, double y)
{
    if (!g.enabled)
        return false;
    if (g.shape == pwe::ObjectShape::Sphere) {
        const double dx = x - g.centerX;
        const double dy = y - g.centerY;
        return dx * dx + dy * dy <= g.radius * g.radius;
    }
    const double du = x - g.centerX;
    const double dv = y - g.centerY;
    const double u = g.cosYaw * du + g.sinYaw * dv;
    const double v = -g.sinYaw * du + g.cosYaw * dv;
    return std::abs(u) <= g.halfX && std::abs(v) <= g.halfY;
}

// Внешний контур пятна объекта в плане (против часовой стрелки). Для тоннеля
// это габарит наружной оболочки, а не внутренний просвет.
std::vector<PlanPoint> footprintPolygon(const pwe::ObjectGeometry& g)
{
    std::vector<PlanPoint> points;
    if (!g.enabled)
        return points;
    if (g.shape == pwe::ObjectShape::Sphere) {
        if (!(g.radius > 0.0))
            return points;
        constexpr int kSegments = 72;
        points.reserve(kSegments);
        for (int i = 0; i < kSegments; ++i) {
            const double angle = 2.0 * kPi * static_cast<double>(i) / kSegments;
            points.push_back(PlanPoint{g.centerX + g.radius * std::cos(angle),
                                       g.centerY + g.radius * std::sin(angle)});
        }
        return points;
    }
    if (!(g.halfX > 0.0) && !(g.halfY > 0.0))
        return points;
    const double local[4][2] = {
        {-g.halfX, -g.halfY}, {g.halfX, -g.halfY}, {g.halfX, g.halfY}, {-g.halfX, g.halfY}};
    points.reserve(4);
    for (const auto& corner : local) {
        points.push_back(PlanPoint{g.centerX + g.cosYaw * corner[0] - g.sinYaw * corner[1],
                                   g.centerY + g.sinYaw * corner[0] + g.cosYaw * corner[1]});
    }
    return points;
}

// Отсечение выпуклого многоугольника прямоугольником области рельефа
// (алгоритм Сазерленда–Ходжмана). Без него объект у края трассы рисовал бы
// проекцию за пределами показанной поверхности.
std::vector<PlanPoint> clipPlanPolygon(const std::vector<PlanPoint>& polygon, double xMin,
                                       double xMax, double yMin, double yMax)
{
    std::vector<PlanPoint> out = polygon;
    auto clipEdge = [](const std::vector<PlanPoint>& in, auto inside, auto intersect) {
        std::vector<PlanPoint> result;
        if (in.empty())
            return result;
        result.reserve(in.size() + 1);
        PlanPoint prev = in.back();
        bool prevInside = inside(prev);
        for (const PlanPoint& curr : in) {
            const bool currInside = inside(curr);
            if (currInside) {
                if (!prevInside)
                    result.push_back(intersect(prev, curr));
                result.push_back(curr);
            } else if (prevInside) {
                result.push_back(intersect(prev, curr));
            }
            prev = curr;
            prevInside = currInside;
        }
        return result;
    };
    auto atX = [](double x) {
        return [x](const PlanPoint& a, const PlanPoint& b) {
            const double t = (x - a.x) / (b.x - a.x);
            return PlanPoint{x, a.y + (b.y - a.y) * t};
        };
    };
    auto atY = [](double y) {
        return [y](const PlanPoint& a, const PlanPoint& b) {
            const double t = (y - a.y) / (b.y - a.y);
            return PlanPoint{a.x + (b.x - a.x) * t, y};
        };
    };
    out = clipEdge(
        out, [xMin](const PlanPoint& p) { return p.x >= xMin; }, atX(xMin));
    out = clipEdge(
        out, [xMax](const PlanPoint& p) { return p.x <= xMax; }, atX(xMax));
    out = clipEdge(
        out, [yMin](const PlanPoint& p) { return p.y >= yMin; }, atY(yMin));
    out = clipEdge(
        out, [yMax](const PlanPoint& p) { return p.y <= yMax; }, atY(yMax));
    return out;
}

// Разбиение замкнутой границы на короткие отрезки, чтобы линия на экране
// повторяла рельеф h(x, y), а не была хордой между углами объекта.
std::vector<PlanPoint> resampleClosedBoundary(const std::vector<PlanPoint>& polygon, double maxStep)
{
    std::vector<PlanPoint> out;
    if (polygon.size() < 2)
        return out;
    const double step = std::max(maxStep, 1.0e-6);
    for (size_t i = 0; i < polygon.size(); ++i) {
        const PlanPoint& a = polygon[i];
        const PlanPoint& b = polygon[(i + 1) % polygon.size()];
        const double dx = b.x - a.x;
        const double dy = b.y - a.y;
        const double length = std::sqrt(dx * dx + dy * dy);
        const int segments = std::clamp(static_cast<int>(std::ceil(length / step)), 1, 256);
        for (int k = 0; k < segments; ++k) {
            const double t = static_cast<double>(k) / segments;
            out.push_back(PlanPoint{a.x + dx * t, a.y + dy * t});
        }
    }
    return out;
}

QColor footprintTint(const pwe::ObjectGeometry& g)
{
    return g.opaque ? QColor(214, 221, 238) : QColor(94, 218, 242);
}

QColor footprintLineColor(const pwe::ObjectGeometry& g)
{
    return g.opaque ? QColor(232, 237, 248) : QColor(126, 238, 255);
}

} // namespace

TerrainViewItem::TerrainViewItem(QQuickItem* parent)
    : QQuickPaintedItem(parent)
{
    setAntialiasing(true);
    setOpaquePainting(true);
    setAcceptedMouseButtons(Qt::LeftButton);
    setAcceptHoverEvents(false);
}

void TerrainViewItem::setParams(const QVariantMap& p)
{
    if (m_params == p)
        return;
    m_params = p;
    update();
    emit paramsChanged();
}

void TerrainViewItem::setEqualPlanScale(bool on)
{
    if (m_equalPlanScale == on)
        return;
    m_equalPlanScale = on;
    update();
    emit equalPlanScaleChanged();
}

void TerrainViewItem::setProgressX(double x)
{
    if (!std::isfinite(x))
        x = -1.0;
    if (std::abs(m_progressX - x) < 1.0e-9)
        return;
    m_progressX = x;
    update();
    emit progressXChanged();
}

bool TerrainViewItem::attachHeightField(pwe::TerrainConfig& cfg, double xMax, double ySpan,
                                        double y0)
{
    const QString path = terrainparams::text(m_params, "terrainFile", QString());
    const int revision = terrainparams::integer(m_params, "terrainFileRevision", 0);

    // Файл перечитывается только при смене пути или по кнопке «Перечитать».
    // Растяжение на новую область — это правка dx/dy, а не чтение файла:
    // иначе перетаскивание «Дальности» заставляло бы разбирать DEM заново.
    if (path != m_heightFilePath || revision != m_heightFileRevision) {
        m_heightFilePath = path;
        m_heightFileRevision = revision;

        const terrainfile::Result loaded = terrainfile::load(path, xMax, ySpan, 4000000, y0);
        if (loaded.ok) {
            m_heightField = loaded.field;
            m_heightFileFormat = loaded.format;
            m_heightFileError.clear();
        } else {
            m_heightField.reset();
            m_heightFileFormat.clear();
            m_heightFileError = loaded.error;
        }
    }

    if (m_heightField && m_heightField->nx > 0 && m_heightField->ny > 0) {
        m_heightField->x0 = 0.0;
        m_heightField->y0 = y0;
        m_heightField->dx =
            (m_heightField->nx > 1) ? std::max(xMax, 1.0e-6) / (m_heightField->nx - 1) : 1.0;
        m_heightField->dy =
            (m_heightField->ny > 1) ? std::max(ySpan, 1.0e-6) / (m_heightField->ny - 1) : 1.0;
    }

    cfg.heightField = m_heightField;
    return static_cast<bool>(m_heightField);
}

void TerrainViewItem::drawHeightFileError(QPainter* painter) const
{
    QFont title = painter->font();
    title.setPointSizeF(11.0);
    title.setBold(true);
    painter->setFont(title);
    painter->setPen(kText);
    painter->drawText(QRectF(24.0, 34.0, width() - 48.0, 22.0), Qt::AlignLeft | Qt::AlignVCenter,
                      QStringLiteral("Поверхность из файла высот"));

    QFont body = painter->font();
    body.setPointSizeF(9.5);
    body.setBold(false);
    painter->setFont(body);

    const QString path = terrainparams::text(m_params, "terrainFile", QString());
    painter->setPen(kTextDim);
    painter->drawText(QRectF(24.0, 60.0, width() - 48.0, 20.0), Qt::AlignLeft | Qt::AlignVCenter,
                      path.isEmpty() ? QStringLiteral("файл не выбран") : path);

    painter->setPen(QColor(255, 138, 128));
    painter->drawText(QRectF(24.0, 88.0, width() - 48.0, height() - 120.0),
                      Qt::AlignLeft | Qt::TextWordWrap,
                      QStringLiteral("Не удалось прочитать файл: %1\n\n"
                                     "Поддерживаются ESRI ASCII Grid (.asc), "
                                     "матрица чисел и таблица с шапкой x,y,h. "
                                     "Выберите файл в разделе «Земная поверхность».")
                          .arg(m_heightFileError));
}

void TerrainViewItem::paint(QPainter* painter)
{
    painter->setRenderHint(QPainter::Antialiasing, true);
    painter->fillRect(boundingRect(), kBg);

    const double xMax = std::max(1.0, terrainparams::number(m_params, "xMax", 180.0));
    const int gridNy = std::max(2, terrainparams::integer(m_params, "ny", 256));
    const double dy = std::max(1.0e-3, terrainparams::number(m_params, "dy", 0.1));
    // Узлы решателя: y_j = (j - ny/2)·dy. Рисуем и выбираем рельеф ровно на
    // этом диапазоне, а не на ny·dy: иначе DEM растягивается на лишнюю ячейку.
    const double yMin = -0.5 * static_cast<double>(gridNy) * dy;
    const double ySpan = static_cast<double>(gridNy - 1) * dy;
    // Одинаковый масштаб в плане (X:Y): полуразмеры сцены по X и Y
    // пропорциональны физическим размерам области. Без 1:1 каждая ось
    // растянута на [-1, 1] независимо.
    const double planMax = std::max(xMax, ySpan);
    const double halfWorldX = m_equalPlanScale ? (xMax / planMax) : 1.0;
    const double halfWorldY = m_equalPlanScale ? (ySpan / planMax) : 1.0;
    // Физическая точка y = 0 в нормированных координатах вида.
    const double yAnt = halfWorldY * (2.0 * (-yMin) / ySpan - 1.0);

    pwe::TerrainConfig cfg = terrainparams::config(m_params);
    if (cfg.kind == pwe::TerrainKind::HeightFile && !attachHeightField(cfg, xMax, ySpan, yMin)) {
        drawHeightFileError(painter);
        return;
    }

    // Крупные объекты показываются по тем же параметрам, что уходят в расчёт.
    // Геометрия зависит только от рельефа и размеров; частота нужна лишь для
    // комплексной проницаемости, которую вид не рисует, но передаём настоящую.
    const double frequencyHz =
        std::max(1.0, terrainparams::number(m_params, "frequencyMHz", 1000.0)) * 1.0e6;
    std::vector<pwe::ObjectGeometry> objects;
    for (const pwe::ObjectConfig& objectCfg : terrainparams::objectConfigs(m_params)) {
        pwe::ObjectGeometry g = pwe::prepareObject(objectCfg, cfg, frequencyHz);
        if (g.enabled)
            objects.push_back(g);
    }
    const bool hasObjects = !objects.empty();

    // Источник поля: антенна стоит в начале трассы (x = 0, y = 0), её фазовый
    // центр — на высоте antennaHeight над поверхностью в этой точке.
    const double antennaHeight =
        std::max(0.0, terrainparams::number(m_params, "antennaHeight", 0.0));
    const double hAntBase = pwe::sampleTerrain(cfg, 0.0, 0.0).h;
    const double hAntTop = hAntBase + antennaHeight;

    // Высоты на сетке.
    std::vector<double> heights(static_cast<size_t>(kCols + 1) * (kRows + 1), 0.0);
    double hMin = 1.0e300;
    double hMax = -1.0e300;
    for (int i = 0; i <= kCols; ++i) {
        const double x = xMax * static_cast<double>(i) / kCols;
        for (int j = 0; j <= kRows; ++j) {
            const double y = yMin + ySpan * static_cast<double>(j) / kRows;
            const double h = pwe::sampleTerrain(cfg, x, y).h;
            heights[static_cast<size_t>(i) * (kRows + 1) + j] = h;
            hMin = std::min(hMin, h);
            hMax = std::max(hMax, h);
        }
    }
    // Плоский рельеф: разброс высот может быть не нулевым, а микроскопическим
    // (погрешность вычисления, 1e-15 м). Тогда множитель hRange/(hMax−hMin)
    // уходит в ~1e15 и красит почти плоскую поверхность в верхний цвет
    // палитры. Считаем плоским всё, что тоньше 1 мкм, но в подписи высот
    // показываем настоящий hMax.
    const double hColorRange = (hMax - hMin < 1.0e-6) ? 1.0 : (hMax - hMin);

    // Нормировка: X и Y — независимо (иначе при xMax = 180 м и полуширине
    // 12.8 м полоса слишком узкая), Z — с подъёмом, чтобы рельеф было видно.
    // Верх шкалы включает антенну и объект: иначе их высоту нельзя было бы
    // сравнить с неровностями поверхности — они рисовались бы в разных
    // масштабах.
    double zScaleMin = hMin;
    double zScaleMax = std::max(hMax, hAntTop);
    for (const pwe::ObjectGeometry& object : objects) {
        zScaleMin = std::min(zScaleMin, object.minZ);
        zScaleMax = std::max(zScaleMax, object.maxZ);
    }
    // 1 м — запас для совсем плоской поверхности: иначе масштаб в подписи
    // делился бы на ноль.
    const double hRange = std::max(zScaleMax - zScaleMin, 1.0);
    const double zSpan = 0.5;
    auto world = [&](int i, int j) {
        const double x = -halfWorldX + 2.0 * halfWorldX * static_cast<double>(i) / kCols;
        const double y = -halfWorldY + 2.0 * halfWorldY * static_cast<double>(j) / kRows;
        const double h = heights[static_cast<size_t>(i) * (kRows + 1) + j];
        const double z = (h - zScaleMin) / hRange * zSpan;
        return std::array<double, 3>{x, y, z};
    };
    // Физические (x, y, z) → те же нормированные координаты сцены, в которых
    // задана поверхность. Нужна для объекта, размеры которого заданы в метрах.
    auto worldFromPhysical = [&](double px, double py, double pz) {
        const double x = -halfWorldX + 2.0 * halfWorldX * (px / xMax);
        const double y = -halfWorldY + 2.0 * halfWorldY * ((py - yMin) / ySpan);
        const double z = (pz - zScaleMin) / hRange * zSpan;
        return std::array<double, 3>{x, y, z};
    };
    const double zAntBase = (hAntBase - zScaleMin) / hRange * zSpan;
    const double zAntTop = (hAntTop - zScaleMin) / hRange * zSpan;

    // Общая с картой поля ориентация: взгляд от антенны, +Y справа.
    auto project = [&](double x, double y, double z) {
        return terrainview::project(m_yaw, m_pitch, x, y, z);
    };

    // Границы проекции (по углам основания и по рельефу).
    double minX = 1.0e300, maxX = -1.0e300, minY = 1.0e300, maxY = -1.0e300;
    for (int i = 0; i <= kCols; ++i) {
        for (int j = 0; j <= kRows; ++j) {
            const auto w = world(i, j);
            const Projected p = project(w[0], w[1], w[2]);
            minX = std::min(minX, p.sx);
            maxX = std::max(maxX, p.sx);
            minY = std::min(minY, p.sy);
            maxY = std::max(maxY, p.sy);
        }
    }
    // Антенна может выступать над самым высоким участком рельефа — её тоже
    // включаем в габариты, чтобы маркер и подпись не обрезались.
    for (const double z : {zAntBase, zAntTop}) {
        const Projected p = project(-halfWorldX, yAnt, z);
        minX = std::min(minX, p.sx);
        maxX = std::max(maxX, p.sx);
        minY = std::min(minY, p.sy);
        maxY = std::max(maxY, p.sy);
    }
    // Объекты могут выступать за рельеф по высоте или стоять у края трассы —
    // их габариты тоже входят в кадр.
    for (const pwe::ObjectGeometry& object : objects) {
        for (const double px : {object.minX, object.maxX}) {
            for (const double py : {object.minY, object.maxY}) {
                for (const double pz : {object.minZ, object.maxZ}) {
                    const auto w = worldFromPhysical(px, py, pz);
                    const Projected p = project(w[0], w[1], w[2]);
                    minX = std::min(minX, p.sx);
                    maxX = std::max(maxX, p.sx);
                    minY = std::min(minY, p.sy);
                    maxY = std::max(maxY, p.sy);
                }
            }
        }
    }

    const double margin = 64.0;
    const double availW = std::max(40.0, width() - 2.0 * margin);
    const double availH = std::max(40.0, height() - 2.0 * margin);
    const double scale =
        std::min(availW / std::max(maxX - minX, 1.0e-6), availH / std::max(maxY - minY, 1.0e-6)) *
        0.92 * m_zoom;
    const double cx = width() * 0.5 - 0.5 * (minX + maxX) * scale;
    const double cy = height() * 0.5 + 0.5 * (minY + maxY) * scale;

    auto toScreen = [&](const Projected& p) {
        return QPointF(cx + p.sx * scale, cy - p.sy * scale);
    };

    // Свет: сверху-слева-спереди.
    double lx = -0.35, ly = -0.45, lz = 0.82;
    const double ln = std::sqrt(lx * lx + ly * ly + lz * lz);
    lx /= ln;
    ly /= ln;
    lz /= ln;

    struct Cell {
        double depth;
        QPolygonF poly;
        QColor color;
    };
    std::vector<Cell> cells;
    cells.reserve(static_cast<size_t>(kCols) * kRows);

    for (int i = 0; i < kCols; ++i) {
        for (int j = 0; j < kRows; ++j) {
            const auto w00 = world(i, j);
            const auto w10 = world(i + 1, j);
            const auto w01 = world(i, j + 1);
            const auto w11 = world(i + 1, j + 1);

            // Нормаль по двум рёбрам (в тех же нормированных координатах).
            const double e1[3] = {w10[0] - w00[0], w10[1] - w00[1], w10[2] - w00[2]};
            const double e2[3] = {w01[0] - w00[0], w01[1] - w00[1], w01[2] - w00[2]};
            double nx = e1[1] * e2[2] - e1[2] * e2[1];
            double ny = e1[2] * e2[0] - e1[0] * e2[2];
            double nz = e1[0] * e2[1] - e1[1] * e2[0];
            const double nn = std::sqrt(nx * nx + ny * ny + nz * nz);
            if (nn > 0.0) {
                nx /= nn;
                ny /= nn;
                nz /= nn;
            }
            double diff = std::abs(nx * lx + ny * ly + nz * lz);
            const double shade = 0.50 + 0.50 * std::clamp(diff, 0.0, 1.0);

            const double hPhys = 0.25 * (heights[static_cast<size_t>(i) * (kRows + 1) + j] +
                                         heights[static_cast<size_t>(i + 1) * (kRows + 1) + j] +
                                         heights[static_cast<size_t>(i) * (kRows + 1) + j + 1] +
                                         heights[static_cast<size_t>(i + 1) * (kRows + 1) + j + 1]);
            // Цвет — по высоте самого рельефа (весь диапазон Turbo), а не по
            // общей шкале с антенной и объектом: иначе при высокой антенне
            // поверхность становилась бы почти одноцветной.
            const double t = std::clamp((hPhys - hMin) / hColorRange, 0.0, 1.0);
            const QRgb rgb = colormap::turboRgb(t);
            QColor col(qRed(rgb), qGreen(rgb), qBlue(rgb));
            col = QColor(static_cast<int>(col.red() * shade), static_cast<int>(col.green() * shade),
                         static_cast<int>(col.blue() * shade));

            // Проекция объектов на рельеф: ячейка в пределах пятна объекта
            // слегка подкрашивается его цветом. Граница пятна отдельно
            // рисуется контуром по поверхности h(x, y).
            const double xCell = xMax * (static_cast<double>(i) + 0.5) / static_cast<double>(kCols);
            const double yCell =
                yMin + ySpan * (static_cast<double>(j) + 0.5) / static_cast<double>(kRows);
            const pwe::ObjectGeometry* footprintOwner = nullptr;
            for (const pwe::ObjectGeometry& object : objects) {
                if (footprintContains(object, xCell, yCell))
                    footprintOwner = &object;
            }
            if (footprintOwner) {
                const QColor tint = footprintTint(*footprintOwner);
                constexpr double kMix = 0.34;
                col = QColor(static_cast<int>(col.red() * (1.0 - kMix) + tint.red() * kMix),
                             static_cast<int>(col.green() * (1.0 - kMix) + tint.green() * kMix),
                             static_cast<int>(col.blue() * (1.0 - kMix) + tint.blue() * kMix));
            }

            Cell cell;
            cell.depth =
                0.25 *
                (project(w00[0], w00[1], w00[2]).depth + project(w10[0], w10[1], w10[2]).depth +
                 project(w01[0], w01[1], w01[2]).depth + project(w11[0], w11[1], w11[2]).depth);
            cell.poly << toScreen(project(w00[0], w00[1], w00[2]))
                      << toScreen(project(w10[0], w10[1], w10[2]))
                      << toScreen(project(w11[0], w11[1], w11[2]))
                      << toScreen(project(w01[0], w01[1], w01[2]));
            cell.color = col;
            cells.push_back(cell);
        }
    }

    // Объекты: объёмные фигуры в той же сортировке по глубине, что и ячейки
    // рельефа, поэтому гребень перед зданием его честно перекрывает, а не
    // остаётся нарисованным поверх. Поверхности дробятся на небольшие
    // четырёхугольники: так лучше сортировка с крупными ячейками рельефа и
    // заметнее изгиб фундамента по рельефу.
    for (const pwe::ObjectGeometry& object : objects) {
        const QColor objectBase = object.opaque ? QColor(186, 194, 210) : QColor(82, 190, 214);

        auto addObjectQuadColor = [&](const std::array<double, 3>& p0,
                                      const std::array<double, 3>& p1,
                                      const std::array<double, 3>& p2,
                                      const std::array<double, 3>& p3, const QColor& base) {
            const auto w0 = worldFromPhysical(p0[0], p0[1], p0[2]);
            const auto w1 = worldFromPhysical(p1[0], p1[1], p1[2]);
            const auto w2 = worldFromPhysical(p2[0], p2[1], p2[2]);
            const auto w3 = worldFromPhysical(p3[0], p3[1], p3[2]);

            // Нормаль по диагоналям: у полюсов сферы пара вершин совпадает,
            // а диагонали всё равно задают плоскость лепестка.
            const double e1[3] = {w2[0] - w0[0], w2[1] - w0[1], w2[2] - w0[2]};
            const double e2[3] = {w3[0] - w1[0], w3[1] - w1[1], w3[2] - w1[2]};
            double nx = e1[1] * e2[2] - e1[2] * e2[1];
            double ny = e1[2] * e2[0] - e1[0] * e2[2];
            double nz = e1[0] * e2[1] - e1[1] * e2[0];
            const double nn = std::sqrt(nx * nx + ny * ny + nz * nz);
            if (nn > 1.0e-18) {
                nx /= nn;
                ny /= nn;
                nz /= nn;
            }
            const double diff = nn > 1.0e-18 ? std::abs(nx * lx + ny * ly + nz * lz) : 0.0;
            const double shade = 0.55 + 0.45 * std::clamp(diff, 0.0, 1.0);

            Cell cell;
            cell.depth =
                0.25 * (project(w0[0], w0[1], w0[2]).depth + project(w1[0], w1[1], w1[2]).depth +
                        project(w2[0], w2[1], w2[2]).depth + project(w3[0], w3[1], w3[2]).depth);
            cell.poly << toScreen(project(w0[0], w0[1], w0[2]))
                      << toScreen(project(w1[0], w1[1], w1[2]))
                      << toScreen(project(w2[0], w2[1], w2[2]))
                      << toScreen(project(w3[0], w3[1], w3[2]));
            cell.color =
                QColor(static_cast<int>(base.red() * shade), static_cast<int>(base.green() * shade),
                       static_cast<int>(base.blue() * shade));
            cells.push_back(cell);
        };
        auto addObjectQuad = [&](const std::array<double, 3>& p0, const std::array<double, 3>& p1,
                                 const std::array<double, 3>& p2, const std::array<double, 3>& p3) {
            addObjectQuadColor(p0, p1, p2, p3, objectBase);
        };

        if (object.shape == pwe::ObjectShape::Box || object.shape == pwe::ObjectShape::Tower) {
            const double hx = object.halfX;
            const double hy = object.halfY;
            const double topZ = object.zTop;
            auto boxPoint = [&](double u, double v, double z) {
                return std::array<double, 3>{object.centerX + object.cosYaw * u - object.sinYaw * v,
                                             object.centerY + object.sinYaw * u + object.cosYaw * v,
                                             z};
            };
            auto boxBottomAt = [&](double x, double y) {
                if (!object.terrainFoundation)
                    return object.zBase;
                return std::min(pwe::sampleTerrain(cfg, x, y).h + object.terrainGapM, topZ);
            };

            // Верхняя грань горизонтальна. На фундаменте по рельефу клетка
            // пропускается, если местная земля поднялась выше верха объекта.
            constexpr int kTopN = 12;
            for (int i = 0; i < kTopN; ++i) {
                const double u0 = -hx + 2.0 * hx * static_cast<double>(i) / kTopN;
                const double u1 = -hx + 2.0 * hx * static_cast<double>(i + 1) / kTopN;
                for (int j = 0; j < kTopN; ++j) {
                    const double v0 = -hy + 2.0 * hy * static_cast<double>(j) / kTopN;
                    const double v1 = -hy + 2.0 * hy * static_cast<double>(j + 1) / kTopN;
                    const auto p00 = boxPoint(u0, v0, topZ);
                    const auto p10 = boxPoint(u1, v0, topZ);
                    const auto p11 = boxPoint(u1, v1, topZ);
                    const auto p01 = boxPoint(u0, v1, topZ);
                    const double xc = 0.25 * (p00[0] + p10[0] + p11[0] + p01[0]);
                    const double yc = 0.25 * (p00[1] + p10[1] + p11[1] + p01[1]);
                    if (pwe::sampleTerrain(cfg, xc, yc).h > topZ)
                        continue;
                    addObjectQuad(p00, p10, p11, p01);
                }
            }

            // Боковые грани: низ либо горизонтален, либо повторяет рельеф
            // под каждой точкой стороны, верх всегда на topZ.
            auto addSide = [&](auto edgeAt) {
                constexpr int kSeg = 16;
                constexpr int kVert = 6;
                for (int k = 0; k < kSeg; ++k) {
                    const double s0 = static_cast<double>(k) / kSeg;
                    const double s1 = static_cast<double>(k + 1) / kSeg;
                    double u0 = 0.0, v0 = 0.0, u1 = 0.0, v1 = 0.0;
                    edgeAt(s0, u0, v0);
                    edgeAt(s1, u1, v1);
                    const auto q0 = boxPoint(u0, v0, 0.0);
                    const auto q1 = boxPoint(u1, v1, 0.0);
                    const double b0 = boxBottomAt(q0[0], q0[1]);
                    const double b1 = boxBottomAt(q1[0], q1[1]);
                    if (b0 >= topZ - 1.0e-9 && b1 >= topZ - 1.0e-9)
                        continue;
                    for (int l = 0; l < kVert; ++l) {
                        const double t0 = static_cast<double>(l) / kVert;
                        const double t1 = static_cast<double>(l + 1) / kVert;
                        const double z00 = b0 + (topZ - b0) * t0;
                        const double z01 = b0 + (topZ - b0) * t1;
                        const double z10 = b1 + (topZ - b1) * t0;
                        const double z11 = b1 + (topZ - b1) * t1;
                        addObjectQuad({q0[0], q0[1], z00}, {q1[0], q1[1], z10}, {q1[0], q1[1], z11},
                                      {q0[0], q0[1], z01});
                    }
                }
            };
            addSide([&](double s, double& u, double& v) {
                u = -hx + 2.0 * hx * s;
                v = hy;
            });
            addSide([&](double s, double& u, double& v) {
                u = -hx + 2.0 * hx * s;
                v = -hy;
            });
            addSide([&](double s, double& u, double& v) {
                u = hx;
                v = -hy + 2.0 * hy * s;
            });
            addSide([&](double s, double& u, double& v) {
                u = -hx;
                v = -hy + 2.0 * hy * s;
            });

            // Окна МКД: прямоугольники на наружных фасадах, слегка
            // вынесенные наружу, чтобы не спорить с гранью стены.
            if (object.shape == pwe::ObjectShape::Tower) {
                const QColor windowColor =
                    object.opaque ? QColor(145, 155, 175) : QColor(54, 122, 170);
                const double off = 0.04;
                for (const pwe::TowerWindowRect& w : pwe::towerWindows(object)) {
                    auto facadePoint = [&](double along, double z) {
                        if (w.facade == 0)
                            return boxPoint(-hx - off, along, z);
                        if (w.facade == 1)
                            return boxPoint(hx + off, along, z);
                        if (w.facade == 2)
                            return boxPoint(along, -hy - off, z);
                        return boxPoint(along, hy + off, z);
                    };
                    addObjectQuadColor(facadePoint(w.along0, w.z0), facadePoint(w.along1, w.z0),
                                       facadePoint(w.along1, w.z1), facadePoint(w.along0, w.z1),
                                       windowColor);
                }
            }
        } else if (object.shape == pwe::ObjectShape::Pyramid && object.halfX > 0.0 &&
                   object.halfY > 0.0 && object.zTop > object.zBase) {
            const double hx = object.halfX;
            const double hy = object.halfY;
            const double height = object.zTop - object.zBase;
            auto pyramidPoint = [&](double u, double v) {
                const double x = object.centerX + object.cosYaw * u - object.sinYaw * v;
                const double y = object.centerY + object.sinYaw * u + object.cosYaw * v;
                const double hRel =
                    pwe::samplePyramidSurface(height, u, v, 0.0, 0.0, hx, hy,
                                              object.pyramidTopFraction, object.roundRadius).h;
                return std::array<double, 3>{x, y, object.zBase + hRel};
            };
            // Поверхность пирамиды (со скруглением кромок) — квады по сетке
            // основания; у границы основания высота нулевая, поэтому боковые
            // грани замыкаются на землю.
            constexpr int kNU = 24;
            constexpr int kNV = 24;
            for (int i = 0; i < kNU; ++i) {
                const double u0 = -hx + 2.0 * hx * static_cast<double>(i) / kNU;
                const double u1 = -hx + 2.0 * hx * static_cast<double>(i + 1) / kNU;
                for (int j = 0; j < kNV; ++j) {
                    const double v0 = -hy + 2.0 * hy * static_cast<double>(j) / kNV;
                    const double v1 = -hy + 2.0 * hy * static_cast<double>(j + 1) / kNV;
                    addObjectQuad(pyramidPoint(u0, v0), pyramidPoint(u1, v0), pyramidPoint(u1, v1),
                                  pyramidPoint(u0, v1));
                }
            }
        } else if (object.shape == pwe::ObjectShape::Sphere && object.radius > 0.0) {
            constexpr int kLon = 28;
            constexpr int kLat = 14;
            const double r = object.radius;
            const double cz = object.zBase; // для сферы zBase — центр по Z
            auto spherePoint = [&](double lat, double lon) {
                const double cl = std::cos(lat);
                return std::array<double, 3>{object.centerX + r * cl * std::cos(lon),
                                             object.centerY + r * cl * std::sin(lon),
                                             cz + r * std::sin(lat)};
            };
            for (int ilat = 0; ilat < kLat; ++ilat) {
                const double lat0 = -0.5 * kPi + kPi * static_cast<double>(ilat) / kLat;
                const double lat1 = -0.5 * kPi + kPi * static_cast<double>(ilat + 1) / kLat;
                for (int ilon = 0; ilon < kLon; ++ilon) {
                    const double lon0 = 2.0 * kPi * static_cast<double>(ilon) / kLon;
                    const double lon1 = 2.0 * kPi * static_cast<double>(ilon + 1) / kLon;
                    addObjectQuad(spherePoint(lat0, lon0), spherePoint(lat0, lon1),
                                  spherePoint(lat1, lon1), spherePoint(lat1, lon0));
                }
            }
        } else if (object.shape == pwe::ObjectShape::Tunnel && object.tunnelLength > 0.0) {
            const double halfL = 0.5 * object.tunnelLength;
            const double aI = 0.5 * object.archWidth;
            const double aO = aI + object.wallThickness;
            const double hA = object.archHeight;
            const double hO = hA + object.wallThickness;
            const double wallHeight = object.tunnelHeight - hA;
            const double zSpring = object.zBase + wallHeight;

            // Координата w отсчитывается от пяты арки: свод (w >= 0) имеет
            // постоянную форму, а стены с фундаментом тянутся от местной
            // земли до неподвижной пяты.
            auto tunnelPoint = [&](double u, double v, double w) {
                const double x = object.centerX + object.cosYaw * u - object.sinYaw * v;
                const double y = object.centerY + object.sinYaw * u + object.cosYaw * v;
                return std::array<double, 3>{x, y, zSpring + w};
            };
            auto wallPoint = [&](double u, double v, double t) {
                const double x = object.centerX + object.cosYaw * u - object.sinYaw * v;
                const double y = object.centerY + object.sinYaw * u + object.cosYaw * v;
                double zBottom = object.zBase;
                if (object.terrainFoundation) {
                    zBottom =
                        std::min(pwe::sampleTerrain(cfg, x, y).h + object.terrainGapM, zSpring);
                }
                return std::array<double, 3>{x, y, zBottom + (zSpring - zBottom) * t};
            };

            constexpr int kLen = 8;
            constexpr int kArch = 24;
            constexpr int kWall = 4;

            // Клетка, целиком ушедшая под поднявшийся выше свода рельеф,
            // не рисуется. Частично пересечённые землёй клетки остаются:
            // иначе контур над склоном выглядел бы рваным.
            auto addTunnelQuad = [&](const std::array<double, 3>& p0,
                                     const std::array<double, 3>& p1,
                                     const std::array<double, 3>& p2,
                                     const std::array<double, 3>& p3) {
                if (object.terrainFoundation) {
                    const auto belowGround = [&](const std::array<double, 3>& p) {
                        return p[2] <
                               pwe::sampleTerrain(cfg, p[0], p[1]).h + object.terrainGapM - 1.0e-5;
                    };
                    if (belowGround(p0) && belowGround(p1) && belowGround(p2) && belowGround(p3))
                        return;
                }
                addObjectQuad(p0, p1, p2, p3);
            };

            // Наружная и внутренняя поверхности арочного свода.
            for (int outer = 0; outer < 2; ++outer) {
                const double A = outer ? aO : aI;
                const double B = outer ? hO : hA;
                for (int il = 0; il < kLen; ++il) {
                    const double u0 = -halfL + 2.0 * halfL * static_cast<double>(il) / kLen;
                    const double u1 = -halfL + 2.0 * halfL * static_cast<double>(il + 1) / kLen;
                    for (int it = 0; it < kArch; ++it) {
                        const double th0 = pwe::kPi * static_cast<double>(it) / kArch;
                        const double th1 = pwe::kPi * static_cast<double>(it + 1) / kArch;
                        const double v0 = A * std::cos(th0);
                        const double v1 = A * std::cos(th1);
                        const double w0 = B * std::sin(th0);
                        const double w1 = B * std::sin(th1);
                        addTunnelQuad(tunnelPoint(u0, v0, w0), tunnelPoint(u1, v0, w0),
                                      tunnelPoint(u1, v1, w1), tunnelPoint(u0, v1, w1));
                    }
                }
            }

            // Вертикальные стенки: наружные и внутренние, с двух сторон.
            for (int outer = 0; outer < 2; ++outer) {
                const double av = outer ? aO : aI;
                for (int side = -1; side <= 1; side += 2) {
                    const double v = side * av;
                    for (int il = 0; il < kLen; ++il) {
                        const double u0 = -halfL + 2.0 * halfL * static_cast<double>(il) / kLen;
                        const double u1 = -halfL + 2.0 * halfL * static_cast<double>(il + 1) / kLen;
                        for (int iw = 0; iw < kWall; ++iw) {
                            const double t0 = static_cast<double>(iw) / kWall;
                            const double t1 = static_cast<double>(iw + 1) / kWall;
                            addTunnelQuad(wallPoint(u0, v, t0), wallPoint(u1, v, t0),
                                          wallPoint(u1, v, t1), wallPoint(u0, v, t1));
                        }
                    }
                }
            }

            // Торцевые кольца оболочки на входе и выходе тоннеля.
            for (int end = -1; end <= 1; end += 2) {
                const double u = end * halfL;
                for (int it = 0; it < kArch; ++it) {
                    const double th0 = pwe::kPi * static_cast<double>(it) / kArch;
                    const double th1 = pwe::kPi * static_cast<double>(it + 1) / kArch;
                    const double vI0 = aI * std::cos(th0);
                    const double vI1 = aI * std::cos(th1);
                    const double wI0 = hA * std::sin(th0);
                    const double wI1 = hA * std::sin(th1);
                    const double vO0 = aO * std::cos(th0);
                    const double vO1 = aO * std::cos(th1);
                    const double wO0 = hO * std::sin(th0);
                    const double wO1 = hO * std::sin(th1);
                    addTunnelQuad(tunnelPoint(u, vI0, wI0), tunnelPoint(u, vO0, wO0),
                                  tunnelPoint(u, vO1, wO1), tunnelPoint(u, vI1, wI1));
                }
                for (int side = -1; side <= 1; side += 2) {
                    for (int iw = 0; iw < kWall; ++iw) {
                        const double t0 = static_cast<double>(iw) / kWall;
                        const double t1 = static_cast<double>(iw + 1) / kWall;
                        addTunnelQuad(wallPoint(u, side * aI, t0), wallPoint(u, side * aO, t0),
                                      wallPoint(u, side * aO, t1), wallPoint(u, side * aI, t1));
                    }
                }
            }
        }
    }

    std::sort(cells.begin(), cells.end(),
              [](const Cell& a, const Cell& b) { return a.depth < b.depth; });

    painter->setPen(Qt::NoPen);
    for (const Cell& c : cells) {
        painter->setBrush(c.color);
        painter->drawPolygon(c.poly);
    }

    // Рамка основания.
    painter->setBrush(Qt::NoBrush);
    painter->setPen(QPen(QColor(120, 130, 145, 160), 1.0));
    QPolygonF base;
    base << toScreen(project(-halfWorldX, -halfWorldY, 0.0))
         << toScreen(project(halfWorldX, -halfWorldY, 0.0))
         << toScreen(project(halfWorldX, halfWorldY, 0.0))
         << toScreen(project(-halfWorldX, halfWorldY, 0.0));
    painter->drawPolygon(base);

    // Контур проекции объектов на рельеф: точки контура пятна опускаются
    // вертикально на поверхность z = h(x, y), поэтому линия повторяет
    // неровности под объектом (и его фундаментом) и остаётся видна, даже
    // когда сам объём закрыт склоном или находится вне кадра по высоте.
    {
        const double cellStep = std::max(
            std::min(xMax / static_cast<double>(kCols), ySpan / static_cast<double>(kRows)),
            1.0e-6);
        const double yHigh = yMin + ySpan;
        for (const pwe::ObjectGeometry& object : objects) {
            std::vector<PlanPoint> polygon = footprintPolygon(object);
            polygon = clipPlanPolygon(polygon, 0.0, xMax, yMin, yHigh);
            const std::vector<PlanPoint> boundary = resampleClosedBoundary(polygon, cellStep);
            if (boundary.size() < 3)
                continue;
            QPolygonF line;
            line.reserve(static_cast<qsizetype>(boundary.size()));
            for (const PlanPoint& point : boundary) {
                const double h = pwe::sampleTerrain(cfg, point.x, point.y).h;
                const auto w = worldFromPhysical(point.x, point.y, h);
                line << toScreen(project(w[0], w[1], w[2]));
            }
            painter->save();
            painter->setBrush(Qt::NoBrush);
            const QColor halo(12, 14, 18, 210);
            const QColor color = footprintLineColor(object);
            QPen haloPen(halo, 3.6, Qt::DashLine, Qt::RoundCap, Qt::RoundJoin);
            haloPen.setDashPattern({5.0, 3.0});
            painter->setPen(haloPen);
            painter->drawPolygon(line);
            QPen colorPen(color, 1.8, Qt::DashLine, Qt::RoundCap, Qt::RoundJoin);
            colorPen.setDashPattern({5.0, 3.0});
            painter->setPen(colorPen);
            painter->drawPolygon(line);
            painter->restore();
        }
    }

    // Индикатор прогресса расчёта: яркая поперечная линия на текущей
    // дальности марша x = progressMax, пересекающая трассу по всей ширине Y и
    // повторяющая рельеф h(x, y). Положение линии прямо показывает, докуда
    // дошёл решатель; точка и подпись — в центре трассы (y = 0). Рисуем после
    // поверхности, чтобы линия не терялась на фоне рельефа и объектов, но до
    // антенны — её маркер остаётся сверху.
    if (m_progressX >= 0.0 && xMax > 0.0) {
        const double progressMax = std::clamp(m_progressX, 0.0, xMax);
        if (progressMax > 1.0e-9) {
            constexpr int kProgressSeg = 72;
            QPolygonF line;
            line.reserve(kProgressSeg + 1);
            QPointF centerPoint;
            // Ближайший к y = 0 узел ломаной (yMin может не быть симметричным).
            double bestCenterDist = std::numeric_limits<double>::max();
            for (int i = 0; i <= kProgressSeg; ++i) {
                const double t = static_cast<double>(i) / kProgressSeg;
                const double py = yMin + ySpan * t;
                const double h = pwe::sampleTerrain(cfg, progressMax, py).h;
                const auto w = worldFromPhysical(progressMax, py, h);
                const QPointF sp = toScreen(project(w[0], w[1], w[2]));
                line << sp;
                if (std::abs(py) < bestCenterDist) {
                    bestCenterDist = std::abs(py);
                    centerPoint = sp;
                }
            }

            painter->save();
            painter->setBrush(Qt::NoBrush);
            painter->setPen(
                QPen(QColor(16, 18, 22, 220), 5.0, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
            painter->drawPolyline(line);
            painter->setPen(
                QPen(QColor(255, 232, 140), 2.4, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin));
            painter->drawPolyline(line);

            const QPointF end = centerPoint;
            painter->setPen(QPen(QColor(16, 18, 22), 1.0));
            painter->setBrush(QColor(255, 232, 140));
            painter->drawEllipse(end, 4.5, 4.5);

            QFont progressFont = painter->font();
            progressFont.setPointSizeF(8.5);
            progressFont.setFeature("tnum", 1);
            painter->setFont(progressFont);
            const QString label =
                QStringLiteral("x = %1 м").arg(QString::number(progressMax, 'f', 1));
            const QFontMetricsF fm(progressFont);
            const double tw = fm.horizontalAdvance(label) + 14.0;
            const double th = 20.0;
            QRectF labelRect(end.x() + 10.0, end.y() - th - 8.0, tw, th);
            if (labelRect.right() > width() - 8.0)
                labelRect.moveLeft(end.x() - 10.0 - tw);
            labelRect.moveLeft(std::max(8.0, labelRect.left()));
            labelRect.moveTop(std::clamp(labelRect.top(), 8.0, std::max(8.0, height() - th - 8.0)));
            painter->setPen(Qt::NoPen);
            painter->setBrush(QColor(16, 18, 22, 224));
            painter->drawRoundedRect(labelRect, 4.0, 4.0);
            painter->setPen(QColor(255, 232, 140));
            painter->drawText(labelRect.adjusted(7.0, 0.0, -7.0, 0.0),
                              Qt::AlignLeft | Qt::AlignVCenter, label);
            painter->restore();
        }
    }

    // Источник поля — антенна в точке (x = 0, y = 0). Вертикальная штриховая
    // линия показывает её высоту над поверхностью в том же масштабе, что и
    // неровности рельефа; подпись — насколько фазовый центр выше земли.
    {
        const QPointF sBase = toScreen(project(-halfWorldX, yAnt, zAntBase));
        const QPointF sTop = toScreen(project(-halfWorldX, yAnt, zAntTop));

        painter->save();
        painter->setPen(QPen(QColor(255, 178, 82, 210), 1.5, Qt::DashLine));
        painter->drawLine(sBase, sTop);

        // Основание — точка на поверхности.
        painter->setPen(QPen(QColor(16, 18, 22), 1.0));
        painter->setBrush(QColor(255, 178, 82));
        painter->drawEllipse(sBase, 3.0, 3.0);

        // Фазовый центр: кружок с поперечной планкой, как значок антенны.
        painter->setBrush(QColor(255, 214, 140));
        painter->drawEllipse(sTop, 4.5, 4.5);
        painter->setPen(QPen(QColor(255, 178, 82), 1.6));
        painter->drawLine(QPointF(sTop.x() - 7.0, sTop.y()), QPointF(sTop.x() + 7.0, sTop.y()));

        QFont antFont = painter->font();
        antFont.setPointSizeF(8.5);
        antFont.setFeature("tnum", 1);
        painter->setFont(antFont);
        const QString label =
            QStringLiteral("Антенна: h_a = %1 м над h(0, 0) = %2 м; z = %3 м")
                .arg(QString::number(antennaHeight, 'f', 1), QString::number(hAntBase, 'f', 1),
                     QString::number(hAntTop, 'f', 1));
        const QFontMetricsF fm(antFont);
        const double tw = fm.horizontalAdvance(label) + 16.0;
        const double th = 21.0;
        QRectF labelRect(sTop.x() + 12.0, sTop.y() - th - 8.0, tw, th);
        if (labelRect.right() > width() - 8.0)
            labelRect.moveLeft(sTop.x() - 12.0 - tw);
        labelRect.moveLeft(std::max(8.0, labelRect.left()));
        labelRect.moveTop(std::clamp(labelRect.top(), 8.0, std::max(8.0, height() - th - 8.0)));

        painter->setPen(Qt::NoPen);
        painter->setBrush(QColor(16, 18, 22, 224));
        painter->drawRoundedRect(labelRect, 4.0, 4.0);
        painter->setPen(QColor(255, 214, 140));
        painter->drawText(labelRect.adjusted(8.0, 0.0, -8.0, 0.0), Qt::AlignLeft | Qt::AlignVCenter,
                          label);
        painter->restore();
    }

    // Подписи.
    QFont f = painter->font();
    f.setPointSizeF(8.5);
    f.setFeature("tnum", 1);
    painter->setFont(f);
    painter->setPen(kTextDim);

    auto textAt = [&](const QPointF& p, const QString& s, int flags) {
        painter->drawText(QRectF(p.x() - 60.0, p.y() - 8.0, 120.0, 16.0), flags, s);
    };

    textAt(toScreen(project(-halfWorldX, -halfWorldY, 0.0)), QStringLiteral("x = 0"),
           Qt::AlignRight | Qt::AlignVCenter);
    textAt(toScreen(project(halfWorldX, -halfWorldY, 0.0)),
           QStringLiteral("x = %1 м").arg(QString::number(xMax, 'f', 0)),
           Qt::AlignLeft | Qt::AlignVCenter);
    const double yMax = yMin + ySpan;
    textAt(toScreen(project(-halfWorldX, halfWorldY, 0.0)),
           QStringLiteral("y = +%1 м").arg(QString::number(yMax, 'f', 1)),
           Qt::AlignRight | Qt::AlignVCenter);
    textAt(toScreen(project(-halfWorldX, -halfWorldY, 0.0)) + QPointF(0.0, 16.0),
           QStringLiteral("y = −%1 м").arg(QString::number(-yMin, 'f', 1)),
           Qt::AlignRight | Qt::AlignVCenter);

    // Вертикальная шкала высот у левого края.
    const double zExag = zSpan > 0.0 ? (zSpan * 0.5 * xMax) / hRange : 0.0;
    const QString source =
        (cfg.kind == pwe::TerrainKind::HeightFile && !m_heightFileFormat.isEmpty())
            ? m_heightFileFormat + QStringLiteral(" · ")
            : QString();
    const QString planScaleText = m_equalPlanScale ? QStringLiteral("X и Y — 1:1 в плане")
                                                   : QStringLiteral("X и Y — независимый масштаб");
    const QString caption =
        source + QStringLiteral("h = %1…%2 м · антенна h_a = %3 м (z = %4 м) · Z ×%5 · %6")
                     .arg(QString::number(hMin, 'f', 1), QString::number(hMax, 'f', 1),
                          QString::number(antennaHeight, 'f', 1), QString::number(hAntTop, 'f', 1),
                          QString::number(zExag, 'f', 1), planScaleText);
    painter->setPen(kTextDim);
    painter->drawText(QRectF(16.0, height() - 30.0, width() - 32.0, 18.0),
                      Qt::AlignLeft | Qt::AlignVCenter, caption);

    painter->setPen(kText);
    const QString title =
        cfg.kind == pwe::TerrainKind::HeightFile
            ? (hasObjects
                   ? QStringLiteral("Поверхность h(x, y) из файла высот, объекты и источник поля")
                   : QStringLiteral("Поверхность h(x, y) из файла высот и источник поля"))
            : (hasObjects ? QStringLiteral("Поверхность h(x, y), объекты и источник поля")
                          : QStringLiteral("Поверхность h(x, y) и источник поля"));
    painter->drawText(QRectF(16.0, 12.0, width() - 32.0, 18.0), Qt::AlignLeft | Qt::AlignVCenter,
                      title);

    double infoY = 32.0;
    for (size_t oi = 0; oi < objects.size(); ++oi) {
        const pwe::ObjectGeometry& object = objects[oi];
        const QString prefix = objects.size() > 1 ? QStringLiteral("Объект %1: ").arg(oi + 1)
                                                  : QStringLiteral("Объект: ");
        const QString material = object.opaque ? QStringLiteral("непрозрачный")
                                               : QStringLiteral("εr = %1, σ = %2 См/м")
                                                     .arg(QString::number(object.epsR, 'g', 4),
                                                          QString::number(object.sigma, 'g', 4));
        const QString foundation =
            (object.terrainFoundation &&
             (object.shape == pwe::ObjectShape::Box || object.shape == pwe::ObjectShape::Tunnel ||
              object.shape == pwe::ObjectShape::Tower))
                ? QStringLiteral(", фундамент по рельефу")
                : QString();
        QString info;
        if (object.shape == pwe::ObjectShape::Sphere) {
            info = prefix + QStringLiteral("сфера R = %1 м, центр (x = %2, y = %3, z = %4 м), %5")
                                .arg(QString::number(object.radius, 'g', 4),
                                     QString::number(object.centerX, 'g', 5),
                                     QString::number(object.centerY, 'g', 5),
                                     QString::number(object.zBase, 'g', 5), material);
        } else if (object.shape == pwe::ObjectShape::Tunnel) {
            info =
                prefix + QStringLiteral("тоннель L = %1 м, арка %2×%3 м, высота %4 м, стены %5 м, "
                                        "центр (x = %6, y = %7), поворот %8°, %9%10")
                             .arg(QString::number(object.tunnelLength, 'g', 4),
                                  QString::number(object.archWidth, 'g', 4),
                                  QString::number(object.archHeight, 'g', 4),
                                  QString::number(object.tunnelHeight, 'g', 4),
                                  QString::number(object.wallThickness, 'g', 4),
                                  QString::number(object.centerX, 'g', 5),
                                  QString::number(object.centerY, 'g', 5),
                                  QString::number(object.yawDeg, 'g', 4), material, foundation);
        } else if (object.shape == pwe::ObjectShape::Tower) {
            const char* glazingText =
                object.glazing == pwe::kTowerGlazingNone
                    ? "без остекления"
                    : (object.glazing == pwe::kTowerGlazingSingle ? "одинарное остекление"
                                                                  : "двойное остекление");
            info = prefix + QStringLiteral(
                                "МКД свечка %1×%2×%3 м, этажей %4, потолок %5 м, стены/перекрытия "
                                "%6 м, %7, оконных стен %8, центр (x = %9, y = %10), поворот "
                                "%11°, %12%13")
                                .arg(QString::number(2.0 * object.halfX, 'g', 4),
                                     QString::number(2.0 * object.halfY, 'g', 4),
                                     QString::number(2.0 * object.halfZ, 'g', 4))
                                .arg(object.floors)
                                .arg(QString::number(object.ceilingHeight, 'g', 4),
                                     QString::number(object.wallThickness, 'g', 4),
                                     QString::fromUtf8(glazingText))
                                .arg(object.windowWalls)
                                .arg(QString::number(object.centerX, 'g', 5),
                                     QString::number(object.centerY, 'g', 5),
                                     QString::number(object.yawDeg, 'g', 4), material, foundation);
        } else if (object.shape == pwe::ObjectShape::Pyramid) {
            info = prefix + QStringLiteral("пирамида %1×%2×%3 м (усечение %4 %, скругление %5 м), "
                                           "центр (x = %6, y = %7), поворот %8°, %9%10")
                                .arg(QString::number(2.0 * object.halfX, 'g', 4),
                                     QString::number(2.0 * object.halfY, 'g', 4),
                                     QString::number(2.0 * object.halfZ, 'g', 4),
                                     QString::number(object.pyramidTopFraction * 100.0, 'g', 4),
                                     QString::number(object.roundRadius, 'g', 4),
                                     QString::number(object.centerX, 'g', 5),
                                     QString::number(object.centerY, 'g', 5),
                                     QString::number(object.yawDeg, 'g', 4), material, foundation);
        } else {
            info = prefix +
                   QStringLiteral("параллелепипед %1×%2×%3 м, центр (x = %4, y = %5), поворот %6°, "
                                  "%7%8")
                       .arg(QString::number(2.0 * object.halfX, 'g', 4),
                            QString::number(2.0 * object.halfY, 'g', 4),
                            QString::number(2.0 * object.halfZ, 'g', 4),
                            QString::number(object.centerX, 'g', 5),
                            QString::number(object.centerY, 'g', 5),
                            QString::number(object.yawDeg, 'g', 4), material, foundation);
        }
        painter->setPen(object.opaque ? QColor(186, 194, 210) : QColor(112, 214, 234));
        painter->setFont(f);
        painter->drawText(QRectF(16.0, infoY, width() - 32.0, 18.0),
                          Qt::AlignLeft | Qt::AlignVCenter, info);
        infoY += 18.0;
    }
}

void TerrainViewItem::mousePressEvent(QMouseEvent* event)
{
    if (event->button() == Qt::LeftButton) {
        m_drag = true;
        m_lastPos = event->position();
        event->accept();
        return;
    }
    QQuickPaintedItem::mousePressEvent(event);
}

void TerrainViewItem::mouseMoveEvent(QMouseEvent* event)
{
    if (!m_drag) {
        QQuickPaintedItem::mouseMoveEvent(event);
        return;
    }
    const QPointF d = event->position() - m_lastPos;
    m_lastPos = event->position();
    m_yaw += d.x() * 0.008;
    m_pitch = std::clamp(m_pitch + d.y() * 0.006, 0.12, 1.45);
    update();
    event->accept();
}

void TerrainViewItem::mouseReleaseEvent(QMouseEvent* event)
{
    m_drag = false;
    event->accept();
}

void TerrainViewItem::wheelEvent(QWheelEvent* event)
{
    const double steps = event->angleDelta().y() / 120.0;
    m_zoom = std::clamp(m_zoom * std::pow(1.12, steps), 0.4, 4.0);
    update();
    event->accept();
}
