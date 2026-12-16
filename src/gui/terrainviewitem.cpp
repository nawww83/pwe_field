#include "terrainviewitem.h"

#include "colormap.hpp"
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

using Projected = terrainview::Projected;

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
    // Физическая точка y = 0 в нормированных координатах вида [-1, 1].
    const double yAnt = 1.0 / static_cast<double>(std::max(1, gridNy - 1));

    pwe::TerrainConfig cfg = terrainparams::config(m_params);
    if (cfg.kind == pwe::TerrainKind::HeightFile && !attachHeightField(cfg, xMax, ySpan, yMin)) {
        drawHeightFileError(painter);
        return;
    }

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
    // Верх шкалы включает антенну: иначе её высоту нельзя было бы сравнить с
    // неровностями поверхности — они рисовались бы в разных масштабах.
    const double hTop = std::max(hMax, hAntTop);
    // 1 м — запас для совсем плоской поверхности: иначе масштаб в подписи
    // делился бы на ноль.
    const double hRange = std::max(hTop - hMin, 1.0);
    const double zSpan = 0.5;
    auto world = [&](int i, int j) {
        const double x = -1.0 + 2.0 * static_cast<double>(i) / kCols;
        const double y = -1.0 + 2.0 * static_cast<double>(j) / kRows;
        const double h = heights[static_cast<size_t>(i) * (kRows + 1) + j];
        const double z = (h - hMin) / hRange * zSpan;
        return std::array<double, 3>{x, y, z};
    };
    const double zAntBase = (hAntBase - hMin) / hRange * zSpan;
    const double zAntTop = (hAntTop - hMin) / hRange * zSpan;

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
        const Projected p = project(-1.0, yAnt, z);
        minX = std::min(minX, p.sx);
        maxX = std::max(maxX, p.sx);
        minY = std::min(minY, p.sy);
        maxY = std::max(maxY, p.sy);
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

            const double h = 0.25 * (w00[2] + w10[2] + w01[2] + w11[2]);
            // Цвет — по высоте самого рельефа (весь диапазон Turbo), а не по
            // общей шкале с антенной: иначе при высокой антенне поверхность
            // становилась бы почти одноцветной.
            const double t = std::clamp(h / zSpan * (hRange / hColorRange), 0.0, 1.0);
            const QRgb rgb = colormap::turboRgb(t);
            QColor col(qRed(rgb), qGreen(rgb), qBlue(rgb));
            col = QColor(static_cast<int>(col.red() * shade), static_cast<int>(col.green() * shade),
                         static_cast<int>(col.blue() * shade));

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
    base << toScreen(project(-1.0, -1.0, 0.0)) << toScreen(project(1.0, -1.0, 0.0))
         << toScreen(project(1.0, 1.0, 0.0)) << toScreen(project(-1.0, 1.0, 0.0));
    painter->drawPolygon(base);

    // Источник поля — антенна в точке (x = 0, y = 0). Вертикальная штриховая
    // линия показывает её высоту над поверхностью в том же масштабе, что и
    // неровности рельефа; подпись — насколько фазовый центр выше земли.
    {
        const QPointF sBase = toScreen(project(-1.0, yAnt, zAntBase));
        const QPointF sTop = toScreen(project(-1.0, yAnt, zAntTop));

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

    textAt(toScreen(project(-1.0, -1.0, 0.0)), QStringLiteral("x = 0"),
           Qt::AlignRight | Qt::AlignVCenter);
    textAt(toScreen(project(1.0, -1.0, 0.0)),
           QStringLiteral("x = %1 м").arg(QString::number(xMax, 'f', 0)),
           Qt::AlignLeft | Qt::AlignVCenter);
    const double yMax = yMin + ySpan;
    textAt(toScreen(project(-1.0, 1.0, 0.0)),
           QStringLiteral("y = +%1 м").arg(QString::number(yMax, 'f', 1)),
           Qt::AlignRight | Qt::AlignVCenter);
    textAt(toScreen(project(-1.0, -1.0, 0.0)) + QPointF(0.0, 16.0),
           QStringLiteral("y = −%1 м").arg(QString::number(-yMin, 'f', 1)),
           Qt::AlignRight | Qt::AlignVCenter);

    // Вертикальная шкала высот у левого края.
    const double zExag = zSpan > 0.0 ? (zSpan * 0.5 * xMax) / hRange : 0.0;
    const QString source =
        (cfg.kind == pwe::TerrainKind::HeightFile && !m_heightFileFormat.isEmpty())
            ? m_heightFileFormat + QStringLiteral(" · ")
            : QString();
    const QString caption =
        source +
        QStringLiteral(
            "h = %1…%2 м · антенна h_a = %3 м (z = %4 м) · Z ×%5 · X и Y — независимый масштаб")
            .arg(QString::number(hMin, 'f', 1), QString::number(hMax, 'f', 1),
                 QString::number(antennaHeight, 'f', 1), QString::number(hAntTop, 'f', 1),
                 QString::number(zExag, 'f', 1));
    painter->setPen(kTextDim);
    painter->drawText(QRectF(16.0, height() - 30.0, width() - 32.0, 18.0),
                      Qt::AlignLeft | Qt::AlignVCenter, caption);

    painter->setPen(kText);
    painter->drawText(QRectF(16.0, 12.0, width() - 32.0, 18.0), Qt::AlignLeft | Qt::AlignVCenter,
                      cfg.kind == pwe::TerrainKind::HeightFile
                          ? QStringLiteral("Поверхность h(x, y) из файла высот и источник поля")
                          : QStringLiteral("Поверхность h(x, y) и источник поля"));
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
