#include "fieldmapitem.h"

#include "colormap.hpp"
#include "numfmt.h"
#include "zshift.hpp"

#include <QFont>
#include <QFontMetrics>
#include <QFontMetricsF>
#include <QHoverEvent>
#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QPolygonF>
#include <QStringList>

#include <algorithm>
#include <cmath>
#include <vector>

namespace {

const QColor kBg(20, 22, 26);
const QColor kPanel(30, 33, 39);
// Фон под растром: просвечивает в ячейках, где величина не определена
// (растр там прозрачный). Заметно светлее и нейтральнее нижней краски Turbo.
const QColor kNoData(52, 56, 64);
const QColor kBorder(58, 64, 74);
const QColor kText(230, 232, 236);
const QColor kTextDim(154, 163, 175);
const QColor kGrid(255, 255, 255, 28);
const QColor kAccent(77, 163, 255);
const QColor kTerrainFill(74, 104, 74, 180);
const QColor kTerrainLine(126, 168, 126);
// Источник поля на карте: тот же тёплый цвет, что у антенны в 3D-окне.
const QColor kAntenna(255, 178, 82);

double niceStep(double range, int targetTicks)
{
    if (!(range > 0.0) || targetTicks < 1)
        return 1.0;

    const double raw = range / targetTicks;
    const double magnitude = std::pow(10.0, std::floor(std::log10(raw)));
    const double normalized = raw / magnitude;

    double step = 10.0;
    if (normalized <= 1.5)
        step = 1.0;
    else if (normalized <= 3.0)
        step = 2.0;
    else if (normalized <= 7.0)
        step = 5.0;

    return step * magnitude;
}

QString formatTick(double value, double step)
{
    const int decimals = std::abs(step) >= 1.0 ? 0 : std::abs(step) >= 0.1 ? 1 : 2;
    return numfmt::signedNumber(value, decimals);
}

// Табличные (одинаковой ширины) цифры: подписи осей не «пляшут».
void useTabularFigures(QFont& font)
{
    font.setFeature("tnum", 1);
}

} // namespace

FieldMapItem::FieldMapItem(QQuickItem* parent)
    : QQuickPaintedItem(parent)
{
    setAntialiasing(true);
    setOpaquePainting(true);
    setAcceptedMouseButtons(Qt::AllButtons);
    // Перекрестие следует за мышью без нажатия кнопки.
    setAcceptHoverEvents(true);
}

void FieldMapItem::setSlice(const QVariantMap& slice)
{
    m_slice = slice;

    m_image = slice.value(QStringLiteral("image")).value<QImage>();
    m_yMin = slice.value(QStringLiteral("yMin")).toDouble();
    m_yMax = slice.value(QStringLiteral("yMax")).toDouble();
    m_zMin = slice.value(QStringLiteral("zMin")).toDouble();
    m_zMax = slice.value(QStringLiteral("zMax")).toDouble();
    m_minDb = slice.value(QStringLiteral("minDb")).toDouble();
    m_maxDb = slice.value(QStringLiteral("maxDb")).toDouble();
    m_terrainMin = slice.value(QStringLiteral("terrainMin")).toDouble();
    m_terrainMax = slice.value(QStringLiteral("terrainMax")).toDouble();
    m_terrainGlobalMin = slice.value(QStringLiteral("terrainGlobalMin"), m_terrainMin).toDouble();
    m_terrainGlobalMax = slice.value(QStringLiteral("terrainGlobalMax"), m_terrainMax).toDouble();
    // Нуль абсолютной высоты Z. Приходит вместе со срезом; старый файл без
    // него считается от минимума рельефа (как и раньше для полосы).
    m_zDatum = slice.value(QStringLiteral("zDatum"), m_terrainGlobalMin).toDouble();
    m_antennaHeight = slice.value(QStringLiteral("antennaHeight")).toDouble();
    m_hasSourceZ = slice.contains(QStringLiteral("sourceZ"));
    m_sourceZ = m_hasSourceZ ? slice.value(QStringLiteral("sourceZ")).toDouble() : m_antennaHeight;
    m_attenuation = slice.value(QStringLiteral("attenuation")).toBool();
    m_loss = slice.value(QStringLiteral("loss")).toBool();
    m_modeTitle = slice.value(QStringLiteral("modeTitle")).toString();
    if (m_modeTitle.isEmpty()) {
        // Старый срез без modeTitle: восстанавливаем подпись по флажкам.
        m_modeTitle = m_attenuation ? QStringLiteral("F, дБ")
                      : m_loss      ? QStringLiteral("Потери, дБ")
                                    : QStringLiteral("Поле, дБ");
    }
    m_dynamicRangeDb = slice.value(QStringLiteral("dynamicRangeDb"), 40).toInt();

    // Точки экстремумов нужны для колец на карте (подсказка к сводке).
    // Старый файл поля мог быть записан без них — тогда подсветка просто
    // не показывается.
    m_hasExtremes =
        slice.contains(QStringLiteral("minAtY")) && slice.contains(QStringLiteral("minAtZ")) &&
        slice.contains(QStringLiteral("maxAtY")) && slice.contains(QStringLiteral("maxAtZ"));
    if (m_hasExtremes) {
        m_minAtY = slice.value(QStringLiteral("minAtY")).toDouble();
        m_minAtZ = slice.value(QStringLiteral("minAtZ")).toDouble();
        m_maxAtY = slice.value(QStringLiteral("maxAtY")).toDouble();
        m_maxAtZ = slice.value(QStringLiteral("maxAtZ")).toDouble();
    }

    m_terrain.clear();
    const QVariantList terrain = slice.value(QStringLiteral("terrain")).toList();
    m_terrain.reserve(terrain.size());
    for (const QVariant& v : terrain)
        m_terrain.append(v.toDouble());

    m_objects.clear();
    const QVariantList objectList = slice.value(QStringLiteral("objects")).toList();
    for (const QVariant& objVar : objectList) {
        const QVariantMap obj = objVar.toMap();
        SliceObject so;
        so.shape = obj.value(QStringLiteral("shape")).toString();
        so.title = obj.value(QStringLiteral("title")).toString();
        so.opaque = obj.value(QStringLiteral("opaque")).toBool();
        auto parseContours = [](const QVariantList& contourList) {
            QVector<ObjectContour> out;
            for (const QVariant& cVar : contourList) {
                const QVariantMap cm = cVar.toMap();
                ObjectContour oc;
                oc.closed = !cm.contains(QStringLiteral("closed")) ||
                            cm.value(QStringLiteral("closed")).toBool();
                const QVariantList ptList = cm.value(QStringLiteral("points")).toList();
                oc.points.reserve(ptList.size());
                for (const QVariant& pVar : ptList) {
                    const QVariantList p = pVar.toList();
                    if (p.size() < 2)
                        continue;
                    oc.points.append(QPointF(p[0].toDouble(), p[1].toDouble()));
                }
                if (oc.points.size() >= 2)
                    out.append(oc);
            }
            return out;
        };
        so.contours = parseContours(obj.value(QStringLiteral("contours")).toList());
        so.glassContours = parseContours(obj.value(QStringLiteral("glassContours")).toList());
        if (!so.contours.isEmpty() || !so.glassContours.isEmpty())
            m_objects.append(so);
    }

    // Растр в абсолютных высотах зависит от нового рельефа и осей среза.
    if (m_zAbsolute)
        rebuildZImage();
    else
        m_imageZ = QImage();

    // Границы среза могли измениться — пересчитываем координаты под курсором.
    if (m_cursorInside)
        updateCursorFromPos(m_cursorPos);

    update();
    emit sliceChanged();
}

void FieldMapItem::setProfileMenuEnabled(bool enabled)
{
    if (m_profileMenuEnabled == enabled)
        return;
    m_profileMenuEnabled = enabled;
    if (!enabled)
        clearMarker();
    emit profileMenuEnabledChanged();
}

void FieldMapItem::setHighlightExtremes(bool on)
{
    if (m_highlightExtremes == on)
        return;
    m_highlightExtremes = on;
    update();
    emit highlightExtremesChanged();
}

void FieldMapItem::setZAbsolute(bool on)
{
    if (m_zAbsolute == on)
        return;
    m_zAbsolute = on;
    // Маркер профиля хранит экранную координату: при смене оси Z′↔Z то же
    // число означало бы другую высоту, поэтому маркер снимаем.
    m_hasMarker = false;
    if (m_zAbsolute)
        rebuildZImage();
    else
        m_imageZ = QImage();
    update();
    emit zAbsoluteChanged();
}

void FieldMapItem::setEqualAspect(bool on)
{
    if (m_equalAspect == on)
        return;
    m_equalAspect = on;
    if (m_cursorInside)
        updateCursorFromPos(m_cursorPos);
    update();
    emit equalAspectChanged();
}

double FieldMapItem::groundShiftRows(int terrainIndex) const
{
    if (m_terrain.isEmpty() || m_image.isNull() || !(m_zMax > m_zMin) || terrainIndex < 0 ||
        terrainIndex >= m_terrain.size())
        return 0.0;
    // m_zMin — центр нижней строки (row = h − 1), m_zMax — центр верхней
    // (row = 0), то есть диапазон высот занимает h − 1 интервал между
    // строками, а не h. Нормировка на h растягивала бы растр относительно
    // линии рельефа примерно на пиксель на заметном перепаде высот.
    const double h = static_cast<double>(std::max(1, m_image.height() - 1));
    const double ground = m_terrain[terrainIndex] - m_zDatum;
    const double t = (ground - m_zMin) / (m_zMax - m_zMin);
    return std::clamp(t * h, 0.0, h);
}

double FieldMapItem::terrainAtY(double y) const
{
    if (m_terrain.isEmpty())
        return m_zDatum;
    if (m_terrain.size() < 2 || !(m_yMax > m_yMin))
        return m_terrain.first();

    // Столбцы рельефа стоят на узлах Y через dy — так же, как колонки растра.
    const double pos =
        std::clamp((y - m_yMin) / (m_yMax - m_yMin), 0.0, 1.0) * (m_terrain.size() - 1);
    const int lo = static_cast<int>(std::floor(pos));
    const int hi = std::min(lo + 1, static_cast<int>(m_terrain.size()) - 1);
    const double frac = pos - static_cast<double>(lo);
    return m_terrain[lo] + (m_terrain[hi] - m_terrain[lo]) * frac;
}

void FieldMapItem::rebuildZImage()
{
    m_imageZ = QImage();
    if (m_image.isNull() || m_terrain.isEmpty() || !(m_zMax > m_zMin))
        return;

    const int w = m_image.width();
    const int n = m_terrain.size();
    std::vector<double> shifts(static_cast<size_t>(w), 0.0);
    for (int j = 0; j < w; ++j) {
        // Колонка растра соответствует столбцу рельефа с тем же индексом
        // (ny среза и массива рельефа совпадают; на всякий случай — ближайший).
        const int jt = (w > 1 && n > 1)
                           ? static_cast<int>(std::lround(static_cast<double>(j) * (n - 1) /
                                                          static_cast<double>(w - 1)))
                           : 0;
        shifts[static_cast<size_t>(j)] = groundShiftRows(jt);
    }
    m_imageZ = shiftColumnsByRows(m_image, shifts);
}

double FieldMapItem::axisZFor(double y, double zPrime) const
{
    if (!m_zAbsolute || m_terrain.size() < 2 || !(m_yMax > m_yMin))
        return zPrime;
    // Высота земли в точке Y — не по ближайшему столбцу: иначе перекрестие и
    // кольца экстремумов прыгали на высоту столбца при движении по Y.
    return zPrime + (terrainAtY(y) - m_zDatum);
}

void FieldMapItem::mousePressEvent(QMouseEvent* event)
{
    if (event->button() == Qt::RightButton && m_profileMenuEnabled && !m_image.isNull() &&
        m_plotRect.width() > 0.0 && m_plotRect.height() > 0.0 && m_yMax > m_yMin &&
        m_zMax > m_zMin) {
        const QPointF pos = event->position();
        if (m_plotRect.contains(pos)) {
            const double tx =
                std::clamp((pos.x() - m_plotRect.left()) / m_plotRect.width(), 0.0, 1.0);
            const double tz =
                std::clamp((m_plotRect.bottom() - pos.y()) / m_plotRect.height(), 0.0, 1.0);
            m_markerY = m_yMin + tx * (m_yMax - m_yMin);
            m_markerZ = m_zMin + tz * (m_zMax - m_zMin);
            m_hasMarker = true;
            update();
            emit contextMenuRequested(m_markerY, m_markerZ, pos.x(), pos.y());
            event->accept();
            return;
        }
    }

    QQuickPaintedItem::mousePressEvent(event);
}

void FieldMapItem::setMarker(double y, double z)
{
    if (!std::isfinite(y) || !std::isfinite(z))
        return;
    if (m_yMax > m_yMin)
        y = std::clamp(y, m_yMin, m_yMax);
    if (m_zMax > m_zMin)
        z = std::clamp(z, m_zMin, m_zMax);
    if (m_hasMarker && m_markerY == y && m_markerZ == z)
        return;
    m_markerY = y;
    m_markerZ = z;
    m_hasMarker = true;
    update();
}

void FieldMapItem::clearMarker()
{
    if (!m_hasMarker)
        return;
    m_hasMarker = false;
    update();
}

bool FieldMapItem::updateCursorFromPos(const QPointF& pos)
{
    const bool geometryOk = !m_image.isNull() && m_plotRect.width() > 0.0 &&
                            m_plotRect.height() > 0.0 && m_yMax > m_yMin && m_zMax > m_zMin;
    const bool inside = geometryOk && m_plotRect.contains(pos);

    double y = 0.0;
    double z = 0.0;
    if (inside) {
        const double tx = std::clamp((pos.x() - m_plotRect.left()) / m_plotRect.width(), 0.0, 1.0);
        const double tz =
            std::clamp((m_plotRect.bottom() - pos.y()) / m_plotRect.height(), 0.0, 1.0);
        y = m_yMin + tx * (m_yMax - m_yMin);
        z = m_zMin + tz * (m_zMax - m_zMin);
    }

    const bool changed =
        (inside != m_cursorInside) || (inside && (y != m_cursorY || z != m_cursorZ));
    m_cursorPos = pos;
    m_cursorInside = inside;
    if (inside) {
        m_cursorY = y;
        m_cursorZ = z;
    }
    if (changed)
        emit cursorChanged();
    return changed;
}

void FieldMapItem::hoverMoveEvent(QHoverEvent* event)
{
    if (updateCursorFromPos(event->position()))
        update();
    event->accept();
}

void FieldMapItem::hoverLeaveEvent(QHoverEvent* event)
{
    if (updateCursorFromPos(QPointF(-1.0, -1.0)))
        update();
    event->accept();
}

void FieldMapItem::drawCrosshair(QPainter* painter, const QRectF& plot) const
{
    if (!m_cursorInside || m_yMax <= m_yMin || m_zMax <= m_zMin)
        return;

    const double px = std::clamp(m_cursorPos.x(), plot.left(), plot.right());
    const double py = std::clamp(m_cursorPos.y(), plot.top(), plot.bottom());

    painter->save();
    painter->setPen(QPen(QColor(120, 190, 255, 170), 1.0, Qt::DotLine));
    painter->drawLine(QPointF(plot.left(), py), QPointF(plot.right(), py));
    painter->drawLine(QPointF(px, plot.top()), QPointF(px, plot.bottom()));

    painter->setPen(QPen(QColor(10, 12, 16, 200), 1.0));
    painter->setBrush(QColor(120, 190, 255, 235));
    painter->drawEllipse(QPointF(px, py), 2.8, 2.8);
    painter->restore();
}

void FieldMapItem::drawExtremes(QPainter* painter, const QRectF& plot) const
{
    if (!m_highlightExtremes || !m_hasExtremes || m_yMax <= m_yMin || m_zMax <= m_zMin)
        return;

    painter->save();
    QFont font = painter->font();
    font.setPixelSize(10);
    painter->setFont(font);

    auto draw = [&](double y, double z, const QString& text, bool above) {
        // Экстремумы хранятся в координатах среза (Z′); в режиме Z их нужно
        // поднять на высоту земли в этом столбце.
        z = axisZFor(y, z);
        const double tx = (y - m_yMin) / (m_yMax - m_yMin);
        const double tz = (z - m_zMin) / (m_zMax - m_zMin);
        const double px = plot.left() + tx * plot.width();
        const double py = plot.bottom() - tz * plot.height();
        // Точка может стоять ровно на кромке среза. В режиме Z верхняя
        // строка поднята на h(y) − h_min: при почти плоском рельефе это
        // доли нанометра, и из-за округления tz выходит чуть больше 1 —
        // кольцо максимума бесследно пропадало. Допускаем половину пикселя
        // и прижимаем кольцо к кромке; если точка действительно выше
        // подрезанного верха (рельеф заметный), кольцо не рисуем.
        constexpr double kEdgeTolerancePx = 0.5;
        if (px < plot.left() - kEdgeTolerancePx || px > plot.right() + kEdgeTolerancePx ||
            py < plot.top() - kEdgeTolerancePx || py > plot.bottom() + kEdgeTolerancePx)
            return;
        const QPointF p(std::clamp(px, plot.left(), plot.right()),
                        std::clamp(py, plot.top(), plot.bottom()));

        painter->setBrush(Qt::NoBrush);
        painter->setPen(QPen(QColor(8, 10, 14, 210), 1.0));
        painter->drawEllipse(p, 7.0, 7.0);
        painter->setPen(QPen(QColor(255, 255, 255, 225), 1.0));
        painter->drawEllipse(p, 6.0, 6.0);
        painter->setPen(Qt::NoPen);
        painter->setBrush(QColor(255, 255, 255, 225));
        painter->drawEllipse(p, 1.5, 1.5);

        // Подпись уводим внутрь поля: у самой кромки она иначе обрезается.
        const double w = painter->fontMetrics().horizontalAdvance(text) + 10.0;
        const double h = painter->fontMetrics().height() + 2.0;
        double bx = p.x() + 9.0;
        if (bx + w > plot.right() - 2.0)
            bx = p.x() - 9.0 - w;
        double by = above ? p.y() - 9.0 - h : p.y() + 9.0;
        if (by < plot.top() + 2.0)
            by = p.y() + 9.0;
        if (by + h > plot.bottom() - 2.0)
            by = p.y() - 9.0 - h;
        const QRectF label(bx, by, w, h);
        painter->setPen(Qt::NoPen);
        painter->setBrush(QColor(10, 12, 16, 205));
        painter->drawRoundedRect(label, 3.0, 3.0);
        painter->setPen(QColor(240, 242, 246, 235));
        painter->drawText(label, Qt::AlignCenter, text);
    };

    draw(m_minAtY, m_minAtZ, QStringLiteral("мин"), false);
    draw(m_maxAtY, m_maxAtZ, QStringLiteral("макс"), true);
    painter->restore();
}

void FieldMapItem::drawMarker(QPainter* painter, const QRectF& plot) const
{
    if (!m_hasMarker || m_yMax <= m_yMin || m_zMax <= m_zMin)
        return;

    // Срез переключили на другую дальность — профиль рельефа под маркером
    // другой, и точка профиля может оказаться ниже земли. Маркер под
    // поверхностью не рисуем: иначе он висит поверх зелёной заливки грунта.
    if (m_zAbsolute && m_markerZ < terrainAtY(m_markerY) - m_zDatum)
        return;

    const double tx = (m_markerY - m_yMin) / (m_yMax - m_yMin);
    const double tz = (m_markerZ - m_zMin) / (m_zMax - m_zMin);
    if (tx < 0.0 || tx > 1.0 || tz < 0.0 || tz > 1.0)
        return;

    const double px = plot.left() + tx * plot.width();
    const double py = plot.bottom() - tz * plot.height();

    painter->save();
    painter->setPen(QPen(QColor(255, 255, 255, 190), 1.0, Qt::DashLine));
    painter->drawLine(QPointF(plot.left(), py), QPointF(plot.right(), py));
    painter->drawLine(QPointF(px, plot.top()), QPointF(px, plot.bottom()));

    painter->setPen(QPen(QColor(20, 22, 26), 1.2));
    painter->setBrush(QColor(255, 255, 255, 220));
    painter->drawEllipse(QPointF(px, py), 3.5, 3.5);
    painter->restore();
}

void FieldMapItem::paint(QPainter* painter)
{
    painter->setRenderHint(QPainter::Antialiasing, true);
    painter->fillRect(boundingRect(), kBg);

    if (m_image.isNull() || m_terrain.isEmpty()) {
        drawPlaceholder(painter);
        return;
    }

    const qreal left = 74.0;
    const qreal right = 104.0;
    // Сверху над полем подписей нет: дальность среза видна в списке «Срез»
    // под картой, а координаты — в строке статуса. Поэтому поле занимает
    // почти всю высоту элемента. В режиме Z полоса рельефа не нужна (рельеф
    // нарисован внутри поля), и карта забирает её место.
    const qreal top = 12.0;
    const qreal bottom = m_zAbsolute ? 56.0 : 106.0;

    const QRectF availRect(left, top, width() - left - right, height() - top - bottom);
    QRectF plot = availRect;
    if (m_equalAspect && m_yMax > m_yMin && m_zMax > m_zMin) {
        const double yRange = m_yMax - m_yMin;
        const double zRange = m_zMax - m_zMin;
        const double pxPerM = std::min(availRect.width() / yRange, availRect.height() / zRange);
        const double plotW = yRange * pxPerM;
        const double plotH = zRange * pxPerM;
        plot = QRectF(availRect.left() + 0.5 * (availRect.width() - plotW),
                      availRect.top() + 0.5 * (availRect.height() - plotH), plotW, plotH);
    }
    m_plotRect = plot;
    if (plot.width() < 60.0 || plot.height() < 60.0)
        return;

    painter->fillRect(plot, kNoData);

    // В режиме Z низ столбцов, где поля нет, — это земля, а не «нет данных».
    // Заливка идёт под растром, а линия поверхности — поверх сетки, по краю
    // сдвинутого растра: тогда между полем и рельефом нет щели в пиксель.
    QPolygonF ground;
    const int terrainCount = m_terrain.size();
    // Шкала Z растра — h − 1 интервал между центрами строк (см.
    // groundShiftRows); линия рельефа обязана считать так же, иначе растр и
    // поверхность расходятся на пиксель.
    const double imageHeight = static_cast<double>(std::max(1, m_image.height() - 1));
    if (m_zAbsolute && terrainCount >= 2 && imageHeight > 0.0 && m_zMax > m_zMin) {
        ground << QPointF(plot.left(), plot.bottom());
        for (int i = 0; i < terrainCount; ++i) {
            const double x = plot.left() + static_cast<double>(i) /
                                               static_cast<double>(terrainCount - 1) * plot.width();
            const double y = plot.bottom() - groundShiftRows(i) / imageHeight * plot.height();
            ground << QPointF(x, y);
        }
        ground << QPointF(plot.right(), plot.bottom());

        painter->save();
        painter->setPen(Qt::NoPen);
        painter->setBrush(kTerrainFill);
        painter->drawPolygon(ground);
        painter->restore();
    }

    painter->setRenderHint(QPainter::SmoothPixmapTransform, true);
    painter->drawImage(plot, (m_zAbsolute && !m_imageZ.isNull()) ? m_imageZ : m_image);
    painter->setPen(QPen(kBorder, 1.0));
    painter->drawRect(plot);

    drawAxes(painter, plot);
    if (ground.size() > 2) {
        QPolygonF surface = ground.mid(1, ground.size() - 2);
        painter->save();
        painter->setPen(QPen(kTerrainLine, 1.0));
        painter->setBrush(Qt::NoBrush);
        painter->drawPolyline(surface);
        painter->restore();
    }
    drawTerrain(painter, plot);
    drawObjects(painter, plot);
    // Курсор над картой — показываем только «живое» перекрестие. Маркер
    // профиля (белый штрих) в этот момент оставался бы на старом месте и
    // читался как второе, застывшее перекрестие.
    if (!m_cursorInside)
        drawMarker(painter, plot);
    drawCrosshair(painter, plot);
    drawExtremes(painter, plot);
    drawColorbar(painter, plot);

    // Линия высоты антенны. В абсолютной высоте фазовый центр стоит на
    // Z = h(x0,0) + h_a − h_min и не зависит от рельефа под источником.
    // В режиме Z′ он проецируется в z′ = sourceZ − h(x, 0) и едет вместе с
    // рельефом вдоль трассы.
    double antennaZ = m_antennaHeight;
    if (m_hasSourceZ) {
        if (m_zAbsolute) {
            antennaZ = m_sourceZ - m_zDatum;
        } else if (m_terrain.size() >= 2 && m_yMax > m_yMin) {
            // Высота земли под источником — интерполяцией по Y, как и на
            // остальной карте: по ближайшему столбцу линия антенны «дёргалась».
            antennaZ = m_sourceZ - terrainAtY(0.0);
        }
    }

    if (antennaZ > m_zMin && antennaZ < m_zMax && m_zMax > m_zMin) {
        const double y = plot.bottom() - (antennaZ - m_zMin) / (m_zMax - m_zMin) * plot.height();
        painter->setPen(QPen(QColor(255, 255, 255, 110), 1.0, Qt::DashLine));
        painter->drawLine(QPointF(plot.left(), y), QPointF(plot.right(), y));

        QFont sourceFont = painter->font();
        sourceFont.setPointSizeF(8.0);
        useTabularFigures(sourceFont);
        painter->setFont(sourceFont);

        // Пояснение внизу справа рисуется поверх поля последним; подписи
        // источника не должны с ним пересекаться. При пересечении уводим
        // подпись на свободную сторону поля (или выше/ниже пояснения).
        const QRectF note = modeNoteRect(plot, sourceFont);
        const auto hitsNote = [&note](const QRectF& r) {
            return !note.isEmpty() && r.adjusted(-4.0, -4.0, 4.0, 4.0).intersects(note);
        };

        painter->setPen(QColor(230, 232, 236, 190));
        const QString lineLabel =
            QStringLiteral("источник · h_a = %1 м").arg(numfmt::number(m_antennaHeight, 1));
        const double lw = QFontMetricsF(sourceFont).horizontalAdvance(lineLabel) + 10.0;
        QRectF lineRect(plot.right() - lw - 4.0, y - 18.0, lw, 16.0);
        if (lineRect.left() < plot.left() + 2.0)
            lineRect.moveLeft(plot.left() + 2.0);
        if (hitsNote(lineRect)) {
            lineRect.moveLeft(plot.left() + 4.0);
            if (hitsNote(lineRect)) {
                const double above = note.top() - 18.0;
                const double below = note.bottom() + 2.0;
                if (above >= plot.top() + 2.0)
                    lineRect.moveTop(above);
                else if (below + lineRect.height() <= plot.bottom() - 2.0)
                    lineRect.moveTop(below);
            }
        }
        painter->drawText(lineRect, Qt::AlignLeft | Qt::AlignVCenter, lineLabel);

        // Источник поля стоит в y = 0; отмечаем его на линии высоты, чтобы
        // было видно не только «на какой высоте», но и «где» антенна.
        if (m_yMin <= 0.0 && 0.0 <= m_yMax && m_yMax > m_yMin) {
            const double ax = plot.left() + (0.0 - m_yMin) / (m_yMax - m_yMin) * plot.width();
            painter->setPen(QPen(QColor(20, 22, 26), 1.0));
            painter->setBrush(kAntenna);
            painter->drawEllipse(QPointF(ax, y), 4.0, 4.0);

            painter->setPen(QColor(255, 196, 120));
            const QString antLabel = QStringLiteral("источник, y = 0");
            const double tw = QFontMetricsF(sourceFont).horizontalAdvance(antLabel) + 10.0;
            QRectF labelRect(ax + 8.0, y + 4.0, tw, 15.0);
            if (labelRect.right() > plot.right() - 2.0)
                labelRect.moveLeft(ax - 8.0 - tw);
            if (hitsNote(labelRect)) {
                QRectF alt(ax - 8.0 - tw, y + 4.0, tw, 15.0);
                if (alt.left() >= plot.left() + 2.0)
                    labelRect = alt;
                else
                    labelRect.moveTop(y - 4.0 - labelRect.height());
            }
            painter->drawText(labelRect, Qt::AlignLeft | Qt::AlignVCenter, antLabel);
        }
    }
    drawModeNote(painter, plot);
}

void FieldMapItem::drawAxes(QPainter* painter, const QRectF& plot) const
{
    QFont axisFont = painter->font();
    axisFont.setPointSizeF(8.0);
    axisFont.setBold(false);
    useTabularFigures(axisFont);
    painter->setFont(axisFont);

    const double yRange = m_yMax - m_yMin;
    const double zRange = m_zMax - m_zMin;

    if (yRange > 0.0) {
        const double step = niceStep(yRange, 6);
        const double start = std::ceil(m_yMin / step) * step;
        const int count = static_cast<int>(std::floor((m_yMax - start) / step + 1.0e-9)) + 1;

        for (int i = 0; i < count; ++i) {
            const double value = start + i * step;
            const double x = plot.left() + (value - m_yMin) / yRange * plot.width();

            painter->setPen(QPen(kGrid, 1.0, Qt::DotLine));
            painter->drawLine(QPointF(x, plot.top()), QPointF(x, plot.bottom()));

            painter->setPen(kTextDim);
            painter->drawText(QRectF(x - 34.0, plot.bottom() + 4.0, 68.0, 16.0),
                              Qt::AlignHCenter | Qt::AlignTop, formatTick(value, step));
        }

        painter->setPen(kText);
        painter->drawText(QRectF(plot.left(), plot.bottom() + 26.0, plot.width(), 18.0),
                          Qt::AlignHCenter | Qt::AlignTop, QStringLiteral("Y, м"));
    }

    if (zRange > 0.0) {
        const double step = niceStep(zRange, 6);
        const double start = std::ceil(m_zMin / step) * step;
        const int count = static_cast<int>(std::floor((m_zMax - start) / step + 1.0e-9)) + 1;

        for (int i = 0; i < count; ++i) {
            const double value = start + i * step;
            const double y = plot.bottom() - (value - m_zMin) / zRange * plot.height();

            painter->setPen(QPen(kGrid, 1.0, Qt::DotLine));
            painter->drawLine(QPointF(plot.left(), y), QPointF(plot.right(), y));

            painter->setPen(kTextDim);
            painter->drawText(QRectF(plot.left() - 56.0, y - 8.0, 48.0, 16.0),
                              Qt::AlignRight | Qt::AlignVCenter, formatTick(value, step));
        }

        painter->save();
        painter->setPen(kText);
        painter->translate(plot.left() - 52.0, plot.top() + 8.0);
        painter->rotate(-90.0);
        painter->drawText(QRectF(-plot.height(), 0.0, plot.height(), 18.0),
                          Qt::AlignLeft | Qt::AlignVCenter,
                          m_zAbsolute ? QStringLiteral("Z, м над минимумом рельефа")
                                      : QStringLiteral("Z′, м над рельефом"));
        painter->restore();
    }
}

void FieldMapItem::drawTerrain(QPainter* painter, const QRectF& plot) const
{
    // В режиме Z рельеф нарисован внутри поля в своём масштабе, отдельная
    // полоса с общей шкалой только дублировала бы его.
    if (m_zAbsolute)
        return;

    const qreal stripTop = plot.bottom() + 50.0;
    const qreal stripHeight = 42.0;
    QRectF strip(plot.left(), stripTop, plot.width(), stripHeight);

    if (strip.bottom() > height() - 6.0 || m_terrain.size() < 2)
        return;

    painter->save();

    painter->fillRect(strip, kPanel);
    painter->setPen(QPen(kBorder, 1.0));
    painter->setBrush(Qt::NoBrush);
    painter->drawRect(strip);

    // Общая шкала по всей поверхности: один и тот же диапазон для всех
    // срезов, поэтому малый перепад высот на отдельном срезе не растягивается
    // на всю высоту полосы и не выглядит как сильные неровности.
    const double tMin = m_terrainGlobalMin;
    const double tMax = m_terrainGlobalMax;
    const double span = std::max(tMax - tMin, 1.0e-9);
    const int n = m_terrain.size();

    QPolygonF polygon;
    polygon << QPointF(strip.left(), strip.bottom());
    for (int i = 0; i < n; ++i) {
        const double x =
            strip.left() + static_cast<double>(i) / static_cast<double>(n - 1) * strip.width();
        const double y =
            strip.bottom() - (m_terrain[i] - tMin) / span * (strip.height() - 6.0) - 3.0;
        polygon << QPointF(x, y);
    }
    polygon << QPointF(strip.right(), strip.bottom());

    painter->setPen(QPen(kTerrainLine, 1.0));
    painter->setBrush(kTerrainFill);
    painter->drawPolygon(polygon);

    QFont f = painter->font();
    f.setPointSizeF(8.0);
    useTabularFigures(f);
    painter->setFont(f);
    painter->setPen(kTextDim);
    painter->drawText(QRectF(strip.left() + 4.0, strip.top() - 17.0, strip.width() - 8.0, 15.0),
                      Qt::AlignLeft | Qt::AlignVCenter,
                      QStringLiteral("Рельеф h(y), м · общая шкала по всей поверхности"));

    painter->drawText(
        QRectF(strip.left() + 4.0, strip.top() + 2.0, strip.width() - 8.0, 14.0),
        Qt::AlignRight | Qt::AlignTop,
        QStringLiteral("%1 … %2 м").arg(numfmt::number(tMin, 1)).arg(numfmt::number(tMax, 1)));

    painter->restore();
}

void FieldMapItem::drawObjects(QPainter* painter, const QRectF& plot) const
{
    if (m_objects.isEmpty() || !(m_yMax > m_yMin) || !(m_zMax > m_zMin))
        return;
    if (plot.width() < 2.0 || plot.height() < 2.0)
        return;

    auto mapPoint = [&](const QPointF& p) {
        const double y = p.x();
        const double zp = p.y();
        const double z = m_zAbsolute ? axisZFor(y, zp) : zp;
        const double px = plot.left() + (y - m_yMin) / (m_yMax - m_yMin) * plot.width();
        const double py = plot.bottom() - (z - m_zMin) / (m_zMax - m_zMin) * plot.height();
        return QPointF(px, py);
    };

    painter->save();
    painter->setClipRect(plot.adjusted(0.0, 0.0, 1.0, 1.0));
    auto buildPath = [&](const QVector<ObjectContour>& contours, bool& allClosed) {
        QPainterPath path;
        allClosed = true;
        for (const ObjectContour& c : contours) {
            if (c.points.size() < 2)
                continue;
            allClosed = allClosed && c.closed;
            path.moveTo(mapPoint(c.points.first()));
            for (int i = 1; i < c.points.size(); ++i)
                path.lineTo(mapPoint(c.points[i]));
            if (c.closed)
                path.closeSubpath();
        }
        return path;
    };
    for (const SliceObject& obj : m_objects) {
        bool allClosed = true;
        QPainterPath path = buildPath(obj.contours, allClosed);
        if (!path.isEmpty()) {
            if (allClosed) {
                path.setFillRule(Qt::OddEvenFill);
                painter->setPen(Qt::NoPen);
                // Лёгкая тёмная тонировка и диагональная штриховка отделяют
                // материал стен от воздуха внутри арки и снаружи, не перекрывая
                // цвета шкалы Turbo под объектом.
                painter->setBrush(obj.opaque ? QColor(12, 16, 22, 65) : QColor(12, 16, 22, 35));
                painter->drawPath(path);
                QBrush hatch(obj.opaque ? QColor(255, 220, 160, 75) : QColor(255, 255, 255, 65),
                             Qt::BDiagPattern);
                painter->setBrush(hatch);
                painter->drawPath(path);
            }
            // Двухслойный контрастный контур (как у перекрестия и маркеров):
            // тёмная подложка 3 px + яркая линия 1.5 px поверх читаются на
            // любом участке шкалы, включая ярко-красный и жёлтый.
            painter->setBrush(Qt::NoBrush);
            QPen haloPen(QColor(10, 14, 20, 215), 3.0, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin);
            painter->setPen(haloPen);
            painter->drawPath(path);

            const QColor stroke =
                obj.opaque ? QColor(255, 214, 140, 245) : QColor(245, 250, 255, 245);
            QPen strokePen(stroke, 1.5, obj.opaque ? Qt::SolidLine : Qt::DashLine, Qt::RoundCap,
                           Qt::RoundJoin);
            if (!obj.opaque)
                strokePen.setDashPattern({5.0, 3.0});
            painter->setPen(strokePen);
            painter->drawPath(path);
        }

        // Окна МКД — отдельные прямоугольники/стёкла: полупрозрачная
        // голубая заливка и сплошной контур, чтобы на срезе через фасад
        // читались вырезы в бетоне, а не сплошная штриховка стены.
        bool glassClosed = true;
        QPainterPath glassPath = buildPath(obj.glassContours, glassClosed);
        if (!glassPath.isEmpty()) {
            glassPath.setFillRule(Qt::OddEvenFill);
            painter->setPen(Qt::NoPen);
            painter->setBrush(QColor(120, 200, 255, 78));
            painter->drawPath(glassPath);
            QPen glassHalo(QColor(8, 24, 40, 210), 2.6, Qt::SolidLine, Qt::RoundCap, Qt::RoundJoin);
            painter->setBrush(Qt::NoBrush);
            painter->setPen(glassHalo);
            painter->drawPath(glassPath);
            QPen glassPen(QColor(155, 225, 255, 245), 1.4, Qt::SolidLine, Qt::RoundCap,
                          Qt::RoundJoin);
            painter->setPen(glassPen);
            painter->drawPath(glassPath);
        }
    }
    painter->restore();
}

void FieldMapItem::drawColorbar(QPainter* painter, const QRectF& plot) const
{
    const QRectF bar(plot.right() + 20.0, plot.top() + 22.0, 18.0, plot.height() * 0.68);
    if (bar.right() > width() - 8.0)
        return;

    painter->save();

    // Легенду строим так же, как и карту: попиксельно через turboRgb.
    // QLinearGradient в Qt рендерится в другом цветовом пространстве и даёт
    // приглушённые цвета, не совпадающие с картой.
    const int legendW = std::max(1, static_cast<int>(std::lround(bar.width())));
    const int steps = std::max(2, static_cast<int>(std::lround(bar.height())));
    QImage legend(legendW, steps, QImage::Format_ARGB32);
    for (int row = 0; row < steps; ++row) {
        const double t = 1.0 - static_cast<double>(row) / (steps - 1);
        const QRgb rgb = colormap::turboRgb(t);
        for (int col = 0; col < legendW; ++col)
            legend.setPixel(col, row, rgb);
    }
    painter->setRenderHint(QPainter::SmoothPixmapTransform, false);
    painter->drawImage(bar.topLeft(), legend);
    painter->restore();

    // Кисть обязательна: без неё drawRect закрасит легенду текущей кистью
    // (после drawTerrain в ней остаётся полупрозрачная заливка рельефа).
    painter->setPen(QPen(kBorder, 1.0));
    painter->setBrush(Qt::NoBrush);
    painter->drawRect(bar);

    QFont f = painter->font();
    f.setPointSizeF(8.0);
    useTabularFigures(f);
    painter->setFont(f);

    const double range = m_maxDb - m_minDb;
    if (range > 0.0) {
        const double step = niceStep(range, 6);
        const double start = std::ceil(m_minDb / step) * step;

        for (double value = start; value <= m_maxDb + 1.0e-9; value += step) {
            const double y = bar.bottom() - (value - m_minDb) / range * bar.height();

            painter->setPen(kTextDim);
            painter->drawLine(QPointF(bar.right(), y), QPointF(bar.right() + 4.0, y));
            painter->drawText(QRectF(bar.right() + 11.0, y - 8.0, 46.0, 16.0),
                              Qt::AlignLeft | Qt::AlignVCenter, formatTick(value, step));
        }
    }

    painter->setPen(kText);
    // Подпись величины, а не просто «дБ»: на карте сразу видно, что
    // показано — поле, множитель F или потери. Ширина ограничена полосой
    // справа от поля, поэтому backend присылает короткий вариант.
    painter->drawText(QRectF(bar.left() - 10.0, bar.top() - 18.0, width() - bar.left() + 2.0, 16.0),
                      Qt::AlignLeft | Qt::AlignVCenter, m_modeTitle);
}

QString FieldMapItem::modeNoteText() const
{
    if (m_attenuation) {
        return QStringLiteral("к свободному полю\n"
                              "серый фон — F не определён\n"
                              "(опорное поле < −%1 дБ от макс.)")
            .arg(m_dynamicRangeDb);
    }
    if (m_loss) {
        return QStringLiteral("потери свободного\n"
                              "пространства + ослабление");
    }
    // В режиме «Поле» важно сразу назвать точку отсчёта: 0 дБ — это
    // максимум апертуры в плоскости источника, а не изотропный
    // излучатель и не пик на текущем срезе.
    return QStringLiteral("0 дБ — пик апертуры\n"
                          "в плоскости источника;\n"
                          "убывает с дальностью");
}

QRectF FieldMapItem::modeNoteRect(const QRectF& plot, const QFont& baseFont) const
{
    const QRectF bar(plot.right() + 20.0, plot.top() + 22.0, 18.0, plot.height() * 0.68);
    if (bar.right() > width() - 8.0)
        return {};

    // Ширина — по самой длинной строке с небольшим запасом, а не на весь
    // правый угол: короткое пояснение не должно закрывать поле.
    QFont f = baseFont;
    f.setPointSizeF(8.0);
    useTabularFigures(f);
    const QFontMetricsF metrics(f);
    double textWidth = 0.0;
    const QStringList lines = modeNoteText().split(QLatin1Char('\n'));
    for (const QString& line : lines)
        textWidth = std::max(textWidth, metrics.horizontalAdvance(line));
    const double noteWidth = std::ceil(textWidth) + 18.0;
    const double height = m_loss ? 32.0 : 46.0;
    const double right = width() - 12.0;
    return QRectF(right - noteWidth, bar.bottom() + 8.0, noteWidth, height);
}

void FieldMapItem::drawModeNote(QPainter* painter, const QRectF& plot) const
{
    QFont f = painter->font();
    f.setPointSizeF(8.0);
    useTabularFigures(f);
    const QRectF note = modeNoteRect(plot, f);
    if (note.isEmpty())
        return;

    const QString text = modeNoteText();

    painter->save();
    // Подложка перекрывает линию источника, если та проходит через
    // пояснение; текст при этом остаётся читаемым.
    const QRectF panel = note.adjusted(-6.0, -4.0, 6.0, 4.0);
    painter->setPen(QPen(QColor(58, 64, 74, 220), 1.0));
    painter->setBrush(QColor(20, 22, 26, 215));
    painter->drawRoundedRect(panel, 4.0, 4.0);

    painter->setFont(f);
    painter->setPen(kTextDim);
    painter->drawText(note, Qt::AlignHCenter | Qt::AlignTop, text);
    painter->restore();
}

void FieldMapItem::drawPlaceholder(QPainter* painter) const
{
    QFont f = painter->font();
    f.setPointSizeF(12.0);
    painter->setFont(f);
    painter->setPen(kTextDim);
    painter->drawText(boundingRect(), Qt::AlignCenter,
                      QStringLiteral("Задайте параметры и нажмите «Рассчитать»"));
}
