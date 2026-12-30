#include "profileitem.h"

#include "numfmt.h"

#include <QCursor>
#include <QFont>
#include <QFontMetrics>
#include <QHoverEvent>
#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QVector>
#include <QWheelEvent>

#include <algorithm>
#include <cmath>
#include <limits>

namespace {

const QColor kBg(20, 22, 26);
const QColor kPanel(30, 33, 39);
const QColor kBorder(58, 64, 74);
const QColor kText(230, 232, 236);
const QColor kTextDim(154, 163, 175);
const QColor kGrid(255, 255, 255, 28);
const QColor kZero(255, 255, 255, 95);

constexpr double kInvalidDb = -119.0;

bool validValue(double v)
{
    return std::isfinite(v) && v > kInvalidDb;
}

// Цвета кривых: различимы на тёмном фоне и не спорят с акцентом интерфейса.
QColor curveColor(int index)
{
    static const QColor palette[8] = {
        QColor(77, 163, 255),  QColor(255, 183, 77), QColor(129, 199, 132), QColor(229, 115, 115),
        QColor(186, 104, 200), QColor(77, 208, 225), QColor(255, 213, 79),  QColor(161, 136, 127),
    };
    return palette[(index < 0 ? 0 : index) % 8];
}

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
    return numfmt::signedNumber(value, numfmt::decimalsForStep(step));
}

// Табличные (одинаковой ширины) цифры: числа не «пляшут» при перерисовке.
void useTabularFigures(QFont& font)
{
    font.setFeature("tnum", 1);
}

} // namespace

ProfileItem::ProfileItem(QQuickItem* parent)
    : QQuickPaintedItem(parent)
{
    setAntialiasing(true);
    setOpaquePainting(true);
    setAcceptedMouseButtons(Qt::LeftButton);
    setAcceptHoverEvents(true);
    setCursor(Qt::OpenHandCursor);
}

void ProfileItem::rebuildCurves()
{
    m_curves.clear();
    m_curves.reserve(m_profiles.size());
    for (const QVariant& item : m_profiles) {
        const QVariantMap meta = item.toMap();
        const QVariantList axisList = meta.value(QStringLiteral("axis")).toList();
        const QVariantList valueList = meta.value(QStringLiteral("values")).toList();
        if (axisList.size() < 2 || valueList.size() != axisList.size())
            continue;

        Curve c;
        c.meta = meta;
        c.axis.reserve(axisList.size());
        c.values.reserve(valueList.size());
        for (int i = 0; i < axisList.size(); ++i) {
            c.axis.append(axisList[i].toDouble());
            c.values.append(valueList[i].toDouble());
        }

        const QVariantList smoothAxis = meta.value(QStringLiteral("smoothAxis")).toList();
        const QVariantList smoothValues = meta.value(QStringLiteral("smoothValues")).toList();
        if (smoothAxis.size() >= 2 && smoothValues.size() == smoothAxis.size()) {
            c.smoothAxis.reserve(smoothAxis.size());
            c.smoothValues.reserve(smoothValues.size());
            for (int i = 0; i < smoothAxis.size(); ++i) {
                c.smoothAxis.append(smoothAxis[i].toDouble());
                c.smoothValues.append(smoothValues[i].toDouble());
            }
        }

        const QVariantList bands = meta.value(QStringLiteral("objectBands")).toList();
        for (const QVariant& bandVar : bands) {
            const QVariantMap band = bandVar.toMap();
            const double from = band.value(QStringLiteral("from")).toDouble();
            const double to = band.value(QStringLiteral("to")).toDouble();
            if (std::isfinite(from) && std::isfinite(to) && to > from)
                c.objectBands.append(qMakePair(from, to));
        }
        m_curves.append(c);
    }
}

void ProfileItem::setProfiles(const QVariantList& profiles)
{
    // Набор кривых определяется парой (ориентация, координата): при
    // пересчёте поля значения меняются, а сами кривые остаются теми же —
    // тогда зум сохраняем. Добавили или убрали профиль — сбрасываем.
    bool sameSet = (m_profiles.size() == profiles.size());
    for (int i = 0; sameSet && i < static_cast<int>(profiles.size()); ++i) {
        const QVariantMap a = m_profiles[i].toMap();
        const QVariantMap b = profiles[i].toMap();
        if (a.value(QStringLiteral("orientation")) != b.value(QStringLiteral("orientation")) ||
            std::abs(a.value(QStringLiteral("fixed")).toDouble() -
                     b.value(QStringLiteral("fixed")).toDouble()) > 1.0e-9) {
            sameSet = false;
        }
    }
    if (!sameSet)
        resetZoom();

    m_profiles = profiles;
    rebuildCurves();
    update();
    emit profilesChanged();
}

void ProfileItem::setTitle(const QString& t)
{
    if (m_title == t)
        return;
    m_title = t;
    update();
    emit titleChanged();
}

void ProfileItem::setSmooth(bool on)
{
    if (m_smooth == on)
        return;
    m_smooth = on;
    update();
    emit smoothChanged();
}

void ProfileItem::resetZoom()
{
    m_zoomC0 = 0.0;
    m_zoomC1 = 1.0;
    m_zoomV0 = 0.0;
    m_zoomV1 = 1.0;
}

void ProfileItem::setValueMin(double v)
{
    if (qFuzzyCompare(m_valueMin, v))
        return;
    m_valueMin = v;
    update();
    emit rangeChanged();
}

void ProfileItem::setValueMax(double v)
{
    if (qFuzzyCompare(m_valueMax, v))
        return;
    m_valueMax = v;
    update();
    emit rangeChanged();
}

void ProfileItem::setUseDisplayRange(bool on)
{
    if (m_useDisplayRange == on)
        return;
    m_useDisplayRange = on;
    update();
    emit rangeChanged();
}

void ProfileItem::paint(QPainter* painter)
{
    painter->setRenderHint(QPainter::Antialiasing, true);
    painter->fillRect(boundingRect(), kBg);

    m_haveView = false;

    if (m_profiles.isEmpty()) {
        drawPlaceholder(painter);
        return;
    }

    // Кривые уже разобраны в setProfiles: здесь только рисуем по готовым
    // массивам, чтобы наведение мыши не разбирало QVariant-списки заново.
    const QVector<Curve>& curves = m_curves;

    if (curves.isEmpty()) {
        drawPlaceholder(painter);
        return;
    }

    const QVariantMap first = curves.first().meta;

    // Единая точность подписи закреплённой координаты (Y или Z/Z′): минимум
    // один знак, но для узла сетки 12.375 или близких кривых добавляем знаки,
    // чтобы подпись не округляла координату и различала соседние кривые.
    // Больше трёх знаков (миллиметры) не показываем: координата из правого
    // клика приходит сырой дробью, а поле меню профиля задаёт её с точностью
    // до трёх знаков.
    constexpr int kMaxFixedDecimals = 3;
    constexpr int kMaxAxisDecimals = 9;
    int fixedDecimals = 1;
    QVector<double> fixedValues;
    fixedValues.reserve(curves.size());
    for (const Curve& c : curves) {
        const double fixedValue = c.meta.value(QStringLiteral("fixed")).toDouble();
        if (!std::isfinite(fixedValue))
            continue;
        fixedValues.append(fixedValue);
        fixedDecimals = std::max(
            fixedDecimals, numfmt::decimalsForValue(fixedValue, 1, kMaxFixedDecimals));
    }
    std::sort(fixedValues.begin(), fixedValues.end());
    for (int i = 1; i < fixedValues.size(); ++i) {
        const double gap = fixedValues[i] - fixedValues[i - 1];
        if (!(gap > 0.0))
            continue;
        while (fixedDecimals < kMaxFixedDecimals &&
               std::pow(10.0, -fixedDecimals) > gap)
            ++fixedDecimals;
    }

    // Вертикальный профиль (F от Z′) рисуем «лёжа»: высота — по вертикали,
    // множитель ослабления — по горизонтали, как на карте поля.
    const bool swapped =
        (first.value(QStringLiteral("orientation")).toString() == QStringLiteral("vertical"));

    const qreal left = 82.0;
    const qreal right = 30.0;
    const qreal top = 62.0;
    const qreal bottom = 74.0;

    QRectF plot(left, top, width() - left - right, height() - top - bottom);
    if (plot.width() < 60.0 || plot.height() < 60.0)
        return;

    // Ось координаты (Z′ или Y) — общая для всех кривых окна.
    double cMin = 1.0e300;
    double cMax = -1.0e300;
    for (const Curve& c : curves) {
        double a = c.axis.first();
        double b = c.axis.last();
        if (b < a)
            std::swap(a, b);
        cMin = std::min(cMin, a);
        cMax = std::max(cMax, b);
    }
    if (!(cMax > cMin))
        cMax = cMin + 1.0;

    double dataMin = 1.0e300;
    double dataMax = -1.0e300;
    bool anyValid = false;
    for (const Curve& c : curves) {
        for (double v : c.values) {
            if (!validValue(v))
                continue;
            dataMin = std::min(dataMin, v);
            dataMax = std::max(dataMax, v);
            anyValid = true;
        }
    }

    const bool attenuation = first.value(QStringLiteral("attenuation")).toBool();
    const bool loss = first.value(QStringLiteral("loss")).toBool();
    const bool single = (curves.size() == 1);

    // Ось значений (дБ).
    double vMin = dataMin;
    double vMax = dataMax;
    if (!anyValid) {
        vMin = -120.0;
        vMax = 0.0;
    } else {
        // Для множителя ослабления полезно всегда видеть уровень 0 дБ.
        if (attenuation && vMin > 0.0)
            vMin = 0.0;
        if (attenuation && vMax < 0.0)
            vMax = 0.0;
        if (!(vMax > vMin)) {
            vMin -= 1.0;
            vMax += 1.0;
        }
        const double pad = 0.06 * (vMax - vMin);
        vMin -= pad;
        vMax += pad;
    }

    // Если задан диапазон цветовой шкалы карты, рисуем профиль в тех же
    // пределах: иначе кривая уходит за легенду (выбросы у края луча).
    const bool useRange = m_useDisplayRange && m_valueMax > m_valueMin;
    if (useRange) {
        vMin = m_valueMin;
        vMax = m_valueMax;
        // Шкала карты — это 1–99-й процентили среза, округлённые до 5 дБ,
        // а не абсолютный максимум. Узкий пик (ось луча) может оказаться
        // выше шкалы, и тогда главный уровень уходил за верх графика.
        // Расширяем окно до данных профиля: сверху — в «Поле» и «Потерях»,
        // снизу — в «Потерях», где меньшее значение и есть максимум сигнала.
        // Глубокие нули «Поля»/«F» и выбросы F выше +6 дБ шкалу не
        // растягивают: для них остаётся пометка «вне шкалы».
        if (anyValid) {
            const double span = std::max(vMax - vMin, 1.0);
            const double pad = 0.04 * span;
            if (!attenuation && dataMax > vMax + 0.5)
                vMax = dataMax + pad;
            if (loss && dataMin < vMin - 0.5)
                vMin = dataMin - pad;
        }
    }

    // Насколько кривые выходят за пределы шкалы.
    const bool clippedTop = anyValid && dataMax > vMax + 0.5;
    const bool clippedBottom = anyValid && dataMin < vMin - 0.5;

    // База для масштабирования — границы без учёта зума. Кэшируем её и
    // прямоугольник графика: по ним колесо и панорама пересчитывают окно,
    // не повторяя разбор профиля.
    m_plot = plot;
    m_swapped = swapped;
    m_baseC0 = cMin;
    m_baseC1 = cMax;
    m_baseV0 = vMin;
    m_baseV1 = vMax;
    m_haveView = true;

    // Окно зума — доли базового диапазона.
    const double cSpan = cMax - cMin;
    const double vSpan = vMax - vMin;
    cMin = m_baseC0 + m_zoomC0 * cSpan;
    cMax = m_baseC0 + m_zoomC1 * cSpan;
    vMin = m_baseV0 + m_zoomV0 * vSpan;
    vMax = m_baseV0 + m_zoomV1 * vSpan;

    // mapC — положение точки оси координат, mapV — оси значений.
    auto mapC = [&](double v) {
        return swapped ? plot.bottom() - (v - cMin) / (cMax - cMin) * plot.height()
                       : plot.left() + (v - cMin) / (cMax - cMin) * plot.width();
    };
    auto mapV = [&](double v) {
        return swapped ? plot.left() + (v - vMin) / (vMax - vMin) * plot.width()
                       : plot.bottom() - (v - vMin) / (vMax - vMin) * plot.height();
    };

    painter->fillRect(plot, kPanel);

    QFont f = painter->font();
    f.setPointSizeF(8.5);
    f.setBold(false);
    useTabularFigures(f);
    painter->setFont(f);

    // Сетка и подписи по оси координаты.
    const double cStep = niceStep(cMax - cMin, swapped ? 7 : 8);
    const int cDecimals = numfmt::decimalsForStep(cStep, kMaxAxisDecimals);
    const int hoverDecimals =
        std::clamp(std::max(2, cDecimals + 1), 2, kMaxAxisDecimals);
    for (double v = std::ceil(cMin / cStep) * cStep; v <= cMax + 1.0e-9; v += cStep) {
        const double p = mapC(v);
        painter->setPen(QPen(kGrid, 1.0, Qt::DotLine));
        if (swapped)
            painter->drawLine(QPointF(plot.left(), p), QPointF(plot.right(), p));
        else
            painter->drawLine(QPointF(p, plot.top()), QPointF(p, plot.bottom()));
        painter->setPen(kTextDim);
        if (swapped)
            painter->drawText(QRectF(plot.left() - 58.0, p - 8.0, 52.0, 16.0),
                              Qt::AlignRight | Qt::AlignVCenter, formatTick(v, cStep));
        else
            painter->drawText(QRectF(p - 40.0, plot.bottom() + 4.0, 80.0, 16.0),
                              Qt::AlignHCenter | Qt::AlignTop, formatTick(v, cStep));
    }

    // Сетка и подписи по оси значений.
    const double vStep = niceStep(vMax - vMin, swapped ? 8 : 7);
    for (double v = std::ceil(vMin / vStep) * vStep; v <= vMax + 1.0e-9; v += vStep) {
        const double p = mapV(v);
        painter->setPen(QPen(kGrid, 1.0, Qt::DotLine));
        if (swapped)
            painter->drawLine(QPointF(p, plot.top()), QPointF(p, plot.bottom()));
        else
            painter->drawLine(QPointF(plot.left(), p), QPointF(plot.right(), p));
        painter->setPen(kTextDim);
        if (swapped)
            painter->drawText(QRectF(p - 40.0, plot.bottom() + 4.0, 80.0, 16.0),
                              Qt::AlignHCenter | Qt::AlignTop, formatTick(v, vStep));
        else
            painter->drawText(QRectF(plot.left() - 62.0, p - 8.0, 54.0, 16.0),
                              Qt::AlignRight | Qt::AlignVCenter, formatTick(v, vStep));
    }

    if (attenuation && vMin < 0.0 && vMax > 0.0) {
        painter->setPen(QPen(kZero, 1.0, Qt::DashLine));
        const double p = mapV(0.0);
        if (swapped)
            painter->drawLine(QPointF(p, plot.top()), QPointF(p, plot.bottom()));
        else
            painter->drawLine(QPointF(plot.left(), p), QPointF(plot.right(), p));
    }

    painter->setPen(QPen(kBorder, 1.0));
    painter->drawRect(plot);

    // Полосы пересечения линии профиля с объектами: показывают стенки
    // тоннеля/границы объекта, через которые проходит профиль.
    painter->save();
    painter->setClipRect(plot.adjusted(1.0, 1.0, -1.0, -1.0));
    for (int ci = 0; ci < static_cast<int>(curves.size()); ++ci) {
        const Curve& c = curves[ci];
        if (c.objectBands.isEmpty())
            continue;
        const QColor base = curveColor(ci);
        QColor fill = base;
        fill.setAlpha(36);
        QColor stroke = base;
        stroke.setAlpha(125);
        for (const auto& band : c.objectBands) {
            const double p0 = mapC(band.first);
            const double p1 = mapC(band.second);
            if (swapped) {
                const double y0 = std::min(p0, p1);
                const double y1 = std::max(p0, p1);
                const QRectF r(plot.left(), y0, plot.width(), y1 - y0);
                painter->fillRect(r, fill);
                painter->setPen(QPen(stroke, 1.0));
                painter->drawLine(QPointF(r.left(), y0), QPointF(r.right(), y0));
                painter->drawLine(QPointF(r.left(), y1), QPointF(r.right(), y1));
            } else {
                const double x0 = std::min(p0, p1);
                const double x1 = std::max(p0, p1);
                const QRectF r(x0, plot.top(), x1 - x0, plot.height());
                painter->fillRect(r, fill);
                painter->setPen(QPen(stroke, 1.0));
                painter->drawLine(QPointF(x0, r.top()), QPointF(x0, r.bottom()));
                painter->drawLine(QPointF(x1, r.top()), QPointF(x1, r.bottom()));
            }
        }
    }
    painter->restore();

    // Кривые профилей. Разрывы в точках, где множитель не определён.
    painter->save();
    painter->setClipRect(plot.adjusted(0.0, 0.0, -1.0, -1.0));
    for (int ci = 0; ci < static_cast<int>(curves.size()); ++ci) {
        const Curve& c = curves[ci];
        const QColor color = curveColor(ci);
        const bool useSmooth =
            m_smooth && c.smoothAxis.size() >= 2 && c.smoothValues.size() == c.smoothAxis.size();
        const QVector<double>& drawAxis = useSmooth ? c.smoothAxis : c.axis;
        const QVector<double>& drawValues = useSmooth ? c.smoothValues : c.values;

        painter->setPen(QPen(color, 1.6));
        QPainterPath path;
        bool started = false;
        for (int i = 0; i < static_cast<int>(drawAxis.size()); ++i) {
            if (!validValue(drawValues[i])) {
                started = false;
                continue;
            }
            const double v = std::clamp(drawValues[i], vMin, vMax);
            const QPointF pt(swapped ? mapV(v) : mapC(drawAxis[i]),
                             swapped ? mapC(drawAxis[i]) : mapV(v));
            if (!started) {
                path.moveTo(pt);
                started = true;
            } else {
                path.lineTo(pt);
            }
        }
        painter->drawPath(path);

        // При включённом сглаживании поверх кривой показываем исходные
        // расчётные узлы. На плотной сетке (соседние узлы ближе ~5.5 px)
        // точки слились бы в линию, поэтому их скрываем; при сильном
        // приближении они снова появляются.
        if (useSmooth && c.axis.size() >= 2) {
            const double pixelSpan = std::abs(mapC(c.axis.last()) - mapC(c.axis.first()));
            const double spacing = pixelSpan / static_cast<double>(c.axis.size() - 1);
            if (spacing >= 5.5) {
                QColor markerColor = color;
                markerColor.setAlpha(spacing < 9.0 ? 135 : 215);
                painter->setPen(Qt::NoPen);
                painter->setBrush(markerColor);
                for (int i = 0; i < static_cast<int>(c.axis.size()); ++i) {
                    if (!validValue(c.values[i]))
                        continue;
                    const double v = std::clamp(c.values[i], vMin, vMax);
                    const QPointF pt(swapped ? mapV(v) : mapC(c.axis[i]),
                                     swapped ? mapC(c.axis[i]) : mapV(v));
                    painter->drawEllipse(pt, 2.2, 2.2);
                }
                painter->setBrush(Qt::NoBrush);
            }
        }
    }
    painter->restore();

    painter->setPen(kText);
    // Подпись оси значений зависит от выбранной величины: просто «дБ»
    // не говорит, что именно отложено — поле, множитель F или потери.
    const QString valueAxisLabel =
        attenuation ? QStringLiteral("Множитель ослабления, дБ")
                    : loss ? QStringLiteral("Потери, дБ") : QStringLiteral("Поле, дБ");
    if (swapped) {
        // Подпись оси координат — вдоль левого края, величины — под осью дБ.
        painter->save();
        painter->translate(plot.left() - 78.0, plot.top() + 10.0);
        painter->rotate(-90.0);
        painter->drawText(QRectF(-plot.height(), 0.0, plot.height(), 18.0),
                          Qt::AlignLeft | Qt::AlignVCenter,
                          first.value(QStringLiteral("axisLabel")).toString());
        painter->restore();

        painter->drawText(QRectF(plot.left(), plot.bottom() + 26.0, plot.width(), 18.0),
                          Qt::AlignHCenter | Qt::AlignTop, valueAxisLabel);
    } else {
        painter->drawText(QRectF(plot.left(), plot.bottom() + 28.0, plot.width(), 18.0),
                          Qt::AlignHCenter | Qt::AlignTop,
                          first.value(QStringLiteral("axisLabel")).toString());

        painter->save();
        painter->translate(plot.left() - 62.0, plot.top() + 10.0);
        painter->rotate(-90.0);
        painter->drawText(QRectF(-plot.height(), 0.0, plot.height(), 18.0),
                          Qt::AlignLeft | Qt::AlignVCenter, valueAxisLabel);
        painter->restore();
    }

    QFont titleFont = painter->font();
    titleFont.setPointSizeF(11.0);
    titleFont.setBold(true);
    painter->setFont(titleFont);
    painter->setPen(kText);
    QString title = m_title;
    if (title.isEmpty())
        title = first.value(QStringLiteral("title")).toString();
    if (title.isEmpty())
        title = QStringLiteral("Профиль");
    if (curves.size() > 1)
        title += QStringLiteral(" · кривых: %1").arg(curves.size());
    painter->drawText(QRectF(16.0, 10.0, width() - 32.0, 22.0), Qt::AlignLeft | Qt::AlignVCenter,
                      title);

    QFont subFont = painter->font();
    subFont.setPointSizeF(8.5);
    subFont.setBold(false);
    useTabularFigures(subFont);
    painter->setFont(subFont);
    painter->setPen(kTextDim);

    const double fixed = first.value(QStringLiteral("fixed")).toDouble();
    const QString fixedLabel = first.value(QStringLiteral("fixedLabel")).toString();
    const double x = first.value(QStringLiteral("x")).toDouble();
    QString subtitle;
    if (single) {
        subtitle = QStringLiteral("%1 = %2 м · x = %3 м")
                       .arg(fixedLabel)
                       .arg(numfmt::number(fixed, fixedDecimals))
                       .arg(numfmt::number(x, 1));
    } else {
        // У нескольких кривых закреплённая координата своя у каждой — она
        // подписана в легенде, а здесь остаётся только общий разрез.
        subtitle = QStringLiteral("x = %1 м").arg(numfmt::number(x, 1));
    }
    if (attenuation)
        subtitle += QStringLiteral(" · F — к свободному полю в той же точке");
    else if (loss)
        subtitle += QStringLiteral(" · L — потери, дБ (меньше — лучше)");
    // Дальность x в подзаголовке уже показывает, к какому сечению относится
    // кривая; отдельную пометку «предварительный кадр» не пишем.
    painter->drawText(QRectF(16.0, 30.0, width() - 32.0, 18.0), Qt::AlignLeft | Qt::AlignVCenter,
                      subtitle);

    // Для одной кривой — экстремумы по краям графика. Для нескольких —
    // легенда: где какая координата и какой у кривой максимум.
    if (anyValid && single) {
        const QString maxText =
            clippedTop
                ? QStringLiteral("макс %1 дБ (вне шкалы)").arg(numfmt::signedNumber(dataMax, 1))
                : QStringLiteral("макс %1 дБ").arg(numfmt::signedNumber(dataMax, 1));
        const QString minText =
            clippedBottom
                ? QStringLiteral("мин %1 дБ (вне шкалы)").arg(numfmt::signedNumber(dataMin, 1))
                : QStringLiteral("мин %1 дБ").arg(numfmt::signedNumber(dataMin, 1));

        painter->drawText(QRectF(plot.right() - 260.0, plot.top() + 4.0, 256.0, 16.0),
                          Qt::AlignRight | Qt::AlignTop, maxText);
        if (swapped)
            painter->drawText(QRectF(plot.left() + 6.0, plot.top() + 4.0, 256.0, 16.0),
                              Qt::AlignLeft | Qt::AlignTop, minText);
        else
            painter->drawText(QRectF(plot.right() - 260.0, plot.bottom() - 20.0, 256.0, 16.0),
                              Qt::AlignRight | Qt::AlignBottom, minText);
    }

    if (curves.size() > 1 && anyValid) {
        // Легенда в правом верхнем углу графика: цветной штрих, координата
        // кривой и её максимум.
        QFont legendFont = painter->font();
        legendFont.setPointSizeF(8.5);
        legendFont.setBold(false);
        useTabularFigures(legendFont);
        painter->setFont(legendFont);

        QVector<QString> leftText;
        QVector<QString> rightText;
        qreal leftW = 0.0;
        qreal rightW = 0.0;
        for (const Curve& c : curves) {
            const QString label =
                QStringLiteral("%1 = %2 м")
                    .arg(c.meta.value(QStringLiteral("fixedLabel")).toString())
                    .arg(numfmt::number(c.meta.value(QStringLiteral("fixed")).toDouble(),
                                        fixedDecimals));

            double curveMax = -1.0e300;
            bool valid = false;
            for (double v : c.values) {
                if (v <= kInvalidDb)
                    continue;
                curveMax = std::max(curveMax, v);
                valid = true;
            }
            const QString right =
                valid ? QStringLiteral("макс %1 дБ").arg(numfmt::signedNumber(curveMax, 1))
                      : QString();

            leftW = std::max(leftW, qreal(painter->fontMetrics().horizontalAdvance(label)));
            rightW = std::max(rightW, qreal(painter->fontMetrics().horizontalAdvance(right)));
            leftText.append(label);
            rightText.append(right);
        }

        const qreal rowH = 17.0;
        const qreal swatch = 20.0;
        const qreal pad = 8.0;
        const qreal gap = 16.0;
        const qreal boxW = pad + swatch + 6.0 + leftW + gap + rightW + pad;
        const qreal boxH = pad + curves.size() * rowH + pad - 3.0;

        if (boxW + 20.0 < plot.width() && boxH + 16.0 < plot.height()) {
            const QRectF box(plot.right() - boxW - 8.0, plot.top() + 8.0, boxW, boxH);
            painter->fillRect(box, QColor(16, 18, 22, 214));
            painter->setPen(QPen(kBorder, 1.0));
            painter->drawRect(box);

            for (int ci = 0; ci < static_cast<int>(curves.size()); ++ci) {
                const qreal cy = box.top() + pad + ci * rowH + rowH * 0.5;

                painter->setPen(QPen(curveColor(ci), 2.0));
                painter->drawLine(QPointF(box.left() + pad, cy),
                                  QPointF(box.left() + pad + swatch, cy));

                painter->setPen(kText);
                painter->drawText(
                    QRectF(box.left() + pad + swatch + 6.0, cy - rowH * 0.5, leftW + 2.0, rowH),
                    Qt::AlignLeft | Qt::AlignVCenter, leftText[ci]);

                painter->setPen(kTextDim);
                painter->drawText(
                    QRectF(box.right() - pad - rightW - 2.0, cy - rowH * 0.5, rightW + 2.0, rowH),
                    Qt::AlignRight | Qt::AlignVCenter, rightText[ci]);
            }

            // Кривые рисовались до легенды, поэтому фон легенды их закрывает;
            // возвращаем шрифт подписей для индикатора зума.
            painter->setFont(subFont);
            painter->setPen(kTextDim);
        }
    }

    // Индикатор зума: без него непонятно, почему оси не совпадают со шкалой.
    const bool zoomed = m_zoomC0 > 1.0e-6 || m_zoomC1 < 1.0 - 1.0e-6 || m_zoomV0 > 1.0e-6 ||
                        m_zoomV1 < 1.0 - 1.0e-6;
    if (zoomed) {
        const double zc = 1.0 / std::max(1.0e-9, m_zoomC1 - m_zoomC0);
        const double zv = 1.0 / std::max(1.0e-9, m_zoomV1 - m_zoomV0);
        painter->setPen(kTextDim);
        painter->drawText(
            QRectF(plot.left() + 8.0, plot.bottom() - 20.0, plot.width() - 16.0, 16.0),
            Qt::AlignLeft | Qt::AlignBottom,
            QStringLiteral("масштаб ×%1 / ×%2 · двойной клик — сброс")
                .arg(numfmt::number(zc, 1))
                .arg(numfmt::number(zv, 1)));
    }

    // Курсор над графиком: лёгкое перекрестие, точки кривых при выбранной
    // координате и компактная подсказка с координатой и значением.
    if (m_hoverInside && !m_dragging && plot.contains(m_hoverPos)) {
        const QPointF hp(std::clamp(m_hoverPos.x(), plot.left(), plot.right()),
                         std::clamp(m_hoverPos.y(), plot.top(), plot.bottom()));
        const double coord = swapped
                                 ? cMin + (plot.bottom() - hp.y()) / plot.height() * (cMax - cMin)
                                 : cMin + (hp.x() - plot.left()) / plot.width() * (cMax - cMin);

        // Значение кривой при координате coord (линейно между соседними
        // точками выбранной серии — сглаженной или исходной).
        auto valueAtCoord = [&](const Curve& curve) {
            const bool smoothCurve = m_smooth && curve.smoothAxis.size() >= 2 &&
                                     curve.smoothValues.size() == curve.smoothAxis.size();
            const QVector<double>& xs = smoothCurve ? curve.smoothAxis : curve.axis;
            const QVector<double>& ys = smoothCurve ? curve.smoothValues : curve.values;
            bool hasPrev = false;
            bool hasAny = false;
            double prevX = 0.0;
            double prevY = 0.0;
            double nearest = 0.0;
            double nearestDist = 1.0e300;
            for (int i = 0; i < static_cast<int>(xs.size()); ++i) {
                if (!validValue(ys[i])) {
                    hasPrev = false;
                    continue;
                }
                const double px = xs[i];
                const double py = ys[i];
                hasAny = true;
                const double dist = std::abs(px - coord);
                if (dist < nearestDist) {
                    nearestDist = dist;
                    nearest = py;
                }
                if (hasPrev && coord >= prevX && coord <= px) {
                    return px > prevX ? prevY + (py - prevY) * (coord - prevX) / (px - prevX) : py;
                }
                prevX = px;
                prevY = py;
                hasPrev = true;
            }
            return hasAny ? nearest : std::numeric_limits<double>::quiet_NaN();
        };

        const QString axisName =
            first.value(QStringLiteral("axisLabel")).toString().section(QLatin1Char(','), 0, 0);
        QVector<double> hoverValues;
        hoverValues.reserve(curves.size());
        bool anyHoverValue = false;
        for (const Curve& c : curves) {
            const double val = valueAtCoord(c);
            hoverValues.append(val);
            anyHoverValue = anyHoverValue || validValue(val);
        }

        painter->save();
        painter->setClipRect(plot.adjusted(1.0, 1.0, -1.0, -1.0));
        painter->setPen(QPen(QColor(255, 255, 255, 65), 1.0, Qt::DotLine));
        if (swapped)
            painter->drawLine(QPointF(plot.left(), hp.y()), QPointF(plot.right(), hp.y()));
        else
            painter->drawLine(QPointF(hp.x(), plot.top()), QPointF(hp.x(), plot.bottom()));

        for (int ci = 0; ci < static_cast<int>(curves.size()); ++ci) {
            const double val = hoverValues[ci];
            if (!validValue(val))
                continue;
            const double v = std::clamp(val, vMin, vMax);
            const QPointF pt(swapped ? mapV(v) : mapC(coord), swapped ? mapC(coord) : mapV(v));
            painter->setPen(QPen(kBg, 1.0));
            painter->setBrush(curveColor(ci));
            painter->drawEllipse(pt, 3.0, 3.0);
        }
        painter->restore();

        QFont tipFont = painter->font();
        tipFont.setPointSizeF(8.5);
        tipFont.setBold(false);
        useTabularFigures(tipFont);
        painter->setFont(tipFont);
        const QFontMetrics fm(tipFont);

        QVector<QString> tipLines;
        tipLines.append(QStringLiteral("%1 = %2 м")
                            .arg(axisName)
                            .arg(numfmt::number(coord, hoverDecimals)));
        for (int ci = 0; ci < static_cast<int>(curves.size()); ++ci) {
            const double val = hoverValues[ci];
            const QString valueText = validValue(val)
                                          ? QStringLiteral("%1 дБ").arg(numfmt::number(val, 1))
                                          : QStringLiteral("—");
            if (curves.size() == 1) {
                tipLines.append(valueText);
            } else {
                const Curve& c = curves[ci];
                tipLines.append(QStringLiteral("%1 = %2 м: %3")
                                    .arg(c.meta.value(QStringLiteral("fixedLabel")).toString())
                                    .arg(numfmt::number(
                                        c.meta.value(QStringLiteral("fixed")).toDouble(),
                                        fixedDecimals))
                                    .arg(valueText));
            }
        }
        if (!anyHoverValue && curves.size() > 1)
            tipLines.append(QStringLiteral("нет данных"));

        qreal tipW = 0.0;
        for (const QString& line : tipLines)
            tipW = std::max(tipW, qreal(fm.horizontalAdvance(line)));
        const qreal lineH = fm.height() + 1.0;
        const qreal pad = 6.0;
        const qreal boxW = tipW + 2.0 * pad;
        const qreal boxH = lineH * tipLines.size() + 2.0 * pad - 1.0;
        qreal boxX = hp.x() + 12.0;
        qreal boxY = hp.y() + 12.0;
        if (boxX + boxW > plot.right() - 4.0)
            boxX = hp.x() - boxW - 12.0;
        if (boxY + boxH > plot.bottom() - 4.0)
            boxY = hp.y() - boxH - 12.0;
        boxX = std::clamp(boxX, plot.left() + 4.0, std::max(plot.left() + 4.0, plot.right() - boxW - 4.0));
        boxY = std::clamp(boxY, plot.top() + 4.0, std::max(plot.top() + 4.0, plot.bottom() - boxH - 4.0));
        const QRectF box(boxX, boxY, boxW, boxH);
        painter->setPen(Qt::NoPen);
        painter->setBrush(QColor(16, 18, 22, 230));
        painter->drawRoundedRect(box, 3.0, 3.0);
        painter->setPen(QPen(kBorder, 1.0));
        painter->setBrush(Qt::NoBrush);
        painter->drawRoundedRect(box, 3.0, 3.0);
        painter->setPen(kText);
        for (int i = 0; i < tipLines.size(); ++i) {
            painter->drawText(QRectF(box.left() + pad, box.top() + pad + i * lineH,
                                     tipW + 2.0, lineH),
                              Qt::AlignLeft | Qt::AlignVCenter, tipLines[i]);
        }
    }
}

void ProfileItem::drawPlaceholder(QPainter* painter) const
{
    QFont f = painter->font();
    f.setPointSizeF(12.0);
    painter->setFont(f);
    painter->setPen(kTextDim);
    painter->drawText(boundingRect(), Qt::AlignCenter,
                      m_profiles.isEmpty()
                          ? QStringLiteral("Профилей нет — правый клик по карте 2D")
                          : QStringLiteral("Профиль недоступен"));
}

namespace {

// Сужаем/расширяем окно [z0, z1] (доли базы) вокруг точки pb.
void zoomAxis(double& z0, double& z1, double p, double factor)
{
    constexpr double kMinSpan = 1.0e-4;
    const double pb = z0 + p * (z1 - z0);
    double a = pb - (pb - z0) * factor;
    double b = pb + (z1 - pb) * factor;

    if (b - a < kMinSpan) {
        const double c = 0.5 * (a + b);
        a = c - 0.5 * kMinSpan;
        b = c + 0.5 * kMinSpan;
    }
    if (a < 0.0) {
        b -= a;
        a = 0.0;
    }
    if (b > 1.0) {
        a -= (b - 1.0);
        b = 1.0;
    }
    z0 = std::clamp(a, 0.0, 1.0 - kMinSpan);
    z1 = std::clamp(b, z0 + kMinSpan, 1.0);
}

// Сдвигаем окно на d (доли базы), не выпуская его за [0, 1].
void panAxis(double& z0, double& z1, double d)
{
    double a = z0 + d;
    double b = z1 + d;
    if (a < 0.0) {
        b -= a;
        a = 0.0;
    }
    if (b > 1.0) {
        a -= (b - 1.0);
        b = 1.0;
    }
    z0 = std::max(0.0, a);
    z1 = std::min(1.0, b);
}

} // namespace

void ProfileItem::hoverMoveEvent(QHoverEvent* event)
{
    const QPointF pos = event->position();
    const bool inside = m_haveView && m_plot.contains(pos) && !m_dragging;
    const bool changed = (inside != m_hoverInside) ||
                         (inside && (pos != m_hoverPos));
    m_hoverInside = inside;
    m_hoverPos = pos;
    if (changed)
        update();
    event->accept();
}

void ProfileItem::hoverLeaveEvent(QHoverEvent* event)
{
    if (m_hoverInside) {
        m_hoverInside = false;
        update();
    }
    event->accept();
}

void ProfileItem::wheelEvent(QWheelEvent* event)
{
    if (!m_haveView || m_plot.width() < 10.0 || m_plot.height() < 10.0) {
        event->ignore();
        return;
    }

    const QPointF pos = event->position();
    if (!m_plot.contains(pos)) {
        event->ignore();
        return;
    }

    const double steps = static_cast<double>(event->angleDelta().y()) / 120.0;
    if (steps == 0.0) {
        event->ignore();
        return;
    }
    // Колесо вверх — ближе.
    const double factor = std::pow(0.82, steps);

    // Положение курсора внутри графика: 0 — левый/нижний край.
    const double fx = (pos.x() - m_plot.left()) / m_plot.width();
    const double fy = 1.0 - (pos.y() - m_plot.top()) / m_plot.height();
    const double pC = m_swapped ? fy : fx;
    const double pV = m_swapped ? fx : fy;

    // Раздельный зум: Shift — только значения (дБ), Ctrl — только
    // координата (Z′ или Y). Без модификатора масштабируются обе оси.
    const Qt::KeyboardModifiers mods = event->modifiers();
    const bool onlyValues = mods.testFlag(Qt::ShiftModifier) && !mods.testFlag(Qt::ControlModifier);
    const bool onlyCoord = mods.testFlag(Qt::ControlModifier) && !mods.testFlag(Qt::ShiftModifier);

    if (!onlyValues)
        zoomAxis(m_zoomC0, m_zoomC1, pC, factor);
    if (!onlyCoord)
        zoomAxis(m_zoomV0, m_zoomV1, pV, factor);
    update();
    event->accept();
}

void ProfileItem::mousePressEvent(QMouseEvent* event)
{
    if (event->button() != Qt::LeftButton || !m_haveView || !m_plot.contains(event->position())) {
        event->ignore();
        return;
    }

    m_dragging = true;
    m_hoverInside = false;
    m_dragPos = event->position();
    m_dragC0 = m_zoomC0;
    m_dragC1 = m_zoomC1;
    m_dragV0 = m_zoomV0;
    m_dragV1 = m_zoomV1;
    setCursor(Qt::ClosedHandCursor);
    event->accept();
}

void ProfileItem::mouseMoveEvent(QMouseEvent* event)
{
    if (!m_dragging || m_plot.width() < 10.0 || m_plot.height() < 10.0) {
        event->ignore();
        return;
    }

    const double dx = (event->position().x() - m_dragPos.x()) / m_plot.width();
    const double dy = (event->position().y() - m_dragPos.y()) / m_plot.height();
    const double cSpan = m_dragC1 - m_dragC0;
    const double vSpan = m_dragV1 - m_dragV0;

    // Тянем содержимое за курсором: окно едет в противоположную сторону.
    const double dC = m_swapped ? dy * cSpan : -dx * cSpan;
    const double dV = m_swapped ? -dx * vSpan : dy * vSpan;

    m_zoomC0 = m_dragC0;
    m_zoomC1 = m_dragC1;
    m_zoomV0 = m_dragV0;
    m_zoomV1 = m_dragV1;
    panAxis(m_zoomC0, m_zoomC1, dC);
    panAxis(m_zoomV0, m_zoomV1, dV);
    update();
    event->accept();
}

void ProfileItem::mouseReleaseEvent(QMouseEvent* event)
{
    if (!m_dragging) {
        event->ignore();
        return;
    }
    m_dragging = false;
    setCursor(Qt::OpenHandCursor);
    m_hoverPos = event->position();
    m_hoverInside = m_haveView && m_plot.contains(m_hoverPos);
    update();
    event->accept();
}

void ProfileItem::mouseDoubleClickEvent(QMouseEvent* event)
{
    if (event->button() != Qt::LeftButton) {
        event->ignore();
        return;
    }
    resetZoom();
    update();
    event->accept();
}
