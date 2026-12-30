#pragma once

#include <QFont>
#include <QImage>
#include <QPointF>
#include <QQuickPaintedItem>
#include <QRectF>
#include <QString>
#include <QVariantMap>
#include <QVector>

class FieldMapItem : public QQuickPaintedItem {
    Q_OBJECT
    Q_PROPERTY(QVariantMap slice READ slice WRITE setSlice NOTIFY sliceChanged)
    // Положение курсора над полем (для перекрестия и строки статуса).
    Q_PROPERTY(bool cursorInside READ cursorInside NOTIFY cursorChanged)
    Q_PROPERTY(double cursorY READ cursorY NOTIFY cursorChanged)
    Q_PROPERTY(double cursorZ READ cursorZ NOTIFY cursorChanged)
    // Разрешено ли открывать меню профилей правым кликом. Во время расчёта
    // кривые строить не из чего (срезы ещё не готовы), поэтому меню
    // блокируется, а маркер на карте не ставится.
    Q_PROPERTY(bool profileMenuEnabled READ profileMenuEnabled WRITE setProfileMenuEnabled NOTIFY
                   profileMenuEnabledChanged)
    // Показывать на карте кольца в точках минимума и максимума среза.
    // Включается, когда курсор наведён на сводку: так числа из сводки можно
    // найти на карте, даже если это одна ячейка в слабом поле.
    Q_PROPERTY(bool highlightExtremes READ highlightExtremes WRITE setHighlightExtremes NOTIFY
                   highlightExtremesChanged)
    // Вертикальная координата: false — Z′ (над местным рельефом), true — Z
    // (абсолютная высота от минимума рельефа). В режиме Z растр сдвигается
    // вверх на высоту земли в каждом столбце, внизу карты рисуется профиль
    // рельефа, а верх подрезан по самой низкой точке.
    Q_PROPERTY(bool zAbsolute READ zAbsolute WRITE setZAbsolute NOTIFY zAbsoluteChanged)
    // Одинаковый масштаб по Y и высоте (1:1): сохраняет истинные пропорции
    // сечения объектов и наклонов рельефа.
    Q_PROPERTY(bool equalAspect READ equalAspect WRITE setEqualAspect NOTIFY equalAspectChanged)

public:
    explicit FieldMapItem(QQuickItem* parent = nullptr);

    QVariantMap slice() const { return m_slice; }
    void setSlice(const QVariantMap& slice);

    bool cursorInside() const { return m_cursorInside; }
    double cursorY() const { return m_cursorY; }
    double cursorZ() const { return m_cursorZ; }

    bool profileMenuEnabled() const { return m_profileMenuEnabled; }
    void setProfileMenuEnabled(bool enabled);

    bool highlightExtremes() const { return m_highlightExtremes; }
    void setHighlightExtremes(bool on);

    bool zAbsolute() const { return m_zAbsolute; }
    void setZAbsolute(bool on);

    bool equalAspect() const { return m_equalAspect; }
    void setEqualAspect(bool on);

    // Передвигает перекрестие-маркер профиля: используется при ручной правке
    // координат Y/Z в контекстном меню профилей.
    Q_INVOKABLE void setMarker(double y, double z);
    // Убирает перекрестие-маркер профиля (после закрытия окна профиля).
    Q_INVOKABLE void clearMarker();

    void paint(QPainter* painter) override;

signals:
    void sliceChanged();
    void cursorChanged();
    void profileMenuEnabledChanged();
    void highlightExtremesChanged();
    void zAbsoluteChanged();
    void equalAspectChanged();
    // Правый клик по карте: координаты точки в метрах и позиция клика
    // в координатах элемента — по ней ставится контекстное меню.
    void contextMenuRequested(double y, double z, double px, double py);

protected:
    void mousePressEvent(QMouseEvent* event) override;
    void hoverMoveEvent(QHoverEvent* event) override;
    void hoverLeaveEvent(QHoverEvent* event) override;

private:
    // Пересчитывает координаты под курсором; true — если что-то изменилось.
    bool updateCursorFromPos(const QPointF& pos);
    void drawAxes(QPainter* painter, const QRectF& plot) const;
    void drawTerrain(QPainter* painter, const QRectF& plot) const;
    // Контуры объектов (тоннель — наружная и внутренняя арки, стены;
    // параллелепипед и сфера — сечение плоскостью среза).
    void drawObjects(QPainter* painter, const QRectF& plot) const;
    void drawColorbar(QPainter* painter, const QRectF& plot) const;
    // Пояснение к величине под легендой: рисуется последним, на подложке,
    // чтобы линия источника и её подписи не накладывались на текст.
    QString modeNoteText() const;
    QRectF modeNoteRect(const QRectF& plot, const QFont& baseFont) const;
    void drawModeNote(QPainter* painter, const QRectF& plot) const;
    void drawPlaceholder(QPainter* painter) const;
    void drawMarker(QPainter* painter, const QRectF& plot) const;
    void drawCrosshair(QPainter* painter, const QRectF& plot) const;
    // Кольца в точках минимума и максимума (при наведении на сводку).
    void drawExtremes(QPainter* painter, const QRectF& plot) const;
    // Растр в абсолютных высотах: каждая колонка сдвинута вверх на высоту
    // земли h(y) − h_min, снизу остаётся прозрачная полоса под рельеф.
    void rebuildZImage();
    // Сдвиг колонки в строках растра (снизу вверх) в режиме Z. Дробный:
    // округление до целой строки сдвигало всю колонку на полстроки и давало
    // вертикальные полосы на карте.
    double groundShiftRows(int terrainIndex) const;
    // Высота рельефа в точке Y: линейная интерполяция между столбцами среза.
    double terrainAtY(double y) const;
    // Абсолютная высота точки, заданной координатами (Y, Z′).
    double axisZFor(double y, double zPrime) const;

    struct ObjectContour {
        QVector<QPointF> points; // (Y, Z′), как в данных среза
        bool closed = true;
    };
    struct SliceObject {
        QString shape;
        QString title;
        bool opaque = false;
        QVector<ObjectContour> contours;
        // Оконное стекло МКД «свечка» на срезе: рисуется отдельно от бетона,
        // чтобы на фасадной плоскости были видны оконные проёмы/стёкла.
        QVector<ObjectContour> glassContours;
    };

    QVariantMap m_slice;
    QVector<SliceObject> m_objects;
    QImage m_image;
    // Тот же растр, но в координатах Z. Строится только в режиме Z.
    QImage m_imageZ;
    QVector<double> m_terrain;

    double m_yMin = 0.0;
    double m_yMax = 1.0;
    double m_zMin = 0.0;
    double m_zMax = 1.0;
    double m_minDb = -40.0;
    double m_maxDb = 10.0;
    double m_terrainMin = 0.0;
    double m_terrainMax = 1.0;
    // Диапазон высот всей поверхности — общая шкала полосы рельефа.
    double m_terrainGlobalMin = 0.0;
    double m_terrainGlobalMax = 1.0;
    // Нуль абсолютной высоты Z (минимум рельефа поверхности, м).
    double m_zDatum = 0.0;
    double m_antennaHeight = 0.0;
    // Физическая высота источника (z = h(0,0) + h_a). Линия антенны на
    // карте рисуется в Z′ = m_sourceZ − h(x, 0), поэтому при изменении
    // рельефа вдоль трассы она едет вместе с ним.
    double m_sourceZ = 0.0;
    bool m_hasSourceZ = false;

    QRectF m_plotRect;
    double m_markerY = 0.0;
    double m_markerZ = 0.0;
    bool m_hasMarker = false;

    // Точки экстремумов среза (приходят вместе со срезом).
    double m_minAtY = 0.0;
    double m_minAtZ = 0.0;
    double m_maxAtY = 0.0;
    double m_maxAtZ = 0.0;
    bool m_hasExtremes = false;
    bool m_highlightExtremes = false;
    bool m_zAbsolute = false;
    bool m_equalAspect = false;

    // Курсор над полем: перекрестие и координаты в статусе.
    bool m_cursorInside = false;
    double m_cursorY = 0.0;
    double m_cursorZ = 0.0;
    QPointF m_cursorPos;

    bool m_attenuation = true;
    bool m_loss = false;
    // Короткая подпись величины над легендой: «Поле, дБ», «F, дБ» или
    // «Потери, дБ». Приходит из backend вместе со срезом.
    QString m_modeTitle;
    // Динамический диапазон опорного поля, дБ: ниже него F не определён.
    int m_dynamicRangeDb = 40;
    bool m_profileMenuEnabled = true;
};
