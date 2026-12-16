#pragma once

#include <QPointF>
#include <QQuickPaintedItem>
#include <QRectF>
#include <QVariantList>
#include <QVariantMap>

class QMouseEvent;
class QWheelEvent;

// Отрисовка одномерных профилей поля (вдоль Z′ или вдоль Y) по данным
// из FieldBackend::profile(). В одном окне может быть несколько кривых:
// по одной на каждую координату, добавленную пользователем.
class ProfileItem : public QQuickPaintedItem {
    Q_OBJECT
    Q_PROPERTY(QVariantList profiles READ profiles WRITE setProfiles NOTIFY profilesChanged)
    // Заголовок графика. Если не задан, берётся из первого профиля.
    Q_PROPERTY(QString title READ title WRITE setTitle NOTIFY titleChanged)

    // Диапазон цветовой шкалы карты: профиль рисуется в тех же пределах,
    // чтобы его значения совпадали с легендой.
    Q_PROPERTY(double valueMin READ valueMin WRITE setValueMin NOTIFY rangeChanged)
    Q_PROPERTY(double valueMax READ valueMax WRITE setValueMax NOTIFY rangeChanged)
    Q_PROPERTY(
        bool useDisplayRange READ useDisplayRange WRITE setUseDisplayRange NOTIFY rangeChanged)

public:
    explicit ProfileItem(QQuickItem* parent = nullptr);

    QVariantList profiles() const { return m_profiles; }
    void setProfiles(const QVariantList& profiles);

    QString title() const { return m_title; }
    void setTitle(const QString& t);

    double valueMin() const { return m_valueMin; }
    double valueMax() const { return m_valueMax; }
    bool useDisplayRange() const { return m_useDisplayRange; }

    void setValueMin(double v);
    void setValueMax(double v);
    void setUseDisplayRange(bool on);

    void paint(QPainter* painter) override;

signals:
    void profilesChanged();
    void titleChanged();
    void rangeChanged();

protected:
    // Масштабирование профиля: колесо — зум к курсору, левая кнопка —
    // панорама, двойной клик — сброс.
    void wheelEvent(QWheelEvent* event) override;
    void mousePressEvent(QMouseEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void mouseReleaseEvent(QMouseEvent* event) override;
    void mouseDoubleClickEvent(QMouseEvent* event) override;

private:
    void drawPlaceholder(QPainter* painter) const;
    void resetZoom();

    QVariantList m_profiles;
    QString m_title;
    double m_valueMin = -120.0;
    double m_valueMax = 0.0;
    bool m_useDisplayRange = false;

    // Окно зума — доли базового диапазона по осям координаты и значений.
    // (0, 1) — весь диапазон. Храним именно доли, чтобы зум переживал
    // смену данных и шкалы.
    double m_zoomC0 = 0.0;
    double m_zoomC1 = 1.0;
    double m_zoomV0 = 0.0;
    double m_zoomV1 = 1.0;

    // Кэш последней отрисовки: по нему колесо и панорама пересчитывают окно.
    QRectF m_plot;
    bool m_swapped = false;
    bool m_haveView = false;
    double m_baseC0 = 0.0;
    double m_baseC1 = 1.0;
    double m_baseV0 = -120.0;
    double m_baseV1 = 0.0;

    bool m_dragging = false;
    QPointF m_dragPos;
    double m_dragC0 = 0.0;
    double m_dragC1 = 1.0;
    double m_dragV0 = 0.0;
    double m_dragV1 = 1.0;
};
