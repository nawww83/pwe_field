#pragma once

#include "terrain.hpp"
#include "terrainprojection.hpp"

#include <QPointF>
#include <QQuickPaintedItem>
#include <QString>
#include <QVariantMap>

#include <memory>

// Трёхмерный просмотр поверхности h(x, y) по тем же параметрам, что уходят
// в расчёт. Рисуется обычным QPainter (без Qt Quick 3D), поэтому работает
// и в software-режиме: сетка закрашивается по глубине, высота — цветом.
class TerrainViewItem : public QQuickPaintedItem {
    Q_OBJECT
    Q_PROPERTY(QVariantMap params READ params WRITE setParams NOTIFY paramsChanged)

public:
    explicit TerrainViewItem(QQuickItem* parent = nullptr);

    QVariantMap params() const { return m_params; }
    void setParams(const QVariantMap& p);

    void paint(QPainter* painter) override;

signals:
    void paramsChanged();

protected:
    void mousePressEvent(QMouseEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void mouseReleaseEvent(QMouseEvent* event) override;
    void wheelEvent(QWheelEvent* event) override;

private:
    // Подгружает сетку высот для TerrainKind::HeightFile и привязывает её к
    // конфигурации. Кэш — по пути, области и номеру перечитывания, чтобы не
    // читать файл на каждый кадр. y0 — координата первой строки сетки; она
    // должна совпадать с первым узлом решателя (-ny·dy/2).
    bool attachHeightField(pwe::TerrainConfig& cfg, double xMax, double ySpan, double y0);
    void drawHeightFileError(QPainter* painter) const;

    QVariantMap m_params;
    double m_yaw = terrainview::kDefaultYaw;
    double m_pitch = terrainview::kDefaultPitch;
    double m_zoom = 1.0;
    QPointF m_lastPos;
    bool m_drag = false;

    QString m_heightFilePath;
    int m_heightFileRevision = -1;
    std::shared_ptr<pwe::HeightField> m_heightField;
    QString m_heightFileError;
    QString m_heightFileFormat;
};
