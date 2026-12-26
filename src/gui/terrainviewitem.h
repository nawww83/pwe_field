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
    Q_PROPERTY(bool equalPlanScale READ equalPlanScale WRITE setEqualPlanScale NOTIFY
                   equalPlanScaleChanged)
    // Текущая дальность расчёта для индикатора прогресса вдоль трассы (м).
    // Отрицательное значение — индикатор скрыт (расчёт не идёт).
    Q_PROPERTY(double progressX READ progressX WRITE setProgressX NOTIFY progressXChanged)

public:
    explicit TerrainViewItem(QQuickItem* parent = nullptr);

    QVariantMap params() const { return m_params; }
    void setParams(const QVariantMap& p);

    bool equalPlanScale() const { return m_equalPlanScale; }
    void setEqualPlanScale(bool on);

    double progressX() const { return m_progressX; }
    void setProgressX(double x);

    void paint(QPainter* painter) override;

signals:
    void paramsChanged();
    void equalPlanScaleChanged();
    void progressXChanged();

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
    bool m_equalPlanScale = false;
    double m_progressX = -1.0;

    QString m_heightFilePath;
    int m_heightFileRevision = -1;
    std::shared_ptr<pwe::HeightField> m_heightField;
    QString m_heightFileError;
    QString m_heightFileFormat;
};
