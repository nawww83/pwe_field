#pragma once

// Преобразование параметров интерфейса (QVariantMap) в pwe::TerrainConfig.
// Один источник правды для расчёта (backend) и для 3D-просмотра поверхности.

#include "object.hpp"
#include "terrain.hpp"

#include <QString>
#include <QVariantList>
#include <QVariantMap>

#include <algorithm>
#include <array>
#include <cmath>

namespace terrainparams {

inline double number(const QVariantMap& p, const char* key, double def)
{
    const auto it = p.constFind(QString::fromLatin1(key));
    if (it == p.constEnd())
        return def;
    bool ok = false;
    const double v = it->toDouble(&ok);
    return ok ? v : def;
}

inline int integer(const QVariantMap& p, const char* key, int def)
{
    const auto it = p.constFind(QString::fromLatin1(key));
    if (it == p.constEnd())
        return def;
    bool ok = false;
    const int v = it->toInt(&ok);
    return ok ? v : def;
}

inline QString text(const QVariantMap& p, const char* key, const QString& def)
{
    const auto it = p.constFind(QString::fromLatin1(key));
    if (it == p.constEnd())
        return def;
    return it->toString();
}

inline bool flag(const QVariantMap& p, const char* key, bool def)
{
    const auto it = p.constFind(QString::fromLatin1(key));
    if (it == p.constEnd())
        return def;
    return it->toBool();
}

// Тип рельефа: ключ — то, что лежит в параметрах QML и в сеансе, подпись —
// то, что видит пользователь в списке. Таблица ниже — единственное место, где
// перечислены типы: backend отдаёт её в QML (FieldBackend.terrainKinds),
// поэтому список в интерфейсе не может разойтись с разбором параметров.
struct KindInfo {
    pwe::TerrainKind kind;
    const char* key;
    const char* title;
};

// Порядок строк — порядок пунктов списка в интерфейсе.
inline constexpr std::array<KindInfo, 12> kKinds{{
    {pwe::TerrainKind::Flat, "flat", "Плоский"},
    {pwe::TerrainKind::Sinusoid, "sinusoid", "Синусоида (профиль по Y)"},
    {pwe::TerrainKind::GaussianHill, "hill", "Гребень вдоль X"},
    {pwe::TerrainKind::Rough, "rough", "Шероховатый"},
    {pwe::TerrainKind::Sea, "sea", "Морская поверхность"},
    {pwe::TerrainKind::Wedge, "wedge", "Клин"},
    {pwe::TerrainKind::GaussianBump, "bump", "Холм (3D)"},
    {pwe::TerrainKind::Pyramid, "pyramid", "Пирамида"},
    {pwe::TerrainKind::RidgeAngle, "ridge", "Гребень под углом"},
    {pwe::TerrainKind::Sinusoid2D, "sin2d", "Синусоида 2D"},
    {pwe::TerrainKind::Plane, "plane", "Наклонная плоскость"},
    {pwe::TerrainKind::HeightFile, "file", "Из файла высот"},
}};

// Неизвестный ключ — прежнее поведение: двумерная синусоида.
inline pwe::TerrainKind kindFromKey(const QString& key)
{
    for (const KindInfo& info : kKinds) {
        if (key == QLatin1String(info.key))
            return info.kind;
    }
    return pwe::TerrainKind::Sinusoid;
}

// Таблица для QML: [{ "key": "hill", "title": "Гребень вдоль X" }, ...].
inline QVariantList asVariantList()
{
    QVariantList list;
    list.reserve(static_cast<qsizetype>(kKinds.size()));
    for (const KindInfo& info : kKinds) {
        list.append(QVariantMap{
            {QStringLiteral("key"), QString::fromLatin1(info.key)},
            {QStringLiteral("title"), QString::fromUtf8(info.title)},
        });
    }
    return list;
}

inline pwe::TerrainConfig config(const QVariantMap& p)
{
    pwe::TerrainConfig c;

    c.kind = kindFromKey(text(p, "terrainKind", QStringLiteral("hill")));

    c.amplitude = number(p, "terrainAmplitude", 15.0);
    c.period = number(p, "terrainPeriod", 120.0);
    c.periodX = number(p, "terrainPeriodX", 120.0);
    c.phaseXDeg = number(p, "sin2dPhaseXDeg", 0.0);
    c.phaseYDeg = number(p, "sin2dPhaseYDeg", 0.0);
    c.hillCenterY = number(p, "hillCenterY", 0.0);
    c.hillCenterX = number(p, "hillCenterX", 0.0);
    c.hillWidth = number(p, "hillWidth", 2.5);
    c.hillWidthX = number(p, "hillWidthX", 45.0);
    // Усечение пирамиды задаётся в процентах от полуразмеров основания.
    c.pyramidTopFraction = std::clamp(number(p, "pyramidTruncation", 0.0) / 100.0, 0.0, 0.95);
    // Скругление кромок клина и пирамиды, м (0 — прежние изломы).
    c.roundRadius = std::max(number(p, "terrainRoundRadius", 0.0), 0.0);
    c.ridgeAngleDeg = number(p, "ridgeAngleDeg", 0.0);
    c.slopeX = number(p, "slopeX", 0.0);
    c.slopeY = number(p, "slopeY", 0.0);
    c.seaDirectionDeg = number(p, "seaDirectionDeg", 0.0);
    c.seaSpreadDeg = std::clamp(number(p, "seaSpreadDeg", 30.0), 0.0, 90.0);
    c.seaModes = std::clamp(integer(p, "seaModes", 4), 1, 12);
    c.roughModes = integer(p, "roughModes", 4);
    c.wedgeBaseHalf = number(p, "wedgeBaseHalf", 15.0);
    c.wedgeTopHalf = number(p, "wedgeTopHalf", 0.0);
    c.wedgeAngleDeg = number(p, "wedgeAngleDeg", 0.0);
    if (c.kind == pwe::TerrainKind::Wedge) {
        // Клин бесконечен вдоль своей оси, поэтому его положение задаётся
        // одним числом: расстоянием от начала трассы (0,0) до оси клина по
        // нормали к ней. Ось проходит через точку offset·n, где n = (−sin θ,
        // cos θ); отсюда x₀ = −offset·sin θ, y₀ = offset·cos θ. Старые карты
        // параметров (без wedgeOffset) сохраняют прежний клин: смещение
        // восстанавливается из центра (x₀, y₀) как проекция на нормаль.
        const double a = c.wedgeAngleDeg * 3.14159265358979323846 / 180.0;
        const double fallback = c.hillCenterY * std::cos(a) - c.hillCenterX * std::sin(a);
        const double offset = number(p, "wedgeOffset", fallback);
        c.hillCenterX = -offset * std::sin(a);
        c.hillCenterY = offset * std::cos(a);
    }
    return c;
}

// Крупный объект в области расчёта — те же ключи и значения по умолчанию,
// что разбирает backend, чтобы 3D-вид показывал ровно то, что считается.
inline pwe::ObjectConfig objectConfig(const QVariantMap& p)
{
    pwe::ObjectConfig c;
    c.enabled = flag(p, "objectEnabled", false);
    c.shape = (text(p, "objectShape", QStringLiteral("box")) == QStringLiteral("sphere"))
                  ? pwe::ObjectShape::Sphere
                  : pwe::ObjectShape::Box;
    c.centerX = number(p, "objectCenterX", 90.0);
    c.centerY = number(p, "objectCenterY", 0.0);
    c.baseZ = number(p, "objectBaseZ", 0.0);
    c.terrainFoundation = flag(p, "objectFoundation", false);
    c.sizeX = number(p, "objectSizeX", 20.0);
    c.sizeY = number(p, "objectSizeY", 16.0);
    c.sizeZ = number(p, "objectSizeZ", 15.0);
    c.yawDeg = number(p, "objectYawDeg", 0.0);
    c.radius = number(p, "objectRadius", 8.0);
    c.epsR = number(p, "objectEpsR", 4.0);
    c.sigma = number(p, "objectSigma", 0.001);
    c.opaque = flag(p, "objectOpaque", false);
    c.reflectionPasses = std::clamp(integer(p, "objectReflectionPasses", 1), 1, 3);
    return c;
}

} // namespace terrainparams
