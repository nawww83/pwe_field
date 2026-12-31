#include "fieldbackend.h"

#include "colormap.hpp"
#include "fieldcodec.h"
#include "logging.hpp"
#include "numfmt.h"
#include "profile_resample.h"
#include "terrainfile.h"
#include "terrainparams.h"

#include <QDataStream>
#include <QFile>
#include <QFileInfo>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonParseError>
#include <QMetaObject>
#include <QSaveFile>
#include <QtConcurrent>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>
#include <sstream>
#include <type_traits>
#include <utility>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#include <unistd.h>
#endif

namespace {

// Оценка пиковой памяти решателя на базовую ячейку без срезов и без
// надбавок опций/объектов. Калибровка по замерам пикового RSS (256²…1024²):
// база без объектов занимает ~414–423 Б/ячейку (поля марша u/un/basePrev/
// baseCurr, источник, опорное поле на сетке 2×2: спектр, kPerp2 и рабочая
// копия, PML и коэффициенты прогонок SOR). Берём 416 Б с небольшим запасом.
constexpr double kBytesPerCell = 416.0;
// Надбавки сверх базовой оценки, калиброванные по тем же замерам:
//   • fine-блок автоуточнения ×2: его SorScratch (5 комплексных массивов);
//   • буферы объекта (маска, V, доля) в каждом активном блоке;
//   • рабочая область BiCGSTAB+MG для диэлектрика (коэффициенты, b/x/r,
//     9 векторов BiCGSTAB, грубые уровни);
//   • дополнительные поля/буферы переноса, пока активен fine-блок.
constexpr double kFineBlockBytesPerCell = 80.0;
constexpr double kObjectScratchBytesPerCell = 24.0;
constexpr double kMgWorkspaceBytesPerCell = 400.0;
constexpr double kRefineFieldBytesPerCell = 128.0;
// Запас на слои источников отражённого прохода (несколько полных полей).
constexpr double kReflectionLayerReserveBytesPerCell = 64.0;
// Срез хранит по копии поля: values (float) и refDb (float) — 8 Б на
// ячейку. Эти байты не входят в kBytesPerCell, поэтому бюджет сетки и бюджет
// срезов считаются отдельно. Плюс рельеф среза — double на столбец.
constexpr double kBytesPerSliceCell = 8.0;
constexpr double kBytesPerSliceColumn = 8.0;
// Аварийный потолок числа срезов на случай, если объём ОЗУ определить не
// удалось или бюджет очень велик. Рабочий предел вычисляется по памяти
// (sliceLimitForSolver), а не задаётся константой.
constexpr int kHardMaxSlices = 16384;
// Запасной предел осей только на случай, если объём ОЗУ определить не
// удалось: при известной памяти ограничений по осям нет, всё решает бюджет.
constexpr int kFallbackGridAxis = 8192;

// Версия формата файла сеанса. Растёт, только если меняется смысл полей;
// незнакомые ключи при чтении просто игнорируются, поэтому старые файлы
// открываются новыми версиями без миграции.
constexpr int kSessionVersion = 1;

// Версия двоичного формата сохранённого поля (см. FieldBackend::saveField).
// Версия 1 — заголовок JSON и подряд идущие массивы double: values, refDb,
// terrain. Версия 2 — тот же заголовок и магия PWEFIELD, данные каждого
// массива лежат отдельными блоками fieldcodec; values и terrain — double,
// refDb — float. Версия 3 — то же блочное устройство, но values переведены
// на float (как и refDb), terrain остаётся double. QDataStream и блочные
// заголовки пишут little-endian независимо от машины, поэтому файл переносим
// между Windows и Linux. Версия 2 читается для совместимости со старыми
// файлами *.pwefieldz.
constexpr int kFieldVersionRaw = 1;
constexpr int kFieldVersionCompressedLegacy = 2;
constexpr int kFieldVersionCompressed = 3;
// Максимальная понимаемая версия (сообщения «понимает до N»).
constexpr int kFieldVersion = kFieldVersionCompressed;
constexpr char kFieldMagic[8] = {'P', 'W', 'E', 'F', 'I', 'E', 'L', 'D'};
// Защита от повреждённого заголовка: JSON на десятки мегабайт — уже не
// заголовок поля, а мусор.
constexpr qint64 kFieldMaxHeaderBytes = 64LL * 1024 * 1024;

// Оценка времени до первого расчёта: секунд на ячейку на одну итерацию SOR
// без живой карты, замер на 256², 180 шагов, холм: ~7.4e-9 на 8 потоках и
// ~8.3e-9 на 16. После первого завершённого расчёта backend заменяет её
// фактическим значением для этого ПК (см. onFinished).
constexpr double kDefaultSecPerCellIter = 8.0e-9;
constexpr double kDefaultCalibThreads = 8.0;
// Замер стоимости кадра живой карты на ячейку (FFT опорного поля + срез):
// ~1.5e-7…2.4e-7 с/ячейку/кадр в зависимости от числа потоков.
constexpr double kDefaultLiveSecPerCellFrame = 2.0e-7;
// Ускорение SOR от потоков насыщается после ~8: дальше мешает память и
// барьеры OpenMP, поэтому в оценке скорости потоки сверх порога не считаем.
constexpr int kEffectiveThreadCap = 8;
// Поправки предварительной оценки времени на опции, которые не входят в
// замер стоимости итерации SOR. Те же множители используются при
// нормировке фактического замера в onFinished, чтобы не учитывать их дважды.
constexpr double kWideAngleTimeFactor = 1.08;
constexpr double kSpectralSlopeTimeFactor = 1.08;

// Сколько итераций SOR примерно нужно на шаг по X. Эмпирическое правило для
// этой схемы: при мелком dz (сильная связь по Z, решается прогонкой) и крупном
// dx число итераций растёт примерно как dx/dz. Замеры: dx/dz = 10 → 23…29
// итер., dx/dz = 2.2 → 4…5 итер. Это именно оценка до запуска; после расчёта
// backend подставляет фактическое среднее, если шаги сопоставимы.
double expectedSorIterations(double dx, double dz)
{
    if (!(dz > 0.0))
        return 8.0;
    return std::clamp(2.5 * (dx / dz), 3.0, 80.0);
}

// Короткая запись оценки времени: не точнее 5 с и минуты, чтобы цифра не
// выглядела точнее, чем она есть.
QString formatEstimate(double seconds)
{
    if (!std::isfinite(seconds) || seconds < 0.0)
        return QStringLiteral("—");
    if (seconds < 90.0) {
        const long long rounded =
            std::max(5LL, static_cast<long long>(std::llround(seconds / 5.0)) * 5);
        return QStringLiteral("~%1 с").arg(rounded);
    }
    const long long totalMin = std::max(1LL, std::llround(seconds / 60.0));
    if (totalMin < 90)
        return QStringLiteral("~%1 мин").arg(totalMin);
    return QStringLiteral("~%1 ч %2 мин").arg(totalMin / 60).arg(totalMin % 60);
}

QString objectShapeTitle(pwe::ObjectShape shape)
{
    switch (shape) {
    case pwe::ObjectShape::Sphere:
        return QStringLiteral("сфера");
    case pwe::ObjectShape::Tunnel:
        return QStringLiteral("тоннель");
    case pwe::ObjectShape::Tower:
        return QStringLiteral("МКД свечка");
    case pwe::ObjectShape::Pyramid:
        return QStringLiteral("пирамида");
    case pwe::ObjectShape::Box:
        break;
    }
    return QStringLiteral("параллелепипед");
}

// Сечение объекта плоскостью X = slice.x в координатах среза (Y, Z′):
// замкнутые/открытые контуры, найденные методом marching squares по
// objectContains. В (Y,Z′) храним потому, что именно в этих координатах
// строится карта без абсолютной оси; FieldMapItem при режиме Z сам сдвигает
// точки на рельеф. У тоннеля без пола получается один контур оболочки,
// который обходит наружную арку, стенки, низ стен и внутренний просвет;
// правило even-odd заливает только материал стен и свода.
QVariantList buildSliceObjectContours(const pwe::FieldSlice& slice, const pwe::SolverConfig& cfg)
{
    QVariantList result;
    if (slice.ny <= 0 || slice.nz <= 0 || !(slice.yMax > slice.yMin) ||
        !(slice.zMax >= slice.zMin) || cfg.objects.empty())
        return result;

    auto terrainAtY = [&](double y) {
        if (slice.terrain.empty())
            return 0.0;
        if (slice.terrain.size() == 1 || !(slice.dy > 0.0))
            return slice.terrain.front();
        double pos = (y - slice.yMin) / slice.dy;
        pos = std::clamp(pos, 0.0, static_cast<double>(slice.terrain.size() - 1));
        const int lo = static_cast<int>(std::floor(pos));
        const int hi = std::min(lo + 1, static_cast<int>(slice.terrain.size()) - 1);
        const double frac = pos - static_cast<double>(lo);
        return slice.terrain[static_cast<size_t>(lo)] +
               (slice.terrain[static_cast<size_t>(hi)] - slice.terrain[static_cast<size_t>(lo)]) *
                   frac;
    };

    auto round6 = [](double v) {
        return std::round(v * 1.0e6) / 1.0e6;
    };

    for (const pwe::ObjectConfig& oc : cfg.objects) {
        if (!oc.enabled)
            continue;
        const pwe::ObjectGeometry g = pwe::prepareObject(oc, cfg.terrain, cfg.frequencyHz);
        if (!g.enabled)
            continue;
        if (slice.x < g.minX - 1.0e-9 || slice.x > g.maxX + 1.0e-9)
            continue;

        // Сэмплируем весь габарит объекта, а не только видимую область
        // среза: тоннель без пола касается z′ = 0, и обрезка по zMin
        // оставляла бы его контур незамкнутым. Карта сама обрежет контур
        // рамкой графика.
        double yLo = g.minY;
        double yHi = g.maxY;
        if (!(yHi > yLo + 1.0e-9))
            continue;

        double hMin = terrainAtY(yLo);
        double hMax = hMin;
        for (int k = 1; k <= 8; ++k) {
            const double h = terrainAtY(yLo + (yHi - yLo) * static_cast<double>(k) / 8.0);
            hMin = std::min(hMin, h);
            hMax = std::max(hMax, h);
        }
        double zLo = g.minZ - hMax;
        double zHi = g.maxZ - hMin;
        if (!(zHi > zLo + 1.0e-9))
            continue;

        double step = std::max(yHi - yLo, zHi - zLo) / 120.0;
        if ((g.shape == pwe::ObjectShape::Tunnel || g.shape == pwe::ObjectShape::Tower) &&
            g.wallThickness > 1.0e-6)
            step = std::min(step, g.wallThickness / 4.0);
        if (!(step > 1.0e-9))
            step = std::max(yHi - yLo, zHi - zLo) / 80.0;
        // Запас снаружи, чтобы граница не совпадала с краем выборки.
        yLo -= step;
        yHi += step;
        zLo -= step;
        zHi += step;

        const int nY = std::clamp(static_cast<int>(std::ceil((yHi - yLo) / step)), 8, 240);
        const int nZ = std::clamp(static_cast<int>(std::ceil((zHi - zLo) / step)), 8, 240);
        if (nY <= 1 || nZ <= 1)
            continue;

        // Ищем контуры отдельно для каждого класса материала: у МКД
        // «свечка» бетон стен/перекрытий и стекло окон — разные материалы.
        // Основной контур рисуется штриховкой, окна — отдельным стилем,
        // поэтому на срезе через фасад видны вырезы под окна.
        auto buildClassContours = [&](pwe::ObjectMaterialClass targetClass) {
            auto insideAt = [&](double y, double zp) {
                const double h = terrainAtY(y);
                return pwe::objectMaterialClassAt(g, slice.x, y, h + zp, h) == targetClass;
            };

            const int stride = nZ + 1;
            auto maskAt = [&](int iy, int iz) {
                return ((iy * stride) + iz);
            };
            std::vector<quint8> mask(static_cast<size_t>(nY + 1) * static_cast<size_t>(nZ + 1), 0);
            bool anyInside = false;
            for (int iy = 0; iy <= nY; ++iy) {
                const double y = yLo + (yHi - yLo) * static_cast<double>(iy) / nY;
                for (int iz = 0; iz <= nZ; ++iz) {
                    const double zp = zLo + (zHi - zLo) * static_cast<double>(iz) / nZ;
                    const bool in = insideAt(y, zp);
                    mask[static_cast<size_t>(maskAt(iy, iz))] = in ? 1 : 0;
                    anyInside = anyInside || in;
                }
            }
            if (!anyInside)
                return QVariantList{};

            struct Point {
                double y = 0.0;
                double zp = 0.0;
            };
            std::vector<Point> pts;
            const size_t edgeSlots = 2u * static_cast<size_t>(nY + 1) * static_cast<size_t>(nZ + 1);
            std::vector<int> edgePoint(edgeSlots, -1);
            auto edgeKeyH = [&](int iy, int iz) {
                return 2u * (static_cast<size_t>(iz) * static_cast<size_t>(nY + 1) +
                             static_cast<size_t>(iy));
            };
            auto edgeKeyV = [&](int iy, int iz) {
                return 2u * (static_cast<size_t>(iz) * static_cast<size_t>(nY + 1) +
                             static_cast<size_t>(iy)) +
                       1u;
            };
            auto crossingPoint = [&](size_t key, double y0, double z0, double y1, double z1,
                                     bool in0) {
                if (edgePoint[key] >= 0)
                    return edgePoint[key];
                double lo = 0.0;
                double hi = 1.0;
                for (int it = 0; it < 14; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    const bool inMid = insideAt(y0 + mid * (y1 - y0), z0 + mid * (z1 - z0));
                    if (inMid == in0)
                        lo = mid;
                    else
                        hi = mid;
                }
                const double t = 0.5 * (lo + hi);
                const int idx = static_cast<int>(pts.size());
                pts.push_back(Point{y0 + t * (y1 - y0), z0 + t * (z1 - z0)});
                edgePoint[key] = idx;
                return idx;
            };

            std::vector<std::pair<int, int>> segments;
            for (int iy = 0; iy < nY; ++iy) {
                const double y0 = yLo + (yHi - yLo) * static_cast<double>(iy) / nY;
                const double y1 = yLo + (yHi - yLo) * static_cast<double>(iy + 1) / nY;
                for (int iz = 0; iz < nZ; ++iz) {
                    const double z0 = zLo + (zHi - zLo) * static_cast<double>(iz) / nZ;
                    const double z1 = zLo + (zHi - zLo) * static_cast<double>(iz + 1) / nZ;
                    const bool c0 = mask[static_cast<size_t>(maskAt(iy, iz))] != 0;
                    const bool c1 = mask[static_cast<size_t>(maskAt(iy + 1, iz))] != 0;
                    const bool c2 = mask[static_cast<size_t>(maskAt(iy + 1, iz + 1))] != 0;
                    const bool c3 = mask[static_cast<size_t>(maskAt(iy, iz + 1))] != 0;
                    int e[4] = {-1, -1, -1, -1}; // bottom, right, top, left
                    if (c0 != c1)
                        e[0] = crossingPoint(edgeKeyH(iy, iz), y0, z0, y1, z0, c0);
                    if (c1 != c2)
                        e[1] = crossingPoint(edgeKeyV(iy + 1, iz), y1, z0, y1, z1, c1);
                    if (c2 != c3)
                        e[2] = crossingPoint(edgeKeyH(iy, iz + 1), y1, z1, y0, z1, c2);
                    if (c3 != c0)
                        e[3] = crossingPoint(edgeKeyV(iy, iz), y0, z1, y0, z0, c3);

                    int active = 0;
                    for (int s = 0; s < 4; ++s)
                        active += (e[s] >= 0) ? 1 : 0;
                    if (active == 2) {
                        int a = -1;
                        int b = -1;
                        for (int s = 0; s < 4; ++s) {
                            if (e[s] < 0)
                                continue;
                            if (a < 0)
                                a = e[s];
                            else
                                b = e[s];
                        }
                        if (a >= 0 && b >= 0)
                            segments.push_back({a, b});
                    } else if (active == 4) {
                        const bool centerInside = insideAt(0.5 * (y0 + y1), 0.5 * (z0 + z1));
                        auto addPair = [&](int sa, int sb) {
                            if (e[sa] >= 0 && e[sb] >= 0)
                                segments.push_back({e[sa], e[sb]});
                        };
                        if (centerInside) {
                            // Внутри центра изолированы внешние углы.
                            if (!c0)
                                addPair(0, 3);
                            if (!c1)
                                addPair(0, 1);
                            if (!c2)
                                addPair(1, 2);
                            if (!c3)
                                addPair(2, 3);
                        } else {
                            // Снаружи центра изолированы внутренние углы.
                            if (c0)
                                addPair(0, 3);
                            if (c1)
                                addPair(0, 1);
                            if (c2)
                                addPair(1, 2);
                            if (c3)
                                addPair(2, 3);
                        }
                    }
                }
            }
            if (segments.empty())
                return QVariantList{};

            std::vector<std::vector<int>> incident(pts.size());
            for (int si = 0; si < static_cast<int>(segments.size()); ++si) {
                const auto [a, b] = segments[static_cast<size_t>(si)];
                if (a == b)
                    continue;
                incident[static_cast<size_t>(a)].push_back(si);
                incident[static_cast<size_t>(b)].push_back(si);
            }
            std::vector<quint8> usedSeg(segments.size(), 0);
            auto otherEnd = [&](int si, int p) {
                const auto [a, b] = segments[static_cast<size_t>(si)];
                return a == p ? b : a;
            };
            QVariantList contours;
            auto emitContour = [&](const std::vector<int>& chain, bool closed) {
                if (chain.size() < 2)
                    return;
                QVariantList ptsList;
                ptsList.reserve(static_cast<int>(chain.size()));
                for (int id : chain) {
                    const Point& p = pts[static_cast<size_t>(id)];
                    QVariantList pair;
                    pair << round6(p.y) << round6(p.zp);
                    ptsList.append(QVariant(pair));
                }
                QVariantMap contour;
                contour.insert(QStringLiteral("closed"), closed);
                contour.insert(QStringLiteral("points"), ptsList);
                contours << contour;
            };

            // Открытые цепочки (контур обрезан краем среза).
            for (int p = 0; p < static_cast<int>(incident.size()); ++p) {
                if (incident[static_cast<size_t>(p)].size() != 1)
                    continue;
                int si = incident[static_cast<size_t>(p)].front();
                if (usedSeg[static_cast<size_t>(si)])
                    continue;
                std::vector<int> chain;
                int cur = p;
                chain.push_back(cur);
                for (;;) {
                    int nextSeg = -1;
                    for (int candidate : incident[static_cast<size_t>(cur)]) {
                        if (!usedSeg[static_cast<size_t>(candidate)]) {
                            nextSeg = candidate;
                            break;
                        }
                    }
                    if (nextSeg < 0)
                        break;
                    usedSeg[static_cast<size_t>(nextSeg)] = 1;
                    cur = otherEnd(nextSeg, cur);
                    chain.push_back(cur);
                }
                emitContour(chain, false);
            }
            // Замкнутые контуры.
            for (int si = 0; si < static_cast<int>(segments.size()); ++si) {
                if (usedSeg[static_cast<size_t>(si)])
                    continue;
                const int start = segments[static_cast<size_t>(si)].first;
                std::vector<int> chain;
                chain.push_back(start);
                int cur = start;
                int seg = si;
                for (;;) {
                    if (usedSeg[static_cast<size_t>(seg)])
                        break;
                    usedSeg[static_cast<size_t>(seg)] = 1;
                    const int next = otherEnd(seg, cur);
                    if (next == start) {
                        emitContour(chain, true);
                        break;
                    }
                    chain.push_back(next);
                    cur = next;
                    int nextSeg = -1;
                    for (int candidate : incident[static_cast<size_t>(cur)]) {
                        if (!usedSeg[static_cast<size_t>(candidate)]) {
                            nextSeg = candidate;
                            break;
                        }
                    }
                    if (nextSeg < 0) {
                        emitContour(chain, false);
                        break;
                    }
                    seg = nextSeg;
                }
            }
            return contours;
        };

        const QVariantList contours = buildClassContours(pwe::ObjectMaterialClass::Main);
        QVariantList glassContours;
        if (g.shape == pwe::ObjectShape::Tower)
            glassContours = buildClassContours(pwe::ObjectMaterialClass::Glass);
        if (contours.isEmpty() && glassContours.isEmpty())
            continue;

        QVariantMap objMap;
        const char* shapeKey = "box";
        if (g.shape == pwe::ObjectShape::Sphere)
            shapeKey = "sphere";
        else if (g.shape == pwe::ObjectShape::Tunnel)
            shapeKey = "tunnel";
        else if (g.shape == pwe::ObjectShape::Tower)
            shapeKey = "tower";
        else if (g.shape == pwe::ObjectShape::Pyramid)
            shapeKey = "pyramid";
        objMap.insert(QStringLiteral("shape"), QString::fromLatin1(shapeKey));
        objMap.insert(QStringLiteral("title"), objectShapeTitle(g.shape));
        objMap.insert(QStringLiteral("opaque"), g.opaque);
        objMap.insert(QStringLiteral("contours"), contours);
        if (!glassContours.isEmpty())
            objMap.insert(QStringLiteral("glassContours"), glassContours);
        result << objMap;
    }
    return result;
}

QJsonArray sliceObjectsToJson(const QVariantList& objects)
{
    QJsonArray out;
    for (const QVariant& objVar : objects) {
        const QVariantMap obj = objVar.toMap();
        QJsonObject o;
        o.insert(QStringLiteral("shape"), obj.value(QStringLiteral("shape")).toString());
        o.insert(QStringLiteral("title"), obj.value(QStringLiteral("title")).toString());
        o.insert(QStringLiteral("opaque"), obj.value(QStringLiteral("opaque")).toBool());
        auto contoursToJson = [](const QVariantList& contourList) {
            QJsonArray contours;
            for (const QVariant& cVar : contourList) {
                const QVariantMap cm = cVar.toMap();
                QJsonArray pts;
                const QVariantList ptList = cm.value(QStringLiteral("points")).toList();
                for (const QVariant& pVar : ptList) {
                    const QVariantList p = pVar.toList();
                    if (p.size() < 2)
                        continue;
                    QJsonArray arr;
                    arr.append(p[0].toDouble());
                    arr.append(p[1].toDouble());
                    pts.append(arr);
                }
                QJsonObject c;
                c.insert(QStringLiteral("closed"), !cm.contains(QStringLiteral("closed")) ||
                                                       cm.value(QStringLiteral("closed")).toBool());
                c.insert(QStringLiteral("points"), pts);
                contours.append(c);
            }
            return contours;
        };
        o.insert(QStringLiteral("contours"),
                 contoursToJson(obj.value(QStringLiteral("contours")).toList()));
        const QVariantList glassList = obj.value(QStringLiteral("glassContours")).toList();
        if (!glassList.isEmpty())
            o.insert(QStringLiteral("glassContours"), contoursToJson(glassList));
        out.append(o);
    }
    return out;
}

QVariantList sliceObjectsFromJson(const QJsonArray& array)
{
    QVariantList out;
    for (const QJsonValue& objVal : array) {
        if (!objVal.isObject())
            continue;
        const QJsonObject o = objVal.toObject();
        auto parseContours = [](const QJsonArray& contourArr) {
            QVariantList contours;
            for (const QJsonValue& cVal : contourArr) {
                if (!cVal.isObject())
                    continue;
                const QJsonObject c = cVal.toObject();
                const QJsonArray ptsArr = c.value(QStringLiteral("points")).toArray();
                QVariantList pts;
                for (const QJsonValue& pVal : ptsArr) {
                    const QJsonArray p = pVal.toArray();
                    if (p.size() < 2)
                        continue;
                    const double y = p.at(0).toDouble();
                    const double zp = p.at(1).toDouble();
                    if (!std::isfinite(y) || !std::isfinite(zp))
                        continue;
                    QVariantList pair;
                    pair << y << zp;
                    pts.append(QVariant(pair));
                }
                if (pts.size() < 2)
                    continue;
                QVariantMap cm;
                cm.insert(QStringLiteral("closed"), c.value(QStringLiteral("closed")).toBool(true));
                cm.insert(QStringLiteral("points"), pts);
                contours << cm;
            }
            return contours;
        };
        const QVariantList contours = parseContours(o.value(QStringLiteral("contours")).toArray());
        const QVariantList glassContours =
            parseContours(o.value(QStringLiteral("glassContours")).toArray());
        if (contours.isEmpty() && glassContours.isEmpty())
            continue;
        QVariantMap obj;
        obj.insert(QStringLiteral("shape"), o.value(QStringLiteral("shape")).toString());
        obj.insert(QStringLiteral("title"), o.value(QStringLiteral("title")).toString());
        obj.insert(QStringLiteral("opaque"), o.value(QStringLiteral("opaque")).toBool(false));
        obj.insert(QStringLiteral("contours"), contours);
        if (!glassContours.isEmpty())
            obj.insert(QStringLiteral("glassContours"), glassContours);
        out << obj;
    }
    return out;
}

struct MemoryInfo {
    double totalBytes = 0.0;
    double availBytes = 0.0;
    bool valid = false;
};

MemoryInfo queryMemory()
{
    MemoryInfo info;
#ifdef _WIN32
    MEMORYSTATUSEX status{};
    status.dwLength = sizeof(status);
    if (GlobalMemoryStatusEx(&status) != 0) {
        info.totalBytes = static_cast<double>(status.ullTotalPhys);
        info.availBytes = static_cast<double>(status.ullAvailPhys);
        info.valid = true;
    }
#elif defined(__linux__)
    // /proc/meminfo: MemAvailable — оценка ядра, сколько памяти можно отдать
    // под запрос (учитывает освобождаемый кэш), поэтому она честнее MemFree.
    // Читаем целиком: у файлов в /proc размер сообщается нулевым, и QFile::atEnd()
    // сразу возвращает true, поэтому построчный цикл по atEnd() не сработает.
    double totalKb = 0.0;
    double availKb = 0.0;
    QFile meminfo(QStringLiteral("/proc/meminfo"));
    if (meminfo.open(QIODevice::ReadOnly | QIODevice::Text)) {
        const QList<QByteArray> lines = meminfo.readAll().split('\n');
        for (const QByteArray& raw : lines) {
            const QByteArray line = raw.simplified();
            const qsizetype space = line.indexOf(' ');
            if (space < 0)
                continue;
            const double value = line.mid(space + 1).split(' ').value(0).toDouble();
            if (line.startsWith("MemTotal:"))
                totalKb = value;
            else if (line.startsWith("MemAvailable:"))
                availKb = value;
        }
    }
    if (totalKb > 0.0) {
        info.totalBytes = totalKb * 1024.0;
        info.availBytes = (availKb > 0.0) ? availKb * 1024.0 : info.totalBytes;
        info.valid = true;
    }
#else
    // POSIX без /proc: общий объём и число свободных страниц.
    const long pages = sysconf(_SC_PHYS_PAGES);
    const long availPages = sysconf(_SC_AVPHYS_PAGES);
    const long pageSize = sysconf(_SC_PAGESIZE);
    if (pages > 0 && pageSize > 0) {
        info.totalBytes = static_cast<double>(pages) * static_cast<double>(pageSize);
        info.availBytes = (availPages > 0)
                              ? static_cast<double>(availPages) * static_cast<double>(pageSize)
                              : info.totalBytes;
        info.valid = true;
    }
#endif
    return info;
}

QString formatBytes(double bytes)
{
    constexpr double kMb = 1024.0 * 1024.0;
    if (bytes >= 1024.0 * kMb)
        return QStringLiteral("%1 ГБ").arg(bytes / (1024.0 * kMb), 0, 'f', 1);
    return QStringLiteral("%1 МБ").arg(bytes / kMb, 0, 'f', 0);
}

// Остаток времени для человека: секунды до минуты, дальше «мин с», а на
// длинных прогонах — «ч мин». Значение округляется до целого, чтобы строка
// не прыгала на десятых.
QString formatEta(double seconds)
{
    if (!std::isfinite(seconds) || seconds < 0.0)
        return QStringLiteral("—");
    const long long total = std::max(0LL, std::llround(seconds));
    if (total < 60)
        return QStringLiteral("%1 с").arg(total);

    const long long minutes = total / 60;
    if (minutes < 60) {
        const long long restSec = total % 60;
        return restSec == 0 ? QStringLiteral("%1 мин").arg(minutes)
                            : QStringLiteral("%1 мин %2 с").arg(minutes).arg(restSec);
    }

    const long long hours = minutes / 60;
    const long long restMin = minutes % 60;
    return restMin == 0 ? QStringLiteral("%1 ч").arg(hours)
                        : QStringLiteral("%1 ч %2 мин").arg(hours).arg(restMin);
}

// Автоматический предел числа срезов для конкретной сетки и бюджета ОЗУ:
// сколько полных копий поля (values + refDb + рельеф) ещё помещается после
// оценки памяти решателя. При неизвестном бюджете остаётся только аварийный
// потолок.
int sliceLimitForSolver(double budgetBytes, double solverBytes, long long cells, int ny,
                        double extraPerSliceBytes = 0.0)
{
    if (cells <= 0 || ny <= 0)
        return kHardMaxSlices;
    if (!(budgetBytes > 0.0) || !std::isfinite(budgetBytes))
        return kHardMaxSlices;
    const double sliceBytes = static_cast<double>(cells) * kBytesPerSliceCell +
                              static_cast<double>(ny) * kBytesPerSliceColumn +
                              std::max(0.0, extraPerSliceBytes);
    const double remaining = budgetBytes - std::max(0.0, solverBytes);
    if (!(sliceBytes > 0.0) || !(remaining > 0.0))
        return 1;
    const double fit = std::floor(remaining / sliceBytes);
    if (!std::isfinite(fit) || fit >= static_cast<double>(kHardMaxSlices))
        return kHardMaxSlices;
    return std::max(1, static_cast<int>(fit));
}

int sliceLimitForGrid(double budgetBytes, long long cells, int ny)
{
    return sliceLimitForSolver(budgetBytes, static_cast<double>(cells) * kBytesPerCell, cells, ny);
}

// Буфер широкоугольной коррекции или спектрального сдвига: ny строк,
// дополненных по Z до степени двойки (как в GridBlock::applyWideAngle /
// applySlopeShear). Возвращает байты на одну ячейку базовой сетки.
double paddedBufferBytesPerCell(int ny, int nz)
{
    if (ny <= 0 || nz <= 0)
        return 0.0;
    const int padNeeded = std::max(16, nz / 8 + 8);
    int nzp = 16;
    while (nzp < nz + 2 * padNeeded)
        nzp <<= 1;
    return static_cast<double>(nzp) * 16.0 / static_cast<double>(nz);
}

bool terrainHasSlopeX(const pwe::TerrainConfig& terrain)
{
    switch (terrain.kind) {
    case pwe::TerrainKind::Flat:
    case pwe::TerrainKind::Sinusoid:
    case pwe::TerrainKind::GaussianHill:
    case pwe::TerrainKind::Rough:
        return false;
    case pwe::TerrainKind::Plane:
        return std::abs(terrain.slopeX) > 1.0e-12;
    default:
        return true;
    }
}

// Дополнительная память на ячейку от опций, не входящих в базовую оценку:
// маска/копия широкоугольной коррекции и дополненный буфер FFT, а также
// дополненный буфер спектрального сдвига по наклону рельефа.
double solverOptionBytesPerCell(const pwe::SolverConfig& cfg, int ny, int nz)
{
    double extra = 0.0;
    if (cfg.wideAngle) {
        if (cfg.wideAnglePmlMask && cfg.pmlWidth > 0)
            extra += 24.0; // wideMask (double) + wideOrig (Complex)
        extra += paddedBufferBytesPerCell(ny, nz);
    }
    if (cfg.spectralSlope && terrainHasSlopeX(cfg.terrain))
        extra += paddedBufferBytesPerCell(ny, nz);
    return extra;
}

struct SolverMemoryProfile {
    bool anyObject = false;
    bool anyDielectric = false;
    int reflectionPasses = 1;
    double basePerCell = 0.0;   // базовая сетка с опциями и объектами
    double fineCellBytes = 0.0; // один узел fine-сетки (без полей марша)
};

SolverMemoryProfile solverMemoryProfile(const pwe::SolverConfig& cfg, int ny, int nz)
{
    SolverMemoryProfile out;
    for (const pwe::ObjectConfig& oc : pwe::enabledObjectConfigs(cfg)) {
        out.anyObject = true;
        if (!oc.opaque)
            out.anyDielectric = true;
        const int ocPasses =
            (oc.reflectionPasses == pwe::kReflectionPassesAuto)
                ? pwe::kAutoReflectionMaxPasses
                : std::clamp(oc.reflectionPasses, 1, pwe::kReflectionManualMaxPasses);
        out.reflectionPasses = std::max(out.reflectionPasses, ocPasses);
    }
    const double optionPerCell = solverOptionBytesPerCell(cfg, ny, nz);
    const double objectBytes = out.anyObject ? kObjectScratchBytesPerCell : 0.0;
    const double mgBytes = out.anyDielectric ? kMgWorkspaceBytesPerCell : 0.0;
    out.basePerCell = kBytesPerCell + optionPerCell + objectBytes + mgBytes;
    out.fineCellBytes = kFineBlockBytesPerCell + optionPerCell + objectBytes + mgBytes;
    return out;
}

double solverTerrainBytes(const pwe::SolverConfig& cfg)
{
    if (cfg.terrain.kind == pwe::TerrainKind::HeightFile && cfg.terrain.heightField)
        return static_cast<double>(cfg.terrain.heightField->h.size()) * sizeof(double);
    return 0.0;
}

// Оценка памяти решателя без срезов и без файла высот для заданного фактора
// уточнения сетки в объектах и числа срезов (срезы в многопроходном расчёте
// держат накопленные поля на базовой сетке).
double estimateSolverBytes(const pwe::SolverConfig& cfg, long long cells, int refineScale,
                           int sliceCount)
{
    if (cells <= 0)
        return 0.0;
    const SolverMemoryProfile m = solverMemoryProfile(cfg, cfg.grid.ny, cfg.grid.nz);
    double bytes = static_cast<double>(cells) * m.basePerCell;
    if (refineScale > 1) {
        bytes +=
            static_cast<double>(cells) *
            (static_cast<double>(refineScale) * static_cast<double>(refineScale) * m.fineCellBytes +
             kRefineFieldBytesPerCell);
    }
    if (m.reflectionPasses > 1) {
        bytes += static_cast<double>(cells) *
                 (kReflectionLayerReserveBytesPerCell + 16.0 * static_cast<double>(sliceCount));
    }
    return bytes;
}

// Наибольший допустимый размер сетки (2^k · 3^l, l <= 3), не превосходящий
// сторону квадрата из maxCells ячеек. Это ограничивает произведение Ny·Nz,
// а не каждую ось по отдельности, поэтому память не зависит от соотношения
// Ny/Nz.
int axisCapFromBudget(double maxCells)
{
    const double side = std::sqrt(std::max(maxCells, 1.0));
    const int limit = static_cast<int>(std::min(side, 1.0e8));
    for (int cap = limit; cap >= 16; --cap) {
        if (pwe::isSmoothGridSize(cap))
            return cap;
    }
    return 16;
}

// Диапазон высот всей 2D-поверхности h(x, y), а не одного среза. Нужен для
// фиксированной шкалы полосы рельефа под картой. Для файла высот минимум и
// максимум известны точно; для формул поверхность сэмплируется по X и по Y
// (по всем узлам Y, чтобы не пропустить узкий гребень).
void terrainSurfaceRange(const pwe::TerrainConfig& terrain, double x0, double xMax, int ny,
                         double dy, double& lo, double& hi)
{
    if (terrain.kind == pwe::TerrainKind::HeightFile) {
        if (terrain.heightField) {
            lo = terrain.heightField->minHeight;
            hi = terrain.heightField->maxHeight;
        } else {
            lo = 0.0;
            hi = 0.0;
        }
        return;
    }

    lo = 1.0e300;
    hi = -1.0e300;
    const int yCount = std::max(ny, 2);
    constexpr int kXSamples = 512;
    for (int i = 0; i <= kXSamples; ++i) {
        const double x = x0 + (xMax - x0) * static_cast<double>(i) / kXSamples;
        for (int j = 0; j < yCount; ++j) {
            const double h = pwe::sampleTerrain(terrain, x, (j - yCount / 2) * dy).h;
            lo = std::min(lo, h);
            hi = std::max(hi, h);
        }
    }
    if (!(hi >= lo)) {
        lo = 0.0;
        hi = 0.0;
    }
}

double paramDouble(const QVariantMap& p, const char* key, double def)
{
    const auto it = p.constFind(QString::fromLatin1(key));
    if (it == p.constEnd())
        return def;
    bool ok = false;
    const double v = it->toDouble(&ok);
    return ok && std::isfinite(v) ? v : def;
}

int paramInt(const QVariantMap& p, const char* key, int def)
{
    const auto it = p.constFind(QString::fromLatin1(key));
    if (it == p.constEnd())
        return def;
    bool ok = false;
    const int v = it->toInt(&ok);
    return ok ? v : def;
}

QString paramString(const QVariantMap& p, const char* key, const QString& def)
{
    const auto it = p.constFind(QString::fromLatin1(key));
    if (it == p.constEnd())
        return def;
    return it->toString();
}

// Разбор строки срезов: что войдёт в расчёт, что больше дальности и что
// вообще не число. Нужен и решателю (parseSlices), и предупреждению под полем,
// чтобы после уменьшения xMax старый список не пропадал молча.
struct SliceParse {
    std::vector<double> inRange;
    std::vector<double> outOfRange; // первые значения для предупреждения
    long long outOfRangeCount = 0; // всего значений за концом трассы
    QStringList invalid;
    long long duplicates = 0; // повторяющиеся значения, учтённые один раз
    long long truncated = 0; // значения сверх предела maxSlices
};

// Разбиение строки срезов по запятым верхнего уровня: запятые внутри
// квадратных скобок относятся к диапазону [начало, конец, шаг].
QStringList splitSliceTokens(const QString& text)
{
    QStringList tokens;
    QString current;
    int bracketDepth = 0;
    for (const QChar ch : text) {
        if (ch == QLatin1Char('[')) {
            ++bracketDepth;
            current += ch;
        } else if (ch == QLatin1Char(']')) {
            if (bracketDepth > 0)
                --bracketDepth;
            current += ch;
        } else if (ch == QLatin1Char(',') && bracketDepth == 0) {
            tokens << current;
            current.clear();
        } else {
            current += ch;
        }
    }
    tokens << current;
    return tokens;
}

SliceParse parseSliceText(const QString& text, double xMax, int maxSlices)
{
    SliceParse res;
    maxSlices = std::clamp(maxSlices, 1, kHardMaxSlices);
    auto sameSlice = [](double a, double b) {
        return std::abs(a - b) <= 1.0e-9 * std::max({1.0, std::abs(a), std::abs(b)});
    };
    auto addValue = [&](double v) {
        if (v > xMax + 1.0e-9) {
            ++res.outOfRangeCount;
            if (res.outOfRange.size() < 8)
                res.outOfRange.push_back(v);
            return;
        }
        const auto it = std::find_if(res.inRange.begin(), res.inRange.end(),
                                     [&](double x) { return sameSlice(x, v); });
        if (it != res.inRange.end()) {
            // Дубликат не считается отдельным срезом: каждый срез — это
            // копия поля размером с сетку, и повтор молча умножал бы память.
            ++res.duplicates;
        } else if (static_cast<int>(res.inRange.size()) >= maxSlices) {
            ++res.truncated;
        } else {
            res.inRange.push_back(v);
        }
    };
    auto parseNumber = [](const QString& s, double& out) {
        bool ok = false;
        out = s.trimmed().toDouble(&ok);
        return ok && std::isfinite(out);
    };

    const QStringList parts = splitSliceTokens(text);
    for (const QString& part : parts) {
        const QString s = part.trimmed();
        if (s.isEmpty())
            continue;
        if (s.contains(QLatin1Char('[')) || s.contains(QLatin1Char(']'))) {
            if (!s.startsWith(QLatin1Char('[')) || !s.endsWith(QLatin1Char(']')) || s.size() < 2) {
                res.invalid << s;
                continue;
            }
            const QString inner = s.mid(1, s.size() - 2);
            if (inner.contains(QLatin1Char('[')) || inner.contains(QLatin1Char(']'))) {
                res.invalid << s;
                continue;
            }
            const QStringList fields = inner.split(QLatin1Char(','), Qt::KeepEmptyParts);
            double start = 0.0;
            double end = 0.0;
            double step = 0.0;
            if (fields.size() != 3 || !parseNumber(fields[0], start) ||
                !parseNumber(fields[1], end) || !parseNumber(fields[2], step) || start < 0.0 ||
                end < 0.0 || !(step > 0.0) || end < start || !(start + step > start)) {
                res.invalid << s;
                continue;
            }
            const double countD = std::floor((end - start) / step + 1.0e-9) + 1.0;
            if (!std::isfinite(countD) || countD < 1.0 || countD > 1.0e15) {
                res.invalid << s;
                continue;
            }
            const long long count = static_cast<long long>(countD);
            auto valueAt = [&](long long i) {
                double v = start + step * static_cast<double>(i);
                if (i == count - 1 && std::abs(v - end) <= 1.0e-9 * std::max(1.0, std::abs(end)))
                    v = end;
                return v;
            };
            long long nInRange = 0;
            if (start <= xMax + 1.0e-9) {
                const double lastIdx = std::floor((xMax + 1.0e-9 - start) / step + 1.0e-9);
                if (lastIdx >= static_cast<double>(count - 1))
                    nInRange = count;
                else if (lastIdx >= 0.0)
                    nInRange = static_cast<long long>(lastIdx) + 1;
            }
            long long i = 0;
            for (; i < nInRange && static_cast<int>(res.inRange.size()) < maxSlices; ++i)
                addValue(valueAt(i));
            const long long remainingInRange = nInRange - i;
            if (remainingInRange > 0) {
                // Хвост диапазона уже не помещается в предел числа срезов.
                // Часть его значений может совпадать с уже заданными вручную.
                long long tailDuplicates = 0;
                for (double existing : res.inRange) {
                    const double kD = (existing - start) / step;
                    if (!std::isfinite(kD) || kD < static_cast<double>(i) ||
                        kD >= static_cast<double>(nInRange))
                        continue;
                    const long long k = static_cast<long long>(std::llround(kD));
                    if (k >= i && k < nInRange && sameSlice(valueAt(k), existing))
                        ++tailDuplicates;
                }
                res.duplicates += tailDuplicates;
                res.truncated += remainingInRange - tailDuplicates;
            }
            const long long outCount = count - nInRange;
            if (outCount > 0) {
                res.outOfRangeCount += outCount;
                for (long long k = nInRange; k < count && res.outOfRange.size() < 8; ++k)
                    res.outOfRange.push_back(valueAt(k));
            }
            continue;
        }
        bool ok = false;
        const double v = s.toDouble(&ok);
        if (!ok || !std::isfinite(v) || v < 0.0)
            res.invalid << s;
        else
            addValue(v);
    }
    return res;
}

std::vector<double> parseSlices(const QString& text, double xMax, int maxSlices)
{
    std::vector<double> out = parseSliceText(text, xMax, maxSlices).inRange;
    // Пустой список (или все значения вне дальности) — один срез на xMax.
    if (out.empty())
        out.push_back(xMax);
    return out;
}

// Число знаков после запятой для подписей срезов. Одного знака мало для
// дробного шага: [90, 95, 0.02] давал бы подряд «90.0, 90.0, 90.0…», и по
// выпадающему списку нельзя было понять, какие дальности выбраны. Берём
// минимум, который различает соседние срезы и не округляет саму дальность;
// по умолчанию остаётся один знак, как и раньше.
int sliceLabelDecimals(const std::vector<double>& values)
{
    constexpr int kMaxDecimals = 9;
    int decimals = 1;

    std::vector<double> sorted = values;
    std::sort(sorted.begin(), sorted.end());
    double minGap = std::numeric_limits<double>::infinity();
    for (size_t i = 1; i < sorted.size(); ++i) {
        const double gap = sorted[i] - sorted[i - 1];
        const double tol = 1.0e-9 * std::max({1.0, std::abs(sorted[i]), std::abs(sorted[i - 1])});
        if (gap > tol)
            minGap = std::min(minGap, gap);
    }
    if (std::isfinite(minGap) && minGap > 0.0) {
        while (decimals < kMaxDecimals && std::pow(10.0, -decimals) > minGap)
            ++decimals;
    }

    for (double v : values) {
        if (!std::isfinite(v))
            continue;
        const double tol = 1.0e-9 * std::max(1.0, std::abs(v));
        while (decimals < kMaxDecimals) {
            const double scale = std::pow(10.0, decimals);
            const double rounded = std::round(v * scale) / scale;
            if (std::abs(rounded - v) <= tol)
                break;
            ++decimals;
        }
    }
    return decimals;
}

QString sliceLabel(double x, int decimals)
{
    return QStringLiteral("x = %1 м").arg(numfmt::number(x, decimals));
}

QStringList sliceLabelsForValues(const std::vector<double>& xs)
{
    const int decimals = sliceLabelDecimals(xs);
    QStringList labels;
    labels.reserve(static_cast<qsizetype>(xs.size()));
    for (double x : xs)
        labels << sliceLabel(x, decimals);
    return labels;
}

// Подписи срезов по запрошенным дальностям. Дальности известны до расчёта,
// поэтому список в панели можно заполнить сразу: иначе во время счёта он
// пуст, хотя срезы уже запланированы. Отбор повторяет решатель (PweSolver:
// отсечение по [x0, xMax], сортировка, схлопывание повторов), поэтому
// подписи совпадают с теми, что появятся после прогона.
QStringList sliceLabelsFor(const std::vector<double>& ranges, double x0, double xMax)
{
    std::vector<double> targets;
    for (double r : ranges) {
        if (r >= x0 - 1.0e-9 && r <= xMax + 1.0e-9)
            targets.push_back(std::clamp(r, x0, xMax));
    }
    if (targets.empty())
        targets.push_back(xMax);
    std::sort(targets.begin(), targets.end());
    targets.erase(std::unique(targets.begin(), targets.end()), targets.end());

    return sliceLabelsForValues(targets);
}

// Текстовое имя величины на срезе для файла поля и обратное преобразование.
QString displayModeText(pwe::DisplayMode mode)
{
    switch (mode) {
    case pwe::DisplayMode::FieldDb:
        return QStringLiteral("field");
    case pwe::DisplayMode::LossDb:
        return QStringLiteral("loss");
    case pwe::DisplayMode::AttenuationDb:
        break;
    }
    return QStringLiteral("attenuation");
}

pwe::DisplayMode displayModeFromText(const QString& text)
{
    if (text == QStringLiteral("field"))
        return pwe::DisplayMode::FieldDb;
    if (text == QStringLiteral("loss"))
        return pwe::DisplayMode::LossDb;
    return pwe::DisplayMode::AttenuationDb;
}

double percentileOf(std::vector<double>& values, double q)
{
    if (values.empty())
        return 0.0;
    const size_t n = values.size();
    const size_t k = static_cast<size_t>(std::clamp(q, 0.0, 1.0) * static_cast<double>(n - 1));
    std::nth_element(values.begin(), values.begin() + static_cast<long>(k), values.end());
    return values[k];
}

// Величина не определена: опорное поле ушло в численный ноль. Отличается от
// реальных −120 дБ, поэтому такие ячейки не попадают в статистику и профиль.
constexpr double kNoValue = -1.0e30;

// Значение в точке между строками рельефо-связанной сетки. Выбранная высота Z
// пересчитывается в дробную строку Z′ = Z − (h(y) − h_min); округление до
// ближайшего узла давало ступеньку каждый раз, когда рельеф вдоль Y поднимал
// точку на следующую строку. На горизонтальном профиле это выглядело зубчатой
// пилой — тем заметнее, чем быстрее поле меняется по Z (у верхней границы
// области). Интерполируем линейно между двумя соседними строками; ячейки
// «нет данных» не размываем: если определена только одна строка, берём её.
template <typename RowValue> double interpolateRow(int nz, double rowF, RowValue&& valueAtRow)
{
    // NaN/∞ до clamp: std::clamp их пропускает, а floor(NaN) и приведение к int
    // дают неопределённое поведение и чтение за границей строки.
    if (nz <= 0 || !std::isfinite(rowF))
        return kNoValue;
    const double f = std::clamp(rowF, 0.0, static_cast<double>(nz - 1));
    const int lo = static_cast<int>(std::floor(f));
    const int hi = std::min(lo + 1, nz - 1);
    const double frac = f - static_cast<double>(lo);
    const double vLo = valueAtRow(lo);
    const double vHi = valueAtRow(hi);
    const bool okLo = vLo > -1.0e29;
    const bool okHi = vHi > -1.0e29;
    if (!okLo && !okHi)
        return kNoValue;
    if (!okLo)
        return vHi;
    if (!okHi)
        return vLo;
    return vLo + (vHi - vLo) * frac;
}

// FileDialog.defaultSuffix применяется не всеми нативными диалогами: портал
// на Linux может вернуть имя без расширения. Поэтому расширение формата
// дописываем сами — только если у последнего элемента пути его нет. Явно
// заданное расширение (в том числе выбранное через «Все файлы») не трогаем.
QString withDefaultSuffix(const QString& path, const QString& suffix)
{
    const QString target = path.trimmed();
    if (target.isEmpty())
        return target;
    const QString fileName = QFileInfo(target).fileName();
    // Пустой элемент — путь каталога, а не имя файла: не придумываем имя.
    if (fileName.isEmpty())
        return target;
    // Скрытый файл (.session) расширения не имеет; точка на конце — тоже.
    const qsizetype dot = fileName.lastIndexOf(QLatin1Char('.'));
    if (dot > 0 && dot < fileName.size() - 1)
        return target;
    QString base = target;
    while (base.endsWith(QLatin1Char('.')))
        base.chop(1);
    return base + QLatin1Char('.') + suffix;
}

} // namespace

FieldBackend::FieldBackend(QObject* parent)
    : QObject(parent)
{
    // Счётчик прошедшего времени обновляется раз в секунду: чаще незачем, а
    // строка не должна дёргаться на десятых.
    m_clockTimer.setInterval(1000);
    m_clockTimer.setTimerType(Qt::CoarseTimer);
    connect(&m_clockTimer, &QTimer::timeout, this, &FieldBackend::updateElapsed);

    // Предел сетки по ОЗУ определяется один раз при запуске. Берём не больше
    // 60% свободной и не больше половины всей памяти: решателю нужны и
    // другие буферы, а системе — запас. Произведение Ny·Nz ограничено
    // бюджетом ячеек, поэтому «длинная» сетка 2048×256 допустима так же,
    // как «квадратная» 1024×512.
    const MemoryInfo mem = queryMemory();
    double budgetBytes = 0.0;
    if (mem.valid && mem.totalBytes > 0.0)
        budgetBytes = std::min(0.60 * mem.availBytes, 0.50 * mem.totalBytes);

    // Диагностический/тестовый ограничитель: PWE_MEMORY_BUDGET_MB позволяет
    // проверить поведение на машине с малым ОЗУ, не меняя реальную память.
    // При известном объёме ОЗУ он может только уменьшить бюджет; если объём
    // определить не удалось, он задаёт бюджет сам.
    const QByteArray overrideMb = qgetenv("PWE_MEMORY_BUDGET_MB");
    bool overrideOk = false;
    const double overrideValue = overrideMb.toDouble(&overrideOk);
    if (overrideOk && overrideValue > 0.0) {
        const double overrideBytes = overrideValue * 1024.0 * 1024.0;
        budgetBytes = (budgetBytes > 0.0) ? std::min(budgetBytes, overrideBytes) : overrideBytes;
        m_memoryOverride = true;
    }

    if (budgetBytes > 0.0) {
        m_budgetBytes = budgetBytes;
        const double budgetCells = std::max(budgetBytes / kBytesPerCell, 1.0);
        const int cap = axisCapFromBudget(budgetCells);
        m_maxNy = cap;
        m_maxNz = cap;
        m_maxCells = static_cast<long long>(std::min(budgetCells, 1.0e15));

        m_memoryNote =
            QStringLiteral("Предел по памяти: до %1 × %2 по осям (бюджет %3 млн ячеек, ≈ %4 при "
                           "~%5 Б/ячейку")
                .arg(m_maxNy)
                .arg(m_maxNz)
                .arg(numfmt::number(static_cast<double>(m_maxCells) / 1.0e6, 2))
                .arg(formatBytes(static_cast<double>(m_maxCells) * kBytesPerCell))
                .arg(static_cast<int>(kBytesPerCell));
        if (mem.valid)
            m_memoryNote += QStringLiteral("; ОЗУ %1, свободно %2")
                                .arg(formatBytes(mem.totalBytes), formatBytes(mem.availBytes));
        else
            m_memoryNote += QStringLiteral("; объём ОЗУ определить не удалось");
        m_memoryNote += QStringLiteral(")");
        m_memoryNote +=
            QStringLiteral("; срезы, объекты и опции входят в тот же бюджет (~%1 Б/ячейку на срез)")
                .arg(static_cast<int>(kBytesPerSliceCell));
        if (m_memoryOverride)
            m_memoryNote += QStringLiteral(" · бюджет задан вручную");
        if (mem.valid && mem.totalBytes > 0.0 && mem.availBytes < 0.60 * mem.totalBytes) {
            const int busyPercent = static_cast<int>(
                std::lround(100.0 * (1.0 - std::clamp(mem.availBytes / mem.totalBytes, 0.0, 1.0))));
            m_memoryWarning =
                QStringLiteral("Свободной памяти мало: свободно %1 из %2 (занято ~%3 %%). "
                               "Предел по памяти снижен — закройте лишние программы, чтобы "
                               "использовать больше ОЗУ.")
                    .arg(formatBytes(mem.availBytes), formatBytes(mem.totalBytes))
                    .arg(busyPercent);
        }
    } else {
        m_maxNy = kFallbackGridAxis;
        m_maxNz = kFallbackGridAxis;
        m_maxCells = 1LL * kFallbackGridAxis * kFallbackGridAxis;
        m_memoryNote =
            QStringLiteral("Предел по памяти: до %1 × %2 (объём ОЗУ определить не удалось)")
                .arg(m_maxNy)
                .arg(m_maxNz);
    }
}

FieldBackend::~FieldBackend()
{
    m_cancel = true;
    m_pause = false;
    if (m_future.isRunning())
        m_future.waitForFinished();
    if (m_fieldSaveFuture.isRunning())
        m_fieldSaveFuture.waitForFinished();
}

bool FieldBackend::configFromParams(const QVariantMap& params, pwe::SolverConfig& cfg,
                                    QString* terrainFileName, QString* terrainFormat,
                                    QString* error, bool useTerrainCache,
                                    QStringList* terrainNotes) const
{
    cfg = pwe::SolverConfig();
    cfg.grid.ny = paramInt(params, "ny", 256);
    cfg.grid.nz = paramInt(params, "nz", 256);
    if (!pwe::isSmoothGridSize(cfg.grid.ny) || !pwe::isSmoothGridSize(cfg.grid.nz) ||
        cfg.grid.ny < 16 || cfg.grid.nz < 16) {
        if (error != nullptr)
            *error = QStringLiteral("Сетка Ny и Nz должна иметь допустимый размер 2^k · 3^l "
                                    "(l ≤ 3, минимум 16 × 16)");
        return false;
    }
    const long long gridCells = static_cast<long long>(cfg.grid.ny) * cfg.grid.nz;
    // Предел сетки задаёт только бюджет ОЗУ: жёстких потолков 8192×4096
    // нет, на машине с большим объёмом памяти он растёт вместе с ним.
    // Ограничиваем произведение Ny·Nz, а не каждую ось отдельно, поэтому
    // вытянутые сетки допустимы наравне с квадратными.
    if (gridCells > m_maxCells) {
        if (error != nullptr) {
            const QString limitText =
                m_budgetBytes > 0.0
                    ? QStringLiteral("бюджет ОЗУ — %1").arg(formatBytes(m_budgetBytes))
                    : QStringLiteral("объём ОЗУ определить не удалось");
            *error = QStringLiteral("Сетка %1 × %2 (%3 ячеек) превышает предел по памяти "
                                    "(бюджет — %4 ячеек; %5). Уменьшите размеры области или "
                                    "увеличьте шаги dy и dz.")
                         .arg(cfg.grid.ny)
                         .arg(cfg.grid.nz)
                         .arg(gridCells)
                         .arg(m_maxCells)
                         .arg(limitText);
        }
        return false;
    }
    cfg.grid.dy = paramDouble(params, "dy", 0.10);
    cfg.grid.dz = paramDouble(params, "dz", 0.10);
    // x0/xMax нужны для загрузки рельефа и разбора срезов в конце: список
    // срезов зависит от фактической оценки памяти после разбора всех опций.
    cfg.x0 = 0.0;
    cfg.xMax = paramDouble(params, "xMax", 180.0);

    cfg.frequencyHz = paramDouble(params, "frequencyMHz", 1000.0) * 1.0e6;
    // Качество поперечной сетки нужно ядру, чтобы согласовать требование к
    // диэлектрику объекта: λ/(4·n), λ/(6·n) или λ/(8·n) вместо всегда
    // λ/(10·n). Если передан явный ключ quality, берём его; иначе
    // восстанавливаем из фактического шага λ / max(dy, dz), чтобы advise и
    // решатель проверяли сетку тем же критерием, по которому её строила
    // авто-сетка.
    {
        const QString quality = paramString(params, "quality", QString());
        if (!quality.isEmpty()) {
            cfg.grid.qualityDiv = (quality == QStringLiteral("fine"))    ? 10.0
                                  : (quality == QStringLiteral("draft")) ? 4.0
                                                                         : 6.0;
        } else if (cfg.frequencyHz > 0.0 && std::max(cfg.grid.dy, cfg.grid.dz) > 0.0) {
            const double lam = pwe::kSpeedOfLight / cfg.frequencyHz;
            const double actualDiv = lam / std::max(cfg.grid.dy, cfg.grid.dz);
            cfg.grid.qualityDiv = (actualDiv >= 8.0) ? 10.0 : (actualDiv >= 5.0) ? 6.0 : 4.0;
        }
    }
    // Рефракция через эффективный радиус Земли: R_eff = k·R⊕.
    // 0 — плоская Земля, 4/3 — стандартная атмосфера.
    cfg.earthRadiusFactor = paramDouble(params, "earthRadiusFactor", 0.0);
    // Модифицированная рефракция на нулевой высоте M0, M-единицы:
    // M(z') = M0 + z'/R_eff·10^6. На |u| не влияет (общая фаза по X),
    // но задаёт абсолютный уровень профиля рефракции.
    cfg.refractivityM0 = paramDouble(params, "refractivityM0", 0.0);
    cfg.dx = paramDouble(params, "dx", 1.0);

    cfg.antenna.height = paramDouble(params, "antennaHeight", 10.0);
    cfg.antenna.elevationDeg = paramDouble(params, "elevationDeg", 0.0);
    cfg.antenna.azimuthDeg = paramDouble(params, "azimuthDeg", 0.0);
    cfg.antenna.beamWidthYDeg = paramDouble(params, "beamWidthYDeg", 6.0);
    cfg.antenna.beamWidthZDeg = paramDouble(params, "beamWidthZDeg", 4.0);
    cfg.antenna.cosinePower = paramDouble(params, "cosinePower", 2.0);
    cfg.antenna.pattern = (paramString(params, "antennaPattern", QStringLiteral("gaussian")) ==
                           QStringLiteral("cosine"))
                              ? pwe::AntennaPattern::CosinePower
                              : pwe::AntennaPattern::Gaussian;

    cfg.terrain = terrainparams::config(params);

    // Рельеф из файла высот: сетка растягивается на область расчёта (X от 0
    // до xMax, Y на полную ширину сетки вместе с PML). Высота ≤ 0 не
    // допускается, поэтому загрузчик при необходимости поднимает весь рельеф.
    if (cfg.terrain.kind == pwe::TerrainKind::HeightFile) {
        const QString path = paramString(params, "terrainFile", QString());
        // Узлы решателя: y_j = (j - ny/2)·dy, то есть диапазон
        // [-(ny/2)·dy, (ny/2-1)·dy] шириной (ny-1)·dy. Загрузчик центрирует
        // сетку в 0, поэтому y0 задаём явно — иначе DEM растягивается на
        // лишнюю ячейку и сдвигается вверх на dy/2.
        const double ny = static_cast<double>(std::max(cfg.grid.ny, 2));
        const double ySpan = (ny - 1.0) * cfg.grid.dy;
        const double y0 = -0.5 * ny * cfg.grid.dy;
        // m_maxCells — бюджет по числу ячеек, посчитанный по ОЗУ. Ограничиваем
        // им и сетку файла высот: иначе загрузчик возьмёт дефолтные 4 млн
        // ячеек и выделит память сверх бюджета.
        const terrainfile::Result loaded =
            useTerrainCache
                ? loadTerrainCached(path, cfg.xMax, ySpan, static_cast<int>(m_maxCells), y0)
                : terrainfile::load(path, cfg.xMax, ySpan, static_cast<int>(m_maxCells), y0);
        if (!loaded.ok) {
            if (error != nullptr)
                *error = QStringLiteral("Не удалось загрузить файл высот «%1»: %2")
                             .arg(path, loaded.error);
            return false;
        }
        cfg.terrain.heightField = loaded.field;
        if (terrainFileName != nullptr)
            *terrainFileName = QFileInfo(path).fileName();
        if (terrainFormat != nullptr)
            *terrainFormat = loaded.format;
        if (terrainNotes != nullptr)
            *terrainNotes = loaded.notes;
    }

    cfg.epsR = paramDouble(params, "epsR", 15.0);
    cfg.sigma = paramDouble(params, "groundSigma", 0.005);
    cfg.polarization = (paramString(params, "polarization", QStringLiteral("horizontal")) ==
                        QStringLiteral("vertical"))
                           ? pwe::Polarization::Vertical
                           : pwe::Polarization::Horizontal;

    // Крупные объекты в области расчёта (см. src/core/object.hpp): объёмные
    // включения с электрофизическими свойствами или непрозрачные маски.
    // Список "objects" главный; старые плоские ключи object* дают один объект.
    cfg.objects = terrainparams::objectConfigs(params, m_objectReflectionPasses);
    cfg.object = cfg.objects.front();

    // Пределы авто-уточнения сетки внутри объекта: суммарно базовая и
    // уточнённая сетки должны оставаться в бюджете по числу ячеек. Отдельных
    // потолков по осям уточнённой сетки нет — её ограничивает произведение.
    cfg.maxCells = m_maxCells;
    cfg.maxGridNy = 0;
    cfg.maxGridNz = 0;

    cfg.pmlWidth = paramInt(params, "pmlWidth", 16);
    cfg.pmlStrength = paramDouble(params, "pmlStrength", 8.0);
    cfg.autoPml = paramInt(params, "autoPml", 0) != 0;
    cfg.pmlTargetDb = paramDouble(params, "pmlTargetDb", -60.0);
    cfg.sorOmega = paramDouble(params, "sorOmega", 1.0);
    cfg.sorMaxIter = paramInt(params, "sorMaxIter", 80);
    cfg.sorTol = paramDouble(params, "sorTol", 1.0e-5);
    cfg.threads = paramInt(params, "threads", 0);
    // Широкоугольная коррекция включается отдельно: она расширяет диапазон
    // углов, но стоит двух БПФ на шаг.
    cfg.wideAngle = paramInt(params, "wideAngle", 0) != 0;
    // Точный наклон рельефа включён всегда: переключателя в интерфейсе нет.
    // Ключ остаётся только ради pwe_bench, который сравнивает оба режима.
    cfg.spectralSlope = paramInt(params, "spectralSlope", 1) != 0;

    const QString modeText = paramString(params, "mode", QStringLiteral("attenuation"));
    cfg.mode = (modeText == QStringLiteral("field"))  ? pwe::DisplayMode::FieldDb
               : (modeText == QStringLiteral("loss")) ? pwe::DisplayMode::LossDb
                                                      : pwe::DisplayMode::AttenuationDb;

    // Число срезов и допустимость автоуточнения сетки зависят от полной
    // оценки памяти решателя: опций wideAngle/spectralSlope, объектов, MG для
    // диэлектрика и многопроходных отражений. Поэтому разбираем срезы и
    // задаём maxCells после того, как разобраны все параметры.
    const double terrainBytes = solverTerrainBytes(cfg);
    int plannedScale = 1;
    {
        pwe::SolverConfig probe = cfg;
        probe.maxCells = 0;
        probe.maxGridNy = 0;
        probe.maxGridNz = 0;
        std::vector<pwe::ObjectGeometry> geoms;
        for (const pwe::ObjectConfig& oc : pwe::enabledObjectConfigs(cfg)) {
            pwe::ObjectGeometry g = pwe::prepareObject(oc, cfg.terrain, cfg.frequencyHz);
            if (g.enabled)
                geoms.push_back(std::move(g));
        }
        if (!geoms.empty())
            plannedScale = pwe::planObjectRefinement(probe, geoms).scale;
    }
    const SolverMemoryProfile profile = solverMemoryProfile(cfg, cfg.grid.ny, cfg.grid.nz);
    const double extraPerSlice =
        (profile.reflectionPasses > 1) ? static_cast<double>(gridCells) * 16.0 : 0.0;
    const double solverBaseBytes =
        estimateSolverBytes(cfg, gridCells, plannedScale, 0) + terrainBytes;
    const int maxSlices =
        sliceLimitForSolver(m_budgetBytes, solverBaseBytes, gridCells, cfg.grid.ny, extraPerSlice);
    cfg.sliceRanges = parseSlices(
        paramString(params, "slices", QStringLiteral("40, [50, 60, 2], 180")), cfg.xMax, maxSlices);

    const int sliceCount = static_cast<int>(cfg.sliceRanges.size());
    const double sliceBytes = static_cast<double>(gridCells) * kBytesPerSliceCell +
                              static_cast<double>(cfg.grid.ny) * kBytesPerSliceColumn;
    const double availableForSolver =
        m_budgetBytes > 0.0
            ? m_budgetBytes - terrainBytes - static_cast<double>(sliceCount) * sliceBytes
            : 0.0;
    long long refineCells = m_maxCells;
    if (m_budgetBytes > 0.0 && gridCells > 0) {
        // При факторе ×2 уточнённая сетка содержит 4·baseCells, а ядро
        // разрешает её при baseCells + 4·baseCells <= maxCells. Подбираем
        // maxCells так, чтобы фактическая оценка памяти уточнённого расчёта
        // укладывалась в остаток бюджета после срезов и рельефа.
        const double refinedPerCell =
            estimateSolverBytes(cfg, gridCells, 2, sliceCount) / static_cast<double>(gridCells);
        if (refinedPerCell > 0.0 && availableForSolver > 0.0) {
            const double refinedCellsBudget = std::floor(5.0 * availableForSolver / refinedPerCell);
            refineCells = static_cast<long long>(
                std::clamp(refinedCellsBudget, 1.0, static_cast<double>(m_maxCells)));
        } else {
            refineCells = 1;
        }
    }
    cfg.maxCells = refineCells;
    return true;
}

terrainfile::Result FieldBackend::loadTerrainCached(const QString& path, double xMax, double ySpan,
                                                    int maxCells, double y0, bool noteScaling) const
{
    // Загрузчик сам заменяет нечисловой y0 на симметричный диапазон; здесь
    // повторяем ту же подстановку, иначе NaN в ключе кэша никогда не совпадёт
    // сам с собой и кэш будет промахиваться всегда.
    const double y0Resolved = std::isfinite(y0) ? y0 : -0.5 * std::max(ySpan, 1.0e-6);

    const QFileInfo info(path);
    const qint64 size = info.size();
    const qint64 modifiedMs = info.lastModified().toMSecsSinceEpoch();

    const TerrainCache& cached = m_terrainCache;
    if (cached.field && cached.path == path && cached.size == size &&
        cached.modifiedMs == modifiedMs && cached.maxCells == maxCells && cached.xMax == xMax &&
        cached.ySpan == ySpan && cached.y0 == y0Resolved && cached.noteScaling == noteScaling) {
        terrainfile::Result hit;
        hit.ok = true;
        hit.format = cached.format;
        hit.notes = cached.notes;
        hit.field = cached.field;
        return hit;
    }

    terrainfile::Result loaded =
        terrainfile::load(path, xMax, ySpan, maxCells, y0Resolved, noteScaling);
    if (loaded.ok) {
        m_terrainCache.path = path;
        m_terrainCache.size = size;
        m_terrainCache.modifiedMs = modifiedMs;
        m_terrainCache.maxCells = maxCells;
        m_terrainCache.xMax = xMax;
        m_terrainCache.ySpan = ySpan;
        m_terrainCache.y0 = y0Resolved;
        m_terrainCache.noteScaling = noteScaling;
        m_terrainCache.field = loaded.field;
        m_terrainCache.format = loaded.format;
        m_terrainCache.notes = loaded.notes;
    }
    return loaded;
}

void FieldBackend::start(const QVariantMap& params)
{
    if (m_running)
        return;

    setErrorText(QString());

    pwe::SolverConfig cfg;
    QString cfgError;
    QStringList terrainNotes;
    QString newTerrainFileName;
    QString newTerrainFileFormat;
    if (!configFromParams(params, cfg, &newTerrainFileName, &newTerrainFileFormat, &cfgError, false,
                          &terrainNotes)) {
        setStatus(QStringLiteral("Расчёт не запущен"));
        setErrorText(cfgError);
        return;
    }
    // Примечания загрузчика (масштабирование, NODATA, сдвиг высот) — в журнал:
    // иначе, например, смена масштаба DEM остаётся незамеченной.
    for (const QString& note : terrainNotes) {
        pwe::logging::write(
            "INFO",
            QStringLiteral("Файл высот «%1»: %2").arg(newTerrainFileName, note).toStdString());
    }

    // Проверка памяти до запуска: сетка, автоуточнение под объекты, срезы и
    // рельеф из файла высот не должны выходить за бюджет ОЗУ. Иначе
    // приложение уйдёт в своп или будет убито системой. Сообщение содержит
    // конкретный предел, чтобы было понятно, что менять.
    const long long cells = static_cast<long long>(std::max(cfg.grid.ny, 0)) *
                            static_cast<long long>(std::max(cfg.grid.nz, 0));
    const long long sliceCount = static_cast<long long>(cfg.sliceRanges.size());
    const double terrainBytes = solverTerrainBytes(cfg);
    int refineScale = 1;
    {
        std::vector<pwe::ObjectGeometry> geoms;
        for (const pwe::ObjectConfig& oc : pwe::enabledObjectConfigs(cfg)) {
            pwe::ObjectGeometry g = pwe::prepareObject(oc, cfg.terrain, cfg.frequencyHz);
            if (g.enabled)
                geoms.push_back(std::move(g));
        }
        if (!geoms.empty())
            refineScale = pwe::planObjectRefinement(cfg, geoms).scale;
    }
    const double sliceBytes = static_cast<double>(cells) * kBytesPerSliceCell +
                              static_cast<double>(std::max(cfg.grid.ny, 0)) * kBytesPerSliceColumn;
    const double solverBytes =
        estimateSolverBytes(cfg, cells, refineScale, static_cast<int>(sliceCount));
    const double totalBytes =
        solverBytes + static_cast<double>(sliceCount) * sliceBytes + terrainBytes;
    if (cells > m_maxCells) {
        setStatus(QStringLiteral("Расчёт не запущен"));
        const QString budgetText =
            m_budgetBytes > 0.0 ? formatBytes(m_budgetBytes) : QStringLiteral("не определён");
        setErrorText(QStringLiteral("Сетка %1 × %2 = %3 ячеек превышает предел по памяти "
                                    "(бюджет — %4 ячеек; ОЗУ — %5). "
                                    "Уменьшите размеры области или увеличьте шаги dy и dz.")
                         .arg(cfg.grid.ny)
                         .arg(cfg.grid.nz)
                         .arg(cells)
                         .arg(m_maxCells)
                         .arg(budgetText));
        return;
    }
    if (m_budgetBytes > 0.0 && totalBytes > m_budgetBytes) {
        setStatus(QStringLiteral("Расчёт не запущен"));
        setErrorText(
            QStringLiteral("Сетка %1 × %2 с %3 срезами требует ≈ %4 памяти — это превышает "
                           "предел по памяти (бюджет — %5). Уменьшите размеры области, "
                           "число срезов или увеличьте шаги dy и dz.")
                .arg(cfg.grid.ny)
                .arg(cfg.grid.nz)
                .arg(sliceCount)
                .arg(formatBytes(totalBytes))
                .arg(formatBytes(m_budgetBytes)));
        return;
    }

    {
        // Событие запуска: по журналу видно, что именно считалось и с какими
        // параметрами. Вместе со строкой «Решатель: старт» это позволяет
        // отличить новый запуск от внутреннего перезапуска трассы.
        std::ostringstream os;
        os << "Запуск расчёта: xMax=" << cfg.xMax << " м, dx=" << cfg.dx << " м, сетка "
           << cfg.grid.ny << "×" << cfg.grid.nz << " (dy=" << cfg.grid.dy
           << " м, dz=" << cfg.grid.dz << " м), f=" << (cfg.frequencyHz / 1.0e6) << " МГц, рельеф="
           << terrainparams::text(params, "terrainKind", QStringLiteral("hill")).toStdString()
           << ", срезов=" << cfg.sliceRanges.size() << ", скругление R=" << cfg.terrain.roundRadius
           << " м"
           << ", PML=" << (cfg.autoPml ? "авто" : QString::number(cfg.pmlWidth)).toStdString()
           << ", потоков=" << paramInt(params, "threads", 0)
           << ", анимация=" << (paramInt(params, "liveMap", 1) != 0 ? 1 : 0);
        if (!newTerrainFileName.isEmpty())
            os << ", файл высот: " << newTerrainFileName.toStdString();
        const std::vector<pwe::ObjectConfig> logObjects = pwe::enabledObjectConfigs(cfg);
        if (logObjects.size() == 1) {
            const pwe::ObjectConfig& oc = logObjects.front();
            os << ", объект=" << objectShapeTitle(oc.shape).toStdString()
               << (oc.opaque ? " (непрозрачный)" : "") << " в (" << oc.centerX << ", " << oc.centerY
               << ")";
            if (oc.shape == pwe::ObjectShape::Tower)
                os << " (этажей=" << oc.floors << ", высота потолка=" << oc.ceilingHeight
                   << " м, толщина стен=" << oc.wallThickness << " м, остекление=" << oc.glazing
                   << ", оконных стен=" << oc.windowWalls << ")";
        } else if (!logObjects.empty()) {
            os << ", объектов=" << logObjects.size() << ":";
            for (const pwe::ObjectConfig& oc : logObjects) {
                os << " " << objectShapeTitle(oc.shape).toStdString()
                   << (oc.opaque ? " (непрозрачный)" : "") << " в (" << oc.centerX << ", "
                   << oc.centerY << ");";
            }
        }
        if (m_budgetBytes > 0.0)
            os << ", бюджет ОЗУ=" << formatBytes(m_budgetBytes).toStdString();
        pwe::logging::event(os.str());
    }

    // Общая шкала высот для полосы рельефа под картой: максимум по всей
    // поверхности, а не по текущему срезу. Иначе при малом перепаде высот
    // на срезе профиль растягивался бы на всю полосу.
    double newTerrainGlobalMin = 0.0;
    double newTerrainGlobalMax = 0.0;
    terrainSurfaceRange(cfg.terrain, cfg.x0, cfg.xMax, cfg.grid.ny, cfg.grid.dy,
                        newTerrainGlobalMin, newTerrainGlobalMax);

    // Высота местности под источником — нужна, чтобы на карте правильно
    // проецировать антенну в Z′ текущего среза (см. m_sourceTerrainH).
    // Считаем после загрузки файла высот: иначе для HeightFile будет ноль.
    const double newSourceTerrainH = pwe::sampleTerrain(cfg.terrain, cfg.x0, 0.0).h;
    m_terrainFileName = newTerrainFileName;
    m_terrainFileFormat = newTerrainFileFormat;
    m_terrainGlobalMin = newTerrainGlobalMin;
    m_terrainGlobalMax = newTerrainGlobalMax;
    m_sourceTerrainH = newSourceTerrainH;

    // Живая карта во время счёта: каждый кадр — срез поля и обратное БПФ
    // опорного поля (см. buildSlice), на сетке 512² это около четверти
    // времени. Можно отключить, если анимация не нужна (см. PweSolver::LiveFn).
    //
    // Опорное поле считается для каждого кадра, в том числе в режиме «Поле»:
    // тогда величину на карте (F / Поле / Потери) и ось высоты можно менять
    // прямо во время счёта и на паузе, не теряя уже показанный кадр.
    m_liveMap = paramInt(params, "liveMap", 1) != 0;

    // Стартовое число потоков и живой канал для его смены на ходу. Если
    // пользователь ещё до запуска выставил другое значение, оно уже лежит в
    // m_liveThreads, но параметры запуска главнее: прогон стартует с тем
    // числом, что пришло в params.
    m_liveThreads->store(cfg.threads, std::memory_order_relaxed);
    cfg.liveThreads = m_liveThreads;

    const pwe::DisplayMode previousMode = m_config.mode;
    m_config = cfg;
    if (m_config.mode != previousMode)
        emit valueNameChanged();
    m_pmlWidthUsed = 0;
    m_runHintsValid = false;
    m_pmlUsedText.clear();
    // Предупреждение относилось к прежнему результату; карта сейчас будет
    // очищена, поэтому и предупреждение не должно висеть до первого кадра.
    if (!m_warningText.isEmpty()) {
        m_warningText.clear();
        emit warningTextChanged();
    }
    // Готовых срезов ещё нет, но их дальности уже известны: список в панели
    // заполняем сразу, чтобы во время счёта он не был пустым. После прогона
    // подписи пересобираются по фактическим срезам (см. onFinished).
    m_cancel = false;
    m_currentX.store(cfg.x0, std::memory_order_relaxed);
    m_currentXNotified = cfg.x0;
    m_slices.clear();
    m_sliceIndex = 0;
    m_sliceLabels = sliceLabelsFor(cfg.sliceRanges, cfg.x0, cfg.xMax);
    m_sliceData.clear();
    m_sliceExact.clear();
    m_sliceTerrain.clear();
    m_sliceObjects.clear();
    ++m_sliceRevision;
    m_summary.clear();
    m_summaryDetail.clear();
    m_runInfo.clear();
    m_liveIncoming.reset();
    m_previewSlice.reset();
    m_liveQueued = false;
    setRunning(true);

    emit pmlUsedTextChanged();
    emit sliceLabelsChanged();
    emit sliceIndexChanged();
    emit sliceDataChanged();
    emit sliceRevisionChanged();
    emit summaryChanged();
    emit summaryDetailChanged();
    emit runInfoChanged();
    emit currentXChanged();

    m_pause = false;
    setPaused(false);
    m_pausedMs = 0;
    m_pauseStartMs = 0;
    m_etaSec = -1.0;
    m_etaBaseSec = 0.0;
    m_etaBaseFraction = 0.0;
    m_etaLastFraction = 0.0;
    m_etaAnchored = false;
    m_etaPassIndex = 0;
    m_etaPassStartSec = 0.0;
    m_etaPassElapsed = 0.0;
    m_etaPassFraction = 0.0;
    m_etaSegElapsed = 0.0;
    m_etaSegFraction = 0.0;
    m_etaPassTotalSec = -1.0;
    m_etaLastPassSec = 0.0;
    m_etaReflectedAvgSec = 0.0;
    m_etaReflectedCompleted = 0;
    m_etaTimer.start();
    setEtaText(QString());
    setElapsedText(QStringLiteral("Прошло 0 с"));
    m_clockTimer.start();
    setProgress(0.0);
    setStatus(QStringLiteral("Подготовка расчёта…"));

    m_future = QtConcurrent::run([this, cfg, liveMap = m_liveMap]() {
        // Живая карта: каждый кадр — это срез поля и обратное БПФ опорного
        // поля (см. buildSlice), поэтому её можно отключить, если анимация не
        // нужна: расчёт от этого только быстрее. Прогресс и срезы приходят
        // независимо от кадров.
        pwe::PweSolver::LiveFn liveFrame;
        if (liveMap) {
            liveFrame = [this](std::shared_ptr<const pwe::FieldSlice> slice) {
                // Кадр живой карты: в очередь GUI кладём только самый свежий.
                // Если интерфейс не успевает за счётом, промежуточные метры
                // пропускаются, но карта не отстаёт от марша.
                //
                // Приём кадра и флаг очереди меняются под одним мьютексом:
                // иначе кадр, пришедший между изъятием кадра и сбросом флага,
                // мог бы потеряться.
                bool schedule = false;
                {
                    std::lock_guard<std::mutex> lock(m_liveMutex);
                    m_liveIncoming = std::move(slice);
                    schedule = !m_liveQueued.exchange(true);
                }
                if (schedule) {
                    QMetaObject::invokeMethod(
                        this, [this]() { onLiveSlice(); }, Qt::QueuedConnection);
                }
            };
        }

        // Журнал прогресса: не чаще, чем раз в 5% или раз в минуту, плюс
        // отдельно все нештатные сообщения (дробление, перезапуск трассы,
        // расходимость). Так в файле виден весь ход долгого расчёта, но он не
        // раздувается на каждом шаге.
        const auto wallStart = std::chrono::steady_clock::now();
        double lastLogFraction = -1.0;
        double lastLogSeconds = 0.0;

        auto result = std::make_shared<pwe::SolverResult>(m_solver.run(
            cfg, &m_cancel, {}, liveFrame, &m_pause, &m_currentX,
            [this, wallStart, &lastLogFraction,
             &lastLogSeconds](const pwe::SolverProgressInfo& info, const std::string& message) {
                const double fraction = info.fraction;
                const QString text = QString::fromStdString(message);
                const double elapsed =
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - wallStart)
                        .count();
                const bool special = text.contains(QStringLiteral("продолжаю")) ||
                                     text.contains(QStringLiteral("Дробление")) ||
                                     text.contains(QStringLiteral("разош")) ||
                                     text.contains(QStringLiteral("нараста")) ||
                                     text.contains(QStringLiteral("не сход"));
                const bool byFraction = (lastLogFraction < 0.0)
                                            ? (fraction > 0.0)
                                            : (fraction >= lastLogFraction + 0.05);
                const bool byTime = (elapsed - lastLogSeconds >= 60.0);
                if (special || byFraction || byTime) {
                    QString line = QString::asprintf("Прогресс %5.1f%%, прошло %6.1f с",
                                                     fraction * 100.0, elapsed);
                    if (!text.isEmpty())
                        line += QStringLiteral(": ") + text;
                    pwe::logging::write(special ? "WARN" : "INFO", line.toStdString());
                    lastLogFraction = fraction;
                    lastLogSeconds = elapsed;
                }

                QMetaObject::invokeMethod(
                    this,
                    [this, info, text]() {
                        const double cx = m_currentX.load(std::memory_order_relaxed);
                        if (std::abs(cx - m_currentXNotified) > 1.0e-9) {
                            m_currentXNotified = cx;
                            emit currentXChanged();
                        }
                        // На паузе марш стоит: запоздавшее
                        // сообщение прогресса не должно ни
                        // двигать полосу, ни затирать «Пауза».
                        if (m_paused)
                            return;
                        // Дробление шага/продолжение с уменьшенным шагом меняет
                        // темп прохода: оценку остатка начинаем заново.
                        if (text.contains(QStringLiteral("продолжаю"))) {
                            m_etaBaseSec = elapsedSeconds();
                            m_etaBaseFraction = info.fraction;
                            m_etaLastFraction = info.fraction;
                            m_etaPassStartSec = elapsedSeconds();
                            m_etaPassElapsed = info.passElapsedSec;
                            m_etaPassFraction = info.passFraction;
                            m_etaSegElapsed = info.passElapsedSec;
                            m_etaSegFraction = info.passFraction;
                            m_etaPassTotalSec = -1.0;
                            m_etaSec = -1.0;
                            m_etaAnchored = true;
                            setEtaText(QString());
                        }
                        setProgress(info.fraction, &info);
                        setStatus(text);
                    },
                    Qt::QueuedConnection);
            }));

        QMetaObject::invokeMethod(
            this, [this, result]() mutable { onFinished(std::move(*result)); },
            Qt::QueuedConnection);
    });
}

void FieldBackend::cancel()
{
    if (!m_running)
        return;
    m_cancel = true;
    // Отмена важнее паузы: снимаем её, иначе решатель будет ждать снятия
    // паузы до бесконечности.
    if (m_paused) {
        m_pause = false;
        m_pausedMs += m_etaTimer.elapsed() - m_pauseStartMs;
        setPaused(false);
    }
    m_pause = false;
    setEtaText(QString());
    setStatus(QStringLiteral("Остановка…"));
    pwe::logging::event(QStringLiteral("Отмена расчёта").toStdString());
}

void FieldBackend::pause()
{
    if (!m_running || m_paused || m_cancel.load())
        return;
    m_pause = true;
    m_pauseStartMs = m_etaTimer.elapsed();
    setPaused(true);
    setEtaText(QString());
    // Счётчик замирает на моменте паузы: «прошло» — это время счёта, а не
    // время, пока окно открыто.
    updateElapsed();
    setStatus(QStringLiteral("Пауза"));
    pwe::logging::event(QStringLiteral("Расчёт поставлен на паузу").toStdString());
}

void FieldBackend::resume()
{
    if (!m_paused)
        return;
    m_pausedMs += m_etaTimer.elapsed() - m_pauseStartMs;
    m_pause = false;
    setPaused(false);
    updateElapsed();
    setStatus(QStringLiteral("Продолжение…"));
    pwe::logging::event(QStringLiteral("Расчёт продолжен после паузы").toStdString());
}

void FieldBackend::setLiveThreads(int threads)
{
    // 64 — верхняя граница поля «Потоков»; буферы SOR выделены под неё.
    threads = std::clamp(threads, 0, 64);
    const int previous = m_liveThreads->exchange(threads, std::memory_order_relaxed);
    if (previous == threads)
        return;
    if (m_running) {
        const QString text = (threads > 0) ? QStringLiteral("Потоки решателя: %1").arg(threads)
                                           : QStringLiteral("Потоки решателя: авто");
        pwe::logging::event(text.toStdString());
    }
}

void FieldBackend::selectSlice(int index)
{
    if (m_slices.empty())
        return;

    index = std::clamp(index, 0, static_cast<int>(m_slices.size()) - 1);
    if (index == m_sliceIndex) {
        rebuildSlice();
        return;
    }

    m_sliceIndex = index;
    emit sliceIndexChanged();
    rebuildSlice();
}

QVariantMap FieldBackend::profile(const QString& orientation, double coordinate) const
{
    QVariantMap out;

    // Координата приходит из QML (`fromX`/`fromZ`); NaN/∞ отсекаем до
    // округления: lround(NaN) — неопределённое поведение, а не «край сетки».
    if (!std::isfinite(coordinate))
        return out;

    // Готовые срезы есть только после окончания расчёта. На паузе (или после
    // остановки без срезов) профиль строится по последнему живому кадру —
    // тому же, что виден на карте. Пока марш идёт, кадр меняется каждую
    // секунду, и профиль по нему был бы снимком случайной дальности, поэтому
    // вне паузы предварительный профиль не отдаём.
    const pwe::FieldSlice* slicePtr = nullptr;
    bool preview = false;
    if (!m_slices.empty()) {
        const int idx = std::clamp(m_sliceIndex, 0, static_cast<int>(m_slices.size()) - 1);
        slicePtr = &m_slices[static_cast<size_t>(idx)];
    } else if (m_previewSlice && (!m_running || m_paused)) {
        slicePtr = m_previewSlice.get();
        preview = true;
    } else {
        return out;
    }
    const pwe::FieldSlice& s = *slicePtr;

    QVariantList axis;
    QVariantList values;
    const bool vertical = (orientation == QStringLiteral("vertical"));
    // Нуль абсолютной высоты — минимум рельефа всей поверхности: он не
    // зависит от среза, поэтому Z можно сравнивать между дальностями.
    const QString coordName = m_zAbsolute ? QStringLiteral("Z") : QStringLiteral("Z′");
    const QString axisLabel = m_zAbsolute ? QStringLiteral("Z, м над минимумом рельефа")
                                          : QStringLiteral("Z′, м над рельефом");
    auto groundAt = [&](int j) {
        if (!m_zAbsolute || j < 0 || static_cast<size_t>(j) >= s.terrain.size())
            return 0.0;
        return s.terrain[static_cast<size_t>(j)] - m_terrainGlobalMin;
    };

    if (vertical) {
        int j = static_cast<int>(std::lround((coordinate - s.yMin) / s.dy));
        j = std::clamp(j, 0, s.ny - 1);
        const double y = s.yMin + j * s.dy;
        const double offset = groundAt(j);

        axis.reserve(s.nz);
        values.reserve(s.nz);
        for (int m = 0; m < s.nz; ++m) {
            axis << (s.zMin + m * s.dz + offset);
            values << exactValue(s, static_cast<size_t>(j) * s.nz + m);
        }

        out[QStringLiteral("axisLabel")] = axisLabel;
        out[QStringLiteral("fixed")] = y;
        out[QStringLiteral("fixedLabel")] = QStringLiteral("y");
        out[QStringLiteral("title")] =
            QStringLiteral("Вертикальный профиль · y = %1 м")
                .arg(numfmt::number(y, numfmt::decimalsForValue(y, 1, 3)));
        if (j < static_cast<int>(s.terrain.size()))
            out[QStringLiteral("terrain")] = s.terrain[static_cast<size_t>(j)];
    } else {
        // В режиме Z горизонтальный профиль идёт по абсолютной высоте:
        // в каждом столбце это своя строка Z′ = Z − (h(y) − h_min). Там, где
        // рельеф поднялся выше выбранной высоты, поля нет — в кривой разрыв,
        // как и в остальных неопределённых точках.
        //
        // В Z′ профиль по-прежнему привязан к узлу сетки: два клика почти в
        // одно место не должны давать две одинаковые кривые. В Z выбранная
        // высота сохраняется как есть — у неё в каждом столбце своя строка.
        if (!m_zAbsolute) {
            const int m = std::clamp(static_cast<int>(std::lround((coordinate - s.zMin) / s.dz)), 0,
                                     s.nz - 1);
            coordinate = s.zMin + m * s.dz;
        }
        axis.reserve(s.ny);
        values.reserve(s.ny);
        for (int j = 0; j < s.ny; ++j) {
            axis << (s.yMin + j * s.dy);
            double zPrime = coordinate;
            bool belowGround = false;
            if (m_zAbsolute) {
                zPrime = coordinate - groundAt(j);
                belowGround = (zPrime < s.zMin - 0.5 * s.dz);
            }
            if (belowGround) {
                values << kNoValue;
                continue;
            }
            // Между строками Z′ интерполируем: иначе на каждом переходе через
            // узел (рельеф вдоль Y меняется плавно, а Z′ пересекает строки
            // каждые несколько столбцов) в профиле появлялась ступенька.
            const size_t base = static_cast<size_t>(j) * s.nz;
            values << interpolateRow(s.nz, (zPrime - s.zMin) / s.dz,
                                     [&](int row) { return exactValue(s, base + row); });
        }

        out[QStringLiteral("axisLabel")] = QStringLiteral("Y, м");
        out[QStringLiteral("fixed")] = coordinate;
        out[QStringLiteral("fixedLabel")] = coordName;
        out[QStringLiteral("title")] =
            QStringLiteral("Горизонтальный профиль · %1 = %2 м")
                .arg(coordName,
                     numfmt::number(coordinate, numfmt::decimalsForValue(coordinate, 1, 3)));
    }

    out[QStringLiteral("orientation")] = orientation;
    out[QStringLiteral("x")] = s.x;
    // Признак профиля по живому кадру остаётся для логики интерфейса
    // (обновление на паузе, доступность сохранения), но в подписи графика
    // отдельную пометку «предварительный кадр» не пишем.
    out[QStringLiteral("preview")] = preview;
    out[QStringLiteral("axis")] = axis;
    out[QStringLiteral("values")] = values;

    // Сглаженная кривая для окна профиля: монотонный PCHIP по исходным
    // расчётным узлам. Исходные axis/values тоже остаются в ответе — по ним
    // график рисует маркеры узлов и обычную ломаную при выключенном
    // сглаживании. Разрывы (неопределённые точки F) сохраняются как есть.
    {
        std::vector<double> xs;
        std::vector<double> ys;
        xs.reserve(static_cast<std::size_t>(axis.size()));
        ys.reserve(static_cast<std::size_t>(values.size()));
        for (int i = 0; i < axis.size(); ++i) {
            xs.push_back(axis[i].toDouble());
            ys.push_back(values[i].toDouble());
        }
        const int factor = profilePchipFactor(xs.size());
        const auto smooth = resampleProfilePchip(xs, ys, factor);
        QVariantList smoothAxis;
        QVariantList smoothValues;
        smoothAxis.reserve(static_cast<qsizetype>(smooth.size()));
        smoothValues.reserve(static_cast<qsizetype>(smooth.size()));
        for (const auto& point : smooth) {
            smoothAxis << point.first;
            smoothValues << point.second;
        }
        out[QStringLiteral("smoothAxis")] = smoothAxis;
        out[QStringLiteral("smoothValues")] = smoothValues;
        out[QStringLiteral("smoothFactor")] = factor;
    }

    // Пересечения линии профиля с контурами объектов (в координатах оси
    // профиля). ProfileItem рисует их полупрозрачными полосами, чтобы в 1D
    // было видно, где кривая проходит через стенку тоннеля или другой объект.
    {
        QVariantList bands;
        const QVariantList objects = m_sliceData.value(QStringLiteral("objects")).toList();
        if (!objects.isEmpty()) {
            auto terrainAtY = [&](double y) {
                if (s.terrain.empty())
                    return 0.0;
                if (s.terrain.size() == 1 || !(s.dy > 0.0))
                    return s.terrain.front();
                double pos = (y - s.yMin) / s.dy;
                pos = std::clamp(pos, 0.0, static_cast<double>(s.terrain.size() - 1));
                const int lo = static_cast<int>(std::floor(pos));
                const int hi = std::min(lo + 1, static_cast<int>(s.terrain.size()) - 1);
                const double frac = pos - static_cast<double>(lo);
                return s.terrain[static_cast<size_t>(lo)] +
                       (s.terrain[static_cast<size_t>(hi)] - s.terrain[static_cast<size_t>(lo)]) *
                           frac;
            };
            const double fixedCoord = out.value(QStringLiteral("fixed")).toDouble();
            for (const QVariant& objVar : objects) {
                const QVariantMap obj = objVar.toMap();
                const QVariantList contourList = obj.value(QStringLiteral("contours")).toList();
                std::vector<double> crossings;
                for (const QVariant& cVar : contourList) {
                    const QVariantMap cm = cVar.toMap();
                    if (cm.contains(QStringLiteral("closed")) &&
                        !cm.value(QStringLiteral("closed")).toBool())
                        continue;
                    const QVariantList ptList = cm.value(QStringLiteral("points")).toList();
                    const int n = static_cast<int>(ptList.size());
                    if (n < 3)
                        continue;
                    std::vector<std::pair<double, double>> pts;
                    pts.reserve(static_cast<size_t>(n));
                    for (const QVariant& pVar : ptList) {
                        const QVariantList p = pVar.toList();
                        if (p.size() < 2)
                            continue;
                        const double y = p[0].toDouble();
                        const double zp = p[1].toDouble();
                        double axisCoord = zp;
                        if (m_zAbsolute)
                            axisCoord += terrainAtY(y) - m_terrainGlobalMin;
                        pts.emplace_back(y, axisCoord);
                    }
                    if (pts.size() < 3)
                        continue;
                    const size_t m = pts.size();
                    for (size_t i = 0; i < m; ++i) {
                        const auto& a = pts[i];
                        const auto& b = pts[(i + 1) % m];
                        if (vertical) {
                            const double y1 = a.first;
                            const double y2 = b.first;
                            if ((y1 > fixedCoord) == (y2 > fixedCoord))
                                continue;
                            const double t = (fixedCoord - y1) / (y2 - y1);
                            crossings.push_back(a.second + t * (b.second - a.second));
                        } else {
                            const double a1 = a.second;
                            const double a2 = b.second;
                            if ((a1 > fixedCoord) == (a2 > fixedCoord))
                                continue;
                            const double t = (fixedCoord - a1) / (a2 - a1);
                            crossings.push_back(a.first + t * (b.first - a.first));
                        }
                    }
                }
                if (crossings.size() < 2)
                    continue;
                std::sort(crossings.begin(), crossings.end());
                for (size_t k = 0; k + 1 < crossings.size(); k += 2) {
                    if (crossings[k + 1] - crossings[k] <= 1.0e-9)
                        continue;
                    QVariantMap band;
                    band.insert(QStringLiteral("from"), crossings[k]);
                    band.insert(QStringLiteral("to"), crossings[k + 1]);
                    band.insert(QStringLiteral("title"),
                                obj.value(QStringLiteral("title")).toString());
                    band.insert(QStringLiteral("opaque"),
                                obj.value(QStringLiteral("opaque")).toBool());
                    bands << band;
                }
            }
        }
        out[QStringLiteral("objectBands")] = bands;
    }

    out[QStringLiteral("attenuation")] = (m_config.mode == pwe::DisplayMode::AttenuationDb);
    out[QStringLiteral("loss")] = (m_config.mode == pwe::DisplayMode::LossDb);
    out[QStringLiteral("unit")] = QStringLiteral("дБ");
    return out;
}

QString FieldBackend::valueName() const
{
    switch (m_config.mode) {
    case pwe::DisplayMode::FieldDb:
        return QStringLiteral("Поле");
    case pwe::DisplayMode::LossDb:
        return QStringLiteral("Потери");
    case pwe::DisplayMode::AttenuationDb:
        break;
    }
    return QStringLiteral("F");
}

double FieldBackend::valueAt(double y, double z) const
{
    constexpr double kUndefined = std::numeric_limits<double>::quiet_NaN();

    const int ny = m_sliceData.value(QStringLiteral("ny")).toInt();
    const int nz = m_sliceData.value(QStringLiteral("nz")).toInt();
    if (ny <= 0 || nz <= 0 ||
        m_sliceExact.size() != static_cast<size_t>(ny) * static_cast<size_t>(nz))
        return kUndefined;

    const double yMin = m_sliceData.value(QStringLiteral("yMin")).toDouble();
    const double zMin = m_sliceData.value(QStringLiteral("zMin")).toDouble();
    const double dy = m_sliceData.value(QStringLiteral("dy")).toDouble();
    const double dz = m_sliceData.value(QStringLiteral("dz")).toDouble();
    if (!(dy > 0.0) || !(dz > 0.0) || !std::isfinite(y) || !std::isfinite(z))
        return kUndefined;

    // Ячейка та же, что у профиля: индекс j·nz + k, k растёт вверх по Z′.
    const int j = std::clamp(static_cast<int>(std::lround((y - yMin) / dy)), 0, ny - 1);
    // В режиме Z экранная высота — абсолютная: z′ = Z − (h(y) − h_min). Над
    // рельефом это просто сдвиг на высоту земли в столбце.
    double zPrime = z;
    if (m_zAbsolute) {
        const double ground = (static_cast<size_t>(j) < m_sliceTerrain.size())
                                  ? m_sliceTerrain[static_cast<size_t>(j)] - m_groundDatum
                                  : 0.0;
        zPrime = z - ground;
        // Ниже поверхности поля нет: клик по закрашенному рельефу не должен
        // выдавать значение из самой нижней ячейки среза.
        if (zPrime < zMin - 0.5 * dz)
            return kUndefined;
    }
    // Ту же строку, что и в горизонтальном профиле: между узлами Z′ читаем
    // линейную интерполяцию, чтобы значение под курсором совпадало с кривой.
    const size_t base = static_cast<size_t>(j) * static_cast<size_t>(nz);
    const double v =
        interpolateRow(nz, (zPrime - zMin) / dz, [&](int row) { return m_sliceExact[base + row]; });
    return (v > -1.0e29) ? v : kUndefined;
}

namespace {

// Шаг сетки в долях длины волны: чем мельче, тем точнее и дольше.
struct GridQuality {
    double gridDiv;   // dy = dz = λ / gridDiv
    double dxLambda;  // dx = λ · dxLambda
    bool refineSlope; // уплотнять ли шаг под наклон рельефа
};

GridQuality qualityFromString(const QString& quality)
{
    if (quality == QStringLiteral("fine"))
        return {10.0, 0.25, true}; // dy = dz = λ/10, dx = λ/4
    if (quality == QStringLiteral("normal"))
        return {6.0, 0.5, true}; // dy = dz = λ/6, dx = λ/2
    // «Черновик»: λ/4 по поперечным осям убирает сеточную рябь у предела
    // Найквиста, а крупный шаг 2λ по X сохраняет высокую скорость расчёта.
    // Под наклон рельефа он не уплотняется: иначе на типовом холме шаг по Y
    // дробится до λ/9.6, и пресет перестаёт быть черновым.
    return {4.0, 2.0, false};
}

} // namespace

QVariantMap FieldBackend::suggestGrid(const QVariantMap& params) const
{
    QVariantMap out;

    const double frequencyMHz = std::max(paramDouble(params, "frequencyMHz", 1000.0), 1.0e-6);
    const double lambda = 300.0 / frequencyMHz;
    const double xMax = std::max(paramDouble(params, "xMax", 180.0), 1.0e-3);

    const QString pattern = paramString(params, "antennaPattern", QStringLiteral("gaussian"));
    double beamY = std::max(paramDouble(params, "beamWidthYDeg", 6.0), 0.05);
    double beamZ = std::max(paramDouble(params, "beamWidthZDeg", 4.0), 0.05);
    const double azimuth = paramDouble(params, "azimuthDeg", 0.0);
    const double elevation = paramDouble(params, "elevationDeg", 0.0);
    const double antennaH = std::max(paramDouble(params, "antennaHeight", 10.0), 0.0);
    const pwe::TerrainConfig terrainCfg = terrainparams::config(params);
    // У плоского рельефа амплитуда не используется: не завышаем из-за неё
    // верхнюю границу области (иначе 5 м запаса перескакивают через
    // очередную ступень сетки по Z и удваивают область).
    const double terrainAmp = (terrainCfg.kind == pwe::TerrainKind::Flat)
                                  ? 0.0
                                  : std::max(paramDouble(params, "terrainAmplitude", 0.0), 0.0);
    int pml = std::clamp(paramInt(params, "pmlWidth", 16), 0, 48); // уточняется ниже

    const GridQuality q =
        qualityFromString(paramString(params, "quality", QStringLiteral("draft")));
    double dyTarget = lambda / q.gridDiv;
    double dzTarget = lambda / q.gridDiv;
    const double dxTarget = lambda * q.dxLambda;

    // Отражения от крупного объекта: на рабочих пресетах («Обычная» λ/6 и
    // «Точная» λ/10) поперечный шаг и так не крупнее λ/5. «Черновик» (λ/4)
    // дополнительно не уплотняем: при области 64×32 м переход с λ/4 на λ/5
    // переводит сетку на следующую ступень (1024×512 → 1152×576 или выше),
    // то есть заметно увеличивает число ячеек и время расчёта. Звон от
    // источника отражения снят консервативным переносом (см. solver.cpp), а
    // не мелким шагом. Переменные нужны и ниже — для оценки времени.
    const std::vector<pwe::ObjectConfig> sgObjects =
        terrainparams::objectConfigs(params, m_objectReflectionPasses);
    bool objectEnabled = false;
    bool autoPasses = false;
    int reflectionPasses = 1;
    for (const pwe::ObjectConfig& oc : sgObjects) {
        if (!oc.enabled)
            continue;
        objectEnabled = true;
        if (oc.reflectionPasses == pwe::kReflectionPassesAuto)
            autoPasses = true;
        else
            reflectionPasses =
                std::max(reflectionPasses,
                         std::clamp(oc.reflectionPasses, 1, pwe::kReflectionManualMaxPasses));
    }
    if (objectEnabled && (autoPasses || reflectionPasses > 1) && q.gridDiv > 5.0) {
        dyTarget = std::min(dyTarget, lambda / 5.0);
        dzTarget = std::min(dzTarget, lambda / 5.0);
    }

    // Разрешение самого объекта: тонкая стенка тоннеля и длина волны λ/n
    // внутри диэлектрика должны попадать на сетку. Внутри объекта решатель
    // сам уплотняет поперечную сетку до ×2 (planObjectRefinement), поэтому
    // базовой сетке достаточно шага objectStepLimit * refineScale, где
    // refineScale — максимальный доступный фактор (1, 2 или 4) в бюджете ОЗУ.
    // Иначе диэлектрик с высоким εr на ГГц раздувал бы всю трассу до
    // 2048×1024 и упирался в потолок отсчётов, не набирая ширину/высоту.
    double objectStepLimit = std::numeric_limits<double>::infinity();
    const double freqHz = frequencyMHz * 1.0e6;
    std::vector<pwe::ObjectGeometry> sgGeoms;
    for (const pwe::ObjectConfig& oc : sgObjects) {
        if (!oc.enabled)
            continue;
        const pwe::ObjectGeometry gobj = pwe::prepareObject(oc, terrainCfg, freqHz);
        if (!gobj.enabled)
            continue;
        sgGeoms.push_back(gobj);
        if (!(gobj.maxX > 0.0 && gobj.minX < xMax))
            continue;
        const double limit = pwe::objectResolvingStepLimit(gobj, lambda, q.gridDiv);
        if (std::isfinite(limit) && limit > 0.0)
            objectStepLimit = std::min(objectStepLimit, limit);
    }

    // Оценка памяти для проверки автоуточнения ×2: учитываем опции
    // wideAngle/spectralSlope, объекты и диэлектрик (MG), а не только число
    // ячеек. Иначе suggestGrid планировал бы уточнение, которое не влезет
    // в бюджет, и базовый шаг оказывался бы слишком крупным.
    pwe::SolverConfig memCfg;
    memCfg.grid.qualityDiv = q.gridDiv;
    memCfg.terrain = terrainCfg;
    memCfg.frequencyHz = freqHz;
    memCfg.objects = sgObjects;
    if (!sgObjects.empty())
        memCfg.object = sgObjects.front();
    memCfg.wideAngle = paramInt(params, "wideAngle", 0) != 0;
    memCfg.spectralSlope = paramInt(params, "spectralSlope", 1) != 0;
    memCfg.pmlWidth = pml;

    auto maxRefineForGrid = [&](int baseNy, int baseNz) {
        for (int cand : {2}) {
            const long long fny = static_cast<long long>(baseNy) * cand;
            const long long fnz = static_cast<long long>(baseNz) * cand;
            const long long baseCells =
                static_cast<long long>(baseNy) * static_cast<long long>(baseNz);
            if (fny > m_maxNy || fnz > m_maxNz)
                continue;
            if (m_maxCells > 0 && baseCells + fny * fnz > m_maxCells)
                continue;
            if (m_budgetBytes > 0.0) {
                pwe::SolverConfig probeCfg = memCfg;
                probeCfg.grid.ny = baseNy;
                probeCfg.grid.nz = baseNz;
                if (estimateSolverBytes(probeCfg, baseCells, cand, 0) > m_budgetBytes)
                    continue;
            }
            return cand;
        }
        return 1;
    };

    const double baseDyTarget = dyTarget;
    const double baseDzTarget = dzTarget;
    int plannedObjectRefine = 1;
    if (std::isfinite(objectStepLimit)) {
        // Начальная оценка с максимальным фактором ×2 (если он в принципе
        // влезает в бюджет ОЗУ хотя бы на минимальной сетке 16×16).
        plannedObjectRefine = maxRefineForGrid(16, 16);
        const double globalLimit = objectStepLimit * static_cast<double>(plannedObjectRefine);
        dyTarget = std::min(baseDyTarget, globalLimit);
        dzTarget = std::min(baseDzTarget, globalLimit);
    }

    constexpr double kPi = 3.14159265358979323846;
    constexpr double kDeg = kPi / 180.0;

    // Поперечный размер: луч на конце трассы плюс половина зоны Френеля
    // с каждой стороны. Смещение по азимуту расширяет область.
    //
    // У гауссовой ДН exp(-(θ/w)²) поле «Ширина луча» — это w, полуширина
    // по уровню 1/e по полю. Раньше в размер области шла половина w, то есть
    // только уровень −3 дБ: хвосты луча срезались боковым PML, и на
    // горизонтальных профилях появлялись полосы. Теперь берём полную w,
    // чтобы луч целиком лежала в видимой части.
    //
    // У косинусной ДН F(θ) = cos^q θ поля «Ширина луча» не участвуют:
    // полуширину по тому же уровню 1/e даёт показатель q
    // (cos^q θ = e^(−1) ⇒ θ = arccos(e^(−1/q))). Уровень −3 дБ (уже в ~1.5
    // раза) для границы области не годится: там поле ещё 0.7 от максимума,
    // и PML срезал бы почти весь лепесток.
    double halfAngleYDeg = beamY;
    double halfAngleZDeg = beamZ;
    if (pattern == QStringLiteral("cosine")) {
        const double cosineQ = std::max(paramDouble(params, "cosinePower", 2.0), 0.1);
        halfAngleYDeg = halfAngleZDeg = pwe::cosineHalfWidthRad(cosineQ) / kDeg;
    }

    // При авто-PML ширина слоя задаётся не числом узлов, а физической
    // толщиной (см. tunePml): на мелкой сетке узлов нужно больше. Ширину
    // подбираем ниже, когда известны окончательные шаги: иначе после
    // округления сетки и уплотнения под наклон слой съест рабочую область.

    const double fresnel = 0.5 * std::sqrt(lambda * xMax);
    const double halfY = xMax * std::tan(halfAngleYDeg * kDeg) + fresnel;
    const double offsetY = std::abs(xMax * std::tan(azimuth * kDeg));

    // Высота: антенна + рельеф + верхний край луча + запас на Френеля.
    const double upTilt = std::max(0.0, elevation) * kDeg;

    // Габариты включённых объектов: высокое здание (например, МКД) или
    // широкий объект не должен заходить в PML. Иначе авто-сетка расширяет
    // область только под луч, а подсказка потом просит вручную увеличить
    // область или сдвинуть объект. Верх фиксирован относительно центра;
    // у объекта с фундаментом над понижением рельефа он выше местной земли,
    // поэтому берём самую низкую землю под пятном (уже посчитана в minZ).
    double objectHalfY = 0.0;
    double objectTopZ = 0.0;
    bool objectOverlapsX = false;
    for (const pwe::ObjectGeometry& gobj : sgGeoms) {
        if (!(gobj.maxX > 0.0 && gobj.minX < xMax))
            continue;
        objectOverlapsX = true;
        objectHalfY = std::max({objectHalfY, std::abs(gobj.minY), std::abs(gobj.maxY)});
        const double hCenter = sampleTerrain(terrainCfg, gobj.centerX, gobj.centerY).h;
        const double hMin = gobj.terrainFoundation ? (gobj.minZ - gobj.terrainGapM) : hCenter;
        objectTopZ = std::max(objectTopZ, gobj.maxZ - hMin);
    }
    const double objectClearance =
        objectOverlapsX ? std::max(1.0, 2.0 * std::max(dyTarget, dzTarget)) : 0.0;
    const double objectHalfYRequired =
        objectOverlapsX ? std::max(0.0, objectHalfY + objectClearance) : 0.0;
    const double objectTopZRequired =
        objectOverlapsX ? std::max(0.0, objectTopZ + objectClearance) : 0.0;

    // Перетяжка источника: у гауссова пучка угловая полуширина θ по уровню
    // 1/e соответствует полуширине поля на апертуре w0 = λ/(π·θ). Узкий луч
    // требует широкой апертуры, и на малых дальностях видимая ширина пучка
    // определяется именно ею, а не θ·x. Берём 2·w0: на этом расстоянии поле
    // падает до exp(−4) ≈ −35 дБ по мощности, и боковой PML не режет хвост.
    // Для косинусной ДН сюда идёт та же полуширина по 1/e (из q), поэтому
    // оценка согласована с гауссовой.
    const double apertureHalfY = 2.0 * lambda / (kPi * halfAngleYDeg * kDeg);
    const double apertureHalfZ = 2.0 * lambda / (kPi * halfAngleZDeg * kDeg);

    // Полный размер области включает PML, поэтому к видимой части добавляем
    // поглощающий слой. Целевые размеры пользователя могут быть больше — но
    // не меньше того, что требует геометрия луча, перетяжка источника и
    // габариты включённых объектов.
    const double beamHalfYRequired = std::max(offsetY + halfY, fresnel);
    const double apertureHalfYRequired = apertureHalfY;
    const double neededHalfY =
        std::max({beamHalfYRequired, apertureHalfYRequired, objectHalfYRequired});
    const double beamTopZRequired =
        std::max(antennaH + terrainAmp + xMax * std::tan(upTilt + halfAngleZDeg * kDeg) + fresnel,
                 2.0 * fresnel);
    const double apertureTopZRequired = antennaH + terrainAmp + apertureHalfZ;
    const double neededTopZ =
        std::max({beamTopZRequired, apertureTopZRequired, objectTopZRequired});

    const double targetY = std::max(paramDouble(params, "targetSpanY", 0.0), 0.0);
    const double targetZ = std::max(paramDouble(params, "targetHeightZ", 0.0), 0.0);

    // Размеры сетки: ближайший допустимый размер 2^k · 3^l (l <= 3) не
    // меньше желаемого числа узлов. Плотная лестница 3-smooth размеров
    // (16, 32, 48, 64, 96, 128, 144, 192, 256, 288, 384, 432, 512, 576,
    // 768, 864, 1024, 1152, 1536, ...) не даёт шагу превысить целевой и не
    // удваивает сетку из-за нескольких процентов, как это было со строгими
    // степенями двойки.
    auto countFor = [](double span, double step, int maxCount) {
        const double raw = std::ceil(span / step - 1.0e-9);
        const int lo = std::min(16, maxCount);
        const double upper = static_cast<double>(std::max(maxCount, 16));
        const int wanted =
            static_cast<int>(std::clamp(std::isfinite(raw) ? raw : upper, 16.0, upper));
        return std::clamp(pwe::nextSmoothGridSize(wanted, lo, maxCount), lo, maxCount);
    };

    // План сетки по целевым шагам. Нужен дважды: базовый — по геометрии
    // луча и высоте, затем уточнённый — под наклон рельефа (см. ниже).
    struct GridPlan {
        double dyTarget = 0.0;
        double dzTarget = 0.0;
        double dxTarget = 0.0;
        double spanY = 0.0;
        double spanZ = 0.0;
        double dy = 0.0;
        double dz = 0.0;
        double dx = 0.0;
        int ny = 0;
        int nz = 0;
        int steps = 0;
    };
    auto planGrid = [&](double dyT, double dzT, double dxT) {
        GridPlan g;
        g.dyTarget = dyT;
        g.dzTarget = dzT;
        g.dxTarget = dxT;
        const double neededY = 2.0 * neededHalfY + 2.0 * pml * dyT;
        // Верхний узел рабочей области — (nz - pml - 1)·dz: последний узел
        // перед PML. Поэтому кроме толщины слоя нужен ещё один шаг, иначе
        // после округления Nz вверх луч на конце трассы упирается в слой.
        const double neededZ = neededTopZ + (pml + 1.0) * dzT;
        g.spanY = std::max(neededY, targetY);
        g.spanZ = std::max(neededZ, targetZ);
        g.ny = countFor(g.spanY, dyT, m_maxNy);
        g.nz = countFor(g.spanZ, dzT, m_maxNz);
        // Шаги подгоняем так, чтобы область по размеру совпала с целевой:
        // округление числа узлов вверх делает шаг не крупнее целевого.
        g.dy = g.spanY / g.ny;
        g.dz = g.spanZ / g.nz;
        g.steps = std::max(1, static_cast<int>(std::ceil(xMax / dxT)));
        g.dx = xMax / g.steps;
        return g;
    };

    GridPlan grid = planGrid(dyTarget, dzTarget, dxTarget);

    // Если после планирования базовой сетки локальное автоуточнение ×2 не
    // влезает в бюджет памяти (например, из-за большой ширины области),
    // снижаем ожидаемый фактор до доступного (×2 или ×1) и пересчитываем.
    if (std::isfinite(objectStepLimit) && plannedObjectRefine > 1) {
        const int actualRefine = maxRefineForGrid(grid.ny, grid.nz);
        if (actualRefine < plannedObjectRefine) {
            plannedObjectRefine = actualRefine;
            const double globalLimit = objectStepLimit * static_cast<double>(plannedObjectRefine);
            dyTarget = std::min(baseDyTarget, globalLimit);
            dzTarget = std::min(baseDzTarget, globalLimit);
            grid = planGrid(dyTarget, dzTarget, dxTarget);
        }
    }
    const bool objectRefined =
        std::isfinite(objectStepLimit) &&
        (grid.dyTarget < baseDyTarget - 1.0e-12 || grid.dzTarget < baseDzTarget - 1.0e-12);

    // --- Уплотнение под крутой рельеф ---------------------------------
    // Геометрия луча и зона Френеля задают размер области, но не шаг по
    // наклону. Для крутого клина/пирамиды/гребня ограничиваем шаг так,
    // чтобы набег фазы из-за наклона на ячейку был не больше ~45°
    // (λ/(8·|h'|)), а скруглённая кромка радиуса R попадала хотя бы на две
    // ячейки. Иначе мелкая структура и тень считаются на слишком грубой
    // сетке. Для рельефа из файла высот оценка нулевая (файл здесь не
    // читается) — его наклон по-прежнему проверяется подсказкой advice.
    const pwe::TerrainSlopes slopes =
        q.refineSlope ? pwe::estimateTerrainSlopes(terrainCfg, 0.0, xMax, 0.5 * grid.spanY)
                      : pwe::TerrainSlopes{};
    double dyCap =
        (q.refineSlope && slopes.maxSlopeY > 1.0e-9) ? lambda / (8.0 * slopes.maxSlopeY) : 1.0e9;
    double dxCap =
        (q.refineSlope && slopes.maxSlopeX > 1.0e-9) ? lambda / (8.0 * slopes.maxSlopeX) : 1.0e9;
    double dzCap = 1.0e9;
    const bool rounded = q.refineSlope &&
                         (terrainCfg.kind == pwe::TerrainKind::Wedge ||
                          terrainCfg.kind == pwe::TerrainKind::Pyramid) &&
                         terrainCfg.roundRadius > 1.0e-9;
    if (rounded) {
        dyCap = std::min(dyCap, 0.5 * terrainCfg.roundRadius);
        dxCap = std::min(dxCap, 0.5 * terrainCfg.roundRadius);
        const double sMax = std::max(slopes.maxSlopeX, slopes.maxSlopeY);
        if (sMax > 1.0e-9)
            dzCap = std::min(dzCap, 0.5 * terrainCfg.roundRadius * sMax);
    }
    // Не мельче λ/40 по осям: иначе одна особенность раздувает сетку до
    // миллионов ячеек. Это заведомо точнее, чем нужно для самой схемы.
    const double stepFloor = lambda / 40.0;
    dyCap = std::max(dyCap, stepFloor);
    dxCap = std::max(dxCap, stepFloor);
    dzCap = std::max(dzCap, stepFloor);

    const bool slopeRefined =
        q.refineSlope && ((dyCap < grid.dyTarget - 1.0e-12) || (dzCap < grid.dzTarget - 1.0e-12) ||
                          (dxCap < grid.dxTarget - 1.0e-12));
    const double dyTargetFinal = std::min(grid.dyTarget, dyCap);
    const double dzTargetFinal = std::min(grid.dzTarget, dzCap);
    const double dxTargetFinal = std::min(grid.dxTarget, dxCap);
    if (slopeRefined)
        grid = planGrid(dyTargetFinal, dzTargetFinal, dxTargetFinal);

    // Авто-PML: ширина должна соответствовать фактическим шагам сетки.
    // Подбираем её настоящим tunePml на текущем плане и, если слой не влез в
    // заложенное место, план пересчитываем. Так физическая толщина слоя
    // резервируется целиком, и рабочая область не уменьшается относительно
    // геометрии луча — ни после округления до допустимого размера 2^k · 3^l,
    // ни после уплотнения под наклон рельефа.
    if (paramInt(params, "autoPml", 0) != 0) {
        pwe::SolverConfig probe;
        probe.frequencyHz = frequencyMHz * 1.0e6;
        probe.x0 = 0.0;
        probe.xMax = xMax;
        probe.antenna.height = antennaH;
        probe.antenna.elevationDeg = elevation;
        probe.antenna.azimuthDeg = azimuth;
        probe.antenna.beamWidthYDeg = beamY;
        probe.antenna.beamWidthZDeg = beamZ;
        probe.antenna.cosinePower = paramDouble(params, "cosinePower", 2.0);
        probe.antenna.pattern = (pattern == QStringLiteral("cosine"))
                                    ? pwe::AntennaPattern::CosinePower
                                    : pwe::AntennaPattern::Gaussian;
        probe.terrain = terrainCfg;
        probe.wideAngle = paramInt(params, "wideAngle", 0) != 0;
        probe.pmlTargetDb = paramDouble(params, "pmlTargetDb", -60.0);
        probe.autoPml = true;
        // Ширина PML в узлах зависит от фактического шага сетки, а шаг —
        // от зарезервированной ширины: это самосогласованная задача. Раньше
        // цикл только увеличивал pml, поэтому после скачка сетки вверх
        // (из-за округления размера) лишний запас уже не
        // пересматривался и сетка оставалась раздутой. Сходимся в обе
        // стороны; запас итераций — чтобы успеть вернуться вниз.
        for (int iter = 0; iter < 12; ++iter) {
            probe.grid = pwe::GridConfig{grid.ny, grid.nz, grid.dy, grid.dz};
            const pwe::PmlAutoResult tuned = pwe::tunePml(probe);
            const int need = std::clamp(tuned.width, 0, pwe::pmlHardMaxWidth());
            if (need == pml)
                break;
            pml = need;
            grid = planGrid(dyTargetFinal, dzTargetFinal, dxTargetFinal);
        }
    }

    const int ny = grid.ny;
    const int nz = grid.nz;
    const double dy = grid.dy;
    const double dz = grid.dz;
    const int steps = grid.steps;
    const double dx = grid.dx;
    const double spanY = grid.spanY;
    const double spanZ = grid.spanZ;
    const double dyTargetUsed = grid.dyTarget;
    const double dzTargetUsed = grid.dzTarget;

    // Оценка времени. Считаем не «ячейки × шаги × константа», а
    // «ячейки × шаги × итерации SOR × стоимость итерации»:
    //   • стоимость итерации берём из фактических прогонов на этом ПК
    //     (m_calibSecPerCellIter), а до первого расчёта — из константы;
    //   • число итераций — из последнего прогона, если отношение dx/dz и
    //     размер сетки сопоставимы, иначе из эмпирического правила.
    const int requestedThreads = paramInt(params, "threads", 0);
    const int estThreads =
        std::max(1, requestedThreads > 0 ? requestedThreads : pwe::defaultThreadCount());

    const double cells = static_cast<double>(ny) * static_cast<double>(nz);
    // Замер переносим на новую сетку, только если она сопоставима по размеру
    // и по отношению dx/dz: стоимость итерации на ячейку зависит от того,
    // помещается ли рабочее поле в кэш (256² и 512² различаются почти вдвое).
    const double cellRatio = (m_calibCells > 0.0) ? cells / m_calibCells : 0.0;
    const double stepRatio =
        (m_calibDxOverDz > 0.0 && dz > 0.0) ? (dx / dz) / m_calibDxOverDz : 0.0;
    const bool nearLast = m_calibSecPerCellIter > 0.0 && cellRatio >= 0.5 && cellRatio <= 2.0 &&
                          stepRatio >= 0.5 && stepRatio <= 2.0;

    double secPerCellIter = kDefaultSecPerCellIter;
    int calibThreads = static_cast<int>(kDefaultCalibThreads);
    double estIterations = expectedSorIterations(dx, dz);
    double liveSecPerCellFrame = kDefaultLiveSecPerCellFrame;
    if (nearLast) {
        secPerCellIter = m_calibSecPerCellIter;
        calibThreads = std::max(1, m_calibThreads);
        if (m_calibSorIter > 0.0)
            estIterations = m_calibSorIter;
        if (m_calibLiveSecPerCellFrame > 0.0)
            liveSecPerCellFrame = m_calibLiveSecPerCellFrame;
    }
    // Скорость растёт с числом потоков до ~8, дальше упирается в память.
    const int estThreadsEff = std::clamp(estThreads, 1, kEffectiveThreadCap);
    const int calibThreadsEff = std::clamp(calibThreads, 1, kEffectiveThreadCap);
    secPerCellIter *= static_cast<double>(calibThreadsEff) / static_cast<double>(estThreadsEff);

    // Широкоугольная коррекция добавляет два БПФ на шаг — примерно 5-10 %
    // времени на типовой сетке (замер: 256², 180 шагов, +4–8 %).
    const bool wideAngle = paramInt(params, "wideAngle", 0) != 0;
    const double wideFactor = wideAngle ? kWideAngleTimeFactor : 1.0;
    // Спектральный наклон — одно одномерное БПФ вдоль Z на шаг; включён
    // всегда, поэтому в оценку времени входит постоянным множителем.
    const bool spectralSlope = paramInt(params, "spectralSlope", 1) != 0;
    const double slopeFactor = spectralSlope ? kSpectralSlopeTimeFactor : 1.0;
    // Отражения от крупного объекта: дополнительные проходы идут без
    // уточнённой сетки и только на участке от первого источника до границы
    // трассы, поэтому берём половинную стоимость прохода (см.
    // pwe::reflectionTimeMultiplier). Непрозрачный/диэлектрический объект без
    // отражений и выключенный объект множитель не меняют.
    const double reflectionFactor = pwe::reflectionTimeMultiplier(
        autoPasses ? pwe::kReflectionPassesAuto : reflectionPasses, objectEnabled);

    // Стоимость проходов с учётом объектов: первый проход внутри объекта
    // дороже базового метра в refine²·(dx/шаг_диэлектрика)·(BiCGSTAB+MG) раз,
    // а отражённые проходы идут по базовой сетке и стоят как обычный метр.
    // Это заменяет старую грубую поправку reflectionFactor в оценке времени,
    // не меняя её публичное значение для подсказок интерфейса.
    double objectPass1Work = std::max(xMax, 1.0e-9);
    if (!sgGeoms.empty()) {
        std::vector<double> cuts;
        cuts.reserve(2 + 2 * sgGeoms.size());
        cuts.push_back(0.0);
        cuts.push_back(xMax);
        for (const pwe::ObjectGeometry& g : sgGeoms) {
            if (g.maxX <= 1.0e-9 || g.minX >= xMax - 1.0e-9)
                continue;
            cuts.push_back(std::clamp(g.minX, 0.0, xMax));
            cuts.push_back(std::clamp(g.maxX, 0.0, xMax));
        }
        std::sort(cuts.begin(), cuts.end());
        cuts.erase(std::unique(cuts.begin(), cuts.end(),
                               [](double a, double b) { return std::abs(a - b) < 1.0e-12; }),
                   cuts.end());
        double work = 0.0;
        const double refineScale = (plannedObjectRefine > 1) ? plannedObjectRefine : 1.0;
        for (size_t k = 1; k < cuts.size(); ++k) {
            const double a = cuts[k - 1];
            const double b = cuts[k];
            if (!(b > a))
                continue;
            work += (b - a) *
                    pwe::objectMarchWorkFactor(sgGeoms, 0.5 * (a + b), lambda, dx, refineScale,
                                               autoPasses || reflectionPasses > 1, q.gridDiv);
        }
        objectPass1Work = std::max(work, 1.0e-9);
    }
    double reversePassWork = 0.0;
    if (objectEnabled && (autoPasses || reflectionPasses >= 2)) {
        auto reflectedWork = [&](double lo, double hi) {
            if (!(hi > lo))
                return 0.0;
            std::vector<double> cuts = {lo, hi};
            for (const pwe::ObjectGeometry& g : sgGeoms) {
                if (g.maxX <= lo || g.minX >= hi)
                    continue;
                cuts.push_back(std::clamp(g.minX, lo, hi));
                cuts.push_back(std::clamp(g.maxX, lo, hi));
            }
            std::sort(cuts.begin(), cuts.end());
            cuts.erase(std::unique(cuts.begin(), cuts.end(),
                                   [](double a, double b) { return std::abs(a - b) < 1.0e-12; }),
                       cuts.end());
            double work = 0.0;
            for (size_t k = 1; k < cuts.size(); ++k) {
                const double a = cuts[k - 1];
                const double b = cuts[k];
                if (b > a)
                    work += (b - a) * pwe::objectMarchWorkFactor(sgGeoms, 0.5 * (a + b), lambda, dx,
                                                                 1.0, false, q.gridDiv);
            }
            return work;
        };
        auto objectNeedsPass = [](const pwe::ObjectGeometry& g, int passIndex) {
            if (g.reflectionPasses == pwe::kReflectionPassesAuto)
                return passIndex < pwe::kAutoReflectionMaxPasses;
            return passIndex < g.reflectionPasses;
        };
        bool pass3Possible = false;
        if (!autoPasses && reflectionPasses >= 3) {
            for (size_t a = 0; a < sgGeoms.size() && !pass3Possible; ++a) {
                const pwe::ObjectGeometry& ga = sgGeoms[a];
                if (!ga.opaque && std::norm(ga.n2minus1) > 0.0 && objectNeedsPass(ga, 2))
                    pass3Possible = true;
                else if (ga.shape == pwe::ObjectShape::Tunnel)
                    pass3Possible = true;
                else if ((ga.shape == pwe::ObjectShape::Box ||
                          ga.shape == pwe::ObjectShape::Pyramid) &&
                         std::abs(ga.sinYaw) > 1.0e-6)
                    pass3Possible = true;
                for (size_t b = 0; b < sgGeoms.size() && !pass3Possible; ++b) {
                    if (a != b && ga.maxX < sgGeoms[b].minX)
                        pass3Possible = true;
                }
            }
        }
        const int maxPassForEstimate =
            autoPasses ? pwe::kAutoReflectionMaxPasses : reflectionPasses;
        for (int passIdx = 2; passIdx <= maxPassForEstimate; ++passIdx) {
            if (!autoPasses && passIdx == 3 && !pass3Possible)
                continue;
            const bool backward = (passIdx % 2 == 0);
            double reflStart = backward ? 0.0 : xMax;
            bool any = false;
            for (const pwe::ObjectGeometry& g : sgGeoms) {
                if (!objectNeedsPass(g, passIdx - 1))
                    continue;
                const bool dielectric = !g.opaque && std::norm(g.n2minus1) > 0.0;
                const double candidate =
                    backward ? (dielectric ? g.maxX : g.minX) : (dielectric ? g.minX : g.maxX);
                const double sx = std::clamp(candidate, 0.0, xMax);
                if (!any || (backward ? (sx > reflStart) : (sx < reflStart))) {
                    reflStart = sx;
                    any = true;
                }
            }
            if (!any)
                continue;
            reversePassWork +=
                backward ? reflectedWork(0.0, reflStart) : reflectedWork(reflStart, xMax);
        }
    }
    const double objectsWorkFactor = (objectPass1Work + reversePassWork) / std::max(xMax, 1.0e-9);

    // Кадры живой карты идут по трассе равномерно и не умножаются на вес
    // объекта, поэтому оцениваются отдельной добавкой по замеру времени кадра.
    double liveEstSec = 0.0;
    if (paramInt(params, "liveMap", 1) != 0 && xMax > 0.0 && cells > 0.0) {
        const double liveStep = std::max(1.0, xMax / 600.0);
        const long liveFrames =
            static_cast<long>(std::floor(std::max(0.0, xMax - 1.0e-9) / liveStep));
        if (liveFrames > 0)
            liveEstSec = static_cast<double>(liveFrames) * cells * liveSecPerCellFrame;
    }
    const double estSec = secPerCellIter * cells * steps * estIterations * wideFactor *
                              slopeFactor * objectsWorkFactor +
                          liveEstSec;

    const QString timeText = formatEstimate(estSec);

    // Шаг в долях λ: для мелких шагов привычнее «λ/N», для крупных (например,
    // dx = 2λ у «Черновика») — прямое «Nλ», а не «λ/0.5».
    auto lambdaRatio = [&lambda](double step) {
        if (step > lambda * 1.000001)
            return QStringLiteral("%1λ").arg(step / lambda, 0, 'f', 1);
        return QStringLiteral("λ/%1").arg(lambda / step, 0, 'f', 1);
    };

    QString note =
        QStringLiteral("λ = %1 м · dy = %2 м (%3) · dz = %4 м (%5) · dx = %6 м (%7) · %8×%9 · %10")
            .arg(lambda, 0, 'f', 2)
            .arg(dy, 0, 'f', 3)
            .arg(lambdaRatio(dy))
            .arg(dz, 0, 'f', 3)
            .arg(lambdaRatio(dz))
            .arg(dx, 0, 'f', 3)
            .arg(lambdaRatio(dx))
            .arg(ny)
            .arg(nz)
            .arg(timeText);

    const bool apertureDrivesY =
        apertureHalfYRequired > std::max(beamHalfYRequired, objectHalfYRequired);
    const bool objectDrivesY =
        objectHalfYRequired > std::max(beamHalfYRequired, apertureHalfYRequired);
    const bool apertureDrivesZ =
        apertureTopZRequired > std::max(beamTopZRequired, objectTopZRequired);
    const bool objectDrivesZ =
        objectTopZRequired > std::max(beamTopZRequired, apertureTopZRequired);
    const QString causeY = objectDrivesY
                               ? QStringLiteral("по размеру объекта")
                               : (apertureDrivesY ? QStringLiteral("по апертуре источника")
                                                  : QStringLiteral("по геометрии луча"));
    const QString causeZ = objectDrivesZ
                               ? QStringLiteral("по высоте объекта")
                               : (apertureDrivesZ ? QStringLiteral("по апертуре источника")
                                                  : QStringLiteral("по геометрии луча"));
    if (targetY > 0.0 && spanY > targetY + 1.0e-9)
        note += QStringLiteral(" · ширина Y увеличена до %1 м %2")
                    .arg(numfmt::number(spanY, 1), causeY);
    if (targetZ > 0.0 && spanZ > targetZ + 1.0e-9)
        note += QStringLiteral(" · высота Z увеличена до %1 м %2")
                    .arg(numfmt::number(spanZ, 1), causeZ);
    if (ny >= m_maxNy && dy > dyTargetUsed * 1.01)
        note += QStringLiteral(" · Ny ограничено %1%2: шаг dy крупнее целевого")
                    .arg(ny)
                    .arg(m_budgetBytes > 0.0 ? QStringLiteral(" (предел по памяти)") : QString());
    if (nz >= m_maxNz && dz > dzTargetUsed * 1.01)
        note += QStringLiteral(" · Nz ограничено %1%2: шаг dz крупнее целевого")
                    .arg(nz)
                    .arg(m_budgetBytes > 0.0 ? QStringLiteral(" (предел по памяти)") : QString());
    if (slopeRefined)
        note += QStringLiteral(" · шаг уплотнён под наклон рельефа (|h_x| ≤ %1, |h_y| ≤ %2)")
                    .arg(numfmt::number(slopes.maxSlopeX, 2), numfmt::number(slopes.maxSlopeY, 2));
    if (objectRefined) {
        if (plannedObjectRefine > 1) {
            note += QStringLiteral(" · шаг ограничен разрешением объекта (≤ %1 м на базовой сетке "
                                   "с автоуточнением ×%2 до %3 м)")
                        .arg(numfmt::number(objectStepLimit * plannedObjectRefine, 3))
                        .arg(plannedObjectRefine)
                        .arg(numfmt::number(objectStepLimit, 3));
        } else {
            note +=
                QStringLiteral(" · шаг ограничен разрешением объекта (≤ %1 м: толщина стен / λ/n)")
                    .arg(numfmt::number(objectStepLimit, 3));
        }
    }
    if (reflectionFactor > 1.0) {
        if (autoPasses) {
            note += QStringLiteral(" · отражения от объекта: режим авто (до %1 проходов, "
                                   "остановка при норме источников < %2%), время до ×%3")
                        .arg(pwe::kAutoReflectionMaxPasses)
                        .arg(pwe::kAutoReflectionNormRatio * 100.0, 0, 'g', 2)
                        .arg(QString::number(reflectionFactor, 'g', 2));
        } else {
            note += QStringLiteral(" · отражения от объекта: %1 проход(а/ов), время ×%2")
                        .arg(reflectionPasses)
                        .arg(QString::number(reflectionFactor, 'g', 2));
            if (reflectionPasses >= 3)
                note += QStringLiteral(" (у непрозрачного одиночного объекта впереди источника "
                                       "проход 3 пропускается; диэлектрик учитывает внутреннее "
                                       "отражение)");
        }
    }

    // После округления сетки и ограничения Ny/Nz физическая область может
    // оказаться уже перетяжки источника. Это главная причина «широкого»
    // луча при узкой ДН: PML срезает хвост апертуры, и он переизлучает.
    const double physicalHalfY = 0.5 * spanY - pml * dy;
    const double physicalTopZ = spanZ - (pml + 1.0) * dz;
    if (apertureHalfY > physicalHalfY + 1.0e-9)
        note += QStringLiteral(" · апертура источника по Y требует %1 м, видимая полуширина %2 м: "
                               "луч обрезан")
                    .arg(numfmt::number(apertureHalfY, 1), numfmt::number(physicalHalfY, 1));
    if (antennaH + terrainAmp + apertureHalfZ > physicalTopZ + 1.0e-9)
        note += QStringLiteral(" · апертура источника по Z требует %1 м, видимый верх %2 м: "
                               "луч обрезан")
                    .arg(numfmt::number(antennaH + terrainAmp + apertureHalfZ, 1),
                         numfmt::number(physicalTopZ, 1));

    // Из чего сложилась цифра времени: видно и предполагаемое число
    // итераций, и привязана ли оценка к замерам на этом ПК.
    const QString basis = nearLast
                              ? QStringLiteral("по замеру этого ПК")
                              : (m_calibSecPerCellIter > 0.0 ? QStringLiteral("типовая оценка")
                                                             : QStringLiteral("первая оценка"));
    note += QStringLiteral(" · SOR ≈ %1 итер./шаг, %2").arg(std::lround(estIterations)).arg(basis);

    out[QStringLiteral("lambda")] = lambda;
    out[QStringLiteral("dy")] = dy;
    out[QStringLiteral("dz")] = dz;
    out[QStringLiteral("dx")] = dx;
    out[QStringLiteral("ny")] = ny;
    out[QStringLiteral("nz")] = nz;
    out[QStringLiteral("targetSpanY")] = spanY;
    out[QStringLiteral("targetHeightZ")] = spanZ;
    out[QStringLiteral("steps")] = steps;
    out[QStringLiteral("estSec")] = estSec;
    out[QStringLiteral("reflectionTimeMultiplier")] = reflectionFactor;
    out[QStringLiteral("objectWorkMultiplier")] = objectsWorkFactor;
    out[QStringLiteral("objectStepLimit")] = std::isfinite(objectStepLimit) ? objectStepLimit : 0.0;
    out[QStringLiteral("objectRefined")] = objectRefined;
    out[QStringLiteral("maxNy")] = m_maxNy;
    out[QStringLiteral("maxNz")] = m_maxNz;
    out[QStringLiteral("memoryNote")] = m_memoryNote;
    out[QStringLiteral("note")] = note;

    return out;
}

QVariantMap FieldBackend::advise(const QVariantMap& params) const
{
    QVariantMap out;
    pwe::SolverConfig cfg;
    QString error;
    if (!configFromParams(params, cfg, nullptr, nullptr, &error, true)) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), error);
        out.insert(QStringLiteral("note"), QString());
        return out;
    }

    const pwe::SolverAdvice a = pwe::adviseSolver(cfg);
    QStringList lines;
    // Пояснения, которые не требуют действий: их показываем нейтральным
    // цветом, а не значком «не оптимально».
    QStringList info;

    // Широкоугольная коррекция: угол за пределами параксиальной модели или
    // крупный объект в области расчёта.
    if (a.wideAngleNeeded && !cfg.wideAngle) {
        if (a.objectCount > 0 && a.maxAngleDeg < 15.0) {
            lines << QStringLiteral(
                         "Включите «Широкоугольную коррекцию»: объект в области расчёта "
                         "создаёт дифракцию на гранях и поверхности и отражения под "
                         "большими углами — коррекция нужна для точной фазы этих волн и "
                         "также подавляет высокоугловые сеточные моды (угол луча до %1°).")
                         .arg(numfmt::number(a.maxAngleDeg, 0));
        } else {
            const QString phase = (a.phaseErrorDeg > 9999.0) ? QStringLiteral(">10 000")
                                                             : numfmt::number(a.phaseErrorDeg, 0);
            QString text = QStringLiteral("Включите «Широкоугольную коррекцию»: угол до %1°, "
                                          "фазовая ошибка ≈ %2° за трассу.")
                               .arg(numfmt::number(a.maxAngleDeg, 0), phase);
            if (a.objectCount > 0) {
                text += QStringLiteral(
                    " Дополнительно объект в области расчёта создаёт дифракцию на гранях и "
                    "поверхности и отражения под большими углами, а коррекция подавляет "
                    "высокоугловые сеточные моды.");
            }
            lines << text;
        }
    } else if (cfg.wideAngle && a.maxAngleDeg < 6.0 && a.objectCount == 0) {
        lines << QStringLiteral("«Широкоугольную коррекцию» можно выключить: угол до %1°, "
                                "параксиальная модель здесь точна.")
                     .arg(numfmt::number(a.maxAngleDeg, 0));
    }

    // PML: подавление на расчётном угле. Слабее 20 дБ — заметные отражения.
    if (a.pmlWeak) {
        QString text;
        if (a.pmlWidth <= 0) {
            text = QStringLiteral("PML отключён: на границах области будут отражения. "
                                  "Задайте 16 узлов или включите автонастройку.");
        } else {
            text = QStringLiteral("PML: %1 узлов, сила %2 дают подавление ≈ %3 дБ на угле %4° — "
                                  "возможны заметные отражения от границ")
                       .arg(a.pmlWidth)
                       .arg(numfmt::number(a.pmlStrength, 1))
                       .arg(numfmt::number(-a.pmlSuppressionDb, 0))
                       .arg(numfmt::number(a.pmlAngleDeg, 0));
            if (!a.pmlAuto) {
                text += QStringLiteral(". Автонастройка: %1 узлов, сила %2 (≈ %3 дБ)")
                            .arg(a.pmlWidthTuned)
                            .arg(numfmt::number(a.pmlStrengthTuned, 1))
                            .arg(numfmt::number(-a.pmlTunedDb, 0));
            } else {
                text += QStringLiteral(". Увеличьте ширину слоя или размер области");
            }
            text += QStringLiteral(".");
        }
        lines << text;
    }

    // Апертура источника — не то же, что луч на конце трассы. Узкая ДН
    // означает широкую перетяжку λ/(π·θ); если она не помещается в видимую
    // область, боковой PML срезает хвост, и на карте луч кажется шире и
    // ярче, чем должен. Это особенно заметно на первых срезах.
    if (a.sourceApertureClippedY || a.sourceApertureClippedZ) {
        QStringList parts;
        if (a.sourceApertureClippedY)
            parts << QStringLiteral("по Y 1/e-полуширина %1 м, с запасом на хвост нужно %2 м, "
                                    "видимая полуширина %3 м")
                         .arg(numfmt::number(a.sourceApertureHalfYM, 1),
                              numfmt::number(2.0 * a.sourceApertureHalfYM, 1),
                              numfmt::number(a.physicalHalfYM, 1));
        if (a.sourceApertureClippedZ)
            parts << QStringLiteral("по Z верх апертуры с запасом %1 м (1/e-полуширина %2 м), "
                                    "видимый верх %3 м")
                         .arg(numfmt::number(a.sourceApertureTopZM, 1),
                              numfmt::number(a.sourceApertureHalfZM, 1),
                              numfmt::number(a.physicalTopZM, 1));
        lines << QStringLiteral("Апертура источника шире видимой области (%1): PML срежет "
                                "луч, и на карте он расплывётся. Увеличьте область, шаг "
                                "сетки или включите авто-сетку.")
                     .arg(parts.join(QStringLiteral("; ")));
    } else if (cfg.antenna.pattern != pwe::AntennaPattern::CosinePower) {
        // Обрезки нет, но луч может быть ещё в ближней зоне: перетяжка
        // источника сравнима с шириной луча на конце трассы. Тогда на всей
        // карте видна почти нерасходящаяся колонна шириной ≈ 2·w0, и
        // «ширина луча» визуально не соответствует углу. Это не дефект, но
        // без пояснения выглядит как ошибка.
        const double halfYRad = std::max(cfg.antenna.beamWidthYDeg, 1.0e-3) * pwe::kPi / 180.0;
        const double geomHalfY = std::max(cfg.xMax - cfg.x0, 0.0) * std::tan(halfYRad);
        const double w0 = a.sourceApertureHalfYM;
        const double farFieldM = pwe::kPi * w0 * w0 * cfg.frequencyHz / pwe::kSpeedOfLight;
        if (geomHalfY > 1.0e-9 && w0 > 1.5 * geomHalfY) {
            info << QStringLiteral(
                        "Луч %1° на трассе %2 м ещё в ближней зоне: перетяжка у источника "
                        "≈ %3 м (w0 = λ/(π·θ)), дальняя зона — от ≈ %4 м. Поэтому у "
                        "источника луч шире θ·x; на карте это апертура, а не ошибка сетки.")
                        .arg(numfmt::number(cfg.antenna.beamWidthYDeg, 1),
                             numfmt::number(std::max(cfg.xMax - cfg.x0, 0.0), 0),
                             numfmt::number(w0, 1), numfmt::number(farFieldM, 0));
        }
    }

    // Луч на конце трассы — не то же, что апертура источника: узкая ДН даёт
    // широкую перетяжку у источника, но на дальних срезах ширина задаётся
    // углом. Если она не помещается в видимую область, поглощающий слой режет
    // основной лепесток: на дальних срезах поле у входа в слой сравнимо с
    // максимумом, и карта определяется тем, что слой поглотил.
    if (a.beamClippedY || a.beamClippedZ) {
        QStringList parts;
        if (a.beamClippedY)
            parts << QStringLiteral("по Y полуширина %1 м, видимая %2 м")
                         .arg(numfmt::number(a.beamHalfYM, 1), numfmt::number(a.physicalHalfYM, 1));
        if (a.beamClippedZ)
            parts << QStringLiteral("по Z верх %1 м, видимый %2 м")
                         .arg(numfmt::number(a.beamTopZM, 1), numfmt::number(a.physicalTopZM, 1));
        lines << QStringLiteral("Луч на конце трассы шире видимой области (%1): поглощающий слой "
                                "режет основной лепесток, и дальние срезы будут определяться "
                                "поглощением, а не физикой. Увеличьте область или включите "
                                "авто-сетку.")
                     .arg(parts.join(QStringLiteral("; ")));
    }

    // --- Крупный объект -----------------------------------------------------
    // Отдельный список: подсказки по объекту показываются в его разделе
    // панели, а не в общем предупреждении решателя.
    QStringList objectLines;
    QStringList objectInfoLines;
    const std::vector<pwe::ObjectConfig> advObjects = pwe::enabledObjectConfigs(cfg);
    if (!advObjects.empty()) {
        if (a.objectCount > 1) {
            objectInfoLines << QStringLiteral("Включено объектов: %1 — поле, автоуточнение сетки и "
                                              "отражения учитывают все объекты списка.")
                                   .arg(a.objectCount);
        }
        if (a.objectAutoRefineFactor > 1 || a.objectAutoRefineRequired > 1) {
            if (a.objectAutoRefineFactor > 1) {
                const int f = a.objectAutoRefineFactor;
                objectInfoLines << QStringLiteral("Внутри объекта поперечная сетка автоматически "
                                                  "уточняется ×%1 (%2 × %3, dy = %4 м, dz = %5 м), "
                                                  "а после выхода возвращается к базовой %6 × %7.")
                                       .arg(f)
                                       .arg(cfg.grid.ny * f)
                                       .arg(cfg.grid.nz * f)
                                       .arg(numfmt::number(cfg.grid.dy / f, 4))
                                       .arg(numfmt::number(cfg.grid.dz / f, 4))
                                       .arg(cfg.grid.ny)
                                       .arg(cfg.grid.nz);
            }
            if (a.objectAutoRefineLimited) {
                objectInfoLines << QStringLiteral(
                                       "Нужное разрешение в объекте — ×%1 по каждой "
                                       "поперечной оси, но предел памяти или размера сетки "
                                       "позволяет только ×%2.")
                                       .arg(a.objectAutoRefineRequired)
                                       .arg(a.objectAutoRefineFactor);
            }
        }
        // Достаточно ли базовой сетки для геометрии объекта и λ/n внутри
        // диэлектрика. Тот же предел использует внутреннее автоуточнение и
        // авто-сетка; здесь он нужен, чтобы предупредить пользователя, даже
        // если раздел «Объекты» свёрнут.
        double objectStepLimit = std::numeric_limits<double>::infinity();
        const double lambda = pwe::kSpeedOfLight / std::max(cfg.frequencyHz, 1.0e-9);
        for (const pwe::ObjectConfig& oc : advObjects) {
            const pwe::ObjectGeometry gobj = pwe::prepareObject(oc, cfg.terrain, cfg.frequencyHz);
            if (!gobj.enabled)
                continue;
            const double limit = pwe::objectResolvingStepLimit(gobj, lambda, cfg.grid.qualityDiv);
            if (std::isfinite(limit) && limit > 0.0)
                objectStepLimit = std::min(objectStepLimit, limit);
        }
        const bool autoGridOn = paramInt(params, "autoGrid", 0) != 0;
        const double effectiveStep =
            std::max(cfg.grid.dy, cfg.grid.dz) / std::max(1, a.objectAutoRefineFactor);
        if (std::isfinite(objectStepLimit) && effectiveStep > objectStepLimit * (1.0 + 1.0e-9)) {
            QString text =
                QStringLiteral("Сетка не разрешает объект: dy = %1 м, dz = %2 м крупнее "
                               "допустимого %3 м (толщина стен тоннеля или МКД / длина волны "
                               "λ/n внутри диэлектрика).")
                    .arg(numfmt::number(cfg.grid.dy, 3), numfmt::number(cfg.grid.dz, 3),
                         numfmt::number(objectStepLimit, 3));
            if (a.objectAutoRefineLimited) {
                text += QStringLiteral(" Нужное уточнение ×%1 не помещается в предел памяти: "
                                       "доступно ×%2.")
                            .arg(a.objectAutoRefineRequired)
                            .arg(a.objectAutoRefineFactor);
                if (autoGridOn) {
                    text += QStringLiteral(" Авто-сетка уже включена — уменьшите целевую "
                                           "ширину/высоту области, сделайте объект непрозрачным "
                                           "или снизьте εr/частоту.");
                } else {
                    text += QStringLiteral(" Включите авто-сетку, уменьшите шаги dy и dz или "
                                           "сократите целевую область.");
                }
            } else if (a.objectAutoRefineFactor > 1) {
                text += QStringLiteral(" Внутри объекта сетка уточняется автоматически ×%1, но "
                                       "авто-сетка или меньшие шаги точнее.")
                            .arg(a.objectAutoRefineFactor);
            } else if (autoGridOn) {
                text += QStringLiteral(" Авто-сетка уже включена, но её шаг упёрся в предел "
                                       "памяти — уменьшите целевую ширину/высоту области.");
            } else {
                text += QStringLiteral(" Включите авто-сетку или уменьшите шаги dy и dz.");
            }
            objectLines << text;
        }
        if (a.objectOutsidePhysical) {
            objectLines << QStringLiteral("Объект не попадает в видимую область расчёта: "
                                          "проверьте центр, размеры, высоту и дальность xMax.");
        }
        bool anyFoundation = false;
        for (const pwe::ObjectConfig& oc : advObjects) {
            if (oc.terrainFoundation &&
                (oc.shape == pwe::ObjectShape::Box || oc.shape == pwe::ObjectShape::Tunnel ||
                 oc.shape == pwe::ObjectShape::Tower))
                anyFoundation = true;
        }
        if (anyFoundation) {
            objectInfoLines << QStringLiteral(
                "Фундамент по рельефу: низ объекта следует местной земле, а верх "
                "остаётся горизонтальным на заданной отметке.");
        }
        if (a.objectInPml) {
            objectLines << QStringLiteral("Объект заходит в поглощающий PML-слой: часть его "
                                          "геометрии поглощается. Увеличьте область или "
                                          "сдвиньте объект.");
        }
        if (a.objectReflectionAuto || a.objectReflectionPasses > 1) {
            QString text;
            if (a.objectReflectionAuto) {
                text = QStringLiteral("Учёт отражений от объекта: режим авто (до %1 проходов; "
                                      "остановка, когда норма источников следующего прохода "
                                      "ниже %2% от первого отражения). Оценка времени расчёта "
                                      "увеличена до ×%3: дополнительные проходы идут не по всей "
                                      "трассе и без уточнения сетки.")
                           .arg(pwe::kAutoReflectionMaxPasses)
                           .arg(pwe::kAutoReflectionNormRatio * 100.0, 0, 'g', 2)
                           .arg(QString::number(a.objectReflectionTimeMultiplier, 'g', 2));
                text += QStringLiteral(" Для диэлектрика авто-режим продолжает циклы внутренних "
                                       "отражений, пока их амплитуда заметна; у одиночного "
                                       "непрозрачного объекта он останавливается после двух "
                                       "проходов.");
            } else {
                text = QStringLiteral("Учёт отражений от объекта: %1 прохода(ов) (%2). Оценка "
                                      "времени расчёта увеличена примерно ×%3: дополнительные "
                                      "проходы идут не по всей трассе и без уточнения сетки.")
                           .arg(a.objectReflectionPasses)
                           .arg(a.objectReflectionPasses == 2
                                    ? QStringLiteral("прямой + обратный")
                                    : QStringLiteral("прямой + обратный + прямой"))
                           .arg(QString::number(a.objectReflectionTimeMultiplier, 'g', 2));
                if (a.objectReflectionPasses >= 3) {
                    if (a.objectCount > 1)
                        text += QStringLiteral(" Для нескольких объектов проход 3 возникает, "
                                               "только если на пути обратной волны есть грань, "
                                               "обращённая в сторону +x (например, у объекта "
                                               "впереди другого).");
                    else
                        text += QStringLiteral(" Для одиночного объекта впереди источника проход 3 "
                                               "часто пропускается: повторное отражение возникает, "
                                               "только если на пути обратной волны есть грань, "
                                               "обращённая в сторону +x.");
                }
            }
            objectInfoLines << text;
        }
    }

    out.insert(QStringLiteral("ok"), true);
    out.insert(QStringLiteral("objectNote"), objectLines.join(QLatin1Char('\n')));
    out.insert(QStringLiteral("objectInfo"), objectInfoLines.join(QLatin1Char('\n')));
    out.insert(QStringLiteral("objectWarning"), !objectLines.isEmpty());
    out.insert(QStringLiteral("objectReflectionTimeMultiplier"), a.objectReflectionTimeMultiplier);
    out.insert(QStringLiteral("maxSlopeDeg"), a.maxSlopeDeg);
    out.insert(QStringLiteral("maxSlopeYDeg"), a.maxSlopeYDeg);
    out.insert(QStringLiteral("slopeShearM"), a.slopeShearM);
    out.insert(QStringLiteral("slopeLossDb"), a.slopeLossDb);
    out.insert(QStringLiteral("spectralSlopeNeeded"), a.spectralSlopeNeeded);
    out.insert(QStringLiteral("spectralSlopeCritical"), a.spectralSlopeCritical);
    out.insert(QStringLiteral("maxAngleDeg"), a.maxAngleDeg);
    out.insert(QStringLiteral("phaseErrorDeg"), a.phaseErrorDeg);
    out.insert(QStringLiteral("rayShiftM"), a.rayShiftM);
    out.insert(QStringLiteral("wideAngleNeeded"), a.wideAngleNeeded);
    out.insert(QStringLiteral("wideAngleCritical"), a.wideAngleCritical);
    out.insert(QStringLiteral("pmlAuto"), a.pmlAuto);
    out.insert(QStringLiteral("pmlWidth"), a.pmlWidth);
    out.insert(QStringLiteral("pmlStrength"), a.pmlStrength);
    out.insert(QStringLiteral("pmlSuppressionDb"), a.pmlSuppressionDb);
    out.insert(QStringLiteral("pmlWeak"), a.pmlWeak);
    out.insert(QStringLiteral("pmlCritical"), a.pmlCritical);
    out.insert(QStringLiteral("beamHalfYM"), a.beamHalfYM);
    out.insert(QStringLiteral("beamTopZM"), a.beamTopZM);
    out.insert(QStringLiteral("beamClippedY"), a.beamClippedY);
    out.insert(QStringLiteral("beamClippedZ"), a.beamClippedZ);
    out.insert(QStringLiteral("note"), lines.join(QStringLiteral("\n")));
    out.insert(QStringLiteral("info"), info.join(QStringLiteral("\n")));
    return out;
}

QVariantMap FieldBackend::checkSlices(const QString& text, double xMax, int ny, int nz) const
{
    const long long cells =
        (ny > 0 && nz > 0) ? static_cast<long long>(ny) * static_cast<long long>(nz) : 0;
    const int maxSlices = sliceLimitForGrid(m_budgetBytes, cells, ny);
    const SliceParse p = parseSliceText(text, xMax, maxSlices);

    QVariantMap out;
    out.insert(QStringLiteral("validCount"), static_cast<int>(p.inRange.size()));
    out.insert(QStringLiteral("maxSlices"), maxSlices);
    out.insert(QStringLiteral("fallback"), p.inRange.empty());

    QVariantList outOfRange;
    for (double v : p.outOfRange)
        outOfRange << v;
    out.insert(QStringLiteral("outOfRange"), outOfRange);
    out.insert(QStringLiteral("invalid"), p.invalid);

    QStringList sentences;
    if (p.outOfRangeCount > 0) {
        QStringList list;
        for (double v : p.outOfRange)
            list << numfmt::number(v, 1);
        const long long extra = p.outOfRangeCount - static_cast<long long>(p.outOfRange.size());
        QString valuesText = list.join(QStringLiteral(", "));
        if (extra > 0)
            valuesText += QStringLiteral(" и ещё %1").arg(extra);
        QString sentence = QStringLiteral("Срезы %1 больше дальности %2 м — будут пропущены.")
                               .arg(valuesText)
                               .arg(numfmt::number(xMax, 1));
        if (p.inRange.empty()) {
            sentence +=
                QStringLiteral(" Останется только срез на %1 м.").arg(numfmt::number(xMax, 1));
        }
        sentences << sentence;
    }
    if (!p.invalid.isEmpty()) {
        sentences << QStringLiteral("Не удалось разобрать: %1 — пропущены.")
                         .arg(p.invalid.join(QStringLiteral(", ")));
    }
    if (p.duplicates > 0) {
        sentences << QStringLiteral("Повторяющиеся срезы (%1) — учтены по одному разу.")
                         .arg(p.duplicates);
    }
    if (p.truncated > 0) {
        sentences << QStringLiteral("Срезов больше %1 — лишние %2 пропущены.")
                         .arg(maxSlices)
                         .arg(p.truncated);
    }

    out.insert(QStringLiteral("warning"), sentences.join(QLatin1Char(' ')));
    return out;
}

QVariantMap FieldBackend::gridInfo(double targetSpanY, double targetHeightZ, double dy, double dz,
                                   int pmlWidth, bool autoPml) const
{
    QVariantMap out;

    const int kMaxNy = m_maxNy;
    const int kMaxNz = m_maxNz;

    if (!std::isfinite(targetSpanY))
        targetSpanY = 1.0e-3;
    if (!std::isfinite(targetHeightZ))
        targetHeightZ = 1.0e-3;
    if (!std::isfinite(dy))
        dy = 1.0e-4;
    if (!std::isfinite(dz))
        dz = 1.0e-4;

    const double spanYTarget = std::clamp(targetSpanY, 1.0e-3, 1.0e6);
    const double spanZTarget = std::clamp(targetHeightZ, 1.0e-3, 1.0e6);
    dy = std::clamp(dy, 1.0e-4, 100.0);
    dz = std::clamp(dz, 1.0e-4, 100.0);
    const int pml = std::clamp(pmlWidth, 0, 48);

    auto countFor = [](double span, double step, int maxCount) {
        const double raw = std::ceil(span / step - 1.0e-9);
        const int lo = std::min(16, maxCount);
        const double upper = static_cast<double>(std::max(maxCount, 16));
        const int wanted =
            static_cast<int>(std::clamp(std::isfinite(raw) ? raw : upper, 16.0, upper));
        return std::clamp(pwe::nextSmoothGridSize(wanted, lo, maxCount), lo, maxCount);
    };

    const int ny = countFor(spanYTarget, dy, kMaxNy);
    const int nz = countFor(spanZTarget, dz, kMaxNz);

    // Физический диапазон узлов: y_j = (j - ny/2)·dy, поэтому узлы занимают
    // (ny-1)·dy, а не ny·dy. По этому диапазону растягивается и DEM, поэтому
    // показываем именно его. Для проверки достижения цели оставляем номинальный
    // размер области ny·dy: узлы на одну ячейку короче, но цель меряется по
    // области вместе с внешней границей ячейки.
    const double spanY = static_cast<double>(ny - 1) * dy;
    const double spanZ = static_cast<double>(nz - 1) * dz;
    const double nominalY = static_cast<double>(ny) * dy;
    const double nominalZ = static_cast<double>(nz) * dz;
    // При авто-PML фактическая ширина выбирается в tunePml и может быть
    // больше ручного pmlWidth. Для видимой части берём верхнюю границу,
    // которую допускает эта же геометрия сетки: меньшее фактическое значение
    // оставит ещё больше видимой области. Оценка получается осторожной —
    // фактический слой не шире этого предела.
    const int autoPmlMax = pwe::pmlMaxWidth(ny, nz);
    const int usedPml = autoPml ? autoPmlMax : pml;
    const double visibleY = spanY - 2.0 * usedPml * dy;
    const double visibleZ = spanZ - usedPml * dz;

    QStringList problems;
    const QString capCauseY =
        m_budgetBytes > 0.0 ? QStringLiteral(" (предел по памяти)") : QString();
    const QString capCauseZ =
        m_budgetBytes > 0.0 ? QStringLiteral(" (предел по памяти)") : QString();
    if (nominalY + 1.0e-9 < spanYTarget) {
        problems
            << QStringLiteral(
                   "Ширина по Y не достигнута: Ny ограничено %1%2, фактически %3 м вместо %4 м. "
                   "Увеличьте шаг dy.")
                   .arg(kMaxNy)
                   .arg(capCauseY)
                   .arg(numfmt::number(nominalY, 2), numfmt::number(spanYTarget, 2));
    }
    if (nominalZ + 1.0e-9 < spanZTarget) {
        problems
            << QStringLiteral(
                   "Высота по Z не достигнута: Nz ограничено %1%2, фактически %3 м вместо %4 м. "
                   "Увеличьте шаг dz.")
                   .arg(kMaxNz)
                   .arg(capCauseZ)
                   .arg(numfmt::number(nominalZ, 2), numfmt::number(spanZTarget, 2));
    }
    if (visibleY <= 1.0e-9) {
        problems << QStringLiteral(
            "PML по Y занимает всю ширину области — видимой части не осталось. "
            "Увеличьте целевую ширину или уменьшите шаг dy.");
    }
    if (visibleZ <= 1.0e-9) {
        problems << QStringLiteral(
            "PML по Z занимает всю высоту области — видимой части не осталось. "
            "Увеличьте целевую высоту или уменьшите шаг dz.");
    }

    out[QStringLiteral("ny")] = ny;
    out[QStringLiteral("nz")] = nz;
    out[QStringLiteral("maxNy")] = m_maxNy;
    out[QStringLiteral("maxNz")] = m_maxNz;
    out[QStringLiteral("memoryNote")] = m_memoryNote;
    out[QStringLiteral("spanY")] = spanY;
    out[QStringLiteral("spanZ")] = spanZ;
    out[QStringLiteral("visibleY")] = std::max(visibleY, 0.0);
    out[QStringLiteral("visibleZ")] = std::max(visibleZ, 0.0);
    out[QStringLiteral("summary")] = QStringLiteral("Отсчёты: Ny = %1 · Nz = %2. Фактически: Y = "
                                                    "%3 м (видимая %4 м), Z = %5 м (видимая %6 м).")
                                         .arg(ny)
                                         .arg(nz)
                                         .arg(numfmt::number(spanY, 1))
                                         .arg(numfmt::number(std::max(visibleY, 0.0), 1))
                                         .arg(numfmt::number(spanZ, 1))
                                         .arg(numfmt::number(std::max(visibleZ, 0.0), 1));
    if (!m_memoryWarning.isEmpty())
        problems << m_memoryWarning;
    out[QStringLiteral("warning")] = problems.join(QLatin1Char(' '));

    return out;
}

QVariantMap FieldBackend::terrainFileInfo(const QString& path) const
{
    QVariantMap out;

    // Для проверки размеры области не важны: диапазон высот от растяжения
    // не зависит, поэтому грузим в единичную область. Результат кэшируется:
    // сведения запрашивают при выборе файла, а не на каждое изменение.
    // Примечание о масштабировании здесь отключено: область 1 × 1 м —
    // условная, и предупреждение «сетка файла … масштабирована» было бы
    // ложным. При запуске расчёта оно попадает в журнал (см. start()).
    const terrainfile::Result loaded =
        loadTerrainCached(path, 1.0, 1.0, static_cast<int>(m_maxCells),
                          std::numeric_limits<double>::quiet_NaN(), false);

    out[QStringLiteral("ok")] = loaded.ok;
    if (!loaded.ok) {
        out[QStringLiteral("error")] = loaded.error;
        return out;
    }

    double hMin = 1.0e300;
    double hMax = -1.0e300;
    for (const double v : loaded.field->h) {
        hMin = std::min(hMin, v);
        hMax = std::max(hMax, v);
    }
    if (!(hMax > hMin))
        hMax = hMin;

    QString summary = QStringLiteral("%1 · %2 × %3 · h = %4…%5 м")
                          .arg(loaded.format)
                          .arg(loaded.field->nx)
                          .arg(loaded.field->ny)
                          .arg(numfmt::number(hMin, 2), numfmt::number(hMax, 2));
    if (!loaded.notes.isEmpty())
        summary += QStringLiteral(" · ") + loaded.notes.join(QStringLiteral("; "));

    out[QStringLiteral("format")] = loaded.format;
    out[QStringLiteral("nx")] = loaded.field->nx;
    out[QStringLiteral("ny")] = loaded.field->ny;
    out[QStringLiteral("minHeight")] = hMin;
    out[QStringLiteral("maxHeight")] = hMax;
    // Авто-сетка берёт верхнюю границу рельефа именно как абсолютную высоту:
    // антенна стоит на h(0,0) + h_a, поэтому область должна быть выше hMax.
    out[QStringLiteral("range")] = hMax - hMin;
    out[QStringLiteral("notes")] = loaded.notes.join(QStringLiteral("; "));
    out[QStringLiteral("summary")] = summary;

    return out;
}

void FieldBackend::setAutoRange(bool enabled)
{
    if (m_autoRange == enabled)
        return;

    m_autoRange = enabled;
    emit autoRangeChanged();
    rebuildSlice();
}

void FieldBackend::setDynamicRangeDb(int db)
{
    db = std::clamp(db, 10, 120);
    if (m_dynamicRangeDb == db)
        return;

    m_dynamicRangeDb = db;
    emit dynamicRangeChanged();
    if (!m_slices.empty() || (m_previewSlice && !m_sliceData.isEmpty()))
        rebuildSlice();
}

void FieldBackend::setObjectReflectionPasses(int passes)
{
    passes = std::clamp(passes, pwe::kReflectionPassesAuto, pwe::kReflectionManualMaxPasses);
    if (m_objectReflectionPasses == passes)
        return;
    m_objectReflectionPasses = passes;
    emit objectReflectionPassesChanged();
}

void FieldBackend::setDisplayRange(double lo, double hi)
{
    if (!std::isfinite(lo) || !std::isfinite(hi) || !std::isfinite(hi - lo) || !(hi > lo))
        return;

    const bool wasAuto = m_autoRange;
    m_autoRange = false;
    m_rangeMin = lo;
    m_rangeMax = hi;

    if (wasAuto)
        emit autoRangeChanged();
    emit rangeChanged();
    rebuildSlice();
}

void FieldBackend::setRunning(bool value)
{
    if (m_running == value)
        return;
    m_running = value;
    emit runningChanged();
}

void FieldBackend::setPaused(bool value)
{
    if (m_paused == value)
        return;
    m_paused = value;
    emit pausedChanged();
}

void FieldBackend::setProgress(double value, const pwe::SolverProgressInfo* info)
{
    value = std::clamp(value, 0.0, 1.0);
    const bool changed = std::abs(m_progress - value) >= 1.0e-9;
    if (changed) {
        m_progress = value;
        emit progressChanged();
    }
    if (info)
        updateEta(value, info);
    else if (changed)
        updateEta(value, nullptr);
}

void FieldBackend::setFieldSaving(bool saving)
{
    if (m_fieldSaving == saving)
        return;
    m_fieldSaving = saving;
    emit fieldSavingChanged();
}

void FieldBackend::setFieldSaveProgress(double value)
{
    value = std::clamp(value, 0.0, 1.0);
    if (std::abs(m_fieldSaveProgress - value) < 1.0e-9)
        return;
    m_fieldSaveProgress = value;
    emit fieldSaveProgressChanged();
}

void FieldBackend::setFieldSaveStatus(const QString& text)
{
    if (m_fieldSaveStatus == text)
        return;
    m_fieldSaveStatus = text;
    emit fieldSaveStatusChanged();
}

void FieldBackend::updateEta(double fraction, const pwe::SolverProgressInfo* info)
{
    if (!m_running || !m_etaTimer.isValid())
        return;
    // Без структурированных сведений (вызовы setProgress(0/1) из start и
    // onFinished) оценку не строим — ею управляет ход проходов.
    if (!info) {
        if (fraction >= 1.0) {
            m_etaSec = -1.0;
            setEtaText(QString());
        }
        return;
    }

    const double now = elapsedSeconds();
    // Начало новых проходов и подготовка сетки/источника не должны попадать
    // в оценку темпа: после ~2 с фиксируем якорь, как и раньше.
    if (!m_etaAnchored) {
        if (now < 2.0)
            return;
        m_etaAnchored = true;
        m_etaBaseSec = now;
        m_etaBaseFraction = fraction;
    }
    if (fraction >= 1.0) {
        m_etaSec = -1.0;
        setEtaText(QString());
        return;
    }

    // Смена прохода: запоминаем фактическую длительность завершённого
    // прохода. Отражённые проходы (2,3,…) в среднем идут дольше/иначе
    // первого из-за плотности слоёв-источников; их длительность — лучший
    // прогноз для будущих отражённых проходов.
    if (info->passIndex != m_etaPassIndex) {
        if (m_etaPassIndex > 0) {
            const double dur = (m_etaPassElapsed > 0.5) ? m_etaPassElapsed
                                                        : std::max(0.0, now - m_etaPassStartSec);
            if (dur > 0.5) {
                m_etaLastPassSec = dur;
                if (m_etaPassIndex >= 2) {
                    ++m_etaReflectedCompleted;
                    m_etaReflectedAvgSec +=
                        (dur - m_etaReflectedAvgSec) / static_cast<double>(m_etaReflectedCompleted);
                }
            }
        }
        m_etaPassIndex = info->passIndex;
        m_etaPassStartSec = now;
        m_etaPassElapsed = std::max(0.0, info->passElapsedSec);
        m_etaPassFraction = info->passFraction;
        m_etaSegElapsed = 0.0;
        m_etaSegFraction = 0.0;
        m_etaPassTotalSec = -1.0;
        m_etaSec = -1.0;
    }
    m_etaPassElapsed = std::max(0.0, info->passElapsedSec);
    m_etaPassFraction = info->passFraction;
    const double elapsedInPass = m_etaPassElapsed;

    // Полная длительность текущего прохода по его собственной доле работы.
    // Считаем по отрезку от начала прохода (или от последнего дробления шага):
    // пока отрезок слишком короткий или доля почти нулевая, оценку не выдаём —
    // иначе первые шаги дают ложно малые «Осталось ~N с». Доля прохода
    // взвешена по шагам (включая слои-источники), поэтому внутри длинного
    // прохода оценка устойчива; сглаживаем её на случай неравномерных шагов.
    const double segElapsed = elapsedInPass - m_etaSegElapsed;
    const double segFraction = info->passFraction - m_etaSegFraction;
    if (segElapsed >= 0.5 && segFraction >= 1.0e-4 && info->passFraction < 1.0) {
        const double rate = segFraction / segElapsed;
        const double raw = elapsedInPass + (1.0 - info->passFraction) / rate;
        if (std::isfinite(raw) && raw > 0.0) {
            m_etaPassTotalSec =
                (m_etaPassTotalSec > 0.0) ? 0.7 * m_etaPassTotalSec + 0.3 * raw : raw;
        }
    }
    double estPassSec = m_etaPassTotalSec;
    if (!(estPassSec > 0.0)) {
        if (info->passIndex >= 2 && m_etaReflectedCompleted > 0)
            estPassSec = m_etaReflectedAvgSec;
        else if (m_etaLastPassSec > 0.5)
            estPassSec = m_etaLastPassSec;
        else
            return;
    }
    if (!(estPassSec > 0.0) || !std::isfinite(estPassSec))
        return;
    estPassSec = std::max(estPassSec, elapsedInPass);

    const double currentRemain = std::max(0.0, estPassSec - elapsedInPass);
    const int left = std::max(0, info->estimatedPassesLeft);
    // Длительность будущего отражённого прохода: для первого прохода своих
    // отражённых замеров ещё нет, берём длительность текущего; дальше —
    // среднее уже пройденных отражённых.
    double futurePassSec = estPassSec;
    if (info->passIndex >= 2 && m_etaReflectedCompleted > 0)
        futurePassSec = m_etaReflectedAvgSec;
    const double eta = currentRemain + static_cast<double>(left) * futurePassSec;
    if (!std::isfinite(eta) || eta < 0.0)
        return;
    m_etaSec = (m_etaSec < 0.0) ? eta : 0.5 * m_etaSec + 0.5 * eta;
    setEtaText(QStringLiteral("Осталось ~%1").arg(formatEta(m_etaSec)));
}

void FieldBackend::setEtaText(const QString& value)
{
    if (m_etaText == value)
        return;
    m_etaText = value;
    emit etaTextChanged();
}

double FieldBackend::elapsedSeconds() const
{
    // Время всего прогона с учётом пауз: таймер не перезапускается при
    // дроблении шага, поэтому счётчик «Прошло» только растёт.
    if (!m_etaTimer.isValid())
        return 0.0;
    qint64 pausedMs = m_pausedMs;
    if (m_paused)
        pausedMs += m_etaTimer.elapsed() - m_pauseStartMs;
    return static_cast<double>(std::max<qint64>(0, m_etaTimer.elapsed() - pausedMs)) / 1000.0;
}

void FieldBackend::updateElapsed()
{
    if (!m_running || !m_etaTimer.isValid())
        return;
    setElapsedText(QStringLiteral("Прошло %1").arg(formatEta(elapsedSeconds())));
}

void FieldBackend::setElapsedText(const QString& value)
{
    if (m_elapsedText == value)
        return;
    m_elapsedText = value;
    emit elapsedTextChanged();
}

void FieldBackend::setStatus(const QString& value)
{
    if (m_status == value)
        return;
    m_status = value;
    emit statusChanged();
}

void FieldBackend::setErrorText(const QString& value)
{
    if (m_errorText == value)
        return;
    m_errorText = value;
    emit errorTextChanged();
}

void FieldBackend::onFinished(pwe::SolverResult&& result)
{
    m_clockTimer.stop();
    // Итоговое время берём из результата: оно не включает паузы и совпадает
    // со строкой в сведениях о прогоне.
    setElapsedText(QStringLiteral("Прошло %1").arg(formatEta(result.elapsedSec)));
    setPaused(false);
    m_pause = false;
    setProgress(1.0);
    setEtaText(QString());
    m_etaSec = -1.0;
    // Живые кадры больше не нужны: дальше показываем только готовые срезы
    // (или оставляем последний кадр, если расчёт отменён).
    {
        std::lock_guard<std::mutex> lock(m_liveMutex);
        m_liveIncoming.reset();
    }

    if (!result.ok && result.slices.empty()) {
        // Остановили расчёт без готовых срезов, но последний живой кадр
        // остался на карте. Он должен оставаться доступным: одна строка в
        // списке «Срез», профили по этому сечению и переключение величины /
        // оси. Иначе список пуст, пункты меню профилей заблокированы, и
        // показанный кадр нельзя ни осмотреть, ни профилировать.
        const bool keepPreview = result.canceled && m_previewSlice && !m_sliceData.isEmpty();
        if (keepPreview) {
            const int decimals = sliceLabelDecimals(std::vector<double>{m_previewSlice->x});
            const QString label =
                sliceLabel(m_previewSlice->x, decimals) + QStringLiteral(" · кадр");
            QStringList labels;
            labels << label;
            if (m_sliceLabels != labels) {
                m_sliceLabels = labels;
                emit sliceLabelsChanged();
            }
            if (m_sliceIndex != 0) {
                m_sliceIndex = 0;
                emit sliceIndexChanged();
            }
            if (!m_sliceData.value(QStringLiteral("preview")).toBool()) {
                m_sliceData.insert(QStringLiteral("preview"), true);
                emit sliceDataChanged();
            }
        } else {
            // Готовых срезов и пригодного кадра нет: запланированные подписи
            // тоже убираем, иначе список предлагал бы срезы, которых не будет.
            if (!m_sliceLabels.isEmpty()) {
                m_sliceLabels.clear();
                emit sliceLabelsChanged();
                emit sliceIndexChanged();
            }
            if (!result.canceled) {
                // Расчёт разошёлся или упал: последний живой кадр — не решение,
                // его нельзя оставлять на карте как результат.
                m_previewSlice.reset();
                m_sliceData.clear();
                m_sliceExact.clear();
                m_sliceTerrain.clear();
                m_sliceObjects.clear();
                ++m_sliceRevision;
                m_summary.clear();
                m_summaryDetail.clear();
                if (!m_warningText.isEmpty()) {
                    m_warningText.clear();
                    emit warningTextChanged();
                }
                emit sliceDataChanged();
                emit sliceRevisionChanged();
                emit summaryChanged();
                emit summaryDetailChanged();
            }
        }
        setStatus(result.canceled ? QStringLiteral("Отменено") : QStringLiteral("Ошибка"));
        // Отмена — не ошибка: статус уже говорит «Отменено», а красный текст
        // ошибки путал бы её с настоящим сбоем расчёта.
        setErrorText(result.canceled ? QString() : QString::fromStdString(result.error));
        {
            std::ostringstream os;
            os << "Расчёт завершён без срезов: статус=" << m_status.toStdString()
               << ", отменён=" << (result.canceled ? 1 : 0);
            if (!m_errorText.isEmpty())
                os << "; ошибка: " << m_errorText.toStdString();
            pwe::logging::write(result.canceled ? "INFO" : "WARN", os.str());
        }
        setRunning(false);
        return;
    }

    m_slices = std::move(result.slices);
    m_sliceObjects.clear();
    m_sliceObjects.reserve(m_slices.size());
    for (const pwe::FieldSlice& slice : m_slices)
        m_sliceObjects.push_back(buildSliceObjectContours(slice, m_config));
    m_sliceIndex = 0;
    // Готовые срезы заменили живой кадр: профили должны строиться по ним, а
    // не по последнему предварительному кадру (он остаётся только при
    // остановке без срезов, см. ветку выше).
    if (!m_slices.empty())
        m_previewSlice.reset();

    // Фактические параметры PML последнего расчёта: при автонастройке —
    // подобранные, иначе заданные вручную. Строка показывается в панели
    // «Почва и PML» и используется предупреждением о широкоугольной коррекции.
    m_pmlWidthUsed = result.pml.width;
    // Оценка настроек этого прогона: по ней видно, не слаб ли PML, с которым
    // реально считали, и нужны ли были опции. Считается по тем же формулам,
    // что и подсказка до запуска (см. advise).
    m_advice = pwe::adviseSolver(m_config);
    m_runHintsValid = true;
    {
        QString pmlText;
        if (result.pml.width <= 0) {
            pmlText = QStringLiteral("PML отключён");
        } else if (result.pml.enabled) {
            pmlText = QStringLiteral("Авто PML: %1 узлов, сила %2, расчётный угол %3°")
                          .arg(result.pml.width)
                          .arg(numfmt::number(result.pml.strength, 1))
                          .arg(numfmt::number(result.pml.designAngleDeg, 0));
        } else {
            pmlText = QStringLiteral("PML: %1 узлов, сила %2")
                          .arg(result.pml.width)
                          .arg(numfmt::number(result.pml.strength, 1));
        }
        if (result.pml.width > 0) {
            pmlText += QStringLiteral(", подавление ≈ %1 дБ")
                           .arg(numfmt::number(-m_advice.pmlSuppressionDb, 0));
        }
        if (m_pmlUsedText != pmlText) {
            m_pmlUsedText = pmlText;
            emit pmlUsedTextChanged();
        }
    }

    // Калибровка оценки времени для авто-сетки: сколько реально стоит одна
    // итерация SOR на ячейку на этом ПК. Берём только состоявшийся расчёт:
    // у отменённого или разошедшегося время включает повторы и не показательно.
    {
        const double cells =
            static_cast<double>(m_config.grid.ny) * static_cast<double>(m_config.grid.nz);
        const double denom = static_cast<double>(result.steps) * cells * result.avgSorIterations;
        // Расчёты с объектами не годятся для замера стоимости итерации SOR:
        // внутри диэлектрика шаг идёт BiCGSTAB+MG на уточнённой сетке, и
        // result.steps/avgSorIterations смешивают сотни микрошагов MG с
        // обычными шагами. Если записать такой «темп» в калибровку, следующая
        // оценка для рельефа без объекта становится равна времени последнего
        // объекта (завышение в разы). Калибруемся по прогонам без объектов.
        const bool hasObjects = !pwe::enabledObjectConfigs(m_config).empty();
        if (result.ok && !hasObjects && denom > 0.0 && result.elapsedSec > 0.05 &&
            m_config.grid.dz > 0.0) {
            // Нормируем замер на известные надбавки опций (широкоугольная
            // коррекция, спектральный наклон): suggestGrid умножает на них
            // при каждой оценке, и без нормировки они учитывались бы дважды
            // и зависели бы от предыдущей конфигурации. Время кадров живой
            // карты вычитаем отдельно — оно не масштабируется стоимостью шага.
            const double optionFactor = (m_config.wideAngle ? kWideAngleTimeFactor : 1.0) *
                                        (m_config.spectralSlope ? kSpectralSlopeTimeFactor : 1.0);
            const double nonLiveSec = std::max(0.0, result.elapsedSec - result.liveSec);
            const double rate = nonLiveSec / (denom * optionFactor);
            const double liveRate =
                (result.liveFrames > 0 && result.liveSec > 0.0)
                    ? result.liveSec / (static_cast<double>(result.liveFrames) * cells)
                    : 0.0;
            // Сглаживаем только замеры на сетке того же масштаба: у 256² и
            // 512² стоимость итерации различается из-за кэша, и смешивать
            // их нельзя. При смене масштаба начинаем заново.
            const double cellRatio = (m_calibCells > 0.0) ? cells / m_calibCells : 0.0;
            const bool sameScale = cellRatio >= 0.5 && cellRatio <= 2.0;
            m_calibSecPerCellIter = (m_calibSecPerCellIter > 0.0 && sameScale)
                                        ? 0.7 * m_calibSecPerCellIter + 0.3 * rate
                                        : rate;
            if (liveRate > 0.0) {
                m_calibLiveSecPerCellFrame = (m_calibLiveSecPerCellFrame > 0.0 && sameScale)
                                                 ? 0.7 * m_calibLiveSecPerCellFrame + 0.3 * liveRate
                                                 : liveRate;
            }
            m_calibThreads = std::clamp(std::max(1, result.threads), 1, kEffectiveThreadCap);
            m_calibSorIter = result.avgSorIterations;
            m_calibDxOverDz = m_config.dx / m_config.grid.dz;
            m_calibCells = cells;
        }
    }

    std::vector<double> sliceXs;
    sliceXs.reserve(m_slices.size());
    for (const pwe::FieldSlice& slice : m_slices)
        sliceXs.push_back(slice.x);
    m_sliceLabels = sliceLabelsForValues(sliceXs);

    m_runInfo = QStringLiteral("λ = %1 м · %2 шагов · SOR %3 итер./шаг · %4 с · потоков: %5")
                    .arg(numfmt::number(result.wavelength, 3))
                    .arg(result.steps)
                    .arg(numfmt::number(result.avgSorIterations, 1))
                    .arg(numfmt::number(result.elapsedSec, 2))
                    .arg(result.threads);

    // Если шаг по X пришлось дробить или уменьшать целиком (крутой наклон
    // рельефа вдоль трассы), это видно в сведениях о расчёте: иначе
    // уменьшенный шаг выглядит как самовольная правка, а «шагов» становится
    // больше, чем следует из xMax/dx.
    QStringList dxNotes;
    if (result.effectiveDx + 1.0e-12 < m_config.dx) {
        dxNotes << QStringLiteral("номинальный шаг по X уменьшен до %1 м")
                       .arg(numfmt::number(result.effectiveDx, 2));
    }
    if (result.refinedSteps > 0) {
        dxNotes << QStringLiteral("шаг по X дроблён до %1 м (дроблений: %2)")
                       .arg(numfmt::number(result.minDx, 3))
                       .arg(result.refinedSteps);
    }
    if (!dxNotes.isEmpty())
        m_runInfo += QStringLiteral(" · ") + dxNotes.join(QStringLiteral(", "));

    if (m_config.earthRadiusFactor > 0.0) {
        const double reffKm = m_config.earthRadiusFactor * pwe::kEarthRadius / 1000.0;
        m_runInfo += QStringLiteral(" · рефракция: R_eff = %1 R⊕ (%2 км), "
                                    "M₀ = %3 M-ед., dM/dz = %4 M-ед./км")
                         .arg(numfmt::number(m_config.earthRadiusFactor, 2))
                         .arg(numfmt::number(reffKm, 0))
                         .arg(numfmt::number(m_config.refractivityM0, 0))
                         .arg(numfmt::number(1.0e6 / reffKm, 0));
    }

    if (m_config.wideAngle)
        m_runInfo += QStringLiteral(" · широкоугольная коррекция (split-step, до ~45°)");

    if (m_config.spectralSlope)
        m_runInfo += QStringLiteral(" · точный наклон рельефа (спектральный сдвиг)");

    if (!m_liveMap)
        m_runInfo += QStringLiteral(" · без анимации расчёта");

    if (result.pml.enabled) {
        m_runInfo += QStringLiteral(" · PML авто: %1 узлов, сила %2, θ = %3°")
                         .arg(result.pml.width)
                         .arg(numfmt::number(result.pml.strength, 1))
                         .arg(numfmt::number(result.pml.designAngleDeg, 0));
    }

    if (m_config.terrain.kind == pwe::TerrainKind::HeightFile && m_config.terrain.heightField) {
        const pwe::HeightField& f = *m_config.terrain.heightField;
        m_runInfo += QStringLiteral(" · рельеф из файла «%1» (%2): %3 × %4, h = %5…%6 м")
                         .arg(m_terrainFileName, m_terrainFileFormat)
                         .arg(f.nx)
                         .arg(f.ny)
                         .arg(numfmt::number(f.minHeight, 2), numfmt::number(f.maxHeight, 2));
    }

    emit sliceLabelsChanged();
    emit sliceIndexChanged();
    emit runInfoChanged();

    if (!result.ok) {
        setStatus(result.canceled ? QStringLiteral("Отменено (частичный результат)")
                                  : QStringLiteral("Готово (частичный результат)"));
        // См. выше: отмена не должна выглядеть ошибкой.
        setErrorText(result.canceled ? QString() : QString::fromStdString(result.error));
    } else {
        QString status = QStringLiteral("Готово");
        if (result.refinedSteps > 0)
            status = QStringLiteral("Готово (шаг по X дроблён до %1 м)")
                         .arg(numfmt::number(result.minDx, 2));
        else if (result.effectiveDx + 1.0e-12 < m_config.dx)
            status = QStringLiteral("Готово (шаг по X уменьшен до %1 м)")
                         .arg(numfmt::number(result.effectiveDx, 2));
        setStatus(status);
        setErrorText(QString());
    }

    rebuildSlice();

    {
        std::ostringstream os;
        os << "Расчёт завершён: статус=" << m_status.toStdString() << ", ok=" << (result.ok ? 1 : 0)
           << ", срезов=" << m_slices.size();
        if (!m_runInfo.isEmpty())
            os << "; " << m_runInfo.toStdString();
        if (!m_errorText.isEmpty())
            os << "; ошибка: " << m_errorText.toStdString();
        pwe::logging::write(result.ok ? "INFO" : "WARN", os.str());
    }

    // Сигнал завершения отправляем последним, чтобы клиенты уже видели данные.
    setRunning(false);
}

void FieldBackend::rebuildSlice()
{
    if (m_slices.empty()) {
        // Пока идёт счёт (и на паузе, и после остановки с последним кадром)
        // готовых срезов ещё нет, но на карте есть живой кадр. При смене
        // величины или оси высоты его нужно пересобрать по тем же данным:
        // опорное поле в кадре уже есть, счёт заново не нужен.
        if (m_previewSlice && !m_sliceData.isEmpty()) {
            // Кадр остаётся живым и после остановки: по нему строятся
            // профили, а не по готовому срезу.
            rebuildSliceData(*m_previewSlice, true);
            return;
        }
        m_sliceData.clear();
        m_sliceExact.clear();
        m_sliceTerrain.clear();
        m_sliceObjects.clear();
        ++m_sliceRevision;
        m_summary.clear();
        m_summaryDetail.clear();
        if (!m_warningText.isEmpty()) {
            m_warningText.clear();
            emit warningTextChanged();
        }
        emit sliceDataChanged();
        emit sliceRevisionChanged();
        emit summaryChanged();
        emit summaryDetailChanged();
        return;
    }

    m_sliceIndex = std::clamp(m_sliceIndex, 0, static_cast<int>(m_slices.size()) - 1);
    rebuildSliceData(m_slices[m_sliceIndex], false);
}

void FieldBackend::onLiveSlice()
{
    std::shared_ptr<const pwe::FieldSlice> slice;
    {
        std::lock_guard<std::mutex> lock(m_liveMutex);
        slice = std::move(m_liveIncoming);
        // Флаг снимаем вместе с изъятием кадра, под тем же мьютексом: кадр,
        // пришедший во время сборки, снова поставит событие и не потеряется.
        m_liveQueued = false;
    }

    if (!slice || !m_running)
        return;
    // Последний показанный кадр запоминаем отдельно от очереди: на паузе
    // новых кадров нет, а профиль по видимому на карте сечению построить
    // нужно (см. profile).
    m_previewSlice = slice;
    rebuildSliceData(*slice, true);
}

void FieldBackend::rebuildSliceData(const pwe::FieldSlice& slice, bool preview)
{
    // Значения для текущего режима: поле уже посчитано, F получается
    // вычитанием опорного поля, потери — из поля и максимума опорного.
    // Пересчёт счёта не нужен.
    //
    // В статистику идут ТОЧНЫЕ значения (exactValue), а не обрезанные по
    // шкале: обрезка — свойство растра, и сводка не должна выдавать
    // «макс +40 дБ» там, где на самом деле +46.
    const size_t cellCount = slice.values.size();
    // Рельеф среза и нуль абсолютной высоты Z: по ним valueAt и профили
    // переводят абсолютную высоту в Z′ (и обратно), не разбирая QVariantList
    // на каждую точку.
    m_sliceTerrain = slice.terrain;
    m_groundDatum = m_terrainGlobalMin;
    // Буферы переиспользуются между кадрами живой карты: на 512² это
    // несколько мегабайт, которые иначе выделялись бы на каждый кадр.
    std::vector<float>& disp = m_dispScratch;
    disp.resize(cellCount);
    m_sliceExact.resize(cellCount);
    std::vector<double>& stats = m_statsScratch;
    stats.clear();
    stats.reserve(cellCount);
    // Положение минимума и максимума на срезе. Сводка показывает только
    // числа, а одиночный провал вдали от луча мышью не найти: без координат
    // минимум −85 дБ выглядит ошибкой, хотя это одна ячейка в слабом
    // интерференционном поле. Храним индексы вместе со статистикой.
    size_t iMin = 0;
    size_t iMax = 0;
    double bestMin = 0.0;
    double bestMax = 0.0;
    bool haveExtremes = false;
    for (size_t i = 0; i < cellCount; ++i) {
        const double exact = exactValue(slice, i);
        m_sliceExact[i] = exact;
        // Не определённое значение помечаем NaN: растр покажет там «нет
        // данных», а не самую низкую краску шкалы. Иначе область вне луча
        // не отличить от законных −70 дБ у нижней границы легенды.
        disp[i] = (exact > -1.0e29) ? static_cast<float>(displayFromExact(exact))
                                    : std::numeric_limits<float>::quiet_NaN();
        bool include = (exact > -119.0);
        if (m_config.mode == pwe::DisplayMode::LossDb && slice.hasReference) {
            // Ячейки, упёршиеся в потолок ослабления (120 дБ), — это
            // численный шум в глубокой тени; в статистику их не берём, как
            // и −120 дБ в режиме поля.
            if (slice.refMaxDb - slice.values[i] >= 120.0)
                include = false;
        }
        if (!include)
            continue;
        stats.push_back(exact);
        if (!haveExtremes) {
            bestMin = bestMax = exact;
            iMin = iMax = i;
            haveExtremes = true;
        } else {
            if (exact < bestMin) {
                bestMin = exact;
                iMin = i;
            }
            if (exact > bestMax) {
                bestMax = exact;
                iMax = i;
            }
        }
    }
    // Точные статистики среза. Храним локально, а не в FieldSlice: живой
    // кадр приходит как shared_ptr<const> и менять его нельзя.
    double dataMin = -120.0;
    double dataMax = 0.0;
    double dataMean = -120.0;
    double dataP01 = -120.0;
    double dataP99 = 0.0;
    // Края подписи-сводки — 0.1-й и 99.9-й процентили, а не абсолютные
    // экстремумы. Одиночная ячейка в интерференционном нуле иначе задаёт
    // весь «минимум» среза (в «Поле» — десятки дБ ниже луча) и выглядит
    // ошибкой: в 1D-профили она не попадает, а на карте сливается с нижней
    // краской шкалы. Абсолютные значения и их координаты остаются
    // в подсказке к сводке.
    double dataP001 = -120.0;
    double dataP999 = 0.0;
    if (!stats.empty()) {
        const auto [mn, mx] = std::minmax_element(stats.begin(), stats.end());
        dataMin = *mn;
        dataMax = *mx;
        double sum = 0.0;
        for (double v : stats)
            sum += v;
        dataMean = sum / static_cast<double>(stats.size());
        dataP01 = percentileOf(stats, 0.01);
        dataP99 = percentileOf(stats, 0.99);
        dataP001 = percentileOf(stats, 0.001);
        dataP999 = percentileOf(stats, 0.999);
    }

    // Координаты экстремумов на срезе. Ячейка i отвечает Y = yMin + j·dy,
    // Z′ = zMin + m·dz, где i = j·nz + m (тот же порядок, что у valueAt и
    // профилей).
    double minAtY = 0.0;
    double minAtZ = 0.0;
    double maxAtY = 0.0;
    double maxAtZ = 0.0;
    if (haveExtremes && slice.nz > 0) {
        const size_t nz = static_cast<size_t>(slice.nz);
        minAtY = slice.yMin + static_cast<double>(iMin / nz) * slice.dy;
        minAtZ = slice.zMin + static_cast<double>(iMin % nz) * slice.dz;
        maxAtY = slice.yMin + static_cast<double>(iMax / nz) * slice.dy;
        maxAtZ = slice.zMin + static_cast<double>(iMax % nz) * slice.dz;
    }

    double lo = m_rangeMin;
    double hi = m_rangeMax;

    if (m_autoRange) {
        // Диапазон кадра — его собственные 1-й и 99-й процентили, по тому же
        // правилу, что и у готового среза. Раньше кадры накапливали общий
        // диапазон, и первые метры (яркое поле у источника и численный ноль
        // вне луча) растягивали шкалу на все 120 дБ: к концу трассы анимация
        // показывала блёклую карту, а готовый срез с тем же полем — контрастную.
        // Теперь последний кадр и готовый срез на той же дальности совпадают.
        lo = dataP01;
        hi = dataP99;

        // Множитель ослабления в пассивной среде не может существенно
        // превышать 0 дБ: +6 дБ — двухлучевое сложение. Положительные
        // выбросы выше — артефакт нормировки вдали от луча, где опорное поле
        // слабое. Но пока максимум среза лежит в физических пределах, шкала
        // обязана его вмещать: иначе профиль показывал бы +6 дБ, а легенда
        // обрывалась бы на +5. Процентили при этом по-прежнему отсекают
        // одиночные выбросы (99% ячеек), а сами значения выше +6 дБ остаются
        // за шкалой — их видно в сводке и можно открыть ручным диапазоном.
        if (m_config.mode == pwe::DisplayMode::AttenuationDb)
            hi = std::max(hi, std::min(dataMax, 6.0));

        if (!(hi > lo)) {
            const double center = 0.5 * (lo + hi);
            lo = center - 1.0;
            hi = center + 1.0;
        }
        lo = std::floor(lo / 5.0) * 5.0;
        hi = std::ceil(hi / 5.0) * 5.0;
        if (!(hi > lo))
            hi = lo + 5.0;

        if (std::abs(lo - m_rangeMin) > 1.0e-9 || std::abs(hi - m_rangeMax) > 1.0e-9) {
            m_rangeMin = lo;
            m_rangeMax = hi;
            emit rangeChanged();
        }
    }

    const QImage image = buildImage(slice, disp, lo, hi);

    QVariantList terrain;
    terrain.reserve(static_cast<int>(slice.terrain.size()));
    double terrainMin = slice.terrain.empty() ? 0.0 : slice.terrain.front();
    double terrainMax = terrainMin;
    for (double h : slice.terrain) {
        terrain << h;
        terrainMin = std::min(terrainMin, h);
        terrainMax = std::max(terrainMax, h);
    }

    const bool attenuation = (m_config.mode == pwe::DisplayMode::AttenuationDb);
    const bool loss = (m_config.mode == pwe::DisplayMode::LossDb);

    QVariantMap map;
    map.insert(QStringLiteral("image"), image);
    map.insert(QStringLiteral("x"), slice.x);
    map.insert(QStringLiteral("ny"), slice.ny);
    map.insert(QStringLiteral("nz"), slice.nz);
    map.insert(QStringLiteral("dy"), slice.dy);
    map.insert(QStringLiteral("dz"), slice.dz);
    map.insert(QStringLiteral("yMin"), slice.yMin);
    map.insert(QStringLiteral("yMax"), slice.yMax);
    map.insert(QStringLiteral("zMin"), slice.zMin);
    map.insert(QStringLiteral("zMax"), slice.zMax);
    // Вертикальная координата карты. В режиме Z карта сдвигает каждый столбец
    // вверх на h(y) − zDatum и рисует рельеф внизу поля; нуль Z — минимум
    // рельефа всей поверхности, он общий для всех срезов.
    map.insert(QStringLiteral("zAbsolute"), m_zAbsolute);
    map.insert(QStringLiteral("zDatum"), m_groundDatum);
    map.insert(QStringLiteral("minDb"), lo);
    map.insert(QStringLiteral("maxDb"), hi);
    map.insert(QStringLiteral("dataMin"), dataMin);
    map.insert(QStringLiteral("dataMax"), dataMax);
    map.insert(QStringLiteral("dataMean"), dataMean);
    // Края сводки: 0.1-й и 99.9-й процентили. Абсолютные экстремумы —
    // по-прежнему dataMin/dataMax (подсказка и кольца на карте).
    map.insert(QStringLiteral("dataP001"), dataP001);
    map.insert(QStringLiteral("dataP999"), dataP999);
    // Где стоят абсолютные экстремумы: по этим координатам подпись под
    // курсором показывает те же числа, что в подсказке к сводке.
    map.insert(QStringLiteral("minAtY"), minAtY);
    map.insert(QStringLiteral("minAtZ"), minAtZ);
    map.insert(QStringLiteral("maxAtY"), maxAtY);
    map.insert(QStringLiteral("maxAtZ"), maxAtZ);
    map.insert(QStringLiteral("terrain"), terrain);
    map.insert(QStringLiteral("terrainMin"), terrainMin);
    map.insert(QStringLiteral("terrainMax"), terrainMax);
    // Шкала полосы рельефа — по всей 2D-поверхности, а не по срезу.
    map.insert(QStringLiteral("terrainGlobalMin"), m_terrainGlobalMin);
    map.insert(QStringLiteral("terrainGlobalMax"), m_terrainGlobalMax);
    // Контуры объектов в плоскости этого среза (Y, Z′). Для живого кадра
    // считаем на месте; для готового среза берём заранее посчитанный список,
    // чтобы переключение срезов и оси Z не обходило геометрию заново.
    QVariantList sliceObjects;
    if (!preview && m_sliceObjects.size() == m_slices.size())
        sliceObjects = m_sliceObjects[static_cast<size_t>(
            std::clamp(m_sliceIndex, 0, static_cast<int>(m_sliceObjects.size()) - 1))];
    else
        sliceObjects = buildSliceObjectContours(slice, m_config);
    map.insert(QStringLiteral("objects"), sliceObjects);
    map.insert(QStringLiteral("antennaHeight"), m_config.antenna.height);
    // Физическая высота источника (h под антенной + h_a). Карта переводит
    // её в Z′ текущего среза: z′ = sourceZ − h(x, 0). Без этого линия
    // антенны стоит на постоянном Z′, хотя рельеф под ней меняется вдоль X.
    map.insert(QStringLiteral("sourceZ"), m_sourceTerrainH + m_config.antenna.height);
    map.insert(QStringLiteral("attenuation"), attenuation);
    map.insert(QStringLiteral("loss"), loss);
    map.insert(QStringLiteral("unit"), QStringLiteral("дБ"));
    // Короткое имя величины для подписи легенды прямо на карте. Полное
    // название (`title`) слишком длинное для узкой полосы справа от поля.
    map.insert(QStringLiteral("modeTitle"), attenuation ? QStringLiteral("F, дБ")
                                            : loss      ? QStringLiteral("Потери, дБ")
                                                        : QStringLiteral("Поле, дБ"));
    // Порог, ниже которого опорное поле считается шумом. Легенда пишет его
    // в пояснении к серому фону, поэтому он должен приезжать вместе со
    // срезом, а не быть зашит числом в рисовании.
    map.insert(QStringLiteral("dynamicRangeDb"), m_dynamicRangeDb);
    map.insert(QStringLiteral("title"), attenuation ? QStringLiteral("Множитель ослабления")
                                        : loss ? QStringLiteral("Потери")
                                               : QStringLiteral("Приведённое поле"));
    // Живая карта: карта рисует пометку «идёт расчёт» и не путается с
    // готовым срезом.
    map.insert(QStringLiteral("preview"), preview);

    m_sliceData = map;
    // Данные под курсором могли смениться (новый кадр живой карты или другой
    // срез): подпись величины должна пересчитаться.
    ++m_sliceRevision;

    // Типичный размах среза, а не абсолютные экстремумы: одна ячейка в нуле
    // иначе задаёт весь «минимум» и выглядит ошибкой. Префикс «0.1/99.9%»
    // объясняет, что это за края, прямо в подписи: раньше это писалось только
    // во всплывающей подсказке, а она закрывала точку на карте.
    m_summary = QStringLiteral("0.1/99.9%: %1…%2 дБ · ср. %3")
                    .arg(numfmt::number(dataP001, 1), numfmt::number(dataP999, 1),
                         numfmt::number(dataMean, 1));

    // Две строки для нижней панели, пока курсор на сводке: координаты
    // абсолютных экстремумов. Без них одиночный провал у верхней кромки
    // выглядит как ошибка: в 1D-профилях он не встречается, а на карте
    // сливается с нижней краской шкалы. Раньше это была всплывающая
    // подсказка, но она закрывала как раз точку минимума; теперь текст стоит
    // в панели под картой, а на самой карте остаются только кольца.
    //
    // Координату по высоте называем так же, как её называет карта: в режиме
    // Z′ — высотой над рельефом, в режиме Z — абсолютной высотой. Верх
    // Z-карты подрезан по минимуму рельефа, поэтому экстремум у самой верхней
    // кромки Z′ = zMax может оказаться выше видимой высоты — об этом честно
    // пишем: иначе координату нельзя было бы найти на карте.
    const QString coordName = m_zAbsolute ? QStringLiteral("Z") : QStringLiteral("Z′");
    auto axisZAt = [&](size_t index) -> double {
        if (!m_zAbsolute || slice.nz <= 0)
            return 0.0;
        const size_t column = index / static_cast<size_t>(slice.nz);
        if (column >= slice.terrain.size())
            return 0.0;
        return slice.terrain[column] - m_groundDatum;
    };
    auto extremeLine = [&](const QString& name, double value, double y, double zPrime,
                           size_t index) {
        const double zAxis = zPrime + axisZAt(index);
        QString line = QStringLiteral("%1 %2 дБ: Y = %3 м, %4 = %5 м")
                           .arg(name, numfmt::number(value, 1), numfmt::number(y, 1), coordName,
                                numfmt::number(zAxis, 1));
        if (m_zAbsolute && (zAxis > slice.zMax + 1.0e-6 || zAxis < slice.zMin - 1.0e-6))
            line += QStringLiteral(" (вне видимой высоты: верх карты подрезан)");
        return line;
    };
    m_summaryDetail = haveExtremes
                          ? extremeLine(QStringLiteral("мин"), dataMin, minAtY, minAtZ, iMin) +
                                QStringLiteral("\n") +
                                extremeLine(QStringLiteral("макс"), dataMax, maxAtY, maxAtZ, iMax)
                          : QString();

    // Поле выше максимума свободного: это может быть и физическая
    // фокусировка рельефом (каустика, многолучевая интерференция), и потеря
    // устойчивости схемы. Отличить помогает сходимость по сетке.
    // Предупреждение не зависит от режима отображения: превышение — свойство
    // самого поля, а не выбранной шкалы.
    //
    // На промежуточных кадрах предупреждение не показываем: поле ещё не
    // дошло до дальних участков, и всплывающая на секунду плашка только
    // отвлекает. Итоговый срез проверит всё как обычно.
    QString warning;
    if (!preview && slice.fieldExcessDb > 6.0 && slice.fieldExcessDb < 1.0e299) {
        warning = QStringLiteral("Поле выше максимума свободного на %1 дБ. "
                                 "Проверьте сходимость по сетке: фокусировка рельефом "
                                 "допустима, а рост превышения при уменьшении шага — "
                                 "признак ошибки.")
                      .arg(numfmt::signedNumber(slice.fieldExcessDb, 0));
    }
    // Заданный вручную (или подобранный на грубой сетке) слой слабее 20 дБ:
    // отражения от границ уже сопоставимы с дальними лепестками поля. Это
    // оценка по параметрам прогона, а не по карте: она не зависит от того,
    // на какой срез сейчас смотрит пользователь.
    if (!preview && m_runHintsValid && m_advice.pmlWeak) {
        const QString pmlNote =
            (m_advice.pmlWidth <= 0)
                ? QStringLiteral("PML отключён: на границах области будут отражения. "
                                 "Задайте 16 узлов или включите автонастройку.")
                : QStringLiteral(
                      "PML слаб: %1 узлов, сила %2 дают подавление ≈ %3 дБ на угле %4° — "
                      "на карте возможны отражения от границ. %5")
                      .arg(m_advice.pmlWidth)
                      .arg(numfmt::number(m_advice.pmlStrength, 1))
                      .arg(numfmt::number(-m_advice.pmlSuppressionDb, 0))
                      .arg(numfmt::number(m_advice.pmlAngleDeg, 0))
                      .arg(m_advice.pmlAuto
                               ? QStringLiteral("Увеличьте ширину слоя или размер области.")
                               : QStringLiteral(
                                     "Включите автонастройку PML или увеличьте ширину/силу."));
        warning = warning.isEmpty() ? pmlNote : warning + QStringLiteral("\n") + pmlNote;
    }
    if (m_warningText != warning) {
        m_warningText = warning;
        emit warningTextChanged();
    }

    emit sliceDataChanged();
    emit summaryChanged();
    emit summaryDetailChanged();
    emit sliceRevisionChanged();
    emit valueNameChanged();
}

QImage FieldBackend::buildImage(const pwe::FieldSlice& slice, const std::vector<float>& disp,
                                double lo, double hi) const
{
    // Новый QImage на каждый кадр — осознанно. QML (sliceData) и FieldMapItem
    // держат предыдущий кадр до перерисовки, поэтому запись в общий буфер
    // дала бы рваную картинку или гонку с потоком отрисовки. Выделение
    // ~1 МБ на кадр заметно дешевле такой рассинхронизации.
    QImage image(slice.ny, slice.nz, QImage::Format_ARGB32);
    if (slice.ny <= 0 || slice.nz <= 0 ||
        disp.size() != static_cast<size_t>(slice.ny) * static_cast<size_t>(slice.nz))
        return image;

    const double range = hi - lo;
    const double invRange = (std::isfinite(range) && range > 0.0) ? 1.0 / range : 0.0;

    for (int row = 0; row < slice.nz; ++row) {
        const int m = slice.nz - 1 - row;
        QRgb* line = reinterpret_cast<QRgb*>(image.scanLine(row));
        for (int j = 0; j < slice.ny; ++j) {
            const double value = disp[static_cast<size_t>(j) * slice.nz + m];
            // NaN — величина не определена (опорное поле ушло в шум).
            // Оставляем пиксель прозрачным: карта покажет там нейтральный
            // фон, и его не спутать с нижней краской шкалы.
            line[j] = std::isfinite(value) ? colormap::turboRgb((value - lo) * invRange)
                                           : qRgba(0, 0, 0, 0);
        }
    }

    return image;
}

double FieldBackend::exactValue(const pwe::FieldSlice& slice, size_t index) const
{
    const double field = slice.values[index];

    if (m_config.mode == pwe::DisplayMode::FieldDb)
        return field; // 0 дБ — пик апертуры в плоскости источника x0

    // Кадр живой карты мог быть построен без опорного поля (режим «Поле»):
    // в режимах, где опорное поле нужно, такой кадр показываем как «нет
    // данных», а не подставляем неверные числа.
    if (!slice.hasReference)
        return kNoValue;

    if (m_config.mode == pwe::DisplayMode::LossDb) {
        // Потери = потери свободного пространства + ослабление поля
        // относительно максимума свободного поля на этом срезе:
        //   L = 20·lg(4πx/λ) + (refMaxDb − field).
        // Локальное опорное поле здесь не нужно, поэтому в нулях ДН нет
        // деления на почти нуль и нет искусственных выбросов.
        const double lambda = pwe::kSpeedOfLight / std::max(m_config.frequencyHz, 1.0);
        const double x = std::max(slice.x, 1.0e-6);
        const double fspl = 20.0 * std::log10(4.0 * pwe::kPi * x / lambda);
        // Ослабление относительно свободного поля ограничиваем 120 дБ:
        // ниже этого уровня поле уже численный шум, и абсолютные потери
        // перестают быть осмысленными. Такие ячейки помечаем как «нет данных»,
        // чтобы они были прозрачными, как в остальных режимах.
        if (slice.refMaxDb - field >= 120.0)
            return kNoValue;
        const double atten = slice.refMaxDb - field;
        return fspl + atten;
    }

    // F = поле − опорное. Величина осмысленна, пока опорное поле не
    // провалилось в шум: в нулях ДН |u_free| → 0, и отношение двух малых
    // чисел — уже не множитель ослабления. Порог задаётся динамическим
    // диапазоном опорного поля, а не «магическими» −40 дБ в решателе.
    if (index >= slice.refDb.size())
        return kNoValue;
    const double ref = slice.refDb[index];
    if (!(ref > -1.0e29))
        return kNoValue;
    if (ref < slice.refMaxDb - m_dynamicRangeDb)
        return kNoValue;
    return field - ref;
}

double FieldBackend::displayFromExact(double value) const
{
    if (!(value > -1.0e29))
        return -120.0;

    // Обрезка нужна только растру: цветовая шкала всё равно нормирует по
    // [lo, hi], а числа в сводке и профиле берутся из exactValue.
    return (m_config.mode == pwe::DisplayMode::LossDb) ? std::clamp(value, -120.0, 300.0)
                                                       : std::clamp(value, -120.0, 40.0);
}

namespace {

// Величина на срезе: ключ — параметр QML и сеанса, подпись — пункт списка.
// Порядок строк — порядок пунктов. Таблица используется и разбором
// setDisplayMode, и свойством displayModes для QML: интерфейс не может
// предложить режим, которого backend не знает, и наоборот.
struct DisplayModeInfo {
    pwe::DisplayMode mode;
    const char* key;
    const char* title;
};

constexpr std::array<DisplayModeInfo, 3> kDisplayModes{{
    {pwe::DisplayMode::AttenuationDb, "attenuation", "Множитель F, дБ"},
    {pwe::DisplayMode::FieldDb, "field", "Поле, дБ"},
    {pwe::DisplayMode::LossDb, "loss", "Потери, дБ"},
}};

pwe::DisplayMode displayModeFromKey(const QString& key)
{
    for (const DisplayModeInfo& info : kDisplayModes) {
        if (key == QLatin1String(info.key))
            return info.mode;
    }
    return pwe::DisplayMode::AttenuationDb;
}

} // namespace

QVariantList FieldBackend::terrainKinds() const
{
    return terrainparams::asVariantList();
}

QVariantList FieldBackend::displayModes() const
{
    QVariantList list;
    list.reserve(static_cast<qsizetype>(kDisplayModes.size()));
    for (const DisplayModeInfo& info : kDisplayModes) {
        list.append(QVariantMap{
            {QStringLiteral("key"), QString::fromLatin1(info.key)},
            {QStringLiteral("title"), QString::fromUtf8(info.title)},
        });
    }
    return list;
}

void FieldBackend::setDisplayMode(const QString& mode)
{
    const pwe::DisplayMode m = displayModeFromKey(mode);
    if (m == m_config.mode)
        return;
    m_config.mode = m;
    // Пересобираем как готовый срез, так и живой кадр (во время счёта и на
    // паузе): значения для нового режима берутся из уже посчитанных данных.
    if (!m_slices.empty() || (m_previewSlice && !m_sliceData.isEmpty()))
        rebuildSlice();
    else
        emit valueNameChanged();
}

void FieldBackend::setZAbsolute(bool on)
{
    if (m_zAbsolute == on)
        return;
    m_zAbsolute = on;
    emit zAbsoluteChanged();
    // Сводка называет координаты экстремумов выбранной осью (Z′ или Z),
    // поэтому её нужно пересобрать даже без нового среза. Заодно обновятся
    // признак режима в sliceData и данные для карты — в том числе для живого
    // кадра на ходу или на паузе.
    if (!m_slices.empty() || (m_previewSlice && !m_sliceData.isEmpty()))
        rebuildSlice();
}

// ---------------------------------------------------------------------------
// Сеанс: сохранение и загрузка входных параметров и настроек вида.
//
// Файл — обычный JSON, его можно прочитать и проверить вручную. Само поле не
// сохраняется: срезы весят десятки мегабайт, а результат всё равно зависит от
// версии решателя. При открытии сеанса расчёт запускается заново — файл
// остаётся компактным и переносимым между версиями программы.
// ---------------------------------------------------------------------------
QVariantMap FieldBackend::checkSaveTarget(const QString& path, const QString& suffix) const
{
    QVariantMap out;
    const QString target = withDefaultSuffix(path, suffix);
    out.insert(QStringLiteral("ok"), !target.isEmpty());
    out.insert(QStringLiteral("path"), target);
    out.insert(QStringLiteral("exists"), !target.isEmpty() && QFileInfo::exists(target));
    // Имя изменилось по сравнению с введённым: нативный диалог проверял
    // перезапись для другого файла, поэтому интерфейс должен спросить сам.
    out.insert(QStringLiteral("addedSuffix"), target != path.trimmed());
    return out;
}

QVariantMap FieldBackend::saveSession(const QString& path, const QVariantMap& session)
{
    QVariantMap out;
    const QString target = withDefaultSuffix(path, QStringLiteral("pwe.json"));
    if (target.isEmpty()) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("не указан файл"));
        return out;
    }

    QJsonObject root = QJsonObject::fromVariantMap(session);
    // Служебные поля дописываем сами: по ним читатель отличает сеанс от
    // любого другого JSON и понимает, насколько формат ему знаком.
    root.insert(QStringLiteral("type"), QStringLiteral("pwe-session"));
    root.insert(QStringLiteral("version"), kSessionVersion);

    QSaveFile file(target);
    if (!file.open(QIODevice::WriteOnly | QIODevice::Truncate)) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), file.errorString());
        return out;
    }

    const QByteArray data = QJsonDocument(root).toJson(QJsonDocument::Indented);
    if (file.write(data) != data.size() || !file.commit()) {
        out.insert(QStringLiteral("ok"), false);
        const QString reason = file.errorString();
        out.insert(QStringLiteral("error"),
                   reason.isEmpty() ? QStringLiteral("не удалось записать файл") : reason);
        return out;
    }

    out.insert(QStringLiteral("ok"), true);
    out.insert(QStringLiteral("path"), target);
    return out;
}

QVariantMap FieldBackend::loadSession(const QString& path) const
{
    QVariantMap out;

    constexpr qint64 kMaxSessionBytes = 64 * 1024 * 1024;
    QFile file(path.trimmed());
    if (!file.open(QIODevice::ReadOnly)) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), file.errorString());
        return out;
    }
    if (file.size() > kMaxSessionBytes) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"),
                   QStringLiteral("файл сеанса больше 64 МБ — слишком большой"));
        return out;
    }
    const QByteArray sessionData = file.read(kMaxSessionBytes + 1);
    if (sessionData.size() > kMaxSessionBytes) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"),
                   QStringLiteral("файл сеанса больше 64 МБ — слишком большой"));
        return out;
    }

    QJsonParseError parseError{};
    const QJsonDocument doc = QJsonDocument::fromJson(sessionData, &parseError);
    if (parseError.error != QJsonParseError::NoError) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("файл повреждён: %1 (смещение %2)")
                                                .arg(parseError.errorString())
                                                .arg(parseError.offset));
        return out;
    }
    if (!doc.isObject()) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("ожидался объект JSON"));
        return out;
    }

    const QJsonObject root = doc.object();
    if (root.value(QStringLiteral("type")).toString() != QStringLiteral("pwe-session")) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("это не файл сеанса PWE Field"));
        return out;
    }

    const int version = root.value(QStringLiteral("version")).toInt(0);
    if (version < 1 || version > kSessionVersion) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"),
                   QStringLiteral("версия файла %1 не поддерживается (программа "
                                  "понимает до %2)")
                       .arg(version)
                       .arg(kSessionVersion));
        return out;
    }

    if (root.value(QStringLiteral("params")).toObject().isEmpty()) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("в файле нет параметров расчёта"));
        return out;
    }

    out.insert(QStringLiteral("ok"), true);
    out.insert(QStringLiteral("session"), root.toVariantMap());
    return out;
}

// ---------------------------------------------------------------------------
// Поле: самодостаточный двоичный файл со всеми посчитанными срезами.
//
// Заголовок — компактный JSON (размеры, оси, единицы, частота, настройки
// вида). В обычном файле (*.pwefield, версия 1) за ним подряд идут массивы
// double: поле, опорное поле и рельеф каждого среза (формат сохранён для
// совместимости; в памяти поле уже float). В сжатом файле (*.pwefieldz,
// версия 3) каждый массив лежит отдельным блоком fieldcodec: упорядоченные
// ключи IEEE-754, пространственное предсказание, зигзаг, байтовые плоскости
// и zlib; поле и опорное поле хранятся как float, рельеф — как double.
// Старые сжатые файлы версии 2 (с полем double) тоже читаются. Оба формата
// открываются без решателя и дают одинаковые срезы; выбор формата при
// сохранении — только удобство размера и скорости записи/чтения.
// ---------------------------------------------------------------------------
QVariantMap FieldBackend::saveField(const QString& path)
{
    return saveFieldImpl(path, false);
}

QVariantMap FieldBackend::saveFieldCompressed(const QString& path)
{
    return saveFieldImpl(path, true);
}

// Формат единой кнопки «Сохранить поле…»: *.pwefield — обычный (v1),
// *.pwefieldz — сжатый без потерь (v3). Имя без расширения (и любое
// нераспознанное расширение) сохраняется сжатым — он меньше и читается той же
// кнопкой «Открыть поле…»; при отсутствии расширения дописывается .pwefieldz.
static bool fieldCompressedForPath(const QString& path)
{
    return QFileInfo(path.trimmed())
               .suffix()
               .compare(QStringLiteral("pwefield"), Qt::CaseInsensitive) != 0;
}

QVariantMap FieldBackend::fieldSaveTarget(const QString& path) const
{
    const bool compressed = fieldCompressedForPath(path);
    const QString suffix = compressed ? QStringLiteral("pwefieldz") : QStringLiteral("pwefield");
    QVariantMap out = checkSaveTarget(path, suffix);
    out.insert(QStringLiteral("suffix"), suffix);
    out.insert(QStringLiteral("compressed"), compressed);
    return out;
}

QVariantMap FieldBackend::saveFieldByExtension(const QString& path)
{
    return saveFieldImpl(path, fieldCompressedForPath(path));
}

QVariantMap FieldBackend::startFieldSaveByExtension(const QString& path)
{
    QVariantMap out;
    if (m_fieldSaving) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("сохранение поля уже выполняется"));
        return out;
    }
    if (m_running) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("дождитесь окончания расчёта"));
        return out;
    }
    const bool compressed = fieldCompressedForPath(path);
    const QString target = withDefaultSuffix(path, compressed ? QStringLiteral("pwefieldz")
                                                              : QStringLiteral("pwefield"));
    if (target.isEmpty()) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("не указан файл"));
        return out;
    }
    if (m_slices.empty()) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("нет посчитанного поля"));
        return out;
    }
    // Контуры объектов нужны в заголовке файла; строим их здесь, в потоке
    // интерфейса, чтобы фоновый поток только читал готовые данные.
    if (m_sliceObjects.size() != m_slices.size()) {
        m_sliceObjects.clear();
        m_sliceObjects.reserve(m_slices.size());
        for (const pwe::FieldSlice& slice : m_slices)
            m_sliceObjects.push_back(buildSliceObjectContours(slice, m_config));
    }

    setFieldSaveProgress(0.0);
    setFieldSaveStatus(QStringLiteral("Подготовка данных…"));
    setFieldSaving(true);
    m_fieldSaveFuture = QtConcurrent::run([this, target, compressed]() {
        const QVariantMap res =
            saveFieldImpl(target, compressed, [this](double fraction, const QString& status) {
                QMetaObject::invokeMethod(
                    this,
                    [this, fraction, status]() {
                        if (!m_fieldSaving)
                            return;
                        setFieldSaveProgress(fraction);
                        setFieldSaveStatus(status);
                    },
                    Qt::QueuedConnection);
            });
        QMetaObject::invokeMethod(
            this,
            [this, res]() {
                setFieldSaveProgress(1.0);
                setFieldSaveStatus(QString());
                setFieldSaving(false);
                emit fieldSaveFinished(res);
            },
            Qt::QueuedConnection);
    });

    out.insert(QStringLiteral("ok"), true);
    out.insert(QStringLiteral("path"), target);
    out.insert(QStringLiteral("compressed"), compressed);
    out.insert(QStringLiteral("slices"), static_cast<int>(m_slices.size()));
    return out;
}

QVariantMap FieldBackend::saveFieldImpl(const QString& path, bool compressed,
                                        const std::function<void(double, const QString&)>& progress)
{
    QVariantMap out;
    const QString target = withDefaultSuffix(path, compressed ? QStringLiteral("pwefieldz")
                                                              : QStringLiteral("pwefield"));
    if (target.isEmpty()) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("не указан файл"));
        return out;
    }
    if (m_slices.empty()) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("нет посчитанного поля"));
        return out;
    }

    if (m_sliceObjects.size() != m_slices.size()) {
        m_sliceObjects.clear();
        m_sliceObjects.reserve(m_slices.size());
        for (const pwe::FieldSlice& slice : m_slices)
            m_sliceObjects.push_back(buildSliceObjectContours(slice, m_config));
    }
    if (progress)
        progress(0.0, QStringLiteral("Подготовка данных…"));
    const int version = compressed ? kFieldVersionCompressed : kFieldVersionRaw;
    QJsonArray sliceArray;
    for (size_t sliceIdx = 0; sliceIdx < m_slices.size(); ++sliceIdx) {
        const pwe::FieldSlice& slice = m_slices[sliceIdx];
        const qint64 cells = static_cast<qint64>(slice.ny) * static_cast<qint64>(slice.nz);
        if (slice.ny <= 0 || slice.nz <= 0 || !(slice.dy > 0.0) || !(slice.dz > 0.0) ||
            static_cast<qint64>(slice.values.size()) != cells ||
            (!slice.refDb.empty() && static_cast<qint64>(slice.refDb.size()) != cells) ||
            (!slice.terrain.empty() && slice.terrain.size() != static_cast<size_t>(slice.ny))) {
            out.insert(QStringLiteral("ok"), false);
            out.insert(QStringLiteral("error"),
                       QStringLiteral("срез x = %1 м повреждён: размеры не совпадают")
                           .arg(numfmt::number(slice.x, 1)));
            return out;
        }

        QJsonObject s;
        s.insert(QStringLiteral("x"), slice.x);
        s.insert(QStringLiteral("ny"), slice.ny);
        s.insert(QStringLiteral("nz"), slice.nz);
        s.insert(QStringLiteral("dy"), slice.dy);
        s.insert(QStringLiteral("dz"), slice.dz);
        s.insert(QStringLiteral("yMin"), slice.yMin);
        s.insert(QStringLiteral("yMax"), slice.yMax);
        s.insert(QStringLiteral("zMin"), slice.zMin);
        s.insert(QStringLiteral("zMax"), slice.zMax);
        s.insert(QStringLiteral("hasReference"), slice.hasReference);
        s.insert(QStringLiteral("refMaxDb"), slice.refMaxDb);
        s.insert(QStringLiteral("minDb"), slice.minDb);
        s.insert(QStringLiteral("maxDb"), slice.maxDb);
        s.insert(QStringLiteral("fieldExcessDb"), slice.fieldExcessDb);
        s.insert(QStringLiteral("values"), static_cast<int>(slice.values.size()));
        s.insert(QStringLiteral("refDb"), static_cast<int>(slice.refDb.size()));
        s.insert(QStringLiteral("terrain"), static_cast<int>(slice.terrain.size()));
        const QJsonArray objectsJson = sliceObjectsToJson(m_sliceObjects[sliceIdx]);
        if (!objectsJson.isEmpty())
            s.insert(QStringLiteral("objects"), objectsJson);
        sliceArray.append(s);
    }

    QJsonObject root;
    root.insert(QStringLiteral("type"), QStringLiteral("pwe-field"));
    root.insert(QStringLiteral("version"), version);
    if (compressed)
        root.insert(QStringLiteral("compressed"), true);
    root.insert(QStringLiteral("frequencyMHz"), m_config.frequencyHz / 1.0e6);
    root.insert(QStringLiteral("antennaHeight"), m_config.antenna.height);
    root.insert(QStringLiteral("sourceTerrainH"), m_sourceTerrainH);
    root.insert(QStringLiteral("terrainGlobalMin"), m_terrainGlobalMin);
    root.insert(QStringLiteral("terrainGlobalMax"), m_terrainGlobalMax);
    // Явная метка типа данных среза для будущих форматов (float16 и т.п.);
    // старые читатели её игнорируют, новые могут проверить совместимость.
    root.insert(QStringLiteral("dataFormat"), QStringLiteral("float32"));
    root.insert(QStringLiteral("mode"), displayModeText(m_config.mode));
    root.insert(QStringLiteral("autoRange"), m_autoRange);
    root.insert(QStringLiteral("zAbsolute"), m_zAbsolute);
    root.insert(QStringLiteral("rangeMin"), m_rangeMin);
    root.insert(QStringLiteral("rangeMax"), m_rangeMax);
    root.insert(QStringLiteral("dynamicRangeDb"), m_dynamicRangeDb);
    root.insert(QStringLiteral("sliceIndex"), m_sliceIndex);
    root.insert(QStringLiteral("runInfo"), m_runInfo);
    root.insert(QStringLiteral("slices"), sliceArray);

    const size_t totalBlocks = m_slices.size() * 3;
    size_t doneBlocks = 0;
    auto reportBlock = [&](size_t sliceIdx, const QString& part) {
        ++doneBlocks;
        if (!progress)
            return;
        const double fraction =
            (totalBlocks > 0) ? static_cast<double>(doneBlocks) / static_cast<double>(totalBlocks)
                              : 1.0;
        progress(fraction, (compressed ? QStringLiteral("Сжатие: срез %1 из %2 (%3)…")
                                       : QStringLiteral("Запись: срез %1 из %2 (%3)…"))
                               .arg(sliceIdx + 1)
                               .arg(m_slices.size())
                               .arg(part));
    };

    QSaveFile file(target);
    if (!file.open(QIODevice::WriteOnly | QIODevice::Truncate)) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), file.errorString());
        return out;
    }

    QDataStream stream(&file);
    stream.setVersion(QDataStream::Qt_6_0);
    stream.setByteOrder(QDataStream::LittleEndian);
    // В обычном формате все массивы по-прежнему пишутся как double: так
    // старые файлы v1 читаются без изменений, а значения из float
    // переписываются без потерь. В сжатом v3 поле и refDb хранятся как float32
    // — ровно те типы, которые лежат в FieldSlice.
    stream.setFloatingPointPrecision(QDataStream::DoublePrecision);

    const QByteArray header = QJsonDocument(root).toJson(QJsonDocument::Compact);
    bool writeOk = stream.writeRawData(kFieldMagic, 8) == 8;
    stream << static_cast<quint32>(version);
    stream << static_cast<quint32>(header.size());
    writeOk = writeOk && stream.writeRawData(header.constData(), header.size()) == header.size();

    if (!compressed) {
        for (size_t sliceIdx = 0; sliceIdx < m_slices.size(); ++sliceIdx) {
            const pwe::FieldSlice& slice = m_slices[sliceIdx];
            for (float v : slice.values)
                stream << static_cast<double>(v);
            reportBlock(sliceIdx, QStringLiteral("поле"));
            for (float v : slice.refDb)
                stream << static_cast<double>(v);
            reportBlock(sliceIdx, QStringLiteral("опорное поле"));
            for (double h : slice.terrain)
                stream << h;
            reportBlock(sliceIdx, QStringLiteral("рельеф"));
        }
    } else {
        QString blockError;
        for (size_t sliceIdx = 0; sliceIdx < m_slices.size(); ++sliceIdx) {
            const pwe::FieldSlice& slice = m_slices[sliceIdx];
            auto writeBlock = [&](const QByteArray& block) -> bool {
                if (block.isEmpty()) {
                    blockError = QStringLiteral("не удалось сжать данные поля");
                    return false;
                }
                if (stream.writeRawData(block.constData(), static_cast<int>(block.size())) !=
                    block.size()) {
                    blockError = QStringLiteral("не удалось записать данные поля");
                    return false;
                }
                return true;
            };

            const QByteArray valuesBlock =
                fieldcodec::encodeFloatArray(fieldcodec::Kind::Values, slice.values.data(),
                                             slice.values.size(), slice.ny, slice.nz);
            if (!writeBlock(valuesBlock))
                break;
            reportBlock(sliceIdx, QStringLiteral("поле"));
            if (!slice.refDb.empty()) {
                const QByteArray refBlock =
                    fieldcodec::encodeFloatArray(fieldcodec::Kind::RefDb, slice.refDb.data(),
                                                 slice.refDb.size(), slice.ny, slice.nz);
                if (!writeBlock(refBlock))
                    break;
            }
            reportBlock(sliceIdx, QStringLiteral("опорное поле"));
            if (!slice.terrain.empty()) {
                const QByteArray terrainBlock = fieldcodec::encodeDoubleArray(
                    fieldcodec::Kind::Terrain, slice.terrain.data(), slice.terrain.size(),
                    static_cast<int>(slice.terrain.size()), 1);
                if (!writeBlock(terrainBlock))
                    break;
            }
            reportBlock(sliceIdx, QStringLiteral("рельеф"));
        }
        if (!blockError.isEmpty()) {
            file.cancelWriting();
            out.insert(QStringLiteral("ok"), false);
            out.insert(QStringLiteral("error"), blockError);
            return out;
        }
    }

    if (!writeOk || stream.status() != QDataStream::Ok) {
        file.cancelWriting();
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), QStringLiteral("не удалось записать данные поля"));
        return out;
    }
    if (!file.commit()) {
        out.insert(QStringLiteral("ok"), false);
        const QString reason = file.errorString();
        out.insert(QStringLiteral("error"),
                   reason.isEmpty() ? QStringLiteral("не удалось записать файл") : reason);
        return out;
    }

    out.insert(QStringLiteral("ok"), true);
    out.insert(QStringLiteral("path"), target);
    out.insert(QStringLiteral("bytes"), QFileInfo(target).size());
    out.insert(QStringLiteral("slices"), static_cast<int>(m_slices.size()));
    out.insert(QStringLiteral("compressed"), compressed);
    return out;
}

QVariantMap FieldBackend::loadField(const QString& path)
{
    QVariantMap out;
    const QString target = path.trimmed();

    auto fail = [&out](const QString& message) {
        out.insert(QStringLiteral("ok"), false);
        out.insert(QStringLiteral("error"), message);
        return out;
    };

    if (m_running)
        return fail(QStringLiteral("дождитесь окончания расчёта"));
    if (target.isEmpty())
        return fail(QStringLiteral("не указан файл"));

    QFile file(target);
    if (!file.open(QIODevice::ReadOnly))
        return fail(file.errorString());

    const qint64 fileSize = file.size();
    QDataStream stream(&file);
    stream.setVersion(QDataStream::Qt_6_0);
    stream.setByteOrder(QDataStream::LittleEndian);
    stream.setFloatingPointPrecision(QDataStream::DoublePrecision);

    char magic[8] = {};
    if (stream.readRawData(magic, 8) != 8 || std::memcmp(magic, kFieldMagic, 8) != 0)
        return fail(QStringLiteral("это не файл поля PWE Field"));

    quint32 version = 0;
    stream >> version;
    if (version < 1 || version > static_cast<quint32>(kFieldVersion))
        return fail(QStringLiteral("версия файла %1 не поддерживается (программа понимает до %2)")
                        .arg(version)
                        .arg(kFieldVersion));
    const bool compressed = (version == static_cast<quint32>(kFieldVersionCompressedLegacy) ||
                             version == static_cast<quint32>(kFieldVersionCompressed));
    const bool valuesAsFloat = (version >= static_cast<quint32>(kFieldVersionCompressed));

    quint32 headerSize = 0;
    stream >> headerSize;
    if (headerSize == 0 || static_cast<qint64>(headerSize) > kFieldMaxHeaderBytes ||
        file.pos() + static_cast<qint64>(headerSize) > fileSize)
        return fail(QStringLiteral("повреждён заголовок файла"));

    QByteArray header;
    header.resize(static_cast<int>(headerSize));
    if (stream.readRawData(header.data(), static_cast<int>(header.size())) != header.size())
        return fail(QStringLiteral("файл обрывается в заголовке"));

    QJsonParseError parseError{};
    const QJsonDocument doc = QJsonDocument::fromJson(header, &parseError);
    if (parseError.error != QJsonParseError::NoError)
        return fail(QStringLiteral("заголовок повреждён: %1 (смещение %2)")
                        .arg(parseError.errorString())
                        .arg(parseError.offset));
    if (!doc.isObject())
        return fail(QStringLiteral("ожидался объект JSON в заголовке"));

    const QJsonObject root = doc.object();
    if (root.value(QStringLiteral("type")).toString() != QStringLiteral("pwe-field"))
        return fail(QStringLiteral("это не файл поля PWE Field"));

    const QJsonArray sliceArray = root.value(QStringLiteral("slices")).toArray();
    if (sliceArray.isEmpty())
        return fail(QStringLiteral("в файле нет срезов"));
    if (sliceArray.size() > kHardMaxSlices)
        return fail(
            QStringLiteral("срезов больше %1 — файл не от этой программы").arg(kHardMaxSlices));

    std::vector<pwe::FieldSlice> slices;
    slices.reserve(static_cast<size_t>(sliceArray.size()));
    std::vector<QVariantList> sliceObjects;
    sliceObjects.reserve(static_cast<size_t>(sliceArray.size()));

    // Суммарный объём массивов всех срезов. Считается до выделения памяти:
    // бюджет тот же, что у расчёта (см. FieldBackend::start), иначе файл
    // с большим числом срезов может занять больше ОЗУ, чем разрешено сетке.
    qint64 totalPayload = 0;

    for (const QJsonValue& value : sliceArray) {
        if (!value.isObject())
            return fail(QStringLiteral("описание среза повреждено"));
        const QJsonObject s = value.toObject();

        pwe::FieldSlice slice;
        QVariantList loadedObjects;
        if (s.contains(QStringLiteral("objects"))) {
            const QJsonValue objectsVal = s.value(QStringLiteral("objects"));
            if (!objectsVal.isArray())
                return fail(QStringLiteral("описание объектов среза повреждено"));
            loadedObjects = sliceObjectsFromJson(objectsVal.toArray());
        }
        slice.x = s.value(QStringLiteral("x")).toDouble(0.0);
        slice.ny = s.value(QStringLiteral("ny")).toInt(0);
        slice.nz = s.value(QStringLiteral("nz")).toInt(0);
        slice.dy = s.value(QStringLiteral("dy")).toDouble(0.0);
        slice.dz = s.value(QStringLiteral("dz")).toDouble(0.0);
        slice.yMin = s.value(QStringLiteral("yMin")).toDouble(0.0);
        slice.yMax = s.value(QStringLiteral("yMax")).toDouble(0.0);
        slice.zMin = s.value(QStringLiteral("zMin")).toDouble(0.0);
        slice.zMax = s.value(QStringLiteral("zMax")).toDouble(0.0);
        slice.hasReference = s.value(QStringLiteral("hasReference")).toBool(false);
        slice.refMaxDb = s.value(QStringLiteral("refMaxDb")).toDouble(0.0);
        slice.minDb = s.value(QStringLiteral("minDb")).toDouble(0.0);
        slice.maxDb = s.value(QStringLiteral("maxDb")).toDouble(0.0);
        slice.fieldExcessDb = s.value(QStringLiteral("fieldExcessDb")).toDouble(-1.0e300);

        // В FieldSlice хранится уже обрезанная по cropMargin область (cny = ny - 2*crop,
        // cnz = nz - crop), поэтому при ненулевой обрезке slice.ny/nz не обязаны быть
        // допустимыми размерами БПФ. Жёстких пределов по осям нет: проверяем
        // положительные размеры и отсутствие переполнения при подсчёте объёма.
        if (slice.ny <= 0 || slice.nz <= 0 ||
            static_cast<qint64>(slice.ny) >
                std::numeric_limits<qint64>::max() / 16 / static_cast<qint64>(slice.nz) ||
            !(std::isfinite(slice.dy) && slice.dy > 0.0) ||
            !(std::isfinite(slice.dz) && slice.dz > 0.0) || !std::isfinite(slice.x) ||
            !std::isfinite(slice.yMin) || !std::isfinite(slice.yMax) ||
            !std::isfinite(slice.zMin) || !std::isfinite(slice.zMax) ||
            !(slice.yMax > slice.yMin) || !(slice.zMax >= slice.zMin) ||
            !std::isfinite(slice.refMaxDb) || !std::isfinite(slice.minDb) ||
            !std::isfinite(slice.maxDb) || !std::isfinite(slice.fieldExcessDb))
            return fail(QStringLiteral("размеры среза x = %1 м некорректны")
                            .arg(numfmt::number(slice.x, 1)));

        const qint64 cells = static_cast<qint64>(slice.ny) * static_cast<qint64>(slice.nz);
        const double valueCountD = s.value(QStringLiteral("values")).toDouble(double(cells));
        const double refCountD = s.value(QStringLiteral("refDb")).toDouble(0.0);
        const double terrainCountD = s.value(QStringLiteral("terrain")).toDouble(0.0);

        if (!std::isfinite(valueCountD) || !(valueCountD == static_cast<double>(cells)) ||
            !std::isfinite(refCountD) || !std::isfinite(terrainCountD) || refCountD < 0.0 ||
            refCountD > static_cast<double>(cells) || std::floor(refCountD) != refCountD ||
            terrainCountD < 0.0 || terrainCountD > static_cast<double>(slice.ny) ||
            std::floor(terrainCountD) != terrainCountD ||
            (terrainCountD != 0.0 && terrainCountD != static_cast<double>(slice.ny))) {
            return fail(QStringLiteral("размеры массивов среза x = %1 м не совпадают с сеткой")
                            .arg(numfmt::number(slice.x, 1)));
        }
        const qint64 valueCount = cells;
        const qint64 refCount = static_cast<qint64>(refCountD);
        const qint64 terrainCount = static_cast<qint64>(terrainCountD);
        if (refCount != 0 && refCount != cells) {
            return fail(QStringLiteral("размеры массивов среза x = %1 м не совпадают с сеткой")
                            .arg(numfmt::number(slice.x, 1)));
        }
        if (slice.hasReference && refCount != cells)
            return fail(QStringLiteral("в срезе x = %1 м нет опорного поля")
                            .arg(numfmt::number(slice.x, 1)));

        // Бюджет проверяется по накопленному объёму: до текущего среза память
        // уже занята, и именно суммарная величина, а не размер одного среза,
        // определяет, влезет ли поле целиком. Считаем фактическую память
        // среза: values и refDb — float (4 Б), рельеф — double (8 Б).
        const qint64 memoryPayload = 4 * (valueCount + refCount) + 8 * terrainCount;
        if (memoryPayload > std::numeric_limits<qint64>::max() - totalPayload)
            return fail(QStringLiteral("объём данных в файле поля слишком велик"));
        totalPayload += memoryPayload;
        if (m_budgetBytes > 0.0 && static_cast<double>(totalPayload) > m_budgetBytes)
            return fail(QStringLiteral("поле целиком требует ≈ %1 памяти, а бюджет — %2. "
                                       "Уменьшите число срезов или размер сетки в файле.")
                            .arg(formatBytes(static_cast<double>(totalPayload)),
                                 formatBytes(m_budgetBytes)));

        if (!compressed) {
            // В обычном формате v1 все массивы на диске — double.
            const qint64 rawPayload = 8 * (valueCount + refCount + terrainCount);
            // Проверяем длину файла до выделения памяти: битый заголовок не
            // должен приводить к попытке выделить гигабайты.
            if (file.pos() + rawPayload > fileSize)
                return fail(QStringLiteral("файл обрывается в данных среза x = %1 м")
                                .arg(numfmt::number(slice.x, 1)));

            slice.values.resize(static_cast<size_t>(valueCount));
            for (float& v : slice.values) {
                double d = 0.0;
                stream >> d;
                v = static_cast<float>(d);
            }
            slice.refDb.resize(static_cast<size_t>(refCount));
            for (float& v : slice.refDb) {
                double d = 0.0;
                stream >> d;
                v = static_cast<float>(d);
            }
            slice.terrain.resize(static_cast<size_t>(terrainCount));
            for (double& h : slice.terrain)
                stream >> h;
        } else {
            auto readBlock = [&](fieldcodec::Kind expectedKind, qint64 count, int ny, int nz,
                                 auto& target, bool asFloat) -> QString {
                QByteArray headerBytes;
                headerBytes.resize(fieldcodec::kHeaderSize);
                if (stream.readRawData(headerBytes.data(), fieldcodec::kHeaderSize) !=
                    fieldcodec::kHeaderSize) {
                    return QStringLiteral("файл обрывается в данных среза x = %1 м")
                        .arg(numfmt::number(slice.x, 1));
                }
                fieldcodec::BlockHeader blockHeader;
                QString codecError;
                if (!fieldcodec::parseHeader(headerBytes, blockHeader, codecError))
                    return QStringLiteral("блок данных среза x = %1 м повреждён: %2")
                        .arg(numfmt::number(slice.x, 1), codecError);
                const quint64 expectedBytes = fieldcodec::expectedRawBytes(
                    expectedKind, static_cast<std::size_t>(count), asFloat);
                if (blockHeader.kind != expectedKind || blockHeader.rawBytes != expectedBytes)
                    return QStringLiteral(
                               "блок данных среза x = %1 м повреждён: не совпадает размер")
                        .arg(numfmt::number(slice.x, 1));
                if (blockHeader.packedBytes >
                        static_cast<quint32>(std::numeric_limits<int>::max()) ||
                    file.pos() + static_cast<qint64>(blockHeader.packedBytes) > fileSize) {
                    return QStringLiteral("файл обрывается в данных среза x = %1 м")
                        .arg(numfmt::number(slice.x, 1));
                }
                QByteArray blockPayload;
                blockPayload.resize(static_cast<int>(blockHeader.packedBytes));
                if (stream.readRawData(blockPayload.data(), blockPayload.size()) !=
                    blockPayload.size()) {
                    return QStringLiteral("файл обрывается в данных среза x = %1 м")
                        .arg(numfmt::number(slice.x, 1));
                }
                using Value = typename std::decay_t<decltype(target)>::value_type;
                bool ok = false;
                if constexpr (std::is_same_v<Value, float>) {
                    if (!asFloat) {
                        codecError = QStringLiteral("неожиданный тип массива");
                        return QStringLiteral("срез x = %1 м: %2")
                            .arg(numfmt::number(slice.x, 1), codecError);
                    }
                    ok = fieldcodec::decodeFloatPayload(blockHeader, blockPayload, expectedKind, ny,
                                                        nz, target, codecError);
                } else {
                    if (asFloat) {
                        codecError = QStringLiteral("неожиданный тип массива");
                        return QStringLiteral("срез x = %1 м: %2")
                            .arg(numfmt::number(slice.x, 1), codecError);
                    }
                    ok = fieldcodec::decodeDoublePayload(blockHeader, blockPayload, expectedKind,
                                                         ny, nz, target, codecError);
                }
                if (!ok) {
                    return QStringLiteral("срез x = %1 м: %2")
                        .arg(numfmt::number(slice.x, 1), codecError);
                }
                return {};
            };

            QString blockError;
            if (valuesAsFloat) {
                blockError = readBlock(fieldcodec::Kind::Values, valueCount, slice.ny, slice.nz,
                                       slice.values, true);
            } else {
                // Старый сжатый формат v2: поле на диске записано как double.
                std::vector<double> legacyValues;
                blockError = readBlock(fieldcodec::Kind::Values, valueCount, slice.ny, slice.nz,
                                       legacyValues, false);
                if (blockError.isEmpty()) {
                    slice.values.resize(legacyValues.size());
                    for (size_t i = 0; i < legacyValues.size(); ++i)
                        slice.values[i] = static_cast<float>(legacyValues[i]);
                }
            }
            if (blockError.isEmpty() && refCount > 0) {
                blockError = readBlock(fieldcodec::Kind::RefDb, refCount, slice.ny, slice.nz,
                                       slice.refDb, true);
            }
            if (blockError.isEmpty() && terrainCount > 0) {
                blockError = readBlock(fieldcodec::Kind::Terrain, terrainCount,
                                       static_cast<int>(terrainCount), 1, slice.terrain, false);
            }
            if (!blockError.isEmpty())
                return fail(blockError);
        }

        if (stream.status() != QDataStream::Ok)
            return fail(QStringLiteral("файл повреждён: не удалось прочитать срез x = %1 м")
                            .arg(numfmt::number(slice.x, 1)));
        for (const float v : slice.values) {
            if (!std::isfinite(v))
                return fail(QStringLiteral("в срезе x = %1 м есть нечисловые значения")
                                .arg(numfmt::number(slice.x, 1)));
        }
        for (const float v : slice.refDb) {
            if (!std::isfinite(v))
                return fail(QStringLiteral("в срезе x = %1 м есть нечисловое опорное поле")
                                .arg(numfmt::number(slice.x, 1)));
        }
        for (const double h : slice.terrain) {
            if (!std::isfinite(h))
                return fail(QStringLiteral("в срезе x = %1 м есть нечисловой рельеф")
                                .arg(numfmt::number(slice.x, 1)));
        }

        slice.hasReference = slice.hasReference && !slice.refDb.empty();
        slices.push_back(std::move(slice));
        sliceObjects.push_back(std::move(loadedObjects));
    }

    // Шкала рельефа по всей поверхности: если её нет в заголовке (файл от
    // более старой версии), собираем из срезов.
    double terrainMin = root.value(QStringLiteral("terrainGlobalMin")).toDouble(0.0);
    double terrainMax = root.value(QStringLiteral("terrainGlobalMax")).toDouble(0.0);
    if (!std::isfinite(terrainMin) || !std::isfinite(terrainMax))
        return fail(QStringLiteral("в заголовке некорректный диапазон высот рельефа"));
    if (!root.contains(QStringLiteral("terrainGlobalMin")) ||
        !root.contains(QStringLiteral("terrainGlobalMax"))) {
        bool first = true;
        for (const pwe::FieldSlice& slice : slices) {
            for (double h : slice.terrain) {
                if (first) {
                    terrainMin = h;
                    terrainMax = h;
                    first = false;
                } else {
                    terrainMin = std::min(terrainMin, h);
                    terrainMax = std::max(terrainMax, h);
                }
            }
        }
    }

    m_config.mode = displayModeFromText(root.value(QStringLiteral("mode")).toString());
    const double frequencyMHz = root.value(QStringLiteral("frequencyMHz")).toDouble(1000.0);
    m_config.frequencyHz = (frequencyMHz > 0.0) ? frequencyMHz * 1.0e6 : 1.0e9;
    m_config.antenna.height = root.value(QStringLiteral("antennaHeight")).toDouble(0.0);
    m_sourceTerrainH = root.value(QStringLiteral("sourceTerrainH")).toDouble(0.0);
    m_terrainGlobalMin = terrainMin;
    m_terrainGlobalMax = terrainMax;
    m_autoRange = root.value(QStringLiteral("autoRange")).toBool(true);
    // Режим вертикальной координаты — часть настроек вида; старый файл без
    // ключа открывается в принятом по умолчанию Z.
    m_zAbsolute = root.value(QStringLiteral("zAbsolute")).toBool(true);
    const double lo = root.value(QStringLiteral("rangeMin")).toDouble(-40.0);
    const double hi = root.value(QStringLiteral("rangeMax")).toDouble(10.0);
    if (std::isfinite(lo) && std::isfinite(hi) && std::isfinite(hi - lo) && hi > lo) {
        m_rangeMin = lo;
        m_rangeMax = hi;
    }
    m_dynamicRangeDb = std::clamp(root.value(QStringLiteral("dynamicRangeDb")).toInt(40), 10, 120);

    m_previewSlice.reset();
    m_slices = std::move(slices);
    m_sliceObjects = std::move(sliceObjects);
    m_sliceIndex = std::clamp(root.value(QStringLiteral("sliceIndex")).toInt(0), 0,
                              static_cast<int>(m_slices.size()) - 1);
    std::vector<double> sliceXs;
    sliceXs.reserve(m_slices.size());
    for (const pwe::FieldSlice& slice : m_slices)
        sliceXs.push_back(slice.x);
    m_sliceLabels = sliceLabelsForValues(sliceXs);

    const QString savedRunInfo = root.value(QStringLiteral("runInfo")).toString();
    m_runInfo = savedRunInfo.isEmpty()
                    ? QStringLiteral("Поле из файла «%1»").arg(QFileInfo(target).fileName())
                    : savedRunInfo;

    // Параметры последнего расчёта к загруженному полю не относятся: PML и
    // рекомендации считались для другой сетки.
    m_pmlWidthUsed = 0;
    m_pmlUsedText.clear();
    m_advice = pwe::SolverAdvice{};
    m_runHintsValid = false;
    m_terrainFileName.clear();
    m_terrainFileFormat.clear();

    setErrorText(QString());
    setStatus(QStringLiteral("Поле загружено из файла: %1 срез(ов)")
                  .arg(static_cast<int>(m_slices.size())));

    emit sliceLabelsChanged();
    emit sliceIndexChanged();
    emit runInfoChanged();
    emit autoRangeChanged();
    emit rangeChanged();
    emit zAbsoluteChanged();
    emit dynamicRangeChanged();
    emit pmlUsedTextChanged();
    rebuildSlice();

    out.insert(QStringLiteral("ok"), true);
    out.insert(QStringLiteral("path"), target);
    out.insert(QStringLiteral("slices"), static_cast<int>(m_slices.size()));
    out.insert(QStringLiteral("mode"), displayModeText(m_config.mode));
    out.insert(QStringLiteral("sliceIndex"), m_sliceIndex);
    out.insert(QStringLiteral("compressed"), compressed);
    return out;
}

void FieldBackend::clearRunHints()
{
    // Входные параметры только что заменили (например, открыли сеанс), но
    // срезы на карте — от прежнего расчёта. Оценки PML и предупреждение о
    // границах относились к нему и к старым настройкам; новому состоянию они
    // уже не соответствуют. Строку pmlUsedText оставляем: она описывает
    // именно показанный результат.
    m_runHintsValid = false;
    m_pmlWidthUsed = 0;
    m_advice = pwe::SolverAdvice{};
    if (!m_warningText.isEmpty()) {
        m_warningText.clear();
        emit warningTextChanged();
    }
}
