#include "internal.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <string>

#if defined(__linux__)
#include <dirent.h>
#endif

namespace pwe {
namespace detail {

// ---------------------------------------------------------------------------
// Топология CPU: быстрые и энергоэффективные ядра
// ---------------------------------------------------------------------------
// На гибридных процессорах (Intel P+E, ARM big.LITTLE) ядра разной
// производительности. OpenMP делит строки поровну (schedule(static)), поэтому
// барьер каждой итерации ждёт самое медленное ядро: попавшие в команду
// E-ядра отстают вдвое, и расчёт идёт рывками. Замеры на i7-12700 (8 P-ядер
// по 2 потока + 4 E-ядра), сетка 512², 1200 шагов марша:
//   все 20 CPU, 18 потоков — 16.9 с, паузы кадров до 1.4 с;
//   16 потоков на P-ядрах — 14.0 с, паузы до 0.10 с;
//    8 потоков (по одному на P-ядро) — 18.0 с.
// Поэтому по умолчанию берём только быстрый кластер и привязываем к нему
// потоки решателя; интерфейсу остаются E-ядра. Сама структура CpuTopology
// объявлена в internal.hpp, здесь — только её определение для машины.

#if defined(__linux__)
// Частоты логических CPU из sysfs: (номер CPU, кГц). Пусто, если частот нет
// (виртуальная машина, контейнер, ядро без cpufreq).
std::vector<std::pair<int, long>> readCpuFrequencies()
{
    std::vector<std::pair<int, long>> cpus;
    DIR* dir = opendir("/sys/devices/system/cpu");
    if (!dir)
        return cpus;
    while (const dirent* entry = readdir(dir)) {
        int id = -1;
        if (std::sscanf(entry->d_name, "cpu%d", &id) != 1 || id < 0)
            continue;
        const std::string base = std::string("/sys/devices/system/cpu/") + entry->d_name;
        std::ifstream freq(base + "/cpufreq/cpuinfo_max_freq");
        long khz = 0;
        if (freq >> khz && khz > 0)
            cpus.emplace_back(id, khz);
    }
    closedir(dir);
    std::sort(cpus.begin(), cpus.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    return cpus;
}

// Ключ группы SMT-соседей: "0-1" → 0, "16" → 16.
int smtGroupOf(int cpu)
{
    std::ifstream f("/sys/devices/system/cpu/cpu" + std::to_string(cpu) +
                    "/topology/thread_siblings_list");
    std::string siblings;
    if (!(f >> siblings))
        return cpu;
    return std::atoi(siblings.c_str());
}
#endif

CpuTopology detectCpuTopology()
{
    CpuTopology topo;
#if defined(__linux__)
    const auto freqs = readCpuFrequencies();
    if (freqs.size() < 2)
        return topo;

    long maxKhz = 0;
    long minKhz = std::numeric_limits<long>::max();
    for (const auto& c : freqs) {
        maxKhz = std::max(maxKhz, c.second);
        minKhz = std::min(minKhz, c.second);
    }
    // Разброс меньше 20% — ядра однородные (турбо-бины одного кластера тоже
    // дают разброс, но небольшой).
    if (maxKhz <= 0 || static_cast<double>(maxKhz) < static_cast<double>(minKhz) * 1.2)
        return topo;

    topo.hybrid = true;
    const long threshold = static_cast<long>(static_cast<double>(maxKhz) * 0.8);
    std::map<int, std::vector<int>> byCore;
    for (const auto& c : freqs)
        if (c.second >= threshold)
            byCore[smtGroupOf(c.first)].push_back(c.first);

    // Сначала по одному CPU на каждое ядро, затем вторые SMT-соседи: команда
    // из N потоков занимает N разных ядер, а не N/2 ядер с двумя потоками.
    size_t rounds = 0;
    for (const auto& kv : byCore)
        rounds = std::max(rounds, kv.second.size());
    for (size_t r = 0; r < rounds; ++r)
        for (const auto& kv : byCore)
            if (r < kv.second.size())
                topo.fastCpus.push_back(kv.second[r]);
#endif
    return topo;
}

const CpuTopology& cpuTopology()
{
    static const CpuTopology topo = detectCpuTopology();
    return topo;
}

// Привязка потока решателя к быстрым ядрам (FastCoreAffinity) объявлена в
// internal.hpp: маску наследуют только вновь созданные потоки, поэтому
// ограничиваем текущий поток на время расчёта, а команда OpenMP создаётся уже
// под этой маской. Интерфейс (другой поток процесса) не затрагивается, по
// завершении маска возвращается.

// Сколько потоков использовать. requestedThreads = 0 — авто: defaultThreadCount()
// (на гибридном CPU — только быстрые ядра, иначе все логические CPU минус
// резерв для интерфейса и системы). Без OpenMP всегда один.
//
// Резерв важен: между барьерами потоки OpenMP по умолчанию крутятся в
// спин-ожидании (libgomp), и если потоков ровно столько же, сколько
// логических CPU, они конкурируют с GUI-потоком и системой. ОС вытесняет
// спинованный поток, барьер ждёт его возврата — расчёт идёт рывками, живая
// карта замирает на секунду и больше. Замеры на 20 логических CPU, черновая
// авто-сетка: 20 потоков — паузы до 1.4 с и 30 с на прогон, 18 потоков —
// ровный ход и 16 с. На гибридном CPU резерв не нужен: E-ядра остаются
// интерфейсу, а потоки решателя привязываются к быстрым ядрам (см. cpuTopology).
int workerCount(int requestedThreads, int ny, int nz)
{
#ifdef _OPENMP
    int requested = (requestedThreads > 0) ? requestedThreads : defaultThreadCount();
    requested = std::max(requested, 1);
    // Вдвое меньше линий самого короткого прохода — разумный верх: больше
    // потоков, чем линий в нём, всё равно простаивает на барьерах.
    const int limit = std::max(1, std::min(ny - 2, nz - 2) / 2);
    return std::min(requested, limit);
#else
    (void)requestedThreads;
    (void)ny;
    (void)nz;
    return 1;
#endif
}

void validate(const SolverConfig& cfg)
{
    const GridConfig& g = cfg.grid;
    if (!isSmoothGridSize(g.ny) || !isSmoothGridSize(g.nz))
        throw std::invalid_argument(
            "Размеры сетки Ny и Nz должны быть вида 2^k · 3^l (l ≤ 3, минимум 16 × 16)");
    if (g.ny < 16 || g.nz < 16)
        throw std::invalid_argument("Слишком маленькая сетка (минимум 16 x 16)");
    if (!(std::isfinite(g.dy) && g.dy > 0.0) || !(std::isfinite(g.dz) && g.dz > 0.0))
        throw std::invalid_argument("Шаги dy и dz должны быть положительными");
    if (!(std::isfinite(cfg.dx) && cfg.dx > 0.0))
        throw std::invalid_argument("Шаг dx должен быть положительным");
    if (!(std::isfinite(cfg.frequencyHz) && cfg.frequencyHz > 0.0))
        throw std::invalid_argument("Частота должна быть положительной");
    if (!(std::isfinite(cfg.x0) && std::isfinite(cfg.xMax) && cfg.xMax > cfg.x0))
        throw std::invalid_argument("Конец трассы должен быть дальше начала");
    if (!(std::isfinite(cfg.epsR) && cfg.epsR >= 1.0))
        throw std::invalid_argument("Относительная проницаемость почвы должна быть не меньше 1");
    if (!(std::isfinite(cfg.sigma) && cfg.sigma >= 0.0))
        throw std::invalid_argument("Проводимость почвы не может быть отрицательной");
    auto validateObject = [](const ObjectConfig& o) {
        if (o.reflectionPasses < kReflectionPassesAuto ||
            o.reflectionPasses > kReflectionManualMaxPasses)
            throw std::invalid_argument(
                "Число проходов отражения должно быть 0 (авто), 1, 2 или 3");
        if (!o.enabled)
            return;
        if (!std::isfinite(o.centerX) || !std::isfinite(o.centerY) || !std::isfinite(o.baseZ))
            throw std::invalid_argument("Положение объекта должно быть конечным");
        if (o.baseZ < 0.0)
            throw std::invalid_argument(
                "Высота низа объекта над рельефом не может быть отрицательной");
        if (o.shape == ObjectShape::Sphere) {
            if (!(std::isfinite(o.radius) && o.radius > 0.0))
                throw std::invalid_argument("Радиус сферы должен быть положительным");
        } else if (o.shape == ObjectShape::Tunnel) {
            if (!(std::isfinite(o.tunnelLength) && o.tunnelLength > 0.0) ||
                !(std::isfinite(o.tunnelHeight) && o.tunnelHeight > 0.0) ||
                !(std::isfinite(o.archWidth) && o.archWidth > 0.0) ||
                !(std::isfinite(o.archHeight) && o.archHeight > 0.0) ||
                !(std::isfinite(o.wallThickness) && o.wallThickness > 0.0))
                throw std::invalid_argument("Размеры тоннеля должны быть положительными");
            if (o.archHeight > o.tunnelHeight + 1.0e-12)
                throw std::invalid_argument(
                    "Высота арки тоннеля не может быть больше высоты тоннеля");
            if (!std::isfinite(o.yawDeg))
                throw std::invalid_argument("Угол поворота объекта должен быть конечным");
        } else if (o.shape == ObjectShape::Tower) {
            if (!(std::isfinite(o.sizeX) && o.sizeX > 0.0) ||
                !(std::isfinite(o.sizeY) && o.sizeY > 0.0))
                throw std::invalid_argument("Размеры основания МКД должны быть положительными");
            if (o.floors < 1)
                throw std::invalid_argument("Этажность МКД должна быть не меньше 1");
            if (!(std::isfinite(o.ceilingHeight) && o.ceilingHeight > 0.0))
                throw std::invalid_argument("Высота потолка МКД должна быть положительной");
            if (!(std::isfinite(o.wallThickness) && o.wallThickness > 0.0))
                throw std::invalid_argument(
                    "Толщина стен и перекрытий МКД должна быть положительной");
            if (o.wallThickness >= 0.5 * std::min(o.sizeX, o.sizeY))
                throw std::invalid_argument(
                    "Толщина стен МКД должна быть меньше половины меньшего размера основания");
            if (o.glazing < kTowerGlazingNone || o.glazing > kTowerGlazingDouble)
                throw std::invalid_argument("Тип остекления МКД должен быть 0, 1 или 2");
            if (o.windowWalls < 0 || o.windowWalls > 4)
                throw std::invalid_argument("Число стен МКД с окнами должно быть от 0 до 4");
            if (!std::isfinite(o.yawDeg))
                throw std::invalid_argument("Угол поворота объекта должен быть конечным");
        } else if (o.shape == ObjectShape::Pyramid) {
            if (!(std::isfinite(o.sizeX) && o.sizeX > 0.0) ||
                !(std::isfinite(o.sizeY) && o.sizeY > 0.0) ||
                !(std::isfinite(o.sizeZ) && o.sizeZ > 0.0))
                throw std::invalid_argument("Размеры пирамиды должны быть положительными");
            if (!std::isfinite(o.yawDeg))
                throw std::invalid_argument("Угол поворота объекта должен быть конечным");
            if (!(std::isfinite(o.pyramidTopFraction) && o.pyramidTopFraction >= 0.0 &&
                  o.pyramidTopFraction <= 0.95))
                throw std::invalid_argument("Усечение вершины пирамиды должно быть от 0 до 95 %");
            if (!(std::isfinite(o.roundRadius) && o.roundRadius >= 0.0))
                throw std::invalid_argument(
                    "Радиус скругления кромок пирамиды не может быть отрицательным");
        } else {
            if (!(std::isfinite(o.sizeX) && o.sizeX > 0.0) ||
                !(std::isfinite(o.sizeY) && o.sizeY > 0.0) ||
                !(std::isfinite(o.sizeZ) && o.sizeZ > 0.0))
                throw std::invalid_argument("Размеры параллелепипеда должны быть положительными");
            if (!std::isfinite(o.yawDeg))
                throw std::invalid_argument("Угол поворота объекта должен быть конечным");
        }
        if (!(std::isfinite(o.epsR) && o.epsR > 0.0))
            throw std::invalid_argument("Проницаемость объекта должна быть положительной");
        if (!(std::isfinite(o.sigma) && o.sigma >= 0.0))
            throw std::invalid_argument("Проводимость объекта не может быть отрицательной");
    };
    if (cfg.objects.empty()) {
        validateObject(cfg.object);
    } else {
        for (const ObjectConfig& o : cfg.objects)
            validateObject(o);
    }
    if (!std::isfinite(cfg.earthRadiusFactor) || cfg.earthRadiusFactor < 0.0 ||
        !std::isfinite(cfg.refractivityM0))
        throw std::invalid_argument("Параметры рефракции должны быть конечными");
    if (!std::isfinite(cfg.pmlStrength) || !std::isfinite(cfg.pmlTargetDb))
        throw std::invalid_argument("Параметры PML должны быть конечными");
    if (cfg.pmlWidth < 0)
        throw std::invalid_argument("Ширина PML не может быть отрицательной");
    if (2 * cfg.pmlWidth >= g.ny || cfg.pmlWidth >= g.nz)
        throw std::invalid_argument("PML не помещается в сетку");
    if (g.ny - 2 * cfg.pmlWidth < 8 || g.nz - cfg.pmlWidth < 8)
        throw std::invalid_argument("Слишком маленькая физическая область после вычета PML");
    const int effectiveCrop = (cfg.cropMargin >= 0) ? cfg.cropMargin : cfg.pmlWidth;
    if (2 * effectiveCrop >= g.ny || effectiveCrop >= g.nz)
        throw std::invalid_argument("Обрезка PML при выводе не помещается в сетку");
    if (!(std::isfinite(cfg.antenna.height) && cfg.antenna.height >= 0.0))
        throw std::invalid_argument("Высота антенны не может быть отрицательной");
    if (!std::isfinite(cfg.antenna.azimuthDeg) || !std::isfinite(cfg.antenna.elevationDeg))
        throw std::invalid_argument("Углы антенны должны быть конечными");
    if (cfg.antenna.pattern == AntennaPattern::Gaussian &&
        (!(std::isfinite(cfg.antenna.beamWidthYDeg) && cfg.antenna.beamWidthYDeg > 0.0) ||
         !(std::isfinite(cfg.antenna.beamWidthZDeg) && cfg.antenna.beamWidthZDeg > 0.0)))
        throw std::invalid_argument("Ширины луча должны быть положительными");
    if (cfg.antenna.pattern == AntennaPattern::CosinePower &&
        !(std::isfinite(cfg.antenna.cosinePower) && cfg.antenna.cosinePower > 0.0))
        throw std::invalid_argument("Показатель косинусной ДН должен быть положительным");
    if (cfg.sorMaxIter < 1)
        throw std::invalid_argument("Число итераций SOR должно быть >= 1");
    if (!(std::isfinite(cfg.sorOmega) && cfg.sorOmega > 0.0 && cfg.sorOmega < 2.0))
        throw std::invalid_argument("Параметр релаксации SOR должен быть в диапазоне (0, 2)");
}

} // namespace detail

int defaultThreadCount()
{
#ifdef _OPENMP
    const int hw = std::max(1, omp_get_max_threads());
    // Явно заданное OMP_NUM_THREADS не трогаем: это осознанный выбор.
    if (std::getenv("OMP_NUM_THREADS") != nullptr)
        return hw;
    // Гибридный CPU: E-ядра вдвое медленнее и срывают барьеры OpenMP, поэтому
    // берём только быстрый кластер (см. cpuTopology). Резерв для интерфейса
    // здесь не нужен: E-ядра остаются ему целиком.
    const detail::CpuTopology& topo = detail::cpuTopology();
    if (topo.hybrid && !topo.fastCpus.empty())
        return std::min(hw, static_cast<int>(topo.fastCpus.size()));
    // Резерв — восьмая часть логических CPU, но не меньше одного: при 20 CPU
    // это 2, при 8 — 1. Столько потоков оставляем интерфейсу и системе,
    // чтобы спиновые потоки решателя не вытесняли GUI-поток (см. workerCount).
    // На совсем маленьких машинах резерв не берём: там важнее каждый поток.
    const int headroom = (hw >= 4) ? std::max(1, hw / 8) : 0;
    return std::max(1, hw - headroom);
#else
    return 1;
#endif
}

} // namespace pwe
