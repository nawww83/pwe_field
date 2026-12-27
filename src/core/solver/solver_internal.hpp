#pragma once

#include "solver.hpp"

#include <atomic>
#include <chrono>
#include <memory>
#include <thread>
#include <vector>

#if defined(__linux__)
#include <sched.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

// Внутренние детали решателя, общие для нескольких файлов реализации
// (solver.cpp, solver_step.cpp, solver_threads.cpp): профилирование этапов,
// топология CPU и привязка потоков, комплексный PML и шаг SOR. Наружу через
// solver.hpp не выводятся.
namespace pwe {
namespace detail {

// Ожидание снятия паузы. Пауза — отдельный флаг, а не отмена: расчёт
// продолжается с того же места, и результат не зависит от того, стоял ли он
// на паузе. Отмена снимает паузу в backend, поэтому ждать её окончания не
// приходится. Возвращает false, если во время паузы пришла отмена.
// Консервативное понижение сетки слоя источника отражённого прохода:
// взвешенное усреднение по площади без спектрального обрезания (не даёт
// звона Гиббса на периферии) и лёгкое сглаживание источника.
void downsampleSourceConservative(const std::vector<Complex>& src, int sNy, int sNz,
                                  std::vector<Complex>& dst, int dNy, int dNz);
void smoothSourceField(std::vector<Complex>& f, int ny, int nz);

inline bool waitWhilePaused(const std::atomic_bool* pause, const std::atomic_bool* cancel)
{
    if (!pause || !pause->load(std::memory_order_relaxed))
        return true;
    while (pause->load(std::memory_order_relaxed)) {
        if (cancel && cancel->load(std::memory_order_relaxed))
            return false;
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
    }
    return true;
}

// ---------------------------------------------------------------------------
// Профилирование этапов расчёта
//
// Включается переменной окружения PWE_PROFILE=1 и печатает разбивку времени
// в stderr. На сам расчёт не влияет: замеры нужны, чтобы понимать, куда уходит
// время (SOR, живая карта, срезы, рельеф), и не оптимизировать наугад.
// ---------------------------------------------------------------------------
using Clock = std::chrono::steady_clock;

inline double since(Clock::time_point t)
{
    return std::chrono::duration<double>(Clock::now() - t).count();
}

struct Profile {
    bool on = false;
    double setup = 0.0; // проверки, план БПФ, сетка, PML, начальное поле
    double source = 0.0; // построение источника (вместе с планом БПФ)
    double terrain = 0.0; // выборка и сглаживание рельефа на шаге
    double coef = 0.0;    // коэффициенты прогонки (один раз на шаг)
    double alloc = 0.0;   // выделение и обнуление буферов шага
    double zPass = 0.0;   // итерации по линиям Z
    double yPass = 0.0;   // итерации по линиям Y
    double edges = 0.0;   // обнуление внешних краёв
    double refFft = 0.0; // опорное поле среза: спектр + обратное БПФ
    double cells = 0.0;   // поле и опорное поле по ячейкам среза
    double live = 0.0;    // все кадры живой карты
    double capture = 0.0; // все итоговые срезы
    double wide = 0.0;  // спектральная широкоугольная коррекция
    long wideCalls = 0; // сколько раз применялась широкоугольная коррекция
    double slope = 0.0; // спектральный сдвиг по наклону рельефа
    long sorCalls = 0;
    long iters = 0;
    long liveFrames = 0;
    long captures = 0;
};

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
// потоки решателя; интерфейсу остаются E-ядра.
struct CpuTopology {
    bool hybrid = false; // ядра разной производительности
    std::vector<int> fastCpus; // логические CPU быстрого кластера, по одному на ядро
};

// Топология текущей машины; определяется один раз при первом обращении.
const CpuTopology& cpuTopology();

// Привязка потока решателя к быстрым ядрам. Маску наследуют только вновь
// созданные потоки, поэтому ограничиваем текущий поток на время расчёта:
// команда OpenMP создаётся уже под этой маской. Интерфейс (другой поток
// процесса) не затрагивается, по завершении маска возвращается.
class FastCoreAffinity {
public:
    explicit FastCoreAffinity(const std::vector<int>* cpus)
    {
#if defined(__linux__)
        if (!cpus)
            return;
        cpu_set_t set;
        CPU_ZERO(&set);
        for (int cpu : *cpus)
            if (cpu >= 0 && cpu < CPU_SETSIZE)
                CPU_SET(cpu, &set);
        if (CPU_COUNT(&set) == 0)
            return;
        if (sched_getaffinity(0, sizeof(original), &original) != 0)
            return;
        if (sched_setaffinity(0, sizeof(set), &set) != 0)
            return;
        active = true;
#else
        (void)cpus;
#endif
    }

    ~FastCoreAffinity()
    {
#if defined(__linux__)
        if (active) {
#ifdef _OPENMP
            // Воркеры OpenMP живут между расчётами и унаследовали суженную
            // маску при создании — возвращаем её и им, а не только мастеру.
#pragma omp parallel
            sched_setaffinity(0, sizeof(original), &original);
#endif
            sched_setaffinity(0, sizeof(original), &original);
        }
#endif
    }

    FastCoreAffinity(const FastCoreAffinity&) = delete;
    FastCoreAffinity& operator=(const FastCoreAffinity&) = delete;

private:
#if defined(__linux__)
    cpu_set_t original{};
    bool active = false;
#endif
};

// Номер потока в текущей группе; без OpenMP вся работа идёт в «нулевом».
inline int workerIndex()
{
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

// Сколько потоков использовать. cfg.threads = 0 — авто: defaultThreadCount()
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
int workerCount(int requestedThreads, int ny, int nz);

// Предел числа потоков, которое можно включить на ходу. Совпадает с верхней
// границей поля «Потоков» в интерфейсе: буферы SOR выделены заранее, и
// увеличение сверх этого предела потребовало бы перевыделять их во время
// счёта.
inline constexpr int kMaxLiveThreads = 64;

// Текущее запрошенное число потоков: при liveThreads читается на лету, иначе
// берётся начальное значение из конфига.
inline int requestedWorkerCount(const SolverConfig& cfg)
{
    return cfg.liveThreads ? cfg.liveThreads->load(std::memory_order_relaxed) : cfg.threads;
}

// Эффективное число потоков с учётом предела по числу линий сетки.
inline int liveWorkerCount(const SolverConfig& cfg, int ny, int nz)
{
    return workerCount(requestedWorkerCount(cfg), ny, nz);
}

// Проверка конфигурации перед счётом; бросает std::invalid_argument.
void validate(const SolverConfig& cfg);

// Комплексный относительный импеданс почвы η для условия Леонтовича в нашей
// записи (e^{−iωt}, огибающая e^{+ik0x}):
//   горизонтальная поляризация — η = √(ε−1);
//   вертикальная — η = √(ε−1)/ε (параксиальный предел точного q_g/ε).
// Тот же η используется решателем и проверочными тестами, чтобы формула
// импеданса была в одном месте.
Complex groundImpedance(const SolverConfig& cfg);

// Комплексное растяжение координаты — «честный PML» для параболического
// уравнения. В слое толщиной w координата ξ заменяется на ξ̃ = ∫s dξ,
// s = 1 + i·a(ξ), a = strength·d³ (d — расстояние от внутреннего края слоя
// в долях толщины). Вторые производные при этом переходят в
//   (1/s²)·u_ξξ − (a'/(2h·s³))·(u_{ξ+1} − u_{ξ−1}),
// а первые — в (1/s)·u_ξ. В отличие от прежнего вещественного «спонжа»,
// такой слой не даёт искусственного затухания в шаге Кранка–Николсона:
// он согласован по фазе и не отражает бегущую волну в пределе.
struct PmlAxis {
    std::vector<Complex> invS;  // 1/s
    std::vector<Complex> invS2; // 1/s²
    std::vector<Complex> g;     // a'/(2h·s³)
    std::vector<double> amp;    // a(ξ) — амплитуда растяжения
    std::vector<double> damp;   // da/dm — производная по номеру узла
};

// Вертикальное растяжение. В рабочей области это только верхний PML, профиль
// которого зависит от m. В боковых полосах к нему добавляется приземлённое
// затухание: оно равно нулю на земле, максимально на средней высоте и спадает
// к верхней границе. Такой профиль несепарабелен по (j, m), поэтому он
// хранится не на всю сетку, а только на столбцы полосы — при типичных ny это
// единицы мегабайт.
struct PmlZ {
    int ny = 0;
    int nz = 0;
    int stripe = 0; // ширина боковой полосы в узлах (0 — выключено)
    PmlAxis base; // рабочая область: только верхний PML

    std::vector<Complex> sInvS; // stripe × nz, по столбцу полосы
    std::vector<Complex> sInvS2;
    std::vector<Complex> sG;

    // Вес смешанного члена ∂²/∂y∂z (см. mixedSlopeWeight) — произведение
    // множителя по Y (на строку) и по Z (на узел). Считается один раз при
    // сборке профиля: в горячем цикле остаётся одно умножение. Пустые
    // массивы означают, что гашение выключено и вес равен 1.
    std::vector<double> wY;  // ny
    std::vector<double> wZ;  // nz, базовый профиль
    std::vector<double> sWZ; // stripe × nz, столбцы полосы
    bool mixedFaded = false;

    bool inStripe(int j) const { return stripe > 0 && (j < stripe || j >= ny - stripe); }
    // Номер столбца полосы: нижняя полоса считается от j = 0, верхняя — от
    // j = ny − 1, так что обе используют один и тот же набор профилей.
    int column(int j) const { return (j < stripe) ? j : (ny - 1 - j); }
    size_t offset(int j) const { return static_cast<size_t>(column(j)) * static_cast<size_t>(nz); }

    // Вес смешанного члена ∂²/∂y∂z в узле (см. mixedSlopeWeight): произведение
    // множителя по Y на строку и по Z на узел. Если гашение выключено, вес 1.
    double mixedWeightAt(int j, int m) const
    {
        if (!mixedFaded)
            return 1.0;
        const double wy = wY[static_cast<size_t>(j)];
        const double wz =
            inStripe(j) ? sWZ[offset(j) + static_cast<size_t>(m)] : wZ[static_cast<size_t>(m)];
        return wy * wz;
    }

    // Указатели на строку коэффициентов вдоль Z. Индексируются номером m,
    // поэтому горячие циклы по линиям Z читают их подряд.
    const Complex* invSrow(int j) const
    {
        return inStripe(j) ? sInvS.data() + offset(j) : base.invS.data();
    }
    const Complex* invS2row(int j) const
    {
        return inStripe(j) ? sInvS2.data() + offset(j) : base.invS2.data();
    }
    const Complex* grow(int j) const { return inStripe(j) ? sG.data() + offset(j) : base.g.data(); }

    const Complex& invSAt(int j, int m) const
    {
        return inStripe(j) ? sInvS[offset(j) + static_cast<size_t>(m)]
                           : base.invS[static_cast<size_t>(m)];
    }
    const Complex& invS2At(int j, int m) const
    {
        return inStripe(j) ? sInvS2[offset(j) + static_cast<size_t>(m)]
                           : base.invS2[static_cast<size_t>(m)];
    }
    const Complex& gAt(int j, int m) const
    {
        return inStripe(j) ? sG[offset(j) + static_cast<size_t>(m)]
                           : base.g[static_cast<size_t>(m)];
    }
};

struct PmlStretch {
    PmlAxis y;
    PmlZ z;
};

PmlAxis makePmlAxis(int n, double step, int width, double strength, bool lowerEdge, bool upperEdge);

PmlStretch makePmlStretch(const SolverConfig& cfg, int ny, int nz);

// Коэффициенты дискретного условия Леонтовича на строке j:
//   u₀ = α·u₁ + β·u₂ + γ·(u_{j+1,0} − u_{j−1,0}).
// α, β отвечают локальной части ГУ с множителем
// η/√(1+hx²+hy²) − hx/(1+hx²+hy²); γ — поперечному члену
// hy·∂y u/(1+hx²+hy²). Одна и та же формула используется шагом sorStep и
// начальным согласованием поля источника, чтобы они не расходились.
struct BoundaryCoefficients {
    Complex alpha{};
    Complex beta{};
    Complex gamma{};
};

BoundaryCoefficients boundaryCoefficients(const SolverConfig& cfg, double k0, double dz, double dy,
                                          const PmlStretch& pml, Complex eta, double hx, double hy,
                                          int j);

// Выставляет строку m = 0 по условию Леонтовича для уже готового поля u
// (в координатах z′). Нужна перед первым шагом марша: иначе начальное
// значение на земле (например, ноль или свободное поле) не согласовано с ГУ и
// возбуждает слабо затухающую приземную моду. Соседние u₀ берутся с текущего
// поля; поперечная поправка мала, поэтому одного прохода достаточно.
void applyGroundBoundary(const SolverConfig& cfg, double k0, const PmlStretch& pml, Complex eta,
                         const std::vector<double>& hx, const std::vector<double>& hy,
                         std::vector<Complex>& u);

// Гашение смешанного члена ∂²/∂y∂z по величине растяжения. В рабочей области
// растяжения нет (Im = 0) и вес строго равен 1, поэтому решение там не
// меняется. В PML у метрики появляется действительная часть: для половины
// сеточных мод она даёт рост, который шаг Кранка–Николсона не подавляет
// (на пирамиде с hy ≈ 1.2 в верхнем PML поле разгонялось на +0.7 дБ за шаг).
// Член там численный, физического смысла у него нет, и он плавно выключается:
// при a = −Im(1/s)/Re(1/s) = 0 вес 1, при a = kMixedFadeA ≈ 0.25 — половина,
// при a ≈ 1 — около 6 %, при a = 3 — меньше процента. Порог выбран так, чтобы
// вход в слой (a ≈ 0, согласование волны) сохранял член целиком.
inline constexpr double kMixedFadeA = 0.25;

// Множитель гашения по одной оси: 1/(1 + (a/kMixedFadeA)²).
double mixedFadeFactor(const Complex& invS);

// Вес смешанного члена в узле: произведение множителей по Y и Z.
double mixedSlopeWeight(const Complex& invSy, const Complex& invSz);

// Итог одного шага предохранителя пассивности PML (см. applyPmlGuard).
struct PmlGuardStats {
    int columns = 0; // сколько столбцов (верхний слой) и полос погашено
    double worstRatio = 0.0; // максимум «поле в слое / опора»
    bool floored = false; // хотя бы одна опора взята по нижнему пределу
    bool nonFinite = false; // в слое было нечисловое поле — столбец обнулён
};

// Предохранитель пассивности PML: гасит разгон поля внутри слоя, не трогая
// рабочую область. Пороги считаются от рабочей области, а не от глобального
// максимума; вход в столбце ограничен снизу порогом kFloor, иначе тень или
// численный ноль отключали бы проверку. Опорой служит вся рабочая линия
// (по высоте — для верхнего слоя, по ширине — для боковых полос) ближайшей
// рабочей колонки: узкое окно у входа попадало в узел интерференции и
// срабатывало на полях, где разгона нет. Масштаб гашения нарастает по глубине
// верхнего слоя и боковых полос от входа, чтобы не излучать в рабочую область
// ступенькой; на тонком слое полный масштаб набирается на втором узле.
// Нечисловое поле в слое обнуляется и помечается в nonFinite. Возвращает,
// сколько столбцов погашено и насколько.
PmlGuardStats applyPmlGuard(std::vector<Complex>& u, int ny, int nz, int pmlW, int pmlTopZ);

// Фильтр сеточной «шахматки» в верхнем PML: пятиточечное сглаживание
// u − g·Δ²u/16 по Z с весом g, нарастающим от входа в слой. Гасит короткие
// моды периода 2–4 узла, которые слой не поглощает; рабочую область не
// трогает. buf — переиспользуемый буфер размера не меньше ny·(nz − base).
void filterPmlCheckerboard(std::vector<Complex>& u, int ny, int nz, int pmlW,
                           std::vector<Complex>& buf);

// Скрэтч-буферы SOR: размеры сетки постоянны на весь прогон, поэтому
// переиспользуем их между шагами по X, а не выделяем заново. Наборов
// рабочих буферов — по одному на поток; их число задаёт maxWorkers и не
// меняется, даже если потоков на ходу стало меньше или больше.
// Геометрический multigrid-предобусловливатель; определение в
// solver_mg.cpp, здесь только непрозрачная ссылка для переиспользования
// между шагами.
class MgWorkspace;

struct SorScratch {
    int maxWorkers = 0;
    std::vector<Complex> cpZ;
    std::vector<Complex> invZ;
    std::vector<Complex> AcoefZ;
    std::vector<Complex> alphaBC;
    std::vector<Complex> betaBC;
    // Поперечный член в условии Леонтовича: u₀ = α·u₁ + β·u₂ + γ,
    // γ = gammaBC[j]·(u_{j+1,0} − u_{j−1,0}). AcoefBC[j] — коэффициент при u₀
    // в уравнении узла m = 1 до исключения (он же множитель при γ в правой
    // части). См. sorStep и docs/model.md, §5.8.
    std::vector<Complex> gammaBC;
    std::vector<Complex> AcoefBC;
    std::vector<Complex> cpY;
    std::vector<Complex> invY;
    std::vector<Complex> AySub;
    std::vector<Complex> AySup;
    std::vector<std::vector<Complex>> dpBuf;
    std::vector<std::vector<Complex>> lineBuf;
    std::vector<std::vector<Complex>> dpYBuf;
    std::vector<std::vector<Complex>> lineYBuf;
    // Вклад крупного объекта на шаге: либо V = a·k0²·(n²−1)·f, либо
    // доля ячейки, занятая непрозрачным объектом (маска). Заполняются в
    // sorStep при включённом объекте; размер — ny×nz.
    std::vector<Complex> objectV;
    std::vector<float> objectMask;
    // Доля ячейки, занятая объектом на текущем шаге (середина шага по X).
    // Заполняется в sorStep для сбора источников отражённых проходов
    // (Δf = max(0, f_curr − f_prev)); размер — ny×nz.
    std::vector<float> objectFrac;
    std::shared_ptr<MgWorkspace> mg;
};

// Один шаг Кранка-Николсона с продольно-строчной релаксацией (line SOR).
// Возвращает число выполненных итераций.
int sorStep(const SolverConfig& cfg, double k0, double dx, const std::vector<double>& hx,
            const std::vector<double>& hy, const std::vector<double>& hyy, const PmlStretch& pml,
            Complex eta, const std::vector<Complex>& u, std::vector<Complex>& un,
            double& maxFieldAbs, bool& converged, Profile& prof, SorScratch& scratch,
            const std::atomic_bool* pause, const std::atomic_bool* cancel,
            const std::vector<ObjectGeometry>& objects = {},
            const std::vector<double>* hNode = nullptr, double xMid = 0.0);

} // namespace detail
} // namespace pwe
