#pragma once

#include "fft2.hpp"
#include "grid.hpp"
#include "internal.hpp"
#include "slice.hpp"
#include "solver.hpp"

#include <atomic>
#include <chrono>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// Контекст одного прогона PweSolver::run(), разбитый на этапы:
// подготовка и план проходов (run_setup.cpp), марш по X (run_step.cpp),
// отражения (run_reflect.cpp), цикл проходов (run_passes.cpp) и
// финализация (run_finalize.cpp). Наружу через solver.hpp не выводится.
namespace pwe {
namespace detail {

// Слой источников отражённого прохода: разреженное поле на базовой сетке,
// которое добавляется к полю следующего прохода в локальной координате
// injectS (локальная координата следующего прохода: для обратного — xMax − x,
// для прямого — x). Источник рождается на границе объекта, поэтому после
// понижения сетки ненулевых точек остаются сотни, а не ny·nz: плотный массив
// на каждый шаг марша внутри крупного объекта (тоннель под углом, МКД) давал
// гигабайты памяти уже на первом проходе.
struct SourceLayer {
    double injectS = 0.0;
    std::vector<std::pair<size_t, Complex>> entries;
};

// Заранее посчитанное событие отражения от границы объекта для одного
// прохода: точка xHit вдоль трассы, индекс ячейки активной сетки и
// геометрический коэффициент 0.25·R·exp(i·φ) (без поля). Используется,
// чтобы не пересчитывать пересечения луча с объектом и нормаль на каждом
// дробном шаге марша внутри диэлектрика: события сортируются по xHit, и шаг
// обрабатывает только узкую полосу [x, x+dx].
struct ReflectionEvent {
    double x = 0.0;
    size_t idx = 0;
    Complex coef;
};

struct ReflectionEventCache {
    bool valid = false;
    bool internal = false;
    int passIndex = -1;
    bool backward = false;
    int ny = 0;
    int nz = 0;
    double dy = 0.0;
    double dz = 0.0;
    std::vector<ReflectionEvent> events;
};

struct SolverRun {
    SolverRun(const SolverConfig& cfgIn, const std::atomic_bool* cancel,
              const PweSolver::ProgressFn& progress, const PweSolver::LiveFn& live,
              const std::atomic_bool* pause, std::atomic<double>* currentX,
              const PweSolver::ProgressInfoFn& progressInfo);

    SolverResult execute();

    // --- входы PweSolver::run ---
    const SolverConfig& cfgIn;
    const std::atomic_bool* cancel;
    const std::atomic_bool* pause;
    std::atomic<double>* currentX;
    const PweSolver::ProgressFn& progress;
    const PweSolver::LiveFn& live;
    const PweSolver::ProgressInfoFn& progressInfo;

    // --- результат, профиль, время ---
    SolverResult res;
    Clock::time_point tStart;
    Profile prof;

    // --- конфигурация прогона ---
    SolverConfig cfg;
    GridConfig grid;
    int ny = 0;
    int nz = 0;
    double dy = 0.0;
    double dz = 0.0;
    double k0 = 0.0;
    std::unique_ptr<FastCoreAffinity> affinity;

    // --- PML, объекты, план уточнения ---
    PmlAutoResult pmlInfo;
    std::vector<ObjectGeometry> objects;
    bool hasObjects = false;
    ObjectRefinement refinePlan;
    bool anyOpaque = false;
    bool anyDielectric = false;

    // --- источник и опорное поле ---
    SourceField source;
    double sourceTerrainH = 0.0;
    int refNy = 0;
    int refNz = 0;
    std::unique_ptr<Fft2D> refFft;
    std::vector<Complex> refSpectrum;
    double refDky = 0.0;
    double refDkz = 0.0;
    std::vector<double> refKPerp2;
    Complex eta;
    std::vector<Complex> refScratch;

    // --- сеточные блоки ---
    GridBlock baseBlock;
    GridBlock fineBlock;
    GridBlock* active = nullptr;
    bool adaptive = false;
    bool passAdaptive = false;
    bool fineActive = false;
    int objectRefineSteps = 0;

    // --- план проходов ---
    bool autoPasses = false;
    int requestedPasses = 1;
    bool multiPass = false;
    bool wideReflectCorr = false;
    bool pass3Possible = false;
    std::vector<double> passWeight;
    std::vector<double> pass1WorkCuts;
    std::vector<double> pass1WorkCum;
    double totalPassWeight = 0.0;

    // --- поле и его копии на базовой сетке ---
    std::vector<Complex> u;
    std::vector<Complex> un;
    std::vector<Complex> basePrev;
    std::vector<Complex> baseCurr;
    bool baseCurrValid = true;

    // --- срезы ---
    std::vector<double> targets;
    int crop = 0;
    int cny = 0;
    int cnz = 0;
    std::unique_ptr<SliceBuilder> sliceBuilder;
    std::vector<std::vector<Complex>> accumFields;
    std::vector<int> targetContrib;

    // --- марш по X ---
    size_t nextTarget = 0;
    double x = 0.0;
    int steps = 0;
    double totalIterations = 0.0;
    bool passHasLive = false;
    long passLiveFramesTotal = 0;

    // Локальное состояние текущего прохода/шага марша.
    double wideAccum = 0.0;
    double wideBatchMax = 0.0;
    double liveStep = 0.0;
    double nextLive = 0.0;
    double stepHint = 0.0;
    int okRun = 0;
    double lastFieldWarnX = 0.0;
    double lastSubdivLogX = 0.0;
    std::vector<Complex> injectBase;
    std::vector<Complex> injectFine;

    // --- диагностика марша ---
    double lastPmlGuardX = 0.0;
    double maxSlopeX = 0.0;
    double maxFieldSeen = 0.0;
    double failedStep = 0.0;
    int sorFailures = 0;
    int fieldFailures = 0;
    enum class MarchFailure {
        None,
        Sor,
        Field
    };
    MarchFailure lastFailure = MarchFailure::None;
    double lastFailureX = 0.0;
    std::string lastPeakDesc;
    bool lastPeakInPml = false;

    // --- многопроходное состояние ---
    std::vector<SourceLayer> reflectionSourcesA;
    std::vector<SourceLayer> reflectionSourcesB;
    std::vector<SourceLayer>* pendingSources = nullptr;
    double firstReflectionNorm = 0.0;
    int passesPerformed = 1;
    int passIndex = 1;
    bool passBackward = false;
    bool passCollectNext = false;
    double passSStart = 0.0;
    double passSEnd = 0.0;
    std::vector<SourceLayer>* passNextSources = nullptr;
    const std::vector<SourceLayer>* passInjLayers = nullptr;
    size_t passInjIdx = 0;
    std::vector<double> passWorkCuts;
    std::vector<double> passWorkCum;
    int autoEstimatedLeft = 2;
    double autoPrevRatio = 0.0;
    Clock::time_point tPassWall;
    std::vector<ObjectGeometry> passObjects;
    std::vector<bool> passTargetDone;
    double pass1LiveWork = 0.0;
    // Кэш событий отражения для плоского рельефа без фундамента по рельефу
    // (геометрия пересечений тогда не зависит от x).
    ReflectionEventCache reflectExternalCache;
    ReflectionEventCache reflectInternalCache;

    // --- итоги по всем проходам ---
    bool diverged = false;
    int totalStepsAll = 0;
    double totalIterAll = 0.0;
    double minDxAll = 0.0;
    double effectiveDxAll = 0.0;
    int totalSorFailures = 0;

    static constexpr double epsX = 1.0e-9;
    static constexpr double kMaxFieldAbs = 30.0;
    static constexpr double kRunawayFieldAbs = 1.0e4;
    static constexpr int kMaxRefinements = 2;
    static constexpr int kMaxSubdiv = 3;
    static constexpr int kMaxLiveFrames = 600;
    static constexpr double kCurvatureAnglePerStep = 0.22;

    // --- подготовка и план проходов (run_setup.cpp) ---
    void prepare();
    void preparePmlAndObjects();
    void logStart();
    void buildSourceAndReference();
    void prepareReferenceGrid();
    void setupBlocksAndPasses();
    void prepareField();
    void prepareMarchState();

    int liveWorkers() const { return liveWorkerCount(cfg, ny, nz); }
    void publishX(double xPhys) const
    {
        if (currentX)
            currentX->store(xPhys, std::memory_order_relaxed);
    }

    static bool objectNeedsPass(const ObjectGeometry& o, int passIndex);
    bool objectPairAllowsPass3() const;
    double reflectedWork(double lo, double hi) const;
    void computePassWeights();
    void computeReflectedPassWork();
    double pass1WorkDone(double xPhys) const;
    double pass1WorkFraction(double xPhys) const;
    void refreshTotalPassWeight();
    double weightedFraction(int idx, double localFrac) const;
    static double sourceLayersNorm(const std::vector<SourceLayer>& layers);
    void emitProgress(double fraction, const std::string& message, double passFraction) const;
    double passPhysX(double s) const { return passBackward ? (cfg.xMax - s) : s; }
    double passLocalFraction(int idx, double localX) const;

    // --- марш по X и отражения (run_step.cpp, run_reflect.cpp) ---
    bool marchPass(double dxStep);
    void flushWideAngle();
    bool targetOrLiveCrossAt(double xEnd) const;
    bool baseSyncNeededAt(double xEnd, bool onFine) const;
    void injectAtCurrent();
    void switchToFine();
    void switchToBase();
    std::pair<double, double> localObjectSpan(const ObjectGeometry& o) const;
    bool insidePassObject(double xx) const;
    double curvedStepLimit(double xx) const;
    double dielectricAxialStepLimit(double xx) const;
    double nextObjectBoundary(double xx) const;
    bool hasOpaquePassObject() const;
    bool fieldObjectAt(double xPhys) const;
    bool sourceObjectAt(double xPhys) const;
    void collectReflectionSources(GridBlock& blk, double xMidPhys, double xStart, double step,
                                  bool stepOnFine);
    void emitInternalReflection(GridBlock& blk, double xMidPhys, double step, bool stepOnFine);
    bool reflectionEventCacheUsable() const;
    void ensureReflectionEvents(bool internal, GridBlock& blk);
    void processCachedReflectionEvents(bool internal, GridBlock& blk, double xStart, double step,
                                       bool stepOnFine);
    void applyPmlFiltersAndGuard(GridBlock& blk, double xNew);
    void syncBaseField(bool stepOnFine, bool needBase);
    void captureTargetSlices(double xPrev);
    void emitLiveFrames(double xPrev);
    void emitMarchProgress(double maxAbs);
    void finishPassCapture();

    // --- цикл проходов (run_passes.cpp) ---
    void runPassLoop();
    bool configurePass();
    void prepareReflectedPassWork();
    void resetPassFieldState();
    void logPassStart();
    void computePassLiveFrames();
    bool marchWithRefinements();
    void updatePass1LiveWork();
    bool finishPass();

    // --- финализация (run_finalize.cpp) ---
    void finalize();
    std::string divergenceMessage() const;
    void logProfileAndSummary();
};

} // namespace detail
} // namespace pwe
