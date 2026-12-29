#include "solver.hpp"

#include "internal.hpp"
#include "logging.hpp"
#include "run.hpp"

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <utility>

namespace pwe {
namespace detail {

Complex groundImpedance(const SolverConfig& cfg)
{
    // Наша конвенция — e^{−iωt}, огибающая e^{+ik0x}. В ней условие
    // Леонтовича имеет вид ∂u/∂n = −i·k0·η·u (см. docs/model.md, §5.8).
    // Для горизонтальной поляризации (s-волна) η = √(ε−1); для
    // вертикальной (p-волна) в параксиальном пределе
    // η = √(ε−1)/ε = √n2/ε — это предел точного q_g/ε при малых углах
    // скольжения, где q_g ≈ k0·√(ε−1). Прежняя формула 1/√n2 давала
    // √(ε−1)/ε, умноженное на ε/(ε−1): на ε = 15 ошибка ~7 %, на ε = 5 —
    // 25 %, на ε = 2 — вдвое.
    const double omega = 2.0 * kPi * cfg.frequencyHz;
    const Complex epsG(cfg.epsR, cfg.sigma / (omega * kEps0));
    const Complex n2 = epsG - 1.0;
    if (std::abs(n2) < 1.0e-12)
        throw std::invalid_argument("Недопустимые параметры почвы (eps_r слишком близко к 1)");
    return (cfg.polarization == Polarization::Horizontal) ? std::sqrt(n2) : std::sqrt(n2) / epsG;
}

SolverRun::SolverRun(const SolverConfig& cfgIn, const std::atomic_bool* cancel,
                     const PweSolver::ProgressFn& progress, const PweSolver::LiveFn& live,
                     const std::atomic_bool* pause, std::atomic<double>* currentX,
                     const PweSolver::ProgressInfoFn& progressInfo)
    : cfgIn(cfgIn),
      cancel(cancel),
      pause(pause),
      currentX(currentX),
      progress(progress),
      live(live),
      progressInfo(progressInfo),
      tStart(Clock::now()),
      cfg(cfgIn),
      tPassWall(Clock::now())
{
    prof.on = (std::getenv("PWE_PROFILE") != nullptr);
}

SolverResult SolverRun::execute()
{
    try {
        prepare();
        runPassLoop();
        finalize();
    } catch (const std::exception& e) {
        res.ok = false;
        res.error = e.what();
    } catch (...) {
        res.ok = false;
        res.error = "Неизвестная ошибка расчёта";
    }

    const auto tEnd = std::chrono::steady_clock::now();
    res.elapsedSec = std::chrono::duration<double>(tEnd - tStart).count();
    logProfileAndSummary();
    return std::move(res);
}

} // namespace detail

SolverResult PweSolver::run(const SolverConfig& cfgIn, const std::atomic_bool* cancel,
                            const PweSolver::ProgressFn& progress, const PweSolver::LiveFn& live,
                            const std::atomic_bool* pause, std::atomic<double>* currentX,
                            const PweSolver::ProgressInfoFn& progressInfo) const
{
    detail::SolverRun run(cfgIn, cancel, progress, live, pause, currentX, progressInfo);
    return run.execute();
}

} // namespace pwe
