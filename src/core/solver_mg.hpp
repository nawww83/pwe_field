#pragma once

#include "solver_internal.hpp"

#include <atomic>
#include <memory>
#include <vector>

namespace pwe {
namespace detail {

// Предобусловливатель Кранка–Николсона: геометрический V-цикл
// (Line-Z + Line-Y сглаживание) внутри BiCGSTAB. Рабочие буферы и
// коэффициенты грубых уровней переиспользуются между шагами по X.
class MgWorkspace {
public:
    MgWorkspace();
    ~MgWorkspace();
    MgWorkspace(const MgWorkspace&) = delete;
    MgWorkspace& operator=(const MgWorkspace&) = delete;

    // Решить шаг CN A·un = B·u для диэлектрического объекта. un на входе —
    // начальное приближение (обычно поле предыдущего шага). Возвращает
    // converged=true, если невязка достигла cfg.sorTol.
    bool solveDielectricStep(const SolverConfig& cfg, double k0, double dx,
                             const std::vector<double>& hx, const std::vector<double>& hy,
                             const std::vector<double>& hyy, const PmlStretch& pml, Complex eta,
                             const std::vector<Complex>& u, std::vector<Complex>& un,
                             const std::vector<Complex>& objectV,
                             const std::vector<float>& objectMask, bool hasObject, bool hasMask,
                             const SorScratch& scratch, int maxWorkers, double& maxFieldAbs,
                             bool& converged, long& iterations, const std::atomic_bool* pause,
                             const std::atomic_bool* cancel);

private:
    struct Impl;
    std::unique_ptr<Impl> m_impl;
};

} // namespace detail
} // namespace pwe
