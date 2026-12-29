#include "internal.hpp"
#include "logging.hpp"
#include "run.hpp"
#include "solver.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <sstream>
#include <string>

namespace pwe {
namespace detail {

void SolverRun::finalize()
{
    res.steps = totalStepsAll;
    res.reflectionPassesUsed = passesPerformed;
    res.wideAngleCalls = prof.wideCalls;
    res.wideAngleSec = prof.wide;
    res.liveSec = prof.live;
    res.liveFrames = prof.liveFrames;
    res.objectRefineSteps = objectRefineSteps;
    res.avgSorIterations = (totalStepsAll > 0) ? totalIterAll / totalStepsAll : 0.0;
    res.sorFailures = totalSorFailures;
    res.effectiveDx = effectiveDxAll;
    res.minDx = minDxAll;
    res.ok = !res.canceled;

    // Итоговые срезы многопроходного расчёта: поле уже просуммировано
    // по пройденным проходам с нужными фазовыми множителями. При остановке
    // (как и при расходимости) отдаём срезы, до которых марш успел дойти:
    // иначе пользователь после долгого счёта получал бы только последний
    // живой кадр, хотя поля на пройденных дальностях уже накоплены.
    if (multiPass) {
        for (size_t k = 0; k < targets.size(); ++k) {
            if (targetContrib[k] == 0)
                continue;
            const auto tCap = Clock::now();
            res.slices.push_back(sliceBuilder->build(targets[k], 0.0, true, true, &accumFields[k]));
            res.fieldExcessDb = std::max(res.fieldExcessDb, res.slices.back().fieldExcessDb);
            prof.capture += since(tCap);
            ++prof.captures;
        }
    }

    if (diverged) {
        res.ok = false;
        // Срезы до места отказа уже посчитаны и достоверны: отдаём их как
        // частичный результат, а не выбрасываем. Иначе после двух часов
        // счёта пользователь не видит вообще ничего.
        res.fieldExcessDb = -1.0e300;
        res.error = divergenceMessage();
    }
}

std::string SolverRun::divergenceMessage() const
{
    const double failurePhysX = passPhysX(lastFailureX);
    char msg[768];
    if (lastFailure == MarchFailure::Field) {
        // Итерации сошлись, но поле выросло до заведомо счётного
        // разгона: это не несходимость SOR и уже не каустика.
        const double seenDb = (maxFieldSeen > 0.0) ? 20.0 * std::log10(maxFieldSeen) : 0.0;
        if (lastPeakInPml) {
            std::snprintf(msg, sizeof(msg),
                          "Поле разошлось на дальности %.0f м: |u| достигло %.0f дБ. "
                          "Пик — в поглощающем слое PML, то есть это счётная "
                          "неустойчивость границы области, а не рельеф. Трасса "
                          "остановлена, срезы до этого места сохранены. Попробуйте "
                          "уменьшить «Шаг по X» ещё вдвое или увеличить ширину PML.",
                          failurePhysX, seenDb);
        } else {
            const double capDb = 20.0 * std::log10(kRunawayFieldAbs);
            std::snprintf(msg, sizeof(msg),
                          "Поле разошлось на дальности %.0f м: |u| достигло %.0f дБ "
                          "(жёсткий предел %.0f дБ к пику источника). Трасса остановлена "
                          "после попыток продолжить с меньшим шагом, срезы до этого места "
                          "сохранены. Проверьте амплитуду и полуширину препятствия: для "
                          "количественных оценок нужен |dh/dy| не больше 0.5.",
                          failurePhysX, seenDb, capDb);
        }
    } else if (lastFailure == MarchFailure::Sor) {
        // Итерации SOR не сошлись даже на восьмой доле шага: решение
        // шага не найдено, поэтому говорить «поле выросло до N дБ»
        // бессмысленно.
        std::snprintf(msg, sizeof(msg),
                      "Итерации SOR не сходятся на дальности %.0f м даже при шаге по X = "
                      "%.3g мм (номинальный шаг %.2f м): наклон рельефа вдоль трассы "
                      "%.2f для такой сетки слишком крут. Уменьшите «Шаг по X» или "
                      "увеличьте полуширину препятствия.",
                      failurePhysX, failedStep * 1000.0, res.effectiveDx, maxSlopeX);
    } else {
        const double excessDb = (maxFieldSeen > 0.0) ? 20.0 * std::log10(maxFieldSeen) : 0.0;
        std::snprintf(msg, sizeof(msg),
                      "Поле разошлось: |u| выросло до %.0f дБ на дальности %.0f м при "
                      "шаге по X = %.3f м (номинальный %.2f м). Наклон рельефа вдоль "
                      "трассы достигает %.2f. Уменьшите «Шаг по X» или увеличьте "
                      "полуширину препятствия.",
                      excessDb, failurePhysX, failedStep, res.effectiveDx, maxSlopeX);
    }
    std::string text = msg;
    if (!lastPeakDesc.empty())
        text += " Пик поля: " + lastPeakDesc + ".";
    return text;
}

void SolverRun::logProfileAndSummary()
{
    if (prof.on) {
        const double work = prof.coef + prof.alloc + prof.zPass + prof.yPass + prof.edges +
                            prof.terrain + prof.live + prof.capture + prof.source + prof.setup +
                            prof.wide + prof.slope;
        std::fprintf(
            stderr,
            "[PWE_PROFILE] %.2f с: SOR %.2f (коэф. %.2f, буферы %.2f, Z %.2f, "
            "Y %.2f, края %.2f) | рельеф %.2f | анимация %.2f (%ld кадров) | "
            "срезы %.2f (%ld: БПФ %.2f, ячейки %.2f) | "
            "широкоугольная коррекция %.2f | наклон (спектр) %.2f | источник %.2f | прочее %.2f | "
            "итераций %ld, вызовов SOR %ld, сетка %dx%d, потоков %d\n",
            res.elapsedSec, prof.coef + prof.alloc + prof.zPass + prof.yPass + prof.edges,
            prof.coef, prof.alloc, prof.zPass, prof.yPass, prof.edges, prof.terrain, prof.live,
            prof.liveFrames, prof.capture, prof.captures, prof.refFft, prof.cells, prof.wide,
            prof.slope, prof.source, res.elapsedSec - work, prof.iters, prof.sorCalls, cfg.grid.ny,
            cfg.grid.nz, res.threads);
        std::fflush(stderr);
    }

    {
        std::ostringstream os;
        os << "Решатель: завершён; ok=" << (res.ok ? 1 : 0)
           << ", отменён=" << (res.canceled ? 1 : 0) << ", шагов=" << res.steps
           << ", SOR=" << res.avgSorIterations << " итер./шаг"
           << ", дроблений=" << res.refinedSteps << ", minDx=" << res.minDx
           << " м, effectiveDx=" << res.effectiveDx << " м, срезов=" << res.slices.size()
           << ", время=" << res.elapsedSec << " с";
        if (res.pmlGuardEvents > 0)
            os << ", PML-предохранитель: " << res.pmlGuardEvents << " шаг(ов), " << res.pmlGuardHits
               << " гашений столбцов/полос";
        if (!res.ok && !res.error.empty())
            os << "; ошибка: " << res.error;
        pwe::logging::write(res.ok ? "INFO" : "WARN", os.str());
    }
}

} // namespace detail
} // namespace pwe
