#include "internal.hpp"
#include "logging.hpp"
#include "run.hpp"
#include "solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace pwe {
namespace detail {

void SolverRun::runPassLoop()
{
    if (multiPass) {
        std::ostringstream os;
        if (autoPasses) {
            os << "Решатель: учёт отражений от объекта включён; режим авто (до " << requestedPasses
               << " проходов, порог нормы источников " << (kAutoReflectionNormRatio * 100.0)
               << "% от первого отражения)";
        } else {
            os << "Решатель: учёт отражений от объекта включён; проходов=" << requestedPasses
               << (requestedPasses >= 2 ? " (прямой + обратный" : "")
               << (requestedPasses >= 3 ? " + прямой)" : (requestedPasses >= 2 ? ")" : ""));
        }
        pwe::logging::event(os.str());
    }

    for (passIndex = 1; passIndex <= requestedPasses; ++passIndex) {
        if (!configurePass())
            break;

        prepareReflectedPassWork();
        resetPassFieldState();
        logPassStart();
        computePassLiveFrames();
        marchWithRefinements();
        updatePass1LiveWork();

        totalStepsAll += steps;
        totalIterAll += totalIterations;
        minDxAll = std::min(minDxAll, res.minDx);
        effectiveDxAll = std::min(effectiveDxAll, res.effectiveDx);
        totalSorFailures += sorFailures;
        passesPerformed = passIndex;
        if (finishPass())
            break;
        if (diverged || res.canceled)
            break;
    }
}

bool SolverRun::configurePass()
{
    passBackward = (passIndex % 2 == 0);
    passAdaptive = adaptive && (passIndex == 1);
    passSStart = passBackward ? 0.0 : cfg.x0;
    passSEnd = passBackward ? (cfg.xMax - cfg.x0) : cfg.xMax;
    passCollectNext = multiPass && passIndex < requestedPasses;
    passNextSources = nullptr;
    passInjLayers = nullptr;
    passInjIdx = 0;
    if (multiPass) {
        if (passIndex == 1) {
            reflectionSourcesA.clear();
            passNextSources = &reflectionSourcesA;
        } else {
            if (!pendingSources || pendingSources->empty())
                return false;
            std::sort(
                pendingSources->begin(), pendingSources->end(),
                [](const SourceLayer& a, const SourceLayer& b) { return a.injectS < b.injectS; });
            passSStart = std::max(passSStart, pendingSources->front().injectS);
            passInjLayers = pendingSources;
            if (passIndex < requestedPasses) {
                std::vector<SourceLayer>* next = (pendingSources == &reflectionSourcesA)
                                                     ? &reflectionSourcesB
                                                     : &reflectionSourcesA;
                next->clear();
                passNextSources = next;
            }
        }
    }
    active = &baseBlock;
    fineActive = false;
    passObjects.clear();
    if (!multiPass || passIndex == 1) {
        passObjects = objects;
    } else {
        // В отражённых проходах диэлектрик остаётся средой для шага
        // поля: внутренняя волна распространяется в нём с фазой,
        // поглощением и преломлением (это нужно для многократных
        // отражений внутри объекта). Непрозрачные объекты для шага
        // поля по-прежнему прозрачны — их вклад задаётся источником
        // на границе, который должен беспрепятственно выйти наружу.
        for (const ObjectGeometry& o : objects) {
            if (!o.opaque && std::norm(o.n2minus1) > 0.0) {
                passObjects.push_back(o);
            } else if (passIndex < requestedPasses && objectNeedsPass(o, passIndex)) {
                ObjectGeometry transparent = o;
                transparent.opaque = false;
                transparent.n2minus1 = Complex(0.0, 0.0);
                passObjects.push_back(transparent);
            }
        }
    }
    return true;
}

void SolverRun::prepareReflectedPassWork()
{
    computeReflectedPassWork();
}

void SolverRun::resetPassFieldState()
{
    x = passSStart;
    publishX(passPhysX(x));
    steps = 0;
    totalIterations = 0.0;
    nextTarget = 0;
    passTargetDone.assign(targets.size(), false);
    if (multiPass && passIndex > 1) {
        if (passBackward) {
            // Обратный проход начинается с первого источника и идёт в
            // сторону уменьшения физической x: срезы правее начала
            // (за объектом по дальности) он не пересечёт — вклад нулевой.
            const double startPhys = passPhysX(passSStart);
            for (size_t k = 0; k < targets.size(); ++k) {
                if (startPhys < targets[k] - epsX) {
                    passTargetDone[k] = true;
                    ++targetContrib[k];
                }
            }
        } else {
            // Прямой отражённый проход начинается с первого источника:
            // срезы левее начала в его марш не попадают.
            for (size_t k = 0; k < targets.size(); ++k) {
                if (targets[k] < passSStart - epsX) {
                    passTargetDone[k] = true;
                    ++targetContrib[k];
                }
            }
        }
    }
    if (passIndex == 1) {
        u = source.field;
    } else {
        u.assign(static_cast<size_t>(baseBlock.ny) * static_cast<size_t>(baseBlock.nz),
                 Complex(0.0, 0.0));
    }
    un = u;
    basePrev = u;
    baseCurr = u;
    baseCurrValid = true;
    lastFailure = MarchFailure::None;
    lastFailureX = passSStart;
    lastPmlGuardX = passSStart - 1.0e9;
    maxFieldSeen = 0.0;
    failedStep = 0.0;
    sorFailures = 0;
    fieldFailures = 0;
    lastPeakDesc.clear();
    lastPeakInPml = false;

    // Начальное переключение сетки, если объект начинается у начала
    // прохода.
    if (passAdaptive && !fineActive && x <= passSStart + epsX && insidePassObject(x))
        switchToFine();
}

void SolverRun::logPassStart()
{
    {
        std::ostringstream os;
        os << "Решатель: проход " << passIndex;
        if (autoPasses)
            os << " (авто)";
        else if (requestedPasses > 1)
            os << "/" << requestedPasses;
        os << " начат: " << (passBackward ? "обратный" : "прямой") << ", x "
           << passPhysX(passSStart) << " → " << passPhysX(passSEnd) << " м";
        if (passInjLayers) {
            size_t points = 0;
            for (const SourceLayer& layer : *passInjLayers)
                points += layer.entries.size();
            os << "; слоёв-источников=" << passInjLayers->size() << " (точек=" << points << ")";
        }
        pwe::logging::event(os.str());
    }
}

void SolverRun::computePassLiveFrames()
{
    tPassWall = Clock::now();
    passHasLive =
        live && (!multiPass || (passIndex == 1 && !passBackward)) && passSEnd > passSStart;
    passLiveFramesTotal = 0;
    if (passHasLive) {
        const double liveStep = std::max(1.0, (passSEnd - passSStart) / kMaxLiveFrames);
        for (double nx = passSStart + liveStep; nx < passSEnd - epsX; nx += liveStep)
            ++passLiveFramesTotal;
    }
}

bool SolverRun::marchWithRefinements()
{
    diverged = false;
    res.effectiveDx = cfg.dx;
    res.minDx = cfg.dx;
    for (int attempt = 0;; ++attempt) {
        diverged = marchPass(res.effectiveDx);
        if (!diverged || res.canceled)
            break;
        if (attempt >= kMaxRefinements)
            break;

        const double failedAtLocal = lastFailureX;
        const double failedAt = passPhysX(failedAtLocal);
        const double failedLocalFrac = passLocalFraction(passIndex, failedAtLocal);
        const double failedFraction = weightedFraction(passIndex, failedLocalFrac);
        {
            std::ostringstream os;
            if (lastFailure == MarchFailure::Field) {
                os << "Поле на " << failedAt
                   << " м: |u| = " << (20.0 * std::log10(std::max(maxFieldSeen, 1.0e-30)))
                   << " дБ превысило жёсткий предел " << (20.0 * std::log10(kRunawayFieldAbs))
                   << " дБ";
                if (!lastPeakDesc.empty())
                    os << " (" << lastPeakDesc << ")";
            } else {
                os << "Шаг по X не сошёлся на " << failedAt << " м даже после дробления ("
                   << res.refinedSteps << " дроблений, последний шаг " << failedStep
                   << " м, minDx=" << res.minDx << " м)";
            }
            os << "; продолжаю с этого места с шагом " << (res.effectiveDx * 0.5) << " м (пройдено "
               << (failedFraction * 100.0) << "%)";
            pwe::logging::warn(os.str());
        }

        // Поле u и срез уже стоят на x: меняем только шаг.
        res.effectiveDx *= 0.5;
        res.minDx = res.effectiveDx;
        sorFailures = 0;
        fieldFailures = 0;
        maxFieldSeen = 0.0;

        if (progress || progressInfo) {
            char note[192];
            if (!multiPass) {
                std::snprintf(note, sizeof(note), "Шаг по X уменьшен до %.3f м, продолжаю с %.1f м",
                              res.effectiveDx, failedAt);
            } else if (autoPasses) {
                std::snprintf(note, sizeof(note),
                              "Проход %d/авто: шаг по X уменьшен до %.3f м, продолжаю с %.1f м",
                              passIndex, res.effectiveDx, failedAt);
            } else {
                std::snprintf(note, sizeof(note),
                              "Проход %d/%d: шаг по X уменьшен до %.3f м, продолжаю с %.1f м",
                              passIndex, requestedPasses, res.effectiveDx, failedAt);
            }
            emitProgress(failedFraction, note, failedLocalFrac);
        }
    }
    return diverged;
}

void SolverRun::updatePass1LiveWork()
{
    // Замер работы живой карты за первый проход переносим в вес
    // прохода для многопроходного расчёта: остаток после него будет
    // считаться от уже накопленной доли без скачка.
    if (passIndex == 1 && passHasLive && prof.liveFrames > 0 && prof.live > 0.0 &&
        passWeight[1] > 0.0) {
        const double wallSec = std::chrono::duration<double>(Clock::now() - tPassWall).count();
        const double nonLiveSec = wallSec - prof.live;
        if (nonLiveSec > 0.0) {
            const double secPerWork = nonLiveSec / passWeight[1];
            if (secPerWork > 0.0) {
                const long framesTotal = std::max<long>(passLiveFramesTotal, prof.liveFrames);
                const double livePerFrame = prof.live / static_cast<double>(prof.liveFrames);
                pass1LiveWork = livePerFrame * framesTotal / secPerWork;
            }
        }
    }
}

bool SolverRun::finishPass()
{
    if (multiPass) {
        std::vector<SourceLayer>* outgoing = passNextSources;
        const size_t generated = outgoing ? outgoing->size() : 0;
        std::ostringstream os;
        os << "Решатель: проход " << passIndex;
        if (autoPasses)
            os << " (авто)";
        else
            os << "/" << requestedPasses;
        os << " завершён";
        if (passCollectNext)
            os << "; слоёв-источников=" << generated;
        if (autoPasses && passIndex >= 2 && outgoing && !outgoing->empty() &&
            firstReflectionNorm > 0.0) {
            const double ratio = sourceLayersNorm(*outgoing) / firstReflectionNorm;
            os << "; норма следующих=" << (ratio * 100.0) << "% от первого отражения";
        }
        pwe::logging::event(os.str());

        if (passCollectNext && outgoing && outgoing->empty()) {
            if (passIndex == 1) {
                pwe::logging::event("Решатель: источников отражения не возникло; "
                                    "отражённые проходы пропущены");
                for (int k = 2; k <= requestedPasses; ++k)
                    passWeight[static_cast<size_t>(k)] = 0.0;
                refreshTotalPassWeight();
                emitProgress(1.0, "Отражения: источников не возникло", 1.0);
            } else {
                std::ostringstream skip;
                skip << "Решатель: источников следующего отражения не возникло; проход "
                     << (passIndex + 1) << " пропущен";
                if (autoPasses)
                    skip << " (авто-режим завершён)";
                pwe::logging::event(skip.str());
                for (int k = passIndex + 1; k <= requestedPasses; ++k)
                    passWeight[static_cast<size_t>(k)] = 0.0;
                refreshTotalPassWeight();
                if (autoPasses)
                    emitProgress(1.0, "Авто: источников отражения больше нет", 1.0);
                else if (passIndex == 2 && requestedPasses == 3)
                    emitProgress(1.0, "Повторное отражение: источников не возникло", 1.0);
                else
                    emitProgress(1.0, "Отражения: источников не возникло", 1.0);
            }
            return true;
        }
        if (passIndex == 1) {
            firstReflectionNorm = sourceLayersNorm(reflectionSourcesA);
        } else if (autoPasses && passCollectNext && outgoing && !outgoing->empty()) {
            const double nextNorm = sourceLayersNorm(*outgoing);
            const double ratio = (firstReflectionNorm > 0.0) ? nextNorm / firstReflectionNorm : 0.0;
            if (ratio <= kAutoReflectionNormRatio) {
                std::ostringstream stopped;
                stopped << "Решатель: авто-проходы остановлены после прохода " << passIndex
                        << ": норма источников следующего прохода " << (ratio * 100.0)
                        << "% от первого отражения (порог " << (kAutoReflectionNormRatio * 100.0)
                        << "%)";
                pwe::logging::event(stopped.str());
                for (int k = passIndex + 1; k <= requestedPasses; ++k)
                    passWeight[static_cast<size_t>(k)] = 0.0;
                refreshTotalPassWeight();
                autoEstimatedLeft = 0;
                emitProgress(1.0, "Авто: отражения сошлись", 1.0);
                return true;
            }
            // Оценка числа оставшихся проходов по спаду нормы
            // источников. После прохода 2 спада ещё не с чем
            // сравнить, поэтому берём типичный шаг ~0,25; дальше
            // отношение соседних норм уточняется по факту. Это
            // только подсказка для ETA: расчёт по-прежнему идёт до
            // порога 2 % или предела проходов.
            double q = 0.25;
            if (autoPrevRatio > 0.0 && ratio > 0.0) {
                q = std::clamp(ratio / autoPrevRatio, 0.05, 0.95);
            }
            int m = 1;
            if (ratio > kAutoReflectionNormRatio) {
                const double v = std::log(kAutoReflectionNormRatio / ratio) / std::log(q);
                m = std::max(1, static_cast<int>(std::ceil(v - 1.0e-12)));
            }
            const int remainingPasses = std::max(0, requestedPasses - passIndex);
            m = std::clamp(m, 1, std::max(1, remainingPasses));
            // m — сколько ещё проходов включая ближайший; после
            // ближайшего останется m - 1.
            autoEstimatedLeft = std::max(0, m - 1);
            autoPrevRatio = ratio;
        }
        if (autoPasses && passIndex == requestedPasses) {
            std::ostringstream cap;
            if (requestedPasses < kAutoReflectionMaxPasses)
                cap << "Решатель: авто-режим завершён после " << requestedPasses
                    << " проходов (дальнейшие отражения для данной геометрии "
                       "не возникают)";
            else
                cap << "Решатель: авто-режим достиг предела " << requestedPasses
                    << " проходов; дальнейшие отражения не учитываются";
            pwe::logging::event(cap.str());
        }
        pendingSources = passNextSources;
    }
    return false;
}

} // namespace detail
} // namespace pwe
