#include "fft2.hpp"
#include "grid.hpp"
#include "internal.hpp"
#include "logging.hpp"
#include "run.hpp"
#include "slice.hpp"
#include "solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace pwe {
namespace detail {

void SolverRun::switchToFine()
{
    const auto tSwitch = Clock::now();
    const int workers = std::max(1, liveWorkers());
    std::vector<Complex> fine;
    resampleGridField(u, baseBlock.ny, baseBlock.nz, fine, fineBlock.ny, fineBlock.nz, workers);
    zeroFieldEdges(fine, fineBlock.ny, fineBlock.nz);
    // Нижняя строка m = 0 после интерполяции на новую сетку должна
    // удовлетворять дискретному условию Леонтовича с шагом fineBlock.dz.
    fineBlock.sampleStepTerrain(passPhysX(x), prof);
    if (passBackward) {
        for (double& hxv : fineBlock.hx)
            hxv = -hxv;
    }
    detail::applyGroundBoundary(fineBlock.cfg, k0, fineBlock.pml, eta, fineBlock.hx, fineBlock.hy,
                                fine);
    u.swap(fine);
    un = u;
    basePrev = baseCurr;
    active = &fineBlock;
    fineActive = true;
    {
        std::ostringstream os;
        os << "Решатель: уточнение сетки включено на x=" << passPhysX(x) << " м: " << fineBlock.ny
           << "×" << fineBlock.nz << ", dy=" << fineBlock.dy << " м, dz=" << fineBlock.dz
           << " м (фактор ×" << refinePlan.scale << ")";
        pwe::logging::event(os.str());
    }
    prof.setup += since(tSwitch);
}

void SolverRun::switchToBase()
{
    const auto tSwitch = Clock::now();
    const int workers = std::max(1, liveWorkers());
    if (!baseCurrValid) {
        resampleGridField(u, fineBlock.ny, fineBlock.nz, baseCurr, baseBlock.ny, baseBlock.nz,
                          workers, k0, baseBlock.dy, baseBlock.dz);
        zeroFieldEdges(baseCurr, baseBlock.ny, baseBlock.nz);
        baseCurrValid = true;
    }
    // На шаге выхода из объекта baseCurr уже совпадает с пониженным
    // полем на текущей x — второй спектральный перенос не нужен.
    std::vector<Complex> base = baseCurr;
    u.swap(base);
    un = u;
    active = &baseBlock;
    fineActive = false;
    {
        std::ostringstream os;
        os << "Решатель: возврат на базовую сетку " << baseBlock.ny << "×" << baseBlock.nz
           << " на x=" << passPhysX(x) << " м (после объекта)";
        pwe::logging::event(os.str());
    }
    prof.setup += since(tSwitch);
}

std::pair<double, double> SolverRun::localObjectSpan(const ObjectGeometry& o) const
{
    double a = passBackward ? (cfg.xMax - o.maxX) : o.minX;
    double b = passBackward ? (cfg.xMax - o.minX) : o.maxX;
    a = std::clamp(a, passSStart, passSEnd);
    b = std::clamp(b, passSStart, passSEnd);
    return std::pair<double, double>(a, b);
}

bool SolverRun::insidePassObject(double xx) const
{
    for (const ObjectGeometry& o : passObjects) {
        const auto [a, b] = localObjectSpan(o);
        if (xx >= a - epsX && xx < b - epsX)
            return true;
    }
    return false;
}

// Допустимый поворот нормали в пределах одного шага по X для
// искривлённого объекта. Для шара R шаг ограничен дугой, на которой
// нормаль поворачивается не более чем на этот угол:
//   R·(1 − cos θmax) ≈ R·θmax²/2.
// Для слабо искривлённых и плоских поверхностей ограничение не
// накладывается; снизу шаг ограничен λ/30, чтобы очень малые радиусы
// не дробили марш бесконечно.

double SolverRun::curvedStepLimit(double xx) const
{
    double limit = std::numeric_limits<double>::infinity();
    for (const ObjectGeometry& o : objects) {
        if (!objectNeedsPass(o, passIndex))
            continue;
        const auto [a, b] = localObjectSpan(o);
        if (xx < a - epsX || xx >= b - epsX)
            continue;
        const double radius = objectCurvatureRadiusAlongX(o);
        if (!std::isfinite(radius) || !(radius > 0.0))
            continue;
        double stepCurv = radius * (1.0 - std::cos(kCurvatureAnglePerStep));
        stepCurv = std::max(stepCurv, res.wavelength / 30.0);
        limit = std::min(limit, stepCurv);
    }
    return limit;
}

double SolverRun::dielectricAxialStepLimit(double xx) const
{
    double limit = std::numeric_limits<double>::infinity();
    for (const ObjectGeometry& o : passObjects) {
        if (!o.enabled || o.opaque)
            continue;
        const auto [a, b] = localObjectSpan(o);
        if (xx < a - epsX || xx >= b - epsX)
            continue;
        limit = std::min(limit, objectAxialStepLimit(o, res.wavelength, cfg.grid.qualityDiv));
    }
    return limit;
}

double SolverRun::nextObjectBoundary(double xx) const
{
    double dist = 1.0e30;
    for (const ObjectGeometry& o : objects) {
        const auto [a, b] = localObjectSpan(o);
        if (a > xx + epsX)
            dist = std::min(dist, a - xx);
        if (b > xx + epsX)
            dist = std::min(dist, b - xx);
    }
    return dist;
}

bool SolverRun::hasOpaquePassObject() const
{
    for (const ObjectGeometry& o : passObjects) {
        if (o.opaque)
            return true;
    }
    return false;
}

bool SolverRun::fieldObjectAt(double xPhys) const
{
    for (const ObjectGeometry& o : passObjects) {
        if (xPhys >= o.minX && xPhys <= o.maxX)
            return true;
    }
    return false;
}

bool SolverRun::sourceObjectAt(double xPhys) const
{
    for (const ObjectGeometry& o : objects) {
        if (objectNeedsPass(o, passIndex) && xPhys >= o.minX && xPhys <= o.maxX)
            return true;
    }
    return false;
}

void SolverRun::flushWideAngle()
{
    if (cfg.wideAngle && wideAccum > 0.0) {
        active->applyWideAngle(u, wideAccum, prof);
        wideAccum = 0.0;
        // На базовой сетке baseCurr хранит поле на текущем узле x:
        // после сброса оно должно совпадать с уже скорректированным u.
        if (active == &baseBlock && baseCurrValid && baseCurr.size() == u.size())
            baseCurr = u;
    }
}

bool SolverRun::targetOrLiveCrossAt(double xEnd) const
{
    bool cross = false;
    if (!multiPass) {
        cross = nextTarget < targets.size() && xEnd >= targets[nextTarget] - epsX;
    } else {
        const double pPrev = passPhysX(x);
        const double pNew = passPhysX(xEnd);
        const double lo = std::min(pPrev, pNew);
        const double hi = std::max(pPrev, pNew);
        for (size_t k = 0; k < targets.size(); ++k) {
            if (passTargetDone[k])
                continue;
            const double t = targets[k];
            if (t >= lo - epsX && t <= hi + epsX) {
                cross = true;
                break;
            }
        }
    }
    if (!cross && live && liveStep > 0.0 && (!multiPass || (passIndex == 1 && !passBackward)) &&
        nextLive < passSEnd - epsX && nextLive <= xEnd + epsX)
        cross = true;
    return cross;
}

bool SolverRun::baseSyncNeededAt(double xEnd, bool onFine) const
{
    const bool cross = targetOrLiveCrossAt(xEnd);
    if (onFine)
        return cross || (passAdaptive && xEnd < passSEnd - epsX && !insidePassObject(xEnd));
    return cross;
}

void SolverRun::injectAtCurrent()
{
    if (!multiPass || !passInjLayers)
        return;
    if (passInjIdx < passInjLayers->size() && (*passInjLayers)[passInjIdx].injectS <= x + epsX)
        flushWideAngle();
    bool any = false;
    while (passInjIdx < passInjLayers->size() && (*passInjLayers)[passInjIdx].injectS <= x + epsX) {
        if (!any) {
            std::fill(injectBase.begin(), injectBase.end(), Complex(0.0, 0.0));
            any = true;
        }
        const SourceLayer& layer = (*passInjLayers)[passInjIdx];
        for (const std::pair<size_t, Complex>& e : layer.entries)
            injectBase[e.first] += e.second;
        ++passInjIdx;
    }
    if (!any)
        return;
    smoothSourceField(injectBase, baseBlock.ny, baseBlock.nz);
    zeroFieldEdges(injectBase, baseBlock.ny, baseBlock.nz);
    if (fineActive) {
        resampleGridField(injectBase, baseBlock.ny, baseBlock.nz, injectFine, fineBlock.ny,
                          fineBlock.nz, std::max(1, liveWorkers()));
        zeroFieldEdges(injectFine, fineBlock.ny, fineBlock.nz);
        for (size_t i = 0; i < u.size(); ++i)
            u[i] += injectFine[i];
    } else {
        for (size_t i = 0; i < u.size(); ++i)
            u[i] += injectBase[i];
    }
    for (size_t i = 0; i < baseCurr.size(); ++i)
        baseCurr[i] += injectBase[i];
    if (x <= passSStart + epsX) {
        for (size_t i = 0; i < basePrev.size(); ++i)
            basePrev[i] += injectBase[i];
    }
}

void SolverRun::applyPmlFiltersAndGuard(GridBlock& blk, double xNew)
{
    const int pmlW = std::max(0, blk.pmlWidth);
    const int pmlTopZ = blk.nz - pmlW;
    // Сеточная «шахматка» в верхнем PML: короткие моды
    // гасятся пятиточечным фильтром внутри поглощающего слоя.
    detail::filterPmlCheckerboard(u, blk.ny, blk.nz, pmlW, blk.pmlFilterBuf);
    // Предохранитель пассивности PML: гасит разгон в слое, не
    // трогая рабочую область (см. detail::applyPmlGuard). Размеры
    // сетки он проверяет сам и молчит, если слоя нет.
    const detail::PmlGuardStats gs = detail::applyPmlGuard(u, blk.ny, blk.nz, pmlW, pmlTopZ);
    if (gs.columns > 0) {
        ++res.pmlGuardEvents;
        res.pmlGuardHits += gs.columns;
    }
    if (gs.columns > 0 && (xNew)-lastPmlGuardX >= 10.0) {
        const double xAtPhys = passPhysX(xNew);
        std::ostringstream os;
        os << "PML на " << xAtPhys << " м: ";
        if (gs.nonFinite)
            os << "нечисловое поле в слое обнулено";
        else
            os << "разгон в слое: поле в слое выше максимума рабочей линии на "
               << (20.0 * std::log10(gs.worstRatio)) << " дБ (×" << gs.worstRatio << ")";
        os << " в столбцах: " << gs.columns
           << " — избыток погашен в слое, рабочая область не тронута";
        if (gs.floored)
            os << " (опора — нижний предел: вход в столбцах ниже порога)";
        pwe::logging::warn(os.str());
        lastPmlGuardX = xNew;
    }
}

void SolverRun::syncBaseField(bool stepOnFine, bool needBase)
{
    if (stepOnFine) {
        ++objectRefineSteps;
        if (needBase) {
            const int workers = std::max(1, liveWorkers());
            if (baseCurrValid) {
                basePrev = baseCurr;
            } else {
                resampleGridField(un, fineBlock.ny, fineBlock.nz, basePrev, baseBlock.ny,
                                  baseBlock.nz, workers, k0, baseBlock.dy, baseBlock.dz);
                zeroFieldEdges(basePrev, baseBlock.ny, baseBlock.nz);
            }
            resampleGridField(u, fineBlock.ny, fineBlock.nz, baseCurr, baseBlock.ny, baseBlock.nz,
                              workers, k0, baseBlock.dy, baseBlock.dz);
            zeroFieldEdges(baseCurr, baseBlock.ny, baseBlock.nz);
            baseCurrValid = true;
        } else {
            baseCurrValid = false;
        }
    } else {
        basePrev = un;
        baseCurr = u;
        baseCurrValid = true;
    }
}

void SolverRun::captureTargetSlices(double xPrev)
{
    if (!multiPass) {
        while (nextTarget < targets.size() && x >= targets[nextTarget] - epsX) {
            // Вес текущего шага для среза: 1 — срез ровно на узле,
            // 0 — срез ровно на предыдущем узле.
            const double w =
                std::clamp((targets[nextTarget] - xPrev) / std::max(x - xPrev, 1.0e-12), 0.0, 1.0);
            sliceBuilder->capture(res, targets[nextTarget], w);
            ++nextTarget;
        }
    } else {
        const double xPrevPhys = passPhysX(xPrev);
        const double xCurrPhys = passPhysX(x);
        const double denom = xCurrPhys - xPrevPhys;
        const double lo = std::min(xPrevPhys, xCurrPhys);
        const double hi = std::max(xPrevPhys, xCurrPhys);
        for (size_t k = 0; k < targets.size(); ++k) {
            if (passTargetDone[k])
                continue;
            const double t = targets[k];
            if (t < lo - epsX || t > hi + epsX)
                continue;
            const double w =
                (std::abs(denom) > 1.0e-15) ? std::clamp((t - xPrevPhys) / denom, 0.0, 1.0) : 1.0;
            Complex factor(1.0, 0.0);
            if (passBackward)
                factor = reflectionPhaseBackwardSlice(k0, cfg.xMax, t);
            std::vector<Complex>& acc = accumFields[k];
            for (size_t idx = 0; idx < acc.size(); ++idx) {
                const Complex v = (1.0 - w) * basePrev[idx] + w * baseCurr[idx];
                acc[idx] += factor * v;
            }
            ++targetContrib[k];
            passTargetDone[k] = true;
        }
    }
}

void SolverRun::emitLiveFrames(double xPrev)
{
    if (live && liveStep > 0.0 && (!multiPass || (passIndex == 1 && !passBackward))) {
        // Живая карта: отдаём срез на каждой метке, которую прошёл
        // шаг. Поле интерполируется внутри шага, поэтому карта
        // движется плавно, даже если dx крупнее метки.
        // Опорное поле для кадра не нужно, если режим вывода его
        // не использует (см. SolverConfig::skipLiveReference).
        const bool liveReference =
            !cfg.skipLiveReference || !cfg.skipLiveReference->load(std::memory_order_relaxed);
        while (nextLive < passSEnd - epsX && nextLive <= x + epsX) {
            const double w =
                std::clamp((nextLive - xPrev) / std::max(x - xPrev, 1.0e-12), 0.0, 1.0);
            const auto tLive = Clock::now();
            live(std::make_shared<const FieldSlice>(
                sliceBuilder->build(nextLive, w, false, liveReference)));
            prof.live += since(tLive);
            ++prof.liveFrames;
            nextLive += liveStep;
        }
    }
}

void SolverRun::emitMarchProgress(double maxAbs)
{
    if (progress || progressInfo) {
        // Динамический вес кадров живой карты: измеряем темп
        // не-живых шагов на единицу статической работы и
        // переводим потраченное/оставшееся время кадров в те же
        // единицы. Так доля прогресса остаётся пропорциональна
        // реальному времени и при разном числе потоков (кадры
        // масштабируются хуже SOR), и при разных dx/сетке.
        double liveWorkNow = 0.0;
        double liveWorkTotal = 0.0;
        if (passHasLive && prof.liveFrames > 0 && prof.live > 0.0) {
            const double wDone1 = pass1WorkDone(x);
            const double wallSec = std::chrono::duration<double>(Clock::now() - tPassWall).count();
            const double nonLiveSec = wallSec - prof.live;
            if (wDone1 > 0.0 && nonLiveSec > 0.0) {
                const double secPerWork = nonLiveSec / wDone1;
                if (secPerWork > 0.0) {
                    const long framesTotal = std::max<long>(passLiveFramesTotal, prof.liveFrames);
                    const double livePerFrame = prof.live / static_cast<double>(prof.liveFrames);
                    liveWorkNow = prof.live / secPerWork;
                    liveWorkTotal = livePerFrame * framesTotal / secPerWork;
                }
            }
        }
        char note[224];
        const double avgIter = (steps > 0) ? totalIterations / steps : 0.0;
        const double localFrac = passLocalFraction(passIndex, x);
        if (!multiPass) {
            double fraction = pass1WorkFraction(x);
            if (liveWorkTotal > 0.0 || liveWorkNow > 0.0) {
                const double wDone1 = pass1WorkDone(x);
                const double total = passWeight[1] + liveWorkTotal;
                fraction = (wDone1 + liveWorkNow) / std::max(total, 1.0e-12);
            }
            std::snprintf(note, sizeof(note), "Марш по X: %.1f м, поле %.1f дБ, ср. %.0f итер./шаг",
                          x, 20.0 * std::log10(std::max(maxAbs, 1.0e-30)), avgIter);
            emitProgress(fraction, note, localFrac);
        } else {
            double fraction;
            if (passIndex == 1 && (liveWorkTotal > 0.0 || liveWorkNow > 0.0)) {
                const double wDone1 = pass1WorkDone(x);
                const double total = totalPassWeight + liveWorkTotal;
                fraction = (wDone1 + liveWorkNow) / std::max(total, 1.0e-12);
            } else {
                fraction = weightedFraction(passIndex, localFrac);
            }
            const double xNote = passPhysX(x);
            if (autoPasses)
                std::snprintf(note, sizeof(note),
                              "Проход %d/авто: %.1f м, поле %.1f дБ, ср. %.0f итер./шаг", passIndex,
                              xNote, 20.0 * std::log10(std::max(maxAbs, 1.0e-30)), avgIter);
            else
                std::snprintf(note, sizeof(note),
                              "Проход %d/%d: %.1f м, поле %.1f дБ, ср. %.0f итер./шаг", passIndex,
                              requestedPasses, xNote, 20.0 * std::log10(std::max(maxAbs, 1.0e-30)),
                              avgIter);
            emitProgress(fraction, note, localFrac);
        }
    }
}

void SolverRun::finishPassCapture()
{
    flushWideAngle();
    if (!multiPass) {
        while (nextTarget < targets.size()) {
            sliceBuilder->capture(res, targets[nextTarget], 1.0);
            ++nextTarget;
        }
    } else {
        injectAtCurrent();
        for (size_t k = 0; k < targets.size(); ++k) {
            if (passTargetDone[k])
                continue;
            Complex factor(1.0, 0.0);
            if (passBackward)
                factor = reflectionPhaseBackwardSlice(k0, cfg.xMax, targets[k]);
            std::vector<Complex>& acc = accumFields[k];
            for (size_t idx = 0; idx < acc.size(); ++idx)
                acc[idx] += factor * baseCurr[idx];
            ++targetContrib[k];
            passTargetDone[k] = true;
        }
    }
}

bool SolverRun::marchPass(double dxStep)
{
    // Крутой участок тянется несколько шагов, поэтому размер удачного
    // шага переходит в следующий: иначе каждый шаг сначала тратил бы
    // итерации на заведомо несходящийся крупный шаг. Раз в несколько
    // шагов пробуем вернуться к номинальному.
    stepHint = dxStep;
    okRun = 0;
    lastFailure = MarchFailure::None;
    // Предупреждение о сильном поле — не чаще раза в 10 м трассы.
    lastFieldWarnX = x - 1.0e9;
    // Чтобы журнал не тонул в событиях, дробление на соседних шагах
    // пишем не чаще, чем раз в 10 м трассы.
    lastSubdivLogX = passSStart - 1.0e9;

    // Живая карта: следующий кадр и его шаг. При продолжении трассы
    // с последнего удачного места отсчёт начинается от текущего x,
    // а не с начала: уже показанные кадры повторять незачем.
    const double liveSpan = passSEnd - passSStart;
    liveStep = (live && liveSpan > 0.0) ? std::max(1.0, liveSpan / kMaxLiveFrames) : 0.0;
    nextLive = x + liveStep;

    // Накопленная широкоугольная коррекция. Внутри объекта шаг по X
    // дробится до микрошагов (и идёт на уточнённой сетке), поэтому
    // дешевле накапливать пройденное расстояние и применять фазовую
    // поправку одним БПФ-переносом, сбрасывая её перед событиями,
    // которым нужно актуальное поле.
    wideAccum = 0.0;
    wideBatchMax = std::min(dxStep, 0.5 * res.wavelength);
    injectBase.assign(static_cast<size_t>(baseBlock.ny) * static_cast<size_t>(baseBlock.nz),
                      Complex(0.0, 0.0));
    injectFine.clear();

    // Начальное поле источника — свободная апертура; на земле оно не
    // обязано удовлетворять условию Леонтовича. Согласуем строку
    // m = 0 сразу, иначе под первым узлом возникает скачок, который
    // возбуждает слабо затухающую приземную моду (итерации формально
    // сходятся, но поле у земли помнит начальное значение). Это не
    // Дирихле: значение берётся из того же дискретного ГУ, что и в
    // sorStep, с локальными наклонами рельефа. При повторном заходе
    // после дробления шага поле уже продолжается с текущего x, и
    // перетирать его строку ГУ для x0 нельзя.
    if (x <= passSStart + epsX) {
        // Сначала впрыскиваем слои, попавшие ровно на начало прохода
        // (у обратного прохода начало — это xMax), затем согласуем ГУ.
        injectAtCurrent();
        active->sampleStepTerrain(passPhysX(x), prof);
        if (passBackward) {
            for (double& hxv : active->hx)
                hxv = -hxv;
        }
        detail::applyGroundBoundary(active->cfg, k0, active->pml, eta, active->hx, active->hy, u);
        if (fineActive) {
            std::vector<Complex> base;
            resampleGridField(u, fineBlock.ny, fineBlock.nz, base, baseBlock.ny, baseBlock.nz,
                              std::max(1, liveWorkers()), k0, baseBlock.dy, baseBlock.dz);
            zeroFieldEdges(base, baseBlock.ny, baseBlock.nz);
            baseCurr.swap(base);
            basePrev = baseCurr;
            baseCurrValid = true;
        }
    }

    while (x < passSEnd - epsX) {
        if (!waitWhilePaused(pause, cancel)) {
            flushWideAngle();
            res.canceled = true;
            res.error = "Расчёт отменён";
            return false;
        }
        if (cancel && cancel->load()) {
            flushWideAngle();
            res.canceled = true;
            res.error = "Расчёт отменён";
            return false;
        }

        // Переключение сетки на границах x объектов: внутри любого
        // объекта марш идёт на уточнённом блоке, вне — на базовом.
        // Накопленную коррекцию сбрасываем до переноса поля на другую
        // сетку, чтобы она применилась на той сетке, где шли шаги.
        if (passAdaptive) {
            if (!fineActive && insidePassObject(x)) {
                flushWideAngle();
                switchToFine();
            } else if (fineActive && !insidePassObject(x)) {
                flushWideAngle();
                switchToBase();
            }
        }
        injectAtCurrent();
        GridBlock& blk = *active;

        const double xPrev = x;
        double stepMax = std::min(dxStep, passSEnd - x);
        // Внутри искривлённого объекта при учёте отражений шаг по X
        // адаптивный: плоские грани идут номинальным шагом, а на
        // дуге ограничиваем поворот нормали (см. curvedStepLimit).
        if (multiPass)
            stepMax = std::min(stepMax, curvedStepLimit(x));
        stepMax = std::min(stepMax, dielectricAxialStepLimit(x));
        double step = std::min(stepHint, stepMax);
        // Шаги выравниваются по границам объектов, чтобы переход
        // сетки приходился точно на узел марша, а в многопроходном
        // расчёте и внутри диэлектрика — чтобы вход в объект не
        // перескакивался одним шагом.
        if (passAdaptive || multiPass || anyDielectric) {
            const double toBoundary = nextObjectBoundary(x);
            if (toBoundary < 1.0e29)
                step = std::min(step, toBoundary);
        }
        // И на координаты впрыска источников отражённого прохода.
        if (multiPass && passInjLayers && passInjIdx < passInjLayers->size()) {
            const double nextS = (*passInjLayers)[passInjIdx].injectS;
            if (nextS > x + epsX)
                step = std::min(step, nextS - x);
        }
        const bool stepOnFine = fineActive;
        // Если на этом шаге понадобится поле базовой сетки (срез,
        // живая карта, выход из объекта), сбрасываем накопленную
        // широкоугольную коррекцию до SOR: тогда предыдущее поле un
        // (basePrev) тоже окажется уже скорректированным.
        if (cfg.wideAngle && wideAccum > 0.0 && baseSyncNeededAt(x + step, stepOnFine))
            flushWideAngle();
        double maxAbs = 0.0;
        bool converged = false;
        int iters = 0;
        int subdiv = 0;

        for (;;) {
            const double xMidLocal = x + 0.5 * step;
            const double xMidPhys = passPhysX(xMidLocal);
            blk.sampleStepTerrain(xMidPhys, prof);
            if (passBackward) {
                for (double& hxv : blk.hx)
                    hxv = -hxv;
            }
            un = u;
            maxAbs = 0.0;
            iters = sorStep(blk.cfg, k0, step, blk.hx, blk.hy, blk.hyy, blk.pml, eta, u, un, maxAbs,
                            converged, prof, blk.scratch, pause, cancel, passObjects, &blk.hNode,
                            xMidPhys);
            // Отмена могла прийти во время итераций: шаг не принят,
            // и дробить его, чтобы потом всё равно остановиться,
            // незачем.
            if (cancel && cancel->load()) {
                flushWideAngle();
                res.canceled = true;
                res.error = "Расчёт отменён";
                return false;
            }
            if (converged) {
                // Шаг решён. Сильное поле само по себе — не ошибка
                // (см. kMaxFieldAbs): принимаем шаг и только пишем
                // предупреждение с координатами пика.
                if (maxAbs > kRunawayFieldAbs) {
                    ++fieldFailures;
                    lastFailure = MarchFailure::Field;
                    lastFailureX = x + step;
                    maxFieldSeen = std::max(maxFieldSeen, maxAbs);
                    failedStep = step;
                    lastPeakDesc = describeFieldPeak(blk, un, lastPeakInPml);
                    const double xAtPhys = passPhysX(x + step);
                    std::ostringstream os;
                    os << "Поле на " << xAtPhys << " м: |u| = " << (20.0 * std::log10(maxAbs))
                       << " дБ, " << lastPeakDesc << "; счётный разгон, шаг не принят";
                    pwe::logging::warn(os.str());
                    flushWideAngle();
                    return true;
                }
                if (maxAbs > kMaxFieldAbs && (x + step) - lastFieldWarnX >= 10.0) {
                    bool inPmlFlag = false;
                    const double xAtPhys = passPhysX(x + step);
                    std::ostringstream os;
                    os << "Поле на " << xAtPhys << " м: |u| = " << (20.0 * std::log10(maxAbs))
                       << " дБ, " << describeFieldPeak(blk, un, inPmlFlag)
                       << "; шаг принят (сильное поле может быть физическим)";
                    pwe::logging::warn(os.str());
                    lastFieldWarnX = x + step;
                }
                break;
            }

            // Итерации не сошлись: результат шага — не решение.
            // sorStep входное поле не меняет, поэтому шаг можно
            // повторить с того же места и вдвое мельче.
            if (subdiv >= kMaxSubdiv) {
                ++sorFailures;
                lastFailure = MarchFailure::Sor;
                lastFailureX = x + step;
                maxFieldSeen = std::max(maxFieldSeen, maxAbs);
                failedStep = step;
                flushWideAngle();
                return true;
            }
            // Пауза могла быть нажата во время длинного шага: не
            // начинаем следующую попытку, пока расчёт приостановлен.
            // Отмена во время паузы тоже обрабатывается здесь.
            if (!waitWhilePaused(pause, cancel)) {
                flushWideAngle();
                res.canceled = true;
                res.error = "Расчёт отменён";
                return false;
            }
            step *= 0.5;
            ++subdiv;
        }

        if (subdiv > 0) {
            stepHint = step;
            okRun = 0;
        } else if (stepHint < dxStep && ++okRun >= 8) {
            stepHint = std::min(dxStep, step * 2.0);
            okRun = 0;
        }

        const double xMidLocal = x + 0.5 * step;
        const double xMidPhys = passPhysX(xMidLocal);

        // Сбор источников для следующего (отражённого) прохода.
        // Источник привязывается к реальной точке пересечения луча
        // (2×2 подвыборки ячейки) с границей объекта внутри шага:
        // фаза 2k·x_s и нормаль берутся на поверхности, а не в
        // середине шага X. Так устраняется фазовая ошибка квантования
        // границы по шагам марша (особенно заметная на сфере и
        // косо повёрнутых объектах).
        if (multiPass && passCollectNext && sourceObjectAt(xMidPhys) && passNextSources)
            collectReflectionSources(blk, xMidPhys, x, step, stepOnFine);

        // Внутреннее отражение на выходной границе диэлектрика.
        // Прямой проход 1 подсвечивает волну, дошедшую до задней
        // грани; она частично отражается обратно в материал (r21)
        // и распространяется обратным проходом 2 уже внутри
        // диэлектрика. На передней грани волна снова частично
        // отражается внутрь — это даёт источник для прохода 3 и
        // учитывает первый цикл многократных отражений (Фабри–Перо).
        // Непрозрачные объекты внутреннего отражения не имеют.
        if (multiPass && passCollectNext && sourceObjectAt(xMidPhys) && passNextSources)
            emitInternalReflection(blk, xMidPhys, step, stepOnFine);

        u.swap(un);
        if (cfg.spectralSlope)
            blk.applySlopeShear(u, step, prof);

        const double xNew = x + step;
        const bool targetOrLiveCross = targetOrLiveCrossAt(xNew);
        const bool needBase =
            stepOnFine && (targetOrLiveCross ||
                           (passAdaptive && xNew < passSEnd - epsX && !insidePassObject(xNew)));

        if (cfg.wideAngle) {
            wideAccum += step;
            bool flushNow = wideAccum >= wideBatchMax - epsX || xNew >= passSEnd - epsX;
            if (!flushNow && (stepOnFine ? needBase : targetOrLiveCross))
                flushNow = true;
            if (!flushNow && subdiv > 0)
                flushNow = true;
            if (!flushNow && multiPass && passInjLayers && passInjIdx < passInjLayers->size() &&
                (*passInjLayers)[passInjIdx].injectS <= xNew + epsX)
                flushNow = true;
            if (!flushNow && nextObjectBoundary(x) <= step + epsX)
                flushNow = true;
            if (flushNow)
                flushWideAngle();
        }
        applyPmlFiltersAndGuard(blk, xNew);

        // Непрозрачный объект: спектральные поправки и предохранитель
        // могли внести поле внутрь маски; полностью занятые ячейки
        // обнуляем, чтобы тень оставалась чистой в срезах и на
        // следующем шаге. Дробные пограничные ячейки не трогаем:
        // их уже учла смешанная строка схемы, а повторное умножение
        // на (1−f) каждый шаг работало бы как лишнее поглощение.
        // Маска актуальна только для шага, середина которого внутри
        // объекта (вне объекта буфер мог остаться с прошлого шага).
        if (fieldObjectAt(xMidPhys) && hasOpaquePassObject() && !blk.scratch.objectMask.empty()) {
            const int bNy = blk.ny;
            const int bNz = blk.nz;
            const std::vector<float>& objectMask = blk.scratch.objectMask;
            for (int j = 1; j < bNy - 1; ++j) {
                const size_t row = static_cast<size_t>(j) * bNz;
                for (int m = 0; m <= bNz - 2; ++m) {
                    const size_t idx = row + static_cast<size_t>(m);
                    if (objectMask[idx] >= 1.0f - 1.0e-6f)
                        u[idx] = Complex(0.0, 0.0);
                }
            }
        }

        // Синхронизация поля базовой сетки для срезов и живой карты.
        // Внутри объекта шаг по X сильно дробится, а перенос с
        // уточнённой сетки через БПФ дорог, поэтому на уточнённой
        // сетке понижаем поле лениво — только когда шаг пересекает
        // метку среза, кадр живой карты или границу выхода из объекта.
        syncBaseField(stepOnFine, needBase);

        x += step;
        publishX(passPhysX(x));
        ++steps;
        res.minDx = std::min(res.minDx, step);
        // Слой, пришедшийся ровно на новый узел x, впрыскиваем до
        // накопления срезов: иначе срез на этой дальности запомнил бы
        // поле без только что добавленного источника.
        injectAtCurrent();
        totalIterations += iters;
        if (subdiv > 0) {
            res.refinedSteps += subdiv;
            res.minDx = std::min(res.minDx, step);
            if (x - lastSubdivLogX >= 10.0) {
                const double xPrevPhys = passPhysX(xPrev);
                std::ostringstream os;
                os << "Дробление шага по X на " << xPrevPhys << " м: " << subdiv << " раз(а), шаг "
                   << step << " м (номинал " << dxStep << " м)";
                pwe::logging::warn(os.str());
                lastSubdivLogX = x;
            }
        }

        captureTargetSlices(xPrev);
        emitLiveFrames(xPrev);
        emitMarchProgress(maxAbs);
    }

    finishPassCapture();
    return false;
}

} // namespace detail
} // namespace pwe
