#pragma once

// Единое форматирование чисел в подписях интерфейса: типографский минус
// U+2212 вместо дефиса и явный «+» у положительных значений. Так подписи
// выглядят как в формулах, а не как флаги командной строки.

#include <QString>

#include <algorithm>
#include <cmath>

namespace numfmt {

// Типографский минус U+2212.
inline QString minusSign()
{
    return QStringLiteral("\u2212");
}

// Число со знаком: «+12.3», «−12.3», «0.0» (ноль — без знака).
inline QString signedNumber(double value, int decimals)
{
    if (!std::isfinite(value))
        return QStringLiteral("—");

    const QString body = QString::number(std::abs(value), 'f', decimals);
    const double eps = 0.5 * std::pow(10.0, -decimals);
    if (value > eps)
        return QStringLiteral("+") + body;
    if (value < -eps)
        return minusSign() + body;
    return body;
}

// Число без принудительного «+», но с типографским минусом. Для координат,
// высот и дальностей, где положительный знак не несёт смысла.
inline QString number(double value, int decimals)
{
    if (!std::isfinite(value))
        return QStringLiteral("—");

    const QString body = QString::number(std::abs(value), 'f', decimals);
    // Порог тот же, что у signedNumber: значение, которое округлилось до нуля,
    // не должно печататься как «−0.00».
    const double eps = 0.5 * std::pow(10.0, -decimals);
    return value < -eps ? minusSign() + body : body;
}

// Сколько знаков после запятой нужно, чтобы записать value без заметной
// потери точности. Один знак для координат Y/Z мало: при шаге сетки 0.125 м
// узел 12.375 превращался в «12.4», а соседние кривые с шагом 0.02 — в
// одинаковые подписи. Допуск относительный (1e-9), поэтому шум вычислений
// двойной точности вроде 12.374999999999 не добавляет лишних цифр.
inline int decimalsForValue(double value, int minDecimals = 1, int maxDecimals = 9)
{
    const int lo = std::max(0, minDecimals);
    const int hi = std::max(lo, maxDecimals);
    if (!std::isfinite(value))
        return lo;

    const double tol = 1.0e-9 * std::max(1.0, std::abs(value));
    for (int decimals = lo; decimals <= hi; ++decimals) {
        const double scale = std::pow(10.0, decimals);
        const double rounded = std::round(value * scale) / scale;
        if (std::abs(rounded - value) <= tol)
            return decimals;
    }
    return hi;
}

// Сколько знаков после запятой нужно для подписи делений с шагом step.
// Для шагов вида 1/2/5·10^n это просто число дробных цифр шага, но цикл
// заодно корректно обрабатывает любой шаг (например, 0.25 → 2 знака).
inline int decimalsForStep(double step, int maxDecimals = 9)
{
    if (!std::isfinite(step) || !(step > 0.0))
        return 0;

    const int hi = std::max(0, maxDecimals);
    double scaled = step;
    for (int decimals = 0; decimals <= hi; ++decimals) {
        const double rounded = std::round(scaled);
        if (std::abs(rounded - scaled) <= 1.0e-9 * std::max(1.0, std::abs(scaled)))
            return decimals;
        scaled *= 10.0;
    }
    return hi;
}

} // namespace numfmt
