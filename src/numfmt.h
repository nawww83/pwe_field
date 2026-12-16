#pragma once

// Единое форматирование чисел в подписях интерфейса: типографский минус
// U+2212 вместо дефиса и явный «+» у положительных значений. Так подписи
// выглядят как в формулах, а не как флаги командной строки.

#include <QString>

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

} // namespace numfmt
