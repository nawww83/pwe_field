#pragma once

#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace pwe {

class Fft2D;

enum class AntennaPattern {
    Gaussian,
    CosinePower
};

// Полуширина косинусной ДН F = cos^q θ по уровню 1/e по полю, рад:
// cos^q θ = e^(−1) ⇒ θ = arccos(e^(−1/q)).
//
// Именно эта величина, а не половина ширины по −3 дБ, сопоставима с полем
// «Ширина луча» гауссовой ДН: у неё тоже задана полуширина по 1/e. По ней
// считаются размер области, угол авто-PML и оценка широкоугольной коррекции.
inline double cosineHalfWidthRad(double q)
{
    return std::acos(std::exp(-1.0 / std::max(q, 0.1)));
}

struct AntennaConfig {
    AntennaPattern pattern = AntennaPattern::Gaussian;

    double height = 5.0; // м, высота фазового центра над рельефом
    double elevationDeg = 2.0;  // градусы, наклон луча вверх
    double azimuthDeg = 0.0;    // градусы, наклон луча вбок (по Y)
    double beamWidthYDeg = 3.0; // градусы, полуширина по уровню 1/e
    double beamWidthZDeg = 3.0; // градусы, полуширина по уровню 1/e
    double cosinePower = 2.0;   // показатель для CosinePower
};

struct SourceField {
    // Поле на стартовой плоскости X = 0 в координатах, следующих рельефу:
    // z' = 0 — земля, z' = height — фазовый центр антенны.
    std::vector<Complex> field; // ny * nz

    // Спектр этого поля. Нужен для аналитического расчёта свободного поля
    // (опорного поля) на произвольной дальности.
    std::vector<Complex> spectrum; // ny * nz
};

/**
 * Строит стартовое поле по диаграмме направленности.
 *
 * Алгоритм:
 *   1. Заполняем угловой спектр A(ky, kz) значениями ДН.
 *   2. Добавляем фазовый множитель exp(-i kz h), сдвигающий апертуру
 *      на высоту h над рельефом.
 *   3. Выполняем 2D обратное БПФ — получаем поле на плоскости X = 0.
 *   4. Если задан профиль columnShiftMeters (по одному значению на Y),
 *      сдвигаем каждую колонку по Z′ на эту величину: так апертура
 *      переносится из физической высоты в координаты z' = z − h(x0, y) при
 *      неровном рельефе в плоскости источника. Сдвиг выполняется фазовым
 *      множителем в спектре по Z′, а не линейной интерполяцией: интерполяция
 *      порождает сеточные моды, которые широкоугольная коррекция выносит
 *      из апертуры поперечными «крылышками» уже на первых метрах.
 *   5. Нормируем на максимум и плавно гасим поле в PML-зонах.
 */
SourceField buildSource(const AntennaConfig& antenna, const GridConfig& grid, int pmlWidth,
                        Fft2D& fft, const std::vector<double>* columnShiftMeters = nullptr);

} // namespace pwe
