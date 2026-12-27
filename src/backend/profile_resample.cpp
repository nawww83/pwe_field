#include "profile_resample.h"

#include <algorithm>
#include <cmath>

namespace {

bool validPoint(double x, double y)
{
    return std::isfinite(x) && std::isfinite(y) && y > kProfileValidThreshold;
}

void emitSegment(const std::vector<double>& xs, const std::vector<double>& ys, int factor,
                 std::vector<std::pair<double, double>>& out)
{
    const std::size_t n = xs.size();
    if (n == 0)
        return;
    if (n == 1) {
        out.emplace_back(xs[0], ys[0]);
        return;
    }

    std::vector<double> h(n - 1);
    std::vector<double> delta(n - 1);
    for (std::size_t i = 0; i + 1 < n; ++i) {
        h[i] = xs[i + 1] - xs[i];
        delta[i] = (ys[i + 1] - ys[i]) / h[i];
    }

    // Наклоны в узлах: на концах — секущие, внутри — взвешенное гармоническое
    // среднее; в локальных экстремумах наклон нулевой, поэтому сплайн не
    // выходит за пределы соседних значений (без «звона» на лепестках Ллойда).
    std::vector<double> d(n);
    d.front() = delta.front();
    d.back() = delta.back();
    for (std::size_t i = 1; i + 1 < n; ++i) {
        const double d0 = delta[i - 1];
        const double d1 = delta[i];
        if (d0 * d1 <= 0.0 || std::abs(d0) < 1.0e-30 || std::abs(d1) < 1.0e-30) {
            d[i] = 0.0;
        } else {
            const double w1 = 2.0 * h[i] + h[i - 1];
            const double w2 = h[i] + 2.0 * h[i - 1];
            d[i] = (w1 + w2) / (w1 / d0 + w2 / d1);
        }
    }

    const int steps = std::max(1, factor);
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const double hi = h[i];
        for (int k = 0; k < steps; ++k) {
            const double t = static_cast<double>(k) / static_cast<double>(steps);
            const double t2 = t * t;
            const double t3 = t2 * t;
            const double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
            const double h10 = t3 - 2.0 * t2 + t;
            const double h01 = -2.0 * t3 + 3.0 * t2;
            const double h11 = t3 - t2;
            const double y = h00 * ys[i] + h10 * hi * d[i] + h01 * ys[i + 1] + h11 * hi * d[i + 1];
            out.emplace_back(xs[i] + t * hi, y);
        }
    }
    out.emplace_back(xs.back(), ys.back());
}

} // namespace

int profilePchipFactor(std::size_t pointCount)
{
    if (pointCount < 2)
        return 1;
    const double intervals = static_cast<double>(pointCount - 1);
    int factor = static_cast<int>(std::lround(1600.0 / intervals));
    factor = std::clamp(factor, 1, 8);
    return factor;
}

std::vector<std::pair<double, double>> resampleProfilePchip(
    const std::vector<double>& xs, const std::vector<double>& ys, int factor)
{
    std::vector<std::pair<double, double>> out;
    if (xs.size() != ys.size() || xs.empty())
        return out;

    const int steps = std::max(1, factor);
    std::size_t i = 0;
    while (i < xs.size()) {
        while (i < xs.size() && !validPoint(xs[i], ys[i]))
            ++i;
        if (i >= xs.size())
            break;

        // Один непрерывный сегмент: валидные точки со строго растущим x.
        // Неопределённая точка или нарушение монотонности x завершают его.
        std::vector<double> sx;
        std::vector<double> sy;
        while (i < xs.size() && validPoint(xs[i], ys[i])) {
            if (!sx.empty() && !(xs[i] > sx.back()))
                break;
            sx.push_back(xs[i]);
            sy.push_back(ys[i]);
            ++i;
        }

        // Между независимыми сегментами ставим неопределённую точку-разрыв,
        // чтобы график не соединял их прямолинейным «мостом».
        if (!out.empty())
            out.emplace_back(sx.front(), kProfileUndefined);
        emitSegment(sx, sy, steps, out);
    }
    return out;
}
