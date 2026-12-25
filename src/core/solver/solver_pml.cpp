#include "solver.hpp"
#include "solver_internal.hpp"
#include "terrain.hpp"

#include <algorithm>
#include <cmath>

namespace pwe {
namespace {

// Максимальный наклон рельефа вдоль трассы — тот же обход, что в run() при
// сообщении о расходимости. Нужен, чтобы оценить угловое рассеяние: склон
// наклоняет падающую волну и расширяет диапазон углов у границы.
double maxTerrainSlope(const SolverConfig& cfg)
{
    const int ny = cfg.grid.ny;
    const double dy = cfg.grid.dy;
    double maxSlope = 0.0;
    constexpr int kSamplesX = 200;
    const int strideY = std::max(1, ny / 32);
    for (int i = 0; i <= kSamplesX; ++i) {
        const double x = cfg.x0 + (cfg.xMax - cfg.x0) * static_cast<double>(i) / kSamplesX;
        for (int j = 0; j < ny; j += strideY) {
            const TerrainSample s = sampleTerrain(cfg.terrain, x, (j - ny / 2) * dy);
            maxSlope = std::max(maxSlope, std::abs(s.hx));
        }
    }
    return maxSlope;
}

// Максимальная мнимая часть растяжения, при которой кубический профиль ещё
// работает. Дальше a/(1+a²) падает: слой становится прозрачнее, а не глуше.
constexpr double kStrengthOpt = 3.0;
// Абсолютный предел ширины. На мелкой сетке слой в длинах волн требует
// нескольких сотен узлов: 512 узлов при λ/10 — это 51λ, с большим запасом
// покрывает даже скользящий угол 3°. Больше не нужно: pmlMaxWidth всё равно
// отдаёт слою не больше четверти области.
constexpr int kWidthHardMax = 512;
// Меньше восьми узлов профиль не размещается, и слой превращается в скачок.
constexpr int kWidthMin = 8;

// Эффективность профиля a(ζ) = aMax·ζ³: возвращает ∫₀¹ a/(1+a²)dζ, то есть
// сколько «k0·sinθ·толщина» поглощает слой. Ослабление в растянутой
// координате идёт по Im(1/s) = a/(1+a²), а не по a: этим формула tunePml и
// отличается от прежней. Интеграл ограничен сверху 1/2 (a/(1+a²) ≤ 1/2),
// поэтому наращивать strength бессмысленно — толщина важнее.
double profileEfficiency(double aMax)
{
    if (!(aMax > 0.0))
        return 0.0;
    constexpr int kSamples = 512;
    double sum = 0.0;
    for (int i = 1; i <= kSamples; ++i) {
        const double zeta = static_cast<double>(i) / kSamples;
        const double a = aMax * zeta * zeta * zeta;
        sum += a / (1.0 + a * a);
    }
    return sum / static_cast<double>(kSamples);
}

} // namespace

double pmlReflectionDb(double width, double strength, double h, double angleDeg, double frequencyHz)
{
    if (!(std::isfinite(width) && width > 0.0) || !(std::isfinite(h) && h > 0.0) ||
        !(std::isfinite(strength) && strength > 0.0) ||
        !(std::isfinite(frequencyHz) && frequencyHz > 0.0) || !std::isfinite(angleDeg))
        return 0.0;
    const double lambda = kSpeedOfLight / frequencyHz;
    const double k0 = 2.0 * kPi / lambda;
    const double sinAngle = std::max(std::sin(angleDeg * kPi / 180.0), 1.0e-3);
    // Отражение проходит слой дважды, поэтому |R| = exp(−2A) и в дБ это
    // −40·A/ln10.
    const double np = k0 * sinAngle * profileEfficiency(strength) * width * h;
    return std::isfinite(np) ? -40.0 * np / std::log(10.0) : 0.0;
}

int pmlWidthForTarget(double frequencyHz, double h, double angleDeg, double targetDb,
                      double marginNp)
{
    if (!(std::isfinite(frequencyHz) && frequencyHz > 0.0) || !(std::isfinite(h) && h > 0.0) ||
        !(std::isfinite(marginNp) && marginNp > 0.0) || !std::isfinite(angleDeg) ||
        !std::isfinite(targetDb))
        return 0;
    const double lambda = kSpeedOfLight / frequencyHz;
    const double k0 = 2.0 * kPi / lambda;
    const double sinAngle = std::max(std::sin(angleDeg * kPi / 180.0), 1.0e-3);
    const double targetNp = -std::min(targetDb, -20.0) * std::log(10.0) / 40.0;
    const double thickness =
        targetNp * marginNp / (k0 * sinAngle * std::max(profileEfficiency(kStrengthOpt), 1.0e-6));
    const double cells = thickness / h;
    if (!std::isfinite(cells) || cells <= 0.0)
        return 0;
    if (cells > 1.0e6)
        return 1000000;
    return static_cast<int>(std::ceil(cells));
}

int pmlMaxWidth(int ny, int nz)
{
    const int side = std::max(1, (ny - 8) / 2);
    const int top = std::max(1, nz - 8);
    // Бюджет: слой не должен занимать больше четверти ширины (на каждый борт)
    // и четверти высоты, то есть рабочая область остаётся не меньше половины.
    // Восьмой части не хватало: на мелкой сетке физически нужная толщина
    // (десятки длин волн) в неё не влезала, и подавление падало на десятки дБ
    // именно в «точной» сетке — результаты режимов расходились.
    const int budgetY = std::max(1, ny / 4);
    const int budgetZ = std::max(1, nz / 4);
    return std::max(1, std::min({kWidthHardMax, side, top, budgetY, budgetZ}));
}

int pmlHardMaxWidth()
{
    return kWidthHardMax;
}

PmlAutoResult tunePml(const SolverConfig& cfg)
{
    PmlAutoResult out;
    out.enabled = true;

    const int ny = cfg.grid.ny;
    const int nz = cfg.grid.nz;
    const double h = std::min(cfg.grid.dy, cfg.grid.dz);
    const double lambda = kSpeedOfLight / cfg.frequencyHz;
    const double k0 = 2.0 * kPi / lambda;

    // Угол прихода к границе: наклон луча плюс полуширина луча по уровню 1/e
    // и четверть наклона рельефа. У гауссовой ДН «Ширина луча» — это уже
    // полуширина по 1/e (см. antennaPattern), у косинусной та же полуширина
    // считается из q: cos^q θ = e^(−1). Раньше у косинусной бралась половина
    // ширины по −3 дБ: угол выходил меньше реальной полуширины, и слой
    // подбирался толще, чем нужно.
    // Снизу — 3°: на меньших углах PML всё равно слаб, а задирать силу ради
    // скользящих волн означает перегрузить профиль и получить отражение от
    // входа в слой.
    const double slope = maxTerrainSlope(cfg);
    const double slopeDeg = std::atan(slope) * 180.0 / kPi;
    double beamHalfDeg = std::max(cfg.antenna.beamWidthYDeg, cfg.antenna.beamWidthZDeg);
    if (cfg.antenna.pattern == AntennaPattern::CosinePower)
        beamHalfDeg = cosineHalfWidthRad(cfg.antenna.cosinePower) * 180.0 / kPi;
    const double steerDeg = std::hypot(cfg.antenna.elevationDeg, cfg.antenna.azimuthDeg);
    double designDeg = steerDeg + beamHalfDeg + 0.25 * slopeDeg;
    if (!std::isfinite(designDeg))
        designDeg = 3.0;
    designDeg = std::clamp(designDeg, 3.0, 60.0);
    out.designAngleDeg = designDeg;

    // Ширина — из физической толщины слоя, а не из числа узлов: иначе на
    // мелкой сетке слой выходит втрое тоньше и поглощает на десятки дБ хуже,
    // и результат начинает зависеть от режима авто-сетки.
    // Требуемое ослабление: |R| = exp(−2A), A = −targetDb·ln10/40.
    // Толщина: T = A/(k0·sinθ·∫a/(1+a²)dζ).
    // Широкоугольная коррекция добавляет косые компоненты — берём запас 1.5
    // по неперам (≈ +3.5 дБ отражения).
    const double margin = cfg.wideAngle ? 1.5 : 1.0;
    const int widthMax = pmlMaxWidth(ny, nz);
    const int widthMin = std::min(kWidthMin, widthMax);
    int width = pmlWidthForTarget(cfg.frequencyHz, h, designDeg, cfg.pmlTargetDb, margin);
    width = std::clamp(width, widthMin, widthMax);

    out.width = width;
    out.strength = kStrengthOpt;
    // Честная оценка: считаем по тому же профилю, что реально построится, и
    // по худшей оси (h = min(dy, dz)). Если геометрия сетки не дала нужной
    // толщины, это видно здесь, а не «−60 дБ» из прежней формулы «∫a».
    out.expectedDb = pmlReflectionDb(width, out.strength, h, designDeg, cfg.frequencyHz);
    // Угловой PML включаем только там, где он нужен: склон или шероховатый
    // рельеф дают боковое рассеяние у земли. Явно заданный cornerPml не
    // отменяем — автонастройка может только добавить его.
    out.corner =
        cfg.cornerPml || slope > 0.05 || cfg.terrain.kind == TerrainKind::Rough ||
        cfg.terrain.kind == TerrainKind::Sea || cfg.terrain.kind == TerrainKind::Sinusoid2D ||
        cfg.terrain.kind == TerrainKind::GaussianBump || cfg.terrain.kind == TerrainKind::Pyramid ||
        cfg.terrain.kind == TerrainKind::RidgeAngle || cfg.terrain.kind == TerrainKind::HeightFile;
    out.cropMargin = width;
    return out;
}

namespace detail {

PmlGuardStats applyPmlGuard(std::vector<Complex>& u, int ny, int nz, int pmlW, int pmlTopZ)
{
    detail::PmlGuardStats out;
    if (pmlW <= 0 || pmlTopZ <= 1 || pmlTopZ >= nz || ny < 2 * pmlW + 2)
        return out;

    // Поглощающий слой пассивен: поле внутри него не может быть заметно
    // больше поля на входе (стоячая волна даёт максимум ×2, то есть +6 дБ).
    // Превышение в десятки дБ — счётный разгон. Его гасим прямо в слое,
    // масштабируя профиль столбца: строка входа (край рабочей области) не
    // меняется, а обратная связь «слой → рабочая область» рвётся.
    constexpr double kCap = 3.0;
    // Опора недостоверна, если вход в столбце на 80 дБ ниже рабочего поля:
    // это тень или численный ноль. Раньше такие столбцы просто пропускались,
    // и разгон в них оставался: на «Точной» сетке пик (+33 дБ) сидел в
    // столбце с входом −102 дБ. Теперь опора снизу ограничена порогом.
    constexpr double kFloor = 1.0e-4;
    // Трогаем слой, только если его поле значимо для карты: −60 дБ от пика.
    // Сеточная стоячая волна у жёсткой верхней стенки даёт в слое −86 дБ при
    // пике −16 дБ — это шум, а не разгон.
    constexpr double kRelevance = 1.0e-3;
    // Гасим не весь избыток сразу, а долю за шаг: мгновенный скачок масштаба
    // на входе слоя сам излучал бы в рабочую область.
    constexpr double kRamp = 0.25;

    // Опора порогов — рабочая область, а не глобальный максимум: при разгоне
    // слой сам становится максимумом поля, и привязанные к нему пороги
    // поднимались бы вместе с разгоном, отключая защиту перед вылетом.
    // Рабочие колонки — [pmlW, ny-pmlW-1]; только по ним берутся пороги и окна
    // опоры, иначе разгон внутри слоя поднимал бы собственную опору.
    const int workLoJ = pmlW;
    const int workHiJ = ny - pmlW - 1;
    // Максимумы рабочей области: по столбцам (опора верхнего слоя) и по
    // строкам (опора боковых полос). Опора — вся рабочая линия, поэтому
    // сканировать её заново для каждого столбца и каждой строки нельзя:
    // считаем одним проходом. Нечисловое поле в максимум не попадает
    // (сравнение с NaN ложно), поэтому опора остаётся конечной.
    std::vector<double> lineMaxZ(static_cast<size_t>(ny), 0.0);
    std::vector<double> lineMaxY(static_cast<size_t>(pmlTopZ), 0.0);
    double workMax = 0.0;
    for (int j = workLoJ; j <= workHiJ; ++j) {
        const size_t row = static_cast<size_t>(j) * nz;
        double colMax = 0.0;
        for (int m = 0; m < pmlTopZ; ++m) {
            const double a = std::abs(u[row + static_cast<size_t>(m)]);
            colMax = std::max(colMax, a);
            lineMaxY[static_cast<size_t>(m)] = std::max(lineMaxY[static_cast<size_t>(m)], a);
        }
        lineMaxZ[static_cast<size_t>(j)] = colMax;
        workMax = std::max(workMax, colMax);
    }
    workMax = std::max(workMax, 1.0e-6);
    const double floor = kFloor * workMax;
    const double relevance = kRelevance * workMax;

    // Верхний слой: столбцы независимы, поэтому и масштаб берём по столбцу —
    // так профиль внутри слоя не рвётся. Опорой служит максимум по всей
    // рабочей линии столбца, а не по нескольким узлам у входа. Узкое окно
    // попадало в узел интерференции, и критерий срабатывал там, где разгона
    // нет вовсе: на свободном поле без всякого PML отношение «слой / опора»
    // доходило до ×4.8, на прозрачном слое — до ×26. По всей линии отношение
    // не превышает ×2 на всех проверенных полях, а настоящий разгон (десятки
    // дБ) ловится по-прежнему: он на порядки выше максимума по линии.
    // Тёмные столбцы (вся линия ниже порога) защищены отдельно — порогом kFloor.
    // Масштаб нарастает от входа в слой к его глубине: ступенька ровно на
    // границе слоя сама излучала бы в рабочую область. Узел, соседний со
    // входом, получает 1/rampNodes полного масштаба, поэтому полный масштаб
    // достигается на четверти глубины, но не ближе второго узла: на тонком
    // слое (меньше восьми узлов) четверть вырождалась бы в один узел, и
    // первый же узел слоя гасился целиком. Сверху рамп ограничен восемью
    // узлами: на толстом слое пик у самого входа иначе гасился бы сотни шагов.
    const int rampNodes = std::clamp((nz - 1 - pmlTopZ) / 4, 2, 8);
    for (int j = 1; j < ny - 1; ++j) {
        const size_t row = static_cast<size_t>(j) * nz;
        // В угловых столбцах (боковая полоса + верхний слой) строки опоры
        // лежат внутри бокового PML и сами могут быть разгоном, поэтому опора
        // берётся по ближайшей рабочей колонке.
        const double entrance = lineMaxZ[static_cast<size_t>(std::clamp(j, workLoJ, workHiJ))];
        const double base = std::max(entrance, floor);
        double colMax = 0.0;
        bool finite = true;
        for (int m = pmlTopZ; m < nz - 1; ++m) {
            const double a = std::abs(u[row + static_cast<size_t>(m)]);
            if (!std::isfinite(a))
                finite = false;
            else
                colMax = std::max(colMax, a);
        }
        if (!finite) {
            // Нечисловое поле масштабировать нельзя, а сравнения с NaN всегда
            // ложны — предохранитель молчал бы. Обнуляем слой в столбце, чтобы
            // NaN не ушёл в рабочую область на следующем шаге.
            for (int m = pmlTopZ; m < nz - 1; ++m)
                u[row + static_cast<size_t>(m)] = Complex(0.0, 0.0);
            out.nonFinite = true;
            ++out.columns;
            continue;
        }
        const double lim = kCap * base;
        if (colMax > lim && colMax > relevance) {
            const double s = (colMax - kRamp * (colMax - lim)) / colMax;
            for (int m = pmlTopZ; m < nz - 1; ++m) {
                const double t =
                    std::clamp(static_cast<double>(m - pmlTopZ + 1) / rampNodes, 0.0, 1.0);
                u[row + static_cast<size_t>(m)] *= 1.0 + (s - 1.0) * t;
            }
            out.worstRatio = std::max(out.worstRatio, colMax / base);
            ++out.columns;
            out.floored = out.floored || (entrance < floor);
        }
    }

    // Боковые полосы: вход — первый столбец рабочей области (pmlW слева,
    // ny-pmlW-1 справа), сами полосы — j ∈ [1, pmlW-1] и [ny-pmlW, ny-2].
    // Верхняя граница левой полосы раньше была pmlW, то есть в масштабирование
    // попадала и рабочая колонка pmlW: вопреки «рабочая область не затронута»
    // в поле появлялся разрыв, а отношение не уменьшалось, и предохранитель
    // на этом борту срабатывал бесконечно. Масштаб нарастает по глубине полосы
    // так же, как в верхнем слое (толщина полосы — pmlW-1 узлов).
    const int sideRampNodes = std::clamp((pmlW - 1) / 4, 2, 8);
    // Окно опоры — вся рабочая линия по ширине (как и в верхнем слое — по
    // высоте): узкое окно у входа попадало в узел интерференции и срабатывало
    // на полях без разгона. Раньше в окно попадали ещё и три узла самой
    // полосы: разгон в них поднимал опору вместе с собой и отключал проверку —
    // та же дыра, что была у тёмных столбцов верхнего слоя.
    for (int m = 1; m < pmlTopZ; ++m) {
        for (int side = 0; side < 2; ++side) {
            const int inJ = (side == 0) ? pmlW : ny - pmlW - 1;
            const int lo = (side == 0) ? 1 : ny - pmlW;
            const int hi = (side == 0) ? pmlW - 1 : ny - 2;
            const double entrance = lineMaxY[static_cast<size_t>(m)];
            const double base = std::max(entrance, floor);
            double colMax = 0.0;
            bool finite = true;
            for (int j = lo; j <= hi; ++j) {
                const double a = std::abs(u[static_cast<size_t>(j) * nz + static_cast<size_t>(m)]);
                if (!std::isfinite(a))
                    finite = false;
                else
                    colMax = std::max(colMax, a);
            }
            if (!finite) {
                // То же, что в верхнем слое: нечисловую полосу обнуляем.
                for (int j = lo; j <= hi; ++j)
                    u[static_cast<size_t>(j) * nz + static_cast<size_t>(m)] = Complex(0.0, 0.0);
                out.nonFinite = true;
                ++out.columns;
                continue;
            }
            const double lim = kCap * base;
            if (colMax > lim && colMax > relevance) {
                const double s = (colMax - kRamp * (colMax - lim)) / colMax;
                for (int j = lo; j <= hi; ++j) {
                    // Глубина полосы: 1 у рабочей области, pmlW-1 у внешнего края.
                    const int depth = (side == 0) ? inJ - j : j - inJ;
                    const double t =
                        std::clamp(static_cast<double>(depth) / sideRampNodes, 0.0, 1.0);
                    u[static_cast<size_t>(j) * nz + static_cast<size_t>(m)] *= 1.0 + (s - 1.0) * t;
                }
                out.worstRatio = std::max(out.worstRatio, colMax / base);
                ++out.columns;
                out.floored = out.floored || (entrance < floor);
            }
        }
    }
    return out;
}

// Сеточная «шахматка» в верхнем PML. Сдвиг по наклону рельефа на дробное
// число узлов даёт у кромок «звон», а в слое моды периода 2–4 узла не
// поглощают: после пирамиды поле в слое вырастало на десятки дБ выше входа,
// и предохранителю приходилось его срезать. Слой — поглотитель, поэтому
// лишнее затухание коротких мод на карту не влияет, а пятиточечный фильтр
// u − g·Δ²u/16 почти не трогает волны длиной в 10+ узлов (g·F ≤ 0.005 за
// шаг) и снимает до половины «шахматки» за шаг. Вес g растёт от нуля на
// входе в слой, поэтому резкой границы у фильтра нет.
void filterPmlCheckerboard(std::vector<Complex>& u, int ny, int nz, int pmlW,
                           std::vector<Complex>& buf)
{
    if (pmlW <= 0 || nz <= 8)
        return;
    const int pmlTopZ = nz - pmlW;
    const int first = std::max(1, pmlTopZ);
    const int last = nz - 2;
    const int base = std::max(0, first - 2);
    const int count = nz - base;
    const size_t need = static_cast<size_t>(ny) * static_cast<size_t>(count);
    if (buf.size() != need)
        buf.assign(need, Complex(0.0, 0.0));
    for (int j = 0; j < ny; ++j) {
        const size_t src = static_cast<size_t>(j) * nz;
        const size_t dst = static_cast<size_t>(j) * count;
        for (int m = base; m < nz; ++m)
            buf[dst + static_cast<size_t>(m - base)] = u[src + static_cast<size_t>(m)];
    }
    auto at = [&](int j, int m) -> const Complex& {
        return buf[static_cast<size_t>(j) * count + static_cast<size_t>(m - base)];
    };
    const double rows = std::max(1, nz - first);
    for (int m = first; m <= last; ++m) {
        const double t = static_cast<double>(m - first + 1) / rows;
        const double g = 0.5 * t * t;
        const int m0 = std::max(base, m - 2);
        const int m1 = std::max(base, m - 1);
        const int m2 = std::min(nz - 1, m + 1);
        const int m3 = std::min(nz - 1, m + 2);
        for (int j = 1; j < ny - 1; ++j) {
            const size_t idx = static_cast<size_t>(j) * nz + m;
            const Complex v = u[idx];
            const Complex f =
                (at(j, m0) - 4.0 * at(j, m1) + 6.0 * v - 4.0 * at(j, m2) + at(j, m3)) / 16.0;
            u[idx] = v - g * f;
        }
    }
}

} // namespace detail
} // namespace pwe
