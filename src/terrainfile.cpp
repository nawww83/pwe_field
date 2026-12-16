#include "terrainfile.h"

#include <QFile>
#include <QHash>
#include <QRegularExpression>
#include <QString>
#include <queue>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <vector>

namespace terrainfile {
namespace {

struct Line {
    int no = 0;
    QString text;
};

QStringList splitFields(const QString& line)
{
    static const QRegularExpression separator(QStringLiteral("[,\\s;]+"));
    return line.split(separator, Qt::SkipEmptyParts);
}

bool isComment(const QString& trimmed)
{
    return trimmed.isEmpty() || trimmed.startsWith(QLatin1Char('#')) ||
           trimmed.startsWith(QStringLiteral("//")) || trimmed.startsWith(QLatin1Char('%'));
}

// Известные ключи заголовка высот. Всё остальное без чисел — текстовый
// заголовок карты; строку с числами и неизвестным ключом тоже пропускаем,
// чтобы не спотыкаться о произвольные метаданные.
bool isKnownHeaderKey(const QString& key)
{
    static const QStringList known = {
        QStringLiteral("ncols"),        QStringLiteral("nrows"),     QStringLiteral("xllcorner"),
        QStringLiteral("yllcorner"),    QStringLiteral("xllcenter"), QStringLiteral("yllcenter"),
        QStringLiteral("cellsize"),     QStringLiteral("dx"),        QStringLiteral("dy"),
        QStringLiteral("nodata_value"), QStringLiteral("nodata")};
    return known.contains(key.toLower());
}

// Нечисловая строка заголовка: «ключ значение ключ значение …».
bool parseHeaderPairs(const QStringList& tokens, QHash<QString, double>& values, QString& error)
{
    if (tokens.size() % 2 != 0) {
        error = QStringLiteral("в заголовке не хватает значения для «%1»").arg(tokens.last());
        return false;
    }

    for (int i = 0; i < tokens.size(); i += 2) {
        const QString key = tokens[i].toLower();
        bool ok = false;
        const double value = tokens[i + 1].toDouble(&ok);
        if (!ok || !std::isfinite(value)) {
            error = QStringLiteral("не удалось прочитать значение «%1» для «%2»")
                        .arg(tokens[i + 1], tokens[i]);
            return false;
        }
        values.insert(key, value);
    }
    return true;
}

int columnIndex(const QStringList& tokens, const QStringList& names)
{
    for (int i = 0; i < tokens.size(); ++i) {
        const QString t = tokens[i].toLower();
        if (names.contains(t))
            return i;
    }
    return -1;
}

bool parseNumber(const QString& token, double& value)
{
    bool ok = false;
    value = token.toDouble(&ok);
    return ok;
}

// Заполняет пропуски (NaN) ближайшим известным значением: обход в ширину от
// всех валидных ячеек. Возвращает число заполненных ячеек или -1, если
// валидных не осталось.
int fillMissing(std::vector<double>& h, int nx, int ny)
{
    const size_t count = static_cast<size_t>(nx) * static_cast<size_t>(ny);
    std::vector<char> valid(count, 0);
    std::queue<int> queue;

    for (size_t i = 0; i < count; ++i) {
        if (std::isfinite(h[i])) {
            valid[i] = 1;
            queue.push(static_cast<int>(i));
        } else {
            h[i] = 0.0;
        }
    }
    if (queue.empty())
        return -1;

    int filled = 0;
    while (!queue.empty()) {
        const int index = queue.front();
        queue.pop();
        const int row = index / nx;
        const int col = index % nx;
        const double value = h[static_cast<size_t>(index)];

        for (int dr = -1; dr <= 1; ++dr) {
            for (int dc = -1; dc <= 1; ++dc) {
                if (dr == 0 && dc == 0)
                    continue;
                const int r = row + dr;
                const int c = col + dc;
                if (r < 0 || r >= ny || c < 0 || c >= nx)
                    continue;
                const int ni = r * nx + c;
                if (valid[static_cast<size_t>(ni)])
                    continue;
                valid[static_cast<size_t>(ni)] = 1;
                h[static_cast<size_t>(ni)] = value;
                queue.push(ni);
                ++filled;
            }
        }
    }
    return filled;
}

std::vector<double> clusterCoordinates(const std::vector<double>& values, double tol)
{
    std::vector<double> sorted = values;
    std::sort(sorted.begin(), sorted.end());

    std::vector<double> unique;
    for (const double v : sorted) {
        if (unique.empty() || std::abs(v - unique.back()) > tol)
            unique.push_back(v);
    }
    return unique;
}

int nearestIndex(const std::vector<double>& unique, double value, double tol)
{
    auto it = std::lower_bound(unique.begin(), unique.end(), value);
    int best = -1;
    double bestDistance = 1.0e300;

    if (it != unique.end()) {
        best = static_cast<int>(it - unique.begin());
        bestDistance = std::abs(*it - value);
    }
    if (it != unique.begin()) {
        const auto prev = std::prev(it);
        const double distance = std::abs(*prev - value);
        if (distance < bestDistance) {
            bestDistance = distance;
            best = static_cast<int>(prev - unique.begin());
        }
    }
    if (best < 0 || bestDistance > tol * 1.001)
        return -1;
    return best;
}

// Проверяет равномерность шага по отсортированным координатам.
// Пустая строка — шаг равномерный; иначе описание для предупреждения.
QString irregularStepNote(const QString& axis, const std::vector<double>& coords)
{
    if (coords.size() < 3)
        return QString();

    double minStep = 1.0e300;
    double maxStep = 0.0;
    double sum = 0.0;
    int count = 0;
    for (size_t i = 1; i < coords.size(); ++i) {
        const double step = coords[i] - coords[i - 1];
        if (!(step > 0.0))
            continue;
        minStep = std::min(minStep, step);
        maxStep = std::max(maxStep, step);
        sum += step;
        ++count;
    }
    if (count == 0)
        return QString();

    const double mean = sum / static_cast<double>(count);
    if (!(mean > 0.0))
        return QString();
    // 1% — порог, после которого шаг считается заметно неравномерным.
    if ((maxStep - minStep) / mean <= 0.01)
        return QString();

    return QStringLiteral("неравномерный шаг по %1: от %2 до %3 м (средний %4 м)")
        .arg(axis)
        .arg(QString::number(minStep, 'g', 6))
        .arg(QString::number(maxStep, 'g', 6))
        .arg(QString::number(mean, 'g', 6));
}

} // namespace

Result load(const QString& path, double xMax, double ySpan, int maxCells, double y0,
            bool noteScaling)
{
    Result result;

    if (path.trimmed().isEmpty()) {
        result.error = QStringLiteral("файл высот не выбран");
        return result;
    }

    QFile file(path);
    if (!file.open(QIODevice::ReadOnly)) {
        result.error = QStringLiteral("не удалось открыть «%1»: %2").arg(path, file.errorString());
        return result;
    }

    // Размер проверяем до чтения, иначе readAll() сначала выделит память под
    // весь файл. Лимит тот же, что обещан в документации: 128 МБ.
    constexpr qint64 kMaxFileBytes = 128 * 1024 * 1024;
    if (file.size() > kMaxFileBytes) {
        result.error = QStringLiteral("файл больше 128 МБ — слишком большой для высот");
        return result;
    }
    // size() может быть неизвестен (поток, необычная ФС) или файл могли
    // дописать после проверки — читаем не больше лимита плюс один байт.
    const QByteArray raw = file.read(kMaxFileBytes + 1);
    if (raw.size() > kMaxFileBytes) {
        result.error = QStringLiteral("файл больше 128 МБ — слишком большой для высот");
        return result;
    }

    QString text = QString::fromUtf8(raw);
    // fromUtf8() молча заменяет неверные последовательности на U+FFFD. Без
    // этой проверки файл в cp1251 («Высота», «Х», «У») превращался бы в
    // текст из символов замены, шапка таблицы не распознавалась, а строки
    // x,y,h разбирались бы как матрица — с неверными высотами.
    if (text.contains(QChar::ReplacementCharacter)) {
        result.error = QStringLiteral("файл не в кодировке UTF-8 — перекодируйте его "
                                      "(например, в Блокноте: «Сохранить как» → UTF-8)");
        return result;
    }
    if (text.startsWith(QChar(0xFEFF)))
        text.remove(0, 1);

    std::vector<Line> lines;
    {
        const QStringList rawLines = text.split(QLatin1Char('\n'));
        for (int i = 0; i < rawLines.size(); ++i) {
            QString line = rawLines[i];
            if (line.endsWith(QLatin1Char('\r')))
                line.chop(1);
            line = line.trimmed();
            if (!isComment(line))
                lines.push_back({i + 1, line});
        }
    }
    if (lines.empty()) {
        result.error = QStringLiteral("файл пуст");
        return result;
    }

    // ------------------------------------------------------------------
    // Заголовок
    // ------------------------------------------------------------------
    QHash<QString, double> header;
    bool table = false;
    int ix = -1;
    int iy = -1;
    int ih = -1;

    size_t first = 0;
    for (; first < lines.size(); ++first) {
        const QStringList tokens = splitFields(lines[first].text);
        if (tokens.isEmpty())
            continue;

        bool numeric = false;
        {
            double value = 0.0;
            numeric = parseNumber(tokens.first(), value);
        }
        if (numeric)
            break;

        // Шапка таблицы: x,y,h (или x y z / height / elevation; допускаются
        // русские «х», «у», «высота»).
        ix = columnIndex(tokens,
                         {QStringLiteral("x"), QStringLiteral("х"), QStringLiteral("easting")});
        iy = columnIndex(tokens,
                         {QStringLiteral("y"), QStringLiteral("у"), QStringLiteral("northing")});
        ih =
            columnIndex(tokens, {QStringLiteral("h"), QStringLiteral("z"), QStringLiteral("height"),
                                 QStringLiteral("elevation"), QStringLiteral("высота")});
        if (ix >= 0 && iy >= 0 && ih >= 0) {
            table = true;
            ++first;
            break;
        }
        // Часть столбцов шапки опознана, а части нет: молча разбирать такие
        // строки как матрицу нельзя — координаты стали бы высотами. Ошибку
        // даём, только если опознаны хотя бы два столбца из трёх: одиночное
        // слово вроде «Height map» остаётся текстовым заголовком карты.
        const int recognized = (ix >= 0 ? 1 : 0) + (iy >= 0 ? 1 : 0) + (ih >= 0 ? 1 : 0);
        if (recognized >= 2) {
            result.error =
                QStringLiteral("строка %1: не удалось определить столбцы таблицы — нужны x, y и h "
                               "(допускаются x y z, height, elevation, «х», «у», «высота»)")
                    .arg(lines[first].no);
            return result;
        }
        ix = iy = ih = -1;

        // Прочие нечисловые строки — пары «ключ значение» (заголовок ESRI)
        // или текстовый заголовок файла. Строку без чисел пропускаем: это
        // может быть название карты.
        bool hasNumber = false;
        for (const QString& token : tokens) {
            double v = 0.0;
            if (parseNumber(token, v) && std::isfinite(v)) {
                hasNumber = true;
                break;
            }
        }
        if (hasNumber) {
            if (!isKnownHeaderKey(tokens.first()))
                continue;
            QString error;
            if (!parseHeaderPairs(tokens, header, error)) {
                result.error = QStringLiteral("строка %1: %2").arg(lines[first].no).arg(error);
                return result;
            }
        }
    }

    if (first >= lines.size()) {
        result.error = QStringLiteral("в файле нет данных: только заголовок");
        return result;
    }

    const bool hasNodata = header.contains(QStringLiteral("nodata_value")) ||
                           header.contains(QStringLiteral("nodata"));
    const double nodata = header.value(QStringLiteral("nodata_value"),
                                       header.value(QStringLiteral("nodata"), -9999.0));

    int nx = 0;
    int ny = 0;
    std::vector<double> heights;
    // Физический размер сетки, заданный в самом файле (0 — не задан). Сетка
    // всегда раскладывается по области расчёта, поэтому сравнение с xMax и
    // ySpan показывает, меняется ли масштаб поверхности.
    double fileSpanX = 0.0;
    double fileSpanY = 0.0;

    if (table) {
        // --------------------------------------------------------------
        // Таблица x,y,h: раскладываем точки в регулярную сетку.
        // --------------------------------------------------------------
        std::vector<double> xs;
        std::vector<double> ys;
        std::vector<double> hs;
        int skippedNodata = 0;

        for (size_t i = first; i < lines.size(); ++i) {
            const QStringList tokens = splitFields(lines[i].text);
            const int need = std::max({ix, iy, ih});
            if (tokens.size() <= need) {
                result.error = QStringLiteral("строка %1: ожидалось не меньше %2 столбцов")
                                   .arg(lines[i].no)
                                   .arg(need + 1);
                return result;
            }

            double x = 0.0;
            double y = 0.0;
            double h = 0.0;
            if (!parseNumber(tokens[ix], x) || !parseNumber(tokens[iy], y) ||
                !parseNumber(tokens[ih], h)) {
                result.error =
                    QStringLiteral("строка %1: координаты или высота не число").arg(lines[i].no);
                return result;
            }
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(h)) {
                result.error = QStringLiteral("строка %1: нечисловое значение").arg(lines[i].no);
                return result;
            }
            if (hasNodata && std::abs(h - nodata) <= std::max(1.0e-9, std::abs(nodata) * 1.0e-9)) {
                ++skippedNodata;
                xs.push_back(x);
                ys.push_back(y);
                hs.push_back(std::numeric_limits<double>::quiet_NaN());
                continue;
            }
            xs.push_back(x);
            ys.push_back(y);
            hs.push_back(h);
        }

        if (xs.size() < 2) {
            result.error = QStringLiteral("в таблице меньше двух точек высот");
            return result;
        }

        const auto [xMinIt, xMaxIt] = std::minmax_element(xs.begin(), xs.end());
        const auto [yMinIt, yMaxIt] = std::minmax_element(ys.begin(), ys.end());
        const double xTol = std::max(1.0e-9, (*xMaxIt - *xMinIt) * 1.0e-6);
        const double yTol = std::max(1.0e-9, (*yMaxIt - *yMinIt) * 1.0e-6);

        const std::vector<double> ux = clusterCoordinates(xs, xTol);
        const std::vector<double> uy = clusterCoordinates(ys, yTol);
        nx = static_cast<int>(ux.size());
        ny = static_cast<int>(uy.size());
        fileSpanX = ux.back() - ux.front();
        fileSpanY = uy.back() - uy.front();

        // Регулярность шага: таблица растягивается на регулярную сетку, но
        // если исходный шаг заметно неравномерен, об этом стоит предупредить.
        const QString xStepNote = irregularStepNote(QStringLiteral("X"), ux);
        if (!xStepNote.isEmpty())
            result.notes << xStepNote;
        const QString yStepNote = irregularStepNote(QStringLiteral("Y"), uy);
        if (!yStepNote.isEmpty())
            result.notes << yStepNote;

        const long long cells = static_cast<long long>(nx) * static_cast<long long>(ny);
        if (cells > maxCells) {
            result.error = QStringLiteral("сетка %1 × %2 превышает предел %3 ячеек")
                               .arg(nx)
                               .arg(ny)
                               .arg(maxCells);
            return result;
        }

        std::vector<double> sums(static_cast<size_t>(cells), 0.0);
        std::vector<int> counts(static_cast<size_t>(cells), 0);

        for (size_t i = 0; i < xs.size(); ++i) {
            const int cx = nearestIndex(ux, xs[i], xTol);
            const int cy = nearestIndex(uy, ys[i], yTol);
            if (cx < 0 || cy < 0) {
                result.error = QStringLiteral("точки не образуют регулярную сетку по X и Y");
                return result;
            }
            const size_t index =
                static_cast<size_t>(cy) * static_cast<size_t>(nx) + static_cast<size_t>(cx);
            if (std::isfinite(hs[i])) {
                sums[index] += hs[i];
                ++counts[index];
            }
        }

        int missing = 0;
        for (const int c : counts) {
            if (c == 0)
                ++missing;
        }
        if (missing > skippedNodata || (missing > 0 && skippedNodata == 0)) {
            result.error = QStringLiteral("таблица не покрывает всю сетку: нет %1 из %2 точек; "
                                          "нужен регулярный набор x,y")
                               .arg(missing)
                               .arg(cells);
            return result;
        }

        // Дубликаты (x,y): загрузчик усредняет их высоты, но по README на
        // каждую пару x,y должна быть ровно одна высота — предупреждаем.
        int duplicates = 0;
        for (const int c : counts) {
            if (c > 1)
                duplicates += c - 1;
        }
        if (duplicates > 0)
            result.notes
                << QStringLiteral("повторяющиеся точки (x,y) усреднены: %1").arg(duplicates);

        heights.resize(static_cast<size_t>(cells));
        for (size_t i = 0; i < heights.size(); ++i)
            heights[i] = counts[i] > 0 ? sums[i] / static_cast<double>(counts[i])
                                       : std::numeric_limits<double>::quiet_NaN();
        if (missing > 0) {
            const int filled = fillMissing(heights, nx, ny);
            if (filled < 0) {
                result.error = QStringLiteral("в таблице нет ни одной точки с высотой");
                return result;
            }
            result.notes
                << QStringLiteral("NODATA заменено ближайшим значением, ячеек: %1").arg(missing);
        }

        if (skippedNodata > 0)
            result.notes << QStringLiteral("точек NODATA пропущено: %1").arg(skippedNodata);

        result.format = QStringLiteral("таблица x y h");
    } else {
        // --------------------------------------------------------------
        // Матрица чисел. Первая строка — верх карты (максимальный Y).
        // --------------------------------------------------------------
        std::vector<std::vector<double>> rows;

        for (size_t i = first; i < lines.size(); ++i) {
            const QStringList tokens = splitFields(lines[i].text);
            if (tokens.isEmpty())
                continue;
            if (rows.empty() && static_cast<long long>(tokens.size()) > maxCells) {
                result.error = QStringLiteral("сетка превышает предел %1 ячеек").arg(maxCells);
                return result;
            }
            if (!rows.empty() && static_cast<long long>(rows.size() + 1) *
                                         static_cast<long long>(rows.front().size()) >
                                     maxCells) {
                result.error = QStringLiteral("сетка %1 × %2 превышает предел %3 ячеек")
                                   .arg(rows.front().size())
                                   .arg(rows.size() + 1)
                                   .arg(maxCells);
                return result;
            }

            std::vector<double> row;
            row.reserve(static_cast<size_t>(tokens.size()));
            for (const QString& token : tokens) {
                double value = 0.0;
                if (!parseNumber(token, value)) {
                    result.error =
                        QStringLiteral("строка %1: «%2» не число").arg(lines[i].no).arg(token);
                    return result;
                }
                row.push_back(value);
            }

            if (!rows.empty() && row.size() != rows.front().size()) {
                result.error = QStringLiteral("строка %1: %2 чисел, а в первой строке %3 — "
                                              "матрица должна быть прямоугольной")
                                   .arg(lines[i].no)
                                   .arg(row.size())
                                   .arg(rows.front().size());
                return result;
            }
            rows.push_back(std::move(row));
        }

        if (rows.empty()) {
            result.error = QStringLiteral("в файле нет чисел высот");
            return result;
        }

        const int cols = static_cast<int>(rows.front().size());
        int rowCount = static_cast<int>(rows.size());

        // ESRI-заголовок задаёт размеры явно: лишние/недостающие числа — ошибка.
        // ncols и nrows проверяются независимо: заголовок может содержать
        // только одно из двух полей.
        const bool hasCols = header.contains(QStringLiteral("ncols"));
        const bool hasRows = header.contains(QStringLiteral("nrows"));
        if (hasCols || hasRows) {
            // ncols/nrows — размеры, а не просто числа: нулевые, дробные или
            // отрицательные значения раньше молча игнорировались, и матрица
            // принималась с любым числом столбцов.
            auto declaredSize = [&](const QString& key, int& value) {
                const double v = header.value(key, 0.0);
                const double rounded = std::round(v);
                if (!std::isfinite(v) || std::abs(v - rounded) > 1.0e-9 || rounded < 1.0 ||
                    rounded > 1.0e7) {
                    result.error = QStringLiteral("%1 в заголовке должно быть целым "
                                                  "положительным числом")
                                       .arg(key);
                    return false;
                }
                value = static_cast<int>(rounded);
                return true;
            };

            int declaredCols = 0;
            int declaredRows = 0;
            if (hasCols && !declaredSize(QStringLiteral("ncols"), declaredCols))
                return result;
            if (hasRows && !declaredSize(QStringLiteral("nrows"), declaredRows))
                return result;
            if (hasCols && cols != declaredCols) {
                result.error = QStringLiteral("заголовок обещает %1 столбцов, а в файле %2")
                                   .arg(declaredCols)
                                   .arg(cols);
                return result;
            }
            if (hasRows && rowCount != declaredRows) {
                result.error = QStringLiteral("заголовок обещает %1 строк, а в файле %2")
                                   .arg(declaredRows)
                                   .arg(rowCount);
                return result;
            }
            result.format = QStringLiteral("ESRI ASCII Grid");
        }
        if (result.format.isEmpty())
            result.format = QStringLiteral("матрица высот");

        const long long cells = static_cast<long long>(cols) * rowCount;
        if (cells > maxCells) {
            result.error = QStringLiteral("сетка %1 × %2 превышает предел %3 ячеек")
                               .arg(cols)
                               .arg(rowCount)
                               .arg(maxCells);
            return result;
        }

        nx = cols;
        ny = rowCount;
        heights.resize(static_cast<size_t>(cells));

        // Шаг сетки из заголовка: ESRI задаёт cellsize, а расширения —
        // отдельные dx/dy. Протяжённость считаем по узлам, как в HeightField:
        // (n − 1)·шаг — тогда сравнение с областью расчёта не даёт ложного
        // расхождения в одну ячейку.
        double fileDx = header.value(QStringLiteral("dx"), 0.0);
        double fileDy = header.value(QStringLiteral("dy"), 0.0);
        const double cellsize = header.value(QStringLiteral("cellsize"), 0.0);
        if (!(fileDx > 0.0))
            fileDx = cellsize;
        if (!(fileDy > 0.0))
            fileDy = cellsize;
        if (fileDx > 0.0)
            fileSpanX = static_cast<double>(nx - 1) * fileDx;
        if (fileDy > 0.0)
            fileSpanY = static_cast<double>(ny - 1) * fileDy;

        // Переворачиваем: в файле первая строка — верх (max Y), в HeightField
        // строка 0 — низ (min Y).
        int nodataCount = 0;
        for (int r = 0; r < ny; ++r) {
            const std::vector<double>& src = rows[static_cast<size_t>(ny - 1 - r)];
            for (int c = 0; c < nx; ++c) {
                double value = src[static_cast<size_t>(c)];
                if (!std::isfinite(value) ||
                    (hasNodata &&
                     std::abs(value - nodata) <= std::max(1.0e-9, std::abs(nodata) * 1.0e-9))) {
                    value = std::numeric_limits<double>::quiet_NaN();
                    ++nodataCount;
                }
                heights[static_cast<size_t>(r) * static_cast<size_t>(nx) + static_cast<size_t>(c)] =
                    value;
            }
        }

        if (nodataCount > 0) {
            const int filled = fillMissing(heights, nx, ny);
            if (filled < 0) {
                result.error = QStringLiteral("все высоты помечены как NODATA");
                return result;
            }
            result.notes << QStringLiteral("NODATA заменено ближайшим значением, ячеек: %1")
                                .arg(nodataCount);
        }
    }

    // ------------------------------------------------------------------
    // Общие проверки и приведение к области расчёта
    // ------------------------------------------------------------------
    if (nx <= 0 || ny <= 0 || heights.size() < static_cast<size_t>(nx) * static_cast<size_t>(ny)) {
        result.error = QStringLiteral("не удалось построить сетку высот");
        return result;
    }

    double hMin = 1.0e300;
    double hMax = -1.0e300;
    for (const double v : heights) {
        if (!std::isfinite(v)) {
            result.error = QStringLiteral("в высотах остались нечисловые значения");
            return result;
        }
        hMin = std::min(hMin, v);
        hMax = std::max(hMax, v);
    }

    if (hMin < -1.0e-9) {
        const double shift = -hMin;
        for (double& v : heights) {
            v += shift;
            if (!std::isfinite(v)) {
                result.error = QStringLiteral("высоты переполняются при подъёме до h ≥ 0");
                return result;
            }
        }
        hMax += shift;
        if (!std::isfinite(hMax)) {
            result.error = QStringLiteral("высоты переполняются при подъёме до h ≥ 0");
            return result;
        }
        result.notes << QStringLiteral("высоты подняты на %1 м, чтобы h ≥ 0")
                            .arg(QString::number(shift, 'f', 2));
        hMin = 0.0;
    }

    // Сетка всегда раскладывается по области расчёта. Если файл задаёт свои
    // размеры (cellsize/dx/dy у ESRI или диапазоны x,y у таблицы) и они
    // расходятся с областью больше чем на 1 %, масштаб поверхности изменился.
    // Без этого примечания пользователь считает, что рельеф взят «как есть».
    if (noteScaling && fileSpanX > 0.0 && fileSpanY > 0.0 && xMax > 0.0 && ySpan > 0.0) {
        const auto rescaled = [](double fileSpan, double target) {
            // 1 % — порог заметного изменения масштаба; меньшие расхождения
            // вызваны округлением координат в тексте файла.
            return std::abs(fileSpan - target) > 0.01 * std::max(std::abs(target), 1.0e-9);
        };
        if (rescaled(fileSpanX, xMax) || rescaled(fileSpanY, ySpan)) {
            result.notes << QStringLiteral(
                                "сетка файла (%1 × %2 м) масштабирована на область расчёта "
                                "(%3 × %4 м)")
                                .arg(QString::number(fileSpanX, 'g', 6),
                                     QString::number(fileSpanY, 'g', 6),
                                     QString::number(xMax, 'g', 6), QString::number(ySpan, 'g', 6));
        }
    }

    auto field = std::make_shared<pwe::HeightField>();
    field->nx = nx;
    field->ny = ny;
    field->x0 = 0.0;
    field->y0 = std::isfinite(y0) ? y0 : -0.5 * std::max(ySpan, 1.0e-6);
    field->dx = (nx > 1) ? std::max(xMax, 1.0e-6) / (nx - 1) : 1.0;
    field->dy = (ny > 1) ? std::max(ySpan, 1.0e-6) / (ny - 1) : 1.0;
    field->h = std::move(heights);
    field->minHeight = hMin;
    field->maxHeight = hMax;

    if (nx < 2 || ny < 2) {
        result.notes << QStringLiteral("сетка %1 × %2: вдоль одной из осей высота постоянна")
                            .arg(nx)
                            .arg(ny);
    }

    result.field = std::move(field);
    result.ok = true;
    return result;
}

} // namespace terrainfile
