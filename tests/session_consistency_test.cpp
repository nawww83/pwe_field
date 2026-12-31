// Согласованность кодеков сеанса в Main.qml.
//
// sessionData() записывает параметры расчёта в JSON, applySession()
// восстанавливает их обратно. Слоя QML-тестов в проекте нет, поэтому
// соответствие проверяется по тексту Main.qml: каждый ключ из объекта
// "params" обязан иметь присваивание p.<имя> = ... в applySession().
// Именно здесь однажды потерялся xMax: сеанс сохранял дальность трассы, а
// открытие её не восстанавливало.
//
// Это не замена полноценному QML-тесту, а дешёвый сторож от рассинхронизации
// двух списков, которые обязаны совпадать.

#include <cctype>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <set>
#include <string>
#include <vector>

#ifndef PWE_MAIN_QML
#error "PWE_MAIN_QML должен задавать путь к Main.qml (см. CMakeLists.txt)"
#endif

namespace {

int g_failures = 0;

void check(bool condition, const std::string& name, const std::string& detail = {})
{
    std::cout << (condition ? "[ OK ] " : "[FAIL] ") << name;
    if (!detail.empty())
        std::cout << " — " << detail;
    std::cout << '\n';
    if (!condition)
        ++g_failures;
}

bool isIdent(char c)
{
    return std::isalnum(static_cast<unsigned char>(c)) || c == '_';
}

std::string readFile(const char* path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in)
        return {};
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

// Тело функции: от начала и до следующей функции верхнего уровня (в файле
// они выровнены по четыре пробела).
std::string functionBody(const std::string& text, size_t start)
{
    const size_t end = text.find("\n    function ", start + 1);
    return text.substr(start, (end == std::string::npos ? text.size() : end) - start);
}

// Тело объекта "params": {...} внутри фрагмента. Значения там — только
// p.<имя>, поэтому подсчёт скобок по тексту корректен.
std::string paramsObject(const std::string& text)
{
    const size_t key = text.find("\"params\"");
    if (key == std::string::npos)
        return {};
    const size_t open = text.find('{', key);
    if (open == std::string::npos)
        return {};
    int depth = 0;
    for (size_t i = open; i < text.size(); ++i) {
        if (text[i] == '{')
            ++depth;
        else if (text[i] == '}' && --depth == 0)
            return text.substr(open, i - open + 1);
    }
    return {};
}

// Ключи вида "name": внутри объекта.
std::set<std::string> quotedKeys(const std::string& block)
{
    std::set<std::string> keys;
    for (size_t i = 0; i < block.size(); ++i) {
        if (block[i] != '"')
            continue;
        const size_t close = block.find('"', i + 1);
        if (close == std::string::npos)
            break;
        size_t k = close + 1;
        while (k < block.size() && std::isspace(static_cast<unsigned char>(block[k])))
            ++k;
        if (k < block.size() && block[k] == ':')
            keys.insert(block.substr(i + 1, close - i - 1));
        i = close;
    }
    return keys;
}

// Имена свойств p.<name>, которым что-то присваивается (не сравнение).
std::set<std::string> assignedProperties(const std::string& body)
{
    std::set<std::string> props;
    const std::string needle = "p.";
    for (size_t pos = body.find(needle); pos != std::string::npos;
         pos = body.find(needle, pos + 1)) {
        // Отсекаем "app.x", "snap.x" и т. п.: перед «p.» должен быть не
        // идентификатор и не точка.
        if (pos > 0) {
            const char prev = body[pos - 1];
            if (isIdent(prev) || prev == '.')
                continue;
        }
        size_t k = pos + needle.size();
        std::string name;
        while (k < body.size() && isIdent(body[k]))
            name.push_back(body[k++]);
        while (k < body.size() && std::isspace(static_cast<unsigned char>(body[k])))
            ++k;
        if (!name.empty() && k < body.size() && body[k] == '=' &&
            (k + 1 >= body.size() || body[k + 1] != '='))
            props.insert(name);
    }
    return props;
}

} // namespace

int main()
{
    const std::string text = readFile(PWE_MAIN_QML);
    check(!text.empty(), "Main.qml читается", PWE_MAIN_QML);
    if (text.empty())
        return 1;

    const size_t sessionAt = text.find("function sessionData");
    const size_t applyAt = text.find("function applySession");
    check(sessionAt != std::string::npos && applyAt != std::string::npos,
          "Main.qml: обе функции сеанса найдены");
    if (sessionAt == std::string::npos || applyAt == std::string::npos)
        return 1;

    const std::string savedBlock = paramsObject(functionBody(text, sessionAt));
    const std::set<std::string> saved = quotedKeys(savedBlock);
    const std::string applyBody = functionBody(text, applyAt);
    const std::set<std::string> applied = assignedProperties(applyBody);

    // Разумный минимум: список параметров сеанса не должен «схлопнуться» из-за
    // изменения разметки файла — иначе тест прошёл бы вхолостую.
    check(saved.size() >= 40, "Разбор sessionData нашёл параметры",
          "ключей: " + std::to_string(saved.size()));
    if (saved.size() < 40)
        return 1;

    // Ключи, которые восстанавливаются под другим именем свойства.
    const std::map<std::string, std::string> aliases = {{"refractivityM0", "earthM0"}};

    std::vector<std::string> missing;
    for (const std::string& key : saved) {
        const auto it = aliases.find(key);
        const std::string target = (it != aliases.end()) ? it->second : key;
        if (applied.find(target) == applied.end())
            missing.push_back(key);
    }

    std::string detail;
    for (const std::string& key : missing)
        detail += (detail.empty() ? "" : ", ") + key;
    check(missing.empty(), "sessionData и applySession восстанавливают одни и те же параметры",
          missing.empty() ? "параметров: " + std::to_string(saved.size())
                          : "не восстановлены: " + detail);

    // Прямая регрессия: дальность трассы обязана быть и в сохранении, и в
    // восстановлении (README, раздел «Сеанс и сброс»).
    check(saved.count("xMax") > 0 && applied.count("xMax") > 0,
          "Сеанс сохраняет и восстанавливает xMax");

    // Параметры МКД «свечка» входят и в запись объекта, и в восстановление.
    check(text.find("\"floors\"") != std::string::npos &&
              text.find("\"ceilingHeight\"") != std::string::npos &&
              text.find("\"glazing\"") != std::string::npos &&
              text.find("\"windowWalls\"") != std::string::npos &&
              text.find("p.objectFloors = firstObject.floors") != std::string::npos &&
              text.find("p.objectWindowWalls = firstObject.windowWalls") != std::string::npos,
          "Сеанс сохраняет и восстанавливает параметры МКД «свечка»");

    // Параметры пирамиды-объекта входят в запись объекта и восстановление.
    check(text.find("\"pyramidTruncation\"") != std::string::npos &&
              text.find("\"roundRadius\"") != std::string::npos &&
              text.find("p.objectPyramidTruncation = firstObject.pyramidTruncation") !=
                  std::string::npos &&
              text.find("p.objectRoundRadius = firstObject.roundRadius") != std::string::npos,
          "Сеанс сохраняет и восстанавливает параметры пирамиды-объекта");

    // Сглаживание профилей — настройка вида: состояние окон сохраняется в
    // сеансе и восстанавливается при открытии.
    check(text.find("\"verticalProfileSmooth\"") != std::string::npos &&
              text.find("\"horizontalProfileSmooth\"") != std::string::npos &&
              applyBody.find("view.verticalProfileSmooth") != std::string::npos &&
              applyBody.find("view.horizontalProfileSmooth") != std::string::npos,
          "Сеанс сохраняет и восстанавливает сглаживание профилей");

    // Авто-сетка планирует область по тем же настройкам PML, что уйдут в
    // расчёт: wideAngle и pmlTargetDb меняют толщину слоя в tunePml. Если их
    // не передать, suggestGrid заложит более тонкий слой, чем выберет
    // решатель, и луч на конце трассы окажется в PML.
    const size_t autoGridAt = text.find("function applyAutoGrid");
    check(autoGridAt != std::string::npos, "Main.qml: applyAutoGrid найдена");
    if (autoGridAt != std::string::npos) {
        const std::string autoBody = functionBody(text, autoGridAt);
        check(autoBody.find("\"wideAngle\"") != std::string::npos &&
                  autoBody.find("\"pmlTargetDb\"") != std::string::npos,
              "applyAutoGrid передаёт wideAngle и pmlTargetDb");
    }

    // Качество выбранной авто-сетки должно явно уходить в advise/start:
    // иначе backend восстанавливает его из фактического шага, а округление
    // Ny/Nz до степени двойки завышает качество и даёт лишнее предупреждение
    // «сетка не разрешает объект» (например, для диэлектрика с εr = 15).
    const size_t calcAt = text.find("function calcParams");
    check(calcAt != std::string::npos, "Main.qml: calcParams найдена");
    if (calcAt != std::string::npos) {
        const std::string calcBody = functionBody(text, calcAt);
        check(calcBody.find("params.quality") != std::string::npos &&
                  calcBody.find("autoGridQuality.currentIndex") != std::string::npos &&
                  calcBody.find("params.autoGrid") != std::string::npos,
              "calcParams передаёт качество авто-сетки и признак autoGrid");
    }

    // Поле сохраняется одной кнопкой, формат выбирается по расширению
    // (*.pwefield — без сжатия, *.pwefieldz — сжатый без потерь).
    check(text.find("saveFieldCompressedDialog") == std::string::npos &&
              text.find("backend.fieldSaveTarget") != std::string::npos &&
              text.find("backend.startFieldSaveByExtension") != std::string::npos &&
              text.find("fieldSaveProgressDialog") != std::string::npos,
          "Main.qml: сохранение поля одной кнопкой, формат по расширению");

    // После загрузки сеанса на карте остаётся прежний результат, но входные
    // параметры уже новые. Предупреждения прошлого прогона (PML и опции)
    // должны сбрасываться, иначе они выглядят как отчёт о сеансе.
    check(applyBody.find("backend.clearRunHints()") != std::string::npos,
          "applySession сбрасывает подсказки прошлого расчёта");

    // Программная установка autoGrid.checked не эмитит onToggled, поэтому
    // applySession обязан перепланировать область сам. Иначе остаются шаги,
    // сохранённые в сеансе: область может оказаться уже луча, и подсказка
    // «не оптимально» («луч шире видимой области») висит после открытия
    // сеанса до ручного переключения авто-сетки.
    check(applyBody.find("applyAutoGrid()") != std::string::npos,
          "applySession перепланирует авто-сетку после загрузки");
    check(applyBody.find("adviceTimer.restart()") != std::string::npos,
          "applySession пересчитывает подсказку после загрузки");

    std::cout << '\n';
    if (g_failures == 0)
        std::cout << "Все проверки пройдены.\n";
    else
        std::cout << "Провалено проверок: " << g_failures << '\n';
    return g_failures == 0 ? 0 : 1;
}
