#pragma once

#include "antenna.hpp"
#include "common.hpp"
#include "object.hpp"
#include "terrain.hpp"

#include <atomic>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace pwe {

enum class DisplayMode {
    AttenuationDb, // 20 log10(|u| / |u_free|) — множитель ослабления
    // 20 log10(|u|), где |u| нормировано на max|u| в плоскости источника:
    // 0 дБ — пик апертуры при x = x0, а не мощность и не изотропное поле.
    FieldDb,
    LossDb // 20 log10(4πx/λ) + ослабление относительно свободного поля
};

enum class Polarization {
    Horizontal,
    Vertical
};

// Фазовые множители многопроходного учёта отражений от крупного объекта
// (конвенция e^{−iωt}, см. docs/model.md § 5.10).
//   прямой→обратный: u_src(x_inj) = Δf·R·u_pass1(x_inj)·e^{ik0(2·x_inj − x_max)};
//   обратный→прямой: u_src(x_inj) = Δf·R·u_pass2(x_max − x_inj)·e^{ik0(x_max − 2·x_inj)};
//   вклад обратного прохода в срез на физической дальности x:
//     u_pass2(x_max − x)·e^{ik0(x_max − 2·x)}.
inline Complex reflectionPhaseForwardToBackward(double k0, double xMax, double xInj)
{
    const double phase = k0 * (2.0 * xInj - xMax);
    return Complex(std::cos(phase), std::sin(phase));
}

inline Complex reflectionPhaseBackwardToForward(double k0, double xMax, double xInj)
{
    const double phase = k0 * (xMax - 2.0 * xInj);
    return Complex(std::cos(phase), std::sin(phase));
}

inline Complex reflectionPhaseBackwardSlice(double k0, double xMax, double x)
{
    const double phase = k0 * (xMax - 2.0 * x);
    return Complex(std::cos(phase), std::sin(phase));
}

struct SolverConfig {
    GridConfig grid;
    TerrainConfig terrain;
    AntennaConfig antenna;

    double frequencyHz = 1.0e9;

    // Рефракция в атмосфере через эффективный радиус Земли R_eff = k·R⊕.
    // Модифицированный индекс преломления m(z') = 1 + (M0 + z'/R_eff·10^6)·10^-6
    // (z' — высота над поверхностью) даёт в уравнении член
    // i·k0·(M0·10^-6 + z'/R_eff)·u, то есть луч искривляется вниз с радиусом
    // R_eff. 0 — плоская Земля (без рефракции), 4/3 — стандартная атмосфера.
    double earthRadiusFactor = 0.0;

    // Значение модифицированной рефракции M = (m − 1)·10^6 на нулевой высоте
    // (у поверхности), M-единицы: M(z') = M0 + z'/R_eff·10^6. Постоянная часть
    // M0 — общий фазовый множитель exp(i·k0·M0·10^-6·x), поэтому на |u| она не
    // влияет и в разностную схему не входит (см. solver.cpp): M0 задаёт
    // абсолютный уровень профиля M(z'), а его наклон — R_eff. Стандартная
    // атмосфера у моря: M0 ≈ 315 M-ед.
    double refractivityM0 = 0.0;

    double x0 = 0.0;     // м, начало трассы
    double xMax = 300.0; // м, конец трассы
    double dx = 1.0;     // м, шаг марша

    double epsR = 15.0; // относительная диэлектрическая проницаемость почвы
    double sigma = 0.005; // проводимость почвы, См/м
    Polarization polarization = Polarization::Horizontal;

    // Крупный объект в области расчёта (здание, сфера и т. п.): объёмное
    // включение с электрофизическими свойствами либо непрозрачная маска.
    // См. src/core/object.hpp.
    // object — прежний одиночный объект (для обратной совместимости);
    // objects — список объектов. Если список непуст, используется он, а
    // object игнорируется.
    ObjectConfig object;
    std::vector<ObjectConfig> objects;

    // Пределы для авто-уточнения поперечной сетки внутри объекта (задаёт
    // backend по доступной памяти). 0 — без ограничения. maxCells — суммарное
    // число ячеек базовой и уточнённой сеток; maxGridNy/maxGridNz — пределы
    // размеров уточнённой сетки.
    long long maxCells = 0;
    int maxGridNy = 0;
    int maxGridNz = 0;

    int pmlWidth = 16; // ширина PML-слоя, узлов
    double pmlStrength = 8.0; // максимальная мнимая часть растяжения координаты

    // Автонастройка PML: ширина, сила и угловой PML подбираются по частоте,
    // сетке, ширине луча и рельефу (см. tunePml). Явные pmlWidth/pmlStrength
    // при этом не используются.
    bool autoPml = false;
    // Целевое подавление отражения на расчётном угле, дБ (амплитуда).
    double pmlTargetDb = -60.0;

    double sorOmega = 1.0;
    int sorMaxIter = 80;
    double sorTol = 1.0e-5;

    // Число потоков решателя: 0 — авто (быстрые ядра на гибридном CPU,
    // иначе все ядра, видимые OpenMP), 1 — последовательный расчёт.
    int threads = 0;

    // Живое число потоков: если задано, решатель читает его заново на каждом
    // шаге и итерации SOR. Поэтому считать можно начать с одним числом, а
    // потом менять его на ходу (в том числе на паузе) без перезапуска.
    // Значение трактуется так же, как threads: 0 — авто.
    std::shared_ptr<std::atomic<int>> liveThreads;

    std::vector<double> sliceRanges; // м, дальности, на которых нужны срезы
    DisplayMode mode = DisplayMode::AttenuationDb;

    // Сколько узлов PML срезать при выводе. < 0 — взять pmlWidth.
    int cropMargin = -1;

    // Опорное поле на срезе считать по точному закону распространения
    // (√(k0² − κ²)) вместо параксиального κ²/(2k0). Нужно для проверки
    // углового диапазона модели: с параксиальным опорным полем F меряет не
    // ошибку модели, а разницу между параксиальной и точной фазой.
    bool exactReference = false;

    // Широкоугольная коррекция (split-step): после каждого сошедшегося шага
    // в поперечном спектре добавляется недостающая фаза точного
    // распространения. Сам шаг и его итерации не меняются, поэтому
    // сходимость SOR не затрагивается. Опорное поле при этом считается
    // точным (см. exactReference).
    bool wideAngle = false;

    // Точный учёт наклона рельефа вдоль трассы. В схеме член −2ik0 hx ∂u/∂z'
    // берётся разностью против потока: она устойчива при любом наклоне, но
    // вносит численную диффузию ~ |hx|·dz/2, которая гасит поперечные
    // компоненты тем сильнее, чем круче склон. При включённом флаге этот
    // член выносится из прогонки и применяется отдельным шагом как точный
    // сдвиг поля по z' в спектре (множитель exp(i·hx·k_z·dx)). Сдвиг
    // унитарен, поэтому ограничение на шаг и наклон снимается, а форма луча
    // на склоне перестаёт расплываться. Дороже на одно одномерное БПФ вдоль
    // Z на шаг.
    bool spectralSlope = false;

    // Смешанный член ∂²/∂y∂z от наклона рельефа вдоль Y (hy). Диагностика
    // устойчивости: при false он не входит в шаг, и наклон вдоль Y
    // учитывается только через (1+hy²)∂²_z и −hyy ∂_z. На пирамиде hy ≈ 1.2
    // (склон ~50°), а член берётся с текущей итерации, поэтому он первым
    // подозревается в разгоне поля в верхнем PML.
    bool mixedSlope = true;

    // Гасить смешанный член ∂²/∂y∂z в PML (см. mixedSlopeWeight в
    // solver_internal.hpp).
    // В рабочей области он сохраняется полностью; в слое плавно выключается
    // по локальной величине растяжения. false — оставить как есть (для
    // диагностики: на пирамиде это даёт разгон поля в верхнем PML).
    bool mixedFadeInPml = true;

    // Маска широкоугольной коррекции у PML. Коррекция выключается плавно в
    // физической области перед слоем и не применяется внутри PML: там
    // координата растянута, и свободная фаза неверна. false — применять
    // коррекцию по всему полю (для сравнения; на практике даёт паразитные
    // волны у границ).
    bool wideAnglePmlMask = true;

    // Приземлённое затухание в боковых полосах PML. Боковой слой растягивает
    // только Y, поэтому составляющая с малым k_y в нём почти не гасится, а
    // отражённая от земли внутри полосы может вернуться в рабочую область.
    // Дополнительное растяжение по Z в полосе равно нулю на самой земле и
    // растёт с высотой, поэтому условие Леонтовича в узле у поверхности
    // остаётся физическим. false — прежнее поведение (для сравнения).
    bool cornerPml = true;

    // Считать ли опорное поле свободного пространства для кадров живой карты.
    // Опорное поле нужно только режимам «Множитель F» и «Потери»: это
    // обратное БПФ на каждый кадр. В режиме «Поле» кадр его не использует,
    // и если указатель задан, а флаг взведён, БПФ для кадра пропускается.
    // Итоговые срезы опорное поле считают всегда: по нему переключается
    // режим вывода без повторного счёта. nullptr — считать всегда.
    const std::atomic_bool* skipLiveReference = nullptr;
};

// Список объектов конфигурации: при непустом objects он главный, иначе
// используется одиночный object (обратная совместимость).
inline std::vector<ObjectConfig> objectConfigs(const SolverConfig& cfg)
{
    if (!cfg.objects.empty())
        return cfg.objects;
    return {cfg.object};
}

// Включённые объекты конфигурации (в порядке списка).
inline std::vector<ObjectConfig> enabledObjectConfigs(const SolverConfig& cfg)
{
    std::vector<ObjectConfig> out;
    for (const ObjectConfig& o : objectConfigs(cfg)) {
        if (o.enabled)
            out.push_back(o);
    }
    return out;
}

// План автоматического уточнения поперечной сетки (Y–Z) внутри крупного
// объекта. Пока волна идёт вне объекта, марш идёт на базовой сетке; при
// входе в диапазон x объекта поле интерполируется на сетку, уплотнённую в
// scale раз по каждой поперечной оси (физическая область и толщина PML
// сохраняются), а при выходе возвращается на базовую. См. src/core/solver/solver.cpp.
struct ObjectRefinement {
    bool active = false;   // уточнение будет применяться
    int requiredScale = 1; // требуемый фактор (степень двойки)
    int scale = 1;         // фактический фактор с учётом пределов
    bool limited = false;  // пределы не позволяют взять requiredScale
};
ObjectRefinement planObjectRefinement(const SolverConfig& cfg, const ObjectGeometry& g);
// Общий план для нескольких объектов: максимальный требуемый фактор и
// общие пределы памяти/размеров сетки.
ObjectRefinement planObjectRefinement(const SolverConfig& cfg,
                                      const std::vector<ObjectGeometry>& objects);

// Результат автонастройки PML: что выбрано и при каком расчётном угле.
struct PmlAutoResult {
    bool enabled = false;
    int width = 0;         // узлов
    double strength = 0.0; // максимальная мнимая часть растяжения
    bool corner = false; // приземлённое затухание в боковых полосах
    int cropMargin = 0;          // сколько узлов срезать при выводе
    double designAngleDeg = 0.0; // расчётный угол прихода к границе
    double expectedDb = 0.0; // ожидаемое подавление на этом угле, дБ
};

// Подбор параметров PML по текущим настройкам: частоте, сетке, ширине луча
// и рельефу. См. src/core/solver/solver_pml.cpp.
PmlAutoResult tunePml(const SolverConfig& cfg);

// Ожидаемое отражение от слоя, дБ. Считается по тому же профилю, что строит
// makePmlAxis: ослабление идёт по Im(1/s) = a/(1+a²), поэтому при a ≫ 1 слой
// поглощает хуже, чем при a ≈ 3. width — узлов, h — шаг сетки по нормали
// (для бокового слоя dy, для верхнего dz; берётся худшая из осей).
double pmlReflectionDb(double width, double strength, double h, double angleDeg,
                       double frequencyHz);

// Сколько узлов нужно слою, чтобы на шаге h при угле angleDeg дать targetDb.
// marginNp — запас по неперам (широкоугольная коррекция расширяет спектр
// углов, для неё берётся 1.5). Значение не ограничено геометрией сетки:
// ограничение — pmlMaxWidth.
int pmlWidthForTarget(double frequencyHz, double h, double angleDeg, double targetDb,
                      double marginNp = 1.0);

// Предел ширины авто-PML для сетки ny×nz: слой не должен съедать заметную
// часть области. Общий для решателя и для подсказок интерфейса, чтобы
// «видимая область» считалась по той же ширине, что выберет tunePml.
int pmlMaxWidth(int ny, int nz);

// Абсолютный предел ширины слоя (узлов) — для оценки размера области под
// авто-PML, когда сетка ещё не выбрана.
int pmlHardMaxWidth();

// Оценка необходимости численных опций и качества PML — до запуска расчёта.
// Ничего не считает: только смотрит на геометрию трассы, рельеф, сетку и
// ширину луча. Нужна, чтобы подсказать «включите широкоугольную коррекцию /
// точный наклон» и предупредить, что заданный PML слаб и даст отражения.
struct SolverAdvice {
    // Наклон рельефа вдоль трассы и поперёк неё.
    double maxSlopeDeg = 0.0;  // наибольший наклон |h_x|, °
    double maxSlopeYDeg = 0.0; // наибольший наклон |h_y|, °
    double slopeShearM = 0.0; // полный сдвиг по z′ вдоль худшей линии, м
    double slopeLossDb = 0.0; // оценка потерь без точного наклона, дБ
    bool spectralSlopeNeeded = false;
    bool spectralSlopeCritical = false;

    // Углы за пределами параксиальной модели.
    double maxAngleDeg = 0.0; // наибольший значимый угол к оси, °
    double phaseErrorDeg = 0.0; // накопленная фазовая ошибка за трассу, °
    double rayShiftM = 0.0; // поперечный снос луча из-за ошибки угла, м
    // wideAngleNeeded — мягкая рекомендация: по углу луча/рельефу или
    // из-за включённого крупного объекта в области расчёта; critical — только
    // по фазовой ошибке/сносу луча.
    bool wideAngleNeeded = false;
    bool wideAngleCritical = false;

    // PML: фактические параметры и ожидаемое подавление на расчётном угле.
    bool pmlAuto = false;
    int pmlWidth = 0;
    double pmlStrength = 0.0;
    double pmlAngleDeg = 0.0;
    double pmlSuppressionDb = 0.0; // отрицательное: −60 — хорошо
    int pmlWidthTuned = 0;
    double pmlStrengthTuned = 0.0;
    double pmlTunedDb = 0.0;
    bool pmlWeak = false; // слабее 20 дБ — заметные отражения
    bool pmlCritical = false; // слабее 10 дБ — отражения сопоставимы с полем

    // Перетяжка источника: для угловой полуширины θ по уровню 1/e поле на
    // апертуре имеет полуширину w0 = λ/(π·θ). Узкий луч требует широкой
    // апертуры, и на малых дальностях именно она задаёт видимую ширину.
    // Значения — сырые w0 (1/e), без запаса на хвост.
    double sourceApertureHalfYM = 0.0;
    double sourceApertureHalfZM = 0.0;
    // Верх апертуры с запасом 2·w0z над фазовым центром, м.
    double sourceApertureTopZM = 0.0;
    // Физическая область сетки без PML, в которой должна помещаться апертура.
    double physicalHalfYM = 0.0;
    double physicalTopZM = 0.0;
    // true, если хвост апертуры (2·w0) выходит за физическую область: PML
    // срезает источник, и на карте появляется ложное расширение/фокусировка.
    bool sourceApertureClippedY = false;
    bool sourceApertureClippedZ = false;

    // Луч на конце трассы: полуширина по Y и верх по Z′ с зоной Френеля. Если
    // они выходят за физическую область, поглощающий слой режет основной
    // лепесток, и дальние срезы определяются поглощением, а не физикой.
    double beamHalfYM = 0.0;
    double beamTopZM = 0.0;
    bool beamClippedY = false;
    bool beamClippedZ = false;

    // Крупный объект: разрешение поперечной сетки внутри диэлектрика и
    // предупреждения о положении. Шаг по X внутри диэлектрика ограничивается
    // по фазовому набегу объёмного члена (objectAxialStepLimit).
    int objectCount = 0;              // число включённых объектов
    bool objectResolutionLow = false; // dy или dz больше предела объекта
    bool objectOutsidePhysical = false; // объект не попадает в видимую область
    bool objectInPml = false; // объект попадает в поглощающий слой
    double objectCellLimitM = 0.0;    // предел поперечного шага объекта
    int objectAutoRefineRequired = 1; // нужный фактор уточнения сетки
    int objectAutoRefineFactor = 1; // фактический фактор (1 — без уточнения)
    bool objectAutoRefineLimited = false; // пределы памяти/размеров не дают нужный
    int objectReflectionPasses = 1; // эффективное число проходов (0 — авто, 1..3)
    bool objectReflectionAuto = false; // среди объектов выбран авто-режим
    // Множитель оценки времени расчёта из-за отражённых проходов: 1 для
    // одного прохода, 1.5 для двух, 2 для трёх, 4.5 для авто (верхняя оценка
    // до kAutoReflectionMaxPasses проходов; дополнительные проходы идут
    // укороченным участком и без уточнения сетки, поэтому дешевле прямого).
    double objectReflectionTimeMultiplier = 1.0;
};

// Множитель оценки времени для отражённых проходов (см. выше). Нужен и
// подсказкам, и авто-сетке, чтобы оценка и тексты совпадали.
double reflectionTimeMultiplier(int passes, bool enabled);

// См. src/core/advice.cpp.
SolverAdvice adviseSolver(const SolverConfig& cfg);

// Быстрая оценка максимального наклона рельефа по области
// [x0, xMax] × [−halfY, halfY]. Нужна авто-сетке, чтобы уплотнить шаг под
// крутой клин/пирамиду: сама геометрия луча наклон не учитывает. Поле не
// считается — только семплируется h(x,y).
struct TerrainSlopes {
    double maxSlopeX = 0.0;
    double maxSlopeY = 0.0;
};
TerrainSlopes estimateTerrainSlopes(const TerrainConfig& terrain, double x0, double xMax,
                                    double halfY, int samplesX = 200, int samplesY = 96);

struct FieldSlice {
    double x = 0.0;

    int ny = 0; // размеры уже обрезанной (физической) области
    int nz = 0;
    double dy = 0.0;
    double dz = 0.0;

    double yMin = 0.0;
    double yMax = 0.0;
    double zMin = 0.0;
    double zMax = 0.0;

    std::vector<float> values; // ny*nz, дБ: абсолютное поле 20·lg|u|,
                               // 0 дБ = max|u| в плоскости источника (x0).
                               // float: 4 Б на ячейку вместо 8 Б у double;
                               // для дБ-шкалы точности float более чем достаточно.
    // Опорное поле свободного пространства в той же точке, дБ (абсолютная
    // шкала, как у values). -1e30 — только численный ноль (|u_free| не
    // отличимо от нуля). Порог осмысленности F задаёт вывод: глубже
    // динамического диапазона опорного поля отношение теряет смысл.
    // F = values - refDb.
    std::vector<float> refDb; // ny*nz
    // Посчитано ли опорное поле для этого среза. false — кадр живой карты в
    // режиме «Поле», где опорное поле не нужно (БПФ пропущено); refDb тогда
    // пуст, а режимы, которым нужен опорный, показывают «нет данных».
    bool hasReference = true;
    // 20·lg(max|u_free|) на срезе — максимум свободного поля (по оси луча).
    // По нему нормируется ослабление для режима потерь; в отличие от
    // локального refDb, эта величина не обращается в −∞ в нулях ДН.
    double refMaxDb = 0.0;
    std::vector<double> terrain; // ny, высота рельефа h(x, y) на дальности среза, м

    // min/max по срезу в дБ, посчитанные решателем (кламп −120…+40). Это
    // собственная статистика ядра: её читают тесты и внешние потребители.
    // Backend для карты и сводки считает свою — по процентилям и с учётом
    // режима вывода, — поэтому эти поля в интерфейс не попадают.
    double minDb = 0.0;
    double maxDb = 0.0;

    // Максимум 20*log10(|u| / max|u_free|) по срезу: насколько поле
    // превышает максимум свободного поля. Пассивный рельеф не может давать
    // заметно больше нуля; большие значения — признак численного артефакта.
    double fieldExcessDb = -1.0e300;
};

struct SolverResult {
    bool ok = false;
    bool canceled = false;
    std::string error;

    std::vector<FieldSlice> slices;

    double elapsedSec = 0.0;
    int steps = 0;
    double avgSorIterations = 0.0;
    double wavelength = 0.0;
    int threads = 1; // сколько потоков реально использовано

    // Номинальный шаг по X, с которым шёл марш, и самый мелкий фактический
    // шаг (дробление из-за несходимости, кривизна объекта или ограничение
    // фазового набега внутри диэлектрика).
    double effectiveDx = 0.0;
    double minDx = 0.0;
    // Сколько раз дробили шаг по X: 0 — заданного шага хватило везде.
    int refinedSteps = 0;
    // Сколько шагов по X не сошлось по итерациям SOR. Обычно 0: если
    // итерации расходятся, шаг дробится (см. effectiveDx/refinedSteps).
    int sorFailures = 0;
    // Сколько проходов отражений реально выполнено: 1..3 в ручном режиме
    // или до kAutoReflectionMaxPasses в авто (остановка по пустым источникам
    // или норме ниже порога). Без многопроходного расчёта — 1.
    int reflectionPassesUsed = 1;
    // Сколько раз применялась широкоугольная коррекция и сколько секунд она
    // заняла. На микрошагах внутри объекта коррекция накапливается и
    // применяется реже, чем число шагов марша.
    long wideAngleCalls = 0;
    double wideAngleSec = 0.0;
    // Время и число кадров живой карты: нужны оценке времени, чтобы отделить
    // равномерную по трассе стоимость кадров от стоимости итераций SOR.
    double liveSec = 0.0;
    long liveFrames = 0;

    // Авто-уточнение поперечной сетки внутри крупного объекта: фактический
    // фактор, число шагов на уточнённой сетке и был ли фактор ограничен.
    int objectRefineFactor = 1;
    int objectRefineSteps = 0;
    bool objectRefineLimited = false;

    // Предохранитель пассивности PML: сколько шагов он срабатывал и сколько
    // гашений столбцов (верхний слой) и полос (боковые) сделал всего. Счёт по
    // шагам: столбец, погашенный на десяти шагах, даёт десять. Обычно 0.
    int pmlGuardEvents = 0;
    long pmlGuardHits = 0;

    // Максимум fieldExcessDb по всем срезам (см. FieldSlice).
    double fieldExcessDb = -1.0e300;

    // Фактические параметры PML: при autoPml — подобранные, иначе заданные.
    PmlAutoResult pml;
};

// Сколько потоков решатель берёт по умолчанию (cfg.threads = 0): на гибридном
// CPU — только быстрые ядра (E-ядра срывают барьеры OpenMP), иначе все
// логические CPU, которые видит OpenMP, минус резерв для интерфейса и
// системы. Без OpenMP — 1.
int defaultThreadCount();

// Структурированные сведения о прогрессе прохода. Доля fraction — общая
// доля прогресса (для полосы прогресса и журнала), passFraction — доля
// текущего прохода от его собственной работы. В авто-режиме число будущих
// проходов заранее неизвестно: estimatedPassesLeft — оценка числа проходов
// ПОСЛЕ текущего по норме источников отражения. Интерфейсу эта оценка нужна
// для честной оценки остатка времени, пока общая доля ещё резервирует
// запланированный максимум проходов.
struct SolverProgressInfo {
    double fraction = 0.0;
    int passIndex = 1;
    int passCount = 1;
    bool autoPasses = false;
    double passFraction = 0.0;
    // Время с начала текущего прохода по часам решателя: ETA не зависит от
    // задержек очереди событий и учитывает первый шаг прохода.
    double passElapsedSec = 0.0;
    int estimatedPassesLeft = 0;
};

class PweSolver {
public:
    using ProgressFn = std::function<void(double fraction, const std::string& message)>;
    using ProgressInfoFn =
        std::function<void(const SolverProgressInfo& info, const std::string& message)>;
    // Промежуточный срез для живой карты во время счёта. Вызывается из
    // потока решателя примерно каждый метр марша (точный шаг см. solver.cpp);
    // срез уже обрезан по PML и готов к выводу. shared_ptr — чтобы не копировать
    // сетку лишний раз между потоками.
    using LiveFn = std::function<void(std::shared_ptr<const FieldSlice>)>;

    // currentX — текущая физическая дальность марша (обновляется после каждого
    // принятого шага и при смене прохода): по ней интерфейс рисует индикатор
    // продвижения вдоль трассы, в том числе в обратном проходе отражений.
    SolverResult run(const SolverConfig& cfg, const std::atomic_bool* cancel = nullptr,
                     const ProgressFn& progress = {}, const LiveFn& live = {},
                     const std::atomic_bool* pause = nullptr,
                     std::atomic<double>* currentX = nullptr,
                     const ProgressInfoFn& progressInfo = {}) const;
};

} // namespace pwe
