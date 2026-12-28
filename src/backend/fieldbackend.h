#pragma once

#include "solver/solver.hpp"
#include "terrainfile.h"

#include <QElapsedTimer>
#include <QFuture>
#include <QImage>
#include <QObject>
#include <QStringList>
#include <QTimer>
#include <QVariantMap>

#include <atomic>
#include <functional>
#include <memory>
#include <mutex>
#include <vector>

class FieldBackend : public QObject {
    Q_OBJECT

    Q_PROPERTY(bool running READ running NOTIFY runningChanged)
    // Пауза: расчёт идёт, но стоит на месте; результат от неё не зависит.
    Q_PROPERTY(bool paused READ paused NOTIFY pausedChanged)
    Q_PROPERTY(double progress READ progress NOTIFY progressChanged)
    // Текущая дальность марша вдоль X (м). В отличие от progress (доля работы
    // с учётом проходов и стоимости объектов) это физическая координата:
    // по ней в 3D-окне рисуется линия продвижения вдоль трассы.
    Q_PROPERTY(double currentX READ currentX NOTIFY currentXChanged)
    // Оценка оставшегося времени по текущей доле марша: «Осталось ~2 мин 10 с».
    // Пусто, пока данных мало (первые проценты) или расчёт не идёт.
    Q_PROPERTY(QString etaText READ etaText NOTIFY etaTextChanged)
    // Сколько уже идёт расчёт: «Прошло 3 мин 20 с». На паузе не растёт.
    // Пусто, когда расчёт не идёт.
    Q_PROPERTY(QString elapsedText READ elapsedText NOTIFY elapsedTextChanged)
    Q_PROPERTY(QString status READ status NOTIFY statusChanged)
    Q_PROPERTY(QString errorText READ errorText NOTIFY errorTextChanged)
    Q_PROPERTY(QString runInfo READ runInfo NOTIFY runInfoChanged)
    Q_PROPERTY(QString summary READ summary NOTIFY summaryChanged)
    // Расшифровка сводки: какие процентили в ней стоят и где именно на срезе
    // находятся абсолютные минимум и максимум. Строка сводки короткая и
    // усекается, поэтому подробности живут в подсказке к ней.
    Q_PROPERTY(QString summaryDetail READ summaryDetail NOTIFY summaryDetailChanged)
    Q_PROPERTY(QString warningText READ warningText NOTIFY warningTextChanged)
    // Фактические параметры PML последнего расчёта: при автонастройке —
    // подобранные, иначе заданные. Пусто до первого расчёта.
    Q_PROPERTY(QString pmlUsedText READ pmlUsedText NOTIFY pmlUsedTextChanged)

    // Предел размеров сетки по объёму ОЗУ. Определяется один раз при запуске
    // и не меняется: это ориентир для панели, а не динамический лимит.
    Q_PROPERTY(QString memoryNote READ memoryNote CONSTANT)
    Q_PROPERTY(int maxNy READ maxNy CONSTANT)
    Q_PROPERTY(int maxNz READ maxNz CONSTANT)
    // Типы рельефа и величины на срезе: [{ "key", "title" }, ...] в порядке
    // списков. Единственный источник — таблицы рядом с разбором параметров
    // (terrainparams.h и setDisplayMode): QML строит из них и модель ComboBox,
    // и ключи сеанса, поэтому список в интерфейсе не может отстать от кода.
    Q_PROPERTY(QVariantList terrainKinds READ terrainKinds CONSTANT)
    Q_PROPERTY(QVariantList displayModes READ displayModes CONSTANT)

    Q_PROPERTY(QVariantMap sliceData READ sliceData NOTIFY sliceDataChanged)
    Q_PROPERTY(QStringList sliceLabels READ sliceLabels NOTIFY sliceLabelsChanged)
    Q_PROPERTY(int sliceIndex READ sliceIndex NOTIFY sliceIndexChanged)
    // Номер текущего среза или кадра живой карты. По нему подпись величины
    // под курсором узнаёт, что данные под неподвижной мышью обновились.
    Q_PROPERTY(int sliceRevision READ sliceRevision NOTIFY sliceRevisionChanged)
    // Короткое имя величины на карте для строки статуса: «F», «Поле»,
    // «Потери».
    Q_PROPERTY(QString valueName READ valueName NOTIFY valueNameChanged)

    // Вертикальная координата карты и профилей: false — Z′ (высота над
    // местным рельефом, поле «стоит» на земле), true — Z (абсолютная высота
    // от минимума рельефа всей поверхности). В режиме Z поле сдвигается
    // вверх на h(x,y) − h_min в каждом столбце, снизу рисуется профиль
    // рельефа, а верх карты подрезан по самой низкой точке, поэтому пустых
    // участков сверху нет.
    Q_PROPERTY(bool zAbsolute READ zAbsolute NOTIFY zAbsoluteChanged)

    Q_PROPERTY(bool autoRange READ autoRange NOTIFY autoRangeChanged)
    Q_PROPERTY(double rangeMin READ rangeMin NOTIFY rangeChanged)
    Q_PROPERTY(double rangeMax READ rangeMax NOTIFY rangeChanged)

    // Насколько опорное поле должно быть выше своего максимума на срезе,
    // чтобы множитель F = поле − опорное считался определённым. В нулях ДН
    // |u_free| → 0, и отношение двух малых чисел — уже не множитель
    // ослабления, а шум. 40 дБ — рабочее значение: срез виден до дальних
    // боковых лепестков, но без выбросов в нулях.
    Q_PROPERTY(
        int dynamicRangeDb READ dynamicRangeDb WRITE setDynamicRangeDb NOTIFY dynamicRangeChanged)
    // Число проходов учёта отражений от крупного объекта: 0 — авто (до 8
    // проходов до сходимости), 1 — только прямой, 2 — прямой + обратный,
    // 3 — прямой + обратный + прямой. Хранится в backend как значение по
    // умолчанию для параметров запуска и для подсказок; интерфейс передаёт
    // его же ключом objectReflectionPasses.
    Q_PROPERTY(int objectReflectionPasses READ objectReflectionPasses WRITE
                   setObjectReflectionPasses NOTIFY objectReflectionPassesChanged)
    // Сохранение поля в файл идёт в фоновом потоке: на больших данных
    // сжатие занимает заметное время, поэтому интерфейс показывает окно с
    // прогресс-баром. Эти свойства читает QML, пока открыто окно сохранения.
    Q_PROPERTY(bool fieldSaving READ fieldSaving NOTIFY fieldSavingChanged)
    Q_PROPERTY(double fieldSaveProgress READ fieldSaveProgress NOTIFY fieldSaveProgressChanged)
    Q_PROPERTY(QString fieldSaveStatus READ fieldSaveStatus NOTIFY fieldSaveStatusChanged)

public:
    explicit FieldBackend(QObject* parent = nullptr);
    ~FieldBackend() override;

    bool running() const { return m_running; }
    bool paused() const { return m_paused; }
    double progress() const { return m_progress; }
    double currentX() const { return m_currentX.load(std::memory_order_relaxed); }
    QString etaText() const { return m_etaText; }
    QString elapsedText() const { return m_elapsedText; }
    QString status() const { return m_status; }
    QString errorText() const { return m_errorText; }
    QString runInfo() const { return m_runInfo; }
    QString summary() const { return m_summary; }
    QString summaryDetail() const { return m_summaryDetail; }
    QString warningText() const { return m_warningText; }
    QString pmlUsedText() const { return m_pmlUsedText; }
    QString memoryNote() const { return m_memoryNote; }
    int maxNy() const { return m_maxNy; }
    int maxNz() const { return m_maxNz; }
    QVariantList terrainKinds() const;
    QVariantList displayModes() const;

    QVariantMap sliceData() const { return m_sliceData; }
    QStringList sliceLabels() const { return m_sliceLabels; }
    int sliceIndex() const { return m_sliceIndex; }
    int sliceRevision() const { return m_sliceRevision; }
    QString valueName() const;
    bool zAbsolute() const { return m_zAbsolute; }

    bool autoRange() const { return m_autoRange; }
    double rangeMin() const { return m_rangeMin; }
    double rangeMax() const { return m_rangeMax; }
    int dynamicRangeDb() const { return m_dynamicRangeDb; }
    void setDynamicRangeDb(int db);
    int objectReflectionPasses() const { return m_objectReflectionPasses; }
    bool fieldSaving() const { return m_fieldSaving; }
    double fieldSaveProgress() const { return m_fieldSaveProgress; }
    QString fieldSaveStatus() const { return m_fieldSaveStatus; }
    void setObjectReflectionPasses(int passes);

    Q_INVOKABLE void start(const QVariantMap& params);
    Q_INVOKABLE void cancel();
    Q_INVOKABLE void pause();
    Q_INVOKABLE void resume();
    // Число потоков на лету: значение уходит в решатель через атомарную
    // переменную, поэтому его можно менять во время счёта и на паузе.
    // 0 — авто; верхняя граница совпадает с полем интерфейса.
    Q_INVOKABLE void setLiveThreads(int threads);
    Q_INVOKABLE void selectSlice(int index);

    // Профиль по текущему срезу: "vertical" — вдоль вертикали при заданном
    // Y, "horizontal" — вдоль Y при заданной вертикальной координате.
    // Вертикальная координата — та, что сейчас на карте: Z′ (над рельефом)
    // или Z (абсолютная высота), см. zAbsolute.
    // После расчёта строится по выбранному готовому срезу; на паузе (и после
    // остановки без срезов) — по последнему живому кадру, который виден на
    // карте. Признак такого профиля — preview = true в результате.
    Q_INVOKABLE QVariantMap profile(const QString& orientation, double coordinate) const;

    // Величина поля в точке (Y, вертикальная координата) текущего среза в
    // текущем режиме — «Поле», «Множитель F» или «Потери», дБ. Координата
    // трактуется по текущему режиму оси: Z′ или Z. Возвращает NaN, если
    // величина не определена (опорное поле ушло в шум), точка ниже
    // поверхности рельефа или среза ещё нет.
    Q_INVOKABLE double valueAt(double y, double z) const;

    // Рекомендуемые шаги и размеры сетки по частоте, геометрии трассы и
    // требуемой точности ("draft" | "normal" | "fine").
    Q_INVOKABLE QVariantMap suggestGrid(const QVariantMap& params) const;

    // Оценка необходимости численных опций и качества PML по тем же
    // параметрам, что уходят в start(): нужны ли широкоугольная коррекция и
    // точный наклон, не задан ли PML слишком слабым. Возвращает
    // {ok, maxSlopeDeg, maxSlopeYDeg, slopeShearM, slopeLossDb, spectralSlopeNeeded,
    //  spectralSlopeCritical, maxAngleDeg, phaseErrorDeg, rayShiftM,
    //  wideAngleNeeded, wideAngleCritical, pmlWeak, pmlCritical,
    //  pmlSuppressionDb, pmlAuto, pmlWidth, pmlStrength, note}; при ошибке
    // чтения файла высот — {ok: false, error, note}. note — готовый текст для
    // панели (пуст, если всё в порядке). Файл высот при необходимости
    // читается так же, как при запуске.
    Q_INVOKABLE QVariantMap advise(const QVariantMap& params) const;

    // Проверка строки «Дальности срезов» до запуска: какие значения войдут
    // в расчёт, какие больше xMax и какие не числа. ny/nz нужны, чтобы
    // вычислить автоматический предел числа срезов по бюджету ОЗУ и размеру
    // сетки. Возвращает {validCount, maxSlices, fallback, outOfRange, invalid,
    // warning} для предупреждения под полем (warning пуст, если всё в порядке).
    Q_INVOKABLE QVariantMap checkSlices(const QString& text, double xMax, int ny, int nz) const;

    // Число узлов Ny/Nz и фактические размеры области по целевой ширине Y и
    // целевой высоте Z′ при заданных шагах dy, dz. Размеры включают PML и
    // не меньше целевых, пока не упёрлись в предел (ОЗУ и размер БПФ). При
    // autoPml видимая часть считается по максимально возможной ширине слоя,
    // потому что фактическую выбирает tunePml уже в решателе.
    Q_INVOKABLE QVariantMap gridInfo(double targetSpanY, double targetHeightZ, double dy, double dz,
                                     int pmlWidth, bool autoPml) const;

    // Проверка файла высот до расчёта: формат, размеры сетки, диапазон высот.
    // Возвращает {ok, error, format, nx, ny, minHeight, maxHeight, range,
    // summary}. Сетка при этом не сохраняется — при запуске файл читается
    // заново, чтобы подхватить правки.
    Q_INVOKABLE QVariantMap terrainFileInfo(const QString& path) const;

    Q_INVOKABLE void setAutoRange(bool enabled);
    Q_INVOKABLE void setDisplayRange(double lo, double hi);
    // Переключение «Поле / Множитель F» без пересчёта: оба массива уже
    // посчитаны в срезе.
    Q_INVOKABLE void setDisplayMode(const QString& mode);
    // Переключение вертикальной координаты карты и профилей: Z′ (над
    // рельефом) или Z (абсолютная высота от минимума рельефа).
    Q_INVOKABLE void setZAbsolute(bool on);

    // Фактический путь сохранения с расширением формата (suffix без точки).
    // Нужен интерфейсу, чтобы спросить о перезаписи уже после дописывания
    // расширения: нативный FileDialog проверяет перезапись до этого.
    // Возвращает {"ok": bool, "path": QString, "exists": bool,
    // "addedSuffix": bool}. addedSuffix означает, что фактическое имя
    // отличается от введённого и нативный диалог проверял не тот файл.
    Q_INVOKABLE QVariantMap checkSaveTarget(const QString& path, const QString& suffix) const;

    // Сеанс: входные параметры и настройки вида в JSON-файле. Возвращают
    // карту {"ok": bool, "error": QString, ...}, чтобы ошибку можно было
    // показать в интерфейсе без исключений.
    Q_INVOKABLE QVariantMap saveSession(const QString& path, const QVariantMap& session);
    Q_INVOKABLE QVariantMap loadSession(const QString& path) const;

    // Поле: все посчитанные срезы в одном самодостаточном двоичном файле.
    // Сохраняются сетка и оси каждого среза, поле, опорное поле и рельеф,
    // а также частота и настройки вида. Такой файл открывается без расчёта:
    // карта, срезы и 1D-профили строятся прямо из него.
    // saveField пишет обычный формат *.pwefield, saveFieldCompressed — сжатый
    // *.pwefieldz (оба читаются loadField по версии в заголовке).
    // saveFieldByExtension выбирает формат по расширению: *.pwefield —
    // обычный, *.pwefieldz (а также имя без расширения или с другим
    // расширением) — сжатый; при отсутствии расширения дописывает .pwefieldz.
    // fieldSaveTarget возвращает те же правила для диалога перезаписи:
    // {"ok", "path", "exists", "addedSuffix", "suffix", "compressed"}.
    // Возвращают {"ok": bool, "error": QString, ...}; при загрузке поле
    // заменяет текущие срезы, а не дополняет их.
    Q_INVOKABLE QVariantMap saveField(const QString& path);
    Q_INVOKABLE QVariantMap saveFieldCompressed(const QString& path);
    Q_INVOKABLE QVariantMap saveFieldByExtension(const QString& path);
    // Асинхронный вариант для кнопки «Сохранить поле…»: сразу возвращает
    // {"ok", "path", "compressed", "slices"} или ошибку запуска, а запись
    // идёт в фоновом потоке. Ход и результат приходят через fieldSaving/
    // fieldSaveProgress/fieldSaveStatus и сигнал fieldSaveFinished.
    Q_INVOKABLE QVariantMap startFieldSaveByExtension(const QString& path);
    Q_INVOKABLE QVariantMap fieldSaveTarget(const QString& path) const;
    Q_INVOKABLE QVariantMap loadField(const QString& path);
    // Сбросить подсказки, привязанные к последнему расчёту (предупреждение о
    // PML, оценку опций). Нужен после загрузки сеанса: входные параметры уже
    // другие, а на карте остаётся прежний результат, и старое предупреждение
    // читалось бы как относящееся к новым настройкам.
    Q_INVOKABLE void clearRunHints();

signals:
    void runningChanged();
    void pausedChanged();
    void progressChanged();
    void currentXChanged();
    void etaTextChanged();
    void elapsedTextChanged();
    void statusChanged();
    void errorTextChanged();
    void runInfoChanged();
    void summaryChanged();
    void summaryDetailChanged();
    void warningTextChanged();
    void pmlUsedTextChanged();
    void sliceDataChanged();
    void sliceLabelsChanged();
    void sliceIndexChanged();
    void sliceRevisionChanged();
    void valueNameChanged();
    void zAbsoluteChanged();
    void autoRangeChanged();
    void rangeChanged();
    void dynamicRangeChanged();
    void objectReflectionPassesChanged();
    void fieldSavingChanged();
    void fieldSaveProgressChanged();
    void fieldSaveStatusChanged();
    void fieldSaveFinished(const QVariantMap& result);

private:
    // Общая реализация saveField/saveFieldCompressed: raw v1 или сжатый v3
    // (старые сжатые v2 читаются в loadField). progress — необязательный
    // обработчик хода записи (0..1 и строка состояния); из фонового потока
    // его вызывает startFieldSaveByExtension.
    QVariantMap saveFieldImpl(const QString& path, bool compressed,
                              const std::function<void(double, const QString&)>& progress = {});
    void setFieldSaving(bool saving);
    void setFieldSaveProgress(double value);
    void setFieldSaveStatus(const QString& text);
    // Преобразует параметры интерфейса в конфиг решателя. Общая часть start()
    // и advise(): ошибка (не читается файл высот) возвращается текстом, а не
    // через состояние интерфейса. terrainFileName/terrainFormat могут быть
    // nullptr, если вызывающему они не нужны.
    // useTerrainCache — читать файл высот через кэш (advise, сведения о
    // файле); terrainNotes, если задан, получает примечания загрузчика.
    bool configFromParams(const QVariantMap& params, pwe::SolverConfig& cfg,
                          QString* terrainFileName, QString* terrainFormat, QString* error,
                          bool useTerrainCache = false, QStringList* terrainNotes = nullptr) const;

    // Разбор файла высот с кэшем по (путь, размер, время изменения, геометрия).
    // Только для вызовов, которые не должны подхватывать правки на диске
    // немедленно (advise, сведения о файле); start() читает файл напрямую.
    // noteScaling = false отключает примечание о растяжении на область
    // расчёта — нужно предпросмотру, который грузит файл в условную область.
    terrainfile::Result loadTerrainCached(const QString& path, double xMax, double ySpan,
                                          int maxCells, double y0, bool noteScaling = true) const;

    void setRunning(bool value);
    void setPaused(bool value);
    void setProgress(double value, const pwe::SolverProgressInfo* info = nullptr);
    // Пересчитывает оценку остатка по сведениям о текущем проходе. Вызывается
    // из GUI-потока вместе с setProgress; таймер запускается в start().
    void updateEta(double fraction, const pwe::SolverProgressInfo* info = nullptr);
    void setEtaText(const QString& value);
    // Обновляет счётчик прошедшего времени по тому же таймеру, что и оценка
    // остатка. Вызывается раз в секунду, пока идёт расчёт.
    void updateElapsed();
    void setElapsedText(const QString& value);
    // Время с начала марша без пауз, с.
    double elapsedSeconds() const;
    void setStatus(const QString& value);
    void setErrorText(const QString& value);
    // Принимает результат по rvalue: срезы — самые тяжёлые данные, и их
    // нужно перенести в m_slices, а не копировать (копия удваивала бы
    // память под срезы в момент завершения расчёта).
    void onFinished(pwe::SolverResult&& result);
    void rebuildSlice();
    // Собирает sliceData для любого среза. preview = true — промежуточный
    // кадр живой карты: шкала считается по его собственным процентилям (как
    // у готового среза), предупреждения не показываются, срез не попадает в
    // список результатов.
    void rebuildSliceData(const pwe::FieldSlice& slice, bool preview);
    // Пришёл промежуточный кадр из решателя (см. PweSolver::LiveFn).
    void onLiveSlice();
    QImage buildImage(const pwe::FieldSlice& slice, const std::vector<float>& disp, double lo,
                      double hi) const;
    // Точное значение ячейки в текущем режиме (без обрезки по шкале).
    // kNoValue — величина не определена (опорное поле ушло в шум).
    double exactValue(const pwe::FieldSlice& slice, size_t index) const;
    // Значение для растра: точное значение, обрезанное до диапазона шкалы.
    // Отдельный вход нужен горячему циклу rebuildSliceData, чтобы не вызывать
    // exactValue второй раз на каждую ячейку.
    double displayFromExact(double value) const;

    std::atomic_bool m_cancel{false};
    // Запрос паузы для решателя (см. PweSolver::run). Отмена снимает паузу.
    std::atomic_bool m_pause{false};
    // Живое число потоков (0 — авто). Этим же объектом владеет конфиг
    // текущего прогона, поэтому изменение видно решателю без перезапуска.
    std::shared_ptr<std::atomic<int>> m_liveThreads = std::make_shared<std::atomic<int>>(0);
    QFuture<void> m_future;
    QFuture<void> m_fieldSaveFuture;
    bool m_fieldSaving = false;
    double m_fieldSaveProgress = 0.0;
    QString m_fieldSaveStatus;
    bool m_running = false;
    bool m_paused = false;
    double m_progress = 0.0;
    // Физическая дальность текущего шага марша: пишет решатель, читает
    // интерфейс; значение уведомления хранится отдельно (в UI-потоке).
    std::atomic<double> m_currentX{-1.0};
    double m_currentXNotified = -1.0;
    QString m_status;
    // Таймер всего прогона: стартует в start(), из него считается и
    // прошедшее время, и оценка остатка. Доля прогресса — от решателя.
    QElapsedTimer m_etaTimer;
    // Время и доля прогресса на начало текущего прохода марша. При
    // перезапуске трассы с меньшим dx прошедшее время копится дальше, а
    // остаток оценивается только по приросту доли от этой точки.
    double m_etaBaseSec = 0.0;
    double m_etaBaseFraction = 0.0;
    double m_etaLastFraction = 0.0;
    double m_etaSec = -1.0;
    // true — начало установившегося темпа уже зафиксировано (после стартовой
    // паузы ~2 с): оценка остатка не включает подготовку сетки и источника.
    bool m_etaAnchored = false;
    // Оценка остатка по проходам: длительность текущего прохода по его
    // собственной доле (passFraction) и средняя длительность уже пройденных
    // отражённых проходов для оценки будущих. В авто-режиме число будущих
    // проходов заранее неизвестно; его даёт решатель (estimatedPassesLeft).
    int m_etaPassIndex = 0;
    double m_etaPassStartSec = 0.0;
    double m_etaPassElapsed = 0.0;
    double m_etaPassFraction = 0.0;
    // Начало текущего отрезка установившегося темпа внутри прохода: после
    // дробления шага оценка строится только по приросту passFraction и
    // passElapsedSec от этой точки.
    double m_etaSegElapsed = 0.0;
    double m_etaSegFraction = 0.0;
    double m_etaPassTotalSec = -1.0;
    double m_etaLastPassSec = 0.0;
    double m_etaReflectedAvgSec = 0.0;
    int m_etaReflectedCompleted = 0;
    QString m_etaText;
    // Счётчик прошедшего времени: тикает раз в секунду, пока идёт расчёт.
    QTimer m_clockTimer;
    QString m_elapsedText;
    // Время, проведённое на паузе: из оценки остатка оно вычитается, иначе
    // после «Продолжить» прогноз скачком вырастает на длину паузы.
    qint64 m_pausedMs = 0;
    qint64 m_pauseStartMs = 0;
    // Калибровка оценки времени авто-сетки по фактическим прогонам на этом
    // ПК: секунды на ячейку на одну итерацию SOR. Обновляется в onFinished;
    // пока прогонов не было, используется константа по умолчанию.
    double m_calibSecPerCellIter = 0.0;
    int m_calibThreads = 0;
    double m_calibSorIter = 0.0;
    double m_calibDxOverDz = 0.0;
    double m_calibCells = 0.0;
    // Секунд на ячейку на один кадр живой карты (по замерам без объектов).
    double m_calibLiveSecPerCellFrame = 0.0;
    // Оценка настроек последнего расчёта: по ней в предупреждениях видно,
    // не слаб ли PML, с которым реально считали.
    pwe::SolverAdvice m_advice;
    // true — m_advice и m_pmlWidthUsed описывают показанный результат.
    // После загрузки сеанса или поля это уже не так: результат остался от
    // прежнего прогона, и предупреждения по нему показывать нельзя.
    bool m_runHintsValid = false;
    QString m_errorText;
    QString m_runInfo;
    QString m_summary;
    QString m_summaryDetail;
    QString m_warningText;
    QString m_pmlUsedText;
    // Фактическая ширина PML последнего расчёта: нужна предупреждению о
    // широкоугольной коррекции, которое смотрит на реальный слой, а не на
    // заданный вручную.
    int m_pmlWidthUsed = 0;

    // Пределы сетки по памяти (определяются в конструкторе из ОЗУ).
    int m_maxNy = 8192;
    int m_maxNz = 8192;
    long long m_maxCells = 8192LL * 8192LL;
    int m_objectReflectionPasses = 1;
    // Бюджет памяти в байтах: 0 — объём ОЗУ определить не удалось. Нужен,
    // чтобы учитывать память срезов поверх бюджета сетки.
    double m_budgetBytes = 0.0;
    QString m_memoryNote;
    // Предупреждение, если заметная часть ОЗУ уже занята другими программами
    // и из-за этого предел сетки/срезов уменьшился.
    QString m_memoryWarning;
    bool m_memoryOverride = false;

    pwe::SolverConfig m_config;
    // Диапазон высот всей 2D-поверхности (не только текущего среза). По нему
    // масштабируется полоса рельефа под картой: иначе малый перепад на одном
    // срезе растягивался бы на всю высоту полосы и выглядел как сильные
    // неровности.
    double m_terrainGlobalMin = 0.0;
    double m_terrainGlobalMax = 0.0;
    // Высота рельефа под источником (x = x0, y = 0). Антенна стоит на
    // h_a над этой точкой, поэтому её физическая высота равна
    // m_sourceTerrainH + antenna.height. На срезе в координате Z′ (над
    // местным рельефом) источник проецируется в
    // sourceZ − h(x, 0): линия высоты антенны должна ехать вместе с
    // рельефом, а не стоять на постоянном Z′.
    double m_sourceTerrainH = 0.0;
    // Имя файла высот последнего расчёта (для строки сведений), пусто —
    // рельеф задан формулой.
    QString m_terrainFileName;
    QString m_terrainFileFormat;
    // Кэш разобранного файла высот. Нужен advise() и сведениям о файле:
    // их зовут при каждом изменении параметров, а разбор DEM дороже всего
    // остального. start() кэш не использует — файл читается заново, чтобы
    // подхватить правки на диске (см. terrainFileInfo).
    struct TerrainCache {
        QString path;
        qint64 size = -1;
        qint64 modifiedMs = -1;
        int maxCells = 0;
        double xMax = 0.0;
        double ySpan = 0.0;
        double y0 = 0.0;
        bool noteScaling = true;
        std::shared_ptr<pwe::HeightField> field;
        QString format;
        QStringList notes;
    };
    mutable TerrainCache m_terrainCache;
    pwe::PweSolver m_solver;
    std::vector<pwe::FieldSlice> m_slices;
    // Контуры объектов для каждого готового среза (в координатах Y, Z′).
    // Лежат параллельно m_slices: пересчитываются один раз после расчёта,
    // читаются из файла поля и используются картой/профилями без повторного
    // обхода геометрии на каждую перерисовку.
    std::vector<QVariantList> m_sliceObjects;
    int m_sliceIndex = 0;

    // Живая карта во время счёта: последний промежуточный срез. Кадры
    // приходят из потока решателя; в очереди GUI держим только самый свежий,
    // чтобы при быстром счёте карта не отставала от марша. m_liveMap —
    // включать ли кадры вообще (параметр «Живая карта»).
    bool m_liveMap = true;
    std::shared_ptr<const pwe::FieldSlice> m_liveIncoming;
    std::mutex m_liveMutex;
    std::atomic_bool m_liveQueued{false};
    // Последний показанный кадр живой карты. Нужен для 1D-профилей на паузе:
    // марш стоит, новых кадров нет, а построить профиль по видимому на карте
    // сечению можно. Живёт в потоке GUI (записывается в onLiveSlice) и
    // сбрасывается при старте нового расчёта, когда появляются готовые срезы,
    // а также при остановке с результатом.
    std::shared_ptr<const pwe::FieldSlice> m_previewSlice;

    QVariantMap m_sliceData;
    QStringList m_sliceLabels;
    // Точные значения текущего среза (ny·nz) в текущем режиме: из них
    // берётся величина под курсором. kNoValue — не определена.
    std::vector<double> m_sliceExact;
    // Буферы сборки среза: переиспользуются между кадрами живой карты, чтобы
    // не выделять по несколько мегабайт на каждый кадр (см. rebuildSliceData).
    std::vector<float> m_dispScratch;
    std::vector<double> m_statsScratch;
    // Рельеф текущего среза (h(x, y), м) и нуль абсолютной высоты Z —
    // минимум рельефа всей поверхности. Нужны, чтобы переводить Z в Z′ при
    // наведении и в профилях, не разбирая QVariantList на каждую точку.
    std::vector<double> m_sliceTerrain;
    double m_groundDatum = 0.0;
    // Текущая вертикальная координата: false — Z′, true — Z.
    // По умолчанию показываем абсолютную высоту Z (от минимума рельефа):
    // так карта и профили сразу сопоставимы по высоте между срезами.
    bool m_zAbsolute = true;
    // Счётчик обновлений среза: по нему подпись под курсором обновляется
    // вместе с кадром живой карты.
    int m_sliceRevision = 0;

    bool m_autoRange = true;
    double m_rangeMin = -40.0;
    double m_rangeMax = 10.0;
    int m_dynamicRangeDb = 40;
};
