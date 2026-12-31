import QtQuick
import QtQuick.Controls
import QtQuick.Controls.Material
import QtQuick.Dialogs
import QtQuick.Layouts
import PweField 1.0

ApplicationWindow {
    id: window

    width: 1480
    height: 920
    minimumWidth: 1120
    minimumHeight: 720
    visible: true
    title: "PWE Field " + appVersion + " · PID " + appPid + " — поле над неровной поверхностью"
    color: "#14161a"

    Material.theme: Material.Dark
    Material.accent: "#4da3ff"
    Material.primary: "#1c1f24"

    // Сколько окон профилей сейчас открыто. По этому счётчику решается
    // судьба белого маркера на карте: он нужен, пока открыт хоть один
    // профиль, и снимается вместе с последним (см. closeProfileMenu).
    property int openProfileWindows: 0

    // Закрытие во время расчёта подтверждено кнопкой «Остановить и закрыть».
    // Повторный вызов close() из диалога проходит уже без вопроса.
    property bool closeConfirmed: false

    // Можно ли строить 1D-профили: после расчёта — по готовым срезам, на
    // паузе — по последнему живому кадру (он же виден на карте). Пока марш
    // идёт, кадр меняется и профиль был бы снимком случайной дальности.
    readonly property bool profileAvailable: backend.sliceData.x !== undefined
        && (!backend.running
            || (backend.paused && backend.sliceData.preview === true))

    // Сохранение, ожидающее подтверждения перезаписи: {kind, path}.
    property var pendingSave: null

    // Окно сдвинули или изменили размер — меню, привязанное к точке карты,
    // потеряло смысл, закрываем.
    onXChanged: if (profileMenuWindow.visible) closeProfileMenu()
    onYChanged: if (profileMenuWindow.visible) closeProfileMenu()
    onWidthChanged: if (profileMenuWindow.visible) closeProfileMenu()
    onHeightChanged: if (profileMenuWindow.visible) closeProfileMenu()

    // Пока идёт расчёт (в том числе на паузе), закрытие выбрасывает
    // результат: срезы живут только в памяти backend и сами никуда не
    // сохраняются. Спрашиваем подтверждение. После «Остановить и закрыть»
    // cancel() останавливает решатель, а окно закрывается сразу — backend
    // дожидается остановки в своём деструкторе (см. fieldbackend.cpp).
    onClosing: function(close) {
        if (backend.running && !window.closeConfirmed) {
            close.accepted = false
            closeRunDialog.open()
        }
    }

    // Меню «устоялось»: прошло больше мгновения с показа. Только после
    // этого его можно закрывать по смене активности — иначе дребезг
    // активации при показе закрывал бы меню сразу же.
    property bool menuArmed: false
    property bool profileMenuChosen: false

    Timer {
        id: menuArmTimer
        interval: 400
        repeat: false
        onTriggered: window.menuArmed = true
    }

    // Вернулись в главное окно (из другого приложения, кликнули по
    // заголовку) — меню больше не нужно.
    onActiveChanged: {
        if (active && window.menuArmed && profileMenuWindow.visible)
            window.closeProfileMenu()
    }

    // Esc закрывает меню профилей, даже если фокус остался у главного
    // окна: меню — отдельное окно, и фокус мог к нему не перейти.
    // sequences, а не sequence: у StandardKey.Cancel несколько привязок,
    // и sequence взял бы только первую (с предупреждением в консоли).
    Shortcut {
        sequences: [StandardKey.Cancel]
        enabled: profileMenuWindow.visible
        onActivated: window.closeProfileMenu()
    }

    FieldBackend {
        id: backend
    }

    // ------------------------------------------------------------------
    // Параметры расчёта
    // ------------------------------------------------------------------
    QtObject {
        id: p

        // Целевые размеры области: ширина по Y и высота по Z′ (над рельефом).
        // Число отсчётов подбирается автоматически, чтобы фактический размер
        // был не меньше целевого. PML входит в эти размеры.
        // Значения по умолчанию — целевая область 64 × 32 м при шаге
        // dy = 0.125 м, dz = 0.1 м. По Z из-за округления до допустимого
        // размера 2^k · 3^l выходит Nz = 512 (фактическая высота 51.1 м),
        // поэтому с авто-PML и лучом
        // 6°×4° на 180 м основной лепесток на конце трассы целиком помещается
        // в видимую область (без предупреждения «не оптимально»).
        property real targetSpanY: 64
        property real targetHeightZ: 32

        // Фактические размеры, которых требует геометрия луча в авто-режиме.
        // Целевые значения пользователя при этом не перезаписываются: поле
        // показывает его минимум, а пояснение — до чего выросла область.
        property real autoSpanY: 0
        property real autoSpanZ: 0

        property real dy: 0.125
        property real dz: 0.1

        // Отсчёты и фактические размеры — производные от целей и шагов.
        readonly property var grid: backend.gridInfo(
            autoGrid.checked ? Math.max(targetSpanY, autoSpanY) : targetSpanY,
            autoGrid.checked ? Math.max(targetHeightZ, autoSpanZ) : targetHeightZ,
            dy, dz, pmlWidth, autoPml)
        readonly property int ny: grid.ny
        readonly property int nz: grid.nz

        property real frequencyMHz: 1000
        property real xMax: 180
        property real dx: 1.0

        property real antennaHeight: 10.0
        property real elevationDeg: 0.0
        property real azimuthDeg: 0.0
        property real beamWidthYDeg: 6.0
        property real beamWidthZDeg: 4.0
        property real cosinePower: 2.0
        property string antennaPattern: "gaussian"

        property string terrainKind: "hill"
        // Файл высот (тип рельефа "file"). В расчёт и в 3D уходит путь, а
        // сетка при каждом чтении растягивается на область расчёта.
        property string terrainFile: ""
        property real terrainFileHMax: 0.0
        property string terrainFileNote: ""
        property bool terrainFileError: false
        // Номер перечитывания: меняется по кнопке «Перечитать», чтобы 3D
        // сбросил кэш, даже если путь остался тем же.
        property int terrainFileRevision: 0
        property real terrainAmplitude: 5.0
        property real terrainPeriod: 120.0
        // Морская поверхность: направление распространения волн к оси X,
        // полуширина сектора направлений и число волновых компонент.
        property real seaDirectionDeg: 20.0
        property real seaSpreadDeg: 25.0
        property int seaModes: 4
        property real hillCenterY: 0.0
        property real hillCenterX: 0.0
        property real hillWidth: 6.0
        property real hillWidthX: 45.0
        // Усечение вершины пирамиды: плоская вершина в процентах от
        // полуразмеров основания. 0 — остриё, 50 — вершина вдвое меньше
        // основания. На остальные типы рельефа не влияет.
        property real pyramidTruncation: 0.0
        // Скругление кромок клина и пирамиды, м: 0 — прежняя геометрия с
        // изломами, > 0 — C¹-гладкий переход шириной R. Это не усечение:
        // форма вершины сохраняется, пропадают только скачки наклона.
        property real terrainRoundRadius: 0.0
        property real ridgeAngleDeg: 0.0
        property real terrainPeriodX: 120.0
        // Фазы двумерной синусоиды, °: сдвигают рябь вдоль X и Y. На другие
        // типы рельефа не влияют; 0° — вид без сдвига.
        property real sin2dPhaseXDeg: 0.0
        property real sin2dPhaseYDeg: 0.0
        property real slopeX: 0.0
        property real slopeY: 0.0
        property int roughModes: 4
        property real wedgeBaseHalf: 10.0
        property real wedgeTopHalf: 0.0
        // Поворот оси клина в плане: 0° — вдоль трассы, 90° — поперёк.
        property real wedgeAngleDeg: 0.0
        // Положение клина: расстояние от начала трассы (0,0) до оси клина по
        // нормали к ней. Клин бесконечен вдоль оси, поэтому одного числа
        // достаточно, и при 0° оно совпадает с прежним «Центром холма Y».
        property real wedgeOffset: 6.0

        property real epsR: 15.0
        property real groundSigma: 0.005
        property string polarization: "horizontal"

        // Крупный объект в области расчёта (здание, сфера и т. п.): объёмное
        // включение с электрофизическими свойствами или непрозрачная маска.
        // См. src/core/object.hpp и docs/model.md.
        property bool objectEnabled: false
        property string objectShape: "box"
        property real objectCenterX: 90.0
        property real objectCenterY: 0.0
        // Box: высота нижней грани над рельефом в центре; Sphere: низ сферы.
        property real objectBaseZ: 0.0
        // Box: фундамент по рельефу — низ следует местной земле, верх
        // остаётся горизонтальным на отметке центра.
        property bool objectFoundation: false
        property real objectSizeX: 20.0
        property real objectSizeY: 16.0
        property real objectSizeZ: 15.0
        property real objectYawDeg: 0.0
        property real objectRadius: 8.0
        // Пирамида: усечение вершины (%, от полуразмеров основания) и радиус
        // C¹-скругления кромок, м. Геометрия — как у одноимённого рельефа.
        property real objectPyramidTruncation: 0.0
        property real objectRoundRadius: 0.0
        // Тоннель: внутренний арочный просвет, длина и толщина оболочки.
        property real objectTunnelLength: 30.0
        property real objectTunnelHeight: 8.0
        property real objectArchWidth: 6.0
        property real objectArchHeight: 3.0
        property real objectWallThickness: 0.5
        // МКД «свечка»: высота по этажам, остекление и число стен с окнами.
        property int objectFloors: 9
        property real objectCeilingHeight: 3.0
        property string objectGlazing: "double"
        property int objectWindowWalls: 2
        property real objectEpsR: 4.0
        property real objectSigma: 0.001
        property bool objectOpaque: false
        // Число проходов учёта отражений от объекта: 0 — авто (чередующиеся
        // проходы до сходимости, не более 8), 1 — только прямой, 2 — прямой +
        // обратный (внешнее отражение и внутреннее отражение диэлектрика от
        // задней грани), 3 — прямой + обратный + прямой (повторное внутреннее
        // отражение / внешнее переотражение). См. docs/model.md § 5.10.
        property int objectReflectionPasses: 1
        // Список крупных объектов (записи с теми же полями, что и плоские
        // ключи object*, но без префикса). Активный объект редактируется
        // плоскими ключами p.object*; при переключении они сохраняются сюда.
        property var objects: []
        property int objectsRevision: 0
        // Рефракция в атмосфере: эффективный радиус Земли R_eff = k·R⊕.
        property bool earthRefraction: false
        property real earthRadiusFactor: 1.3333333
        // Модифицированная рефракция на нулевой высоте M₀, M-единицы:
        // M(z′) = M₀ + z′/R_eff·10⁶, m = 1 + M·10⁻⁶. У моря M₀ ≈ 315.
        property real earthM0: 315
        property int pmlWidth: 16
        // Ручная сила: 3 — предел полезности, выше Im(1/s) = a/(1+a²) падает.
        property real pmlStrength: 3.0
        // Авто PML: подбор ширины, силы и углового слоя под частоту, луч и
        // рельеф. pmlWidth/pmlStrength при этом не используются. Включено по
        // умолчанию: ручные значения остаются запасным вариантом.
        property bool autoPml: true
        property real pmlTargetDb: -60

        property real sorOmega: 1.0
        property int sorMaxIter: 80
        property real sorTol: 0.00001
        // Широкоугольная коррекция (split-step): после каждого шага в
        // поперечном спектре добавляется недостающая фаза точного
        // распространения. Расширяет диапазон углов примерно до 45°.
        property bool wideAngle: false
        property int threads: 0
        // Живая карта во время счёта: каждый кадр — срез поля и обратное БПФ
        // опорного поля (чтобы величину и ось можно было менять на ходу).
        // Отключение ускоряет расчёт, но анимации не будет.
        property bool liveMap: true

        property string slices: "40, [50, 60, 2], 180"
        property string mode: "field"
    }

    // Текст-пояснение к авто-сетке (λ, шаги, размеры, оценка времени).
    property string autoGridNote: ""

    // Подсказка «что включить»: нужны ли широкоугольная коррекция и точный
    // наклон, не задан ли PML слишком слабым. Считается по текущим
    // параметрам (наклон рельефа, углы, сетка), без запуска расчёта.
    property string adviceNote: ""
    // Пояснение без требования действий (например, что узкий луч на
    // короткой трассе ещё в ближней зоне). Показывается нейтральным цветом и
    // не включает значок «не оптимально».
    property string adviceInfo: ""
    // Подсказки по крупному объекту: показываются в разделе «Объекты».
    property string objectAdviceNote: ""
    property string objectAdviceInfo: ""
    // Множитель оценки времени из-за отражённых проходов (из backend.advise):
    // 1.5 для двух проходов и 2 для трёх, а не само число проходов.
    property real objectReflectionTimeMultiplier: 1
    // Оценка максимальной крутизны рельефа по осям, °. Приходит из той же
    // оценки, что и подсказка: максимум |∂h/∂x| и |∂h/∂y| по области
    // расчёта. Пересчитывается вместе с adviceKey, в том числе для рельефа
    // из файла высот.
    property real terrainSlopeXDeg: 0
    property real terrainSlopeYDeg: 0
    property bool terrainSlopesReady: false
    // Активный объект списка p.objects: его поля редактируются плоскими
    // ключами p.object*. loadingObject подавляет обратную запись в список
    // во время загрузки активного объекта/сеанса.
    property int activeObjectIndex: 0
    property bool loadingObject: false
    property string objectFieldsKey: [
        p.objectEnabled, p.objectShape, p.objectCenterX, p.objectCenterY, p.objectBaseZ,
        p.objectFoundation, p.objectSizeX, p.objectSizeY, p.objectSizeZ, p.objectYawDeg,
        p.objectRadius, p.objectPyramidTruncation, p.objectRoundRadius,
        p.objectTunnelLength, p.objectTunnelHeight, p.objectArchWidth,
        p.objectArchHeight, p.objectWallThickness, p.objectFloors, p.objectCeilingHeight,
        p.objectGlazing, p.objectWindowWalls, p.objectEpsR, p.objectSigma, p.objectOpaque,
        p.objectReflectionPasses
    ].join("|")
    onObjectFieldsKeyChanged: {
        if (window.loadingObject)
            return
        window.storeActiveObject()
        // Любое поле активного объекта (включая толщину стен и εr) меняет
        // ограничение шагов dy/dz в suggestGrid — при включённой авто-сетке
        // пересчитываем её сразу, не дожидаясь смены других параметров.
        if (autoGrid.checked)
            window.applyAutoGrid()
    }
    // Всё, от чего зависит подсказка. Изменение строки перезапускает
    // отложенный пересчёт: при вводе чисел не нужно читать файл высот на
    // каждое нажатие.
    property string adviceKey: [
        p.frequencyMHz, p.xMax, p.antennaHeight, p.elevationDeg, p.azimuthDeg,
        p.beamWidthYDeg, p.beamWidthZDeg,
        p.cosinePower, p.antennaPattern, p.terrainKind, p.terrainAmplitude, p.terrainPeriod,
        p.terrainPeriodX, p.hillCenterX, p.hillCenterY, p.hillWidth, p.hillWidthX,
        p.sin2dPhaseXDeg, p.sin2dPhaseYDeg,
        p.pyramidTruncation, p.terrainRoundRadius, p.ridgeAngleDeg, p.slopeX, p.slopeY,
        p.wedgeBaseHalf, p.wedgeTopHalf,
        p.wedgeAngleDeg, p.wedgeOffset, p.roughModes,
        p.seaDirectionDeg, p.seaSpreadDeg, p.seaModes, p.terrainFile,
        p.terrainFileRevision, p.ny, p.nz, p.dx,
        p.dy, p.dz, p.pmlWidth, p.pmlStrength, p.pmlTargetDb, p.autoPml, p.wideAngle,
        p.objectEnabled, p.objectShape, p.objectCenterX, p.objectCenterY, p.objectBaseZ,
        p.objectFoundation,
        p.objectSizeX, p.objectSizeY, p.objectSizeZ, p.objectYawDeg, p.objectRadius,
        p.objectPyramidTruncation, p.objectRoundRadius,
        p.objectTunnelLength, p.objectTunnelHeight, p.objectArchWidth, p.objectArchHeight,
        p.objectWallThickness, p.objectFloors, p.objectCeilingHeight, p.objectGlazing,
        p.objectWindowWalls, p.objectEpsR, p.objectSigma, p.objectOpaque,
        p.objectReflectionPasses, p.objectsRevision
    ].join("|")
    // На первичной инициализации таймер может быть ещё не создан.
    onAdviceKeyChanged: if (adviceTimer) adviceTimer.restart()

    // Снимок ручных значений сетки: возвращается при выключении авто-режима.
    property var manualGrid: null

    // Запоминаем то, что пользователь задал руками, прежде чем перезаписать.
    function rememberManualGrid() {
        manualGrid = {
            "targetSpanY": p.targetSpanY,
            "targetHeightZ": p.targetHeightZ,
            "dy": p.dy,
            "dz": p.dz,
            "dx": p.dx
        }
    }

    // Выключили авто-сетку — возвращаем прежние ручные шаги и размеры.
    function restoreManualGrid() {
        if (!manualGrid)
            return

        p.targetSpanY = manualGrid.targetSpanY
        p.targetHeightZ = manualGrid.targetHeightZ
        p.dy = manualGrid.dy
        p.dz = manualGrid.dz
        p.dx = manualGrid.dx
        // Поля сетки обновятся по Connections на p (см. syncParamControls).
    }

    // ------------------------------------------------------------------
    // Пресеты рельефа.
    //
    // У каждого типа свой набор значений, подобранный так, чтобы характерная
    // особенность была видна на окне по умолчанию (цель Y = 25.6 м, dy = 0.1 →
    // Ny = 256, видимая часть ±11.2 м; X = 180 м; антенна 10 м). Иначе,
    // например, синусоида с периодом 120 м на 22 м поперёк выглядит почти
    // плоской.
    //
    // Пресет применяется при первом выборе типа. Правки запоминаются
    // отдельно для каждого типа и возвращаются при возврате к нему.
    // ------------------------------------------------------------------
    readonly property var terrainPresets: ({
        // Синусоида: один-два периода поперёк окна.
        "sinusoid": { "amplitude": 6, "period": 24 },
        // Гребень вдоль X: узкий (6 м) гребень 5 м по оси трассы, под лучом.
        // Наклон склона при этом |dh/dy|max ≈ 0.7; при 10 м он был бы ≈ 1.4,
        // а это уже за пределами применимости параксиальной модели (поле
        // начинает расти вдоль трассы — см. описание ошибки в solver).
        "hill": { "amplitude": 5, "centerY": 0, "widthY": 6 },
        // Шероховатость: основная гармоника 20 м + четыре кратных — в окно
        // ±12.8 м укладывается больше одного периода, и рябь видна.
        "rough": { "amplitude": 5, "period": 20, "roughModes": 4 },
        // Море: волны высотой 2 м и длиной 40 м идут под 20° к трассе;
        // сектор ±25° и четыре компоненты дают нерегулярные гребни.
        "sea": { "amplitude": 2, "period": 40, "seaDirection": 20,
                 "seaSpread": 25, "seaModes": 4 },
        // Клин: остриё 10 м, подошва на ±10 м, сбоку от оси луча.
        "wedge": { "amplitude": 10, "wedgeOffset": 6,
                   "wedgeBaseHalf": 10, "wedgeTopHalf": 0, "wedgeAngle": 0,
                   "roundRadius": 0 },
        // 3D-холм: локальное препятствие посередине трассы, ниже антенны.
        "bump": { "amplitude": 8, "centerX": 90, "centerY": 0,
                  "widthY": 6, "widthX": 30 },
        // Пирамида: линейные грани, основание 40 × 20 м, наклон по Y ≈ 0.5.
        "pyramid": { "amplitude": 5, "centerX": 90, "centerY": 0,
                     "widthX": 20, "widthY": 10, "truncation": 0, "roundRadius": 0 },
        // Гребень под углом: за 180 м трассы смещается на ~25 м по Y.
        "ridge": { "amplitude": 10, "centerX": 30, "centerY": 0,
                   "widthY": 5, "ridgeAngle": 8 },
        // Синусоида 2D: три периода вдоль трассы и один поперёк.
        "sin2d": { "amplitude": 4, "period": 20, "periodX": 45,
                   "phaseX": 0, "phaseY": 0 },
        // Наклонная плоскость: подъём вдоль трассы и поперечный уклон.
        "plane": { "amplitude": 5, "slopeX": 0.02, "slopeY": 0.08 },
        // Файл высот: параметров формы нет, только путь к файлу.
        "file": {},
        // Плоский: все параметры скрыты, менять нечего.
        "flat": {}
    })

    // Значения, с которыми пользователь ушёл с каждого типа.
    property var terrainMemory: ({})

    // Типы рельефа и величины на срезе приходят из backend: ключ и подпись
    // заданы рядом с разбором параметров (terrainparams.h и setDisplayMode),
    // поэтому список в интерфейсе не может с ними разойтись. Ключи лежат на
    // корне: их видят панель параметров, окно 3D и загрузка сеанса.
    readonly property var terrainKinds: backend.terrainKinds
    readonly property var terrainKindKeys: terrainKinds.map(function(k) { return k.key })
    readonly property var terrainKindTitles: terrainKinds.map(function(k) { return k.title })

    // Величины на срезе в порядке пунктов списка.
    readonly property var displayModes: backend.displayModes
    readonly property var displayModeKeys: displayModes.map(function(k) { return k.key })
    readonly property var displayModeTitles: displayModes.map(function(k) { return k.title })

    // ------------------------------------------------------------------
    // Сворачивание разделов панели параметров.
    //
    // Каждый раздел сворачивается кликом по заголовку; кнопка в шапке
    // панели делает то же для всех сразу. Значения в свёрнутых разделах
    // продолжают действовать — скрыт только вид.
    // ------------------------------------------------------------------
    readonly property bool sectionsCollapsed: !fileSection.expanded
                                              && !sourceSection.expanded
                                              && !traceSection.expanded
                                              && !terrainSection.expanded
                                              && !atmosphereSection.expanded
                                              && !soilSection.expanded
                                              && !objectSection.expanded
                                              && !solverSection.expanded

    function toggleSections() {
        const expand = sectionsCollapsed
        fileSection.expanded = expand
        sourceSection.expanded = expand
        traceSection.expanded = expand
        terrainSection.expanded = expand
        atmosphereSection.expanded = expand
        soilSection.expanded = expand
        objectSection.expanded = expand
        solverSection.expanded = expand
    }

    // Ширина косинусной ДН по уровню −3 дБ: F(θ) = cos^q θ,
    // cos^q θ½ = 2^(−1/2)  ⇒  θ½ = arccos(2^(−1/(2q))).
    function cosineBeamWidthDeg(q) {
        const power = Math.max(q, 0.1)
        return 2.0 * Math.acos(Math.pow(2.0, -0.5 / power)) * 180.0 / Math.PI
    }

    // Радиогоризонт для антенны высотой h над гладкой сферой радиуса R_eff:
    // d ≈ √(2·R_eff·h). Стандартная атмосфера (R_eff = 4/3 R⊕) при h = 10 м
    // даёт ≈ 13 км.
    function radioHorizonKm(heightM, factor) {
        const k = Math.max(factor, 1.0e-6)
        return Math.sqrt(2.0 * k * 6371000.0 * Math.max(heightM, 0.0)) / 1000.0
    }

    // Подъём луча над поверхностью на дальности x: x²/(2·R_eff) — во столько
    // земля «уходит вниз» под горизонтальным лучом. На коротких трассах —
    // доли миллиметра, на километрах — метры.
    function refractionDropText(rangeM, factor) {
        const k = Math.max(factor, 1.0e-6)
        const d = rangeM * rangeM / (2.0 * k * 6371000.0)
        if (d < 0.001)
            return (d * 1.0e6).toFixed(0) + " мкм"
        if (d < 1.0)
            return (d * 1000.0).toFixed(d < 0.1 ? 1 : 0) + " мм"
        return d.toFixed(1) + " м"
    }

    // Высота рельефа для авто-сетки: у файла её задаёт размах высот, а не
    // скрытое поле «Амплитуда».
    function terrainAmplitudeForGrid() {
        if (p.terrainKind === "flat")
            return 0
        if (p.terrainKind === "file")
            return p.terrainFileHMax
        return p.terrainAmplitude
    }

    // Проверка файла высот до расчёта: формат, размеры, диапазон. Возвращает
    // true, если файл прочитан. Тип рельефа здесь не меняется — это делает
    // chooseTerrainFile, чтобы неудачный выбор не сбрасывал текущий рельеф.
    function loadTerrainFileInfo(path) {
        const res = backend.terrainFileInfo(path)
        p.terrainFileError = !res.ok
        p.terrainFileRevision += 1
        if (!res.ok) {
            p.terrainFileHMax = 0
            p.terrainFileNote = "Не удалось прочитать файл: " + res.error
            return false
        }
        p.terrainFileHMax = res.maxHeight
        p.terrainFileNote = res.summary
        return true
    }

    function chooseTerrainFile(path) {
        p.terrainFile = path
        // Даже если файл не прочитался, переключаем тип: ошибка должна быть
        // видна в разделе «Рельеф», а не спрятана за прежним типом.
        p.terrainKind = "file"
        loadTerrainFileInfo(path)
    }

    function reloadTerrainFile() {
        if (p.terrainFile.length > 0)
            loadTerrainFileInfo(p.terrainFile)
    }

    function openHeightFileDialog() {
        heightFileDialog.open()
    }

    // Подбор шагов и размеров сетки по частоте, геометрии луча и рельефу.
    function applyAutoGrid() {
        if (!autoGrid.checked)
            return

        const quality = ["draft", "normal", "fine"][autoGridQuality.currentIndex]
        const g = backend.suggestGrid({
            "frequencyMHz": p.frequencyMHz,
            "xMax": p.xMax,
            "beamWidthYDeg": p.beamWidthYDeg,
            "beamWidthZDeg": p.beamWidthZDeg,
            "azimuthDeg": p.azimuthDeg,
            "elevationDeg": p.elevationDeg,
            "antennaHeight": p.antennaHeight,
            "terrainAmplitude": terrainAmplitudeForGrid(),
            // Форма рельефа: по ней suggestGrid оценивает максимальный наклон
            // и уплотняет шаг под крутые кромки (клину/пирамиде это важно).
            "terrainKind": p.terrainKind,
            "hillCenterX": p.hillCenterX,
            "hillCenterY": p.hillCenterY,
            "hillWidth": p.hillWidth,
            "hillWidthX": p.hillWidthX,
            "pyramidTruncation": p.pyramidTruncation,
            "terrainRoundRadius": p.terrainRoundRadius,
            "wedgeBaseHalf": p.wedgeBaseHalf,
            "wedgeTopHalf": p.wedgeTopHalf,
            "wedgeAngleDeg": p.wedgeAngleDeg,
            "wedgeOffset": p.wedgeOffset,
            "terrainPeriod": p.terrainPeriod,
            "terrainPeriodX": p.terrainPeriodX,
            "sin2dPhaseXDeg": p.sin2dPhaseXDeg,
            "sin2dPhaseYDeg": p.sin2dPhaseYDeg,
            "ridgeAngleDeg": p.ridgeAngleDeg,
            "slopeX": p.slopeX,
            "slopeY": p.slopeY,
            "roughModes": p.roughModes,
            "seaDirectionDeg": p.seaDirectionDeg,
            "seaSpreadDeg": p.seaSpreadDeg,
            "seaModes": p.seaModes,
            "terrainFile": p.terrainFile,
            // Ширину слоя под авто-сетку backend подбирает сам (tunePml по
            // фактическим шагам); это значение — только стартовый минимум,
            // чтобы область сразу закладывалась не уже типового слоя.
            "pmlWidth": p.autoPml ? 24 : p.pmlWidth,
            // С автонастройкой слоя suggestGrid резервирует его физическую
            // толщину (tunePml по текущему плану сетки) и перепланирует
            // область. Без этого флага сетка планируется под 24 узла, а
            // решатель выбирает слой в разы толще: он съедает рабочую область,
            // и луч на конце трассы уходит в поглощающий слой.
            "autoPml": p.autoPml ? 1 : 0,
            // Широкоугольная коррекция и целевое подавление тоже меняют
            // толщину автослоя (tunePml: запас 1.5 по неперам и уровень
            // отражения). Без них suggestGrid резервирует более тонкий слой,
            // чем выберет решатель, и луч на конце трассы уходит в PML —
            // ровно та же ошибка, что была с непереданным autoPml.
            "wideAngle": p.wideAngle ? 1 : 0,
            "pmlTargetDb": p.pmlTargetDb,
            "antennaPattern": p.antennaPattern,
            "cosinePower": p.cosinePower,
            "targetSpanY": p.targetSpanY,
            "targetHeightZ": p.targetHeightZ,
            "quality": quality,
            // Учёт отражений от объекта: suggestGrid и advise() используют
            // один и тот же множитель времени (pwe::reflectionTimeMultiplier),
            // чтобы подпись авто-сетки совпадала с подсказкой.
            "objectEnabled": p.objectEnabled ? 1 : 0,
            "objectReflectionPasses": p.objectReflectionPasses,
            "objects": window.objectsForParams(),
            "threads": p.threads
        })

        p.dy = g.dy
        p.dz = g.dz
        p.dx = g.dx
        // Геометрия луча могла потребовать область шире целевой: запоминаем
        // фактический размер отдельно, целевые поля не трогаем.
        p.autoSpanY = g.targetSpanY
        p.autoSpanZ = g.targetHeightZ
        // Поля шагов обновятся по Connections на p; неявных биндингов value
        // у числовых полей нет, поэтому ручной ввод их не разрывает.

        autoGridNote = g.note
    }

    // Параметры расчёта: один и тот же набор уходит в start() и в advise().
    // Так подсказка о настройках всегда относится к тому, что сейчас будет
    // считаться.
    function calcParams() {
        const params = {
            "ny": p.ny,
            "nz": p.nz,
            "dy": p.dy,
            "dz": p.dz,
            "frequencyMHz": p.frequencyMHz,
            "xMax": p.xMax,
            "dx": p.dx,
            "antennaHeight": p.antennaHeight,
            "elevationDeg": p.elevationDeg,
            "azimuthDeg": p.azimuthDeg,
            "beamWidthYDeg": p.beamWidthYDeg,
            "beamWidthZDeg": p.beamWidthZDeg,
            "cosinePower": p.cosinePower,
            "antennaPattern": p.antennaPattern,
            "terrainKind": p.terrainKind,
            "terrainAmplitude": p.terrainAmplitude,
            "terrainFile": p.terrainFile,
            "terrainPeriod": p.terrainPeriod,
            "hillCenterY": p.hillCenterY,
            "hillCenterX": p.hillCenterX,
            "hillWidth": p.hillWidth,
            "hillWidthX": p.hillWidthX,
            "pyramidTruncation": p.pyramidTruncation,
            "terrainRoundRadius": p.terrainRoundRadius,
            "ridgeAngleDeg": p.ridgeAngleDeg,
            "terrainPeriodX": p.terrainPeriodX,
            "sin2dPhaseXDeg": p.sin2dPhaseXDeg,
            "sin2dPhaseYDeg": p.sin2dPhaseYDeg,
            "slopeX": p.slopeX,
            "slopeY": p.slopeY,
            "roughModes": p.roughModes,
            "seaDirectionDeg": p.seaDirectionDeg,
            "seaSpreadDeg": p.seaSpreadDeg,
            "seaModes": p.seaModes,
            "wedgeBaseHalf": p.wedgeBaseHalf,
            "wedgeTopHalf": p.wedgeTopHalf,
            "wedgeAngleDeg": p.wedgeAngleDeg,
            "wedgeOffset": p.wedgeOffset,
            "epsR": p.epsR,
            "groundSigma": p.groundSigma,
            "polarization": p.polarization,
            "earthRadiusFactor": p.earthRefraction ? p.earthRadiusFactor : 0.0,
            "refractivityM0": p.earthRefraction ? p.earthM0 : 0.0,
            "pmlWidth": p.pmlWidth,
            "pmlStrength": p.pmlStrength,
            "autoPml": p.autoPml ? 1 : 0,
            "pmlTargetDb": p.pmlTargetDb,
            "sorOmega": p.sorOmega,
            "sorMaxIter": p.sorMaxIter,
            "sorTol": p.sorTol,
            "threads": p.threads,
            "liveMap": p.liveMap,
            "slices": p.slices,
            "mode": p.mode,
            "wideAngle": p.wideAngle,
            "objectEnabled": p.objectEnabled ? 1 : 0,
            "objectShape": p.objectShape,
            "objectCenterX": p.objectCenterX,
            "objectCenterY": p.objectCenterY,
            "objectBaseZ": p.objectBaseZ,
            "objectFoundation": p.objectFoundation ? 1 : 0,
            "objectSizeX": p.objectSizeX,
            "objectSizeY": p.objectSizeY,
            "objectSizeZ": p.objectSizeZ,
            "objectYawDeg": p.objectYawDeg,
            "objectRadius": p.objectRadius,
            "objectPyramidTruncation": p.objectPyramidTruncation,
            "objectRoundRadius": p.objectRoundRadius,
            "objectTunnelLength": p.objectTunnelLength,
            "objectTunnelHeight": p.objectTunnelHeight,
            "objectArchWidth": p.objectArchWidth,
            "objectArchHeight": p.objectArchHeight,
            "objectWallThickness": p.objectWallThickness,
            "objectFloors": p.objectFloors,
            "objectCeilingHeight": p.objectCeilingHeight,
            "objectGlazing": p.objectGlazing,
            "objectWindowWalls": p.objectWindowWalls,
            "objectEpsR": p.objectEpsR,
            "objectSigma": p.objectSigma,
            "objectOpaque": p.objectOpaque ? 1 : 0,
            "objectReflectionPasses": p.objectReflectionPasses,
            "objects": window.objectsForParams()
        };
        // Качество поперечной сетки из авто-сетки передаём явно: иначе
        // backend восстановит его из фактического шага, а округление Ny/Nz
        // до допустимого размера 2^k · 3^l делает шаг мельче целевого и завышает качество
        // (обычная λ/6 превращается в точную λ/8, черновик — в обычную).
        // Для ручной сетки ключ не передаём — там качество по-прежнему
        // восстанавливается из фактических dy/dz.
        if (autoGrid.checked)
            params.quality = ["draft", "normal", "fine"][autoGridQuality.currentIndex];
        params.autoGrid = autoGrid.checked ? 1 : 0;
        return params;
    }

    function startCalculation() {
        // Новый расчёт заменит загруженное поле: прежняя пометка о файле
        // больше не относится к тому, что будет на карте.
        fieldNote = ""
        fieldNoteError = false
        // Расчёт начинается с абсолютного поля: если перед этим смотрели
        // «Множитель F» или «Потери», новая карта иначе откроется в прежней
        // величине. Список величин на время счёта заблокирован, поэтому
        // выставляем и его, и параметр.
        p.mode = "field"
        modeCombo.currentIndex = 1
        // Если запуск не состоится (например, сетка не влезает в память),
        // уже показанная карта тоже должна остаться в «Поле», а не в прежней
        // величине.
        backend.setDisplayMode(p.mode)
        backend.start(calcParams())
    }

    // Пересчёт подсказки «что включить». Ошибки (например, файл высот не
    // прочитался) здесь не показываем: их покажет запуск расчёта.
    function refreshAdvice() {
        const a = backend.advise(calcParams())
        window.adviceNote = (a && a.note !== undefined) ? a.note : ""
        window.adviceInfo = (a && a.info !== undefined) ? a.info : ""
        window.objectAdviceNote = (a && a.objectNote !== undefined) ? a.objectNote : ""
        window.objectAdviceInfo = (a && a.objectInfo !== undefined) ? a.objectInfo : ""
        window.objectReflectionTimeMultiplier =
            (a && a.objectReflectionTimeMultiplier !== undefined)
                ? a.objectReflectionTimeMultiplier : 1
        window.terrainSlopesReady = !!(a && a.ok)
        if (window.terrainSlopesReady) {
            window.terrainSlopeXDeg = a.maxSlopeDeg
            window.terrainSlopeYDeg = (a.maxSlopeYDeg !== undefined) ? a.maxSlopeYDeg : 0
        }
    }

    // ------------------------------------------------------------------
    // Сеанс: параметры расчёта и настройки вида в одном JSON-файле.
    //
    // В файл идут только входные данные: источник, трасса и сетка, рельеф,
    // атмосфера, почва, решатель, а также выбранный срез, величина и
    // диапазон шкалы. Само поле не сохраняется: срезы весят десятки
    // мегабайт и зависят от версии решателя. Поэтому при открытии сеанса
    // расчёт запускается заново — файл остаётся компактным.
    // ------------------------------------------------------------------
    property string sessionNote: ""
    property bool sessionNoteError: false
    // Сообщение о сохранении/загрузке поля — отдельно от сеанса: эти
    // действия относятся к результату расчёта, а не к входным параметрам.
    property string fieldNote: ""
    property bool fieldNoteError: false
    // Настройки вида, которые надо применить, когда появятся срезы: до
    // окончания расчёта переключать срез и диапазон не на что.
    property var pendingView: null

    // Снимок значений p при запуске. Кнопка «Сбросить настройки» возвращает
    // именно их, поэтому при изменении значений по умолчанию в объявлениях
    // p ничего здесь дублировать не нужно.
    property var defaultSettings: null

    Component.onCompleted: {
        p.objects = [window.objectRecordFromP()]
        window.activeObjectIndex = 0
        defaultSettings = ({
            "frequencyMHz": p.frequencyMHz,
            "xMax": p.xMax,
            "dx": p.dx,
            "antennaHeight": p.antennaHeight,
            "elevationDeg": p.elevationDeg,
            "azimuthDeg": p.azimuthDeg,
            "beamWidthYDeg": p.beamWidthYDeg,
            "beamWidthZDeg": p.beamWidthZDeg,
            "cosinePower": p.cosinePower,
            "antennaPattern": p.antennaPattern,
            "terrainKind": p.terrainKind,
            "terrainFile": p.terrainFile,
            "terrainFileHMax": p.terrainFileHMax,
            "terrainFileNote": p.terrainFileNote,
            "terrainFileError": p.terrainFileError,
            "terrainAmplitude": p.terrainAmplitude,
            "terrainPeriod": p.terrainPeriod,
            "hillCenterY": p.hillCenterY,
            "hillCenterX": p.hillCenterX,
            "hillWidth": p.hillWidth,
            "hillWidthX": p.hillWidthX,
            "pyramidTruncation": p.pyramidTruncation,
            "terrainRoundRadius": p.terrainRoundRadius,
            "ridgeAngleDeg": p.ridgeAngleDeg,
            "terrainPeriodX": p.terrainPeriodX,
            "sin2dPhaseXDeg": p.sin2dPhaseXDeg,
            "sin2dPhaseYDeg": p.sin2dPhaseYDeg,
            "slopeX": p.slopeX,
            "slopeY": p.slopeY,
            "roughModes": p.roughModes,
            "seaDirectionDeg": p.seaDirectionDeg,
            "seaSpreadDeg": p.seaSpreadDeg,
            "seaModes": p.seaModes,
            "wedgeBaseHalf": p.wedgeBaseHalf,
            "wedgeTopHalf": p.wedgeTopHalf,
            "wedgeAngleDeg": p.wedgeAngleDeg,
            "wedgeOffset": p.wedgeOffset,
            "epsR": p.epsR,
            "groundSigma": p.groundSigma,
            "polarization": p.polarization,
            "objectEnabled": p.objectEnabled,
            "objectShape": p.objectShape,
            "objectCenterX": p.objectCenterX,
            "objectCenterY": p.objectCenterY,
            "objectBaseZ": p.objectBaseZ,
            "objectFoundation": p.objectFoundation,
            "objectSizeX": p.objectSizeX,
            "objectSizeY": p.objectSizeY,
            "objectSizeZ": p.objectSizeZ,
            "objectYawDeg": p.objectYawDeg,
            "objectRadius": p.objectRadius,
            "objectPyramidTruncation": p.objectPyramidTruncation,
            "objectRoundRadius": p.objectRoundRadius,
            "objectTunnelLength": p.objectTunnelLength,
            "objectTunnelHeight": p.objectTunnelHeight,
            "objectArchWidth": p.objectArchWidth,
            "objectArchHeight": p.objectArchHeight,
            "objectWallThickness": p.objectWallThickness,
            "objectFloors": p.objectFloors,
            "objectCeilingHeight": p.objectCeilingHeight,
            "objectGlazing": p.objectGlazing,
            "objectWindowWalls": p.objectWindowWalls,
            "objectEpsR": p.objectEpsR,
            "objectSigma": p.objectSigma,
            "objectOpaque": p.objectOpaque,
            "objectReflectionPasses": p.objectReflectionPasses,
            "objects": window.objectsForParams(),
            "earthRefraction": p.earthRefraction,
            "earthRadiusFactor": p.earthRadiusFactor,
            "earthM0": p.earthM0,
            "pmlWidth": p.pmlWidth,
            "pmlStrength": p.pmlStrength,
            "autoPml": p.autoPml,
            "pmlTargetDb": p.pmlTargetDb,
            "sorOmega": p.sorOmega,
            "sorMaxIter": p.sorMaxIter,
            "sorTol": p.sorTol,
            "threads": p.threads,
            "liveMap": p.liveMap,
            "slices": p.slices,
            "mode": p.mode,
            "wideAngle": p.wideAngle,
            "targetSpanY": p.targetSpanY,
            "targetHeightZ": p.targetHeightZ,
            "dy": p.dy,
            "dz": p.dz
        })

        // Числовые поля не держат неявных биндингов value: p.*, поэтому
        // начальные значения проставляем явно.
        syncParamControls()
        // Первая подсказка — по настройкам по умолчанию.
        adviceTimer.restart()
    }

    // Координаты кривых в окнах профилей: у вертикального — Y, у
    // горизонтального — Z′. Данные кривых не храним, они пересобираются
    // из backend (см. rebuildProfiles).
    property var verticalProfileYs: []
    property var horizontalProfileZs: []

    function sessionNumber(value, fallback, lo, hi) {
        const v = (typeof value === "number" && isFinite(value)) ? value : fallback
        if (lo === undefined)
            return v
        return Math.max(lo, Math.min(hi === undefined ? Infinity : hi, v))
    }

    function sessionInteger(value, fallback, lo, hi) {
        return Math.round(sessionNumber(value, fallback, lo, hi))
    }

    function sessionChoice(value, allowed, fallback) {
        return allowed.indexOf(value) >= 0 ? value : fallback
    }

    // Локальный путь из url, который отдаёт FileDialog (file:///C:/...).
    // На POSIX file:///home/... — это «/home/...», а не «home/...»: ведущий
    // слэш сохраняется, иначе путь станет относительным и файл не найдётся.
    function localPath(url) {
        let s = url.toString()
        if (s.startsWith("file://")) {
            s = s.substring(7)                 // "file://" + "/C:/..." | "/home/..." | "server/share"
            if (s.startsWith("localhost/"))    // file://localhost/home/... -> /home/...
                s = s.substring(9)
            if (s.length === 0)
                return s
            if (s.charAt(0) !== "/")           // UNC: file://server/share
                s = "//" + s
            else if (/^\/[A-Za-z]:\//.test(s)) // Windows: "/C:/..." -> "C:/..."
                s = s.substring(1)
        }
        try {
            s = decodeURIComponent(s)
        } catch (e) {
            // «%» в имени файла — не повод ронять диалог: оставляем как есть.
        }
        // Windows-путь показываем с обратными слэшами, как в проводнике.
        if (/^[A-Za-z]:\//.test(s))
            s = s.replace(/\//g, "\\")
        return s
    }

    function sessionData() {
        return {
            "app": "pwe_field",
            // Служебные type/version дописывает backend.saveSession: там они
            // и сравниваются при открытии, дублировать литералы здесь незачем.
            "savedAt": new Date().toISOString(),
            "params": {
                "targetSpanY": p.targetSpanY,
                "targetHeightZ": p.targetHeightZ,
                "dy": p.dy,
                "dz": p.dz,
                "frequencyMHz": p.frequencyMHz,
                "xMax": p.xMax,
                "dx": p.dx,
                "antennaHeight": p.antennaHeight,
                "elevationDeg": p.elevationDeg,
                "azimuthDeg": p.azimuthDeg,
                "beamWidthYDeg": p.beamWidthYDeg,
                "beamWidthZDeg": p.beamWidthZDeg,
                "cosinePower": p.cosinePower,
                "antennaPattern": p.antennaPattern,
                "terrainKind": p.terrainKind,
                "terrainAmplitude": p.terrainAmplitude,
                "terrainFile": p.terrainFile,
                "terrainPeriod": p.terrainPeriod,
                "hillCenterY": p.hillCenterY,
                "hillCenterX": p.hillCenterX,
                "hillWidth": p.hillWidth,
                "hillWidthX": p.hillWidthX,
                "pyramidTruncation": p.pyramidTruncation,
                "terrainRoundRadius": p.terrainRoundRadius,
                "ridgeAngleDeg": p.ridgeAngleDeg,
                "terrainPeriodX": p.terrainPeriodX,
                "sin2dPhaseXDeg": p.sin2dPhaseXDeg,
                "sin2dPhaseYDeg": p.sin2dPhaseYDeg,
                "slopeX": p.slopeX,
                "slopeY": p.slopeY,
                "roughModes": p.roughModes,
                "seaDirectionDeg": p.seaDirectionDeg,
                "seaSpreadDeg": p.seaSpreadDeg,
                "seaModes": p.seaModes,
                "wedgeBaseHalf": p.wedgeBaseHalf,
                "wedgeTopHalf": p.wedgeTopHalf,
                "wedgeAngleDeg": p.wedgeAngleDeg,
                "wedgeOffset": p.wedgeOffset,
                "epsR": p.epsR,
                "groundSigma": p.groundSigma,
                "polarization": p.polarization,
                "earthRefraction": p.earthRefraction,
                "earthRadiusFactor": p.earthRadiusFactor,
                "refractivityM0": p.earthM0,
                "pmlWidth": p.pmlWidth,
                "pmlStrength": p.pmlStrength,
                "autoPml": p.autoPml,
                "pmlTargetDb": p.pmlTargetDb,
                "sorOmega": p.sorOmega,
                "sorMaxIter": p.sorMaxIter,
                "sorTol": p.sorTol,
                "threads": p.threads,
                "liveMap": p.liveMap,
                "slices": p.slices,
                "mode": p.mode,
                "wideAngle": p.wideAngle,
                "objectEnabled": p.objectEnabled,
                "objectShape": p.objectShape,
                "objectCenterX": p.objectCenterX,
                "objectCenterY": p.objectCenterY,
                "objectBaseZ": p.objectBaseZ,
                "objectFoundation": p.objectFoundation,
                "objectSizeX": p.objectSizeX,
                "objectSizeY": p.objectSizeY,
                "objectSizeZ": p.objectSizeZ,
                "objectYawDeg": p.objectYawDeg,
                "objectRadius": p.objectRadius,
                "objectPyramidTruncation": p.objectPyramidTruncation,
                "objectRoundRadius": p.objectRoundRadius,
                "objectTunnelLength": p.objectTunnelLength,
                "objectTunnelHeight": p.objectTunnelHeight,
                "objectArchWidth": p.objectArchWidth,
                "objectArchHeight": p.objectArchHeight,
                "objectWallThickness": p.objectWallThickness,
                "objectFloors": p.objectFloors,
                "objectCeilingHeight": p.objectCeilingHeight,
                "objectGlazing": p.objectGlazing,
                "objectWindowWalls": p.objectWindowWalls,
                "objectEpsR": p.objectEpsR,
                "objectSigma": p.objectSigma,
                "objectOpaque": p.objectOpaque,
                "objectReflectionPasses": p.objectReflectionPasses,
                "objects": window.objectsForParams()
            },
            "grid": {
                "auto": autoGrid.checked,
                "quality": autoGridQuality.currentIndex
            },
            "display": {
                "autoRange": backend.autoRange,
                "rangeMin": backend.rangeMin,
                "rangeMax": backend.rangeMax,
                "sliceIndex": backend.sliceIndex,
                "zAbsolute": backend.zAbsolute,
                "equalAspect": fieldMap.equalAspect,
                "verticalProfileSmooth": verticalProfileWindow.smooth,
                "horizontalProfileSmooth": horizontalProfileWindow.smooth
            }
        }
    }

    // Возврат всех входных параметров к значениям, с которыми программа
    // запустилась (снимок defaultSettings). Результат последнего расчёта не
    // стирается: как и при ручной правке полей, он остаётся на карте до
    // следующего «Рассчитать». Профили очищаем, потому что их координаты
    // относились к прежним настройкам.
    function resetSettings() {
        if (backend.running || !defaultSettings)
            return

        autoGrid.checked = false
        autoGridQuality.currentIndex = 0
        terrainMemory = ({})

        window.loadingObject = true
        for (const key in defaultSettings) {
            if (key === "objects")
                continue
            p[key] = defaultSettings[key]
        }
        const restoredObjects = JSON.parse(JSON.stringify(defaultSettings.objects || []))
        p.objects = restoredObjects.length > 0 ? restoredObjects : [window.objectRecordFromP()]
        window.activeObjectIndex = 0
        window.loadingObject = false
        p.objectsRevision += 1
        p.autoSpanY = 0
        p.autoSpanZ = 0
        // Заставляем 3D перечитать рельеф, даже если путь к файлу совпал.
        p.terrainFileRevision += 1

        backend.setDisplayMode(p.mode)
        backend.setDisplayRange(-40, 10)
        backend.setAutoRange(true)
        backend.setZAbsolute(true)
        fieldMap.equalAspect = false
        // Сброс меняет входные параметры, но оставляет прежнюю карту; старые
        // предупреждения к ней больше не относятся.
        backend.clearRunHints()
        syncParamControls()
        syncViewControls()
        rememberManualGrid()

        autoGridNote = ""
        pendingView = null
        clearProfiles("vertical")
        clearProfiles("horizontal")
        verticalProfileWindow.smooth = true
        horizontalProfileWindow.smooth = true
        verticalProfileWindow.close()
        horizontalProfileWindow.close()

        sessionNoteError = false
        sessionNote = "Настройки сброшены к значениям по умолчанию"
    }

    function saveSessionTo(path, confirmed) {
        // Перезапись проверяем уже для фактического имени: backend допишет
        // .pwe.json, а FileDialog проверил бы ещё бесрасширенное session_01.
        const target = backend.checkSaveTarget(path, "pwe.json")
        if (!confirmed && target.addedSuffix && target.exists) {
            pendingSave = { kind: "session", path: target.path }
            overwriteDialog.informativeText = target.path
            overwriteDialog.open()
            return
        }
        const res = backend.saveSession(target.path, sessionData())
        sessionNoteError = !res.ok
        if (res.ok)
            sessionNote = "Сеанс сохранён: " + res.path
        else
            sessionNote = "Не удалось сохранить сеанс: " + res.error
    }

    function loadSessionFrom(path) {
        try {
            const res = backend.loadSession(path)
            if (!res.ok) {
                sessionNoteError = true
                sessionNote = "Не удалось открыть сеанс: " + res.error
                return
            }
            applySession(res.session, path)
        } catch (e) {
            // Ошибку разбора/применения показываем в панели, а не глотаем:
            // иначе пользователь видит только часть восстановленных значений.
            sessionNoteError = true
            sessionNote = "Не удалось применить сеанс: " + e
        }
    }

    // ------------------------------------------------------------------
    // Поле: сохранение срезов в самодостаточный файл и загрузка без счёта.
    // В отличие от сеанса, здесь сохраняется сам результат — карта, опорное
    // поле и рельеф каждого среза. Обычный (*.pwefield) и сжатый
    // (*.pwefieldz) файлы открываются одной кнопкой: версия в заголовке
    // определяет способ чтения. После загрузки работают переключение
    // срезов и профили, решатель не запускается.
    // ------------------------------------------------------------------
    function saveFieldTo(path, confirmed) {
        // Формат выбирается по расширению: *.pwefield — без сжатия,
        // *.pwefieldz (или имя без расширения) — сжатый без потерь.
        const target = backend.fieldSaveTarget(path)
        if (!confirmed && target.addedSuffix && target.exists) {
            pendingSave = { kind: "field", path: target.path }
            overwriteDialog.informativeText = target.path
            overwriteDialog.open()
            return
        }
        // Запись и сжатие идут в фоновом потоке: окно с прогресс-баром
        // открывается по сигналу fieldSavingChanged, итог приходит в
        // onFieldSaveFinished. Здесь только проверяем, что запуск возможен.
        const res = backend.startFieldSaveByExtension(target.path)
        if (!res.ok) {
            fieldNoteError = true
            fieldNote = "Не удалось сохранить поле: " + res.error
            return
        }
        fieldNoteError = false
        fieldNote = res.compressed ? "Сохранение сжатого поля…" : "Сохранение поля…"
    }

    function loadFieldFrom(path) {
        // У файла поля свои настройки вида, включая выбранный срез. Отложенный
        // из сеанса выбор к нему не относится: снимаем его до загрузки, иначе
        // он применился бы после следующего расчёта.
        const sessionView = pendingView
        pendingView = null
        try {
            const res = backend.loadField(path)
            if (!res.ok) {
                pendingView = sessionView
                fieldNoteError = true
                fieldNote = "Не удалось открыть поле: " + res.error
                return
            }
            // Загруженный файл несёт и величину на срезе: приводим в
            // соответствие и список, и backend (он уже перестроил карту).
            p.mode = res.mode
            modeCombo.currentIndex = displayModeKeys.indexOf(p.mode)
            syncViewControls()
            refreshProfiles()
            fieldNoteError = false
            fieldNote = "Поле загружено: " + path + " (срезов: " + res.slices + ")"
        } catch (e) {
            fieldNoteError = true
            fieldNote = "Не удалось применить поле: " + e
        }
    }

    function applySession(session, path) {
        const q = session.params || ({})
        const grid = session.grid || ({})
        const view = session.display || ({})
        verticalProfileWindow.smooth = view.verticalProfileSmooth !== false
        horizontalProfileWindow.smooth = view.horizontalProfileSmooth !== false

        // Пока применяются параметры, авто-сетка выключена: иначе каждое
        // изменение p пересчитывало бы шаги и затирало сохранённые dy/dz/dx.
        autoGrid.checked = false

        // Пресеты и «память» типов рельефа к загруженному сеансу не относятся.
        terrainMemory = ({})

        p.frequencyMHz = sessionNumber(q.frequencyMHz, p.frequencyMHz, 1, 100000)
        // Дальность трассы — такой же входной параметр, как частота и шаг:
        // без неё сеанс восстанавливал бы срезы и авто-сетку от чужой длины.
        p.xMax = sessionNumber(q.xMax, p.xMax, 1, 100000)
        p.antennaHeight = sessionNumber(q.antennaHeight, p.antennaHeight, 0, 1000)
        p.elevationDeg = sessionNumber(q.elevationDeg, p.elevationDeg, -30, 60)
        p.azimuthDeg = sessionNumber(q.azimuthDeg, p.azimuthDeg, -60, 60)
        p.beamWidthYDeg = sessionNumber(q.beamWidthYDeg, p.beamWidthYDeg, 0.1, 90)
        p.beamWidthZDeg = sessionNumber(q.beamWidthZDeg, p.beamWidthZDeg, 0.1, 90)
        p.cosinePower = sessionNumber(q.cosinePower, p.cosinePower, 0.1, 20)
        p.antennaPattern = sessionChoice(q.antennaPattern, ["gaussian", "cosine"],
                                         p.antennaPattern)

        p.terrainKind = sessionChoice(q.terrainKind, terrainKindKeys, p.terrainKind)
        p.terrainAmplitude = sessionNumber(q.terrainAmplitude, p.terrainAmplitude, 0, 500)
        p.terrainPeriod = sessionNumber(q.terrainPeriod, p.terrainPeriod, 1, 100000)
        p.hillCenterY = sessionNumber(q.hillCenterY, p.hillCenterY, -1000, 1000)
        // X-положение может быть в середине длинной трассы, поэтому диапазон
        // шире прежних ±1000: «Центрировать по трассе» ставит его в Xmax/2.
        p.hillCenterX = sessionNumber(q.hillCenterX, p.hillCenterX, -100000, 100000)
        p.hillWidth = sessionNumber(q.hillWidth, p.hillWidth, 1, 100000)
        p.hillWidthX = sessionNumber(q.hillWidthX, p.hillWidthX, 1, 100000)
        p.pyramidTruncation = sessionNumber(q.pyramidTruncation, p.pyramidTruncation, 0, 95)
        p.terrainRoundRadius = sessionNumber(q.terrainRoundRadius, p.terrainRoundRadius, 0, 100)
        p.ridgeAngleDeg = sessionNumber(q.ridgeAngleDeg, p.ridgeAngleDeg, -90, 90)
        p.terrainPeriodX = sessionNumber(q.terrainPeriodX, p.terrainPeriodX, 1, 100000)
        p.sin2dPhaseXDeg = sessionNumber(q.sin2dPhaseXDeg, p.sin2dPhaseXDeg, -180, 180)
        p.sin2dPhaseYDeg = sessionNumber(q.sin2dPhaseYDeg, p.sin2dPhaseYDeg, -180, 180)
        p.slopeX = sessionNumber(q.slopeX, p.slopeX, -1, 1)
        p.slopeY = sessionNumber(q.slopeY, p.slopeY, -1, 1)
        p.roughModes = sessionInteger(q.roughModes, p.roughModes, 1, 12)
        p.seaDirectionDeg = sessionNumber(q.seaDirectionDeg, p.seaDirectionDeg, -180, 180)
        p.seaSpreadDeg = sessionNumber(q.seaSpreadDeg, p.seaSpreadDeg, 0, 90)
        p.seaModes = sessionInteger(q.seaModes, p.seaModes, 1, 12)
        p.wedgeBaseHalf = sessionNumber(q.wedgeBaseHalf, p.wedgeBaseHalf, 0.5, 100000)
        p.wedgeTopHalf = Math.min(sessionNumber(q.wedgeTopHalf, p.wedgeTopHalf, 0, 10000),
                                  p.wedgeBaseHalf)
        p.wedgeAngleDeg = sessionNumber(q.wedgeAngleDeg, p.wedgeAngleDeg, -90, 90)
        // В старых сеансах смещения клина ещё нет: восстанавливаем его из
        // прежних «центра клина» (x₀, y₀) как проекцию на нормаль к оси.
        // Так повёрнутый клин остаётся ровно там, где был.
        const wedgeRad = p.wedgeAngleDeg * Math.PI / 180
        p.wedgeOffset = sessionNumber(
            q.wedgeOffset,
            p.hillCenterY * Math.cos(wedgeRad) - p.hillCenterX * Math.sin(wedgeRad),
            -100000, 100000)
        p.terrainFile = (typeof q.terrainFile === "string") ? q.terrainFile : ""
        if (p.terrainFile.length > 0) {
            // Диапазон высот нужен авто-сетке ещё до запуска расчёта.
            loadTerrainFileInfo(p.terrainFile)
        } else {
            p.terrainFileError = false
            p.terrainFileHMax = 0
            p.terrainFileNote = ""
            if (p.terrainKind === "file") {
                p.terrainFileError = true
                p.terrainFileNote = "В сеансе не указан файл высот"
            }
        }

        p.epsR = sessionNumber(q.epsR, p.epsR, 1.01, 100)
        p.groundSigma = sessionNumber(q.groundSigma, p.groundSigma, 0, 10)
        p.polarization = sessionChoice(q.polarization, ["horizontal", "vertical"],
                                       p.polarization)
        p.earthRefraction = q.earthRefraction === true
        p.earthRadiusFactor = sessionNumber(q.earthRadiusFactor, p.earthRadiusFactor, 0.5, 4)
        p.earthM0 = sessionNumber(q.refractivityM0, p.earthM0, 0, 500)
        const objectDefaults = window.objectRecordFromP()
        let sessionObjects = []
        if (q.objects && q.objects.length > 0) {
            for (let i = 0; i < q.objects.length; ++i)
                sessionObjects.push(window.sessionObject(q.objects[i], objectDefaults))
        } else {
            sessionObjects.push(window.sessionObject(q, objectDefaults))
        }
        p.objects = sessionObjects
        window.activeObjectIndex = 0
        p.objectsRevision += 1
        const firstObject = sessionObjects[0]
        window.loadingObject = true
        p.objectEnabled = firstObject.enabled
        p.objectShape = firstObject.shape
        p.objectCenterX = firstObject.centerX
        p.objectCenterY = firstObject.centerY
        p.objectBaseZ = firstObject.baseZ
        p.objectFoundation = firstObject.foundation
        p.objectSizeX = firstObject.sizeX
        p.objectSizeY = firstObject.sizeY
        p.objectSizeZ = firstObject.sizeZ
        p.objectYawDeg = firstObject.yawDeg
        p.objectRadius = firstObject.radius
        p.objectPyramidTruncation = firstObject.pyramidTruncation
        p.objectRoundRadius = firstObject.roundRadius
        p.objectTunnelLength = firstObject.tunnelLength
        p.objectTunnelHeight = firstObject.tunnelHeight
        p.objectArchWidth = firstObject.archWidth
        p.objectArchHeight = firstObject.archHeight
        p.objectWallThickness = firstObject.wallThickness
        p.objectFloors = firstObject.floors
        p.objectCeilingHeight = firstObject.ceilingHeight
        p.objectGlazing = firstObject.glazing
        p.objectWindowWalls = firstObject.windowWalls
        p.objectEpsR = firstObject.epsR
        p.objectSigma = firstObject.sigma
        p.objectOpaque = firstObject.opaque
        p.objectReflectionPasses = firstObject.reflectionPasses
        window.loadingObject = false
        p.pmlWidth = sessionInteger(q.pmlWidth, p.pmlWidth, 0, 48)
        p.pmlStrength = sessionNumber(q.pmlStrength, p.pmlStrength, 0.5, 30)
        // Авто PML включено по умолчанию: отсутствие ключа в старом сеансе
        // означает именно его, а явное false сохраняется.
        p.autoPml = q.autoPml !== false
        p.pmlTargetDb = sessionNumber(q.pmlTargetDb, p.pmlTargetDb, -120, -20)
        p.sorOmega = sessionNumber(q.sorOmega, p.sorOmega, 0.5, 1.9)
        p.sorMaxIter = sessionInteger(q.sorMaxIter, p.sorMaxIter, 1, 500)
        p.sorTol = sessionNumber(q.sorTol, p.sorTol, 1.0e-9, 0.01)
        p.wideAngle = q.wideAngle === true
        // Точный наклон рельефа включён всегда, поэтому значение из сеанса
        // (в старых файлах могло стоять false) не применяется.
        p.threads = sessionInteger(q.threads, p.threads, 0, 64)
        p.liveMap = q.liveMap !== false
        if (typeof q.slices === "string")
            p.slices = q.slices
        p.mode = sessionChoice(q.mode, displayModeKeys, p.mode)

        // Шаги и целевые размеры — последними: их пересчитывает авто-сетка.
        p.targetSpanY = sessionNumber(q.targetSpanY, p.targetSpanY, 1, 20000)
        p.targetHeightZ = sessionNumber(q.targetHeightZ, p.targetHeightZ, 1, 20000)
        p.dy = sessionNumber(q.dy, p.dy, 0.005, 10)
        p.dz = sessionNumber(q.dz, p.dz, 0.005, 10)
        p.dx = sessionNumber(q.dx, p.dx, 0.01, 100)

        autoGridQuality.currentIndex = sessionInteger(grid.quality, 0, 0, 2)
        // Авто-сетку включаем после параметров: applyAutoGrid пересчитает шаги
        // по тем же правилам, что и при сохранении.
        autoGrid.checked = grid.auto === true
        syncParamControls()
        // Величина на срезе — часть настроек вида: применяем её сразу, чтобы
        // список и уже показанная карта (если она есть) не расходились.
        // Следующий запуск «Рассчитать» всё равно начнётся с «Поля».
        backend.setDisplayMode(p.mode)
        // Ручные значения для возврата при выключении авто-сетки — текущие
        // (из сеанса): запоминаем их до перепланирования.
        rememberManualGrid()
        // checked выставлен программно, а onToggled на это не срабатывает.
        // Без явного перепланирования в области останутся сохранённые в сеансе
        // шаги: на «Точной» сетке 2048×1024 видимая полуширина по Y — 18.6 м
        // при полуширине луча 22.6 м, и подсказка о том, что луч шире видимой
        // области, висела после открытия сеанса до ручного переключения
        // авто-сетки.
        if (autoGrid.checked)
            applyAutoGrid()
        // Подсказка «не оптимально» относится к итоговой сетке: пересчитываем
        // её явно, не полагаясь на то, что шаги изменятся и adviceKey
        // перезапустит таймер. На первичной инициализации таймер может быть
        // ещё не создан (см. onAdviceKeyChanged).
        if (adviceTimer)
            adviceTimer.restart()

        pendingView = {
            "autoRange": view.autoRange !== false,
            "rangeMin": sessionNumber(view.rangeMin, backend.rangeMin, -120, 300),
            "rangeMax": sessionNumber(view.rangeMax, backend.rangeMax, -120, 300),
            "sliceIndex": sessionInteger(view.sliceIndex, 0, 0, 1000),
            // В старых сеансах без ключа zAbsolute оставляем принятый
            // по умолчанию режим Z.
            "zAbsolute": view.zAbsolute !== false,
            "equalAspect": view.equalAspect === true
        }
        applyPendingView(true)

        // Предупреждения о PML и оценка опций относились к прежнему расчёту.
        // Параметры сеанса уже другие, поэтому старую плашку не оставляем:
        // иначе она читается как отчёт о только что загруженных настройках.
        backend.clearRunHints()

        sessionNoteError = false
        // Параметры восстановлены, но расчёт не запускаем: пользователь
        // может сначала проверить или поправить настройки.
        sessionNote = "Сеанс открыт: " + path + " — нажмите «Рассчитать»"
    }

    // Числовые поля не привязаны к p неявным биндингом (ручной ввод его бы
    // разорвал), поэтому при программном изменении p обновляем их явно:
    // здесь — полная синхронизация после сеанса/сброса, ниже — точечно на
    // каждое изменение свойства.
    // Записи списка объектов: плоские ключи p.object*, но без префикса.
    function objectRecordFromP() {
        return {
            "enabled": p.objectEnabled,
            "shape": p.objectShape,
            "centerX": p.objectCenterX,
            "centerY": p.objectCenterY,
            "baseZ": p.objectBaseZ,
            "foundation": p.objectFoundation,
            "sizeX": p.objectSizeX,
            "sizeY": p.objectSizeY,
            "sizeZ": p.objectSizeZ,
            "yawDeg": p.objectYawDeg,
            "radius": p.objectRadius,
            "pyramidTruncation": p.objectPyramidTruncation,
            "roundRadius": p.objectRoundRadius,
            "tunnelLength": p.objectTunnelLength,
            "tunnelHeight": p.objectTunnelHeight,
            "archWidth": p.objectArchWidth,
            "archHeight": p.objectArchHeight,
            "wallThickness": p.objectWallThickness,
            "floors": p.objectFloors,
            "ceilingHeight": p.objectCeilingHeight,
            "glazing": p.objectGlazing,
            "windowWalls": p.objectWindowWalls,
            "epsR": p.objectEpsR,
            "sigma": p.objectSigma,
            "opaque": p.objectOpaque,
            "reflectionPasses": p.objectReflectionPasses
        }
    }

    function loadObjectIntoP(o) {
        if (!o)
            return
        window.loadingObject = true
        try {
            p.objectEnabled = o.enabled === true
            p.objectShape = (o.shape === "sphere" || o.shape === "tunnel"
                             || o.shape === "tower" || o.shape === "pyramid")
                            ? o.shape : "box"
            p.objectCenterX = Number(o.centerX)
            p.objectCenterY = Number(o.centerY)
            p.objectBaseZ = Number(o.baseZ)
            p.objectFoundation = o.foundation === true
            p.objectSizeX = Number(o.sizeX)
            p.objectSizeY = Number(o.sizeY)
            p.objectSizeZ = Number(o.sizeZ)
            p.objectYawDeg = Number(o.yawDeg)
            p.objectRadius = Number(o.radius)
            p.objectPyramidTruncation = Number(o.pyramidTruncation)
            p.objectRoundRadius = Number(o.roundRadius)
            p.objectTunnelLength = Number(o.tunnelLength)
            p.objectTunnelHeight = Number(o.tunnelHeight)
            p.objectArchWidth = Number(o.archWidth)
            p.objectArchHeight = Number(o.archHeight)
            p.objectWallThickness = Number(o.wallThickness)
            p.objectFloors = Math.max(1, Math.round(Number(o.floors)))
            p.objectCeilingHeight = Number(o.ceilingHeight)
            p.objectGlazing = (o.glazing === "none" || o.glazing === "single")
                               ? o.glazing : "double"
            p.objectWindowWalls = Math.max(0, Math.min(4, Math.round(Number(o.windowWalls))))
            p.objectEpsR = Number(o.epsR)
            p.objectSigma = Number(o.sigma)
            p.objectOpaque = o.opaque === true
            p.objectReflectionPasses = Math.max(0, Math.min(3,
                Math.round(Number(o.reflectionPasses))))
        } finally {
            window.loadingObject = false
        }
    }

    function storeActiveObject() {
        const rec = window.objectRecordFromP()
        if (!p.objects || p.objects.length === 0) {
            p.objects = [rec]
            window.activeObjectIndex = 0
            return
        }
        const idx = Math.max(0, Math.min(window.activeObjectIndex, p.objects.length - 1))
        const arr = p.objects.slice()
        arr[idx] = rec
        p.objects = arr
    }

    // Список для backend/3D: активный объект берётся из p.object* (он мог
    // быть только что изменён), остальные — из сохранённых записей.
    function objectsForParams() {
        const base = (p.objects && p.objects.length > 0)
                     ? p.objects : [window.objectRecordFromP()]
        const arr = base.slice()
        const idx = Math.max(0, Math.min(window.activeObjectIndex, arr.length - 1))
        arr[idx] = window.objectRecordFromP()
        return arr
    }

    function loadObjectAt(index) {
        if (!p.objects || index < 0 || index >= p.objects.length)
            return
        if (index !== window.activeObjectIndex)
            window.storeActiveObject()
        window.activeObjectIndex = index
        window.loadObjectIntoP(p.objects[index])
        p.objectsRevision += 1
        syncParamControls()
    }

    function addObject() {
        window.storeActiveObject()
        const rec = {
            "enabled": true,
            "shape": "box",
            "centerX": p.xMax * 0.5,
            "centerY": 0.0,
            "baseZ": 0.0,
            "foundation": false,
            "sizeX": 20.0,
            "sizeY": 16.0,
            "sizeZ": 15.0,
            "yawDeg": 0.0,
            "radius": 8.0,
            "pyramidTruncation": 0.0,
            "roundRadius": 0.0,
            "tunnelLength": 30.0,
            "tunnelHeight": 8.0,
            "archWidth": 6.0,
            "archHeight": 3.0,
            "wallThickness": 0.5,
            "floors": 9,
            "ceilingHeight": 3.0,
            "glazing": "double",
            "windowWalls": 2,
            "epsR": 4.0,
            "sigma": 0.001,
            "opaque": false,
            "reflectionPasses": 1
        }
        const arr = p.objects.slice()
        arr.push(rec)
        p.objects = arr
        window.activeObjectIndex = arr.length - 1
        window.loadObjectIntoP(rec)
        p.objectsRevision += 1
        syncParamControls()
    }

    function removeActiveObject() {
        if (!p.objects || p.objects.length <= 1)
            return
        const arr = p.objects.slice()
        const idx = Math.max(0, Math.min(window.activeObjectIndex, arr.length - 1))
        arr.splice(idx, 1)
        p.objects = arr
        window.activeObjectIndex = Math.max(0, Math.min(idx, arr.length - 1))
        window.loadObjectIntoP(arr[window.activeObjectIndex])
        p.objectsRevision += 1
        syncParamControls()
    }

    // Нормализация объекта из сеанса: новые записи списка (короткие ключи)
    // и старый одиночный формат (плоские object* в корне params).
    function sessionObject(item, fallback) {
        const o = item || ({})
        const d = fallback || ({})
        const pick = function(shortKey, longKey) {
            if (o[shortKey] !== undefined)
                return o[shortKey]
            if (o[longKey] !== undefined)
                return o[longKey]
            if (d[shortKey] !== undefined)
                return d[shortKey]
            return d[longKey]
        }
        return {
            "enabled": pick("enabled", "objectEnabled") === true,
            "shape": sessionChoice(pick("shape", "objectShape"),
                                   ["box", "sphere", "tunnel", "tower", "pyramid"], "box"),
            "centerX": sessionNumber(pick("centerX", "objectCenterX"), 90.0, -100000, 100000),
            "centerY": sessionNumber(pick("centerY", "objectCenterY"), 0.0, -1000, 1000),
            "baseZ": sessionNumber(pick("baseZ", "objectBaseZ"), 0.0, 0, 5000),
            "foundation": pick("foundation", "objectFoundation") === true,
            "sizeX": sessionNumber(pick("sizeX", "objectSizeX"), 20.0, 0.1, 5000),
            "sizeY": sessionNumber(pick("sizeY", "objectSizeY"), 16.0, 0.1, 5000),
            "sizeZ": sessionNumber(pick("sizeZ", "objectSizeZ"), 15.0, 0.1, 5000),
            "yawDeg": sessionNumber(pick("yawDeg", "objectYawDeg"), 0.0, -180, 180),
            "radius": sessionNumber(pick("radius", "objectRadius"), 8.0, 0.1, 2500),
            "pyramidTruncation": sessionNumber(
                pick("pyramidTruncation", "objectPyramidTruncation"), 0.0, 0, 95),
            "roundRadius": sessionNumber(pick("roundRadius", "objectRoundRadius"), 0.0, 0, 1000),
            "tunnelLength": sessionNumber(pick("tunnelLength", "objectTunnelLength"),
                                          30.0, 0.1, 5000),
            "tunnelHeight": sessionNumber(pick("tunnelHeight", "objectTunnelHeight"),
                                          8.0, 0.1, 5000),
            "archWidth": sessionNumber(pick("archWidth", "objectArchWidth"), 6.0, 0.1, 5000),
            "archHeight": sessionNumber(pick("archHeight", "objectArchHeight"), 3.0,
                                        0.05, 5000),
            "wallThickness": sessionNumber(pick("wallThickness", "objectWallThickness"),
                                           0.5, 0.01, 1000),
            "floors": sessionInteger(pick("floors", "objectFloors"), 9, 1, 1000),
            "ceilingHeight": sessionNumber(
                pick("ceilingHeight", "objectCeilingHeight"), 3.0, 0.1, 1000),
            "glazing": sessionChoice(pick("glazing", "objectGlazing"),
                                     ["none", "single", "double"], "double"),
            "windowWalls": sessionInteger(pick("windowWalls", "objectWindowWalls"), 2, 0, 4),
            "epsR": sessionNumber(pick("epsR", "objectEpsR"), 4.0, 1.01, 100),
            "sigma": sessionNumber(pick("sigma", "objectSigma"), 0.001, 0, 10),
            "opaque": pick("opaque", "objectOpaque") === true,
            "reflectionPasses": sessionInteger(
                pick("reflectionPasses", "objectReflectionPasses"), 1, 0, 3)
        }
    }

    function syncParamControls() {
        frequencyParam.value = p.frequencyMHz
        antennaHeightParam.value = p.antennaHeight
        elevationParam.value = p.elevationDeg
        azimuthParam.value = p.azimuthDeg
        beamWidthYParam.value = p.beamWidthYDeg
        beamWidthZParam.value = p.beamWidthZDeg
        cosinePowerParam.value = p.cosinePower
        patternCombo.currentIndex = p.antennaPattern === "cosine" ? 1 : 0
        polarizationCombo.currentIndex = p.polarization === "vertical" ? 1 : 0
        xMaxParam.value = p.xMax
        dxParam.value = p.dx
        spanYParam.value = p.targetSpanY
        heightZParam.value = p.targetHeightZ
        dyParam.value = p.dy
        dzParam.value = p.dz
        slicesField.text = p.slices
        modeCombo.currentIndex = displayModeKeys.indexOf(p.mode)
        earthRefractionBox.checked = p.earthRefraction
        earthFactorParam.value = p.earthRadiusFactor
        earthM0Param.value = p.earthM0
        epsParam.value = p.epsR
        sigmaParam.value = p.groundSigma
        objectSelector.currentIndex = Math.max(
            0, Math.min(window.activeObjectIndex, Math.max(0, p.objects.length - 1)))
        objectEnabledBox.checked = p.objectEnabled
        objectShapeCombo.currentIndex = p.objectShape === "sphere" ? 1
                                         : (p.objectShape === "tunnel" ? 2
                                         : (p.objectShape === "tower" ? 3
                                         : (p.objectShape === "pyramid" ? 4 : 0)))
        objectCenterXParam.value = p.objectCenterX
        objectCenterYParam.value = p.objectCenterY
        objectBaseZParam.value = p.objectBaseZ
        objectFoundationBox.checked = p.objectFoundation
        objectSizeXParam.value = p.objectSizeX
        objectSizeYParam.value = p.objectSizeY
        objectSizeZParam.value = p.objectSizeZ
        objectYawParam.value = p.objectYawDeg
        objectRadiusParam.value = p.objectRadius
        objectPyramidTruncationParam.value = p.objectPyramidTruncation
        objectRoundRadiusParam.value = p.objectRoundRadius
        objectTunnelLengthParam.value = p.objectTunnelLength
        objectTunnelHeightParam.value = p.objectTunnelHeight
        objectArchWidthParam.value = p.objectArchWidth
        objectArchHeightParam.value = p.objectArchHeight
        objectWallThicknessParam.value = p.objectWallThickness
        objectFloorsParam.value = p.objectFloors
        objectCeilingHeightParam.value = p.objectCeilingHeight
        objectGlazingCombo.currentIndex = p.objectGlazing === "none" ? 0
                                         : (p.objectGlazing === "single" ? 1 : 2)
        objectWindowWallsParam.value = p.objectWindowWalls
        objectEpsRParam.value = p.objectEpsR
        objectSigmaParam.value = p.objectSigma
        objectOpaqueBox.checked = p.objectOpaque
        objectReflectionPassesCombo.currentIndex = Math.max(0, Math.min(3, p.objectReflectionPasses))
        pmlWidthParam.value = p.pmlWidth
        pmlStrengthParam.value = p.pmlStrength
        autoPmlBox.checked = p.autoPml
        sorOmegaParam.value = p.sorOmega
        sorMaxIterParam.value = p.sorMaxIter
        sorTolParam.value = p.sorTol
        threadsParam.value = p.threads
        liveMapBox.checked = p.liveMap
        wideAngleBox.checked = p.wideAngle
    }

    function syncViewControls() {
        autoRangeCheck.checked = backend.autoRange
        rangeMinBox.value = backend.rangeMin
        rangeMaxBox.value = backend.rangeMax
    }

    Connections {
        target: p

        function onFrequencyMHzChanged() { frequencyParam.value = p.frequencyMHz }
        function onAntennaHeightChanged() { antennaHeightParam.value = p.antennaHeight }
        function onElevationDegChanged() { elevationParam.value = p.elevationDeg }
        function onAzimuthDegChanged() { azimuthParam.value = p.azimuthDeg }
        function onBeamWidthYDegChanged() { beamWidthYParam.value = p.beamWidthYDeg }
        function onBeamWidthZDegChanged() { beamWidthZParam.value = p.beamWidthZDeg }
        function onCosinePowerChanged() { cosinePowerParam.value = p.cosinePower }
        function onXMaxChanged() { xMaxParam.value = p.xMax }
        function onDxChanged() { dxParam.value = p.dx }
        function onTargetSpanYChanged() { spanYParam.value = p.targetSpanY }
        function onTargetHeightZChanged() { heightZParam.value = p.targetHeightZ }
        function onDyChanged() { dyParam.value = p.dy }
        function onDzChanged() { dzParam.value = p.dz }
        function onEarthRadiusFactorChanged() { earthFactorParam.value = p.earthRadiusFactor }
        function onEarthM0Changed() { earthM0Param.value = p.earthM0 }
        function onEpsRChanged() { epsParam.value = p.epsR }
        function onGroundSigmaChanged() { sigmaParam.value = p.groundSigma }
        function onObjectCenterXChanged() { objectCenterXParam.value = p.objectCenterX }
        function onObjectCenterYChanged() { objectCenterYParam.value = p.objectCenterY }
        function onObjectBaseZChanged() { objectBaseZParam.value = p.objectBaseZ }
        function onObjectSizeXChanged() { objectSizeXParam.value = p.objectSizeX }
        function onObjectSizeYChanged() { objectSizeYParam.value = p.objectSizeY }
        function onObjectSizeZChanged() { objectSizeZParam.value = p.objectSizeZ }
        function onObjectYawDegChanged() { objectYawParam.value = p.objectYawDeg }
        function onObjectRadiusChanged() { objectRadiusParam.value = p.objectRadius }
        function onObjectPyramidTruncationChanged() {
            objectPyramidTruncationParam.value = p.objectPyramidTruncation
        }
        function onObjectRoundRadiusChanged() { objectRoundRadiusParam.value = p.objectRoundRadius }
        function onObjectTunnelLengthChanged() { objectTunnelLengthParam.value = p.objectTunnelLength }
        function onObjectTunnelHeightChanged() { objectTunnelHeightParam.value = p.objectTunnelHeight }
        function onObjectArchWidthChanged() { objectArchWidthParam.value = p.objectArchWidth }
        function onObjectArchHeightChanged() { objectArchHeightParam.value = p.objectArchHeight }
        function onObjectWallThicknessChanged() { objectWallThicknessParam.value = p.objectWallThickness }
        function onObjectFloorsChanged() { objectFloorsParam.value = p.objectFloors }
        function onObjectCeilingHeightChanged() { objectCeilingHeightParam.value = p.objectCeilingHeight }
        function onObjectGlazingChanged() {
            objectGlazingCombo.currentIndex = p.objectGlazing === "none" ? 0
                                             : (p.objectGlazing === "single" ? 1 : 2)
        }
        function onObjectWindowWallsChanged() { objectWindowWallsParam.value = p.objectWindowWalls }
        function onObjectEpsRChanged() { objectEpsRParam.value = p.objectEpsR }
        function onObjectSigmaChanged() { objectSigmaParam.value = p.objectSigma }
        function onObjectReflectionPassesChanged() {
            objectReflectionPassesCombo.currentIndex = Math.max(0, Math.min(3, p.objectReflectionPasses))
        }
        function onPmlWidthChanged() { pmlWidthParam.value = p.pmlWidth }
        function onPmlStrengthChanged() { pmlStrengthParam.value = p.pmlStrength }
        function onSorOmegaChanged() { sorOmegaParam.value = p.sorOmega }
        function onSorMaxIterChanged() { sorMaxIterParam.value = p.sorMaxIter }
        function onSorTolChanged() { sorTolParam.value = p.sorTol }
        function onThreadsChanged() { threadsParam.value = p.threads }
    }

    // keep = true — применить настройки вида, которые не зависят от готовых
    // срезов (авто-диапазон, границы шкалы, вертикальная координата), и
    // запомнить только номер среза. Номер выберем, когда расчёт закончится:
    // во время счёта в списке ещё только запланированные дальности.
    // keep = false — готовые срезы уже есть.
    function applyPendingView(keep) {
        if (!pendingView)
            return
        const v = pendingView

        if (keep) {
            // Применяем сразу и больше не повторяем: запуск расчёта объявляет
            // дальности будущих срезов ещё до первого шага, и повторное
            // применение вернуло бы то, что было в сеансе, затёрв выбор,
            // сделанный после его открытия (например, режим высоты).
            backend.setAutoRange(v.autoRange)
            if (!v.autoRange)
                backend.setDisplayRange(v.rangeMin, v.rangeMax)
            backend.setZAbsolute(v.zAbsolute !== false)
            fieldMap.equalAspect = v.equalAspect === true
            pendingView = { "sliceIndex": v.sliceIndex }
            syncViewControls()
            return
        }

        if (backend.sliceLabels.length > 0) {
            backend.selectSlice(v.sliceIndex)
            pendingView = null
        }
        syncViewControls()
    }

    // ------------------------------------------------------------------
    // Профили. Вертикальный (Z′) и горизонтальный (Y) — разные окна;
    // в каждом можно накопить несколько кривых по разным координатам.
    // ------------------------------------------------------------------
    function profileWindowFor(orientation) {
        return orientation === "vertical" ? verticalProfileWindow
                                          : horizontalProfileWindow
    }

    function profileCoords(orientation) {
        return orientation === "vertical" ? window.verticalProfileYs
                                          : window.horizontalProfileZs
    }

    function setProfileCoords(orientation, coords) {
        if (orientation === "vertical")
            window.verticalProfileYs = coords
        else
            window.horizontalProfileZs = coords
    }

    // Данные кривых всегда пересобираются из backend: в окне храним только
    // координаты, поэтому смена среза обновляет все кривые разом.
    function rebuildProfiles(orientation) {
        const win = profileWindowFor(orientation)
        const coords = profileCoords(orientation)
        const list = []
        for (let i = 0; i < coords.length; ++i) {
            const d = backend.profile(orientation, coords[i])
            if (d && d.axis !== undefined)
                list.push(d)
        }
        win.profiles = list
    }

    // replace = true — график начинается заново с одной кривой,
    // replace = false — кривая добавляется к уже построенным.
    function showProfile(orientation, coordinate, replace) {
        // Готовых срезов ещё нет — профиль строится только на паузе, по
        // последнему кадру живой карты (см. profileAvailable).
        if (!window.profileAvailable)
            return

        const data = backend.profile(orientation, coordinate)
        if (!data || data.axis === undefined)
            return

        const win = profileWindowFor(orientation)
        let coords = replace ? [] : profileCoords(orientation).slice()

        // Координату берём в том виде, в каком её вернул backend: он
        // привязывает точку к узлу сетки, и два клика почти в одно место
        // не должны давать две одинаковые кривые.
        const fixed = Number(data.fixed)
        let exists = false
        for (let i = 0; i < coords.length; ++i) {
            if (Math.abs(coords[i] - fixed) < 1.0e-9) {
                exists = true
                break
            }
        }
        if (!exists)
            coords.push(fixed)

        setProfileCoords(orientation, coords)
        rebuildProfiles(orientation)

        // Первый показ — у своего края главного окна: окна два, и так они
        // видны одновременно, не закрывая друг друга.
        if (!win.placed) {
            const dx = orientation === "vertical"
                       ? 12
                       : window.width - win.width - 12
            win.x = window.x + dx
            win.y = window.y + Math.max(0, (window.height - win.height) / 2)
            win.placed = true
        }
        // Маркер на карте живёт, пока открыто хоть одно окно профилей.
        if (!win.shown) {
            win.shown = true
            window.openProfileWindows += 1
        }
        win.show()
        win.raise()
        win.requestActivate()
    }

    function clearProfiles(orientation) {
        setProfileCoords(orientation, [])
        profileWindowFor(orientation).profiles = []
    }

    function refreshProfiles() {
        rebuildProfiles("vertical")
        rebuildProfiles("horizontal")
    }

    // Обновить только те окна, кривые которых построены по живому кадру
    // (профиль на паузе). Готовые кривые прежнего прогона не трогаем.
    function refreshPreviewProfiles() {
        if (verticalProfileWindow.profiles.length > 0
                && verticalProfileWindow.profiles[0].preview)
            rebuildProfiles("vertical")
        if (horizontalProfileWindow.profiles.length > 0
                && horizontalProfileWindow.profiles[0].preview)
            rebuildProfiles("horizontal")
    }

    // Подпись в шапке окна профиля. На паузе кривые построены по живому
    // кадру, и его дальность x надо назвать явно — иначе снимок легко
    // принять за готовый срез.
    function profileHint(win) {
        if (backend.running) {
            if (!backend.paused)
                return "Идёт расчёт — график обновится после завершения"
            if (win.profiles.length > 0 && win.profiles[0].preview)
                return "Пауза — график по текущему сечению"
            if (!window.profileAvailable)
                return "Пауза — данных для профиля ещё нет"
            return "Пауза — правый клик по карте строит профиль по текущему сечению"
        }
        if (win.profiles.length > 0 && win.profiles[0].preview)
            return "Остановлено — график по последнему кадру"
        return win.profiles.length > 1
               ? "Кривых: " + win.profiles.length
                 + " · правый клик по карте — добавить ещё"
               : "Правый клик по карте — открыть или добавить профиль"
    }

    // Меню профилей — собственное окно с флагом «поверх всех»: обычный
    // Menu (Popup) рисуется ПОД отдельными окнами профилей, и пункты
    // «добавить кривую» оказываются у них за спиной. Флаг Qt.Popup здесь
    // не годится: система прячет такое окно сама, не меняя visible, и
    // меню остаётся «открытым» для QML. Поэтому закрытием управляем мы.
    function openProfileMenu(item, y, z, px, py) {
        // Профили доступны после счёта и на паузе — по текущему сечению.
        if (!window.profileAvailable)
            return

        profileMenuWindow.pendingY = y
        profileMenuWindow.pendingZ = z
        profileMenuYField.value = y
        profileMenuZField.value = z

        const g = item.mapToGlobal(px, py)
        const w = profileMenuWindow.width
        const h = profileMenuWindow.height
        // Держим меню внутри главного окна, чтобы оно не уехало за экран.
        profileMenuWindow.x = Math.max(window.x + 4,
                                       Math.min(g.x,
                                                window.x + window.width - w - 8))
        profileMenuWindow.y = Math.max(window.y + 4,
                                       Math.min(g.y,
                                                window.y + window.height - h - 8))
        window.menuArmed = false
        menuArmTimer.restart()
        profileMenuWindow.show()
        profileMenuWindow.raise()
        profileMenuWindow.requestActivate()
    }

    // Закрыть меню профилей. Если ни одно окно профиля так и не открыли,
    // белый маркер на карте больше ни к чему не относится — убираем его.
    function closeProfileMenu() {
        window.menuArmed = false
        window.profileMenuChosen = false
        profileMenuWindow.close()
        fieldMap.clearMarker()
    }

    Connections {
        target: backend
        function onSliceDataChanged() {
            // Живые кадры во время счёта и очистка срезов при старте не
            // трогают окна профилей: последние кривые остаются на месте,
            // пока не появятся готовые срезы (обновление — onRunningChanged).
            if (!backend.running && backend.sliceLabels.length > 0) {
                window.refreshProfiles()
                return
            }
            // На паузе марш стоит; кадр, пришедший уже после её нажатия,
            // должен обновить профили, построенные по живому сечению.
            if (backend.paused)
                window.refreshPreviewProfiles()
        }
        function onPausedChanged() {
            // Каждое новое нажатие паузы фиксирует своё сечение: уже
            // построенные предварительные кривые переезжают на него.
            if (backend.paused)
                window.refreshPreviewProfiles()
        }
        function onZAbsoluteChanged() {
            // Координата горизонтальных профилей — высота: при переходе
            // Z′↔Z те же числа означали бы другую высоту, поэтому такие
            // кривые убираем. Вертикальные заданы по Y и остаются годными.
            if (backend.sliceLabels.length === 0)
                return
            window.clearProfiles("horizontal")
            if (!backend.running)
                window.refreshProfiles()
            else if (backend.paused)
                window.refreshPreviewProfiles()
        }
        function onRunningChanged() {
            // Готовые срезы появились уже после последнего sliceDataChanged,
            // когда running ещё было true, — обновляем профили здесь.
            if (!backend.running) {
                // Только теперь в списке настоящие срезы: можно выбрать тот,
                // что был сохранён в сеансе. Раньше этого делать нельзя —
                // при запуске список содержит лишь запланированные дальности.
                window.applyPendingView(false)
                window.refreshProfiles()
                // После расчёта backend откалибровал оценку времени по
                // фактическим замерам — пересчитываем строку авто-сетки,
                // чтобы она показывала уже уточнённую цифру.
                if (autoGrid.checked)
                    window.applyAutoGrid()
            }
        }
        function onSliceIndexChanged() {
            if (sliceCombo.currentIndex !== backend.sliceIndex)
                sliceCombo.currentIndex = backend.sliceIndex
        }
        function onRangeChanged() {
            rangeMinBox.value = backend.rangeMin
            rangeMaxBox.value = backend.rangeMax
        }
        function onAutoRangeChanged() {
            autoRangeCheck.checked = backend.autoRange
            rangeMinBox.value = backend.rangeMin
            rangeMaxBox.value = backend.rangeMax
        }
        function onFieldSavingChanged() {
            if (backend.fieldSaving)
                fieldSaveProgressDialog.open()
            else
                fieldSaveProgressDialog.close()
        }
        function onFieldSaveFinished(result) {
            fieldNoteError = result.ok !== true
            if (result.ok === true) {
                const mb = (Number(result.bytes) / 1048576).toFixed(1)
                fieldNote = (result.compressed ? "Сжатое поле сохранено: " : "Поле сохранено: ")
                            + result.path + " (" + mb + " МБ, срезов: "
                            + result.slices + ")"
            } else {
                fieldNote = "Не удалось сохранить поле: "
                            + (result.error || "неизвестная ошибка")
            }
        }
    }

    // Подсказка о настройках обновляется с задержкой: при вводе числа или
    // движении ползунка нет смысла читать файл высот и считать наклон на
    // каждое промежуточное значение.
    Timer {
        id: adviceTimer
        interval: 350
        repeat: false
        onTriggered: window.refreshAdvice()
    }

    // Авто-сетка следует за параметрами, от которых зависят шаги.
    Connections {
        target: p
        enabled: autoGrid.checked
        function onFrequencyMHzChanged() { window.applyAutoGrid() }
        function onXMaxChanged() { window.applyAutoGrid() }
        function onBeamWidthYDegChanged() { window.applyAutoGrid() }
        function onBeamWidthZDegChanged() { window.applyAutoGrid() }
        function onAzimuthDegChanged() { window.applyAutoGrid() }
        function onElevationDegChanged() { window.applyAutoGrid() }
        function onAntennaHeightChanged() { window.applyAutoGrid() }
        function onTerrainAmplitudeChanged() { window.applyAutoGrid() }
        function onTerrainFileHMaxChanged() { window.applyAutoGrid() }
        function onTerrainKindChanged() { window.applyAutoGrid() }
        // Форма и положение тоже влияют на наклон, а значит и на уплотнение шага.
        function onHillCenterXChanged() { window.applyAutoGrid() }
        function onHillCenterYChanged() { window.applyAutoGrid() }
        function onWedgeOffsetChanged() { window.applyAutoGrid() }
        function onHillWidthChanged() { window.applyAutoGrid() }
        function onHillWidthXChanged() { window.applyAutoGrid() }
        function onPyramidTruncationChanged() { window.applyAutoGrid() }
        function onTerrainRoundRadiusChanged() { window.applyAutoGrid() }
        function onWedgeBaseHalfChanged() { window.applyAutoGrid() }
        function onWedgeTopHalfChanged() { window.applyAutoGrid() }
        function onWedgeAngleDegChanged() { window.applyAutoGrid() }
        function onRidgeAngleDegChanged() { window.applyAutoGrid() }
        function onSlopeXChanged() { window.applyAutoGrid() }
        function onSlopeYChanged() { window.applyAutoGrid() }
        function onTerrainPeriodChanged() { window.applyAutoGrid() }
        function onTerrainPeriodXChanged() { window.applyAutoGrid() }
        function onRoughModesChanged() { window.applyAutoGrid() }
        // Волнение и фазы 2D-синусоиды сдвигают и разворачивают склоны, то
        // есть меняют максимальный наклон — а с ним и уплотнение шага.
        function onSeaDirectionDegChanged() { window.applyAutoGrid() }
        function onSeaSpreadDegChanged() { window.applyAutoGrid() }
        function onSeaModesChanged() { window.applyAutoGrid() }
        function onSin2dPhaseXDegChanged() { window.applyAutoGrid() }
        function onSin2dPhaseYDegChanged() { window.applyAutoGrid() }
        function onPmlWidthChanged() { window.applyAutoGrid() }
        // Толщина автослоя зависит от wideAngle и pmlTargetDb. Если их
        // переключить при включённой авто-сетке, область надо перепланировать:
        // иначе слой окажется толще зарезервированного и срежет луч.
        function onAutoPmlChanged() { window.applyAutoGrid() }
        function onWideAngleChanged() { window.applyAutoGrid() }
        function onPmlTargetDbChanged() { window.applyAutoGrid() }
        function onAntennaPatternChanged() { window.applyAutoGrid() }
        function onCosinePowerChanged() { window.applyAutoGrid() }
        // Поля активного объекта пересчитывают авто-сетку через
        // onObjectFieldsKeyChanged (см. корень окна), а смена/добавление
        // объекта в списке меняет objectsRevision.
        function onObjectsRevisionChanged() { window.applyAutoGrid() }
        // Во время расчёта число потоков меняется на ходу; пересчитывать
        // сетку и оценку времени под уже идущий прогон нельзя.
        function onThreadsChanged() { if (!backend.running) window.applyAutoGrid() }
    }

    // ------------------------------------------------------------------
    // Вспомогательные компоненты панели параметров
    //
    // Здесь остался Section: он смотрит на backend.running, а id backend
    // виден только внутри этого файла. Остальные компоненты (DParam, IParam,
    // CParam, TerrainParams и строки меню профилей) лежат в qml/.
    // ------------------------------------------------------------------
    // Раздел параметров: заголовок со стрелкой, по клику содержимое
    // сворачивается. Свёрнутый раздел занимает одну строку, поэтому длинный
    // список параметров можно просматривать без прокрутки целиком.
    // Содержимое раздела попадает в тело через default property alias.
    component Section: Item {
        id: section
        property string title
        // По умолчанию раздел свёрнут: при запуске панель показывает только
        // заголовки, а нужный раздел раскрывается по клику. Состояние не
        // сохраняется — при следующем запуске панель снова свёрнута.
        property bool expanded: false
        // Текст нерешённого предупреждения. Если он не пуст, в заголовке
        // раздела появляется значок ⚠: рекомендация остаётся видна и при
        // свёрнутом разделе, когда её пояснение скрыто в теле.
        property string warning: ""
        // Разрешить части раздела работать во время расчёта: тело остаётся
        // активным, а конкретные контролы отключаются у себя. Нужно для
        // кнопки «Поверхность в 3D…»: смотреть рельеф на ходу можно, а
        // менять его параметры — нет.
        property bool interactiveWhileRunning: false
        default property alias items: body.data

        Layout.fillWidth: true
        implicitWidth: 0
        implicitHeight: frame.implicitHeight

        Rectangle {
            id: frame
            anchors.left: parent.left
            anchors.right: parent.right
            anchors.top: parent.top
            implicitHeight: layout.implicitHeight + 16

            color: "#1c2027"
            radius: 8
            border.width: 1
            // Нерешённая рекомендация подсвечивает рамку: значок в заголовке
            // виден и тогда, когда раздел свёрнут.
            border.color: section.warning.length > 0 ? "#8a6420" : "#2b3038"

            ColumnLayout {
                id: layout
                anchors.left: parent.left
                anchors.right: parent.right
                anchors.top: parent.top
                anchors.margins: 8
                spacing: 8

                Rectangle {
                    id: header
                    Layout.fillWidth: true
                    implicitHeight: headerRow.implicitHeight + 8
                    radius: 5
                    color: headerHover.hovered ? "#262c35" : "transparent"

                    HoverHandler {
                        id: headerHover
                        cursorShape: Qt.PointingHandCursor
                    }

                    TapHandler {
                        onTapped: section.expanded = !section.expanded
                    }

                    RowLayout {
                        id: headerRow
                        anchors.fill: parent
                        anchors.leftMargin: 4
                        anchors.rightMargin: 4
                        spacing: 6

                        Label {
                            text: section.expanded ? "▼" : "▶"
                            color: "#8f97a3"
                            font.pixelSize: 9
                        }

                        Label {
                            text: section.title
                            color: "#e6e8ec"
                            font.bold: true
                            font.pixelSize: 13
                            Layout.fillWidth: true
                            elide: Text.ElideRight
                        }

                        // Значок нерешённой рекомендации. В свёрнутом разделе
                        // рядом с ним видно короткое пояснение, в развёрнутом
                        // достаточно самого значка: текст подсказки уже в теле.
                        RowLayout {
                            visible: section.warning.length > 0
                            spacing: 4

                            Label {
                                text: "⚠"
                                color: "#ffb74d"
                                font.pixelSize: 13
                            }

                            Label {
                                visible: !section.expanded
                                text: "не оптимально"
                                color: "#ffb74d"
                                font.pixelSize: 10
                                elide: Text.ElideRight
                            }

                            HoverHandler {
                                id: warningHover
                            }

                            ToolTip.visible: warningHover.hovered
                            ToolTip.delay: 250
                            ToolTip.text: section.warning
                        }
                    }
                }

                ColumnLayout {
                    id: body
                    Layout.fillWidth: true
                    spacing: 7
                    visible: section.expanded
                    // Во время расчёта параметры менять нельзя, но сам раздел
                    // раскрывается: заголовок и стрелка остаются активными.
                    enabled: !backend.running || section.interactiveWhileRunning
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // Компоновка
    // ------------------------------------------------------------------
    RowLayout {
        anchors.fill: parent
        spacing: 0

        Rectangle {
            Layout.preferredWidth: 392
            Layout.fillHeight: true
            color: "#181b20"

            ColumnLayout {
                anchors.fill: parent
                anchors.margins: 12
                spacing: 8

                ScrollView {
                    Layout.fillWidth: true
                    Layout.fillHeight: true
                    contentWidth: availableWidth
                    // Место под вертикальный скролл-бар: он рисуется поверх
                    // содержимого, шириной ~14 px у правого края панели.
                    // Без отступа полоса наезжает на правые края разделов и
                    // обрезает подпись «Свернуть всё» в шапке списка.
                    rightPadding: 20
                    // Панель остаётся активной и во время расчёта: разделы
                    // можно раскрывать и листать. Редактирование блокируется
                    // только в теле раздела (см. Section), поэтому кнопки
                    // «Сеанс и поле» гаснут вместе с ним; кнопка сброса стоит
                    // вне разделов и отключается отдельно.

                    ColumnLayout {
                        width: parent.width
                        spacing: 10

                        RowLayout {
                            Layout.fillWidth: true

                            Label {
                                text: "Параметры расчёта"
                                color: "#e6e8ec"
                                font.bold: true
                                font.pixelSize: 16
                            }

                            Item {
                                Layout.fillWidth: true
                            }

                            Label {
                                text: window.sectionsCollapsed ? "Развернуть всё"
                                                               : "Свернуть всё"
                                color: allSectionsHover.hovered ? "#e6e8ec" : "#8f97a3"
                                font.pixelSize: 11

                                HoverHandler {
                                    id: allSectionsHover
                                    cursorShape: Qt.PointingHandCursor
                                }

                                TapHandler {
                                    onTapped: window.toggleSections()
                                }

                                ToolTip.visible: allSectionsHover.hovered
                                ToolTip.delay: 500
                                ToolTip.text: "Свернуть или развернуть все разделы параметров. Скрытые значения продолжают действовать."
                            }
                        }

                        // Файлы: сеанс хранит входные параметры, поле — сами
                        // срезы. Это отдельный раздел аккордеона: в шапке
                        // панели он сворачивается и разворачивается вместе с
                        // остальными. Во время расчёта и на паузе параметры
                        // зафиксированы, но сохранить сеанс можно: он лишь
                        // записывает текущие входные параметры и настройки
                        // вида, не вмешиваясь в идущий счёт. Открытие сеанса,
                        // работа с полем и сброс по-прежнему недоступны.
                        Section {
                            id: fileSection
                            title: "Сеанс и поле"
                            interactiveWhileRunning: true

                            // Сеанс: все входные параметры и настройки вида в
                            // одном JSON-файле.
                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                Button {
                                    Layout.fillWidth: true
                                    implicitHeight: 32
                                    font.pixelSize: 12
                                    text: "Сохранить сеанс…"
                                    onClicked: saveSessionDialog.open()

                                    HoverHandler {
                                        id: saveSessionHover
                                    }

                                    ToolTip.visible: saveSessionHover.hovered
                                    ToolTip.delay: 500
                                    ToolTip.text: "Записать текущие входные параметры и настройки вида в файл сеанса. Доступно и во время расчёта, и на паузе: параметры при этом не меняются."
                                }

                                Button {
                                    Layout.fillWidth: true
                                    implicitHeight: 32
                                    font.pixelSize: 12
                                    text: "Открыть сеанс…"
                                    enabled: !backend.running
                                    onClicked: openSessionDialog.open()
                                }
                            }

                            // Поле: результат расчёта в отдельном файле. Сеанс
                            // хранит параметры, а поле — сами срезы, поэтому
                            // открыть его можно без повторного счёта.
                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                Button {
                                    Layout.fillWidth: true
                                    implicitHeight: 32
                                    font.pixelSize: 12
                                    text: "Сохранить поле…"
                                    enabled: !backend.running && !backend.fieldSaving
                                             && backend.sliceLabels.length > 0
                                             && backend.sliceData.preview !== true
                                    onClicked: saveFieldDialog.open()

                                    HoverHandler {
                                        id: saveFieldHover
                                    }

                                    ToolTip.visible: saveFieldHover.hovered
                                    ToolTip.delay: 500
                                    ToolTip.text: "Записать все посчитанные срезы в один самодостаточный файл: сетка и оси, поле, опорное поле, рельеф, частота и настройки вида. Формат выбирается по расширению: *.pwefieldz — сжатый без потерь (по умолчанию), *.pwefield — без сжатия. Файл открывается без расчёта — по нему строятся карта и 1D-профили."
                                }

                                Button {
                                    Layout.fillWidth: true
                                    implicitHeight: 32
                                    font.pixelSize: 12
                                    text: "Открыть поле…"
                                    enabled: !backend.running && !backend.fieldSaving
                                    onClicked: openFieldDialog.open()

                                    HoverHandler {
                                        id: openFieldHover
                                    }

                                    ToolTip.visible: openFieldHover.hovered
                                    ToolTip.delay: 500
                                    ToolTip.text: "Загрузить сохранённые срезы и заменить ими текущий результат. Расчёт не запускается: карта, переключение срезов и профили работают по данным файла."
                                }
                            }

                            Label {
                                Layout.fillWidth: true
                                visible: window.sessionNote.length > 0
                                text: window.sessionNote
                                color: window.sessionNoteError ? "#ff8a80" : "#8f97a3"
                                font.pixelSize: 11
                                elide: Text.ElideMiddle

                                HoverHandler {
                                    id: sessionNoteHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: sessionNoteHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: window.sessionNote
                            }

                            Label {
                                Layout.fillWidth: true
                                visible: window.fieldNote.length > 0
                                text: window.fieldNote
                                color: window.fieldNoteError ? "#ff8a80" : "#8f97a3"
                                font.pixelSize: 11
                                elide: Text.ElideMiddle

                                HoverHandler {
                                    id: fieldNoteHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: fieldNoteHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: window.fieldNote
                            }
                        }

                        // Сброс и журнал — действия, не относящиеся к разделам:
                        // остаются доступными при свёрнутом аккордеоне. «Логи»
                        // открывает папку с файлами журнала в проводнике; во
                        // время расчёта она нужна не меньше, поэтому кнопка не
                        // блокируется вместе с параметрами.
                        RowLayout {
                            Layout.fillWidth: true
                            spacing: 8

                            Button {
                                Layout.fillWidth: true
                                implicitHeight: 32
                                font.pixelSize: 12
                                enabled: !backend.running
                                text: "↺  Сбросить настройки"
                                onClicked: window.resetSettings()

                                HoverHandler {
                                    id: resetSettingsHover
                                }

                                ToolTip.visible: resetSettingsHover.hovered
                                ToolTip.delay: 500
                                ToolTip.text: "Вернуть все параметры к значениям по умолчанию. Результат последнего расчёта останется на карте до следующего «Рассчитать»."
                            }

                            Button {
                                implicitHeight: 32
                                font.pixelSize: 12
                                leftPadding: 12
                                rightPadding: 12
                                text: "Логи"
                                enabled: appLogDirUrl.length > 0
                                onClicked: Qt.openUrlExternally(appLogDirUrl)

                                HoverHandler {
                                    id: logsHover
                                }

                                ToolTip.visible: logsHover.hovered
                                ToolTip.delay: 500
                                ToolTip.text: appLogDir.length > 0
                                              ? "Открыть папку с журналами приложения в проводнике.\n"
                                                + appLogDir
                                              : "Журнал не удалось открыть: сообщения идут только в stderr."
                            }
                        }

                        Section {
                            id: sourceSection
                            title: "Источник поля"

                            DParam {
                                id: frequencyParam
                                title: "Частота, МГц"
                                hint: "Рабочая частота. Определяет длину волны λ = c/f. Шаг по трассе и по сетке удобно держать порядка λ/10."
                                from: 1
                                to: 100000
                                stepSize: 10
                                decimals: 1
                                onValueModified: p.frequencyMHz = value
                            }

                            DParam {
                                id: antennaHeightParam
                                title: "Высота антенны, м"
                                hint: "Высота фазового центра антенны над рельефом в начале трассы (x = 0). На карте показана штриховой линией h_a с маркером источника в y = 0; в окне «Поверхность — 3D» — оранжевой стойкой от земли до фазового центра в том же масштабе, что и рельеф."
                                from: 0
                                to: 1000
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.antennaHeight = value
                            }

                            DParam {
                                id: elevationParam
                                title: "Наклон вверх, °"
                                hint: "Наклон оси главного лепестка диаграммы направленности вверх относительно горизонта в плоскости X–Z."
                                from: -30
                                to: 60
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.elevationDeg = value
                            }

                            DParam {
                                id: azimuthParam
                                title: "Азимут (вбок), °"
                                hint: "Отклонение оси главного лепестка вбок, в горизонтальной плоскости X–Y."
                                from: -60
                                to: 60
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.azimuthDeg = value
                            }

                            DParam {
                                id: beamWidthYParam
                                visible: p.antennaPattern !== "cosine"
                                title: "Ширина луча Y, °"
                                hint: "Полуширина гауссовой ДН по уровню 1/e по полю (≈ −8.7 дБ по мощности) в поперечной плоскости (по Y). Это угловая ширина в дальней зоне. У источника пучок шире: перетяжка ≈ λ/(π·θ), поэтому при очень узкой ДН на первых срезах луч выглядит шире, а не уже."
                                from: 0.1
                                to: 90
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.beamWidthYDeg = value
                            }

                            DParam {
                                id: beamWidthZParam
                                visible: p.antennaPattern !== "cosine"
                                title: "Ширина луча Z, °"
                                hint: "Полуширина гауссовой ДН по уровню 1/e по полю (≈ −8.7 дБ по мощности) в вертикальной плоскости (по Z). Это угловая ширина в дальней зоне. У источника пучок шире: перетяжка ≈ λ/(π·θ), поэтому при очень узкой ДН на первых срезах луч выглядит шире, а не уже."
                                from: 0.1
                                to: 90
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.beamWidthZDeg = value
                            }

                            CParam {
                                id: patternCombo
                                title: "Тип ДН"
                                hint: "ДН — диаграмма направленности источника, то есть зависимость амплитуды излучения от угла.\n«Гауссов пучок» — гладкий лепесток заданной ширины.\n«Косинусная» — модель F(θ) = cos^q θ: гладкий лепесток без боковых лепестков, амплитуда спадает монотонно от направления оси; ширина задаётся показателем q ниже."
                                model: ["Гауссов пучок", "Косинусная"]
                                currentIndex: p.antennaPattern === "cosine" ? 1 : 0
                                onActivated: (index) => p.antennaPattern = index === 1 ? "cosine" : "gaussian"
                            }

                            DParam {
                                id: cosinePowerParam
                                visible: p.antennaPattern === "cosine"
                                richTitle: true
                                title: "Показатель степени <i>q</i>"
                                hint: "Показатель степени q в косинусной диаграмме: F(θ) = cos^q θ.\nЧем больше q, тем уже главный лепесток. Параметр используется только при типе ДН «Косинусная»."
                                from: 0.1
                                to: 20
                                stepSize: 0.5
                                decimals: 1
                                onValueModified: p.cosinePower = value
                            }

                            Label {
                                visible: p.antennaPattern === "cosine"
                                textFormat: Text.RichText
                                text: "<i>F</i>(<i>θ</i>) = cos<sup><i>q</i></sup> <i>θ</i>,&nbsp; <i>q</i> = "
                                      + p.cosinePower.toFixed(1)
                                color: "#8f97a3"
                                font.pixelSize: 12
                                wrapMode: Text.WordWrap
                                Layout.fillWidth: true
                            }

                            Label {
                                visible: p.antennaPattern === "cosine"
                                text: "Ширина луча по −3 дБ: "
                                      + window.cosineBeamWidthDeg(p.cosinePower).toFixed(1)
                                      + "° в обеих плоскостях (следует из q)"
                                color: "#8f97a3"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                                Layout.fillWidth: true
                            }

                            CParam {
                                id: polarizationCombo
                                title: "Поляризация"
                                hint: "Поляризация источника: горизонтальная или вертикальная.\nФизически входит в граничное условие Леонтовича на поверхности рельефа, поэтому разница заметна вблизи земли. Параметры почвы (εr, σ) — в разделе «Почва и PML»."
                                model: ["Горизонтальная", "Вертикальная"]
                                currentIndex: p.polarization === "vertical" ? 1 : 0
                                onActivated: (index) => p.polarization = index === 1 ? "vertical" : "horizontal"
                            }
                        }

                        Section {
                            id: traceSection
                            title: "Трасса и сетка"
                            // Величину на срезе можно менять во время счёта и на
                            // паузе. Остальные параметры трассы/сетки меняют сам
                            // расчёт, поэтому отключены отдельно (enabled: !backend.running).
                            interactiveWhileRunning: true

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                HoverHandler {
                                    id: autoGridHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }

                                ToolTip.visible: autoGridHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Шаги dy, dz, dx подбираются по длине волны, геометрии луча, высоте антенны, рельефу и разрешению крупных объектов (толщина стен тоннеля, длина волны λ/n внутри диэлектрика). Если целевая ширина или высота меньше нужной лучу, область увеличивается — об этом сообщает пояснение под разделом."

                                CheckBox {
                                    id: autoGrid
                                    text: "Авто-сетка"
                                    checked: false
                                    enabled: !backend.running
                                    onToggled: {
                                        if (checked) {
                                            window.rememberManualGrid()
                                            window.applyAutoGrid()
                                        } else {
                                            window.restoreManualGrid()
                                            window.autoGridNote = ""
                                        }
                                    }
                                }

                                WheelComboBox {
                                    id: autoGridQuality
                                    Layout.fillWidth: true
                                    font.pixelSize: 12
                                    model: ["Черновик (λ/4)", "Обычная (λ/6)", "Точная (λ/10)"]
                                    currentIndex: 0
                                    enabled: !backend.running && autoGrid.checked
                                    // В аккордеоне обычное колесо листает
                                    // панель; значение меняется с Ctrl.
                                    wheelModifier: Qt.ControlModifier
                                    onActivated: window.applyAutoGrid()
                                }
                            }

                            Label {
                                id: autoGridNoteLabel
                                visible: autoGrid.checked && autoGridNote.length > 0
                                text: autoGridNote
                                color: "#8f97a3"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                                Layout.fillWidth: true

                                HoverHandler {
                                    id: autoGridNoteHover
                                }

                                ToolTip.visible: autoGridNoteHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Оценка = ячейки × шаги по X × итерации SOR на шаг × стоимость итерации.\n\n"
                                              + "Стоимость итерации измеряется по завершённым расчётам на этом ПК и пересчитывается по числу потоков; "
                                              + "перенос на другую сетку — только при сопоставимом размере и dx/dz (256² и 512² различаются по кэшу почти вдвое). "
                                              + "Пока подходящего замера нет, берётся типовая 1.3·10⁻⁷ с на ячейку-итерацию.\n\n"
                                              + "Число итераций до запуска ≈ 2.5·dx/dz; после похожего расчёта подставляется фактическое среднее. "
                                              + "После завершения счёта точное оставшееся время показывается под полосой прогресса."
                            }

                            DParam {
                                id: xMaxParam
                                title: "Дальность, м"
                                hint: "Длина трассы вдоль X: расчёт идёт шагами от 0 до этого значения."
                                from: 1
                                to: 100000
                                stepSize: 10
                                decimals: 1
                                enabled: !backend.running
                                onValueModified: p.xMax = value
                            }

                            DParam {
                                id: dxParam
                                title: "Шаг по X, м"
                                hint: "Шаг марша по дальности. Обычно λ/10…λ/4: меньше шаг — точнее результат, но дольше расчёт. У пресета «Черновик» авто-сетка намеренно берёт крупный шаг 2λ — только для быстрой прикидки картины.\n\nКрутой рельеф вдоль трассы (например, поперечный гребень: «Гребень под углом» с углом около 90°) при крупном шаге делает матрицу шага сильно несимметричной, и итерации по ней расходятся — поле на карте росло бы вместо тени. Такой шаг решатель дробит на месте (до 1/8 номинального) и продолжает марш; в сведениях о расчёте видно, до какого шага дробили. Всю трассу он пересчитывает заново только если и дробление не помогло.\n\nСрезы при этом считаются ровно на заданных дальностях: поле на срезе интерполируется между шагами, поэтому шаг не обязан делить дальность нацело."
                                from: 0.01
                                to: 100
                                stepSize: 0.1
                                decimals: 3
                                enabled: !backend.running && !autoGrid.checked
                                onValueModified: p.dx = value
                            }

                            DParam {
                                id: spanYParam
                                title: "Целевая ширина по Y, м"
                                hint: "Полная ширина расчётной области по Y, включая поглощающий слой PML. Число отсчётов Ny подбирается автоматически из допустимых размеров 2^k · 3^l (l ≤ 3), чтобы фактическая ширина была не меньше целевой. Разрешение задаёт шаг dy."
                                from: 1
                                to: 20000
                                stepSize: 1
                                decimals: 2
                                enabled: !backend.running
                                onValueModified: {
                                    p.targetSpanY = value
                                    window.applyAutoGrid()
                                }
                            }

                            DParam {
                                id: heightZParam
                                title: "Целевая высота по Z, м"
                                hint: "Полная высота расчётной области по Z′ над рельефом, включая верхний PML. Число отсчётов Nz подбирается автоматически, чтобы фактическая высота была не меньше целевой. Разрешение задаёт шаг dz."
                                from: 1
                                to: 20000
                                stepSize: 1
                                decimals: 2
                                enabled: !backend.running
                                onValueModified: {
                                    p.targetHeightZ = value
                                    window.applyAutoGrid()
                                }
                            }

                            DParam {
                                id: dyParam
                                title: "Шаг dy, м"
                                hint: "Разрешение по Y. Ny — ближайший допустимый размер 2^k · 3^l не меньше «целевая ширина / dy», поэтому фактическая ширина получается не меньше целевой."
                                from: 0.005
                                to: 10
                                stepSize: 0.01
                                decimals: 3
                                enabled: !backend.running && !autoGrid.checked
                                onValueModified: p.dy = value
                            }

                            DParam {
                                id: dzParam
                                title: "Шаг dz, м"
                                hint: "Разрешение по высоте Z′. Nz — ближайший допустимый размер 2^k · 3^l не меньше «целевая высота / dz», поэтому фактическая высота получается не меньше целевой."
                                from: 0.005
                                to: 10
                                stepSize: 0.01
                                decimals: 3
                                enabled: !backend.running && !autoGrid.checked
                                onValueModified: p.dz = value
                            }

                            Label {
                                text: p.grid.summary
                                color: "#8f97a3"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                                Layout.fillWidth: true
                            }

                            Label {
                                text: p.grid.memoryNote
                                color: "#6f7783"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                                Layout.fillWidth: true
                            }

                            Label {
                                visible: p.grid.warning.length > 0
                                text: p.grid.warning
                                color: "#e0a04a"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                                Layout.fillWidth: true
                            }

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                HoverHandler {
                                    id: slicesHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }

                                ToolTip.visible: slicesHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Список дальностей X через запятую, для которых сохраняются 2D-карты поля.\nЭти же срезы доступны в выпадающем списке под картой.\nДиапазон можно задать в квадратных скобках: [начало, конец, шаг], например [90, 95, 0.5] — это срезы 90, 90.5, …, 95. Диапазоны и отдельные значения можно смешивать: 45, [70, 75, 0.5], 90.\nЕсли поле пустое, сохраняется один срез на максимальной дальности (xMax).\nЗначения больше xMax пропускаются — под полем появится предупреждение.\n\nСрез считается ровно на указанной дальности: шаг по X не обязан делить её нацело — поле на срезе интерполируется между двумя соседними шагами марша."

                                Label {
                                    text: "Дальности срезов, м"
                                    color: slicesHover.hovered ? "#e6e8ec" : "#c9ced6"
                                    font.pixelSize: 12
                                    Layout.fillWidth: true
                                }

                                TextField {
                                    id: slicesField
                                    Layout.preferredWidth: 164
                                    font.pixelSize: 12
                                    text: p.slices
                                    placeholderText: "пусто — срез на xMax"
                                    enabled: !backend.running
                                    onEditingFinished: p.slices = text
                                }
                            }

                            Label {
                                Layout.fillWidth: true
                                Layout.preferredWidth: 0
                                // Пересчитывается при изменении p.slices или
                                // p.xMax: значения за концом трассы решатель
                                // пропустит, и об этом надо сказать до запуска.
                                property var slicesCheck: backend.checkSlices(
                                    p.slices, p.xMax, p.grid.ny, p.grid.nz)
                                visible: text.length > 0
                                text: slicesCheck.warning || ""
                                color: "#ffb74d"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                            }

                            CParam {
                                id: modeCombo
                                title: "Величина на срезе"
                                hint: "Что показывать на 2D-карте:\n«Множитель F» — отношение поля к свободному в той же точке, дБ (propagation factor, как в AREPS); удобен для теней и зон покрытия;\n«Поле» — 20·lg|u|, 0 дБ — пик апертуры в плоскости источника (x = x0). Это не дБм и не изотропный излучатель: с дальностью уровень убывает из-за расходимости пучка, поэтому между разными дальностями абсолютные значения сравнивайте с оговоркой;\n«Потери» — потери свободного пространства 20·lg(4πx/λ) плюс ослабление поля относительно максимума свободного поля той же ДН на срезе. В свободном поле на оси луча это просто потери свободного пространства; в нулях ДН нет деления на почти нуль, поэтому карта без искусственных выбросов. У самой антенны (x меньше зоны Френеля) значения условны."
                                model: displayModeTitles
                                currentIndex: displayModeKeys.indexOf(p.mode)
                                onActivated: (index) => {
                                    p.mode = displayModeKeys[index]
                                    backend.setDisplayMode(p.mode)
                                }
                            }

                            // Список и кнопки под картой меняют один и тот же
                            // p.mode. После ручного выбора currentIndex списка
                            // перестаёт следовать за p.mode, поэтому
                            // синхронизируем его явно: иначе переключение
                            // кнопкой оставляло бы в разделе старую величину.
                            Connections {
                                target: p
                                function onModeChanged() {
                                    const i = displayModeKeys.indexOf(p.mode)
                                    if (i >= 0 && modeCombo.currentIndex !== i)
                                        modeCombo.currentIndex = i
                                }
                            }
                        }

                        Section {
                            id: terrainSection
                            title: "Рельеф"
                            // Рельеф можно рассматривать в 3D и во время
                            // расчёта. Кнопка окна остаётся активной, а сами
                            // параметры отключаются отдельно — правка на
                            // ходу изменила бы рельеф под уже идущим маршем.
                            interactiveWhileRunning: true

                            TerrainParams {
                                Layout.fillWidth: true
                                root: window
                                params: p
                                enabled: !backend.running
                            }

                            Button {
                                Layout.fillWidth: true
                                implicitHeight: 34
                                font.pixelSize: 12
                                text: backend.running ? "Поверхность в 3D… (расчёт идёт)"
                                                      : "Поверхность в 3D…"
                                onClicked: terrainWindow.show()
                            }
                        }

                        Section {
                            id: atmosphereSection
                            title: "Атмосфера"

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                HoverHandler {
                                    id: refractionHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }

                                ToolTip.visible: refractionHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Учёт кривизны Земли и нормальной рефракции атмосферы через модифицированный индекс преломления m(z′) = 1 + (M₀ + z′/R_eff·10⁶)·10⁻⁶.\n\nБез рефракции (по умолчанию) поверхность считается плоской. «Стандартная рефракция» — эффективный радиус R_eff = 4/3 R⊕ ≈ 8 495 км: в системе координат с плоской землёй луч уходит вверх на x²/(2R_eff) — земля «провисает» под ним, радиогоризонт отодвигается.\n\nНа коротких трассах (сотни метров) поправка ничтожна: подъём луча при 180 м — около 2 мм. Она становится заметной на километрах — там же, где важен радиогоризонт."

                                CheckBox {
                                    id: earthRefractionBox
                                    text: "Стандартная рефракция"
                                    checked: p.earthRefraction
                                    onToggled: p.earthRefraction = checked
                                }
                            }

                            DParam {
                                id: earthFactorParam
                                visible: p.earthRefraction
                                richTitle: true
                                title: "<i>R</i><sub>эфф</sub> / <i>R</i><sub>⊕</sub>"
                                hint: "Отношение эффективного радиуса Земли к среднему радиусу R⊕ = 6371 км.\n4/3 ≈ 1.333 — стандартная атмосфера (нормальная рефракция); 1 — кривизна без рефракции; меньше 1 — подрефракция (луч сильнее прижат к земле); больше 4/3 — сверхрефракция.\n\nВходит в уравнение как член i·k0·z′/R_eff: наклон фазы поля по высоте, то есть искривление луча вниз с радиусом R_eff. Наклон профиля M задаёт именно R_eff: dM/dz′ = 10⁶/R_eff M-ед./км."
                                from: 0.5
                                to: 4.0
                                stepSize: 0.01
                                decimals: 3
                                onValueModified: p.earthRadiusFactor = value
                            }

                            DParam {
                                id: earthM0Param
                                visible: p.earthRefraction
                                richTitle: true
                                title: "<i>M</i><sub>0</sub>, M-ед."
                                hint: "Модифицированная рефракция на нулевой высоте: M₀ = (m(0) − 1)·10⁶, M-единицы. Профиль задаётся как M(z′) = M₀ + z′/R_eff·10⁶: M₀ — уровень M у поверхности, а наклон dM/dz′ = 10⁶/R_eff задаёт эффективный радиус.\n\nСтандартная атмосфера у моря: M₀ ≈ 315 (300…340); для сухого воздуха и высокогорья меньше.\n\nПостоянная часть M₀ входит в уравнение как общий фазовый набег по дальности, поэтому карту ослабления она не меняет: поле определяется наклоном профиля dM/dz′."
                                from: 0
                                to: 500
                                stepSize: 1
                                decimals: 0
                                onValueModified: p.earthM0 = value
                            }

                            Label {
                                visible: p.earthRefraction
                                textFormat: Text.RichText
                                text: "<i>M</i>(<i>z</i>′) = <i>M</i><sub>0</sub> + <i>z</i>′<i>/R</i><sub>эфф</sub>·10<sup>6</sup>, M-ед.;"
                                      + " <i>M</i><sub>0</sub> = " + p.earthM0.toFixed(0)
                                      + ", <i>R</i><sub>эфф</sub> = "
                                      + p.earthRadiusFactor.toFixed(2) + " <i>R</i><sub>⊕</sub> = "
                                      + (p.earthRadiusFactor * 6371).toFixed(0) + " км,"
                                      + " d<i>M</i>/d<i>z</i>′ = "
                                      + (1.0e6 / (p.earthRadiusFactor * 6371)).toFixed(0)
                                      + " M-ед./км"
                                color: "#8f97a3"
                                font.pixelSize: 12
                                wrapMode: Text.WordWrap
                                Layout.fillWidth: true
                            }

                            Label {
                                visible: p.earthRefraction
                                text: "Радиогоризонт антенны " + p.antennaHeight.toFixed(1) + " м: ≈ "
                                      + window.radioHorizonKm(p.antennaHeight, p.earthRadiusFactor).toFixed(1) + " км.\n"
                                      + "Подъём луча над поверхностью на дальности " + p.xMax.toFixed(0) + " м: ≈ "
                                      + window.refractionDropText(p.xMax, p.earthRadiusFactor) + "."
                                color: "#8f97a3"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                                Layout.fillWidth: true
                            }
                        }

                        Section {
                            id: soilSection
                            title: "Почва и PML"

                            DParam {
                                id: epsParam
                                richTitle: true
                                title: "<i>ε</i><sub>r</sub> почвы"
                                hint: "Относительная диэлектрическая проницаемость почвы. Вместе с проводимостью задаёт коэффициент отражения в граничном условии Леонтовича."
                                from: 1.01
                                to: 100
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.epsR = value
                            }

                            DParam {
                                id: sigmaParam
                                title: "Проводимость, См/м"
                                hint: "Удельная проводимость почвы. Ориентиры: 0.001 — сухая, 0.01 — влажная, 0.1 — сырая."
                                from: 0
                                to: 10
                                stepSize: 0.001
                                decimals: 4
                                onValueModified: p.groundSigma = value
                            }

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                HoverHandler {
                                    id: autoPmlHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }

                                ToolTip.visible: autoPmlHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Автонастройка PML: ширина, сила и угловой слой подбираются под частоту, ширину луча и рельеф. Целевое ослабление — 60 дБ на расчётном угле."

                                CheckBox {
                                    id: autoPmlBox
                                    text: "Авто"
                                    checked: p.autoPml
                                    onToggled: p.autoPml = checked
                                }
                            }

                            Label {
                                Layout.fillWidth: true
                                visible: p.autoPml && backend.pmlUsedText.length > 0
                                text: backend.pmlUsedText
                                wrapMode: Text.Wrap
                                font.pixelSize: 11
                                color: "#9aa4b2"
                            }

                            IParam {
                                id: pmlWidthParam
                                title: "Ширина PML, узлов"
                                hint: "PML — perfectly matched layer: комплексное растяжение координат у границ сетки, гасит отражения без скалярного «спонжа».\nПоглощение зависит от физической толщины слоя, а не от числа узлов: на мелкой сетке узлов нужно больше. Автонастройка подбирает ширину сама; вручную диапазон 0…48, ориентир — 10–15 % размера сетки."
                                enabled: !p.autoPml
                                from: 0
                                to: 48
                                stepSize: 1
                                onValueModified: p.pmlWidth = value
                            }

                            DParam {
                                id: pmlStrengthParam
                                title: "Сила PML"
                                hint: "Максимальная мнимая часть комплексного растяжения координаты в слое (безразмерная).\nПолезно примерно до 3: дальше Im(1/s) = a/(1+a²) падает, и слой поглощает хуже. Автонастройка берёт 3."
                                enabled: !p.autoPml
                                from: 0.5
                                to: 30
                                stepSize: 0.5
                                decimals: 1
                                onValueModified: p.pmlStrength = value
                            }
                        }

                        Section {
                            id: objectSection
                            title: "Объекты"
                            warning: window.objectAdviceNote

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                Label {
                                    text: "Объект:"
                                    color: "#c7ced8"
                                    font.pixelSize: 11
                                    Layout.alignment: Qt.AlignVCenter
                                }

                                WheelComboBox {
                                    id: objectSelector
                                    Layout.fillWidth: true
                                    Layout.minimumWidth: 180
                                    font.pixelSize: 12
                                    model: (p.objects || []).map(function(o, i) {
                                        return "Объект " + (i + 1)
                                               + (o && o.enabled === false ? " (выкл.)" : "")
                                    })
                                    currentIndex: Math.min(window.activeObjectIndex,
                                                           Math.max(0, p.objects.length - 1))
                                    // В аккордеоне обычное колесо листает
                                    // панель; значение меняется с Ctrl.
                                    wheelModifier: Qt.ControlModifier
                                    onActivated: (index) => window.loadObjectAt(index)
                                }
                            }

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                Item { Layout.fillWidth: true }

                                Button {
                                    text: "Добавить"
                                    onClicked: window.addObject()
                                }

                                Button {
                                    text: "Удалить"
                                    enabled: p.objects.length > 1
                                    onClicked: window.removeActiveObject()
                                }
                            }

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                HoverHandler {
                                    id: objectEnabledHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }

                                ToolTip.visible: objectEnabledHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Учитывать выбранный объект из списка при расчёте поля и в 3D-предпросмотре.\n\nСнятая галка временно исключает объект без удаления его параметров — удобно для быстрого сравнения поля с препятствием и без него.\n\nОбъект задаётся как объёмное включение с εr и σ (член k₀²(n² − 1)·u) либо как непрозрачная маска (u = 0). Размеры объекта должны быть заметно больше длины волны, а внутри диэлектрика сетка должна разрешать λ/n."

                                CheckBox {
                                    id: objectEnabledBox
                                    text: "Учитывать объект"
                                    checked: p.objectEnabled
                                    onToggled: p.objectEnabled = checked
                                }
                            }

                            CParam {
                                id: objectShapeCombo
                                enabled: p.objectEnabled
                                title: "Форма"
                                hint: "Форма объекта: параллелепипед (здание) с размерами вдоль собственных осей, сфера заданного радиуса, арочный тоннель — полая оболочка с прямыми стенками и эллиптическим сводом, — МКД «свечка»: полый многоэтажный дом с автоматическими окнами и перекрытиями, — или пирамида с прямоугольным основанием (как одноимённый рельеф «Пирамида», с усечением вершины и скруглением кромок).\nБез фундамента объект привязан к рельефу в точке своего центра: при подъёме рельефа он поднимается вместе с ним. Для параллелепипеда, тоннеля и МКД можно включить «Фундамент по рельефу»."
                                model: ["Параллелепипед (здание)", "Сфера", "Тоннель", "МКД свечка",
                                        "Пирамида"]
                                currentIndex: p.objectShape === "sphere" ? 1
                                              : (p.objectShape === "tunnel" ? 2
                                              : (p.objectShape === "tower" ? 3
                                              : (p.objectShape === "pyramid" ? 4 : 0)))
                                onActivated: (index) => p.objectShape =
                                    index === 1 ? "sphere"
                                    : (index === 2 ? "tunnel"
                                    : (index === 3 ? "tower"
                                    : (index === 4 ? "pyramid" : "box")))
                            }

                            CParam {
                                id: objectReflectionPassesCombo
                                enabled: p.objectEnabled
                                title: "Отражения объекта " + (window.activeObjectIndex + 1)
                                       + " (проходы):"
                                hint: "Настройка относится только к выбранному объекту списка: количество проходов у каждого объекта своё и сохраняется независимо. Если включено несколько объектов, расчёт выполняется за максимальное число проходов среди них, а каждый объект добавляет отражённый источник только в те проходы, которые разрешены его собственным значением.\n\nАвто — чередующиеся проходы (прямой, обратный, снова прямой и т. д.) до сходимости: расчёт останавливается, когда источники следующего прохода становятся слабее 2% от первого отражения, но не более чем после 8 проходов. Для диэлектрика это автоматически продолжает циклы внутренних отражений (Фабри–Перо), а для одиночного непрозрачного объекта останавливается после двух проходов.\n\n1 проход — только прямой (без отражений).\n2 прохода — прямой и обратный: внешнее отражение от передней грани и для диэлектрика внутреннее отражение от задней грани; волна в отражённом проходе распространяется через диэлектрик с фазой и поглощением.\n3 прохода — прямой, обратный и снова прямой: для диэлектрика учитывается повторное внутреннее отражение от передней грани (первый цикл Фабри–Перо), для непрозрачных и пар объектов — внешнее переотражение от граней, обращённых навстречу обратной волне.\n\nДополнительные проходы идут по базовой сетке; внутри диэлектрика учитывается стоимость шага через среду. Оценка времени растёт примерно ×1.5 для двух проходов, ×2 для трёх, а для авто показана верхняя оценка до 8 проходов."
                                model: [
                                    "Авто (до 8 проходов)",
                                    "1 проход (без отражения)",
                                    "2 прохода (однократное)",
                                    "3 прохода (двукратное)"
                                ]
                                currentIndex: Math.max(0, Math.min(3, p.objectReflectionPasses))
                                onActivated: (index) => p.objectReflectionPasses = index
                            }

                            Label {
                                Layout.fillWidth: true
                                Layout.preferredWidth: 0
                                visible: p.objects.length > 1
                                text: "Проходы задаются отдельно для каждого объекта; сейчас выбран объект "
                                      + (window.activeObjectIndex + 1) + " из " + p.objects.length + "."
                                color: "#9aa4b2"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                            }

                            Label {
                                Layout.fillWidth: true
                                Layout.preferredWidth: 0
                                visible: p.objectEnabled && p.objectReflectionPasses !== 1
                                text: "Оценка времени расчёта: "
                                      + (p.objectReflectionPasses === 0 ? "до ×" : "×")
                                      + (Math.abs(window.objectReflectionTimeMultiplier
                                                 - Math.round(window.objectReflectionTimeMultiplier)) < 0.001
                                         ? Math.round(window.objectReflectionTimeMultiplier)
                                         : window.objectReflectionTimeMultiplier.toFixed(1))
                                      + (p.objectReflectionPasses === 0
                                         ? " (авто: до 8 проходов, остановка при норме источников < 2% от первого отражения)"
                                         : (p.objectReflectionPasses === 2
                                            ? " (прямой + обратный)"
                                            : " (прямой + обратный + прямой; у одиночного диэлектрика — внутреннее отражение, у непрозрачного проход 3 часто пропускается)"))
                                color: "#ffb74d"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                            }

                            DParam {
                                id: objectCenterXParam
                                enabled: p.objectEnabled
                                title: "Центр X, м"
                                hint: "Положение центра объекта в плане вдоль трассы, м (от начала трассы)."
                                from: -100000
                                to: 100000
                                stepSize: 1
                                decimals: 1
                                onValueModified: p.objectCenterX = value
                            }

                            DParam {
                                id: objectCenterYParam
                                enabled: p.objectEnabled
                                title: "Центр Y, м"
                                hint: "Положение центра объекта в плане поперёк трассы, м (0 — ось трассы)."
                                from: -1000
                                to: 1000
                                stepSize: 0.5
                                decimals: 1
                                onValueModified: p.objectCenterY = value
                            }

                            DParam {
                                id: objectBaseZParam
                                enabled: p.objectEnabled
                                richTitle: true
                                title: "Низ над рельефом, м"
                                hint: "Высота нижней точки объекта над рельефом, м.\nБез фундамента — над рельефом в точке центра (0 — касание в центре).\nС фундаментом по рельефу — зазор низа объекта над местной землёй в каждой точке (0 — объект стоит на земле)."
                                from: 0
                                to: 5000
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.objectBaseZ = value
                            }

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8
                                visible: p.objectEnabled &&
                                         (p.objectShape === "box" || p.objectShape === "tunnel" ||
                                          p.objectShape === "tower")

                                HoverHandler {
                                    id: objectFoundationHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }

                                ToolTip.visible: objectFoundationHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Фундамент по рельефу: низ объекта в каждой точке следует местной земле (z = h(x,y) + «Низ над рельефом»), а верх остаётся горизонтальным на отметке «Низ над рельефом» + высота объекта над рельефом в центре.\n\nУ параллелепипеда местной земле следует нижняя грань, у тоннеля до рельефа наращиваются или укорачиваются вертикальные стены, а форма и толщина арочного свода остаются постоянными. У МКД «свечка» низ стен следует местной земле, а плиты, окна и горизонтальный верх остаются на своих отметках. На склоне объект не висит над впадиной и не уходит в грунт: с наветренной стороны он получает заглублённый фундамент, с подветренной — укорачивается. Если рельеф поднимается выше верха, объект в этом месте отсутствует."

                                CheckBox {
                                    id: objectFoundationBox
                                    text: "Фундамент по рельефу"
                                    checked: p.objectFoundation
                                    onToggled: p.objectFoundation = checked
                                }
                            }

                            DParam {
                                id: objectSizeXParam
                                visible: p.objectEnabled &&
                                         (p.objectShape === "box" || p.objectShape === "tower" ||
                                          p.objectShape === "pyramid")
                                title: p.objectShape === "pyramid" ? "Основание X, м" : "Размер X, м"
                                hint: "Полный размер основания вдоль собственной оси X, м (до поворота на угол Yaw)."
                                from: 0.1
                                to: 5000
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.objectSizeX = value
                            }

                            DParam {
                                id: objectSizeYParam
                                visible: p.objectEnabled &&
                                         (p.objectShape === "box" || p.objectShape === "tower" ||
                                          p.objectShape === "pyramid")
                                title: p.objectShape === "pyramid" ? "Основание Y, м" : "Размер Y, м"
                                hint: "Полный размер основания вдоль собственной оси Y, м (до поворота на угол Yaw)."
                                from: 0.1
                                to: 5000
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.objectSizeY = value
                            }

                            DParam {
                                id: objectSizeZParam
                                visible: p.objectEnabled &&
                                         (p.objectShape === "box" || p.objectShape === "pyramid")
                                title: p.objectShape === "pyramid" ? "Высота пирамиды, м"
                                                                   : "Высота Z, м"
                                hint: p.objectShape === "pyramid"
                                      ? "Высота пирамиды от основания до вершины (плоской площади), м."
                                      : "Полный вертикальный размер параллелепипеда (высота здания), м."
                                from: 0.1
                                to: 5000
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.objectSizeZ = value
                            }

                            DParam {
                                id: objectYawParam
                                visible: p.objectEnabled &&
                                         (p.objectShape === "box" || p.objectShape === "tunnel" ||
                                          p.objectShape === "tower" || p.objectShape === "pyramid")
                                title: "Поворот, °"
                                hint: "Поворот объекта вокруг вертикальной оси, °.\n0 — оси совпадают с осями X и Y трассы; у тоннеля длина направлена вдоль собственной оси X."
                                from: -180
                                to: 180
                                stepSize: 1
                                decimals: 1
                                onValueModified: p.objectYawDeg = value
                            }

                            DParam {
                                id: objectRadiusParam
                                visible: p.objectEnabled && p.objectShape === "sphere"
                                title: "Радиус, м"
                                hint: "Радиус сферы, м."
                                from: 0.1
                                to: 2500
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.objectRadius = value
                            }

                            DParam {
                                id: objectPyramidTruncationParam
                                visible: p.objectEnabled && p.objectShape === "pyramid"
                                title: "Усечение вершины, %"
                                hint: "Плоская вершина пирамиды в процентах от полуразмеров основания: 0 — острая пирамида, 50 — площадка вдвое меньше основания, до 95 — почти усечённая. Высота площадки равна «Высоте пирамиды», наклон граней растёт как H / (b·(1 − t))."
                                from: 0
                                to: 95
                                stepSize: 1
                                decimals: 1
                                onValueModified: p.objectPyramidTruncation = value
                            }

                            DParam {
                                id: objectRoundRadiusParam
                                visible: p.objectEnabled && p.objectShape === "pyramid"
                                title: "Скругление кромок, м"
                                hint: "Радиус C¹-гладкого скругления кромок пирамиды (вершины, рёбер и подошвы), м: 0 — геометрия с изломами наклона. Скругление не усекает фигуру, а заменяет изломы плавными переходами — как у одноимённого рельефа «Пирамида»."
                                from: 0
                                to: 1000
                                stepSize: 0.1
                                decimals: 2
                                onValueModified: p.objectRoundRadius = value
                            }

                            DParam {
                                id: objectTunnelLengthParam
                                visible: p.objectEnabled && p.objectShape === "tunnel"
                                title: "Длина тоннеля, м"
                                hint: "Длина тоннеля вдоль его продольной оси (собственной X), м."
                                from: 0.1
                                to: 5000
                                stepSize: 1
                                decimals: 2
                                onValueModified: p.objectTunnelLength = value
                            }

                            DParam {
                                id: objectArchWidthParam
                                visible: p.objectEnabled && p.objectShape === "tunnel"
                                title: "Ширина арки, м"
                                hint: "Ширина внутреннего арочного просвета тоннеля (между внутренними гранями стен), м."
                                from: 0.1
                                to: 5000
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.objectArchWidth = value
                            }

                            DParam {
                                id: objectArchHeightParam
                                visible: p.objectEnabled && p.objectShape === "tunnel"
                                title: "Высота арки, м"
                                hint: "Высота эллиптической арочной части от пят (верха прямых стенок) до свода, м.\nНе больше полной высоты тоннеля."
                                from: 0.05
                                to: 5000
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.objectArchHeight = value
                            }

                            DParam {
                                id: objectTunnelHeightParam
                                visible: p.objectEnabled && p.objectShape === "tunnel"
                                title: "Высота тоннеля, м"
                                hint: "Полная высота внутреннего просвета тоннеля от низа до свода арки, м."
                                from: 0.1
                                to: 5000
                                stepSize: 0.5
                                decimals: 2
                                onValueModified: p.objectTunnelHeight = value
                            }

                            DParam {
                                id: objectWallThicknessParam
                                visible: p.objectEnabled &&
                                         (p.objectShape === "tunnel" || p.objectShape === "tower")
                                title: p.objectShape === "tower"
                                       ? "Толщина стен и перекрытий, м" : "Толщина стен, м"
                                hint: p.objectShape === "tower"
                                      ? "Толщина наружных стен, полов, потолков и кровли МКД, м. Полы и потолки имеют ту же толщину, что и стены."
                                      : "Толщина оболочки тоннеля (стен и арочного свода), м."
                                from: 0.01
                                to: 1000
                                stepSize: 0.1
                                decimals: 2
                                onValueModified: p.objectWallThickness = value
                            }

                            IParam {
                                id: objectFloorsParam
                                visible: p.objectEnabled && p.objectShape === "tower"
                                title: "Этажность"
                                hint: "Число этажей МКД. Полная высота считается автоматически: этажность · высота потолка + (этажность + 1) · толщина стен/перекрытий."
                                from: 1
                                to: 1000
                                stepSize: 1
                                onValueModified: p.objectFloors = value
                            }

                            DParam {
                                id: objectCeilingHeightParam
                                visible: p.objectEnabled && p.objectShape === "tower"
                                title: "Высота потолка, м"
                                hint: "Чистая высота этажа от пола до потолка, м. Полы, потолки и кровля добавляются той же толщиной, что и стены."
                                from: 0.5
                                to: 1000
                                stepSize: 0.1
                                decimals: 2
                                onValueModified: p.objectCeilingHeight = value
                            }

                            CParam {
                                id: objectGlazingCombo
                                enabled: p.objectEnabled && p.objectShape === "tower"
                                visible: p.objectEnabled && p.objectShape === "tower"
                                title: "Остекление"
                                hint: "Тип окон МКД. Стекло считается эквивалентным слоем по толщине стены: одинарное — одна пластина, двойное — две пластины и воздушный зазор. Типовое стекло εr = 6.5; двойное даёт немного большее влияние, чем одинарное."
                                model: ["Без остекления", "Одинарное стекло", "Двойное стекло"]
                                currentIndex: p.objectGlazing === "none" ? 0
                                             : (p.objectGlazing === "single" ? 1 : 2)
                                onActivated: (index) => p.objectGlazing =
                                    index === 0 ? "none" : (index === 1 ? "single" : "double")
                            }

                            IParam {
                                id: objectWindowWallsParam
                                enabled: p.objectEnabled && p.objectShape === "tower"
                                         && p.objectGlazing !== "none"
                                visible: p.objectEnabled && p.objectShape === "tower"
                                title: "Стен с окнами"
                                hint: "Число наружных стен МКД с окнами: 0–4. Порядок в собственных осях здания: 1 — −X (передняя, к источнику), 2 — +X (задняя), 3 — −Y (левая), 4 — +Y (правая). Поворот здания поворачивает и окна. Окна раскладываются автоматически по этажам: типовое окно 1,5 × 1,5 м, подоконник 0,9 м, шаг 0,6 м."
                                from: 0
                                to: 4
                                stepSize: 1
                                onValueModified: p.objectWindowWalls = value
                            }

                            Label {
                                Layout.fillWidth: true
                                Layout.preferredWidth: 0
                                visible: p.objectEnabled && p.objectShape === "tower"
                                text: "Высота здания: "
                                      + (p.objectFloors * p.objectCeilingHeight
                                         + (p.objectFloors + 1) * p.objectWallThickness).toFixed(2)
                                      + " м"
                                color: "#9aa3af"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                            }

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8
                                visible: p.objectEnabled

                                HoverHandler {
                                    id: objectOpaqueHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }

                                ToolTip.visible: objectOpaqueHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Непрозрачный объект: поле внутри принудительно равно нулю (идеальная тень, идеально проводящее препятствие).\n\nεr и σ непрозрачного объекта не используются: он полностью вытесняет поле."

                                CheckBox {
                                    id: objectOpaqueBox
                                    text: "Непрозрачный (u = 0)"
                                    checked: p.objectOpaque
                                    onToggled: p.objectOpaque = checked
                                }
                            }

                            DParam {
                                id: objectEpsRParam
                                visible: p.objectEnabled && !p.objectOpaque
                                richTitle: true
                                title: "<i>ε</i><sub>r</sub> объекта"
                                hint: "Относительная диэлектрическая проницаемость материала объекта.\nУ МКД «свечка» это материал стен, полов, потолков и кровли; окна считаются отдельным эквивалентным стеклянным слоем.\nВместе с проводимостью задаёт ε = εr + i·σ/(ω·ε₀) и n = √ε.\nОриентиры: кирпич и бетон 4–6, стекло 6–8, вода 80."
                                from: 1.01
                                to: 100
                                stepSize: 0.1
                                decimals: 2
                                onValueModified: p.objectEpsR = value
                            }

                            DParam {
                                id: objectSigmaParam
                                visible: p.objectEnabled && !p.objectOpaque
                                title: "Проводимость объекта, См/м"
                                hint: "Удельная проводимость материала объекта, См/м.\n0 — диэлектрик без потерь. Ориентиры: сухой бетон 0.001–0.01, влажный бетон 0.01–0.1, металл ≫ 1000."
                                from: 0
                                to: 100000
                                stepSize: 0.001
                                decimals: 4
                                onValueModified: p.objectSigma = value
                            }

                            Label {
                                Layout.fillWidth: true
                                Layout.preferredWidth: 0
                                visible: window.objectAdviceNote.length > 0
                                text: window.objectAdviceNote
                                color: "#ffb74d"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                            }

                            Label {
                                Layout.fillWidth: true
                                Layout.preferredWidth: 0
                                visible: window.objectAdviceInfo.length > 0
                                text: window.objectAdviceInfo
                                color: "#90a4ae"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                            }
                        }

                        Section {
                            id: solverSection
                            title: "Решатель"
                            // Подсказка относится к флажкам и PML этого
                            // раздела: пока она не пуста, настройки считаются
                            // неоптимальными, и заголовок об этом напоминает.
                            warning: window.adviceNote
                            // Число потоков можно менять на ходу: остальные
                            // параметры шага и переключатели отключаются сами.
                            interactiveWhileRunning: true

                            DParam {
                                id: sorOmegaParam
                                title: "Релаксация SOR"
                                enabled: !backend.running
                                hint: "SOR — successive over-relaxation, метод последовательной верхней релаксации (итерационный решатель СЛАУ).\nПараметр ω: 1.0 — метод Зейделя, больше 1 — ускорение сходимости, меньше 1 — демпфирование.\nС параллельным (красно-чёрным) порядком обхода оптимум смещается вверх: на типовой задаче ω = 1.4 даёт примерно вдвое меньше итераций, чем 1.0. Приближаться к 2 не стоит — возможна расходимость."
                                from: 0.5
                                to: 1.9
                                stepSize: 0.05
                                decimals: 2
                                onValueModified: p.sorOmega = value
                            }

                            IParam {
                                id: sorMaxIterParam
                                title: "Итераций SOR"
                                enabled: !backend.running
                                hint: "Максимальное число итераций SOR (successive over-relaxation, метод последовательной верхней релаксации) на каждом шаге по дальности."
                                from: 1
                                to: 500
                                stepSize: 5
                                onValueModified: p.sorMaxIter = value
                            }

                            DParam {
                                id: sorTolParam
                                title: "Допуск SOR"
                                enabled: !backend.running
                                hint: "Порог невязки SOR (successive over-relaxation), при котором итерации на шаге прекращаются досрочно."
                                from: 0.0000001
                                to: 0.01
                                stepSize: 0.000001
                                decimals: 7
                                onValueModified: p.sorTol = value
                            }

                            IParam {
                                id: threadsParam
                                title: "Потоков (0 — авто)"
                                hint: "Сколько потоков использовать в решателе.\n0 — автоматически: на гибридных процессорах (быстрые ядра + энергоэффективные) — только быстрые ядра, потоки решателя привязываются к ним; иначе все логические ядра, доступные OpenMP, минус резерв для интерфейса и системы (восьмая часть, но не меньше одного).\n1 — последовательный расчёт (прежний порядок обхода строк).\nПри нескольких потоках строки/столбцы считаются красно-чёрными полупроходами; результат от числа потоков не зависит.\nЧисло потоков можно менять во время расчёта и на паузе: новое значение применяется к ближайшей итерации SOR (на паузе — сразу после продолжения), перезапуск не нужен."
                                from: 0
                                to: 64
                                stepSize: 1
                                onValueModified: {
                                    p.threads = value
                                    // Решатель получает значение через
                                    // атомарную переменную и подхватит его на
                                    // следующей итерации.
                                    if (backend.running)
                                        backend.setLiveThreads(value)
                                }
                            }

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                HoverHandler {
                                    id: liveMapHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }

                                ToolTip.visible: liveMapHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Показывать карту поля по ходу расчёта.\n\nКаждый кадр — это срез поля и обратное БПФ опорного поля (свободного пространства), на сетке 512² это около четверти времени расчёта. Опорное поле считается всегда, поэтому величину на карте (F / Поле / Потери) и ось высоты можно менять прямо во время счёта и на паузе. Если анимация не нужна, выключите — расчёт будет быстрее, а готовые срезы появятся в конце."

                                CheckBox {
                                    id: liveMapBox
                                    text: "Анимация расчёта"
                                    enabled: !backend.running
                                    checked: p.liveMap
                                    onToggled: p.liveMap = checked
                                }
                            }

                            RowLayout {
                                Layout.fillWidth: true
                                spacing: 8

                                HoverHandler {
                                    id: wideAngleHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }

                                ToolTip.visible: wideAngleHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Широкоугольная коррекция (split-step).\n\nОбычное параболическое уравнение описывает углы примерно до 10–15°: луч 30° без коррекции уходит вниз на несколько метров и теряет амплитуду. С коррекцией после каждого шага в поперечном спектре добавляется недостающая фаза точного распространения, и диапазон расширяется примерно до 45°.\n\nСтоимость — два БПФ на шаг (единицы процентов времени на типовой сетке). Шаг и итерации SOR не меняются, поэтому на сходимость не влияет. Множитель F при включённой коррекции считается относительно точного свободного поля."

                                CheckBox {
                                    id: wideAngleBox
                                    text: "Широкоугольная коррекция"
                                    enabled: !backend.running
                                    checked: p.wideAngle
                                    onToggled: p.wideAngle = checked
                                }
                            }

                            // Точный наклон рельефа — не переключатель, а
                            // всегда включённый режим решателя (член наклона
                            // применяется точным сдвигом в спектре), поэтому
                            // галки в разделе нет.

                            // Подсказка по текущим параметрам: что включить и
                            // не слаб ли PML. Пустая строка — всё в порядке,
                            // и место под неё не занимается.
                            Label {
                                Layout.fillWidth: true
                                Layout.preferredWidth: 0
                                visible: window.adviceNote.length > 0
                                text: window.adviceNote
                                color: "#ffb74d"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                            }

                            // Пояснение без действий: нейтральный цвет, без
                            // значка «не оптимально» в заголовке раздела.
                            Label {
                                Layout.fillWidth: true
                                Layout.preferredWidth: 0
                                visible: window.adviceInfo.length > 0
                                text: window.adviceInfo
                                color: "#9aa4b2"
                                font.pixelSize: 11
                                wrapMode: Text.WordWrap
                            }
                        }

                        Item {
                            Layout.preferredHeight: 4
                        }
                    }
                }

                RowLayout {
                    Layout.fillWidth: true
                    spacing: 8

                    Button {
                        Layout.fillWidth: true
                        implicitHeight: 42
                        font.bold: true
                        highlighted: !backend.running
                        text: backend.running ? "⏹  Остановить" : "▶  Рассчитать"
                        onClicked: backend.running ? backend.cancel() : startCalculation()
                    }

                    Button {
                        Layout.fillWidth: true
                        implicitHeight: 42
                        visible: backend.running
                        text: backend.paused ? "▶  Продолжить" : "⏸  Пауза"
                        onClicked: backend.paused ? backend.resume() : backend.pause()
                    }
                }

                ProgressBar {
                    Layout.fillWidth: true
                    from: 0
                    to: 1
                    value: backend.progress
                    visible: backend.running || backend.progress > 0
                }

                Label {
                    Layout.fillWidth: true
                    visible: backend.elapsedText.length > 0
                    text: backend.etaText.length > 0
                          ? backend.elapsedText + " · " + backend.etaText
                          : backend.elapsedText
                    color: "#7f8a99"
                    font.pixelSize: 11
                }

                Label {
                    Layout.fillWidth: true
                    text: backend.status.length > 0 ? backend.status : "Готов к работе"
                    color: "#9aa3af"
                    font.pixelSize: 12
                    elide: Text.ElideRight
                }

                Label {
                    Layout.fillWidth: true
                    Layout.preferredWidth: 0
                    visible: backend.warningText.length > 0
                    text: backend.warningText
                    color: "#ffb74d"
                    font.pixelSize: 11
                    wrapMode: Text.WordWrap
                }

                // Предупреждение по объекту видно и при свёрнутом разделе
                // «Объекты»: иначе о неразрешённой стенке тоннеля или λ/n
                // можно узнать только раскрыв раздел.
                Label {
                    Layout.fillWidth: true
                    Layout.preferredWidth: 0
                    visible: window.objectAdviceNote.length > 0
                    text: window.objectAdviceNote
                    color: "#ffb74d"
                    font.pixelSize: 11
                    wrapMode: Text.WordWrap
                }

                Label {
                    Layout.fillWidth: true
                    Layout.preferredWidth: 0
                    visible: backend.errorText.length > 0
                    text: backend.errorText
                    color: "#ff8a80"
                    font.pixelSize: 12
                    wrapMode: Text.WordWrap
                }
            }
        }

        Rectangle {
            Layout.fillWidth: true
            Layout.fillHeight: true
            color: "#14161a"

            ColumnLayout {
                anchors.fill: parent
                anchors.margins: 12
                spacing: 10

                FieldMapItem {
                    id: fieldMap
                    Layout.fillWidth: true
                    Layout.fillHeight: true
                    slice: backend.sliceData
                    // Вертикальная координата: Z′ (над рельефом) или Z
                    // (абсолютная высота от минимума рельефа).
                    zAbsolute: backend.zAbsolute
                    // Во время счёта правый клик не открывает профили; на
                    // паузе доступен профиль по текущему живому сечению.
                    profileMenuEnabled: window.profileAvailable
                    // Кольца «мин»/«макс» видны, пока курсор на сводке под
                    // картой: так её крайние числа можно найти на карте.
                    highlightExtremes: summaryHover.hovered

                    onContextMenuRequested: (y, z, px, py) => {
                        if (window.profileAvailable)
                            window.openProfileMenu(fieldMap, y, z, px, py)
                    }
                }

                Rectangle {
                    Layout.fillWidth: true
                    // Высота по содержимому, а не фиксированная: в нижнем
                    // ряду кнопки выше строки текста, и при жёстких 92 px
                    // ряд «Величина» упирался в нижнюю рамку.
                    implicitHeight: mapInfoLayout.implicitHeight + 20
                    color: "#181b20"
                    radius: 8
                    border.width: 1
                    border.color: "#2b3038"

                    ColumnLayout {
                        id: mapInfoLayout
                        anchors.fill: parent
                        anchors.margins: 10
                        spacing: 6

                        RowLayout {
                            Layout.fillWidth: true
                            // Строка не должна запрашивать ширину больше
                            // панели: иначе при появлении координат в нижней
                            // строке колонка расширяется и подпись со
                            // статистикой уезжает за правый край.
                            Layout.minimumWidth: 0
                            spacing: 10

                            Label {
                                text: "Срез:"
                                color: "#c9ced6"
                                font.pixelSize: 12
                                HoverHandler {
                                    id: sliceLabelHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: sliceLabelHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Выбор дальности X для отображаемой 2D-карты поля."
                            }

                            WheelComboBox {
                                id: sliceCombo
                                Layout.preferredWidth: 150
                                font.pixelSize: 12
                                model: backend.sliceLabels
                                currentIndex: backend.sliceIndex
                                // Во время счёта в списке уже видны
                                // запланированные дальности, но выбрать
                                // другой срез нельзя: готовых срезов ещё нет.
                                enabled: !backend.running && backend.sliceLabels.length > 0
                                // Пока идёт счёт, в поле — дальность текущего
                                // кадра: она меняется по мере марша, а не
                                // стоит на первой запланированной.
                                displayText: !backend.running
                                             ? currentText
                                             : (backend.sliceData.x !== undefined
                                                ? "x = " + backend.sliceData.x.toFixed(1) + " м"
                                                : "идёт расчёт…")
                                onActivated: (index) => backend.selectSlice(index)

                                HoverHandler {
                                    id: sliceBoxHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: sliceBoxHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Срез, для которого показана карта. Дальности задаются в поле «Дальности срезов, м» на панели параметров. Пока идёт расчёт, здесь видна дальность текущего кадра."
                            }

                            Label {
                                // Дальность текущего кадра уже видна в списке
                                // «Срез», поэтому здесь остаётся только
                                // предупреждение о выключенной анимации.
                                visible: backend.running && !p.liveMap
                                text: "анимация расчёта отключена — карта не обновляется"
                                color: "#4da3ff"
                                font.pixelSize: 12
                                font.features: ({ "tnum": 1 })
                            }

                            CheckBox {
                                id: autoRangeCheck
                                text: "Авто-диапазон"
                                checked: backend.autoRange
                                onToggled: backend.setAutoRange(checked)

                                HoverHandler {
                                    id: autoRangeHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: autoRangeHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Подбирать диапазон цветовой шкалы автоматически по 1-му и 99-му процентилям среза."
                            }

                            Label {
                                text: "от"
                                color: "#9aa3af"
                                font.pixelSize: 12
                            }

                            DoubleSpinBox {
                                id: rangeMinBox
                                Layout.preferredWidth: 150
                                font.pixelSize: 12
                                from: -120
                                to: 300
                                stepSize: 5
                                decimals: 1
                                value: backend.rangeMin
                                enabled: !backend.autoRange
                                onValueModified: {
                                    if (value < rangeMaxBox.value)
                                        backend.setDisplayRange(value, rangeMaxBox.value)
                                    else
                                        value = backend.rangeMin
                                }

                                HoverHandler {
                                    id: rangeMinHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: rangeMinHover.hovered && !backend.autoRange
                                ToolTip.delay: 400
                                ToolTip.text: "Нижняя граница цветовой шкалы, дБ. Доступна, когда авто-диапазон выключен."
                            }

                            Label {
                                text: "до"
                                color: "#9aa3af"
                                font.pixelSize: 12
                            }

                            DoubleSpinBox {
                                id: rangeMaxBox
                                Layout.preferredWidth: 150
                                font.pixelSize: 12
                                from: -120
                                to: 300
                                stepSize: 5
                                decimals: 1
                                value: backend.rangeMax
                                enabled: !backend.autoRange
                                onValueModified: {
                                    if (rangeMinBox.value < value)
                                        backend.setDisplayRange(rangeMinBox.value, value)
                                    else
                                        value = backend.rangeMax
                                }

                                HoverHandler {
                                    id: rangeMaxHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: rangeMaxHover.hovered && !backend.autoRange
                                ToolTip.delay: 400
                                ToolTip.text: "Верхняя граница цветовой шкалы, дБ. Доступна, когда авто-диапазон выключен."
                            }

                            Item {
                                // Подпись занимает остаток строки, но
                                // прижата к правому краю и шире своего текста
                                // не становится: подсказка не срабатывает на
                                // пустом месте. При нехватке места текст
                                // усекается, а строка не расширяется.
                                Layout.fillWidth: true
                                implicitHeight: summaryLabel.implicitHeight

                                Label {
                                    id: summaryLabel
                                    anchors.right: parent.right
                                    anchors.verticalCenter: parent.verticalCenter
                                    width: Math.min(implicitWidth, parent.width)
                                    // Пустую подпись не показываем: до первого
                                    // среза статистики нет, и область под неё не
                                    // нужна.
                                    visible: text.length > 0
                                    text: backend.summary
                                    color: "#e6e8ec"
                                    font.pixelSize: 12
                                    font.features: ({ "tnum": 1 })
                                    elide: Text.ElideRight

                                    HoverHandler {
                                        id: summaryHover
                                        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                    }
                                    // Подсказки здесь нет намеренно: она
                                    // всплывала над картой и закрывала точку
                                    // минимума, которую как раз подсвечивают
                                    // кольца. Координаты экстремумов показываем
                                    // в нижней панели (см. строку статуса ниже).
                                }
                            }
                        }

                        RowLayout {
                            Layout.fillWidth: true
                            // Как и в строке выше: длинный runInfo не должен
                            // расширять панель — он усекается, уступая место
                            // координатам курсора и подсказке.
                            Layout.minimumWidth: 0
                            spacing: 10

                            // Быстрое переключение величины прямо под картой:
                            // не нужно листать панель до раздела «Трасса и
                            // сетка». Кнопки не checkable — их подсветка
                            // привязана к p.mode, поэтому состояние всегда
                            // совпадает с настоящим режимом.
                            Label {
                                text: "Величина:"
                                color: "#c9ced6"
                                font.pixelSize: 12

                                HoverHandler {
                                    id: mapModeHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: mapModeHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Что показывает 2D-карта и чему соответствуют числа в строке курсора:\n«F» — множитель ослабления относительно свободного поля, 0 дБ = свободное пространство;\n«Поле» — уровень поля в дБ, 0 дБ = пик апертуры в плоскости источника;\n«Потери» — потери свободного пространства плюс ослабление поля."
                            }

                            RowLayout {
                                spacing: 2

                                Button {
                                    text: "F"
                                    font.pixelSize: 11
                                    implicitHeight: 28
                                    leftPadding: 10
                                    rightPadding: 10
                                    topPadding: 2
                                    bottomPadding: 2
                                    // Текущий режим подсвечен акцентом и виден
                                    // без раскрытия списка.
                                    highlighted: p.mode === "attenuation"
                                    onClicked: {
                                        p.mode = "attenuation"
                                        backend.setDisplayMode(p.mode)
                                    }

                                    HoverHandler {
                                        id: mapAttenuationHover
                                        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                    }
                                    ToolTip.visible: mapAttenuationHover.hovered
                                    ToolTip.delay: 400
                                    ToolTip.text: "Множитель ослабления F = 20·lg(|u| / |u_free|). 0 дБ — свободное поле, тень — отрицательные значения."
                                }

                                Button {
                                    text: "Поле"
                                    font.pixelSize: 11
                                    implicitHeight: 28
                                    leftPadding: 10
                                    rightPadding: 10
                                    topPadding: 2
                                    bottomPadding: 2
                                    highlighted: p.mode === "field"
                                    onClicked: {
                                        p.mode = "field"
                                        backend.setDisplayMode(p.mode)
                                    }

                                    HoverHandler {
                                        id: mapFieldHover
                                        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                    }
                                    ToolTip.visible: mapFieldHover.hovered
                                    ToolTip.delay: 400
                                    ToolTip.text: "Поле в дБ: 20·lg(|u|). 0 дБ — максимум апертуры в плоскости источника (x = x0). С дальностью уровень падает из-за расходимости пучка; это не отсчёт от изотропного излучателя."
                                }

                                Button {
                                    text: "Потери"
                                    font.pixelSize: 11
                                    implicitHeight: 28
                                    leftPadding: 10
                                    rightPadding: 10
                                    topPadding: 2
                                    bottomPadding: 2
                                    highlighted: p.mode === "loss"
                                    onClicked: {
                                        p.mode = "loss"
                                        backend.setDisplayMode(p.mode)
                                    }

                                    HoverHandler {
                                        id: mapLossHover
                                        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                    }
                                    ToolTip.visible: mapLossHover.hovered
                                    ToolTip.delay: 400
                                    ToolTip.text: "Потери = потери свободного пространства 20·lg(4πx/λ) + ослабление поля относительно максимума свободного поля на этом срезе."
                                }
                            }

                            // Вертикальная координата карты и профилей.
                            // Z′ — высота над местным рельефом (карта стоит на
                            // земле); Z — абсолютная высота от минимума
                            // рельефа, рельеф виден внизу карты.
                            Label {
                                text: "Высота:"
                                color: "#c9ced6"
                                font.pixelSize: 12

                                HoverHandler {
                                    id: mapHeightHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: mapHeightHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Вертикальная координата карты и профилей (по умолчанию — Z):\n«Z′» — высота над местным рельефом: поле стоит на земле, а рельеф показан полосой под картой;\n«Z» — абсолютная высота от самой низкой точки рельефа: поле поднято вместе с землёй, рельеф закрашен внизу карты, а верх подрезан по минимальной высоте, чтобы не было пустых участков."
                            }

                            RowLayout {
                                spacing: 2

                                Button {
                                    text: "Z′"
                                    font.pixelSize: 11
                                    implicitHeight: 28
                                    leftPadding: 10
                                    rightPadding: 10
                                    topPadding: 2
                                    bottomPadding: 2
                                    highlighted: !backend.zAbsolute
                                    onClicked: backend.setZAbsolute(false)

                                    HoverHandler {
                                        id: mapZprimeHover
                                        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                    }
                                    ToolTip.visible: mapZprimeHover.hovered
                                    ToolTip.delay: 400
                                    ToolTip.text: "Высота над местным рельефом Z′. Поле в каждом столбце отсчитывается от земли; под картой — полоса рельефа с общей шкалой."
                                }

                                Button {
                                    text: "Z"
                                    font.pixelSize: 11
                                    implicitHeight: 28
                                    leftPadding: 10
                                    rightPadding: 10
                                    topPadding: 2
                                    bottomPadding: 2
                                    highlighted: backend.zAbsolute
                                    onClicked: backend.setZAbsolute(true)

                                    HoverHandler {
                                        id: mapZabsHover
                                        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                    }
                                    ToolTip.visible: mapZabsHover.hovered
                                    ToolTip.delay: 400
                                    ToolTip.text: "Абсолютная высота Z от минимума рельефа всей поверхности (режим по умолчанию). Поле поднято вместе с землёй, рельеф закрашен внизу карты; верх подрезан по минимальной высоте, поэтому поле есть во всех столбцах."
                                }
                            }

                            // Одинаковый масштаб по Y и высоте (1:1): сечения
                            // объектов и наклоны рельефа без искажения пропорций.
                            Button {
                                text: "1:1"
                                font.pixelSize: 11
                                implicitHeight: 28
                                leftPadding: 10
                                rightPadding: 10
                                topPadding: 2
                                bottomPadding: 2
                                highlighted: fieldMap.equalAspect
                                onClicked: fieldMap.equalAspect = !fieldMap.equalAspect

                                HoverHandler {
                                    id: mapEqualAspectHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: mapEqualAspectHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Одинаковый масштаб по Y и высоте (1:1): сохраняет истинные пропорции сечения объектов и наклонов рельефа"
                            }

                            // Пока курсор на сводке, вместо runInfo — координаты
                            // абсолютных экстремумов. Это не всплывающая
                            // подсказка: она всплывала над картой и закрывала
                            // точку минимума, которую как раз подсвечивают
                            // кольца. Две строки умещаются в высоту кнопок
                            // «Величина»/«Высота», поэтому панель не растёт.
                            Label {
                                id: runInfoLabel
                                Layout.fillWidth: true
                                visible: !(summaryHover.hovered && backend.summaryDetail.length > 0)
                                text: backend.runInfo.length > 0 ? backend.runInfo : "—"
                                color: "#9aa3af"
                                font.pixelSize: 11
                                font.features: ({ "tnum": 1 })
                                elide: Text.ElideRight

                                HoverHandler {
                                    id: runInfoHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: runInfoHover.hovered && appLogPath.length > 0
                                ToolTip.delay: 600
                                ToolTip.text: "Журнал расчёта (все запуски, дробления шага и "
                                              + "перезапуски трассы):\n" + appLogPath
                            }

                            ColumnLayout {
                                Layout.fillWidth: true
                                Layout.preferredWidth: 0
                                spacing: 0
                                visible: summaryHover.hovered && backend.summaryDetail.length > 0

                                Label {
                                    Layout.fillWidth: true
                                    text: backend.summaryDetail.split("\n")[0] || ""
                                    color: "#9fc7ff"
                                    font.pixelSize: 11
                                    font.features: ({ "tnum": 1 })
                                    elide: Text.ElideRight
                                }

                                Label {
                                    Layout.fillWidth: true
                                    text: backend.summaryDetail.split("\n")[1] || ""
                                    color: "#9fc7ff"
                                    font.pixelSize: 11
                                    font.features: ({ "tnum": 1 })
                                    elide: Text.ElideRight
                                }
                            }

                            Label {
                                visible: fieldMap.cursorInside
                                text: {
                                    // Ревизия среза: величина под неподвижным
                                    // курсором меняется вместе с кадром живой
                                    // карты, даже когда мышь стоит на месте.
                                    backend.sliceRevision
                                    const v = backend.valueAt(fieldMap.cursorY,
                                                              fieldMap.cursorZ)
                                    // Близкие к нулю значения не показываем
                                    // как «−0.0».
                                    const shown = isFinite(v)
                                                  ? (Math.abs(v) < 0.05 ? 0 : v).toFixed(1)
                                                  : "—"
                                    const y = Math.abs(fieldMap.cursorY) < 0.05
                                              ? 0 : fieldMap.cursorY
                                    const z = Math.abs(fieldMap.cursorZ) < 0.05
                                              ? 0 : fieldMap.cursorZ
                                    const coord = backend.zAbsolute ? "Z" : "Z′"
                                    return "Y = " + y.toFixed(1)
                                           + " м · " + coord + " = " + z.toFixed(1)
                                           + " м · " + backend.valueName + " = " + shown + " дБ"
                                }
                                color: "#9fc7ff"
                                font.pixelSize: 11
                                font.features: ({ "tnum": 1 })
                                elide: Text.ElideRight
                                Layout.preferredWidth: 310
                            }

                            Label {
                                text: backend.running
                                      ? ((backend.paused && window.profileAvailable)
                                         ? "ПКМ — профиль по текущему сечению"
                                         : "Профили после расчёта")
                                      : "ПКМ — профиль"
                                color: "#6f7885"
                                font.pixelSize: 11

                                HoverHandler {
                                    id: profileHintHover
                                    acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                                }
                                ToolTip.visible: profileHintHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: backend.running
                                              ? (backend.paused
                                                 ? (window.profileAvailable
                                                    ? "Расчёт на паузе: карта показывает текущее сечение x. Правый клик строит профиль по этому сечению — снимок на момент паузы. После продолжения и завершения расчёта кривые пересоберутся по готовым срезам."
                                                    : (p.liveMap
                                                       ? "Расчёт на паузе, но кадр текущего сечения ещё не пришёл: подождите немного, пока карта обновится."
                                                       : "Анимация расчёта отключена в параметрах: карты и профилей по текущему сечению нет. Они появятся после завершения."))
                                                 : (p.liveMap
                                                    ? "Пока идёт расчёт, карта показывает текущее сечение x и обновляется примерно каждый метр марша. Нажмите «Пауза», чтобы построить профиль по этому сечению; готовые срезы появятся после завершения."
                                                    : "Анимация расчёта отключена в параметрах: карта не обновляется, пока идёт расчёт. Готовые срезы и профили появятся после завершения."))
                                              : "Наведите курсор на карту: перекрестие, текущие Y и высота (Z′ или Z — по кнопкам «Высота»), а также величина поля под курсором (поле, множитель F или потери — по выбранному режиму) показываются в строке статуса.\n\nПравый клик по карте строит профиль:\nвертикальный — по высоте при выбранном Y,\nгоризонтальный — по Y при выбранной высоте.\n\nВ окне профиля: колесо — масштаб к курсору обеих осей,\nShift+колесо — только дБ, Ctrl+колесо — только ось координаты,\nлевая кнопка — панорама, двойной клик — сброс."
                            }

                            Label {
                                text: backend.errorText
                                visible: backend.errorText.length > 0
                                color: "#ff8a80"
                                font.pixelSize: 11
                                elide: Text.ElideRight
                            }
                        }
                    }
                }
            }

            // Меню профилей — своё окно с флагом «поверх всех»: обычный
            // Menu (Popup) рисуется под отдельными окнами профилей, и
            // пункты «добавить кривую» оказываются у них за спиной.
            // Флаг Qt.Popup здесь не годится: система прячет такое окно
            // сама, не меняя visible, и меню остаётся «открытым» для QML.
            // Поэтому это обычное окно-владелец (transientParent), без
            // рамки и поверх остальных; закрытием управляем сами.
            Window {
                id: profileMenuWindow
                flags: Qt.Tool | Qt.FramelessWindowHint | Qt.WindowStaysOnTopHint
                transientParent: window
                title: "Меню профилей"
                color: "#00000000"
                width: 336
                height: menuPanel.height
                visible: false
                // Отдельное окно не наследует тему главного: без этого
                // элементы управления в нём рисуются светлым стилем.
                Material.theme: Material.Dark
                Material.accent: "#4da3ff"
                Material.primary: "#1c1f24"

                property real pendingY: 0
                property real pendingZ: 0

                // Выбор пункта: сначала показываем/обновляем окно профиля,
                // потом закрываем меню — иначе маркер с карты снимется
                // раньше, чем окно профиля станет видимым.
                function choose(orientation, replace) {
                    window.profileMenuChosen = true
                    window.showProfile(orientation,
                                       orientation === "vertical"
                                       ? profileMenuYField.value
                                       : profileMenuZField.value,
                                       replace)
                    close()
                }

                // Меню потеряло фокус (перешли в другое приложение) —
                // закрываем. Пока меню показывается, menuArmed ещё не
                // поднят, и дребезг активации его не закроет.
                onActiveChanged: {
                    if (!active && window.menuArmed)
                        window.closeProfileMenu()
                }

                // Меню закрыли, ничего не выбрав, — маркер на карте больше
                // ни к чему не относится.
                onVisibleChanged: {
                    if (!visible) {
                        if (!window.profileMenuChosen)
                            fieldMap.clearMarker()
                        window.profileMenuChosen = false
                    }
                }

                Rectangle {
                    id: menuPanel
                    width: profileMenuWindow.width
                    height: menuColumn.implicitHeight + 8
                    color: "#23272e"
                    border.width: 1
                    border.color: "#3d444f"
                    focus: true

                    Keys.onEscapePressed: window.closeProfileMenu()

                    Column {
                        id: menuColumn
                        anchors.left: parent.left
                        anchors.right: parent.right
                        anchors.top: parent.top
                        anchors.margins: 4
                        spacing: 0

                        ProfileMenuField {
                            id: profileMenuYField
                            label: "Y профиля, м"
                            from: backend.sliceData.yMin !== undefined
                                  ? backend.sliceData.yMin : 0
                            to: backend.sliceData.yMax !== undefined
                                ? backend.sliceData.yMax : 1
                            stepSize: backend.sliceData.dy !== undefined
                                      && backend.sliceData.dy > 0
                                      ? backend.sliceData.dy : 0.1
                            decimals: 3
                            onValueEdited: {
                                profileMenuWindow.pendingY = value
                                fieldMap.setMarker(profileMenuWindow.pendingY,
                                                   profileMenuWindow.pendingZ)
                            }
                        }

                        ProfileMenuRow {
                            label: "Вертикальный профиль (" + (backend.zAbsolute ? "Z" : "Z′")
                                   + ") — открыть"
                            itemEnabled: backend.sliceLabels.length > 0
                            onActivated: profileMenuWindow.choose("vertical", true)
                        }

                        ProfileMenuRow {
                            label: "Добавить вертикальную кривую ("
                                   + (backend.zAbsolute ? "Z" : "Z′") + ")"
                            itemEnabled: backend.sliceLabels.length > 0
                            onActivated: profileMenuWindow.choose("vertical", false)
                        }

                        ProfileMenuSeparator {}

                        ProfileMenuField {
                            id: profileMenuZField
                            label: (backend.zAbsolute ? "Z" : "Z′") + " профиля, м"
                            from: backend.sliceData.zMin !== undefined
                                  ? backend.sliceData.zMin : 0
                            to: backend.sliceData.zMax !== undefined
                                ? backend.sliceData.zMax : 1
                            stepSize: backend.sliceData.dz !== undefined
                                      && backend.sliceData.dz > 0
                                      ? backend.sliceData.dz : 0.1
                            decimals: 3
                            onValueEdited: {
                                profileMenuWindow.pendingZ = value
                                fieldMap.setMarker(profileMenuWindow.pendingY,
                                                   profileMenuWindow.pendingZ)
                            }
                        }

                        ProfileMenuRow {
                            label: "Горизонтальный профиль (Y) — открыть"
                            itemEnabled: backend.sliceLabels.length > 0
                            onActivated: profileMenuWindow.choose("horizontal", true)
                        }

                        ProfileMenuRow {
                            label: "Добавить горизонтальную кривую (Y)"
                            itemEnabled: backend.sliceLabels.length > 0
                            onActivated: profileMenuWindow.choose("horizontal", false)
                        }

                        ProfileMenuSeparator {}

                        ProfileMenuRow {
                            label: "Очистить графики профилей"
                            itemEnabled: window.verticalProfileYs.length > 0
                                         || window.horizontalProfileZs.length > 0
                            onActivated: {
                                window.clearProfiles("vertical")
                                window.clearProfiles("horizontal")
                                window.closeProfileMenu()
                            }
                        }

                        // Как закрыть меню, если ничего не выбрано.
                        Text {
                            width: parent ? parent.width : 0
                            height: 24
                            leftPadding: 12
                            verticalAlignment: Text.AlignVCenter
                            font.pixelSize: 10
                            color: "#7d8794"
                            text: "Esc или клик мимо — закрыть"
                        }
                    }
                }
            }

            // Профили — отдельные окна, а не Popup: их можно унести за
            // пределы главного окна, свернуть и развернуть средствами ОС.
            // Вертикальный и горизонтальный разнесены по разным окнам,
            // чтобы обе зависимости были видны одновременно.
            Window {
                id: verticalProfileWindow
                title: backend.zAbsolute ? "Вертикальный профиль (Z)"
                                         : "Вертикальный профиль (Z′)"
                width: 720
                height: 520
                minimumWidth: 400
                minimumHeight: 300
                color: "#14161a"
                modality: Qt.NonModal
                // Окно принадлежит главному: уходит вместе с ним на задний
                // план и не теряется за другими окнами приложения.
                transientParent: window
                // Тема задаётся на каждое окно отдельно (см. terrainWindow).
                Material.theme: Material.Dark
                Material.accent: "#4da3ff"
                Material.primary: "#1c1f24"

                // Координаты кривых (Y); сами данные пересобираются из backend.
                property var profiles: []
                // Сглаживание кривых PCHIP; состояние живёт, пока открыто
                // приложение, и сохраняется в сеансе.
                property bool smooth: true
                // Положение задаём один раз, при первом показе.
                property bool placed: false
                // Окно реально открыто (счётчик окон на главном окне).
                property bool shown: false

                // Маркер на карте живёт, пока открыто хоть одно окно
                // профилей: закрыли последнее — убрали перекрестие.
                onClosing: {
                    if (shown) {
                        shown = false
                        window.openProfileWindows =
                            Math.max(0, window.openProfileWindows - 1)
                    }
                    if (window.openProfileWindows === 0)
                        fieldMap.clearMarker()
                }

                // Окно профиля забрало фокус — меню карты больше не нужно.
                onActiveChanged: {
                    if (active && profileMenuWindow.visible)
                        window.closeProfileMenu()
                }

                ColumnLayout {
                    anchors.fill: parent
                    anchors.margins: 8
                    spacing: 4

                    RowLayout {
                        Layout.fillWidth: true
                        spacing: 8

                        Label {
                            Layout.fillWidth: true
                            elide: Text.ElideRight
                            font.pixelSize: 11
                            color: "#9aa3af"
                            text: window.profileHint(verticalProfileWindow)
                        }

                        CheckBox {
                            id: verticalSmoothCheck
                            text: "Сглаживание"
                            checked: verticalProfileWindow.smooth
                            font.pixelSize: 11
                            padding: 2
                            Layout.preferredHeight: 30
                            onToggled: verticalProfileWindow.smooth = checked
                            HoverHandler {
                                id: verticalSmoothHover
                                acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                            }
                            ToolTip.visible: verticalSmoothHover.hovered
                            ToolTip.delay: 400
                            ToolTip.text: "Сглаживать кривую монотонной кубической интерполяцией PCHIP по исходным узлам сетки. Точки на кривой — исходные расчётные узлы; на плотной сетке они скрываются, чтобы не сливаться в линию."
                        }

                        Button {
                            text: "Очистить"
                            visible: verticalProfileWindow.profiles.length > 0
                            font.pixelSize: 11
                            padding: 6
                            Layout.preferredHeight: 30
                            onClicked: window.clearProfiles("vertical")
                        }
                    }

                    ProfileItem {
                        Layout.fillWidth: true
                        Layout.fillHeight: true
                        profiles: verticalProfileWindow.profiles
                        title: backend.zAbsolute ? "Вертикальный профиль (Z)"
                                                 : "Вертикальный профиль (Z′)"
                        smooth: verticalProfileWindow.smooth
                        // Та же шкала, что у карты и легенды.
                        useDisplayRange: true
                        valueMin: backend.rangeMin
                        valueMax: backend.rangeMax
                    }
                }
            }

            Window {
                id: horizontalProfileWindow
                title: "Горизонтальный профиль (Y)"
                width: 720
                height: 520
                minimumWidth: 400
                minimumHeight: 300
                color: "#14161a"
                modality: Qt.NonModal
                transientParent: window
                Material.theme: Material.Dark
                Material.accent: "#4da3ff"
                Material.primary: "#1c1f24"

                property var profiles: []
                property bool smooth: true
                property bool placed: false
                property bool shown: false

                onClosing: {
                    if (shown) {
                        shown = false
                        window.openProfileWindows =
                            Math.max(0, window.openProfileWindows - 1)
                    }
                    if (window.openProfileWindows === 0)
                        fieldMap.clearMarker()
                }

                onActiveChanged: {
                    if (active && profileMenuWindow.visible)
                        window.closeProfileMenu()
                }

                ColumnLayout {
                    anchors.fill: parent
                    anchors.margins: 8
                    spacing: 4

                    RowLayout {
                        Layout.fillWidth: true
                        spacing: 8

                        Label {
                            Layout.fillWidth: true
                            elide: Text.ElideRight
                            font.pixelSize: 11
                            color: "#9aa3af"
                            text: window.profileHint(horizontalProfileWindow)
                        }

                        CheckBox {
                            id: horizontalSmoothCheck
                            text: "Сглаживание"
                            checked: horizontalProfileWindow.smooth
                            font.pixelSize: 11
                            padding: 2
                            Layout.preferredHeight: 30
                            onToggled: horizontalProfileWindow.smooth = checked
                            HoverHandler {
                                id: horizontalSmoothHover
                                acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
                            }
                            ToolTip.visible: horizontalSmoothHover.hovered
                            ToolTip.delay: 400
                            ToolTip.text: "Сглаживать кривую монотонной кубической интерполяцией PCHIP по исходным узлам сетки. Точки на кривой — исходные расчётные узлы; на плотной сетке они скрываются, чтобы не сливаться в линию."
                        }

                        Button {
                            text: "Очистить"
                            visible: horizontalProfileWindow.profiles.length > 0
                            font.pixelSize: 11
                            padding: 6
                            Layout.preferredHeight: 30
                            onClicked: window.clearProfiles("horizontal")
                        }
                    }

                    ProfileItem {
                        Layout.fillWidth: true
                        Layout.fillHeight: true
                        profiles: horizontalProfileWindow.profiles
                        title: "Горизонтальный профиль (Y)"
                        smooth: horizontalProfileWindow.smooth
                        useDisplayRange: true
                        valueMin: backend.rangeMin
                        valueMax: backend.rangeMax
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // Отдельное окно: поверхность в 3D (см. qml/TerrainWindow.qml)
    // ------------------------------------------------------------------
    TerrainWindow {
        id: terrainWindow
        appRoot: window
        calcParams: p
        // Во время расчёта и на паузе окно открывается, но параметры рельефа
        // в нём заблокированы: марш уже идёт по зафиксированным значениям.
        paramsLocked: backend.running
        calcPaused: backend.paused
        // Поперечная линия прогресса в 3D-виде: текущая дальность марша,
        // пока расчёт идёт (на паузе остаётся на месте).
        progressX: backend.running ? backend.currentX : -1
    }

    // ------------------------------------------------------------------
    // Файловые диалоги
    // ------------------------------------------------------------------
    FileDialog {
        id: heightFileDialog
        title: "Открыть файл высот"
        fileMode: FileDialog.OpenFile
        nameFilters: ["Файлы высот (*.asc *.txt *.csv *.dat *.xyz)",
                      "Все файлы (*)"]
        onAccepted: window.chooseTerrainFile(window.localPath(selectedFile))
    }

    FileDialog {
        id: saveSessionDialog
        title: "Сохранить сеанс"
        fileMode: FileDialog.SaveFile
        nameFilters: ["Сеанс PWE Field (*.pwe.json)", "Все файлы (*)"]
        defaultSuffix: "pwe.json"
        onAccepted: window.saveSessionTo(window.localPath(selectedFile))
    }

    FileDialog {
        id: openSessionDialog
        title: "Открыть сеанс"
        fileMode: FileDialog.OpenFile
        nameFilters: ["Сеанс PWE Field (*.pwe.json)", "Все файлы (*)"]
        onAccepted: window.loadSessionFrom(window.localPath(selectedFile))
    }

    FileDialog {
        id: saveFieldDialog
        title: "Сохранить поле"
        fileMode: FileDialog.SaveFile
        nameFilters: ["Сжатое поле PWE Field (*.pwefieldz)",
                      "Поле PWE Field (*.pwefield)",
                      "Все файлы (*)"]
        defaultSuffix: selectedNameFilter.name.indexOf("(*.pwefield)") >= 0
                       ? "pwefield" : "pwefieldz"
        onAccepted: window.saveFieldTo(window.localPath(selectedFile))
    }

    // Окно хода сохранения поля: пока идёт запись и сжатие срезов, показываем
    // прогресс-бар и текущий этап. Закрыть окно вручную нельзя — оно
    // закроется само по окончании записи (backend.fieldSaveFinished).
    Dialog {
        id: fieldSaveProgressDialog
        parent: Overlay.overlay
        anchors.centerIn: Overlay.overlay
        width: Math.min(460, window.width - 80)
        modal: true
        closePolicy: Popup.NoAutoClose
        padding: 18

        background: Rectangle {
            color: "#1c1f24"
            radius: 8
            border.color: "#3a3f47"
        }

        contentItem: ColumnLayout {
            spacing: 12

            Label {
                Layout.fillWidth: true
                text: "Сохранение поля"
                color: "#e6e8ec"
                font.bold: true
                font.pixelSize: 15
                elide: Text.ElideRight
            }

            Label {
                Layout.fillWidth: true
                text: backend.fieldSaveStatus.length > 0
                      ? backend.fieldSaveStatus : "Подготовка данных…"
                color: "#b8bec8"
                font.pixelSize: 12
                elide: Text.ElideRight
            }

            ProgressBar {
                id: fieldSaveProgressBar
                Layout.fillWidth: true
                from: 0
                to: 1
                value: Math.max(0, Math.min(1, backend.fieldSaveProgress))
            }

            Label {
                Layout.fillWidth: true
                horizontalAlignment: Text.AlignRight
                text: Math.round(Math.max(0, Math.min(1, backend.fieldSaveProgress)) * 100) + "%"
                color: "#9aa3af"
                font.pixelSize: 12
            }
        }
    }

    FileDialog {
        id: openFieldDialog
        title: "Открыть поле"
        fileMode: FileDialog.OpenFile
        nameFilters: ["Поле PWE Field (*.pwefield *.pwefieldz)", "Все файлы (*)"]
        onAccepted: window.loadFieldFrom(window.localPath(selectedFile))
    }

    // Собственное подтверждение перезаписи: FileDialog проверяет перезапись
    // до того, как backend допишет расширение, и для session_01 файла
    // session_01.pwe.json он ещё «не видит».
    MessageDialog {
        id: overwriteDialog
        title: "Перезаписать файл?"
        text: "Файл уже существует:"
        informativeText: ""
        buttons: MessageDialog.Yes | MessageDialog.No
        onAccepted: {
            const pending = window.pendingSave
            window.pendingSave = null
            if (!pending)
                return
            if (pending.kind === "field")
                window.saveFieldTo(pending.path, true)
            else
                window.saveSessionTo(pending.path, true)
        }
        onRejected: window.pendingSave = null
    }

    // Подтверждение закрытия во время расчёта: результат ещё не сохранён,
    // и закрытие окна его выбросит. Esc означает «продолжить расчёт» —
    // закрытие уже отклонено обработчиком onClosing.
    Dialog {
        id: closeRunDialog
        parent: Overlay.overlay
        anchors.centerIn: Overlay.overlay
        width: Math.min(540, window.width - 80)
        modal: true
        // Клик мимо окна не снимает вопрос: выбор должен быть явным.
        closePolicy: Popup.CloseOnEscape
        padding: 18

        background: Rectangle {
            color: "#1c1f24"
            radius: 8
            border.color: "#3a3f47"
        }

        contentItem: ColumnLayout {
            spacing: 10

            Label {
                Layout.fillWidth: true
                text: backend.running ? "Расчёт не завершён" : "Расчёт завершён"
                color: "#e6e8ec"
                font.bold: true
                font.pixelSize: 15
                elide: Text.ElideRight
            }

            Label {
                Layout.fillWidth: true
                text: backend.running
                      ? (backend.paused
                         ? "Расчёт стоит на паузе и ещё не закончен. Если закрыть программу сейчас, прогресс и уже готовые срезы будут потеряны; сохранить их можно только после завершения."
                         : "Идёт расчёт. Если закрыть программу сейчас, прогресс и уже готовые срезы будут потеряны; сохранить их можно только после завершения.")
                      : "Расчёт закончился, пока вопрос был открыт. При закрытии результат не сохранится, если вы его не сохранили."
                color: "#b8bec8"
                font.pixelSize: 12
                wrapMode: Text.WordWrap
            }
        }

        footer: RowLayout {
            spacing: 8

            Item { Layout.fillWidth: true }

            Button {
                text: "Продолжить расчёт"
                visible: backend.running
                onClicked: closeRunDialog.close()
            }

            Button {
                text: "Остановить и закрыть"
                visible: backend.running
                highlighted: true
                onClicked: {
                    window.closeConfirmed = true
                    backend.cancel()
                    window.close()
                }
            }

            Button {
                text: "Закрыть"
                visible: !backend.running
                highlighted: true
                onClicked: {
                    window.closeConfirmed = true
                    window.close()
                }
            }
        }
    }

    // Пока меню профилей открыто, клик по главному окну (карта, панель,
    // кнопки) закрывает его. Слой объявлен прямым ребёнком окна, поэтому
    // не участвует в раскладке и лежит поверх всего содержимого.
    MouseArea {
        anchors.fill: parent
        z: 100000
        visible: profileMenuWindow.visible
        acceptedButtons: Qt.AllButtons
        onPressed: window.closeProfileMenu()
    }
}
