import QtQuick
import QtQuick.Controls
import QtQuick.Controls.Material
import QtQuick.Layouts

// Параметры рельефа. Одни и те же в панели и в окне 3D, поэтому
// единственный источник истины — params (объект p в Main.qml):
// оба экземпляра зеркалят его, и правка в одном месте сразу видна
// в другом.

ColumnLayout {
    id: terrainParams
    spacing: 7

    // Корень окна: таблица типов рельефа, пресеты и запомненные значения
    // живут на нём (Main.qml). params — объект p с текущими параметрами.
    required property var root
    required property var params

    // Ключи типов в том же порядке, что и подписи в списке.
    readonly property var kindKeys: root.terrainKindKeys

    // Гребень под углом 90° идёт вдоль Y — тогда его положение задаёт
    // только центр по X, а центр по Y на поле никак не влияет.
    readonly property bool ridgeAlongY: params.terrainKind === "ridge"
                                        && Math.abs(Math.abs(params.ridgeAngleDeg) - 90) < 1e-9

    // Типы, у которых особенность рельефа задаётся положением в плане:
    // её можно поставить в середину трассы. У «Гребня вдоль X» есть
    // только поперечное положение, у остальных — и X, и Y.
    readonly property bool canCenterOnTrack:
        ["hill", "wedge", "bump", "pyramid", "ridge"].indexOf(params.terrainKind) >= 0

    // Поставить особенность рельефа в середину трассы — точку
    // (Xmax/2, 0). У клина и гребня через неё проходит ось, у холма —
    // центр. Смещение клина считается из угла: ось y·cosθ − x·sinθ = p
    // проходит через (Xmax/2, 0) при p = −(Xmax/2)·sinθ. Вручную такое
    // значение при промежуточных углах подобрать трудно.
    function centerOnTrack() {
        const mid = Math.round(params.xMax * 5) / 10
        if (params.terrainKind === "wedge") {
            const rad = params.wedgeAngleDeg * Math.PI / 180
            params.wedgeOffset = Math.round(-mid * Math.sin(rad) * 10) / 10
        } else if (params.terrainKind === "hill") {
            params.hillCenterY = 0
        } else if (params.terrainKind === "bump" || params.terrainKind === "pyramid"
                   || params.terrainKind === "ridge") {
            params.hillCenterX = mid
            params.hillCenterY = 0
        }
    }

    // Снимок текущих значений: запоминается при уходе с типа.
    function snapshotValues() {
        return {
            "amplitude": params.terrainAmplitude,
            "period": params.terrainPeriod,
            "periodX": params.terrainPeriodX,
            "phaseX": params.sin2dPhaseXDeg,
            "phaseY": params.sin2dPhaseYDeg,
            "centerY": params.hillCenterY,
            "centerX": params.hillCenterX,
            "widthY": params.hillWidth,
            "widthX": params.hillWidthX,
            "truncation": params.pyramidTruncation,
            "roundRadius": params.terrainRoundRadius,
            "ridgeAngle": params.ridgeAngleDeg,
            "slopeX": params.slopeX,
            "slopeY": params.slopeY,
            "roughModes": params.roughModes,
            "seaDirection": params.seaDirectionDeg,
            "seaSpread": params.seaSpreadDeg,
            "seaModes": params.seaModes,
            "wedgeBaseHalf": params.wedgeBaseHalf,
            "wedgeTopHalf": params.wedgeTopHalf,
            "wedgeAngle": params.wedgeAngleDeg,
            "wedgeOffset": params.wedgeOffset
        }
    }

    // Подставляет значения и в модель, и в виджеты: после ручного ввода
    // биндинг спинбокса разорван, поэтому одного params.* недостаточно.
    function applyValues(v) {
        if (v.amplitude !== undefined) {
            params.terrainAmplitude = v.amplitude
            terrainAmplitudeParam.value = v.amplitude
        }
        if (v.period !== undefined) {
            params.terrainPeriod = v.period
            terrainPeriodParam.value = v.period
        }
        if (v.centerY !== undefined) {
            params.hillCenterY = v.centerY
            hillCenterYParam.value = v.centerY
        }
        if (v.centerX !== undefined) {
            params.hillCenterX = v.centerX
            hillCenterXParam.value = v.centerX
        }
        if (v.widthY !== undefined) {
            params.hillWidth = v.widthY
            hillWidthParam.value = v.widthY
        }
        if (v.widthX !== undefined) {
            params.hillWidthX = v.widthX
            hillWidthXParam.value = v.widthX
        }
        if (v.truncation !== undefined) {
            params.pyramidTruncation = v.truncation
            pyramidTruncationParam.value = v.truncation
        }
        if (v.roundRadius !== undefined) {
            params.terrainRoundRadius = v.roundRadius
            terrainRoundParam.value = v.roundRadius
        }
        if (v.ridgeAngle !== undefined) {
            params.ridgeAngleDeg = v.ridgeAngle
            ridgeAngleParam.value = v.ridgeAngle
        }
        if (v.slopeX !== undefined) {
            params.slopeX = v.slopeX
            slopeXParam.value = v.slopeX
        }
        if (v.slopeY !== undefined) {
            params.slopeY = v.slopeY
            slopeYParam.value = v.slopeY
        }
        if (v.periodX !== undefined) {
            params.terrainPeriodX = v.periodX
            terrainPeriodXParam.value = v.periodX
        }
        if (v.phaseX !== undefined) {
            params.sin2dPhaseXDeg = v.phaseX
            sin2dPhaseXParam.value = v.phaseX
        }
        if (v.phaseY !== undefined) {
            params.sin2dPhaseYDeg = v.phaseY
            sin2dPhaseYParam.value = v.phaseY
        }
        if (v.roughModes !== undefined) {
            params.roughModes = v.roughModes
            roughModesParam.value = v.roughModes
        }
        if (v.seaDirection !== undefined) {
            params.seaDirectionDeg = v.seaDirection
            seaDirectionParam.value = v.seaDirection
        }
        if (v.seaSpread !== undefined) {
            params.seaSpreadDeg = v.seaSpread
            seaSpreadParam.value = v.seaSpread
        }
        if (v.seaModes !== undefined) {
            params.seaModes = v.seaModes
            seaModesParam.value = v.seaModes
        }
        // Основание клина — до вершины: у вершины «to» привязан к нему.
        if (v.wedgeBaseHalf !== undefined) {
            params.wedgeBaseHalf = v.wedgeBaseHalf
            wedgeBaseParam.value = v.wedgeBaseHalf
        }
        if (v.wedgeTopHalf !== undefined) {
            params.wedgeTopHalf = v.wedgeTopHalf
            wedgeTopParam.value = v.wedgeTopHalf
        }
        if (v.wedgeAngle !== undefined) {
            params.wedgeAngleDeg = v.wedgeAngle
            wedgeAngleParam.value = v.wedgeAngle
        }
        if (v.wedgeOffset !== undefined) {
            params.wedgeOffset = v.wedgeOffset
            wedgeOffsetParam.value = v.wedgeOffset
        }
    }

    // Пресет применяется при первом выборе типа; дальше возвращаются
    // значения, с которыми пользователь ушёл с этого типа.
    function selectKind(kind) {
        const prev = params.terrainKind
        if (prev === kind)
            return
        root.terrainMemory[prev] = snapshotValues()
        params.terrainKind = kind
        if (root.terrainMemory[kind] !== undefined)
            applyValues(root.terrainMemory[kind])
        else
            applyValues(root.terrainPresets[kind] || ({}))
    }

    // Единственный источник истины — params. Раньше каждый экземпляр
    // TerrainParams (панель и отдельное окно) обновлял только свои
    // виджеты, и после правок в одном месте второй показывал старые
    // значения. Теперь оба зеркалят p: правка в окне сразу видна в
    // панели и наоборот.
    Connections {
        target: params

        function onTerrainKindChanged() {
            const idx = root.terrainKindKeys.indexOf(params.terrainKind)
            if (idx >= 0 && terrainKindCombo.currentIndex !== idx)
                terrainKindCombo.currentIndex = idx
        }
        function onTerrainAmplitudeChanged() {
            terrainAmplitudeParam.value = params.terrainAmplitude
        }
        function onTerrainPeriodChanged() {
            terrainPeriodParam.value = params.terrainPeriod
        }
        function onTerrainPeriodXChanged() {
            terrainPeriodXParam.value = params.terrainPeriodX
        }
        function onSin2dPhaseXDegChanged() {
            sin2dPhaseXParam.value = params.sin2dPhaseXDeg
        }
        function onSin2dPhaseYDegChanged() {
            sin2dPhaseYParam.value = params.sin2dPhaseYDeg
        }
        function onHillCenterYChanged() {
            hillCenterYParam.value = params.hillCenterY
        }
        function onHillCenterXChanged() {
            hillCenterXParam.value = params.hillCenterX
        }
        function onHillWidthChanged() {
            hillWidthParam.value = params.hillWidth
        }
        function onHillWidthXChanged() {
            hillWidthXParam.value = params.hillWidthX
        }
        function onPyramidTruncationChanged() {
            pyramidTruncationParam.value = params.pyramidTruncation
        }
        // Радиус скругления меняется и в окне «Поверхность — 3D»: без
        // обработчика панель показывала бы старое значение.
        function onTerrainRoundRadiusChanged() {
            terrainRoundParam.value = params.terrainRoundRadius
        }
        function onRidgeAngleDegChanged() {
            ridgeAngleParam.value = params.ridgeAngleDeg
        }
        function onSlopeXChanged() {
            slopeXParam.value = params.slopeX
        }
        function onSlopeYChanged() {
            slopeYParam.value = params.slopeY
        }
        function onRoughModesChanged() {
            roughModesParam.value = params.roughModes
        }
        function onSeaDirectionDegChanged() {
            seaDirectionParam.value = params.seaDirectionDeg
        }
        function onSeaSpreadDegChanged() {
            seaSpreadParam.value = params.seaSpreadDeg
        }
        function onSeaModesChanged() {
            seaModesParam.value = params.seaModes
        }
        function onWedgeBaseHalfChanged() {
            wedgeBaseParam.value = params.wedgeBaseHalf
        }
        function onWedgeTopHalfChanged() {
            wedgeTopParam.value = params.wedgeTopHalf
        }
        function onWedgeAngleDegChanged() {
            wedgeAngleParam.value = params.wedgeAngleDeg
        }
        function onWedgeOffsetChanged() {
            wedgeOffsetParam.value = params.wedgeOffset
        }
    }

    CParam {
        id: terrainKindCombo
        title: "Тип рельефа"
        hint: "Форма поверхности h(x,y):\n«Синусоида (профиль по Y)», «Гребень вдоль X» и «Шероховатый» не зависят от X (двумерный рельеф, гребни вдоль трассы);\n«Шероховатый» — сумма гармоник с периодами «Период вдоль Y / m»;\n«Морская поверхность» — направленное волнение: сумма волновых компонент в секторе направлений, высота и длина основной волны задаются отдельно;\n«Клин» — трапеция: остриё или плоская вершина со склонами; ось можно повернуть в плане («Поворот клина»), при 0° клин вытянут вдоль трассы, при 90° — поперёк;\n«Холм (3D)» — гауссов холм, ограниченный по X и Y;\n«Пирамида» — прямоугольное основание с линейными гранями: вершина острая или усечённая (плоская площадка);\n«Гребень под углом» — наклонный гребень;\n«Синусоида 2D» — периодическая рябь по обеим осям; периоды и фазы по X и Y задаются отдельно;\n«Наклонная плоскость» — линейный уклон;\n«Из файла высот» — поверхность из ESRI ASCII Grid, матрицы чисел или таблицы x,y,h. Сетка файла растягивается на область расчёта, высоты — в метрах.\n\nПри первом выборе типа подставляются его типовые параметры; ваши правки запоминаются отдельно для каждого типа и возвращаются при возврате."
        model: root.terrainKindTitles
        currentIndex: root.terrainKindKeys.indexOf(params.terrainKind)
        onActivated: (index) => selectKind(root.terrainKindKeys[index])
    }

    DParam {
        id: terrainAmplitudeParam
        title: params.terrainKind === "sea" ? "Высота волны, м" : "Амплитуда, м"
        hint: params.terrainKind === "sea"
              ? "Полная высота волнения: размах между самой низкой впадиной (h = 0) и самым высоким гребнем (h = A). Отдельные волновые компоненты складываются, поэтому реальные гребни обычно ниже этой верхней границы."
              : "Высота неровностей: амплитуда синусоиды или шероховатости, либо высота холма или пирамиды над основанием. Для плоскости — базовая высота h(0,0)."
        visible: params.terrainKind !== "flat" && params.terrainKind !== "file"
        value: params.terrainAmplitude
        from: 0
        to: 500
        stepSize: 0.5
        decimals: 2
        onValueModified: params.terrainAmplitude = value
    }

    RowLayout {
        visible: params.terrainKind === "file"
        Layout.fillWidth: true
        spacing: 8

        Button {
            Layout.fillWidth: true
            implicitHeight: 30
            font.pixelSize: 12
            text: "Выбрать файл…"
            onClicked: root.openHeightFileDialog()
        }

        Button {
            implicitHeight: 30
            font.pixelSize: 12
            text: "Перечитать"
            enabled: params.terrainFile.length > 0
            onClicked: root.reloadTerrainFile()
        }
    }

    Label {
        visible: params.terrainKind === "file"
        Layout.fillWidth: true
        text: params.terrainFile.length > 0 ? params.terrainFile
                                      : "Файл не выбран — нажмите «Выбрать файл…»"
        color: params.terrainFile.length > 0 ? "#c9ced6" : "#ffb256"
        font.pixelSize: 11
        elide: Text.ElideMiddle

        ToolTip.visible: heightFileHover.hovered && params.terrainFile.length > 0
        ToolTip.delay: 400
        ToolTip.text: params.terrainFile

        HoverHandler {
            id: heightFileHover
            acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
        }
    }

    Label {
        visible: params.terrainKind === "file"
        Layout.fillWidth: true
        text: params.terrainFile.length > 0
              ? params.terrainFileNote
              : "Форматы: ESRI ASCII Grid (.asc), матрица чисел или таблица с шапкой x,y,h. "
                + "Первая строка — верх карты (max Y), высоты в метрах. "
                + "Сетка файла растягивается на область расчёта; NODATA заменяется ближайшим значением."
        color: params.terrainFileError ? "#ff8a80" : "#8f97a3"
        font.pixelSize: 11
        wrapMode: Text.WordWrap
    }

    DParam {
        id: terrainPeriodParam
        title: params.terrainKind === "sea" ? "Длина волны, м" : "Период вдоль Y, м"
        hint: params.terrainKind === "sea"
              ? "Длина основной (самой длинной) волны вдоль направления распространения. Остальные компоненты имеют длины в 2, 3, … раза меньше; их амплитуды убывают."
              : "Период синусоиды или шероховатости по поперечной оси Y."
        visible: params.terrainKind === "sinusoid" || params.terrainKind === "rough"
                 || params.terrainKind === "sin2d" || params.terrainKind === "sea"
        value: params.terrainPeriod
        from: 1
        to: 100000
        stepSize: 5
        decimals: 1
        onValueModified: params.terrainPeriod = value
    }

    DParam {
        id: hillCenterYParam
        title: params.terrainKind === "pyramid" ? "Центр пирамиды Y, м"
                                           : "Центр холма Y, м"
        hint: params.terrainKind === "pyramid"
              ? "Поперечное положение центра основания пирамиды."
              : "Поперечное положение центра холма (3D) или гребня."
        visible: ["hill", "bump", "pyramid", "ridge"].indexOf(params.terrainKind) >= 0
                 && !terrainParams.ridgeAlongY
        value: params.hillCenterY
        from: -1000
        to: 1000
        stepSize: 0.5
        decimals: 2
        onValueModified: params.hillCenterY = value
    }

    DParam {
        id: hillWidthParam
        // У гребня под углом ширина меряется по нормали к его оси,
        // а не вдоль Y — иначе подпись вводит в заблуждение.
        title: params.terrainKind === "ridge" ? "Полуширина гребня, м"
               : params.terrainKind === "pyramid" ? "Полуширина основания Y, м"
                                             : "Полуширина холма Y, м"
        hint: params.terrainKind === "ridge"
              ? "Полуширина гребня по нормали к его оси: на этом расстоянии от оси высота падает в e раз. От угла не зависит. Длина гребня не ограничена — он тянется через всю область."
              : params.terrainKind === "pyramid"
                ? "Полуразмер основания пирамиды по Y: на этом расстоянии от центра высота линейно спадает до нуля (при усечении — до края плоской площадки). Чем меньше размер при той же амплитуде, тем круче грани."
                : "Поперечный размер холма: на этом расстоянии от центра высота падает в e раз."
        visible: ["hill", "bump", "pyramid", "ridge"].indexOf(params.terrainKind) >= 0
        value: params.hillWidth
        from: 1
        to: 100000
        stepSize: 5
        decimals: 1
        onValueModified: params.hillWidth = value
    }

    DParam {
        id: wedgeBaseParam
        title: "Полуширина основания, м"
        hint: "Расстояние от оси клина до подошвы: на этом расстоянии высота спадает до нуля. Склоны получаются тем круче, чем меньше эта величина при той же амплитуде."
        visible: params.terrainKind === "wedge"
        value: params.wedgeBaseHalf
        from: 0.5
        to: 100000
        stepSize: 5
        decimals: 1
        onValueModified: {
            params.wedgeBaseHalf = value
            // Вершину нельзя оставить шире нового основания: «to» у неё
            // привязан к основанию, и значение вне диапазона повисло бы
            // в params до следующей правки.
            if (params.wedgeTopHalf > value) {
                params.wedgeTopHalf = value
                wedgeTopParam.value = value
            }
        }
    }

    DParam {
        id: wedgeTopParam
        title: "Полуширина вершины, м"
        hint: "Ширина плоской части вершины. 0 — острый клин (треугольник в сечении), равно полуширине основания — прямоугольный уступ. Больше основания быть не может."
        visible: params.terrainKind === "wedge"
        value: params.wedgeTopHalf
        from: 0
        to: params.wedgeBaseHalf
        stepSize: 1
        decimals: 1
        onValueModified: params.wedgeTopHalf = Math.min(value, params.wedgeBaseHalf)
    }

    DParam {
        id: wedgeAngleParam
        title: "Поворот клина, °"
        hint: "Угол оси клина к оси X: 0° — клин вытянут вдоль трассы, 90° — поперёк (профиль клина идёт вдоль X, а вершина — вдоль Y). Смещение отсчитывается по нормали к оси, поэтому при повороте клин остаётся на том же расстоянии от начала трассы. Чем ближе угол к 90°, тем круче высота меняется вдоль трассы — держите шаг dx мелким (см. подсказку к «Шаг марша»)."
        visible: params.terrainKind === "wedge"
        value: params.wedgeAngleDeg
        from: -90
        to: 90
        stepSize: 5
        decimals: 1
        onValueModified: params.wedgeAngleDeg = value
    }

    DParam {
        id: wedgeOffsetParam
        title: "Смещение клина, м"
        hint: "Расстояние от начала трассы (0,0) до оси клина по нормали к ней. Клин бесконечно длинный вдоль оси, поэтому одного числа достаточно. При 0° смещение равно положению по Y (положительное — в сторону +Y), при 90° — положению по X с обратным знаком (x = −смещение). Смещение 0 — ось проходит через начало трассы. Кнопка «Центрировать по трассе» в окне «Поверхность — 3D» подбирает смещение по углу так, чтобы ось прошла через середину трассы."
        visible: params.terrainKind === "wedge"
        value: params.wedgeOffset
        from: Math.min(-1000, -params.xMax)
        to: Math.max(1000, params.xMax)
        stepSize: 5
        decimals: 1
        onValueModified: params.wedgeOffset = value
    }

    DParam {
        id: hillCenterXParam
        title: params.terrainKind === "ridge" ? "Положение гребня по X, м"
               : params.terrainKind === "pyramid" ? "Центр пирамиды X, м"
                                             : "Центр холма X, м"
        hint: params.terrainKind === "ridge"
              ? "Где гребень пересекает трассу: 0 — в начале, Xmax/2 — посередине, Xmax — в конце. Для поперечного препятствия поставьте угол 90° и половину дальности."
              : params.terrainKind === "pyramid"
                ? "Положение вершины пирамиды вдоль трассы. Кнопка «Центрировать по трассе» ставит её в Xmax/2."
                : "Положение центра холма вдоль трассы. Меняйте, чтобы поставить холм в начало, середину или конец трассы."
        visible: ["bump", "pyramid", "ridge"].indexOf(params.terrainKind) >= 0
        value: params.hillCenterX
        from: Math.min(-1000, -params.xMax)
        to: Math.max(1000, params.xMax)
        stepSize: 5
        decimals: 1
        onValueModified: params.hillCenterX = value
    }

    DParam {
        id: hillWidthXParam
        title: params.terrainKind === "pyramid" ? "Полуширина основания X, м"
                                           : "Полуширина холма X, м"
        hint: params.terrainKind === "pyramid"
              ? "Полуразмер основания пирамиды вдоль трассы: на этом расстоянии от центра высота линейно спадает до нуля (при усечении — до края плоской площадки)."
              : "Протяжённость холма вдоль трассы: на этом расстоянии от центра высота падает в e раз."
        visible: ["bump", "pyramid"].indexOf(params.terrainKind) >= 0
        value: params.hillWidthX
        from: 1
        to: 100000
        stepSize: 5
        decimals: 1
        onValueModified: params.hillWidthX = value
    }

    DParam {
        id: pyramidTruncationParam
        title: "Усечение вершины, %"
        hint: "Плоская вершина в процентах от полуразмеров основания: 0 — острая пирамида, 50 — площадка вдвое меньше основания. Срез параллелен основанию: высота площадки равна «Амплитуде», а грани становятся круче — наклон растёт как A/(b·(1 − t)). При 95 % склоны почти вертикальные."
        visible: params.terrainKind === "pyramid"
        value: params.pyramidTruncation
        from: 0
        to: 95
        stepSize: 5
        decimals: 0
        onValueModified: params.pyramidTruncation = value
    }

    DParam {
        id: terrainRoundParam
        title: "Скругление кромок, м"
        hint: "Радиус C¹-гладкого скругления кромок клина и пирамиды: вершины, рёбер и подошвы. 0 — прежняя геометрия с изломами наклона.\n\nC¹ означает, что непрерывны и высота, и наклон поверхности: на кромке нет скачка наклона (у C⁰-профиля высота непрерывна, а наклон меняется скачком). Именно такой скачок возбуждает в поле мелкую сеточную рябь над острыми кромками.\n\nЭто не усечение: форма и высота вершины сохраняются, но переходы становятся плавными. Радиус — в метрах; слишком большой сглаживает уже всю фигуру, а слишком маленький (меньше 2–3 шагов сетки dy) не разрешается сеткой и рябь остаётся."
        visible: params.terrainKind === "wedge" || params.terrainKind === "pyramid"
        value: params.terrainRoundRadius
        from: 0
        to: 100
        stepSize: 0.5
        decimals: 1
        onValueModified: params.terrainRoundRadius = value
    }

    DParam {
        id: ridgeAngleParam
        title: "Угол гребня, °"
        hint: "Поворот оси гребня относительно оси X: 0° — гребень идёт вдоль трассы, 90° — поперёк трассы (вдоль Y). Ширина задаётся по нормали к гребню, поэтому от угла не зависит."
        visible: params.terrainKind === "ridge"
        value: params.ridgeAngleDeg
        from: -90
        to: 90
        stepSize: 5
        decimals: 1
        onValueModified: params.ridgeAngleDeg = value
    }

    Label {
        visible: terrainParams.ridgeAlongY
        text: "Гребень идёт поперёк трассы (вдоль Y): положение задаёт «Положение гребня по X», а «Центр холма Y» на такой гребень не влияет и скрыт."
        color: "#8f97a3"
        font.pixelSize: 11
        wrapMode: Text.WordWrap
        Layout.fillWidth: true
    }

    DParam {
        id: terrainPeriodXParam
        title: "Период вдоль X, м"
        hint: "Период синусоиды 2D вдоль трассы."
        visible: params.terrainKind === "sin2d"
        value: params.terrainPeriodX
        from: 1
        to: 100000
        stepSize: 5
        decimals: 1
        onValueModified: params.terrainPeriodX = value
    }

    DParam {
        id: sin2dPhaseXParam
        title: "Фаза вдоль X, °"
        hint: "Сдвиг ряби синусоиды 2D вдоль трассы. Меняет, где стоят гребни и впадины, но не их период: 90° сдвигает картину на четверть периода, 180° — на половину (в любую сторону). Удобно, чтобы поставить гребень или впадину в нужную точку трассы."
        visible: params.terrainKind === "sin2d"
        value: params.sin2dPhaseXDeg
        from: -180
        to: 180
        stepSize: 15
        decimals: 1
        onValueModified: params.sin2dPhaseXDeg = value
    }

    DParam {
        id: sin2dPhaseYParam
        title: "Фаза вдоль Y, °"
        hint: "Сдвиг ряби синусоиды 2D поперёк трассы. Меняет, где стоят гребни и впадины по Y, но не их период: 90° — четверть периода, 180° — половина. Сдвиг вдоль X и вдоль Y независимы."
        visible: params.terrainKind === "sin2d"
        value: params.sin2dPhaseYDeg
        from: -180
        to: 180
        stepSize: 15
        decimals: 1
        onValueModified: params.sin2dPhaseYDeg = value
    }

    DParam {
        id: slopeXParam
        title: "Наклон dH/dX"
        hint: "Линейный уклон поверхности вдоль трассы (безразмерный, м/м)."
        visible: params.terrainKind === "plane"
        value: params.slopeX
        from: -1
        to: 1
        stepSize: 0.01
        decimals: 3
        onValueModified: params.slopeX = value
    }

    DParam {
        id: slopeYParam
        title: "Наклон dH/dY"
        hint: "Линейный уклон поверхности по Y (безразмерный, м/м)."
        visible: params.terrainKind === "plane"
        value: params.slopeY
        from: -1
        to: 1
        stepSize: 0.01
        decimals: 3
        onValueModified: params.slopeY = value
    }

    Label {
        text: "Для плоскости «Амплитуда» — базовая высота h(0,0)."
        color: "#8f97a3"
        font.pixelSize: 11
        wrapMode: Text.WordWrap
        Layout.fillWidth: true
        visible: params.terrainKind === "plane"
    }

    IParam {
        id: roughModesParam
        title: "Гармоник шероховатости"
        hint: "Число гармоник случайной шероховатости. Чем больше, тем мельче детали рельефа."
        visible: params.terrainKind === "rough"
        value: params.roughModes
        from: 1
        to: 12
        stepSize: 1
        onValueModified: params.roughModes = value
    }

    DParam {
        id: seaDirectionParam
        title: "Направление волнения, °"
        hint: "Куда распространяются волны, отсчитывая от оси X: 0° — вдоль трассы (+X), 90° — поперёк в +Y, ±180° — навстречу. Гребни идут перпендикулярно направлению: при 0° они вытянуты вдоль Y, при 90° — вдоль X."
        visible: params.terrainKind === "sea"
        value: params.seaDirectionDeg
        from: -180
        to: 180
        stepSize: 5
        decimals: 1
        onValueModified: params.seaDirectionDeg = value
    }

    DParam {
        id: seaSpreadParam
        title: "Разброс направлений, °"
        hint: "Полуширина сектора направлений вокруг преобладающего: 0° — все волны идут строго в одну сторону (регулярное волнение), 30° — компоненты расходятся на ±30°. Чем шире сектор, тем нерегулярнее и «хаотичнее» гребни."
        visible: params.terrainKind === "sea"
        value: params.seaSpreadDeg
        from: 0
        to: 90
        stepSize: 5
        decimals: 1
        onValueModified: params.seaSpreadDeg = value
    }

    IParam {
        id: seaModesParam
        title: "Волновых компонент"
        hint: "Число компонент морского волнения. Первая — основная волна заданной длины, следующие имеют длины в 2, 3, … раза меньше и меньшую амплитуду. Больше компонент — мельче рябь на крупных волнах; каждая компонента занимает две симметричные позиции в секторе направлений."
        visible: params.terrainKind === "sea"
        value: params.seaModes
        from: 1
        to: 12
        stepSize: 1
        onValueModified: params.seaModes = value
    }

    // Максимальная крутизна по обеим осям: максимум |∂h/∂x| и |∂h/∂y|
    // по области расчёта, в градусах. Считается той же оценкой, что и
    // подсказка о настройках, и обновляется после изменения рельефа,
    // сетки или дальности.
    Label {
        Layout.fillWidth: true
        text: root.terrainSlopesReady
              ? "Максимальная крутизна (оценка): по X ≈ "
                + root.terrainSlopeXDeg.toFixed(1) + "°, по Y ≈ "
                + root.terrainSlopeYDeg.toFixed(1) + "°"
              : "Максимальная крутизна (оценка): —"
        color: "#8f97a3"
        font.pixelSize: 11
        wrapMode: Text.WordWrap

        HoverHandler {
            id: slopeHintHover
            acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
        }

        ToolTip.visible: slopeHintHover.hovered
        ToolTip.delay: 400
        ToolTip.text: "Оценка по текущим параметрам: максимум |∂h/∂x| и |∂h/∂y| в области расчёта, в градусах (arctg наклона). Пересчитывается автоматически при изменении рельефа, сетки и дальности; для файла высот — по его сетке."
    }
}
