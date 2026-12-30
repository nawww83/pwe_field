import QtQuick
import QtQuick.Controls
import QtQuick.Controls.Material
import QtQuick.Layouts
import PweField 1.0

// Отдельное окно с трёхмерным видом поверхности. Параметры рельефа правит
// тот же TerrainParams, что и панель: params — объект p из Main.qml, root —
// главное окно с таблицей типов и запомненными значениями.

Window {
    id: terrainWindow

    // Параметры расчёта (объект p в Main.qml) и корень приложения.
    // Имя calcParams, а не params: у TerrainView есть собственное свойство
    // params, и внутри его биндинга имя params затеняет внешнее.
    required property var calcParams
    required property var appRoot

    // Идёт расчёт (или пауза): рельеф и вид доступны, а параметры править
    // нельзя — backend считает по значениям, снятым на старте.
    property bool paramsLocked: false
    property bool calcPaused: false
    // Текущая дальность марша для индикатора прогресса вдоль трассы;
    // отрицательное значение — расчёт не идёт, линия скрыта.
    property real progressX: -1

    title: "Поверхность — 3D"
    width: 1020
    height: 760
    color: "#14161a"
    modality: Qt.NonModal
    // Тема оформления задаётся на каждое окно отдельно: без этих строк
    // отдельное окно рисует контролы светлой темой — тёмные цифры и
    // рамки на тёмном фоне, поля ввода почти не видны.
    Material.theme: Material.Dark
    Material.accent: "#4da3ff"
    Material.primary: "#1c1f24"

    ColumnLayout {
        anchors.fill: parent
        anchors.margins: 12
        spacing: 10

        RowLayout {
            Layout.fillWidth: true
            Layout.fillHeight: true
            spacing: 12

            Rectangle {
                Layout.preferredWidth: 404
                Layout.fillHeight: true
                color: "#181b20"
                radius: 8

                ScrollView {
                    anchors.fill: parent
                    anchors.margins: 10
                    contentWidth: availableWidth
                    clip: true

                    ColumnLayout {
                        width: parent.width
                        spacing: 10

                        Label {
                            text: "Земная поверхность"
                            color: "#e6e8ec"
                            font.bold: true
                            font.pixelSize: 14
                        }

                        // Пока идёт марш (в том числе на паузе), окно
                        // показывает ту поверхность, по которой считается
                        // поле. Правка здесь изменила бы параметры под уже
                        // запущенным расчётом, поэтому панель выключена.
                        Label {
                            Layout.fillWidth: true
                            visible: terrainWindow.paramsLocked
                            text: terrainWindow.calcPaused
                                  ? "Пауза: параметры рельефа заблокированы до завершения расчёта. Вид можно вращать и масштабировать."
                                  : "Идёт расчёт: параметры рельефа заблокированы до его завершения. Вид можно вращать и масштабировать."
                            color: "#d8a04a"
                            font.pixelSize: 11
                            wrapMode: Text.WordWrap
                        }

                        ColumnLayout {
                            Layout.fillWidth: true
                            spacing: 10
                            enabled: !terrainWindow.paramsLocked

                            TerrainParams {
                                id: terrainWindowParams
                                Layout.fillWidth: true
                                root: appRoot
                                params: calcParams
                            }

                            Button {
                                Layout.fillWidth: true
                                implicitHeight: 32
                                font.pixelSize: 12
                                text: "Центрировать по трассе"
                                visible: terrainWindowParams.canCenterOnTrack
                                onClicked: terrainWindowParams.centerOnTrack()

                                HoverHandler {
                                    id: centerTrackHover
                                }

                                ToolTip.visible: centerTrackHover.hovered
                                ToolTip.delay: 400
                                ToolTip.text: "Поставить особенность рельефа в середину трассы (Xmax/2, 0). У клина ось пройдёт через эту точку, и смещение подберётся по углу поворота; у холма и пирамиды туда же ставится центр."
                            }
                        }

                        // Масштаб вида не относится к параметрам расчёта:
                        // переключать его можно и во время счёта.
                        CheckBox {
                            id: equalPlanScaleBox
                            text: "Масштаб 1:1 в плане (X:Y)"
                            checked: false
                        }

                        Item { Layout.preferredHeight: 6 }
                    }
                }
            }

            Rectangle {
                Layout.fillWidth: true
                Layout.fillHeight: true
                color: "#101216"
                radius: 8
                border.width: 1
                border.color: "#2b3038"

                TerrainView {
                    id: terrainView
                    anchors.fill: parent
                    anchors.margins: 1
                    equalPlanScale: equalPlanScaleBox.checked
                    progressX: terrainWindow.progressX
                    params: ({
                        "terrainKind": calcParams.terrainKind,
                        "terrainAmplitude": calcParams.terrainAmplitude,
                        "terrainFile": calcParams.terrainFile,
                        "terrainFileRevision": calcParams.terrainFileRevision,
                        "terrainPeriod": calcParams.terrainPeriod,
                        "terrainPeriodX": calcParams.terrainPeriodX,
                        "sin2dPhaseXDeg": calcParams.sin2dPhaseXDeg,
                        "sin2dPhaseYDeg": calcParams.sin2dPhaseYDeg,
                        "hillCenterY": calcParams.hillCenterY,
                        "hillCenterX": calcParams.hillCenterX,
                        "hillWidth": calcParams.hillWidth,
                        "hillWidthX": calcParams.hillWidthX,
                        "pyramidTruncation": calcParams.pyramidTruncation,
                        "terrainRoundRadius": calcParams.terrainRoundRadius,
                        "ridgeAngleDeg": calcParams.ridgeAngleDeg,
                        "slopeX": calcParams.slopeX,
                        "slopeY": calcParams.slopeY,
                        "roughModes": calcParams.roughModes,
                        "seaDirectionDeg": calcParams.seaDirectionDeg,
                        "seaSpreadDeg": calcParams.seaSpreadDeg,
                        "seaModes": calcParams.seaModes,
                        "wedgeBaseHalf": calcParams.wedgeBaseHalf,
                        "wedgeTopHalf": calcParams.wedgeTopHalf,
                        "wedgeAngleDeg": calcParams.wedgeAngleDeg,
                        "wedgeOffset": calcParams.wedgeOffset,
                        "xMax": calcParams.xMax,
                        "ny": calcParams.ny,
                        "dy": calcParams.dy,
                        "antennaHeight": calcParams.antennaHeight,
                        "frequencyMHz": calcParams.frequencyMHz,
                        "objectEnabled": calcParams.objectEnabled,
                        "objectShape": calcParams.objectShape,
                        "objectCenterX": calcParams.objectCenterX,
                        "objectCenterY": calcParams.objectCenterY,
                        "objectBaseZ": calcParams.objectBaseZ,
                        "objectFoundation": calcParams.objectFoundation,
                        "objectSizeX": calcParams.objectSizeX,
                        "objectSizeY": calcParams.objectSizeY,
                        "objectSizeZ": calcParams.objectSizeZ,
                        "objectYawDeg": calcParams.objectYawDeg,
                        "objectRadius": calcParams.objectRadius,
                        "objectTunnelLength": calcParams.objectTunnelLength,
                        "objectTunnelHeight": calcParams.objectTunnelHeight,
                        "objectArchWidth": calcParams.objectArchWidth,
                        "objectArchHeight": calcParams.objectArchHeight,
                        "objectWallThickness": calcParams.objectWallThickness,
                        "objectEpsR": calcParams.objectEpsR,
                        "objectSigma": calcParams.objectSigma,
                        "objectOpaque": calcParams.objectOpaque,
                        "objects": appRoot.objectsForParams(),
                        "objectsRevision": calcParams.objectsRevision
                    })
                }
            }
        }

        RowLayout {
            Layout.fillWidth: true
            spacing: 10

            Label {
                Layout.fillWidth: true
                text: terrainWindow.paramsLocked
                      ? (terrainWindow.calcPaused
                         ? "Пауза. Вид можно вращать и масштабировать; параметры рельефа разблокируются после завершения расчёта."
                         : "Идёт расчёт. Вид можно вращать и масштабировать; параметры рельефа разблокируются после его завершения.")
                      : "ЛКМ — вращать, колесо — масштаб. Оранжевая стойка — антенна (источник поля); её высота нарисована в том же масштабе, что и неровности. Во время расчёта жёлтая поперечная линия показывает текущую дальность марша. Объёмная фигура — крупный объект, если он включён в разделе «Объекты», а штриховой контур и оттенок на поверхности показывают его проекцию на рельеф; параметры объекта правятся там же. Параметры рельефа меняются здесь; для рельефа «Из файла высот» файл выбирается кнопкой. Карта поля обновится после «Рассчитать»."
                color: "#8f97a3"
                font.pixelSize: 11
                wrapMode: Text.WordWrap
            }

            Button {
                text: "Закрыть"
                onClicked: terrainWindow.close()
            }
        }
    }
}
