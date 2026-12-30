import QtQuick
import QtQuick.Controls

// Поле координаты в контекстном меню профилей: подпись слева и редактор
// числа справа. Нужно, чтобы поправить Y или Z, когда правый клик не попал
// точно в нужную точку. Оформление задано явно: меню — отдельное окно,
// и стиль по умолчанию здесь может не совпасть с тёмной темой приложения.

Rectangle {
    id: row

    property string label: ""
    property alias value: box.value
    property alias from: box.from
    property alias to: box.to
    property alias stepSize: box.stepSize
    property alias decimals: box.decimals
    signal valueEdited()

    implicitHeight: 38
    width: parent ? parent.width : 0
    color: "transparent"

    Text {
        anchors.left: parent.left
        anchors.leftMargin: 12
        anchors.right: box.left
        anchors.rightMargin: 8
        anchors.verticalCenter: parent.verticalCenter
        elide: Text.ElideRight
        font.pixelSize: 12
        color: "#e6e8ec"
        text: row.label
    }

    DoubleSpinBox {
        id: box
        anchors.right: parent.right
        anchors.rightMargin: 12
        anchors.verticalCenter: parent.verticalCenter
        width: 164
        height: 28
        font.pixelSize: 12
        editable: true
        leftPadding: 26
        rightPadding: 26
        topPadding: 0
        bottomPadding: 0
        onValueModified: row.valueEdited()

        background: Rectangle {
            color: box.activeFocus ? "#1c2735" : "#15191f"
            border.width: 1
            border.color: box.activeFocus ? "#4da3ff"
                                      : (box.hovered ? "#8792a3" : "#657082")
            radius: 4
        }

        contentItem: TextInput {
            text: box.displayText
            font: box.font
            color: "#f3f5f8"
            selectionColor: "#4da3ff"
            selectedTextColor: "#0b0e12"
            horizontalAlignment: Qt.AlignHCenter
            verticalAlignment: Qt.AlignVCenter
            readOnly: !box.editable
            validator: box.validator
            inputMethodHints: box.inputMethodHints
            selectByMouse: true
            clip: width < implicitWidth
        }

        down.indicator: Item {
            x: box.mirrored ? box.width - width : 0
            width: 24
            height: box.height

            Rectangle {
                anchors.centerIn: parent
                width: 10
                height: 2
                color: box.enabled ? "#dfe4eb" : "#66707d"
            }
        }

        up.indicator: Item {
            x: box.mirrored ? 0 : box.width - width
            width: 24
            height: box.height

            Rectangle {
                anchors.centerIn: parent
                width: 10
                height: 2
                color: box.enabled ? "#dfe4eb" : "#66707d"
            }

            Rectangle {
                anchors.centerIn: parent
                width: 2
                height: 10
                color: box.enabled ? "#dfe4eb" : "#66707d"
            }
        }
    }
}
