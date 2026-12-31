import QtQuick
import QtQuick.Controls
import QtQuick.Layouts

// Параметр-список панели: подпись, подсказка и ComboBox.

RowLayout {
    id: cparam
    property string title
    property string hint
    property alias model: box.model
    property alias currentIndex: box.currentIndex
    // Внутри прокручиваемых панелей обычное колесо листает панель, а не
    // переключает список; для смены значения колесом нужен Ctrl.
    property int wheelModifier: Qt.ControlModifier
    signal activated(int index)

    Layout.fillWidth: true
    spacing: 8

    HoverHandler {
        id: cparamHover
        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
    }

    ToolTip.visible: cparam.hint.length > 0 && cparamHover.hovered
    ToolTip.delay: 400
    ToolTip.text: cparam.hint

    Label {
        text: cparam.title
        color: cparam.hint.length > 0 && cparamHover.hovered ? "#e6e8ec" : "#c9ced6"
        font.pixelSize: 12
        Layout.fillWidth: true
        elide: Text.ElideRight
    }

    WheelComboBox {
        id: box
        Layout.preferredWidth: 164
        font.pixelSize: 12
        wheelModifier: cparam.wheelModifier
        onActivated: (index) => cparam.activated(index)
    }
}
