import QtQuick
import QtQuick.Controls
import QtQuick.Layouts

// Целочисленный параметр панели.

RowLayout {
    id: iparam
    property string title
    property string hint
    property alias value: box.value
    property alias from: box.from
    property alias to: box.to
    property alias stepSize: box.stepSize
    signal valueModified()

    Layout.fillWidth: true
    spacing: 8

    HoverHandler {
        id: iparamHover
        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
    }

    ToolTip.visible: iparam.hint.length > 0 && iparamHover.hovered
    ToolTip.delay: 400
    ToolTip.text: iparam.hint

    Label {
        text: iparam.title
        color: iparam.hint.length > 0 && iparamHover.hovered ? "#e6e8ec" : "#c9ced6"
        font.pixelSize: 12
        Layout.fillWidth: true
        elide: Text.ElideRight
    }

    SpinBox {
        id: box
        Layout.preferredWidth: 170
        font.pixelSize: 12
        editable: true
        onValueModified: iparam.valueModified()
    }
}
