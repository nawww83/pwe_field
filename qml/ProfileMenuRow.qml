import QtQuick

// Строка контекстного меню профилей (см. profileMenuWindow в Main.qml).

Rectangle {
    id: row
    property string label: ""
    property bool itemEnabled: true
    signal activated()

    implicitHeight: 34
    width: parent ? parent.width : 0
    color: rowMouse.containsMouse && row.itemEnabled ? "#2f3742" : "transparent"

    Text {
        anchors.fill: parent
        anchors.leftMargin: 12
        anchors.rightMargin: 12
        verticalAlignment: Text.AlignVCenter
        elide: Text.ElideRight
        font.pixelSize: 13
        text: row.label
        color: row.itemEnabled ? "#e6e8ec" : "#66707d"
    }

    MouseArea {
        id: rowMouse
        anchors.fill: parent
        hoverEnabled: true
        enabled: row.itemEnabled
        cursorShape: row.itemEnabled ? Qt.PointingHandCursor : Qt.ArrowCursor
        onClicked: row.activated()
    }
}
