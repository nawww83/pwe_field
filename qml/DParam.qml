import QtQuick
import QtQuick.Controls
import QtQuick.Controls.Material
import QtQuick.Layouts

// Числовой параметр панели: подпись, подсказка и поле с шагом.

RowLayout {
    id: dparam
    property string title
    property string hint
    // Заголовок можно дать в виде HTML-разметки (курсив, степени) —
    // так формулы выглядят как математические, а не как «cos^q».
    property bool richTitle: false
    // Предельная ширина подсказки. Длинный текст переносится по словам,
    // чтобы окно подсказки оставалось над панелью параметров и не
    // закрывало карту или 3D-вид; короткие подсказки не растягиваются.
    property int hintMaxWidth: 320
    property alias value: box.value
    property alias from: box.from
    property alias to: box.to
    property alias stepSize: box.stepSize
    property alias decimals: box.decimals
    signal valueModified()

    Layout.fillWidth: true
    spacing: 8

    HoverHandler {
        id: dparamHover
        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
    }

    // Ширина текста в одну строку, без переносов: по ней выбирается
    // ширина подсказки — не больше hintMaxWidth.
    TextMetrics {
        id: dparamHintMetrics
        font: dparamTip.font
        text: dparam.hint
    }

    // Своя подсказка вместо прикреплённой ToolTip.text: так можно задать
    // contentItem с переносом строк. Значения по умолчанию (задержка,
    // оформление) берутся из стиля.
    ToolTip {
        id: dparamTip
        visible: dparam.hint.length > 0 && dparamHover.hovered
        delay: 400
        text: dparam.hint
        // Обёртка нужна из-за ширины: у Text.implicitWidth остаётся
        // шириной одной строки, и подсказка всё равно растянулась бы.
        contentItem: Item {
            implicitWidth: dparamHintText.width
            implicitHeight: dparamHintText.height

            Text {
                id: dparamHintText
                text: dparamTip.text
                font: dparamTip.font
                color: dparamTip.Material.foreground
                wrapMode: Text.Wrap
                width: Math.min(dparamHintMetrics.advanceWidth + 1, dparam.hintMaxWidth)
            }
        }
    }

    Label {
        text: dparam.title
        textFormat: dparam.richTitle ? Text.RichText : Text.PlainText
        color: dparam.hint.length > 0 && dparamHover.hovered ? "#e6e8ec" : "#c9ced6"
        font.pixelSize: 12
        Layout.fillWidth: true
        elide: Text.ElideRight
    }

    DoubleSpinBox {
        id: box
        Layout.preferredWidth: 170
        font.pixelSize: 12
        editable: true
        onValueModified: dparam.valueModified()
    }
}
