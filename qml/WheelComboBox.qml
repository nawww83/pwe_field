import QtQuick
import QtQuick.Controls

// Выпадающий список, который переключает пункты колесом мыши одинаково на
// Windows и Linux. Штатный wheelEnabled у ComboBox на Linux не срабатывает
// (и отключён в C-части, чтобы не зависеть от платформы), поэтому колесо
// обрабатывается здесь через WheelHandler: он ловит и обычные щелчки колеса,
// и плавную прокрутку тачпада, накапливая мелкие дельты до одного шага.
ComboBox {
    id: control

    // Можно отключить переключение колесом отдельному списку, не блокируя
    // сам список.
    property bool wheelSwitches: true
    property real wheelAccum: 0

    // Штатный обработчик Qt отключаем: событие разбирает WheelHandler ниже,
    // иначе на части платформ индекс менялся бы дважды.
    wheelEnabled: false

    WheelHandler {
        id: wheelHandler
        enabled: control.enabled && control.wheelSwitches && !control.popup.visible
        acceptedDevices: PointerDevice.Mouse | PointerDevice.TouchPad
        onWheel: (event) => {
            const angleY = event.angleDelta.y
            const pixelY = event.pixelDelta.y
            const delta = angleY !== 0 ? angleY : pixelY
            if (delta === 0)
                return

            // Стандартный шаг колеса — 120; у тачпада дельты меньше и
            // приходят чаще. Накапливаем их, чтобы не пропускать прокрутку.
            const threshold = angleY !== 0 ? 120 : 30
            control.wheelAccum += delta
            let steps = 0
            while (control.wheelAccum >= threshold) {
                control.wheelAccum -= threshold
                --steps
            }
            while (control.wheelAccum <= -threshold) {
                control.wheelAccum += threshold
                ++steps
            }
            event.accepted = true
            if (steps === 0 || control.count <= 0)
                return

            const next = Math.max(0, Math.min(control.count - 1,
                                               control.currentIndex + steps))
            if (next === control.currentIndex)
                return
            control.currentIndex = next
            control.activated(next)
        }
    }
}
