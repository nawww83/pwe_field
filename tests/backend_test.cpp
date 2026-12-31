// Интеграционная проверка слоя FieldBackend без графического интерфейса:
// разбор параметров -> расчёт -> срезы -> QImage -> переключение срезов.
//
// Режимы:
//   pwe_backend_test            — быстрый тест на сетке 64x64;
//   pwe_backend_test defaults   — прогон с параметрами интерфейса по умолчанию
//                                 и сохранение срезов в PNG (для визуальной
//                                 проверки);
//   pwe_backend_test pause      — пауза, профиль на паузе и продолжение;
//   pwe_backend_test cancel     — остановка на паузе с доступным кадром;
//   pwe_backend_test nolive     — расчёт без кадров живой карты.
#include "fieldbackend.h"
#include "fieldcodec.h"
#include "numfmt.h"
#include "terrainfile.h"
#include "terrainparams.h"

#include <QCoreApplication>
#include <QDataStream>
#include <QDir>
#include <QEventLoop>
#include <QFile>
#include <QImage>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QTextStream>
#include <QTimer>
#include <QVariantList>
#include <QVariantMap>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <vector>

// Побитовая проверка сжатого кодека без файла и решателя: float/double
// должны возвращаться без изменения даже для -0.0, денормальных и особых
// значений, а геометрия срезов (2D-поле и 1D-рельеф) — сохраняться.
// Отдельно проверяется чтение старого формата v2, где поле было double.
static bool fieldCodecSelfCheck()
{
    const int ny = 5;
    const int nz = 7;
    std::vector<float> values(static_cast<size_t>(ny * nz));
    for (int y = 0; y < ny; ++y) {
        for (int z = 0; z < nz; ++z) {
            const int i = y * nz + z;
            values[static_cast<size_t>(i)] =
                static_cast<float>(std::sin(0.3 * i) * 1e3 + 0.125 * y - 0.0625 * z);
        }
    }
    values[3] = -0.0f;
    values[8] = std::numeric_limits<float>::denorm_min();
    values[11] = std::numeric_limits<float>::quiet_NaN();
    values[17] = -std::numeric_limits<float>::infinity();
    values[22] = std::numeric_limits<float>::max();

    auto decodeFloat = [&](fieldcodec::Kind kind, const std::vector<float>& source, int rows,
                           int cols) -> bool {
        const QByteArray block =
            fieldcodec::encodeFloatArray(kind, source.data(), source.size(), rows, cols);
        if (block.size() <= fieldcodec::kHeaderSize)
            return false;
        fieldcodec::BlockHeader header;
        QString error;
        if (!fieldcodec::parseHeader(block.left(fieldcodec::kHeaderSize), header, error))
            return false;
        std::vector<float> decoded;
        if (!fieldcodec::decodeFloatPayload(header, block.mid(fieldcodec::kHeaderSize), kind, rows,
                                            cols, decoded, error))
            return false;
        return decoded.size() == source.size() &&
               std::memcmp(decoded.data(), source.data(), source.size() * sizeof(float)) == 0;
    };
    auto decodeDouble = [&](fieldcodec::Kind kind, const std::vector<double>& source, int rows,
                            int cols) -> bool {
        const QByteArray block =
            fieldcodec::encodeDoubleArray(kind, source.data(), source.size(), rows, cols);
        if (block.size() <= fieldcodec::kHeaderSize)
            return false;
        fieldcodec::BlockHeader header;
        QString error;
        if (!fieldcodec::parseHeader(block.left(fieldcodec::kHeaderSize), header, error))
            return false;
        std::vector<double> decoded;
        if (!fieldcodec::decodeDoublePayload(header, block.mid(fieldcodec::kHeaderSize), kind, rows,
                                             cols, decoded, error))
            return false;
        return decoded.size() == source.size() &&
               std::memcmp(decoded.data(), source.data(), source.size() * sizeof(double)) == 0;
    };

    if (!decodeFloat(fieldcodec::Kind::Values, values, ny, nz))
        return false;
    // Совместимость со старым v2: поле там кодировалось как double.
    std::vector<double> legacyValues(values.begin(), values.end());
    if (!decodeDouble(fieldcodec::Kind::Values, legacyValues, ny, nz))
        return false;

    std::vector<double> terrain(legacyValues.begin(), legacyValues.begin() + ny);
    terrain[0] = -0.0;
    terrain[2] = std::numeric_limits<double>::infinity();
    if (!decodeDouble(fieldcodec::Kind::Terrain, terrain, ny, 1))
        return false;

    const int fny = 3;
    const int fnz = 9;
    std::vector<float> refs(static_cast<size_t>(fny * fnz));
    for (int i = 0; i < fny * fnz; ++i)
        refs[static_cast<size_t>(i)] = static_cast<float>(std::cos(0.2 * i) * 120.0 - 60.0);
    refs[1] = -0.0f;
    refs[4] = std::numeric_limits<float>::denorm_min();
    refs[7] = std::numeric_limits<float>::quiet_NaN();
    refs[12] = -std::numeric_limits<float>::infinity();
    refs[19] = std::numeric_limits<float>::max();
    return decodeFloat(fieldcodec::Kind::RefDb, refs, fny, fnz);
}

// Синхронный прогон маленькой конфигурации: нужен проверкам, которые должны
// получить готовый результат до продолжения основного сценария.
static bool runBackend(FieldBackend& backend, const QVariantMap& params, int timeoutMs = 60000)
{
    if (backend.running())
        return false;
    QEventLoop loop;
    QObject::connect(&backend, &FieldBackend::runningChanged, &loop, [&]() {
        if (!backend.running())
            loop.quit();
    });
    QTimer::singleShot(timeoutMs, &loop, [&]() { loop.quit(); });
    backend.start(params);
    if (backend.running())
        loop.exec();
    return !backend.running() && backend.errorText().isEmpty();
}

int main(int argc, char* argv[])
{
    QCoreApplication app(argc, argv);

    const QString modeArg = (argc > 1) ? QString::fromLocal8Bit(argv[1]) : QString();
    const bool defaults = (modeArg == QStringLiteral("defaults"));

    FieldBackend backend;
    int failures = 0;
    if (!backend.zAbsolute()) {
        std::cout << "z-axis:  FAIL по умолчанию должен быть включён режим Z\n";
        ++failures;
    }
    if (!fieldCodecSelfCheck()) {
        std::cout << "fieldcodec: FAIL побитовое кодирование массивов\n";
        ++failures;
    }
    // Подписи координат Y/Z в 1D-профилях: шаг сетки 0.125 м и координата
    // 12.375 не должны округляться до одного знака, а деления мелкого шага
    // должны получать нужное число знаков после запятой.
    if (numfmt::number(12.375, numfmt::decimalsForValue(12.375)) !=
            QStringLiteral("12.375") ||
        numfmt::number(0.1, numfmt::decimalsForValue(0.1)) != QStringLiteral("0.1") ||
        numfmt::number(3.12299804, numfmt::decimalsForValue(3.12299804, 1, 3)) !=
            QStringLiteral("3.123") ||
        numfmt::decimalsForStep(0.002) != 3 || numfmt::decimalsForStep(5.0) != 0) {
        std::cout << "profile: FAIL точность подписи координат Y/Z\n";
        ++failures;
    }

    // Пауза и продолжение.
    if (modeArg == QStringLiteral("pause")) {
        // Пауза: марш должен остановиться, прогресс — не меняться, а
        // «Продолжить» — довести расчёт до конца с тем же результатом.
        QVariantMap pp;
        // Сетка подобрана так, чтобы марш заведомо длился дольше таймеров
        // паузы (150 / 400 / 900 мс) даже при OMP_NUM_THREADS=2 из CTest, но
        // не тратил на себя лишние секунды: 45 м / 0.25 м = 180 шагов.
        pp[QStringLiteral("ny")] = 256;
        pp[QStringLiteral("nz")] = 128;
        pp[QStringLiteral("dy")] = 0.15;
        pp[QStringLiteral("dz")] = 0.15;
        pp[QStringLiteral("frequencyMHz")] = 1000.0;
        pp[QStringLiteral("xMax")] = 45.0;
        pp[QStringLiteral("dx")] = 0.25;
        pp[QStringLiteral("antennaHeight")] = 5.0;
        pp[QStringLiteral("beamWidthYDeg")] = 8.0;
        pp[QStringLiteral("beamWidthZDeg")] = 8.0;
        pp[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        pp[QStringLiteral("pmlWidth")] = 8;
        pp[QStringLiteral("slices")] = QStringLiteral("45");
        pp[QStringLiteral("mode")] = QStringLiteral("field");

        double pausedProgress = -1.0;
        bool pausedOk = false, finished = false;
        bool profileOk = false;
        bool runSwitchSeen = false, runSwitchOk = false;
        bool pausedSwitchOk = false;
        bool pauseOnce = false;

        // Ждём первый живой кадр, проверяем переключение величины и оси прямо
        // во время счёта (кадр должен пересобраться сразу, без ожидания
        // следующего), затем ставим паузу на этом же видимом кадре.
        QObject::connect(&backend, &FieldBackend::sliceDataChanged, &app, [&]() {
            if (pauseOnce || !backend.running() || backend.paused())
                return;
            const QVariantMap before = backend.sliceData();
            if (!before.value(QStringLiteral("preview")).toBool())
                return;
            pauseOnce = true;
            runSwitchSeen = true;
            backend.setDisplayMode(QStringLiteral("loss"));
            backend.setZAbsolute(true);
            const QVariantMap after = backend.sliceData();
            runSwitchOk = after.value(QStringLiteral("preview")).toBool() &&
                          after.value(QStringLiteral("loss")).toBool() &&
                          after.value(QStringLiteral("zAbsolute")).toBool() &&
                          backend.zAbsolute() && backend.valueName() == QStringLiteral("Потери") &&
                          after.value(QStringLiteral("modeTitle")).toString() ==
                              QStringLiteral("Потери, дБ") &&
                          !after.value(QStringLiteral("image")).value<QImage>().isNull() &&
                          std::abs(after.value(QStringLiteral("x")).toDouble() -
                                   before.value(QStringLiteral("x")).toDouble()) < 1.0e-9;
            backend.pause();

            QTimer::singleShot(250, &app, [&]() {
                pausedProgress = backend.progress();
                pausedOk = backend.paused() && backend.status() == QStringLiteral("Пауза");
                // На паузе 1D-профиль строится по последнему живому кадру —
                // тому, что виден на карте. Его координаты должны быть в
                // пределах среза, а признак preview — выставлен.
                const QVariantMap data = backend.sliceData();
                if (data.value(QStringLiteral("preview")).toBool()) {
                    // На паузе тоже переключаем величину и ось: кадр должен
                    // пересобраться, а профиль — построиться уже в новом режиме.
                    backend.setDisplayMode(QStringLiteral("attenuation"));
                    backend.setZAbsolute(false);
                    const QVariantMap switched = backend.sliceData();
                    const QVariantMap prof = backend.profile(QStringLiteral("vertical"), 0.0);
                    const QVariantList vals = prof.value(QStringLiteral("values")).toList();
                    bool finite = !vals.isEmpty();
                    for (const QVariant& v : vals)
                        finite = finite && std::isfinite(v.toDouble());
                    pausedSwitchOk =
                        switched.value(QStringLiteral("preview")).toBool() &&
                        switched.value(QStringLiteral("attenuation")).toBool() &&
                        !switched.value(QStringLiteral("zAbsolute")).toBool() &&
                        backend.valueName() == QStringLiteral("F") &&
                        !switched.value(QStringLiteral("image")).value<QImage>().isNull() &&
                        prof.value(QStringLiteral("preview")).toBool() &&
                        prof.value(QStringLiteral("attenuation")).toBool() &&
                        !prof.value(QStringLiteral("title"))
                             .toString()
                             .contains(QStringLiteral("предварительный")) &&
                        prof.value(QStringLiteral("axis")).toList().size() > 1 &&
                        prof.value(QStringLiteral("axis")).toList().size() == vals.size() && finite;
                    profileOk = pausedSwitchOk;
                } else {
                    // Кадр ещё не дошёл — это не ошибка профиля.
                    profileOk = true;
                }
            });
            QTimer::singleShot(750, &app, [&]() {
                pausedOk = pausedOk && backend.paused() &&
                           std::abs(backend.progress() - pausedProgress) < 1.0e-9;
                backend.resume();
            });
        });

        QObject::connect(&backend, &FieldBackend::runningChanged, &app, [&]() {
            if (!backend.running()) {
                finished = true;
                app.quit();
            }
        });
        QTimer::singleShot(120000, &app, [&]() {
            std::cout << "pause:   timeout\n";
            app.exit(2);
        });
        backend.start(pp);
        app.exec();
        // После завершения расчёта профиль строится уже по готовому срезу,
        // без пометки «предварительный кадр».
        const QVariantMap finalProfile = backend.profile(QStringLiteral("vertical"), 0.0);
        const bool finalProfileOk = !finalProfile.value(QStringLiteral("preview")).toBool() &&
                                    !finalProfile.value(QStringLiteral("title"))
                                         .toString()
                                         .contains(QStringLiteral("предварительный"));
        const bool ok = pausedOk && finished && !backend.paused() && profileOk && runSwitchSeen &&
                        runSwitchOk && pausedSwitchOk && finalProfileOk &&
                        std::abs(backend.progress() - 1.0) < 1.0e-9 &&
                        backend.sliceLabels().size() == 1;
        std::cout << "pause:   "
                  << (ok ? "остановка, ожидание, переключение режимов и профиль на паузе работают"
                         : "ОШИБКА ПАУЗЫ")
                  << " (progress=" << backend.progress() << ", status='"
                  << backend.status().toStdString()
                  << "', профиль на паузе=" << (profileOk ? "да" : "нет")
                  << ", итоговый профиль=" << (finalProfileOk ? "да" : "нет")
                  << ", переключение на ходу=" << (runSwitchOk ? "да" : "нет")
                  << ", переключение на паузе=" << (pausedSwitchOk ? "да" : "нет") << ")\n";
        return ok ? 0 : 1;
    }

    // Остановка на паузе до готовых срезов: последний живой кадр должен
    // остаться доступным — строка в списке «Срез», профиль и переключение
    // величины/оси. Сохранить его как полный срез нельзя.
    if (modeArg == QStringLiteral("cancel")) {
        QVariantMap pp;
        pp[QStringLiteral("ny")] = 256;
        pp[QStringLiteral("nz")] = 128;
        pp[QStringLiteral("dy")] = 0.15;
        pp[QStringLiteral("dz")] = 0.15;
        pp[QStringLiteral("frequencyMHz")] = 1000.0;
        pp[QStringLiteral("xMax")] = 45.0;
        pp[QStringLiteral("dx")] = 0.25;
        pp[QStringLiteral("antennaHeight")] = 5.0;
        pp[QStringLiteral("beamWidthYDeg")] = 8.0;
        pp[QStringLiteral("beamWidthZDeg")] = 8.0;
        pp[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        pp[QStringLiteral("pmlWidth")] = 8;
        pp[QStringLiteral("slices")] = QStringLiteral("45");
        pp[QStringLiteral("mode")] = QStringLiteral("field");

        bool pauseSeen = false;
        bool pausedOk = false, finished = false;
        bool labelOk = false, profileOk = false, switchOk = false, saveRejected = false;
        bool currentXOk = false;

        QObject::connect(&backend, &FieldBackend::sliceDataChanged, &app, [&]() {
            if (pauseSeen || !backend.running() || backend.paused())
                return;
            if (!backend.sliceData().value(QStringLiteral("preview")).toBool())
                return;
            pauseSeen = true;
            backend.pause();
            QTimer::singleShot(200, &app, [&]() {
                pausedOk = backend.paused() &&
                           backend.sliceData().value(QStringLiteral("preview")).toBool();
                // Индикатор прогресса на 3D-трассе получает физическую
                // дальность марша, а не долю работы.
                currentXOk = std::isfinite(backend.currentX()) && backend.currentX() > 0.0 &&
                             backend.currentX() <= 45.0;
                backend.cancel();
            });
        });
        QObject::connect(&backend, &FieldBackend::runningChanged, &app, [&]() {
            if (backend.running() || !pauseSeen)
                return;
            finished = true;
            const QStringList labels = backend.sliceLabels();
            const QVariantMap data = backend.sliceData();
            const double x = data.value(QStringLiteral("x")).toDouble();
            const QImage image = data.value(QStringLiteral("image")).value<QImage>();
            labelOk = backend.status() == QStringLiteral("Отменено") &&
                      backend.errorText().isEmpty() && labels.size() == 1 &&
                      labels.first().contains(QStringLiteral("x =")) &&
                      labels.first().contains(QStringLiteral("кадр")) &&
                      data.value(QStringLiteral("preview")).toBool() && std::isfinite(x) &&
                      !image.isNull();
            const QVariantMap prof = backend.profile(QStringLiteral("vertical"), 0.0);
            profileOk = prof.value(QStringLiteral("preview")).toBool() &&
                        !prof.value(QStringLiteral("title"))
                             .toString()
                             .contains(QStringLiteral("предварительный")) &&
                        !prof.value(QStringLiteral("values")).toList().isEmpty() &&
                        prof.value(QStringLiteral("axis")).toList().size() ==
                            prof.value(QStringLiteral("values")).toList().size();
            backend.setDisplayMode(QStringLiteral("loss"));
            backend.setZAbsolute(true);
            const QVariantMap switched = backend.sliceData();
            const QVariantMap profSwitched = backend.profile(QStringLiteral("vertical"), 5.0);
            switchOk = switched.value(QStringLiteral("preview")).toBool() &&
                       switched.value(QStringLiteral("loss")).toBool() &&
                       switched.value(QStringLiteral("zAbsolute")).toBool() &&
                       !switched.value(QStringLiteral("image")).value<QImage>().isNull() &&
                       profSwitched.value(QStringLiteral("preview")).toBool();
            const QVariantMap saved = backend.saveField(
                QDir::temp().filePath(QStringLiteral("pwe_cancel_preview.pwefield")));
            saveRejected = !saved.value(QStringLiteral("ok")).toBool() &&
                           saved.value(QStringLiteral("error"))
                               .toString()
                               .contains(QStringLiteral("нет посчитанного поля"));
            app.quit();
        });
        QTimer::singleShot(120000, &app, [&]() { app.exit(2); });
        backend.start(pp);
        app.exec();
        const bool ok =
            pausedOk && finished && labelOk && profileOk && switchOk && saveRejected && currentXOk;
        std::cout << "cancel:  "
                  << (ok ? "после остановки кадр доступен в списке, профиле и режимах"
                         : "ОШИБКА ОСТАНОВКИ НА ПАУЗЕ")
                  << " (пауза=" << (pausedOk ? "да" : "нет")
                  << ", список/кадр=" << (labelOk ? "да" : "нет")
                  << ", профиль=" << (profileOk ? "да" : "нет")
                  << ", переключение=" << (switchOk ? "да" : "нет")
                  << ", сохранение отклонено=" << (saveRejected ? "да" : "нет")
                  << ", дальность=" << (currentXOk ? "да" : "нет") << ", статус='"
                  << backend.status().toStdString() << "')\n";
        return ok ? 0 : 1;
    }

    // Живая карта отключена: кадры не приходят, но итоговые срезы считаются.
    if (modeArg == QStringLiteral("nolive")) {
        QVariantMap pp;
        pp[QStringLiteral("ny")] = 128;
        pp[QStringLiteral("nz")] = 128;
        pp[QStringLiteral("dy")] = 0.15;
        pp[QStringLiteral("dz")] = 0.15;
        pp[QStringLiteral("frequencyMHz")] = 1000.0;
        pp[QStringLiteral("xMax")] = 40.0;
        pp[QStringLiteral("dx")] = 0.25;
        pp[QStringLiteral("antennaHeight")] = 5.0;
        pp[QStringLiteral("beamWidthYDeg")] = 8.0;
        pp[QStringLiteral("beamWidthZDeg")] = 8.0;
        pp[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        pp[QStringLiteral("pmlWidth")] = 8;
        pp[QStringLiteral("slices")] = QStringLiteral("40");
        pp[QStringLiteral("mode")] = QStringLiteral("field");
        pp[QStringLiteral("liveMap")] = 0;

        int liveFrames = 0;
        bool finished = false;
        QObject::connect(&backend, &FieldBackend::sliceDataChanged, &app, [&]() {
            // Кадры живой карты помечены preview = true; готовые срезы — нет.
            if (backend.sliceData().value(QStringLiteral("preview")).toBool())
                ++liveFrames;
        });
        QObject::connect(&backend, &FieldBackend::runningChanged, &app, [&]() {
            if (!backend.running()) {
                finished = true;
                app.quit();
            }
        });
        QTimer::singleShot(120000, &app, [&]() { app.exit(2); });
        backend.start(pp);
        app.exec();
        const bool ok = finished && liveFrames == 0 && backend.sliceLabels().size() == 1 &&
                        backend.runInfo().contains(QStringLiteral("без анимации расчёта"));
        std::cout << "nolive:  " << (ok ? "кадров нет, срезы есть" : "ОШИБКА ЖИВОЙ КАРТЫ")
                  << " (кадров " << liveFrames << ", срезов " << backend.sliceLabels().size()
                  << ", runInfo '" << backend.runInfo().toStdString() << "')\n";
        return ok ? 0 : 1;
    }

    // Диагностика готового сеанса: pwe_backend_test session <файл.pwe.json>.
    // Сеанс прогоняется так же, как из интерфейса (авто-сетка пересчитывается),
    // срезы сохраняются в PNG, а по верхней части карты печатается статистика:
    // именно там раньше всего видны паразитные отражения от спектральных
    // операций.
    if (modeArg == QStringLiteral("grid") && argc > 2) {
        const QVariantMap loaded = backend.loadSession(QString::fromLocal8Bit(argv[2]));
        if (!loaded.value(QStringLiteral("ok")).toBool()) {
            std::cout << "session: "
                      << loaded.value(QStringLiteral("error")).toString().toStdString() << '\n';
            return 1;
        }
        const QVariantMap session = loaded.value(QStringLiteral("session")).toMap();
        QVariantMap params = session.value(QStringLiteral("params")).toMap();
        const QVariantMap grid = session.value(QStringLiteral("grid")).toMap();
        const QStringList qualities = {QStringLiteral("draft"), QStringLiteral("normal"),
                                       QStringLiteral("fine")};
        const int quality = grid.value(QStringLiteral("quality")).toInt();
        params[QStringLiteral("quality")] =
            qualities.value(std::clamp(quality, 0, 2), QStringLiteral("draft"));
        const QVariantMap g = backend.suggestGrid(params);
        std::cout << "grid: " << g.value(QStringLiteral("note")).toString().toStdString() << "\n";
        std::cout << "dy=" << g.value(QStringLiteral("dy")).toDouble()
                  << " dz=" << g.value(QStringLiteral("dz")).toDouble()
                  << " dx=" << g.value(QStringLiteral("dx")).toDouble()
                  << " ny=" << g.value(QStringLiteral("ny")).toInt()
                  << " nz=" << g.value(QStringLiteral("nz")).toInt()
                  << " steps=" << g.value(QStringLiteral("steps")).toInt()
                  << " estSec=" << g.value(QStringLiteral("estSec")).toDouble() << '\n';
        return 0;
    }

    if (modeArg == QStringLiteral("session") && argc > 2) {
        const QString path = QString::fromLocal8Bit(argv[2]);
        const QVariantMap loaded = backend.loadSession(path);
        if (!loaded.value(QStringLiteral("ok")).toBool()) {
            std::cout << "session: "
                      << loaded.value(QStringLiteral("error")).toString().toStdString() << '\n';
            return 1;
        }
        const QVariantMap session = loaded.value(QStringLiteral("session")).toMap();
        QVariantMap params = session.value(QStringLiteral("params")).toMap();
        const QVariantMap grid = session.value(QStringLiteral("grid")).toMap();
        const QStringList qualities = {QStringLiteral("draft"), QStringLiteral("normal"),
                                       QStringLiteral("fine")};
        const int quality = grid.value(QStringLiteral("quality")).toInt();
        params[QStringLiteral("quality")] =
            qualities.value(std::clamp(quality, 0, 2), QStringLiteral("draft"));

        const QVariantMap g = backend.suggestGrid(params);
        if (grid.value(QStringLiteral("auto")).toBool()) {
            params[QStringLiteral("ny")] = g.value(QStringLiteral("ny"));
            params[QStringLiteral("nz")] = g.value(QStringLiteral("nz"));
            params[QStringLiteral("dy")] = g.value(QStringLiteral("dy"));
            params[QStringLiteral("dz")] = g.value(QStringLiteral("dz"));
            params[QStringLiteral("dx")] = g.value(QStringLiteral("dx"));
        }
        std::cout << "session: " << path.toStdString() << '\n';
        std::cout << "grid:    " << g.value(QStringLiteral("note")).toString().toStdString()
                  << '\n';

        QObject::connect(&backend, &FieldBackend::runningChanged, &app, [&]() {
            if (backend.running())
                return;
            std::cout << "runInfo: " << backend.runInfo().toStdString() << '\n';
            std::cout << "summary: " << backend.summary().toStdString() << '\n';

            const QString dir = QDir::temp().filePath(QStringLiteral("pwe_session"));
            QDir().mkpath(dir);
            const QStringList labels = backend.sliceLabels();
            for (int i = 0; i < labels.size(); ++i) {
                backend.selectSlice(i);
                const QImage img =
                    backend.sliceData().value(QStringLiteral("image")).value<QImage>();
                const QString png = QStringLiteral("%1/%2.png").arg(dir).arg(i);
                if (!img.isNull())
                    img.save(png);
                std::cout << "slice:   " << labels[i].toStdString() << " -> " << png.toStdString()
                          << '\n';

                // Сводка даёт только минимум/максимум, а по ним не видно, где
                // именно провал. Печатаем положение минимума и максимума
                // (Y, Z′) через тот же valueAt, которым пользуется подпись под
                // курсором: если число из сводки нельзя найти мышью, это сразу
                // видно по несовпадению.
                const QVariantMap sd = backend.sliceData();
                std::cout << "  summary: " << backend.summary().toStdString()
                          << " (dataMin=" << sd.value(QStringLiteral("dataMin")).toDouble()
                          << ", p0.1=" << sd.value(QStringLiteral("dataP001")).toDouble()
                          << ", p99.9=" << sd.value(QStringLiteral("dataP999")).toDouble()
                          << ", dataMax=" << sd.value(QStringLiteral("dataMax")).toDouble()
                          << ")\n";
                const int ny = sd.value(QStringLiteral("ny")).toInt();
                const int nz = sd.value(QStringLiteral("nz")).toInt();
                const double dy = sd.value(QStringLiteral("dy")).toDouble();
                const double dz = sd.value(QStringLiteral("dz")).toDouble();
                const double yMin = sd.value(QStringLiteral("yMin")).toDouble();
                const double zMin = sd.value(QStringLiteral("zMin")).toDouble();
                double mn = 1.0e300, mx = -1.0e300;
                double mnY = 0, mnZ = 0, mxY = 0, mxZ = 0;
                int below80 = 0;
                for (int j = 0; j < ny; ++j) {
                    for (int m = 0; m < nz; ++m) {
                        const double y = yMin + j * dy;
                        const double z = zMin + m * dz;
                        const double v = backend.valueAt(y, z);
                        if (!std::isfinite(v))
                            continue;
                        if (v < mn) {
                            mn = v;
                            mnY = y;
                            mnZ = z;
                        }
                        if (v > mx) {
                            mx = v;
                            mxY = y;
                            mxZ = z;
                        }
                        if (v < -80.0)
                            ++below80;
                    }
                }
                std::cout << "  поле " << ny << "×" << nz << ", Y " << yMin << "…"
                          << (yMin + (ny - 1) * dy) << ", Z′ " << zMin << "…"
                          << (zMin + (nz - 1) * dz) << '\n';
                std::cout << "  min " << mn << " дБ в (Y=" << mnY << ", Z′=" << mnZ << "), max "
                          << mx << " дБ в (Y=" << mxY << ", Z′=" << mxZ
                          << "), ниже −80 дБ: " << below80 << " ячеек\n";

                // Окрестность минимума: если провал — одиночная ячейка среди
                // заметно более сильного поля, это численный ноль, а не
                // физический лепесток.
                std::cout << "  окрестность минимума (шаг 0.5 м по Y и Z′):\n";
                for (double dzOff = -2.0; dzOff <= 2.01; dzOff += 0.5) {
                    std::cout << "    Z′=" << std::setw(6) << (mnZ + dzOff) << ':';
                    for (double dyOff = -4.0; dyOff <= 4.01; dyOff += 0.5) {
                        const double v = backend.valueAt(mnY + dyOff, mnZ + dzOff);
                        std::cout << std::setw(8)
                                  << (std::isfinite(v) ? QString::number(v, 'f', 1).toStdString()
                                                       : std::string("—"));
                    }
                    std::cout << '\n';
                }

                // Верхняя часть видимой области: там паразитные отражения
                // наиболее заметны. Печатаем максимум выше 20 м и его
                // положение, отдельно по y.
                for (double y : {0.0, 6.0}) {
                    const QVariantMap vp = backend.profile(QStringLiteral("vertical"), y);
                    const QVariantList axis = vp.value(QStringLiteral("axis")).toList();
                    const QVariantList vals = vp.value(QStringLiteral("values")).toList();
                    double top = -1.0e300, zTop = 0.0;
                    double all = -1.0e300, zAll = 0.0;
                    for (int k = 0; k < axis.size() && k < vals.size(); ++k) {
                        const double z = axis[k].toDouble();
                        const double v = vals[k].toDouble();
                        if (!std::isfinite(v))
                            continue;
                        if (v > all) {
                            all = v;
                            zAll = z;
                        }
                        if (z > 20.0 && v > top) {
                            top = v;
                            zTop = z;
                        }
                    }
                    std::cout << "  y=" << y << ": max " << all << " дБ (z=" << zAll
                              << "), выше 20 м: " << top << " дБ (z=" << zTop << ")\n";
                }
            }
            app.quit();
        });
        QTimer::singleShot(3600000, &app, [&]() {
            std::cout << "timeout\n";
            app.exit(2);
        });
        backend.start(params);
        app.exec();
        return 0;
    }
    // 0 — основной прогон; 1 — прогон с рельефом из файла высот.
    int phase = 0;
    bool fieldTested = false;

    // Сеанс: запись и чтение JSON-файла с параметрами и настройками вида.
    {
        const QString path = QDir::temp().filePath(QStringLiteral("pwe_session_test.pwe.json"));

        QVariantMap session;
        session[QStringLiteral("params")] =
            QVariantMap{{QStringLiteral("frequencyMHz"), 2400.0},
                        {QStringLiteral("terrainKind"), QStringLiteral("ridge")},
                        {QStringLiteral("earthRefraction"), true},
                        {QStringLiteral("slices"), QStringLiteral("50, 120")}};
        session[QStringLiteral("display")] = QVariantMap{{QStringLiteral("autoRange"), false},
                                                         {QStringLiteral("rangeMin"), -55.0},
                                                         {QStringLiteral("rangeMax"), 5.0}};

        const QVariantMap saved = backend.saveSession(path, session);
        const QVariantMap loaded = backend.loadSession(path);
        const QVariantMap loadedSession = loaded.value(QStringLiteral("session")).toMap();
        const QVariantMap loadedParams = loadedSession.value(QStringLiteral("params")).toMap();
        const QVariantMap loadedDisplay = loadedSession.value(QStringLiteral("display")).toMap();

        const bool roundTrip =
            saved.value(QStringLiteral("ok")).toBool() &&
            loaded.value(QStringLiteral("ok")).toBool() &&
            loadedParams.value(QStringLiteral("frequencyMHz")).toDouble() == 2400.0 &&
            loadedParams.value(QStringLiteral("terrainKind")).toString() ==
                QStringLiteral("ridge") &&
            loadedParams.value(QStringLiteral("earthRefraction")).toBool() &&
            loadedParams.value(QStringLiteral("slices")).toString() == QStringLiteral("50, 120") &&
            loadedDisplay.value(QStringLiteral("rangeMin")).toDouble() == -55.0;
        if (!roundTrip)
            ++failures;
        std::cout << "session: " << (roundTrip ? "запись и чтение совпадают" : "ОШИБКА ЧТЕНИЯ")
                  << '\n';
        if (!roundTrip) {
            std::cout << "  save: ok=" << saved.value(QStringLiteral("ok")).toBool()
                      << " err=" << saved.value(QStringLiteral("error")).toString().toStdString()
                      << '\n'
                      << "  load: ok=" << loaded.value(QStringLiteral("ok")).toBool()
                      << " err=" << loaded.value(QStringLiteral("error")).toString().toStdString()
                      << '\n'
                      << "  freq=" << loadedParams.value(QStringLiteral("frequencyMHz")).toDouble()
                      << " kind="
                      << loadedParams.value(QStringLiteral("terrainKind")).toString().toStdString()
                      << " refl=" << loadedParams.value(QStringLiteral("earthRefraction")).toBool()
                      << " slices="
                      << loadedParams.value(QStringLiteral("slices")).toString().toStdString()
                      << " lo=" << loadedDisplay.value(QStringLiteral("rangeMin")).toDouble()
                      << '\n';
        }

        // Имя без расширения должно сохраниться с расширением формата:
        // FileDialog.defaultSuffix нативные диалоги Linux могут не применить.
        const QString noExtPath = QDir::temp().filePath(QStringLiteral("pwe_session_test_noext"));
        const QString noExtExpected = noExtPath + QStringLiteral(".pwe.json");
        const QVariantMap missingTarget =
            backend.checkSaveTarget(noExtPath, QStringLiteral("pwe.json"));
        const QVariantMap savedNoExt = backend.saveSession(noExtPath, session);
        const QVariantMap existingTarget =
            backend.checkSaveTarget(noExtPath, QStringLiteral("pwe.json"));
        const QVariantMap loadedNoExt = backend.loadSession(noExtExpected);
        const bool autoSuffixOk =
            missingTarget.value(QStringLiteral("path")).toString() == noExtExpected &&
            missingTarget.value(QStringLiteral("addedSuffix")).toBool() &&
            !missingTarget.value(QStringLiteral("exists")).toBool() &&
            savedNoExt.value(QStringLiteral("ok")).toBool() &&
            savedNoExt.value(QStringLiteral("path")).toString() == noExtExpected &&
            existingTarget.value(QStringLiteral("path")).toString() == noExtExpected &&
            existingTarget.value(QStringLiteral("addedSuffix")).toBool() &&
            existingTarget.value(QStringLiteral("exists")).toBool() &&
            QFile::exists(noExtExpected) && loadedNoExt.value(QStringLiteral("ok")).toBool();
        // Явно заданное расширение (в том числе не наше) не переписываем.
        const QString customPath =
            QDir::temp().filePath(QStringLiteral("pwe_session_test_custom.json"));
        const QVariantMap savedCustom = backend.saveSession(customPath, session);
        const QVariantMap customTarget =
            backend.checkSaveTarget(customPath, QStringLiteral("pwe.json"));
        const bool customSuffixOk =
            savedCustom.value(QStringLiteral("ok")).toBool() &&
            savedCustom.value(QStringLiteral("path")).toString() == customPath &&
            !customTarget.value(QStringLiteral("addedSuffix")).toBool() &&
            customTarget.value(QStringLiteral("exists")).toBool() && QFile::exists(customPath);
        if (!autoSuffixOk || !customSuffixOk)
            ++failures;
        std::cout << "session: "
                  << (autoSuffixOk && customSuffixOk ? "имя без расширения дополняется .pwe.json"
                                                     : "ОШИБКА РАСШИРЕНИЯ")
                  << '\n';

        // Посторонний JSON и файл «из будущего» должны отвергаться с текстом,
        // а не молча применяться наполовину.
        const QString alienPath = path + QStringLiteral(".alien");
        const QString futurePath = path + QStringLiteral(".future");
        QFile alien(alienPath);
        if (alien.open(QIODevice::WriteOnly)) {
            alien.write("{\"hello\": 1}");
            alien.close();
        }
        QFile future(futurePath);
        if (future.open(QIODevice::WriteOnly)) {
            future.write("{\"type\": \"pwe-session\", \"version\": 99, "
                         "\"params\": {\"xMax\": 10}}");
            future.close();
        }
        const QVariantMap alienResult = backend.loadSession(alienPath);
        const QVariantMap futureResult = backend.loadSession(futurePath);
        const bool rejects = !alienResult.value(QStringLiteral("ok")).toBool() &&
                             !alienResult.value(QStringLiteral("error")).toString().isEmpty() &&
                             !futureResult.value(QStringLiteral("ok")).toBool() &&
                             !futureResult.value(QStringLiteral("error")).toString().isEmpty();
        if (!rejects)
            ++failures;
        std::cout << "session: " << (rejects ? "чужие форматы отвергаются" : "ОШИБКА ВАЛИДАЦИИ")
                  << '\n';

        QFile::remove(path);
        QFile::remove(alienPath);
        QFile::remove(futurePath);
        QFile::remove(noExtExpected);
        QFile::remove(customPath);
    }

    // Проверка строки срезов: значения за концом трассы и мусор должны быть
    // видны до запуска, а не пропадать молча после уменьшения дальности.
    {
        const QVariantMap part =
            backend.checkSlices(QStringLiteral("40, 90, 180"), 100.0, 256, 256);
        const QVariantMap onlyFar = backend.checkSlices(QStringLiteral("180"), 100.0, 256, 256);
        const QVariantMap empty = backend.checkSlices(QString(), 100.0, 256, 256);
        const QVariantMap bad = backend.checkSlices(QStringLiteral("40, abc, 90"), 100.0, 256, 256);

        const bool ok =
            part.value(QStringLiteral("validCount")).toInt() == 2 &&
            !part.value(QStringLiteral("fallback")).toBool() &&
            part.value(QStringLiteral("outOfRange")).toList().size() == 1 &&
            part.value(QStringLiteral("warning")).toString().contains(QStringLiteral("180")) &&
            onlyFar.value(QStringLiteral("fallback")).toBool() &&
            onlyFar.value(QStringLiteral("warning"))
                .toString()
                .contains(QStringLiteral("только")) &&
            empty.value(QStringLiteral("fallback")).toBool() &&
            empty.value(QStringLiteral("warning")).toString().isEmpty() &&
            bad.value(QStringLiteral("validCount")).toInt() == 2 &&
            bad.value(QStringLiteral("invalid")).toStringList().contains(QStringLiteral("abc")) &&
            bad.value(QStringLiteral("warning")).toString().contains(QStringLiteral("abc"));
        if (!ok)
            ++failures;
        std::cout << "slices:  "
                  << (ok ? "вне дальности и мусор помечаются" : "ОШИБКА ПРОВЕРКИ СПИСКА СРЕЗОВ")
                  << '\n';
    }

    // Повторы схлопываются, а предел числа срезов вычисляется по бюджету
    // ОЗУ и размеру сетки: при 64 МБ и сетке 256×256 он заметно больше 32,
    // но длинный список всё равно усекается.
    {
        qputenv("PWE_MEMORY_BUDGET_MB", "64");
        FieldBackend limited;
        qunsetenv("PWE_MEMORY_BUDGET_MB");

        const QVariantMap dup = limited.checkSlices(QStringLiteral("40, 40, 90"), 100.0, 256, 256);
        QStringList many;
        for (int i = 1; i <= 150; ++i)
            many << QString::number(i);
        const QVariantMap capped =
            limited.checkSlices(many.join(QStringLiteral(", ")), 100.0, 256, 256);
        const int limit = capped.value(QStringLiteral("maxSlices")).toInt();
        const bool ok = dup.value(QStringLiteral("validCount")).toInt() == 2 &&
                        dup.value(QStringLiteral("warning"))
                            .toString()
                            .contains(QStringLiteral("Повторяющиеся")) &&
                        limit > 32 && limit < 150 &&
                        capped.value(QStringLiteral("validCount")).toInt() == limit &&
                        capped.value(QStringLiteral("warning"))
                            .toString()
                            .contains(QStringLiteral("больше %1").arg(limit));
        if (!ok)
            ++failures;
        std::cout << "slices:  "
                  << (ok ? "повторы схлопываются, предел по памяти вычисляется"
                         : "ОШИБКА ПРОВЕРКИ ДУБЛИКАТОВ И ПРЕДЕЛА СРЕЗОВ")
                  << " (лимит " << limit << ")\n";
    }

    // Диапазоны срезов [начало, конец, шаг] раскладываются в перечень
    // дальностей и смешиваются с обычными значениями.
    {
        qputenv("PWE_MEMORY_BUDGET_MB", "64");
        FieldBackend limited;
        qunsetenv("PWE_MEMORY_BUDGET_MB");

        const QVariantMap range =
            limited.checkSlices(QStringLiteral("[90, 95, 0.5]"), 100.0, 256, 256);
        const QVariantMap mixed =
            limited.checkSlices(QStringLiteral("45, [70, 75, 0.5], 90"), 100.0, 256, 256);
        const QVariantMap nondiv =
            limited.checkSlices(QStringLiteral("[70, 71, 0.3]"), 100.0, 256, 256);
        const QVariantMap partial =
            limited.checkSlices(QStringLiteral("[90, 95, 0.5]"), 92.0, 256, 256);
        const QVariantMap dup =
            limited.checkSlices(QStringLiteral("[90, 95, 0.5], 90.5"), 100.0, 256, 256);
        const QVariantMap capped =
            limited.checkSlices(QStringLiteral("[1, 200, 1]"), 100.0, 256, 256);
        const QVariantMap bad = limited.checkSlices(
            QStringLiteral("[90, 95], [90, 95, 0], [95, 90, 0.5], [90, abc, 0.5]"), 100.0, 256,
            256);
        const int limit = capped.value(QStringLiteral("maxSlices")).toInt();

        const bool ok =
            range.value(QStringLiteral("validCount")).toInt() == 11 &&
            range.value(QStringLiteral("warning")).toString().isEmpty() &&
            mixed.value(QStringLiteral("validCount")).toInt() == 13 &&
            nondiv.value(QStringLiteral("validCount")).toInt() == 4 &&
            partial.value(QStringLiteral("validCount")).toInt() == 5 &&
            partial.value(QStringLiteral("outOfRange")).toList().size() == 6 &&
            partial.value(QStringLiteral("warning")).toString().contains(QStringLiteral("95")) &&
            dup.value(QStringLiteral("validCount")).toInt() == 11 &&
            dup.value(QStringLiteral("warning"))
                .toString()
                .contains(QStringLiteral("Повторяющиеся")) &&
            limit > 32 && limit < 200 &&
            capped.value(QStringLiteral("validCount")).toInt() == limit &&
            capped.value(QStringLiteral("warning"))
                .toString()
                .contains(QStringLiteral("больше %1").arg(limit)) &&
            bad.value(QStringLiteral("validCount")).toInt() == 0 &&
            bad.value(QStringLiteral("fallback")).toBool() &&
            bad.value(QStringLiteral("invalid")).toStringList().size() == 4 &&
            bad.value(QStringLiteral("warning"))
                .toString()
                .contains(QStringLiteral("Не удалось разобрать"));
        if (!ok)
            ++failures;
        std::cout << "slices:  "
                  << (ok ? "диапазоны [a, b, шаг] и смешивание с одиночными"
                         : "ОШИБКА ПРОВЕРКИ ДИАПАЗОНОВ СРЕЗОВ")
                  << '\n';
    }

    // Авто-подбор сетки: шаги от λ, размеры — из геометрии луча.
    {
        QVariantMap g;
        g[QStringLiteral("frequencyMHz")] = 1000.0;
        g[QStringLiteral("xMax")] = 180.0;
        g[QStringLiteral("beamWidthYDeg")] = 6.0;
        g[QStringLiteral("beamWidthZDeg")] = 4.0;
        g[QStringLiteral("antennaHeight")] = 10.0;
        g[QStringLiteral("terrainAmplitude")] = 15.0;
        // Плоский рельеф: этот блок проверяет геометрию луча, а не наклон.
        g[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        g[QStringLiteral("pmlWidth")] = 16;
        g[QStringLiteral("quality")] = QStringLiteral("normal");

        const QVariantMap sg = backend.suggestGrid(g);
        const double lambda = sg.value(QStringLiteral("lambda")).toDouble();
        const double sdy = sg.value(QStringLiteral("dy")).toDouble();
        const double sdz = sg.value(QStringLiteral("dz")).toDouble();
        const double sdx = sg.value(QStringLiteral("dx")).toDouble();
        const int sny = sg.value(QStringLiteral("ny")).toInt();
        const int snz = sg.value(QStringLiteral("nz")).toInt();

        const bool ok = lambda > 0.29 && lambda < 0.31 && sdy > 0.0 &&
                        sdy <= lambda / 6.0 + 1.0e-9 && sdz > 0.0 && sdz <= lambda / 6.0 + 1.0e-9 &&
                        sdx > 0.0 && sdx <= lambda / 2.0 + 1.0e-9 && sny >= 64 && snz >= 32 &&
                        !sg.value(QStringLiteral("note")).toString().isEmpty();
        if (!ok)
            ++failures;

        std::cout << "grid:    " << sg.value(QStringLiteral("note")).toString().toStdString()
                  << '\n';

        // gridInfo должен воспроизвести те же шаги и размеры, что выбрала
        // авто-сетка: цель равна фактической ширине/высоте области.
        const QVariantMap gi = backend.gridInfo(
            sg.value(QStringLiteral("targetSpanY")).toDouble(),
            sg.value(QStringLiteral("targetHeightZ")).toDouble(), sdy, sdz, 16, false);
        const int gny = gi.value(QStringLiteral("ny")).toInt();
        const int gnz = gi.value(QStringLiteral("nz")).toInt();
        if (gny != sny || gnz != snz) {
            std::cout << "grid:    FAIL gridInfo дал " << gny << "x" << gnz << " вместо " << sny
                      << "x" << snz << '\n';
            ++failures;
        }

        // Косинусная ДН: ширина луча берётся из q (F = cos^q θ), а не из
        // полей «Ширина луча». В размер области идёт полуширина по уровню
        // 1/e: arccos(e^(−1/q)) — при q = 2 это 52.7°, а не 32.8° по −3 дБ.
        QVariantMap cosWide = g;
        cosWide[QStringLiteral("antennaPattern")] = QStringLiteral("cosine");
        cosWide[QStringLiteral("cosinePower")] = 2.0;
        cosWide[QStringLiteral("beamWidthYDeg")] = 1.0; // должно игнорироваться
        cosWide[QStringLiteral("beamWidthZDeg")] = 1.0;
        QVariantMap cosNarrow = cosWide;
        cosNarrow[QStringLiteral("cosinePower")] = 10.0;

        const double cosSpanWide =
            backend.suggestGrid(cosWide).value(QStringLiteral("targetSpanY")).toDouble();
        const double cosSpanNarrow =
            backend.suggestGrid(cosNarrow).value(QStringLiteral("targetSpanY")).toDouble();
        const double cosSpanGauss = sg.value(QStringLiteral("targetSpanY")).toDouble();

        constexpr double kPiTest = 3.14159265358979323846;
        const double halfWideDeg = std::acos(std::exp(-1.0 / 2.0)) * 180.0 / kPiTest;
        const double halfWideMinus3Deg = std::acos(std::pow(2.0, -0.25)) * 180.0 / kPiTest;
        const double cosFresnel = 0.5 * std::sqrt(lambda * 180.0);
        const double cosSpanExpected =
            2.0 * (180.0 * std::tan(halfWideDeg * kPiTest / 180.0) + cosFresnel) +
            2.0 * 16.0 * (lambda / 6.0);
        const double cosSpanMinus3 =
            2.0 * (180.0 * std::tan(halfWideMinus3Deg * kPiTest / 180.0) + cosFresnel) +
            2.0 * 16.0 * (lambda / 6.0);
        if (!(std::abs(cosSpanWide - cosSpanExpected) < 1.0 && cosSpanWide > cosSpanMinus3 + 1.0 &&
              cosSpanWide > cosSpanNarrow && cosSpanNarrow > cosSpanGauss)) {
            std::cout << "grid:    FAIL ширина по q: " << cosSpanWide << " / " << cosSpanNarrow
                      << " / " << cosSpanGauss << " (ожидалось ~" << cosSpanExpected << ")\n";
            ++failures;
        }

        // Узкая ДН: главной становится перетяжка источника w0 = λ/(π·θ).
        // При 0.5° на 1 ГГц w0 ≈ 10.9 м, поэтому область 25.6 м уже мала,
        // и авто-сетка должна расширить её «по апертуре источника».
        QVariantMap narrow = g;
        narrow[QStringLiteral("beamWidthYDeg")] = 0.5;
        narrow[QStringLiteral("beamWidthZDeg")] = 0.5;
        narrow[QStringLiteral("targetSpanY")] = 25.6;
        narrow[QStringLiteral("targetHeightZ")] = 25.6;
        const QVariantMap narrowGrid = backend.suggestGrid(narrow);
        const double narrowSpanY = narrowGrid.value(QStringLiteral("targetSpanY")).toDouble();
        const double thetaRad = 0.5 * kPiTest / 180.0;
        const double narrowW0 = lambda / (kPiTest * thetaRad);
        const double narrowNeeded = 2.0 * 2.0 * narrowW0 + 2.0 * 16.0 * (lambda / 6.0);
        const bool narrowOk =
            narrowSpanY > narrowNeeded - 1.0 &&
            narrowGrid.value(QStringLiteral("note")).toString().contains(QStringLiteral("апертур"));
        if (!narrowOk) {
            std::cout << "grid:    FAIL перетяжка источника: spanY = " << narrowSpanY
                      << " м, нужно ≈ " << narrowNeeded << " м, w0 = " << narrowW0 << " м\n";
            ++failures;
        }

        // «Черновик» на типовом холме остаётся черновым: под наклон рельефа
        // не уплотняется, целевые поперечные шаги — λ/4 (фактические могут
        // отличаться из-за округления до степени двойки: мельче или, при
        // небольшом превышении, до 5 % крупнее — чтобы не удваивать сетку),
        // шаг по X — 2λ.
        constexpr double kGridSlack = 1.05;
        QVariantMap draft;
        draft[QStringLiteral("frequencyMHz")] = 1000.0;
        draft[QStringLiteral("xMax")] = 180.0;
        draft[QStringLiteral("beamWidthYDeg")] = 6.0;
        draft[QStringLiteral("beamWidthZDeg")] = 4.0;
        draft[QStringLiteral("antennaHeight")] = 10.0;
        draft[QStringLiteral("terrainKind")] = QStringLiteral("hill");
        draft[QStringLiteral("terrainAmplitude")] = 5.0;
        draft[QStringLiteral("hillWidth")] = 6.0;
        draft[QStringLiteral("hillWidthX")] = 45.0;
        draft[QStringLiteral("targetSpanY")] = 64.0;
        draft[QStringLiteral("targetHeightZ")] = 32.0;
        draft[QStringLiteral("autoPml")] = 1;
        draft[QStringLiteral("pmlWidth")] = 24;
        draft[QStringLiteral("pmlTargetDb")] = -60.0;
        draft[QStringLiteral("quality")] = QStringLiteral("draft");
        const QVariantMap dg = backend.suggestGrid(draft);
        const double ddy = dg.value(QStringLiteral("dy")).toDouble();
        const double ddz = dg.value(QStringLiteral("dz")).toDouble();
        const double ddx = dg.value(QStringLiteral("dx")).toDouble();
        const int dny = dg.value(QStringLiteral("ny")).toInt();
        const int dnz = dg.value(QStringLiteral("nz")).toInt();
        const int dsteps = dg.value(QStringLiteral("steps")).toInt();
        const QString dnote = dg.value(QStringLiteral("note")).toString();
        const bool draftOk = ddy > 0.0 && ddy <= lambda / 4.0 * kGridSlack + 1.0e-9 && ddz > 0.0 &&
                             ddz <= lambda / 4.0 * kGridSlack + 1.0e-9 && ddx > 1.9 * lambda &&
                             ddx <= 2.0 * lambda + 1.0e-9 && dny <= 1024 && dnz <= 1024 &&
                             dsteps <= 320 && !dnote.contains(QStringLiteral("уплотнён")) &&
                             dnote.contains(QStringLiteral("2.0λ"));
        if (!draftOk) {
            std::cout << "grid:    FAIL «Черновик» не следует целевым шагам: dy=" << ddy
                      << ", dz=" << ddz << ", dx=" << ddx << ", " << dny << "x" << dnz
                      << ", шагов=" << dsteps << ", note=" << dnote.toStdString() << '\n';
            ++failures;
        }

        // «Черновик» + широкоугольная коррекция + авто-PML: запас 1.5 по
        // PML не должен через округление до степени двойки раздувать сетку
        // до 2048×1024. После нескольких итераций авто-PML шаг остаётся
        // в пределах λ/4, а размеры — не больше 1024×1024.
        QVariantMap draftWide = draft;
        draftWide[QStringLiteral("wideAngle")] = 1;
        const QVariantMap dwg = backend.suggestGrid(draftWide);
        const double wdy = dwg.value(QStringLiteral("dy")).toDouble();
        const double wdz = dwg.value(QStringLiteral("dz")).toDouble();
        const int wny = dwg.value(QStringLiteral("ny")).toInt();
        const int wnz = dwg.value(QStringLiteral("nz")).toInt();
        const bool draftWideOk =
            wdy > 0.0 && wdz > 0.0 && wdy <= lambda / 4.0 * kGridSlack + 1.0e-9 &&
            wdz <= lambda / 4.0 * kGridSlack + 1.0e-9 && wny <= 1024 && wnz <= 1024;
        if (!draftWideOk) {
            std::cout << "grid:    FAIL «Черновик» с широкоугольной коррекцией раздут: dy=" << wdy
                      << ", dz=" << wdz << ", " << wny << "x" << wnz
                      << ", note=" << dwg.value(QStringLiteral("note")).toString().toStdString()
                      << '\n';
            ++failures;
        }

        // Отражения от объекта не уплотняют «Черновик»: сетка должна
        // оставаться той же, что и при одном проходе (иначе переход λ/4→λ/5
        // перескакивает через степень двойки и замедляет расчёт в разы).
        // Рабочие пресеты («Обычная» λ/6, «Точная» λ/10) и так ≤ λ/5.
        QVariantMap draftRefl = draft;
        draftRefl[QStringLiteral("objectEnabled")] = 1;
        draftRefl[QStringLiteral("objectReflectionPasses")] = 2;
        const QVariantMap drg = backend.suggestGrid(draftRefl);
        const double rdy = drg.value(QStringLiteral("dy")).toDouble();
        const double rdz = drg.value(QStringLiteral("dz")).toDouble();
        const int rny = drg.value(QStringLiteral("ny")).toInt();
        const int rnz = drg.value(QStringLiteral("nz")).toInt();
        QVariantMap draftObj1 = draftRefl;
        draftObj1[QStringLiteral("objectReflectionPasses")] = 1;
        const QVariantMap d1g = backend.suggestGrid(draftObj1);
        const double oneDy = d1g.value(QStringLiteral("dy")).toDouble();
        const double oneDz = d1g.value(QStringLiteral("dz")).toDouble();
        const bool reflCapOk =
            rdy > 0.0 && rdz > 0.0 && rdy <= lambda / 4.0 * kGridSlack + 1.0e-9 &&
            rdz <= lambda / 4.0 * kGridSlack + 1.0e-9 && std::abs(rdy - oneDy) < 1.0e-12 &&
            std::abs(rdz - oneDz) < 1.0e-12 && rny == d1g.value(QStringLiteral("ny")).toInt() &&
            rnz == d1g.value(QStringLiteral("nz")).toInt();
        if (!reflCapOk) {
            std::cout << "grid:    FAIL «Черновик» уплотняется при отражениях: dy=" << rdy
                      << ", dz=" << rdz << " (" << rny << "x" << rnz
                      << "), без отражений dy=" << oneDy << ", dz=" << oneDz << "\n";
            ++failures;
        }

        // Единый множитель времени для авто-сетки и подсказки: 1.5 для двух
        // проходов и 2 для трёх (дополнительные проходы короче и без
        // уточнения сетки), а не число проходов.
        const double reflMult2 = drg.value(QStringLiteral("reflectionTimeMultiplier")).toDouble();
        const double reflMult1 = d1g.value(QStringLiteral("reflectionTimeMultiplier")).toDouble();
        QVariantMap draftRefl3 = draftRefl;
        draftRefl3[QStringLiteral("objectReflectionPasses")] = 3;
        const QVariantMap drg3 = backend.suggestGrid(draftRefl3);
        const double reflMult3 = drg3.value(QStringLiteral("reflectionTimeMultiplier")).toDouble();
        const QString reflNote = drg.value(QStringLiteral("note")).toString();
        const QString reflNote3 = drg3.value(QStringLiteral("note")).toString();
        const QVariantMap reflAdvice = backend.advise(draftRefl);
        const QVariantMap reflAdvice3 = backend.advise(draftRefl3);
        const double advMult2 =
            reflAdvice.value(QStringLiteral("objectReflectionTimeMultiplier")).toDouble();
        const double advMult3 =
            reflAdvice3.value(QStringLiteral("objectReflectionTimeMultiplier")).toDouble();
        const QString advInfo = reflAdvice.value(QStringLiteral("objectInfo")).toString();
        const QString advInfo3 = reflAdvice3.value(QStringLiteral("objectInfo")).toString();
        const bool reflTimeOk =
            std::abs(reflMult1 - 1.0) < 1.0e-12 && std::abs(reflMult2 - 1.5) < 1.0e-12 &&
            std::abs(reflMult3 - 2.0) < 1.0e-12 && std::abs(advMult2 - 1.5) < 1.0e-12 &&
            std::abs(advMult3 - 2.0) < 1.0e-12 && reflNote.contains(QStringLiteral("время ×1.5")) &&
            reflNote3.contains(QStringLiteral("время ×2")) &&
            reflNote3.contains(QStringLiteral("пропускается")) &&
            advInfo.contains(QStringLiteral("×1.5")) && advInfo3.contains(QStringLiteral("×2")) &&
            advInfo3.contains(QStringLiteral("проход 3"));
        if (!reflTimeOk) {
            std::cout << "grid:    FAIL множитель времени отражений: сетка " << reflMult1 << " / "
                      << reflMult2 << " / " << reflMult3 << ", подсказка " << advMult2 << " / "
                      << advMult3 << '\n'
                      << "         note2=" << reflNote.toStdString() << '\n'
                      << "         note3=" << reflNote3.toStdString() << '\n'
                      << "         info2=" << advInfo.toStdString() << '\n'
                      << "         info3=" << advInfo3.toStdString() << '\n';
            ++failures;
        }

        // Авто-режим проходов: оценка времени — верхняя (до 8 проходов),
        // тексты подсказок и авто-сетки должны явно называть режим «авто».
        QVariantMap draftAuto = draftRefl;
        draftAuto[QStringLiteral("objectReflectionPasses")] = 0;
        const QVariantMap drgAuto = backend.suggestGrid(draftAuto);
        const QVariantMap advAuto = backend.advise(draftAuto);
        const double autoMult =
            drgAuto.value(QStringLiteral("reflectionTimeMultiplier")).toDouble();
        const double advAutoMult =
            advAuto.value(QStringLiteral("objectReflectionTimeMultiplier")).toDouble();
        const QString autoNote = drgAuto.value(QStringLiteral("note")).toString();
        const QString autoInfo = advAuto.value(QStringLiteral("objectInfo")).toString();
        const bool autoOk =
            std::abs(autoMult - 4.5) < 1.0e-12 && std::abs(advAutoMult - 4.5) < 1.0e-12 &&
            autoNote.contains(QStringLiteral("авто")) && autoInfo.contains(QStringLiteral("авто"));
        if (!autoOk) {
            std::cout << "grid:    FAIL оценка/подсказка авто-проходов: сетка " << autoMult
                      << ", подсказка " << advAutoMult << '\n'
                      << "         note=" << autoNote.toStdString() << '\n'
                      << "         info=" << autoInfo.toStdString() << '\n';
            ++failures;
        }

        // Список объектов "objects" главнее плоских ключей: два объекта,
        // у одного отражения 2 прохода — множитель времени ×1.5 и в
        // авто-сетке, и в подсказке, хотя плоский objectEnabled = 0.
        QVariantMap objItem1;
        objItem1[QStringLiteral("enabled")] = true;
        objItem1[QStringLiteral("shape")] = QStringLiteral("box");
        objItem1[QStringLiteral("centerX")] = 90.0;
        objItem1[QStringLiteral("centerY")] = 0.0;
        objItem1[QStringLiteral("sizeX")] = 20.0;
        objItem1[QStringLiteral("sizeY")] = 16.0;
        objItem1[QStringLiteral("sizeZ")] = 15.0;
        objItem1[QStringLiteral("epsR")] = 4.0;
        objItem1[QStringLiteral("sigma")] = 0.0;
        objItem1[QStringLiteral("reflectionPasses")] = 1;
        QVariantMap objItem2 = objItem1;
        objItem2[QStringLiteral("centerX")] = 140.0;
        objItem2[QStringLiteral("reflectionPasses")] = 2;
        QVariantList objList;
        objList << objItem1 << objItem2;
        QVariantMap listParams = draft;
        listParams[QStringLiteral("objectEnabled")] = 0;
        listParams[QStringLiteral("objectReflectionPasses")] = 1;
        listParams[QStringLiteral("objects")] = objList;
        const QVariantMap listGrid = backend.suggestGrid(listParams);
        const QVariantMap listAdvice = backend.advise(listParams);
        const double listGridMult =
            listGrid.value(QStringLiteral("reflectionTimeMultiplier")).toDouble();
        const double listAdviceMult =
            listAdvice.value(QStringLiteral("objectReflectionTimeMultiplier")).toDouble();
        const QString listInfo = listAdvice.value(QStringLiteral("objectInfo")).toString();
        const bool listOk = std::abs(listGridMult - 1.5) < 1.0e-12 &&
                            std::abs(listAdviceMult - 1.5) < 1.0e-12 &&
                            listInfo.contains(QStringLiteral("×1.5"));
        if (!listOk) {
            std::cout << "grid:    FAIL список объектов: сетка " << listGridMult << ", подсказка "
                      << listAdviceMult << ", info=" << listInfo.toStdString() << '\n';
            ++failures;
        }

        // Тоннель из списка разбирается из коротких ключей, а тонкая стенка
        // даёт подсказку об автоуточнении сетки.
        QVariantMap tunnelItem = objItem1;
        tunnelItem[QStringLiteral("shape")] = QStringLiteral("tunnel");
        tunnelItem[QStringLiteral("tunnelLength")] = 20.0;
        tunnelItem[QStringLiteral("tunnelHeight")] = 6.0;
        tunnelItem[QStringLiteral("archWidth")] = 6.0;
        tunnelItem[QStringLiteral("archHeight")] = 2.5;
        tunnelItem[QStringLiteral("wallThickness")] = 0.5;
        tunnelItem[QStringLiteral("foundation")] = true;
        QVariantMap tunnelParams = draft;
        tunnelParams[QStringLiteral("objects")] = QVariantList{tunnelItem};
        const QVariantMap tunnelAdvice = backend.advise(tunnelParams);
        const QString tunnelInfo = tunnelAdvice.value(QStringLiteral("objectInfo")).toString();
        const bool tunnelOk = tunnelAdvice.value(QStringLiteral("ok")).toBool() &&
                              tunnelInfo.contains(QStringLiteral("уточняется")) &&
                              tunnelInfo.contains(QStringLiteral("Фундамент по рельефу"));
        if (!tunnelOk) {
            std::cout << "grid:    FAIL тоннель в подсказке: ok="
                      << tunnelAdvice.value(QStringLiteral("ok")).toBool()
                      << ", info=" << tunnelInfo.toStdString() << '\n';
            ++failures;
        }
        const QVariantMap tunnelGrid = backend.suggestGrid(tunnelParams);
        const double tunnelWork =
            tunnelGrid.value(QStringLiteral("objectWorkMultiplier")).toDouble();
        if (!(tunnelGrid.value(QStringLiteral("estSec")).toDouble() > 0.0) || !(tunnelWork > 2.0) ||
            !std::isfinite(tunnelWork)) {
            std::cout << "grid:    FAIL тоннель не утяжелил оценку времени: work=" << tunnelWork
                      << ", estSec=" << tunnelGrid.value(QStringLiteral("estSec")).toDouble()
                      << '\n';
            ++failures;
        }

        // МКД «свечка» из списка: этажность, потолок, остекление и число
        // оконных стен разбираются, а подсказка учитывает тонкие стены и
        // фундамент.
        QVariantMap towerItem = objItem1;
        towerItem[QStringLiteral("shape")] = QStringLiteral("tower");
        towerItem[QStringLiteral("sizeX")] = 12.0;
        towerItem[QStringLiteral("sizeY")] = 12.0;
        towerItem[QStringLiteral("floors")] = 12;
        towerItem[QStringLiteral("ceilingHeight")] = 3.0;
        towerItem[QStringLiteral("wallThickness")] = 0.3;
        towerItem[QStringLiteral("glazing")] = QStringLiteral("double");
        towerItem[QStringLiteral("windowWalls")] = 3;
        towerItem[QStringLiteral("foundation")] = true;
        QVariantMap towerParams = draft;
        towerParams[QStringLiteral("objects")] = QVariantList{towerItem};
        const QVariantMap towerAdvice = backend.advise(towerParams);
        const QString towerInfo = towerAdvice.value(QStringLiteral("objectInfo")).toString();
        const bool towerOk = towerAdvice.value(QStringLiteral("ok")).toBool() &&
                             towerInfo.contains(QStringLiteral("Фундамент по рельефу")) &&
                             towerInfo.contains(QStringLiteral("уточняется"));
        if (!towerOk) {
            std::cout << "grid:    FAIL МКД в подсказке: ok="
                      << towerAdvice.value(QStringLiteral("ok")).toBool()
                      << ", info=" << towerInfo.toStdString() << '\n';
            ++failures;
        }
        const QVariantMap towerGrid = backend.suggestGrid(towerParams);
        if (!(towerGrid.value(QStringLiteral("estSec")).toDouble() > 0.0) ||
            !std::isfinite(towerGrid.value(QStringLiteral("objectWorkMultiplier")).toDouble())) {
            std::cout << "grid:    FAIL МКД не учтён в оценке времени\n";
            ++failures;
        }

        // Пирамида из списка объектов: короткие ключи усечения (в процентах)
        // и скругления (в метрах) разбираются, backend принимает форму.
        QVariantMap pyramidItem = objItem1;
        pyramidItem[QStringLiteral("shape")] = QStringLiteral("pyramid");
        pyramidItem[QStringLiteral("sizeX")] = 24.0;
        pyramidItem[QStringLiteral("sizeY")] = 24.0;
        pyramidItem[QStringLiteral("sizeZ")] = 6.0;
        pyramidItem[QStringLiteral("pyramidTruncation")] = 20.0;
        pyramidItem[QStringLiteral("roundRadius")] = 0.75;
        const pwe::ObjectConfig pyrCfg =
            terrainparams::objectConfigFromItem(pyramidItem, 1);
        const bool pyrParseOk =
            pyrCfg.shape == pwe::ObjectShape::Pyramid &&
            std::abs(pyrCfg.pyramidTopFraction - 0.2) < 1.0e-12 &&
            std::abs(pyrCfg.roundRadius - 0.75) < 1.0e-12 &&
            std::abs(pyrCfg.sizeX - 24.0) < 1.0e-12;
        QVariantMap pyramidParams = draft;
        pyramidParams[QStringLiteral("objects")] = QVariantList{pyramidItem};
        const QVariantMap pyrAdvice = backend.advise(pyramidParams);
        if (!pyrParseOk || !pyrAdvice.value(QStringLiteral("ok")).toBool()) {
            std::cout << "grid:    FAIL пирамида-объект: parse=" << pyrParseOk
                      << ", ok=" << pyrAdvice.value(QStringLiteral("ok")).toBool() << '\n';
            ++failures;
        }

        // Высокий МКД не должен заходить в верхний PML: авто-сетка обязана
        // сама увеличить Z по габариту здания, а подсказка — не просить
        // вручную расширить область. Сценарий повторяет сеанс
        // «мкд_свечка.pwe.json»: 9 этажей по 3 м, стены/перекрытия 0.5 м,
        // полная высота 32 м при целевой высоте области тоже 32 м.
        QVariantMap towerTallItem = towerItem;
        towerTallItem[QStringLiteral("centerX")] = 90.0;
        towerTallItem[QStringLiteral("centerY")] = 0.0;
        towerTallItem[QStringLiteral("baseZ")] = 0.0;
        towerTallItem[QStringLiteral("sizeX")] = 20.0;
        towerTallItem[QStringLiteral("sizeY")] = 16.0;
        towerTallItem[QStringLiteral("floors")] = 9;
        towerTallItem[QStringLiteral("ceilingHeight")] = 3.0;
        towerTallItem[QStringLiteral("wallThickness")] = 0.5;
        towerTallItem[QStringLiteral("glazing")] = QStringLiteral("double");
        towerTallItem[QStringLiteral("windowWalls")] = 2;
        QVariantMap towerTall = draft;
        towerTall[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        towerTall[QStringLiteral("terrainAmplitude")] = 0.0;
        towerTall[QStringLiteral("targetHeightZ")] = 32.0;
        towerTall[QStringLiteral("wideAngle")] = 1;
        towerTall[QStringLiteral("objects")] = QVariantList{towerTallItem};
        const QVariantMap tallGrid = backend.suggestGrid(towerTall);
        const double tallSpanZ = tallGrid.value(QStringLiteral("targetHeightZ")).toDouble();
        const QString tallNote = tallGrid.value(QStringLiteral("note")).toString();
        if (!(tallSpanZ > 32.0) || !tallNote.contains(QStringLiteral("по высоте объекта"))) {
            std::cout << "grid:    FAIL авто-сетка не учла высоту МКД: spanZ=" << tallSpanZ
                      << ", note=" << tallNote.toStdString() << '\n';
            ++failures;
        }
        towerTall[QStringLiteral("ny")] = tallGrid.value(QStringLiteral("ny"));
        towerTall[QStringLiteral("nz")] = tallGrid.value(QStringLiteral("nz"));
        towerTall[QStringLiteral("dy")] = tallGrid.value(QStringLiteral("dy"));
        towerTall[QStringLiteral("dz")] = tallGrid.value(QStringLiteral("dz"));
        towerTall[QStringLiteral("dx")] = tallGrid.value(QStringLiteral("dx"));
        const QVariantMap tallAdvice = backend.advise(towerTall);
        if (tallAdvice.value(QStringLiteral("objectWarning")).toBool() ||
            tallAdvice.value(QStringLiteral("objectInPml")).toBool()) {
            std::cout << "grid:    FAIL МКД заходит в PML после авто-сетки: note="
                      << tallAdvice.value(QStringLiteral("objectNote")).toString().toStdString()
                      << '\n';
            ++failures;
        }

        // Крутая пирамида: авто-сетка должна уплотнить шаг под наклон.
        // Без этого шаг задаётся только лучом и высотой, и крутая грань
        // считается на слишком грубой сетке.
        QVariantMap steep;
        steep[QStringLiteral("frequencyMHz")] = 1000.0;
        steep[QStringLiteral("xMax")] = 180.0;
        steep[QStringLiteral("beamWidthYDeg")] = 6.0;
        steep[QStringLiteral("beamWidthZDeg")] = 4.0;
        steep[QStringLiteral("antennaHeight")] = 10.0;
        steep[QStringLiteral("terrainKind")] = QStringLiteral("pyramid");
        steep[QStringLiteral("terrainAmplitude")] = 15.0;
        steep[QStringLiteral("hillWidthX")] = 10.0;
        steep[QStringLiteral("hillWidth")] = 5.0;
        steep[QStringLiteral("pyramidTruncation")] = 0.0;
        steep[QStringLiteral("pmlWidth")] = 16;
        steep[QStringLiteral("quality")] = QStringLiteral("normal");
        const QVariantMap steepGrid = backend.suggestGrid(steep);
        const double steepDy = steepGrid.value(QStringLiteral("dy")).toDouble();
        const double steepDx = steepGrid.value(QStringLiteral("dx")).toDouble();
        const bool steepNote =
            steepGrid.value(QStringLiteral("note")).toString().contains(QStringLiteral("уплотнён"));
        if (!(steepDy < lambda / 6.0 && steepDx < lambda / 4.0 && steepNote)) {
            std::cout << "grid:    FAIL крутая пирамида не уплотнена: dy=" << steepDy
                      << ", dx=" << steepDx << ", note="
                      << steepGrid.value(QStringLiteral("note")).toString().toStdString() << '\n';
            ++failures;
        }

        // Авто-сетка резервирует слой по тем же настройкам, что уйдут в
        // расчёт: широкоугольная коррекция требует запас 1.5 по неперам.
        // Если его не учесть, advise/решатель выберут слой в 1.5 раза толще,
        // съедят рабочую область и предупредят об обрезке луча — при
        // включённой авто-сетке это выглядит как её отказ.
        QVariantMap wide;
        wide[QStringLiteral("frequencyMHz")] = 1000.0;
        wide[QStringLiteral("xMax")] = 180.0;
        wide[QStringLiteral("beamWidthYDeg")] = 6.0;
        wide[QStringLiteral("beamWidthZDeg")] = 4.0;
        wide[QStringLiteral("elevationDeg")] = 0.0;
        wide[QStringLiteral("antennaHeight")] = 10.0;
        wide[QStringLiteral("terrainKind")] = QStringLiteral("hill");
        wide[QStringLiteral("terrainAmplitude")] = 5.0;
        wide[QStringLiteral("hillWidth")] = 6.0;
        wide[QStringLiteral("wideAngle")] = 1;
        wide[QStringLiteral("autoPml")] = 1;
        wide[QStringLiteral("pmlWidth")] = 24;
        wide[QStringLiteral("pmlTargetDb")] = -60.0;
        wide[QStringLiteral("targetSpanY")] = 25.6;
        wide[QStringLiteral("targetHeightZ")] = 25.6;
        wide[QStringLiteral("quality")] = QStringLiteral("normal");

        QVariantMap noWide = wide;
        noWide[QStringLiteral("wideAngle")] = 0;
        const double spanZWide =
            backend.suggestGrid(wide).value(QStringLiteral("targetHeightZ")).toDouble();
        const double spanZPlain =
            backend.suggestGrid(noWide).value(QStringLiteral("targetHeightZ")).toDouble();

        const QVariantMap wg = backend.suggestGrid(wide);
        QVariantMap wideAdvice = wide;
        wideAdvice[QStringLiteral("ny")] = wg.value(QStringLiteral("ny"));
        wideAdvice[QStringLiteral("nz")] = wg.value(QStringLiteral("nz"));
        wideAdvice[QStringLiteral("dy")] = wg.value(QStringLiteral("dy"));
        wideAdvice[QStringLiteral("dz")] = wg.value(QStringLiteral("dz"));
        wideAdvice[QStringLiteral("wideAngle")] = 1;
        wideAdvice[QStringLiteral("pmlStrength")] = 3.0;
        wideAdvice[QStringLiteral("slices")] = QStringLiteral("40, 90, 180");
        const QString wideNote =
            backend.advise(wideAdvice).value(QStringLiteral("note")).toString();
        const bool wideOk = spanZWide > spanZPlain + 1.0e-6 &&
                            !wideNote.contains(QStringLiteral("Луч на конце трассы"));
        if (!wideOk) {
            std::cout << "grid:    FAIL широкоугольный слой не зарезервирован: Z " << spanZWide
                      << " / " << spanZPlain << ", " << wideNote.toStdString() << '\n';
            ++failures;
        }

        // Ручная сетка 25.6 м при 0.5°: видимая полуширина 11.2 м меньше
        // перетяжки 10.9 м с запасом 2·w0 — advise должен предупредить.
        QVariantMap narrowManual = narrow;
        narrowManual[QStringLiteral("ny")] = 256;
        narrowManual[QStringLiteral("nz")] = 128;
        narrowManual[QStringLiteral("dy")] = 0.1;
        narrowManual[QStringLiteral("dz")] = 0.1;
        const QVariantMap narrowAdvice = backend.advise(narrowManual);
        if (!narrowAdvice.value(QStringLiteral("note"))
                 .toString()
                 .contains(QStringLiteral("Апертура источника"))) {
            std::cout << "grid:    FAIL перетяжка источника не отмечена в advise\n";
            ++failures;
        }

        // Ручной режим: цель 40 м при dy = 0.1 требует 400 узлов; ближайший
        // допустимый размер 2^k · 3^l — 432 (ширина 43.1 м). Округление
        // вверх гарантирует «не меньше целевой» и не перескакивает на 512.
        const QVariantMap manual = backend.gridInfo(40.0, 25.6, 0.1, 0.1, 16, false);
        const bool manualOk = manual.value(QStringLiteral("ny")).toInt() == 432 &&
                              manual.value(QStringLiteral("nz")).toInt() == 256 &&
                              manual.value(QStringLiteral("spanY")).toDouble() > 40.0 &&
                              manual.value(QStringLiteral("warning")).toString().isEmpty();
        if (!manualOk) {
            std::cout << "grid:    FAIL ручная цель 40 м -> "
                      << manual.value(QStringLiteral("summary")).toString().toStdString() << '\n';
            ++failures;
        }

        // Авто-PML может занять до 24 узлов: видимая часть должна считаться
        // по этой границе, а не по ручным 16. На маленькой сетке верхняя
        // граница упирается в её геометрию, поэтому ложного «PML занимает всё»
        // быть не должно.
        const QVariantMap autoGrid = backend.gridInfo(40.0, 25.6, 0.1, 0.1, 16, true);
        const QVariantMap tinyAuto = backend.gridInfo(1.0, 1.0, 0.1, 0.1, 16, true);
        const bool autoVisibleOk = autoGrid.value(QStringLiteral("visibleY")).toDouble() + 1.0e-9 <
                                       manual.value(QStringLiteral("visibleY")).toDouble() &&
                                   autoGrid.value(QStringLiteral("visibleY")).toDouble() > 0.0 &&
                                   autoGrid.value(QStringLiteral("warning")).toString().isEmpty();
        const bool tinyAutoOk = tinyAuto.value(QStringLiteral("ny")).toInt() == 16 &&
                                tinyAuto.value(QStringLiteral("nz")).toInt() == 16 &&
                                tinyAuto.value(QStringLiteral("visibleY")).toDouble() > 0.0 &&
                                tinyAuto.value(QStringLiteral("visibleZ")).toDouble() > 0.0 &&
                                tinyAuto.value(QStringLiteral("warning")).toString().isEmpty();
        if (!autoVisibleOk || !tinyAutoOk) {
            std::cout << "grid:    FAIL авто-PML в gridInfo: auto " << autoVisibleOk << ", tiny "
                      << tinyAutoOk << " -> "
                      << tinyAuto.value(QStringLiteral("summary")).toString().toStdString() << '\n';
            ++failures;
        }

        // Цель 100 м при dy = 0.01 требует 10000 узлов — больше любого
        // аппаратного предела, значит должно быть предупреждение.
        const QVariantMap capped = backend.gridInfo(100.0, 25.6, 0.01, 0.1, 16, false);
        const bool cappedOk = capped.value(QStringLiteral("ny")).toInt() == backend.maxNy() &&
                              capped.value(QStringLiteral("spanY")).toDouble() < 100.0 &&
                              !capped.value(QStringLiteral("warning")).toString().isEmpty();
        if (!cappedOk) {
            std::cout << "grid:    FAIL предел Ny не отмечен предупреждением: "
                      << capped.value(QStringLiteral("summary")).toString().toStdString() << '\n';
            ++failures;
        }

        // Пределы сетки по памяти: допустимые размеры 2^k · 3^l, не меньше 16.
        // Жёстких потолков 8192×4096 нет — предел задаёт только бюджет ОЗУ.
        const int mny = backend.maxNy();
        const int mnz = backend.maxNz();
        const QVariantMap atCap = backend.gridInfo(1.0e6, 1.0e6, 1.0e-4, 1.0e-4, 16, false);
        const bool limitsOk =
            pwe::isSmoothGridSize(mny) && pwe::isSmoothGridSize(mnz) && mny >= 16 && mnz >= 16 &&
            mny == mnz && gi.value(QStringLiteral("maxNy")).toInt() == mny &&
            gi.value(QStringLiteral("maxNz")).toInt() == mnz &&
            atCap.value(QStringLiteral("ny")).toInt() == mny &&
            atCap.value(QStringLiteral("nz")).toInt() == mnz && !backend.memoryNote().isEmpty();
        if (!limitsOk) {
            std::cout << "grid:    FAIL пределы по памяти: Ny <= " << mny << ", Nz <= " << mnz
                      << ", gridInfo дал " << atCap.value(QStringLiteral("ny")).toInt() << 'x'
                      << atCap.value(QStringLiteral("nz")).toInt() << '\n';
            ++failures;
        }
        std::cout << "memory:  " << backend.memoryNote().toStdString() << '\n';

        // Предел должен реально следовать за бюджетом, а не быть константой:
        // 64 МБ / ~416 Б на ячейку → сторона ≈ 401 → ближайший 2^k·3^l = 384.
        qputenv("PWE_MEMORY_BUDGET_MB", "64");
        FieldBackend small;
        qunsetenv("PWE_MEMORY_BUDGET_MB");
        const QVariantMap smallAtCap = small.gridInfo(1.0e6, 1.0e6, 1.0e-4, 1.0e-4, 16, false);
        if (small.maxNy() != 384 || small.maxNz() != 384 ||
            smallAtCap.value(QStringLiteral("ny")).toInt() != 384 ||
            smallAtCap.value(QStringLiteral("nz")).toInt() != 384 ||
            !small.memoryNote().contains(QStringLiteral("384 × 384"))) {
            std::cout << "grid:    FAIL бюджет 64 МБ дал " << small.maxNy() << 'x' << small.maxNz()
                      << ", gridInfo — " << smallAtCap.value(QStringLiteral("ny")).toInt() << 'x'
                      << smallAtCap.value(QStringLiteral("nz")).toInt() << '\n';
            ++failures;
        }
        std::cout << "memory:  " << small.memoryNote().toStdString() << '\n';

        // Сетка сверх бюджета памяти не должна запускаться: сразу ошибка,
        // без выделения массивов и без перехода в состояние «выполняется».
        // Бюджет задаём фиксированным, чтобы тест не зависел от ОЗУ машины
        // (на 128 ГБ такая сетка по памяти формально допустима).
        qputenv("PWE_MEMORY_BUDGET_MB", "64");
        FieldBackend probe;
        qunsetenv("PWE_MEMORY_BUDGET_MB");
        QVariantMap huge;
        huge[QStringLiteral("ny")] = 16384;
        huge[QStringLiteral("nz")] = 8192;
        huge[QStringLiteral("xMax")] = 10.0;
        huge[QStringLiteral("slices")] = QStringLiteral("10");
        probe.start(huge);
        if (probe.running() || probe.errorText().isEmpty() ||
            !probe.errorText().contains(QStringLiteral("предел по памяти"))) {
            std::cout << "grid:    FAIL запуск сверх бюджета памяти: running=" << probe.running()
                      << ", error='" << probe.errorText().toStdString() << "'\n";
            ++failures;
        }

        // Сетка и срезы входят в один бюджет: 512×512 при бюджете 64 МБ
        // уже превышает предел по памяти и не запускается.
        QVariantMap manySlices;
        manySlices[QStringLiteral("ny")] = 512;
        manySlices[QStringLiteral("nz")] = 512;
        manySlices[QStringLiteral("xMax")] = 100.0;
        QStringList ranges;
        for (int i = 0; i < 32; ++i)
            ranges << QString::number(i);
        manySlices[QStringLiteral("slices")] = ranges.join(QStringLiteral(", "));
        small.start(manySlices);
        if (small.running() || small.errorText().isEmpty() ||
            !small.errorText().contains(QStringLiteral("бюджет"))) {
            std::cout << "grid:    FAIL срезы не учтены в бюджете: running=" << small.running()
                      << ", error='" << small.errorText().toStdString() << "'\n";
            ++failures;
        }

        // Таблицы, которые backend отдаёт QML: типы рельефа и величины среза.
        // Ключи не повторяются, у каждого есть подпись, а разбор ключа даёт
        // тот же тип, что и строка таблицы, — иначе список в интерфейсе и
        // расчёт разошлись бы молча.
        const QVariantList kinds = backend.terrainKinds();
        const QVariantList modes = backend.displayModes();
        auto tableOk = [](const QVariantList& table, int expected) {
            if (table.size() != expected)
                return false;
            QStringList keys;
            for (const QVariant& v : table) {
                const QVariantMap m = v.toMap();
                const QString key = m.value(QStringLiteral("key")).toString();
                if (key.isEmpty() || m.value(QStringLiteral("title")).toString().isEmpty() ||
                    keys.contains(key))
                    return false;
                keys << key;
            }
            return true;
        };
        std::vector<int> kindValues;
        for (const QVariant& v : kinds)
            kindValues.push_back(static_cast<int>(
                terrainparams::kindFromKey(v.toMap().value(QStringLiteral("key")).toString())));
        bool kindsDistinct = true;
        for (size_t i = 0; i < kindValues.size(); ++i) {
            for (size_t j = i + 1; j < kindValues.size(); ++j)
                kindsDistinct = kindsDistinct && kindValues[i] != kindValues[j];
        }
        const bool kindsOk =
            tableOk(kinds, 12) && kindsDistinct &&
            kindValues.size() == static_cast<size_t>(pwe::TerrainKind::HeightFile) + 1;
        // Каждый ключ величины должен включать свой режим: «Поле» и «Потери»
        // не сваливаются в «Множитель F».
        QStringList modeNames;
        for (const QVariant& v : modes) {
            backend.setDisplayMode(v.toMap().value(QStringLiteral("key")).toString());
            modeNames << backend.valueName();
        }
        backend.setDisplayMode(QStringLiteral("attenuation"));
        const bool modesOk = tableOk(modes, 3) &&
                             modeNames == QStringList{QStringLiteral("F"), QStringLiteral("Поле"),
                                                      QStringLiteral("Потери")};
        if (!kindsOk || !modesOk) {
            std::cout << "kinds:   FAIL таблицы типов рельефа и величин: " << kinds.size() << " / "
                      << modes.size()
                      << ", режимы: " << modeNames.join(QStringLiteral(", ")).toStdString() << '\n';
            ++failures;
        }
        std::cout << "kinds:   " << kinds.size() << " типов рельефа, " << modes.size()
                  << " величины среза\n";
    }

    // Подсказка о настройках: необходимость широкоугольной коррекции и
    // точного наклона, качество PML — до запуска расчёта, по тем же
    // параметрам, что уходят в start().
    {
        QVariantMap a;
        a[QStringLiteral("frequencyMHz")] = 1000.0;
        a[QStringLiteral("xMax")] = 180.0;
        a[QStringLiteral("ny")] = 256;
        // 256 по Z: физический верх 23.9 м вмещает апертуру 3° на высоте
        // 10 м; при 128 узлах верх 11.1 м, и новая проверка перетяжки
        // источника справедливо предупредила бы об обрезке.
        a[QStringLiteral("nz")] = 256;
        a[QStringLiteral("dy")] = 0.10;
        a[QStringLiteral("dz")] = 0.10;
        a[QStringLiteral("elevationDeg")] = 0.0;
        a[QStringLiteral("beamWidthYDeg")] = 3.0;
        a[QStringLiteral("beamWidthZDeg")] = 3.0;
        a[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        a[QStringLiteral("pmlWidth")] = 16;
        a[QStringLiteral("pmlStrength")] = 8.0;

        const QVariantMap flat = backend.advise(a);
        // Тонкий слой 16 узлов на скользящем угле 3° даёт лишь единицы дБ:
        // оценка считается по Im(1/s) = a/(1+a²), и подсказка обязана это
        // сказать вместо прежних «−60 дБ» по формуле «∫a».
        const bool flatOk = flat.value(QStringLiteral("ok")).toBool() &&
                            !flat.value(QStringLiteral("spectralSlopeNeeded")).toBool() &&
                            !flat.value(QStringLiteral("wideAngleNeeded")).toBool() &&
                            flat.value(QStringLiteral("pmlWeak")).toBool();
        if (!flatOk) {
            std::cout << "advice:  FAIL плоская земля: "
                      << flat.value(QStringLiteral("note")).toString().toStdString() << '\n';
            ++failures;
        }

        // Толстый слой предупреждение снимает.
        QVariantMap flatWide = a;
        flatWide[QStringLiteral("pmlWidth")] = 64;
        flatWide[QStringLiteral("pmlStrength")] = 3.0;
        const QVariantMap fw = backend.advise(flatWide);
        if (fw.value(QStringLiteral("pmlWeak")).toBool()) {
            std::cout << "advice:  FAIL толстый PML: "
                      << fw.value(QStringLiteral("note")).toString().toStdString() << '\n';
            ++failures;
        }

        QVariantMap wedge = a;
        wedge[QStringLiteral("terrainKind")] = QStringLiteral("wedge");
        wedge[QStringLiteral("terrainAmplitude")] = 12.6;
        wedge[QStringLiteral("wedgeBaseHalf")] = 15.0;
        wedge[QStringLiteral("wedgeTopHalf")] = 0.0;
        wedge[QStringLiteral("wedgeAngleDeg")] = 90.0;
        const QVariantMap w = backend.advise(wedge);
        const QString wNote = w.value(QStringLiteral("note")).toString();
        const bool wedgeOk =
            w.value(QStringLiteral("spectralSlopeNeeded")).toBool() &&
            w.value(QStringLiteral("spectralSlopeCritical")).toBool() &&
            w.value(QStringLiteral("wideAngleNeeded")).toBool() &&
            w.contains(QStringLiteral("maxSlopeYDeg")) &&
            std::abs(w.value(QStringLiteral("maxSlopeYDeg")).toDouble()) < 1.0e-9 &&
            wNote.contains(QStringLiteral("Широкоугольную"));
        if (!wedgeOk) {
            std::cout << "advice:  FAIL клин 40°: " << wNote.toStdString() << '\n';
            ++failures;
        }

        QVariantMap weak = a;
        weak[QStringLiteral("pmlWidth")] = 8;
        weak[QStringLiteral("pmlStrength")] = 2.0;
        const QVariantMap wp = backend.advise(weak);
        const bool weakOk =
            wp.value(QStringLiteral("pmlWeak")).toBool() &&
            wp.value(QStringLiteral("pmlCritical")).toBool() &&
            wp.value(QStringLiteral("note")).toString().contains(QStringLiteral("PML"));
        if (!weakOk) {
            std::cout << "advice:  FAIL слабый PML: "
                      << wp.value(QStringLiteral("note")).toString().toStdString() << '\n';
            ++failures;
        }

        // Узкий луч 1° на 180 м: перетяжка λ/(π·θ) ≈ 5.5 м, дальняя зона —
        // от ≈ 313 м. Обрезки апертуры нет (видимая полуширина 11.2 м), но
        // подсказка должна объяснить, почему луч на карте выглядит колонной.
        QVariantMap near = a;
        near[QStringLiteral("beamWidthYDeg")] = 1.0;
        near[QStringLiteral("beamWidthZDeg")] = 1.0;
        const QVariantMap np = backend.advise(near);
        const QString nearInfo = np.value(QStringLiteral("info")).toString();
        // Это пояснение, а не рекомендация: значок «не оптимально» не должен
        // загораться, поэтому в note его быть не должно.
        const bool nearOk =
            np.value(QStringLiteral("ok")).toBool() &&
            nearInfo.contains(QStringLiteral("ближней зоне")) &&
            !np.value(QStringLiteral("note")).toString().contains(QStringLiteral("ближней зоне"));
        if (!nearOk) {
            std::cout << "advice:  FAIL ближняя зона не отмечена: " << nearInfo.toStdString()
                      << '\n';
            ++failures;
        }

        std::cout << "advice:  "
                  << (flatOk && wedgeOk && weakOk && nearOk
                          ? "рекомендации по опциям и PML считаются"
                          : "ОШИБКА РЕКОМЕНДАЦИЙ")
                  << '\n';
    }

    // Файл высот: матрица 8×6, первая строка — верх. Значения от −2 до 12,
    // то есть загрузчик должен поднять рельеф так, чтобы минимум стал нулём.
    QString heightFile;
    if (!defaults) {
        heightFile = QDir::temp().filePath(QStringLiteral("pwe_height_test.txt"));
        QFile file(heightFile);
        if (file.open(QIODevice::WriteOnly | QIODevice::Text)) {
            QTextStream out(&file);
            for (int row = 0; row < 6; ++row) {
                for (int col = 0; col < 8; ++col)
                    out << (row + col - 2) << (col + 1 < 8 ? ' ' : '\n');
            }
            file.close();
        }

        const QVariantMap info = backend.terrainFileInfo(heightFile);
        const bool infoOk =
            info.value(QStringLiteral("ok")).toBool() &&
            info.value(QStringLiteral("nx")).toInt() == 8 &&
            info.value(QStringLiteral("ny")).toInt() == 6 &&
            std::abs(info.value(QStringLiteral("minHeight")).toDouble()) < 1.0e-9 &&
            std::abs(info.value(QStringLiteral("range")).toDouble() - 12.0) < 1.0e-9 &&
            info.value(QStringLiteral("summary"))
                .toString()
                .contains(QStringLiteral("матрица высот")) &&
            info.value(QStringLiteral("notes")).toString().contains(QStringLiteral("подняты"));
        if (!infoOk)
            ++failures;
        std::cout << "height:  " << info.value(QStringLiteral("summary")).toString().toStdString()
                  << '\n';

        // Таблица x,y,h: шапка задаёт порядок столбцов, точки раскладываются
        // в регулярную сетку 4 × 3.
        const QString tableFile = QDir::temp().filePath(QStringLiteral("pwe_height_table.csv"));
        QFile table(tableFile);
        if (table.open(QIODevice::WriteOnly | QIODevice::Text)) {
            QTextStream out(&table);
            out << "x,y,h\n";
            for (int row = 0; row < 3; ++row) {
                for (int col = 0; col < 4; ++col)
                    out << col << ',' << row << ',' << (col + 10 * row) << '\n';
            }
            table.close();
        }
        const QVariantMap tableInfo = backend.terrainFileInfo(tableFile);
        const bool tableOk =
            tableInfo.value(QStringLiteral("ok")).toBool() &&
            tableInfo.value(QStringLiteral("nx")).toInt() == 4 &&
            tableInfo.value(QStringLiteral("ny")).toInt() == 3 &&
            std::abs(tableInfo.value(QStringLiteral("maxHeight")).toDouble() - 23.0) < 1.0e-9 &&
            tableInfo.value(QStringLiteral("format"))
                .toString()
                .contains(QStringLiteral("таблица"));
        if (!tableOk)
            ++failures;
        std::cout << "height:  "
                  << tableInfo.value(QStringLiteral("summary")).toString().toStdString() << '\n';
        // Файл нужен был только этой проверке: не оставляем его в %TEMP%.
        QFile::remove(tableFile);

        // Нерегулярная таблица с дубликатом: загрузчик должен предупредить,
        // а не молча усреднить и растянуть на регулярную сетку.
        const QString irregularFile =
            QDir::temp().filePath(QStringLiteral("pwe_height_irregular.csv"));
        QFile irregular(irregularFile);
        if (irregular.open(QIODevice::WriteOnly | QIODevice::Text)) {
            QTextStream out(&irregular);
            out << "x,y,h\n";
            const double xs[] = {0.0, 1.0, 3.0};
            const double ys[] = {0.0, 1.0, 2.0};
            for (const double y : ys) {
                for (const double x : xs)
                    out << x << ',' << y << ',' << (x + 10.0 * y) << '\n';
            }
            // Дубликат (0,0) с другой высотой: усреднится с первой точкой.
            out << "0,0,100\n";
            irregular.close();
        }
        const QVariantMap irregularInfo = backend.terrainFileInfo(irregularFile);
        const QString irregularNotes = irregularInfo.value(QStringLiteral("notes")).toString();
        const bool irregularOk = irregularInfo.value(QStringLiteral("ok")).toBool() &&
                                 irregularInfo.value(QStringLiteral("nx")).toInt() == 3 &&
                                 irregularInfo.value(QStringLiteral("ny")).toInt() == 3 &&
                                 irregularNotes.contains(QStringLiteral("повторяющиеся")) &&
                                 irregularNotes.contains(QStringLiteral("неравномерный шаг по X"));
        if (!irregularOk)
            ++failures;
        std::cout << "height:  "
                  << irregularInfo.value(QStringLiteral("summary")).toString().toStdString()
                  << '\n';
        // Нерегулярная таблица тоже нужна только этой проверке.
        QFile::remove(irregularFile);

        // Кэш разобранного файла высот (advise и сведения о файле): повторный
        // запрос тех же данных согласован, а правка файла на диске
        // подхватывается — иначе на экране осталась бы старая поверхность.
        const QVariantMap cachedAgain = backend.terrainFileInfo(heightFile);
        const bool cacheStable = cachedAgain.value(QStringLiteral("ok")).toBool() &&
                                 cachedAgain.value(QStringLiteral("summary")).toString() ==
                                     info.value(QStringLiteral("summary")).toString();

        const QString cacheFile = QDir::temp().filePath(QStringLiteral("pwe_height_cache.txt"));
        auto writeMatrix = [&cacheFile](int rows, int cols) {
            QFile outFile(cacheFile);
            if (!outFile.open(QIODevice::WriteOnly | QIODevice::Text))
                return false;
            QTextStream out(&outFile);
            for (int row = 0; row < rows; ++row) {
                for (int col = 0; col < cols; ++col)
                    out << (row + col) << (col + 1 < cols ? ' ' : '\n');
            }
            return true;
        };
        const bool wroteFirst = writeMatrix(6, 8);
        const QVariantMap cacheFirst = backend.terrainFileInfo(cacheFile);
        // Размер файла другой (16 чисел вместо 48): ключ кэша обязан
        // измениться, и сведения должны показать новую сетку.
        const bool wroteSecond = writeMatrix(4, 4);
        const QVariantMap cacheSecond = backend.terrainFileInfo(cacheFile);
        QFile::remove(cacheFile);
        const bool cacheRefreshed = wroteFirst && wroteSecond &&
                                    cacheFirst.value(QStringLiteral("ok")).toBool() &&
                                    cacheFirst.value(QStringLiteral("nx")).toInt() == 8 &&
                                    cacheSecond.value(QStringLiteral("ok")).toBool() &&
                                    cacheSecond.value(QStringLiteral("nx")).toInt() == 4;
        if (!cacheStable || !cacheRefreshed)
            ++failures;
        std::cout << "height:  кэш: повтор " << (cacheStable ? "совпадает" : "ОШИБКА")
                  << ", правка " << (cacheRefreshed ? "подхвачена" : "ОШИБКА") << '\n';

        // Загрузчик: ошибочный заголовок и кодировка должны давать явную
        // ошибку, а не матрицу с координатами вместо высот.
        auto writeRaw = [](const QString& path, const QByteArray& bytes) {
            QFile outFile(path);
            if (!outFile.open(QIODevice::WriteOnly))
                return false;
            return outFile.write(bytes) == bytes.size();
        };

        const QString ncolsFile = QDir::temp().filePath(QStringLiteral("pwe_height_ncols.asc"));
        const bool ncolsWritten = writeRaw(ncolsFile, QByteArray("ncols 0\nnrows 2\n1 2\n3 4\n"));
        const terrainfile::Result ncolsResult = terrainfile::load(ncolsFile, 10.0, 10.0, 100000);
        QFile::remove(ncolsFile);
        const bool ncolsRejected =
            ncolsWritten && !ncolsResult.ok && ncolsResult.error.contains(QStringLiteral("ncols"));
        if (!ncolsRejected)
            ++failures;
        std::cout << "height:  ncols=0: "
                  << (ncolsRejected ? "отвергнут" : "ОШИБКА: " + ncolsResult.error.toStdString())
                  << '\n';

        // Шапка в cp1251 («X;Y;Высота») — не UTF-8: должна быть подсказка о
        // кодировке, иначе таблица разобралась бы как матрица 3 столбцов.
        const QString cpFile = QDir::temp().filePath(QStringLiteral("pwe_height_cp1251.csv"));
        QByteArray cpBytes = QByteArray("X;Y;") + QByteArray::fromHex("c2fbf1eef2e0") +
                             QByteArray("\n0;0;1\n1;0;2\n0;1;3\n1;1;4\n");
        const bool cpWritten = writeRaw(cpFile, cpBytes);
        const terrainfile::Result cpResult = terrainfile::load(cpFile, 10.0, 10.0, 100000);
        QFile::remove(cpFile);
        const bool cpRejected =
            cpWritten && !cpResult.ok && cpResult.error.contains(QStringLiteral("UTF-8"));
        if (!cpRejected)
            ++failures;
        std::cout << "height:  cp1251: "
                  << (cpRejected ? "отвергнут" : "ОШИБКА: " + cpResult.error.toStdString()) << '\n';

        // Файл с явными физическими размерами: ESRI cellsize и координаты
        // таблицы x,y,h. Сетка всегда раскладывается по области расчёта,
        // поэтому о смене масштаба больше чем на 1 % нужно предупредить.
        const QString esriFile = QDir::temp().filePath(QStringLiteral("pwe_height_scale.asc"));
        const bool esriWritten =
            writeRaw(esriFile, QByteArray("ncols 4\nnrows 3\nxllcorner 0\nyllcorner 0\n"
                                          "cellsize 5\n"
                                          "1 2 3 4\n5 6 7 8\n9 10 11 12\n"));
        // Шаг 5 м на 4×3 узлах — это 15×10 м; в области 30×20 м масштаб
        // меняется вдвое, а в 15×10 м — совпадает.
        const terrainfile::Result esriScaled = terrainfile::load(esriFile, 30.0, 20.0, 100000);
        const terrainfile::Result esriExact = terrainfile::load(esriFile, 15.0, 10.0, 100000);
        // Предпросмотр грузит файл в условную область 1×1 м и примечание о
        // масштабировании не показывает — иначе оно было бы всегда ложным.
        const QVariantMap esriInfo = backend.terrainFileInfo(esriFile);
        QFile::remove(esriFile);
        const QString esriNotes = esriScaled.notes.join(QStringLiteral("; "));
        const bool esriScaleOk = esriWritten && esriScaled.ok && esriExact.ok &&
                                 esriNotes.contains(QStringLiteral("масштабирована")) &&
                                 esriNotes.contains(QStringLiteral("15 × 10")) &&
                                 !esriExact.notes.join(QStringLiteral("; "))
                                      .contains(QStringLiteral("масштабирована")) &&
                                 esriInfo.value(QStringLiteral("ok")).toBool() &&
                                 !esriInfo.value(QStringLiteral("notes"))
                                      .toString()
                                      .contains(QStringLiteral("масштабирована"));
        if (!esriScaleOk)
            ++failures;
        std::cout << "height:  ESRI cellsize: "
                  << (esriScaleOk ? "масштаб отмечен" : "ОШИБКА: " + esriNotes.toStdString())
                  << '\n';

        // Та же проверка для таблицы x,y,h: координаты 0…3 × 0…2 м в области
        // 10×10 м — снова предупреждение о масштабировании.
        const QString scaleTable = QDir::temp().filePath(QStringLiteral("pwe_height_scale.csv"));
        const bool scaleTableWritten =
            writeRaw(scaleTable, QByteArray("x,y,h\n0,0,1\n1,0,2\n2,0,3\n3,0,4\n"
                                            "0,1,5\n1,1,6\n2,1,7\n3,1,8\n"
                                            "0,2,9\n1,2,10\n2,2,11\n3,2,12\n"));
        const terrainfile::Result tableScaled = terrainfile::load(scaleTable, 10.0, 10.0, 100000);
        QFile::remove(scaleTable);
        const QString tableNotes = tableScaled.notes.join(QStringLiteral("; "));
        const bool tableScaleOk = scaleTableWritten && tableScaled.ok &&
                                  tableNotes.contains(QStringLiteral("масштабирована")) &&
                                  tableNotes.contains(QStringLiteral("3 × 2"));
        if (!tableScaleOk)
            ++failures;
        std::cout << "height:  таблица x,y,h: "
                  << (tableScaleOk ? "масштаб отмечен" : "ОШИБКА: " + tableNotes.toStdString())
                  << '\n';

        // Частично опознанная шапка: есть x и y, нет высоты.
        const QString partialFile = QDir::temp().filePath(QStringLiteral("pwe_height_partial.csv"));
        const bool partialWritten =
            writeRaw(partialFile, QByteArray("x;y;value\n0;0;1\n1;0;2\n0;1;3\n1;1;4\n"));
        const terrainfile::Result partialResult =
            terrainfile::load(partialFile, 10.0, 10.0, 100000);
        QFile::remove(partialFile);
        const bool partialRejected = partialWritten && !partialResult.ok &&
                                     partialResult.error.contains(QStringLiteral("столбцы"));
        if (!partialRejected)
            ++failures;
        std::cout << "height:  шапка x,y,value: "
                  << (partialRejected ? "отвергнута"
                                      : "ОШИБКА: " + partialResult.error.toStdString())
                  << '\n';

        // Русская шапка в UTF-8 должна работать: «х», «у», «высота».
        const QString ruFile = QDir::temp().filePath(QStringLiteral("pwe_height_ru.csv"));
        const bool ruWritten =
            writeRaw(ruFile, QByteArray("х;у;высота\n0;0;1\n1;0;2\n0;1;3\n1;1;4\n"));
        const terrainfile::Result ruResult = terrainfile::load(ruFile, 10.0, 10.0, 100000);
        QFile::remove(ruFile);
        const bool ruOk = ruWritten && ruResult.ok && ruResult.field && ruResult.field->nx == 2 &&
                          ruResult.field->ny == 2 &&
                          ruResult.format.contains(QStringLiteral("таблица"));
        if (!ruOk)
            ++failures;
        std::cout << "height:  шапка «х;у;высота»: "
                  << (ruOk ? "прочитана" : "ОШИБКА: " + ruResult.error.toStdString()) << '\n';
    }

    QVariantMap p;
    if (!defaults) {
        p[QStringLiteral("ny")] = 64;
        p[QStringLiteral("nz")] = 64;
        p[QStringLiteral("dy")] = 0.5;
        p[QStringLiteral("dz")] = 0.5;
        p[QStringLiteral("frequencyMHz")] = 1000.0;
        p[QStringLiteral("xMax")] = 20.0;
        p[QStringLiteral("dx")] = 1.0;
        p[QStringLiteral("antennaHeight")] = 5.0;
        p[QStringLiteral("elevationDeg")] = 0.0;
        p[QStringLiteral("beamWidthYDeg")] = 10.0;
        p[QStringLiteral("beamWidthZDeg")] = 10.0;
        p[QStringLiteral("terrainKind")] = QStringLiteral("bump");
        p[QStringLiteral("terrainAmplitude")] = 3.0;
        p[QStringLiteral("hillCenterX")] = 10.0;
        p[QStringLiteral("hillCenterY")] = 0.0;
        p[QStringLiteral("hillWidthX")] = 5.0;
        p[QStringLiteral("hillWidth")] = 5.0;
        p[QStringLiteral("ridgeAngleDeg")] = 20.0;
        p[QStringLiteral("terrainPeriodX")] = 20.0;
        p[QStringLiteral("slopeX")] = 0.0;
        p[QStringLiteral("slopeY")] = 0.0;
        p[QStringLiteral("pmlWidth")] = 8;
        // Дробный шаг: подписи должны различать 10.02 и 10.04, а не
        // показывать подряд округлённое «10.0».
        p[QStringLiteral("slices")] = QStringLiteral("10, [10.02, 10.04, 0.02], 20");
        p[QStringLiteral("mode")] = QStringLiteral("attenuation");
        p[QStringLiteral("sorMaxIter")] = 40;
        p[QStringLiteral("sorTol")] = 1.0e-4;
        // Рефракция должна доходить до решателя и попадать в сведения.
        p[QStringLiteral("earthRadiusFactor")] = 4.0 / 3.0;
        // M0 — уровень модифицированной рефракции у поверхности.
        p[QStringLiteral("refractivityM0")] = 315.0;
    }

    // Список срезов заполняется сразу при запуске: во время счёта он не
    // пустой, а подписи соответствуют запланированным дальностям.
    QObject::connect(&backend, &FieldBackend::runningChanged, &app, [&]() {
        if (!backend.running())
            return;
        const int expected = defaults ? 3 : 4;
        const QStringList labels = backend.sliceLabels();
        if (labels.size() != expected ||
            (!defaults && !(labels.value(1).contains(QStringLiteral("10.02")) &&
                            labels.value(2).contains(QStringLiteral("10.04"))))) {
            std::cout << "slices:  FAIL во время счёта в списке " << labels.size()
                      << " записей вместо " << expected << " ("
                      << labels.join(QStringLiteral(", ")).toStdString() << ")\n";
            ++failures;
        }
    });

    QObject::connect(&backend, &FieldBackend::runningChanged, &app, [&]() {
        if (backend.running())
            return;

        const QStringList labels = backend.sliceLabels();
        const QVariantMap data = backend.sliceData();
        const QImage image = data.value(QStringLiteral("image")).value<QImage>();

        std::cout << "runInfo: " << backend.runInfo().toStdString() << '\n';
        std::cout << "elapsed: " << backend.elapsedText().toStdString() << '\n';
        // Счётчик прошедшего времени после прогона показывает итог.
        if (!backend.elapsedText().startsWith(QStringLiteral("Прошло")))
            ++failures;
        if (!defaults && !backend.runInfo().contains(QStringLiteral("рефракция")))
            ++failures;
        if (!defaults && !backend.runInfo().contains(QStringLiteral("M₀ = 315")))
            ++failures;
        std::cout << "range:   " << backend.rangeMin() << " .. " << backend.rangeMax() << " дБ\n";
        std::cout << "slices:  " << labels.size() << '\n';
        std::cout << "image:   " << image.width() << 'x' << image.height() << '\n';
        std::cout << "summary: " << backend.summary().toStdString() << '\n';

        const QVariantList terrain = data.value(QStringLiteral("terrain")).toList();
        double terrainMax = 0.0;
        for (const QVariant& v : terrain) {
            const double hv = v.toDouble();
            if (hv > terrainMax)
                terrainMax = hv;
        }
        if (terrain.isEmpty() || terrainMax <= 0.0)
            ++failures;

        // Полоса рельефа под картой масштабируется по всей 2D-поверхности,
        // поэтому её максимум не меньше локального максимума любого среза.
        const double globalMax = data.value(QStringLiteral("terrainGlobalMax")).toDouble();
        const double globalMin = data.value(QStringLiteral("terrainGlobalMin")).toDouble();
        if (!(globalMax >= terrainMax - 1.0e-6) || globalMin > globalMax + 1.0e-9)
            ++failures;
        if (phase == 1 && (std::abs(globalMax - 12.0) > 1.0e-6 || std::abs(globalMin) > 1.0e-9))
            ++failures;
        std::cout << "terrain: max " << terrainMax << " м, общая шкала " << globalMin << "…"
                  << globalMax << " м\n";

        // Профили по текущему срезу: вертикальный (вдоль Z′) и
        // горизонтальный (вдоль Y).
        const QVariantMap vp = backend.profile(QStringLiteral("vertical"), 0.0);
        const QVariantList vAxis = vp.value(QStringLiteral("axis")).toList();
        const QVariantList vValues = vp.value(QStringLiteral("values")).toList();
        if (vAxis.size() < 2 || vAxis.size() != vValues.size())
            ++failures;
        std::cout << "profile: " << vp.value(QStringLiteral("title")).toString().toStdString()
                  << " · " << vAxis.size() << " точек\n";

        const QVariantMap hp = backend.profile(QStringLiteral("horizontal"), 1.0);
        const QVariantList hAxis = hp.value(QStringLiteral("axis")).toList();
        const QVariantList hValues = hp.value(QStringLiteral("values")).toList();
        if (hAxis.size() < 2 || hAxis.size() != hValues.size())
            ++failures;
        if (vp.value(QStringLiteral("preview")).toBool() ||
            !vp.value(QStringLiteral("axisLabel")).toString().startsWith(QStringLiteral("Z,")) ||
            hp.value(QStringLiteral("preview")).toBool() ||
            hp.value(QStringLiteral("fixedLabel")).toString() != QStringLiteral("Z"))
            ++failures;

        if (!defaults) {
            if (labels.size() != 4 || labels.value(1) != QStringLiteral("x = 10.02 м") ||
                labels.value(2) != QStringLiteral("x = 10.04 м"))
                ++failures;
            if (image.isNull() || image.width() != 48 || image.height() != 56)
                ++failures;
        } else {
            if (labels.size() != 3)
                ++failures;
            if (image.isNull())
                ++failures;

            const QString dir = QDir::temp().filePath(QStringLiteral("pwe_slices"));
            QDir().mkpath(dir);
            for (int i = 0; i < labels.size(); ++i) {
                backend.selectSlice(i);
                const QImage img =
                    backend.sliceData().value(QStringLiteral("image")).value<QImage>();
                const QString path = QStringLiteral("%1/slice_%2.png").arg(dir).arg(i);
                if (!img.save(path))
                    ++failures;
                std::cout << "saved:   " << path.toStdString() << '\n';
            }
        }

        // Режим «Потери»: L = 20·lg(4πx/λ) + (refMaxDb − поле).
        // Пересчёт не нужен — проверяем, что карта и профиль строятся.
        backend.setDisplayMode(QStringLiteral("loss"));
        const QVariantMap lossData = backend.sliceData();
        if (!lossData.value(QStringLiteral("loss")).toBool())
            ++failures;
        if (lossData.value(QStringLiteral("title")).toString() != QStringLiteral("Потери"))
            ++failures;
        // Подпись у легенды на карте: короткое имя величины, а не просто «дБ».
        if (lossData.value(QStringLiteral("modeTitle")).toString() != QStringLiteral("Потери, дБ"))
            ++failures;
        const QVariantMap lossProfile = backend.profile(QStringLiteral("vertical"), 0.0);
        if (!lossProfile.value(QStringLiteral("loss")).toBool())
            ++failures;
        const QVariantList lossValues = lossProfile.value(QStringLiteral("values")).toList();
        for (const QVariant& v : lossValues) {
            if (!std::isfinite(v.toDouble()))
                ++failures;
        }
        std::cout << "loss:    " << backend.summary().toStdString() << '\n';

        // Величина поля под курсором на карте: в точке профиля она должна
        // совпадать со значением профиля, а до первого среза — быть NaN.
        {
            const QVariantMap vp2 = backend.profile(QStringLiteral("vertical"), 0.0);
            const QVariantList axis = vp2.value(QStringLiteral("axis")).toList();
            const QVariantList vals = vp2.value(QStringLiteral("values")).toList();
            const double y = vp2.value(QStringLiteral("fixed")).toDouble();
            int at = -1;
            for (int i = 0; i < vals.size(); ++i) {
                if (vals[i].toDouble() > -1.0e29) {
                    at = i;
                    break;
                }
            }
            const double z = axis.value(at).toDouble();
            const double fromProfile = vals.value(at).toDouble();
            const double fromMap = backend.valueAt(y, z);
            if (at < 0 || !std::isfinite(fromMap) || std::abs(fromMap - fromProfile) > 1.0e-9)
                ++failures;
            if (backend.valueName() != QStringLiteral("Потери"))
                ++failures;
            FieldBackend fresh;
            if (std::isfinite(fresh.valueAt(0.0, 0.0)))
                ++failures;
            std::cout << "hover:   " << backend.valueName().toStdString() << " = " << fromMap
                      << " дБ в y = " << y << ", z' = " << z << '\n';
        }

        // Сводка: края подписи — 0.1-й и 99.9-й процентили (одиночная ячейка
        // в нуле не должна задавать весь минимум), а координаты абсолютных
        // экстремумов из строки под картой должны воспроизводиться подписью
        // под курсором. Иначе число из сводки нельзя проверить мышью — именно
        // так «минимум −85 дБ» выглядел ошибкой: он сидел в одной ячейке у
        // верхней кромки, мимо всех профилей.
        {
            const QVariantMap sd = backend.sliceData();
            const double dataMin = sd.value(QStringLiteral("dataMin")).toDouble();
            const double dataMax = sd.value(QStringLiteral("dataMax")).toDouble();
            const double p001 = sd.value(QStringLiteral("dataP001")).toDouble();
            const double p999 = sd.value(QStringLiteral("dataP999")).toDouble();
            const double minAtY = sd.value(QStringLiteral("minAtY")).toDouble();
            const double minAtZ = sd.value(QStringLiteral("minAtZ")).toDouble();
            const double maxAtY = sd.value(QStringLiteral("maxAtY")).toDouble();
            const double maxAtZ = sd.value(QStringLiteral("maxAtZ")).toDouble();
            // minAtZ/maxAtZ хранятся в координате Z′; valueAt ждёт высоту
            // в текущей оси (по умолчанию Z — абсолютная).
            const QVariantList terrainList = sd.value(QStringLiteral("terrain")).toList();
            const double dy = sd.value(QStringLiteral("dy")).toDouble();
            const double yMin = sd.value(QStringLiteral("yMin")).toDouble();
            const double datum = sd.value(QStringLiteral("zDatum")).toDouble();
            auto axisZ = [&](double y, double zp) {
                if (!backend.zAbsolute())
                    return zp;
                const int j = std::clamp(static_cast<int>(std::lround((y - yMin) / dy)), 0,
                                         std::max(0, static_cast<int>(terrainList.size()) - 1));
                return zp + terrainList.value(j).toDouble() - datum;
            };
            const double atMin = backend.valueAt(minAtY, axisZ(minAtY, minAtZ));
            const double atMax = backend.valueAt(maxAtY, axisZ(maxAtY, maxAtZ));
            const bool percentileOrder =
                dataMin <= p001 + 1.0e-9 && p001 <= p999 + 1.0e-9 && p999 <= dataMax + 1.0e-9;
            const bool ok = std::isfinite(atMin) && std::isfinite(atMax) &&
                            std::abs(atMin - dataMin) < 1.0e-6 &&
                            std::abs(atMax - dataMax) < 1.0e-6 && percentileOrder &&
                            backend.summary().contains(QStringLiteral("0.1/99.9%")) &&
                            backend.summaryDetail().contains(QStringLiteral("мин")) &&
                            backend.summaryDetail().contains(QStringLiteral("макс"));
            if (!ok)
                ++failures;
            std::cout << "extremes:" << (ok ? " " : " FAIL ") << "p0.1 = " << p001
                      << ", p99.9 = " << p999 << " | "
                      << backend.summaryDetail()
                             .replace(QStringLiteral("\n"), QStringLiteral(" | "))
                             .toStdString()
                      << '\n';
        }

        // Вертикальная координата Z: абсолютная высота от минимума рельефа.
        // В этой оси точка z′ = 0 в столбце y стоит на Z = h(y) − h_min,
        // профиль сдвинут на ту же величину, а ниже поверхности поля нет.
        {
            const QVariantMap sd = backend.sliceData();
            const double datum = sd.value(QStringLiteral("zDatum")).toDouble();
            const QVariantList terrain = sd.value(QStringLiteral("terrain")).toList();
            const int ny = sd.value(QStringLiteral("ny")).toInt();
            const double dy = sd.value(QStringLiteral("dy")).toDouble();
            const double yMin = sd.value(QStringLiteral("yMin")).toDouble();
            int j = static_cast<int>(std::lround((0.0 - yMin) / dy));
            j = std::clamp(j, 0, ny - 1);
            const double y = yMin + j * dy;
            const double ground = terrain.value(j).toDouble() - datum;
            const auto znear = [](double a, double b) {
                return std::abs(a - b) < 1.0e-9;
            };

            backend.setZAbsolute(false);
            if (backend.zAbsolute())
                ++failures;
            if (!backend.summaryDetail().contains(QStringLiteral("Z′ =")))
                ++failures;
            const double valueZprime = backend.valueAt(y, 0.0);

            backend.setZAbsolute(true);
            const QVariantMap zd = backend.sliceData();
            const QVariantMap zvp = backend.profile(QStringLiteral("vertical"), y);
            const double axis0 = zvp.value(QStringLiteral("axis")).toList().value(0).toDouble();
            const QVariantMap zhp = backend.profile(QStringLiteral("horizontal"), ground + 1.0);
            const QVariantMap zhpPrecise =
                backend.profile(QStringLiteral("horizontal"), ground + 0.123);
            const double fixedZ = zhpPrecise.value(QStringLiteral("fixed")).toDouble();
            const QString expectedZLabel =
                numfmt::number(fixedZ, numfmt::decimalsForValue(fixedZ, 1, 3));
            const int dotPos = expectedZLabel.indexOf(QLatin1Char('.'));
            const bool titlePrecise =
                dotPos >= 0 && expectedZLabel.size() - dotPos - 1 >= 3 &&
                zhpPrecise.value(QStringLiteral("title"))
                    .toString()
                    .contains(QStringLiteral("= %1 м").arg(expectedZLabel));

            // Горизонтальный профиль в Z между строками сетки должен читать
            // линейную интерполяцию двух соседних строк, а не ближайшую —
            // иначе на каждом переходе через узел (рельеф вдоль Y поднимает
            // Z′ на следующую строку) в кривой появлялась ступенька.
            const double dz = sd.value(QStringLiteral("dz")).toDouble();
            const QVariantList zvals = zvp.value(QStringLiteral("values")).toList();
            int mPeak = 0;
            for (int i = 1; i < zvals.size(); ++i) {
                if (zvals.at(i).toDouble() > zvals.at(mPeak).toDouble())
                    mPeak = i;
            }
            mPeak = std::clamp(mPeak, 0, zvals.size() > 1 ? static_cast<int>(zvals.size()) - 2 : 0);
            const double vRow0 = zvals.value(mPeak).toDouble();
            const double vRow1 = zvals.value(mPeak + 1).toDouble();
            const double vBetween =
                backend.profile(QStringLiteral("horizontal"), ground + (mPeak + 0.25) * dz)
                    .value(QStringLiteral("values"))
                    .toList()
                    .value(j)
                    .toDouble();
            const bool interpOk = vRow0 > -1.0e29 && vRow1 > -1.0e29 &&
                                  std::abs(vBetween - (0.75 * vRow0 + 0.25 * vRow1)) < 1.0e-6;
            if (!interpOk)
                ++failures;

            // Ниже поверхности: та же точка, но на 2 м глубже земли.
            const double below = backend.valueAt(y, ground - 2.0);
            const bool ok =
                backend.zAbsolute() && zd.value(QStringLiteral("zAbsolute")).toBool() &&
                znear(zd.value(QStringLiteral("zDatum")).toDouble(), datum) &&
                znear(backend.valueAt(y, ground), valueZprime) && znear(axis0, ground) &&
                zvp.value(QStringLiteral("axisLabel"))
                    .toString()
                    .startsWith(QStringLiteral("Z,")) &&
                zhp.value(QStringLiteral("fixedLabel")).toString() == QStringLiteral("Z") &&
                zhp.value(QStringLiteral("axis")).toList().size() == ny && !std::isfinite(below) &&
                interpOk && titlePrecise && backend.summaryDetail().contains(QStringLiteral("Z ="));
            if (!ok)
                ++failures;
            std::cout << "z-axis: " << (ok ? " " : "FAIL ") << "h_min = " << datum
                      << " м, земля у y = " << y << ": Z = " << ground << " м, поле по Z "
                      << backend.valueAt(y, ground) << " дБ, ниже земли "
                      << (std::isfinite(below) ? "ЕСТЬ ЗНАЧЕНИЕ" : "нет данных")
                      << ", интерполяция строк " << (interpOk ? "ok" : "FAIL")
                      << ", подпись Z "
                      << (titlePrecise ? expectedZLabel : QStringLiteral("FAIL")).toStdString()
                      << '\n';
            backend.setZAbsolute(false);
        }

        // Поле: сохранение всех срезов в самодостаточный файл и загрузка
        // без расчёта. После загрузки карта, список срезов и профили должны
        // совпадать с исходными, а режим величины — восстановиться.
        if (!fieldTested) {
            fieldTested = true;
            // Заодно проверяем, что настройка вертикальной координаты — часть
            // файла поля: сохраняем в Z и ждём Z после загрузки.
            backend.setZAbsolute(true);
            // Имя без расширения: backend должен дописать .pwefield сам.
            const QString fieldPath = QDir::temp().filePath(QStringLiteral("pwe_field_test"));
            const QVariantMap savedField = backend.saveField(fieldPath);
            const QString fieldFilePath = savedField.value(QStringLiteral("path")).toString();

            FieldBackend restored;
            const QVariantMap loadedField = restored.loadField(fieldFilePath);
            const QVariantMap before = backend.profile(QStringLiteral("vertical"), 0.0);
            const QVariantMap after = restored.profile(QStringLiteral("vertical"), 0.0);
            const QVariantList beforeValues = before.value(QStringLiteral("values")).toList();
            const QVariantList afterValues = after.value(QStringLiteral("values")).toList();

            bool sameValues = beforeValues.size() == afterValues.size() && beforeValues.size() > 0;
            for (int i = 0; sameValues && i < beforeValues.size(); ++i) {
                const double a = beforeValues[i].toDouble();
                const double b = afterValues[i].toDouble();
                if (!(std::abs(a - b) <= 1.0e-6 * std::max(1.0, std::abs(a))))
                    sameValues = false;
            }

            const QImage restoredImage =
                restored.sliceData().value(QStringLiteral("image")).value<QImage>();
            const QImage originalImage =
                backend.sliceData().value(QStringLiteral("image")).value<QImage>();

            const bool fieldOk =
                savedField.value(QStringLiteral("ok")).toBool() &&
                fieldFilePath == fieldPath + QStringLiteral(".pwefield") &&
                QFile::exists(fieldFilePath) && loadedField.value(QStringLiteral("ok")).toBool() &&
                loadedField.value(QStringLiteral("slices")).toInt() == labels.size() &&
                restored.sliceLabels() == labels &&
                restored.sliceData().value(QStringLiteral("loss")).toBool() &&
                restored.sliceData().value(QStringLiteral("modeTitle")).toString() ==
                    QStringLiteral("Потери, дБ") &&
                restored.zAbsolute() &&
                restored.sliceData().value(QStringLiteral("zAbsolute")).toBool() && sameValues &&
                !before.value(QStringLiteral("preview")).toBool() &&
                !after.value(QStringLiteral("preview")).toBool() && !restoredImage.isNull() &&
                restoredImage.size() == originalImage.size() && !restored.runInfo().isEmpty() &&
                restored.errorText().isEmpty();
            if (!fieldOk) {
                std::cout << "field:   FAIL save ok="
                          << savedField.value(QStringLiteral("ok")).toBool() << " err="
                          << savedField.value(QStringLiteral("error")).toString().toStdString()
                          << ", load ok=" << loadedField.value(QStringLiteral("ok")).toBool()
                          << " err="
                          << loadedField.value(QStringLiteral("error")).toString().toStdString()
                          << ", labels " << restored.sliceLabels().size() << " вместо "
                          << labels.size() << ", профиль " << beforeValues.size() << '/'
                          << afterValues.size() << '\n';
                ++failures;
            }

            // Пустое поле сохранять нечего, а чужой файл не должен
            // приниматься за поле.
            FieldBackend empty;
            const QVariantMap emptySave = empty.saveField(fieldPath + QStringLiteral(".empty"));
            const QVariantMap emptyCompressedSave =
                empty.saveFieldCompressed(fieldPath + QStringLiteral(".emptyz"));
            const QString alienPath = fieldPath + QStringLiteral(".alien");
            QFile alien(alienPath);
            if (alien.open(QIODevice::WriteOnly)) {
                alien.write("not a field");
                alien.close();
            }
            const QVariantMap alienLoad = restored.loadField(alienPath);
            const bool rejects = !emptySave.value(QStringLiteral("ok")).toBool() &&
                                 !emptyCompressedSave.value(QStringLiteral("ok")).toBool() &&
                                 !alienLoad.value(QStringLiteral("ok")).toBool() &&
                                 !alienLoad.value(QStringLiteral("error")).toString().isEmpty();
            if (!rejects) {
                std::cout << "field:   FAIL пустое поле или чужой файл приняты\n";
                ++failures;
            }
            std::cout << "field:   "
                      << (fieldOk && rejects ? "поле сохраняется и загружается без счёта"
                                             : "ОШИБКА ФАЙЛА ПОЛЯ")
                      << " (" << savedField.value(QStringLiteral("bytes")).toLongLong()
                      << " Б, срезов " << loadedField.value(QStringLiteral("slices")).toInt()
                      << ")\n";

            // Загрузка уважает бюджет ОЗУ: поле, посчитанное на большой
            // машине, на машине с малым бюджетом не должно молча занимать
            // память сверх него. Бюджет задаём вручную (1 КБ), чтобы проверка
            // не зависела от объёма памяти этой машины и была мгновенной.
            QVariantMap overBudget;
            {
                qputenv("PWE_MEMORY_BUDGET_MB", "0.001");
                FieldBackend tiny;
                qunsetenv("PWE_MEMORY_BUDGET_MB");
                overBudget = tiny.loadField(fieldFilePath);
            }
            const bool budgetOk = !overBudget.value(QStringLiteral("ok")).toBool() &&
                                  overBudget.value(QStringLiteral("error"))
                                      .toString()
                                      .contains(QStringLiteral("бюджет"));
            if (!budgetOk) {
                std::cout << "field:   FAIL поле загружено сверх бюджета памяти: err='"
                          << overBudget.value(QStringLiteral("error")).toString().toStdString()
                          << "'\n";
                ++failures;
            }

            // Сжатое поле (*.pwefieldz): тот же заголовок и срезы, но данные
            // массивов упакованы блоками fieldcodec. Проверяем размер, точное
            // совпадение профиля, восстановление без расчёта и отказ на
            // повреждённых/обрезанных данных.
            const QVariantMap savedCompressed = backend.saveFieldCompressed(fieldPath);
            const QString compressedFilePath =
                savedCompressed.value(QStringLiteral("path")).toString();
            FieldBackend restoredCompressed;
            const QVariantMap loadedCompressed = restoredCompressed.loadField(compressedFilePath);
            const QVariantMap compressedBefore = backend.profile(QStringLiteral("vertical"), 0.0);
            const QVariantMap compressedAfter =
                restoredCompressed.profile(QStringLiteral("vertical"), 0.0);
            const QVariantList compressedBeforeValues =
                compressedBefore.value(QStringLiteral("values")).toList();
            const QVariantList compressedAfterValues =
                compressedAfter.value(QStringLiteral("values")).toList();
            bool compressedExactValues =
                compressedBeforeValues.size() == compressedAfterValues.size() &&
                compressedBeforeValues.size() > 0;
            for (int i = 0; compressedExactValues && i < compressedBeforeValues.size(); ++i) {
                if (compressedBeforeValues[i].toDouble() != compressedAfterValues[i].toDouble())
                    compressedExactValues = false;
            }
            const QImage compressedImage =
                restoredCompressed.sliceData().value(QStringLiteral("image")).value<QImage>();
            const bool compressedOk =
                savedCompressed.value(QStringLiteral("ok")).toBool() &&
                savedCompressed.value(QStringLiteral("compressed")).toBool() &&
                compressedFilePath == fieldPath + QStringLiteral(".pwefieldz") &&
                QFile::exists(compressedFilePath) &&
                savedCompressed.value(QStringLiteral("bytes")).toLongLong() > 0 &&
                savedCompressed.value(QStringLiteral("bytes")).toLongLong() <
                    savedField.value(QStringLiteral("bytes")).toLongLong() &&
                loadedCompressed.value(QStringLiteral("ok")).toBool() &&
                loadedCompressed.value(QStringLiteral("compressed")).toBool() &&
                loadedCompressed.value(QStringLiteral("slices")).toInt() == labels.size() &&
                loadedCompressed.value(QStringLiteral("mode")).toString() ==
                    loadedField.value(QStringLiteral("mode")).toString() &&
                restoredCompressed.sliceLabels() == labels &&
                restoredCompressed.sliceData().value(QStringLiteral("loss")).toBool() &&
                restoredCompressed.sliceData().value(QStringLiteral("modeTitle")).toString() ==
                    QStringLiteral("Потери, дБ") &&
                restoredCompressed.zAbsolute() &&
                restoredCompressed.sliceData().value(QStringLiteral("zAbsolute")).toBool() &&
                compressedExactValues && !compressedImage.isNull() &&
                compressedImage == originalImage && !restoredCompressed.runInfo().isEmpty() &&
                restoredCompressed.errorText().isEmpty();
            if (!compressedOk) {
                std::cout
                    << "field:   FAIL сжатое поле: save ok="
                    << savedCompressed.value(QStringLiteral("ok")).toBool() << " err="
                    << savedCompressed.value(QStringLiteral("error")).toString().toStdString()
                    << ", bytes=" << savedCompressed.value(QStringLiteral("bytes")).toLongLong()
                    << " raw=" << savedField.value(QStringLiteral("bytes")).toLongLong()
                    << ", load ok=" << loadedCompressed.value(QStringLiteral("ok")).toBool()
                    << " err="
                    << loadedCompressed.value(QStringLiteral("error")).toString().toStdString()
                    << ", exact=" << compressedExactValues << "\n";
                ++failures;
            }

            // Повреждённый последний байт и обрезанный файл не должны
            // приниматься за поле (CRC32 или поток zlib отвергают).
            QFile compressedRead(compressedFilePath);
            bool compressedReadOk = compressedRead.open(QIODevice::ReadOnly);
            const QByteArray compressedBytes =
                compressedReadOk ? compressedRead.readAll() : QByteArray();
            compressedReadOk = compressedReadOk && !compressedBytes.isEmpty();
            compressedRead.close();
            const QString corruptPath = fieldPath + QStringLiteral(".corruptz");
            const QString truncatedPath = fieldPath + QStringLiteral(".truncatedz");
            bool corruptWritten = false;
            bool truncatedWritten = false;
            if (compressedReadOk) {
                QByteArray corruptBytes = compressedBytes;
                corruptBytes[corruptBytes.size() - 1] =
                    static_cast<char>(corruptBytes.back() ^ 0x5A);
                QFile corruptFile(corruptPath);
                if (corruptFile.open(QIODevice::WriteOnly)) {
                    corruptWritten = corruptFile.write(corruptBytes) == corruptBytes.size();
                    corruptFile.close();
                }
                QFile truncatedFile(truncatedPath);
                if (truncatedFile.open(QIODevice::WriteOnly)) {
                    const QByteArray cut = compressedBytes.left(compressedBytes.size() / 2);
                    truncatedWritten = truncatedFile.write(cut) == cut.size();
                    truncatedFile.close();
                }
            }
            FieldBackend corruptLoader;
            const QVariantMap corruptLoad = corruptLoader.loadField(corruptPath);
            FieldBackend truncatedLoader;
            const QVariantMap truncatedLoad = truncatedLoader.loadField(truncatedPath);
            const bool corruptionRejected =
                corruptWritten && truncatedWritten &&
                !corruptLoad.value(QStringLiteral("ok")).toBool() &&
                !corruptLoad.value(QStringLiteral("error")).toString().isEmpty() &&
                !truncatedLoad.value(QStringLiteral("ok")).toBool() &&
                !truncatedLoad.value(QStringLiteral("error")).toString().isEmpty() &&
                corruptLoader.sliceLabels().isEmpty() && truncatedLoader.sliceLabels().isEmpty();
            if (!corruptionRejected) {
                std::cout << "field:   FAIL повреждённое сжатое поле: corrupt ok="
                          << corruptLoad.value(QStringLiteral("ok")).toBool() << " err='"
                          << corruptLoad.value(QStringLiteral("error")).toString().toStdString()
                          << "', truncated ok="
                          << truncatedLoad.value(QStringLiteral("ok")).toBool() << " err='"
                          << truncatedLoad.value(QStringLiteral("error")).toString().toStdString()
                          << "'\n";
                ++failures;
            }

            // Сжатое поле тоже уважает бюджет ОЗУ и проверяет его до
            // распаковки блоков.
            QVariantMap compressedOverBudget;
            {
                qputenv("PWE_MEMORY_BUDGET_MB", "0.001");
                FieldBackend tiny;
                qunsetenv("PWE_MEMORY_BUDGET_MB");
                compressedOverBudget = tiny.loadField(compressedFilePath);
            }
            const bool compressedBudgetOk =
                !compressedOverBudget.value(QStringLiteral("ok")).toBool() &&
                compressedOverBudget.value(QStringLiteral("error"))
                    .toString()
                    .contains(QStringLiteral("бюджет"));
            if (!compressedBudgetOk) {
                std::cout
                    << "field:   FAIL сжатое поле загружено сверх бюджета: err='"
                    << compressedOverBudget.value(QStringLiteral("error")).toString().toStdString()
                    << "'\n";
                ++failures;
            }

            // Старый сжатый формат версии 2: поле в блоках записано как
            // double, метка типа элементов ещё не использовалась (Legacy=0).
            // Собираем такой файл из только что сохранённого v3, перекодируя
            // блок Values в double, и проверяем, что загрузчик его читает и
            // переводит поле в float без потерь.
            bool legacyV2Ok = false;
            QString legacyV2Error;
            const QString legacyV2Path = fieldPath + QStringLiteral(".legacyv2.pwefieldz");
            if (compressedReadOk && compressedBytes.size() > 16) {
                const quint32 headerSize =
                    static_cast<quint8>(compressedBytes[12]) |
                    (static_cast<quint32>(static_cast<quint8>(compressedBytes[13])) << 8) |
                    (static_cast<quint32>(static_cast<quint8>(compressedBytes[14])) << 16) |
                    (static_cast<quint32>(static_cast<quint8>(compressedBytes[15])) << 24);
                if (static_cast<qint64>(16 + headerSize) <= compressedBytes.size()) {
                    const QByteArray headerBytes = compressedBytes.mid(16, headerSize);
                    QJsonParseError jsonError{};
                    QJsonDocument doc = QJsonDocument::fromJson(headerBytes, &jsonError);
                    if (jsonError.error == QJsonParseError::NoError && doc.isObject()) {
                        QJsonObject root = doc.object();
                        root.insert(QStringLiteral("version"), 2);
                        root.remove(QStringLiteral("dataFormat"));
                        const QByteArray legacyHeader =
                            QJsonDocument(root).toJson(QJsonDocument::Compact);
                        QByteArray rebuilt;
                        QDataStream out(&rebuilt, QIODevice::WriteOnly);
                        out.setVersion(QDataStream::Qt_6_0);
                        out.setByteOrder(QDataStream::LittleEndian);
                        out.writeRawData(compressedBytes.constData(), 8);
                        out << quint32(2) << quint32(legacyHeader.size());
                        out.writeRawData(legacyHeader.constData(), legacyHeader.size());

                        qint64 pos = 16 + static_cast<qint64>(headerSize);
                        bool buildOk = true;
                        const QJsonArray slicesJson =
                            root.value(QStringLiteral("slices")).toArray();
                        auto readBlock = [&](QByteArray& block, fieldcodec::BlockHeader& bh) {
                            if (!buildOk ||
                                pos + fieldcodec::kHeaderSize > compressedBytes.size()) {
                                buildOk = false;
                                return;
                            }
                            const QByteArray hdr =
                                compressedBytes.mid(pos, fieldcodec::kHeaderSize);
                            QString err;
                            if (!fieldcodec::parseHeader(hdr, bh, err)) {
                                buildOk = false;
                                return;
                            }
                            const qint64 total = fieldcodec::kHeaderSize + bh.packedBytes;
                            if (pos + total > compressedBytes.size()) {
                                buildOk = false;
                                return;
                            }
                            block = compressedBytes.mid(pos, static_cast<int>(total));
                            pos += total;
                        };
                        for (const QJsonValue& sv : slicesJson) {
                            const QJsonObject s = sv.toObject();
                            const int ny = s.value(QStringLiteral("ny")).toInt(0);
                            const int nz = s.value(QStringLiteral("nz")).toInt(0);
                            const int valueCount = s.value(QStringLiteral("values")).toInt(0);
                            const int refCount = s.value(QStringLiteral("refDb")).toInt(0);
                            const int terrainCount = s.value(QStringLiteral("terrain")).toInt(0);
                            if (!buildOk || ny <= 0 || nz <= 0 || valueCount != ny * nz ||
                                refCount < 0 || terrainCount < 0) {
                                buildOk = false;
                                break;
                            }

                            QByteArray valuesBlock;
                            fieldcodec::BlockHeader vh;
                            readBlock(valuesBlock, vh);
                            if (!buildOk || vh.kind != fieldcodec::Kind::Values)
                                break;
                            std::vector<float> fvalues;
                            QString codecError;
                            if (!fieldcodec::decodeFloatPayload(
                                    vh, valuesBlock.mid(fieldcodec::kHeaderSize),
                                    fieldcodec::Kind::Values, ny, nz, fvalues, codecError)) {
                                buildOk = false;
                                break;
                            }
                            std::vector<double> dvalues(fvalues.begin(), fvalues.end());
                            QByteArray legacyValues = fieldcodec::encodeDoubleArray(
                                fieldcodec::Kind::Values, dvalues.data(), dvalues.size(), ny, nz);
                            if (legacyValues.size() <= fieldcodec::kHeaderSize) {
                                buildOk = false;
                                break;
                            }
                            legacyValues[3] = 0; // Legacy: тип определялся версией
                            out.writeRawData(legacyValues.constData(), legacyValues.size());

                            if (refCount > 0) {
                                QByteArray refBlock;
                                fieldcodec::BlockHeader rh;
                                readBlock(refBlock, rh);
                                if (!buildOk || rh.kind != fieldcodec::Kind::RefDb ||
                                    refCount != ny * nz) {
                                    buildOk = false;
                                    break;
                                }
                                refBlock[3] = 0;
                                out.writeRawData(refBlock.constData(), refBlock.size());
                            }
                            if (terrainCount > 0) {
                                QByteArray terrainBlock;
                                fieldcodec::BlockHeader th;
                                readBlock(terrainBlock, th);
                                if (!buildOk || th.kind != fieldcodec::Kind::Terrain ||
                                    terrainCount != ny) {
                                    buildOk = false;
                                    break;
                                }
                                terrainBlock[3] = 0;
                                out.writeRawData(terrainBlock.constData(), terrainBlock.size());
                            }
                        }
                        if (buildOk && out.status() == QDataStream::Ok) {
                            QFile legacyFile(legacyV2Path);
                            if (legacyFile.open(QIODevice::WriteOnly | QIODevice::Truncate) &&
                                legacyFile.write(rebuilt) == rebuilt.size()) {
                                FieldBackend legacyLoader;
                                const QVariantMap legacyLoad = legacyLoader.loadField(legacyV2Path);
                                const QVariantMap legacyProfile =
                                    legacyLoader.profile(QStringLiteral("vertical"), 0.0);
                                const QVariantList legacyValues =
                                    legacyProfile.value(QStringLiteral("values")).toList();
                                bool sameProfile =
                                    legacyValues.size() == compressedBeforeValues.size();
                                for (int i = 0; sameProfile && i < legacyValues.size(); ++i) {
                                    if (legacyValues[i].toDouble() !=
                                        compressedBeforeValues[i].toDouble())
                                        sameProfile = false;
                                }
                                legacyV2Ok =
                                    legacyLoad.value(QStringLiteral("ok")).toBool() &&
                                    legacyLoad.value(QStringLiteral("compressed")).toBool() &&
                                    legacyLoad.value(QStringLiteral("slices")).toInt() ==
                                        labels.size() &&
                                    legacyLoader.sliceLabels() == labels && sameProfile &&
                                    legacyLoader.errorText().isEmpty();
                                if (!legacyV2Ok)
                                    legacyV2Error =
                                        legacyLoad.value(QStringLiteral("error")).toString();
                            }
                        }
                    }
                }
            }
            if (!legacyV2Ok) {
                std::cout << "field:   FAIL чтение старого сжатого поля v2: "
                          << legacyV2Error.toStdString() << '\n';
                ++failures;
            } else {
                std::cout << "field:   старое сжатое поле v2 (double-поле) читается "
                             "и переводится в float\n";
            }
            QFile::remove(legacyV2Path);

            if (compressedOk && corruptionRejected && compressedBudgetOk) {
                std::cout << "field:   сжатое поле: "
                          << savedField.value(QStringLiteral("bytes")).toLongLong() << " Б -> "
                          << savedCompressed.value(QStringLiteral("bytes")).toLongLong()
                          << " Б, данные совпадают, битые/обрезанные отвергнуты\n";
            }

            // Единая кнопка «Сохранить поле…»: формат выбирается по
            // расширению. Без расширения — сжатый *.pwefieldz; *.pwefield —
            // обычный; *.pwefieldz — сжатый. fieldSaveTarget подсказывает
            // диалогу фактический путь и формат для перезаписи.
            const QString autoNoExtBase = fieldPath + QStringLiteral("_auto");
            const QString autoRawPath = fieldPath + QStringLiteral("_auto.pwefield");
            const QString autoCompPath = fieldPath + QStringLiteral("_auto.pwefieldz");
            const QVariantMap targetNoExt = backend.fieldSaveTarget(autoNoExtBase);
            const QVariantMap targetRaw = backend.fieldSaveTarget(autoRawPath);
            const QVariantMap targetComp = backend.fieldSaveTarget(autoCompPath);
            const QVariantMap savedAutoNoExt = backend.saveFieldByExtension(autoNoExtBase);
            const QVariantMap savedAutoRaw = backend.saveFieldByExtension(autoRawPath);
            const QVariantMap savedAutoComp = backend.saveFieldByExtension(autoCompPath);
            const bool extensionOk =
                targetNoExt.value(QStringLiteral("path")).toString() == autoCompPath &&
                targetNoExt.value(QStringLiteral("compressed")).toBool() &&
                targetRaw.value(QStringLiteral("path")).toString() == autoRawPath &&
                !targetRaw.value(QStringLiteral("compressed")).toBool() &&
                targetComp.value(QStringLiteral("path")).toString() == autoCompPath &&
                targetComp.value(QStringLiteral("compressed")).toBool() &&
                savedAutoNoExt.value(QStringLiteral("ok")).toBool() &&
                savedAutoNoExt.value(QStringLiteral("compressed")).toBool() &&
                savedAutoNoExt.value(QStringLiteral("path")).toString() == autoCompPath &&
                QFile::exists(autoCompPath) && savedAutoRaw.value(QStringLiteral("ok")).toBool() &&
                !savedAutoRaw.value(QStringLiteral("compressed")).toBool() &&
                savedAutoRaw.value(QStringLiteral("path")).toString() == autoRawPath &&
                QFile::exists(autoRawPath) && savedAutoComp.value(QStringLiteral("ok")).toBool() &&
                savedAutoComp.value(QStringLiteral("compressed")).toBool() &&
                savedAutoComp.value(QStringLiteral("path")).toString() == autoCompPath &&
                savedAutoRaw.value(QStringLiteral("bytes")).toLongLong() >
                    savedAutoComp.value(QStringLiteral("bytes")).toLongLong();
            if (!extensionOk) {
                std::cout << "field:   FAIL формат по расширению: noExt="
                          << targetNoExt.value(QStringLiteral("path")).toString().toStdString()
                          << " raw="
                          << savedAutoRaw.value(QStringLiteral("path")).toString().toStdString()
                          << "/" << savedAutoRaw.value(QStringLiteral("compressed")).toBool()
                          << " comp="
                          << savedAutoComp.value(QStringLiteral("path")).toString().toStdString()
                          << "/" << savedAutoComp.value(QStringLiteral("compressed")).toBool()
                          << '\n';
                ++failures;
            } else {
                std::cout << "field:   формат по расширению: без расширения -> .pwefieldz "
                             "(сжатое), .pwefield -> без сжатия\n";
            }

            // Асинхронное сохранение с прогрессом: окно интерфейса получает
            // fieldSaving = true, промежуточные доли 0..1 и итог в
            // fieldSaveFinished, не блокируя поток GUI на сжатии.
            {
                const QString asyncPath = fieldPath + QStringLiteral("_async.pwefieldz");
                QEventLoop asyncLoop;
                bool asyncStarted = false;
                bool asyncFinished = false;
                bool asyncOk = false;
                bool asyncProgress = false;
                bool asyncStatus = false;
                QObject::connect(&backend, &FieldBackend::fieldSavingChanged, &asyncLoop, [&]() {
                    if (backend.fieldSaving())
                        asyncStarted = true;
                });
                QObject::connect(&backend, &FieldBackend::fieldSaveProgressChanged, &asyncLoop,
                                 [&]() {
                                     const double pr = backend.fieldSaveProgress();
                                     if (pr > 0.0 && pr < 1.0)
                                         asyncProgress = true;
                                 });
                QObject::connect(&backend, &FieldBackend::fieldSaveStatusChanged, &asyncLoop,
                                 [&]() {
                                     if (!backend.fieldSaveStatus().isEmpty())
                                         asyncStatus = true;
                                 });
                QObject::connect(&backend, &FieldBackend::fieldSaveFinished, &asyncLoop,
                                 [&](const QVariantMap& r) {
                                     asyncFinished = true;
                                     asyncOk = r.value(QStringLiteral("ok")).toBool();
                                     asyncLoop.quit();
                                 });
                QTimer::singleShot(30000, &asyncLoop, &QEventLoop::quit);
                const QVariantMap asyncStart = backend.startFieldSaveByExtension(asyncPath);
                if (asyncStart.value(QStringLiteral("ok")).toBool())
                    asyncLoop.exec();
                const bool asyncAllOk = asyncStart.value(QStringLiteral("ok")).toBool() &&
                                        asyncStarted && asyncFinished && asyncOk && asyncProgress &&
                                        asyncStatus && !backend.fieldSaving() &&
                                        QFile::exists(asyncPath);
                if (!asyncAllOk) {
                    std::cout << "field:   FAIL асинхронное сохранение с прогрессом: start="
                              << asyncStart.value(QStringLiteral("ok")).toBool()
                              << ", started=" << asyncStarted << ", finished=" << asyncFinished
                              << ", ok=" << asyncOk << ", progress=" << asyncProgress
                              << ", status=" << asyncStatus
                              << ", stillSaving=" << backend.fieldSaving() << '\n';
                    ++failures;
                } else {
                    std::cout << "field:   асинхронное сохранение с прогрессом работает\n";
                }
                QFile::remove(asyncPath);
            }

            // Возвращаем ось по умолчанию (Z) для дальнейших проверок и перезапуска.
            backend.setZAbsolute(true);
            QFile::remove(fieldFilePath);
            QFile::remove(compressedFilePath);
            QFile::remove(corruptPath);
            QFile::remove(truncatedPath);
            QFile::remove(alienPath);
            QFile::remove(autoRawPath);
            QFile::remove(autoCompPath);
        }

        if (!backend.errorText().isEmpty())
            ++failures;

        if (!defaults && phase == 0) {
            phase = 1;
            QVariantMap fileParams = p;
            fileParams[QStringLiteral("terrainKind")] = QStringLiteral("file");
            fileParams[QStringLiteral("terrainFile")] = heightFile;
            fileParams[QStringLiteral("terrainAmplitude")] = 14.0;
            std::cout << "--- рельеф из файла высот ---\n";
            backend.start(fileParams);
            return;
        }

        if (phase == 1 && !backend.runInfo().contains(QStringLiteral("рельеф из файла")))
            ++failures;

        app.quit();
    });

    QTimer::singleShot(defaults ? 180000 : 120000, &app, [&]() {
        std::cout << "timeout\n";
        app.exit(2);
    });

    backend.start(p);
    app.exec();

    // Предупреждения о PML не должны наследоваться от прошлого расчёта:
    // после открытия поля или сеанса на карте другой результат и другие
    // настройки. Проверяем на заведомо слабом слое: иначе поле,
    // посчитанное с хорошим PML, получало бы совет от прежнего прогона.
    if (!defaults) {
        QVariantMap pmlParams;
        pmlParams[QStringLiteral("ny")] = 64;
        pmlParams[QStringLiteral("nz")] = 64;
        pmlParams[QStringLiteral("dy")] = 0.5;
        pmlParams[QStringLiteral("dz")] = 0.5;
        pmlParams[QStringLiteral("frequencyMHz")] = 1000.0;
        pmlParams[QStringLiteral("xMax")] = 20.0;
        pmlParams[QStringLiteral("dx")] = 1.0;
        pmlParams[QStringLiteral("antennaHeight")] = 5.0;
        pmlParams[QStringLiteral("beamWidthYDeg")] = 10.0;
        pmlParams[QStringLiteral("beamWidthZDeg")] = 10.0;
        pmlParams[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        pmlParams[QStringLiteral("pmlStrength")] = 8.0;
        pmlParams[QStringLiteral("slices")] = QStringLiteral("20");
        pmlParams[QStringLiteral("mode")] = QStringLiteral("attenuation");
        pmlParams[QStringLiteral("liveMap")] = 0;
        pmlParams[QStringLiteral("sorMaxIter")] = 40;
        pmlParams[QStringLiteral("sorTol")] = 1.0e-4;

        const QString plainField =
            QDir::temp().filePath(QStringLiteral("pwe_field_pml_warning.pwefield"));
        FieldBackend plain;
        QVariantMap plainParams = pmlParams;
        plainParams[QStringLiteral("pmlWidth")] = 16;
        const bool plainOk = runBackend(plain, plainParams) && plain.warningText().isEmpty() &&
                             plain.saveField(plainField).value(QStringLiteral("ok")).toBool();

        FieldBackend polluted;
        QVariantMap wideParams = pmlParams;
        // Два узла при силе 1 на грубой сетке дают около −16 дБ: оценка по
        // Im(1/s) = a/(1+a²), а не по числу узлов, поэтому слой действительно
        // слабый и предупреждение обязано появиться.
        wideParams[QStringLiteral("pmlWidth")] = 2;
        wideParams[QStringLiteral("pmlStrength")] = 1.0;
        wideParams[QStringLiteral("wideAngle")] = 1;
        const bool wideWarns = runBackend(polluted, wideParams) &&
                               polluted.warningText().contains(QStringLiteral("PML слаб"));
        const QVariantMap loadedPlain = polluted.loadField(plainField);
        const bool fieldClears =
            loadedPlain.value(QStringLiteral("ok")).toBool() && polluted.warningText().isEmpty();

        // Так же ведёт себя загрузка сеанса: backend.clearRunHints() должен
        // снять старую плашку, а повторная сборка среза — не вернуть её.
        const bool runAgain = runBackend(polluted, wideParams) &&
                              polluted.warningText().contains(QStringLiteral("PML слаб"));
        polluted.clearRunHints();
        const bool hintsCleared = polluted.warningText().isEmpty();
        polluted.selectSlice(0);
        const bool hintsStayCleared = polluted.warningText().isEmpty();

        const bool pmlHintsOk =
            plainOk && wideWarns && fieldClears && runAgain && hintsCleared && hintsStayCleared;
        if (!pmlHintsOk) {
            std::cout << "pml:     FAIL старые подсказки: plain=" << plainOk
                      << ", warning=" << wideWarns << ", field=" << fieldClears
                      << ", again=" << runAgain << ", cleared=" << hintsCleared
                      << ", stays=" << hintsStayCleared << '\n';
            ++failures;
        } else {
            std::cout << "pml:     предупреждение не наследуется от прошлого расчёта\n";
        }
        // Файл поля нужен только этой проверке: не оставляем его в %TEMP%.
        QFile::remove(plainField);
    }

    // Клин задаётся одним смещением по нормали к оси. Проверяем, что
    // terrainparams::config переводит его в прежние (x₀, y₀) так, что ось
    // остаётся на расстоянии |offset| от начала трассы при любом угле.
    {
        QVariantMap wp;
        wp[QStringLiteral("terrainKind")] = QStringLiteral("wedge");
        wp[QStringLiteral("wedgeOffset")] = 6.0;
        const double angles[] = {0.0, 45.0, 90.0, -30.0};
        bool ok = true;
        for (double angle : angles) {
            wp[QStringLiteral("wedgeAngleDeg")] = angle;
            const pwe::TerrainConfig wc = terrainparams::config(wp);
            const double a = angle * 3.14159265358979323846 / 180.0;
            // Проекция восстановленного центра на нормаль n = (−sin θ, cos θ).
            const double offset = wc.hillCenterY * std::cos(a) - wc.hillCenterX * std::sin(a);
            ok = ok && std::abs(offset - 6.0) < 1.0e-9;
        }
        if (!ok) {
            std::cout << "wedge:   FAIL смещение не переведено в центр\n";
            ++failures;
        }
    }

    // «Пирамида» должна доходить до конфигурации рельефа вместе с размерами
    // основания: это общий путь backend и 3D-вида.
    {
        QVariantMap pp;
        pp[QStringLiteral("terrainKind")] = QStringLiteral("pyramid");
        pp[QStringLiteral("terrainAmplitude")] = 7.0;
        pp[QStringLiteral("hillCenterX")] = 40.0;
        pp[QStringLiteral("hillCenterY")] = -5.0;
        pp[QStringLiteral("hillWidthX")] = 20.0;
        pp[QStringLiteral("hillWidth")] = 10.0;
        // Усечение задаётся в процентах: 50 — площадка вдвое меньше основания.
        pp[QStringLiteral("pyramidTruncation")] = 50.0;
        const pwe::TerrainConfig pc = terrainparams::config(pp);
        const pwe::TerrainSample apex = pwe::sampleTerrain(pc, 40.0, -5.0);
        const pwe::TerrainSample plateau = pwe::sampleTerrain(pc, 45.0, -5.0);
        const pwe::TerrainSample face = pwe::sampleTerrain(pc, 55.0, -5.0);
        const pwe::TerrainSample edge = pwe::sampleTerrain(pc, 60.0, -5.0);
        if (pc.kind != pwe::TerrainKind::Pyramid ||
            std::abs(pc.pyramidTopFraction - 0.5) > 1.0e-12 || std::abs(apex.h - 7.0) > 1.0e-12 ||
            std::abs(plateau.h - 7.0) > 1.0e-12 || std::abs(face.h - 3.5) > 1.0e-12 ||
            std::abs(face.hx + 7.0 / 10.0) > 1.0e-12 || edge.h != 0.0) {
            std::cout << "pyramid: FAIL тип, усечение, площадка или грани не дошли до "
                         "конфигурации\n";
            ++failures;
        }
    }

    // «Синусоида 2D»: периоды и фазы по X и Y должны доходить до
    // конфигурации рельефа — это общий путь backend и 3D-вида.
    {
        QVariantMap sp;
        sp[QStringLiteral("terrainKind")] = QStringLiteral("sin2d");
        sp[QStringLiteral("terrainAmplitude")] = 8.0;
        sp[QStringLiteral("terrainPeriodX")] = 80.0;
        sp[QStringLiteral("terrainPeriod")] = 60.0;
        sp[QStringLiteral("sin2dPhaseXDeg")] = 90.0;
        sp[QStringLiteral("sin2dPhaseYDeg")] = 90.0;
        const pwe::TerrainConfig sc = terrainparams::config(sp);
        // φx = φy = 90°: в (0,0) обе синусоиды в максимуме, h = A.
        const double h00 = pwe::sampleTerrain(sc, 0.0, 0.0).h;
        // Четверть периода по X: Sx = 0.5, Sy = 1 → h = A/2.
        const double h20 = pwe::sampleTerrain(sc, 20.0, 0.0).h;
        QVariantMap sp2 = sp;
        sp2[QStringLiteral("sin2dPhaseYDeg")] = -90.0;
        const double hZero = pwe::sampleTerrain(terrainparams::config(sp2), 0.0, 0.0).h;
        if (sc.kind != pwe::TerrainKind::Sinusoid2D || std::abs(sc.phaseXDeg - 90.0) > 1.0e-12 ||
            std::abs(sc.phaseYDeg - 90.0) > 1.0e-12 || std::abs(h00 - 8.0) > 1.0e-12 ||
            std::abs(h20 - 4.0) > 1.0e-12 || std::abs(hZero) > 1.0e-12) {
            std::cout << "sin2d:   FAIL периоды или фазы не дошли до конфигурации\n";
            ++failures;
        }
    }

    // «Морская поверхность»: высота, длина, направление, разброс и число
    // компонент должны доходить до конфигурации рельефа. Одна компонента без
    // разброса — бегущая волна вдоль X с фазой 0.73.
    {
        QVariantMap seaP;
        seaP[QStringLiteral("terrainKind")] = QStringLiteral("sea");
        seaP[QStringLiteral("terrainAmplitude")] = 4.0;
        seaP[QStringLiteral("terrainPeriod")] = 20.0;
        seaP[QStringLiteral("seaDirectionDeg")] = 35.0;
        seaP[QStringLiteral("seaSpreadDeg")] = 20.0;
        seaP[QStringLiteral("seaModes")] = 5;
        const pwe::TerrainConfig sc = terrainparams::config(seaP);
        QVariantMap regular = seaP;
        regular[QStringLiteral("seaDirectionDeg")] = 0.0;
        regular[QStringLiteral("seaSpreadDeg")] = 0.0;
        regular[QStringLiteral("seaModes")] = 1;
        const double h00 = pwe::sampleTerrain(terrainparams::config(regular), 0.0, 0.0).h;
        const double expected = 0.5 * 4.0 * (1.0 + std::sin(0.73));
        if (sc.kind != pwe::TerrainKind::Sea || std::abs(sc.seaDirectionDeg - 35.0) > 1.0e-12 ||
            std::abs(sc.seaSpreadDeg - 20.0) > 1.0e-12 || sc.seaModes != 5 ||
            std::abs(sc.period - 20.0) > 1.0e-12 || std::abs(h00 - expected) > 1.0e-12) {
            std::cout << "sea:     FAIL параметры волнения не дошли до конфигурации\n";
            ++failures;
        }
    }

    // Авто-сетка учитывает разрешение объекта с поправкой на локальное
    // автоуточнение (до ×2 внутри объекта в рамках бюджета памяти):
    // базовая сетка не раздувается сверх нужного, но остаётся достаточно
    // мелкой, чтобы после локального уточнения разрешить стенку тоннеля
    // (≥ 6 ячеек) и длину волны λ/(k·n) внутри диэлектрика.
    {
        QVariantMap gp;
        gp[QStringLiteral("frequencyMHz")] = 500.0; // λ = 0.6 м
        gp[QStringLiteral("xMax")] = 40.0;
        gp[QStringLiteral("beamWidthYDeg")] = 6.0;
        gp[QStringLiteral("beamWidthZDeg")] = 4.0;
        gp[QStringLiteral("antennaHeight")] = 10.0;
        gp[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        gp[QStringLiteral("quality")] = QStringLiteral("normal"); // λ/6 = 0.1 м
        gp[QStringLiteral("targetSpanY")] = 32.0;
        gp[QStringLiteral("targetHeightZ")] = 24.0;
        gp[QStringLiteral("pmlWidth")] = 8;
        gp[QStringLiteral("autoPml")] = 0;

        // Тонкая стенка 0.12 м: 6 ячеек требуют 0.02 м; с автоуточнением ×2
        // базовой сетке нужен шаг ≤ 0.04 м (< λ/6 = 0.1 м).
        QVariantMap tunnel;
        tunnel[QStringLiteral("enabled")] = true;
        tunnel[QStringLiteral("shape")] = QStringLiteral("tunnel");
        tunnel[QStringLiteral("centerX")] = 20.0;
        tunnel[QStringLiteral("centerY")] = 0.0;
        tunnel[QStringLiteral("tunnelLength")] = 12.0;
        tunnel[QStringLiteral("tunnelHeight")] = 6.0;
        tunnel[QStringLiteral("archWidth")] = 4.0;
        tunnel[QStringLiteral("archHeight")] = 2.0;
        tunnel[QStringLiteral("wallThickness")] = 0.12;
        tunnel[QStringLiteral("opaque")] = true;
        tunnel[QStringLiteral("reflectionPasses")] = 1;

        QVariantMap thinWall = gp;
        thinWall[QStringLiteral("objects")] = QVariantList{tunnel};
        const QVariantMap thinGrid = backend.suggestGrid(thinWall);
        const double wallLimit = 0.12 / 6.0;
        const bool wallOk =
            thinGrid.value(QStringLiteral("objectRefined")).toBool() &&
            std::abs(thinGrid.value(QStringLiteral("objectStepLimit")).toDouble() - wallLimit) <
                1.0e-9 &&
            thinGrid.value(QStringLiteral("dy")).toDouble() <= wallLimit * 2.0 + 1.0e-9 &&
            thinGrid.value(QStringLiteral("dz")).toDouble() <= wallLimit * 2.0 + 1.0e-9 &&
            thinGrid.value(QStringLiteral("note"))
                .toString()
                .contains(QStringLiteral("разрешением объекта"));
        if (!wallOk) {
            std::cout << "grid:    FAIL тонкая стенка не ограничила авто-сетку: dy="
                      << thinGrid.value(QStringLiteral("dy")).toDouble()
                      << ", dz=" << thinGrid.value(QStringLiteral("dz")).toDouble()
                      << ", limit=" << thinGrid.value(QStringLiteral("objectStepLimit")).toDouble()
                      << ", note="
                      << thinGrid.value(QStringLiteral("note")).toString().toStdString() << '\n';
            ++failures;
        }

        // Диэлектрик εr = 80: для «Обычной» предел λ/(6·n) ≈ 0.01118 м; с
        // локальным уточнением (до ×2, если бюджет ОЗУ позволяет) базовый шаг
        // остаётся в пределах dielLimit × 2.
        QVariantMap diel = tunnel;
        diel[QStringLiteral("shape")] = QStringLiteral("box");
        diel[QStringLiteral("sizeX")] = 8.0;
        diel[QStringLiteral("sizeY")] = 8.0;
        diel[QStringLiteral("sizeZ")] = 8.0;
        diel[QStringLiteral("opaque")] = false;
        diel[QStringLiteral("epsR")] = 80.0;
        diel[QStringLiteral("sigma")] = 0.0;
        QVariantMap dielParams = gp;
        dielParams[QStringLiteral("objects")] = QVariantList{diel};
        const QVariantMap dielGrid = backend.suggestGrid(dielParams);
        const double lambda = 300.0 / 500.0;
        const double dielLimit = lambda / (6.0 * std::sqrt(80.0));
        const bool dielOk =
            dielGrid.value(QStringLiteral("objectRefined")).toBool() &&
            std::abs(dielGrid.value(QStringLiteral("objectStepLimit")).toDouble() - dielLimit) <
                1.0e-9 &&
            dielGrid.value(QStringLiteral("dy")).toDouble() <= dielLimit * 2.0 + 1.0e-9 &&
            dielGrid.value(QStringLiteral("note"))
                .toString()
                .contains(QStringLiteral("разрешением объекта"));
        if (!dielOk) {
            std::cout << "grid:    FAIL диэлектрик не ограничил авто-сетку: limit="
                      << dielGrid.value(QStringLiteral("objectStepLimit")).toDouble()
                      << ", ожидалось " << dielLimit << ", note="
                      << dielGrid.value(QStringLiteral("note")).toString().toStdString() << '\n';
            ++failures;
        }

        // «Черновик» согласует делитель с качеством: λ/(4·n) вместо λ/(6·n).
        QVariantMap dielDraftParams = dielParams;
        dielDraftParams[QStringLiteral("quality")] = QStringLiteral("draft");
        const QVariantMap dielDraftGrid = backend.suggestGrid(dielDraftParams);
        const double draftLimit = lambda / (4.0 * std::sqrt(80.0));
        if (std::abs(dielDraftGrid.value(QStringLiteral("objectStepLimit")).toDouble() -
                     draftLimit) > 1.0e-9 ||
            dielDraftGrid.value(QStringLiteral("dy")).toDouble() > draftLimit * 2.0 + 1.0e-9) {
            std::cout << "grid:    FAIL «Черновик» не согласовал предел диэлектрика: limit="
                      << dielDraftGrid.value(QStringLiteral("objectStepLimit")).toDouble()
                      << ", ожидалось " << draftLimit << '\n';
            ++failures;
        }

        // Если ключ quality не передан (как в calcParams() Main.qml), качество
        // восстанавливается из фактического шага dy/dz: черновичная сетка
        // λ/4.3 даёт qualityDiv=4, поэтому advise не выводит ложное
        // предупреждение по нормальному λ/6.
        QVariantMap inferred = dielParams;
        inferred.remove(QStringLiteral("quality"));
        inferred[QStringLiteral("ny")] = 1024;
        inferred[QStringLiteral("nz")] = 512;
        inferred[QStringLiteral("dy")] = 0.0629;
        inferred[QStringLiteral("dz")] = 0.0702;
        inferred[QStringLiteral("frequencyMHz")] = 1000.0;
        inferred[QStringLiteral("xMax")] = 180.0;
        QVariantMap inferredObj = diel;
        inferredObj[QStringLiteral("epsR")] = 4.0;
        inferredObj[QStringLiteral("sigma")] = 0.001;
        inferredObj[QStringLiteral("sizeX")] = 30.0;
        inferredObj[QStringLiteral("centerX")] = 90.0;
        inferredObj[QStringLiteral("centerY")] = 0.0;
        inferred[QStringLiteral("objects")] = QVariantList{inferredObj};
        const QVariantMap inferredAdvice = backend.advise(inferred);
        if (inferredAdvice.value(QStringLiteral("objectWarning")).toBool() ||
            inferredAdvice.value(QStringLiteral("objectInfo")).toString().isEmpty()) {
            std::cout << "grid:    FAIL без ключа quality advise не восстановил качество из "
                         "шага: warning="
                      << inferredAdvice.value(QStringLiteral("objectWarning")).toBool() << ", note="
                      << inferredAdvice.value(QStringLiteral("objectNote")).toString().toStdString()
                      << ", info="
                      << inferredAdvice.value(QStringLiteral("objectInfo")).toString().toStdString()
                      << '\n';
            ++failures;
        }

        // Явный ключ quality из авто-сетки должен иметь приоритет над
        // восстановлением из фактического шага: при округлении Ny/Nz до
        // степени двойки шаг мельче целевого, и «Обычная»/«Черновик» иначе
        // проверяются по более строгому λ/(8·n) или λ/(6·n).
        {
            QVariantMap qp;
            qp[QStringLiteral("frequencyMHz")] = 1000.0;
            qp[QStringLiteral("xMax")] = 20.0;
            qp[QStringLiteral("ny")] = 128;
            qp[QStringLiteral("nz")] = 128;
            qp[QStringLiteral("dy")] = 0.03;
            qp[QStringLiteral("dz")] = 0.03;
            qp[QStringLiteral("dx")] = 0.5;
            qp[QStringLiteral("pmlWidth")] = 8;
            qp[QStringLiteral("autoPml")] = 0;
            qp[QStringLiteral("terrainKind")] = QStringLiteral("flat");
            QVariantMap qobj;
            qobj[QStringLiteral("enabled")] = true;
            qobj[QStringLiteral("shape")] = QStringLiteral("box");
            qobj[QStringLiteral("centerX")] = 10.0;
            qobj[QStringLiteral("centerY")] = 0.0;
            qobj[QStringLiteral("baseZ")] = 0.0;
            qobj[QStringLiteral("sizeX")] = 2.0;
            qobj[QStringLiteral("sizeY")] = 1.0;
            qobj[QStringLiteral("sizeZ")] = 1.0;
            qobj[QStringLiteral("epsR")] = 15.0;
            qobj[QStringLiteral("sigma")] = 0.0;
            qobj[QStringLiteral("opaque")] = false;
            qobj[QStringLiteral("reflectionPasses")] = 1;
            qp[QStringLiteral("objects")] = QVariantList{qobj};

            QVariantMap qDraft = qp;
            qDraft[QStringLiteral("quality")] = QStringLiteral("draft");
            const QVariantMap draftAdvice = backend.advise(qDraft);
            const bool draftOk = !draftAdvice.value(QStringLiteral("objectWarning")).toBool();

            QVariantMap qNormal = qp;
            qNormal[QStringLiteral("quality")] = QStringLiteral("normal");
            qNormal[QStringLiteral("autoGrid")] = 1;
            const QVariantMap normalAdvice = backend.advise(qNormal);
            const QString normalNote = normalAdvice.value(QStringLiteral("objectNote")).toString();
            const bool normalOk = normalAdvice.value(QStringLiteral("objectWarning")).toBool() &&
                                  normalNote.contains(QStringLiteral("0.013")) &&
                                  normalNote.contains(QStringLiteral("Авто-сетка уже включена")) &&
                                  !normalNote.contains(QStringLiteral("Включите авто-сетку"));

            QVariantMap qNormalManual = qNormal;
            qNormalManual[QStringLiteral("autoGrid")] = 0;
            const QString manualNote =
                backend.advise(qNormalManual).value(QStringLiteral("objectNote")).toString();
            const bool manualOk = manualNote.contains(QStringLiteral("Включите авто-сетку"));

            QVariantMap qFine = qp;
            qFine[QStringLiteral("quality")] = QStringLiteral("fine");
            const QString fineNote =
                backend.advise(qFine).value(QStringLiteral("objectNote")).toString();
            const bool fineOk = fineNote.contains(QStringLiteral("0.010"));

            if (!draftOk || !normalOk || !manualOk || !fineOk) {
                std::cout << "grid:    FAIL качество авто-сетки не дошло до advise: draftOk="
                          << draftOk << ", normalOk=" << normalOk << ", manualOk=" << manualOk
                          << ", fineOk=" << fineOk << ", normalNote=" << normalNote.toStdString()
                          << '\n';
                ++failures;
            }
        }
    }

    // Контуры объектов в срезе: тоннель даёт замкнутый контур оболочки
    // (наружная и внутренняя арки, стенки), он попадает в profile (полосы)
    // и сохраняется/читается файлом поля.
    {
        QVariantMap tp;
        tp[QStringLiteral("ny")] = 64;
        tp[QStringLiteral("nz")] = 64;
        tp[QStringLiteral("dy")] = 0.5;
        tp[QStringLiteral("dz")] = 0.5;
        tp[QStringLiteral("frequencyMHz")] = 1000.0;
        tp[QStringLiteral("xMax")] = 20.0;
        tp[QStringLiteral("dx")] = 2.0;
        tp[QStringLiteral("antennaHeight")] = 8.0;
        tp[QStringLiteral("beamWidthYDeg")] = 10.0;
        tp[QStringLiteral("beamWidthZDeg")] = 10.0;
        tp[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        tp[QStringLiteral("pmlWidth")] = 8;
        tp[QStringLiteral("slices")] = QStringLiteral("10");
        tp[QStringLiteral("mode")] = QStringLiteral("attenuation");
        tp[QStringLiteral("liveMap")] = 0;
        tp[QStringLiteral("sorMaxIter")] = 40;
        tp[QStringLiteral("sorTol")] = 1.0e-4;

        QVariantMap tunnel;
        tunnel[QStringLiteral("enabled")] = true;
        tunnel[QStringLiteral("shape")] = QStringLiteral("tunnel");
        tunnel[QStringLiteral("centerX")] = 10.0;
        tunnel[QStringLiteral("centerY")] = 0.0;
        tunnel[QStringLiteral("baseZ")] = 0.0;
        tunnel[QStringLiteral("tunnelLength")] = 8.0;
        tunnel[QStringLiteral("tunnelHeight")] = 6.0;
        tunnel[QStringLiteral("archWidth")] = 6.0;
        tunnel[QStringLiteral("archHeight")] = 3.0;
        tunnel[QStringLiteral("wallThickness")] = 0.75;
        tunnel[QStringLiteral("opaque")] = true;
        tunnel[QStringLiteral("reflectionPasses")] = 1;
        tp[QStringLiteral("objects")] = QVariantList{tunnel};

        FieldBackend contourBackend;
        const bool ran = runBackend(contourBackend, tp);
        const QVariantMap sd = contourBackend.sliceData();
        const QVariantList objs = sd.value(QStringLiteral("objects")).toList();
        bool contoursOk = false;
        if (!objs.isEmpty()) {
            const QVariantMap om = objs.first().toMap();
            const QVariantList cs = om.value(QStringLiteral("contours")).toList();
            contoursOk = om.value(QStringLiteral("shape")).toString() == QStringLiteral("tunnel") &&
                         cs.size() >= 1;
            for (const QVariant& cVar : cs) {
                const QVariantMap cm = cVar.toMap();
                if (cm.value(QStringLiteral("points")).toList().size() < 8 ||
                    !cm.value(QStringLiteral("closed")).toBool())
                    contoursOk = false;
            }
        }
        const QVariantMap vprof = contourBackend.profile(QStringLiteral("vertical"), 0.0);
        const QVariantMap hprof = contourBackend.profile(QStringLiteral("horizontal"), 2.0);
        const bool profileOk = !vprof.value(QStringLiteral("objectBands")).toList().isEmpty() &&
                               !hprof.value(QStringLiteral("objectBands")).toList().isEmpty();

        const QString fieldPath =
            QDir::temp().filePath(QStringLiteral("pwe_field_objects.pwefield"));
        const QVariantMap saved = contourBackend.saveField(fieldPath);
        FieldBackend restored;
        const QVariantMap loaded = restored.loadField(fieldPath);
        const QVariantList loadedObjs =
            restored.sliceData().value(QStringLiteral("objects")).toList();
        bool roundtripOk = saved.value(QStringLiteral("ok")).toBool() &&
                           loaded.value(QStringLiteral("ok")).toBool() &&
                           loadedObjs.size() == objs.size();
        if (roundtripOk && !loadedObjs.isEmpty()) {
            const QVariantList cs1 =
                objs.first().toMap().value(QStringLiteral("contours")).toList();
            const QVariantList cs2 =
                loadedObjs.first().toMap().value(QStringLiteral("contours")).toList();
            roundtripOk = cs1.size() == cs2.size();
            if (roundtripOk && !cs1.isEmpty()) {
                const QVariantList p1 =
                    cs1.first().toMap().value(QStringLiteral("points")).toList();
                const QVariantList p2 =
                    cs2.first().toMap().value(QStringLiteral("points")).toList();
                roundtripOk = p1.size() == p2.size() && p1.size() >= 8;
            }
        }
        QFile::remove(fieldPath);

        if (!ran || !contoursOk || !profileOk || !roundtripOk) {
            std::cout << "objects: FAIL контуры объектов: ran=" << ran << ", slice=" << contoursOk
                      << ", profile=" << profileOk << ", file=" << roundtripOk
                      << ", sliceObjects=" << objs.size()
                      << ", vbands=" << vprof.value(QStringLiteral("objectBands")).toList().size()
                      << ", hbands=" << hprof.value(QStringLiteral("objectBands")).toList().size()
                      << '\n';
            for (const QVariant& ov : objs) {
                const QVariantMap om = ov.toMap();
                const QVariantList cs = om.value(QStringLiteral("contours")).toList();
                std::cout << "  object shape="
                          << om.value(QStringLiteral("shape")).toString().toStdString()
                          << " contours=" << cs.size() << '\n';
                for (const QVariant& cv : cs) {
                    const QVariantMap cm = cv.toMap();
                    std::cout << "    closed=" << cm.value(QStringLiteral("closed")).toBool()
                              << " pts=" << cm.value(QStringLiteral("points")).toList().size()
                              << '\n';
                }
            }
            ++failures;
        } else {
            std::cout << "objects: контуры тоннеля есть на срезе, в профиле и в файле поля\n";
        }
    }

    // Сечение МКД через фасад: бетон и стекло окон дают отдельные контуры,
    // чтобы 2D-карта показывала вырезы под окна, а не сплошную стену.
    {
        QVariantMap tp;
        tp[QStringLiteral("ny")] = 64;
        tp[QStringLiteral("nz")] = 64;
        tp[QStringLiteral("dy")] = 0.5;
        tp[QStringLiteral("dz")] = 0.5;
        tp[QStringLiteral("frequencyMHz")] = 1000.0;
        tp[QStringLiteral("xMax")] = 20.0;
        tp[QStringLiteral("dx")] = 2.0;
        tp[QStringLiteral("antennaHeight")] = 8.0;
        tp[QStringLiteral("beamWidthYDeg")] = 10.0;
        tp[QStringLiteral("beamWidthZDeg")] = 10.0;
        tp[QStringLiteral("terrainKind")] = QStringLiteral("flat");
        tp[QStringLiteral("pmlWidth")] = 8;
        tp[QStringLiteral("slices")] = QStringLiteral("7.65");
        tp[QStringLiteral("mode")] = QStringLiteral("attenuation");
        tp[QStringLiteral("liveMap")] = 0;
        tp[QStringLiteral("sorMaxIter")] = 30;
        tp[QStringLiteral("sorTol")] = 1.0e-4;

        QVariantMap tower;
        tower[QStringLiteral("enabled")] = true;
        tower[QStringLiteral("shape")] = QStringLiteral("tower");
        tower[QStringLiteral("centerX")] = 10.0;
        tower[QStringLiteral("centerY")] = 0.0;
        tower[QStringLiteral("baseZ")] = 0.0;
        tower[QStringLiteral("sizeX")] = 5.0;
        tower[QStringLiteral("sizeY")] = 4.0;
        tower[QStringLiteral("floors")] = 1;
        tower[QStringLiteral("ceilingHeight")] = 3.0;
        tower[QStringLiteral("wallThickness")] = 0.3;
        tower[QStringLiteral("glazing")] = QStringLiteral("double");
        tower[QStringLiteral("windowWalls")] = 1;
        tower[QStringLiteral("epsR")] = 2.0;
        tower[QStringLiteral("sigma")] = 0.0;
        tower[QStringLiteral("opaque")] = false;
        tower[QStringLiteral("reflectionPasses")] = 1;
        tp[QStringLiteral("objects")] = QVariantList{tower};

        FieldBackend towerBackend;
        const bool ran = runBackend(towerBackend, tp);
        const QVariantList objs =
            towerBackend.sliceData().value(QStringLiteral("objects")).toList();
        bool splitOk = false;
        if (!objs.isEmpty()) {
            const QVariantMap om = objs.first().toMap();
            const QVariantList cs = om.value(QStringLiteral("contours")).toList();
            const QVariantList gs = om.value(QStringLiteral("glassContours")).toList();
            splitOk = om.value(QStringLiteral("shape")).toString() == QStringLiteral("tower") &&
                      !cs.isEmpty() && !gs.isEmpty();
        }
        const QString fieldPath =
            QDir::temp().filePath(QStringLiteral("pwe_field_tower_slice.pwefield"));
        const QVariantMap saved = towerBackend.saveField(fieldPath);
        FieldBackend restoredTower;
        const QVariantMap loaded = restoredTower.loadField(fieldPath);
        const QVariantList loadedObjs =
            restoredTower.sliceData().value(QStringLiteral("objects")).toList();
        const bool glassRoundtrip =
            saved.value(QStringLiteral("ok")).toBool() &&
            loaded.value(QStringLiteral("ok")).toBool() && !loadedObjs.isEmpty() &&
            !loadedObjs.first().toMap().value(QStringLiteral("glassContours")).toList().isEmpty();
        QFile::remove(fieldPath);
        if (!ran || !splitOk || !glassRoundtrip) {
            std::cout << "objects: FAIL контуры МКД: ran=" << ran << ", split=" << splitOk
                      << ", file=" << glassRoundtrip << "\n";
            ++failures;
        } else {
            std::cout << "objects: МКД — бетон и окна разделены на срезе и в файле поля\n";
        }
    }

    // Файл высот использовался основным прогоном (рельеф из файла): не
    // оставляем его в %TEMP%.
    if (!heightFile.isEmpty())
        QFile::remove(heightFile);

    std::cout << (failures == 0 ? "BACKEND OK\n" : "BACKEND FAIL\n");
    return failures == 0 ? 0 : 1;
}
