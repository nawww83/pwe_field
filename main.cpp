#include "fieldbackend.h"
#include "fieldmapitem.h"
#include "logging.hpp"
#include "profileitem.h"
#include "pwe_version.h"
#include "terrainviewitem.h"

#include <QFileInfo>
#include <QGuiApplication>
#include <QIcon>
#include <QQmlApplicationEngine>
#include <QQmlContext>
#include <QQuickStyle>
#include <QStandardPaths>
#include <QTimer>
#include <QUrl>
#include <QtQml>

#include <atomic>
#include <cstdio>
#include <cstring>
#include <string>

// Решатель и БПФ собираются с -mavx2 -mfma (см. CMakeLists.txt): на x86-64
// без AVX2/FMA бинарник упал бы с SIGILL где-то внутри расчёта. Проверяем
// процессор до первого обращения к ядру и сообщаем причину вместо падения.
// main.cpp входит в apppwe_field и компилируется без этих флагов, поэтому
// сама проверка на базовом наборе инструкций безопасна.
#if defined(__x86_64__) || defined(__i386__)
#if defined(__GNUC__) || defined(__clang__)
#define PWE_HAVE_CPU_CHECK 1
#endif
#endif

namespace {

// Проверка запуска без дисплея (CTest: pwe_qml, PWE_SMOKE_TEST=1). QML-слоя
// тестов в проекте нет, а ошибки компонентов (неразрешённый тип, незаданное
// required-свойство, цикл в биндинге) видны только при создании объектов.
// Приложение поднимает окно, ждёт пару секунд и завершается; любое
// предупреждение или ошибка Qt/QML/C++ (включая qWarning из инициализации
// шейдеров/RHI) делает проверку неуспешной.
std::atomic<int> g_smokeProblems{0};
bool g_smokeTest = false;

// Журнал закрывается в деструкторе стража, объявленного до QGuiApplication:
// локальные объекты разрушаются в обратном порядке, поэтому журнал переживает
// и QML-движок, и само приложение — финальные сообщения при их разрушении
// успевают попасть в файл.
struct LogCloser {
    ~LogCloser() { pwe::logging::close(); }
};

const char* levelName(QtMsgType type)
{
    switch (type) {
    case QtDebugMsg:
        return "DEBUG";
    case QtInfoMsg:
        return "INFO";
    case QtWarningMsg:
        return "WARN";
    case QtCriticalMsg:
        return "ERROR";
    case QtFatalMsg:
        return "FATAL";
    }
    return "INFO";
}

// Все сообщения Qt (включая QML-предупреждения) идут в файловый журнал и в
// stderr. Так после запуска через хаб видно, что происходило: stderr у
// отсоединённого процесса теряется, а файл остаётся.
void appMessageHandler(QtMsgType type, const QMessageLogContext& context, const QString& message)
{
    std::string text = message.toStdString();
    // Совсем длинные дампы (например, от QML) не должны раздувать журнал.
    constexpr std::size_t kMaxChars = 8000;
    if (text.size() > kMaxChars)
        text = text.substr(0, kMaxChars) + "…";

    const char* category = context.category ? context.category : "";
    if (*category && std::strcmp(category, "default") != 0)
        text = std::string("[") + category + "] " + text;
    pwe::logging::write(levelName(type), text);

    if (g_smokeTest && (type == QtWarningMsg || type == QtCriticalMsg || type == QtFatalMsg))
        ++g_smokeProblems;
}

} // namespace

int main(int argc, char* argv[])
{
#ifdef PWE_HAVE_CPU_CHECK
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma")) {
        std::fprintf(stderr, "PWE Field: для расчёта нужен процессор x86-64 с AVX2 и FMA.\n"
                             "Соберите проект без -mavx2 -mfma (см. CMakeLists.txt, раздел "
                             "«Плавающая точка»).\n");
        return 1;
    }
#endif

    g_smokeTest = qEnvironmentVariableIsSet("PWE_SMOKE_TEST");
    const bool smokeTest = g_smokeTest;

    const LogCloser logCloser;
    QGuiApplication app(argc, argv);

    QQuickStyle::setStyle(QStringLiteral("Material"));

    app.setOrganizationName(QStringLiteral("PweField"));
    app.setOrganizationDomain(QStringLiteral("pwe.local"));
    app.setApplicationName(QStringLiteral("PWE Field"));

    // Иконка окна и панели задач. Тот же .ico встроен в exe (app.rc), поэтому
    // проводник и ярлыки хаба берут её без отдельного файла рядом.
    app.setWindowIcon(QIcon(QStringLiteral(":/icons/pwe_field.ico")));

    // Полная версия — «1.1.0 (сборка 12)»: видна в заголовке окна и в
    // свойствах приложения. Номер сборки увеличивается при конфигурации
    // CMake (см. build_number.txt в каталоге сборки), поэтому по нему
    // видно, какой именно exe запущен.
    const QString version = QStringLiteral("%1 (сборка %2)")
                                .arg(QStringLiteral(PWE_VERSION_STRING))
                                .arg(PWE_BUILD_NUMBER);
    app.setApplicationVersion(version);

    // ------------------------------------------------------------------
    // Файловый журнал
    //
    // Каталог — стандартный каталог локальных данных приложения
    // (%LOCALAPPDATA%\PweField\PWE Field\). Если он недоступен, пробуем каталог
    // exe, иначе остаётся только stderr. Имя файла содержит pid и время
    // старта (pwe_field-<pid>-<дата-время>.log): на одной машине могут идти
    // два расчёта параллельно, и общий файл они дописывали бы вперемешку.
    // Путь показывается в интерфейсе (appLogPath), чтобы журнал этого запуска
    // можно было найти после счёта.
    // ------------------------------------------------------------------
    QString logPath;
    const QString dataDir = QStandardPaths::writableLocation(QStandardPaths::AppLocalDataLocation);
    if (!dataDir.isEmpty() && pwe::logging::openInDirectory(dataDir.toStdString()))
        logPath = QString::fromStdString(pwe::logging::path());
    else if (pwe::logging::openInDirectory(QCoreApplication::applicationDirPath().toStdString()))
        logPath = QString::fromStdString(pwe::logging::path());
    qInstallMessageHandler(appMessageHandler);
    pwe::logging::event(QStringLiteral("Запуск PWE Field %1; exe: %2; журнал: %3")
                            .arg(version, QCoreApplication::applicationFilePath(),
                                 logPath.isEmpty() ? QStringLiteral("только stderr") : logPath)
                            .toStdString());
    QObject::connect(&app, &QCoreApplication::aboutToQuit, []() {
        pwe::logging::event(QStringLiteral("Выход из приложения").toStdString());
    });

    // Каталог журналов — для кнопки «Логи»: она открывает его в проводнике.
    // Наружу отдаём и обычный путь (для подсказки), и готовый file:-URL:
    // собирать URL из пути в QML пришлось бы вручную, а в %LOCALAPPDATA%
    // встречаются пробелы и не-ASCII символы (имя учётной записи).
    const QString logDir = logPath.isEmpty() ? QString() : QFileInfo(logPath).absolutePath();
    const QString logDirUrl = logDir.isEmpty() ? QString() : QUrl::fromLocalFile(logDir).toString();

    qmlRegisterType<FieldBackend>("PweField", 1, 0, "FieldBackend");
    qmlRegisterType<FieldMapItem>("PweField", 1, 0, "FieldMapItem");
    qmlRegisterType<ProfileItem>("PweField", 1, 0, "ProfileItem");
    qmlRegisterType<TerrainViewItem>("PweField", 1, 0, "TerrainView");

    QQmlApplicationEngine engine;
    engine.rootContext()->setContextProperty(QStringLiteral("appVersion"), version);
    // PID приложения — для заголовка окна. По нему в имени файла журнала
    // (pwe_field-<pid>-<дата-время>.log) видно, какой именно запуск открыть.
    engine.rootContext()->setContextProperty(QStringLiteral("appPid"),
                                             QString::number(QCoreApplication::applicationPid()));
    // Путь к журналу — для подсказки в интерфейсе. Пустая строка означает,
    // что файл открыть не удалось и журнал идёт только в stderr.
    engine.rootContext()->setContextProperty(QStringLiteral("appLogPath"), logPath);
    // Каталог журналов: appLogDir — для подсказки, appLogDirUrl — для кнопки
    // «Логи» (Qt.openUrlExternally принимает готовый URL).
    engine.rootContext()->setContextProperty(QStringLiteral("appLogDir"), logDir);
    engine.rootContext()->setContextProperty(QStringLiteral("appLogDirUrl"), logDirUrl);
    QObject::connect(
        &engine, &QQmlApplicationEngine::objectCreationFailed, &app,
        []() { QCoreApplication::exit(-1); }, Qt::QueuedConnection);

    engine.loadFromModule("PweField", "Main");

    // Проверка запуска без дисплея: даём QML создать окно и все компоненты,
    // затем выходим с кодом, зависящим от того, были ли ошибки QML.
    if (smokeTest) {
        // Заодно проверяем, что таблицы из backend дошли до QML: по ним
        // строятся списки типов рельефа и величины среза, и молча пустой
        // ComboBox выглядел бы как рабочий.
        const QList<QObject*> roots = engine.rootObjects();
        if (roots.size() != 1) {
            std::fprintf(stderr, "PWE Field: QML создал %lld корневых объектов\n",
                         static_cast<long long>(roots.size()));
            ++g_smokeProblems;
        } else {
            const QObject* root = roots.first();
            const int kinds = root->property("terrainKinds").toList().size();
            const int modes = root->property("displayModes").toList().size();
            const int kindKeys = root->property("terrainKindKeys").toStringList().size();
            const int modeKeys = root->property("displayModeKeys").toStringList().size();
            if (kinds < 2 || modes < 1 || kindKeys != kinds || modeKeys != modes) {
                std::fprintf(stderr, "PWE Field: таблицы QML не совпадают: %d/%d, %d/%d\n", kinds,
                             kindKeys, modes, modeKeys);
                ++g_smokeProblems;
            }
        }

        QTimer::singleShot(2000, &app,
                           []() { QCoreApplication::exit(g_smokeProblems.load() == 0 ? 0 : 1); });
    }

    // aboutToQuit запишет «Выход из приложения», после exec() разрушатся
    // QML-движок и QGuiApplication, и только затем LogCloser закроет журнал.
    return QGuiApplication::exec();
}
