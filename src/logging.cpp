#include "logging.hpp"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <limits>
#include <mutex>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <process.h>
#include <windows.h>
#else
#include <signal.h>
#include <unistd.h>
#endif

namespace pwe {
namespace logging {
namespace {

std::mutex g_mutex;
std::ofstream g_file;
std::string g_path;

// Старый журнал больше лимита — отодвигаем в «.1», чтобы файл не рос
// бесконечно. Ошибки ротации не критичны: просто продолжим дописывать.
constexpr std::uintmax_t kMaxBytes = 8ull * 1024ull * 1024ull;

// Сколько журналов держим в каталоге, включая файл текущего процесса.
// Параллельные запуски создают по файлу каждый, поэтому без лимита каталог
// рос бы бесконечно.
constexpr std::size_t kKeepLogFiles = 10;

// Свежие файлы не трогаем, даже если их pid уже не жив (процесс только что
// завершился или pid переиспользован): за это время его успеет закрыть сам
// процесс или следующий запуск уберёт файл по возрасту.
constexpr auto kRecentLogAge = std::chrono::minutes(10);

// Идентификатор процесса — часть имени файла журнала. Разные процессы пишут
// разные файлы: общего мьютекса у них нет, а ротация в одном процессе
// переименовывает файл, который другой держит открытым (см. logging.hpp).
unsigned long processId()
{
#ifdef _WIN32
    return static_cast<unsigned long>(_getpid());
#else
    return static_cast<unsigned long>(::getpid());
#endif
}

// Жив ли процесс с данным pid. Нужен, чтобы чистка каталога не пыталась
// удалить журнал параллельно работающего pwe_field: на Windows удаление
// открытого файла вернёт ошибку, а на Linux файл исчезнет из каталога,
// хотя процесс продолжит писать в открытый дескриптор (журнал станет
// «потерянным»). При ошибке доступа считаем процесс живым — безопаснее
// оставить чужой файл, чем удалить работающий.
bool processAlive(unsigned long pid)
{
    if (pid == 0)
        return false;
#ifdef _WIN32
    if (pid > static_cast<unsigned long>(std::numeric_limits<DWORD>::max()))
        return false;
    HANDLE handle = OpenProcess(SYNCHRONIZE, FALSE, static_cast<DWORD>(pid));
    if (!handle)
        return GetLastError() == ERROR_ACCESS_DENIED;
    const bool alive = WaitForSingleObject(handle, 0) == WAIT_TIMEOUT;
    CloseHandle(handle);
    return alive;
#else
    if (pid > static_cast<unsigned long>(std::numeric_limits<pid_t>::max()))
        return false;
    if (::kill(static_cast<pid_t>(pid), 0) == 0)
        return true;
    return errno == EPERM;
#endif
}

std::tm localTime(std::time_t t)
{
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    return tm;
}

// Имя файла: pid плюс время старта. Одного pid недостаточно: система
// переиспользует номера (на Windows — активно, на Linux — после переполнения
// pid_max). Новый запуск с тем же pid дописывал бы в файл давнего прогона
// через append, а ротация по 8 МБ затирала бы его историю. Время старта
// делает имя уникальным для каждого запуска.
std::string fileNameImpl()
{
    static const std::string name = [] {
        const auto now = std::chrono::system_clock::now();
        const std::tm tm = localTime(std::chrono::system_clock::to_time_t(now));

        char buf[64];
        std::snprintf(buf, sizeof(buf), "pwe_field-%lu-%04d%02d%02d-%02d%02d%02d.log", processId(),
                      tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min,
                      tm.tm_sec);
        return std::string(buf);
    }();
    return name;
}

// Строка журнала: локальное время с миллисекундами. Локальное, а не UTC,
// потому что по нему сверяют с тем, что видели на экране.
std::string timestamp()
{
    using namespace std::chrono;
    const auto now = system_clock::now();
    const std::tm tm = localTime(system_clock::to_time_t(now));
    const auto ms = duration_cast<milliseconds>(now.time_since_epoch()) % 1000;

    char buf[32];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02d %02d:%02d:%02d.%03d", tm.tm_year + 1900,
                  tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec,
                  static_cast<int>(ms.count()));
    return buf;
}

void rotateIfNeeded(const std::string& path)
{
    std::error_code ec;
    const std::uintmax_t size = std::filesystem::file_size(path, ec);
    if (ec || size <= kMaxBytes)
        return;

    const std::string backup = path + ".1";
    std::filesystem::remove(backup, ec);
    std::filesystem::rename(path, backup, ec);
}

// Разбор pid из имени журнала: «pwe_field-<pid>…». Возвращает позицию после
// цифр pid в endPos, чтобы вызывающий мог проверить остаток имени.
bool parseProcessLogPid(const std::string& name, unsigned long& pid, std::size_t& endPos)
{
    const std::string prefix = "pwe_field-";
    if (name.rfind(prefix, 0) != 0)
        return false;
    std::size_t pos = prefix.size();
    const std::size_t begin = pos;
    unsigned long value = 0;
    while (pos < name.size() && name[pos] >= '0' && name[pos] <= '9') {
        const unsigned long digit = static_cast<unsigned long>(name[pos] - '0');
        if (value > (std::numeric_limits<unsigned long>::max() - digit) / 10)
            return false;
        value = value * 10 + digit;
        ++pos;
    }
    if (pos == begin)
        return false;
    pid = value;
    endPos = pos;
    return true;
}

// Имя журнала нашего вида: «pwe_field-<pid>-<дата>-<время>.log[.1]».
// Подходит и старый вид «pwe_field-<pid>.log[.1]»: такие файлы тоже убираются
// по лимиту. Групп цифр через дефис может быть от одной до трёх.
bool isProcessLogName(const std::string& name)
{
    unsigned long pid = 0;
    std::size_t pos = 0;
    if (!parseProcessLogPid(name, pid, pos))
        return false;

    auto skipDigits = [&name, &pos]() {
        const std::size_t begin = pos;
        while (pos < name.size() && name[pos] >= '0' && name[pos] <= '9')
            ++pos;
        return pos != begin;
    };
    while (pos < name.size() && name[pos] == '-') {
        ++pos;
        if (!skipDigits())
            return false;
    }

    const std::string tail = name.substr(pos);
    return tail == ".log" || tail == ".log.1";
}

// Удаляем самые старые журналы прошлых запусков, оставляя место под файл
// текущего процесса: всего в каталоге держим kKeepLogFiles штук. Файлы
// процессов с живым pid и свежие файлы (моложе kRecentLogAge) не трогаем:
// работающий процесс может долго молчать, и по времени записи его журнал
// казался бы старым. Защищённые файлы тоже занимают место в лимите; если их
// больше лимита, старые просто дождутся следующего запуска.
void pruneOldLogs(const std::filesystem::path& dir)
{
    const std::string own = fileNameImpl();
    const std::string ownBackup = own + ".1";
    const std::size_t keepOthers = kKeepLogFiles > 1 ? kKeepLogFiles - 1 : 0;
    const auto now = std::filesystem::file_time_type::clock::now();

    std::error_code ec;
    std::vector<std::pair<std::filesystem::file_time_type, std::filesystem::path>> logs;
    std::size_t protectedLogs = 0;
    std::filesystem::directory_iterator it(dir, ec);
    const std::filesystem::directory_iterator end;
    while (!ec && it != end) {
        const std::filesystem::path entry = it->path();
        const std::string name = entry.filename().string();
        if (isProcessLogName(name) && name != own && name != ownBackup) {
            const auto time = it->last_write_time(ec);
            if (ec)
                break;
            unsigned long pid = 0;
            std::size_t endPos = 0;
            parseProcessLogPid(name, pid, endPos);
            const bool fresh = (now - time) < kRecentLogAge;
            if (fresh || processAlive(pid))
                ++protectedLogs;
            else
                logs.emplace_back(time, entry);
        }
        it.increment(ec);
    }
    if (ec || logs.empty())
        return;

    const std::size_t keepRemovable = keepOthers > protectedLogs ? keepOthers - protectedLogs : 0;
    if (logs.size() <= keepRemovable)
        return;

    std::sort(logs.begin(), logs.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    for (std::size_t i = 0; i < logs.size() - keepRemovable; ++i)
        std::filesystem::remove(logs[i].second, ec);
}

// Вызывается с удерживаемым g_mutex.
bool openLocked(const std::string& path)
{
    if (g_file.is_open())
        g_file.close();
    g_path.clear();

    if (path.empty())
        return false;

    std::error_code ec;
    const std::filesystem::path p(path);
    if (p.has_parent_path())
        std::filesystem::create_directories(p.parent_path(), ec);

    rotateIfNeeded(path);

    g_file.open(path, std::ios::app);
    if (!g_file.is_open())
        return false;

    g_path = path;
    g_file << "=== " << timestamp() << " [EVENT] журнал открыт: " << path << " (pid " << processId()
           << ") ===\n";
    g_file.flush();
    return true;
}

} // namespace

std::string fileName()
{
    return fileNameImpl();
}

bool openInDirectory(const std::string& dir)
{
    if (dir.empty())
        return false;

    std::error_code ec;
    const std::filesystem::path dirPath(dir);
    std::filesystem::create_directories(dirPath, ec);
    // Чистка и открытие своего файла — под одним мьютексом: другой поток
    // этого процесса не увидит каталог в промежуточном состоянии.
    std::lock_guard<std::mutex> lock(g_mutex);
    if (!ec)
        pruneOldLogs(dirPath);
    return openLocked((dirPath / fileNameImpl()).string());
}

bool open(const std::string& path)
{
    std::lock_guard<std::mutex> lock(g_mutex);
    return openLocked(path);
}

void close()
{
    std::lock_guard<std::mutex> lock(g_mutex);
    if (g_file.is_open()) {
        g_file << "=== " << timestamp() << " [EVENT] журнал закрыт ===\n";
        g_file.flush();
        g_file.close();
    }
    g_path.clear();
}

std::string path()
{
    std::lock_guard<std::mutex> lock(g_mutex);
    return g_path;
}

void write(const char* level, const std::string& text)
{
    std::lock_guard<std::mutex> lock(g_mutex);

    std::ostringstream line;
    line << timestamp() << " [" << (level ? level : "INFO") << "] " << text;
    const std::string s = line.str();

    // Дублируем в stderr: при запуске из терминала видно сразу, а при
    // запуске через хаб это просто никуда не идёт и никому не мешает.
    std::fprintf(stderr, "%s\n", s.c_str());
    std::fflush(stderr);

    if (g_file.is_open()) {
        if (!g_path.empty()) {
            std::error_code ec;
            const std::uintmax_t size = std::filesystem::file_size(g_path, ec);
            if (!ec && size > kMaxBytes) {
                g_file.close();
                rotateIfNeeded(g_path);
                g_file.open(g_path, std::ios::app);
                if (g_file.is_open())
                    g_file << "=== " << timestamp() << " [EVENT] журнал продолжен после "
                           << "ротации ===\n";
            }
        }
        if (g_file.is_open()) {
            g_file << s << '\n';
            // Сброс на диск на каждой строке: журнал нужен именно для разбора
            // аварийных и долгих прогонов, а буферизация может потерять хвост.
            g_file.flush();
        }
    }
}

} // namespace logging
} // namespace pwe
