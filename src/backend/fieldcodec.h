#pragma once

#include <QByteArray>
#include <QString>

#include <cstddef>
#include <cstdint>
#include <vector>

// Сжатое представление массивов среза поля.
//
// Формат рассчитан на структуру поля, а не на произвольные байты:
//   * числа сначала переводятся в упорядоченные целые ключи IEEE-754
//     (сохраняют все биты, включая -0.0 и NaN, и монотонны по значению);
//   * ключи предсказываются причинно по соседям (слева/сверху, Лоренцо или
//     второй порядок вдоль оси), остаток кодируется зигзагом;
//   * байты остатков раскладываются по плоскостям (младшая -> старшая);
//   * каждая плоскость сжимается штатным zlib (qCompress), а если сжатие не
//     уменьшает поток — данные сохраняются как есть.
// Так байты порядка double/float группируются вместе, а пространственная
// гладкость поля превращает большинство старших плоскостей в нули.
namespace fieldcodec {

enum class Kind : quint8 {
    Values = 0, // float, ny * nz (в старом формате v2 на диске был double)
    RefDb = 1,  // float, ny * nz (в срезе хранится именно float)
    Terrain = 2 // double, ny (передаётся как ny = число точек, nz = 1)
};

// Явная метка типа элементов блока (4-й байт заголовка). Нужна, чтобы
// в будущем можно было добавить float16/bfloat16 и другие форматы без
// двусмысленного определения по размеру блока или версии файла.
// Legacy = 0 оставлен для старых файлов v2, где тип определялся по Kind и
// версии формата; новые файлы всегда пишут конкретный тип.
enum class Element : quint8 {
    Legacy = 0,
    Float32 = 1,
    Float64 = 2,
    Float16 = 3 // зарезервировано на будущее
};

constexpr int kHeaderSize = 16;
constexpr quint8 kPredictorNone = 0;
constexpr quint8 kPredictorDelta = 1;
constexpr quint8 kPredictorUp = 2;
constexpr quint8 kPredictorLorenzo = 3;
constexpr quint8 kPredictorPlane1Y = 4;
constexpr quint8 kPredictorPlane1Z = 5;
constexpr quint8 kCodecStore = 0;
constexpr quint8 kCodecDeflate = 1;

struct BlockHeader {
    Kind kind = Kind::Values;
    quint8 predictor = kPredictorNone;
    quint8 codec = kCodecStore;
    Element element = Element::Legacy;
    quint32 rawBytes = 0;
    quint32 packedBytes = 0;
    quint32 crc32 = 0;
};

// Кодирует массив в самодостаточный блок: 16-байтный заголовок (little-endian)
// и упакованные данные. Возвращает пустой QByteArray при неверных аргументах.
QByteArray encodeDoubleArray(Kind kind, const double* data, std::size_t count, int ny, int nz);
QByteArray encodeFloatArray(Kind kind, const float* data, std::size_t count, int ny, int nz);

// Разбирает 16-байтный заголовок блока. Проверяет допустимость полей, но не
// соответствие rawBytes ожидаемому размеру массива — это делает загрузчик до
// чтения полезной нагрузки.
bool parseHeader(const QByteArray& bytes, BlockHeader& out, QString& error);

// Декодирует полезную нагрузку блока (без 16-байтного заголовка) в массив.
// Проверяет соответствие заголовка ожидаемому типу и размерам, CRC32 и
// целостность потока zlib. Массивы заменяются только при успехе.
bool decodeDoublePayload(const BlockHeader& header, const QByteArray& payload, Kind expectedKind,
                         int ny, int nz, std::vector<double>& out, QString& error);
bool decodeFloatPayload(const BlockHeader& header, const QByteArray& payload, Kind expectedKind,
                        int ny, int nz, std::vector<float>& out, QString& error);

// Ожидаемый размер массива в байтах для формата v3: Values и RefDb — float,
// Terrain — double. valuesAsFloat = false нужен для чтения старого формата v2,
// где Values ещё хранился как double.
std::size_t expectedRawBytes(Kind kind, std::size_t count, bool valuesAsFloat);

} // namespace fieldcodec
