#include "fieldcodec.h"

#include <QtGlobal>

#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <span>
#include <type_traits>
#include <utility>

namespace fieldcodec {
namespace {

constexpr int kCompressLevel = 6;
// QDataStream::writeRawData и QByteArray в загрузчике ограничены int:
// блоки больше этого размера всё равно не поместятся в один файл поля.
constexpr std::size_t kMaxBlockBytes = static_cast<std::size_t>(std::numeric_limits<int>::max());

quint32 crcTableEntry(quint32 index)
{
    quint32 c = index;
    for (int bit = 0; bit < 8; ++bit)
        c = (c & 1u) ? (0xEDB88320u ^ (c >> 1)) : (c >> 1);
    return c;
}

const std::array<quint32, 256>& crcTable()
{
    static const std::array<quint32, 256> table = [] {
        std::array<quint32, 256> t{};
        for (quint32 i = 0; i < 256; ++i)
            t[i] = crcTableEntry(i);
        return t;
    }();
    return table;
}

quint32 crc32(const char* data, std::size_t size)
{
    quint32 c = 0xFFFFFFFFu;
    const auto* p = reinterpret_cast<const quint8*>(data);
    const std::array<quint32, 256>& table = crcTable();
    for (std::size_t i = 0; i < size; ++i)
        c = table[(c ^ p[i]) & 0xFFu] ^ (c >> 8);
    return c ^ 0xFFFFFFFFu;
}

void appendU8(QByteArray& out, quint8 value)
{
    out.append(static_cast<char>(value));
}

void appendU32(QByteArray& out, quint32 value)
{
    const char bytes[4] = {
        static_cast<char>(value & 0xFFu), static_cast<char>((value >> 8) & 0xFFu),
        static_cast<char>((value >> 16) & 0xFFu), static_cast<char>((value >> 24) & 0xFFu)};
    out.append(bytes, 4);
}

quint32 readU32(const char* p)
{
    const auto* b = reinterpret_cast<const quint8*>(p);
    return static_cast<quint32>(b[0]) | (static_cast<quint32>(b[1]) << 8) |
           (static_cast<quint32>(b[2]) << 16) | (static_cast<quint32>(b[3]) << 24);
}

template <typename T, typename U> U bitsOf(T value)
{
    U bits = 0;
    static_assert(sizeof(T) == sizeof(U));
    std::memcpy(&bits, &value, sizeof(T));
    return bits;
}

template <typename T, typename U> T valueOf(U bits)
{
    T value{};
    static_assert(sizeof(T) == sizeof(U));
    std::memcpy(&value, &bits, sizeof(T));
    return value;
}

template <typename U> U signBit()
{
    return static_cast<U>(U(1) << (sizeof(U) * 8 - 1));
}

template <typename U> U toOrdered(U raw)
{
    const U sign = signBit<U>();
    return (raw & sign) ? static_cast<U>(~raw) : static_cast<U>(raw | sign);
}

template <typename U> U fromOrdered(U ordered)
{
    const U sign = signBit<U>();
    return (ordered & sign) ? static_cast<U>(ordered ^ sign) : static_cast<U>(~ordered);
}

template <typename U> U zigzag(U residual)
{
    constexpr int bits = static_cast<int>(sizeof(U) * 8);
    const U high = residual >> (bits - 1);
    return static_cast<U>((residual << 1) ^ (U(0) - high));
}

template <typename U> U unzigzag(U value)
{
    return static_cast<U>((value >> 1) ^ (U(0) - (value & U(1))));
}

template <typename U> U predict(quint8 predictor, int y, int z, const std::vector<U>& prev2,
                                const std::vector<U>& prev1, const std::vector<U>& cur)
{
    const U left = (z > 0) ? cur[static_cast<std::size_t>(z - 1)] : U(0);
    const U up = (y > 0) ? prev1[static_cast<std::size_t>(z)] : U(0);
    switch (predictor) {
    case kPredictorNone:
        return U(0);
    case kPredictorDelta:
        if (z > 0)
            return left;
        return (y > 0) ? up : U(0);
    case kPredictorUp:
        if (y > 0)
            return up;
        return (z > 0) ? left : U(0);
    case kPredictorLorenzo:
        if (y > 0 && z > 0)
            return static_cast<U>(left + up - prev1[static_cast<std::size_t>(z - 1)]);
        if (z > 0)
            return left;
        return (y > 0) ? up : U(0);
    case kPredictorPlane1Y:
        if (y >= 2)
            return static_cast<U>(U(2) * prev1[static_cast<std::size_t>(z)] -
                                  prev2[static_cast<std::size_t>(z)]);
        if (y == 1)
            return up;
        return (z > 0) ? left : U(0);
    case kPredictorPlane1Z:
        if (z >= 2) {
            const U l1 = cur[static_cast<std::size_t>(z - 1)];
            const U l2 = cur[static_cast<std::size_t>(z - 2)];
            return static_cast<U>(U(2) * l1 - l2);
        }
        if (z == 1)
            return left;
        return (y > 0) ? up : U(0);
    default:
        return U(0);
    }
}

template <typename T, typename U> void encodeTyped(const T* data, std::size_t count, int ny, int nz,
                                                   quint8 predictor, QByteArray& out)
{
    constexpr int width = static_cast<int>(sizeof(U));
    out.resize(static_cast<qsizetype>(count * static_cast<std::size_t>(width)));
    char* dst = out.data();
    std::vector<U> prev2(static_cast<std::size_t>(nz), U(0));
    std::vector<U> prev1(static_cast<std::size_t>(nz), U(0));
    std::vector<U> cur(static_cast<std::size_t>(nz), U(0));
    std::size_t index = 0;
    for (int y = 0; y < ny; ++y) {
        for (int z = 0; z < nz; ++z) {
            const U raw = bitsOf<T, U>(data[index]);
            const U ordered = toOrdered(raw);
            const U residual =
                static_cast<U>(ordered - predict(predictor, y, z, prev2, prev1, cur));
            const U zz = zigzag(residual);
            for (int b = 0; b < width; ++b) {
                dst[static_cast<std::size_t>(b) * count + index] =
                    static_cast<char>((zz >> (8 * b)) & U(0xFF));
            }
            cur[static_cast<std::size_t>(z)] = ordered;
            ++index;
        }
        prev2.swap(prev1);
        prev1.swap(cur);
    }
}

// Оценка стоимости байтовых плоскостей по энтропии нулевого порядка: этого
// достаточно, чтобы выбрать предсказатель без пяти полных проходов zlib.
template <typename U> double estimateBytes(const QByteArray& data, std::size_t count)
{
    if (count == 0)
        return 0.0;
    constexpr int width = static_cast<int>(sizeof(U));
    const double n = static_cast<double>(count);
    const double logN = std::log2(n);
    const auto* src = reinterpret_cast<const quint8*>(data.constData());
    double bits = 0.0;
    for (int b = 0; b < width; ++b) {
        std::array<quint32, 256> hist{};
        const quint8* plane = src + static_cast<std::size_t>(b) * count;
        for (std::size_t i = 0; i < count; ++i)
            ++hist[plane[i]];
        double entropy = n * logN;
        for (const quint32 frequency : hist) {
            if (frequency != 0) {
                const double f = static_cast<double>(frequency);
                entropy -= f * std::log2(f);
            }
        }
        bits += entropy;
    }
    return bits / 8.0;
}

template <typename T, typename U>
quint8 choosePredictor(const T* data, std::size_t count, int ny, int nz, bool terrain)
{
    static constexpr std::array<quint8, 5> kTwoD = {
        kPredictorPlane1Y, kPredictorLorenzo, kPredictorPlane1Z, kPredictorUp, kPredictorDelta};
    static constexpr std::array<quint8, 2> kOneD = {kPredictorPlane1Y, kPredictorDelta};
    const std::span<const quint8> candidates =
        terrain ? std::span<const quint8>(kOneD) : std::span<const quint8>(kTwoD);
    QByteArray scratch;
    quint8 best = candidates.front();
    double bestEstimate = std::numeric_limits<double>::infinity();
    for (const quint8 candidate : candidates) {
        encodeTyped<T, U>(data, count, ny, nz, candidate, scratch);
        const double estimate = estimateBytes<U>(scratch, count);
        if (estimate < bestEstimate) {
            bestEstimate = estimate;
            best = candidate;
        }
    }
    return best;
}

template <typename U> constexpr Element elementForWidth()
{
    static_assert(sizeof(U) == sizeof(float) || sizeof(U) == sizeof(double));
    return (sizeof(U) == sizeof(float)) ? Element::Float32 : Element::Float64;
}

template <typename T, typename U>
QByteArray encodeArray(Kind kind, const T* data, std::size_t count, int ny, int nz, bool terrain)
{
    if (!data || count == 0 || ny <= 0 || nz <= 0 ||
        count != static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz)) {
        return {};
    }
    const std::size_t rawSize = count * sizeof(U);
    if (rawSize > kMaxBlockBytes)
        return {};

    const quint8 predictor = choosePredictor<T, U>(data, count, ny, nz, terrain);
    QByteArray transformed;
    encodeTyped<T, U>(data, count, ny, nz, predictor, transformed);
    if (transformed.size() != static_cast<qsizetype>(rawSize))
        return {};
    const quint32 crc = crc32(transformed.constData(), rawSize);

    QByteArray packed = qCompress(transformed, kCompressLevel);
    quint8 codec = kCodecDeflate;
    if (packed.isEmpty() || packed.size() >= transformed.size()) {
        packed = transformed;
        codec = kCodecStore;
    }
    if (packed.size() > static_cast<qsizetype>(kMaxBlockBytes))
        return {};

    QByteArray block;
    block.reserve(kHeaderSize + packed.size());
    appendU8(block, static_cast<quint8>(kind));
    appendU8(block, predictor);
    appendU8(block, codec);
    appendU8(block, static_cast<quint8>(elementForWidth<U>()));
    appendU32(block, static_cast<quint32>(rawSize));
    appendU32(block, static_cast<quint32>(packed.size()));
    appendU32(block, crc);
    block.append(packed);
    return block;
}

template <typename T, typename U>
bool decodePayload(const BlockHeader& header, const QByteArray& payload, Kind expectedKind, int ny,
                   int nz, std::vector<T>& out, QString& error)
{
    if (ny <= 0 || nz <= 0) {
        error = QStringLiteral("некорректные размеры массива");
        return false;
    }
    const std::size_t count = static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz);
    const std::size_t expectedSize = count * sizeof(U);
    const Element expectedElement = elementForWidth<U>();
    if (expectedSize > kMaxBlockBytes || header.kind != expectedKind ||
        header.predictor > kPredictorPlane1Z || header.codec > kCodecDeflate ||
        (header.element != Element::Legacy && header.element != expectedElement) ||
        header.rawBytes != expectedSize ||
        header.packedBytes != static_cast<quint32>(payload.size()) || payload.isEmpty()) {
        error = QStringLiteral("заголовок блока данных повреждён");
        return false;
    }

    QByteArray decompressed;
    const QByteArray* raw = &payload;
    if (header.codec == kCodecDeflate) {
        // qUncompress доверяет 4-байтной длине в начале потока qCompress:
        // проверяем её до вызова, чтобы повреждённый файл не запросил
        // гигабайты памяти.
        if (payload.size() < 4) {
            error = QStringLiteral("поток сжатых данных повреждён");
            return false;
        }
        const auto* prefix = reinterpret_cast<const quint8*>(payload.constData());
        const quint32 declared =
            (static_cast<quint32>(prefix[0]) << 24) | (static_cast<quint32>(prefix[1]) << 16) |
            (static_cast<quint32>(prefix[2]) << 8) | static_cast<quint32>(prefix[3]);
        if (declared != header.rawBytes) {
            error = QStringLiteral("поток сжатых данных повреждён");
            return false;
        }
        decompressed = qUncompress(payload);
        if (decompressed.size() != static_cast<qsizetype>(header.rawBytes)) {
            error = QStringLiteral("не удалось распаковать данные");
            return false;
        }
        raw = &decompressed;
    }
    if (raw->size() != static_cast<qsizetype>(header.rawBytes)) {
        error = QStringLiteral("размер блока данных не совпадает с ожидаемым");
        return false;
    }
    if (crc32(raw->constData(), static_cast<std::size_t>(header.rawBytes)) != header.crc32) {
        error = QStringLiteral("контрольная сумма данных не совпадает");
        return false;
    }

    std::vector<T> result(count);
    const auto* src = reinterpret_cast<const quint8*>(raw->constData());
    constexpr int width = static_cast<int>(sizeof(U));
    std::vector<U> prev2(static_cast<std::size_t>(nz), U(0));
    std::vector<U> prev1(static_cast<std::size_t>(nz), U(0));
    std::vector<U> cur(static_cast<std::size_t>(nz), U(0));
    std::size_t index = 0;
    for (int y = 0; y < ny; ++y) {
        for (int z = 0; z < nz; ++z) {
            U zz = 0;
            for (int b = 0; b < width; ++b) {
                const U byte = static_cast<U>(src[static_cast<std::size_t>(b) * count + index]);
                zz = static_cast<U>(zz | static_cast<U>(byte << (8 * b)));
            }
            const U residual = unzigzag(zz);
            const U ordered =
                static_cast<U>(predict(header.predictor, y, z, prev2, prev1, cur) + residual);
            cur[static_cast<std::size_t>(z)] = ordered;
            result[index] = valueOf<T, U>(fromOrdered(ordered));
            ++index;
        }
        prev2.swap(prev1);
        prev1.swap(cur);
    }
    out.swap(result);
    return true;
}

} // namespace

QByteArray encodeDoubleArray(Kind kind, const double* data, std::size_t count, int ny, int nz)
{
    if (kind != Kind::Values && kind != Kind::Terrain)
        return {};
    return encodeArray<double, quint64>(kind, data, count, ny, nz, kind == Kind::Terrain);
}

QByteArray encodeFloatArray(Kind kind, const float* data, std::size_t count, int ny, int nz)
{
    if (kind != Kind::Values && kind != Kind::RefDb)
        return {};
    return encodeArray<float, quint32>(kind, data, count, ny, nz, false);
}

bool parseHeader(const QByteArray& bytes, BlockHeader& out, QString& error)
{
    if (bytes.size() != kHeaderSize) {
        error = QStringLiteral("заголовок блока данных повреждён");
        return false;
    }
    const auto* p = reinterpret_cast<const quint8*>(bytes.constData());
    const quint8 kind = p[0];
    const quint8 predictor = p[1];
    const quint8 codec = p[2];
    const quint8 element = p[3];
    if (kind > static_cast<quint8>(Kind::Terrain) || predictor > kPredictorPlane1Z ||
        codec > kCodecDeflate || element > static_cast<quint8>(Element::Float16)) {
        error = QStringLiteral("заголовок блока данных повреждён");
        return false;
    }
    out.kind = static_cast<Kind>(kind);
    out.predictor = predictor;
    out.codec = codec;
    out.element = static_cast<Element>(element);
    out.rawBytes = readU32(bytes.constData() + 4);
    out.packedBytes = readU32(bytes.constData() + 8);
    out.crc32 = readU32(bytes.constData() + 12);
    if (out.rawBytes == 0 || out.packedBytes == 0) {
        error = QStringLiteral("заголовок блока данных повреждён");
        return false;
    }
    return true;
}

bool decodeDoublePayload(const BlockHeader& header, const QByteArray& payload, Kind expectedKind,
                         int ny, int nz, std::vector<double>& out, QString& error)
{
    return decodePayload<double, quint64>(header, payload, expectedKind, ny, nz, out, error);
}

bool decodeFloatPayload(const BlockHeader& header, const QByteArray& payload, Kind expectedKind,
                        int ny, int nz, std::vector<float>& out, QString& error)
{
    return decodePayload<float, quint32>(header, payload, expectedKind, ny, nz, out, error);
}

std::size_t expectedRawBytes(Kind kind, std::size_t count, bool valuesAsFloat)
{
    const bool isFloat = (kind == Kind::RefDb) || (kind == Kind::Values && valuesAsFloat);
    return count * (isFloat ? sizeof(float) : sizeof(double));
}

} // namespace fieldcodec
