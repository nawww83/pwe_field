#include "fft2.hpp"

#include "base_fft.hpp"
#include "fft_factory.hpp"
#include "types.hpp"

#include <algorithm>
#include <mutex>
#include <span>
#include <stdexcept>
#include <utility>

namespace pwe {

Fft2D::Fft2D(int maxN, int threads)
    : m_maxN(maxN),
      m_threads(std::max(1, threads))
{
    if (!isPowerOfTwo(maxN))
        throw std::invalid_argument("Fft2D: max size must be a power of two");

    m_factory = std::make_unique<FFTFactory>(static_cast<size_t>(maxN));
    m_fft = m_factory->createAoS(FFTType::IterativeSimd);
}

Fft2D::~Fft2D() = default;

void Fft2D::transformRows(std::vector<Complex>& data, int ny, int nz, bool inverse)
{
    // Строки независимы, а движок БПФ только читает общие таблицы поворотов
    // и перестановок. Поэтому их можно считать параллельно; на время счёта
    // остальные потоки решателя иначе простаивают на барьере.
    const int threads = (m_threads > 1 && ny > 1) ? m_threads : 1;
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
    for (int j = 0; j < ny; ++j) {
        Complex64* row = reinterpret_cast<Complex64*>(data.data() + static_cast<size_t>(j) * nz);
        AoSData view{std::span<Complex64>(row, static_cast<size_t>(nz))};
        m_fft->transform(view, inverse);
    }
}

namespace {

// Буфер транспонирования, занятый на время вызова. Это пул, а не thread_local:
// внутри параллельной области thread_local даёт каждому потоку свой экземпляр,
// и общий буфер распался бы на независимые копии. Пул выдаёт один буфер
// вызывающему потоку и возвращает его после счёта, поэтому одновременные
// вызовы Fft2D из разных потоков не мешают друг другу, а буфер не выделяется
// заново на каждое преобразование.
class TransposePool {
public:
    static std::vector<Complex> take()
    {
        std::lock_guard<std::mutex> lock(mutex());
        std::vector<std::vector<Complex>>& pool = buffers();
        if (pool.empty())
            return {};
        std::vector<Complex> buffer = std::move(pool.back());
        pool.pop_back();
        return buffer;
    }

    static void give(std::vector<Complex>&& buffer)
    {
        std::lock_guard<std::mutex> lock(mutex());
        buffers().push_back(std::move(buffer));
    }

private:
    static std::mutex& mutex()
    {
        static std::mutex m;
        return m;
    }
    static std::vector<std::vector<Complex>>& buffers()
    {
        static std::vector<std::vector<Complex>> pool;
        return pool;
    }
};

} // namespace

void Fft2D::transformColumns(std::vector<Complex>& data, int ny, int nz, bool inverse)
{
    // Столбцы в row-major лежат с шагом nz. На крупных сетках шаг кратен
    // размеру банка кэша (nz = 1024 — 16 КБ, nz = 2048 — 32 КБ), поэтому
    // поэлементный сбор столбца промахивается почти на каждом обращении.
    // Вместо этого транспонируем матрицу блоками 16 × 16: такой блок
    // (256 × 16 Б = 4 КБ) целиком помещается в L1 и не конфликтует по
    // ассоциативности, а 1D БПФ дальше идёт по непрерывным строкам.
    std::vector<Complex> transposed = TransposePool::take();
    constexpr int kTile = 16;
    const int threads = (m_threads > 1 && nz > 1) ? m_threads : 1;
    transposed.resize(static_cast<size_t>(ny) * static_cast<size_t>(nz));

    // Шаг 1: data[j*nz + m] → transposed[m*ny + j] блоками.
#pragma omp parallel for collapse(2) schedule(static) num_threads(threads) if (threads > 1)
    for (int j0 = 0; j0 < ny; j0 += kTile) {
        for (int m0 = 0; m0 < nz; m0 += kTile) {
            const int jEnd = std::min(j0 + kTile, ny);
            const int mEnd = std::min(m0 + kTile, nz);
            for (int j = j0; j < jEnd; ++j) {
                const Complex* srcRow = data.data() + static_cast<size_t>(j) * nz;
                for (int m = m0; m < mEnd; ++m)
                    transposed[static_cast<size_t>(m) * ny + j] = srcRow[m];
            }
        }
    }

    // Шаг 2: 1D БПФ по каждой непрерывной строке транспонированной матрицы —
    // это прежние столбцы исходной, но без страйда.
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
    for (int m = 0; m < nz; ++m) {
        Complex64* col =
            reinterpret_cast<Complex64*>(transposed.data() + static_cast<size_t>(m) * ny);
        AoSData view{std::span<Complex64>(col, static_cast<size_t>(ny))};
        m_fft->transform(view, inverse);
    }

    // Шаг 3: transposed[m*ny + j] → data[j*nz + m] теми же блоками.
#pragma omp parallel for collapse(2) schedule(static) num_threads(threads) if (threads > 1)
    for (int m0 = 0; m0 < nz; m0 += kTile) {
        for (int j0 = 0; j0 < ny; j0 += kTile) {
            const int mEnd = std::min(m0 + kTile, nz);
            const int jEnd = std::min(j0 + kTile, ny);
            for (int m = m0; m < mEnd; ++m) {
                const Complex* srcRow = transposed.data() + static_cast<size_t>(m) * ny;
                for (int j = j0; j < jEnd; ++j)
                    data[static_cast<size_t>(j) * nz + m] = srcRow[j];
            }
        }
    }

    TransposePool::give(std::move(transposed));
}

void Fft2D::forward(std::vector<Complex>& data, int ny, int nz)
{
    if (ny <= 0 || nz <= 0 || (ny & (ny - 1)) != 0 || (nz & (nz - 1)) != 0)
        throw std::invalid_argument("Fft2D::forward: sizes must be powers of two");
    if (static_cast<int>(data.size()) != ny * nz)
        throw std::invalid_argument("Fft2D::forward: size mismatch");
    if (ny > m_maxN || nz > m_maxN)
        throw std::invalid_argument("Fft2D::forward: transform is larger than maxN");

    transformRows(data, ny, nz, false);
    transformColumns(data, ny, nz, false);
}

void Fft2D::inverse(std::vector<Complex>& data, int ny, int nz)
{
    if (ny <= 0 || nz <= 0 || (ny & (ny - 1)) != 0 || (nz & (nz - 1)) != 0)
        throw std::invalid_argument("Fft2D::inverse: sizes must be powers of two");
    if (static_cast<int>(data.size()) != ny * nz)
        throw std::invalid_argument("Fft2D::inverse: size mismatch");
    if (ny > m_maxN || nz > m_maxN)
        throw std::invalid_argument("Fft2D::inverse: transform is larger than maxN");

    transformRows(data, ny, nz, true);
    transformColumns(data, ny, nz, true);
}

void Fft2D::forwardAlongZ(std::vector<Complex>& data, int ny, int nz)
{
    if (ny <= 0 || nz <= 0 || (nz & (nz - 1)) != 0)
        throw std::invalid_argument("Fft2D::forwardAlongZ: sizes must be positive, nz power "
                                    "of two");
    if (static_cast<int>(data.size()) != ny * nz)
        throw std::invalid_argument("Fft2D::forwardAlongZ: size mismatch");
    if (nz > m_maxN)
        throw std::invalid_argument("Fft2D::forwardAlongZ: transform is larger than maxN");

    transformRows(data, ny, nz, false);
}

void Fft2D::inverseAlongZ(std::vector<Complex>& data, int ny, int nz)
{
    if (ny <= 0 || nz <= 0 || (nz & (nz - 1)) != 0)
        throw std::invalid_argument("Fft2D::inverseAlongZ: sizes must be positive, nz power "
                                    "of two");
    if (static_cast<int>(data.size()) != ny * nz)
        throw std::invalid_argument("Fft2D::inverseAlongZ: size mismatch");
    if (nz > m_maxN)
        throw std::invalid_argument("Fft2D::inverseAlongZ: transform is larger than maxN");

    transformRows(data, ny, nz, true);
}

} // namespace pwe
