#include "fft2.hpp"

#include "base_fft.hpp"
#include "fft_factory.hpp"
#include "types.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <mutex>
#include <span>
#include <stdexcept>
#include <utility>

namespace pwe {
namespace {

// Разложение допустимого размера n = K · M, K = 2^k, M = 3^l (l <= 3).
void decomposeSmooth(int n, int& K, int& M)
{
    int k = n;
    int m = 1;
    int l = 0;
    while (l < 3 && k % 3 == 0) {
        k /= 3;
        m *= 3;
        ++l;
    }
    K = k;
    M = m;
}

// Таблица W_27^k = exp(-i·2π·k/27). Из неё получаются все повороты
// малых radix-3 стадий (W_3, W_9, W_27) без тригонометрии в горячем цикле.
const std::array<Complex, 27>& roots27()
{
    static const std::array<Complex, 27> table = [] {
        std::array<Complex, 27> t{};
        for (int k = 0; k < 27; ++k)
            t[static_cast<size_t>(k)] =
                std::polar(1.0, -2.0 * kPi * static_cast<double>(k) / 27.0);
        return t;
    }();
    return table;
}

// М-точечное ДПФ для M = 3^l (M <= 27) рекурсивными radix-3 проходами.
// in и out не должны пересекаться. forward — знак минус в экспоненте,
// inverse — знак плюс (нормировка 1/M выполняется вызывающим кодом).
void dft3Radix(const Complex* in, Complex* out, int n, bool inverse)
{
    if (n <= 1) {
        out[0] = in[0];
        return;
    }
    const int m = n / 3;
    Complex sub[3][9];
    Complex seq[9];
    for (int a = 0; a < 3; ++a) {
        for (int s = 0; s < m; ++s)
            seq[s] = in[3 * s + a];
        dft3Radix(seq, sub[a], m, inverse);
    }

    const std::array<Complex, 27>& roots = roots27();
    const int stride = 27 / n;
    const Complex w3 = inverse ? std::conj(roots[9]) : roots[9];
    const Complex w3c = std::conj(w3);
    for (int q0 = 0; q0 < m; ++q0) {
        Complex w1 = roots[static_cast<size_t>((q0 * stride) % 27)];
        if (inverse)
            w1 = std::conj(w1);
        const Complex w2 = w1 * w1;
        const Complex y0 = sub[0][q0];
        const Complex y1 = sub[1][q0] * w1;
        const Complex y2 = sub[2][q0] * w2;
        out[q0] = y0 + y1 + y2;
        out[q0 + m] = y0 + y1 * w3 + y2 * w3c;
        out[q0 + 2 * m] = y0 + y1 * w3c + y2 * w3;
    }
}

} // namespace

Fft2D::Fft2D(int maxN, int threads)
    : m_maxN(maxN),
      m_threads(std::max(1, threads))
{
    if (!isSmoothFftSize(maxN))
        throw std::invalid_argument("Fft2D: max size must be 2^k * 3^l (l <= 3)");

    // Движок fft умеет только степени двойки. Для N = K · M подвекторы
    // имеют длину K, поэтому достаточно наибольшей степени двойки <= maxN.
    int kMax = 1;
    while (kMax <= maxN / 2)
        kMax *= 2;
    m_factory = std::make_unique<FFTFactory>(static_cast<size_t>(kMax));
    m_fft = m_factory->createAoS(FFTType::IterativeSimd);

    // Предвычисляем поворотные множители W_N^{r·p} для всех допустимых N
    // с M = 3^l > 1. Таблицы дальше только читаются (в том числе из OpenMP).
    m_twiddles.resize(static_cast<size_t>(maxN) + 1);
    for (int n = 3; n <= maxN; ++n) {
        if (!isSmoothFftSize(n))
            continue;
        int K = 0;
        int M = 1;
        decomposeSmooth(n, K, M);
        if (M <= 1)
            continue;
        std::vector<Complex>& table = m_twiddles[static_cast<size_t>(n)];
        table.resize(static_cast<size_t>(K) * static_cast<size_t>(M));
        for (int r = 0; r < M; ++r) {
            for (int p = 0; p < K; ++p) {
                const int idx = (r * p) % n;
                const double angle =
                    -2.0 * kPi * static_cast<double>(idx) / static_cast<double>(n);
                table[static_cast<size_t>(r) * static_cast<size_t>(K) +
                      static_cast<size_t>(p)] = Complex(std::cos(angle), std::sin(angle));
            }
        }
    }
}

Fft2D::~Fft2D() = default;

void Fft2D::transform1D(Complex* row, int n, bool inverse, std::vector<Complex>& scratch) const
{
    int K = 0;
    int M = 1;
    decomposeSmooth(n, K, M);
    if (M == 1) {
        AoSData view{std::span<Complex64>(reinterpret_cast<Complex64*>(row),
                                          static_cast<size_t>(n))};
        m_fft->transform(view, inverse);
        return;
    }

    const size_t nn = static_cast<size_t>(n);
    scratch.resize(nn);

    // 1. Кули–Тьюки: row[p·M + r] → scratch[r·K + p], затем M БПФ длины K.
    for (int p = 0; p < K; ++p) {
        const Complex* src = row + static_cast<size_t>(p) * static_cast<size_t>(M);
        for (int r = 0; r < M; ++r)
            scratch[static_cast<size_t>(r) * static_cast<size_t>(K) + static_cast<size_t>(p)] =
                src[r];
    }
    if (K > 1) {
        for (int r = 0; r < M; ++r) {
            Complex* sub =
                scratch.data() + static_cast<size_t>(r) * static_cast<size_t>(K);
            AoSData view{std::span<Complex64>(reinterpret_cast<Complex64*>(sub),
                                              static_cast<size_t>(K))};
            m_fft->transform(view, inverse);
        }
    }

    // 2. Поворотные множители W_n^{r·p} (для обратного — сопряжённые).
    const std::vector<Complex>& tw = m_twiddles[static_cast<size_t>(n)];
    if (inverse) {
        for (size_t i = 0; i < nn; ++i)
            scratch[i] *= std::conj(tw[i]);
    } else {
        for (size_t i = 0; i < nn; ++i)
            scratch[i] *= tw[i];
    }

    // 3. M-точечное ДПФ по r для каждого p → row[q·K + p].
    for (int p = 0; p < K; ++p) {
        Complex in[27];
        Complex out[27];
        for (int r = 0; r < M; ++r)
            in[r] = scratch[static_cast<size_t>(r) * static_cast<size_t>(K) +
                            static_cast<size_t>(p)];
        dft3Radix(in, out, M, inverse);
        for (int q = 0; q < M; ++q)
            row[static_cast<size_t>(q) * static_cast<size_t>(K) + static_cast<size_t>(p)] = out[q];
    }

    // m_fft при inverse уже разделил каждый подвектор на K; остаётся 1/M.
    if (inverse) {
        const double invM = 1.0 / static_cast<double>(M);
        for (int i = 0; i < n; ++i)
            row[i] *= invM;
    }
}

void Fft2D::transformRows(std::vector<Complex>& data, int ny, int nz, bool inverse)
{
    // Строки независимы, а движок БПФ и таблицы поворотов только читаются.
    // scratch — локальный на поток, чтобы не выделять память на каждой строке.
    const int threads = (m_threads > 1 && ny > 1) ? m_threads : 1;
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        std::vector<Complex> scratch;
        scratch.reserve(static_cast<size_t>(nz));
#pragma omp for schedule(static)
        for (int j = 0; j < ny; ++j) {
            transform1D(data.data() + static_cast<size_t>(j) * static_cast<size_t>(nz), nz,
                        inverse, scratch);
        }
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
    // это прежние столбцы исходной, но без страйда. scratch локальный на поток.
#pragma omp parallel num_threads(threads) if (threads > 1)
    {
        std::vector<Complex> scratch;
        scratch.reserve(static_cast<size_t>(ny));
#pragma omp for schedule(static)
        for (int m = 0; m < nz; ++m) {
            transform1D(transposed.data() + static_cast<size_t>(m) * static_cast<size_t>(ny),
                        ny, inverse, scratch);
        }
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
    if (!isSmoothFftSize(ny) || !isSmoothFftSize(nz))
        throw std::invalid_argument("Fft2D::forward: sizes must be 2^k * 3^l (l <= 3)");
    if (static_cast<int>(data.size()) != ny * nz)
        throw std::invalid_argument("Fft2D::forward: size mismatch");
    if (ny > m_maxN || nz > m_maxN)
        throw std::invalid_argument("Fft2D::forward: transform is larger than maxN");

    transformRows(data, ny, nz, false);
    transformColumns(data, ny, nz, false);
}

void Fft2D::inverse(std::vector<Complex>& data, int ny, int nz)
{
    if (!isSmoothFftSize(ny) || !isSmoothFftSize(nz))
        throw std::invalid_argument("Fft2D::inverse: sizes must be 2^k * 3^l (l <= 3)");
    if (static_cast<int>(data.size()) != ny * nz)
        throw std::invalid_argument("Fft2D::inverse: size mismatch");
    if (ny > m_maxN || nz > m_maxN)
        throw std::invalid_argument("Fft2D::inverse: transform is larger than maxN");

    transformRows(data, ny, nz, true);
    transformColumns(data, ny, nz, true);
}

void Fft2D::forwardAlongZ(std::vector<Complex>& data, int ny, int nz)
{
    if (ny <= 0 || !isSmoothFftSize(nz))
        throw std::invalid_argument("Fft2D::forwardAlongZ: sizes must be positive, nz = 2^k * "
                                    "3^l (l <= 3)");
    if (static_cast<int>(data.size()) != ny * nz)
        throw std::invalid_argument("Fft2D::forwardAlongZ: size mismatch");
    if (nz > m_maxN)
        throw std::invalid_argument("Fft2D::forwardAlongZ: transform is larger than maxN");

    transformRows(data, ny, nz, false);
}

void Fft2D::inverseAlongZ(std::vector<Complex>& data, int ny, int nz)
{
    if (ny <= 0 || !isSmoothFftSize(nz))
        throw std::invalid_argument("Fft2D::inverseAlongZ: sizes must be positive, nz = 2^k * "
                                    "3^l (l <= 3)");
    if (static_cast<int>(data.size()) != ny * nz)
        throw std::invalid_argument("Fft2D::inverseAlongZ: size mismatch");
    if (nz > m_maxN)
        throw std::invalid_argument("Fft2D::inverseAlongZ: transform is larger than maxN");

    transformRows(data, ny, nz, true);
}

} // namespace pwe
