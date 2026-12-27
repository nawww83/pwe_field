#pragma once

#include "common.hpp"

#include <algorithm>
#include <memory>
#include <vector>

class FFTBase;
class FFTFactory;

namespace pwe {

/**
 * Двумерное БПФ над массивом ny x nz (row-major, индекс j*nz + m).
 *
 * Используется движок из проекта fft (ручные AVX2/FMA-ядра), но
 * обёртка не зависит от его внутренней раскладки. Размеры ny и nz
 * должны быть вида 2^k · 3^l (l <= 3): чистая степень двойки идёт
 * напрямую в движок, а множитель 3^l (3, 9 или 27) раскладывается по
 * схеме Кули–Тьюки поверх того же radix-2/4 движка.
 */
class Fft2D {
public:
    // threads — сколько потоков OpenMP использовать для независимых строк и
    // столбцов. 1 (по умолчанию) — последовательно, как в тестах.
    explicit Fft2D(int maxN, int threads = 1);
    ~Fft2D();

    Fft2D(const Fft2D&) = delete;
    Fft2D& operator=(const Fft2D&) = delete;

    void forward(std::vector<Complex>& data, int ny, int nz);
    void inverse(std::vector<Complex>& data, int ny, int nz);

    // Одномерное преобразование только вдоль Z (каждая строка отдельно).
    // Нужно для операторов, которые диагональны по k_z, но локальны по Y:
    // их нельзя применить после полного двумерного БПФ.
    void forwardAlongZ(std::vector<Complex>& data, int ny, int nz);
    void inverseAlongZ(std::vector<Complex>& data, int ny, int nz);

    int maxSize() const { return m_maxN; }

    // Сменить число потоков между преобразованиями. Нужно, чтобы решатель
    // мог переключать потоки на ходу: сам объект БПФ при этом не меняется.
    void setThreads(int threads) { m_threads = std::max(1, threads); }

private:
    void transformRows(std::vector<Complex>& data, int ny, int nz, bool inverse);
    void transformColumns(std::vector<Complex>& data, int ny, int nz, bool inverse);
    // Одномерное преобразование длины n = K · M (K = 2^k, M = 3^l).
    // Таблицы поворотов и scratch только читаются/используются локально,
    // поэтому вызовы из параллельных строк и столбцов потокобезопасны.
    void transform1D(Complex* row, int n, bool inverse, std::vector<Complex>& scratch) const;

    int m_maxN = 0;
    int m_threads = 1;
    std::unique_ptr<FFTFactory> m_factory;
    std::unique_ptr<FFTBase> m_fft;
    // Таблицы W_N^{r·p} = exp(-i·2π·r·p/N) для всех допустимых N <= m_maxN
    // с M = 3^l > 1. Для чистых степеней двойки таблица пуста.
    std::vector<std::vector<Complex>> m_twiddles;
};

} // namespace pwe
