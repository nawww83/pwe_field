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
 * должны быть степенями двойки.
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

    int m_maxN = 0;
    int m_threads = 1;
    std::unique_ptr<FFTFactory> m_factory;
    std::unique_ptr<FFTBase> m_fft;
};

} // namespace pwe
