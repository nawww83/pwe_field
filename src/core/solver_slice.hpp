#pragma once

#include "solver_grid.hpp"
#include "solver_internal.hpp"

#include <string>
#include <vector>

// Построение срезов поля по ходу марша и диагностика максимума поля.
// Вынесено из solver.cpp: логика среза (опорное поле, рельеф, сдвиг
// приёмника) не зависит от многопроходного состояния марша.
namespace pwe {
namespace detail {

// Построитель срезов на одном прогоне: хранит ссылки на общий контекст
// (сетку, спектр опорного поля, два соседних поля базовой сетки) и
// переиспользует буфер опорного поля между кадрами живой карты.
struct SliceBuilder {
    SliceBuilder(const SolverConfig& cfg, int ny, int nz, double dy, double dz, int crop, int cny,
                 int cnz, const std::vector<double>& refKPerp2, int refNy, int refNz, double refDkz,
                 double sourceTerrainH, double k0, const std::vector<Complex>& refSpectrum,
                 Fft2D& refFft, const std::vector<Complex>& basePrev,
                 const std::vector<Complex>& baseCurr, std::vector<Complex>& refScratch,
                 Profile& prof);

    // Поле на срезе: линейная интерполяция между двумя шагами марша, чтобы
    // срез стоял ровно на запрошенной дальности. В многопроходном расчёте
    // поле уже просуммировано и передаётся готовым массивом fixedField.
    FieldSlice build(double xAt, double w, bool withStats, bool needReference,
                     const std::vector<Complex>* fixedField = nullptr);

    // Срез на запрошенную дальность: со статистикой, в список результата.
    void capture(SolverResult& res, double xAt, double w);

    const SolverConfig& cfg;
    int ny = 0;
    int nz = 0;
    double dy = 0.0;
    double dz = 0.0;
    int crop = 0;
    int cny = 0;
    int cnz = 0;
    const std::vector<double>& refKPerp2;
    int refNy = 0;
    int refNz = 0;
    double refDkz = 0.0;
    double sourceTerrainH = 0.0;
    double k0 = 0.0;
    const std::vector<Complex>& refSpectrum;
    Fft2D& refFft;
    const std::vector<Complex>& basePrev;
    const std::vector<Complex>& baseCurr;
    std::vector<Complex>& refScratch;
    Profile& prof;
};

// Краткое описание максимума поля для журнала и сообщения об отказе.
// Отдельно считает максимум вне PML: если весь рост сидит в поглощающем
// слое, ссылаться на крутизну рельефа бессмысленно — это счётная
// неустойчивость границы.
std::string describeFieldPeak(const GridBlock& blk, const std::vector<Complex>& f, bool& inPmlFlag);

} // namespace detail
} // namespace pwe
