#pragma once

#include "solver_internal.hpp"

#include <memory>
#include <vector>

// Сеточный блок марша и перенос поля между поперечными сетками. Вынесено из
// solver.cpp, чтобы основной файл решателя описывал только маршрут расчёта.
namespace pwe {
namespace detail {

// ---------------------------------------------------------------------------
// Сеточный блок марша: всё, что зависит от поперечной сетки (ny, nz, dy, dz,
// PML, производные рельефа, буферы SOR и спектральных поправок). Марш обычно
// идёт на базовом блоке; внутри крупного объекта он переключается на
// уточнённый блок (та же физическая область, шаги dy/S, dz/S, размеры
// ny·S, nz·S, толщина PML в узлах тоже ×S) и возвращается на базовый после
// выхода из объекта. См. planObjectRefinement и MarchGrid.
// ---------------------------------------------------------------------------
struct GridBlock {
    SolverConfig cfg; // копия конфига с подменёнными grid и pmlWidth
    int ny = 0;
    int nz = 0;
    double dy = 0.0;
    double dz = 0.0;
    int pmlWidth = 0;

    PmlStretch pml;
    std::vector<double> hx, hy, hyy, hNode, hSmooth, hxSmooth;
    SorScratch scratch;

    std::vector<double> wideMask;
    std::vector<Complex> wideOrig;
    std::vector<Complex> wideBuf;
    std::unique_ptr<Fft2D> wideFft;
    int wideNz = 0;
    int widePad = 0;

    std::unique_ptr<Fft2D> shearFft;
    std::vector<Complex> shearBuf;
    int shearNz = 0;
    int shearPad = 0;

    std::vector<Complex> pmlFilterBuf;

    double k0Block = 0.0;

    // s — целочисленный фактор уточнения (1 — базовая сетка). Буферы
    // объектов выделяются заранее, если блок может считать шаги с
    // непрозрачными (withOpaque) или диэлектрическими (withDielectric)
    // объектами.
    void setup(const SolverConfig& base, int s, bool withOpaque, bool withDielectric, double k0);

    // Производные рельефа по Y на текущем шаге марша (как в исходном
    // решателе): сглаживание h(y), затем hy и hyy конечными разностями.
    void sampleStepTerrain(double xMid, Profile& prof);

    // Спектральный сдвиг по наклону рельефа вдоль трассы (точный наклон).
    void applySlopeShear(std::vector<Complex>& field, double step, Profile& prof);

    // Широкоугольная коррекция (split-step) в поперечном спектре.
    void applyWideAngle(std::vector<Complex>& field, double step, Profile& prof);

    // Широкоугольная фазовая поправка к слою источника отражённого прохода:
    // поле переносится на расстояние distance в поперечном спектре
    // множителем exp(i·Δkx·distance), Δkx = √(k0²−κ²)−k0 (для затухающих
    // гармоник — exp(−distance·√(κ²−k0²))), без маски PML. Нужна, потому что
    // источник рождается внутри шага марша, а впрыскивается в плоскости
    // подслоя.
    void applyWideAngleSourceShift(std::vector<Complex>& field, double distance, int workers);
};

// Перенос поля между сетками одной физической области (обе — допустимые
// двойки). По оси Z поле предварительно симметрично отражается относительно
// земли (чётное продолжение длины 2·N_z, эквивалент DCT-II/III), поэтому
// ненулевое поле на m = 0 не даёт разрыва с верхней границей при периодическом
// БПФ и краевого звона Гиббса у поверхности земли. По оси Y границы PML
// нулевые, поэтому там достаточно обычного периодического переноса.
// Повышение сетки — дополнение спектра нулями (с делением найквистовской
// моды), понижение — мягкое 1D-окно по каждой оси (спад от 0.55 новой
// частоты Найквиста) и, если переданы физические параметры k0, dDy, dDz,
// изотропный радиальный срез κ ∈ [0.85·k0, 1.05·k0], подавляющий
// запредельные гармоники криволинейной границы диэлектрика и осевой «крест»
// Гиббса. Значения по умолчанию сохраняют прежний контракт вызова.
void resampleGridField(const std::vector<Complex>& src, int sNy, int sNz, std::vector<Complex>& dst,
                       int dNy, int dNz, int threads, double k0 = 0.0, double dDy = 0.0,
                       double dDz = 0.0);
// Обнуляет боковые края j = 0, j = ny−1 и верхнюю границу m = nz−1, оставляя
// нижнюю строку m = 0 (поверхность земли). Вызывается после resampleGridField:
// периодическое БПФ при спектральном сглаживании может перенести следовые
// значения поля с земли m = 0 на верхнюю границу m = nz−1.
void zeroFieldEdges(std::vector<Complex>& f, int ny, int nz);

} // namespace detail
} // namespace pwe
