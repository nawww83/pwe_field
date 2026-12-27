#include "solver_slice.hpp"

#include "fft2.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <vector>

namespace pwe {
namespace detail {

SliceBuilder::SliceBuilder(const SolverConfig& cfg, int ny, int nz, double dy, double dz, int crop,
                           int cny, int cnz, const std::vector<double>& refKPerp2, int refNy,
                           int refNz, double refDkz, double sourceTerrainH, double k0,
                           const std::vector<Complex>& refSpectrum, Fft2D& refFft,
                           const std::vector<Complex>& basePrev,
                           const std::vector<Complex>& baseCurr, std::vector<Complex>& refScratch,
                           Profile& prof)
    : cfg(cfg),
      ny(ny),
      nz(nz),
      dy(dy),
      dz(dz),
      crop(crop),
      cny(cny),
      cnz(cnz),
      refKPerp2(refKPerp2),
      refNy(refNy),
      refNz(refNz),
      refDkz(refDkz),
      sourceTerrainH(sourceTerrainH),
      k0(k0),
      refSpectrum(refSpectrum),
      refFft(refFft),
      basePrev(basePrev),
      baseCurr(baseCurr),
      refScratch(refScratch),
      prof(prof)
{}

FieldSlice SliceBuilder::build(double xAt, double w, bool withStats, bool needReference,
                               const std::vector<Complex>* fixedField)
{
    // Поле на срезе: линейная интерполяция между двумя шагами марша,
    // чтобы срез стоял ровно на запрошенной дальности. Иначе при
    // dx = 0.7 м срез «40 м» попадал бы на 40.6 м (первый узел за
    // целью), и подпись обещала бы не то, что посчитано. В
    // многопроходном расчёте поле на срезе уже просуммировано и
    // передаётся готовым массивом fixedField.
    auto fieldAt = [&](size_t idx) -> Complex {
        if (fixedField)
            return (*fixedField)[idx];
        return (1.0 - w) * basePrev[idx] + w * baseCurr[idx];
    };

    // Опорное поле в свободном пространстве: аналитическое
    // распространение того же углового спектра и обратное БПФ.
    // Кадру живой карты в режиме «Поле» оно не нужно — это БПФ на
    // каждый кадр, и его пропуск заметно ускоряет анимацию.
    const auto tRef = Clock::now();
    std::vector<Complex>& ref = refScratch;
    double refMax = 0.0;
    if (needReference) {
        refFft.setThreads(liveWorkerCount(cfg, ny, nz));
        ref.assign(refSpectrum.begin(), refSpectrum.end());
        const double dxRef = xAt - cfg.x0;
        for (size_t idx = 0; idx < ref.size(); ++idx) {
            // Вертикальный сдвиг источника на его физическую высоту
            // h(x0,0): exp(−i·kz·h0) в спектре. В координатах z'
            // реальный источник стоит на h_a, а свободное поле должно
            // быть полем того же источника на высоте h_a + h(x0,0).
            const int mIdx = static_cast<int>(idx % static_cast<size_t>(refNz));
            const int mm = (mIdx < refNz / 2) ? mIdx : mIdx - refNz;
            const double kzShift = mm * refDkz * sourceTerrainH;
            const double kp2 = refKPerp2[idx];
            if (cfg.exactReference || cfg.wideAngle) {
                // Точный закон распространения свободного поля:
                // kx = √(k0² − κ²). Затухающие (κ > k0) компоненты
                // экспоненциально убывают, а не осциллируют.
                if (kp2 <= k0 * k0) {
                    const double phase = (std::sqrt(k0 * k0 - kp2) - k0) * dxRef - kzShift;
                    ref[idx] *= Complex(std::cos(phase), std::sin(phase));
                } else {
                    const double phase = -k0 * dxRef - kzShift;
                    ref[idx] *= std::exp(-std::sqrt(kp2 - k0 * k0) * dxRef) *
                                Complex(std::cos(phase), std::sin(phase));
                }
            } else {
                const double phase = -kp2 * dxRef / (2.0 * k0) - kzShift;
                ref[idx] *= Complex(std::cos(phase), std::sin(phase));
            }
        }
        refFft.inverse(ref, refNy, refNz);
        for (const Complex& v : ref)
            refMax = std::max(refMax, std::abs(v));
    }
    prof.refFft += since(tRef);

    FieldSlice slice;
    slice.x = xAt;
    slice.hasReference = needReference;
    slice.refMaxDb = needReference ? 20.0 * std::log10(std::max(refMax, 1.0e-30)) : 0.0;
    slice.ny = cny;
    slice.nz = cnz;
    slice.dy = dy;
    slice.dz = dz;
    slice.yMin = (crop - ny / 2) * dy;
    slice.yMax = (ny - crop - 1 - ny / 2) * dy;
    slice.zMin = 0.0;
    slice.zMax = (nz - crop - 1) * dz;
    slice.values.resize(static_cast<size_t>(cny) * cnz);
    if (needReference)
        slice.refDb.assign(static_cast<size_t>(cny) * cnz, -1.0e30f);
    slice.terrain.resize(cny);

    double statsMin = 1.0e300;
    double statsMax = -1.0e300;
    // Численный ноль опорного поля: ниже него |u_free| уже не
    // отличимо от нуля. Порог, при котором F = поле − опорное
    // осмыслен, задаётся при выводе (FieldBackend::dynamicRangeDb):
    // он зависит от того, что показывать, а не от счёта.
    const double refFloor = needReference ? std::max(1.0e-12, 1.0e-9 * refMax) : 1.0;
    // Насколько поле превышает максимум свободного поля (см.
    // FieldSlice::fieldExcessDb). Формула не зависит от опорного
    // поля в точке, поэтому считаем по всем ячейкам.
    double fieldExcess = -1.0e300;

    const auto tCells = Clock::now();
    for (int j = crop; j < ny - crop; ++j) {
        const int cj = j - crop;
        const TerrainSample t = sampleTerrain(cfg.terrain, xAt, (j - ny / 2) * dy);
        slice.terrain[cj] = t.h;

        // Приёмник в точке z' находится на физической высоте
        // z = h(x,y) + z'. Опорное поле свободного пространства
        // берём на той же высоте, иначе над приподнятым рельефом
        // отношение |u|/|u_free| завышается на десятки дБ. Источник
        // опорного поля уже стоит на своей физической высоте
        // h(x0,0) + h_a (вертикальный сдвиг спектра выше), поэтому
        // сдвиг равен h(x,y), а не h(x,y) − h(x0,0).
        const double shift = t.h / dz;
        const int shiftLo = static_cast<int>(std::floor(shift));
        const double shiftFrac = shift - shiftLo;
        // Строка увеличенной сетки, соответствующая y_j = (j − ny/2)·dy:
        // (jr − refNy/2)·dy = (j − ny/2)·dy → jr = j + refNy/2 − ny/2.
        const int jr = j + refNy / 2 - ny / 2;
        const size_t refRow = static_cast<size_t>(jr) * refNz;
        // Верхняя граница сетки опорного поля: выше неё поля нет.
        // Раньше недостающая точка интерполяции считалась нулём, и
        // ячейка у самой границы получала опорное поле на десятки дБ
        // ниже настоящего — F раздувался до +20…+30 дБ. Теперь такие
        // ячейки честно уходят в «нет данных».
        auto refAbs = [&](int mRef) -> double {
            if (mRef < 0 || mRef >= refNz)
                return 0.0;
            return std::abs(ref[refRow + static_cast<size_t>(mRef)]);
        };

        for (int m = 0; m < cnz; ++m) {
            const size_t full = static_cast<size_t>(j) * nz + m;
            const double amp = std::abs(fieldAt(full));
            const size_t idx = static_cast<size_t>(cj) * cnz + m;

            // Храним обе величины сразу: поле (оно от режима не
            // зависит) и опорное поле. Множитель F = values - refDb,
            // поэтому переключение режима в интерфейсе не требует
            // повторного счёта. У кадра без опорного поля refDb пуст.
            const double fieldDb = 20.0 * std::log10(std::max(amp, 1.0e-30));
            slice.values[idx] = static_cast<float>(fieldDb);

            if (needReference) {
                // Сдвиг приёмника на h(x,y)/dz. Интерполяция нужна,
                // только если сдвиг дробный; при целом сдвиге второй
                // отсчёт не используется (и может быть за сеткой).
                const int mRefLo = m + shiftLo;
                const bool haveLo = mRefLo >= 0 && mRefLo < refNz;
                const bool needHi = shiftFrac > 1.0e-12;
                const bool haveHi = mRefLo + 1 < refNz;
                const bool refKnown = haveLo && (!needHi || haveHi);
                double refAmp = 0.0;
                if (refKnown) {
                    refAmp = (1.0 - shiftFrac) * refAbs(mRefLo);
                    if (needHi)
                        refAmp += shiftFrac * refAbs(mRefLo + 1);
                }
                if (!refKnown || refAmp < refFloor)
                    slice.refDb[idx] = -1.0e30f;
                else
                    slice.refDb[idx] = static_cast<float>(20.0 * std::log10(refAmp));

                fieldExcess = std::max(fieldExcess, 20.0 * std::log10(std::max(amp, refFloor) /
                                                                      std::max(refMax, 1.0e-30)));
            }

            if (withStats) {
                const double v = std::clamp(fieldDb, -120.0, 40.0);
                statsMin = std::min(statsMin, v);
                statsMax = std::max(statsMax, v);
            }
        }
    }

    slice.fieldExcessDb = fieldExcess;
    prof.cells += since(tCells);

    if (withStats && statsMin <= statsMax) {
        slice.minDb = statsMin;
        slice.maxDb = statsMax;
    }

    return slice;
}

void SliceBuilder::capture(SolverResult& res, double xAt, double w)
{
    const auto tCap = Clock::now();
    res.slices.push_back(build(xAt, w, true, true));
    res.fieldExcessDb = std::max(res.fieldExcessDb, res.slices.back().fieldExcessDb);
    prof.capture += since(tCap);
    ++prof.captures;
}

std::string describeFieldPeak(const GridBlock& blk, const std::vector<Complex>& f, bool& inPmlFlag)
{
    const int bny = blk.ny;
    const int bnz = blk.nz;
    const double bdy = blk.dy;
    const double bdz = blk.dz;
    const int pmlW = std::max(0, blk.pmlWidth);
    const int pmlTopZ = bnz - pmlW;
    auto inPml = [&](int j, int m) {
        if (pmlW <= 0)
            return false;
        return j < pmlW || j >= bny - pmlW || m >= pmlTopZ;
    };
    int peakJ = 0;
    int peakM = 0;
    double peak2 = 0.0;
    for (int j = 1; j < bny - 1; ++j)
        for (int m = 1; m < bnz - 1; ++m) {
            const double a2 = std::norm(f[static_cast<size_t>(j) * bnz + m]);
            if (a2 > peak2) {
                peak2 = a2;
                peakJ = j;
                peakM = m;
            }
        }
    // Ширина по уровню −3 дБ: широкое пятно — многолучевая
    // интерференция, одна-две ячейки — счётный выброс.
    int cells3Db = 0;
    for (int j = 1; j < bny - 1; ++j)
        for (int m = 1; m < bnz - 1; ++m)
            if (std::norm(f[static_cast<size_t>(j) * bnz + m]) > 0.5 * peak2)
                ++cells3Db;

    int outJ = 0;
    int outM = 0;
    double out2 = 0.0;
    for (int j = 1; j < bny - 1; ++j)
        for (int m = 1; m < bnz - 1; ++m) {
            if (inPml(j, m))
                continue;
            const double a2 = std::norm(f[static_cast<size_t>(j) * bnz + m]);
            if (a2 > out2) {
                out2 = a2;
                outJ = j;
                outM = m;
            }
        }

    inPmlFlag = inPml(peakJ, peakM);
    const char* where = "в физической области";
    if (pmlW > 0 && peakM >= pmlTopZ)
        where = "в верхнем PML";
    else if (inPmlFlag)
        where = "в боковом PML";

    std::ostringstream os;
    os << "максимум при y = " << ((peakJ - bny / 2) * bdy) << " м, z = " << (peakM * bdz) << " м ("
       << where << "), ячеек в пределах 3 дБ: " << cells3Db;
    if (pmlW > 0) {
        if (out2 > 0.0)
            os << ", вне PML максимум " << (10.0 * std::log10(out2))
               << " дБ при y = " << ((outJ - bny / 2) * bdy) << " м, z = " << (outM * bdz) << " м";
        else
            os << ", вне PML поля нет";
    }
    return os.str();
}

} // namespace detail
} // namespace pwe
