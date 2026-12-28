# AGENTS.md — Руководство по разработке PWE Field

## Назначение проекта
**PWE Field** — настольное приложение (C++20 + Qt 6 Quick / QML + OpenMP) для расчёта и визуализации распространения радиоволн на основе трёхмерного параболического уравнения (3D PWE) над сложным рельефом с учётом атмосферной рефракции, поглощающих граничных слоёв (PML) и крупных объёмных объектов (параллелепипеды, сферы, арочные тоннели).

---

## Структура репозитория и таргеты CMake

### Основные библиотеки и приложение
*   **`third_party/fft/` (`fftcore`)** — встроенный движок БПФ.
*   **`src/core/` (`pwe_core`)** — вычислительное ядро без зависимости от Qt:
    *   `common.hpp` — `Complex = std::complex<double>`, физические константы, `GridConfig` (включая `qualityDiv`: `4` — черновик, `6` — обычная, `10` — точная) и `isPowerOfTwo`.
    *   `terrain.hpp / .cpp` — аналитические профили рельефа h(x, y) и их производные (hx, hy, hxx, hyy, hxy), а также семплирование загруженных карт высот.
    *   `antenna.hpp / .cpp`, `fft2.hpp / .cpp` — формирование начальной апертуры (гауссова и косинусная ДН) и 2D БПФ; на неровном рельефе колонки источника сдвигаются **спектрально** (`sourceShift`).
    *   `object.hpp / .cpp` — геометрия, материалы (`epsR`, `sigma`, `opaque`), субсеточная доля ячейки (`objectFraction`, 2×2), аналитические пересечения луча по X (`objectXIntervals`), внешние нормали (`objectNormal` с учётом градиента рельефа при `terrainFoundation = true`), коэффициенты Френеля (`objectReflectionCoeff`), шаговые пределы (`objectResolvingStepLimit`, `objectAxialStepLimit`) и планирование локального автоуточнения сетки (`planObjectRefinement`).
    *   `solver/` — подкаталог решателя:
        *   `solver.hpp / .cpp` — цикл марша по X, адаптивное дробление шага при несходимости, переключение между базовой и локально уточнённой сеткой (`baseBlock` / `fineBlock`), многопроходные отражения (`reflectionPasses` 1..3), кусочно-взвешенный расчёт прогресса (`pass1WorkFraction`) и сбор срезов.
        *   `solver_step.cpp`, `solver_mg.hpp / .cpp` — решение шага Кранка–Николсона:
            *   в свободном пространстве и с непрозрачными объектами — красно-чёрный **Line-SOR** (трёхдиагональные прогонки вдоль Z и Y);
            *   при наличии **диэлектрического объекта** (Re(n² − 1) > 0) — **BiCGSTAB с геометрическим V-циклом Multigrid** (`MgWorkspace`), так как стационарный Line-SOR теряет диагональное преобладание и расходится.
        *   `solver_grid.hpp / .cpp`, `solver_pml.cpp`, `solver_slice.hpp / .cpp`, `solver_internal.hpp`, `solver_threads.cpp` — управление сеточными блоками, сглаживание рельефа, широкоугольная коррекция (`wideAngle`), спектральный сдвиг по наклону (`spectralSlope`), автонастройка PML (`tunePml`), фильтр «шахматки» и предохранитель пассивности PML (`applyPmlGuard`).
    *   `advice.cpp` — предварительная диагностика рисков до расчёта (`adviseSolver`).
*   **`src/logging.h / .cpp`** — потокобезопасный журнал событий с автоочисткой старых файлов.
*   **`src/backend/`** — прослойка Qt (`FieldBackend`, `FieldCodec`, `colormap.hpp`, `terrainparams.h`) и парсер файлов рельефа (`src/terrainfile.h / .cpp`).
*   **`src/gui/` и `qml/`, `Main.qml` (`apppwe_field`)** — интерфейс Qt Quick и программный 2D/3D-рендеринг через `QPainter` (`FieldMapItem`, `ProfileItem`, `TerrainViewItem`).

### Тестовые и измерительные таргеты (`tests/`)
*   `pwe_core_test` (`tests/core_test.cpp`) — модульные и физические тесты ядра (8 независимых групп).
*   `pwe_backend_test` (`tests/backend_test.cpp`) — интеграционные тесты `FieldBackend`, авто-сетки, контуров объектов и кодеков `.pwefield`.
*   `pwe_session_test` (`tests/session_consistency_test.cpp`) — проверка согласованности сохранения/загрузки сеанса в `Main.qml`.
*   `pwe_zshift_test` (`tests/zshift_test.cpp`) — проверка субпиксельного сдвига колонок растра на абсолютные высоты Z.
*   `pwe_terrainview_test` (`tests/terrainview_test.cpp`) — проверка ориентации осей 3D-проекции.
*   `pwe_bench` (`tests/bench_field.cpp`) — бенчмарк и профилировщик этапов (`PWE_PROFILE=1`).

---

## Сборка и запуск тестов

### Конфигурация и сборка (CMake ≥ 3.25, C++20, Qt6)
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```
*   Счётчик сборки в `${CMAKE_BINARY_DIR}/build_number.txt` инкрементируется при конфигурации (в CI можно зафиксировать через `-DPWE_BUILD_NUMBER=N`).

### Запуск тестов через CTest
```bash
# Параллельный запуск всех зарегистрированных тестов
ctest --test-dir build --output-on-failure -j

# Быстрый прогон всех групп ядра (~15 с)
ctest --test-dir build --output-on-failure -R '^pwe_core\.' -j4

# Полный физический профиль тестов ядра (~41 с)
PWE_FULL_TESTS=1 ctest --test-dir build --output-on-failure -R '^pwe_core\.' -j4

# Запуск конкретной группы ядра (быстрая локальная проверка)
ctest --test-dir build --output-on-failure -R pwe_core.object
./build/pwe_core_test object          # Linux / macOS
.\build\pwe_core_test.exe object      # Windows
```
Доступные группы `pwe_core_test`:
`fft_and_source`, `terrain_and_marching`, `object`, `wide_angle_and_slope`, `boundary_and_polarization`, `pml_and_advice`, `threading_and_perf`, `logging`.

Headless smoke-тест QML (`pwe_qml`) запускается через CTest автоматически с `QT_QPA_PLATFORM=offscreen` и `PWE_SMOKE_TEST=1`.

---

## Критические правила и инварианты

1.  **Математика, компилятор и точность:**
    *   **Запрещены `-ffast-math` и `/fp:fast`:** код использует `quiet_NaN()` как маркер неопределённых ячеек и проверяет `std::isfinite()`. Контракция FMA зафиксирована явно (`-ffp-contract=fast` / `/fp:contract`).
    *   **Конвенция по времени:** e⁻ⁱʷᵗ, огибающая e⁺ⁱᵏ⁰ˣ. Знаки в условии Леонтовича, формулах Френеля и ε = εᵣ + i·σ/(ω·ε₀) обязаны строго ей соответствовать.
    *   **Размеры сетки (`ny`, `nz`):** всегда степени двойки (`isPowerOfTwo`).
    *   **Диэлектрические объекты (`!opaque`):** не возвращать шаг с положительным Re(n² − 1) в чистый стационарный `Line-SOR` — использовать `MgWorkspace::solveDielectricStep` (`BiCGSTAB + V-цикл Multigrid`).
    *   **Ограничение шага по X в диэлектрике:** шаг марша внутри диэлектрика ограничен `objectAxialStepLimit(g, lambda, qualityDiv)` по набегу фазы (`1.0 / 0.75 / 0.5 рад` для `draft / normal / fine`).
    *   **Согласованность `qualityDiv`:** `suggestGrid`, `configFromParams`, `adviseSolver` и `planObjectRefinement` должны использовать один и тот же `qualityDiv` (при отсутствии ключа `"quality"` в `params` он восстанавливается из λ / max(dy, dz)).
    *   **Фундамент по рельефу (`terrainFoundation = true`):** геометрия сечения (в `object.cpp` и `terrainviewitem.cpp`) и нормали (`objectNormal` с градиентами hx, hy) должны оставаться согласованными. У тоннеля до рельефа наращиваются или укорачиваются только вертикальные стены, а форма и толщина арочного свода сохраняются; нормаль свода от склона не зависит, нормаль нижней кромки стены повторяет `(hx, hy, −1)`.

2.  **Многопоточность, прогресс и отзывчивость UI:**
    *   Все тяжёлые циклы по сетке в `solver_step.cpp` и `solver_mg.cpp` (включая скалярные произведения и нормы в `BiCGSTAB`) должны распараллеливаться через OpenMP с учётом `liveWorkerCount`.
    *   Внутри итераций шага необходимо проверять флаги `pause` (`waitWhilePaused`) и `cancel`.
    *   При параллельном запуске CTest все параллельные тесты (включая `terrain_and_marching` и `wide_angle_and_slope`) ограничены `OMP_NUM_THREADS=2;OMP_WAIT_POLICY=PASSIVE` во избежание избыточной конкуренции потоков; `pwe_core.threading_and_perf` помечен `RUN_SERIAL TRUE`. Для запуска тяжёлых сеток в тестах ядра используется переменная окружения `PWE_FULL_TESTS=1`.
    *   Оценка остатка времени (`FieldBackend::updateEta`) опирается на чистый прирост от `m_etaBaseFraction` (начало установившегося темпа фиксируется после ~2 с), а веса прогресса в `solver.cpp` (`pass1WorkFraction`) учитывают `objectMarchWorkFactor` и динамически измеренную стоимость кадров живой карты.

3.  **Интерфейс, графика и локализация:**
    *   Весь пользовательский интерфейс, предупреждения (`advise`), сообщения об ошибках и записи журнала (`pwe::logging`) оформляются на **русском языке**.
    *   Числа в строках прогресса журнала форматируются с фиксированной шириной и точностью (`%5.1f%%`, `%6.1f с`).
    *   Контуры объектов на 2D-карте (`FieldMapItem::drawObjects`) рисуются двухслойно (тёмный ореол + светлая линия поверх) и с диагональной штриховкой, чтобы не сливаться с ярко-красными участками шкалы Turbo.
    *   При добавлении новых параметров сеанса в `Main.qml` обязательно синхронизировать `sessionData()`, `applySession()` и `tests/session_consistency_test.cpp`.

