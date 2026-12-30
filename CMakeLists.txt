cmake_minimum_required(VERSION 3.25)

project(pwe_field VERSION 1.6.1 LANGUAGES CXX)

# ---------------------------------------------------------------------------
# Номер сборки
#
# Счётчик живёт в каталоге сборки (build_number.txt) и увеличивается на
# единицу при каждой конфигурации (то есть при обычной пересборке, если
# менялся CMakeLists.txt, и при явном `cmake -S ... -B ...`). Номер виден в
# заголовке окна и в свойствах приложения: по нему легко отличить два
# запущенных exe из одного каталога сборки. В файле хранятся версия проекта
# и номер сборки ("1.5.0 1"): при изменении версии нумерация начинается
# заново с 1.
#
# В исходное дерево счётчик не пишется: конфигурация не должна менять файлы
# проекта, а у каждого каталога сборки свой номер. При первом конфигурировании
# нового каталога начальное значение берётся из старого build_number.txt в
# исходном дереве (если он остался от прежних версий), но только для той же
# версии; старый формат с одним числом без версии при смене версии сбрасывается.
# Чтобы задать номер вручную (например, в CI), передайте
# -DPWE_BUILD_NUMBER=NNN; тогда файл не трогается.
# ---------------------------------------------------------------------------
set(PWE_BUILD_NUMBER "" CACHE STRING "Номер сборки (пусто — автоинкремент)")
if(NOT PWE_BUILD_NUMBER)
    set(_pwe_build_file "${CMAKE_BINARY_DIR}/build_number.txt")
    set(_pwe_build_prev "")
    if(EXISTS "${_pwe_build_file}")
        file(READ "${_pwe_build_file}" _pwe_build_prev)
        string(STRIP "${_pwe_build_prev}" _pwe_build_prev)
    elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/build_number.txt")
        file(READ "${CMAKE_CURRENT_SOURCE_DIR}/build_number.txt" _pwe_build_prev)
        string(STRIP "${_pwe_build_prev}" _pwe_build_prev)
    endif()
    set(_pwe_build_ver "")
    set(_pwe_build_num 0)
    if(_pwe_build_prev MATCHES "^([0-9]+\\.[0-9]+\\.[0-9]+)[ \t\r\n]+([0-9]+)$")
        set(_pwe_build_ver "${CMAKE_MATCH_1}")
        set(_pwe_build_num "${CMAKE_MATCH_2}")
    elseif(_pwe_build_prev MATCHES "^[0-9]+$")
        # Старый формат (только число): версия неизвестна, считаем её прежней.
        set(_pwe_build_ver "")
        set(_pwe_build_num "${_pwe_build_prev}")
    endif()
    if(NOT _pwe_build_ver STREQUAL PROJECT_VERSION)
        set(_pwe_build_num 0)
    endif()
    math(EXPR PWE_BUILD_NUMBER "${_pwe_build_num} + 1")
    file(WRITE "${_pwe_build_file}" "${PROJECT_VERSION} ${PWE_BUILD_NUMBER}\n")
endif()

configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/pwe_version.h.in"
    "${CMAKE_CURRENT_BINARY_DIR}/pwe_version.h"
    @ONLY
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)

find_package(Qt6 REQUIRED COMPONENTS Quick QuickControls2 Concurrent QuickDialogs2)

qt_standard_project_setup()
qt_policy(SET QTP0001 NEW)

# ---------------------------------------------------------------------------
# БПФ-движок из проекта fft (копия, см. third_party/fft/README.md)
# ---------------------------------------------------------------------------
set(FFT_DIR ${CMAKE_CURRENT_SOURCE_DIR}/third_party/fft)

add_library(fftcore STATIC
    ${FFT_DIR}/types.cpp
    ${FFT_DIR}/fft_factory.cpp
    ${FFT_DIR}/iterative_fft_soa.cpp
    ${FFT_DIR}/iterative_fft_aos_simd.cpp
    ${FFT_DIR}/iterative_fft_soa_simd.cpp
    ${FFT_DIR}/recursive_fft_aos.cpp
    ${FFT_DIR}/recursive_fft_soa.cpp
    ${FFT_DIR}/recursive_fft_aos_simd.cpp
    ${FFT_DIR}/recursive_fft_soa_simd.cpp
)
target_include_directories(fftcore PUBLIC ${FFT_DIR})

# ---------------------------------------------------------------------------
# Вычислительное ядро
# ---------------------------------------------------------------------------
add_library(pwe_core STATIC
    src/logging.cpp
    src/core/fft2.cpp
    src/core/antenna.cpp
    src/core/terrain.cpp
    src/core/object.cpp
    src/core/solver/solver.cpp
    src/core/solver/run_setup.cpp
    src/core/solver/run_step.cpp
    src/core/solver/run_reflect.cpp
    src/core/solver/run_passes.cpp
    src/core/solver/run_finalize.cpp
    src/core/solver/grid.cpp
    src/core/solver/multigrid.cpp
    src/core/solver/slice.cpp
    src/core/solver/step.cpp
    src/core/solver/threads.cpp
    src/core/solver/pml.cpp
    src/core/advice.cpp
)
target_include_directories(pwe_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/core
)
target_link_libraries(pwe_core PUBLIC fftcore)

# ---------------------------------------------------------------------------
# Плавающая точка
#
# Решатель сознательно опирается на семантику IEEE-754: NaN используется как
# маркер «величина не определена» (см. fieldbackend.cpp: quiet_NaN() в срезе и
# std::isfinite() при раскраске), а antenna.cpp проверяет результат БПФ через
# !(maxAbs > 0.0) || !std::isfinite(maxAbs). Поэтому -ffast-math / /fp:fast
# здесь недопустимы: они разрешают считать, что NaN/Inf не возникают, и такие
# проверки могут быть выброшены оптимизатором.
#
# -ffp-contract задаётся явно: у GCC по умолчанию fast (контракция и между
# операторами), у Clang — on (только внутри выражения), у MSVC 2022 при
# /fp:precise — выключена. Без явного флага результат зависит от компилятора.
# ---------------------------------------------------------------------------
if(MSVC)
    target_compile_options(fftcore PRIVATE /O2 /arch:AVX2 /fp:precise /fp:contract)
    target_compile_options(pwe_core PRIVATE /O2 /arch:AVX2 /fp:precise /fp:contract)
    # Итерационный решатель SOR параллелится через OpenMP (см. sorStep).
    target_compile_options(pwe_core PRIVATE /openmp)
else()
    target_compile_options(fftcore PRIVATE -O3 -mavx2 -mfma -fno-math-errno -ffp-contract=fast)
    target_compile_options(pwe_core PRIVATE -O3 -mavx2 -mfma -fno-math-errno -ffp-contract=fast)
    # Итерационный решатель SOR параллелится через OpenMP (см. sorStep):
    # красно-чёрные полупроходы по строкам и столбцам. libomp есть в
    # llvm-mingw; флаг нужен и при линковке исполняемых файлов.
    target_compile_options(pwe_core PRIVATE -fopenmp)
    target_link_options(pwe_core PUBLIC -fopenmp)
endif()

# libomp.dll не входит в поставку Qt и не копируется windeployqt: кладём её
# рядом с исполняемыми файлами, чтобы приложение и тесты запускались без
# добавления каталога toolchain в PATH. (Копирование добавляется в конце
# файла, когда все цели уже созданы.)
set(PWE_COPY_LIBOMP FALSE)
if(WIN32 AND NOT MSVC)
    get_filename_component(_compiler_bin "${CMAKE_CXX_COMPILER}" DIRECTORY)
    if(EXISTS "${_compiler_bin}/libomp.dll")
        set(PWE_COPY_LIBOMP TRUE)
        set(PWE_LIBOMP_DLL "${_compiler_bin}/libomp.dll")
    endif()
endif()

# ---------------------------------------------------------------------------
# Приложение Qt Quick
# ---------------------------------------------------------------------------
# Иконка приложения. .ico встраивается в exe (его берут проводник и ярлыки
# хаба) и кладётся в ресурсы Qt для значка окна и панели задач (main.cpp).
set(PWE_ICON_FILE "${CMAKE_CURRENT_SOURCE_DIR}/assets/pwe_field.ico")
if(WIN32)
    configure_file(app.rc.in "${CMAKE_CURRENT_BINARY_DIR}/app.rc" @ONLY)
    set(PWE_APP_RC "${CMAKE_CURRENT_BINARY_DIR}/app.rc")
else()
    set(PWE_APP_RC "")
endif()

qt_add_executable(apppwe_field
    WIN32
    main.cpp
    ${PWE_APP_RC}

    src/backend/fieldbackend.cpp
    src/backend/fieldbackend.h
    src/backend/fieldcodec.cpp
    src/backend/fieldcodec.h
    src/backend/profile_resample.cpp
    src/backend/profile_resample.h
    src/backend/colormap.hpp
    src/terrainfile.cpp
    src/terrainfile.h

    src/gui/fieldmapitem.cpp
    src/gui/fieldmapitem.h
    src/gui/zshift.hpp
    src/gui/profileitem.cpp
    src/gui/profileitem.h
    src/gui/terrainviewitem.cpp
    src/gui/terrainviewitem.h
)

qt_add_qml_module(apppwe_field
    URI PweField
    VERSION 1.0
    QML_FILES
        Main.qml
        # Компоненты интерфейса: имена файлов — имена типов, подкаталог не
        # меняет область видимости внутри модуля (qt_add_qml_module кладёт
        # их в тот же PweField).
        qml/DParam.qml
        qml/IParam.qml
        qml/CParam.qml
        qml/WheelComboBox.qml
        qml/TerrainParams.qml
        qml/TerrainWindow.qml
        qml/ProfileMenuField.qml
        qml/ProfileMenuRow.qml
        qml/ProfileMenuSeparator.qml
    # Типы C++ в QML регистрируются вручную в main.cpp (qmlRegisterType),
    # поэтому сгенерированный .qmltypes был бы пустым (Module {}). Без него
    # Qt Creator не ищет файл типа apppwe_field.qmltypes в каталоге модуля и
    # не выдаёт предупреждение «File ... does not exist» при разборе типов.
    NO_GENERATE_QMLTYPES
)

# Значок окна и панели задач: тот же .ico, что встроен в exe.
qt_add_resources(apppwe_field "app_icons"
    PREFIX "/icons"
    BASE "${CMAKE_CURRENT_SOURCE_DIR}/assets"
    FILES "${PWE_ICON_FILE}"
)

target_include_directories(apppwe_field PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/backend
    ${CMAKE_CURRENT_SOURCE_DIR}/src/gui
    ${CMAKE_CURRENT_BINARY_DIR}
)

target_link_libraries(apppwe_field PRIVATE
    Qt6::Quick
    Qt6::QuickControls2
    Qt6::QuickDialogs2
    Qt6::Concurrent
    pwe_core
)

# ---------------------------------------------------------------------------
# Консольная проверка ядра (без GUI)
# ---------------------------------------------------------------------------
add_executable(pwe_core_test
    tests/core_test.cpp
)
target_link_libraries(pwe_core_test PRIVATE pwe_core)

# ---------------------------------------------------------------------------
# Измеритель времени: два сценария и разбивка по этапам при PWE_PROFILE=1
# ---------------------------------------------------------------------------
add_executable(pwe_bench
    tests/bench_field.cpp
)
target_link_libraries(pwe_bench PRIVATE pwe_core)

# ---------------------------------------------------------------------------
# Интеграционная проверка backend (Qt Core/Gui/Concurrent, без QML)
# ---------------------------------------------------------------------------
add_executable(pwe_backend_test
    tests/backend_test.cpp
    src/backend/fieldbackend.cpp
    src/backend/fieldbackend.h
    src/backend/fieldcodec.cpp
    src/backend/fieldcodec.h
    src/backend/profile_resample.cpp
    src/backend/profile_resample.h
    src/backend/colormap.hpp
    src/terrainfile.cpp
    src/terrainfile.h
)
target_include_directories(pwe_backend_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/backend
)
target_link_libraries(pwe_backend_test PRIVATE
    Qt6::Core
    Qt6::Gui
    Qt6::Concurrent
    pwe_core
)

# ---------------------------------------------------------------------------
# Перенос растра карты в абсолютные высоты Z: сдвиг колонок на дробное число
# строк. Нужен только Qt Gui (QImage), без QML и окна.
# ---------------------------------------------------------------------------
add_executable(pwe_zshift_test
    tests/zshift_test.cpp
)
target_include_directories(pwe_zshift_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/gui
)
target_link_libraries(pwe_zshift_test PRIVATE Qt6::Gui)

# ---------------------------------------------------------------------------
# Согласованность кодеков сеанса в Main.qml (текстовая проверка, без QML)
# ---------------------------------------------------------------------------
add_executable(pwe_session_test
    tests/session_consistency_test.cpp
)
target_compile_definitions(pwe_session_test PRIVATE
    PWE_MAIN_QML="${CMAKE_CURRENT_SOURCE_DIR}/Main.qml"
)

# ---------------------------------------------------------------------------
# Ориентация 3D-вида поверхности: +Y справа при взгляде от антенны, как на
# карте поля. Проверяется только проекция — без Qt и без окна.
# ---------------------------------------------------------------------------
add_executable(pwe_terrainview_test
    tests/terrainview_test.cpp
)
target_include_directories(pwe_terrainview_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/gui
)

# ---------------------------------------------------------------------------
# 1D PCHIP-ресемплирование профилей: чистая математика без Qt.
# ---------------------------------------------------------------------------
add_executable(pwe_profile_test
    tests/profile_resample_test.cpp
    src/backend/profile_resample.cpp
)
target_include_directories(pwe_profile_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/backend
)

# ---------------------------------------------------------------------------
# Регистрация в CTest: ctest --test-dir <build> --output-on-failure
# ---------------------------------------------------------------------------
enable_testing()
# Ядро проверяется группами: каждый блок независим, поэтому CTest с -j
# запускает их параллельно. Без аргумента pwe_core_test по-прежнему проходит
# все группы подряд (см. docs/development.md, § 8.1).
set(_pwe_core_groups
    fft_and_source
    terrain_and_marching
    object
    wide_angle_and_slope
    boundary_and_polarization
    pml_and_advice
    threading_and_perf
    logging)
set(_pwe_core_tests)
foreach(_group IN LISTS _pwe_core_groups)
    add_test(NAME pwe_core.${_group} COMMAND pwe_core_test ${_group})
    list(APPEND _pwe_core_tests pwe_core.${_group})
endforeach()
add_test(NAME pwe_backend COMMAND pwe_backend_test)
# Пауза/продолжение и отключение живой карты — отдельные дешёвые режимы
# backend_test; в общем прогоне без аргумента они не участвуют, поэтому
# регистрируем их отдельными тестами.
add_test(NAME pwe_backend.pause COMMAND pwe_backend_test pause)
add_test(NAME pwe_backend.cancel COMMAND pwe_backend_test cancel)
add_test(NAME pwe_backend.nolive COMMAND pwe_backend_test nolive)
add_test(NAME pwe_session COMMAND pwe_session_test)
add_test(NAME pwe_zshift COMMAND pwe_zshift_test)
add_test(NAME pwe_terrainview COMMAND pwe_terrainview_test)
add_test(NAME pwe_profile COMMAND pwe_profile_test)
# Запуск приложения без дисплея: QML-компоненты (включая файлы qml/) должны
# создаться и связаться без ошибок — неразрешённый тип, незаданное
# required-свойство или цикл в биндинге видны только в рантайме. Приложение
# под PWE_SMOKE_TEST=1 само завершается через пару секунд.
add_test(NAME pwe_qml COMMAND apppwe_field)
# Плагины Qt (в частности qoffscreen) лежат в установке Qt. Рядом с exe
# может оказаться каталог platforms только с qwindows.dll (после deploy), и
# тогда Qt не видит offscreen. Для headless-теста явно указываем полный
# каталог плагинов Qt.
get_filename_component(_pwe_qt_prefix "${Qt6_DIR}/../../.." ABSOLUTE)
set(_pwe_smoke_env
    "QT_QPA_PLATFORM=offscreen;PWE_SMOKE_TEST=1;QT_PLUGIN_PATH=${_pwe_qt_prefix}/plugins")
if(WIN32)
    # Платформа offscreen на Windows рисует шрифтами FreeType, а он ищет
    # каталог шрифтов рядом с приложением, которого там нет, и пишет в журнал
    # «QFontDatabase: Cannot find font directory …». Указываем системный
    # каталог: предупреждение не попадает в журнал пользователя, а для
    # проверки создания QML шрифты всё равно не важны.
    if(DEFINED ENV{WINDIR})
        file(TO_CMAKE_PATH "$ENV{WINDIR}/Fonts" _pwe_font_dir)
    else()
        set(_pwe_font_dir "C:/Windows/Fonts")
    endif()
    string(APPEND _pwe_smoke_env ";QT_QPA_FONTDIR=${_pwe_font_dir}")
endif()
set_tests_properties(pwe_qml PROPERTIES
    ENVIRONMENT "${_pwe_smoke_env}"
    TIMEOUT 180)
# Расчётные проверки ядра и backend идут секунды-десятки секунд; таймаут
# страхует CI от зависания на медленной машине.
set_tests_properties(${_pwe_core_tests} pwe_backend pwe_backend.pause pwe_backend.cancel
    pwe_backend.nolive pwe_session pwe_zshift PROPERTIES TIMEOUT 900)
# Две тяжёлые группы при ctest -j идут одновременно и делят машину: на
# 4 ядрах / 8 потоках одна группа доходила до 900 с и упиралась в общий лимит
# (замеры: 792 с при спокойном прогоне и таймаут под возросшей нагрузкой).
# Поэтому у них отдельный запас — 30 минут: этого хватает даже на вдвое более
# медленной машине (включая PWE_FULL_TESTS=1), но зависание по-прежнему ловится.
set_tests_properties(pwe_core.terrain_and_marching pwe_core.wide_angle_and_slope
    PROPERTIES TIMEOUT 1800)
# Замер относительной стоимости типового прогона и переключение потоков на ходу
# чувствительны к фоновой нагрузке: эту группу CTest не запускает параллельно
# с другими.
set_tests_properties(pwe_core.threading_and_perf PROPERTIES RUN_SERIAL TRUE)
# CTest с -j запускает группы ядра и backend одновременно. Без ограничения
# каждый процесс создаёт спин-ожидающие потоки OpenMP на все быстрые ядра, и
# тесты конкурируют на барьерах (thread oversubscription) — на них ограничение
# реально ускоряет прогон (pwe_backend 23 → 2 с, pml_and_advice 150 → 63 с).
# Двух потоков достаточно и тяжёлым группам: после облегчения сеток по
# умолчанию они укладываются в десятки секунд, а полный профиль
# PWE_FULL_TESTS=1 с запасом входит в таймаут 1800 с; проверки меряют
# сходимость, а не скорость.
#
# Группа threading_and_perf идёт отдельно (RUN_SERIAL) и без ограничения: она
# сама переключает потоки и меряет относительную производительность.
set(_pwe_parallel_tests ${_pwe_core_tests} pwe_backend pwe_backend.pause pwe_backend.cancel
    pwe_backend.nolive)
list(REMOVE_ITEM _pwe_parallel_tests pwe_core.threading_and_perf)
set_tests_properties(${_pwe_parallel_tests} PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=2;OMP_WAIT_POLICY=PASSIVE")

if(PWE_COPY_LIBOMP)
    foreach(_target apppwe_field pwe_core_test pwe_backend_test pwe_bench)
        add_custom_command(TARGET ${_target} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                "${PWE_LIBOMP_DLL}" "$<TARGET_FILE_DIR:${_target}>")
    endforeach()
endif()

include(GNUInstallDirs)
install(TARGETS apppwe_field
    BUNDLE DESTINATION .
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
