cmake_minimum_required(VERSION 3.20)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Release or Debug")   # before project(), which chooses Debug in Windows
endif()
project(OpenGLGrapher VERSION 1.0.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# The Windows program carries the C++ library inside, so it needs no other files
set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
if(MSVC)
    add_compile_options(/utf-8 /MP)
    add_compile_options($<$<CONFIG:Release>:/Gw>)          # the linker can leave out the data that nobody uses
    add_compile_definitions(_CRT_SECURE_NO_WARNINGS)
endif()

if(NOT EXISTS ${CMAKE_SOURCE_DIR}/external/imgui/imgui.cpp)
    message(FATAL_ERROR "Dear ImGui is missing. Run: git submodule update --init")
endif()

include(FetchContent)
set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
FetchContent_Declare(glfw GIT_REPOSITORY https://github.com/glfw/glfw.git GIT_TAG 3.4 GIT_SHALLOW TRUE)
FetchContent_Declare(glm GIT_REPOSITORY https://github.com/g-truc/glm.git GIT_TAG 1.0.1 GIT_SHALLOW TRUE)
# Only its headers, so its own build is not used
FetchContent_Declare(eigen GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git GIT_TAG 3.4.0 GIT_SHALLOW TRUE SOURCE_SUBDIR nothing)
FetchContent_MakeAvailable(glfw glm eigen)

set(SHADERS_HEADER ${CMAKE_BINARY_DIR}/generated/shaders_embedded.h)
file(GLOB SHADERS CONFIGURE_DEPENDS res/shaders/*)
add_custom_command(OUTPUT ${SHADERS_HEADER}
    COMMAND ${CMAKE_COMMAND} -DOUTPUT=${SHADERS_HEADER} -DFOLDER=${CMAKE_SOURCE_DIR}/res/shaders
            -P ${CMAKE_SOURCE_DIR}/cmake/EmbedShaders.cmake
    DEPENDS ${SHADERS} cmake/EmbedShaders.cmake)

set(EXAMPLES_HEADER ${CMAKE_BINARY_DIR}/generated/examples_embedded.h)
file(GLOB EXAMPLES CONFIGURE_DEPENDS examples/*/*.graph)
add_custom_command(OUTPUT ${EXAMPLES_HEADER}
    COMMAND ${CMAKE_COMMAND} -DOUTPUT=${EXAMPLES_HEADER} -DFOLDER=${CMAKE_SOURCE_DIR}/examples
            -P ${CMAKE_SOURCE_DIR}/cmake/EmbedExamples.cmake
    DEPENDS ${EXAMPLES} cmake/EmbedExamples.cmake)

# The loops of the calculator, for any processor and for the ones with AVX2
add_library(calculator STATIC src/background.cpp src/bend.cpp src/bending.cpp src/bend_wind.cpp src/expression.cpp src/tape.cpp src/period.cpp src/kernels.cpp src/algebra.cpp src/solve.cpp src/answers.cpp src/facts.cpp src/power_series.cpp src/steps.cpp src/ode.cpp src/limit_many.cpp src/digits.cpp src/units.cpp src/fit.cpp src/region3d.cpp src/symbolic.cpp src/impulses.cpp src/transforms.cpp src/limit.cpp src/sums.cpp src/series.cpp src/colors.cpp src/shapes.cpp src/magnetic.cpp src/magnetic_kernel.cpp src/gas_kernel.cpp src/mechanics.cpp src/simulation.cpp src/antenna.cpp src/mesh.cpp src/fem.cpp src/fem_time.cpp src/waves.cpp src/materials.cpp src/build.cpp src/solid.cpp src/solid_currents.cpp src/solid_results.cpp src/solid_heat.cpp src/solid_time.cpp src/solid_waves.cpp src/yee.cpp src/wire.cpp src/design.cpp src/flow.cpp src/gas.cpp src/gas_heat.cpp src/gas_film.cpp src/gas_room.cpp src/radiation.cpp src/solid_air.cpp src/quantum.cpp src/packet.cpp src/line.cpp src/tooth.cpp src/motor.cpp src/motor_drive.cpp src/matrices.cpp src/matrices_complex.cpp src/vectors.cpp src/optimize.cpp src/intersections.cpp)
target_include_directories(calculator PUBLIC include)
find_package(Threads REQUIRED)
target_link_libraries(calculator PUBLIC Threads::Threads glm::glm)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64")
    add_library(kernels_avx2 OBJECT src/kernels.cpp src/magnetic_kernel.cpp src/gas_kernel.cpp)
    target_compile_definitions(kernels_avx2 PRIVATE KERNELS_AVX2)
    target_include_directories(kernels_avx2 PRIVATE include)
    target_compile_definitions(calculator PUBLIC HAVE_AVX2_KERNELS)
    target_link_libraries(calculator PUBLIC $<TARGET_OBJECTS:kernels_avx2>)
    target_compile_options(kernels_avx2 PRIVATE $<IF:$<CXX_COMPILER_ID:MSVC>,/arch:AVX2,-mavx2;-mfma>)
endif()
set_source_files_properties(src/matrices.cpp src/matrices_complex.cpp src/fem.cpp src/fem_time.cpp src/waves.cpp src/quantum.cpp src/solid_time.cpp src/bend.cpp src/bending.cpp src/bend_wind.cpp src/tooth.cpp src/fit.cpp PROPERTIES INCLUDE_DIRECTORIES ${eigen_SOURCE_DIR} COMPILE_DEFINITIONS EIGEN_MPL2_ONLY)
set_source_files_properties(src/kernels.cpp src/magnetic_kernel.cpp src/gas_kernel.cpp PROPERTIES COMPILE_OPTIONS $<IF:$<CXX_COMPILER_ID:MSVC>,/fp:fast,-O3>)
if(MSVC)
    set_property(SOURCE src/matrices.cpp src/matrices_complex.cpp src/fem.cpp src/fem_time.cpp src/waves.cpp src/quantum.cpp APPEND PROPERTY COMPILE_OPTIONS /bigobj)
endif()

# The list of expressions, without the window. The program and the tests share it, so it is compiled only once
add_library(document STATIC src/graph.cpp src/graph_simulation.cpp src/graph_materials.cpp src/graph_quantum.cpp src/graph_line.cpp src/graph_motor.cpp src/graph_units.cpp
    src/points.cpp src/regions.cpp src/dashes.cpp src/settings.cpp src/theme.cpp src/mathfield.cpp src/help.cpp)
target_link_libraries(document PUBLIC calculator)

# The headers of the C++ library are read once, and not again for each file
target_precompile_headers(calculator PRIVATE include/common.h)
target_precompile_headers(document REUSE_FROM calculator)
set_source_files_properties(src/kernels.cpp src/magnetic_kernel.cpp src/gas_kernel.cpp PROPERTIES SKIP_PRECOMPILE_HEADERS ON)

set(IMGUI external/imgui)
add_executable(OpenGLGrapher WIN32
    src/main.cpp src/files.cpp src/ui.cpp src/ui_files.cpp src/ui_list.cpp src/ui_simulation.cpp src/ui_field.cpp src/ui_cuts.cpp src/ui_table.cpp src/ui_build.cpp src/ui_windows.cpp src/ui_antenna.cpp src/ui_materials.cpp src/ui_design.cpp src/ui_quantum.cpp src/ui_line.cpp src/ui_motor.cpp src/ui_bend.cpp src/ui_gas.cpp src/ui_performance.cpp src/monitor.cpp src/settings_window.cpp src/renderer.cpp src/renderer_gas.cpp src/shader.cpp src/gl_debug.cpp
    src/math_view.cpp
    ${SHADERS_HEADER} ${EXAMPLES_HEADER}
    ${IMGUI}/imgui.cpp ${IMGUI}/imgui_draw.cpp ${IMGUI}/imgui_tables.cpp ${IMGUI}/imgui_widgets.cpp
    ${IMGUI}/backends/imgui_impl_glfw.cpp ${IMGUI}/backends/imgui_impl_opengl3.cpp)
target_include_directories(OpenGLGrapher PRIVATE include ${CMAKE_BINARY_DIR}/generated ${IMGUI} ${glfw_SOURCE_DIR}/deps)
target_link_libraries(OpenGLGrapher PRIVATE document glfw glm::glm)
target_precompile_headers(OpenGLGrapher REUSE_FROM calculator)
set_source_files_properties(${IMGUI}/imgui.cpp ${IMGUI}/imgui_draw.cpp ${IMGUI}/imgui_tables.cpp ${IMGUI}/imgui_widgets.cpp ${IMGUI}/backends/imgui_impl_glfw.cpp ${IMGUI}/backends/imgui_impl_opengl3.cpp src/monitor.cpp src/files.cpp PROPERTIES SKIP_PRECOMPILE_HEADERS ON)
if(WIN32)
    target_link_libraries(OpenGLGrapher PRIVATE pdh psapi)
endif()
target_compile_definitions(OpenGLGrapher PRIVATE GRAPHER_VERSION="${PROJECT_VERSION}")

# Each one is a program that is only built when it is asked for. "checks" builds all the tests
set(TESTS tests=test_expression tests_limits=test_limits tests_solve=test_solve tests_formulas=test_formulas tests_steps=test_steps tests_ode=test_ode tests_digits=test_digits tests_units=test_units tests_fit=test_fit tests_region3d=test_region3d tests_mechanics=test_mechanics tests_vectors=test_vectors tests_magnetic=test_magnetic tests_simulation=test_simulation tests_antenna=test_antenna tests_mesh=test_mesh
    tests_quantum=test_quantum tests_waves=test_waves tests_line=test_line tests_motor=test_motor tests_bend=test_bend tests_fem=test_fem tests_build=test_build tests_solid=test_solid tests_design=test_design tests_flow=test_flow tests_gas=test_gas tests_smoke=test_smoke tests_air=test_air tests_yee=test_yee tests_examples=test_examples tests_mathfield=test_mathfield)
add_custom_target(checks)
foreach(pair ${TESTS})
    string(REPLACE "=" ";" pair ${pair})
    list(GET pair 0 name)
    list(GET pair 1 file)
    add_executable(${name} EXCLUDE_FROM_ALL tests/${file}.cpp)
    add_dependencies(checks ${name})
endforeach()
target_compile_definitions(tests_simulation PRIVATE TEST_DATA="${CMAKE_SOURCE_DIR}/tests/data")
add_executable(benchmarks EXCLUDE_FROM_ALL benchmarks/integrals.cpp)
add_executable(benchmarks_magnetic EXCLUDE_FROM_ALL benchmarks/magnetic.cpp)
add_executable(benchmarks_vectors EXCLUDE_FROM_ALL benchmarks/vectors.cpp)
foreach(name tests tests_limits tests_solve tests_formulas tests_steps tests_ode tests_digits tests_units tests_fit tests_region3d tests_mechanics tests_vectors tests_magnetic tests_simulation tests_antenna tests_mesh tests_quantum tests_waves tests_line tests_motor tests_bend tests_fem tests_build tests_solid tests_design tests_flow tests_gas tests_smoke tests_air tests_yee tests_examples tests_mathfield benchmarks benchmarks_magnetic benchmarks_vectors)
    target_link_libraries(${name} PRIVATE document)
    target_precompile_headers(${name} REUSE_FROM calculator)
endforeach()

if(MSVC)
    target_link_options(OpenGLGrapher PRIVATE /ENTRY:mainCRTStartup)
elseif(WIN32)
    target_link_options(OpenGLGrapher PRIVATE -static)
endif()
if(WIN32)
    target_sources(OpenGLGrapher PRIVATE packaging/app.rc)
    target_link_libraries(OpenGLGrapher PRIVATE dwmapi comdlg32 shell32)
endif()
