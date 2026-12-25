cmake_minimum_required(VERSION 3.20)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Release or Debug")   # before project(), which chooses Debug in Windows
endif()
project(OpenGLGrapher VERSION 1.0.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# The Windows program carries the C++ library inside, so it needs no other files
set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")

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
add_library(calculator STATIC src/background.cpp src/expression.cpp src/tape.cpp src/period.cpp src/kernels.cpp src/algebra.cpp src/symbolic.cpp src/impulses.cpp src/transforms.cpp src/series.cpp src/colors.cpp src/shapes.cpp src/magnetic.cpp src/magnetic_kernel.cpp src/simulation.cpp src/antenna.cpp src/mesh.cpp src/fem.cpp src/fem_time.cpp src/waves.cpp src/materials.cpp src/quantum.cpp src/packet.cpp src/line.cpp src/matrices.cpp src/vectors.cpp src/optimize.cpp src/intersections.cpp)
target_include_directories(calculator PUBLIC include)
find_package(Threads REQUIRED)
target_link_libraries(calculator PUBLIC Threads::Threads glm::glm)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64")
    add_library(kernels_avx2 OBJECT src/kernels.cpp src/magnetic_kernel.cpp)
    target_compile_definitions(kernels_avx2 PRIVATE KERNELS_AVX2)
    target_compile_definitions(calculator PRIVATE HAVE_AVX2_KERNELS)
    target_link_libraries(calculator PUBLIC $<TARGET_OBJECTS:kernels_avx2>)
    target_compile_options(kernels_avx2 PRIVATE $<IF:$<CXX_COMPILER_ID:MSVC>,/arch:AVX2,-mavx2;-mfma>)
endif()
set_source_files_properties(src/matrices.cpp src/fem.cpp src/fem_time.cpp src/waves.cpp src/quantum.cpp PROPERTIES INCLUDE_DIRECTORIES ${eigen_SOURCE_DIR} COMPILE_DEFINITIONS EIGEN_MPL2_ONLY)
set_source_files_properties(src/kernels.cpp src/magnetic_kernel.cpp PROPERTIES COMPILE_OPTIONS $<IF:$<CXX_COMPILER_ID:MSVC>,/fp:fast,-O3>)
if(MSVC)
    target_compile_options(calculator PRIVATE /utf-8)
    set_property(SOURCE src/matrices.cpp src/fem.cpp src/fem_time.cpp src/waves.cpp src/quantum.cpp APPEND PROPERTY COMPILE_OPTIONS /bigobj)
endif()

set(IMGUI external/imgui)
add_executable(OpenGLGrapher WIN32
    src/main.cpp src/files.cpp src/ui.cpp src/ui_files.cpp src/ui_list.cpp src/ui_simulation.cpp src/ui_field.cpp src/ui_antenna.cpp src/ui_materials.cpp src/ui_quantum.cpp src/ui_line.cpp src/ui_performance.cpp src/monitor.cpp src/settings_window.cpp src/renderer.cpp src/dashes.cpp src/regions.cpp src/shader.cpp src/gl_debug.cpp src/graph.cpp src/graph_simulation.cpp src/graph_materials.cpp src/graph_quantum.cpp src/graph_line.cpp src/points.cpp
    src/settings.cpp src/theme.cpp src/mathfield.cpp src/math_view.cpp
    ${SHADERS_HEADER} ${EXAMPLES_HEADER}
    ${IMGUI}/imgui.cpp ${IMGUI}/imgui_draw.cpp ${IMGUI}/imgui_tables.cpp ${IMGUI}/imgui_widgets.cpp
    ${IMGUI}/backends/imgui_impl_glfw.cpp ${IMGUI}/backends/imgui_impl_opengl3.cpp)
target_include_directories(OpenGLGrapher PRIVATE include ${CMAKE_BINARY_DIR}/generated ${IMGUI} ${glfw_SOURCE_DIR}/deps)
target_link_libraries(OpenGLGrapher PRIVATE calculator glfw glm::glm)
if(WIN32)
    target_link_libraries(OpenGLGrapher PRIVATE pdh psapi)
endif()
target_compile_definitions(OpenGLGrapher PRIVATE GRAPHER_VERSION="${PROJECT_VERSION}")

add_executable(tests EXCLUDE_FROM_ALL tests/test_expression.cpp src/dashes.cpp src/graph.cpp src/graph_simulation.cpp src/graph_materials.cpp src/graph_quantum.cpp src/graph_line.cpp src/points.cpp src/regions.cpp src/settings.cpp src/theme.cpp)
target_link_libraries(tests PRIVATE calculator glm::glm)
target_include_directories(tests PRIVATE include)
add_executable(tests_vectors EXCLUDE_FROM_ALL tests/test_vectors.cpp src/graph.cpp src/graph_simulation.cpp src/graph_materials.cpp src/graph_quantum.cpp src/graph_line.cpp src/settings.cpp src/theme.cpp)
target_link_libraries(tests_vectors PRIVATE calculator glm::glm)
target_include_directories(tests_vectors PRIVATE include)
add_executable(tests_magnetic EXCLUDE_FROM_ALL tests/test_magnetic.cpp src/graph.cpp src/graph_simulation.cpp src/graph_materials.cpp src/graph_quantum.cpp src/graph_line.cpp src/settings.cpp src/theme.cpp)
target_link_libraries(tests_magnetic PRIVATE calculator glm::glm)
target_include_directories(tests_magnetic PRIVATE include)
add_executable(tests_simulation EXCLUDE_FROM_ALL tests/test_simulation.cpp src/graph.cpp src/graph_simulation.cpp src/graph_materials.cpp src/graph_quantum.cpp src/graph_line.cpp src/settings.cpp src/theme.cpp)
target_compile_definitions(tests_simulation PRIVATE TEST_DATA="${CMAKE_SOURCE_DIR}/tests/data")
target_link_libraries(tests_simulation PRIVATE calculator glm::glm)
target_include_directories(tests_simulation PRIVATE include)
add_executable(tests_antenna EXCLUDE_FROM_ALL tests/test_antenna.cpp)
target_link_libraries(tests_antenna PRIVATE calculator)
add_executable(tests_mesh EXCLUDE_FROM_ALL tests/test_mesh.cpp)
target_link_libraries(tests_mesh PRIVATE calculator)
add_executable(tests_quantum EXCLUDE_FROM_ALL tests/test_quantum.cpp)
target_link_libraries(tests_quantum PRIVATE calculator glm::glm)
target_include_directories(tests_quantum PRIVATE include)
add_executable(tests_waves EXCLUDE_FROM_ALL tests/test_waves.cpp)
target_link_libraries(tests_waves PRIVATE calculator glm::glm)
target_include_directories(tests_waves PRIVATE include)
add_executable(tests_line EXCLUDE_FROM_ALL tests/test_line.cpp)
target_link_libraries(tests_line PRIVATE calculator glm::glm)
target_include_directories(tests_line PRIVATE include)
add_executable(tests_fem EXCLUDE_FROM_ALL tests/test_fem.cpp)
target_link_libraries(tests_fem PRIVATE calculator)
add_executable(tests_examples EXCLUDE_FROM_ALL tests/test_examples.cpp src/graph.cpp src/graph_simulation.cpp src/graph_materials.cpp src/graph_quantum.cpp src/graph_line.cpp src/settings.cpp src/theme.cpp)
target_link_libraries(tests_examples PRIVATE calculator glm::glm)
target_include_directories(tests_examples PRIVATE include)

add_executable(tests_mathfield EXCLUDE_FROM_ALL tests/test_mathfield.cpp src/mathfield.cpp)
target_link_libraries(tests_mathfield PRIVATE calculator)
target_include_directories(tests_mathfield PRIVATE include)
add_executable(benchmarks EXCLUDE_FROM_ALL benchmarks/integrals.cpp)
target_link_libraries(benchmarks PRIVATE calculator)
add_executable(benchmarks_magnetic EXCLUDE_FROM_ALL benchmarks/magnetic.cpp src/graph.cpp src/graph_simulation.cpp src/graph_materials.cpp src/graph_quantum.cpp src/graph_line.cpp src/settings.cpp src/theme.cpp)
target_link_libraries(benchmarks_magnetic PRIVATE calculator)
add_executable(benchmarks_vectors EXCLUDE_FROM_ALL benchmarks/vectors.cpp)
target_link_libraries(benchmarks_vectors PRIVATE calculator)

if(MSVC)
    add_compile_options(/utf-8)
    target_compile_options(OpenGLGrapher PRIVATE /utf-8 /W3 /MP)
    target_compile_definitions(OpenGLGrapher PRIVATE _CRT_SECURE_NO_WARNINGS)
    target_link_options(OpenGLGrapher PRIVATE /ENTRY:mainCRTStartup)
elseif(WIN32)
    target_link_options(OpenGLGrapher PRIVATE -static)
endif()
if(WIN32)
    target_sources(OpenGLGrapher PRIVATE packaging/app.rc)
    target_link_libraries(OpenGLGrapher PRIVATE dwmapi comdlg32 shell32)
endif()
