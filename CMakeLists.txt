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

set(FONTS_SOURCE ${CMAKE_BINARY_DIR}/generated/fonts_embedded.cpp)
file(GLOB FONTS CONFIGURE_DEPENDS res/fonts/*.otf)
add_custom_command(OUTPUT ${FONTS_SOURCE}
    COMMAND ${CMAKE_COMMAND} -DOUTPUT=${FONTS_SOURCE} -DFOLDER=${CMAKE_SOURCE_DIR}/res/fonts
            -P ${CMAKE_SOURCE_DIR}/cmake/EmbedFonts.cmake
    DEPENDS ${FONTS} cmake/EmbedFonts.cmake)

set(METHODS_SOURCE ${CMAKE_BINARY_DIR}/generated/methods_embedded.cpp)
file(GLOB METHODS CONFIGURE_DEPENDS res/methods/*.txt)
add_custom_command(OUTPUT ${METHODS_SOURCE}
    COMMAND ${CMAKE_COMMAND} -DOUTPUT=${METHODS_SOURCE} -DFOLDER=${CMAKE_SOURCE_DIR}/res/methods
            -P ${CMAKE_SOURCE_DIR}/cmake/EmbedMethods.cmake
    DEPENDS ${METHODS} cmake/EmbedMethods.cmake)

# The code is in layers, one folder for each subject. A folder only uses the ones above it. See docs/ARCHITECTURE.md
#   calculator   base, language, algebra, numeric, drawing and physics: everything that calculates, without a window
#   document     document: the list of expressions and what each line means, and figure: the drawings for a document
#   the program  render and ui, with OpenGL and Dear ImGui
set(SRC ${CMAKE_SOURCE_DIR}/src)
function(sources_of result)
    set(all)
    foreach(folder ${ARGN})
        file(GLOB_RECURSE some CONFIGURE_DEPENDS ${SRC}/${folder}/*.cpp)
        list(APPEND all ${some})
    endforeach()
    set(${result} ${all} PARENT_SCOPE)
endfunction()

sources_of(CALCULATOR base language algebra numeric drawing physics)
add_library(calculator STATIC ${CALCULATOR})
target_include_directories(calculator PUBLIC ${SRC})
find_package(Threads REQUIRED)
target_link_libraries(calculator PUBLIC Threads::Threads glm::glm)

# The loops that do most of the work are compiled twice: for any processor, and for the ones with AVX2
set(KERNELS ${SRC}/language/kernels.cpp ${SRC}/physics/fields/magnetic_kernel.cpp ${SRC}/physics/air/gas_kernel.cpp)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64")
    add_library(kernels_avx2 OBJECT ${KERNELS})
    target_compile_definitions(kernels_avx2 PRIVATE KERNELS_AVX2)
    target_include_directories(kernels_avx2 PRIVATE ${SRC})
    target_compile_definitions(calculator PUBLIC HAVE_AVX2_KERNELS)
    target_link_libraries(calculator PUBLIC $<TARGET_OBJECTS:kernels_avx2>)
    target_compile_options(kernels_avx2 PRIVATE $<IF:$<CXX_COMPILER_ID:MSVC>,/arch:AVX2,-mavx2;-mfma>)
endif()
set_source_files_properties(${KERNELS} PROPERTIES COMPILE_OPTIONS $<IF:$<CXX_COMPILER_ID:MSVC>,/fp:fast,-O3>)

# The files that use Eigen
set(WITH_EIGEN)
foreach(name numeric/matrices numeric/matrices_complex numeric/fit physics/fem/fem physics/fem/fem_time physics/fem/waves physics/fem/bend physics/fem/bending physics/fem/bend_wind
        physics/quantum/quantum physics/solid/solid_time physics/motor/tooth)
    list(APPEND WITH_EIGEN ${SRC}/${name}.cpp)
endforeach()
set_source_files_properties(${WITH_EIGEN} PROPERTIES INCLUDE_DIRECTORIES ${eigen_SOURCE_DIR} COMPILE_DEFINITIONS EIGEN_MPL2_ONLY)
if(MSVC)
    set_property(SOURCE ${WITH_EIGEN} APPEND PROPERTY COMPILE_OPTIONS /bigobj)
endif()

# The program and the tests share the list of expressions, so it is compiled only once
sources_of(DOCUMENT document figure explain)
add_library(document STATIC ${DOCUMENT} ${FONTS_SOURCE} ${METHODS_SOURCE})
set_source_files_properties(${FONTS_SOURCE} ${METHODS_SOURCE} PROPERTIES SKIP_PRECOMPILE_HEADERS ON)
# Only the reader of fonts of Dear ImGui, which does not need its window
set_source_files_properties(${SRC}/figure/letters.cpp PROPERTIES INCLUDE_DIRECTORIES ${CMAKE_SOURCE_DIR}/external/imgui)
target_link_libraries(document PUBLIC calculator)

# The headers of the C++ library are read once, and not again for each file
target_precompile_headers(calculator PRIVATE src/base/common.h)
target_precompile_headers(document REUSE_FROM calculator)
set_source_files_properties(${KERNELS} PROPERTIES SKIP_PRECOMPILE_HEADERS ON)

set(IMGUI external/imgui)
sources_of(WINDOW render ui)
add_executable(OpenGLGrapher WIN32 src/main.cpp ${WINDOW} ${SHADERS_HEADER} ${EXAMPLES_HEADER}
    ${IMGUI}/imgui.cpp ${IMGUI}/imgui_draw.cpp ${IMGUI}/imgui_tables.cpp ${IMGUI}/imgui_widgets.cpp
    ${IMGUI}/backends/imgui_impl_glfw.cpp ${IMGUI}/backends/imgui_impl_opengl3.cpp)
target_include_directories(OpenGLGrapher PRIVATE ${CMAKE_BINARY_DIR}/generated ${IMGUI} ${glfw_SOURCE_DIR}/deps)
target_link_libraries(OpenGLGrapher PRIVATE document glfw glm::glm)
target_precompile_headers(OpenGLGrapher REUSE_FROM calculator)
set_source_files_properties(${IMGUI}/imgui.cpp ${IMGUI}/imgui_draw.cpp ${IMGUI}/imgui_tables.cpp ${IMGUI}/imgui_widgets.cpp ${IMGUI}/backends/imgui_impl_glfw.cpp ${IMGUI}/backends/imgui_impl_opengl3.cpp src/ui/monitor.cpp src/ui/files.cpp PROPERTIES SKIP_PRECOMPILE_HEADERS ON)
if(WIN32)
    target_link_libraries(OpenGLGrapher PRIVATE pdh psapi)
endif()
target_compile_definitions(OpenGLGrapher PRIVATE GRAPHER_VERSION="${PROJECT_VERSION}")

# Each one is a program that is only built when it is asked for. "checks" builds all the tests.
# tests/test_solve.cpp is tests_solve, and only test_expression.cpp has a shorter name, tests
set(TESTS expression limits solve formulas steps ode digits units fit region3d mechanics vectors magnetic simulation antenna mesh quantum waves line
    motor bend fem build solid design flow gas smoke air yee examples mathfield figure explain)
add_custom_target(checks)
foreach(subject ${TESTS})
    set(name tests_${subject})
    if(subject STREQUAL expression)
        set(name tests)
    endif()
    add_executable(${name} EXCLUDE_FROM_ALL tests/test_${subject}.cpp)
    add_dependencies(checks ${name})
    list(APPEND PROGRAMS ${name})
endforeach()
target_compile_definitions(tests_simulation PRIVATE TEST_DATA="${CMAKE_SOURCE_DIR}/tests/data")
add_executable(benchmarks EXCLUDE_FROM_ALL benchmarks/integrals.cpp)
add_executable(benchmarks_magnetic EXCLUDE_FROM_ALL benchmarks/magnetic.cpp)
add_executable(benchmarks_vectors EXCLUDE_FROM_ALL benchmarks/vectors.cpp)
foreach(name ${PROGRAMS} benchmarks benchmarks_magnetic benchmarks_vectors)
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
