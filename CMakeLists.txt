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
FetchContent_MakeAvailable(glfw glm)

set(SHADERS_HEADER ${CMAKE_BINARY_DIR}/generated/shaders_embedded.h)
file(GLOB SHADERS CONFIGURE_DEPENDS res/shaders/*)
add_custom_command(OUTPUT ${SHADERS_HEADER}
    COMMAND ${CMAKE_COMMAND} -DOUTPUT=${SHADERS_HEADER} -DFOLDER=${CMAKE_SOURCE_DIR}/res/shaders
            -P ${CMAKE_SOURCE_DIR}/cmake/EmbedShaders.cmake
    DEPENDS ${SHADERS} cmake/EmbedShaders.cmake)

set(IMGUI external/imgui)
add_executable(OpenGLGrapher WIN32
    src/main.cpp src/ui.cpp src/settings_window.cpp src/renderer.cpp src/shader.cpp src/gl_debug.cpp src/graph.cpp src/expression.cpp
    src/settings.cpp src/theme.cpp src/mathfield.cpp src/math_view.cpp
    ${SHADERS_HEADER}
    ${IMGUI}/imgui.cpp ${IMGUI}/imgui_draw.cpp ${IMGUI}/imgui_tables.cpp ${IMGUI}/imgui_widgets.cpp
    ${IMGUI}/backends/imgui_impl_glfw.cpp ${IMGUI}/backends/imgui_impl_opengl3.cpp)
target_include_directories(OpenGLGrapher PRIVATE include ${CMAKE_BINARY_DIR}/generated ${IMGUI} ${glfw_SOURCE_DIR}/deps)
target_link_libraries(OpenGLGrapher PRIVATE glfw glm::glm)

add_executable(tests EXCLUDE_FROM_ALL tests/test_expression.cpp src/graph.cpp src/expression.cpp src/settings.cpp src/theme.cpp)
target_link_libraries(tests PRIVATE glm::glm)
target_include_directories(tests PRIVATE include)
add_executable(tests_mathfield EXCLUDE_FROM_ALL tests/test_mathfield.cpp src/mathfield.cpp src/expression.cpp)
target_include_directories(tests_mathfield PRIVATE include)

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
    target_link_libraries(OpenGLGrapher PRIVATE dwmapi)
endif()
