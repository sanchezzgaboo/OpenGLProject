# OpenGL Graphing Project

A graphing tool in C++ and OpenGL. The goal is a calculator that evaluates functions on the GPU, as a faster alternative to web tools such as Desmos for heavy functions. It currently has a 3D grid with an orbital camera and a 2D mode that plots one function.

![3D and 2D demo](docs/demo.gif)

Full quality video: [docs/demo.mp4](docs/demo.mp4)

## Features

- **3D mode:** grid on the XZ plane, three axes with tick marks and an orbital camera.
- **2D mode:** a fragment shader draws the grid, the axes and the curve for every pixel. The grid spacing adapts to the zoom level in powers of ten.
- **Interface:** Dear ImGui panel to switch modes, move the camera and change the colors.
- **Error checking:** the `GLCall` macro stops the program and prints the file and line of an OpenGL error.

The plotted function is `y = sin(x^2)`. To change it, edit `plot` in `res/shaders/Grid.shader`.

## Controls

| Action | 3D mode | 2D mode |
|---|---|---|
| Left mouse drag | Rotate the camera | Pan |
| Scroll | Change the distance | Zoom |

## Structure

| Path | Content |
|---|---|
| `src/main.cpp` | Window, input, geometry and render loop |
| `src/shader.cpp` | Loads and compiles shader files |
| `src/gl_debug.cpp` | OpenGL error checking |
| `res/shaders/Basic.shader` | Lines with a uniform color (3D) |
| `res/shaders/Grid.shader` | Grid, axes and curve (2D) |

## Build

The makefile is for Linux and needs GLFW 3.4, GLEW, GLM and OpenGL. The repository does not include Dear ImGui, because `external/imgui` was saved as a link without a `.gitmodules` file. Clone it by hand:

```
git clone https://github.com/sanchezzgaboo/OpenGLProject.git
cd OpenGLProject
git clone https://github.com/ocornut/imgui.git external/imgui
git -C external/imgui checkout 60d7fb207eeb46d6363dd4bde10b35991bae0ce7
make
./my_app
```

Run it from the root of the repository, because the shaders are loaded with a relative path.

## Credits

I learned the basics of OpenGL with the [OpenGL series](https://www.youtube.com/playlist?list=PLlrATfBNZ98foTJPJ_Ev03o2oq3-GGOS2) by The Cherno. The shader files with `#shader` sections, their parser and the `GLCall` error checking follow that series.

## Known issues

- The curve breaks into dots where it is steep or when zoomed out, because its thickness is measured only in the vertical direction.
- The window size is fixed at 800x600 in the zoom calculation, and resizing the window is not handled.

## Pending

- [ ] Type the function in the interface instead of editing the shader
- [ ] Plot several functions, and surfaces in 3D
- [ ] Measure the distance to the curve using its slope, to draw continuous lines
- [ ] Add numbers to the axes
- [ ] Handle window resizing
- [ ] Register Dear ImGui as a proper submodule
- [ ] Add a CMake build that also works on Windows
