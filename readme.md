# OpenGL Grapher

A graphing calculator in C++ and OpenGL, similar to Desmos. You write functions in a list and the graphics card draws them, in 2D or in 3D.

![Demo](docs/grapher.gif)

## Install on Windows

You do not need to know programming or install anything else.

1. Open the [latest release](https://github.com/sanchezzgaboo/OpenGLProject/releases/latest).
2. Under **Assets**, click `OpenGLGrapher-Setup-1.0.0.exe` to download it.
3. Open the downloaded file and follow the wizard.

Windows can show the message "Windows protected your PC", because the installer has no paid signature. The [Windows guide](docs/WINDOWS.md) explains that message, how to uninstall, and what to do if the program does not open.

## What you can write

| Example | Result |
|---|---|
| `y = x^2` | A curve |
| `f(x) = 2x + 1` | A curve, and a function to use in other lines |
| `y = a sin(b x)` | A curve with sliders for `a` and `b` |
| `x^2 + y^2 = 9` | Any equation with x and y |
| `y < x + 1` | A region |
| `z = sin(x) + cos(y)` | A surface, in 3D |
| `x^2 + y^2 + z^2 = 9` | Any equation with x, y and z, in 3D |
| `y = sum_(n=1)^N sin(n x)/n` | A sum. `prod_(n=1)^N` is a product |
| `y = int_0^x sin(t^2) dt` | An integral |
| `stem_(n=-9)^9 abs(c(n))` | One value for each n, to see a spectrum |
| `w = 3 + 4j` | A complex number, with its magnitude and argument |
| `abs(w)`, `arg(w)`, `re(w)`, `im(w)`, `conj(w)` | Parts of a complex number |

## Formulas

Formulas are drawn while you type, like in Desmos:

| Keys | Result |
|---|---|
| `/` | A fraction with what is at the left |
| `^` and `_` | Exponent and subscript. `x2` also writes a subscript |
| `sqrt`, `cbrt`, `nthroot` | Roots |
| `sum`, `prod`, `int`, `stem` | The symbol, with its two limits to fill |
| `pi`, `omega`, `theta`, `tau`... | Greek letters |
| Right or Tab | Leave a fraction, an exponent, a root or a limit |
| Up and Down | Move between the parts, or to another line |

For example, `sum`, `1`, Right, `9`, Right, `1/n` is the sum of 1/n from n = 1 to 9. Copying gives LaTeX, and LaTeX or plain text such as the examples of this page can be pasted.

## Complex numbers

`j` is always the imaginary unit, and complex numbers appear by themselves: `sqrt(-1)` is `j` and `ln(-1)` is `3.14159j`. A curve such as `y = sqrt(x)` is drawn only where it is real. In Settings, `i` can also be the imaginary unit.

The buttons **Functions** and **Examples** show everything that is available. The list is saved when you close the program.

| 2D | 3D |
|---|---|
| ![2D](docs/2d.png) | ![3D](docs/3d.png) |

## Fourier series

These four lines rebuild a function from its coefficients. Change `f`, or move the slider `N` to add terms:

```
f(x) = sign(sin(x))
c(n) = 1/(2pi) int_-pi^pi f(t) e^(-j n t) dt
N = 5
g(x) = sum_(n=-N)^N c(n) e^(j n x)
```

![Fourier series](docs/fourier.png)

- `stem_(n=-9)^9 |c(n)|` draws the magnitudes and `stem_(n=-9)^9 arg(c(n))` the arguments.
- A curve needs real numbers, so the program draws the real part of `g`. This can be changed in Settings, or with `im( )`, `abs( )` and `arg( )`.
- The menu **Examples** has these graphs, and one for any period.

## Settings

The button with a gear, or Ctrl and the comma key, opens the settings: themes (One Dark, from the Atom editor, is the first one), all the colors, sizes, lines, grid, numbers, radians or degrees, sliders and mouse. Changes are seen at once and are saved.

![Settings](docs/settings.png)

## Controls

| Action | Result |
|---|---|
| Drag the graph | Move it in 2D, turn it in 3D |
| Mouse wheel | Zoom |
| Point at a curve `y = ...` | See its coordinates |
| Click the color of a line | Show or hide it |
| Right click the color | Change it |
| Enter | New line |
| Up and Down | Go to another line |
| Backspace on an empty line | Delete it |
| Drag the edge of the list | Change its width |

## Build it yourself

### Windows

Install [Git](https://git-scm.com/downloads), [CMake](https://cmake.org/download) and [Visual Studio Community](https://visualstudio.microsoft.com/downloads) with the option "Desktop development with C++". Then:

```
git clone --recursive https://github.com/sanchezzgaboo/OpenGLProject.git
cd OpenGLProject
packaging\build_windows.bat
```

The script builds the program, runs the tests and leaves `OpenGLGrapher.exe` in the folder `dist`. With [Inno Setup 6](https://jrsoftware.org/isdl.php) it also creates the installer.

### Linux

This version has not been tested on Linux yet. It needs CMake, a C++17 compiler and the packages that [GLFW needs to compile](https://www.glfw.org/docs/3.4/compile_guide.html#compile_deps).

```
git clone --recursive https://github.com/sanchezzgaboo/OpenGLProject.git
cd OpenGLProject
make
./build/OpenGLGrapher
```

`make test` runs the tests. CMake downloads GLFW and GLM.

## How it works

1. `expression.cpp` reads the text and translates it to GLSL, the language of the graphics card.
2. `graph.cpp` decides what each line is: a curve, a slider, a function or a surface.
3. `renderer.cpp` puts the GLSL inside a shader and compiles it. Moving a slider only changes a number, so it does not compile again.
4. In 2D, one shader calculates the curve at four points for each pixel of its axis, and another one draws the line between them. So a sum with many terms is not repeated for every pixel. In 3D, `z = f(x, y)` is a mesh and other equations are found by following a ray from each pixel.
5. Integrals and sums that do not depend on x, such as Fourier coefficients, are calculated once by the processor and sent to the graphics card in a table.

| Path | Content |
|---|---|
| `src/main.cpp` | Window and main loop |
| `src/ui.cpp` | List of expressions, buttons, mouse and numbers of the axes |
| `src/mathfield.cpp`, `src/math_view.cpp` | Formula editor and its drawing |
| `src/settings_window.cpp`, `src/settings.cpp`, `src/theme.cpp` | Settings window, settings file and colors |
| `src/renderer.cpp` | 2D and 3D drawing |
| `src/graph.cpp` | Meaning of each line, sliders and saved list |
| `src/expression.cpp` | Parser, evaluation and translation to GLSL |
| `src/shader.cpp`, `src/gl_debug.cpp` | Shader compilation and OpenGL error checking |
| `res/shaders/` | Shaders, included in the program when it is built |
| `tests/` | Tests of the parser, the list and the formula editor |
| `packaging/` | Windows script, installer and icon |

## Credits

- I learned the basics of OpenGL with the [OpenGL series](https://www.youtube.com/playlist?list=PLlrATfBNZ98foTJPJ_Ev03o2oq3-GGOS2) by The Cherno. The shader files with `#shader` sections, their parser and the `GLCall` error checking follow that series.
- The interface is inspired by [Desmos](https://www.desmos.com). The formula editor follows the behavior of its editor, [MathQuill](https://github.com/desmosinc/mathquill), but has no code from it. This project is not related to Desmos.
- The themes One Dark and One Light use the colors of the [Atom](https://github.com/atom/atom) editor.
- Libraries: [Dear ImGui](https://github.com/ocornut/imgui), [GLFW](https://www.glfw.org) with its glad loader, and [GLM](https://github.com/g-truc/glm).

## Known issues

- A curve that repeats several times inside one pixel, such as `y = tan(x)` zoomed far out, is drawn with broken lines.
- The graphics card uses numbers with about 7 digits, so curves lose precision when zooming in very far from the origin.
- Inequalities and stems are only drawn in 2D.
- `\sqrt[3]{-8}` is -2, the real root. Desmos gives the complex one in its complex mode, which here is `(-8)^(1/3)`.
- An integral with x inside uses 200 fixed points, so it is less exact than the ones without x.
- Each sum has a maximum of 500 terms in a graph, which can be changed in Settings.

## Pending

- [x] Type the function in the interface instead of editing the shader
- [x] Plot several functions, and surfaces in 3D
- [x] Measure the distance to the curve using its slope, to draw continuous lines
- [x] Add numbers to the axes
- [x] Handle window resizing
- [x] Register Dear ImGui as a proper submodule
- [x] Add a CMake build that also works on Windows
- [x] Sums, integrals and complex numbers
- [x] Settings and themes
- [x] Formulas drawn while typing
- [ ] Test the build on Linux
- [ ] Parametric and polar curves
- [ ] Points and tables of data
- [ ] Mark roots, maximums and intersections
- [ ] Save and open different files, and export an image

The first version of the program is in this [video](docs/demo.mp4).
