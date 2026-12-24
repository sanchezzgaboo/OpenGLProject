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
| `y < x + 1`, `y <= x + 1` | A region. The border is dashed when it is not part of it |
| `y = x^2 {0 < x < 5}` | Only the part where the condition is true |
| `y = {x < 0: -x, x < 2: 5, 3}` | A function with pieces |
| `a = 2 {0 <= a <= 5}` | A slider with its limits |
| `z = sin(x) + cos(y)` | A surface, in 3D |
| `x^2 + y^2 + z^2 = 9` | Any equation with x, y and z, in 3D |
| `y = sum_(n=1)^N sin(n x)/n` | A sum. `prod_(n=1)^N` is a product |
| `y = int_0^x sin(t^2) dt` | An integral |
| `int x cos(x) dx`, `int_0^t x dx` | Integrals with their formula. The first one has no limits |
| `d/dx sin(x^2)`, `d^2/dx^2 x^5`, `f'(x)` | Derivatives, with their formula |
| `C = rgb(86, 101, 179)` | A color for other lines. Also `hsv`, `okhsv`, `oklab` and `oklch` |
| `r = 1 + cos(theta)`, `r < 2` | Polar coordinates |
| `(cos(t), sin(2t))`, `(1, 2)` | A curve with a parameter, and a point |
| `rho = 2 + cos(3theta)`, `(u, v, u v)` | Surfaces in spherical coordinates and with parameters, in 3D |
| `stem_(n=-9)^9 abs(c(n))` | One value for each n, to see a spectrum |
| `ellipK(k)`, `ellipE(k)`, `ellipPi(n, k)`, `ellipF(phi, k)`, `ellipE(phi, k)` | Elliptic integrals. `k` is the modulus, not `m = k^2` |
| `legendre(n, x)`, `hermite(n, x)`, `laguerre(n, x)`, `chebyshev(n, x)` | Polynomials |
| `besselJ(n, x)`, `besselY(n, x)`, `besselI(n, x)`, `besselK(n, x)` | Bessel functions |
| `erf(x)`, `sinc(x)`, `rect(x)`, `step(x)` | The error function, sin(πx)/(πx), a pulse of width 1 and the unit step |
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

## Limits and pieces

Braces work like in Desmos:

- `{condition}` after an expression hides it where the condition is not true. The condition can use `x`, `y` and other lines, with `<`, `>`, `<=`, `>=` and `=`: `y = x^2 {1 < y < 5}`, `x^2 + y^2 = 9 {y > x}`, `y < x {0 < x < 4}`.
- `{condition: value, condition: value, value}` takes the first value whose condition is true. The last value, without a condition, is for the rest.
- Two conditions that must be true at the same time are written one after the other: `x {x > 0} {x < 5}`.

To change the limits of a slider, click one of the numbers at its ends. The arrows under the play button change how it moves (back and forth, again from the start, only once, or without an end) and its speed. The limits and the step can be formulas, such as `2pi`. They can also be written in the line, as in `a = 2 {0 <= a <= b}`; Desmos does not accept this last form.

## Polar, cylindrical and spherical coordinates, and parameters

The program knows the coordinates by the letters of the line. In 2D it follows the rules of Desmos:

![Polar and parametric curves](docs/polar.png)

| Example | Result |
|---|---|
| `r = 1 + 2cos(3theta)`, `theta = r` | Polar curves |
| `r < 2 + sin(4theta)`, `r^2 = 9cos(2theta)` | Regions and equations in polar coordinates |
| `(3cos(t), 2sin(t))`, `f(t) = (t, t^2)` | Curves with a parameter |
| `(1, 2)`, `p = (a, 2)` | Points. Drag them to change their numbers, or the sliders in them |
| `f(t) = sin(t)`, `F(omega) = 1/(1 + omega^2)` | Functions of any letter are drawn over the horizontal axis. The ones of n, m, k, l and i are not, because they usually count something |

And in 3D:

![Coordinates in 3D](docs/coordinates.png)

| Example | Result |
|---|---|
| `r = 1 + z/3`, `z = r cos(3theta)`, `theta = z` | Cylindrical: distance to the z axis, angle and height |
| `rho = 2 + cos(3theta)` | Spherical: distance to the origin, `theta` around the z axis and `phi` from it |
| `r = 3sin(theta)^2 {0 < phi < pi}` | With `r`, `theta` and `phi` together, `theta` is the angle from the z axis, as in physics |
| `r^2 + z^2 = 9`, `rho = r + 1` | Any equation with these letters |
| `(cos(t), sin(t), t/5)`, `(u, v, u v)`, `(1, 2, 3)` | Curves, surfaces and points |

- The limits of each parameter are under the line, and they can be formulas such as `2pi` or `a`. The gray ones are automatic: one turn or period of the function, `0` to `1` if there is none, and `edge` is the edge of the graph. Conditions also work: `(t, t^2) {-2 < t < 2}`.
- `r = 2` is a circle, but it becomes a slider when another line uses `r`. In the same way, a letter with a value in the list is a number and not a coordinate.
- If the line also has `x` or `y`, as in `y = A sin(omega x + phi)`, these letters are normal numbers.

## Integrals and derivatives

The formula of each integral and derivative appears under its line. Click it to copy it as LaTeX.

![Integrals and derivatives](docs/integrals.png)

- Integrals without limits have `+ C`, and the curve is the one with C = 0.
- With limits, the exact value and the decimal one are shown. The limits can have letters: `int_0^t x dx` is `t^2/2`.
- Many integrals, such as the one of `x^x`, do not have a formula with known functions, and there are others that the program cannot find. Then it says so, and an integral with limits is calculated with numbers.
- Before a formula is shown, its derivative is compared with the function at several points, and a value with limits is compared with the numerical integral. This finds mistakes, but it is not a proof.
- The formulas can also have `erf`, `erfi`, `Si`, `Ci`, `Ei`, Bessel functions and elliptic integrals. They can be turned off in Settings, Numbers.
- The limits can be infinite: write `infty`. If the integral does not have a value, the program does not give one.
- Fourier and Laplace transforms are integrals like the others, and the variable is the letter that is left. With a slider `T`, `F(omega) = int_-infty^infty rect(t/T) e^(-j omega t) dt` gives `2sin(T omega/2)/omega`, and the inverse transform is an integral over `omega`.
- Integrals such as the magnetic field of a ring are written with elliptic integrals, and they can depend on several variables.

### Formula or numbers

A graph needs the value of an integral at thousands of places. For each integral the program looks for a formula and compares it with the numerical integral at 28 places. If they agree, it uses the formula; if there is none, it uses the numbers. For the graphics card it also measures the error of both methods with 7 digits, because some formulas subtract numbers that are almost equal.

`benchmarks/integrals.cpp` compares both ways with 67 integrals of physics and engineering, on the laptop of the section Performance:

| Group | Formula, for each value | Numbers | Times faster |
|---|---|---|---|
| Magnetic fields | 0.4 to 8 µs | 12 to 54 µs | 3 to 28 |
| Electrostatics | 1.6 to 4 µs | 16 to 27 µs | 6 to 13 |
| Mechanics | 0.6 to 2.8 µs | 6 to 19 µs | 4 to 18 |
| Fourier transforms | 0.6 to 3.5 µs | 31 to 1744 µs | 17 to 2250 |
| Inverse transforms | 0.7 to 2.3 µs | 7 to 596 µs | 5 to 695 |
| Two integrals, one inside the other | 0.5 to 30 µs | 290 to 2086 µs | 70 to 580 |

- 65 of the 67 have a formula, and in 7 of them it is only a number. In the other 58 the formula was always faster, usually 16 times.
- To find a formula takes between 0.4 and 48 ms, only once. With so few values the numbers would finish first, so a line uses them while its formula is not ready.
- Both ways agree: the largest difference was 2e-8.
- Without a formula: the integral of Fresnel and the power of a dipole antenna.

To repeat it: `cmake --build build --config Release --target benchmarks`, and then run `benchmarks`.

## Colors and styles

Hold the icon of a line, or right click it, to open its style: color, opacity, width, and solid, dashed or dotted lines. Regions also have the opacity of their fill. The opacity and the width can be the name of a slider.

![Colors and styles](docs/colors.png)

To make a color, write it in the list, for example `C = rgb(86, 101, 179)`. Then it appears in the style of the other lines. The numbers are the same as in Desmos:

| Color | Numbers |
|---|---|
| `rgb(r, g, b)` | From 0 to 255 |
| `hsv(h, s, v)`, `okhsv(h, s, v)` | Hue from 0 to 360, and the others from 0 to 1 |
| `oklab(L, a, b)` | L from 0 to 1, a and b from -0.4 to 0.4 |
| `oklch(L, c, h)` | L from 0 to 1, c from 0 to 0.4, hue from 0 to 360 |

A color can use sliders, and also `x`, `y` and `z`. `C = hsv(40 x, 0.7, 1)` changes along the curve, and `C = okhsv(45 z, 0.7, 0.95)` colors a surface by its height.

To change the order of the lines, drag one by its icon.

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

## Points of interest

The selected curve shows gray points where it crosses the axes and the other curves, and at its maximums and minimums. Put the mouse on one to see its coordinates, and click it to keep them. To select a curve, click it, or click its line in the list. This can be turned off in Settings, 2D graph.

![Points of interest](docs/points.png)

## Long calculations

A sum can have millions of terms, such as `y = sum_(n=1)^500000 sin(n x)/n`. A line that needs a long calculation shows a small wheel instead of its color, and the rest of the program continues as always. Put the mouse on the wheel to see the progress.

## Settings

The button with a gear, or Ctrl and the comma key, opens the settings: themes (One Dark, from the Atom editor, is the first one), all the colors, sizes, lines, grid, numbers, radians or degrees, sliders and mouse. Changes are seen at once and are saved.

![Settings](docs/settings.png)

## Controls

| Action | Result |
|---|---|
| Drag the graph | Move it in 2D, turn it in 3D |
| Mouse wheel | Zoom |
| Shift and drag an axis | Change the scale of only that axis |
| Shift and drag another place | Change both scales |
| Button 1:1 | The same scale in both axes again |
| Click a number at the end of a slider | Change its limits and its step |
| Point at a curve `y = ...` | See its coordinates |
| Click a curve | Select it, to see its points of interest |
| Click a point of interest | Keep its coordinates, or remove them |
| Drag a point of the list | Change its numbers, or its sliders |
| Click the icon of a line | Show or hide it |
| Hold the icon, or right click it | Change its color and style |
| Drag the icon | Move the line to another place of the list |
| Click the arrows under the play button | Change how the slider moves, and its speed |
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

6. Integrals and derivatives are solved with symbols. `algebra.cpp` keeps the expressions simplified, and each different one exists only once in memory, so to compare two of them is to compare two pointers. `symbolic.cpp` first tries the methods of a calculus course (table, fractions, substitution, parts), and then a sum of candidate functions with unknown coefficients.
7. To draw dashes, `dashes.cpp` follows each line to know its length.
8. Curves and surfaces with parameters are points that the processor calculates (`shapes.cpp`). A curve starts with 1024 pieces, and the ones that turn or are long on the screen are divided until the error is less than a fifth of a pixel. A surface has 257 by 257 points.

## Performance

The program avoids work before trying to do it faster:

- **Nothing changes, nothing is calculated.** The finished image is kept, and a frame without changes only copies it.
- **Expressions become a list of operations** (`tape.cpp`). Repeated parts are calculated once, and the list runs on blocks of 256 points with AVX2 instructions, if the processor has them, and on all its cores.
- **Periodic functions are calculated near the origin** (`period.cpp`). The program finds the period of functions such as a Fourier series. All the periods are equal, so the one near 0 is drawn, where the numbers of the graphics card have more digits. Other curves are calculated by the processor, with 16 digits, when the view is far from the origin or very close.
- **Interval arithmetic finds the empty regions** (`regions.cpp`). For an equation such as `x^2 + y^2 = 16`, the screen is divided in tiles, and a tile where the equation cannot be true is not drawn. In 3D the same is done with cubes, and the rays jump over the empty ones.
- **Tables for integrals.** `int_0^x f(t) dt` is one table with 4096 cells and cubic interpolation, instead of a new integral for each pixel. The table is not used if the function changes too fast for it.
- **Elliptic integrals** use the arithmetic-geometric mean and the methods of Carlson, which need a few steps instead of an integral.
- **Long sums run in the background** (`background.cpp`). Sums with more terms than the graphics card can do in one frame are calculated by the processor, with all its cores, in blocks of 256 terms, and a sketch is shown before the final curve. These threads only use the time that nothing else needs. A calculation that nobody needs now, for example because the graph moved, is cancelled.
- **Every other calculation has a limit of work.** If a constant or a coefficient passes it, about 0.02 s, it also continues in the background.
- **Expensive surfaces keep their heights** in a texture, so turning them does not calculate them again.

These are milliseconds for each image of 1500x900, measured on a laptop with a Ryzen 7 3700U and its integrated graphics. A screen of 60 Hz gives 16.7 ms.

| Graph | Before | Now, still | Now, moving |
|---|---|---|---|
| Parabola | 4.5 | 1.0 | 1.5 |
| Six curves | 16.6 | 1.1 | 2.7 |
| Fourier series with 81 terms | 7.5 | 1.0 | 2.4 |
| Circle, as an equation | 2.0 | 1.1 | 1.8 |
| Equation with a sum of 50 terms | 5.4 | 1.0 | 3.5 |
| Surface `z = sin(a x) cos(y)` | 2.1 | 1.1 | 2.6 |
| Surface with an integral | 17.9 | 1.1 | 3.2 |
| Gyroid | 16.3 | 1.2 | 7.3 |

"Before" is the version without these changes, while moving. A simple surface takes a little more while it moves, because its image is also stored.

On the same laptop, `y = sum_(n=1)^500000 sin(n x)/n` takes about 3 s in a window of 1600x880, and its points of interest some seconds more. With 5000000 terms the window always answered in less than 10 ms while the curve was loading.

To measure your computer, run for example `OpenGLGrapher --bench --size 1500x900 "y = x^2"`, with `--3d` before the expressions for the 3D view.

| Path | Content |
|---|---|
| `src/main.cpp` | Window and main loop |
| `src/ui.cpp`, `src/ui_list.cpp` | Buttons, mouse and numbers of the axes, and the list of expressions |
| `src/mathfield.cpp`, `src/math_view.cpp` | Formula editor and its drawing |
| `src/settings_window.cpp`, `src/settings.cpp`, `src/theme.cpp` | Settings window, settings file and colors |
| `src/renderer.cpp` | 2D and 3D drawing |
| `src/graph.cpp` | Meaning of each line, sliders and saved list |
| `src/expression.cpp` | Parser, evaluation and translation to GLSL |
| `src/algebra.cpp`, `src/symbolic.cpp` | Symbolic mathematics: derivatives and integrals |
| `src/shapes.cpp` | Points, curves and surfaces with parameters, and the other coordinates |
| `src/colors.cpp`, `src/dashes.cpp` | Color spaces, and dashed lines |
| `src/tape.cpp`, `src/kernels.cpp` | Fast evaluation of many points, and of intervals |
| `src/regions.cpp` | Tiles and cubes where an equation can be true, and curves far from the origin |
| `src/period.cpp` | Period of a function |
| `src/points.cpp` | Axis crossings, maximums, minimums and intersections |
| `src/background.cpp` | Calculations in other threads |
| `src/shader.cpp`, `src/gl_debug.cpp` | Shader compilation and OpenGL error checking |
| `res/shaders/` | Shaders, included in the program when it is built |
| `tests/` | Tests of the parser, the list and the formula editor |
| `benchmarks/` | Integrals with their formula and with numbers |
| `packaging/` | Windows script, installer and icon |

## Credits

- I learned the basics of OpenGL with the [OpenGL series](https://www.youtube.com/playlist?list=PLlrATfBNZ98foTJPJ_Ev03o2oq3-GGOS2) by The Cherno. The shader files with `#shader` sections, their parser and the `GLCall` error checking follow that series.
- The interface is inspired by [Desmos](https://www.desmos.com). The formula editor follows the behavior of its editor, [MathQuill](https://github.com/desmosinc/mathquill), but has no code from it. This project is not related to Desmos.
- The themes One Dark and One Light use the colors of the [Atom](https://github.com/atom/atom) editor.
- The optimizations follow these works. The code was written for this project:
  - J. Tupper, [Reliable two-dimensional graphing methods for mathematical formulae with two free variables](https://history.siggraph.org/?p=116900), 2001: interval arithmetic to graph equations.
  - M. Keeter, [Massively parallel rendering of complex closed-form implicit surfaces](https://www.mattkeeter.com/research/mpr/keeter_mpr20.pdf), 2020: expressions as a list of operations, and regions that are divided. Here the intervals run on the processor and the list is not shortened for each region.
  - A. Knoll and others, [Fast ray tracing of arbitrary implicit surfaces with interval and affine arithmetic](https://www.sci.utah.edu/~knolla/cgrtia.pdf), 2009: intervals for equations in 3D.
  - B. Carlson, [Numerical computation of real or complex elliptic integrals](https://arxiv.org/pdf/math/9409227), 1995, and the [Digital Library of Mathematical Functions](https://dlmf.nist.gov/19.36), chapter 19.
- The symbolic mathematics follows these works, also with its own code:
  - A. Rich, P. Scheibe and N. Abbasi, [Rule-based integration](https://doi.org/10.21105/joss.01073), 2018: rules in a fixed order. Rubi has thousands of them, and this program only the main groups.
  - M. Bronstein, [Poor Man's Integrator](https://library.wolfram.com/infocenter/Articles/7387/): candidates with unknown coefficients, a short version of the parallel Risch algorithm.
  - S. Iravanian and others, [Symbolic-numeric integration](https://arxiv.org/abs/2201.12468), 2022: how to choose the candidates.
  - B. Zhu and others, [Efficient symbolic computation via hash consing](https://arxiv.org/abs/2509.20534), 2025: each expression only once in memory.
- The conversions of `okhsv` and `oklab` come from B. Ottosson, [Okhsv and Okhsl](https://bottosson.github.io/posts/colorpicker/), with the MIT license.
- Libraries: [Dear ImGui](https://github.com/ocornut/imgui), [GLFW](https://www.glfw.org) with its glad loader, and [GLM](https://github.com/g-truc/glm).

## Known issues

- A curve that repeats several times inside one pixel, such as `y = tan(x)` zoomed far out, is drawn with broken lines.
- The graphics card uses numbers with about 7 digits. Curves `y = f(x)` and `x = f(y)` avoid this problem, but equations such as `x^2 + y^2 = 9` lose precision very far from the origin, so with them the zoom has a limit.
- Inequalities and stems are only drawn in 2D.
- `\sqrt[3]{-8}` is -2, the real root. Desmos gives the complex one in its complex mode, which here is `(-8)^(1/3)`.
- An integral without a formula whose function also depends on x, such as `int_0^x cos(x t^2) dt`, uses between 10 and 200 fixed points in the graphics card, the fewest that give a good result. If 200 are not enough, the processor does it, which is slower.
- Elliptic integrals only accept real numbers.
- An integral to infinity without a formula is calculated with numbers, and a narrow peak far from the origin can be missed.
- A surface with parameters has a fixed number of points, so very small details are not seen when the view is near.
- Points of interest are not searched in polar curves and curves with parameters.
- A point cannot be used in the formula of another line.
- The formula of an integral is not always the shortest one, and it is not shown step by step.
- A formula with letters is the general one, and it can fail for some values. For example, the one of `int_0^pi cos(n t) dt` divides by n, so it is not valid for n = 0. The graphs do not have this problem.
- Dashed lines take longer to draw than solid ones, above all in equations that fill the screen.
- The graphics card calculates sums of up to 500 terms, which can be changed in Settings. The processor does the longer ones, which are slower, and an equation in 3D cannot use them.
- Points of interest are searched once for each pixel, so two that are closer than that can be missed. A curve that changes many times inside a pixel, such as `y = sin(1000x)`, only shows where it crosses the y axis.

## Pending

- [x] Type the function in the interface instead of editing the shader
- [x] Plot several functions, and surfaces in 3D
- [x] Measure the distance to the curve using its slope, to draw continuous lines
- [x] Add numbers to the axes
- [x] Handle window resizing
- [x] Register Dear ImGui as a proper submodule
- [x] Add a CMake build that also works on Windows
- [x] Sums, integrals and complex numbers
- [x] Formulas of integrals and derivatives
- [x] Colors and styles for each line
- [x] Settings and themes
- [x] Formulas drawn while typing
- [x] Limits, pieces and a different scale for each axis
- [x] Mark roots, maximums and intersections
- [x] Long calculations that do not stop the program
- [ ] Test the build on Linux
- [x] Parametric curves and surfaces, and polar, cylindrical and spherical coordinates
- [x] Fourier transforms, Bessel functions and Legendre polynomials
- [ ] Tables of data
- [ ] Save and open different files, and export an image

The first version of the program is in this [video](docs/demo.mp4).
