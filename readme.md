# OpenGL Grapher

A graphing calculator in C++ and OpenGL, similar to Desmos. You write functions in a list and the graphics card draws them, in 2D or in 3D.

![Demo](docs/grapher.gif)

## Install on Windows

You do not need to know programming or install anything else.

1. Open the [latest release](https://github.com/sanchezzgaboo/OpenGLProject/releases/latest).
2. Under **Assets**, click `OpenGLGrapher-Setup-1.0.0.exe` to download it.
3. Open the downloaded file and follow the wizard.

Windows can show the message "Windows protected your PC", because the installer has no paid signature. The [Windows guide](docs/WINDOWS.md) explains that message, how to uninstall, and what to do if the program does not open.

## Documentation

| Page | What it has |
|---|---|
| [Guide](docs/GUIDE.md) | The window, the first graph, the first simulation of each kind, why 2D and 3D are different, how to check a result, and questions |
| [Functions](docs/FUNCTIONS.md) | Everything that can be written, with an example of each one |
| [Options](docs/OPTIONS.md) | Every option of the simulations |
| [Examples](docs/EXAMPLES.md) | What each example shows, and the numbers that you should find in it |
| [Windows](docs/WINDOWS.md) | Install, uninstall, and what to do if it does not open |
| [How the answers are calculated](docs/METHODS.md) | All the methods of the program: their steps, what they cannot do, who invented them, and where that is written |
| [Figures for a document](docs/FIGURES.md) | Any plot as a PDF for LaTeX, with the options that PGFPlots has |
| [Limits and sums](docs/LIMITS.md) | How they are calculated, the tests of convergence, and the papers that were read |
| [Exact answers, units, tables and solids](docs/FORMULAS.md) | Equations and differential equations with their formula, integrals step by step, series, 50 digits, units, curves that fit a table, and solids that are cut open |
| [Things that move](docs/MECHANICS.md) | Movements from their energies: Lagrangians, Hamiltonians, restrictions, and how they are calculated |
| [Stepper motor](docs/MOTOR.md) | A NEMA 17 with its drive: how it moves, which current it needs, what was compared with its maker, and what is only estimated |
| [Solids](docs/SOLIDS.md) | Pieces that bend, vibrate and move with forces, heat, magnets, voltages and wind |
| [Films of smoke](docs/GAS.md), [final state of the air](docs/FLOW.md), [finite elements](docs/FEM.md) | How the simulations work, what they were compared with, and their limits |
| [How the code is organized](docs/ARCHITECTURE.md) | For the ones that want to read it or change it: the folders, what each file does, and where to add something |
| [The long way, and what comes next](#the-long-way-and-what-comes-next) | How the program grew, and a graph of what is missing with what each step needs. The [detailed plans](docs/ROADMAP.md) are in their own page |

The program has the same help inside: leave the mouse over any name or button to see what it does, press F1 to search in all the pages, and press **i** at the right side to see what an example shows and how to check it.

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
| `lim_(x->0) sin(x)/x`, `lim_(x->0^+) 1/x` | Limits, from both sides, from the right or from the left (`0^-`) |
| `sum_(n=1)^infty 1/n^2` | A sum without an end: if it converges, why, and its exact value |
| `solve(x^2 = a, x)`, `dsolve(y'' + y = 0, y(0) = 1, y'(0) = 0)` | All the answers of an equation, and the function that obeys a differential one |
| `steps(int x e^x dx)`, `series(sin(x), x = 0, 7)`, `simplify(...)` | An integral as it is done by hand, the powers around a point, and a shorter formula |
| `assume(a > 0)`, `digits(pi, 50)` | What a letter is, and a number with many digits |
| `a = 5 mm + 2 cm`, `5 inch -> mm` | Numbers with units |
| `fit(T, a x + b)` | The formula that is nearest to the points of a table |
| `y = int_0^x sin(t^2) dt` | An integral |
| `int x cos(x) dx`, `int_0^t x dx` | Integrals with their formula. The first one has no limits |
| `d/dx sin(x^2)`, `d^2/dx^2 x^5`, `f'(x)` | Derivatives, with their formula |
| `F(x,y) = (-y, x)`, `[1, 2; 3, 4]`, `oint_C F * dr` | Vector fields, matrices and integrals over curves, surfaces and regions |
| `C = rgb(86, 101, 179)` | A color for other lines. Also `hsv`, `okhsv`, `oklab` and `oklch` |
| `r = 1 + cos(theta)`, `r < 2` | Polar coordinates |
| `(cos(t), sin(2t))`, `(1, 2)` | A curve with a parameter, and a point |
| `rho = 2 + cos(3theta)`, `(u, v, u v)` | Surfaces in spherical coordinates and with parameters, in 3D |
| `stem_(n=-9)^9 abs(c(n))` | One value for each n, to see a spectrum |
| `ellipK(k)`, `ellipE(k)`, `ellipPi(n, k)`, `ellipF(phi, k)`, `ellipE(phi, k)` | Elliptic integrals. `k` is the modulus, not `m = k^2` |
| `legendre(n, x)`, `hermite(n, x)`, `laguerre(n, x)`, `chebyshev(n, x)` | Polynomials |
| `besselJ(n, x)`, `besselY(n, x)`, `besselI(n, x)`, `besselK(n, x)` | Bessel functions |
| `zeta(s)`, `harmonic(x)`, `polylog(s, x)` | Functions that appear in the values of sums |
| `erf(x)`, `sinc(x)`, `rect(x)`, `step(x)` | The error function, sin(πx)/(πx), a pulse of width 1 and the unit step |
| `w = 3 + 4j` | A complex number, with its magnitude and argument |
| `abs(w)`, `arg(w)`, `re(w)`, `im(w)`, `conj(w)` | Parts of a complex number |

[All the functions and symbols](docs/FUNCTIONS.md), with what each one does.

## Files and examples

![Menu of examples](docs/menu.png)

The bar at the top has the menus **File**, **Edit**, **View**, **Insert**, **Examples** and **Help**, and the buttons to change between 2D, 3D and simulations.

Each graph is a file that ends in `.graph`. It keeps the lines, their colors, the sliders, the view and the options of the simulation. It is plain text, so it can be read and changed with any editor. A file can also be dropped on the window, or given to the program: `OpenGLGrapher "my graph.graph"`. A star after the name means that there are changes to save, and the program asks before losing them.

The examples are files too, in the folder [examples](examples), with one folder for each topic:

| | | | |
|---|---|---|---|
| Antennas | Calculus | Circuits | Complex numbers |
| Dynamical systems | Electric fields | Electromagnetic waves | Fourier |
| Functions | Heat | Induced currents | Laplace |
| Linear algebra | Magnetic materials | Magnetism | Mechanics |
| Optics | Probability | Quantum mechanics | Signals |
| Smoke | Special functions | Surfaces | Transmission lines |
| Vector calculus | Waves | | |

When an example opens, the window **About this graph** says what it shows and what to move. Many of them, and all the ones of **Smoke**, also say how to check them: which number should come out, and with which formula or method it was compared. [Here they are together](docs/EXAMPLES.md). Your own files can have these notes too: **Help**, **Write notes about this graph**. In the file they are the lines that start with `#`.

A new file or folder there appears in the menu the next time that the program starts. **Examples**, **Open their folder** shows where it is. Saving an example asks for another name, so the original does not change.

## The steps of an answer

An answer without its steps does not teach much. Write `solve(cos(x) = x)` and click **Steps** next to the answer, or press **Ctrl + H**. The window **How it works** shows:

- **What was done with your numbers**: here, the slope of the function, and a table with each guess of Newton-Raphson until its digits do not change. For a system, one letter less each time. For a matrix, the elimination row by row. For an integral, each substitution. For equations in time, one step with its slopes.
- **The method**: its idea, its steps for any problem, and what it cannot do.
- **Where it comes from**: who invented it and when, the paper or the book that says it, and the file of the code that does it.

![The steps of cos(x) = x with Newton-Raphson, with its table of guesses](docs/steps.png)

**Copy all as LaTeX** puts the steps in a document. In a simulation, the button **How?** shows the methods that it uses, from the finite elements of a magnet to the grid of Yee of an antenna. All of them, also the ones that have no steps to show, are in [their page](docs/METHODS.md).

The steps are calculated again, slowly, and the tests check that they end in the same answer and that the two sides of each `=` agree.

## Figures for a document

**Ctrl + P** shows the graph as it will be on paper: with the letters of LaTeX, the size of your column, and the colors that can be seen on white. **Copy LaTeX** gives the lines to paste. It is a finished PDF, so LaTeX puts it in the page as quickly as a photo, while PGFPlots draws all its points again each time.

The names with formulas, the limits, logarithmic axes, several graphs with the same time, marks, bars, bars of error, notes with arrows and the legend are in the pages of the window. It can also write SVG, PNG, a PDF whose texts are written by LaTeX, or the code of PGFPlots to change it by hand. The topic **Figures** of the examples has three, and [its page](docs/FIGURES.md) explains all of it.

![Three figures made by the program](docs/figures.png)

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
| Tab in an empty list | Write the gray example that is there |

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
- The formulas can also have `erf`, `erfi`, `erfcx`, `Si`, `Ci`, `Ei`, Bessel functions and elliptic integrals. They can be turned off in Settings, Numbers.
- The inverse hyperbolic functions are `arcsinh`, `arccosh` and `arctanh`, or `asinh`, `acosh` and `atanh`.
- `erfcx(x)` is `e^(x^2) (1 - erf(x))`. As two factors, a computer gives 0 from x = 6, because one is very large and the other one is rounded to 0.
- The limits can be infinite: write `infty`. If the integral does not have a value, the program does not give one.
- The transforms of Fourier and Laplace have [their own functions](#transforms-and-residues), and they can also be written as integrals. The variable is the letter that is left: with a slider `T`, `F(omega) = int_-infty^infty rect(t/T) e^(-j omega t) dt` gives `2sin(T omega/2)/omega`, and the inverse transform is an integral over `omega`.
- Integrals such as the magnetic field of a ring are written with elliptic integrals, and they can depend on several variables.

### The delta of Dirac

![The delta of Dirac](docs/delta.png)

Write `delta(t)`. It is drawn as an arrow, and the height of the arrow is its area.

| Example | Result |
|---|---|
| `y = 2delta(x - 1)` | An arrow of height 2 at x = 1 |
| `int_-infty^infty f(t) delta(t - a) dt` | `f(a)` |
| `int_-1^3 t^2 delta(2t - 1) dt` | 1/8: the value at t = 1/2, divided by the slope 2 |
| `int_-infty^x delta(t - 1) dt`, `d/dx step(x - 1)` | `step(x - 1)`, and back to `delta(x - 1)` |
| `F(omega) = int_-infty^infty cos(3t) e^(-j omega t) dt` | `pi delta(omega - 3) + pi delta(omega + 3)` |
| `y = sum_(n=-5)^5 delta(x - n)` | A row of arrows, as in sampling |
| `delta[n]` | The discrete one: 1 at n = 0, and 0 in the other whole numbers |

- The integral is exact. The delta is taken out before any calculation with numbers, which could not see it.
- A delta at the first limit counts, and one at the last limit does not. So `int_0^infty delta(t) dt` is 1, as in the transform of Laplace.
- `delta[n]` is a normal function, for sums and `stem`: `sum_(k=-9)^9 u(k) delta[n - k]` is `u(n)`.
- If the list has a line `delta = ...`, then `delta` is that number.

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

## Limits and sums

| Example | Result |
|---|---|
| `lim_(x->0) (1 - cos(x))/x^2` | 1/2 |
| `lim_(x->1^-) f(x)`, `lim_(x->1^+) f(x)` | From the left and from the right |
| `lim_(x->0) 1/x` | From the left it goes to -infinity and from the right to infinity, so it has no limit |
| `lim_(h->0) (sin(x+h) - sin(x))/h` | `cos(x)`, as a curve |
| `lim_((x, y)->(0, 0)) x y/(x^2 + y^2)` | It does not exist: along y = 0 it is 0, and along y = x it is 1/2 |
| `simplify(sum_(k=0)^n k binom(n, k))` | `n 2^(n - 1)`, with the method of Zeilberger |
| `sum_(n=1)^infty (-1)^(n+1)/n` | `ln(2)`. It converges by the test of Leibniz |
| `sum_(n=1)^infty 1/n` | infinity: it does not converge, and it says why |
| `sum_(n=0)^infty x^n/n!` | `e^x` |
| `sum_(n=1)^infty sin(n x)/n` | The exact sawtooth |
| `sum_(n=1)^N n^2` | `N (N + 1)(2N + 1)/6` |

[How they are calculated](docs/LIMITS.md): the algorithms of Gruntz and Gosper, the tests of convergence, and what they cannot do. The examples are in Examples, Limits and sums.

## Exact answers, units, tables and solids

`solve(a x^2 + b x + c = 0, x)` writes all the answers with their letters, also for systems and inequalities. `dsolve(L C y'' + R C y' + y = 5, y(0) = 0, y'(0) = 0)` is the formula of a circuit, and the sliders move it. `steps(int x^2 e^(-x) dx)` shows the rule of each line, `series(f, x = 0, 5)` the powers and where they converge, and `digits(f, 50)` as many digits as you want. Every answer is put back in its equation, or its derivative is taken, before it is shown.

Numbers can have units: `P = (12 V)(3 A)` is 36 W, and metres and volts cannot be added. Edit, Add a table of data, or paste the cells of a spreadsheet in an empty line, and then `fit(T, a e^(-b x) + c)` finds the letters with their errors.

In 3D an inequality is a solid, `4 < x^2 + y^2 + z^2 < 9`, with its volume and its centre. Cut open, below its line, shows the inside.

How each one works, what it was compared with, and what it cannot do: [Exact answers, units, tables and solids](docs/FORMULAS.md). The examples are in Exact answers, Data and units, and Solids in space.

## Transforms and residues

![Inverse transforms of Laplace, and the poles of a transform](docs/transforms.png)

| Example | Result |
|---|---|
| `F(s) = laplace(t e^(-2t))` | `1/(s + 2)^2` |
| `f(t) = t^3`, `F(s) = laplace(f)` | The transform of another line |
| `g(t) = invlaplace(F)`, `invlaplace(1/(s^2 + 2s + 5))` | The inverse, multiplied by `step(t)` because it starts at t = 0 |
| `y = invlaplace(1/(s (L C s^2 + R C s + 1)))` | The step response of a circuit, with sliders |
| `F(w) = fourier(sinc(t)^2)`, `f(t) = invfourier(1/(2 + j w))` | A triangle, and `e^(-2t) step(t)` |
| `laplace(f(x), x, p)`, `invlaplace(1/s^2, s, 3)` | With other letters, or the value at one place |
| `residue(cos(z)/(e^z - 1)^2, z = 0)` | -1 |
| `oint_(\|z\| = 2) e^z/z^3 dz` | `pi j` |
| `C = (3cos(t), 2sin(t))`, `oint_C 1/z dz` | An integral of complex variable along any curve |

- `laplace` integrates from 0 to infinity, and `fourier` uses `e^(-j w t)`, with `1/(2pi)` in the inverse.
- Laplace knows delays, pieces, periodic functions such as `|sin(t)|` and `mod(t, 1)`, convolutions `int_0^t f(u) g(t - u) du`, deltas, and functions such as `sin(t)/t`, `besselJ` and `erf`.
- A formula of Laplace is also drawn where its integral does not exist: `laplace(e^(2t))` is `1/(s - 2)`, although the integral needs s > 2.
- The inverse writes `F(s)` as partial fractions, whose coefficients are the residues at its poles. It also knows delays `e^(-a s)`, periodic answers such as the one of `tanh(s/2)/s`, and some roots and logarithms. When a polynomial of degree 3 or more has no simple roots, the formula has decimals.
- An integral around a circle adds the residues that are inside of it. If the circle goes over a pole, it says where.
- Without a formula, the result is calculated with numbers, and the line says it.

`benchmarks_vectors transforms` compares a formula with the numbers:

| | Formula, for each value | Numbers |
|---|---|---|
| Laplace | 7 to 11 µs | 80 to 120 µs |
| Fourier | 17 to 23 µs | 130 to 1700 µs |
| Inverse of Laplace | 6 to 42 µs | 19 to 190 µs |

To find the formula takes 0.1 to 2 ms, only once. The coefficients of a Fourier series without a formula share the points of their function: 500 of them take 22 to 37 ms, and before they took 180 to 240 ms.

## Vectors and matrices

![A vector field and matrices](docs/vectors.png)

| Example | Result |
|---|---|
| `a = (1, 2, 3)`, `2a - b`, `a.x`, `norm(a)`, `unit(a)` | Vectors with two or more numbers |
| `dot(a, b)`, `cross(a, b)` | Dot and cross products. `a * b` is also the dot product |
| `A = [1, 2; 3, 4]` | A matrix. The comma adds a column, `;` adds a row, and the arrows move between the cells |
| `A * B`, `A^-1`, `A^T`, `A'` | Product, inverse, transpose, and conjugate transpose |
| `det(A)`, `trace(A)`, `rank(A)`, `rref(A)`, `solve(A, b)` | Values and linear systems |
| `eigenvalues(A)`, `eigenvectors(A)`, `singular(A)`, `pinv(A)`, `expm(A)` | Decompositions and functions of a matrix |

The numbers can be complex, such as `[1, j; -j, 2]`, and they can have sliders and other letters. Small matrices have an exact result, such as `3/5`. The other ones are calculated with the library [Eigen](https://eigen.tuxfamily.org).

## Several variables

![Theorem of Stokes, and Lagrange multipliers on an intersection](docs/theorems.png)

| Example | Result |
|---|---|
| `F(x,y) = (-y, x)`, `(x, y, z)` | A vector field, in 2D and in 3D |
| `grad(f)`, `div(F)`, `curl(F)`, `laplacian(f)` | With their formula. The symbols `nabla f`, `nabla * F` and `nabla times F` also work |
| `int_C F * dr`, `int_C f ds`, `oint_C F * dn` | Line integrals, with a curve such as `C = (cos(t), sin(t))` |
| `iint_S F * dS`, `iint_S 1 dS` | Flux through a surface, such as `S = (u, v, u v)`, and its area |
| `iint_(x^2 + y^2 < 4) x^2 dA`, `iiint_V f dV` | Integrals in a region, which can have a name: `V = {x^2 + y^2 + z^2 < 4}` |
| `int_0^1 int_0^x x y dy dx` | Integrals with their limits |
| `oiint_V F * dS` | Flux out of a region |
| `lagrange(x y, x^2 + y^2 = 8)` | Maximums and minimums with one or more restrictions, and their multipliers |
| `extrema(x^4 + y^4 - 4x y)` | Maximums, minimums and saddle points |

- In 3D, the curve where two surfaces cross is drawn. This can be turned off in Settings, 3D graph.
- To see only that curve, make them equal: `2x = (x^2 - y^2)/a` is the line where `z = 2x` and `z = (x^2 - y^2)/a` cross, and `f(x, y) = g(x, y)` also works. The button **Line** under it changes to the surface with all the points where both sides are equal. Equations such as `y = x^2` and `x^2 + y^2 = 9` are always surfaces.
- Restrictions can also be inequalities: `lagrange(x^2 + 2y^2, x^2 + y^2 <= 1)`. Then the program searches at the border, at the corners and also inside, where the gradient of the function is zero and `lambda = 0`. With `=`, only the points of the curve count. Without restrictions, use `extrema(f)`.
- The points where the gradients are parallel are only candidates. The program calculates the function at all of them, and also at hundreds of other places that satisfy the restrictions. **Maximum** and **Minimum** are the largest and the smallest value of all, and the ones that are only better than the places near them are a **Local maximum** or a **Local minimum**. For example, `x^3 - 3x` only has local ones. The value is written beside each point of the graph.
- The extremes are of the function, which is not always the height. On the curve where `x^2 + y^2 = 4` and `x + z = 1` cross, `lagrange(z, ...)` gives its highest and its lowest point, but `x + y + z` is the same as `1 + y` there, so its extremes are at the sides.
- The direction of a flux depends on the order of the parameters of the surface. In a closed surface with `oiint` it is always to the outside.

### Formula, numbers or a theorem

For each integral over a curve or a surface, the program also writes the one of the theorem of Green, Gauss or Stokes, or the difference of a potential. It looks for the formula of both, and uses the one that has it or the one with fewer integrals. The result is compared with the numbers of the first integral, because a theorem is not valid if the field has a hole in the region, such as the field of a charge inside of a sphere. The line says which theorem was used.

`benchmarks/vectors.cpp` measures all the ways, on the laptop of the section Performance. "To find it" is only once, and the others are for each value:

| Problem | Way | To find it | Formula | Numbers |
|---|---|---|---|---|
| Work along a helix | Direct | 2.5 ms | 61 µs | 50 µs |
| | Potential | 2 µs | 2 µs | 2 µs |
| Circulation in an ellipse | Direct | 16.3 ms | 63 µs | 69 µs |
| | Green | 0.4 ms | 26 µs | 25 µs |
| Flux of (x³, y³, z³) out of a sphere | Direct | 22.0 ms | 115 µs | 7.7 ms |
| | Gauss | 4.9 ms | 99 µs | 0.36 ms |
| Flux of a field with difficult parts | Direct | none | none | 1.1 ms |
| | Gauss | 0.5 ms | 50 µs | 0.22 ms |
| Flux out of a cylinder | Direct | 3.0 ms | 110 µs | 0.48 ms |
| | Gauss | 5.8 ms | 150 µs | 5.6 ms |
| Flux out of a cube | Direct | 1.5 ms | 94 µs | 0.15 ms |
| | Gauss | 2.1 ms | 121 µs | 0.34 ms |
| Curl through a paraboloid | Direct | 2.4 ms | 95 µs | 0.15 ms |
| | Stokes | 3.6 ms | 79 µs | 0.07 ms |
| Moment of a tetrahedron | Direct | 5.4 ms | 156 µs | 0.52 ms |

- **A potential is the best way when it exists**: about 25 times faster than the line integral, in this helix.
- **Green and Gauss help when the divergence or the curl is simpler than the field**, above all on curved surfaces. With the cubes in the sphere, Gauss is 21 times faster with numbers. In the field with difficult parts it is the only way that has a formula.
- **Gauss is worse on cylinders and cubes.** Their faces are easy integrals of two variables, and the theorem changes them for one of three variables.
- **Stokes** is up to 2 times faster here. To find its formula can take longer than the direct one.
- **A formula is faster than numbers in integrals over surfaces and volumes**, from 1.2 to 67 times in the direct ones. In line integrals both take almost the same. To find it takes some milliseconds, so for only one value the numbers finish first.
- **Derivatives with their formula always win**: 13 to 71 ns for each point, and 53 to 157 ns with differences, which also have an error near 1e-10.
- **Matrices**: for the inverse, simple loops are faster than Eigen up to about 100x100, and Eigen is 2 times faster with 200x200 and 4 times with 400x400. The program always uses Eigen: a small inverse takes 5 to 26 µs, which is not noticed, and the same library gives the eigenvalues and the other decompositions.

To repeat it: `cmake --build build --config Release --target benchmarks_vectors`, and then run `benchmarks_vectors`.

The integrals with numbers use Gauss-Legendre points in all the directions at the same time. Two rules must agree in 11 digits, and if they do not, an adaptive method does it, which is slower. This one was the only method before: the tetrahedron went from 616 ms to 0.5 ms.

## Equations that evolve in time

The button **Simulate** at the top has three parts: differential equations, the magnetic field of wires, and antennas. The equations are written as in a book:

![Equations that evolve in time](docs/simulate.png)

*A rod with a hot end, a double pendulum, the waves of two antennas, and an electromagnetic pulse that finds a glass.*

| Example | Result |
|---|---|
| `x'' = -4x - 0.2x'` | An oscillator. Also `dx/dt = y`, and several equations together |
| `u_t = 0.1 u_xx` | Heat in a rod |
| `u_tt = c^2 u_xx` | A wave in a string |
| `u_t = 0.1 \nabla^2 u` | Heat in 1D, 2D or 3D, with the buttons of **Space**. Also `u_xx + u_yy` |
| `E_t = -H_x/n^2`, `H_t = -E_x`, `n = {x > 0: 2, 1}` | Light that enters a glass. A line can depend on the place |
| `E = x'^2/2 + 2x^2` | Something calculated from the unknowns, such as an energy |
| `v = e^(-0.1 pi^2 t) sin(pi x)` | A formula with x and t, to compare a solution with the exact one |
| `(sin(a), -cos(a))` | A point that moves, with **View: Plane**. **Rods** joins it to the origin. With three parts it is drawn in 3D |

- **Start**: each equation has boxes for its values at t = 0, which can be formulas with the place, such as `sin(pi x)`. If they are empty, an ordinary equation starts at 1 and a partial one with a hill in the middle.
- **Ends**: each one has a fixed **Value**, a fixed **Slope** (0 is an insulated end), or a **Loop**, where the two ends are joined. The values can change with t.
- **Time**: all the solution is calculated at once in another thread, so the time can go forwards and backwards. A slider of the list calculates it again.
- **Colors** in 2D and 3D: one scale for all the time. In 2D the height is also the value, or the value by the number that is written over the scale. In 3D the colors fill a cube, see below.

### A movement from its energies

Write a Lagrangian or a Hamiltonian, and the program finds the equations, what does not change, and the movement.

| Example | Result |
|---|---|
| `L = 1/2 m x'^2 - 1/2 k x^2` | `x'' = -k x/m`, its movement, and its energy |
| `T = ...`, `U = ...`, `L = T - U` | The same in parts, as for a double pendulum |
| `H = p^2/2 - cos(theta)` | With momenta. `p_x` is the one of `x` |
| `Q_x = 2 cos(3t)`, `D = 1/2 b x'^2` | A force from outside, and friction |
| `y = x^2`, `sqrt(x^2 + y^2) = 1` | A wire or a rod. The line shows the force that it needs |
| `L = 1/2 u_t^2 - 1/2 c^2 u_x^2` | Something with a value in each place, such as a string |

The steps come from the same principle as the equations, so the energy does not go away with the time: in the examples it changes about 1e-13. [How it is calculated and compared](docs/MECHANICS.md).

### A NEMA 17 motor and its drive

![A NEMA 17 that turns with its drive](docs/motor.png)

**Simulate**, **Motor** has the motor of a 3D printer with the numbers of its datasheet. It answers how the rotor moves with the current that you give it: the error of each microstep, the shaking, the torque, the heat, and when it loses steps. The drive can be perfect, a chopper with slow, mixed or fast decay, or only a voltage. The currents can be your own functions, `A(u)` and `B(u)`.

The field between the teeth comes from finite elements, and the turns and the magnet are found from the inductance and the holding torque. The torque at each speed was not fitted, and from 2000 to 8000 steps/s it is within 11 % of the one that Trinamic measured. [How it works, how it was compared, and what it says about a drive](docs/MOTOR.md).

### Solids that bend, vibrate and move

![Solids that bend](docs/bending.png)

**Simulate**, **Materials**, **Solids** says how much a piece bends, where it would break, how it vibrates, and how it moves with the time. What pushes it can be forces, its weight, heat, a magnet, a voltage or the wind, and all of them use the same drawing: the field of a coil bends the reeds of a switch, and the wind is calculated again around a leaf that bends.

It is compared with formulas and published results in 90 checks: most of them differ less than 0.5 %. The forces of a fast wind are only within 20 % of the experiments. [How it is calculated, and what it does not do](docs/SOLIDS.md).

### Buck converter: formula, equations and SPICE

![Buck converter](docs/buck.png)

**Examples**, **Circuits** has a buck converter that is solved in two ways at the same time. The wide lines are the formula, which is the inverse Laplace transform of the pulses after the filter, with any load `Z(s)`:

```
Z(s) = R/(1 + R C s)
H(s) = Z(s)/(Z(s) + L s)
v(t) = invlaplace(V H(s) (1 - e^(-D T s))/(s (1 - e^(-T s))))
```

The thin lines are the differential equations, solved step by step. `invlaplace(H(s) laplace(u(t)))` with `u(t) = {mod(t, T) < D T: V, 0}` gives the same formula, and so does the convolution `int_0^x u(q) h(x - q) dq`.

Both are compared with QSPICE, with ideal switches, during the first 5 ms and in 400 places of the wave. These are the largest differences with the formula:

| Converter | Equations, V | QSPICE, V | QSPICE, A | QSPICE, % of the peak voltage |
|---|---|---|---|---|
| 24 V, D = 0.5, 20 kHz, 100 uH, 100 uF, 4 ohm | 0.000004 | 0.0004 | 0.0004 | 0.002 |
| 12 V, D = 0.275, 10 kHz, 220 uH, 47 uF, 1.5 ohm | 0.000001 | 0.0001 | 0.0001 | 0.002 |
| The first one with D = 0.4 and 500 uH in series with the load | 0.000003 | 0.0004 | 0.0004 | 0.002 |
| The first one with 0.15 ohm of losses | 0.000004 | 0.0004 | 0.0004 | 0.002 |
| The first one with a diode as the lower switch | 0.000004 | 5.3 | 4.7 | 26 |

**The last row is a limit of the formula.** It needs two switches that always conduct in one of the two states (a synchronous converter). A diode does not let the current go back, so the start is different, and also the steady state with a small load. **Buck converter with a diode** has it in the equations: with the same diode as in SPICE, the largest difference is 0.0005 V and 0.05 A.

The switches of both models are ideal: there are no losses when they change, dead time, or resistance of the capacitor. `benchmarks/spice/buck.py` repeats the simulations of QSPICE, and `tests_simulation` compares them.

### Inside of a cube

![Heat in a cube](docs/cube.png)

*A hot core that cools at two moments, and two heaters, with a plane and the mesh.*

In 3D the cube is translucent and each place has the color of its value, so the heat can be seen while it spreads. What is near 0 is almost transparent.

- **Cube** shows it, and its slider changes how dense it is.
- **Plane** cuts it, in x, y or z. The place can be the name of a slider. With **Cube** off, only the plane is seen.
- **Colors** are the normal ones, or the ones of heat.

A color inside is the mixture of everything that is behind it, so to compare values use the plane.

### The mesh

**Mesh**, in the options or in the menu **View** (Ctrl + M), shows the points where the program calculates: the grid of a rod, a plate or the faces of a cube, and the segments of the wires in **Magnetic field** and **Antennas**. With few points it is easy to see why a solution is not precise.

How it works: the derivatives in space are central differences of second order, so with twice as many points the error is 4 times smaller. In time there are two methods, and the program chooses:

- **Dormand and Prince**, of order 5, for ordinary equations and waves.
- **Runge, Kutta and Chebyshev**, of order 2, for heat and other things that fade. The simple method for heat, FTCS (forward Euler), is only stable when `dt <= dx^2 / (2k)`, so twice as many points need 4 times more steps. This one makes steps with s evaluations that are about s^2/3 times longer, so it needs far fewer. For a rod with k = 0.1, during 2 seconds:

| Points | Steps of FTCS, at least | Evaluations here |
|---|---|---|
| 101 | 4 000 | 2 273 |
| 201 | 16 000 | 4 356 |
| 401 | 64 000 | 8 545 |

Both change their step to keep the error in time small, and FTCS does not. With only first derivatives, as in the equations of Maxwell, a very small fourth difference is added (Kreiss and Oliger), because central differences alone leave a saw behind each reflection.

The tests compare it with exact solutions: a rod with fixed, insulated and moving ends, a source, a ring, a string, a beam, a plate, a membrane and a cube, the period of a pendulum with elliptic integrals, and the reflection of a pulse in a conductor and in a glass.

The limits are:

- The space is a line, a square or a cube, with the same distance between the points. Other shapes need a mesh, see the [road](docs/ROADMAP.md).
- With more than one dimension, all the sides have the same condition.
- The unknowns are real. The equation of Schrodinger is written as two equations, for its real and its imaginary part, as in the example.
- An equation that is stiff and that also oscillates, or one that needs a system solved in each step (`0 = ...`), is slow or not available.
- In 3D it has 33 points in each direction, up to 81. It shows the idea, but it is not precise.

## Magnetic field of wires

The part **Magnetic field** of **Simulate** is the 3D view, where the curves are wires with a current and the program draws the field around them.

![Magnetic field of wires](docs/magnetic.png)

*Helmholtz coils, the rotating field of a three-phase motor, a toroid and two parallel wires.*

| Example | Result |
|---|---|
| `(3cos(t), 3sin(t), 0)` | A loop. Any curve with a parameter can be a wire |
| `(cos(t), sin(t), t/10) {-30 < t < 30}` | A coil |
| `(1, 0, t) {-infty < t < infty}` | A straight wire without end |
| `(0, 0, 1)` | A point that shows the field in it |

- **Current**: each wire has a box with its current in amperes. It can be a formula with sliders, such as `5cos(a)`. The triangles on the wire show the direction, which is the one of the parameter, and **Reverse** changes it.
- **Wire or Probe**: a probe has no current. It shows the strength of the field along the curve, and if it is closed, the current that goes through it by the law of Ampere.
- **Show**: lines that follow the field, arrows, and a plane with the strength in colors. Point at the plane to read the value. The place of the plane can be a slider.
- **Colors**: when a slider plays or is dragged, the program looks at all its range, and uses one scale for all of it. So the scale does not follow the field, one color is always the same strength, and a field that disappears is seen dark. With coils of many turns this takes about a second, and the colors can change once. Without a slider, the scale changes only when the field changes a lot.
- **Whole field**: the strength in all the space, as a cloud of colors that can be seen through. Its slider changes how much it hides. With the plane too, only what is behind the plane is seen.
- **1 unit**: length of 1 in the graph, in m, cm or mm. **Radius** is the one of the wires, in units of the graph. They are drawn with that radius, and the current is in all the section, so inside of them the field decreases towards the center.

### Straight cuts

A cut is a straight line, and a graph shows the field along it, with the same colors as the scene under the graph.

![A cut of the field of a ring](docs/cuts.png)

*The field of a ring along x, and its formula with elliptic integrals as a dashed line. Also the whole field of two coils.*

- **+ x**, **+ y** and **+ z** add a cut along an axis. With **Draw** you drag it on the plane. Its ends are in its line, and they can have sliders.
- Write a formula in its line to compare: it is the dashed curve, and below is the largest difference. It can have `x`, `y`, `z`, the distance from the start `s`, and `mu_0`. For a ring of radius 3 cm on its axis, `100 mu_0 I 3^2 / (2 (3^2 + z^2)^(3/2))`. The 100 is because 1 unit is 1 cm.
- `|B|`, `Bx`, `By` and `Bz` choose what is measured, and **Log** changes the scale. Several cuts are in the same graph.
- Point at the graph to read the values, and to see the place in the scene.

The cuts are also in **Materials**, in 2D and in 3D.

It uses the law of Biot and Savart, and not finite elements (FEM). For wires in air this is the more exact option: there is no mesh, and the space has no end. The limits are:

- Below each wire are its **resistance** and, when it is closed, its **inductance**. With other closed wires there are also their mutual inductance `M` and their coupling `k`. Point at them to see the heat, the flux and the time L/R. The panel has the metal, its temperature and a frequency. The frequency only changes the resistance and the inductance, because a fast current uses only the skin of the wire. The field is the one of the written currents at one moment, and it does not oscillate. To see it move, write a current such as `5cos(a)` and play the slider `a`.
- There are no magnetic materials. A coil with an iron core is in the part [Materials](#pieces-of-iron-copper-magnets-and-insulators).
- The wires are thin compared with their curves. The section below has the error when they are not.
- The currents are constant, or change slowly. A slider can move them, but there are no induced currents and no waves. The equations of the other part have waves, but not these wires.
- An open wire is not a real circuit. The program shows the field of that piece, and says so.

How it works: each wire is divided in straight segments, with more of them where it turns. The field of each segment has an exact formula, and the points are moved a little outwards to compensate the curvature, so the error falls 16 times with twice as many segments. The lines use the method of Dormand and Prince of order 5. The tests compare it with the formulas of a loop (also outside of its axis, with elliptic integrals), a straight wire, the inside of a wire and a toroid.

### Compared with finite elements

[compare.py](benchmarks/fem/compare.py) calculates the same wires with [FEMM 4.2](https://www.femm.info) (2D and around an axis) and [NGSolve](https://ngsolve.org) (3D). Where there is an exact result, with the current uniform in all the section, both are compared with it. The table has the largest error of some points, out of the wires and inside of them.

| Case | This program, outside | FEM, outside | This program, inside | FEM, inside | Time of FEM |
|---|---|---|---|---|---|
| Loop, wire of 1/30 of its radius | 0.05% | 1.1% | 1.1% | 0.3% | 3 s |
| Loop, wire of 1/6 of its radius | 2.7% | 1.3% | 8.6% | 1.9% | 3 s |
| Helmholtz coils | 0.33% | 0.96% | | | 3 s |
| Coil of 10 turns | 0.12% | 0.97% | | | 8 s |
| Two parallel wires | 0.000% | 0.38% | 0.000% | 2.1% | 20 s |
| Three phases | 0.000% | 1.5% | 0.000% | 2.0% | 32 s |
| Two linked rings, wire of 3/20 of their radius (NGSolve) | 1.1% | 2.3% | 10% | 0.5% | 31 s |

A coil with straight sides and round corners has no exact result here. This program and NGSolve differ in 2.4% or less.

- With thin wires this program is nearer to the exact result, in 1 to 4 ms to divide the wires and up to 16 microseconds for each point.
- With thick wires that turn a lot, finite elements are better, mostly inside of the wire. There the field is small near the center, so the same error is a larger part of it.
- The errors of FEM are the ones of these meshes. A finer mesh has less error and needs more time.
- The times of FEM include making the mesh, and in FEMM also opening its window.

This comparison found an error that is now corrected: inside of a curved wire the field depended on how the wire was divided, and it could be twice the correct one.

On the laptop of the section Performance, the first picture of a loop takes 23 ms, with all the points of the plane, and its lines are ready at 28 ms. A coil of 19 turns, with 4112 segments, takes 57 ms for the first picture and 0.9 s with all its lines.

## Antennas made of wires

In the part **Antennas** of **Simulate** the curves are wires that radiate. A line `(0, 0, t) {-2.4 <= t <= 2.4}` is a dipole: 4.8 m of wire with a source in its middle.

![Antennas made of wires](docs/antennas.png)

*A Yagi, two dipoles with a phase, a helix for 2.45 GHz, and a monopole over a ground.*

- **Each wire** has a source or not. One without it still carries current, because of the others, as the reflector of a Yagi. The voltage can be complex, such as `e^(-j a)` with a slider `a`, and the source can be at any place, from 0 (the start of the wire) to 1. Wires that touch are joined.
- **Results**: the impedance of each source, the current along each wire, the gain and its direction, the standing wave ratio (SWR) with a line of 50 ohm, and the efficiency when the wires are of copper. The curve of the panel has the SWR or the impedance against the frequency.
- **Drawing**: the gain in all the directions, the strength of the electric field in a plane, or the wave while it moves away. A point such as `(10, 0, 0)` gives the field there.
- **Ground**: a perfect one at z = 0.

It uses the method of moments with triangular currents, and the integral over each pair of pieces is the same one that gives the inductance. The tests compare it with books and with itself:

| | Here | Expected |
|---|---|---|
| Dipole of half a wave, with a radius that tends to 0 | 72.9 ohm | 73.1 ohm |
| Mutual impedance of two of them at half a wave | -12.6 - j29.9 ohm | -12.5 - j29.9 ohm |
| Gain of a short dipole and of a small loop | 1.50 | 1.5 |
| Power that is radiated or lost, over the one that enters | 0.99 to 1.01 | 1 |

A real dipole does not have 73 + j42.5 ohm. That is the limit without thickness: with a radius of 1/10000 of the wave the program gives 80 + j43 ohm. That is also why real dipoles are a little shorter than half a wave.

Limits:

- The wires must be much thinner than the wave and than their length. The program tells it when they are not.
- There are no dielectrics, metal plates or real grounds, so a patch antenna is not possible.
- The impedance has an error of about 1 to 3 % because of the number of pieces. An antenna can have up to 800, which are some 13 to 20 waves of wire.
- It has not been compared with NEC, the usual program for this.

## Pieces of iron, copper, magnets and insulators

The part **Materials** of **Simulate** has four steps, and you can go back to any of them:

1. **Build**: put cores, coils, magnets, blocks and cylinders, and write their sizes. Nothing is calculated.
2. **Mesh**: how the parts and the air are divided in small pieces. Each one has a simple formula for the field.
3. **Field**: the field that satisfies the equations in all the pieces at the same time, and its results.
4. **Circuit**, in 3D: the circuit of a transformer or an inductor, [see below](#the-circuit-of-a-transformer-or-an-inductor).

![Build, mesh and field](docs/build.png)

*A transformer that is built with a core and two coils: the parts, their mesh, the field in 2D, and the same parts in 3D.*

### Build a core and a coil

- **Core** is a frame of iron with its width, height, leg and depth, and an air gap. It can have one window, two (E), be open (U), or be a pot.
- **Coil** has its turns, and goes to the first free leg of the core. **Fit to core** does it again when the core changes. It can also be round, or go around a ring. A dot is a wire whose current comes to you, and a cross one that goes away.
- **Magnet**, **Block** and **Cylinder** are the other parts. The button with the name of the material changes it.
- **Gauge** is the wire of a coil: `AWG 24`, or the diameter of its metal in mm. `foil 0.2` is a sheet of that thickness in each turn. Then the thickness of the coil is calculated from its layers, with their enamel, and there is a message if it does not fit in the core. **strands** is for Litz wire, and **over the last coil by** puts a coil around the one before it.
- **Size...** has the sizes of some cores that can be bought.
- **Ready-made** has transformers and inductors, with and without the gauge of their wires, a solenoid with a plunger, and a toroid.
- In the 2D cut, drag a part to move it, with the coils that it has, and drag its points to change its sizes. All the sizes can have sliders.

**2D cut** and **3D** are the same parts. The cut supposes that the drawing is the same along all the depth, and it has all the studies below. In 3D the parts have their real depth, so there is also the field that leaves at the front and at the back.

### In 3D

![Devices in 3D](docs/solids.png)

*An inductor with a gap, a solenoid that pulls a bar, a toroid with its whole field, and a transformer.*

- It gives the inductance, the resistance and the voltage of each coil, the coupling, the efficiency, the energy, the losses of the core, and the force on each part.
- **Cut open** removes the parts in front of the plane, and **Field** paints the iron with the field that it has inside.
- The iron saturates, and with a **Frequency** there are induced currents in the solid metals, see below. The regions with inequalities are not in 3D.
- It is an approximation with bricks, and round parts have steps. In the tests the field of coils, magnets and gaps has errors of up to 3 %, a deep closed core differs up to 8 % from the 2D elements, and the force has an error of about 12 %. The panel says how much the energy changed with the last bricks. With **Fine** it is slower and better. [How it works](docs/FEM.md#in-3d).

### The circuit of a transformer or an inductor

![Circuit of a transformer and of an inductor](docs/circuit.png)

*A transformer of 120 V and 60 Hz, and an inductor of 100 kHz, from their core, their turns and their wires.*

Draw the core and one or two coils, write their turns and their gauge, and choose **4 Circuit**. The coils of a transformer need a number of **Winding**, the first one a source **V**, and the second one can have a load **R**.

- **Transformer**: the resistance of each coil, the leakage of each one, the inductance and the resistance of the core, and the ideal transformer. Also the voltage with and without the load, the regulation, the losses and the efficiency.
- **Inductor**: its resistance, its inductance, the losses of the core, and the inductance that is left over a constant current. The point is where it has lost 10 %, which is how the makers of cores give the saturation.
- With **Square**, the voltage is the one of a converter, on for a part of each half turn, the losses of the core are the ones of a triangle (iGSE), and the ones of the wires have all the frequencies of the current.
- **Contact** of a core is the very thin gap that is left between its two halves. With 0.02 mm, a core of ferrite without a gap has only half of its inductance.
- **Capacitance** between the layers of each coil and from one coil to the other, and the frequency where they resonate, for coils with a gauge. It is a formula, compared with finite elements and not with a real coil.
- **Copy for SPICE** has the same circuit as a text, to paste it in another simulator.
- The resistance includes the skin effect, and the currents that the field of all the turns makes inside of each wire. The panel says how many times larger it is than with a constant current.
- All the voltages and currents are the largest ones of each turn, not the effective ones: 170 V is 120 V of a wall.

How it was checked. [More, and how it works](docs/FEM.md#the-circuit-of-a-transformer):

| | Compared with | Difference |
|---|---|---|
| Inductance of three E cores with a gap | NGSolve | 2 to 3 % |
| The same | data sheets of TDK. Another maker gives 7 % more than TDK for the same core | 2 to 12 % more |
| Current where a core saturates | data sheet of TDK, at 100 degrees | 3 % |
| Resistance of 36 wires up to 300 kHz | FEMM, with each wire drawn | 1 to 5 % |
| Resistance of coils of foil, with a sine and with a square current | formula of Dowell | 2 to 9 % |
| Leakage of two coils | NGSolve | 2 % |
| Currents, voltages and losses with a load | the complete field in 3D with its load | 0.2 % |

It is not a measured transformer. What it does not have: the capacitance to the core, the hysteresis, more than two coils, and what a foil loses next to a gap. The losses of the core come from a formula for a sine, and these formulas can easily be wrong by 30 %.

### Induced currents and heat in 3D

![Induced currents and heat in 3D](docs/currents3d.png)

*A plate with a hole under a coil, a ring that jumps, a pipe that is heated by induction, and a heat sink.*

- With a **Frequency**, currents are induced in the blocks, cylinders and cores of solid metal. **Currents** draws their density and their lines, and **Moving** shows them during a turn. Each part has its watts and its force, and the coil has the resistance and the inductance that it gets because of them. Sheets and ferrites do not have them, only their losses.
- The study **Heat** has the temperature when it does not change any more. The heat comes from the wires, the induced currents, the losses of the core, and the watts that are written in a part. The air cools the surfaces, and a part can also have a fixed temperature. The metals have more resistance when they are hot.
- Metals that touch are one conductor, also for the heat. To separate them, leave a space.
- All this is for one frequency, or for constant currents. What follows is for all the other cases.
- With **Normal** it shows a first result in some seconds, and the last one can need 10 to 20 seconds. If the currents go in a layer that is thinner than the bricks of a round part, it says so.

Compared with other results, with **Normal** or fewer bricks:

| | Compared with | Difference |
|---|---|---|
| [TEAM problem 7](https://www.compumag.org/wp/team/), field over the plate at 50 and 200 Hz | measurements | 5 %, 10 % |
| The same, currents at the side of the coil | measurements | 19 %, 17 % |
| Currents through a thick round plate, with their phase | the 2D elements | 2 % |
| Heat in a disc and in rings | the 2D elements | 4 to 7 % |
| Force on them | the 2D elements | 6 to 9 % |
| Fin, wall, and rod with heat | formulas | up to 2.5 % |

[How it works, and what the comparison with TEAM 7 means](docs/FEM.md#induced-currents-in-3d).

### Parts in 3D while something changes

![Parts in 3D with time](docs/time3d.png)

*A coil that is connected over a plate, at two moments, the coil of a converter, and a heat sink that warms up.*

With **In time**, everything starts at t = 0 and there is a bar to play it. A graph has the currents, the voltages, the energy, the forces or the temperatures. The colors have the same scale at all the moments.

- **Magnetic**: the sources are connected at t = 0. The metals go against the change, the iron saturates at each moment, and the coils can be in a circuit with a resistance and a capacitor. The current, the voltage and the resistance can be formulas with t, such as `{mod(t,T)<D*T:8,-4}`.
- **Heat**: each part starts at the temperature of the air, or at the one of **Starts at**. The coils and the induced currents heat the parts, and the metals have more resistance when they are hot.
- With **Normal** the examples need 10 to 20 seconds, and more with iron that is very saturated. What is ready can already be seen. If a current only goes near the surface of a round part, use **Fine**.

| | Compared with | Largest difference |
|---|---|---|
| Alternating current, after some turns: watts, force | the result of its frequency | 0.3 % |
| Coil with a capacitor: current | formula | 1.1 % |
| Coil that is connected near a ring of copper: current | the elements in 2D | 1.4 % |
| The same, watts and force of the ring | the elements in 2D | 9 %, 10 % |
| Coil with iron that saturates: current, energy | the elements in 2D | 4 %, 3.4 % |
| Energy of the source, against heat and field | the same result | 0.03 to 0.3 % |
| Cylinder that cools, bar that is heated from its ends | formulas | 0.7 %, 1.2 % |

The difference in the ring is of the size of the bricks: a round part is made of steps.

### Waves in 3D

With **3D** and the study **Waves** the same parts are antennas, or things in the way of a wave:

- **A source** is a block or a cylinder with a current **I**, such as the piece between the two rods of a dipole, or a coil. Without one, a flat wave arrives with the direction and the strength that you write.
- **Metals** reflect, and the insulators make the wave slower. All of them can be together, so an antenna can have a plate behind it or a block of glass in front of it.
- **Moving** shows the field at each moment, and without it the largest one of each turn. The plane, the lines, the arrows, the whole field and the straight cuts are the ones of the magnetic field, with the electric field in V/m.
- **Results**: the impedance of each source, the power, the directivity and its direction. When a wave arrives: the power that is scattered and absorbed, and the radar cross section.

It is the method of Yee (FDTD): a grid of cubes where the fields change each other in small steps of time, until each turn is equal to the one before. A layer around absorbs what arrives to it. [How it works](docs/FEM.md#waves-in-3d).

Compared with exact results, in [test_yee.cpp](tests/test_yee.cpp):

| Case | Program | Exact | Error |
|---|---|---|---|
| Short wire with a uniform current, power | 15.71 W | 15.78 W | 0.5 % |
| Loop of 8 cm at 1 GHz, resistance | 85.1 ohm | 84.6 ohm | 0.6 % |
| Metal ball, 20 cubes in its radius, scattering (Mie) | 6.94 m2 | 6.77 m2 | 2.5 % |
| Glass ball, 20 cubes in its radius, scattering (Mie) | 2.55 m2 | 2.50 m2 | 2.0 % |
| Dipole of 14.2 cm at 1 GHz, against the tab **Antennas** | 83 + j30 ohm | 78 + j9 ohm | 6 % of the resistance |

What it does not have: the thickness of a wire that is thinner than a cube only counts a little, so the reactance of a thin antenna is only approximate, and for wires the tab **Antennas** is better and faster. Surfaces go to the nearest cube. The metals are perfect, without heat. Parts that are much smaller than the wave need many steps. With the detail **Normal** it takes from some seconds to half a minute, and a quick result is seen before.

### Regions

Any other shape can be an inequality, only in 2D. Each region is a piece of something. `1 < x < 3 {0 < y < 2}` is a rectangle, `x^2 + y^2 < 4` a circle, and any other inequality is good if it has an end. When two pieces are in the same place, the last one of the list wins, so a hole is a piece of air over another one.

![Pieces of materials](docs/materials.png)

*A core with a gap, a motor with two magnets, a track of a circuit board, and the current of a wire at 50 kHz.*

- **Magnetic**: currents, magnets, iron that saturates and superconductors. With a frequency there are also induced currents: skin effect, shields, induction heating. It gives the energy, the inductance, the losses, and the force and torque of each piece.
- **Electric**: voltages, charges and insulators. It gives the capacitance, the charge and the force, and for a cable or a track its impedance as a line.
- **Heat**: watts, or the losses of the currents of the magnetic study, with air that cools. The copper has more resistance when it is hot.
- **Shape**: *long*, the same drawing along all the depth, or *round*, a drawing that turns around the y axis.
- A point such as `(2.5, 0)` gives the field there, and all the numbers can have sliders.

It uses finite elements with curved triangles, that become smaller where the error is large, and the space outside has no end: there is no box around the drawing. [How it works and its tests](docs/FEM.md).

The tests compare it with exact formulas, and with [another program](benchmarks/fem/blocks.py) where there is no formula:

| | Compared with | Difference allowed |
|---|---|---|
| Inductance and capacitance of a coaxial cable | formula | 0.01% |
| Force between two wires | formula | 0.1% |
| Cylinder and sphere of iron in a uniform field, also saturated | formula | 0.2% |
| Resistance of a wire up to 100 kHz | Bessel functions | 0.2% |
| Wire that gets hot, with insulation | formula | 0.1% |
| Core with a gap | magnetic circuit, which is not exact | 2% |
| Closed core that saturates, flux | the other program | 0.2% |
| Force of a magnet on steel | the other program | 1% |

### Coils in a circuit

Instead of a current, a piece of wire can be a **Winding**: press the button *Current* of its line. Then the input is a voltage, a load or a capacitor, and the program calculates the currents.

- The pieces with the same number are one coil, in series. The number with a minus sign is the side where the wires come back: 1 and -1.
- **V** is a source, and **R** and **C** are in series with it. Without a source, R is the load. Without R the coil is open, and it only has a voltage.
- The results are the current and the voltage of each coil, the inductances, the coupling, the leakage and the efficiency.
- With *Current*, each one can have its own phase. Three of them with 0, 120 and 240 degrees make a field that turns.

![Coils in a circuit](docs/windings.png)

*A transformer with a load, a wireless charger with a capacitor in each coil, and the field of three phases. All of them are in Examples.*

The voltages and currents are the largest ones of each turn, so 120 V of a wall are 170 V here. With a frequency the iron does not saturate in the calculation, and the program tells it when it would. For that, use **In time**.

The losses of the core are estimated from the largest field with the formula of Steinmetz, only at one frequency and only for sheets of steel and ferrite. They are added to the losses of the copper in the efficiency.

The tests compare a cable that has a source with its formula (inductance 0.01%, current 0.1%), and check the resonance, the law of Faraday and that the power of the source is the one of the loads and the losses (0.1%).

### In time

The button **In time** follows the magnetic field or the heat from the start, with an animation and a graph of the currents, voltages, energy, force or temperature.

![Fields and heat in time](docs/time.png)

*A transformer when it is connected, with its first peaks of current, and the current that enters in a bar from its surface.*

- The iron saturates at each moment, and the metals have induced currents.
- The current of a piece, and the V and R of a coil, can be formulas with `t`, such as `170 sin(2 pi 60 t)` or a square wave.
- The heat has a temperature for the start, and each material its heat capacity.
- The steps are of second order, and all of them have the same length. More steps give a better result and need more time. A case with iron that saturates can need 10 to 20 seconds, and it shows what it already has.

There is no hysteresis and no magnetism that remains, so the first peak of a real transformer can be larger.

### Waves

The study **Waves** has light or radio waves of one frequency, with their reflections. A flat wave arrives from any direction, or a piece with a current sends it. Metals reflect all of it, and glass, water or your own values let it pass.

![Electromagnetic waves](docs/waves.png)

*Two slits, a lens, a parabolic reflector, and a strip of glass that guides the wave.*

- The electric field can be along z or in the plane.
- **Pattern** is the power that goes away in each direction, and the panel has the power that is scattered and absorbed.
- The circle where the triangles end lets all the waves go, without layers that absorb, so it can be near the pieces.
- The field around cylinders of metal and glass, with and without losses, differs 1.5% or less from the exact series, and the power 0.5% or less. The power that enters is the one that goes away or is absorbed, with a difference under 0.3%.
- The pieces can have a size of about 20 waves. There are no pulses: for them, use the equations in time.

### Smoke, air and heat

![Smoke](docs/smoke.png)

*A cylinder in a smoke tunnel, a wing that stalls, an explosion next to a wall and white smoke around a ball in 3D.*

The study **Smoke** is for everything that air does: wind, fans, ventilation, flames, explosions and shock waves, the heat that it takes from the parts, and its force on them. It uses the equations of Navier and Stokes. **Result** chooses what is calculated:

| Result | What it gives | Equations |
|---|---|---|
| **Film** | Each moment, with its whirls and its smoke, and how the parts become warm. It is calculated once, saved, and played. In 2D and 3D | Complete, for a gas that can be compressed. Sound and shock waves are in it |
| **Final state** | How the air and the temperatures end, after a very long time. Only in 3D | For air that is much slower than sound, with a formula for the small whirls |
| **Hours** | How it becomes hot or cold in minutes or hours, that are too long for a film. Only in 3D | The same ones, with time |

The parts are the same for the three, so a design can be seen as a film and then have its final numbers. The film is inspired by the simulations of [Sebastian Lague](https://github.com/SebLague/Smoke-Simulation), but it is not in real time.

- Press **Calculate** for a film. The panel says before how long it takes, from half a minute to some hours. A bar shows the progress, the time that is left and if the calculation is stable.
- **Pause**, **Stop** and **Continue** work at any moment, also after the program is closed, and the film is the same one bit by bit. If a value becomes impossible, it goes back to the last good picture and tries with shorter steps.
- The film can be seen as smoke, heat, speed, whirls, pressure or shocks.
- A part with **Heat** has its watts, and its temperature is calculated in the solid and in the air at the same time, with conduction and radiation. The panel has the temperature of each part and a graph of all of them.
- The air needs seconds and a solid needs minutes, so in a film **the solids change many times faster than the real ones**. The panel says how many, and you can write another number. How they end is almost the same: the cooler of the examples ends at 76 °C in its film, still rising, and at 79 °C as a final state, that is calculated with another method.

![Heat](docs/heat.png)

*Films with the temperature of the air and the solids: three chips in a wind, a house with a heater, a bar of steel over a flame, and a cooler with a fan in 3D.*

![Air](docs/air.png)

*Final states: the same heat sink of 65 W without a fan and with one, a house of two rooms with the wind across it, and a dart that is 8 degrees crooked.*

The examples are in the topic **Smoke**. Some of them:

- **Chips that heat each other**, as a film. The three have the same watts and the last one is the hottest, because the air arrives already warm.
- **Iron over a flame** and **Warm air of a heater**, as films: how the heat goes from the air to a solid, and how warm air moves through a house.
- **Processor cooler**, with and without a fan. The fins are the same, and with the fan the processor is 39 degrees over the room and not 101. Painted black it is colder, because hot parts also radiate.
- **Fan that has to push between fins**. A real fan gives less air when it has to push. Write the pressure that stops it, from the data of its maker.
- **House** with the wind across it, with a heater, with insulated walls, and at night. Its walls are a **Room**, a window is a **Block** of air through a wall, and you can hide it to close it. Write your own sizes to have your house.
- **How fresh the air of a house is**. The colors are how long ago the air of each place entered.
- **Room heated by the sun**, through a window of glass.
- **Dart** with and without its flights. The panel says where the force of the air is, and if it straightens the dart.
- **Cylinder in a smoke tunnel**, **Wing that stalls**, **Explosion next to a wall** and **Shock wave of a capsule**, as films.

**The same example in 2D and in 3D.** They are two different objects: in 2D everything is infinitely long, so the air can only go over it or under it. In 3D it also goes around its sides. The whirls are weaker, a flame is thinner, and the air passes between the fins of a cooler, that in the plane is only a plate. To compare them, choose **Seen as**, **Cut** in 3D, that has the same colors as the film in 2D, and write the same number in **Colors to**. [The guide](docs/GUIDE.md#the-same-thing-in-2d-and-in-3d) has pictures and numbers of three pairs.

- **Only a draft** calculates a film with large bricks in about a minute, to see if the idea is good.
- In 2D, **Cut at** is the place of the plane, to go through a window or a fin. The panel says which parts it does not touch.
- In 3D, **Cut** and **Cloud** are two ways to see the same film.

The film agrees with exact solutions and with the usual references with less than 5 % of difference in almost all the cases, and the other two with 0.2 to 2.2 %. The forces of a film need at least 24 bricks across a solid. How they work, the comparisons and the limits: [the film](docs/GAS.md), [the final state and the hours](docs/FLOW.md).

Limits of all the studies:

- In 3D there are only the parts with sizes, and not any shape. Only the films of **Smoke** also take inequalities. The waves are only of one frequency. The parts do not move.
- With a frequency the iron does not saturate. There is no hysteresis, and in time the losses of the core are not included.
- Only the study **Smoke** has radiation of heat. In **Heat** it is a part of the number of **Cooling**.
- The curves of the materials are typical ones. For a real design, use the ones of the manufacturer.
- With FEMM only the wires of a coil have been compared.

## Quantum particles

The part **Quantum** solves the equation of Schrodinger for one particle. The line `V(x) = ...` is its potential, and it can use sliders and the other functions.

![States, packets and orbitals](docs/quantum.png)

*The levels of an oscillator, a packet that meets a barrier, a room with the shape of a stadium, and an orbital of hydrogen.*

- **Line**: the levels of energy, with their functions drawn over the potential. Click a level to see only that one, and Shift + click to add another one: they beat.
- **Packet**: a particle that starts at some place with some speed. It reflects, goes through barriers and spreads, and its phase is a color. The panel has its place, its momentum, and the probability on each side.
- **Plane**: `V(x, y) = ...` in a square, for rings, dots and rooms of any shape.
- **Packet in a plane**: two slits, barriers, rings. The color is the phase, and a screen counts where the particle arrives.
- **Atom**: the orbitals of an electron as a cloud. `V(r) = ...` changes the attraction, and a mixture of two orbitals shows the charge that moves when an atom sends light.
- The units are the atomic ones, or nm, eV and fs. The mass can be another one, such as 0.067 in gallium arsenide.

| Case | Compared with | Error |
|---|---|---|
| Box and oscillator in a line, first 10 levels | formulas | less than 0.000001 of the energy |
| Hydrogen, up to n = 5 | -1/(2n^2) | less than 0.000001 |
| Two wells, a triangle and other potentials with a formula | formulas | less than 0.00001 |
| Oscillator in a plane, first 10 levels | formulas | 0.0003 |
| Reflection of a packet at a step | formula | 0.002 |
| Packet in a plane that goes through a barrier | the one of a line | less than 0.01 |
| Probability of a packet in a plane, at the end | 1 | less than 0.0000000001 |

![Packets in a plane](docs/packets.png)

*A packet that goes through two slits, and another one that meets a small hill.*

In a line, a packet is a sum of states, so it does not have an error that grows with time. There are walls at the two ends: a packet that arrives there returns, and the levels over a well of finite height depend on where the ends are. In a plane it goes step by step, and where the potential is more than 20 times the energy there is a wall. There is only one particle, without spin and without magnetic field.

## Transmission lines

The part **Lines** has a source with its resistance, a cable or a track, and a load with R, L and C. `Z(x) = ...` is the impedance along the line, so it can have several pieces or change slowly.

![Transmission lines](docs/lines.png)

*A stub that joins two impedances, and a pulse that finds a damaged place in a cable.*

- **One frequency**: the standing waves, the impedance that the source sees, the SWR, the power that returns and the one that arrives. With the chart of Smith, and a sweep of frequencies.
- **In time**: `V(t) = ...` is the source, with t in ns. Without it, it is a step. The pulses go, return and change where the impedance changes.
- **Stub**: another piece of line, open or in short circuit, at any place.
- Point at the line, at the chart or at the sweep to see the values there.

| Case | Compared with | Difference allowed |
|---|---|---|
| Impedance at the source, with and without losses | formula | less than 0.0000001% |
| Matching with a quarter of a wave | formula | 0.1% |
| Matching with a stub | formula | 0.8% |
| Bounces of a step | formula | less than 0.0000001% |
| Coil or capacitor at the end | formula | 1% |
| In time, after the start | the result of one frequency | 0.3% |

The losses and the speed are the same at all the frequencies. A real cable loses more at high frequencies, so its pulses also change their shape.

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

The button **Functions** and the menu **Insert** have everything that is available. What you were doing is kept when you close the program, also if it is not in a file.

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
- **Examples**, **Fourier** has these graphs, and one for any period.

## Points of interest

The selected curve shows gray points where it crosses the axes and the other curves, and at its maximums and minimums. Put the mouse on one to see its coordinates, and click it to keep them. To select a curve, click it, or click its line in the list. This can be turned off in Settings, 2D graph.

![Points of interest](docs/points.png)

## Long calculations

A sum can have millions of terms, such as `y = sum_(n=1)^500000 sin(n x)/n`. A line that needs a long calculation shows a small wheel instead of its color, and the rest of the program continues as always. Put the mouse on the wheel to see the progress.

## Settings

The button with a gear, or Ctrl and the comma key, opens the settings: themes (One Dark, from the Atom editor, is the first one), all the colors, sizes, lines, grid, numbers, radians or degrees, sliders and mouse. Changes are seen at once and are saved.

![Settings](docs/settings.png)

## Windows

The list, the options of the simulations, the notes of the graph, the graph of the cuts, the graph in time, the performance, the settings and the help are windows:

- **Move**: drag the title. While it moves, some squares show where it can stay: at a border of the screen, at a side of another window, or over another window, and then both are tabs. The graph uses the space that is left.
- **Resize**: drag a border, or a corner.
- **Hide**: the cross of its title. The menu **View**, **Windows** shows it again. It also hides the scale of colors and the buttons of the view.
- **Restore the layout**, in the same menu, puts everything at its first place.

The program remembers where they were. They stay inside of the main window, so they can't go to a second screen by themselves.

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
| Leave the mouse over a name, a button or a box | See what it does |
| Button i, at the right side | What the graph shows, and how to check it |
| Click a curve | Select it, to see its points of interest |
| Click a point of interest | Keep its coordinates, or remove them |
| Drag a point of the list | Change its numbers, or its sliders |
| Click the icon of a line | Show or hide it |
| Hold the icon, or right click it | Change its color and style |
| Drag the icon | Move the line to another place of the list |
| Click the arrows under the play button | Change how the slider moves, and its speed |
| Ctrl + N, Ctrl + O | New file, and open one |
| Ctrl + S, Ctrl + Shift + S | Save, and save with another name |
| Ctrl + M | Show or hide the mesh of a simulation |
| Ctrl + P | The figure for a document |
| Ctrl + E | Write that figure again in the same file |
| Ctrl + H | How it works: the steps of the line where the cursor is, and all the methods |
| Ctrl + Shift + P | Show or hide the performance |
| F1 | Help. It has a search |
| Ctrl + Z, Ctrl + Y | Undo and redo any change of the list, also **Clear all**, an example or another tab |
| Enter | New line |
| Up and Down | Go to another line |
| Backspace on an empty line | Delete it |
| Drag the title of a window | Move it, or join it to another one |
| Drag the border of a window | Change its size |

## Build it yourself

### Windows

Install [Git](https://git-scm.com/downloads), [CMake](https://cmake.org/download) and [Visual Studio Community](https://visualstudio.microsoft.com/downloads) with the option "Desktop development with C++". Then:

```
git clone --recursive https://github.com/sanchezzgaboo/OpenGLProject.git
cd OpenGLProject
packaging\build_windows.bat
```

The first build takes some minutes, mostly because of Eigen, which is a library made of templates. After that only the files that changed are compiled: a change in the interface takes some seconds. The target `checks` builds all the tests, which share the compiled files of the program.

The script builds the program, runs the quick tests and leaves `OpenGLGrapher.exe` in the folder `dist`. With [Inno Setup 6](https://jrsoftware.org/isdl.php) it also creates the installer.

### Linux

The branch `linux` was tested on Arch Linux, with Wayland and the graphics of an AMD processor. In Arch, install first:

```
sudo pacman -S --needed base-devel git cmake mesa wayland wayland-protocols libxkbcommon libxrandr libxinerama libxcursor libxi zenity
```

`zenity` shows the windows to open and save files. In KDE, `kdialog` also works. Without one of them, those buttons do nothing. In other systems, install CMake, a C++17 compiler and the packages that [GLFW needs to compile](https://www.glfw.org/docs/3.4/compile_guide.html#compile_deps). Then:

```
git clone --recursive -b linux https://github.com/sanchezzgaboo/OpenGLProject.git
cd OpenGLProject
make
./build/OpenGLGrapher
```

CMake downloads GLFW, GLM and Eigen. With little memory, `make JOBS=2` compiles fewer files at the same time.

### Tests

There are 34 programs of tests, divided in about 150 parts, that compare the results with formulas, tables, measurements and other programs:

```
cmake --build build --target checks
ctest --test-dir build -j 4 -L quick
ctest --test-dir build -j 4
```

The second line runs the quick ones, in about 10 minutes, and the third one all of them, which can take more than one hour. In Linux, `make quick` and `make test` do the same.

## How it works

The code is in folders by subject. Each one is one part of the way from a text to the screen:

| Folder of `src` | What it does |
|---|---|
| `language` | Reads the text, gives its value, and translates it to the language of the graphics card |
| `algebra` | Solves derivatives, integrals, limits, sums, equations and transforms with symbols |
| `numeric` | Does what has no formula, with numbers |
| `drawing` | Finds which parts of the screen a graph needs |
| `physics` | The simulations: `equations`, `fields`, `fem`, `solid`, `air`, `quantum` and `motor` |
| `document` | The list of lines, and what each one means |
| `figure`, `explain` | The figures for a document, and the steps of the answers |
| `render`, `ui` | The drawing with OpenGL, and the windows |

[How the code is organized](docs/ARCHITECTURE.md) follows one line from the keyboard to the screen, says what each file does, and where to add something.

## Performance

The program avoids work before trying to do it faster:

- **Nothing changes, nothing is calculated.** The finished image is kept, and a frame without changes only copies it.
- **Expressions become a list of operations** (`tape.cpp`). Repeated parts are calculated once, and the list runs on blocks of 256 points with AVX2 instructions, if the processor has them, and on all its cores.
- **Periodic functions are calculated near the origin** (`period.cpp`). The program finds the period of functions such as a Fourier series. All the periods are equal, so the one near 0 is drawn, where the numbers of the graphics card have more digits. Other curves are calculated by the processor, with 16 digits, when the view is far from the origin or very close.
- **Interval arithmetic finds the empty regions** (`regions.cpp`). For an equation such as `x^2 + y^2 = 16`, the screen is divided in tiles, and a tile where the equation cannot be true is not drawn. In 3D the same is done with cubes, and the rays jump over the empty ones.
- **Tables for integrals.** `int_0^x f(t) dt` is one table with 4096 cells and cubic interpolation, instead of a new integral for each pixel. The table is not used if the function changes too fast for it.
- **Elliptic integrals** use the arithmetic-geometric mean and the methods of Carlson, which need a few steps instead of an integral.
- **Long sums run in the background** (`background.cpp`). Sums with more terms than the graphics card can do in one frame are calculated by the processor, with all its cores, in blocks of 256 terms, and a sketch is shown before the final curve. These threads only use the time that nothing else needs. A calculation that nobody needs now, for example because the graph moved, is cancelled.
- **Sums that are geometric series have a formula** (`series.cpp`), see below.
- **Sums of waves are polynomials** (`tape.cpp`). In any Fourier series the angle grows with n, so the terms are `c(n) z^n`, with `z = e^(j w x)`. The coefficients are calculated once, also when they are integrals or complex numbers, and then each term is one product and one addition of complex numbers, for 12 points at the same time (the method of Horner). Where a restriction such as `{-3 < x < 3}` leaves the function without a value, nothing is calculated.
- **A short calculation is done in the same frame**, so the curve moves with the axes. When the view moves, the points that were already calculated stay, and only the new ones at the border are needed.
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

On the same laptop, `y = sum_(n=1)^500000 sin(n x)/n` takes about 1 s in a window of 1600x880, and its points of interest some seconds more. With 5000000 terms the window always answered in less than 10 ms while the curve was loading.

### Pulses with a high frequency

The answer of a filter to pulses, such as in a switched converter, is a sum with one term for each period. At 20 kHz, 25 ms are 500 terms for each pixel, and the graph was slow or it stopped there. All the terms are the same wave, delayed and smaller, so the sum is a geometric series with a complex ratio:

```
sum of e^(p + k a) cos(q + k b), k = 0 ... n - 1   =   Re( e^(p + jq) (z^n - 1)/(z - 1) ),   z = e^(a + jb)
```

The program finds these sums, also inside of functions, with products of waves, and with conditions such as `{x > n T: ...}`, which only change the first or the last term. It is written with `sinh` and `sin`, so it does not lose digits when z is near 1. The graph takes the same time for any number of periods. This is the idea of the discrete time models of converters, where the state after n periods is a product of matrices that is known without the periods before it [1, 2].

Milliseconds from the movement of a slider to the complete curve, for the same buck converter in a window of 1900x1000:

| How it is written | Before | Now |
|---|---|---|
| Sum of 200 delayed steps | 5.9 | 11 |
| Sum of 1800 delayed steps | 163 | 11 |
| Inverse Laplace transform | 8.2, only until 500 periods | 12 |
| `invlaplace(H(s) laplace(u(t)))` | wrong | 11 |
| Convolution with an integral | 666, with noise | 9 |
| Load of order 3 | 955 | 11 |

A short sum is a little slower than before, because the formula is longer than a few terms. With loads of order 3 or more, the roots are calculated with numbers for the values of the sliders.

1. Y. Yang and others, [Competent Discrete Time Modeling For analogue controlled PWM Converter Considering State-Feedback](https://arxiv.org/abs/2512.13545), 2025.
2. J. A. Baxter and D. J. Costinett, [Converter Analysis Using Discrete Time State-Space Modeling](https://par.nsf.gov/servlets/purl/10132884).

### Measure it

![Performance](docs/performance.png)

**View**, **Performance** (Ctrl + Shift + P) shows the images each second, the time of the processor and of the graphics card for each one, and the use of CPU, RAM and GPU, of the program and of all the computer. When nothing moves the program waits, so the FPS are low.

**Test the speed** moves the first slider during 4 seconds without the limit of the screen, and keeps the last 5 results, to compare. Without **Formulas**, sums and integrals are calculated number by number.

Windows does not give the temperature of the processor to normal programs. With a chip or a card of AMD it comes from its driver. In a processor with graphics, both are the same chip. In other computers it can be the one of a thermal zone, or not available.

To save a picture without opening the window, run for example `OpenGLGrapher --capture picture.ppm --size 1300x860 --example "Heat/Cube that cools"`. With `--text` it also writes everything that its windows say, with the results of each line, so another program can read them. With `--film` it first calculates the film of the smoke.

To measure your computer without the window, run for example `OpenGLGrapher --bench --size 1500x900 "y = x^2"`, with `--3d` before the expressions for the 3D view.

## Credits

- I learned the basics of OpenGL with the [OpenGL series](https://www.youtube.com/playlist?list=PLlrATfBNZ98foTJPJ_Ev03o2oq3-GGOS2) by The Cherno. The shader files with `#shader` sections, their parser and the `GLCall` error checking follow that series.
- The interface is inspired by [Desmos](https://www.desmos.com). The formula editor follows the behavior of its editor, [MathQuill](https://github.com/desmosinc/mathquill), but has no code from it. This project is not related to Desmos.
- The look of the study **Smoke** is inspired by [Fluid-Sim](https://github.com/SebLague/Fluid-Sim) and [Smoke-Simulation](https://github.com/SebLague/Smoke-Simulation) by Sebastian Lague. It has no code from them, and its method is another one, with the works that are in its [guide](docs/GAS.md).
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
- The transforms without a formula follow these works, also with its own code:
  - L. N. Trefethen, J. A. C. Weideman and T. Schmelzer, [Talbot quadratures and rational approximations](https://doi.org/10.1007/s10543-006-0077-9), 2006, and Weideman and Trefethen, [Parabolic and hyperbolic contours for computing the Bromwich integral](https://www.ams.org/mcom/2007-76-259/S0025-5718-07-01945-X/), 2007: the inverse of Laplace with few points.
  - Y. Nakatsukasa, O. Sete and L. N. Trefethen, [The AAA algorithm for rational approximation](https://doi.org/10.1137/16M1106122), 2018: to find the poles that the contour would leave out.
  - J. Abate and W. Whitt, [Numerical inversion of Laplace transforms of probability distributions](https://doi.org/10.1287/ijoc.7.1.36), 1995: for functions with jumps.
  - L. N. Trefethen and J. A. C. Weideman, [The exponentially convergent trapezoidal rule](https://people.maths.ox.ac.uk/trefethen/sirev56-3_385.pdf), 2014: residues with numbers.
  - K. Kuhlman, [Review of inverse Laplace transform algorithms](https://arxiv.org/abs/1204.4754), 2013: which method to choose.
- The magnetic field follows these works, also with its own code:
  - J. D. Hanson and S. P. Hirshman, Compact expressions for the Biot-Savart fields of a filamentary segment, Physics of Plasmas 9, 2002: the field of a segment.
  - N. McGreivy and others, [Computation of the Biot-Savart line integral with higher-order convergence using straight segments](https://arxiv.org/abs/2105.12522), 2021: the points moved by the curvature.
  - B. Jobard and W. Lefer, Creating evenly-spaced streamlines of arbitrary density, 1997: where the lines start and end.
- The equations in time follow these works, also with its own code:
  - J. R. Dormand and P. J. Prince, A family of embedded Runge-Kutta formulae, Journal of Computational and Applied Mathematics 6, 1980.
  - B. P. Sommeijer, L. F. Shampine and J. G. Verwer, RKC: an explicit solver for parabolic PDEs, Journal of Computational and Applied Mathematics 88, 1998.
  - H.-O. Kreiss and J. Oliger, Methods for the approximate solution of time dependent problems, 1973: the fourth difference.
- The exact answers, the tables and the solids in 3D follow these works, with its own code:
  - D. Zeilberger, The method of creative telescoping, Journal of Symbolic Computation 11, 1991.
  - H. Takahasi and M. Mori, Double exponential formulas for numerical integration, Publications of RIMS 9, 1974.
  - G. H. Golub and V. Pereyra, The differentiation of pseudo-inverses and nonlinear least squares problems whose variables separate, SIAM Journal on Numerical Analysis 10, 1973, and D. Marquardt, An algorithm for least-squares estimation of nonlinear parameters, Journal of SIAM 11, 1963.
  - R. E. Moore, Interval Analysis, 1966: the boxes of a solid that are completely inside or outside.
  - The fits are compared with the [Statistical Reference Datasets](https://www.itl.nist.gov/div898/strd/) of NIST.
- The figures for a document:
  - Their options follow the ones of [PGFPlots](https://ctan.org/pkg/pgfplots) by Christian Feuersänger, so who knows it finds the same ones. There is no code from it.
  - Their letters are [Latin Modern](https://www.gust.org.pl/projects/e-foundry/latin-modern) and [Latin Modern Math](https://www.gust.org.pl/projects/e-foundry/lm-math), by Bogusław Jackowski, Janusz M. Nowacki and Piotr Strzelczyk of the GUST e-foundry, after the Computer Modern of Donald Knuth. They have the [GUST Font License](res/fonts/GUST-FONT-LICENSE.txt).
  - `stb_truetype` by Sean Barrett, that comes with Dear ImGui, reads their shapes.
- Each method that the program uses has its own source and its history in [How the answers are calculated](docs/METHODS.md).
- The conversions of `okhsv` and `oklab` come from B. Ottosson, [Okhsv and Okhsl](https://bottosson.github.io/posts/colorpicker/), with the MIT license.
- Libraries: [Dear ImGui](https://github.com/ocornut/imgui), [GLFW](https://www.glfw.org) with its glad loader, [GLM](https://github.com/g-truc/glm) and [Eigen](https://eigen.tuxfamily.org), with the MPL 2.0 license.

## Known issues

- A curve that repeats several times inside one pixel, such as `y = tan(x)` zoomed far out, is drawn with broken lines.
- The graphics card uses numbers with about 7 digits. Curves `y = f(x)` and `x = f(y)` avoid this problem, but equations such as `x^2 + y^2 = 9` lose precision very far from the origin, so with them the zoom has a limit.
- The volume of a solid in 3D has about 4 good digits. For an exact one write its integral.
- `\sqrt[3]{-8}` is -2, the real root. Desmos gives the complex one in its complex mode, which here is `(-8)^(1/3)`.
- An integral without a formula whose function also depends on x, such as `int_0^x cos(x t^2) dt`, uses between 10 and 200 fixed points in the graphics card, the fewest that give a good result. If 200 are not enough, the processor does it, which is slower.
- Elliptic integrals only accept real numbers.
- The inside of a `delta(...)` can be a line or a parabola. Its derivative, its powers and `delta(sin(x))` are not available, and it is only drawn in 2D.
- An inverse transform that has the derivative of a delta, such as the one of `s^2`, is not available. Without a formula, an inverse of Laplace has about 7 good digits, and near a jump fewer.
- An integral to infinity without a formula is calculated with numbers, and a narrow peak far from the origin can be missed.
- The lines of the magnetic field do not always close, because the ones of most coils never do. The program ends them when they pass near themselves.
- A surface with parameters has a fixed number of points, so very small details are not seen when the view is near.
- An integral that is a convolution with pulses is only drawn from x = 0.
- Points of interest are not searched in polar curves and curves with parameters.
- The limits of a region are found only when it has an end in all directions and its borders can be solved. If not, write the integral with its limits.
- `lagrange` and `extrema` search from 420 starting points, so in a function with many waves they can miss some, and they show up to 24.
- The formula of an inverse is written up to 3x3. Larger matrices need numbers in all their cells.
- The formula of an integral is not always the shortest one. `steps(int ... dx)` shows how it is done by hand, when the rules of a first course are enough.
- A formula with letters is the general one, and it can fail for some values. For example, the one of `int_0^pi cos(n t) dt` divides by n, so it is not valid for n = 0. The graphs do not have this problem.
- Dashed lines take longer to draw than solid ones, above all in equations that fill the screen.
- The graphics card calculates sums of up to 500 terms, which can be changed in Settings. The processor does the longer ones, which are slower, and an equation in 3D cannot use them.
- Points of interest are searched once for each pixel, so two that are closer than that can be missed. A curve that changes many times inside a pixel, such as `y = sin(1000x)`, only shows where it crosses the y axis.

## The long way, and what comes next

It started as a window with one curve, that had to be written inside of the shader. The first version is in this [video](docs/demo.mp4).

| When | What arrived | Why it mattered later |
|---|---|---|
| March 2026 | A grid and one curve, while following the OpenGL series of The Cherno | The graphics card draws each pixel of a formula |
| 23 December | A list of lines as in Desmos, formulas that are drawn while typing, sums, integrals and j | Everything after this is written in that list |
| 24 December, morning | Exact integrals and derivatives, transforms, vectors, Lagrange multipliers | Each simulation can be compared with a formula of the same program |
| 24 December, afternoon | Wires, antennas, equations in time, and files with examples | The first things that are not only mathematics |
| 24 December, night | Triangles and finite elements: magnets, heat, waves, transformers, and quantum particles | One mesh for all the studies that came after |
| 25 December | Converters compared with SPICE, cables, and cores, coils, waves and heat in 3D | A transformer from its core and its gauge |
| 26 December | Air, fans, houses, smoke, flames and shocks, and help in each button | Heat and air in the same study |
| 27 December | Limits and sums without an end, movements from their energies, a NEMA 17 with its drive, and solids that bend | Field, circuit, force and movement in one drawing |
| 27 December, night | The steps of each answer with the history of its method, figures for LaTeX, the code in folders by subject, and version 1.0.0 | An answer that can be checked by hand |

From here there are many ways. In [the page of the road](docs/road.html) you can click a step to see what it needs and what it opens, suppose that one is done, and play all the way from the first curve. GitHub only shows its code, so download the repository and open the file in your browser. The details of the older plans are in [their document](docs/ROADMAP.md).

<!-- The road. docs/make.py writes it from docs/road.txt -->

**51** steps are done, **50** can start now, and **20** wait for another one.

### How it grew

Each arrow goes from something to what needed it.

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    shader_["A formula in the<br/>graphics card"]:::done
    list_["A list of lines, as<br/>in Desmos"]:::done
    complex_["Sums, integrals and<br/>complex numbers"]:::done
    coords_["Polar, cylindrical<br/>and spherical"]:::done
    cas_["Exact derivatives<br/>and integrals"]:::done
    special_["Bessel, Legendre and<br/>elliptic functions"]:::done
    transforms_["Laplace and Fourier<br/>transforms"]:::done
    vectors_["Vectors, matrices<br/>and vector calculus"]:::done
    limits_["Limits, and sums<br/>without an end"]:::done
    solve_["Solve an equation<br/>with a formula"]:::done
    steps_["An integral step by<br/>step"]:::done
    assume_["Say what a letter is"]:::done
    series_["Series of Taylor and<br/>of Laurent"]:::done
    odes_["Differential<br/>equations with a<br/>formula"]:::done
    severlimits_["Limits of two<br/>variables, and sums<br/>with letters"]:::done
    digits_["Numbers with 50<br/>digits"]:::done
    units_["Numbers with units"]:::done
    tables_["Tables of data, and<br/>curves that fit them"]:::done
    space_["Solids and stems in<br/>3D"]:::done
    how_["The steps of each<br/>answer"]:::done
    ode_["Any equation that<br/>evolves in time"]:::done
    buck_["Converters, by<br/>formula and by<br/>equations"]:::done
    lagrange_["Movements from their<br/>energies"]:::done
    nema_["A NEMA 17 motor and<br/>its drive"]:::done
    wires_["Magnetic field of<br/>wires"]:::done
    mesh_["Triangles for any<br/>shape"]:::done
    fem_["Magnets, charges and<br/>heat in the plane"]:::done
    time_["Iron that saturates,<br/>circuits and time"]:::done
    space3_["Cores, coils and<br/>magnets in 3D"]:::done
    eddy_["Induced currents and<br/>heat in 3D"]:::done
    trafo_["The circuit of a<br/>transformer"]:::done
    bends_["Solids that bend and<br/>vibrate"]:::done
    pushed_["Pushed by magnets,<br/>voltages, heat and<br/>wind"]:::done
    wind_["Air and fans in 3D"]:::done
    room_["Radiation, sun and<br/>the age of the air"]:::done
    film_["Films of smoke,<br/>flames and shocks"]:::done
    warm_["Smoke that heats<br/>solids"]:::done
    antenna_["Antennas made of<br/>wires"]:::done
    light_["Waves in the plane"]:::done
    cable_["Cables and tracks"]:::done
    yee_["Waves in 3D"]:::done
    levels_["Levels, packets and<br/>orbitals"]:::done
    plane_["Packets in a plane"]:::done
    themes_["Settings and themes"]:::done
    files_["Files, and examples<br/>by topic"]:::done
    windows_["Windows that move<br/>and join"]:::done
    help_["Help in each name<br/>and button"]:::done
    figures_["Figures for a<br/>document"]:::done
    suites_["Tests with exact<br/>answers"]:::done
    allexamples_["All the examples are<br/>opened"]:::done
    ci_["Tests in each change"]:::done
    shader_ --> list_
    list_ --> complex_
    list_ --> coords_
    complex_ --> cas_
    complex_ --> special_
    cas_ --> transforms_
    special_ --> transforms_
    cas_ --> vectors_
    coords_ --> vectors_
    cas_ --> limits_
    special_ --> limits_
    cas_ --> solve_
    cas_ --> steps_
    cas_ --> assume_
    limits_ --> series_
    solve_ --> odes_
    transforms_ --> odes_
    limits_ --> severlimits_
    vectors_ --> severlimits_
    cas_ --> digits_
    list_ --> units_
    list_ --> tables_
    coords_ --> space_
    solve_ --> how_
    odes_ --> how_
    tables_ --> how_
    severlimits_ --> how_
    list_ --> ode_
    ode_ --> buck_
    transforms_ --> buck_
    ode_ --> lagrange_
    cas_ --> lagrange_
    time_ --> nema_
    lagrange_ --> nema_
    vectors_ --> wires_
    list_ --> mesh_
    mesh_ --> fem_
    special_ --> fem_
    fem_ --> time_
    ode_ --> time_
    fem_ --> space3_
    wires_ --> space3_
    space3_ --> eddy_
    time_ --> eddy_
    eddy_ --> trafo_
    buck_ --> trafo_
    mesh_ --> bends_
    lagrange_ --> bends_
    bends_ --> pushed_
    time_ --> pushed_
    space3_ --> wind_
    wind_ --> room_
    eddy_ --> room_
    wind_ --> film_
    film_ --> warm_
    room_ --> warm_
    wires_ --> antenna_
    special_ --> antenna_
    fem_ --> light_
    ode_ --> cable_
    light_ --> yee_
    space3_ --> yee_
    ode_ --> levels_
    special_ --> levels_
    levels_ --> plane_
    list_ --> themes_
    list_ --> files_
    themes_ --> windows_
    files_ --> help_
    help_ --> figures_
    tables_ --> figures_
    cas_ --> suites_
    suites_ --> allexamples_
    files_ --> allexamples_
    suites_ --> ci_
```

### What comes next

Open a branch to walk through it. A box is done, a round one can start now, and one with a dashed border waits for the ones before it. The gray boxes are from other branches.

<details>
<summary><b>Formulas</b>: everything that is written in the list. 20 done, 4 can start, 0 wait</summary>

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    shader_["A formula in the<br/>graphics card"]:::done
    list_["A list of lines, as<br/>in Desmos"]:::done
    complex_["Sums, integrals and<br/>complex numbers"]:::done
    coords_["Polar, cylindrical<br/>and spherical"]:::done
    cas_["Exact derivatives<br/>and integrals"]:::done
    special_["Bessel, Legendre and<br/>elliptic functions"]:::done
    transforms_["Laplace and Fourier<br/>transforms"]:::done
    vectors_["Vectors, matrices<br/>and vector calculus"]:::done
    limits_["Limits, and sums<br/>without an end"]:::done
    solve_["Solve an equation<br/>with a formula"]:::done
    steps_["An integral step by<br/>step"]:::done
    assume_["Say what a letter is"]:::done
    series_["Series of Taylor and<br/>of Laurent"]:::done
    odes_["Differential<br/>equations with a<br/>formula"]:::done
    severlimits_["Limits of two<br/>variables, and sums<br/>with letters"]:::done
    digits_["Numbers with 50<br/>digits"]:::done
    units_["Numbers with units"]:::done
    tables_["Tables of data, and<br/>curves that fit them"]:::done
    space_["Solids and stems in<br/>3D"]:::done
    how_["The steps of each<br/>answer"]:::done
    recur_(["Sums that need more<br/>than the one before"]):::open
    errorbars_(["Measurements with<br/>their errors"]):::open
    allunits_(["Units everywhere"]):::open
    moreodes_(["More equations with<br/>a formula"]):::open
    shader_ --> list_
    list_ --> complex_
    list_ --> coords_
    complex_ --> cas_
    complex_ --> special_
    cas_ --> transforms_
    special_ --> transforms_
    cas_ --> vectors_
    coords_ --> vectors_
    cas_ --> limits_
    special_ --> limits_
    cas_ --> solve_
    cas_ --> steps_
    cas_ --> assume_
    limits_ --> series_
    solve_ --> odes_
    transforms_ --> odes_
    limits_ --> severlimits_
    vectors_ --> severlimits_
    cas_ --> digits_
    list_ --> units_
    list_ --> tables_
    coords_ --> space_
    solve_ --> how_
    odes_ --> how_
    tables_ --> how_
    severlimits_ --> how_
    severlimits_ -.-> recur_
    tables_ -.-> errorbars_
    units_ -.-> errorbars_
    units_ -.-> allunits_
    vectors_ -.-> allunits_
    odes_ -.-> moreodes_
    series_ -.-> moreodes_
```

Done: A formula in the graphics card, [A list of lines, as in Desmos](#what-you-can-write), [Sums, integrals and complex numbers](#complex-numbers), [Polar, cylindrical and spherical](#polar-cylindrical-and-spherical-coordinates-and-parameters), [Exact derivatives and integrals](#integrals-and-derivatives), [Bessel, Legendre and elliptic functions](docs/FUNCTIONS.md), [Laplace and Fourier transforms](#transforms-and-residues), [Vectors, matrices and vector calculus](#vectors-and-matrices), [Limits, and sums without an end](docs/LIMITS.md), [Solve an equation with a formula](docs/FORMULAS.md#solve-an-equation), [An integral step by step](docs/FORMULAS.md#an-integral-step-by-step), [Say what a letter is](docs/FORMULAS.md#what-a-letter-is), [Series of Taylor and of Laurent](docs/FORMULAS.md#series), [Differential equations with a formula](docs/FORMULAS.md#differential-equations), [Limits of two variables, and sums with letters](docs/LIMITS.md#limits-of-two-and-more-variables), [Numbers with 50 digits](docs/FORMULAS.md#numbers-with-many-digits), [Numbers with units](docs/FORMULAS.md#units), [Tables of data, and curves that fit them](docs/FORMULAS.md#tables-and-curves-that-fit-them), [Solids and stems in 3D](docs/FORMULAS.md#solids-in-3d), [The steps of each answer](docs/METHODS.md).

| Missing | What it gives | How to know that it is right | Needs | Size |
|---|---|---|---|---|
| **Sums that need more than the one before** | The sums with cubes of binomials, whose equation joins n, n + 1 and n + 2, and a formula when there is one (Petkovsek) | Tables of known sums, and the sum of Dixon | Nothing, it can start | M |
| **Measurements with their errors** | Points that weigh more than others, errors of x, and the units of a column. The figures already draw the bars | The problems of NIST with weights, and data made with a known noise | Nothing, it can start | S |
| **Units everywhere** | Vectors, curves and the boxes of the simulations with units: a wire of 0.5 mm and a current of 2 A | The same results as without them | Nothing, it can start | M |
| **More equations with a formula** | Second order with functions of x: Airy, Legendre and Hermite, and a series when there is no formula | Put them back in the equation, and compare with the steps in time | Nothing, it can start | L |

</details>

<details>
<summary><b>Equations, movement and motors</b>: what changes with the time. 4 done, 4 can start, 4 wait</summary>

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    ode_["Any equation that<br/>evolves in time"]:::done
    buck_["Converters, by<br/>formula and by<br/>equations"]:::done
    lagrange_["Movements from their<br/>energies"]:::done
    nema_["A NEMA 17 motor and<br/>its drive"]:::done
    measured_(["Numbers of a real<br/>NEMA 17"]):::open
    closed_(["A drive that<br/>measures the<br/>position"]):::open
    control_{{"Design of a<br/>regulator"}}:::waits
    schematic_(["Circuits that are<br/>drawn"]):::open
    bridge_{{"The real bridge of<br/>the drive"}}:::waits
    rigid_(["Things that hit,<br/>roll and slide"]):::open
    axis_{{"One axis of a<br/>printer"}}:::waits
    bldc_{{"Brushless and<br/>induction motors"}}:::waits
    list_["A list of lines, as<br/>in Desmos"]:::other
    transforms_["Laplace and Fourier<br/>transforms"]:::other
    cas_["Exact derivatives<br/>and integrals"]:::other
    time_["Iron that saturates,<br/>circuits and time"]:::other
    relay_(["Parts that move in a<br/>field"]):::other
    list_ --> ode_
    ode_ --> buck_
    transforms_ --> buck_
    ode_ --> lagrange_
    cas_ --> lagrange_
    time_ --> nema_
    lagrange_ --> nema_
    nema_ -.-> measured_
    nema_ -.-> closed_
    transforms_ -.-> control_
    closed_ -.-> control_
    ode_ -.-> schematic_
    schematic_ -.-> bridge_
    nema_ -.-> bridge_
    lagrange_ -.-> rigid_
    closed_ -.-> axis_
    rigid_ -.-> axis_
    relay_ -.-> bldc_
    nema_ -.-> bldc_
```

Done: [Any equation that evolves in time](#equations-that-evolve-in-time), [Converters, by formula and by equations](#buck-converter-formula-equations-and-spice), [Movements from their energies](docs/MECHANICS.md), [A NEMA 17 motor and its drive](docs/MOTOR.md).

| Missing | What it gives | How to know that it is right | Needs | Size |
|---|---|---|---|---|
| **Numbers of a real NEMA 17** | Resistance, inductance, the voltage when it is turned by hand, and the angle of each microstep. Then the correction of the current is for your motor | An oscilloscope, and a laser on a mirror | Nothing, it can start | S |
| **A drive that measures the position** | An encoder and a regulator: less heat, no lost steps, and how fast it can be | The same motor without the encoder, and drives that are published | Nothing, it can start | M |
| **Design of a regulator** | Diagram of Bode, margins, PID with limits, and what the delay of a processor does | Exact answers of systems of second order | A drive that measures the position | M |
| **Circuits that are drawn** | Transistors, diodes and gate drivers with their losses, instead of writing the equations | SPICE, as with the buck converter | Nothing, it can start | L |
| **The real bridge of the drive** | Dead time, the heat of each transistor, and the noise in its supply | A drive with an oscilloscope | Circuits that are drawn | M |
| **Things that hit, roll and slide** | Gears, balls, belts and robots with contacts | Billiard balls, a ball on a slope, and momentum | Nothing, it can start | L |
| **One axis of a printer** | The motor with its belt or its screw, the friction, and the shape that is printed | The ringing that is seen in a real print | A drive that measures the position, Things that hit, roll and slide | L |
| **Brushless and induction motors** | Torque, back voltage and the control of its field, from the drawing of its cut | A motor that is published with its measurements, such as the ones of TEAM | Parts that move in a field | L |

</details>

<details>
<summary><b>Fields and materials</b>: magnets, coils, iron, charges, heat and transformers. 7 done, 7 can start, 0 wait</summary>

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    wires_["Magnetic field of<br/>wires"]:::done
    mesh_["Triangles for any<br/>shape"]:::done
    fem_["Magnets, charges and<br/>heat in the plane"]:::done
    time_["Iron that saturates,<br/>circuits and time"]:::done
    space3_["Cores, coils and<br/>magnets in 3D"]:::done
    eddy_["Induced currents and<br/>heat in 3D"]:::done
    trafo_["The circuit of a<br/>transformer"]:::done
    anyshape_(["Any shape in 3D,<br/>also from a CAD file"]):::open
    relay_(["Parts that move in a<br/>field"]):::open
    hysteresis_(["Iron with memory"]):::open
    windings_(["More than two<br/>windings"]):::open
    dcbias_(["Losses with a<br/>constant current"]):::open
    hot_(["A transformer that<br/>heats itself"]):::open
    library_(["Curves of real<br/>materials"]):::open
    vectors_["Vectors, matrices<br/>and vector calculus"]:::other
    list_["A list of lines, as<br/>in Desmos"]:::other
    special_["Bessel, Legendre and<br/>elliptic functions"]:::other
    ode_["Any equation that<br/>evolves in time"]:::other
    buck_["Converters, by<br/>formula and by<br/>equations"]:::other
    bends_["Solids that bend and<br/>vibrate"]:::other
    room_["Radiation, sun and<br/>the age of the air"]:::other
    vectors_ --> wires_
    list_ --> mesh_
    mesh_ --> fem_
    special_ --> fem_
    fem_ --> time_
    ode_ --> time_
    fem_ --> space3_
    wires_ --> space3_
    space3_ --> eddy_
    time_ --> eddy_
    eddy_ --> trafo_
    buck_ --> trafo_
    space3_ -.-> anyshape_
    time_ -.-> relay_
    bends_ -.-> relay_
    time_ -.-> hysteresis_
    trafo_ -.-> windings_
    trafo_ -.-> dcbias_
    trafo_ -.-> hot_
    room_ -.-> hot_
    time_ -.-> library_
```

Done: [Magnetic field of wires](#magnetic-field-of-wires), [Triangles for any shape](docs/FEM.md), [Magnets, charges and heat in the plane](docs/FEM.md), [Iron that saturates, circuits and time](docs/FEM.md), [Cores, coils and magnets in 3D](#in-3d), [Induced currents and heat in 3D](#induced-currents-and-heat-in-3d), [The circuit of a transformer](docs/FEM.md#the-circuit-of-a-transformer).

| Missing | What it gives | How to know that it is right | Needs | Size |
|---|---|---|---|---|
| **Any shape in 3D, also from a CAD file** | Tetrahedra that follow curved surfaces, and files STL and STEP | The same tests of the bricks, and TEAM problem 13 | Nothing, it can start | XL |
| **Parts that move in a field** | A relay that closes, a plunger, a loudspeaker: the field, the circuit and the movement in each moment | The current of a real relay, that has a dip when it closes | Nothing, it can start | L |
| **Iron with memory** | The magnetism that remains, and the current of a transformer when it is connected again | The loop of a published material: its area is the loss | Nothing, it can start | L |
| **More than two windings** | Flyback and forward converters with several outputs | Short circuits between pairs, and the complete field | Nothing, it can start | M |
| **Losses with a constant current** | The real loss of the inductor of a buck converter | Curves of the maker of the core | Nothing, it can start | S |
| **A transformer that heats itself** | Hot copper loses more and hot ferrite loses less: where it stops, with a fan or without it | A transformer with a thermocouple | Nothing, it can start | M |
| **Curves of real materials** | B-H, losses and conductivity from a file, and not only from a formula | The curves of the maker, drawn over them | Nothing, it can start | M |

</details>

<details>
<summary><b>Solids</b>: what bends, breaks and vibrates. 2 done, 3 can start, 3 wait</summary>

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    bends_["Solids that bend and<br/>vibrate"]:::done
    pushed_["Pushed by magnets,<br/>voltages, heat and<br/>wind"]:::done
    contact_(["Pieces that touch,<br/>slide and rub"]):::open
    plastic_(["Metals that stay<br/>bent"]):::open
    wood_(["Wood and fibres"]):::open
    twist_{{"Solids in 3D"}}:::waits
    noise_{{"The noise of a motor"}}:::waits
    flutter_{{"Flags and wings"}}:::waits
    mesh_["Triangles for any<br/>shape"]:::other
    lagrange_["Movements from their<br/>energies"]:::other
    time_["Iron that saturates,<br/>circuits and time"]:::other
    anyshape_(["Any shape in 3D,<br/>also from a CAD file"]):::other
    walls_(["Solids that move in<br/>the air"]):::other
    mesh_ --> bends_
    lagrange_ --> bends_
    bends_ --> pushed_
    time_ --> pushed_
    bends_ -.-> contact_
    bends_ -.-> plastic_
    bends_ -.-> wood_
    anyshape_ -.-> twist_
    bends_ -.-> twist_
    pushed_ -.-> noise_
    twist_ -.-> noise_
    pushed_ -.-> flutter_
    walls_ -.-> flutter_
```

Done: [Solids that bend and vibrate](docs/SOLIDS.md), [Pushed by magnets, voltages, heat and wind](docs/SOLIDS.md#what-can-push).

| Missing | What it gives | How to know that it is right | Needs | Size |
|---|---|---|---|---|
| **Pieces that touch, slide and rub** | Bolts, springs, brakes, and two pieces that are not glued | Two cylinders that are pressed, by the formula of Hertz | Nothing, it can start | L |
| **Metals that stay bent** | What happens over the strength, and how many times a piece resists | A bar that is bent until its section yields, with its formula | Nothing, it can start | L |
| **Wood and fibres** | Stiffness that is different in each direction | A plate that is pulled at an angle | Nothing, it can start | S |
| **Solids in 3D** | Pieces that twist, and plates that bend out of the drawing | Torsion of a bar, and a square plate with its formula | Any shape in 3D, also from a CAD file | L |
| **The noise of a motor** | Which steps make it sound, and how to avoid them | A microphone and the frequencies of the housing | Solids in 3D | M |
| **Flags and wings** | Air and solid in each moment, with whirls | The flag behind a cylinder of Turek and Hron, that is published for this | Solids that move in the air | XL |

</details>

<details>
<summary><b>Air, smoke and heat</b>: wind, fans, flames and houses. 4 done, 7 can start, 3 wait</summary>

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    wind_["Air and fans in 3D"]:::done
    room_["Radiation, sun and<br/>the age of the air"]:::done
    film_["Films of smoke,<br/>flames and shocks"]:::done
    warm_["Smoke that heats<br/>solids"]:::done
    card_(["Films in the<br/>graphics card"]):::open
    small_(["Small bricks only<br/>where they are<br/>needed"]):::open
    walls_(["Solids that move in<br/>the air"]):::open
    house_(["A house that is<br/>measured"]):::open
    plan_(["Doors, and a plan as<br/>a picture"]):::open
    dart_{{"A dart that flies"}}:::waits
    turbulence_(["Better whirls"]):::open
    round_{{"Air around curved<br/>surfaces"}}:::waits
    fire_(["Fire that burns its<br/>fuel"]):::open
    water_{{"Water with a surface"}}:::waits
    space3_["Cores, coils and<br/>magnets in 3D"]:::other
    eddy_["Induced currents and<br/>heat in 3D"]:::other
    rigid_(["Things that hit,<br/>roll and slide"]):::other
    anyshape_(["Any shape in 3D,<br/>also from a CAD file"]):::other
    space3_ --> wind_
    wind_ --> room_
    eddy_ --> room_
    wind_ --> film_
    film_ --> warm_
    room_ --> warm_
    film_ -.-> card_
    film_ -.-> small_
    film_ -.-> walls_
    room_ -.-> house_
    room_ -.-> plan_
    wind_ -.-> dart_
    rigid_ -.-> dart_
    wind_ -.-> turbulence_
    anyshape_ -.-> round_
    wind_ -.-> round_
    warm_ -.-> fire_
    card_ -.-> water_
```

Done: [Air and fans in 3D](docs/FLOW.md), [Radiation, sun and the age of the air](docs/FLOW.md), [Films of smoke, flames and shocks](docs/GAS.md), [Smoke that heats solids](docs/GAS.md).

| Missing | What it gives | How to know that it is right | Needs | Size |
|---|---|---|---|---|
| **Films in the graphics card** | Fine films in 3D in minutes | The same film of the processor | Nothing, it can start | L |
| **Small bricks only where they are needed** | Forces of small solids with the same memory | The same cases with all the bricks small | Nothing, it can start | L |
| **Solids that move in the air** | A fan that turns, and a door that closes | A cylinder that oscillates | Nothing, it can start | M |
| **A house that is measured** | How much of the result is real | Some thermometers on a day with sun | Nothing, it can start | S |
| **Doors, and a plan as a picture** | Draw a house over its plan | A room with a known opening | Nothing, it can start | M |
| **A dart that flies** | All its way, and how fast it stops shaking | Throws that were measured and published | Things that hit, roll and slide | M |
| **Better whirls** | The drag of balls and cylinders in fast air | Their curves of drag | Nothing, it can start | L |
| **Air around curved surfaces** | Wings, balls, and any file | A wing with its lift | Any shape in 3D, also from a CAD file | XL |
| **Fire that burns its fuel** | A flame that makes its own heat | The speed of a flame | Nothing, it can start | M |
| **Water with a surface** | A dam that breaks, and waves | A dam that was measured | Films in the graphics card | L |

</details>

<details>
<summary><b>Waves and antennas</b>: light, radio and cables. 4 done, 3 can start, 1 wait</summary>

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    antenna_["Antennas made of<br/>wires"]:::done
    light_["Waves in the plane"]:::done
    cable_["Cables and tracks"]:::done
    yee_["Waves in 3D"]:::done
    pulses_(["Pulses with all<br/>their frequencies"]):::open
    pattern_(["The pattern in 3D of<br/>any antenna"]):::open
    ground_(["Real ground, and<br/>lines between<br/>antennas"]):::open
    rectifier_{{"Cables with a diode<br/>at the end"}}:::waits
    wires_["Magnetic field of<br/>wires"]:::other
    special_["Bessel, Legendre and<br/>elliptic functions"]:::other
    fem_["Magnets, charges and<br/>heat in the plane"]:::other
    ode_["Any equation that<br/>evolves in time"]:::other
    space3_["Cores, coils and<br/>magnets in 3D"]:::other
    schematic_(["Circuits that are<br/>drawn"]):::other
    wires_ --> antenna_
    special_ --> antenna_
    fem_ --> light_
    ode_ --> cable_
    light_ --> yee_
    space3_ --> yee_
    yee_ -.-> pulses_
    yee_ -.-> pattern_
    antenna_ -.-> ground_
    cable_ -.-> rectifier_
    schematic_ -.-> rectifier_
```

Done: [Antennas made of wires](#antennas-made-of-wires), [Waves in the plane](#waves), [Cables and tracks](#transmission-lines), [Waves in 3D](#waves-in-3d).

| Missing | What it gives | How to know that it is right | Needs | Size |
|---|---|---|---|---|
| **Pulses with all their frequencies** | One run for all the band of an antenna, and a radar | The same antenna at each frequency | Nothing, it can start | M |
| **The pattern in 3D of any antenna** | As the one of the wires, for a patch or a horn | A dipole, that both studies can do | Nothing, it can start | S |
| **Real ground, and lines between antennas** | An antenna over soil or the sea | NEC-2, that is public | Nothing, it can start | M |
| **Cables with a diode at the end** | Digital lines and their echoes | SPICE | Circuits that are drawn | S |

</details>

<details>
<summary><b>Quantum physics</b>: one particle, and some day more. 2 done, 2 can start, 2 wait</summary>

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    levels_["Levels, packets and<br/>orbitals"]:::done
    plane_["Packets in a plane"]:::done
    qfield_(["A particle in a<br/>magnetic field"]):::open
    two_(["Two particles"]):::open
    spin_{{"Spin, and magnetic<br/>resonance"}}:::waits
    gradient_{{"The power of an MRI<br/>machine"}}:::waits
    ode_["Any equation that<br/>evolves in time"]:::other
    special_["Bessel, Legendre and<br/>elliptic functions"]:::other
    schematic_(["Circuits that are<br/>drawn"]):::other
    eddy_["Induced currents and<br/>heat in 3D"]:::other
    ode_ --> levels_
    special_ --> levels_
    levels_ --> plane_
    plane_ -.-> qfield_
    plane_ -.-> two_
    ode_ -.-> spin_
    qfield_ -.-> spin_
    spin_ -.-> gradient_
    schematic_ -.-> gradient_
    eddy_ -.-> gradient_
```

Done: [Levels, packets and orbitals](#quantum-particles), [Packets in a plane](#quantum-particles).

| Missing | What it gives | How to know that it is right | Needs | Size |
|---|---|---|---|---|
| **A particle in a magnetic field** | Levels of Landau, and the effect of Aharonov and Bohm | Their exact levels | Nothing, it can start | M |
| **Two particles** | Repulsion, entanglement, and the atom of helium in a line | Two oscillators that are joined, which are exact | Nothing, it can start | M |
| **Spin, and magnetic resonance** | How a pulse of radio turns it: the beginning of an MRI machine | The equations of Bloch, that are exact | A particle in a magnetic field | S |
| **The power of an MRI machine** | Its coils, the converters that feed them, and the picture that they make | Published coils, and an image that is known | Spin, and magnetic resonance, Circuits that are drawn | L |

</details>

<details>
<summary><b>Interface and customization</b>: how the program looks and answers, and how to make it yours. 5 done, 11 can start, 6 wait</summary>

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    themes_["Settings and themes"]:::done
    files_["Files, and examples<br/>by topic"]:::done
    windows_["Windows that move<br/>and join"]:::done
    help_["Help in each name<br/>and button"]:::done
    figures_["Figures for a<br/>document"]:::done
    mythemes_(["Your own themes"]):::open
    scales_(["Your own scales of<br/>colors"]):::open
    keys_(["Your own shortcuts,<br/>and a search of<br/>commands"]):::open
    toolbar_{{"Your own toolbar"}}:::waits
    layouts_(["A layout for each<br/>task"]):::open
    mine_{{"Your own materials<br/>and motors"}}:::waits
    functions_(["Your own functions<br/>in all the graphs"]):::open
    parts_{{"Your own parts"}}:::waits
    dashboard_{{"Your own panel"}}:::waits
    export_(["Films and tables of<br/>results"]):::open
    axes_(["More axes in the<br/>figures"]):::open
    compare_(["Two graphs, side by<br/>side"]):::open
    exercises_(["Exercises that<br/>correct your steps"]):::open
    tours_(["Lessons inside the<br/>program"]):::open
    spanish_(["The program in<br/>Spanish"]):::open
    scripts_{{"Scripts and<br/>extensions"}}:::waits
    sweep_{{"Find the best value"}}:::waits
    list_["A list of lines, as<br/>in Desmos"]:::other
    tables_["Tables of data, and<br/>curves that fit them"]:::other
    library_(["Curves of real<br/>materials"]):::other
    space3_["Cores, coils and<br/>magnets in 3D"]:::other
    how_["The steps of each<br/>answer"]:::other
    list_ --> themes_
    list_ --> files_
    themes_ --> windows_
    files_ --> help_
    help_ --> figures_
    tables_ --> figures_
    themes_ -.-> mythemes_
    themes_ -.-> scales_
    windows_ -.-> keys_
    keys_ -.-> toolbar_
    windows_ -.-> layouts_
    library_ -.-> mine_
    files_ -.-> mine_
    files_ -.-> functions_
    mine_ -.-> parts_
    space3_ -.-> parts_
    layouts_ -.-> dashboard_
    figures_ -.-> export_
    figures_ -.-> axes_
    windows_ -.-> compare_
    how_ -.-> exercises_
    help_ -.-> tours_
    help_ -.-> spanish_
    functions_ -.-> scripts_
    export_ -.-> scripts_
    export_ -.-> sweep_
```

Done: [Settings and themes](#settings), [Files, and examples by topic](#files-and-examples), [Windows that move and join](#windows), [Help in each name and button](docs/GUIDE.md), [Figures for a document](docs/FIGURES.md).

| Missing | What it gives | How to know that it is right | Needs | Size |
|---|---|---|---|---|
| **Your own themes** | Save all the colors with a name, and share them as a file | A theme that is saved, sent and opened is the same one | Nothing, it can start | S |
| **Your own scales of colors** | Choose the one of each study, also for people who do not see some colors | A test that simulates how they are seen | Nothing, it can start | S |
| **Your own shortcuts, and a search of commands** | Press a key, write "wind", and arrive there | All the commands can be found | Nothing, it can start | M |
| **Your own toolbar** | The buttons that you use, and not the others | It stays after closing the program | Your own shortcuts, and a search of commands | S |
| **A layout for each task** | One for class, one for a motor, one for the screen of a projector | It opens the same in another screen | Nothing, it can start | S |
| **Your own materials and motors** | Write a datasheet once and use it in all the graphs | The file of one computer opens in another | Curves of real materials | M |
| **Your own functions in all the graphs** | A library that is always there | An old graph does not change when the library does | Nothing, it can start | S |
| **Your own parts** | A motor or a heat sink as one piece with its sizes, made from others | The same field as with its pieces | Your own materials and motors | M |
| **Your own panel** | Choose which sliders and results are seen, with your names, for a class or a report | It has the same numbers | A layout for each task | M |
| **Films and tables of results** | Video, and a file with the values of what is seen | The file has the values of the graph | Nothing, it can start | M |
| **More axes in the figures** | Polar, with two scales, and backwards | The same figure made with PGFPlots | Nothing, it can start | S |
| **Two graphs, side by side** | The same colors and the same moment: before and after, or 2D and 3D | The difference of a graph with itself is zero | Nothing, it can start | M |
| **Exercises that correct your steps** | Write each step, and see which one is wrong | The exercises of a book with their answers | Nothing, it can start | M |
| **Lessons inside the program** | Three minutes for each study, where you do each step | Someone who never used it can finish them | Nothing, it can start | M |
| **The program in Spanish** | All the texts in one file for each language | No text is missing, and all of them fit | Nothing, it can start | M |
| **Scripts and extensions** | Python that changes a graph, runs it a thousand times, and adds studies | The same results as by hand | Your own functions in all the graphs, Films and tables of results | L |
| **Find the best value** | Change some sliders until something is the least or the largest | A minimum that is known | Films and tables of results | M |

</details>

<details>
<summary><b>Tests</b>: how to know that all of it is right. 3 done, 9 can start, 1 wait</summary>

```mermaid
flowchart LR
    classDef done fill:#2f6f4f,stroke:#58a67c,color:#ffffff
    classDef open fill:#1f5f9e,stroke:#6cb2f0,color:#ffffff,stroke-width:3px
    classDef waits fill:#5b616b,stroke:#a5abb5,color:#ffffff,stroke-dasharray:5 4
    classDef other fill:#8a8f98,stroke:#8a8f98,color:#111111
    suites_["Tests with exact<br/>answers"]:::done
    allexamples_["All the examples are<br/>opened"]:::done
    ci_["Tests in each change"]:::done
    linux_(["Linux, and later<br/>macOS"]):::open
    pictures_(["Pictures that must<br/>not change"]):::open
    random_(["Someone who clicks<br/>everywhere"]):::open
    manycases_(["Thousands of random<br/>formulas"]):::open
    order_(["The error falls as<br/>it should"]):::open
    femm_(["Other programs for<br/>each study"]):::open
    team_(["More TEAM problems"]):::open
    speed_(["A limit of time for<br/>each example"]):::open
    oldfiles_(["Files of older<br/>versions"]):::open
    real_{{"Measurements in the<br/>laboratory"}}:::waits
    cas_["Exact derivatives<br/>and integrals"]:::other
    files_["Files, and examples<br/>by topic"]:::other
    limits_["Limits, and sums<br/>without an end"]:::other
    eddy_["Induced currents and<br/>heat in 3D"]:::other
    measured_(["Numbers of a real<br/>NEMA 17"]):::other
    house_(["A house that is<br/>measured"]):::other
    cas_ --> suites_
    suites_ --> allexamples_
    files_ --> allexamples_
    suites_ --> ci_
    ci_ -.-> linux_
    allexamples_ -.-> pictures_
    allexamples_ -.-> random_
    suites_ -.-> manycases_
    limits_ -.-> manycases_
    suites_ -.-> order_
    suites_ -.-> femm_
    eddy_ -.-> team_
    allexamples_ -.-> speed_
    allexamples_ -.-> oldfiles_
    measured_ -.-> real_
    house_ -.-> real_
    femm_ -.-> real_
```

Done: [Tests with exact answers](docs/FEM.md#tests), [All the examples are opened](docs/EXAMPLES.md), [Tests in each change](#tests).

| Missing | What it gives | How to know that it is right | Needs | Size |
|---|---|---|---|---|
| **Linux, and later macOS** | The build exists, but nobody tried it there | The same tests | Nothing, it can start | S |
| **Pictures that must not change** | Each example is drawn and compared with the one of before | A line that is one pixel wider is found | Nothing, it can start | S |
| **Someone who clicks everywhere** | Random use of all the buttons for hours, to find crashes | The crashes that were already fixed appear again in the old version | Nothing, it can start | M |
| **Thousands of random formulas** | Integrals, limits, sums and transforms against numbers with 50 digits | mpmath | Nothing, it can start | M |
| **The error falls as it should** | Each study with three meshes: the error has to fall as the theory says | The order of each method | Nothing, it can start | S |
| **Other programs for each study** | FEMM for motors, NEC-2 for antennas, CalculiX for solids, OpenFOAM for air | The same case in both, with the reason of each difference | Nothing, it can start | M |
| **More TEAM problems** | 13 with iron, 21 with losses, 36 with heat, and later 20 with force | Their published measurements | Nothing, it can start | M |
| **A limit of time for each example** | To know when a change makes something slower | A change that is slower on purpose is found | Nothing, it can start | S |
| **Files of older versions** | A graph that was saved a year ago still opens | One file of each version | Nothing, it can start | S |
| **Measurements in the laboratory** | A transformer, a motor, a room and a steel ruler, with their error | The measurement itself | Numbers of a real NEMA 17, A house that is measured, Other programs for each study | L |

</details>

### Good places to start

The ones that can start now and that open the most:

| Step | Branch | Steps that wait for it | Size |
|---|---|---|---|
| **Circuits that are drawn** | Equations, movement and motors | 3 | L |
| **Any shape in 3D, also from a CAD file** | Fields and materials | 3 | XL |
| **A drive that measures the position** | Equations, movement and motors | 2 | M |
| **Curves of real materials** | Fields and materials | 2 | M |
| **A particle in a magnetic field** | Quantum physics | 2 | M |
| **Films and tables of results** | Interface and customization | 2 | M |
| **Things that hit, roll and slide** | Equations, movement and motors | 2 | L |
| **Numbers of a real NEMA 17** | Equations, movement and motors | 1 | S |
| **A house that is measured** | Air, smoke and heat | 1 | S |
| **A layout for each task** | Interface and customization | 1 | S |

The sizes are only a guess: S is some hours, M is some days, L is some weeks, XL is more.

<!-- End of the road -->

To add a step, write one line in [docs/road.txt](docs/road.txt) and run `python docs/make.py`: the graphs, the tables and the page are made from it.
