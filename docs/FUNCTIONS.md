# All the functions and symbols

<!-- Written by docs/make.py. Do not change it here: change src/document/help.cpp and run it again -->

Write them with the keyboard, or click them in **Functions** or in the menu **Insert**. In the program, the same text appears when the mouse is over each button, and **Help** has a search.

- [Formulas](#formulas)
- [Variables and constants](#variables-and-constants)
- [Complex numbers](#complex-numbers)
- [Functions](#functions)
- [Special functions](#special-functions)
- [Vectors and matrices](#vectors-and-matrices)
- [Exact answers](#exact-answers)
- [Transforms and residues](#transforms-and-residues)
- [Several variables](#several-variables)
- [Movement](#movement)
- [Longer names](#longer-names)
- [Colors](#colors)
- [Elliptic integrals](#elliptic-integrals)
- [Signs](#signs)

## Formulas

| Write | What it does | Example |
|---|---|---|
| `/` | A fraction. What is at the left of the cursor goes to the top. Right or Tab leaves it | `1/(1 + x^2)` |
| `^` | An exponent. Right or Tab leaves it | `e^(-x^2)` |
| `_` | A subscript, to have more names | `x_1 = 2` |
| `sqrt` | Square root | `sqrt(1 - x^2)` |
| `nthroot` | Root of any order. The order is the first box | `nthroot(x, 3)` |
| `\|` | Absolute value of a number, or size of a vector | `\|sin(x)\|` |
| `sum` | Adds a term for each whole number between two limits. Fill the lower one, press Right, and then the upper one. With infty above it says whether it converges, why, and its exact value | `sum_(n=1)^infty 1/n^2` |
| `prod` | Multiplies a term for each whole number between two limits. The upper one can be infty | `prod_(n=1)^5 (1 - x^2/n^2)` |
| `lim` | Limit: the value that a function gets close to. Write below where the letter goes: 0, a, infty, 0^+ from the right or 0^- from the left. Without a sign, both sides have to agree | `lim_(x->0) sin(x)/x` |
| `int` | Integral. With limits it is a number or a function of its limits, and without them it is the antiderivative | `int_0^x e^(-t^2) dt` |
| `d/dx` | Derivative of what is at its right. f'(x) also works | `d/dx sin(x)` |
| `stem` | Like a sum, but it draws the value of each term as a line with a ball | `stem_(n=0)^20 0.8^n` |
| `log_a(x)` | Logarithm with any base | `log_2(x)` |
| `!` | Factorial: 5! = 120 | `x^n/n!` |
| `{` | A condition that hides the rest, or a function with pieces | `{x < 0: -x, x}` |

## Variables and constants

| Write | What it does | Example |
|---|---|---|
| `x` | The horizontal axis | `y = x^2` |
| `y` | The vertical axis in 2D | `x = y^2` |
| `z` | The vertical axis in 3D, or a complex variable in a residue | `z = x y` |
| `pi` | 3.14159..., the turn of a circle divided by its diameter | `sin(2 pi x)` |
| `e` | 2.71828..., the base of the natural logarithm | `e^(-x)` |
| `j` | The imaginary unit: j^2 = -1 | `e^(j pi)` |
| `theta` | The angle in polar, cylindrical and spherical coordinates | `r = 1 + cos(theta)` |
| `omega` | A letter for angular frequencies. It has no value until you write one | `omega = 2 pi 50` |
| `phi` | In 3D, the angle from the z axis. In other lines it is a usual letter | `rho = 2 + cos(3 phi)` |
| `rho` | In 3D, the distance to the origin | `rho = 2` |
| `infty` | Infinity, for the ends of integrals and sums, and for limits | `int_0^infty e^(-x) dx` |
| `tau` | A letter for a slider or for the variable of an integral | `int_0^t f(tau) d tau` |
| `alpha` | A letter for a slider or a variable | `alpha = 0.5` |
| `beta` | A letter for a slider or a variable | `beta = 2` |

## Complex numbers

| Write | What it does | Example |
|---|---|---|
| `re( )` | Real part | `re(3 + 4j) = 3` |
| `im( )` | Imaginary part, without the j | `im(3 + 4j) = 4` |
| `abs( )` | Size of a number, also of a complex one | `abs(3 + 4j) = 5` |
| `arg( )` | Angle of a complex number | `arg(j) = pi/2` |
| `conj( )` | Conjugate: the imaginary part changes its sign | `conj(3 + 4j)` |

## Functions

| Write | What it does | Example |
|---|---|---|
| `sin( )` | Sine. The angles are in radians, or in degrees if you choose it in Settings, Numbers | `A sin(omega x + phi)` |
| `cos( )` | Cosine | `cos(x)` |
| `tan( )` | Tangent: sin(x)/cos(x) | `tan(x)` |
| `arcsin( )` | The angle whose sine is this number, from -pi/2 to pi/2 | `arcsin(x)` |
| `arccos( )` | The angle whose cosine is this number, from 0 to pi | `arccos(x)` |
| `arctan( )` | The angle whose tangent is this number, from -pi/2 to pi/2 | `arctan(x)` |
| `sinh( )` | Hyperbolic sine: (e^x - e^(-x))/2 | `sinh(x)` |
| `cosh( )` | Hyperbolic cosine: (e^x + e^(-x))/2. It is the shape of a chain that hangs | `cosh(x)` |
| `tanh( )` | Hyperbolic tangent. It goes from -1 to 1 | `tanh(x)` |
| `exp( )` | The same as e^x | `exp(-x^2)` |
| `ln( )` | Natural logarithm, with base e | `ln(x)` |
| `log( )` | Logarithm with base 10 | `log(x)` |
| `floor( )` | The largest whole number that is not over this one | `floor(2.7) = 2` |
| `ceil( )` | The smallest whole number that is not under this one | `ceil(2.1) = 3` |
| `round( )` | The nearest whole number | `round(2.6) = 3` |
| `sign( )` | 1 for positive numbers, -1 for negative ones, and 0 for 0. sign(sin(x)) is a square wave | `sign(sin(x))` |
| `mod( )` | What is left of a division. It repeats something: mod(x, 1) is a saw | `mod(x, 1)` |
| `min( )` | The smallest of several numbers | `min(x, 2)` |
| `max( )` | The largest of several numbers | `max(sin(x), 0)` |
| `erf( )` | Error function: the area of a bell of Gauss, from -1 to 1 | `erf(x)` |
| `Si( )` | Sine integral: the integral of sin(t)/t from 0 to x | `Si(x)` |
| `Ci( )` | Cosine integral, for x > 0 | `Ci(x)` |
| `Ei( )` | Exponential integral | `Ei(x)` |
| `gamma( )` | The factorial between the whole numbers: gamma(n + 1) = n! | `gamma(x)` |
| `sinc( )` | sin(pi x)/(pi x), that is 1 at 0 and 0 at the other whole numbers | `sinc(x)` |
| `rect( )` | A pulse of height 1 from -1/2 to 1/2 | `rect(x/T)` |
| `step( )` | 0 for negative numbers and 1 for positive ones | `step(x - 1)` |
| `delta( )` | The delta of Dirac: a pulse without width and with area 1. It is drawn as an arrow | `2 delta(x - 1)` |
| `delta[` | The discrete delta: 1 at 0, and 0 in the other whole numbers | `delta[n]` |

## Special functions

| Write | What it does | Example |
|---|---|---|
| `legendre( )` | Polynomial of Legendre. First its degree, and then x | `legendre(3, x)` |
| `hermite( )` | Polynomial of Hermite, as in the oscillator of quantum mechanics | `hermite(3, x)` |
| `laguerre( )` | Polynomial of Laguerre, as in the atom of hydrogen | `laguerre(3, x)` |
| `chebyshev( )` | Polynomial of Chebyshev: cos(n arccos(x)) | `chebyshev(3, x)` |
| `besselJ( )` | Function of Bessel of the first kind, as in a round drum. First its order | `besselJ(0, x)` |
| `besselY( )` | Function of Bessel of the second kind, that has no end at 0 | `besselY(0, x)` |
| `besselI( )` | Modified function of Bessel, that grows | `besselI(0, x)` |
| `zeta( )` | zeta(s) is the sum of 1/n^s from n = 1, and zeta(s, a) the one of 1/(n + a)^s from n = 0 | `zeta(2)` |
| `harmonic( )` | harmonic(n) = 1 + 1/2 + ... + 1/n, and the curve that joins those values | `harmonic(x)` |
| `polylog( )` | polylog(s, x) is the sum of x^n/n^s from n = 1 | `polylog(2, x)` |
| `besselK( )` | Modified function of Bessel, that decreases | `besselK(0, x)` |
| `binom( )` | How many groups of k things can be made with n: n!/(k! (n - k)!) | `binom(5, 2) = 10` |
| `lambertw( )` | The w with w e^w = x. It appears when a letter is outside and inside of an exponent. lambertw(-1, x) is its other answer | `lambertw(x)` |

## Vectors and matrices

| Write | What it does | Example |
|---|---|---|
| `[` | A matrix. The comma adds a column, ; adds a row, and the arrows move between the cells | `[1, 2; 3, 4]` |
| `dot( )` | Dot product of two vectors. It is 0 when they are perpendicular | `dot(a, b)` |
| `cross( )` | Cross product: a vector that is perpendicular to both | `cross(a, b)` |
| `norm( )` | Length of a vector | `norm((3, 4)) = 5` |
| `unit( )` | The same direction with length 1 | `unit((3, 4))` |
| `det( )` | Determinant. With 0 the matrix has no inverse | `det(A)` |
| `inv( )` | Inverse of a matrix. A^-1 also works | `inv(A)` |
| `trace( )` | Sum of the diagonal, that is also the one of the eigenvalues | `trace(A)` |
| `rank( )` | How many rows do not depend on the other ones | `rank(A)` |
| `rref( )` | The matrix after the elimination of Gauss and Jordan | `rref(A)` |
| `eig( )` | Eigenvalues of a matrix | `eig(A)` |
| `transpose( )` | Changes rows for columns. A^T also works | `transpose(A)` |
| `expm( )` | Exponential of a matrix, as in the solution of x' = A x | `expm(A t)` |

## Exact answers

| Write | What it does | Example |
|---|---|---|
| `solve( )` | All the answers of an equation, with letters. Also of systems, solve(x + y = 3, x - y = 1, x, y), of inequalities, and solve(A, b) for A x = b | `solve(x^2 = p, x)` |
| `dsolve( )` | The function that obeys a differential equation. Write its values at the start, or leave them out to see the constants. Give it a name, f(t) = dsolve(...), to draw it | `dsolve(y'' + 4 y = 0, y(0) = 1, y'(0) = 0)` |
| `simplify( )` | The shortest way to write a formula. It also finds the formula of sums with n and with binomials | `simplify(sum_(k=0)^n k binom(n, k))` |
| `steps( )` | An integral as it is done by hand: the rule of each line, and what it gives | `steps(int x e^x dx)` |
| `series( )` | The powers of x around a point until an order, also with negative ones, where they converge, and the error of cutting them | `series(sin(x), x = 0, 7)` |
| `assume( )` | Says what a letter is, for all the other lines: positive, whole, between two numbers. Formulas are shorter then | `assume(q > 0)` |
| `digits( )` | A number with the digits that you want, until 1000. It is calculated twice, and the digits are the ones where both agree | `digits(pi, 50)` |
| `fit( )` | The letters of a formula that make it pass nearest to some points, each one with its error. T is a table (Edit, Add a table of data) or a matrix | `fit([0, 1; 1, 3; 2, 6; 3, 7], p x + q)` |
| `->` | A value in other units. Also a = 5 mm + 2 cm, and P = (12 V)(3 A). Metres and volts cannot be added | `5 inch -> mm` |

## Transforms and residues

| Write | What it does | Example |
|---|---|---|
| `laplace( )` | Transform of Laplace of a function of t, from 0 to infinity | `laplace(t e^(-2t))` |
| `invlaplace( )` | The function of t whose transform is this one | `invlaplace(1/(s^2 + 1))` |
| `fourier( )` | Transform of Fourier, with e^(-j w t) | `fourier(rect(t))` |
| `invfourier( )` | The function of t whose transform is this one | `invfourier(1/(2 + j w))` |
| `residue( )` | Residue of a function at one of its poles | `residue(e^z/z^3, z = 0)` |
| `oint_(\|z\|=1)` | Integral around a circle in the complex plane. It is 2 pi j by the residues that are inside | `oint_(\|z\|=2) 1/z dz` |

## Several variables

| Write | What it does | Example |
|---|---|---|
| `grad( )` | Gradient: the direction where a function grows faster | `grad(x^2 + y^2)` |
| `div( )` | Divergence: how much a field goes out of each point | `div(F)` |
| `curl( )` | Curl: how much a field turns around each point | `curl(F)` |
| `d/dx, partial` | Partial derivative: the other variables do not change | `d/dx (x^2 y)` |
| `iint` | Double integral in a region, or through a surface | `iint_(x^2+y^2<4) x^2 dA` |
| `iiint` | Triple integral in a volume | `iiint_(x^2+y^2+z^2<4) x^2 dV` |
| `oint` | Line integral along a closed curve | `oint_C F * dr` |
| `oiint` | Flux of a field out of a closed surface | `oiint_S F * dS` |

## Movement

| Write | What it does | Example |
|---|---|---|
| `L = T - U` | The Lagrangian, in Simulate, Equations: the energy of the movement minus the one of the places. The program writes the equations of the letters that have a ', and calculates the movement | `L = 1/2 m x'^2 - 1/2 k x^2` |
| `H = ` | The Hamiltonian: the energy with the momenta p, p_x, p_1... instead of the speeds | `H = p^2/2 - cos(theta)` |
| `Q_x = ` | A force over the coordinate x that is not in L, such as a motor | `Q_x = 2 cos(3t)` |
| `D = ` | Friction, as half of the power that is lost | `D = 1/2 b x'^2` |
| `x^2 + y^2 = l^2` | With a Lagrangian, an equation without speeds is a restriction, as a rod or a wire. Its line shows the force that it needs | `sqrt(x^2 + y^2) = 1` |

## Longer names

| Write | What it does | Example |
|---|---|---|
| `eigenvalues( )` | The numbers k with A v = k v | `eigenvalues(A)` |
| `laplacian( )` | Sum of the second derivatives, as in heat and waves | `laplacian(f)` |
| `lagrange( )` | The largest and the smallest value of a function with restrictions. With = only the border counts, and with <= also what is inside | `lagrange(x y, x^2 + y^2 = 8)` |
| `extrema( )` | Maximums, minimums and saddle points of a function without restrictions | `extrema(x^3 - 3x + y^2)` |

## Colors

| Write | What it does | Example |
|---|---|---|
| `rgb( )` | A color from its red, green and blue, from 0 to 255. Give it to a line in the menu of its icon | `C = rgb(86, 101, 179)` |
| `hsv( )` | A color from its hue in degrees, and its saturation and value from 0 to 1 | `C = hsv(40 x, 1, 1)` |
| `okhsv( )` | Like hsv, but all the hues look as bright | `C = okhsv(45 z, 0.7, 0.95)` |
| `oklab( )` | A color from its light, its green or red, and its blue or yellow, as our eyes see them | `C = oklab(0.7, 0.1, 0.1)` |
| `oklch( )` | A color from its light, its strength and its hue, as our eyes see them | `C = oklch(0.7, 0.1, 90)` |

## Elliptic integrals

| Write | What it does | Example |
|---|---|---|
| `ellipK( )` | Complete integral of the first kind, as in the period of a pendulum. k is the modulus, and not m = k^2 | `ellipK(k)` |
| `ellipE( )` | Integral of the second kind, as in the length of an ellipse | `ellipE(k)` |
| `ellipF( )` | Incomplete integral of the first kind, until an angle phi | `ellipF(phi, k)` |
| `ellipPi( )` | Integral of the third kind | `ellipPi(n, k)` |

## Signs

| Write | What it does | Example |
|---|---|---|
| `=` | Equal | `x^2 + y^2 = 9` |
| `<` | Less than. It draws a region without its border | `y < x` |
| `>` | More than | `y > x` |
| `<=` | Less than or equal. It draws a region with its border | `y <= x` |
| `>=` | More than or equal | `y >= x` |
| `*` | Product. Two vectors give their dot product | `a * b` |
| `:` | In a function with pieces, it goes after each condition | `{x < 0: 1, 2}` |
| `,` | Between the parts of a point, a vector or a function | `(1, 2)` |
