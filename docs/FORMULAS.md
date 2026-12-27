# Exact answers, units, tables and solids

What the program can do with a formula besides drawing it: solve it, integrate it step by step, write its series, solve differential equations, calculate with 50 digits, follow the units, fit a table of data, and cut a solid open. For each one: how to write it, how it works, what it was compared with, and what it cannot do.

Every operation is written in a line of the list. Its answer has several rows, and another line can use it: `f(t) = dsolve(...)` is a function, `r = solve(x^2 = 2, x)` is a list of numbers. The letters of the sliders stay as letters.

## Solve an equation

| Write | What it is |
|---|---|
| `solve(a x^2 + b x + c = 0, x)` | All the answers, with letters. The real ones are also drawn |
| `solve(x + y = 3, x - y = 1, x, y)` | A system. The equations do not have to be lines |
| `solve(sin(x) = 1/2, x)` | Two families of answers, where n is any whole number |
| `solve(x^2 < 5x - 6, x)` | An inequality: 2 < x < 3 |
| `solve(A, b)` | The x of A x = b, as before |

An equation goes through the methods of a book: factors, the formulas of degree 1, 2, 3 and 4, a part that repeats is called u, the function that has x is undone from the outside to the inside, and an x outside and inside of an exponent needs the function of Lambert, `lambertw`. A system loses one unknown each time.

Some of these steps can invent answers, as squaring both sides. So each answer is put back in the equation, with random letters, before it is shown. What has no formula is searched with numbers, and the row says so.

Not possible: the formulas are the general ones, so a letter with a special value, as a = 0 above, needs its own line. A search with numbers can miss an answer that is very far or very near to another one.

## An integral step by step

`steps(int x e^x dx)` or `steps(int_0^pi x sin(x) dx)`. Each row has the rule and what the integral is equal to after it: the table, a sum, a substitution, parts, partial fractions, identities of waves, and a substitution with waves.

How it is checked: the derivative of each line, with the integrals that are still open, must be the function. A rule whose line does not obey is not used. The tests do it with 100 integrals.

Not possible: when these rules are not enough, the last line is of the table of the program, and it says so.

## What a letter is

`assume(a > 0)`, `assume(n integer)`, `assume(0 < r < 1)`, `assume(a > b)`. It is true for all the lines of the list. Then `sqrt(a^2)` is a, `sin(pi n)` is 0, `cos(pi n)` is (-1)^n, and an integral until infinity knows if it has an end. If a slider has a value that does not obey, the line says it.

## Series

`series(sin(x), x = 0, 7)`: the powers of x until 7. It can also start with negative powers, as `series(cos(x)/x^3, x = 0, 4)`, or be around infinity, `series(sqrt(x^2 + x), x = infty, 3)`. Below it there are:

- The interval where the series with all its terms gives the function. It ends at the nearest place of the complex plane where the function is not smooth. That is why `1/(1 + x^2)` only converges for abs(x) < 1, although its curve has nothing special at 1.
- The largest error of cutting it there.

The coefficients are fractions, not decimals. They were compared with the residues, that are the coefficient of 1/x, and with series that are published.

## Differential equations

| Write | What it is |
|---|---|
| `dsolve(y' = -y/2, y(0) = 1)` | The function, with its value at the start |
| `dsolve(y'' + 4y = 0)` | Without values: the answer has the constants C_1 and C_2 |
| `f(t) = dsolve(y'' + a y' + b y = sin(t), y(0) = 0, y'(0) = 0)` | A function to draw, with the sliders a and b |
| `dsolve(x' = y, y' = -x, x(0) = 1, y(0) = 0)` | A system |

It knows linear equations with constant numbers and any side at the right (also switches and deltas), and systems of them. Of first order: linear, separable, of Bernoulli, and of y/t. And the ones of Euler and of Bessel. For a circuit or a spring it also says the natural part, that dies away, and the forced one, that stays.

In Simulate, Equations, each equation that has a formula shows it below its line, and beside the value of now there is the one of the formula. The drawing is calculated with small steps in time, so they are two different ways to get the same number.

How it is checked: the answer is put back in its equation with random letters before it is shown. The tests also compare 60 equations with the steps of Runge and Kutta, and the ones of Simulate at 200 moments: they agree with 6 digits.

Not possible: most equations that are not linear have no formula with known functions. A pendulum with sin(a) is one of them. The steps in time work for all of them.

## Limits of two variables, and sums with n

See [Limits and sums](LIMITS.md).

## Numbers with many digits

`digits(pi, 50)`, `digits(sum_(n=0)^infty 1/n!, 100)`, `digits(int_0^1 x^(-x) dx, 40)`. Up to 1000 digits. The row also shows the normal calculation, and how many of its digits are right when they are not all of them.

It is useful when 16 digits are not enough: `e^(pi sqrt(163))` is 262537412640768743.99999999999925, and with a normal calculation it looks like a whole number.

Everything is calculated twice, the second time with more digits, until both agree. Integrals use the rule of Takahasi and Mori. The functions were compared with values of 50 digits from another program, written in Python with other formulas, and with published constants. The library mpmath, that the plan of this step named, was not used.

Not possible: an integral with 200 digits takes about 12 seconds. A sum that converges slowly, as 1/n^2 term by term, needs one of the formulas that the program knows.

## Units

| Write | What it is |
|---|---|
| `a = 5 mm + 2 cm` | 25 mm. Other lines can use a |
| `5 inch -> mm`, `20 degC -> degF` | The same in another unit. The arrow is typed with - and > |
| `P = (12 V)(3 A)` | 36 W |
| `E = 1/2 m v^2` | In joules, when other lines say m = 2 kg and v = 3 m/s |

Inside, every value is in the units of the SI, and the powers of metre, kilogram, second, ampere, kelvin, mole and candela are followed through the formula. A length and a voltage cannot be added, and `sin(3 m)` or `e^(2 V)` are errors that say why.

A letter can be a unit or a name: m is a metre in `3 m`, and the mass in `1/2 m v^2`. The rule is that a unit goes after a number. A letter with a value, after another letter, is the letter.

How it is checked: with a list of about 50 conversions that are exact by definition, as 1 inch = 25.4 mm.

Not possible: vectors, matrices, curves and the boxes of the simulations have no units. They work in the units that their panel says.

## Tables and curves that fit them

Edit, Add a table of data. Or copy the cells in a spreadsheet and paste them in an empty line. The first column is x and each other one is a group of points; in 3D they are x, y and z. Commas, tabs, spaces or ; can separate the columns, and 1,5 is read as 1.5 when it cannot be two columns.

`fit(T, a x + b)` finds the letters without a value that bring the formula nearest to the points of T, in the sense of the least squares. The button Find a curve, below the table, has the usual ones. The rows are the formula with its numbers, each letter with its error, R^2, and the distance to the points.

The error of a letter is one standard deviation, supposing that the differences are only noise. When two letters do the same, or the data do not decide, there is a note and no error.

The letters that only multiply are calculated exactly for each value of the others, so only the others are searched (Golub and Pereyra). Then the best ones are improved with the steps of Levenberg and Marquardt.

How it is checked: with five problems of nonlinear regression of NIST (Misra1a, DanWood, BoxBOD, Rat42 and Rat43), whose values and errors are certified: they agree with 6 digits, without giving the program any starting value. With the formulas of a book for a line. And with data made from a known formula and noise, where the letters come back within their errors.

Not possible: a search can end in a formula that is good but not the best one, above all with waves and few points. Errors of x, and points with different weights, are not used.

## Solids in 3D

`x^2 + y^2 + z^2 < 9` in 3D is the inside of a ball. It can have restrictions, `z < 4 - x^2 - y^2 {z > 0}`, several conditions, `R = {x > 0, y > 0, z > 0, x + y + z < 1}`, or two sides, `4 < x^2 + y^2 + z^2 < 9`.

Below the line there are its volume and its centre, and Cut open takes away the half that is nearer to you, with a plane where x, y or z is constant. Its place can use a slider. The faces that were cut are lighter.

The volume is calculated with small boxes: intervals of the formula say which ones are completely inside or outside, only the others are divided again, and in the last ones four lines look for the place of the surface. A solid that goes on without end has no volume, and the row says it. For an exact value write the integral, `iiint_R 1 dV`.

Stems also exist in 3D. `stem_(n=0)^9 f(n)` goes up from the x axis, with complex values the real part goes along y and the imaginary one along z, and `stem_(n=0)^5 stem_(m=0)^5 f(n, m)` stands on the plane.

How it is checked: 18 solids with an exact volume, boxes turned at random, and `iiint` of the program, that uses other methods. The volumes agree with 4 digits or more.

Not possible: very thin walls can be lost in the drawing when the view is far. The materials have their own solids, that are made of bricks.
