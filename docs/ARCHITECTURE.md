# How the code is organized

This page is for the ones that want to read the code, change it, or add something. The first part is written by hand. The list of files comes from the first comment of each file.

- [The three libraries](#the-three-libraries)
- [From a text to the screen](#from-a-text-to-the-screen)
- [Long calculations](#long-calculations)
- [What is written inside of the program](#what-is-written-inside-of-the-program)
- [Where to add something](#where-to-add-something)
- [How the code is written](#how-the-code-is-written)
- [All the files](#all-the-files)

## The three libraries

```mermaid
flowchart TB
    program["<b>The program</b><br/>main.cpp, ui, render<br/>windows, OpenGL"] --> document["<b>document</b><br/>document, figure, explain<br/>the list of lines and what each one means"]
    document --> calculator["<b>calculator</b><br/>base, language, algebra, numeric, drawing, physics<br/>everything that calculates"]
    tests["<b>tests</b>"] --> document
```

A library only uses the ones below it. So `calculator` and `document` do not know that there is a window, and the tests open none.

Inside of `calculator`, the folders that are more general come first: `base`, `language`, `algebra`, `numeric`, `drawing`, and then `physics`. There are exceptions, and they are on purpose. The evaluator of `language` asks `algebra` for the derivative of a function, and `algebra` asks `numeric` for the value of what has no formula. The folders of `physics` share some shapes and materials too.

Each file says at its start what it does. The headers (`.h`) have what the other files can use, with the method and where it comes from. When a subject has several files, what only they share is in a header with `parts` in its name, such as [sums_parts.h](../src/algebra/sums_parts.h), and nobody else includes it.

## From a text to the screen

What happens with the line `y = a sin(x)`:

1. **The formula editor**, [mathfield.cpp](../src/document/mathfield.cpp), keeps a tree of pieces while you type, and gives LaTeX.
2. **The parser**, [parser.cpp](../src/language/parser.cpp), changes that LaTeX into plain signs, and then into a tree of operations.
3. **The graph**, [graph.cpp](../src/document/graph.cpp), looks at all the lines, because `a` can be a slider and `f` a function of another line. Then [graph_meaning.cpp](../src/document/graph_meaning.cpp) decides what the line is: a curve, a region, a surface, an equation...
4. If it has a derivative, an integral, a sum or a limit, **the algebra** looks for its formula, starting at [symbolic.cpp](../src/algebra/symbolic.cpp). There, expressions are always simplified, and each different one exists only once in memory. So to compare two of them is to compare two pointers.
5. To draw it, [shader_code.cpp](../src/language/shader_code.cpp) writes the tree as code of the graphics card, and [renderer_2d.cpp](../src/render/renderer_2d.cpp) puts it in one of the programs of `res/shaders`. A slider is a number that is sent to that program, so nothing is compiled again when it moves.
6. To know a value, such as the coordinates under the mouse, [evaluator.cpp](../src/language/evaluator.cpp) calculates the same tree with the processor and 64 bits. For many values at the same time there is a list of steps, [tape.cpp](../src/language/tape.cpp). It also gives the range of a function in a whole region, and that is how a graph knows which parts of the screen are empty.

A line whose answer has several rows, such as `solve(...)`, goes to [answers.cpp](../src/algebra/answers.cpp). A window of steps does the calculation of the line again in [explain](../src/explain/explain.cpp), but slowly and writing each step. The tests check that both give the same answer.

A simulation is a **request** and a **picture**. The request has the lines and the options, and a text that is equal only if the result is equal. The picture has what is drawn and the numbers of the panel. There is one file for the calculation in `physics`, one for its panel in `ui`, and the same drawing for all of them in `render`.

## Long calculations

The window never waits. It has a budget of steps for each frame, [background.h](../src/base/background.h), and what needs more goes to another thread as a `Job`. The line shows a wheel until it is ready.

The simulations use [newest.h](../src/base/newest.h): only the last request matters, so when an option changes, the calculation of before is cancelled. A calculation can send a picture that is not finished, and then a better one.

The loops that take most of the time, the `*kernel*.cpp`, are compiled twice: for any processor, and for the ones with AVX2. The program chooses when it starts.

## What is written inside of the program

The `.exe` needs no other files. When it is built, the scripts of `cmake/` put inside of it:

| Folder | What it has |
|---|---|
| [res/shaders](../res/shaders) | The programs of the graphics card |
| [res/fonts](../res/fonts) | The letters of LaTeX, for the figures |
| [res/methods](../res/methods) | The texts of the window **How it works** |
| [examples](../examples) | The examples, if their folder is not next to the program |

The texts of the tooltips are in [help.cpp](../src/document/help.cpp). The window **Help** and three pages of these docs use the same ones.

## Where to add something

**A function**, such as `besselJ`. Its values with the processor and its number of arguments are in [builtins.cpp](../src/language/builtins.cpp), and its code for the graphics card in [shader_code.cpp](../src/language/shader_code.cpp). If it has a derivative with a formula, it goes in `derive` of [algebra.cpp](../src/algebra/algebra.cpp). Then its text in [help.cpp](../src/document/help.cpp), and its button in [ui.cpp](../src/ui/ui.cpp).

**An operation with an answer of several rows**, such as `solve`: [answers.cpp](../src/algebra/answers.cpp).

**A method and its steps**. Write its text in a file of [res/methods](../res/methods): the idea, the steps, what it cannot do, its history and its source. If its steps can be done with the numbers of a line, they go in the file of [explain](../src/explain) of that subject, and [explain.cpp](../src/explain/explain.cpp) chooses when.

**An option of a simulation**. A member of its struct of options in `physics`, which also writes it in the file of the graph and in the text that says if the result is equal. Then its row in the panel, in `ui`, and its text in [help.cpp](../src/document/help.cpp).

**A simulation**. A request, a picture and a function that solves it, as in [line.h](../src/physics/fields/line.h), which is the shortest one. What it reads from the list goes in a file such as [graph_line.cpp](../src/document/graph_line.cpp), and its panel in one such as [line.cpp](../src/ui/line.cpp).

**An example**. Save it from the program in a folder of `examples`, and write in its first lines, with `#`, what it shows and how to check it.

**A test**. Each file `tests/test_x.cpp` is a program, and its line is in [tests/CMakeLists.txt](../tests/CMakeLists.txt). The best ones compare with something that was not made with this program: a formula, a table, a measurement or another program.

After changing a text, a method, an example or the first comment of a file, run `python docs/make.py`. It writes the pages again.

## How the code is written

- C++17, without exceptions as an answer: what cannot be done says why in a text that the user can read.
- A comment says why, or what is not seen in the code: the method, its units, what was measured. The history of the changes is in git and not in the comments.
- The names are complete words. The texts of the user are in simple English.
- The imaginary unit is `j`, as in electrical engineering.
- Each method says who published it. If a result was compared with another program or with a measurement, the page of that subject says how much they differ.

## All the files

<!-- The files. docs/make.py writes them from the first comment of each one -->

### base

What has nothing to do with mathematics.

| File | What it does |
|---|---|
| [background.cpp](../src/base/background.cpp), [background.h](../src/base/background.h) | Work in other threads. The window never waits for a long calculation: it has a budget, and when it is over the same calculation starts again as a Job, with less priority and without a limit |
| [common.h](../src/base/common.h) | Headers that most of the files use |
| [compress.cpp](../src/base/compress.cpp), [compress.h](../src/base/compress.h) | The packing that PDF and PNG use: zlib, RFC 1950 and 1951 |
| [newest.h](../src/base/newest.h) | Calculates the picture of the last request in another thread |

### language

The text that the user writes becomes a tree, and the tree becomes a value or code for the graphics card.

| File | What it does |
|---|---|
| [builtins.cpp](../src/language/builtins.cpp), [builtins.h](../src/language/builtins.h) | What the parser, the evaluator and the translator for the graphics card share |
| [evaluator.cpp](../src/language/evaluator.cpp) | The value of an expression, with the processor and 64 bits |
| [expression.h](../src/language/expression.h) | Text typed by the user -> syntax tree -> GLSL code (GPU) or a number (CPU) |
| [kernels.cpp](../src/language/kernels.cpp) | The loops that calculate a list of steps, see tape.h |
| [nodes.cpp](../src/language/nodes.cpp) | Tools for the trees of expressions: to make them, to look for the letters that they have, and to change a part of them |
| [parser.cpp](../src/language/parser.cpp) | The text that the user writes, or its LaTeX, becomes a tree |
| [period.cpp](../src/language/period.cpp) | The period of functions such as a Fourier series |
| [shader_code.cpp](../src/language/shader_code.cpp) | An expression becomes code for the graphics card (GLSL), which draws it |
| [tape.cpp](../src/language/tape.cpp), [tape.h](../src/language/tape.h) | An expression as a list of steps, for many points at the same time |
| [units.cpp](../src/language/units.cpp), [units.h](../src/language/units.h) | Numbers with units: 5 mm + 2 cm, and an error when metres are added to volts |

### algebra

Exact mathematics, with letters: derivatives, integrals, limits, sums, equations, transforms and vectors.

| File | What it does |
|---|---|
| [algebra.cpp](../src/algebra/algebra.cpp), [algebra.h](../src/algebra/algebra.h) | Expressions for symbolic mathematics |
| [answers.cpp](../src/algebra/answers.cpp), [answers.h](../src/algebra/answers.h) | The operations of the list whose answer has several rows, such as solve(x^2 = 4, x) |
| [facts.cpp](../src/algebra/facts.cpp), [facts.h](../src/algebra/facts.h) | What the lines assume(n, integer) and assume(a > 0) say about the letters |
| [impulses.cpp](../src/algebra/impulses.cpp), [impulses.h](../src/algebra/impulses.h) | The delta of Dirac, delta(t). It is not a function with values, so it is never calculated with numbers: an integral takes it out with int f(t) delta(t - a) dt = f(a), and a graph draws it as an arrow with the height of its area |
| [integrals.cpp](../src/algebra/integrals.cpp), [integrals.h](../src/algebra/integrals.h) | The integrals, for the files of this folder |
| [integrals_limits.cpp](../src/algebra/integrals_limits.cpp) | Integrals that only have an answer with limits, such as int_0^infty e^(-x^2) dx, and the ones with limits in general |
| [latex.cpp](../src/algebra/latex.cpp) | An expression as LaTeX, in the order of a book: 2 pi a x^2 sqrt(x) e^x sin(x) |
| [limit.cpp](../src/algebra/limit.cpp), [limit.h](../src/algebra/limit.h) | Limits, from the right, from the left or from both sides |
| [limit_many.cpp](../src/algebra/limit_many.cpp) | Limits of several variables. A limit must be the same along every path, so two paths with different results show that there is none |
| [modular.h](../src/algebra/modular.h) | Whole numbers modulo the prime 2^61 - 1, and the value of an expression with them |
| [ode.cpp](../src/algebra/ode.cpp), [ode.h](../src/algebra/ode.h) | Differential equations with a formula |
| [polynomials.cpp](../src/algebra/polynomials.cpp) | Polynomials with fractions, and the numbers modulo the prime 2^61 - 1 |
| [power_series.cpp](../src/algebra/power_series.cpp), [power_series.h](../src/algebra/power_series.h) | The series of Taylor and of Laurent of an expression around a point: c0 + c1 (x - a) + c2 (x - a)^2 + ... |
| [question.h](../src/algebra/question.h) | What an operation was asked, when the names of the other lines are already replaced |
| [series.cpp](../src/algebra/series.cpp), [series.h](../src/algebra/series.h) | Sums whose terms are waves and exponentials of the index, such as the answer of a filter to the pulses of a switched converter |
| [solve.cpp](../src/algebra/solve.cpp), [solve.h](../src/algebra/solve.h) | The answers of equations, of systems of them and of inequalities |
| [steps.cpp](../src/algebra/steps.cpp), [steps.h](../src/algebra/steps.h) | An integral as it is done by hand, line by line, with the rule of each one |
| [sums.cpp](../src/algebra/sums.cpp), [sums.h](../src/algebra/sums.h) | Sums and products with a formula, also without an end, and whether they converge |
| [sums_endless.cpp](../src/algebra/sums_endless.cpp) | The value of a sum without an end: fractions, waves over powers (the Fourier series of books), hypergeometric series, and powers |
| [sums_finite.cpp](../src/algebra/sums_finite.cpp) | Sums with a last term. Gosper finds the T whose steps are the terms, and Zeilberger a recurrence for the sums of binomials |
| [sums_numbers.cpp](../src/algebra/sums_numbers.cpp) | zeta, harmonic, polylog and lambertw: their exact values, and with numbers |
| [sums_parts.h](../src/algebra/sums_parts.h) | What the files of the sums share |
| [symbolic.cpp](../src/algebra/symbolic.cpp), [symbolic.h](../src/algebra/symbolic.h) | Exact derivatives and integrals |
| [transforms.cpp](../src/algebra/transforms.cpp), [transforms.h](../src/algebra/transforms.h) | Transforms of Laplace and Fourier, residues and integrals around a circle of the complex plane |
| [vectors.cpp](../src/algebra/vectors.cpp), [vectors.h](../src/algebra/vectors.h) | Vectors, matrices and calculus with several variables |
| [vectors_calculus.cpp](../src/algebra/vectors_calculus.cpp) | Derivatives with several variables: gradient, divergence, curl, laplacian, jacobian and hessian, in any of the usual coordinates |
| [vectors_integrals.cpp](../src/algebra/vectors_integrals.cpp) | Integrals over a curve, a surface or a region become integrals with limits |
| [vectors_parts.h](../src/algebra/vectors_parts.h) | What the files of the vectors share |

### numeric

Mathematics with numbers.

| File | What it does |
|---|---|
| [digits.cpp](../src/numeric/digits.cpp), [digits.h](../src/numeric/digits.h) | Numbers with as many digits as are asked for, to check a formula where the 16 digits of the processor are not enough |
| [fit.cpp](../src/numeric/fit.cpp), [fit.h](../src/numeric/fit.h) | Tables of data, and the formula that is nearest to them |
| [matrices.cpp](../src/numeric/matrices.cpp), [matrices.h](../src/numeric/matrices.h) | Numerical linear algebra, with the library Eigen |
| [matrices_complex.cpp](../src/numeric/matrices_complex.cpp) | The operations of matrices.h with complex numbers, and which of both is used |
| [matrices_parts.h](../src/numeric/matrices_parts.h) | The operations of matrices.h for one kind of number |
| [optimize.cpp](../src/numeric/optimize.cpp), [optimize.h](../src/numeric/optimize.h) | Maximums and minimums with the multipliers of Lagrange |
| [region3d.cpp](../src/numeric/region3d.cpp), [region3d.h](../src/numeric/region3d.h) | The size of a solid region, F(x, y, z) < 0 |

### drawing

What the graphs need to know before they are drawn.

| File | What it does |
|---|---|
| [colors.cpp](../src/drawing/colors.cpp), [colors.h](../src/drawing/colors.h) | Colors written by the user, such as C = rgb(86, 101, 179) |
| [dashes.cpp](../src/drawing/dashes.cpp), [dashes.h](../src/drawing/dashes.h) | Dashed and dotted lines. The graphics card draws a curve point by point and does not know its length, so the processor follows the line and gives each piece the length that there is before it |
| [intersections.cpp](../src/drawing/intersections.cpp), [intersections.h](../src/drawing/intersections.h) | The curves where two surfaces cross |
| [regions.cpp](../src/drawing/regions.cpp), [regions.h](../src/drawing/regions.h) | Parts of the graph of F = 0 that need to be drawn |
| [shapes.cpp](../src/drawing/shapes.cpp), [shapes.h](../src/drawing/shapes.h) | Points, curves and surfaces that are written with their coordinates, such as (cos(t), sin(t)), r = 1 + cos(theta) or rho = 2 + cos(3 phi) |

### physics/equations

Equations that evolve in time, and movements from their energies.

| File | What it does |
|---|---|
| [mechanics.cpp](../src/physics/equations/mechanics.cpp), [mechanics.h](../src/physics/equations/mechanics.h) | The movement of a system from only one function: its Lagrangian L(q, q', t), or its Hamiltonian H(q, p, t) |
| [simulation.cpp](../src/physics/equations/simulation.cpp), [simulation.h](../src/physics/equations/simulation.h) | Equations that evolve in time: ordinary ones, such as a'' = -9.8 sin(a), and partial ones, such as u_t = 0.1 u_xx, in one, two or three dimensions |

### physics/fields

Wires, antennas, lines of transmission, and waves in the space.

| File | What it does |
|---|---|
| [antenna.cpp](../src/physics/fields/antenna.cpp), [antenna.h](../src/physics/fields/antenna.h) | Antennas made of thin wires, with the method of moments |
| [line.cpp](../src/physics/fields/line.cpp), [line.h](../src/physics/fields/line.h) | A transmission line: a source with its resistance, a line whose impedance can change along it, Z(x), a stub, and a load. x goes from the source, 0, to the load |
| [magnetic.cpp](../src/physics/fields/magnetic.cpp), [magnetic.h](../src/physics/fields/magnetic.h) | Magnetic field of wires in the air, with the law of Biot and Savart |
| [magnetic_kernel.cpp](../src/physics/fields/magnetic_kernel.cpp) | The sum over all the segments of the wires, which is almost all the time of the magnetic field |
| [yee.cpp](../src/physics/fields/yee.cpp), [yee.h](../src/physics/fields/yee.h) | Electromagnetic waves in 3D, of one frequency, with the grid of K. Yee (1966) |

### physics/fem

The pieces of the plane: magnetic and electric fields, heat, waves, and solids that bend.

| File | What it does |
|---|---|
| [bend.cpp](../src/physics/fem/bend.cpp), [bend.h](../src/physics/fem/bend.h) | Solids that bend, in the plane: how much they move, their stresses, how they vibrate, and their movement with the time |
| [bend_wind.cpp](../src/physics/fem/bend_wind.cpp) | The wind that pushes the solids: the equations of Navier and Stokes in the plane, for a flow that does not change |
| [bending.cpp](../src/physics/fem/bending.cpp) | The pieces of the list as solids that bend, with the heat and the fields that push them |
| [fem.cpp](../src/physics/fem/fem.cpp), [fem.h](../src/physics/fem/fem.h) | Finite elements in the plane: magnetic fields, electric fields and heat, for a section that is the same along z, or for a shape that turns around the axis y |
| [fem_parts.h](../src/physics/fem/fem_parts.h) | What fem.cpp and waves.cpp share: the triangle of second order, the matrix, and the last steps of a solution |
| [fem_solver.h](../src/physics/fem/fem_solver.h) | The equations of a mesh for magnetic fields, electric fields and heat. fem.cpp uses it for results that do not change, or that have one frequency, and fem_time.cpp for the ones that change with time |
| [fem_time.cpp](../src/physics/fem/fem_time.cpp) | Magnetic fields and heat that change with time, with iron that saturates at each moment |
| [materials.cpp](../src/physics/fem/materials.cpp), [materials.h](../src/physics/fem/materials.h) | The part of the program where the regions of the plane, such as 1 < x < 3 {0 < y < 2}, are pieces of a material |
| [mesh.cpp](../src/physics/fem/mesh.cpp), [mesh.h](../src/physics/fem/mesh.h) | Triangles that follow the borders of any shape in the plane |
| [waves.cpp](../src/physics/fem/waves.cpp) | Electromagnetic waves of one frequency in the plane, with the triangles of fem.h |

### physics/solid

The parts in the space: cores, coils and magnets, their circuit, and what heats them.

| File | What it does |
|---|---|
| [build.cpp](../src/physics/solid/build.cpp), [build.h](../src/physics/solid/build.h) | Parts that are built with their sizes: cores, blocks, cylinders and coils |
| [design.cpp](../src/physics/solid/design.cpp), [design.h](../src/physics/solid/design.h) | The circuit of a transformer or of an inductor, from its field in 3D: what goes in a simulator of circuits |
| [solid.cpp](../src/physics/solid/solid.cpp), [solid.h](../src/physics/solid/solid.h) | The parts in 3D: their magnetic field, and what is drawn of any study of them |
| [solid_air.cpp](../src/physics/solid/solid_air.cpp) | The study of the air of the parts: from their shapes to the bricks of flow.h, and back to what is drawn |
| [solid_currents.cpp](../src/physics/solid/solid_currents.cpp), [solid_currents.h](../src/physics/solid/solid_currents.h) | Currents that an alternating field induces in solid metals, on the bricks of solid.h |
| [solid_heat.cpp](../src/physics/solid/solid_heat.cpp), [solid_heat.h](../src/physics/solid/solid_heat.h) | The equations of the heat in 3D, for solid_heat.cpp and solid_time.cpp |
| [solid_matrix.h](../src/physics/solid/solid_matrix.h) | Equations of the bricks: each point is only joined to its six neighbours |
| [solid_results.cpp](../src/physics/solid/solid_results.cpp) | What is calculated from the field in 3D: the coils, the energy, the losses and the forces |
| [solid_solver.h](../src/physics/solid/solid_solver.h) | The equations of the magnetic field in 3D, for solid.cpp (constant, or at one frequency), solid_time.cpp and solid_results.cpp |
| [solid_time.cpp](../src/physics/solid/solid_time.cpp) | The parts in 3D while something changes: currents that are switched on, metals that oppose to it, iron that saturates, and temperatures |
| [solid_waves.cpp](../src/physics/solid/solid_waves.cpp) | The parts of build.h with a wave, or as antennas: it prepares the grid of yee.h, and gives its result as the one of solid.h |
| [wire.cpp](../src/physics/solid/wire.cpp), [wire.h](../src/physics/solid/wire.h) | Round wires of a coil: their gauge, how the turns are placed, and what they lose when the current alternates |

### physics/air

Air that moves: the final state, and the films of smoke.

| File | What it does |
|---|---|
| [flow.cpp](../src/physics/air/flow.cpp), [flow.h](../src/physics/air/flow.h) | Air that moves, and the heat that it takes from solid bodies |
| [gas.cpp](../src/physics/air/gas.cpp), [gas.h](../src/physics/air/gas.h) | A gas that can be compressed, with the complete equations of Navier and Stokes: slow smoke, hot air that goes up, sound and shock waves |
| [gas_film.cpp](../src/physics/air/gas_film.cpp), [gas_film.h](../src/physics/air/gas_film.h) | What a gas did, saved in a file: a picture of each moment, that is added when it is calculated |
| [gas_heat.cpp](../src/physics/air/gas_heat.cpp), [gas_heat.h](../src/physics/air/gas_heat.h) | The temperature inside of the solids of a gas, in its same bricks: they conduct, some of them produce heat, and their surfaces radiate and take the light of the sun |
| [gas_kernel.cpp](../src/physics/air/gas_kernel.cpp), [gas_kernel.h](../src/physics/air/gas_kernel.h) | The loops of gas.cpp. All of them work on a row of bricks along x, with several at a time |
| [gas_room.cpp](../src/physics/air/gas_room.cpp), [gas_room.h](../src/physics/air/gas_room.h) | The pieces of the graph as the walls and the sources of a gas |
| [gas_view.h](../src/physics/air/gas_view.h) | What the graphics card draws of a gas, see Gas.shader (in the plane) and Cloud.shader (in the space) |
| [radiation.cpp](../src/physics/air/radiation.cpp), [radiation.h](../src/physics/air/radiation.h) | Heat that goes from one surface to another one as light that is not seen |

### physics/quantum

One particle.

| File | What it does |
|---|---|
| [packet.cpp](../src/physics/quantum/packet.cpp) | A packet that moves in a square, step by step: j hbar u_t = -K laplacian(u) + V u |
| [quantum.cpp](../src/physics/quantum/quantum.cpp), [quantum.h](../src/physics/quantum/quantum.h) | The equation of Schrodinger for one particle: -K laplacian(u) + V u = E u, with K = hbar^2 / (2 m) |

### physics/motor

A stepper motor and its drive.

| File | What it does |
|---|---|
| [motor.cpp](../src/physics/motor/motor.cpp), [motor.h](../src/physics/motor/motor.h) | A hybrid stepper motor, such as the NEMA 17 of a 3D printer: two coils, 8 poles with teeth, and a rotor with a magnet between two wheels of 50 teeth, where one is turned half a tooth from the other one |
| [motor_drive.cpp](../src/physics/motor/motor_drive.cpp) | How a stepper motor moves with its drive: the currents, the rotor and its load |
| [tooth.cpp](../src/physics/motor/tooth.cpp), [tooth.h](../src/physics/motor/tooth.h) | The iron and the air between a tooth of the stator and one of the rotor, with finite elements |
| [tooth_table.h](../src/physics/motor/tooth_table.h) | Made by "tests_motor table". The flux of the tooth of the motors of the list, see ToothTable::make |

### document

The graph: a list of lines, what each one means, and the file where it is saved.

| File | What it does |
|---|---|
| [graph.cpp](../src/document/graph.cpp), [graph.h](../src/document/graph.h) | The graph: the list of lines, what each one is, and the options of the simulations |
| [graph_file.cpp](../src/document/graph_file.cpp) | The file of a graph (.graph), which is also the one of each example: a line of text for each thing |
| [graph_line.cpp](../src/document/graph_line.cpp) | What the list says about a transmission line: its impedance Z(x) and its source V(t) |
| [graph_materials.cpp](../src/document/graph_materials.cpp) | The regions of the list as pieces of a material |
| [graph_meaning.cpp](../src/document/graph_meaning.cpp) | What a line draws, after its names are known: a curve, a region, a surface, a solid... and its code for the graphics card |
| [graph_motor.cpp](../src/document/graph_motor.cpp) | What the list says about a stepper motor: the shape of its currents A(u) and B(u), the movement theta(t) and the load M(t) |
| [graph_parts.h](../src/document/graph_parts.h) | What the files graph*.cpp share. Nobody else uses it |
| [graph_quantum.cpp](../src/document/graph_quantum.cpp) | What the list says about a quantum particle: its potential V |
| [graph_simulation.cpp](../src/document/graph_simulation.cpp) | The lines of the list as equations that evolve in time |
| [graph_sliders.cpp](../src/document/graph_sliders.cpp) | Sliders: their value, their limits and their movement |
| [graph_style.cpp](../src/document/graph_style.cpp) | Colors, widths and opacity of the lines, that can be written with the names of other lines |
| [graph_units.cpp](../src/document/graph_units.cpp) | The lines with units: a = 5 mm + 2 cm, P = V I and 5 inch -> mm |
| [graph_vectors.cpp](../src/document/graph_vectors.cpp) | Vectors, matrices and tables of the list, and the lines whose answer has several rows: solve, fit, lagrange... |
| [help.cpp](../src/document/help.cpp), [help.h](../src/document/help.h) | What each row of the options does, and each function |
| [math_layout.cpp](../src/document/math_layout.cpp), [math_layout.h](../src/document/math_layout.h) | The places of the pieces of a formula: fractions, roots, limits of a sum... |
| [mathfield.cpp](../src/document/mathfield.cpp), [mathfield.h](../src/document/mathfield.h) | Editor of one formula. It keeps a tree, so a fraction is drawn while it is being typed |
| [points.cpp](../src/document/points.cpp), [points.h](../src/document/points.h) | Points of interest of a curve: where it crosses the axes and the other curves, its maximums and its minimums |
| [settings.cpp](../src/document/settings.cpp), [settings.h](../src/document/settings.h) | What the user chooses in the window Settings, and the last place of the windows |
| [theme.cpp](../src/document/theme.cpp), [theme.h](../src/document/theme.h) | The colors of the interface, of the graph and of the formulas |

### figure

The graph on paper: PDF, SVG, PNG, and LaTeX.

| File | What it does |
|---|---|
| [axes.cpp](../src/figure/axes.cpp) | The numbers of an axis: where they are, and how they are written |
| [collect.cpp](../src/figure/collect.cpp), [collect.h](../src/figure/collect.h) | The lines, the regions and the points of a graph in 2D, as numbers and not as pixels, for a figure |
| [figure.cpp](../src/figure/figure.cpp), [figure.h](../src/figure/figure.h) | A figure for a document: what the user chose (Options), what there is to draw (Data) and the drawing on paper (Page) |
| [fonts.h](../src/figure/fonts.h) | The letters of LaTeX, inside of the program |
| [layout.cpp](../src/figure/layout.cpp) | From the options and the data of a figure to its drawing on paper |
| [letters.cpp](../src/figure/letters.cpp), [letters.h](../src/figure/letters.h) | A text with formulas between $, as in LaTeX, written with the letters of LaTeX |
| [page.h](../src/figure/page.h) | A drawing on paper: lines, regions, texts and images, in points (1/72 of an inch) from the lower left corner. figure.h makes it, and write.h writes it as PDF, SVG, PNG or LaTeX |
| [pgfplots.cpp](../src/figure/pgfplots.cpp) | The figure as code of PGFPlots (C. Feuersaenger), for the ones that want to change it inside of their document |
| [write.cpp](../src/figure/write.cpp), [write.h](../src/figure/write.h) | The files of a figure: PDF, SVG, PNG, and the ones of LaTeX |

### explain

The steps of an answer with its own numbers, and the texts about the methods.

| File | What it does |
|---|---|
| [calculus.cpp](../src/explain/calculus.cpp) | Derivatives, integrals and series of powers |
| [changes.cpp](../src/explain/changes.cpp) | Differential equations, their steps in time, fits, and numbers with many digits |
| [equations.cpp](../src/explain/equations.cpp) | solve(...) with one letter: formulas, undoing the functions, and the searches with numbers |
| [explain.cpp](../src/explain/explain.cpp), [explain.h](../src/explain/explain.h) | What was done to answer a line, by hand, with its own numbers |
| [limits.cpp](../src/explain/limits.cpp) | Limits, sums, transforms and residues |
| [matrices.cpp](../src/explain/matrices.cpp) | det, inv, rref, eigenvalues, singular values, products of vectors... |
| [methods.cpp](../src/explain/methods.cpp), [methods.h](../src/explain/methods.h) | The methods that the program uses, in words: the idea, its steps, what it cannot do, who invented it, and where that is written |
| [parts.h](../src/explain/parts.h) | The explanations of each subject |
| [several.cpp](../src/explain/several.cpp) | With several letters: gradients, divergence, curl, extremes, and integrals over curves and surfaces |
| [systems.cpp](../src/explain/systems.cpp) | solve(...) with several letters: Gauss when it is linear, and if not substitution and Newton-Raphson |
| [tools.cpp](../src/explain/tools.cpp), [tools.h](../src/explain/tools.h) | What all the explanations share. Only for the files of explain/ |
| [worked.h](../src/explain/worked.h) | What the algorithms do with the numbers of a line, step by step |

### render

The graph on the screen, with OpenGL.

| File | What it does |
|---|---|
| [gl_debug.cpp](../src/render/gl_debug.cpp), [gl_debug.h](../src/render/gl_debug.h) | Checks each call to OpenGL when the program is built as Debug |
| [renderer.cpp](../src/render/renderer.cpp), [renderer.h](../src/render/renderer.h) | Draws the graph with the graphics card |
| [renderer_2d.cpp](../src/render/renderer_2d.cpp) | The drawing of the plane: grid, regions, curves, dashes and points |
| [renderer_3d.cpp](../src/render/renderer_3d.cpp) | The drawing of the space: surfaces, solids, curves, arrows, fields and meshes |
| [renderer_gas.cpp](../src/render/renderer_gas.cpp) | A gas between two pictures of its film, in the plane and in the space |
| [renderer_parts.h](../src/render/renderer_parts.h) | What the files renderer*.cpp share |
| [shader.cpp](../src/render/shader.cpp), [shader.h](../src/render/shader.h) | The programs of the graphics card, from the files of res/shaders |
| [view.cpp](../src/render/view.cpp) | The part of the graph that is visible, in 2D and in 3D, and the numbers of the axes |

### ui

The windows, with Dear ImGui.

| File | What it does |
|---|---|
| [antenna.cpp](../src/ui/antenna.cpp) | The part of the interface that is only for the antennas: their options, the sources, the results, and the drawing of the gain and of the field |
| [bend.cpp](../src/ui/bend.cpp) | The part of the interface that is only for solids that bend: their options, their results and their drawing |
| [build.cpp](../src/ui/build.cpp) | The part of the interface where cores, coils and magnets are built with their sizes, and what is only for them in 3D |
| [cuts.cpp](../src/ui/cuts.cpp) | The part of the interface that is only for the straight cuts: lines that measure the field, and the graph of what they find |
| [design.cpp](../src/ui/design.cpp) | The circuit of a transformer or of an inductor: its drawing, its values and the text for SPICE |
| [field.cpp](../src/ui/field.cpp) | The part of the interface that is only for the magnetic field: its options, the currents of the wires and what is measured |
| [figure_data.cpp](../src/ui/figure_data.cpp) | What the figures have to draw: the graph, and each one of the other plots of the program, as numbers and with the names of its axes |
| [figure_window.cpp](../src/ui/figure_window.cpp) | The window "Figure": the graph, or another plot of the program, as it will be in a document, with the options that PGFPlots has |
| [file_menu.cpp](../src/ui/file_menu.cpp) | The menus at the top, the files of the user and the examples, and the Help window |
| [files.cpp](../src/ui/files.cpp), [files.h](../src/ui/files.h) | The files of the user, the examples, and the windows of the system that choose a file |
| [gas.cpp](../src/ui/gas.cpp) | The part of the interface that is for the smoke: what is calculated, how it advances, and the film |
| [how_window.cpp](../src/ui/how_window.cpp) | The window "How it works": the steps of a line with its own numbers, and the methods of the program with their history |
| [line.cpp](../src/ui/line.cpp) | The part of the interface that is only for a transmission line |
| [list.cpp](../src/ui/list.cpp) | The list of expressions: each line, its slider, its result and the menu of its style |
| [materials.cpp](../src/ui/materials.cpp) | The part of the interface that is only for the pieces of a material: their options, the results and the colors of the field |
| [math_view.cpp](../src/ui/math_view.cpp), [math_view.h](../src/ui/math_view.h) | Draws the formulas of MathField: fractions, roots, limits of a sum... |
| [monitor.cpp](../src/ui/monitor.cpp), [monitor.h](../src/ui/monitor.h) | What the program and the computer are using |
| [motor.cpp](../src/ui/motor.cpp) | The part of the interface that is only for a stepper motor |
| [performance.cpp](../src/ui/performance.cpp) | Speed of the program, what it uses, and a test that moves a slider to compare two versions of a graph |
| [quantum.cpp](../src/ui/quantum.cpp) | The part of the interface that is only for a quantum particle: its states, packets and atoms |
| [settings_window.cpp](../src/ui/settings_window.cpp) | The Settings window: pages on the left and a tile for each setting |
| [simulation.cpp](../src/ui/simulation.cpp) | The part of the interface that is only for the equations that evolve in time: their options, their values at the start and at the ends, the time, and the drawing |
| [table.cpp](../src/ui/table.cpp) | The line of a table of data, and how a solid region is cut open |
| [tools.h](../src/ui/tools.h) | What the files of the interface share: colors, tooltips and texts |
| [ui.cpp](../src/ui/ui.cpp), [ui.h](../src/ui/ui.h) | The interface. Its functions are in the other files of this folder, one for each window or study |
| [windows.cpp](../src/ui/windows.cpp) | The windows of the interface: they can be moved, joined in tabs, resized and closed |

### tests

Each one is a program that compares the results with something that is known. [CMakeLists.txt](../tests/CMakeLists.txt) says how to run them.

| File | What it does |
|---|---|
| [test_air.cpp](../tests/test_air.cpp) | The study of the air of the program: from the parts to the results |
| [test_antenna.cpp](../tests/test_antenna.cpp) | Antennas of thin wires, against the values of books and the conservation of the energy. cmake --build build --target tests_antenna |
| [test_bend.cpp](../tests/test_bend.cpp) | Solids that bend, against formulas |
| [test_build.cpp](../tests/test_build.cpp) | The parts that are built with their sizes, and the magnetic field in 3D, against formulas, against the wires and against the elements in 2D. cmake --build build --target tests_build |
| [test_design.cpp](../tests/test_design.cpp) | Transformers and inductors: against measured cores, against other programs and against formulas. cmake --build build --target tests_design |
| [test_digits.cpp](../tests/test_digits.cpp) | digits: values with 50 digits from another program (the module decimal of Python, with other formulas), and published constants |
| [test_examples.cpp](../tests/test_examples.cpp) | The files: every example must open without errors, and saving a list and opening it again must give the same one |
| [test_explain.cpp](../tests/test_explain.cpp) | The explanations: each one repeats by hand what the program did, so its last numbers must be the ones of the answer |
| [test_expression.cpp](../tests/test_expression.cpp) | Tests of the parser and of the analysis of the list |
| [test_fem.cpp](../tests/test_fem.cpp) | Finite elements against exact solutions. cmake --build build --target tests_fem |
| [test_figure.cpp](../tests/test_figure.cpp) | The figures for a document: the numbers of the axes, the exact points of the graphs, and the files. tests_figure folder also writes some figures there, to compile them with LaTeX and look at them |
| [test_fit.cpp](../tests/test_fit.cpp) | Tables and the nearest formula. The certified values are of the Statistical Reference Datasets of NIST (nonlinear regression), which are of public use |
| [test_flow.cpp](../tests/test_flow.cpp) | Air that moves and heat, against exact solutions and well known results |
| [test_formulas.cpp](../tests/test_formulas.cpp) | What the program knows of the letters: assume(n, integer), simplify, and the formulas that need them |
| [test_gas.cpp](../tests/test_gas.cpp) | A gas that is compressed, against exact solutions and well known results |
| [test_limits.cpp](../tests/test_limits.cpp) | Limits, and sums and products without an end or with letters in their ends: the exact answer, its value, and whether they converge |
| [test_line.cpp](../tests/test_line.cpp) | Transmission lines against exact results. cmake --build build --target tests_line |
| [test_magnetic.cpp](../tests/test_magnetic.cpp) | The magnetic field of wires, against the formulas of books and against an integral with many points. cmake --build build --target tests_magnetic |
| [test_mathfield.cpp](../tests/test_mathfield.cpp) | Tests of the formula editor. The expected results of the first part were read from the Desmos calculator, by typing the same keys in it |
| [test_mechanics.cpp](../tests/test_mechanics.cpp) | The movement from a Lagrangian or a Hamiltonian, against exact solutions and against the same movement written in another way. cmake --build build --target tests_mechanics |
| [test_mesh.cpp](../tests/test_mesh.cpp) | The triangles of any shape: areas, angles, and borders that touch. cmake --build build --target tests_mesh |
| [test_motor.cpp](../tests/test_motor.cpp) | The hybrid stepper motor: its teeth, its magnetic network and its movement, against exact formulas, against the finite elements of a complete section, and against what the maker measured. cmake --build build --target tests_motor. "tests_motor table" writes src/tooth_table.h |
| [test_ode.cpp](../tests/test_ode.cpp) | dsolve: each answer is put back in its equation, and it is also compared with the equation solved in small steps of time |
| [test_quantum.cpp](../tests/test_quantum.cpp) | Energies and functions of the equation of Schrodinger, compared with exact solutions |
| [test_region3d.cpp](../tests/test_region3d.cpp) | Solid regions of the 3D graph, F(x, y, z) < 0: their volume and their centre against exact formulas and against the integrals that the program calculates with another method |
| [test_simulation.cpp](../tests/test_simulation.cpp) | The equations that evolve in time, against exact solutions. cmake --build build --target tests_simulation |
| [test_smoke.cpp](../tests/test_smoke.cpp) | The films of a gas: how they are saved, how a calculation stops and continues, and the walls that the pieces of a graph make |
| [test_solid.cpp](../tests/test_solid.cpp) | Induced currents and heat in 3D, against measurements, against the elements in 2D and against formulas. cmake --build build --target tests_solid |
| [test_solve.cpp](../tests/test_solve.cpp) | solve: the answers of equations, systems and inequalities |
| [test_steps.cpp](../tests/test_steps.cpp) | steps: the derivative of each line of an integral, with the integrals that are still open, must be the function |
| [test_units.cpp](../tests/test_units.cpp) | Units: known conversions (NIST Special Publication 811, and the exact definitions), sums and products with units, laws of physics, errors when the units do not fit, and lists where a letter is a unit in one line and a number in another |
| [test_vectors.cpp](../tests/test_vectors.cpp) | Tests of the vectors, the matrices and calculus with several variables |
| [test_waves.cpp](../tests/test_waves.cpp) | Waves of one frequency compared with exact solutions: a wire, cylinders of metal and glass (series of Bessel functions), and the power |
| [test_yee.cpp](../tests/test_yee.cpp) | Waves in 3D against exact results |

<!-- End of the files -->
