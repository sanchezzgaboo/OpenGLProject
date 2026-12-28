# Finite elements for magnetic fields, electric fields and heat

The part **Materials** solves one equation in a plane, or around an axis:

| Study | Unknown | Equation | Files |
|---|---|---|---|
| Magnetic | A, vector potential | `curl(1/mu curl A) = J - j w sigma A + curl(magnets)` | `fem.cpp` |
| Electric | V, voltage | `-div(epsilon grad V) = charge` | `fem.cpp` |
| Heat | T, temperature | `-div(k grad T) = losses`, with `h (T - T_air)` at the surface | `fem.cpp`, `materials.cpp` |

## The mesh

`mesh.cpp` receives functions that are negative inside of each piece. It finds the borders in a grid, with their corners, and makes triangles with the method of Delaunay, always with the borders as sides. The triangles with small angles are divided until all have more than about 25 degrees. No library is used.

The coordinates of the points are integers, so the question "is this point inside of that circle" has an exact answer, and the mesh never breaks because of rounding.

## The elements

- Triangles of second order: six unknowns for each one. The sides on a curved border are parabolas, so a circle has very little error.
- The system is symmetric. It is factored with an own LDL^T for sparse matrices, in the order that AMD of Eigen gives, and with complex numbers when there is a frequency.
- After each solution, the field of each triangle is compared with a smooth one made from its neighbors (Zienkiewicz and Zhu). The triangles with more error are divided, and it is solved again. The panel shows the error that is left, as a percentage of the energy.
- When the current changes a lot inside of a triangle, which happens at high frequencies, that is counted as error too. Without it, a layer that is thinner than the triangles is not noticed.

## The space without an end

The mesh is a circle around the pieces. Outside there is only air, where the solution is a sum of known functions that vanish far away: `r^-n cos(n a)` and `r^-n sin(n a)` in the plane, and Legendre polynomials around an axis. The energy of each one depends only on its value at the circle, so all the space outside is a small matrix that joins the points of the circle. It is exact for the harmonics that are used, so the circle can be near the pieces.

When there was a field before, for example the one of the Earth, it grows with the distance, so it is not one of those functions. The solution is divided in two, `total = before + change`, and only the change follows the matrix. That adds known numbers to the right side: for a uniform field, `2 (Bx y - By x)` in the plane and `(3/2) B r` around an axis.

## Waves

`waves.cpp` has the same triangles for `div(a grad u) + k^2 b u = j k source`, where u is E or 377 H, the one that is along z. Outside, the waves that go away are functions of Hankel, and each one has its own quotient between slope and value. That is again a matrix that joins the points of the circle, now with complex numbers. The quotients are calculated with a recurrence that goes up, which is stable for them.

The triangles start with sides of one fifth of a wave, also inside of glass, where the wave is shorter.

`tests_waves` compares with the series of Bessel functions for cylinders, with the power that enters and leaves, with the optical theorem, and with the same problem with another circle.

## Iron

`B = mu0 H + (2 Js / pi) atan(pi mu0 (mu - 1) H / (2 Js))`, with the permeability at the start and the saturation of each material.

The solution is the A with the smallest energy, and that energy is a convex function, so there is only one. Each step of Newton goes in its direction until the energy stops going down. It needs from 1 to 6 steps.

## Force

From the tension of the field, with the method of the virtual work of the nodes: the force of each piece is the derivative of the energy when its points move and the others do not. It uses the triangles of air around the piece, not a line, so it depends less on the mesh. When two pieces touch, the force is the one of both together, and the panel says it.

## Coils in a circuit

With a voltage the current is not known before the field. For one frequency the problem is linear, so it is solved in parts:

1. With 1 A in one coil and nothing in the other ones, the flux through each coil gives one column of the matrix of inductances `L`. Its imaginary part is what the metals nearby absorb.
2. The flux of everything else, such as a current that is known, is calculated once.
3. The circuit is `(R + 1/(jwC) + jwL) I = V - jw (flux of everything else)`, with one equation for each coil. In a coil that is open the current is 0.
4. The field is calculated again with these currents.

All of it is repeated in each mesh, while the triangles become smaller. The resistance of a coil is the one of its area full of wire: real ones have space between the wires, so theirs is larger.

## Steps in time

`sigma dA/dt + curl(H) = J`, and `density * capacity * dT/dt = div(k grad T) + losses`. Both have the same form, so they use the same steps.

- The formula is BDF2: the derivative comes from three moments. It is of second order and stable for any step. The first step is a backward Euler.
- With iron, each step is solved with Newton, from the last solution.
- The current of each coil and of each solid conductor is one more unknown. They are few, so they are eliminated with a small matrix.
- A formula with `t` is the mean of 32 places of each step. If not, a square wave has a mean that is not 0, and the flux grows without end.
- The mesh does not change with time. It is chosen before, with one result at one frequency.

The losses of the core are `K f^F B^B` for each kg or m^3, with the largest B of each place. The numbers of each material can be changed.

## In 3D

`solid.cpp` calculates the magnetic field of the parts of `build.cpp`. It is another method, because the vector potential has three numbers in each point and needs special elements.

- **Mesh**: bricks whose sides follow the faces of the parts, and that grow in the air until 2.6 times the size of the drawing. A brick that is cut by a round part has a mixture of both materials, from the part of it that each one fills.
- **Unknown**: one number in each corner, the scalar potential W, with `H = T - grad(W)` and `div(mu H) = 0`. T is a field whose curl is the current of a coil. It is written directly for each coil, and it only exists in its hole and in its wire. The usual choice is the field of Biot and Savart, but inside of the iron that is a difference of two large numbers, and T avoids most of it.
- **Iron**: the method of Newton, with a search along each step for the least energy. The curve of the materials is the same as in 2D.
- **Equations**: conjugate gradients with an incomplete Cholesky factor. It starts with large bricks, and uses that result for the smaller ones.
- **Force**: from the energy that changes when the part moves, with the bricks that surround it.
- **Coils in a circuit**: the inductances of all of them, with the iron as it is, and then the equations of the circuits, as in 2D.

What `tests_build` compares:

| | Compared with | Error |
|---|---|---|
| Field in the center of a round coil | formula | 0.1 % |
| Field at its end, and outside | formula, and the wires of Biot and Savart | 0.3 %, 3 % |
| Ring of iron with a coil, inductance | formula | 0.4 % |
| Core with a gap | magnetic circuit | 0.3 % |
| Magnet, field on its axis | formula | 1 % |
| Bar of iron that saturates in a coil, field and energy | the elements in 2D, around an axis | 2 % |
| Core that is very deep | the elements in 2D | up to 8 %, partly because the field also leaves at the ends |
| Voltages of a transformer | its turns and its leakage | 4 % |
| Force of a coil on a bar | change of the energy | 11 to 13 % |

The force is the weakest result, because it depends on the field at the corners of the iron, and there the bricks are never small enough. The end of the space is a wall, and not the exact outside of the 2D elements.

### The mesh at a gap and in a wire

Near the corners of a gap the field changes in a distance as short as the gap. There the bricks start with a sixth of the gap and grow about 1.5 times each. In a core E 42/21/15, 60000 of these bricks give the same as 220000 equal ones did.

The square of the field is taken at the corners of the bricks. In a coil the field is a ramp, and with only two bricks in its thickness the square is too large: the leakage of two coils was 11 % more than the one of NGSolve. With 6 bricks it is 2 % more. So a coil with a gauge has 6 bricks or more in its thickness.

Is this the best known way? Not everywhere:

- The 2D part uses triangles with curves of second degree, an estimator of the error that says which ones to divide, and a direct solver. This is what the good programs do. Elements whose degree also changes (hp) arrive to a very small error with fewer unknowns.
- The 3D part uses bricks that follow the parts, and they are not divided where the error is larger. Tetrahedra with curl elements, as in NGSolve, are more general, and they have fewer unknowns for the same error.
- The conjugate gradients need twice the steps when the bricks are half as large. Multigrid would avoid it. A version with groups of 2 x 2 x 2 points was tried: with 220000 bricks it needed 48 steps in place of 133, but each one cost more and it was slower, because the bricks near a gap are very long and thin. So it is not used.

### The circuit of a transformer

`wire.cpp` and `design.cpp` calculate the circuit that a transformer or an inductor is for the rest of the world.

**Wires.** The diameter of AWG n is `0.127 mm 92^((36 - n) / 39)`. The enamel adds `0.083 d^0.4` mm, which is close to the largest one of grade 2. A bundle of n strands has the diameter `1.155 sqrt(n) d`. The turns are in complete layers.

The wires are not drawn one by one. All of them together are a material, with the formulas that D. Meeker fitted to solutions with round wires. With f the part that is metal, and `W = w sigma mu0 r^2 / 2`:

- the resistance grows by the real part of `sqrt(j c3 W) / tanh(sqrt(j c3 W)) + j c4 W` (skin effect),
- the permeability is `(1 - c2) + c2 tanh(sqrt(j c1 W)) / sqrt(j c1 W)`. Its imaginary part is what the field of all the turns loses in each wire (proximity). In 2D it is a complex permeability of the coil. In 3D the integral of `H_i H_j` over the coils is added to the matrix of inductances, which so becomes complex.

The strands of a Litz wire are ideal: all of them have the same current.

**Foil.** `foil 0.2` is a sheet of 0.2 mm in each turn, as tall as the coil, with 0.05 mm of insulation. When the field goes along the sheets there is an exact solution (P. L. Dowell, 1966). With `z = (1 + j) t / (2 delta)`, the resistance grows by the real part of `z coth z`, and the permeability is `1 - f + f tanh(z) / z`. The two together give the formula of Dowell for any number of layers. In a real coil the field also goes across the sheets near a gap and at the two ends, and there a foil loses more than what is calculated here.

**Circuit of a transformer.** It has one solution of the field with 1 A in each coil, with the permeability that the iron has when the first coil has its voltage and the second one is open. This gives L1, L2 and M. With the ratio of turns `a = N1 / N2`:

- main inductance `a M`, leakages `L1 - a M` and `L2 - M / a`,
- resistance of the core `V^2 / (2 P)`, with P from the formula of Steinmetz in each brick,
- resistance of each coil, with the losses between the turns when both coils have the same ampere-turns, one against the other.

It is the same as the tests of open circuit and short circuit of a laboratory, that other programs also imitate. The leakage is a small difference between large inductances, so here the tolerance of the solver is 100 times smaller.

**Saturation of an inductor.** The flux with 9 constant currents, each one starting from the solution before it. Its slope is the inductance for small changes, and the current is the one where it has lost 10 %.

Three things were added after the first version:

- **Square voltage**: the field of the core is a triangle with a flat top, and not a sine. The largest field is the voltage during half of the time that it is on. The losses are the improved formula of Steinmetz (iGSE, K. Venkatachalam and others, 2002), which needs only the numbers of the usual one. With an exponent of the frequency of 2, a square wave loses `8 / pi^2` of a sine with the same largest field. In the circuit, the voltage is a sum of 200 sines, and the powers are added. Each sine has the resistance of its own frequency: the shape of the field is the one of the first sine, and the losses of a wire in it are calculated again. The leakage is the one of the first sine. The resistance of the panel is the one that has the same losses with the whole current.
- **Capacitance**: the layers of a coil go and come back, so between two layers the voltage grows from 0 to the one of both. The energy of that field for each pair of wires, one over the other, is the capacitance between the ends of the coil. For a pair, the lines cross the enamel (permittivity 3.5) and the air between the round wires. The formula is between two simple ones, lines that leave straight and lines that leave perpendicular to the wire, and its exponent was chosen with finite elements of every wire: the difference is less than 5 % for wires of 0.1 to 2 mm. Between two coils, one around the other, the insulation has a permittivity of 3. With the inductance they give the frequency where the coil resonates alone. The capacitance to the core, coils side by side, rings, and coils of one layer are not here. No real coil has been measured, and how it is wound changes it a lot.
- **Contact**: what is left between the two halves of a core. It is much thinner than a brick, so the bricks at that height have, along y, the permeability of the iron and the thin air one after the other. In the test, 0.02 mm add the reluctance of the formula with 2.4 % of difference.

What `tests_design` compares:

| | Compared with | Here | There |
|---|---|---|---|
| E 25/13/7 with 0.5 mm of gap, AL in nH | [NGSolve](../benchmarks/fem/core_ngsolve.py), order 3 | 164.9 | 162.0 |
| E 42/21/15 with 0.5 mm | NGSolve | 486.2 | 477.5 |
| E 65/32/27 with 1 mm | NGSolve | 753.1 | 735.8 |
| The three cores with 0.1 to 2 mm | TDK, `AL = K1 g^K2` | 2 to 12 % more | |
| E 25/13/7, 100 turns, current where it saturates with 0.5 and 1 mm | TDK at 100 degrees | 0.889 and 1.640 A | 0.920 and 1.644 A |
| Coil of one layer without a core | integral of the rings of Maxwell | 16.29 uH | 16.35 uH |
| 36 wires of 0.5 mm in 3 layers at 20, 100 and 300 kHz, resistance by the one of a constant current | [FEMM](../benchmarks/fem/coil_femm.lua), with all the wires | 1.18, 4.32, 11.1 | 1.17, 4.11, 10.8 |
| Leakage of 20 and 5 turns on an E 42/21/15 | [NGSolve](../benchmarks/fem/leakage_ngsolve.py), order 3 | 1.799 uH | 1.765 uH |
| 10 sheets of 0.2 mm and 5 of 0.3 mm at 50 kHz, resistance by the one of a constant current | formula of Dowell | 3.36 and 3.58 | 3.31 and 3.81 |
| The 5 sheets with a square current | Dowell with a sum of 200 sines | 9.53 | 10.5 |
| Currents, voltage and losses with a load | the field in 3D with that load | | 0.2 % |

NGSolve and this program agree more with each other than with TDK in the smallest core. For the same core with 0.5 mm, Ferroxcube gives 160 nH and TDK 149, so two makers are also 7 % apart. The energy of a scalar potential is always larger than the exact one, and the one of the curl elements is smaller, so the real value of the drawing is between both.

What it does not have: hysteresis, the change of the losses with a constant field, and more than two coils.

### Induced currents in 3D

`solid_currents.cpp` adds them, for one frequency. The method is known as T - Omega.

- **Unknowns**: `H = Tc + T - grad(W)`. Tc is the known field of the coils. T is a new vector whose curl is the density of the induced current. It has one number for each side of the bricks, and it only exists in a box around each piece of metal, so the air is as cheap as before.
- **Equations**: `curl(curl T / sigma) + j w mu H = 0` in the metals, and `div(mu H) = 0` everywhere.
- **Holes**: a current can go around a hole, and then W would need a jump. In place of it, the air inside of the box is a very bad conductor, 10 million times worse than the metal. Its currents have around 0.1 % of the power.
- **Bricks**: next to the flat faces of the metals they are thinner, from a quarter of the skin depth. A round face has steps, and its bricks are not thinner.
- **Solver**: conjugate gradients for complex symmetric matrices, with an incomplete factor whose diagonal is larger. It needs some hundreds of steps.
- **Iron**: it saturates with the largest field of each turn, and the result is still a sine. In a real one there are harmonics.
- **Force**: the mean one of a turn. In a metal without iron it is the integral of `J x B`, and in iron the one of above.

The power that leaves the coils is the one that becomes heat in the metals, with a difference under 0.001 %. That checks the equations, but not the size of the bricks. `tests_solid` compares with other results, with 120000 bricks:

| | Compared with | Error |
|---|---|---|
| TEAM problem 7, B along two lines | measurements | 5 % at 50 Hz, 9 to 10 % at 200 Hz |
| The same, density of current in the face of the coil | measurements | 19 % at 50 Hz, 17 % at 200 Hz |
| Plate of 1.9 cm and 30 cm, 200 Hz: field, and currents at three depths | the elements in 2D | 3 %, 2 % |
| Its watts | the elements in 2D | 0.1 % |
| Disc and rings next to a coil: watts | the elements in 2D | 4.5 to 5.6 % |
| Their force, and the inductance of the coil | the elements in 2D | 6 to 9 %, 2 % |
| Closed ring in a core, its current | the turns of the coil | 6 % |
| Iron that saturates, watts and energy | the elements in 2D | 2 %, 4 % |

The error of the discs and rings comes from their steps: always less heat than the 2D elements, 10 to 15 % with 20000 to 50000 bricks and 3 % with 300000.

In TEAM 7 the errors are the root of the mean square of the difference, divided by the one of the measurements, with both phases together. The three points at the edges of the metal are left out for the currents. Two things to know:

- The official tables of the currents have their titles exchanged. The one of `z = 0 mm`, that is the far face, has the largest currents, and it is impossible with the coil at the other side. The [example of COMSOL](https://www.comsol.com/model/multiturn-coil-above-an-asymmetric-conductor-plate-13777) uses these numbers for `z = 19 mm`, and so does the test here. The other table does not agree with this program, and it is not in the test. In the same face of a round plate the 2D elements do agree.
- The coil of the problem has round corners inside, and the one of this program has square ones.

### Heat in 3D

`solid_heat.cpp` has one temperature in each brick. The heat that enters through its six faces is the one that leaves, so nothing is lost. The surfaces that touch the air lose `h (T - T_air)`. The steps of a round part have more surface than the real one, so their faces are multiplied to have the real area. The conductivity of the metals changes with the temperature, so the field and the heat are repeated until they agree. If the coil becomes hotter without end, it says so.

| | Compared with | Error |
|---|---|---|
| Heat that the air takes | the watts | 0.0001 % |
| Fin with a hot end | formula | 0.4 % |
| Layer of insulator between two temperatures | formula | 0.001 % |
| Cylinder of copper with watts | formula | 2.3 % |
| Long rod with uniform heat, center and surface | formula | 2.3 % |
| Disc heated by a coil: degrees for each watt | the elements in 2D | 1.2 % |
| The same, degrees of the coil | the elements in 2D | 0.4 % |

### Steps in time in 3D

`solid_time.cpp` uses the same steps as in 2D: `dB/dt = (3 B - 4 B1 + B2) / (2 h)`, and the first one is `(B - B0) / h`. The matrix is the one of the induced currents with a real number, `2 h / 3`, in place of `1 / (j w)`. It is symmetric and positive, so one step is the minimum of an energy, and the method of Newton with iron always goes down.

- **Circuits**: the current of each coil is found with a small matrix, after the field, as in 2D.
- **Equations that repeat**: inside of a metal, the sum of the equations of T around a point is the one of W. They have a solution only if the flux of the last steps enters in both, because it has a small error. Without this the steps fail after some of them.
- **Start of each step**: the best combination of the last 16 changes (P. Fischer, 1998). It needs 5 times fewer iterations. The tolerance has to be small: with a large one, the current that goes around a hole vanishes too soon.
- **Iron**: the matrix is kept while it is still good, also in the next steps, and made again when Newton gets slower.
- **Heat**: each brick keeps `capacity * volume * dT/dt`. The field is calculated again when a resistance changes 2 %.
- **Memory**: up to 150 moments, in less than 400 MB.

The bricks are thin near the faces of a block, from the depth of a current that lasts as long as the calculation. The first moments after a jump have a thinner layer, so their watts have the largest error. In a copper ring, with 100 steps of 0.04 ms, they are 27 % less than in 2D in the third step, and 6 % less after half a millisecond.

## Tests

In time, the tests check that the error falls as the square of the step, a coil with a capacitor, a square voltage, a sine against the result of one frequency, the energy and the flux when a transformer is connected, and a ball and a bar that change their temperature against exact solutions.


`tests_mesh` and `tests_fem` compare with exact solutions: a wire, a coaxial cable, two wires, a cylinder and a sphere of iron in a uniform field, also saturated, a sphere that is a magnet, rings (elliptic integrals), skin effect (Bessel functions), shields, capacitors, spheres, and wires with heat.

Shapes without a formula are compared with [blocks.py](../benchmarks/fem/blocks.py). It is another program, with rectangles instead of triangles, a far wall instead of the exact outside, and the force from a line:

| Case | Here | blocks.py |
|---|---|---|
| Magnet of 2 x 1 cm, 5 mm over steel, force | 729.2 N/m | 724.8 N/m |
| Closed core, 400 A, flux | 20.55 mWb/m | 20.54 mWb/m |
| Closed core, 3000 A | 22.42 mWb/m | 22.41 mWb/m |
| Closed core, 12000 A | 25.66 mWb/m | 25.64 mWb/m |
| Coil and two pieces of iron, 400 A, force | 0.1285 N | 0.1278 N |
| Coil and two pieces of iron, 20000 A, force | 140.9 N | 140.7 N |

With FEMM only the [wires of a coil](#the-circuit-of-a-transformer) have been compared.

## References

- J. Ruppert, A Delaunay refinement algorithm for quality 2-dimensional mesh generation, Journal of Algorithms 18, 1995.
- A. Ungor, Off-centers: a new type of Steiner points for computing size-optimal quality-guaranteed Delaunay triangulations, 2004.
- O. C. Zienkiewicz and J. Z. Zhu, A simple error estimator and adaptive procedure for practical engineering analysis, 1987.
- D. C. Meeker, [Improved continuum skin and proximity effect model for hexagonally packed wires](https://www.femm.info/dmeeker/pdf/FEMTEC2011_DCM.pdf), and the [page of FEMM about these losses](https://www.femm.info/wiki/ProximityLoss): the material that the wires of a coil are together.
- [How to obtain the equivalent circuit of a transformer](https://www.comsol.com/blogs/computing-transformer-equivalent-circuit-parameters), with the tests of open and short circuit, in COMSOL.
- [OpenMagnetics](https://openmagnetics.github.io/MKF): models of gaps, wires and cores, with their errors against measurements.
- TDK, data sheets of the cores [E 25/13/7](https://www.tdk-electronics.tdk.com/inf/80/db/fer/e_25_13_7.pdf), [E 42/21/15](https://www.tdk-electronics.tdk.com/inf/80/db/fer/e_42_21_15.pdf) and [E 65/32/27](https://www.tdk-electronics.tdk.com/inf/80/db/fer/e_65_32_27.pdf), and [the meaning of their factors](https://de.tdk-electronics.tdk.com/download/187248/f119bbe0ab3d6dd73ae31c6fa9dcf6b9/pdf-ecores.pdf).
- Y. Notay, An aggregation-based algebraic multigrid method, Electronic Transactions on Numerical Analysis 37, 2010: the multigrid that was tried.
- J. L. Coulomb, A methodology for the determination of global electromechanical quantities from a finite element analysis, 1983.

# Waves in 3D

`src/physics/fields/yee.cpp` does not use finite elements. It is the method of K. Yee (1966), also called FDTD:

- **Grid**: cubes. The electric field is at the sides of the cubes, and the magnetic one at the centers of their faces. So each curl is only a difference of four numbers, and `div B = 0` always.
- **Time**: H changes with the curl of E, half a step later E changes with the curl of H, and so on. It is stable when `c dt < h / sqrt(3)`. A turn has a whole number of steps, and the sources start slowly during two turns.
- **Outside**: ten cubes that absorb, with a conductivity for E and for H that grows to the outside, and a small memory (CPML, J. A. Roden and S. D. Gedney, 2000).
- **A wave that arrives** is a formula. Only what the parts add to it is in the grid: a metal has to cancel it, and in an insulator it moves the charges.
- **Metals**: a point of the grid is metal when the metal is at less than half a cube, and a side is metal when its two ends are. So a surface goes to the nearest plane of the grid. The size of the cubes is chosen to have more faces of the parts at those planes.
- **Insulators**: each side has the mean of 16 places around it. The ones that follow each other along the field are as capacitors in series, and the other ones in parallel.
- **Coils**: their current is the curl of a potential, so no charge appears in them.
- **End**: the real and the imaginary part of the field are two values that are a quarter of a turn apart. When they change less than 1 % from one turn to the next one, it is finished.
- **Power and far field**: from the fields that go through a box around the parts, which are the ones that currents on that box would make.

The impedance of a source is its voltage, the field along it, divided by its current. In the tests its power is equal to the one that goes through the box, with a difference of less than 1 %.
