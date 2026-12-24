# Road to materials, heat and transformers

This is a proposal, and nothing of it is programmed yet. The order is chosen so that each stage is useful alone, and so that each one has something exact to be compared with.

Today the program adds the field of thin wires in air (law of Biot and Savart). That is very precise for wires, but it cannot have iron, induced currents or heat. Those need equations in all the space, and a mesh.

## Summary

| Stage | What can be done with it | New mathematics | Size |
|---|---|---|---|
| 1. Wires as components | Resistance, inductance, losses and coupling of any wire | Integrals over pairs of segments | Small |
| 2. Mesh and linear materials, 2D | Iron cores, gaps, magnets, force | Finite elements for the vector potential | Large |
| 3. Iron that saturates | Real B-H curves | Method of Newton | Medium |
| 4. Diffusion | Skin effect, induced currents, shields | Complex numbers, and steps in time | Medium |
| 5. Heat | Temperature of wires and cores | Equation of heat, coupled with the losses | Medium |
| 6. Transformers | Voltages, load, inrush current, efficiency | Circuits coupled with the field | Medium |
| 7. 3D | Any shape with materials | Edge elements | Very large |

I would start with stage 1. It uses what already exists, and it gives the numbers that stage 6 needs to be checked.

## 1. Wires as components

Each wire gets a material (copper, aluminium, or a conductivity), and the panel shows:

- **Resistance**: `R = length / (conductivity * pi a^2)`, with its change with temperature, `R (1 + 0.00393 (T - 20))` for copper.
- **Self inductance** and **mutual inductance**: the formula of Neumann, a double integral over the wires. The self inductance needs care, because the integral of a line with itself is infinite: the radius of the wire enters there, plus the part inside of the wire, `mu0 length / (8 pi)`.
- **Matrix of inductances** of all the wires, coupling factor `k = M / sqrt(L1 L2)`, energy, and flux linkage.
- **Skin effect** of a round wire, with Bessel functions, which the program already has: resistance and internal inductance against frequency.

Example of what it has to give, for a loop of radius 3 cm with copper wire of radius 0.5 mm: 4.1 milliohm (1.72e-8 ohm m) and `mu0 R (ln(8R/a) - 1.75)` = 167 nH, so L/R is 40 microseconds.

Compare with: that formula, the one of Maxwell for two coaxial loops (elliptic integrals), and FEMM.

An open wire has no inductance alone, only a partial one. The program must say it, as it does now with the field.

## 2. Mesh and linear materials, in 2D

Two kinds of problem: a section that is the same along z, and a shape that turns around an axis. Most transformers, inductors, solenoids and cables can be studied like this.

- **Regions**: inequalities, which the program already draws, such as `x^2 + y^2 < 4`, with a material and a current for each one.
- **Mesh**: triangles that follow the borders of the regions, with more of them near the corners. To write a good mesher is difficult, so a library is better. The license has to be read before choosing it: Triangle, for example, restricts commercial use.
- **Equation**: `curl(1/mu curl A) = J`, where in 2D the potential A has only one part. Triangles of second order.
- **Solver**: sparse Cholesky of Eigen, which is already in the project.
- **Far away**: layers that act as a space without end, or the field of Biot and Savart as the value at the border.

Compare with: a cylinder of iron in a uniform field (exact), a core with a gap (magnetic circuit), and FEMM.

2D goes first because of the time. On this laptop FEMM needs about 3 s for 30 000 triangles, with its window, and NGSolve needs 31 s for 69 000 tetrahedra in 3D. For something that moves with a slider only 2D is realistic.

## 3. Iron that saturates

- **B-H curves** as tables, with a smooth curve that never decreases between the points. Some to start: soft iron, silicon steel, ferrite, and materials written by the user.
- **Newton** with a line search. Without it, saturated problems often do not converge.
- **Permanent magnets**, with their remanent field.
- Hysteresis is not included. Its losses are estimated with the formula of Steinmetz, from the maximum of B.

Compare with: FEMM with the same curve, and later TEAM problem 13 (3D nonlinear magnetostatic) when stage 7 exists.

## 4. Diffusion of the field

In a conductor the field enters slowly: `sigma dA/dt + curl(1/mu curl A) = J`. It is the same kind of equation as the one of heat, so the program for one serves for the other.

- **At one frequency**: `j w sigma A`, with complex numbers. It gives skin effect, proximity effect and shields.
- **In time**: implicit steps (backward Euler first, later one of second order), with an animation. They are stable for any step.
- With iron that saturates only the version in time is exact.

Compare with: the skin effect of a round wire (Bessel), and a field that enters in a thick plate (error function).

At 50 Hz the skin depth of copper is 9.3 mm. In iron with a relative permeability of 1000 and a conductivity of 2e6 S/m it is 1.6 mm. That is why cores are made of thin sheets, and why a mesh for solid iron has to be fine at its surface.

## 5. Heat

`density * capacity * dT/dt = div(k grad T) + losses`, with the same mesh.

- **Sources**: `J^2 / sigma` in the conductors, and the losses of the core.
- **Borders**: fixed temperature, or air that cools it, `h (T - T_air)`, and radiation.
- **Coupling**: the conductivity changes with T. Heat is much slower than the field, so the field is solved at one frequency, its losses are given to the heat, and it is repeated until nothing changes.

Compare with: a round wire with uniform current, where the center is hotter than the surface by `J^2 a^2 / (4 sigma k)`, and TEAM problem 36 (induction heating).

## 6. Transformers

- **Windings**: regions with a number of turns, instead of each wire.
- **Circuit**: `v = R i + d(flux linkage)/dt` for each winding, solved together with the field. So the input is a voltage, as in a real transformer, and not a current.
- **Results**: magnetizing and leakage inductance, voltages with load, the current when it is connected (inrush), losses in copper and core, efficiency and temperature.
- **Equivalent circuit** calculated from the field, to compare it with the tests of open circuit and short circuit.
- **Sheets of the core**: not drawn one by one. A material that behaves like all of them together, with its losses from a formula.

Compare with: the ratio of turns, the leakage formula of two concentric windings, FEMM, and the measurements of a real transformer if there is one in the laboratory.

Reference for this stage: Hollaus and Silm, [An Iterative Method for Transient Finite Element Simulations of Non-Linear Eddy Current Problems](https://arxiv.org/abs/2607.08432) (2026). It separates the field from the circuit, uses backward Euler and Newton with a line search, and publishes a laminated core with inrush currents as a benchmark.

## 7. Materials in 3D

It needs tetrahedra and edge elements, an iterative solver with a good preconditioner, and seconds or minutes for each result. Two options:

1. Export the shapes to a program that already does it, such as NGSolve, and draw its result here.
2. Write it. I would only do it if the first option is not enough.

Compare with: the [TEAM problems](https://www.compumag.org/wp/team/), a collection made for this. 7 and 21 are about induced currents and losses, and 13 is about iron that saturates.

## In all the stages

- The calculation runs in another thread, as now, with a quick picture first.
- Each new equation has a test with an exact solution, and the error has to fall as the theory says when the mesh is finer.
- The panel says what is not included in the result.
