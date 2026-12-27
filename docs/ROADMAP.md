# The road, in detail

What each stage does, how it was going to be made, and what it is compared with. The order is chosen so that each stage is useful alone, and so that each one has something exact to be compared with.

For all the steps in one graph, with the ones that are missing in the interface, the formulas and the tests, see [the README](../readme.md#the-long-way-and-what-comes-next), or open [road.html](road.html) in a browser.

## What already exists

The button **Simulate** has these parts:

- **Equations**: any ordinary or partial differential equation that evolves in time, written as in a book, in 1D, 2D or 3D. Pendulums, heat, waves, the equations of Maxwell in 1D and the one of Schrodinger are examples. The space is a grid with the same distance between all its points, inside of a line, a square or a cube. A cube is drawn translucent, with colors in all its volume, and the points of the calculation can be shown (**View**, **Mesh of the calculation**). 
- **Antennas**: thin wires with sources (method of moments). Impedance, gain, field and waves, with a perfect ground.
- **Magnetic field**: the field of thin wires in air (law of Biot and Savart), with their resistance and inductance. It is very precise for wires, but it cannot have iron, induced currents or heat.
- **Materials**: iron, magnets, conductors and insulators in a plane or around an axis, with finite elements. Fields, force, inductance, capacitance, induced currents, coils in a circuit and heat, at one frequency or in time. [How it works](FEM.md). Also air that moves and the heat that it takes, in 3D. [How it works](FLOW.md).
- **Solids**, in **Materials**: how pieces bend, vibrate and move with forces, heat, magnets, voltages and wind. [How it works](SOLIDS.md).
- **Motor**: a stepper motor with its drive. [How it works](MOTOR.md).
- **Movements from their energies**, in **Equations**: a Lagrangian or a Hamiltonian that you write. [How it works](MECHANICS.md).
- **Quantum**: states and packets in a line and in a plane, and atoms.
- **Lines**: transmission lines, at one frequency or in time.

Stages 1 to 6, the largest part of 7, W1, W3, Q1, Q2 and Q3 are done, and W2 for one frequency. What is left is a proposal, and it is mostly 3D:

| Road | First step | Why first |
|---|---|---|
| [Materials, heat and transformers](#summary) | 7. Any shape in 3D | The parts with sizes are done, also in time |
| [Circuit of a transformer](#what-the-circuit-of-a-transformer-does-not-have) | T7. Temperature of the wires and the core in the circuit | The heat and the losses are done, and only have to be joined |
| [Air and heat](#air-and-heat) | A9. A dart that flies | Its throws were measured, so it can be compared |
| [Smoke](#smoke-as-a-film) | S2. The graphics card calculates | All the rest of this road needs more speed |
| [Movement, motors and solids](#movement-motors-and-solids) | M4. A drive that measures the position | The motor is done, and it says where a drive without that measurement fails |
| [Waves and antennas](#waves-and-antennas) | W2 for pulses, then W4 | The 3D one uses the same method |
| [Quantum physics](#quantum-physics) | A magnetic field, or two particles | The three stages are done |

# Materials, heat and transformers

These need equations in all the space, and a mesh that follows the shapes.

## Summary

| Stage | What can be done with it | New mathematics | Size |
|---|---|---|---|
| 1. Wires as components (done) | Resistance, inductance, losses and coupling of any wire | Integrals over pairs of segments | Small |
| 2. Mesh and linear materials, 2D (done) | Iron cores, gaps, magnets, force | Finite elements for the vector potential | Large |
| 3. Iron that saturates (done) | Real B-H curves | Method of Newton | Medium |
| 4. Diffusion (done) | Skin effect, induced currents, shields | Complex numbers, and steps in time | Medium |
| 5. Heat (done) | Temperature of wires and cores | Equation of heat, coupled with the losses | Medium |
| 6. Transformers (done) | Voltages, load, inrush current, efficiency | Circuits coupled with the field | Medium |
| 7. 3D (done for parts with sizes, at one frequency) | Cores, coils and magnets with their depth, induced currents and heat | Bricks, a scalar potential, and a vector one inside of the metals | Very large |

Stage 1 gives the numbers that stage 6 needs to be checked.

## 1. Wires as components (done)

It agrees with the three comparisons that follow, except FEMM, which was not used. There are only two metals.

Each wire gets a material (copper, aluminium, or a conductivity), and the panel shows:

- **Resistance**: `R = length / (conductivity * pi a^2)`, with its change with temperature, `R (1 + 0.00393 (T - 20))` for copper.
- **Self inductance** and **mutual inductance**: the formula of Neumann, a double integral over the wires. The self inductance needs care, because the integral of a line with itself is infinite: the radius of the wire enters there, plus the part inside of the wire, `mu0 length / (8 pi)`.
- **Matrix of inductances** of all the wires, coupling factor `k = M / sqrt(L1 L2)`, energy, and flux linkage.
- **Skin effect** of a round wire, with Bessel functions, which the program already has: resistance and internal inductance against frequency.

Example of what it has to give, for a loop of radius 3 cm with copper wire of radius 0.5 mm: 4.1 milliohm (1.72e-8 ohm m) and `mu0 R (ln(8R/a) - 1.75)` = 167 nH, so L/R is 40 microseconds.

Compare with: that formula, the one of Maxwell for two coaxial loops (elliptic integrals), and FEMM.

An open wire has no inductance alone, only a partial one. The program must say it, as it does now with the field.

## 2. Mesh and linear materials, in 2D (done)

The mesher and the solver are own code, and not libraries. What follows is the plan as it was. FEMM was not used for the comparisons: [blocks.py](../benchmarks/fem/blocks.py) is there instead.

Two kinds of problem: a section that is the same along z, and a shape that turns around an axis. Most transformers, inductors, solenoids and cables can be studied like this.

- **Regions**: inequalities, which the program already draws, such as `x^2 + y^2 < 4`, with a material and a current for each one.
- **Mesh**: triangles that follow the borders of the regions, with more of them near the corners. To write a good mesher is difficult, so a library is better. The license has to be read before choosing it: Triangle, for example, restricts commercial use.
- **Equation**: `curl(1/mu curl A) = J`, where in 2D the potential A has only one part. Triangles of second order.
- **Solver**: sparse Cholesky of Eigen, which is already in the project.
- **Far away**: layers that act as a space without end, or the field of Biot and Savart as the value at the border.

Compare with: a cylinder of iron in a uniform field (exact), a core with a gap (magnetic circuit), and FEMM.

2D goes first because of the time. On this laptop FEMM needs about 3 s for 30 000 triangles, with its window, and NGSolve needs 31 s for 69 000 tetrahedra in 3D. For something that moves with a slider only 2D is realistic.

## 3. Iron that saturates (done)

The curves are formulas with two numbers, the permeability and the saturation, and not tables yet.

- **B-H curves** as tables, with a smooth curve that never decreases between the points. Some to start: soft iron, silicon steel, ferrite, and materials written by the user.
- **Newton** with a line search. Without it, saturated problems often do not converge.
- **Permanent magnets**, with their remanent field.
- Hysteresis is not included. Its losses are estimated with the formula of Steinmetz, from the maximum of B.

Compare with: FEMM with the same curve, and later TEAM problem 13 (3D nonlinear magnetostatic) when stage 7 exists.

## 4. Diffusion of the field (done)

In time it uses steps of second order. What follows is the plan as it was.

In a conductor the field enters slowly: `sigma dA/dt + curl(1/mu curl A) = J`. It is the same kind of equation as the one of heat, so the program for one serves for the other.

- **At one frequency**: `j w sigma A`, with complex numbers. It gives skin effect, proximity effect and shields.
- **In time**: implicit steps (backward Euler first, later one of second order), with an animation. They are stable for any step.
- With iron that saturates only the version in time is exact.

Compare with: the skin effect of a round wire (Bessel), and a field that enters in a thick plate (error function).

At 50 Hz the skin depth of copper is 9.3 mm. In iron with a relative permeability of 1000 and a conductivity of 2e6 S/m it is 1.6 mm. That is why cores are made of thin sheets, and why a mesh for solid iron has to be fine at its surface.

## 5. Heat (done)

The final temperature, or how it arrives there. Radiation is not included, and it was not compared with TEAM problem 36.

`density * capacity * dT/dt = div(k grad T) + losses`, with the same mesh.

- **Sources**: `J^2 / sigma` in the conductors, and the losses of the core.
- **Borders**: fixed temperature, or air that cools it, `h (T - T_air)`, and radiation.
- Heat in a square or a cube of one material can already be written in the tab. What is new here are the shapes, the materials and the mesh.
- **Coupling**: the conductivity changes with T. Heat is much slower than the field, so the field is solved at one frequency, its losses are given to the heat, and it is repeated until nothing changes.

Compare with: a round wire with uniform current, where the center is hotter than the surface by `J^2 a^2 / (4 sigma k)`, and TEAM problem 36 (induction heating).

## 6. Transformers (done)

The current when it is connected is in the part of time. The losses of the core are an estimate at one frequency. Hysteresis, the magnetism that remains and the comparisons with FEMM and with a real transformer are not done.

- **Windings**: regions with a number of turns, instead of each wire.
- **Circuit**: `v = R i + d(flux linkage)/dt` for each winding, solved together with the field. So the input is a voltage, as in a real transformer, and not a current.
- **Results**: magnetizing and leakage inductance, voltages with load, the current when it is connected (inrush), losses in copper and core, efficiency and temperature.
- **Equivalent circuit** calculated from the field, as the tests of open circuit and short circuit. [Done in 3D](FEM.md#the-circuit-of-a-transformer), with the gauge of the wires.
- **Sheets of the core**: not drawn one by one. A material that behaves like all of them together, with its losses from a formula.

Compare with: the ratio of turns, the leakage formula of two concentric windings, FEMM, and the measurements of a real transformer if there is one in the laboratory.

Reference for this stage: Hollaus and Silm, [An Iterative Method for Transient Finite Element Simulations of Non-Linear Eddy Current Problems](https://arxiv.org/abs/2607.08432) (2026). It separates the field from the circuit, uses backward Euler and Newton with a line search, and publishes a laminated core with inrush currents as a benchmark.

## 7. Materials in 3D

Done: cores, coils, magnets, blocks and cylinders with their sizes, the magnetic field of all of them with iron that saturates, forces, inductances and circuits. It uses bricks and a scalar potential. The induced currents of one frequency have another unknown along the sides of the bricks of the metals, and the heat has the temperature of each brick. [How it works](FEM.md#in-3d).

Waves are in W4. Fields, currents and heat in time are [done](FEM.md#steps-in-time-in-3d). Not done: any shape, and parts that move. Any shape needs tetrahedra, or the import of a file.

Compare with: the [TEAM problems](https://www.compumag.org/wp/team/), a collection made for this. 7 is [done](FEM.md#induced-currents-in-3d): 5 to 10 % of difference with the measured field. 21 is also about induced currents and losses, and 13 is about iron that saturates.

## What the circuit of a transformer does not have

The [circuit of a transformer](FEM.md#the-circuit-of-a-transformer) comes from the drawing. These are the things that a real one has and this circuit did not, in the order that seems the most useful.

| Stage | What it changes | How it would be done | Compare with | Size |
|---|---|---|---|---|
| T0. Square voltage, and contact between the halves (done) | Losses of the core in a converter. Inductance of a core without a gap | iGSE, and a thin gap inside of the bricks | The definition, step by step. The formula of reluctances | Small |
| T1. Capacitance (done) | Resonance, current peaks when a transistor turns on, noise between the two sides | The electric field between layers, with the voltage of each turn. Energy of a layer, `C V^2 / 3` | Finite elements with all the wires. Still to do: the resonance of a real coil, with a generator and an oscilloscope | Medium |
| T2. Windings of foil (done) | Transformers with a low voltage and a high current | A layer with one turn of its height. Its losses are the formula of Dowell | Dowell. Not with FEMM yet, which would show what the foil loses next to a gap | Small |
| T3. More than two windings | Forward and flyback converters with several outputs, and a winding with a center tap | The matrix of inductances already has all of them. What is missing is the circuit, because with three windings there is not only one leakage for each | The tests of a short circuit between pairs, and the complete field with its loads | Medium |
| T4. Losses with a constant current | Inductors of a buck converter lose more than what the formula of Steinmetz says | A factor that depends on the constant field, from the curves of the manufacturer | Measurements that are published, and the curves of the manufacturer | Small, but it needs data for each material |
| T5. Losses of the wires with all the frequencies (done) | A square current has harmonics that lose more in thick wires | The losses of the wires for each sine, that are already calculated for one | Dowell with a sum of sines | Small |
| T6. Hysteresis | Magnetism that remains, inrush current that depends on when it was turned off, and real losses in time | The model of Jiles and Atherton, or the one of Preisach, in place of the curve B-H | The loop of a material that is published. The area of the loop is its loss | Large |
| T7. Temperature of the wires and the core in the circuit | The resistance of copper grows 39 % each 100 degrees, and ferrite has its least loss near 100 | The heat in 3D already exists. It has to repeat the circuit until the two agree, and now also with the air that moves | A transformer measured with a thermocouple | Medium |

T3 only needs what the program already has. T4 and T6 need numbers that the data sheets not always give.

# Air and heat

How a fluid moves, and the heat that it takes. [How it works, and what it was compared with](FLOW.md).

| Stage | What can be done with it | New mathematics | Compare with | Size |
|---|---|---|---|---|
| A1. Air in bricks (done) | Force, pressure and heat around bodies | Navier-Stokes with finite volumes | Plates, lid, warm box, step | Large |
| A2. Heat sinks and fans (done) | Why the same fins are much colder with a fan | Heat in air and solids together | Balance of heat, SU2 | Medium |
| A3. Houses (done) | Ventilation, a heater, a warm night | Simple turbulence for rooms, and time | Formula of openings, SU2 | Medium |
| A4. Bodies in the wind (done) | Drag, and why a dart points forward | Center of pressure | SU2 | Small |
| A5. Radiation (done) | Heat sinks without a fan, and how warm a person feels near a cold wall | How much each surface sees of the others | Two plates, and a box, with exact solutions | Medium |
| A6. A fan with its curve (done) | The real working point: a fan gives less air when the fins are closer. Then, the best number of fins | A fan as a pressure that depends on its air | Slow air in a duct | Small |
| A7. How fresh the air is (done) | The age of the air in each place, and how smoke or CO2 leaves a room | One more thing that moves with the air | A room that is perfectly mixed, `volume / flow` | Small |
| A8. A house in more detail (sun, glass and layers done) | Sun through the windows, walls of several layers. Still to do: doors that open, a plan as a picture | Heat of the sun, and layers | Shadows and a warm plate, with exact solutions. Still to do: a room that is measured with some thermometers | Medium |
| A9. A dart that flies | Its whole trajectory, with its oscillation and how fast it stops | The forces at each angle, and then the equations of a rigid body | [Throws that were measured](https://link.springer.com/article/10.1007/s12283-018-0279-9) | Medium |
| A10. Better turbulence | Drag of round bodies and the wake | k-omega SST, two more equations | A cylinder and a ball, with their curves of drag | Large |
| A11. Bodies that are not made of bricks | Wings, balls, any file | Bricks that are cut by the surface, the same work as [any shape in 3D](#7-materials-in-3d) | A wing with its lift | Very large |

What a house needs now is a measurement: some thermometers in a real room, on a day with sun.

# Smoke, as a film

A gas that can be compressed, calculated once and played later. [How it works, and what it was compared with](GAS.md).

| Stage | What can be done with it | New mathematics | Compare with | Size |
|---|---|---|---|---|
| S1. Films in 2D and 3D (done) | Smoke tunnels, flames, explosions, supersonic air | Complete Navier-Stokes, TENO5 and HLLC | Tubes, whirls, a wedge, a cylinder in a channel | Large |
| S7. The solids become warm (done) | Chips, heat sinks and houses in a film, with conduction, radiation, sun and fans. The studies Air and Smoke are now one | Heat of the solids together with the one of the gas, and a slower sound that does not change the temperature | Layers, a closed box, a warm wall, a bar in a wind | Medium |
| S2. The graphics card calculates | The same films about ten times faster, so fine 3D takes minutes | The same formulas in shaders, in short parts so the screen never waits | The one of the processor | Large |
| S3. Small bricks only where they are needed | Forces of small solids and thin shocks, with the same memory | Blocks of bricks of several sizes | The same cases | Large |
| S4. Solids that move | A fan that turns, a door that closes, the wing of a bird | Walls with a speed | A cylinder that oscillates | Medium |
| S5. Water with a surface | A dam that breaks, waves on a beach | Particles, or a surface that is followed | A dam that breaks, measured | Large |
| S6. Fire that burns | A flame that makes its own heat | A fuel that moves with the air | Speed of a flame | Medium |

# Movement, motors and solids

What moves and what bends. How it works: [movements](MECHANICS.md), [motor](MOTOR.md), [solids](SOLIDS.md).

| Stage | What can be done with it | New mathematics | Compare with | Size |
|---|---|---|---|---|
| M1. Movements from their energies (done) | Pendulums, robots without contacts, orbits, charges in a field | Variational steps, restrictions, friction | Exact solutions, and the energy that stays | Medium |
| M2. A stepper motor (done) | How the current has to be so that it moves precisely | The field between two teeth, that depends on the angle and on the current, inside of the circuit | The curve of torque of the maker | Large |
| M3. Solids that bend (done) | Stress, vibrations, large movements, and what a field, heat or the wind do | Two unknowns in each point, steps that keep the energy | Lame, Timoshenko, Euler, Mattiasson | Large |
| M4. A drive that measures the position | An encoder, a regulator, and current only when it is needed | A regulator that works in samples, with its delay and with the steps of the encoder | The same motor without the encoder | Medium |
| M5. A real motor | The numbers of one motor, and not the ones of its family: its teeth, its friction, and the correction of its current | Nothing new: the fit of a few numbers | Measurements with an oscilloscope, and a laser on a mirror | Small |
| M6. The bridge of the drive | Dead time, heat of each transistor, noise in the supply | Models of transistors in the circuit | SPICE, and a drive | Medium |
| M7. Parts that move in a field | A relay that closes, a loudspeaker, a plunger | The field again in each moment, a mesh that follows, and the voltage that the movement makes | The current of a relay, that has a dip when it closes | Large |
| M8. Motors that turn in their field | Brushless and induction motors from their cut | A ring of air where two meshes slide | Motors that are published with their measurements | Large |
| M9. Pieces that touch | Bolts, brakes, springs, gears | Restrictions that only push, and friction | The formula of Hertz | Large |
| M10. Metals that stay bent | What happens over the strength | A strain that does not return | A bar that is bent until its section yields | Large |
| M11. Solids in 3D | Pieces that twist, the housing of a motor and its noise | Tetrahedra, the same work as [any shape in 3D](#7-materials-in-3d) | Torsion, and a square plate | Large |
| M12. Solids and air together | Flags, wings and valves | The film of the air with walls that move | The flag behind a cylinder of Turek and Hron | Very large |

M5 is the one that says the most about a design: the program can only know what the datasheet says, and the error of each microstep depends on the shape of the teeth, which no datasheet has.

# Waves and antennas

| Stage | What can be done with it | New mathematics | Size |
|---|---|---|---|
| W1. Antennas made of wires (done) | Current, impedance, pattern and gain of dipoles, loops, Yagis and helices | Method of moments | Medium |
| W2. Waves in 2D (done for one frequency) | Pulses, reflection, diffraction, slits, waveguides, lenses | FDTD of Yee, and borders that absorb | Medium |
| W3. Transmission lines (done) | Reflections, standing waves, matching, chart of Smith | Equations of the telegrapher | Small |
| W4. Waves in 3D | Patch antennas, horns, dielectrics | FDTD in 3D, and the far field from the near one | Large |

## What can already be tried

`E_t = -H_x/n^2`, `H_t = -E_x` is a wave of light in 1D, also with a glass (example "Electromagnetic pulse and glass"), and `u_tt = \\nabla^2 u + source` is a scalar wave in 2D (example "Waves of two antennas"). It shows interference and an array of antennas, but it is not an antenna yet: it has no polarization, no conductor, and its edges only absorb because the equation has a term for it.

## W1. Antennas made of wires (done)

It agrees with all that follows, except NEC-2: that comparison is still pending. The dipole tends to 73 ohm only when its radius tends to 0. The [README](../README.md#antennas-made-of-wires) has the numbers. A real ground, transmission lines between antennas and loads in the wires are not included.

The wires of the magnetic part get a source at one place (a voltage and a frequency) and the program calculates the current along them, which now is not constant.

- **Equation**: the integral one of Pocklington or the mixed potential one, with the exact or the reduced kernel for thin wires. Each segment acts on all the others with `e^(-j k r) / r`, so with N segments it is a full complex matrix N x N. Eigen, which is already in the project, solves it.
- **Results**: impedance of the input, current along the wire, standing wave ratio against frequency, radiation pattern in 3D, directivity and gain, and the fields E and H near the antenna, with a phase that can play.
- **Ground**: a perfect one, with images, is simple. A real one is not included.
- **Arrays**: several wires with their amplitude and phase, which are sliders.

Compare with:
- A thin dipole of half a wavelength: about 73 + j42.5 ohm and a gain of 2.15 dBi.
- A small loop: radiation resistance `20 pi^2 (C / wavelength)^4` ohm, with C its circumference.
- A short dipole: `20 pi^2 (L / wavelength)^2` ohm, for a triangular current.
- The power that goes out has to be the power that comes in.
- NEC-2, the classic program for this, whose code is public, with a Yagi.

The matrix has N^2 numbers, so 1000 segments are 16 MB, and a dipole needs less than 100. It can move with a slider.

## W2. Waves in 2D (done for one frequency)

It is in the part **Materials**, study **Waves**, with finite elements and not with the grid of Yee: any shape is good, and the outside is exact. What follows is the plan as it was, and it is still useful for pulses.

The tab keeps all the unknowns at the same points. That is good for heat, but for the equations of Maxwell the grid of Yee, where E and H are at different places, is better: it keeps `div B = 0` by itself and it does not need the small correction that the tab adds today.

- **Two problems**: E along z, or H along z.
- **Borders that absorb**: perfectly matched layers (PML). Without them a wave returns from the edge.
- **Materials**: regions written as inequalities, with permittivity, permeability and conductivity. A conductor is a region too.
- **Sources**: a pulse, a sine, or a plane wave with an angle.
- **Step in time**: `c dt <= h / sqrt(2)`, so it is explicit and simple. It is a good candidate for the graphics card.

Compare with: Fresnel at a flat surface, the modes and the cut frequency of a waveguide, two slits, and the scattering of a cylinder (series of Bessel functions, which the program already has).

## W3. Transmission lines (done)

They are in the part **Lines**. At one frequency each piece uses its exact formula, and in time the waves move exactly one cell in each step (method of Bergeron), so they keep their shape. Losses that change with the frequency are not included. What follows is the plan as it was.

`v_x = -L i_t - R i`, `i_x = -C v_t - G v`. It can already be written in the tab, but the ends need a generator and a load, which are conditions that join v and i. With them: reflection coefficient, standing waves, matching with a stub, and a chart of Smith.

Compare with: `(ZL - Z0) / (ZL + Z0)`.

## W4. Waves in 3D (done for one frequency)

It is in the part **Materials**, with **3D** and the study **Waves**: cores, blocks, cylinders and coils, metals and insulators, sources and a wave that arrives. The outside is a layer of the kind CPML, and the far field comes from a box around the parts. It uses the processor: about 90 million cubes for each second in the computer of the tests.

Not done: pulses with many frequencies at the same time, the drawing of the pattern in 3D, metals that become hot, thin wires with their exact radius, and the graphics card. What follows is the plan as it was.

The same method of W2 with six fields. The far field comes from the fields on a box around the antenna.

A box of 100 x 100 x 100 cells has 6 million values, 24 MB, and it needs in the order of 1000 steps. That is 6000 million updates: some seconds in the processor, and it fits in the graphics card of a laptop. With 300 cells for each side it is 27 times more memory and 81 times more work.

Compare with: W1 for a dipole, and the resonances of a metallic box, which are exact.

# Quantum physics

| Stage | What can be done with it | New mathematics | Size |
|---|---|---|---|
| Q1. States of energy in 1D and 2D (done) | Wells, oscillator, double well, bands | Eigenvalues of a sparse matrix | Small |
| Q2. Complex unknowns (done in the part **Quantum**) | Schrodinger written in one line, packets in 2D | Steps that keep the probability | Medium |
| Q3. Atom of hydrogen (done) | Orbitals and transitions | Radial equation, spherical harmonics | Medium |

They are in the part **Quantum**, and what follows is the plan as it was. The example "Packet against a barrier" also does the tunnel effect in 1D, with the real part and the imaginary one as two equations.

## Q1. States of energy in 1D

A potential V(x) as a line of the list, and the program shows its levels, and the functions over them. The matrix is tridiagonal, so it takes milliseconds and it can follow a slider.

Compare with: the infinite well `n^2 pi^2 / 2`, the oscillator `n + 1/2`, and the atom of hydrogen without angular momentum, `-1 / (2 n^2)`, in atomic units.

## Q2. Complex unknowns (done in the part Quantum)

Packets in a plane have steps that are a product: the phase of the potential, and a formula of Pade along x and along y. Each one keeps the probability. Writing `j u_t = ...` as a line of the equations is not done. What follows is the plan as it was.

- `j u_t = -u_xx / 2 + V(x) u` in one line, with the phase as a color.
- A step that keeps the probability exactly, such as the one of Crank and Nicolson or the split one with a Fourier transform. The methods of today lose a very small part of it.
- In 2D: two slits, a barrier, a ring.

## Q3. Atom of hydrogen

- **States**: they have an exact formula, with Laguerre polynomials and spherical harmonics. They are drawn as a surface of constant probability, as a cloud, and as a plane with colors. The equations in 3D of today already draw a plane with colors.
- **Radial equation**: with numbers, for other atoms with a potential that is not only `1/r`.
- **Combinations** of states that change with time, which show how an electron oscillates, and so why it radiates. This joins this road with the one of the antennas.

Compare with: `-13.6 eV / n^2`, and the radius of Bohr.

A direct simulation in 3D is possible but not a good idea to start: `1/r` is infinite in the center, and the grid needs very small cells there.

# In all the stages

- The calculation runs in another thread, as now, with a quick picture first.
- Each new equation has a test with an exact solution, and the error has to fall as the theory says when the mesh is finer.
- The panel says what is not included in the result.
