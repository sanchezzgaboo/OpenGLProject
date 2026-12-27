# Solids that bend, vibrate and move

How the program calculates what forces, heat, magnets, voltages and wind do to solid pieces, what it was compared with, and what it does not do.

![Solids that bend](bending.png)

*A tuning fork in its note, a ruler that bends a lot, a plate with a hole that is pulled, and a leaf of rubber that gives way to the wind. The colors are the stress or the movement.*

- [How to use it](#how-to-use-it)
- [What the words mean](#what-the-words-mean)
- [What can push](#what-can-push)
- [How it is calculated](#how-it-is-calculated)
- [How to know that it is right](#how-to-know-that-it-is-right)
- [What it does not do](#what-it-does-not-do)
- [Sources](#sources)

## How to use it

1. **Examples**, **Solids**, **Shelf with a weight**. Or **Simulate**, **Materials**, **Solids**.
2. Each line of the list is a piece: its shape as inequalities, and under it its material. Write what holds it and its forces there.
3. Choose **Held** in at least one piece, unless the forces are the same in all directions, as in a pipe with pressure. A piece that nothing holds would move away forever, so then the program only shows how it bends, and says so.
4. **At rest** is how it stays. **Vibrations** has its six slowest ways to vibrate. **In time** is the movement since the forces appear.
5. The real movement is usually too small to be seen. **Seen** says how many times larger it is drawn. The numbers are always the real ones.

The forces can have sliders, and in time they can be formulas with `t`, such as `5 sin(100 t)`.

| You want to know | Use |
|---|---|
| How much it moves, and if it breaks | **At rest**, **A little**, and compare the stress with the strength that is next to it |
| If a machine will make it shake | **Vibrations**, and compare its frequencies with the ones of the machine |
| What happens in a hit or in a sudden force | **In time** |
| A ruler, a cable, a leaf, rubber | **A lot** |

## What the words mean

- **Stress** is force over surface, in pascals. The color of von Mises puts the pulls in all directions in one number, to compare it with the strength of a metal. When it is over the strength, the metal stays bent.
- **Largest pull or push** has a sign: red is pulled and blue is pushed. It is useful for concrete, glass and rubber, that break when they are pulled.
- **Plate** is something thin, free to be thinner or thicker. **Long** is something that cannot grow along z, such as the wall of a dam. **Round** turns around the axis y.
- **Held** means that all the piece stays in its place. It can also be moved a known distance, as the jaw of a press.

## What can push

| | How it is calculated |
|---|---|
| Forces, pressure, weight | You write them in each piece |
| Heat | Each piece grows with its temperature, that comes from the heat study, with the losses of the currents |
| Magnets and currents | The magnetic field is calculated with the same triangles, and its force on each point comes from how the energy would change if that point moved (Coulomb, 1983). With **A lot**, the field is calculated again with the new shape until both agree |
| Voltages | The same, with the electric field |
| Wind | The air is calculated around the exact shape of the pieces. With **A lot**, again for each new shape |

So one drawing has the coil, the field, the force and the movement. The examples **Reed switch**, **Plates of a tiny switch**, **Why a transformer hums** and **Leaf that gives way to the wind** are made in this way.

## How it is calculated

**The equations.** The method is the one of the [other studies](FEM.md): triangles of second order that follow the borders, and that become smaller where the error is large. Each point has two unknowns, where it goes in x and in y. The solution is the shape with the least energy, which is what the equations of Euler and Lagrange say for something that does not move.

**Large movements.** The strain is the one of Green and Lagrange, that does not see a turn as a strain. The material follows the law of Neo and Hooke, so rubber can be pressed or pulled to the double without problems. Each result is found with the method of Newton, and with smaller steps of the force when it does not converge.

**Time.** The movement comes from the Lagrangian of the piece, its energy of movement minus the one that is bent. Each step is the one of Simo and Tarnow (1992), with the correction of Gonzalez (2000): it keeps the energy and the turning exactly, also with large turns. The usual methods make a piece that turns explode or stop. If a step does not converge, it is divided. The same idea, without triangles, is in [things that move](MECHANICS.md).

**Vibrations.** They are the eigenvectors of the stiffness and the mass, calculated around the shape with its forces. So a column with a weight vibrates slower, and a string that is pulled vibrates faster.

**Wind.** The equations of Navier and Stokes in the plane, for a flow that does not change, with triangles of Taylor and Hood (1973) and the method of Newton. Until a Reynolds number of 45 the air is the real one. Over it the air has whirls that come and go, and what they do in their mean is about what a thicker air would do. The program uses an air as thick as the one of a Reynolds number of 20. **That number was chosen** so that the forces on five blunt shapes are the ones of the experiments: it is a fit with one number, and not a prediction.

## How to know that it is right

Each row is a check in `tests/test_bend.cpp`. The difference is with a formula or a published value.

| | Program | Expected | Difference |
|---|---|---|---|
| Shelf with its weight | | Timoshenko | -0.24 % |
| Thick ring and pipe with pressure | | Lame | 0.1 % |
| Hollow ball with pressure, growth and stress | | Lame | 0.004 % and 0.4 % |
| Stress next to a small hole | 3.143 times | 3.14 | 0.1 % |
| Two metals that are heated | | Timoshenko, 1925 | 0.003 % |
| Strip that bends a lot | | elastica of Mattiasson, 1981 | 0.005 to 0.016 % |
| Rubber that is pulled to the double, and pressed to 70 % | | law of Neo and Hooke | 0.3 % and 0.6 % |
| Frequencies of a strip, three ways | | Euler and Bernoulli | 0.02 to 0.4 % |
| Column with a part of its limit load | | Euler | 0.007 % |
| Ring that becomes an oval | | formula of a thin ring | 0.08 % |
| Sound along a rod | | sqrt(E/density) | 0.01 % |
| Energy of a bar that turns and vibrates | | the same one | less than 1e-8 |
| Pull in the wire of a solenoid | 2.326 MPa | 2.340 MPa | -0.6 % |
| Air on a cylinder, Reynolds 20 and 40 | 2.02 and 1.51 | 2.045 and 1.522, Dennis and Chang, 1970 | -1.0 % and -0.6 % |

The forces of a fast wind, as a part of the pressure of the wind times the height:

| | Program | Experiments | Difference |
|---|---|---|---|
| Wall, 40 times taller than thick | 2.01 | 2.0 | 1 % |
| Thinner wall, 200 times | 2.08 | 2.0 | 4 % |
| Square | 1.64 | 2.05 | -20 % |
| Cylinder | 1.22 | 1.2 | 2 % |
| Box that is three times longer | 1.41 | 1.3 | 9 % |

To check a result of yours: change **Detail** to **Fine** and see if the number stays, look if what holds the pieces has the same force as what pushes them, and compare with the formula of a similar simple shape. Each example says its number and its formula.

## What it does not do

- **Metals that stay bent.** The stress grows without a limit. The program says when it is over the strength, but what happens later is not calculated.
- **Pieces that hit or slide.** Only a flat floor without friction. Pieces that touch in the drawing are glued. If a field brings two together, it says that they touch and stops.
- **3D.** It is a cut: a plate, something long, or something round. Things that twist, and plates that bend out of the drawing, are not there.
- **Vibrations of round things** are only the ones that are the same all around.
- **Wood and fibres**, that are harder in one direction, are as if they were the same in all.
- **Fields that change while it moves.** In time, the magnetic and the electric forces are the ones of the shape at the beginning, and so are the ones of the wind. A relay that closes needs the field again in each moment, and the voltage that the movement makes.
- **Wings and flags.** The air is the mean one and it has no thin layers next to the surface, so the lift of a wing and its stall are not right, and a flag does not wave.

What comes next is in [the road](ROADMAP.md).

## Sources

- J. C. Simo and N. Tarnow, *The discrete energy-momentum method*, 1992, and O. Gonzalez, *Exact energy and momentum conserving algorithms for general models in nonlinear elasticity*, 2000: the steps in time.
- J. L. Coulomb, *A methodology for the determination of global electromechanical quantities from a finite element analysis*, 1983: the forces of a field. A comparison of the ways to find them is in [this review](https://hal.archives-ouvertes.fr/hal-01960033).
- [Coupled magneto-mechanical problems, a review](https://core.ac.uk/download/334549608.pdf), and [circuits, fields and deformation in actuators](https://mdpi.com/2076-0825/8/1/22).
- [Stresses in an electric motor from its field](https://ppi-lms.polytechnique.fr/nicolas.triantafyllidis/PUBLICATIONS/Papers-pdf/92-IJSS-2022-Hanappier+Eric+Nick-eMotor-numerical.pdf).
- Fluids with solids: [a review of the methods](https://link.springer.com/article/10.1007/s11831-023-09907-y), and [how the forces go from one to the other](https://arxiv.org/pdf/2001.07947).
- C. Taylor and P. Hood, 1973: the triangles of the air. S. C. R. Dennis and G. Z. Chang, 1970: the cylinder in slow air. S. F. Hoerner, *Fluid-Dynamic Drag*, 1965: the forces of a fast wind.
- K. Mattiasson, 1981: the strip that bends a lot. R. C. J. Howland, 1930: the plate with a hole. S. Timoshenko, 1925: the two metals.
