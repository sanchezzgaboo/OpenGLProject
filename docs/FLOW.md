# Air that moves, and heat: the final state and the hours

This is about two of the three results of the study **Smoke**, in the part **Materials**: **Final state** and **Hours**. The other one, **Film**, has each moment with its whirls and its sound, and it is [another method](GAS.md). Use this one for the final numbers of a heat sink or a house: a film has some seconds, and they need hours. Before, it was a study with the name **Air**, and the graphs of then open here.

It calculates how air moves around and inside of solid bodies, how much heat it takes from them, and the force that it makes on them. `src/physics/air/flow.cpp` has the method, and it knows nothing about the drawing. `src/physics/solid/solid_air.cpp` makes the problem from the parts.

## What it can answer

- **Why fins need a fan.** Fins only add surface. The heat goes from them to the air that touches them, and that air becomes warm. Without a fan it only moves because warm air is lighter, so it is slow and warm. With a fan there is always new cold air. In the examples, 65 W under the same fins are 101 degrees over the room without a fan, and 39 with one: 1.55 and 0.59 degrees for each watt. Painted black, the fins without a fan are at 89, because they radiate 15 W and not 5. With the fan only 1 W is radiated.
- **What a real fan gives.** The same fan, of 3 m/s and up to 12 Pa, only gives 64 % of its air against 14 fins, and the processor is 39 degrees over the room and not 33. From 8 to 24 fins its air changes little, from 0.0079 to 0.0076 m3/s, because a part of it goes around the fins. So up to 24 fins, more of them are always better here. In a closed duct it would be different.
- **How a house is ventilated.** Two windows, one at each side, let the wind go across. With only one, almost no air changes: in a room of 6 x 5 m with a wind of 2 m/s, the mean age of its air is 35 seconds with two windows and 33 minutes with one. A heater makes a layer of warm air under the ceiling. At night, after ten minutes, the air went from 30 to 21.6 degrees and the walls only to 29.7.
- **What the sun and the walls do.** In a closed room of brick, with 10 degrees outside and 800 W/m2 of sun, the air is 12 degrees over the outside without a window, and 20 with one of 1.5 x 2.5 m with glass. With 10 cm of mineral wool inside of the bricks, 500 W keep the air 25 degrees over the outside.
- **Why a dart has that shape.** The heavy barrel at the front has the center of mass, and the light flights at the back have most of the force of the air. When the dart is crooked, that force is behind the center of mass and turns it until it points forward. Without flights the force of the air is about 20 times smaller, and it is almost at the center of mass, so nothing corrects the dart.

## The method

- **Bricks**: as in [the other studies in 3D](FEM.md#in-3d). Each one has a pressure and a temperature at its center, and the velocity is at its faces (Harlow and Welch, 1965).
- **What moves with the air** goes to the next brick with a correction of second order that never makes a new maximum. So there is nothing colder than the coldest air.
- **Pressure**: it is the one that makes the air that enters in each brick equal to the one that leaves it (SIMPLEC, Van Doormaal and Raithby, 1984). It is most of the time of the calculation.
- **Heat**: air and solids are one problem, so the temperature of a wall is a result. Warm air goes up with the approximation of Boussinesq: its density is the same, except for its weight.
- **Turbulence**, one of three:
  - **Smooth**: only the bricks. For small and slow things, as a heat sink.
  - **Rooms**: a viscosity that grows with the speed and with the distance to the nearest wall, `0.03874 V l` (Chen and Xu, 1998). It was made for the air of rooms.
  - **Layers**: a viscosity from the law of the wall (LVEL, Agonafer, Gan-Li and Spalding, 1996). For bodies in a wind.
- **Radiation**: each face of a part sends from 24 to 512 rays, as a surface that shines the same in all directions, and they say how much it sees of each other face and of the outside. What two faces exchange is the same in both directions, so no heat is lost. A surface emits `emissivity sigma T^4`, gives back the rest of what arrives, and has its own temperature between the solid and the air. The outside is black and has the temperature of the air.
- **Sun**: 64 parallel rays from each face towards the sun give its shadows, with 80 % of the light through each glass. A surface takes a part of it (**Takes sun**), and gives back the rest in all directions, from face to face. Glass lets light pass, but not the radiation of warm things, so the heat stays inside.
- **Walls of several layers** are one **Room** inside of another one.
- **A fan** is a face with one speed, or a pressure `P (1 - v / V)` that depends on the air that crosses it: V is the speed when nothing stops it, and P the pressure that stops all the air. That is the static pressure of the data of a maker, and the fan also gives `rho v^2 / 2` to the air.
- **Age of the air**: each second it is one second older, and it moves and mixes as the heat does (Sandberg, 1981). It is 0 when it enters in a room. The air that leaves has the mean age `volume / flow`, for any flow. If something is produced everywhere in the room, as the CO2 of many people, its concentration is what is produced in each m3 and second, multiplied by this age.
- **In time**: the same rounds in each step, up to 60 pictures. The solids start with their own temperature, or with the usual one.

First there is a quick result with few bricks, and then the good one starts from it. It stops when the temperatures and the forces no longer change. Some flows never stop changing: a warm room, or the air behind a block. The panel says it, and what it shows is one moment near the mean.

## What it is compared with

`tests_flow` tests the method, and `tests_air` the examples.

| Case | Compared with | Difference |
|---|---|---|
| Air between two plates | Exact solution | 0.5 % |
| Box with a lid that slides, Re = 1000 | Ghia, Ghia and Shin, 1982 | 1.2 % |
| Box with a warm wall, Ra = 10^6 | de Vahl Davis, 1983: heat 8.80 | 0.3 % |
| The same in a cube, Ra = 10^5 | Tric and others, 2000: heat 4.337 | 0.2 % |
| A step, Re = 389 | Armaly and others, 1983, and later calculations | 2.2 % |
| Force on a thin plate | Blasius, with its correction | 2.1 % |
| Heat that moves with the air, in time | Exact solution | 0.3 % |
| Two bodies of 50 W in a wind | All their heat has to leave with the air | under 1 % |
| Light between two gray plates, and with a bright sheet between them | Exact solution | 0.03 % |
| Part that a black square sees of an equal one at the distance of its side | Exact, 0.1998 | 0.2 % |
| Sun on a cube, and on a floor with the shadow of the cube | Exact solution | 0.01 % |
| Temperature of a plate at the sun that only radiates | Exact solution | 0.01 % |
| Room with bricks and wool, and a heater inside | Formula of a wall in layers, with the usual resistances of the air | 2 % |
| Working point of a fan with a curve in a long duct | Formula of slow air | 1.1 % |
| Age of the air that leaves a room | `volume / flow` | 0.01 % |
| Walls with a law, the force and the velocity | Law of the wall | 0.2 % and 8 % |

### With another program

`benchmarks/flow/su2.py` gives the same bricks to [SU2 8.6](https://su2code.github.io), a program of open source, and compares the results. It has another method: its unknowns are at the corners, the pressure comes from artificial compressibility, and its turbulence is the SST model, with two more equations.

| Case, without a turbulence model | Result | Difference with large bricks | With bricks of half the size |
|---|---|---|---|
| Warm square bar in slow air, in 2D | Force | -1.3 % | -0.4 % |
| | Heat | +7.8 % | +3.0 % |
| House cut in 2D, two windows, slow air | Air that goes through | +12.6 % | +6.4 % |
| | Force of the wind | +6.6 % | +4.4 % |
| Flights and body of a dart, 17 m/s, 8 degrees, in 3D | Force across, which straightens it | +23 % | -0.3 % |
| | Force along | +27 % | +50 % |

- The two programs go to the same result when the bricks are smaller, except for the force along the dart. That one is mostly friction and small edges, and this program gives more. So the reason why a dart is stable can be trusted, and how fast it stops cannot.
- For the dart, the bricks are 4 times more, and not 8. The place where the force acts differs in 0.4 cm, in a body of 12 cm.
- The dart also agrees with the formula for a small plate as a wing: 0.056 N, or 0.073 N with the whirl of its edges, only for the flights. Here it is 0.069 N with the body.
- The 3D heat sink was also tried in SU2, with 38 000 bricks, but its result was not valid: the heat was lost on the way, and there was air colder than the room. A finer one did not fit in the time and the memory of the computer. So the numbers of the heat sinks are only compared with the balance of heat.
- The turbulence of **Rooms** and **Near walls** is not compared with SU2.

OpenFOAM was the first choice, but its installer for Windows was closed before it copied its files, so it has not been used.

## Limits

- **Bricks**: a round body has steps, and so its friction and the place where the air leaves it are not good. A square one is much better.
- **The turbulence is simple.** With two windows one in front of the other, the air that enters is 2.5 m3/s, and the simple formula for openings gives 1.5 to 2.1. A part of it is real, because the jet goes from one window to the other without stopping, but nothing here was compared with a measured house. Compare two designs, and do not trust the last digits.
- **The emissivity** depends on the surface and not only on the material, and the ones here are usual values: 0.09 for clean aluminium, 0.9 for paint. The same is true for the part of the sun that a surface takes: 0.65 for brick, 0.2 for white paint. The outside of a house has the same temperature in all directions, but a real sky is colder.
- **The flights of a dart** are thicker here (0.5 mm) than the real ones, the dart does not move or turn in the calculation, and 17 m/s and 8 degrees are examples, not a measurement.
- A **Room** that is the lowest part is on the ground: there is no air under it, no heat goes to the ground, and the ground does not stop the wind.
- A fan is a face with one speed. It has no blades and it does not turn the air. With a pressure it becomes slower when the fins are closer, but its curve is a straight line, and the one of a real fan has a wave in the middle.
- **The sun** does not move with the time, and there is no light from the rest of the sky. The glass does not become warm with the light, and it lets pass the same part at any angle. A real one reflects more when the sun is low against it.
- There is no humidity, and no air that enters through small holes. The outside of a house is a box with wind.
- The air has always the same density, so nothing near the speed of sound. For that there is the film.
- The change with the last bricks is in the panel. It was 10 % for the heat sink with a fan in **Normal**. Use **Fine** for a number that matters.

## References

- M. Sandberg, What is ventilation efficiency?, 1981.
- J. R. Howell, A catalog of radiation heat transfer configuration factors: two equal squares, one in front of the other.
- F. H. Harlow and J. E. Welch, Numerical calculation of time-dependent viscous incompressible flow of fluid with free surface, 1965.
- J. P. Van Doormaal and G. D. Raithby, Enhancements of the SIMPLE method for predicting incompressible fluid flows, 1984.
- Q. Chen and W. Xu, [A zero-equation turbulence model for indoor airflow simulation](https://aivc.org/sites/default/files/airbase_11624.pdf), 1998.
- D. Agonafer, L. Gan-Li and D. B. Spalding, The LVEL turbulence model for conjugate heat transfer at low Reynolds numbers, 1996.
- G. de Vahl Davis, Natural convection of air in a square cavity: a bench mark numerical solution, 1983.
- U. Ghia, K. N. Ghia and C. T. Shin, High-Re solutions for incompressible flow using the Navier-Stokes equations and a multigrid method, 1982.
- D. James and J. Potts, [Experimental validation of dynamic stability analysis applied to dart flight](https://link.springer.com/article/10.1007/s12283-018-0279-9), 2018. It measures real throws. Its numbers are not used here.
