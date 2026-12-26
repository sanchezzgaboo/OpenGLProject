# Smoke, flames and shock waves

The study **Smoke** of the part **Materials** calculates a gas that can be compressed, with the complete equations of Navier and Stokes, and shows it as smoke of colors. It does not try to be as fast as the clock. It calculates each moment once, saves it as a film, and then the film can be played, stopped and seen in other ways.

The look comes from the projects of Sebastian Lague, [Fluid-Sim](https://github.com/SebLague/Fluid-Sim) and [Smoke-Simulation](https://github.com/SebLague/Smoke-Simulation), and from [his videos](https://www.youtube.com/@SebastianLague): colors that add up over black, dark solids, and a volume of smoke with its own shadow. Only the idea is his. The code and the method here were written from zero, and the method is another one: his air cannot be compressed and it is calculated in real time by the graphics card.

![Smoke](smoke.png)

*A cylinder in a smoke tunnel, a wing that stalls, an explosion next to a wall and white smoke around a ball in 3D.*

## How to use it

1. **Simulate**, **Materials**, **Smoke**. An inequality such as `x^2 + y^2 < 1` is a solid. In 3D the parts with sizes work too, and also inequalities with `z`.
2. Choose the **Wind**, or give a piece of **air** something to do: a speed, a temperature, smoke or a burst.
3. Look at the line under **Calculate**: it says how long it takes and how much memory it needs. **Detail** and **Time** change it.
4. Press **Calculate**. Nothing is calculated before that.

| Option | What it is |
|---|---|
| Wind | Speed and direction of the air that arrives. Over 343 m/s it is supersonic |
| Viscosity x | More than 1 makes the air thicker. It is the same as a smaller or slower thing: only the number of Reynolds counts |
| Sides | **Open**, with a **Ground**, a **Tunnel** whose walls only stop the air that crosses them, or a **Closed** box |
| Space | What is calculated. If it is empty, it is chosen for the pieces |
| Smoke | Lines that enter with the wind: of all the colors, of two, or white |
| Time | How many seconds, and how many pictures. Between two pictures the smoke is moved with the air, so it is smooth |
| Sound | **Slower** is the usual one, see the limits |
| Detail | 320, 640 or 1120 bricks along the longest side. In 3D 0.26, 0.9 or 2.6 millions in all |

A piece of **air** has: **Blows** and its angle, **At** a temperature (over 700 degrees it glows), **Smoke** from 0 to 1 with the color of its line, and **Bursts with**, how many times the pressure of the air it has at the beginning. A solid can be **Fixed at** a temperature.

### While it calculates

- The bar says how much is done and how much time is left. Under it there are the moment, the steps, the speed of the computer, the largest Mach number, how much the mass of the air changed, and the free memory and disk.
- A green point is **Stable**. If some value becomes impossible, the program goes back to the last good picture and tries again with shorter steps, and the point is orange. After five times it stops and says why. The film until there is not lost.
- **Pause** frees the processor. **Stop** saves everything, and **Continue** goes on later, also another day. The result is the same one, bit by bit, as without a stop.
- It works in another thread with low priority, so the program can be used. If you open another graph, a small bar over the drawing still says how it goes.
- It does not start if there is not enough memory or disk, and it stops by itself before the disk is full.
- If the program closes, it saves its state first. If the computer loses its power, the film is good until its last whole picture.

### The film

The film is played in a loop, and it can be dragged with its bar. **Show** has six views of the same film:

| View | What it shows |
|---|---|
| Smoke | The colors, and the light of what is hot |
| Heat | Red where the air is hotter than outside, blue where it is colder |
| Speed | The speed, with threads that follow the air |
| Whirls | How fast and to which side the air turns |
| Pressure | Red over the one outside, blue under it |
| Shocks | Where the density changes, as in a schlieren photograph: shock waves, sound, hot air |

In 2D the value under the mouse is written, and under the bar there is a graph with the force on each solid. **Films** has the list of all the ones that are saved, to open the graph that made each one or to delete it. They are in `%LOCALAPPDATA%\OpenGL Grapher\Films`, and one of the examples has from 30 to 170 MB. The program finds a film again when its graph is opened. If you change something that changes the result, it is another film, and the old one stays.

## The method

`src/gas_kernel.cpp` has the formulas for one row of bricks, `src/gas.cpp` the steps, the walls and the sides, `src/gas_room.cpp` makes the problem from the pieces of the graph, and `src/gas_film.cpp` is the file and the calculation in its own thread.

- **Unknowns**: density, momentum, energy and three colors of smoke in each brick. What a brick loses its neighbour wins, so nothing is lost.
- **Between the bricks**: the values at each face come from a formula of fifth order that looks at three groups of bricks and leaves out the ones that cross a shock wave (TENO5, Fu, Hu and Adams, 2016). So shocks take two or three bricks, and small whirls are not blurred. Inside of a strong shock it goes half of the way to the mean of each brick: without it, a shock that moves slowly leaves waves behind it that are not real, and they were 8 times larger.
- **What goes through each face**: the waves of the air at both sides (HLLC, Toro, Spruce and Speares, 1994). Next to a strong shock it changes to a more stable formula. With slow air the difference of speeds is made smaller, or the method itself would stop the whirls (Thornber and others, 2008). Only where a speed goes up and down from each brick to the next one it is left as it was, because that is not air.
- **Friction and heat** with the viscosity of the air, that grows with the temperature.
- **Steps**: four parts for each one, of third order, that never make a new maximum (SSPRK(4,3), Spiteri and Ruuth, 2002).
- **Walls**: they can have any angle. The bricks inside of a solid have the values of their image at the other side of the surface, so a circle does not have steps. Where the air hits the wall fast, all its speed is reflected, or the shock would stay inside of the last brick.
- **Open sides**: sound goes out and does not come back. Where the wind goes out its whirls fade in the last bricks, so they do not pull air from outside. A shock wave that arrives at a side is partly reflected, so leave space for it.
- **Beginning**: the wind has a small sway and some noise, always the same ones. Without them the two halves of a wake are equal for a long time, and the whirls begin late.
- **Speed**: the processor does eight bricks at a time in all its cores. In a Ryzen 7 3700U they are about 4 million bricks for each step and second in 2D, and 1.7 in 3D.
- **File**: 8 bits for each value, with more levels for the small ones. Each value is predicted from its neighbours, and only the difference is written (the predictor of JPEG-LS, and the codes of Rice). It is from a half to a tenth of its size.
- **Drawing**: in 2D the threads of **Speed** are a noise that is blurred along the air (LIC, Cabral and Leedom, 1993). In 3D each pixel goes through the smoke in small steps, and a lamp above gives it light and shadow.

## What it is compared with

`tests_gas` tests the method, and `tests_smoke` the walls, the files and the stops.

| Case | Compared with | Difference |
|---|---|---|
| Tube with air of two pressures (Sod) | Exact solution | 0.2 % of the density |
| The same with a pressure 100000 times larger | Exact solution | 4 % |
| Whirl that travels | Exact solution | 0.003 % with 128 bricks. Half of the size makes it from 4 to 8 times smaller |
| Sound after five waves | Exact solution | 0.07 % |
| Whirls that friction stops, 2D and 3D | Exact solution | 0.2 % and 0.5 % |
| Shock wave of a wedge at Mach 2 | Exact solution | 0.02 % of the pressure, 0.05 % of the angle |
| Cylinder at Mach 3: pressure at its front | Exact solution (Rayleigh), 12.06 times | -0.4 % |
| Distance from the cylinder to its shock wave | Formula from measurements (Billig, 1967) | 13 % with 40 bricks across it, 10 % with 80 |
| Air between two walls that are not along the bricks | Exact solution | 0.7 % of the friction, 2.4 % of the force |
| Cylinder in a channel, Re = 20: force | Schafer and Turek, 1996: 5.58 | -5 % |
| The same with Re = 100: largest force, along | 3.23 | -3 % |
| How many whirls it has each second | 0.30 | -6 % |
| Largest force, across | 1.0 | -22 %, and -6 % with 24 bricks across |
| Explosion in a closed room: mass | It cannot change | 0.00001 % |
| A film with four stops, against one without them | The same | No difference |

The cylinder in the channel has only 12 and 16 bricks across. The force across is the one that needs more of them: with 12 it is 55 % too large, and with 16, 20 and 24 it is 22, 11 and 6 % too small. So **a solid needs at least 24 bricks across** to believe its forces. The panel says how many it has.

## Limits

- **The sound is slower.** A step cannot be longer than the time that sound needs to cross a brick, so a wind of 1 m/s would need 343 times more steps than what it moves. With slow air the program uses a sound that is six times faster than the wind. The smoke is almost the same one, and the differences of density in **Shocks** are larger than the real ones. **Real** uses the real sound, and it takes longer. With bursts and fast air it is always the real one.
- **The open sides keep the pressure of outside**, as the jet of a wind tunnel without walls. A solid that pushes the air down turns all the jet: in the example of the wing the wind leaves 19 degrees lower, and its lift divided by the air that crosses the space gives the same 19 degrees. In the open sky it would turn less. For a wing alone leave ten times its length above and below, with more **Detail**.
- **2D is not a cut of 3D.** In a plane the whirls join and become larger, and in the space they break into smaller ones. The force on a cylinder in 2D is larger than the real one.
- **Turbulence**: there is no model for the whirls that are smaller than a brick. The method itself stops them, which is known as an implicit large eddy simulation. With a large number of Reynolds the large whirls are good, and the friction with the walls is not.
- **Fire** is only hot air. Nothing burns, so a flame does not make its own heat.
- **The air is always the same gas**, with the same specific heat. Over Mach 5 or 2000 degrees the real one breaks its molecules.
- **Memory of the picture**: with 8 bits, the values that are seen have an error of up to 0.8 % of the largest one. The calculation does not use them.
- The solids do not move, and they do not become warm: each one keeps its temperature, or it takes no heat.
