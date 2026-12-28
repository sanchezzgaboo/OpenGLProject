# Smoke, flames, shock waves and heat: the film

This is about the result **Film** of the study **Smoke**, in the part **Materials**. For the final temperatures of something that needs hours there are two more results, **Final state** and **Hours**, with [another method](FLOW.md). The parts are the same ones for the three.

The film is of a gas that can be compressed, with the complete equations of Navier and Stokes, and it is shown as smoke of colors. The solids also have their temperature. It does not try to be as fast as the clock. It calculates each moment once, saves it as a film, and then the film can be played, stopped and seen in other ways.

The look comes from the projects of Sebastian Lague, [Fluid-Sim](https://github.com/SebLague/Fluid-Sim) and [Smoke-Simulation](https://github.com/SebLague/Smoke-Simulation), and from [his videos](https://www.youtube.com/@SebastianLague): colors that add up over black, dark solids, and a volume of smoke with its own shadow. Only the idea is his. The code and the method here were written from zero, and the method is another one: his air cannot be compressed and it is calculated in real time by the graphics card.

![Smoke](smoke.png)

*A cylinder in a smoke tunnel, a wing that stalls, an explosion next to a wall and white smoke around a ball in 3D.*

## How to use it

1. **Simulate**, **Materials**, **Smoke**. An inequality such as `x^2 + y^2 < 1` is a solid. In 3D the parts with sizes work too, and also inequalities with `z`.
2. Choose the **Wind**, or give a piece of **air** something to do: a speed, a temperature, smoke or a burst.
3. Look at the line under **Calculate**: it says how long it takes and how much memory it needs. **Detail** and **Time** change it.
4. Press **Calculate**, in the options or in the card that is over the black space. Nothing is calculated before that. **Only a draft** in the card makes a film with large bricks first, in about a minute, to see if the idea is good.

The examples say in **About this graph** what to look at and which number should come out. [How to check a result](GUIDE.md#how-to-check-a-result) has the ways to do it with your own.

| Option | What it is |
|---|---|
| Wind | Speed and direction of the air that arrives. Over 343 m/s it is supersonic |
| Solids | How many times faster than the real ones they become hot or cold, see [the temperature of the solids](#the-temperature-of-the-solids) |
| Sun | Its power and its direction |
| Viscosity x | More than 1 makes the air thicker. It is the same as a smaller or slower thing: only the number of Reynolds counts |
| Sides | **Open**, with a **Ground**, a **Tunnel** whose walls only stop the air that crosses them, or a **Closed** box |
| Space | What is calculated. If it is empty, it is chosen for the pieces |
| Smoke | Lines that enter with the wind: of all the colors, of two, or white |
| Time | How many seconds, and how many pictures. Between two pictures the smoke is moved with the air, so it is smooth |
| Sound | **Slower** is the usual one, see the limits |
| Detail | **Quick**, **Normal** and **Fine**: 320, 640 or 1120 bricks along the longest side. In 3D 0.26, 0.9 or 2.6 millions in all. **Draft** has 160, and 65 thousand in 3D |
| Cut at | In 2D, where the plane goes through the parts. The line under it says which ones it does not touch |

A piece of **air** has: **Blows** and its angle, **At** a temperature (over 700 degrees it glows), **Smoke** from 0 to 1 with the color of its line, and **Bursts with**, how many times the pressure of the air it has at the beginning. With **Heat** it is as a heater, in watts. A solid can have its **Heat** in watts, be **Fixed at** a temperature or start at one (**Starts at**), and it has its **Emissivity**. A **Fan** has its speed, and the pressure that stops it (**Up to**).

### The temperature of the solids

![Heat](heat.png)

*Three chips in a wind, a house with a heater, a bar of steel over a flame, and a cooler with a fan in 3D.*

It is calculated when something heats or cools the solids for a long time: watts, the sun, something that is always hot, or a different temperature at the beginning. If not, as in an explosion, they do not take heat, because in so little time they would not change.

The air changes in seconds. A piece of aluminium needs some minutes, and a wall of bricks some days. A film of days would take years to calculate. So **in the film the solids need less energy for each degree than the real ones**, and they change many times faster. The program chooses how many, so they are near their final temperature at the end, and the panel says it: *the film has 380 ms of the air and 15.8 min of the solids*.

- What is real: the heat that goes through each surface at each temperature, and where the hot and the cold places are.
- What is almost real: the final temperatures. The air sees solids that change slowly, but not as slowly as the real ones.
- What is not real: how the solids follow a fast change of the air. With **Solids** equal to 1 they are as slow as the real ones, and then a film almost does not change them.

If the temperatures still change at the end, the panel says how much. **Show**, **Heat** paints the solids and the air with the same colors, under each part there is its temperature and the heat that it gives, and **Graph** has the temperature of all of them along the film.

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
| Heat | Red where the air and the solids are hotter than outside, blue where they are colder |
| Speed | The speed, with threads that follow the air |
| Whirls | How fast and to which side the air turns |
| Pressure | Red over the one outside, blue under it |
| Shocks | Where the density changes, as in a schlieren photograph: shock waves, sound, hot air |

In 3D, **Seen as** has two ways to see it. **Cut** is a plane, with the same colors as a film in 2D, and the value under the mouse. **Cloud** is all the volume, with light and shadow.

**Colors to** is the value of the last color of the scale. If it is empty, each film uses its own largest value, so the same color is not the same number in two films. Write the same one in both to compare them.

In 2D the value under the mouse is written, and under the bar there is a graph with the force on each solid. **Films** has the list of all the ones that are saved, to open the graph that made each one or to delete it. They are in `%LOCALAPPDATA%\OpenGL Grapher\Films`, and one of the examples has from 30 to 170 MB. The program finds a film again when its graph is opened. If you change something that changes the result, it is another film, and the old one stays.

## The method

`src/physics/air/gas_kernel.cpp` has the formulas for one row of bricks, `src/physics/air/gas.cpp` the steps, the walls and the sides, `src/physics/air/gas_room.cpp` makes the problem from the pieces of the graph, and `src/physics/air/gas_film.cpp` is the file and the calculation in its own thread.

- **Unknowns**: density, momentum, energy and three colors of smoke in each brick. What a brick loses its neighbour wins, so nothing is lost.
- **Between the bricks**: the values at each face come from a formula of fifth order that looks at three groups of bricks and leaves out the ones that cross a shock wave (TENO5, Fu, Hu and Adams, 2016). So shocks take two or three bricks, and small whirls are not blurred. Inside of a strong shock it goes half of the way to the mean of each brick: without it, a shock that moves slowly leaves waves behind it that are not real, and they were 8 times larger.
- **What goes through each face**: the waves of the air at both sides (HLLC, Toro, Spruce and Speares, 1994). Next to a strong shock it changes to a more stable formula. With slow air the difference of speeds is made smaller, or the method itself would stop the whirls (Thornber and others, 2008). Only where a speed goes up and down from each brick to the next one it is left as it was, because that is not air.
- **Friction and heat** with the viscosity of the air, that grows with the temperature.
- **Air with a slower sound** (see the limits): with it, the pressure of the wind would heat and cool the air many times more than it really does. In a first version the centers of the whirls went to 40 degrees under zero in a house with a heater. So there the temperature only goes with the air or through it, and it is never hotter or colder than what is around it. With the real sound it is the complete equation of the energy.
- **Heat of the solids**: `src/physics/air/gas_heat.cpp`. Conduction inside of them, with steps that can be long (implicit, with conjugate gradients), eight steps of the air for each one. At the surface the temperature is between the one of the solid and the one of the air, by how much each one conducts, and what one of them loses the other one wins, exactly.
- **Radiation and sun**: the same method as in [the final state](FLOW.md#the-method): rays from each face, and what two faces exchange is the same in both directions.
- **Fans** with a pressure: `P (1 - v / V)`, that pushes the air in all the thickness of the fan.
- **Steps**: four parts for each one, of third order, that never make a new maximum (SSPRK(4,3), Spiteri and Ruuth, 2002).
- **Walls**: they can have any angle. The bricks inside of a solid have the values of their image at the other side of the surface, so a circle does not have steps. Where the air hits the wall fast, all its speed is reflected, or the shock would stay inside of the last brick.
- **Open sides**: sound goes out and does not come back. Where the wind goes out its whirls fade in the last bricks, so they do not pull air from outside. A shock wave that arrives at a side is partly reflected, so leave space for it.
- **Beginning**: the wind has a small sway and some noise, always the same ones. Without them the two halves of a wake are equal for a long time, and the whirls begin late.
- **Speed**: the processor does eight bricks at a time in all its cores. In a Ryzen 7 3700U they are from 2 to 4 million bricks for each step and second in 2D, and from 1.3 to 1.7 in 3D. The temperature of the solids only adds from 1 to 5 % to the time.
- **File**: 8 bits for each value, with more levels for the small ones. Each value is predicted from its neighbours, and only the difference is written (the predictor of JPEG-LS, and the codes of Rice). It is from a half to a tenth of its size.
- **Drawing**: in 2D the threads of **Speed** are a noise that is blurred along the air (LIC, Cabral and Leedom, 1993). In 3D each pixel goes through the smoke in small steps, and a lamp above gives it light and shadow.

## What it is compared with

`tests_gas` tests the method, and `tests_smoke` the walls, the files and the stops. `tests_smoke "a film.film"` writes the numbers of a film that is saved: the temperature of each solid, the heat that it gives, the force on it and how many times each second it goes up and down.

| Case | Compared with | Difference |
|---|---|---|
| Tube with air of two pressures (Sod) | Exact solution | 0.2 % of the density |
| The same with a pressure 100000 times larger | Exact solution | 4 % |
| Whirl that travels | Exact solution | 0.003 % with 128 bricks. Half of the size makes it from 4 to 8 times smaller |
| Sound after five waves | Exact solution | 0.07 % |
| Whirls that friction stops, 2D and 3D | Exact solution | 0.2 % and 0.5 % |
| Shock wave of a wedge at Mach 2 | Exact solution | 0.02 % of the pressure, 0.05 % of the angle |
| Cylinder at Mach 3: pressure at its front | Exact solution (Rayleigh), 12.06 times | -0.4 % |
| Distance from the cylinder to its shock wave | Formula from measurements (Billig, 1967) | 12 % with 40 bricks across it |
| Air between two walls that are not along the bricks | Exact solution | 0.7 % of the friction, 2.4 % of the force |
| Cylinder in a channel, Re = 20: force | Schafer and Turek, 1996: 5.58 | -5 % |
| The same with Re = 100: largest force, along | 3.23 | -5 %, and -4 % with 24 bricks across |
| How many whirls it has each second | 0.30 | -5 %, and -4 % with 24 |
| Largest force, across | 1.0 | -18 %, and -4 % with 24 |
| Explosion in a closed room: mass | It cannot change | 0.00001 % |
| A film with four stops, against one without them | The same | No difference |
| Rod of steel that becomes hot from one end | Exact solution | 0.04 % |
| Heat through a plate, 1 mm of air and a foam | Exact solution | 0.01 % |
| Closed box with a hot body and a heater: all the energy | It cannot change | 0.02 %, and 0.04 % with a slower sound |
| Box with a warm wall and a cold one, Ra = 100000: heat | De Vahl Davis, 1983: 4.519 | 0.8 % |
| Round bar in a wind, Re = 40: heat | Dennis, Hudson and Smith, 1968: 3.28 | 3 % |
| Hot bar that radiates, and a plate at the sun | Exact solution | 0.6 % and 0 % |
| Cooler of 20 W with a fan in 3D, at the end of its film | The final state, with [another method](FLOW.md): 78.8 °C | 76.0 °C, when 97 % of its heat already leaves |
| Fan with a curve in a duct | Exact solution | 1.3 % of the speed |
| Closed room with a slower sound, between 20 and 25 degrees: its coldest and hottest air | It cannot pass them | 0.001 degrees |
| Fan in air at 20 degrees: temperature | It cannot change | 0.001 degrees |

The cylinder in the channel has only 12 and 16 bricks across. The force across is the one that needs more of them: with 12 it is not good, with 16 it is 18 % too small, and with 20 and 24 it is 3 and 4 %. So **a solid needs at least 24 bricks across** to believe its forces. The panel says how many it has.

## Limits

- **The sound is slower.** A step cannot be longer than the time that sound needs to cross a brick, so a wind of 1 m/s would need 343 times more steps than what it moves. With slow air the program uses a sound that is six times faster than the wind. The smoke is almost the same one, and the differences of density in **Shocks** are larger than the real ones. **Real** uses the real sound, and it takes longer. With bursts and fast air it is always the real one.
- **The open sides keep the pressure of outside**, as the jet of a wind tunnel without walls. A solid that pushes the air down turns all the jet: in the example of the wing the wind leaves 19 degrees lower, and its lift divided by the air that crosses the space gives the same 19 degrees. In the open sky it would turn less. For a wing alone leave ten times its length above and below, with more **Detail**.
- **2D is not a cut of 3D.** In a plane the whirls join and become larger, and in the space they break into smaller ones. The force on a cylinder in 2D is larger than the real one. [The guide](GUIDE.md#the-same-thing-in-2d-and-in-3d) compares three examples in both.
- **A shape that is written without z has no end** in 3D, such as `x^2 + y^2 < 1`. The space has then only a part of it, as deep as 0.8 times its size, and nothing crosses its two sides. Its force is the one of that part. For a ball write also `z^2`.
- **The film in 3D only keeps how fast the air goes, and not to where**, because it would be three times larger. So **Speed** in a cut has no threads.
- **Turbulence**: there is no model for the whirls that are smaller than a brick. The method itself stops them, which is known as an implicit large eddy simulation. With a large number of Reynolds the large whirls are good, and the friction with the walls is not.
- **Fire** is only hot air. Nothing burns, so a flame does not make its own heat.
- **The air is always the same gas**, with the same specific heat. Over Mach 5 or 2000 degrees the real one breaks its molecules.
- **Memory of the picture**: with 8 bits, the values that are seen have an error of up to 0.8 % of the largest one. The calculation does not use them.
- **The solids change faster than the real ones**, as [it says above](#the-temperature-of-the-solids).
- **In the plane, a heat sink is worse than the real one.** The cut is the same for all its depth, so no air enters between the fins from the front. Use 3D for them.
- **Thin walls**: a wall needs two bricks at least, and the panel says when one is thinner. The fins of 1 mm of a real cooler are for **Final state**, whose bricks follow the faces of the parts.
- A closed room is not airtight: when its air becomes warm its pressure does not grow as in a bottle.
- Where the air leaves through an open side its temperature can be up to 0.3 degrees wrong, in the last bricks.
- The solids do not move.
