# Guide

How to use the program, from the first line to a simulation whose numbers can be trusted. To install it, see [the page for Windows](WINDOWS.md).

- [The window](#the-window)
- [Ask the program](#ask-the-program)
- [The first graph](#the-first-graph)
- [The first simulation of each kind](#the-first-simulation-of-each-kind)
- [The same thing in 2D and in 3D](#the-same-thing-in-2d-and-in-3d)
- [How to check a result](#how-to-check-a-result)
- [Questions](#questions)

The other pages have everything in detail: [all the functions](FUNCTIONS.md), [all the options](OPTIONS.md) and [all the examples](EXAMPLES.md).

## The window

![The parts of the window](guide.png)

1. **Menus.** The same things as the buttons, with their shortcuts, and all the examples.
2. **2D, 3D and Simulate.** What the lines mean. 2D and 3D are for graphs. Simulate has six kinds of simulations.
3. **Options of the simulation.** Only in Simulate. They go from top to bottom in the order of the work: what is calculated, how it is seen, and the results.
4. **The list.** One thing in each line: a formula, a slider, a wire, a part. The results of a line are under it.
5. **About this graph.** What it shows and how to check it. All the examples have it, and you can write your own for your files. The button **i** at the right side shows it and hides it.
6. **The drawing**, with the scale of its colors at the right corner. The value under the mouse is always written.
7. **Buttons of the view.** Zoom, back to the start, settings, and the notes.

Every window can be moved, joined to another one or closed. **View**, **Windows** shows it again.

## Ask the program

You do not have to remember any of this:

- **Leave the mouse over a name** for a moment. The names of the rows, the buttons, the boxes, the functions and the menus have a text that says what they do. The boxes also say in what unit the number is.
- **Help** (F1) has a search in all its pages. Write `wind`, `bessel` or `undo`.
- **A red text** under a line says what is missing in it. **A wheel** in place of its color means that it is still being calculated.
- **A gray text** under a line is its result: an exact formula, a force, a temperature.
- **Ctrl + Z** undoes anything, also a change of an option or a whole example. So you can try things.

## The first graph

1. **File**, **New**, and write `y = a sin(x)`.
2. The program asks for `a`: click its button, and it becomes a slider.
3. Click the curve. Its zeros, its maximums and its minimums appear, and a click on one keeps its numbers.
4. In a new line write `y = d/dx a sin(x)`. The exact derivative is under the line.
5. Press the round button of `a` to move it.

[What you can write](../readme.md#what-you-can-write) has the rest: regions, equations, integrals, vectors, surfaces.

### An exact answer

1. Write `solve(a x^2 + b x + c = 0, x)`, and give a value to a, b and c with their buttons. Below the line there are the two answers with letters, and beside them their numbers.
2. Write `y = a x^2 + b x + c`. The points of the answers are where this curve crosses the x axis.
3. Write `steps(int x^2 e^(-x) dx)`. Each row has the rule that was used, as in a notebook. With the mouse over a rule you see it with letters.
4. Write `f(t) = dsolve(y'' + y'/2 + 4y = 0, y(0) = 2, y'(0) = 0)`. The formula is under the line, and the curve is drawn.

[The page of the exact answers](FORMULAS.md) has the rest, with what each one cannot do.

### The steps of an answer

1. Write `solve(cos(x) = x)`. The answer is a number, because this equation has no formula.
2. Click **Steps** next to it, or press **Ctrl + H**. A window shows each guess of the method of Newton-Raphson, and how the number of good digits grows about two times in each one.
3. Below there is the method for any function, who invented it, and the paper where that is written.
4. Try the same with `det(A)`, with `int x e^x dx`, with a `dsolve(...)` and with the line of a table that was fitted.

[How the answers are calculated](METHODS.md) has all the methods in one page.

### A measurement

1. Copy two columns of numbers in a spreadsheet, x and y.
2. Click an empty line of the list and press Ctrl+V. There is a table, and its points are drawn. Without a spreadsheet, use **Edit**, **Add a table of data**, and write one row for each point.
3. Press **Find a curve** below the table and choose **A line**. The new line has the formula and each letter with its error.
4. Compare the row Distance to the points with the error of your instrument. If it is much larger, the formula is not the right one. If it is much smaller, the formula has too many letters.

### A figure for a report

1. With any graph, press **Ctrl + P**. That is how it will be on paper.
2. In **For**, choose the width of your column. In the page **Axes** write the names, such as `Voltage $v_C$ (V)`.
3. Click **Save as...** and save the PDF next to your document. Click **Copy LaTeX** and paste it where the figure goes.
4. After a change in the graph, **Ctrl + E** writes the same file again.

The topic **Figures** of the examples has the signals of a converter, some measurements with their errors, and a diagram of Bode. [Their page](FIGURES.md) has the rest.

### A solid

1. Press **3D** and write `4 < x^2 + y^2 + z^2 < 9`. It is a hollow ball.
2. Below the line press **y**, beside Cut open. Now its inside is seen, and the lighter faces are the cut.
3. Its volume is there too: 79.59. The formula is 4/3 pi (27 - 8).

## The first simulation of each kind

Press **Simulate**, and choose the kind in the first two rows. Each one has a number at the end, to know that it went well.

### Equations

1. **Examples**, **Heat**, **Rod with two temperatures**.
2. Move `k` to 0.2 and press play. One end is at 100 degrees and the other one at 20.
3. At the end the temperature is a straight line between both: in the middle it is 60.

To make your own, write a line such as `u_t = 0.5 u_xx` for something in space and time, or `x' = -x` for only one number that changes.

### Wires

1. **Examples**, **Magnetism**, **Current loop**.
2. Move the mouse over the plane of colors to see the strength of the field.
3. The drawing is in centimetres, and the current is 1 A. The second line is the point (0, 0, 1), and under it there is the field there: 17.88 uT. The formula, `mu_0 I a^2 / (2 (a^2 + z^2)^(3/2))` with a = 3 cm and z = 1 cm, gives the same.

To make your own, write a curve with `t`, such as `(cos(t), sin(t), 0)`, and its current under it.

### Antennas

1. **Examples**, **Antennas**, **Half-wave dipole**.
2. Under the wire there is its impedance: about 72 ohm, and almost no reactance.
3. The gain is 2.14 dBi. The formula of the books for a very thin dipole gives 2.15.

### Materials

The shapes and the parts can be used in all the studies: magnetic field, electric field, heat, waves and smoke.

1. **Examples**, **Electric fields**, **Coaxial cable**. Each line is a piece: a region, what it is made of, and its voltage.
2. **Results** says that its impedance is 50.61 ohm. The formula, `60 ln(b/a) / sqrt(2.3)`, gives 50.6.
3. Move `a`, the radius of the wire in the center, and everything is calculated again.
4. Press **Mesh** to see the triangles, and **Cut** to have the values along a line.

To build something of your own: **File**, **New**, **Simulate**, **Materials**, and the step **1 Build**. **Add** has cores, coils, magnets, blocks, cylinders, heat sinks, rooms and fans. **Ready-made...** has whole devices, such as a transformer, to change them. The boxes under each part are its sizes, and they can be formulas with sliders. The other steps calculate it. In 2D a shape can also be written: `x^2 + y^2 < 1`.

### Smoke: air, heat and flames

1. **Examples**, **Smoke**, **Cylinder in a smoke tunnel**.
2. The space is black because the film does not exist yet. The card at the bottom says how long it takes. **Only a draft** is a film with large bricks, in less than a minute.
3. When it is ready, it plays. In **Show** choose **Speed** or **Whirls**: it is the same film, and nothing is calculated again.
4. The whirls leave the cylinder to one side and to the other one. The options have the graph of the force, and they say that it goes up and down about 9 times each second.
5. Now press **3D** in the row **View**. It is the same cylinder with another film, so it has its own card. A draft takes about 3 minutes, and it should give almost the same. [What changes and why](#the-same-thing-in-2d-and-in-3d).

For the final temperatures of something, such as a processor with its fan, choose **Final state** in place of **Film**. It only exists in 3D, it does not have a film to wait for, and it is ready in one or two minutes.

### Quantum

1. **Examples**, **Quantum mechanics**, **Levels of an oscillator**.
2. The levels are 0.5, 1.5, 2.5 and so on, with `V(x) = x^2/2`.
3. Click a level to see only its function.

### Lines

1. **Examples**, **Transmission lines**, **Quarter of a wave**.
2. Move `R` and look at the chart of Smith and at the sweep.
3. With the correct impedance nothing returns to the source, but only at one frequency.

### Motor

1. **Examples**, **Motors**, **NEMA 17 that turns**.
2. Move the bar of **Time**. The teeth that are yellow pull the rotor, and the coils change their colors with the current.
3. Choose **Full** in **Steps** and write 270 steps/s: it shakes and loses its steps. With **1/16** it follows.
4. **Look at**, **By speed** compares the torque with the one that the maker measured.

Everything about it, and what it says about the design of a drive, is in [the page of the motor](MOTOR.md).

### Solids that bend

1. **Examples**, **Solids**, **Shelf with a weight**. Move `F`.
2. The movement is drawn many times larger: **Seen** says how many. The numbers under each piece are the real ones.
3. Look at the color of the largest stress, and compare it with the strength that is written next to it.
4. **Look at**, **Vibrations** has the frequencies that make it shake.
5. Open **Tuning fork**, **Ruler that bends a lot** and **Reed switch** to see vibrations, large movements, and a magnetic field that moves iron.

How to draw your own piece, and what was compared, is in [the page of the solids](SOLIDS.md).

## The same thing in 2D and in 3D

![The same three things in 2D and in 3D](compare.png)

*Above, films in 2D. Below, the same graphs in 3D at the same moment, seen as a cut in the same place: a cylinder in a wind, a flame under a pot, and a cooler with a fan. The scale of colors is the same one in each pair. The first two are long shapes, so both are almost equal. The cooler has fins and an end, so they are not.*

A simulation in 2D is not a photograph of the one in 3D. It is another object: **the same shape, but without an end along z**. For something long, such as a wire, a chimney or a wall, both are almost the same. For something with an end, such as a cooler, a ball or a house, they are not.

| | In 2D | In 3D |
|---|---|---|
| `x^2 + y^2 < 1` | A cylinder without an end | The same cylinder, along all the space. For a ball write `x^2 + y^2 + z^2 < 1` |
| A part with its sizes, such as a **Block** | Only its cut counts, and its depth does nothing | It has its real end |
| Air that meets something | It can only go over it or under it, so it goes faster and pushes more | It also goes around its sides, if it has an end |
| Whirls | They join and become larger | They can break into smaller ones, and disappear sooner |
| A flame or a heater | A wall of fire along z | The same, if it is a shape without `z`. As a part, it takes air from all its sides, so it becomes thin and it cools sooner |
| A heat sink with fins along x | With an even number of fins, the plane at z = 0 goes between two of them: only the base is left | The air passes between all the fins |
| A window of a house | It only exists if the plane goes through it: move **Cut at** | It is always there |
| Detail | From 320 bricks along the side | Fewer bricks for the same time, so small whirls are not seen |
| Watts | For each metre, or divided by the depth of the parts | For the whole thing |

Some numbers of the program, with films of the detail **Draft**, to have an idea of how large the difference is:

| Example | What | 2D | 3D |
|---|---|---|---|
| Cylinder in a smoke tunnel | Largest speed of the air | 0.70 m/s | 0.70 m/s |
| | The force goes up and down | 9.2 times each second | 8.7 times each second |
| | Force along the wind, for each metre | 1.7 mN | 1.9 mN |
| Flame under a pot | Largest speed of the air | 1.4 m/s | 1.4 m/s |
| | Force that lifts the pot, for each metre | 15 mN | 17 mN |
| Processor cooler with a fan, as a film | Temperature of the fins at the end | 401 °C, because the cut goes between two fins | 129 °C |

The last number is still wrong: the bricks of that draft have 3.7 mm and the fins 1 mm. The **Final state**, whose bricks follow the fins, says 59 °C. A film that is only to look at can be a draft, but its numbers need several bricks in each thing that matters. The panel warns when a wall is thinner than two of them.

So **use 2D to look for an idea and 3D for the numbers of something that is not long**. To compare them well:

1. Use the same **1 unit**, the same wind and the same **Space**. A shape that is written has the same space in both.
2. In 3D choose **Seen as**, **Cut**, and the plane **xy**. It has the same colors as a film in 2D.
3. Write the same number in **Colors to** in both. If it is empty, each film has its own scale, and the same color is not the same value.
4. In 2D, look at the texts under **Cut at**. They say which parts the plane does not touch.
5. Compare films with bricks of about the same size: a draft in 3D can have bricks four times larger than a film in 2D. The panel says how many bricks there are across the solid.

## How to check a result

A simulation always gives a drawing, also when it is wrong. These are the ways to know it, from the fastest one:

1. **Look at the units.** Most of the mistakes are here. **1 unit** says how long 1 is: a house in centimetres is a house for ants, and its air does something else.
2. **Does it make sense?** Hot air goes up, a field goes around its current, something that receives watts is hotter than the air around it.
3. **What enters has to leave.** At the end, the watts of the parts are the ones that go to the air plus the ones that are radiated. The panel of a final state has both, and the line of each part has its own.
4. **Change the Detail.** Calculate it again with one step more. If the number changes 1 %, it is good to about 1 %. If it changes 20 %, it is not ready yet.
5. **Give it more space.** If the walls of the space are too near, the result changes when they go away.
6. **Compare it with a formula.** Take away the complicated things until what is left is in a book: a cylinder, a ball, a long wire, a plate. A cut can have a formula drawn over it, see **Ring and its formula along its axis** in the topic Magnetism.
7. **Compare it with another method.** The final state and the film of Smoke are two different methods, and the wires and the materials too.

All the examples of the topic Smoke, and many of the other ones, say in **About this graph** which number you should find. [This is the list](EXAMPLES.md).

Some numbers that are good to know:

| Case | What has to come out |
|---|---|
| Wind of speed `U` against a cylinder of diameter `D` | The whirls leave it about `0.2 U / D` times each second |
| Shock wave in front of something round, at Mach 3 | The pressure at its front is 12 times the one outside |
| Air that enters at 20 degrees and takes `P` watts | It leaves `P / (1200 Q)` degrees hotter, with `Q` in cubic metres each second |
| Center of a loop of radius `a` | `mu_0 I / (2 a)` |
| Inside of a long solenoid | `mu_0 N I / L` |
| Very thin half-wave dipole | 73 ohm and 2.15 dBi |
| Pulse in a coaxial cable of polyethylene | 66 % of the speed of light |
| Skin of copper at 50 Hz | 9.3 mm |

What the program was compared with, and how much it differs, is in [the method of the finite elements](FEM.md#tests), [the final state of the air](FLOW.md#what-it-is-compared-with) and [the film](GAS.md#what-it-is-compared-with).

## Questions

**The space is black and nothing happens.** The film is not calculated yet. Press **Calculate** or **Only a draft** in the card at the bottom.

**It says that it needs hours.** Choose a lower **Detail**, a smaller **Space** or less **Time**. If only the final temperatures matter, choose **Final state**.

**The film is ready, but I only see black.** **Show** is **Smoke** and nothing has smoke. Give some to a piece of air, or choose lines of **Smoke** in the wind, or look at **Heat** or **Speed**.

**The film in 2D and the one in 3D are not equal.** They are not the same object: see [above](#the-same-thing-in-2d-and-in-3d).

**In 2D my part is not there.** The plane does not touch it. Change **Cut at**.

**The cooler of a processor has 400 degrees in 2D.** The plane goes between two fins, so it calculates a plate without them. Use 3D.

**I changed an option and the film disappeared.** It is another film now, and the old one is still saved. Undo the change with Ctrl + Z, or open it in **Films**.

**I closed a window.** **View**, **Windows** has all of them, and **Restore the layout** puts everything back.

**Everything is slow.** Hide the lines that you do not need with a click on their icon, or use a smaller window. **Ctrl + Shift + P** shows what takes the time. While a film is calculated the processor is busy: **Pause** it.
