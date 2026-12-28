# All the options of the simulations

<!-- Written by docs/make.py. Do not change it here: change src/document/help.cpp and run it again -->

The program shows the same texts: leave the mouse for a moment over the name of a row. The buttons and the boxes of each row have their own text too.

- [Materials](#materials)
- [Smoke film](#smoke-film)
- [Wires](#wires)
- [Antennas](#antennas)
- [Quantum](#quantum)
- [Equations](#equations)
- [Motor](#motor)
- [Lines](#lines)
- [Figure](#figure)

## Materials

Simulate, Materials. The pieces and the parts are in the list of lines, and these are the options of the calculation. Some rows are only there when they do something.

| Row | What it is |
|---|---|
| **View** | In 3D the whole parts are calculated. The 2D cut is only what a plane finds of them, as if it were the same along all of z. It is much faster, but air and fields cannot go around the parts through the third direction. |
| **Cut at** | The z of the plane that is seen in 2D. Move it to go through a window, a fin or a coil. What the plane does not touch is not in the calculation, and the line under it says which parts these are. |
| **Step** | The order of the work: first the parts are built, then the space is divided in small pieces, and then the field is calculated in all of them. |
| **Add** | New parts. Each one is a line of the list, where its sizes, its place and its material are written. The sizes can be formulas with sliders. |
| **Study** | What is calculated in these parts. The parts are the same ones for all the studies, so a design can be seen in all of them. |
| **Result** | A film has each moment of the air, with its whirls. The final state is how it ends after a very long time. Hours is how the parts become hot or cold until then. |
| **1 unit** | How long 1 is in the drawing. It changes the size of everything: a shape of 1 cm and one of 1 m do not have the same field, heat or wind. |
| **Shape** | What the drawing in the plane means in the space: something long that is the same along z, or something round that turns around the axis y. |
| **Frequency** | How many times each second the currents or the wave go and return. With 0 the current is constant. |
| **Voltage** | The shape of the voltage of the source, for the circuit of a transformer: a sine or a square one. |
| **Arrives** | A flat wave that comes from very far away, with its strength and its direction. |
| **Field E** | Direction of the electric field of the wave: out of the drawing, or in its plane. Metals and glass answer to each one in another way. |
| **Wind** | The air that arrives from outside. In Smoke, with 0 only the fans and the heat move it. In Solids it pushes the pieces. |
| **Air** | The temperature of the air that arrives, before the parts heat it. |
| **Sun** | Its light heats the surfaces that see it. The other parts give shadow, and glass lets it in. |
| **Swirls** | The whirls that are smaller than a brick mix the air too, and a formula counts them. Choose the one for the size of your problem. |
| **Time** | One result that does not change any more, or all that happens from the beginning, with how long it is and its number of steps. |
| **Look at** | What you want to know of the solids: how they stay with their forces, how they like to vibrate, or how they move from the beginning. |
| **Bends** | A little is the usual calculation of an engineer. A lot is for a ruler, a leaf or rubber: the shape changes so much that the forces are not the ones of the beginning. |
| **Weight** | The gravity, that pulls all the pieces down. A small piece almost does not feel it, and a bridge does. |
| **Pushed by** | What pushes the pieces, besides the forces that you write in each one: a magnetic field, an electric field, or the wind. |
| **Heat** | Things are larger when they are hot. If something does not let them grow they are pushed, and two different materials that are joined bend. |
| **Stops** | What takes the energy of a movement: each turn is a bit smaller than the one before. And a floor, for things that fall. |
| **Way** | The ways to vibrate, from the slowest one. The size of the drawing means nothing here: only the shape and the frequency are known, because the size depends on who shakes it. |
| **Seen** | Real movements are too small to be seen, so they are drawn many times larger. The numbers are always the real ones. |
| **Graph** | What the graph over the drawing has, along the time. Click it again to hide it. |
| **Outside** | A field that was already there before the parts, such as the one of the Earth. It is the same in all the space. |
| **Colors** | What the colors are. The scale at the right corner of the drawing says how much each color is. |
| **Colors to** | The value of the last color. When it is empty the program chooses it. Write the same number in two graphs, for example in 2D and in 3D, and the same color is then the same value in both. |
| **Parts** | How the parts are seen: with the colors of the field or the ones of their material, whole or cut open. |
| **Show** | What is drawn: the colors, the lines, and the mesh of the calculation. |
| **Space** | The colors of all the space, that can be seen through, and not only of a plane. |
| **Plane** | Where the colors are, and where the lines start. Write its place, or the name of a slider to move it. |
| **Lines** | Where the lines and the arrows start, and how many there are. |
| **Cut** | A straight line that measures what it crosses. Its values are in a graph over the drawing, and a formula can be compared with them. |
| **Detail** | How small the pieces of the calculation are. Look at a new idea with Quick, and use Fine for the final numbers. If the result almost does not change between both, it can be trusted. |

## Smoke film

Simulate, Materials, Smoke, Film. How it works is in [the page of the film](GAS.md).

| Row | What it is |
|---|---|
| **1 unit** | How long 1 is in the drawing. In a film it changes a lot: a small thing has calm air around it, and the same shape in large has whirls. |
| **Show** | Six ways to see the same film. Changing it does not calculate anything again. |
| **Seen as** | Only in 3D. A cut has the same colors as a film in 2D, so both can be compared. A cloud has all the smoke, and what is behind is seen through it. |
| **Plane** | Only in 3D. Where the cut is. The plane xy is the one of a film in 2D. Its place can be the name of a slider. |
| **Colors to** | The value of the last color. When it is empty the program chooses it for each film. Write the same number in the film in 2D and in the one in 3D, and the same color is then the same value in both. |
| **Light** | How bright the smoke is. In a cloud, also how much it hides. |
| **Plays in** | How long the film takes on the screen. The real time is written next to it. |
| **Graph** | The mean temperature of each solid along the film. |
| **Wind** | The air that arrives, with its speed in m/s and where it goes. A breeze has 2, a strong wind 15, and a car in a highway 30. Over 343 it is faster than sound. |
| **Smoke** | The smoke that comes with the wind, to see where the air goes. It does not change the air. The parts that blow or are hot have their own smoke, with the color of their line. |
| **Sides** | What there is at the border of the space. |
| **Time** | How long the film is, in real seconds, and how many pictures are saved. |
| **Detail** | The size of the bricks. Draft is to see in a minute if the idea is good. The thin parts need at least two bricks, and the forces need 24 across the solid. |
| **Air** | Its temperature before anything heats it, and how thick it is. |
| **Solids** | The air changes in seconds and a solid in minutes or hours. So in the film the solids are faster than the real ones, and at the end they have almost their final temperature. |
| **Sun** | Its light heats the solids that see it. The other ones give shadow, and glass lets it in. |
| **Space** | The part of the air that is calculated. Leave enough space for the whirls behind a solid and for the hot air over it. A smaller space has smaller bricks, so it shows more. |
| **Sound** | Slow air is almost the same with a slower sound, and it is calculated many times faster. Use the real one to see sound waves. |

## Wires

Simulate, Wires: the magnetic field of currents that go through thin wires.

| Row | What it is |
|---|---|
| **1 unit** | How long 1 is in the drawing, and the radius of the wires. |
| **Made of** | The metal of the wires and its temperature. They decide the resistance, and not the field. |
| **R, L at** | The frequency for the resistance and the inductance that are written under each wire. |
| **Show** | Lines that follow the field, arrows, and a plane with its strength. They can be used together. |
| **Space** | The strength in all the space, that can be seen through, and not only in a plane. |
| **Plane** | Where the strength is seen, and where the lines start. Write its place, or the name of a slider to move it. |
| **Lines** | Where the lines and the arrows start, and how many there are. |
| **Cut** | A straight line that measures the field along it. A formula can be compared with it. |

## Antennas

Simulate, Antennas: wires with a source of radio frequency.

| Row | What it is |
|---|---|
| **Frequency** | Of the sources. An antenna works well when it is about half as long as the wave that is written here. |
| **1 unit** | How long 1 is in the drawing, and the radius of the wires. |
| **Made of** | Copper loses some power as heat. The ground is a perfect one at z = 0, and it reflects the wave. |
| **Show** | The gain is a surface that is farther away where the antenna sends more. The field and the wave are seen in a plane. |
| **Plane** | The plane where the field is seen, and its place. |

## Quantum

Simulate, Quantum: one particle in a potential.

| Row | What it is |
|---|---|
| **Space** | Where the particle is: along a line, in a plane, or around the nucleus of an atom. |
| **Units** | Atomic units have simple numbers. With nanometres and electronvolts the results are the ones of a real electron. |
| **From** | The limits of the space. There is a wall at each one, so leave them far from what matters. |
| **Protons** | The charge of the nucleus: 1 is hydrogen, 2 is helium without one electron. |
| **Look at** | The states have only one energy each, and their probability does not move. A packet is a particle that travels, and it has many energies. |
| **Starts at** | Where the packet is at the beginning, and how wide it is. |
| **Moves** | The speed of the packet at the beginning, as the phase that it turns for each unit of length. |
| **Time** | Play or stop, and how fast the time goes. |
| **States** | How many of them are calculated, from the lowest energy. |
| **Show** | The function itself, whose color is its phase, or its square, that is the probability to find the particle there. |
| **Direction** | States with the same energy that point to other sides. |

## Equations

Simulate, Equations: what changes with time, from a formula for its derivative.

| Row | What it is |
|---|---|
| **View** | Each unknown against the time, or one against another one in a plane. |
| **Energy** | The energy of the movement, and how much it changed by the errors of the calculation. With forces or friction it also changes for real. |
| **Space** | The dimensions of an equation such as u_t = u_xx, and the limits of its space. |
| **Points** | How many points there are in each direction. If the result changes with twice as many, there were not enough. |
| **Show** | How the values of a space of 3 dimensions are seen: all of them, or only a cut. |
| **Time** | How many seconds are calculated, and how fast they are seen. |

## Motor

Simulate, Motor: a stepper motor with its drive. How it works is in [the page of the motor](MOTOR.md).

| Row | What it is |
|---|---|
| **Motor** | Which one: the numbers of its datasheet. With them the turns of its coils and its magnet are found. |
| **Look at** | The movement in time, or the torque by the angle, the torque by the speed, and the shape of the currents. |
| **Supply** | Voltage and current of the drive. The current is RMS, as in the datasheets. |
| **Drive** | What connects the coils: a perfect one, a chopper as the ones that are sold, or only a voltage. |
| **Decay** | What the chopper does while the current is already enough. It changes the ripple, and how fast the current can go down. |
| **Steps** | In how many parts each full step of 1.8 degrees is divided. More parts shake less, and do not give more torque. |
| **Currents** | The shape of the current of each coil while the motor turns. |
| **Moves** | Its speed, how far it goes, and how fast the speed grows. Or theta(t) in the list, in degrees. |
| **Until** | The last speed of the curve. |
| **Load** | What the shaft has to move: a torque against the movement, and the inertia of what turns with it. Or M(t) in the list, in N m. |
| **Friction** | Of the bearings, always against the movement. |
| **Time** | How long it is calculated. The bar below chooses the moment of the drawing. |
| **Graphs** | What is seen below the motor. Move the wheel of the mouse over them to see less time, and click to go to a moment. |
| **Drawing** | The field between the teeth, from the finite elements, and the wheel of the rotor at the other side of its magnet. |

## Lines

Simulate, Lines: a cable or a track, with a source and a load.

| Row | What it is |
|---|---|
| **Look at** | The waves a long time after the source was connected, or how they go and return since then. |
| **Frequency** | Of the source. When the line is much shorter than the wave, it is only a wire. |
| **Time** | How long it is calculated. The wave needs some returns to become calm. |
| **Line** | Its length, the speed of the waves in it, and what it loses. |
| **Source** | Its voltage and its resistance. When the line has the same impedance, nothing returns from the source. |
| **Load** | What is at the end of the line. When it has the same impedance as the line, all the power arrives and nothing returns. |
| **Stub** | Another piece of line that is joined to this one, to cancel what returns from the load. |
| **Show** | The current together with the voltage, the chart of Smith, and how well it is joined at each frequency. |

## Figure

File, Figure for a document (Ctrl + P). How to use it in LaTeX is in [the page of the figures](FIGURES.md).

| Row | What it is |
|---|---|
| **Plot** | What the figure has: the graph, or one of the other plots that the program is showing, such as the values along a cut or the signals of the motor. |
| **For** | Sizes that journals and slides use. In a document the figure keeps its size, so all of them have equal letters and equal lines. |
| **Width** | Of everything, with the names and the numbers. In LaTeX, \the\linewidth divided by 28.45 is the width of your column in centimetres. |
| **Height** | Of everything, with the names and the numbers. |
| **Grows** | With several graphs, one under the other, the figure is taller, so each one keeps space for its names. Without it, all of them share the height of above. |
| **Letters** | Their size in the document. An article usually has 10 pt, and its captions 8 or 9. |
| **Lines** | Thickness of the lines of the graph. The axes are always thinner. |
| **Title** | Text over the graph. In a document, the caption usually has it. |
| **Frame** | The lines of the axes: a box, only the left and the lower side, two arrows that cross at the origin, or nothing. |
| **Grid** | Gray lines at the numbers, and also at the small marks if you want them. |
| **Ticks** | The small lines of the axes next to the numbers. |
| **Scale** | As on the screen keeps the proportion of the window. Equal makes a circle look round. Free uses all the space, with the limits of the page Axes. |
| **Box** | The edges of the cube around a drawing in space. |
| **Numbers** | The values along the edges of a drawing in space. |
| **Colors** | For paper makes dark the colors that would not be seen over white. Only black draws each line with another kind of dashes, for a journal without colors. |
| **Background** | White behind the figure. Without it the color of the page is seen, as in a slide. |
| **Place** | Where the names of the lines are. Automatic looks for the corner where they cover less, and with only one line it writes nothing. |
| **Columns** | How many names are in each row of the legend. In a graph that is not tall the program can use more. |
| **Border** | A thin line around the legend. |
| **Scale of colors** | What each color means, at the right of the drawing. |
| **Its name** | The text next to the scale of the colors, with its unit. |
| **Dots per inch** | Only for what is an image: fields, smoke, drawings in space, and the files PNG. 300 is enough for paper, and more makes a larger file. |
| **Name** | The text of an axis or of a line. Write formulas between $, as in LaTeX: Voltage $v_C$ (V). In gray is the one that the program writes if you do not. |
| **Limits** | The first and the last value. They can be formulas or sliders, such as -2pi or T. Empty: the program decides. |
| **Logarithmic** | Each step multiplies the value by 10. The values must be more than 0. |
| **Format** | How the numbers are written: with a power of ten apart, with prefixes such as k and m, as parts of pi, or all their digits. |
| **Each** | The distance between two numbers, such as 0.5 or pi/4. |
| **Only at** | The only places with a number, separated by commas: 0, D T, T. Write none to have no numbers. |
| **Written as** | What is written at the places of Only at, separated by commas: $0$, $DT$, $T$. |
| **Multiplied by** | For another unit: with 1000, a time in seconds has numbers in milliseconds. Write also the new unit in the name. |
| **Small marks** | How many are between two numbers. With -1 the program decides. |
| **Turned** | The angle of the numbers, for names that are long. |
| **Part of the height** | With several graphs, how tall this one is, compared with the others. |
| **In the legend** | Shows or hides its name. The line stays. |
| **Graph** | The number of the graph where this line is. With 2 or more, the figure has one graph under the other with the same horizontal axis, as an oscilloscope. |
| **Drawn as** | A line, steps, bars, stems, only marks, or an area until 0. |
| **Line** | Its dashes. As in the graph uses the one of the list. |
| **Thickness** | Of this line only. With 0 only its marks are drawn. |
| **Marks** | A symbol at the points of the line, so it is recognized without colors. |
| **Their size** | The width of each mark. |
| **One of each** | With 10, only one of each ten points has a mark. |
| **Error** | Bars over and under each point of a table: a number such as 0.1, a percentage of its value such as 5%, or a formula such as 0.02 y + 0.1. |
| **Color** | Of this line, only in the figure. |
| **Text** | What the note says. Formulas go between $. |
| **Its place** | The values of the graph where the note is. They can be formulas, so the note follows a slider. You can also drag it in the figure. |
| **Side** | Where the text is from that point. |
| **Arrow to** | The values of the end of an arrow that starts at the text. Empty: without an arrow. |
