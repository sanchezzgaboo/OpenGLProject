# All the examples

<!-- Written by docs/make.py. Do not change it here: change the lines with # of the file of the example and run it again -->

There are 303. Open them in the menu **Examples**. The same text is in the program, in the window **About this graph**: the button **i** at the right side shows it and hides it.

[Antennas](#antennas) | [Calculus](#calculus) | [Circuits](#circuits) | [Complex numbers](#complex-numbers) | [Data and units](#data-and-units) | [Dynamical systems](#dynamical-systems) | [Electric fields](#electric-fields) | [Electromagnetic waves](#electromagnetic-waves) | [Exact answers](#exact-answers) | [Figures](#figures) | [Fourier](#fourier) | [Functions](#functions) | [Heat](#heat) | [Induced currents](#induced-currents) | [Laplace](#laplace) | [Limits and sums](#limits-and-sums) | [Linear algebra](#linear-algebra) | [Magnetic materials](#magnetic-materials) | [Magnetism](#magnetism) | [Mechanics](#mechanics) | [Motors](#motors) | [Optics](#optics) | [Probability](#probability) | [Quantum mechanics](#quantum-mechanics) | [Signals](#signals) | [Smoke](#smoke) | [Solids](#solids) | [Solids in space](#solids-in-space) | [Special functions](#special-functions) | [Surfaces](#surfaces) | [Transmission lines](#transmission-lines) | [Vector calculus](#vector-calculus) | [Waves](#waves)

## Antennas

- **Folded dipole**. Its impedance is four times the one of a dipole.
  - *How to check it*: Its resistance should be near 300 ohm, about four times the 72 ohm of the dipole, with the same gain.
- **Formula of a dipole pattern**. The pattern that the books give, in spherical coordinates. L is measured in waves.
- **Half-wave dipole**. Move L to find where the reactance is zero.
  - *How to check it*: Its impedance should be near 72 ohm, almost without reactance, and its gain 2.14 dBi. The books have 73 ohm and 2.15 dBi.
- **Helix for 2.45 GHz**. It radiates along its axis.
- **Loop of one wave**. It radiates to the front and to the back.
- **Monopole over a ground**. The ground works as the other half of a dipole.
  - *How to check it*: Its resistance should be 36 ohm, half the one of the dipole, and its gain 5.15 dBi, that are 3 dB more.
- **Small loop of copper**. It loses most of the power in its own resistance.
- **Two dipoles with a phase**. a turns the direction of the waves.
  - *How to check it*: With the phase a = 0 the wave is equal at both sides.
- **Yagi of three elements**. Only one is fed. The others reflect and direct.

## Calculus

- **Area with rectangles**. The sum of the rectangles gets close to the integral when n grows.
- **Integrals and derivatives**. Under each line there is its exact result, when it exists.
- **Tangent line**. Drag a. The slope of the line is the derivative there.
- **Taylor series**. Raise N: the polynomial follows sin(x) farther from zero.

## Circuits

- **Buck converter**. A switch is on during a part D of each period. The voltage v goes to D V. Time in ms, L in mH and C in mF.
- **Buck converter with a diode**. With a diode in place of the lower switch the current cannot go back. Raise R: the current reaches 0 in each period, and v is more than D V. Time in ms, f in kHz, L in mH, C in mF.
- **Buck converter, formula and equations**. The wide lines are the formula of the inverse Laplace transform. The thin ones solve the differential equations. Time in ms, f in kHz, L in mH, C in mF.
- **Buck converter, inverse Laplace transform**. The voltage of the load Z(s) when the switch turns on, and D V. Change Z(s) to try another load, such as R + M s. In seconds, Hz, H and F.
- **Charge of a capacitor**. After R C seconds it has 63 % of the voltage.
  - *How to check it*: With R = 1 and C = 1 it should have 3.16 V at t = 1, and 4.97 V at t = 5.
- **Frequency response of a filter**. Decibels against the logarithm of the angular frequency. A small R gives a peak.
  - *How to check it*: With R = 0.5 the curve should have 6 dB at x = 0, where the angular frequency is 1: there |H| is 1/(R C w) = 2.
- **Rectifier with a capacitor**. The capacitor holds the voltage between the peaks. A larger C gives a smaller ripple. Time in ms and C in mF.
- **Response of an RLC circuit**. To a step, and the dashed one to an impulse. Try R = 0.
- **Three-phase voltages**. They add zero at any time.

## Complex numbers

- **Complex plane**. An ellipse and a disk written with |z|.
- **Magnitude of a function**. |sin(z)| is not limited by 1 in the complex plane.
- **Residues and a contour**. The integral around the circle changes when a pole gets inside of it.
- **Stems of a complex wave in 3D**. A complex wave of discrete time. Each stem goes from the axis of n to its value: the real part along y, and the imaginary one along z. How to check it: seen along the x axis, the points are on a circle that gets smaller. With r = 1 it does not, and with w = 2 pi/8 the ninth one is over the first one.

## Data and units

- **Fit a line to a measurement**. The voltage of a resistor against its current, with the errors of a multimeter. The slope is the resistance. How to check it: the points were made with 47 ohms, and noise of 0.05 V. The answer is a = 47.6 with an error of 0.5, so 47 is about one error away, which is normal, and b is almost 0.
- **Numbers with units**. Formulas with units, as in a notebook. The units are multiplied and divided too, and a sum of metres and volts is an error. How to check it: 5 mm + 2 cm are 25 mm. The energy is 1/2 m v^2 = 0.5 1200 27.78^2 = 463 kJ, and the resistor takes V^2/R = 1.44 W.
- **Resonance of a filter**. The amplitude of a circuit against the frequency, with a peak. Three letters are found: its height, its place and its width. How to check it: the points were made with A = 4, w = 3 and g = 0.8, and noise of 0.01. The answers are 4.03, 3.007 and 0.807, less than two errors away.
- **Something that cools**. A cup of coffee: the temperature each 2 minutes. The formula is the law of Newton, and T_0 is the temperature of the room. How to check it: the points were made with 22 + 68 e^(-t/15) and noise of 0.3 degrees. The answers are T_0 = 21.9, A = 68.0 and k = 0.066 (1/15 is 0.0667), each one nearer than its error.

## Dynamical systems

- **Epidemic**. S can be infected, I are infected and R are recovered. b is how fast it spreads.
- **Formula and steps in time**. The same equations in two ways: the drawing is calculated with small steps in time, and below each line there is its exact formula. How to check it: below each line, Now has the two values and they are equal. The last pendulum has no formula with usual functions, so it has only the steps.
- **Foxes and rabbits**. The foxes grow after the rabbits.
- **Lorenz attractor**. It never repeats. With p below 24 it stops at a point.
- **Van der Pol oscillator**. From any start it ends in the same cycle.

## Electric fields

More about it: [the method and its tests](FEM.md).

- **Capacitor of two disks**. The drawing turns around the y axis. The field is also outside of the plates, so it has more capacitance than the simple formula.
  - *How to check it*: It should have 4.44 pF. The simple formula, 6 e0 A/d, gives 4.17 pF, because it forgets the field that is outside of the plates. With a smaller d both are closer.
- **Coaxial cable**. With b/a = 3.6 and polyethylene it has 50 ohm.
  - *How to check it*: Its impedance should be 50.6 ohm. The formula is 60 ln(b/a) / sqrt(2.3). The wave goes at 65.9 % of the speed of light, that is 1/sqrt(2.3).
- **Point against a plane**. The field is largest at the point: this is why the spark starts there. r is its radius.
- **Three wires of a line**. The voltages of a line of three phases at one moment, over the ground. Move t.
- **Track of a circuit board**. A track over a ground plane is a line: w is its width. With 1.7 mm it has 50 ohm.
  - *How to check it*: With 1.7 mm its impedance should be 49.8 ohm, and the wave goes at 55 % of the speed of light.

## Electromagnetic waves

More about it: [the method and its tests](FEM.md).

- **Crystal of rods**. Rods of alumina at the same distance. Some frequencies cannot go through: it is a mirror without metal. Move f, in GHz.
- **Dipole and a metal plate**. The plate returns the wave that would go behind, so there is more of it at the front. It works best when the plate is at a quarter of a wave.
- **Dipole in 3D**. Two metal rods with a source between them, of half a wave together. The impedance of the source is near 73 ohm, and the wave goes away to the sides and not along the rods. Change f, in GHz: the current is easy to send only when the rods have the correct length.
  - *How to check it*: Its directivity should be about 1.67. The one of a very thin dipole of half a wave is 1.64.
- **Drop of water**. An index of 9: inside, the wave is nine times shorter, and at some frequencies it stays there. Move f, in GHz.
- **Fiber of glass**. A strip of glass keeps the wave inside, because it reflects at its borders. n is its index.
- **Lens of glass**. A flat wave becomes a small point. n is the index of the lens, and with more of it the point is nearer.
- **Loop antenna in 3D**. A coil of one turn with a current that changes 5e8 times in each second. It sends the same wave in all the directions of its plane, and nothing along its axis.
  - *How to check it*: Its directivity should be about 1.48. The one of a very small loop is 1.5.
- **Metal cylinder**. The shadow behind it is never complete. Change the frequency f, in GHz.
- **Parabolic reflector**. A current in the focus of a parabola. All the wave goes to one side.
  - *How to check it*: Power of the currents and Goes away must be equal: the metal does not take any.
- **Prism**. Glass turns the wave, as Snell says. a is the direction where it arrives.
- **Two slits**. A wall of metal with two holes. d is the distance between them, in waves of 3 cm. The curve around has the power in each direction.
  - *How to check it*: The first dark direction should be near 11 degrees, and the next bright one near 22, where d sin(angle) is one wave.
- **Two sources with a phase**. Two currents at half a wave. a is the phase of the second one, in degrees, and it turns the beam without moving anything.
  - *How to check it*: Power of the currents and Goes away must be equal.
- **Wave against a block of glass**. A flat wave arrives from the left. Inside of the glass it is slower, so its waves are shorter, and some of it returns.
- **Waveguide**. Two plates of metal, 2 cm apart, with E along z. Under 7.5 GHz the wave cannot travel between them: move f.
  - *How to check it*: Between two plates at 2 cm, a wave needs more than c/(2 * 2 cm) = 7.49 GHz. At 10 GHz the distance between two equal places is 45 mm, and not the 30 mm of a wave outside.

## Exact answers

- **Formula of a circuit**. The formula of an RLC circuit that is connected to 5 V: it is found once, and the sliders move it. How to check it: the voltage v ends at the 5 V of the source, and the current i at 0. With R = 0 nothing takes the energy, and v goes from 0 to 10 V for ever.
- **Formulas of differential equations**. Differential equations of several kinds. Give the answer a name to draw it. How to check it: the slope of f at each place is what its equation says: d is 0 everywhere.
- **Integral step by step**. An integral as it is done by hand. Each row says the rule and what it gives. How to check it: the slope of the answer, the dashed curve, is over the function that was integrated.
- **Numbers with 50 digits**. Digits that a normal calculation does not have. Below each answer there is the normal one, to compare. How to check it: the first line is so near to a whole number that with 16 digits it looks like one. The second one is pi, from another formula.
- **Series of Taylor and of Laurent**. The powers of a function around a point. The polynomial follows the function near 0, and the row says how far. How to check it: move N. With each power the curve follows the sine farther. The coefficient of 1/x in the last one is the residue of the line below it.
- **Solve an equation with letters**. All the answers of an equation, with its letters. The points are the places where the parabola crosses the x axis. How to check it: move a, b and c. The two points stay on the parabola, and with b^2 < 4 a c the answers have j and the points are gone.
- **Sums with binomials**. Sums where n is a letter have a formula too. Each stem is the sum, and the curve is the formula. How to check it: the curve goes through the points. The sum of a whole row of the triangle of Pascal is 2^n.
- **What a letter is**. assume says what a letter is, and the formulas of the other lines are shorter then. How to check it: hide or delete the line with assume. The square root is then |a| |b|, and the integral asks for the value of a, because with a < 0 it has no end.

## Figures

More about it: [figures for a document](FIGURES.md).

- **Bode diagram of a filter**. The gain and the phase of a low pass filter of second order against the frequency, with a logarithmic axis. Press Ctrl + P to see it. Move Q: over 0.7 the gain has a maximum before the frequency f_0. How to check it: far over f_0 the gain falls 40 dB in each decade. At f_0 it is 20 log(Q), and the phase is -90 degrees.
- **Measurements with their errors**. A figure for a report of the laboratory: the points of a table with their errors, and the line that is nearest to them. Press Ctrl + P to see it. In the page Lines, the row Error of the table has 2% of the value and 0.05 V more, as in the datasheet of a multimeter. How to check it: the slope is the resistance. The points were made with 47 ohms, and the line crosses almost all the bars.
- **Signals of a converter**. The signals of a buck converter in one figure: one graph under the other with the same time, as in a book. Press Ctrl + P to see it. The numbers of the time are DT and T, and they follow the slider of D. Time in us, L in uH. How to check it: in each period, the area of the voltage of the inductor over 0 is the one under 0, because its current is the same at the start and at the end. The current is around D V/R = 3 A, and it changes D (1 - D) V T/L = 1.2 A.

## Fourier

- **Arguments of a series**. The phase of each coefficient of a square wave.
- **Magnitudes of a series**. The spectrum of a square wave.
- **Series of a square wave**. The coefficients c(n) are integrals. Raise N to add terms.
- **Series with any period**. A sawtooth of period T.
- **Square wave with four terms**. The first terms of the series, written one by one.
- **Transform and its inverse**. g is the same as f.
- **Transform of a cosine**. Two deltas, at -a and a.
- **Transform of a pulse**. And the pulse again, from only the frequencies between -W and W.

## Functions

- **Circle and heart**. Any equation with x and y is drawn, although y is not alone.
- **Colors and styles**. C and D are colors that change with the place. The menu of each line chooses them.
- **Curves with jumps**. The jumps are not joined by a line.
- **Parabola with sliders**. Move a, b and c to see what each one does.
- **Parametric curves**. A point that depends on t. The last one can be dragged.
- **Pieces and limits**. Conditions between { }: for a function with pieces, for a part of a curve and for the limits of a slider.
- **Polar curves**. r and theta. Move a to change the petals.
- **Regions**. Inequalities are filled. With < or > their border is dashed.
- **Your own function**. f is used by the other lines.

## Heat

- **Against its exact solution**. The dashed curve is the formula, and the wide one is calculated.
  - *How to check it*: Both curves are one over the other. At t = 5 the center is 0.0072, that is e^(-0.1 pi^2 5).
- **Block cut by a plane**. Move h to see the temperature in another plane.
- **Coil that becomes hot**. A coil of copper with a core of iron, from the moment when its current starts. The copper becomes hot first, and the iron follows it.
- **Cube that cools**. A hot cube whose faces are at zero degrees. The corners are the first ones to cool.
  - *How to check it*: At t = 2 the center should be at 46 degrees. The exact solution, a sum of cosines, gives 46.07.
- **Cube with a hot core**. The heat goes from the center to the whole cube. It is insulated, so it ends at the same temperature everywhere.
  - *How to check it*: No heat leaves, so all the cube goes to the mean temperature, 8.6 degrees: the volume of the hot ball, over the volume of the cube, times 100.
- **Cube with two heaters**. s is the heat that they give, and the faces are at zero degrees. In the end nothing changes.
- **Heat sink in 3D**. A chip under a base of aluminium with fins. The cooling of the air is the value of the box of above: with a fan it is between 25 and 100.
- **Heat sink that warms up in 3D**. The chip is switched on at t = 0. Its heat first goes up through the base, and then along the fins. The graph has the mean temperature of each part.
- **Heat sink with fins**. A chip gives P watts. The fins have more surface to lose them. h is the cooling of the air.
- **Inductor that becomes hot in 3D**. The wire has resistance and the core has losses. The heat goes through the iron, and the air takes it from all the surfaces.
- **Insulated rod**. No heat goes out, so the area does not change.
  - *How to check it*: No heat leaves, so all the rod goes to the mean value, sqrt(pi)/6 = 0.295.
- **Pipe heated by induction in 3D**. Nothing touches the pipe. The coil induces currents in it, and they make it hot. The coil becomes hot because of its own resistance.
- **Plate with a hot disk**. The height and the color are the temperature.
  - *How to check it*: No heat leaves, so all the plate goes to its mean temperature, 27.5 degrees.
- **Rod with two temperatures**. One end at 100 degrees and the other one at 20.
  - *How to check it*: At the end the temperature is a straight line between both ends, so in the middle it is 60 degrees. With a larger k it arrives sooner.
- **Track that gets hot**. A thin track of copper of 35 um on a board. I is its current.
- **Wire with insulation**. Under some thickness, d, the insulation makes the wire cooler, because it has more surface. The copper of a hot wire has more resistance.

## Induced currents

More about it: [the method and its tests](FEM.md).

- **Coil that is switched on over a plate in 3D**. A voltage is connected to the coil at t = 0. The plate answers with currents that go against it, first under the wires, and then they spread and vanish.
- **Copper against a moving field**. A field of 50 Hz tries to go through a pipe of copper. d is its wall. The field inside is smaller and late.
- **Current that enters in a bar**. A constant current starts at t = 0 in a bar of copper of 2 cm, and returns in the other one. At first it is only at the surface, and it needs some milliseconds to use all the metal.
- **Field that turns**. Three coils with currents that are 120 degrees apart, as in a motor of induction. The field at the center turns and is always equally strong.
- **Induction heater**. A flat coil under a pan of steel. The drawing turns around the y axis. The heat of the pan is under its line.
- **Plate with a hole in 3D**. Problem 7 of TEAM, that is used to compare programs with measurements: a coil over a thick plate of aluminium, whose hole is not in its center. The plate has four blocks that touch, so the currents go from one to the other, and around the hole.
- **Ring that jumps in 3D**. The currents of the ring are against the ones of the coil, so the field pushes it up. With a lower frequency they are weaker and the push is smaller. The force is under the ring.
- **Skin effect**. At a high frequency the current goes only near the surface, and the resistance is larger. The wire has a radius of 1 mm.
  - *How to check it*: The resistance should be 10.79 mohm for each metre. The formula with Bessel functions gives the same, and it is 1.97 times the 5.49 of a constant current. The current stays in the first 0.3 mm.
- **Two wires with a return**. The currents are in opposite directions, so they go to the sides that look at each other. In the plate there are currents too.

## Laplace

- **Poles in the complex plane**. The height is |F(s)|. The two peaks are the poles of a damped oscillation.
- **Second order system**. d is the damping and w the natural frequency. Below 1 it goes over the final value.
- **Transform and its inverse**. F(s) is written under its line, and g comes back to f for t > 0.

## Limits and sums

- **A sum that gets close to its value**. The sums of the first N terms of 1/n^2 and of 1/n. The first ones have a ceiling, and the other ones grow as a logarithm. How to check it: the points of S stay under the line pi^2/6. The ones of H follow ln(N) + 0.5772, the constant of Euler: move the mouse over N = 10, where H is 2.929.
- **Formulas of finite sums**. The end of a sum can be a letter. Then its formula is shown. How to check it: with N = 10 they are 55, 385, 3025, 2047 and 10/11. Change N and the numbers change, but the formulas do not.
- **Fourier series with all its terms**. The series of a sawtooth and of a square wave, with N terms and with all of them. The exact ones are straight lines. How to check it: with N terms there is a peak of 9 % beside each jump, the phenomenon of Gibbs, which gets thinner but not smaller. In the sum of all the terms it is not there.
- **Limits from the left and from the right**. A function that jumps at x = 1, and a line for each kind of limit. The side is a sign after the place. How to check it: at x = 1 the curve comes from the left at 2 and from the right at 3, and these are the two answers. The limit from both sides does not exist, so its line says both numbers. At x = 0 both sides agree.
- **Limits of indeterminate forms**. 0/0, infinity - infinity, 1^infinity and infinity/infinity. Each line has its exact value. How to check it: 1, 1/2, 1/2, e^3, 0 and -1. The last one is a known trap for computers: with x = 40 a calculator already gives 0, because e^(-x) is lost. The program does not use large numbers, it writes the function as a series.
- **Limits of two variables**. A limit of two variables exists only if all the ways to arrive give the same number. How to check it: in the first surface, walk along x = y and along the axis x: one arrives at 1/2 and the other one at 0. The second surface is closed at the origin.
- **Power series and where they converge**. Series of powers of x. The program finds the function and where it converges: outside of there nothing is drawn. How to check it: x^n gives 1/(1 - x) only between -1 and 1. The one with factorials converges everywhere and is e^x. Move N: the polynomial follows its curve further each time, but never out of the interval.
- **Sums without an end**. Sums that converge, with their exact value, the test that shows it, and one that does not converge. How to check it: pi^2/6 = 1.6449, ln(2) = 0.6931, pi/4 = 0.7854, e = 2.7183 and 1. The terms of 1/n also go to 0, but its sum is infinite.
- **The derivative is a limit**. The slope between two points that get closer. Its limit is the derivative, and here it is a new function. How to check it: g is 3x^2 - 3 and it is exactly over the derivative. Move h to 0.01, and the dashed curve gets to the same place.

## Linear algebra

- **A matrix moves a curve**. A circle becomes an ellipse. Its area is multiplied by det(M).
- **Matrices**. Inverse, determinant, eigenvalues and products. B' is the conjugate transpose.
  - *How to check it*: The determinant of A is 2 * 3 - 1 * 1 = 5, and the eigenvalues, 1.382 and 3.618, multiply to 5 and add up to 5.

## Magnetic materials

More about it: [the method and its tests](FEM.md).

- **Build a transformer**. Step 1 is what is built: a core of iron sheets and two coils. A dot is a wire whose current comes to you, and a cross one that goes away. Drag the parts, or write their sizes. Then go to the step 2 to see the mesh, and to the step 3 to see the field.
- **Circuit of a mains transformer in 3D**. Write the core, the turns and the gauge of each wire, and the program finds the circuit: the resistance of the copper, the leakage, the inductance that magnetizes the core, its losses, and the voltage with and without load. The voltages are the largest ones of each turn: 170 V is 120 V of a wall.
- **Coil of a converter**. A transistor connects 12 V to this coil 100000 times each second, during 5/12 of the time, and the load has 1 ohm. The voltage is a formula with t. With a small gap g the ferrite saturates, and the current has peaks.
- **Converter transformer with foil in 3D**. A transformer of 50 kHz with a square voltage. The first coil is Litz wire and the second one is a sheet of copper in each turn, for a large current. A square current has also 150 kHz, 250 kHz and more, and they use less of the metal: the panel says how many times larger the resistance is. Change the thickness of the sheet with S: near 0.1 mm it loses the least, and more copper loses more.
- **Core with a gap**. Most of the energy is in the gap, although it is small. Move g: the inductance is almost 1/g.
  - *How to check it*: The field in the gap should be 0.60 T. The formula mu_0 N I / g gives 0.63 T, because it forgets the iron and the field around the gap.
- **Design of an inductor in 3D**. With a larger gap the inductance is smaller, but the core saturates with a larger current. The graph is the inductance that is left over a constant current, as the makers of cores give it.
- **Halbach array**. Each magnet is turned 90 degrees from the one before. The field is strong at one side and almost nothing at the other one.
  - *How to check it*: The field at the same distance should be 442 mT under the magnets and 27 mT over them.
- **Inductor of a converter in 3D**. The voltage of the coil changes as in a buck converter of 12 V to 4 V: 8 V during a part D of each period T, and -4 V during the rest. So the current goes up and down in straight lines, with the slope V / L.
- **Inductor with a gap in 3D**. Almost all the energy is in the air of the gap. The cut goes up through the central leg: the field H is much larger in the gap, but B is almost the same. With a larger gap the inductance falls.
- **Iron that saturates**. With more current the field stops growing, and the inductance goes down.
- **Magnet and iron**. d is the distance. The force between them grows quickly when it is small.
  - *How to check it*: The force of the magnet and the one of the iron must be equal and opposite: about 730 N for each metre.
- **Magnet over a plate in 3D**. A block of neodymium that is attracted by a plate of steel. Change the distance d, and look at the force.
- **Magnetic shield**. A field of 1 mT comes from the left. The iron takes it, and little goes inside.
  - *How to check it*: With 1 mT outside there should be 3 uT inside, about 330 times less.
- **Motor with two magnets**. A cut of a motor of direct current. The torque is under the rotor. a turns it, and the current changes its side as with brushes.
- **Solenoid and plunger in 3D**. The coil pulls the bar of steel to its center. Move h and look at the force of the plunger: it is 0 when the bar is in the middle.
- **Solenoid with a plunger**. The drawing turns around the y axis. The force pulls the iron into the coil: move p.
- **Superconductor in a field**. A sphere that does not let the field go in. At its side the field is 1.5 times larger.
  - *How to check it*: It is a ball, because the drawing turns around the y axis. Inside there is no field, and at its side the field should be 1.5 times the one of far away: about 15 mT with 10 mT.
- **Toroid in 3D**. The field stays inside of the ring. The cut goes through it along x, and it is stronger near the hole, as Ampere's law says: B = mu N I / (2 pi r).
- **Transformer**. The two coils cancel each other. What is left between them is the leakage field.
- **Transformer in 3D**. The same parts of "Build a transformer", with their depth. The iron has the color of the field inside of it, and it is cut open by the plane. The corners outside have less, because the flux takes the short way.
  - *How to check it*: The second coil should have a little less than half of the 17 V: 8.25 V. The coupling of the coils is 0.99.
- **Transformer that is connected**. What happens at the first moments. The voltage is 0 when it is connected (a = -90), so the flux has to reach two times its usual value, the iron saturates, and the current is much larger than later. With a = 0 almost nothing happens.
- **Transformer with a load**. The input is a voltage, and not a current. Change the load R: the second voltage falls a little, because of the leakage and of the wires.
  - *How to check it*: With half the turns, the second coil should have a little less than half of the 17 V: 8.34 V. The current goes the other way, 0.42 A in and 0.83 A out.
- **Transformer with Litz wire in 3D**. A transformer of a converter at 100 kHz. Its wires have many thin strands. Change them for one solid wire, AWG 18 with 1 strand, and look at how many times larger the resistance is than with a constant current.
- **Two magnets**. a turns the second one. The force changes its direction, and there is also a torque.
- **Wire that loses more with the frequency**. Three layers of a wire of 0.5 mm, without a core. At 100 kHz the coil loses 4 times more than with a constant current, almost all of it because each turn is in the field of the others. With 25 strands of 0.1 mm there is the same copper, and it almost does not happen.
- **Wireless charger**. Two flat coils without iron between them, seen as a cut that turns around y. A capacitor in each one cancels its inductance. Move d and look at the efficiency.

## Magnetism

- **Current loop**. The strength of the field at (0, 0, 1) is under its line.
  - *How to check it*: At (0, 0, 1) there should be 17.88 uT. The formula of a ring on its axis, mu_0 I a^2 / (2 (a^2 + z^2)^(3/2)), gives the same with 1 A, a = 3 cm and z = 1 cm.
- **Formula of a current loop**. The vertical field calculated with its integral, in the 3D graph.
- **Helmholtz coils**. With d = R the field in the middle is the most uniform.
  - *How to check it*: With R = d = 2.5 cm and 100 A, the field in the middle should be 3.60 mT. The formula is (4/5)^(3/2) mu_0 I / R.
- **Knot**. The current can follow any curve.
- **Ring and its formula across it**. The calculated field of the ring along x, and the formula of the books with elliptic integrals as a dashed line. Both are together until the wire itself, where the formula has no end.
  - *How to check it*: Under the cut, the largest difference with the formula should be less than 0.001 %.
- **Ring and its formula along its axis**. On the axis of a ring the formula is short: mu_0 I a^2 / (2 (a^2 + z^2)^(3/2)). The 100 is because the drawing is in centimetres. The second cut is parallel to the axis, and it needs the elliptic integrals.
  - *How to check it*: Under the cut, the largest difference with the formula should be less than 0.001 %. With 2 A the field at the center is 41.9 uT.
- **Rotating field of a motor**. Three coils with currents at 120 degrees make a field that turns.
- **Solenoid**. The field inside is almost constant.
  - *How to check it*: The field at the center should be 346 uT. The formula of an endless one, mu_0 n I with 3 turns in each cm, gives 377 uT. This one is short, and the formula for its length gives 346.
- **Three-phase cable**. The field turns, and outside it is small because the currents add zero.
- **Toroid and Ampere's law**. The integral of B along the circle is the current that goes through it.
  - *How to check it*: On the circle in the middle of the turns there should be 320 uT, that is mu_0 N I / (2 pi r) with N = 24, I = 2 A and r = 3 cm.
- **Two parallel wires**. Change the direction of the second current with a.
- **Whole field of two coils**. The strength in all the space, that can be seen through. With the same direction (I = 1) the field is uniform between them, and with opposite ones (I = -1) it is 0 in the center.
  - *How to check it*: With I = 1 the largest value of the cut is 30.0 uT, in the center. Two times the formula of a ring on its axis, with a = 3 cm and z = 1.5 cm, gives the same.

## Mechanics

- **Bead on a wire**. A bead slides along a wire with the shape of a parabola. The shape is only one more line: the restriction y = x^2. How to check it: the point never leaves the parabola, and the bead arrives to the same height at both sides. Write another shape, such as y = x^4 - x^2, and the equations change by themselves.
- **Damped oscillation**. Its decay is a and its frequency is b.
- **Double pendulum**. A small change of the start gives another movement.
- **Double pendulum from its energies**. The equations of the double pendulum need a page of algebra. Here only the energies are written, with the place of each ball, and the rods are two restrictions. How to check it: the energy does not change, and the lengths of the rods either. Compare it with the example Double pendulum, that has the long equations: with the same start the movement is the same one. Lambda is what each rod pulls, in newtons. Show those lines and choose Against time to see it.
- **Orbit from the Hamiltonian**. A planet, from its Hamiltonian: the energy written with the momenta. Each momentum has its own equation, and they are shown under H. How to check it: the orbit closes on itself turn after turn, and J, how much it turns, is a horizontal line when it is seen against time. With the usual methods the orbit gets slowly smaller or larger.
- **Orbit of a planet**. v is the speed at the start, through the second value of y. With 1 it is a circle.
- **Oscillator with a force**. Near w = 2 the force and the oscillator go together: resonance.
- **Pendulum**. With a large angle, and with friction b.
- **Pendulum from its energies**. Only the energies are written: T, of the movement, and U, of the height. The program finds the equation of the pendulum by itself, with the equation of Euler and Lagrange. How to check it: the line of L shows theta'' = -g sin(theta)/l, the same one as in the example Pendulum, and the mass is not in it. The error of the energy stays near 1e-13.
- **Pendulum that stands up**. When the support of a pendulum goes up and down very fast, the pendulum stays up (Kapitza, 1951). A is how much the support moves, and w how fast. How to check it: it stays up only when A w is larger than the root of 2 g l. With l = 0.5 that is 3.13 m/s. Move w below 80 and it falls.
- **Period of a pendulum**. It is 2 pi only for small angles.
- **Projectile with air**. The dashed curve has no air. b is the friction.
- **Spinning top**. A top that spins and does not fall. theta is how much it leans, phi goes around the vertical, and psi is its spin. The curve is the point of its axis. How to check it: phi and psi are not in L, only their speeds, so two momenta never change, and they are shown under L. With less spin it leans more, and near 25 it falls almost flat.
- **String and beam from their energies**. Something with a value in each place also has a Lagrangian: the one of each metre. A string that also resists bending, as the ones of a piano. How to check it: with b = 0 the equation under L is the one of the waves, and the hill divides in two that keep their shape. With b larger the short waves go first, and the hill breaks in ripples.
- **Two joined springs**. The energy goes from one mass to the other one and comes back.

## Motors

More about it: [the motor and its drive](MOTOR.md).

- **Back and forth**. The wanted angle is written as theta(t), in degrees of the shaft. Write any other movement. How to check it: it goes 45 degrees to each side five times each second, and the usual error is 0.25 degrees. The error is larger where it changes its side, because there the torque is larger.
- **Chopper that goes down too slowly**. The drive connects the coil until its current arrives, and then it rests for 20 us. With slow decay the current goes down too slowly while it rests, so the real current does not follow the gray one when it returns to 0. How to check it: choose Mixed or Fast in Decay, and the currents are sines again. The heat of the coils goes from 11.3 W to 9.8 and 9.3 W. Move the wheel of the mouse over the voltage to see each pulse: 24 V, then 0 V, and with fast decay -24 V.
- **Currents that stop it exactly**. With a sine in one coil and a cosine in the other one, the microsteps are not equal, because of the shape of the teeth and because the iron saturates. The second graph says where the rotor stops, minus where it should. The red shape has no error. How to check it: with a sine the error is 0.15 degrees, which are 1.4 microsteps of 1/16. With the corrected currents it is 0. The panel writes the correction as sines of 4u, 8u and 12u. That is what a drive with a table that you can change needs. The button writes it as A(u) and B(u) in the list. In a real motor the numbers depend on its teeth, so they have to be measured.
- **Full steps that shake**. At 270 full steps/s each step pushes the rotor just when it swings, and it loses all its steps. This is why a printer uses microsteps. How to check it: the panel says that it swings 271 times each second. Choose 1/16 in Steps, and it follows with an error of 0.4 degrees. With Full and 135 steps/s it also follows, but it shakes 2.9 degrees.
- **Load at a middle speed**. At 3000 steps/s, 900 rpm, a load of 0.1 N m arrives after 0.2 s. The curve of the torque says that 24 V are enough for the double of it, but the rotor starts to swing more and more until it loses the steps. It is the resonance of the middle speeds: the back voltage of the magnet pushes the swing instead of stopping it. How to check it: with v = 40 it follows, with an error of 2.2 degrees at most. With 24 it loses hundreds of steps, and the weight turns it to the other side. This is what a drive that measures the position, or the phase of the current, has to correct.
- **NEMA 17 that turns**. The motor of a 3D printer, with the drive of an A4988. The numbers are the ones of the datasheet of a Trinamic QSH4218-51-10-049. The teeth are yellow where the field is strong: follow them and you see how the coils pull the rotor, a tooth at a time. How to check it: 200 full steps are one turn, so at 200 steps/s it turns 36 degrees in 0.1 s, and each coil has 50 Hz. The panel says 60 rpm and an error of about 0.24 degrees. Move the wheel of the mouse over the graphs to see less time, and point at another pole to see the field between its teeth. The colors of the coils say if the current comes to you, a point, or goes away, a cross.
- **Precise and slow movement**. Four full steps, slowly, with the corrected currents of the example Currents that stop it exactly. How to check it: the usual error is 0.021 degrees. Choose Sine in Currents, and it is 0.087: four times more, with the same motor and the same drive.
- **Push on the shaft**. The motor holds its place, and something pushes the shaft with 0.3 N m between 20 and 90 ms. It moves until its torque is the same one, and it returns alone. How to check it: its torque is about 0.49 sin(50 a) N m when it is a degrees away, so with 0.3 N m it rests about 0.75 degrees away, and at the beginning it goes to almost the double. Change 0.3 to 0.6, more than the holding torque, and it loses steps.
- **Ramp to a high speed**. It has to give two turns at 4000 steps/s, which are 1200 rpm. It cannot start so fast, so its speed grows with a ramp and goes down in the same way. How to check it: with the ramp it arrives, and the error is less than 2.5 degrees. Erase the ramp, and the panel says that it lost the 400 steps: the rotor only trembles. r is in steps/s for each second. With 20000 it needs 0.2 s to arrive to its speed.
- **Stepper motor from its Lagrangian**. The same motor without its teeth: only the energy of the rotor, the one of two coils, and the one of the magnet seen by the coils. x is the position in full steps, and q and p are the charges that crossed the coils, so q' and p' are their currents. The equations of the motor and of the drive appear alone. How to check it: after 0.1 s it should be at 15 steps, and x is 14.63. In the mode Motor, with drive Voltage, 7 V, 150 steps/s, Smooth and friction 0, the rotor is also about 0.37 steps behind. There the field comes from finite elements. J, H and f are the inertia, the inductance and the flux of the magnet of the QSH4218-51-10-049. R is the resistance, V the voltage, and w its frequency.
- **Torque by angle**. The shaft is turned by hand while the currents are still. The torque is 0 where the rotor rests, and it grows until the largest one, which is the holding torque of the datasheet. If a load passes it, the rotor jumps four steps. How to check it: the largest value with both coils is 0.49 N m, as in the datasheet. Without current there is a small torque that repeats each 1.8 degrees: the one that you feel when you turn a motor that is not connected.
- **Torque by speed**. The curve that decides if a motor is enough for a machine. The red points are the ones that Trinamic measured in this motor, with 24 V and 1 A. Nothing was fitted to them: the calculation only knows the inductance, the resistance, the holding torque and the inertia. How to check it: from 2000 to 8000 steps/s the difference with the points is less than about 10 %. At low speed the calculated torque is 14 to 19 % larger. With more voltage the current has time to change also at high speed. Move V: with 48 V the corner goes to about the double of the speed.
- **Your own waveform**. A(u) and B(u) are the currents of both coils, as a part of the peak. u turns 90 degrees for each full step. Here they have a third harmonic, and c is its size. How to check it: with c = 0 it is a sine, and the usual error at 200 steps/s is 0.24 degrees. With c = 0.05 it is 0.14, and with 0.15 it grows again. Try another speed, because the best c changes.

## Optics

- **Airy disk**. The image of a star in a telescope: a round hole gives a disk with rings.
- **Diffraction grating**. With more slits, N, the lines are narrower. This is why a grating separates the colors.
- **Gaussian beam**. A laser beam is narrowest at its waist, w. A narrower waist opens more.
- **Interference of two slits**. The curve is the light on the screen, and the band under it is what is seen. d is the distance of the slits and w their width, in waves.
- **Light through two slits**. The wave of the left goes through a wall with two holes. s is the wall and the edges, which absorb.
- **Pulse of light into glass**. A part comes back at x = 0, upside down, and the other one is slower.
- **Reflection on glass**. Part of the light that is reflected, against the angle in degrees. One polarization has an angle without reflection, the one of Brewster.
  - *How to check it*: With n = 1.5, 4 % returns when the light arrives straight, and one of the curves is 0 at 56.3 degrees, the arctangent of n.
- **Snell's law**. A ray goes from a medium with index n to another one with index m. When m < n, a large angle a reflects all of it.
- **Thin lens**. Drag the sliders: f is the focal length, d the distance of the object and h its height. The image is where the rays cross.
  - *How to check it*: With f = 3 and d = 6.5 the rays should cross at 5.57, because 1/d + 1/q = 1/f.

## Probability

- **Binomial and normal**. The probability of k heads in n coins, and the normal curve that it follows.
- **Normal distribution**. 68 % of the values are at less than one s from m.

## Quantum mechanics

- **Atom with a screen**. Other charges hide the nucleus from far away. With a small a, there are no states inside: their energies are over 0.
- **Barrier in a plane**. The packet has about the energy of the barrier, and arrives at an angle. A part goes through and the other one returns, as in a mirror.
- **Harmonic oscillator**. The state n, over its energy. The parabola is the potential.
- **Hydrogen that sends light**. A mixture of 1s and 2p. The charge moves from side to side, as in an antenna, and that is the light of 121.6 nm. In nm, eV and fs.
  - *How to check it*: The levels should be -13.606 eV for 1s and -3.401 for 2s and 2p, that is -13.606/n^2. They beat every 405 as. Light goes 121.5 nm in that time, and that is the wave that the atom sends.
- **Levels of a crystal**. Ten equal wells. The levels are together in groups of ten: the bands, with empty spaces between them.
- **Levels of an oscillator**. The energies are 1/2, 3/2, 5/2... Move k: a stronger spring separates them. Click a level to see it alone.
  - *How to check it*: With k = 1 the levels should be 0.5, 1.5, 2.5 and so on: (n + 1/2) sqrt(k).
- **Molecule that vibrates**. The potential of Morse for hydrogen. The levels get closer to each other near the energy that breaks it. In nm and eV.
  - *How to check it*: The first levels should be -4.482, -3.968, -3.486 and -3.035 eV. The potential of Morse has a formula, and it gives the same numbers.
- **Orbital of hydrogen**. Where the electron of the state 3d is with more probability. A smaller c shows more of it.
- **Orbitals of hydrogen**. Click a state, and choose its direction. Red and blue are the two signs of the function.
- **Packet against a barrier**. A part goes through, although its energy is smaller than the barrier.
- **Packet in a ring**. It goes around the ring in both directions, and its two parts meet at the other side. V is the depth of the ring.
- **Packet in an oscillator**. With this width it does not spread, and it moves as a ball with a spring. Change the width: it breathes.
- **Particle in a box**. The wave function, and dashed the probability. It has n - 1 places where the particle never is.
- **Particle that meets an atom**. A small round hill of potential sends it in all the directions, with circles that are waves. Move U: when it is negative, the hill is a hole.
- **Ring**. The particle goes around a ring. Click each state: except the first one, they come in pairs with the same energy.
- **Room with the shape of a stadium**. A ball would move in it without any order. The states have no simple shape either.
- **Step that reflects**. The packet has more energy than the step, and still a part of it returns.
- **Tunnel through a barrier**. The packet has less energy than the barrier, and a part of it goes through. Look at the probability on the right of 0.
  - *How to check it*: At the end about half of the packet should be at the right. The formula for only one energy gives 53 %, and the packet has many of them.
- **Two barriers with a resonance**. Each barrier stops most of the packet, but with the energy of the level between them it goes through both. Move U.
- **Two slits**. One particle goes through both slits and meets itself. The curve at the right counts where it arrives: there are places where it never does. Close one slit with d = 0.
- **Two wells side by side**. The two first levels are almost equal. Their sum is a particle in one well, that goes to the other one and returns. Move d.
- **Well of a laser**. An electron in gallium arsenide moves as if it had 0.067 of its mass, so a well of 10 nm already separates its levels.
  - *How to check it*: The first level should be 0.034 eV. With walls of any height it would be 0.056, so the walls that are not infinite let the function go out a little.
- **Well with walls of finite height**. The function goes a little into the walls, where a ball could not be. In nm and eV.
  - *How to check it*: The first level should be 0.298 eV. With walls of any height it would be 0.376.

## Signals

- **Dirac delta**. Each delta is an arrow with its area.
- **Discrete impulse and echo**. The convolution of a pulse with the response of a system.

## Smoke

More about it: [the film](GAS.md) and [the final state](FLOW.md).

- **Chips that heat each other**. Three chips of 8 W on a board, and a fan that sends air over them. All give the same heat, but the air arrives at the last one already warm, so it is the hottest. In the film the solids become warm many times faster than the real ones. Choose Smoke or Speed to see why.
  - *How to check it*: At the end the three chips have about 122, 135 and 145 degrees, from left to right. Each one is under its line, and the graph has all of them.
- **Cooler with a fan in 3D**. A small cooler with a fan, as a film. The fins become warm from the processor, and the air takes that heat between them. Turn it with the mouse. The fins are thicker than the real ones, because a film in 3D has large bricks: for thin ones choose Final state.
  - *How to check it*: At the end the heat sink has 76 degrees and gives 17.9 W to the air and 0.5 W as radiation. With what the processor gives, 19.3 of the 20 W leave, because it is still becoming a little warmer. Final state, that is another method, ends at 79 degrees.
- **Cylinder in a smoke tunnel**. Lines of smoke in a wind of 0.4 m/s and a cylinder of 1 cm. Behind it the air turns to one side and to the other one, always at the same pace: the street of von Karman. It is why a wire sings in the wind. The force up and down of the graph has that same pace.
  - *How to check it*: The options say that the force goes up and down about 9.2 times each second. Multiplied by the diameter and divided by the wind, 9.2 x 0.01 / 0.4, it is the number of Strouhal: 0.23. In books it is about 0.2 for any cylinder, from a wire to a chimney. Press 3D and calculate a draft: it should give almost the same.
- **Dart**. A dart that flies at 17 m/s and arrives a little crooked, 8 degrees. Its heavy barrel puts the center of mass at the front, and the flights put the center of pressure at the back. So the air pushes its tail until it points forward, as in a weather vane.
  - *How to check it*: The force of the air should be about 0.07 N across the dart, and it acts more than 4 cm behind the center of mass. A formula for the flights alone, as small wings, gives 0.056 N.
- **Dart without flights**. The same dart without its flights. The force of the air is many times smaller, and it pushes almost at the center of mass. So the air does not turn it, and it arrives as crooked as it left the hand.
  - *How to check it*: The force of the air should be about 20 times smaller than with flights, and it acts almost at the center of mass.
- **Explosion next to a wall**. A ball of hot gas with 30 times the pressure of the air, over the ground. Its shock wave goes around the wall and comes back from the ground. Whirls grow in the border of the fire, because it is light and heavy air stops it (Rayleigh and Taylor). In Smoke its three colors show how it mixes.
  - *How to check it*: The wave arrives at the wall after 1.6 ms, when the force of the graph jumps. It is 1.2 m from the border of the ball, and sound would need 3.5 ms: a shock wave is faster than sound while it is strong. Choose Shocks to see it.
- **Fan that has to push between fins**. A real fan gives less air when it has to push: this one gives 3 m/s when nothing stops it, and none against B pascals. So the processor is hotter than with a fan that never slows down. The panel says how much air it still gives. Change N: with more fins there is more surface, and a part of the air goes around them.
  - *How to check it*: The fan should give about 63 % of the air that it gives when nothing stops it, and the processor should be between 37 and 39 degrees over the room. With a larger B the fins stop it less. If nothing did, it would be about 33.
- **Flame under a pot**. Hot air of 1400 degrees weighs almost six times less than the one of the room, so it goes up and pulls cold air from the sides. The pot is not in the middle, so more heat escapes by one of its sides. In Heat you see what the pot does not catch.
  - *How to check it*: The air leaves the burner at 0.3 m/s, and over it there is air at 1.7 m/s: it is its lightness that moves it, and not the burner. Look for it in Speed.
- **House that cools at night**. A house that was at 30 degrees when its two windows are opened, with air of 18 degrees outside and a little wind. The air is cold in some minutes, but the walls keep their heat for hours. Press play to see it.
  - *How to check it*: After ten minutes the air should go from 30 to about 21.6 degrees, and the walls only to 29.7.
- **House with a heater**. The same house with a heater of 1500 W and air of 10 degrees outside. The warm air goes up and stays under the ceiling, and it goes to the other room through the top of the door, while the cold one returns near the floor.
  - *How to check it*: The air under the ceiling must be warmer than the one near the floor, and no place can be colder than the 10 degrees of outside.
- **House with cross ventilation**. A house of two rooms with a window at each side, seen from above. The wind of 2 m/s enters by one window, goes through the door and leaves by the other one. Hide a window to close it, and see how the air changes much less often.
  - *How to check it*: About 2.5 m3/s of air should go through the house. The formula of openings gives between 1.5 and 2.1, because it does not know that the jet goes from one window to the other without stopping. With one window hidden, much less than half should enter.
- **House with insulated walls**. A room of brick with 10 cm of mineral wool inside of its walls, and a heater of only 500 W. The air is about 25 degrees over the outside. Hide the wool to see how much of that heat the bricks alone would lose. A wall of more layers is one room inside of another one.
  - *How to check it*: The air should be about 25 degrees over the outside. The formula of a wall in layers, 1/U = 0.13 + 0.1/0.04 + 0.15/0.7 + 0.04, gives the same within 2 %.
- **How fresh the air of a house is**. The house with wind, and the colors are the age of the air: how long ago it entered. The stream between the windows is fresh, and the corners keep old air, with more dust and CO2. Move the windows with Z to find where they clean all the rooms.
  - *How to check it*: The mean age of the air should be near the volume of the house divided by the air that enters each second, some tens of seconds. With one window closed it becomes many times older.
- **Iron over a flame**. A flame heats a bar of steel from below. The heat goes from the air to the steel, and through the steel to its ends, that are always colder. The hot gas follows the bar and leaves at its sides. Change the material to copper to see all of it with almost the same temperature.
  - *How to check it*: At the end the bar has 234 degrees, from 229 in its coldest place to 240 in the hottest one, and it is still rising. Over the flame the air has 1100.
- **Processor cooler painted black**. The fins of the cooler without a fan, painted black. Hot bodies also lose heat as light that is not seen. Shiny aluminium almost does not (E = 0.09), and any paint does (E = 0.9). It is about 15 of the 65 W, because most of the fins only see other fins. With a fan it does not matter.
  - *How to check it*: The processor should be about 89 degrees over the room, 12 less than without the paint, and about 15 of the 65 W leave as light.
- **Processor cooler with a fan**. The same fins and the same heat, with a fan that sends air between them. The fins are only the surface: what takes the heat away is new cold air next to it, all the time. Move V to change the speed of the fan.
  - *How to check it*: Wait for the final result. The processor should be about 39 degrees over the room (20 °C), that are 0.59 degrees for each watt, and 101 without the fan. Under Results, the heat that the air takes must be the 65 W that the processor gives.
- **Processor cooler without a fan**. A processor of 65 W under fins of aluminium, without a fan. The air only moves because the hot one goes up, so it is slow and it takes little heat. A real processor stops near 100 degrees. Compare it with the next example.
  - *How to check it*: The processor should be about 101 degrees over the room (20 °C), and 39 in the example with a fan. The air goes up between the fins, and about 5 of the 65 W leave as light.
- **Room heated by the sun**. A closed room of brick with a window of glass, in winter: 10 degrees outside. The light of the sun goes through the glass and heats the floor, and that heat cannot leave as light, so it stays. Move the sun with H and A, or hide the glass to open the window.
  - *How to check it*: The air should be about 20 degrees over the outside with the glass, and 12 in a room without a window. The heat that leaves must be the one that the sun gives.
- **Shock wave of a capsule**. A capsule that comes back from space, at 1000 m/s: three times the speed of sound. A shock wave stays in front of it, and the air behind it is hot and pushes a lot. It is round on purpose: with a sharp nose the wave would touch it, and with it the heat.
  - *How to check it*: Choose Pressure and put the mouse at the front of the capsule. It is 1.05 MPa over the one outside, and the exact formula of Rayleigh for this speed gives 1.055. In Heat the same place has 524 degrees, and the formula gives 518.
- **Smoke around a ball in 3D**. White smoke that goes up from something hot and finds a ball. Turn it with the mouse. The light comes from above, so the smoke has its own shadow. It takes some minutes, and it goes on while you do other things.
  - *How to check it*: In Speed, the air goes up at 0.8 m/s, although it starts at 0.2: hot air at 300 degrees weighs half as much as the one of the room.
- **Two colors that mix**. Two fans blow one against the other one, not at the same height, and next to each one there are threads of smoke of its color. The whirls turn and divide the threads until they are too thin to be seen: this is how everything mixes in the air.
  - *How to check it*: The fans blow at 1.5 m/s, and at the end there is air at more than 6 m/s. It is not a mistake: in 2D the whirls join and become stronger, because they cannot break in the third direction. In a real room it does not happen.
- **Warm air of a heater**. A cut of a house with a heater and 10 degrees outside, moment by moment. The warm air goes up and fills the first room from the ceiling down, until it can pass under the wall over the door to the other one. For how the house is after some hours, open it in 3D and choose Final state.
  - *How to check it*: After a minute the hottest air has 16 degrees, 6 more than outside, and the walls only 0.2 more. They need hours: this is what Hours and Final state are for.
- **Wind between two buildings**. Two towers of 40 and 25 m in a wind of 10 m/s. Between them and at their corners the wind is stronger, and behind them there are whirls that are as large as them. Speed shows only the air that is not as the wind. Whirls and Smoke are other ways to see the same film.
  - *How to check it*: In Speed, the wind next to the corners is about 20 m/s, two times the one that arrives.
- **Wing that stalls**. A wing of 10 cm in a wind of 3 m/s. With A = 5 the air follows its back. With 20 degrees it cannot, and the lift changes all the time: the wing stalls. All the wind turns down with it, as in the jet of a tunnel without walls. Change A and calculate another film.
  - *How to check it*: With A = 20 the force up changes all the time between 0.30 and 0.64 N. With A = 5 its mean is 0.10 N, and the force along the wind is ten times smaller than with 20.

## Solids

More about it: [how solids bend and move](SOLIDS.md).

- **Bridge of bars**. A bridge of steel with cars on it. In red what is pulled, in blue what is pushed: the lower bars are pulled and the upper ones are pushed, as in a rope and a column. Change W, the weight on it.
  - *How to check it*: Each support should hold a half of the weight on it, 100 kN, plus a half of the weight of the bridge, that is 34900 kg with its supports: 271 kN in all. Between two joints, a bar of a real bridge can turn. Here all of it is only one piece, so its corners have more stress.
- **Column near its limit**. A thin column with a weight P on it. While P grows, it vibrates slower and slower, and at the limit of Euler its frequency is zero: it does not return, so it folds. It happens much before the steel is over its strength.
  - *How to check it*: Without P the first frequency is 33.0 Hz. With P = 4215, a half of the limit, it should be 23.4 Hz: about sqrt(1 - P/Pe) of the first one. The limit is Pe = pi^2 E I/(4 L^2) = 8430 N.
- **Leaf that gives way to the wind**. A strip of rubber in the wind. It bends until the air almost does not find it, so its force grows much less than the one of a sheet that is hard: that is how grass and trees survive a storm. The air is calculated again for each new shape.
  - *How to check it*: With A little in Bends it is as hard as a sheet: with the double of wind its force is 4 times larger. With A lot, the force along the wind is 1.2 N with 3 m/s, 3.7 with 6 and 7.8 with 12. If it were hard, the last one would be 19.
- **Magnet that bends a strip**. A strip of iron that is held at its two ends, and a magnet under it. Its forces come from the magnetic field, that is calculated with the same pieces. Bring the magnet closer with d.
  - *How to check it*: The magnet says the force that is needed to hold it, and the strip pulls it with the same one: both supports together hold that force and the weight of the strip. The force grows fast when d is smaller.
- **Pipe with pressure**. A cut of a steel pipe with oil at 200 bar inside. All of it is pulled around, more in the inner side. Nothing holds the pipe, because the forces are the same in all directions.
  - *How to check it*: The largest pull should be 91.1 MPa, in the inner side. The formula of Lame is p (R^2 + r^2)/(R^2 - r^2). The one of thin pipes, p r/t, gives 80 MPa.
- **Plate with a hole**. A plate that is pulled from its two ends, with a hole in the middle. The stress has to go around the hole, so it is three times larger next to it. That is why things break where they have a hole.
  - *How to check it*: The plate has 10 MPa far from the hole, that is F over its section, and next to the hole it should have 30.3 MPa. The solution of Howland (1930) for a hole that is a tenth of the plate gives 3.03 times. Make r larger and see how it grows.
- **Plates of a tiny switch**. A thin beam of silicon over a plate, with a voltage between them, as in the sensors of a phone. The charges pull it down, and when it is closer they pull more. Over some voltage nothing can hold it, and it falls on the plate.
  - *How to check it*: For a beam that is held at one end, the known formula is V = sqrt(0.28 E t^3 g^3/(e0 L^4)). With t = 2, g = 2 and L = 100 micrometres it is 58.5 V. Move V slowly: from 60 V the program says that the pieces touch.
- **Reed switch**. Two thin reeds of iron in a coil. The current makes them two magnets that pull each other, so they bend until they touch: that is how a reed relay works. I is the current of the coil.
  - *How to check it*: The movement should grow with the square of the current while they are far: with the double of I it is four times larger. When they are close it grows faster, because the force does too, and near I = 0.07, that is 70 ampere-turns, nothing stops them. The real ones close with 10 to 60.
- **Ring of a motor that becomes an oval**. The magnet of the rotor pulls the ring of steel at its two poles, so the ring is an oval, and the oval turns with the rotor. In a real motor that is a part of its noise. The movement is seen thousands of times larger. a turns the magnet.
  - *How to check it*: The oval should follow the magnet: it is short where the poles are. Turn it with a, and the size of the movement does not change.
- **Rubber ball that bounces**. A roller of rubber that falls on the floor. The graph has the energy of its movement, the one of what is bent, and the one that rubber loses. Write another damping, or drop it from another place with h.
  - *How to check it*: It arrives at the floor after sqrt(2 h/g) = 0.156 s with h = 12 cm. With damping 0 it should come back almost to the same place, because all the energy that is bent returns, except a part that stays as a vibration.
- **Rubber that is pressed**. A block of rubber between two plates of steel. The upper plate goes down d. The rubber almost does not change its area, so it goes out by the sides, as the rings that close a bottle or a pipe.
  - *How to check it*: The upper plate says the force that it needs. With A little in Bends it is a straight line with d. Large movements need more force for each millimetre: compare d = 1 and d = 5.
- **Ruler that bends a lot**. A thin ruler of steel with a force at its end. It turns so much that the simple formulas are not valid: choose A little in Bends to see the difference. F is the force.
  - *How to check it*: With F = 7.59 the white point should move (-48, -148) mm, in a ruler of 300 mm. It is the curve that Euler called elastica: Mattiasson calculated it in 1981 with elliptic integrals, 0.4935 L and 0.1606 L when F L^2 = 2 E I. With A little it goes down 200 mm, and it does not come back.
- **Sheet in the wind**. A sheet of aluminium that stands in the wind, as a road sign. The lines are the way of the air. Its pressure pushes the front, and behind the sheet it pulls. The wind takes some seconds to be calculated.
  - *How to check it*: The force should be near 2 times rho V^2/2 times the height, that is 480 N for each metre with 20 m/s. The movement of the top should be near q L^4/(8 E I) = 48 mm, with q the force over the height. With the double of wind, the force is 4 times larger.
- **Shelf with a weight**. A bar of steel that goes out of a wall, with a force at its end. The movement is seen many times larger, and the gray line is its shape before. F is the force.
  - *How to check it*: It should move 2.05 mm at x = 29. The formula of a bar that is held at one end gives F a^2 (3L - a)/(6 E I) + w L^4/(8 E I), with I = b h^3/12. The white point is a third of the way: there the stress is 46 MPa, (F (a - x) + w (L - x)^2/2) h/(2 I).
- **Tuning fork**. The slowest ways to vibrate of a fork of steel, with their frequencies. Click a frequency to see how it moves. In the one of the note, both arms go in opposite directions, so the handle almost does not move and it does not take their energy: that is why it sounds for so long.
  - *How to check it*: The second one is the note, 440 Hz. A bar that is held at one end gives 0.1615 (t/L^2) sqrt(E/density), that is 440 Hz for arms of 86.6 mm. The arms of the drawing are 10 mm shorter, because the round part bends too. The note goes with 1/L^2: with a half of L it is almost 4 times higher.
- **Two metals that bend with heat**. Aluminium grows twice as much as steel when it is heated. If they are joined, the pair bends: that is the switch of an old thermostat, or of the thermal protection of a breaker. T is the temperature.
  - *How to check it*: At 120 degrees the end should go down 2.64 mm. Timoshenko found in 1925 that the curvature is 24 (a2 - a1) dT/(h (14 + n + 1/n)), with n the ratio of the stiffnesses, and the end moves the curvature times L^2/2. The white point says how much it moved.
- **Why a transformer hums**. An electromagnet with a current of 60 Hz over a strip of iron that is held at one end, as a loose sheet of a transformer. The magnet pulls when the current is positive and also when it is negative, so the strip moves 120 times each second, not 60.
  - *How to check it*: In the graph there are two movements in each turn of the current, 16.7 ms. The strip alone vibrates at about 120 Hz, so it moves more in each turn. Write 50 in Frequency: it moves less, because the strip does not follow so well.

## Solids in space

- **Ball cut open**. An inequality in 3D is a solid. This one is hollow, and it is cut open to see its inside. How to check it: its volume is 4/3 pi (27 - 8) = 79.59. Below the line, Cut open moves the plane.
- **Gyroid that can be printed**. A gyroid with thickness inside of a ball, cut open. This is how the inside of a 3D print can be filled. How to check it: move w, that is the thickness. With w = 1.5 it fills the whole ball, whose volume is 4/3 pi 27 = 113.1.
- **Water in a bowl**. A bowl z = x^2 + y^2 with water until the height h. The solid is the water. How to check it: its volume is pi h^2/2, half of the cylinder around it, and its centre is at 2/3 of the height.
- **Where two cylinders are**. The solid that is inside of two cylinders that cross. Archimedes already knew its volume, and it has no pi. How to check it: the volume is 16/3 r^3. The integral of the last line is another way to calculate it.

## Special functions

- **Bessel functions**. The vibration of a drum and the waves of a round cable use them.
- **Legendre polynomials**. They are orthogonal between -1 and 1.

## Surfaces

- **Color by height**. C is a color that depends on z.
- **Curves and surfaces with parameters**. A curve needs t, and a surface needs u and v.
- **Cylindrical coordinates**. r, theta and z.
- **Gyroid**. A surface that repeats in the three directions.
- **Intersection of surfaces**. The curves where they cross are drawn.
- **Ripples**. Move a to change how close they are.
- **Saddle**. It goes up along x and down along y.
- **Sphere and plane**. Equations with x, y and z.
- **Spherical coordinates**. rho, theta and phi.
- **Torus**. a is the radius of the tube.
- **Your own function**. f(x, y) is used by the other line.

## Transmission lines

- **A step and its bounces**. The source has 10 ohm and is connected at t = 0. The voltage at the end goes up and down until all the bounces disappear, as in the fast signals of a circuit board.
  - *How to check it*: The wave that starts has 3.3 * 50 / 60 = 2.75 V. The end first goes up to 5.24 V, that is 2.75 (1 + 950/1050), and at last it stays at 3.27 V.
- **Capacitor at the end**. At the first moment a capacitor is as a short circuit, and later as an open one. So what returns changes its sign.
- **Finding a fault**. A pulse goes along a cable that is damaged between 6 and 6.3 m. What returns, and when, says where the problem is. The end is well joined.
  - *How to check it*: The pulse goes 6 m and returns at 0.66 times the speed of light, so its echo is seen 60.6 ns after it. It is upside down, because 15 ohm is less than 50.
- **One stub**. A short piece of cable at the right place cancels what returns. Move d and s until the end of the curve is at the center of the chart. It happens when both are 0.301 m.
- **Quarter of a wave**. A piece of line with a quarter of a wave joins 50 ohm with another resistance, R, when its impedance is sqrt(50 R). But only at one frequency: look at the sweep.
  - *How to check it*: With R = 200 at 100 MHz, the source should see 50 ohm, and nothing returns.
- **Slow change of impedance**. The impedance goes slowly from 50 ohm to R. It works from one frequency up to all the higher ones, and not only at one. Compare it with the quarter of a wave.
- **Standing waves**. A cable of 50 ohm with another load, R. The part that returns is added to the one that goes, and the voltage has fixed places with large and small values. With R = 50 they disappear.
  - *How to check it*: With R = 150 the SWR should be 150/50 = 3, and 25 % of the power returns: ((150 - 50)/(150 + 50))^2.

## Vector calculus

- **Divergence and curl**. With a = 1 the field turns, and with a = -1 it does not.
- **Extremes inside a region**. Largest and smallest value of a function in a disk, with everything inside of it. The minimum is inside, where the gradient is zero and lambda is 0. The maximums are at the border, where the curve of the same value touches the circle. With = in place of <= only the circle counts, and the minimum moves to it.
  - *How to check it*: The smallest value should be -1/4 at (1/2, 0), and the largest one 9/4 at x = -1/2 of the border.
- **Field and curl in 3D**. The curl is the same in every place.
- **Gauss's theorem**. The flux through the sphere is the integral of the divergence inside of it.
  - *How to check it*: Both integrals should be 241.27, that is 12 pi 2^5 / 5.
- **Gradient of a potential**. The electric field of two charges is perpendicular to the curves of equal potential.
- **Green's theorem**. The two integrals give the same number.
  - *How to check it*: Both integrals should be 50.27. The curl is 2 everywhere, and the area of the ellipse is 8 pi.
- **Lagrange multipliers**. Largest and smallest value of x y on a circle.
  - *How to check it*: The largest value should be 4, at (2, 2) and (-2, -2), and the smallest one -4. There the dashed curves only touch the circle.
- **Lagrange on an intersection**. The highest and the lowest point of the curve where a cylinder and a plane meet: the function is z, with two restrictions. With a = 1 and b = 1 the function is x + y + z. On this plane it is 1 + y, so the extremes go to the sides although the height there is the same.
  - *How to check it*: With a = 0 and b = 0 the highest point is z = 3, at x = -2, and the lowest one z = -1, at x = 2.
- **Stokes' theorem**. The flux of the curl only depends on the border.
  - *How to check it*: Both integrals should be 25.13. The curl is 2 upwards, and the area of the circle is 4 pi.

## Waves

- **Beats**. Two frequencies that are near sound as one that goes up and down.
- **Membrane**. A drop on a square drum.
- **Pulse in a cube**. A sound that starts near a corner. Red is more pressure and blue is less.
- **Standing wave**. The sum of two waves that travel in opposite directions.
- **String**. A pulse that divides in two and comes back upside down.
- **Two sources**. Where the waves arrive together they add, and in other directions they cancel.
