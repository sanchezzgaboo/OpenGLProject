# A NEMA 17 stepper motor and its drive

How the program calculates the motor of a 3D printer, where its numbers come from, what is only estimated, and what it says about the drive.

![A NEMA 17 that turns with its drive](motor.png)

*Left: a cut of the motor, with the field in its iron and the current of its coils. Right: the field between the teeth of one pole. Below: position, error, currents, voltage and torque in the same time.*

- [How to use it](#how-to-use-it)
- [How the motor works](#how-the-motor-works)
- [What the calculation says about the drive](#what-the-calculation-says-about-the-drive)
- [Where the numbers come from](#where-the-numbers-come-from)
- [How it is calculated](#how-it-is-calculated)
- [How to know that it is right](#how-to-know-that-it-is-right)
- [What it does not do](#what-it-does-not-do)
- [Sources](#sources)

## How to use it

1. **Examples**, **Motors**, **NEMA 17 that turns**. Or **Simulate**, **Motor**.
2. The bar of **Time** moves the rotor. One hand is the rotor, and the red one is where it should be.
3. Move the wheel of the mouse over the graphs to see less time, until the pulses of the drive are seen. A double click shows all the time again.
4. Point at a pole to see the field between its teeth.

**Look at** has four things:

| | What it answers |
|---|---|
| **Movement** | Does it arrive, how far is it from the wanted place, and does it lose steps? |
| **By angle** | How much torque does it have while it is still? |
| **By speed** | How much torque is left at each speed? |
| **Currents** | Which shape should the current have, so each microstep is in its place? |

In the list you can write what the motor receives:

| Line | What it is |
|---|---|
| `A(u) = cos(u)` and `B(u) = sin(u)` | The shape of both currents, as a part of the peak. `u` turns 90 degrees for each full step. Choose **Yours** in **Currents** |
| `theta(t) = 45 sin(10 pi t)` | The wanted angle of the shaft in degrees, instead of a speed |
| `M(t) = 0.1` | The load, in N m, against the movement |
| `r = 20000` | A number with a slider. Its name can be written in any box, such as the ramp |

For another motor choose **Your motor** and write the numbers of its datasheet: current, resistance, inductance, holding torque and inertia.

## How the motor works

The rotor is a magnet between two wheels of steel with 50 teeth. The wheels are turned half a tooth: where one has a tooth, the other one has a slot. One wheel is the north pole and the other one is the south pole.

The stator has 8 poles with a coil in each one, and 6 teeth in each pole. The poles with an even number belong to the coil A, and the others to the coil B. The teeth of a pole are never in front of all the teeth of the rotor at the same time as the ones of the next pole.

The current of a coil makes the field stronger in some poles and weaker in others. The teeth of the rotor go to the strong ones. When the currents change, the strong poles are others, and the rotor follows. After four full steps the currents are the same again, and the rotor moved one tooth: 7.2 degrees. This is why a motor that loses steps always loses four, eight, twelve...

With `A = I cos(u)` and `B = I sin(u)` the torque is almost `-T sin(50 (angle - wanted))`. It is a spring: it only pulls when the rotor is not in its place. So **a stepper motor with a load is always a bit behind**, and it makes no torque at all without an error.

## What the calculation says about the drive

These are the things to think about in the design of a drive, with the numbers of the 49 mm motor. Each one is an example.

### Smaller steps, not for precision, but to shake less

With its current, the rotor swings 271 times each second around its place. A full step is a push. At about 270 full steps/s, all the pushes come at the same moment of the swing, and the motor loses all its steps, without any load. At 1/16 the pushes are 16 times smaller, and it follows with an error of 0.4 degrees.

### The voltage decides the speed

The current needs time to change: the voltage has to win against the inductance and against the voltage that the magnet makes. With 24 V and 1 A that ends at about 1100 steps/s, 330 rpm. After it, the current is smaller than the wanted one, and the torque goes down almost as 1/speed. With the double of the voltage this happens at about the double of the speed. The voltage that is written in a datasheet, 5 V here, is only R by I: a drive that controls the current uses 24 V or more.

### The current also has to go down

A chopper connects the coil until its current arrives, and then it rests. With **slow decay** the coil is shorted while it rests, and its current goes down slowly, about R I / L. In the part of the sine that goes to 0 it cannot follow. **Fast decay** gives the energy back to the supply, so it follows, but the current has more ripple: 0.08 A instead of 0.014 A with a rest of 20 us. **Mixed** is between them.

At 600 steps/s the heat of the coils is 11.3 W with slow decay, 9.8 W with mixed and 9.3 W with fast. The torque is the same: the current that does not follow only heats.

### It needs a ramp

At once, the motor cannot start at 4000 steps/s. With a ramp of 40000 steps/s for each second it can, with an error of less than 2.5 degrees.

### There is a resonance at the middle speeds

Between about 1500 and 4000 steps/s the drive has no voltage left to correct the current. Then the voltage of the magnet pushes the swing of the rotor instead of stopping it. Without a load it is calm, but with one the swing grows until it loses the steps, with less torque than the one of the curve. In the example **Load at a middle speed**, 24 V are enough on the paper for 0.22 N m, but it does not hold 0.1 N m. With 40 V it does.

In a real motor there are more losses that stop the swing, in the iron and in the grease, so it is probably a bit calmer than here. But it is the reason why good drives measure the current and its phase, or the position.

### The shape of the current

A sine is not perfect. The teeth are not a sine, and the iron saturates. While it moves slowly, the usual error at 1/16 is 0.087 degrees with a sine and 0.021 with the corrected currents. The correction changes only the angle of the currents: `u + a sin(4u) + b sin(8u) + ...`. The peak is the same one, so the heat does not change.

**Do not copy those numbers to a real drive.** They depend on the shape of the teeth, that no maker writes. The program can say how much:

| What is changed | Torque at 3000 steps/s | Error of a sine | Size of sin(4u) |
|---|---|---|---|
| As it is: gap of 0.065 mm, teeth of 0.42 | 0.221 N m | 0.15 degrees | 5.7 degrees |
| Gap of 0.05 mm | 0.208 | 0.29 | 10.1 |
| Gap of 0.08 mm | 0.218 | 0.03 | 0.5 |
| Teeth of 0.38 | 0.223 | 0.25 | 11.9 |
| Teeth of 0.46 | 0.220 | 0.04 | 0.9 |
| The teeth of a pole nearer: 0.96 | 0.217 | 0.02 | -0.9 |

So the torque by speed can be trusted, and the exact shape has to be measured: with an encoder, move the motor slowly through 4 full steps, and find `a` and `b` so the error is the smallest one. `A(u)` and `B(u)` are there to try it before.

## Where the numbers come from

**From datasheets.** The program does not change them:

| Motor | Current, RMS | Resistance | Inductance | Holding torque | Inertia |
|---|---|---|---|---|---|
| Trinamic QSH4218-51-10-049, 49 mm | 1.0 A | 5.0 ohm | 8.0 mH | 0.49 N m | 68 g cm2 |
| Trinamic QSH4218-41-10-035, 39 mm | 1.0 A | 4.5 ohm | 7.5 mH | 0.35 N m | 54 g cm2 |
| Trinamic QSH4218-35-10-027, 34.5 mm | 1.0 A | 5.3 ohm | 6.6 mH | 0.27 N m | 35 g cm2 |
| 17HS4401S, 40 mm | 1.7 A | 1.5 ohm | 2.8 mH | 0.43 N m | 54 g cm2 |

**Known for all of them.** 50 teeth, 8 poles with 6 teeth, 1.8 degrees, and a square of 42 mm.

**Found by the program.** The turns of the coil are the ones that give the inductance, and the magnet the one that gives the holding torque:

| Motor | Turns of each pole | Magnet | Wire |
|---|---|---|---|
| 49 mm | 53.5 | 1.18 T | 0.27 mm |
| 39 mm | 61.8 | 1.02 T | 0.28 mm |
| 34.5 mm | 70.2 | 1.29 T | 0.23 mm |
| 17HS4401S | 35.6 | 0.94 T | 0.36 mm |

Neodymium magnets have between 1.0 and 1.4 T, so the answers are possible. Nothing forces that, and it is a good sign.

**Estimated.** No maker publishes the inside, and we did not find a complete teardown:

- Radius of the rotor: 12 mm. The inertia of the three Trinamic motors grows 2.3 g cm2 for each mm of length, and that is a steel cylinder of this radius.
- Gap of air: 0.065 mm. Books and papers say 0.05 to 0.1 mm.
- Teeth: 0.42 of the pitch, and 0.63 mm deep.
- Friction of the bearings, and the losses of the iron, as sheets of 0.5 mm.

## How it is calculated

A complete simulation in 3D needs millions of elements, because the gap is 600 times smaller than the motor. A thesis of KTH needed about 4 hours for each position of the rotor. Here everything takes less than a second, in three parts:

1. **One tooth with finite elements.** All the teeth are equal, so only one is calculated, with its air and with iron that saturates, in 25 positions and 20 forces of the coil. The unknown is the magnetic potential.
2. **The motor as a network.** The 8 poles, the two wheels, the magnet and the coils are joined as in a circuit: the potential is the voltage, and the flux the current. The branches of the air are the ones of the finite elements. The solution is the minimum of an energy, so it always exists and there is only one.
3. **The movement.** The network is solved for 96 angles and 21 x 21 currents, and a smooth function goes through all of them: the **coenergy** `W(angle, A, B)`. Everything comes from it:
   - torque = slope of `W` with the angle
   - flux of a coil = slope of `W` with its current
   - `V = R i + d(flux)/dt` for each coil, and `J a = torque - load - friction` for the rotor

This is the equation of Euler and Lagrange of the motor, with the charges of the coils and the angle as coordinates. As the torque and the voltages come from the same function, no energy appears or disappears. The example **Stepper motor from its Lagrangian** has the same motor with a simple formula instead of the finite elements, in the mode **Equations**.

## How to know that it is right

`tests_motor` does all of this. In the program you can see it too: the panel says the energy that is lost by the calculation, and it is near 1e-6.

**Against the measurements of the maker.** Trinamic measured the torque with 24 V and 1 A. Nothing was fitted to these numbers:

| Steps/s | Calculated, N m | Measured | Difference |
|---|---|---|---|
| 200 | 0.453 | 0.397 | +14 % |
| 1000 | 0.447 | 0.375 | +19 % |
| 2000 | 0.315 | 0.317 | -1 % |
| 3000 | 0.221 | 0.235 | -6 % |
| 4000 | 0.165 | 0.153 | +8 % |
| 5000 | 0.129 | 0.131 | -2 % |
| 6000 | 0.103 | 0.110 | -6 % |
| 7000 | 0.084 | 0.093 | -9 % |
| 8000 | 0.069 | 0.078 | -11 % |
| 9000 | 0.057 | 0.078 | -27 % |
| 10000 | 0.047 | 0.064 | -27 % |

At low speed the real motor gives less, because a brake makes it shake and it falls before its limit. At the highest speed the losses of the iron are probably estimated too large. The manual writes the speed in pps, and we read them as full steps: with half steps the curve does not fit with the inductance.

**Against other calculations:**

| What | Compared with | Difference |
|---|---|---|
| Field in front of a slot | Exact formula of Carter | 0.4 %, and 0.2 % with the double of columns |
| Torque of two poles | Finite elements of the complete section, 80000 triangles, with a gap of 0.25 mm | 2 to 3 % |
| Flux of a pole through the air | The same | 4 % |
| Torque and flux of the network | Slopes of its energy | 1e-5 N m |
| Swings of the rotor | Its stiffness and its inertia | 2 % |
| Place after 0.1 s without friction | The Lagrangian with a simple formula | 0.01 steps of 15 |
| Energy | Drive = heat + friction + load + movement + field | 1e-6 |

## What it does not do

- The temperature. Coils with 10 W get hot, their resistance grows, and the magnet gets weaker.
- The currents inside of the steel of the rotor. They stop the swings a little.
- Errors of the construction: teeth that are not equal, or a rotor that is not in the center. The datasheet says 5 % of a step.
- A drive that measures the position. It is the next step: see [the road](ROADMAP.md#movement-motors-and-solids).
- Noise.

## Sources

- [Manual of the QSH4218, Trinamic](https://mikrocontroller.net/attachment/184494/C300_QSH4218_manual.pdf): numbers and torque curves of the three motors.
- [Data of the 17HS4401S, Handson Technology](https://www.handsontec.com/dataspecs/17HS4401S.pdf).
- [Modelling of a hybrid stepper motor, KTH](https://www.diva-portal.org/smash/get/diva2:1453613/FULLTEXT01.pdf): finite elements in 3D, and why simpler models are needed.
- [Lu and Xu, 2018](https://www.mdpi.com/1996-1073/11/1/41): the tooth layer calculated apart from the rest of the motor.
- [A model of a hybrid stepper motor, Energies 2025](https://iris.unimore.it//retrieve/handle/11380/1376994/889539/energies-18-00553-v2.pdf).
- [Stepping motor physics, D. W. Jones](https://homepage.cs.uiowa.edu/~dwjones/step/physics.html): resonance, friction and lost steps.
