# Things that move

How to simulate a movement with only its energies, how it is calculated, and how to know that the answer is right.

## The idea

With the laws of Newton every force of every part has to be found, also the ones of the rods and of the wires. With the idea of Lagrange only two numbers are needed: the energy of the movement, `T`, and the one of the places, `U`. The function `L = T - U` has all the information, and the equations come from it with only derivatives:

`d/dt (dL/dx') = dL/dx`

The program does that algebra. Write in **Simulate**, **Equations**:

    L = 1/2 m x'^2 - 1/2 k x^2

and under the line appears its equation, `x'' = -k x/m`, the boxes for the start, `x(0)` and `x'(0)`, and what does not change with time.

## What can be written

| Line | What it is |
|---|---|
| `L = ...` with letters that have `'` | The Lagrangian. Each letter with `'` is a coordinate, and there can be as many as needed: `x`, `theta`, `x_1`... |
| `T = ...` and `U = ...`, and then `L = T - U` | The same, in parts. `T` and `U` can also be drawn |
| `H = ...` with letters `p`, `p_x`, `p_1`... | The Hamiltonian: the energy with the momenta. `p_x` is the one of `x`. With only `p` it is the one of the other letter |
| `Q_x = ...` | A force over `x` that is not in L: a motor, the wind. With only one coordinate `Q` is enough |
| `D = 1/2 b x'^2` | Friction: half of the power that is lost |
| `x^2 + y^2 = 1`, `y = x^2` | Restrictions: something that has to be true all the time, such as a rod or a wire. The program finds the force that it needs |
| `(x, y)`, `x y' - y x'`... | Points and values that are calculated from the movement, to draw them |
| `L = 1/2 u_t^2 - 1/2 c^2 u_x^2` | Something with a value in each place, such as a string. Then L is the one of each metre, and the equation is the one of the waves |

A letter `L` without speeds is only a number, such as a length or an inductance.

Numbers without `'` are constants, so they can be sliders. The movement is calculated again while they change.

### The force of a rod

The line of a restriction shows the letter lambda, its multiplier. It is the same idea as in `lagrange(f, g = c)`: the force on each coordinate is lambda by the slope of the restriction. When the restriction is written as a length, as in `sqrt(x^2 + y^2) = 1`, its slope is 1 and lambda is the pull of the rod in newtons. It is positive when the rod pulls.

If the start does not respect the restrictions, the movement starts at the nearest place that does, and the program says it.

### Something that does not change

If a coordinate is not in L, but only its speed, then its momentum is always the same. That is the theorem of Noether, and the program looks for them. In the example **Spinning top** there are three things that do not change: the energy and two momenta.

## How it is calculated

The usual methods follow the equations, and they lose or gain a little energy in each step. In a planet that turns many times it can be seen: the orbit gets smaller or larger.

Here each step comes from the same principle as the equations. The action, the sum of L, is written with the places before and after each step, and the movement is the one that makes that sum stationary. These methods are called **variational integrators**. They keep the momentum with all its digits, and the energy goes up and down a little, but it does not go away.

- One step is the rule of the middle: `L((q0 + q1)/2, (q1 - q0)/h) h`. It has order 2.
- Nine steps together, some of them backwards, have order 6. The numbers are the ones of Kahan and Li (1997).
- The restrictions are respected at the end of each step, the places and the speeds. This is the method RATTLE, for any L.
- From time to time a part is done with two sizes of steps. If they are different, the steps get smaller. Between those times they do not change, because that is what keeps the energy.
- With H it is the same, but with the equations of Hamilton.
- A Lagrangian with a value in each place gives a partial differential equation, and the usual part of the program solves it.

## How to know that it is right

- **The energy.** Under L there is its value and its error. In the examples it is near 1e-13. If it is larger than 1e-6 something is difficult there, such as two bodies that almost touch.
- **The equation that appears under L** can be compared with the one of a book.
- The program that tests it, `tests_mechanics`, compares with exact answers. Some of them:

| Movement | Compared with | Difference |
|---|---|---|
| Spring, 10 s | Cosine | less than 1e-10 |
| Pendulum with a large angle, 5 turns | Its period, an elliptic integral | less than 1e-9 |
| Pendulum as an angle, and as two places with a rod | One with the other | 1e-6 in the place, 1e-12 in the length of the rod |
| Pull of that rod | `m g cos + m l w^2` | less than 3e-5 N of 13 N |
| Double pendulum: angles, rods, and the long equations | One with the others | less than 1e-6 |
| Orbit of eccentricity 0.6, ten turns | It returns to its start | 2e-7. The turn is kept until 1e-12 |
| Near the speed of light, with a constant force | Exact formula | less than 1e-9 |
| A particle in a magnetic field | A circle | less than 1e-9 |
| A coil, a capacitor and a resistance | Exact formula | less than 1e-9 |
| A wave that goes alone (sine-Gordon) | Exact formula | less than 5e-3, with 801 points |

## What it does not do

- Bodies that hit each other. A push that jumps, such as dry friction, works, but not a contact.
- Restrictions on the speed, such as a wheel that rolls in two directions.
- Restrictions with H, or with something that has a value in each place.
- A double pendulum is chaotic: after some seconds a difference of one atom in the start changes everything. The energy is right, but the place after a long time is only one of the possible ones.

## Where the ideas come from

- J. E. Marsden and M. West, [Discrete mechanics and variational integrators](https://resolver.caltech.edu/CaltechAUTHORS:20100910-151730942), Acta Numerica (2001).
- M. West, [Variational integrators](https://thesis.library.caltech.edu/2492/1/west_thesis.pdf), thesis (2004). Forces, friction and restrictions.
- W. Kahan and R.-C. Li, Composition constants for raising the orders of unconventional schemes for ordinary differential equations, Mathematics of Computation (1997).
- M. Leok and T. Shingel, [General techniques for constructing variational integrators](https://arxiv.org/pdf/1102.2685) (2011).
