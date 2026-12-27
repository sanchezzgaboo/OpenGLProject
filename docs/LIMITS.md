# Limits and sums

How the program calculates limits, sums and products, what they were compared with, and what they cannot do.

## Limits

| Write | What it is |
|---|---|
| `lim_(x->0) sin(x)/x` | From both sides. They have to agree |
| `lim_(x->0^+) 1/x` | From the right. Also `0+` |
| `lim_(x->0^-) 1/x` | From the left. Also `0-` |
| `lim_(x->infty) (1 + 1/x)^x` | At infinity. Also `-infty` |
| `lim_(h->0) (f(x+h) - f(x))/h` | With other letters. The answer is a function of x, and it is drawn |
| `L = lim_(x->2) f(x)` | A number for other lines |

In the editor: type `lim`, then the place, Space, and the function. If a term after a `+` or a `-` also has the letter of the limit, it is inside of it: `lim_(x->infty) sqrt(x^2 + x) - x` is 1/2.

The answer is a value, `infinity`, or the reason why there is none:

- `lim_(x->0) 1/x`: from the left it goes to -infinity and from the right to infinity.
- `lim_(x->0) sin(1/x)`: it keeps going between -1 and 1.
- `lim_(x->0) x^2 sin(1/x)` is 0, because the wave gets smaller.

### How it works

Large numbers do not find a limit. With x = 40, `e^x (e^(1/x - e^(-x)) - e^(1/x))` gives 0 in any calculator, and the limit is -1. A quotient of derivatives (l'Hopital) can also go around in circles.

The program uses the algorithm of Gruntz, as Maple, SymPy and Maxima do:

1. The place goes to infinity. For x -> 0 from the right, x = 1/t.
2. It finds the part that changes most. `e^(x^2)` changes more than `e^x`, and this one more than any power of x.
3. That part is called 1/w, and all the expression is written as a series of powers of w.
4. Only its first term matters. If its power is positive the limit is 0, if it is negative it is infinite, and if it is 0 the limit is the one of its coefficient, which changes less. So the steps are repeated until nothing changes.

Functions such as the factorial, `erf`, `Si` and the ones of Bessel are changed into their series for large values, for example the formula of Stirling. A wave that never stops is an angle with any value: if the answer depends on it, there is no limit.

Without an exact answer, the program goes near the place with steps that are half of the one before, stops where the digits are lost, and extrapolates (Richardson, and the epsilon algorithm of Wynn). Then the line says that there is no formula.

## Limits of two and more variables

`lim_((x, y)->(0, 0)) x y/(x^2 + y^2)`. Here there are not two sides but infinitely many ways to arrive, and all of them must give the same number.

1. The program walks along lines and parabolas. When two of them give different numbers there is no limit, and the answer says which ones: along y = 0 it is 0, and along y = x it is 1/2.
2. When all agree, that is not a proof. So it looks for one: with polynomials, the degree of the top has to win over the one of the bottom, that cannot be 0 near the point.
3. Always, it calculates the largest and the smallest value on smaller and smaller circles. When the subtraction of numbers that are almost equal loses the digits, those values are calculated again with more digits (see [digits](FORMULAS.md#numbers-with-many-digits)).

If only the numbers of the last step are known, the row says that it is not a proof.

## Sums and products

| Write | What it is |
|---|---|
| `sum_(n=1)^infty 1/n^2` | pi^2/6, and why it converges |
| `sum_(n=1)^infty 1/n` | infinity, and why |
| `sum_(n=0)^infty x^n` | `1/(1 - x)`, only where it converges, abs(x) < 1 |
| `sum_(n=1)^infty sin(n x)/n` | A Fourier series with all its terms: straight lines |
| `sum_(n=1)^N n^2` | N (N + 1)(2N + 1)/6 |
| `prod_(n=1)^infty (1 - 1/(4n^2))` | 2/pi |
| `sum_(n=-infty)^infty 1/(n^2 + 4)` | From both sides |

### Sums where n is a letter

`simplify(sum_(k=0)^n k binom(n, k))` is n 2^(n - 1). For the sums with factorials and binomials the program uses the method of Zeilberger: it finds an equation between the sum for n and the one for n + 1, and the formula that obeys it. The formula is compared with the sum for nine values of n before it is shown.

### Does it converge?

The program tries these tests in order, and it writes the one that decided:

1. The terms have to go to 0. This is a limit, so the algorithm of above does it.
2. The ratio of a term and the one before it. Under 1 it converges and over 1 it does not. With an x, this gives the interval.
3. When the ratio is 1, how fast the terms decrease compared with 1/n^p. It needs p > 1. For p = 1, the logarithms decide: `1/(n ln(n)^2)` converges and `1/(n ln(n))` does not.
4. With signs that change, the test of Leibniz. With waves, the one of Dirichlet.
5. A product converges when the sum of what its factors have over 1 does.

### The exact value

| Kind of terms | Method |
|---|---|
| Powers, factorials and exponentials, with an end that is a letter | Algorithm of Gosper. It finds the formula or shows that there is none of this kind |
| Fractions | Partial fractions, with `harmonic`, `zeta`, and the cotangent when the poles are symmetric |
| `x^n` with factorials | Hypergeometric series that have a name: exponential, sine, logarithm, arc tangent, Bessel... |
| `x^n/n^s` | `polylog(s, x)`, and its exact values |
| Waves over powers of n | Polynomials of Bernoulli in each period |

Before a formula is used, it is compared with the sum done with numbers.

### With numbers

The sum of the first terms is a bad answer: `1/n^2` needs a million terms for 6 digits. The program uses the transformation of Levin, the one of Levin and Sidi for terms that decrease slowly, the epsilon algorithm for waves, and the formula of Euler and Maclaurin for the slowest ones. For example, `1/(n ln(n)^2)` from 2 gives 2.10974280123685 with some hundreds of terms. The plain sum needs 10^43 terms to have an error of 0.01.

These methods can stop at a wrong number. In the tests, Levin gave an error of 0.28 for the wave `sin(n x)/n` at x = 0.05 and said that it had 12 good digits. So when the signs of the terms change, two different methods have to agree. If they do not, the line has no value.

## What was compared

`tests_limits` has 149 checks, and all pass: the limits of a first course, 5 from the thesis of Gruntz and others where a computer usually fails, 24 sums and 6 products with their value in books, sums that diverge, and power series and Fourier series at some values of x. The slowest one took 0.2 s.

## What it cannot do

- A limit of two variables that no rule can prove. Then there are only the numbers of smaller and smaller circles, and the row says it.
- Sums of sums, except when the one inside has a formula.
- Sums with binomials whose equation joins more than n and n + 1. Most sums with cubes of binomials are like that. The one of Dixon, with signs that change, has a formula that is too long to find here.
- A formula can exist and not be found. Then the value is only a number.
- Whether a sum converges is not decided when its terms have functions that the program cannot expand for a large n.

## Papers and pages that were read

- D. Gruntz, *On computing limits in a symbolic manipulation system*, thesis, ETH Zurich, 1996. [Text](https://research-collection.ethz.ch/bitstream/handle/20.500.11850/142608/eth-40284-02.pdf), and a [short explanation in Diofant](https://diofant.readthedocs.io/en/latest/internals/gruntz.html).
- [Limits in Maxima](https://maxima.sourceforge.io/docs/manual/Limits.html), and [coefficients of functions with exponentials and logarithms](https://arxiv.org/pdf/1904.06796).
- R. W. Gosper, *Decision procedure for indefinite hypergeometric summation*, PNAS 75, 1978. [Summary](https://en.wikipedia.org/wiki/Gosper%27s_algorithm).
- W. Koepf, [Algorithms for m-fold hypergeometric summation](https://ar5iv.labs.arxiv.org/html/math/9412228), and [hypergeometric series in Maple](https://ir.cwi.nl/pub/2256/2256D.pdf).
- D. Zeilberger, *The method of creative telescoping*, Journal of Symbolic Computation 11, 1991.
- H. Wilf and D. Zeilberger, [Rational functions certify combinatorial identities](https://www2.math.upenn.edu/~wilf/website/NPWZ.pdf).
- H. Homeier, [Scalar Levin-type sequence transformations](https://arxiv.org/pdf/math/0005209), and a paper about the [d transformation](https://arxiv.org/pdf/1703.06495).
- [Sums and limits in mpmath](https://mpmath.readthedocs.io/en/1.4.1/calculus/sums_limits.html), and [series acceleration in GSL](https://www.gnu.org/s/gsl/doc/html/sum.html).
