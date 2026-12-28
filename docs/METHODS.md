# How the answers are calculated

<!-- Written by docs/make.py. Do not change it here: change the files of res/methods and run it again -->

The 58 methods of the program: the idea of each one, its steps, what it cannot do, who invented it, and where that is written. The window **How it works** (Ctrl + H) has the same texts, and it also does the steps **with your own numbers**: write `solve(x^2 + y^2 = 4, y = x^2)` and click **Steps** next to the answer.

The history is short, and it comes from the sources that are written there. The code was written for this project from the descriptions of the methods, except where the credits of the [README](../readme.md#credits) say something else.

- **Equations and systems**: [Newton-Raphson](#newton-raphson), [Search between two signs](#search-between-two-signs), [Undoing the functions](#undoing-the-functions), [The formula of the second degree](#the-formula-of-the-second-degree), [The formulas of Cardano and Ferrari](#the-formulas-of-cardano-and-ferrari), [Gaussian elimination](#gaussian-elimination), [Elimination of a letter](#elimination-of-a-letter), [All the roots of a polynomial at the same time](#all-the-roots-of-a-polynomial-at-the-same-time), [The function W of Lambert](#the-function-w-of-lambert)
- **Matrices and vectors**: [Determinant](#determinant), [Eigenvalues and the QR algorithm](#eigenvalues-and-the-qr-algorithm), [Singular values](#singular-values), [Exponential of a matrix](#exponential-of-a-matrix), [Products of vectors and matrices](#products-of-vectors-and-matrices)
- **Calculus**: [Rules of the derivatives](#rules-of-the-derivatives), [Integrals by hand](#integrals-by-hand), [Gauss and Kronrod: integrals with numbers](#gauss-and-kronrod-integrals-with-numbers), [The rule of Takahasi and Mori](#the-rule-of-takahasi-and-mori), [The series of Taylor](#the-series-of-taylor), [Gradient, divergence and curl](#gradient-divergence-and-curl), [The theorems of Green, Stokes and Gauss](#the-theorems-of-green-stokes-and-gauss), [Extremes and the multipliers of Lagrange](#extremes-and-the-multipliers-of-lagrange)
- **Limits, sums and transforms**: [Limits](#limits), [Extrapolation: Richardson and Wynn](#extrapolation-richardson-and-wynn), [Sums with a formula](#sums-with-a-formula), [Fourier series](#fourier-series), [Transform of Laplace](#transform-of-laplace), [Transform of Fourier](#transform-of-fourier), [Residues](#residues)
- **Equations that change**: [Linear differential equations](#linear-differential-equations), [Runge-Kutta, of Dormand and Prince](#runge-kutta-of-dormand-and-prince), [Finite differences](#finite-differences), [Runge-Kutta-Chebyshev](#runge-kutta-chebyshev), [The equations of Euler and Lagrange](#the-equations-of-euler-and-lagrange), [Variational integrator](#variational-integrator)
- **Numbers, data and drawing**: [Least squares and Levenberg-Marquardt](#least-squares-and-levenberg-marquardt), [Many digits](#many-digits), [Elliptic integrals](#elliptic-integrals), [Units and dimensions](#units-and-dimensions), [Graphs of equations with intervals](#graphs-of-equations-with-intervals), [Lines of a field](#lines-of-a-field)
- **Magnetism, waves and motors**: [The law of Biot and Savart](#the-law-of-biot-and-savart), [Finite elements](#finite-elements), [Meshes of triangles](#meshes-of-triangles), [Large systems: conjugate gradients](#large-systems-conjugate-gradients), [Implicit steps in time](#implicit-steps-in-time), [The stepper motor, from its coenergy](#the-stepper-motor-from-its-coenergy), [Losses of a core: Steinmetz](#losses-of-a-core-steinmetz), [Currents in the windings: Dowell](#currents-in-the-windings-dowell), [The grid of Yee](#the-grid-of-yee), [Method of moments](#method-of-moments), [Transmission lines](#transmission-lines)
- **Air, solids and quantum**: [Slow air and its heat](#slow-air-and-its-heat), [Gas with shock waves](#gas-with-shock-waves), [Heat as light](#heat-as-light), [Solids that bend](#solids-that-bend), [The equation of Schrodinger](#the-equation-of-schrodinger), [A packet that moves](#a-packet-that-moves)

## Equations and systems

### Newton-Raphson

Near a point, a smooth function looks like its tangent. The zero of the tangent is easy to find, and it is much nearer to the zero of the function. Then the same is done from there. With several equations the tangent is a plane for each one, and the zero of all of them is the answer of a linear system.

**Where it is used.** Systems of equations without a formula in solve(...), the intersections of curves, the extremes with restrictions, and every simulation with iron that saturates or with solids that bend a lot.

1. Write each equation as something that must be 0, and choose a first guess.

   ```math
   f(x)=0,\ \ x_{0}
   ```

2. The tangent at x_n is 0 at the next guess.

   ```math
   x_{n+1}=x_{n}-\frac{f(x_{n})}{f'(x_{n})}
   ```

3. With several equations F and several letters, the slope is the matrix of all the partial derivatives, the Jacobian J. Each step solves a linear system.

   ```math
   J(x_{n})\cdot d=-F(x_{n}),\ \ x_{n+1}=x_{n}+d
   ```

4. Stop when the step is as small as the digits of the computer. Near the answer, the number of good digits is about twice as many in each step.

   ```math
   |x_{n+1}-r|\approx \frac{|f''(r)|}{2|f'(r)|}|x_{n}-r|^{2}
   ```

**What it cannot do.** It needs a good first guess, and it finds only one answer each time. So the program starts from 160 places, takes only a part of a step when the whole one makes things worse, and removes the answers that are repeated. Where the slope is 0, as at a double root, it is slow.

**History.** Isaac Newton wrote it around 1671 for polynomials, without derivatives and with a new polynomial in each step. Joseph Raphson published a simpler way in 1690, also for polynomials, that uses the same polynomial all the time. In 1740 Thomas Simpson gave it with the calculus of fluxions, for any equation and also for systems of two, which is the form that is used today.

- Source: T. J. Ypma, "Historical development of the Newton-Raphson method", SIAM Review 37(4), 531-551, 1995 [Link](https://doi.org/10.1137/1037125)
- Code: [`src/algebra/solve.cpp`](../src/algebra/solve.cpp), [`src/numeric/optimize.cpp`](../src/numeric/optimize.cpp), [`src/drawing/intersections.cpp`](../src/drawing/intersections.cpp)

### Search between two signs

If a function without jumps is negative at one place and positive at another one, it is 0 somewhere between them. So the program looks at thousands of places, keeps the pairs where the sign changes, and makes each pair narrower until all the digits are known.

**Where it is used.** Equations of one letter without a formula, and the points where a curve crosses an axis or another curve. Surfaces use the version of false position.

1. Look at many places, closer together near the origin, and find two next ones with different signs.

   ```math
   f(a)\cdot f(b)<0
   ```

2. Divide the interval in parts and keep the one where the sign changes. The program divides it in 32 parts at the same time, so each turn gives 5 more binary digits. With 2 parts it is the method of bisection.

   ```math
   b-a\to \frac{b-a}{32}
   ```

3. False position is another way: it uses the line between both points instead of equal parts. In the Illinois version, the value of an end that did not move two times is divided by 2, so both ends approach the answer.

   ```math
   c=\frac{a\cdot f(b)-b\cdot f(a)}{f(b)-f(a)}
   ```

4. A pole also changes the sign, as 1/x at 0. So it is only an answer if the function becomes small there.

**What it cannot do.** It cannot lose an answer that it already has between two signs. But two answers that are nearer than two of the places of the first search can be missed, and an answer where the curve touches 0 without crossing it needs another search, for the lowest value.

**History.** Guessing two values and correcting them with a proportion is very old: there are examples in Babylonian tablets, in Egyptian papyri, and in chapter 7 of the Chinese book Nine Chapters on the Mathematical Art. The Illinois version was used in the computers of the University of Illinois, and M. Dowell and P. Jarratt explained in 1971 why it is faster.

- Source: M. Dowell and P. Jarratt, "A modified regula falsi method for computing the root of an equation", BIT 11(2), 168-174, 1971 [Link](https://personal.math.ubc.ca/~loew/mech2/Dowell+Jarratt.pdf)
- Source: Wikipedia, "Regula falsi" [Link](https://en.wikipedia.org/wiki/Regula_falsi)
- Code: [`src/algebra/solve.cpp`](../src/algebra/solve.cpp), [`src/document/points.cpp`](../src/document/points.cpp), [`src/drawing/intersections.cpp`](../src/drawing/intersections.cpp)

### Undoing the functions

Each function around the letter can be undone with its opposite, as clothes are taken off: the last one that was put on is the first one to go.

**Where it is used.** solve(...) when the letter is written only once, or when all of it is inside of a piece that repeats.

1. Look at what is done last to x, and do the opposite to both sides. A sum is undone with a subtraction, a product with a division, an exponential with a logarithm.

   ```math
   3e^{2x}+1=7\ \ \to \ \ e^{2x}=2\ \ \to \ \ x=\frac{\ln (2)}{2}
   ```

2. Some functions give the same value at several places, so the opposite one has several answers: both signs for a square, and one or two in each turn for a wave.

   ```math
   x^{2}=9\ \ \to \ \ x=\pm 3,\ \ \sin (x)=\frac{1}{2}\ \ \to \ \ x=\frac{\pi }{6}+2\pi n,\ x=\frac{5\pi }{6}+2\pi n
   ```

3. When a piece such as e^x or sin(x) appears several times, call it u and solve the equation of u first.

   ```math
   e^{2x}-3e^{x}+2=0\ \ \to \ \ u^{2}-3u+2=0
   ```

4. Squaring both sides can invent answers, so each one is put back in the first equation.

**What it cannot do.** It cannot start when the letter is in two different places, such as x + cos(x) = 2.

**History.** Muhammad ibn Musa al-Khwarizmi (about 780 to about 850) wrote a book about this in Baghdad, for the caliph al-Mamun, who began to rule in 813. Two words of its title are operations that are still done today: al-jabr, completing, removes the negative terms, and al-muqabala, balancing, the ones that are at both sides. The first one became the word algebra, and his name became the word algorithm.

- Source: MacTutor, "Abu Ja'far Muhammad ibn Musa Al-Khwarizmi" [Link](https://mathshistory.st-andrews.ac.uk/Biographies/Al-Khwarizmi/)
- Code: [`src/algebra/solve.cpp`](../src/algebra/solve.cpp)

### The formula of the second degree

A square is easy to undo. So the equation is written as the square of something with x, equal to a number.

**Where it is used.** solve(...) with a square, and the last step of many other equations.

1. Write the equation with 0 at one side.

   ```math
   a x^{2}+b x+c=0
   ```

2. Divide by a, and add the same number to both sides, so the left one is a square.

   ```math
   \left(x+\frac{b}{2a}\right)^{2}=\frac{b^{2}-4a c}{4a^{2}}
   ```

3. Take the root of both sides. It has two signs.

   ```math
   x=\frac{-b\pm \sqrt{b^{2}-4a c}}{2a}
   ```

4. The number inside of the root is the discriminant. If it is more than 0 there are two real answers, if it is 0 only one, and if it is less than 0 two complex ones.

   ```math
   D=b^{2}-4a c
   ```

**What it cannot do.** It is exact. With decimals, when b is much larger than the other numbers one of the answers is the difference of two that are almost equal, and it loses digits.

**History.** Babylonian tablets of about 1800 BC solve problems that are quadratic equations, with rules in words. Euclid solved them with geometry around 300 BC. For a long time the answers less than 0 were not accepted, and each arrangement of signs was another problem.

- Source: MacTutor, "Quadratic, cubic and quartic equations" [Link](https://mathshistory.st-andrews.ac.uk/HistTopics/Quadratic_etc_equations/)
- Code: [`src/algebra/solve.cpp`](../src/algebra/solve.cpp)

### The formulas of Cardano and Ferrari

First the square of x is removed by moving the origin. Then x is written as a sum of two numbers, and there is freedom to choose them, so the equation becomes one of the second degree for their cubes.

**Where it is used.** solve(...) with polynomials of degree 3 and 4 that do not have simple factors.

1. Try first the fractions that could be an answer: the divisors of the last number over the ones of the first. If one is, divide the polynomial by it, and what remains has a lower degree.
2. If there is none, move the origin so there is no square.

   ```math
   x=t-\frac{b}{3a},\ \ t^{3}+p t+q=0
   ```

3. With one real answer, Cardano gives it with two cube roots.

   ```math
   D=\left(\frac{q}{2}\right)^{2}+\left(\frac{p}{3}\right)^{3},\ \ t=\sqrt[3]{-\frac{q}{2}+\sqrt{D}}+\sqrt[3]{-\frac{q}{2}-\sqrt{D}}
   ```

4. With D less than 0 there are three real answers, but the formula goes through complex numbers. A cosine avoids them.

   ```math
   t_{k}=2\sqrt{-\frac{p}{3}}\cos \left(\frac{1}{3}\arccos \left(\frac{3q}{2p}\sqrt{-\frac{3}{p}}\right)-\frac{2\pi k}{3}\right)
   ```

5. For degree 4, Ferrari adds the same thing to both sides so both are squares. The number that does it is an answer of an equation of degree 3, the resolvent.

**What it cannot do.** The exact formulas of degree 4 are only written when the resolvent has a simple answer, because the other ones do not fit on a screen. From degree 5 there is no general formula with roots (Abel, 1824), so the answers are found with numbers.

**History.** Scipione del Ferro solved one kind of cubic in Bologna around 1515 and kept it secret. Tartaglia found it again for a public contest, and told it to Girolamo Cardano, who published it in his Ars Magna in 1545, with the name of both. Lodovico Ferrari, his pupil, had solved the fourth degree around 1540, and it is in the same book.

- Source: MacTutor, "Quadratic, cubic and quartic equations" [Link](https://mathshistory.st-andrews.ac.uk/HistTopics/Quadratic_etc_equations/)
- Code: [`src/algebra/solve.cpp`](../src/algebra/solve.cpp)

### Gaussian elimination

Adding to one equation a multiple of another one does not change the answers. So one letter after the other is removed, until each equation has only one.

**Where it is used.** Systems of linear equations, rref(...), inv(...), and one step of most of the other methods.

1. Write the numbers of the system in a matrix, with the right sides in the last column.

   ```math
   \begin{bmatrix}a_{11}&a_{12}&b_{1}\\a_{21}&a_{22}&b_{2}\end{bmatrix}
   ```

2. Choose a row for the first letter, the pivot, and divide it so it has a 1 there. The computer takes the largest number of the column, which loses fewer digits. By hand the simplest one is easier.
3. Subtract it from the others as many times as needed to leave 0 in the rest of its column.

   ```math
   R_{i}\to R_{i}-a_{i k}R_{k}
   ```

4. Do the same with the next column. In the end the left side is the identity, and the right one the answer. That is the version of Gauss and Jordan.

   ```math
   \begin{bmatrix}1&0&x\\0&1&y\end{bmatrix}
   ```

5. A row with only zeros says nothing, and one letter is free. A row with zeros and a number that is not 0 is impossible, and there is no answer.

**What it cannot do.** The work grows with the cube of the number of equations. Large simulations have a few numbers in each row, and there other methods are faster.

**History.** The idea is in the Chinese book Nine Chapters on the Mathematical Art, about 2000 years old, where the numbers were rods on a board. In Europe it became usual in schools after the notes of Newton for a textbook, printed in 1707. Gauss used it in 1810 with a notation of his own for least squares, and the name came much later, in the 20th century. The version of Jordan has the name of Wilhelm Jordan, who used it in geodesy, and B. Clasen also described it.

- Source: J. F. Grcar, "How ordinary elimination became Gaussian elimination", Historia Mathematica 38, 2011 [Link](https://arxiv.org/abs/0907.2397)
- Source: J. F. Grcar, "Mathematicians of Gaussian elimination", Notices of the AMS 58(6), 2011 [Link](https://www.ams.org/notices/201106/rtx110600782p.pdf)
- Code: [`src/algebra/solve.cpp`](../src/algebra/solve.cpp), [`src/numeric/matrices.cpp`](../src/numeric/matrices.cpp)

### Elimination of a letter

Two equations with two letters are difficult, and one equation with one letter is easy. So one of the letters is removed first.

**Where it is used.** solve(...) with several equations that are not linear.

1. If one of the equations gives a letter alone, put it in the others.

   ```math
   y=x^{2}\ \ \to \ \ x^{2}+(x^{2})^{2}=1
   ```

2. If both are polynomials, write a determinant with their coefficients as polynomials of y, the resultant. It is 0 only where both have the same y, so it does not have y any more.

   ```math
   \det \begin{bmatrix}a_{2}&a_{1}&a_{0}\\b_{1}&b_{0}&0\\0&b_{1}&b_{0}\end{bmatrix}=0
   ```

3. Solve what remains, and put each answer back to find the other letter.
4. Some steps can invent answers, as squaring both sides. So each one is put back in the first equations, with random numbers for the letters that remain.

**What it cannot do.** The degree of what remains grows as the product of the degrees. When it has no formula, the program uses Newton-Raphson from many places.

**History.** Leonhard Euler removed a letter from two polynomials in 1748, and Etienne Bezout found in 1764 how large the degree of the result is. J. J. Sylvester wrote it in 1840 as the determinant that is used today. Later he said that he had found it while he was teaching a pupil.

- Source: E. Penchevre, "Etienne Bezout on elimination theory", 2016 [Link](https://arxiv.org/abs/1606.03711)
- Code: [`src/algebra/solve.cpp`](../src/algebra/solve.cpp)

### All the roots of a polynomial at the same time

A polynomial is the product of (x - root) for all its roots. If all of them but one were known, the last one would come from a division. So each guess is corrected as if the others were already right, and all of them become right together.

**Where it is used.** The complex answers of a polynomial that has no formula, and the poles of the transforms.

1. Start with as many complex numbers as the degree, on a circle whose radius has the size of the roots.

   ```math
   r_{k}=R\cdot e^{j\left(\frac{2\pi k}{n}+0.4\right)},\ \ R=\left|\frac{a_{0}}{a_{n}}\right|^{\frac{1}{n}}
   ```

2. Correct each one with the polynomial, divided by its distance to all the others.

   ```math
   r_{k}\to r_{k}-\frac{p(r_{k})}{a_{n}\prod _{i=1}^{n}(r_{k}-r_{i})},\ \ i>k,\ i<k
   ```

3. Repeat until none of them changes. Near the answer, the good digits are twice as many in each turn.

**What it cannot do.** When two roots are equal it is slow, and it gives about half of the digits.

**History.** Karl Weierstrass published it in 1891, as part of a proof that every polynomial has roots. E. Durand in 1960 and I. O. Kerner in 1966 found it again for computers, and it has their names.

- Source: I. O. Kerner, "Ein Gesamtschrittverfahren zur Berechnung der Nullstellen von Polynomen", Numerische Mathematik 8, 290-294, 1966 [Link](https://doi.org/10.1007/BF02162564)
- Source: J. D. Cook, "Simultaneous root-finding", 2022 [Link](https://www.johndcook.com/blog/2022/11/14/simultaneous-root-finding/)
- Code: [`src/algebra/solve.cpp`](../src/algebra/solve.cpp)

### The function W of Lambert

The logarithm is the function that undoes e^x. No usual function undoes x e^x, so that one has its own name, W.

**Where it is used.** Equations where x is alone and also in an exponent, such as x e^x = 2 or 2^x = 4x.

1. Write the equation with the same thing alone and in the exponent.

   ```math
   w\cdot e^{w}=z
   ```

2. Then that thing is W of the other side.

   ```math
   w=W(z)
   ```

3. Between -1/e and 0 there are two real answers: the main one, and the one of the branch -1.

   ```math
   W_{0}(z)\ge -1,\ \ W_{-1}(z)\le -1
   ```

4. Its value is found with a few steps of Newton.

   ```math
   w\to w-\frac{w e^{w}-z}{e^{w}(w+1)}
   ```

**What it cannot do.** Only equations that can be written like that. x e^x + x^2 = 1 needs numbers.

**History.** Johann Heinrich Lambert studied an equation of this family in 1758, and Leonhard Euler wrote about it some years later, giving him the credit. The letter W and the name became usual with the computer algebra system Maple and an article of 1996 by R. Corless and others.

- Source: R. M. Corless, G. H. Gonnet, D. E. G. Hare, D. J. Jeffrey and D. E. Knuth, "On the Lambert W function", Advances in Computational Mathematics 5, 329-359, 1996 [Link](https://doi.org/10.1007/BF02124750)
- Code: [`src/algebra/solve.cpp`](../src/algebra/solve.cpp), [`src/algebra/sums.h`](../src/algebra/sums.h)

## Matrices and vectors

### Determinant

The rows of a matrix are the sides of a box. The determinant is its volume, with a sign that says if the box is seen as in a mirror. It is 0 when the box is flat.

**Where it is used.** det(...), and the test that a system has only one answer.

1. Of 2 by 2 it is the product of one diagonal, less the one of the other.

   ```math
   \det \begin{bmatrix}a&b\\c&d\end{bmatrix}=a d-b c
   ```

2. Of 3 by 3 it is written by the first row: each number by the determinant of what is not in its row or column, with alternate signs.

   ```math
   a(e i-f h)-b(d i-f g)+c(d h-e g)
   ```

3. A large one is done with elimination: the box does not change its volume when a multiple of one row is added to another one. At the end it is the product of the pivots, and each exchange of rows changes the sign.

   ```math
   \det A=\pm \prod _{k=1}^{n}p_{k}
   ```

**What it cannot do.** With decimals, a determinant that should be 0 is often a very small number. So the program compares it with the size of the matrix.

**History.** Seki Kowa in Japan in 1683 and Leibniz in a letter of 1693 used them before there were matrices. Gabriel Cramer gave his rule for systems in 1750, and in 1812 Augustin-Louis Cauchy used the word with its present meaning and proved that the one of a product is the product of both.

- Source: MacTutor, "Matrices and determinants" [Link](https://mathshistory.st-andrews.ac.uk/HistTopics/Matrices_and_determinants/)
- Code: [`src/algebra/vectors.cpp`](../src/algebra/vectors.cpp), [`src/numeric/matrices.cpp`](../src/numeric/matrices.cpp)

### Eigenvalues and the QR algorithm

A matrix turns and stretches vectors. The ones that only stretch are its eigenvectors, and how much they do it are the eigenvalues.

**Where it is used.** eigenvalues(...), eigenvectors(...), the ways to vibrate of a system, and the states of a quantum particle.

1. The vector v is not 0, and it only changes its length, so the matrix less k in its diagonal makes it 0. That is only possible if its determinant is 0.

   ```math
   A v=k v,\ \ \det (A-k I)=0
   ```

2. That is a polynomial of k. For 2 by 2 it is of the second degree.

   ```math
   k^{2}-(a+d)k+(a d-b c)=0
   ```

3. For each k, the vectors come from the system (A - k I) v = 0.
4. The computer does not use the polynomial, because its roots change a lot with a small error. It writes the matrix as a rotation Q by a triangle R, multiplies them in the other order, and does it again. The eigenvalues do not change, and they appear in the diagonal.

   ```math
   A_{n}=Q_{n}R_{n},\ \ A_{n+1}=R_{n}Q_{n}
   ```

**What it cannot do.** A matrix with repeated eigenvalues can have fewer eigenvectors than its size.

**History.** The QR algorithm was found by John Francis in London, who published it in 1961 and 1962, and independently by Vera Kublanovskaya in Leningrad in 1961. Francis left the subject, and only in 2007 he learned how famous his method was.

- Source: G. Golub and F. Uhlig, "The QR algorithm: 50 years later its genesis by John Francis and Vera Kublanovskaya and subsequent developments", IMA Journal of Numerical Analysis 29, 467-485, 2009 [Link](https://doi.org/10.1093/imanum/drp012)
- Code: [`src/numeric/matrices.cpp`](../src/numeric/matrices.cpp), with the library Eigen

### Singular values

Any matrix is a rotation, then a stretch along the axes, and then another rotation. The stretches are the singular values. The sphere of all the vectors of length 1 becomes an ellipsoid, and they are its half axes.

**Where it is used.** singular(...), pinv(...), rank(...), and the fits of data.

1. The matrix by its transpose is symmetric, so its eigenvalues are real and at least 0. Their roots are the singular values.

   ```math
   A=U S V^{T},\ \ s_{i}=\sqrt{k_{i}(A^{T}A)}
   ```

2. How many are not 0 is the rank.
3. The pseudoinverse turns back, and divides by the stretches that are not 0. It gives the best answer of a system that has none, or that has too many.

   ```math
   A^{+}=V S^{+}U^{T}
   ```

4. The computer does not multiply the matrix by its transpose, which would lose half of the digits. It turns two columns each time until all of them are at right angles (the method of Jacobi).

**What it cannot do.** A value that is 1e-16 of the largest one is taken as 0.

**History.** Eugenio Beltrami found it in 1873, and Camille Jordan in 1874, both for matrices with an inverse. J. J. Sylvester, Erhard Schmidt and Hermann Weyl arrived later by other ways. Gene Golub and others made it a usual tool of computers between 1965 and 1970.

- Source: G. W. Stewart, "On the early history of the singular value decomposition", SIAM Review 35(4), 551-566, 1993 [Link](https://doi.org/10.1137/1035134)
- Code: [`src/numeric/matrices.cpp`](../src/numeric/matrices.cpp), with the library Eigen

### Exponential of a matrix

The answer of x' = a x is e^(a t). With many unknowns, a is a matrix, and the answer has the same form.

**Where it is used.** expm(...), and the answer of several linear equations in time.

1. It has the same series as the one of a number.

   ```math
   e^{A}=I+A+\frac{A^{2}}{2!}+\frac{A^{3}}{3!}+...
   ```

2. With a large matrix the series loses digits. So the matrix is first divided by a power of 2, the exponential of the small one is found with a fraction of polynomials (Pade), and it is squared as many times.

   ```math
   e^{A}=\left(e^{A/2^{s}}\right)^{2^{s}}
   ```

3. If the matrix has all its eigenvectors, it is also the exponential of each eigenvalue.

   ```math
   e^{A}=V\cdot \begin{bmatrix}e^{k_{1}}&0\\0&e^{k_{2}}\end{bmatrix}\cdot V^{-1}
   ```

**What it cannot do.** Its cells are not the exponentials of the cells of A.

**History.** C. Moler and C. Van Loan compared nineteen ways to calculate it in 1978, and said that none of them was completely good. They wrote the article again 25 years later. The one that is used here, scaling and squaring, was among the best.

- Source: C. Moler and C. Van Loan, "Nineteen dubious ways to compute the exponential of a matrix, twenty-five years later", SIAM Review 45(1), 3-49, 2003 [Link](https://doi.org/10.1137/S00361445024180)
- Code: [`src/numeric/matrices.cpp`](../src/numeric/matrices.cpp), with the library Eigen

### Products of vectors and matrices

The dot product says how much two vectors go in the same direction. The cross product is a vector at right angles to both, as long as the area between them. A product of matrices does one of them after the other.

**Where it is used.** dot(...), cross(...), norm(...), and the product of two matrices.

1. Dot: multiply the parts that are in the same place, and add them.

   ```math
   a\cdot b=a_{1}b_{1}+a_{2}b_{2}+a_{3}b_{3}=|a||b|\cos (\theta )
   ```

2. Cross: each part has the other two coordinates.

   ```math
   a\times b=(a_{2}b_{3}-a_{3}b_{2},\ a_{3}b_{1}-a_{1}b_{3},\ a_{1}b_{2}-a_{2}b_{1})
   ```

3. Matrices: each cell is the dot product of a row of the first one and a column of the second one.

   ```math
   c_{i j}=\sum _{k=1}^{n}a_{i k}b_{k j}
   ```

**What it cannot do.** The cross product is only for three dimensions. The product of matrices changes with the order.

**History.** W. R. Hamilton looked for a product of vectors and found the quaternions in 1843. J. Willard Gibbs and Oliver Heaviside took from them, each one alone, the two products of today, for the theory of electricity. The notes of Gibbs were printed for his students between 1881 and 1884.

- Source: M. J. Crowe, "A History of Vector Analysis", 1967, and his talk of 2002 [Link](https://sites.math.washington.edu/~morrow/335_19/Crowe-HistoryOfVectorAnalysis.pdf)
- Code: [`src/algebra/vectors.cpp`](../src/algebra/vectors.cpp)

## Calculus

### Rules of the derivatives

Every formula is made of a few pieces: sums, products, powers and functions of other functions. There is one rule for each piece, so the derivative of any formula is found by using them from the outside to the inside.

**Where it is used.** d/dx, f'(x), and all the methods that need a slope.

1. A sum: each part alone. A number that multiplies stays.

   ```math
   (a f+b g)'=a f'+b g'
   ```

2. A product: the slope of the first one by the second, and then the opposite.

   ```math
   (f g)'=f' g+f g'
   ```

3. A division is the product by a power of -1.

   ```math
   \left(\frac{f}{g}\right)'=\frac{f' g-f g'}{g^{2}}
   ```

4. A function of another one, the chain rule: the slope outside by the slope inside.

   ```math
   (f(g(x)))'=f'(g(x))\cdot g'(x)
   ```

5. The slopes of the elementary functions are a short table.

   ```math
   (x^{n})'=n x^{n-1},\ (e^{x})'=e^{x},\ (\ln (x))'=\frac{1}{x},\ (\sin (x))'=\cos (x)
   ```

**What it cannot do.** It is always exact. The formula can be long, and the program shortens it afterwards.

**History.** Isaac Newton had the rules in 1666 with his fluxions, but he published them much later. G. W. Leibniz wrote the rule of the product and the sign of the integral in a manuscript of November 1675, and published the rules in 1684, without a proof. The notation d/dx is his. Both of them arrived alone, although their followers argued for years.

- Source: MacTutor, "A history of the calculus" [Link](https://mathshistory.st-andrews.ac.uk/HistTopics/The_rise_of_calculus/)
- Source: MacTutor, "Gottfried Wilhelm von Leibniz" [Link](https://mathshistory.st-andrews.ac.uk/Biographies/Leibniz/)
- Code: [`src/algebra/algebra.cpp`](../src/algebra/algebra.cpp), [`src/algebra/symbolic.cpp`](../src/algebra/symbolic.cpp)

### Integrals by hand

An integral is a derivative that has to be undone. There is no rule that always works, so the shape of the function says which one to try: a table, a change of letter, parts, or simple fractions.

**Where it is used.** int f dx, steps(int f dx), and the integrals with limits that have a formula.

1. Look at the table, and divide a sum in its parts.

   ```math
   \int x^{n}dx=\frac{x^{n+1}}{n+1},\ \ \int \frac{1}{x}dx=\ln |x|
   ```

2. If there is a function and also its derivative, use another letter: the chain rule in the opposite direction.

   ```math
   \int f(g(x)) g'(x)dx=\int f(u)du,\ \ u=g(x)
   ```

3. With a product of two different kinds, use parts: the product rule in the opposite direction.

   ```math
   \int u\cdot v' dx=u v-\int u'\cdot v dx
   ```

4. A fraction of polynomials is a sum of simple fractions, one for each root of the lower part.

   ```math
   \frac{1}{(x-a)(x-b)}=\frac{1}{a-b}\left(\frac{1}{x-a}-\frac{1}{x-b}\right)
   ```

5. With limits, the integral is the difference between both ends. That is the fundamental theorem of calculus.

   ```math
   \int _{a}^{b}f(x)dx=F(b)-F(a)
   ```

**What it cannot do.** Many functions do not have an integral that can be written, such as e^(-x^2) with elementary functions. Then the program uses special functions, as erf, or numbers. Each answer is checked with its derivative.

**History.** The rule of parts is in a work of Brook Taylor of 1715. Joseph Liouville studied in the 1830s which integrals cannot be written. The first programs that integrated were SAINT by James Slagle in 1961 and SIN by Joel Moses in 1967, and Robert Risch found a complete method for elementary functions in 1969. The order of the rules here follows the idea of Rubi, by Albert Rich and others.

- Source: A. Rich, P. Scheibe and N. Abbasi, "Rule-based integration", Journal of Open Source Software 3, 2018 [Link](https://doi.org/10.21105/joss.01073)
- Source: M. Bronstein, "Poor Man's Integrator" [Link](https://library.wolfram.com/infocenter/Articles/7387/)
- Code: [`src/algebra/steps.cpp`](../src/algebra/steps.cpp), [`src/algebra/integrals.cpp`](../src/algebra/integrals.cpp)

### Gauss and Kronrod: integrals with numbers

An area can be calculated with the heights at a few places, each one with its weight. If the places are chosen well, instead of evenly spaced, n of them are exact for polynomials up to the degree 2n - 1.

**Where it is used.** Integrals with limits that do not have a formula, and the areas and volumes of regions.

1. Change the interval to the one from -1 to 1.

   ```math
   x=\frac{a+b}{2}+\frac{b-a}{2}t
   ```

2. Add the heights at the places of Gauss, the roots of the polynomials of Legendre, with their weights.

   ```math
   \int _{a}^{b}f(x)dx\approx \frac{b-a}{2}\sum _{i=1}^{n}w_{i}f(x_{i})
   ```

3. Kronrod added n + 1 places between the ones of Gauss. Both sums use the same heights, and their difference says how large the error is.

   ```math
   E\approx |K_{15}-G_{7}|
   ```

4. Divide in two halves the piece with the largest error, and repeat until the sum of all the errors is small enough.
5. An end at infinity is changed for a finite one.

   ```math
   x=a+\frac{u}{1-u},\ \ 0\le u<1
   ```

**What it cannot do.** A very narrow peak far from the places can be missed. A wave without an end is added period by period, with the extrapolation of Wynn.

**History.** Carl Friedrich Gauss found the places in 1814, and C. G. J. Jacobi related them in 1826 to the polynomials of Legendre. Alexander Kronrod published his places in 1964. The library QUADPACK, of 1983, joined them with pieces that are divided, and its way to measure the error is the one that is used here.

- Source: Wikipedia, "Gauss-Kronrod quadrature formula" [Link](https://en.wikipedia.org/wiki/Gauss%E2%80%93Kronrod_quadrature_formula)
- Code: [`src/language/evaluator.cpp`](../src/language/evaluator.cpp)

### The rule of Takahasi and Mori

The simplest rule, equal steps with equal weights, is excellent when the function goes to 0 very quickly at both sides. So the letter is changed for one that makes any integral look like that.

**Where it is used.** digits(int ..., n), integrals with tens or hundreds of digits.

1. Change x for t, which goes from minus infinity to infinity.

   ```math
   x=\tanh \left(\frac{\pi }{2}\sinh (t)\right)
   ```

2. The weights go to 0 as an exponential of an exponential, also when the function is infinite at one end.

   ```math
   w(t)=\frac{\frac{\pi }{2}\cosh (t)}{\cosh ^{2}\left(\frac{\pi }{2}\sinh (t)\right)}
   ```

3. Add the heights with a step h, and then with half of it until the digits do not change. Each time the number of good digits is almost twice as many.

   ```math
   \int _{-1}^{1}f(x)dx\approx h\sum _{k=-n}^{n}f(x(k h))\cdot w(k h)
   ```

**What it cannot do.** A jump or a peak inside of the interval makes it slow. The integral has to be divided there.

**History.** Hidetosi Takahasi and Masatake Mori published it in 1974 in Kyoto, after studying for years which change of letter is the best one. Mori wrote its history in 2005.

- Source: H. Takahasi and M. Mori, "Double exponential formulas for numerical integration", Publications of RIMS 9, 721-741, 1974 [Link](https://ems.press/journals/prims/articles/2686)
- Source: M. Mori, "Discovery of the double exponential transformation and its developments", Publications of RIMS 41, 2005 [Link](https://ems.press/journals/prims/articles/2317)
- Code: [`src/numeric/digits.cpp`](../src/numeric/digits.cpp)

### The series of Taylor

A polynomial that has at one place the same value, the same slope, the same curvature and so on as a function, is almost equal to it near there.

**Where it is used.** series(f, x = a, n), and inside of the limits and the special functions.

1. Calculate the derivatives at the place a.

   ```math
   f(a),\ f'(a),\ f''(a),...
   ```

2. Each one is the coefficient of a power, divided by its factorial, because the derivative of (x - a)^k gives k! after k times.

   ```math
   f(x)\approx \sum _{k=0}^{n}\frac{f^{(k)}(a)}{k!}(x-a)^{k}
   ```

3. The error is as large as the first term that is missing, with the derivative at some place between a and x.

   ```math
   E=\frac{f^{(n+1)}(c)}{(n+1)!}(x-a)^{n+1}
   ```

**What it cannot do.** Far from a it can be useless, with any number of terms: the one of 1/(1 + x^2) at 0 only works until x = 1, because the function is infinite at x = j.

**History.** Madhava, in the south of India, knew the series of the sine, the cosine and the arctangent around 1400. James Gregory had several of them in 1671, and Newton the general form in a manuscript of 1691. Brook Taylor published it in 1715, and Colin Maclaurin used it at 0 in his book of 1742.

- Source: Wikipedia, "Taylor series" [Link](https://en.wikipedia.org/wiki/Taylor_series)
- Code: [`src/algebra/power_series.cpp`](../src/algebra/power_series.cpp), [`src/algebra/limit.cpp`](../src/algebra/limit.cpp)

### Gradient, divergence and curl

With several letters there is a slope in each direction. The gradient joins them in a vector that points to where the function grows most. For a field of vectors, the divergence says how much comes out of a point, and the curl how much it turns around it.

**Where it is used.** grad, div, curl, laplacian, jacobian, hessian, and the arrows of a field.

1. A partial derivative is the usual one, with the other letters as if they were numbers.
2. The gradient has all of them.

   ```math
   \nabla f=\left(\frac{\partial f}{\partial x},\ \frac{\partial f}{\partial y},\ \frac{\partial f}{\partial z}\right)
   ```

3. The divergence adds how much each part grows in its own direction.

   ```math
   \nabla \cdot F=\frac{\partial P}{\partial x}+\frac{\partial Q}{\partial y}+\frac{\partial R}{\partial z}
   ```

4. The curl compares each part with the directions of the others.

   ```math
   \nabla \times F=\left(\frac{\partial R}{\partial y}-\frac{\partial Q}{\partial z},\ \frac{\partial P}{\partial z}-\frac{\partial R}{\partial x},\ \frac{\partial Q}{\partial x}-\frac{\partial P}{\partial y}\right)
   ```

**What it cannot do.** These forms are for x, y and z. In other coordinates there are more terms.

**History.** W. R. Hamilton used the operator nabla with his quaternions, and P. G. Tait developed it. J. C. Maxwell used it for his equations of electricity. Gibbs and Heaviside, each one alone, left only the vectors around 1880, with the form that is used today.

- Source: M. J. Crowe, "A History of Vector Analysis", 1967, and his talk of 2002 [Link](https://sites.math.washington.edu/~morrow/335_19/Crowe-HistoryOfVectorAnalysis.pdf)
- Code: [`src/algebra/vectors_calculus.cpp`](../src/algebra/vectors_calculus.cpp)

### The theorems of Green, Stokes and Gauss

The fundamental theorem says that an integral only needs the values at both ends. In more dimensions it is the same: what happens inside of a region is seen from its border.

**Where it is used.** Integrals around a curve or over a closed surface, with \oint and \oiint.

1. Write the curve or the surface with parameters.

   ```math
   \int _{C}F\cdot dr=\int _{a}^{b}F(r(t))\cdot r'(t)dt
   ```

2. Green, in the plane: the turn around a border is the sum of all the turns inside.

   ```math
   \oint _{C}P dx+Q dy=\iint _{D}\left(\frac{\partial Q}{\partial x}-\frac{\partial P}{\partial y}\right)dA
   ```

3. Stokes, the same for a surface in space.

   ```math
   \oint _{C}F\cdot dr=\iint _{S}(\nabla \times F)\cdot dS
   ```

4. Gauss: what goes out through a closed surface is all what is born inside.

   ```math
   \iint _{S}F\cdot dS=\iiint _{V}\nabla \cdot F dV
   ```

5. The program takes the side that is easier, and says which theorem it used.

**What it cannot do.** The field must have derivatives everywhere inside. With a hole or an infinite value there, the other side has to be calculated.

**History.** Gauss proved special cases of the one of the volume in 1813, and Mikhail Ostrogradsky the general one in the 1820s. George Green printed his essay in 1828 with his own money, and few people read it until Lord Kelvin found it. Kelvin wrote the one of Stokes in a letter of July 1850, and Stokes asked for its proof in an exam in 1854, so it has his name.

- Source: V. J. Katz, "The history of Stokes' theorem", Mathematics Magazine 52, 1979 [Link](https://sites.math.washington.edu/~morrow/335_18/history%20of%20stokes%20thm.pdf)
- Code: [`src/algebra/vectors_integrals.cpp`](../src/algebra/vectors_integrals.cpp)

### Extremes and the multipliers of Lagrange

On the top of a mountain the ground is flat: all the slopes are 0. If one can only walk along a path, the highest place of the path is where it does not go up or down, so the slope of the mountain is at right angles to the path, in the same direction as the slope of the restriction.

**Where it is used.** extrema(...), lagrange(...), maximums and minimums with and without restrictions.

1. Without restrictions, all the partial derivatives are 0.

   ```math
   \nabla f=0
   ```

2. With a restriction g = 0, both gradients are in the same line. The number between them is the multiplier.

   ```math
   \nabla f=\lambda \nabla g,\ \ g=0
   ```

3. That is a system with one equation more for each multiplier. Here it is solved with Newton from hundreds of places.
4. The second derivatives say what each point is. With two letters:

   ```math
   D=f_{x x}f_{y y}-f_{x y}^{2}
   ```

5. D more than 0 is a maximum if f_xx is less than 0, and a minimum if it is more. D less than 0 is a saddle. With D = 0 they do not decide, and the program compares with the places around.
6. An inequality counts only when the point is at its border. There its multiplier says how much f would win if the border moved a little.

   ```math
   \lambda =\frac{df}{dc},\ \ g=c
   ```

**What it cannot do.** It finds the places where the slopes agree, and each one can be the best of all or only of its surroundings. The program compares all of them.

**History.** Joseph-Louis Lagrange used the multipliers for the equilibrium of bodies that are joined, in his Mecanique analytique of 1788. For inequalities, William Karush had the conditions in his thesis of 1939, which was not known, and Harold Kuhn and Albert Tucker published them in 1951.

- Source: T. H. Kjeldsen, "A contextualized historical analysis of the Kuhn-Tucker theorem in nonlinear programming", Historia Mathematica 27, 331-361, 2000 [Link](https://doi.org/10.1006/hmat.2000.2289)
- Code: [`src/numeric/optimize.cpp`](../src/numeric/optimize.cpp)

## Limits, sums and transforms

### Limits

Near the place, only the part of the function that changes most matters. So the function is written as a series there, and its first term is enough.

**Where it is used.** lim, from one side or from both.

1. Move the place to infinity. From the right, x = a + 1/t, and from the left x = a - 1/t.
2. Look for the part that grows most, such as e^t against t^5, and call 1/w to it, so w goes to 0.
3. Write all as a series of powers of w, and keep only the first one.

   ```math
   f=c_{0}w^{e_{0}}+c_{1}w^{e_{1}}+...
   ```

4. With e_0 more than 0 the limit is 0, and with less than 0 it is infinite. With e_0 = 0 it is the limit of c_0, which is simpler, so the same is done with it.
5. From both sides, the two limits must be equal.
6. By hand, a division 0/0 is often done with the rule of L'Hopital, which gives the same.

   ```math
   \lim _{x\to a}\frac{f(x)}{g(x)}=\lim _{x\to a}\frac{f'(x)}{g'(x)}
   ```

**What it cannot do.** Waves that never stop are treated apart, as an angle that can have any value. When the rules do not reach, the program calculates the function at places that are nearer each time, and extrapolates.

**History.** The rule of L'Hopital is of Johann Bernoulli, and it was printed in the first textbook of calculus, by the Marquis de l'Hopital, in 1696. The method of the program is the thesis of Dominik Gruntz in Zurich, in 1996, and it is also the one of Maple and SymPy.

- Source: D. Gruntz, "On computing limits in a symbolic manipulation system", ETH Zurich, 1996 [Link](https://doi.org/10.3929/ethz-a-001631582)
- Code: [`src/algebra/limit.cpp`](../src/algebra/limit.cpp)

### Extrapolation: Richardson and Wynn

Numbers that go towards a limit do not arrive in a random way. If their error follows a law, the law can be used to jump to the end.

**Where it is used.** Limits, sums and integrals without an end, when there is no formula.

1. Richardson: if the error is proportional to a power of the step h, two results are enough to remove it.

   ```math
   A\approx \frac{2^{p}A(h/2)-A(h)}{2^{p}-1}
   ```

2. If the errors decrease as a geometric series, three results are enough (Aitken).

   ```math
   s=s_{n+2}-\frac{(s_{n+2}-s_{n+1})^{2}}{s_{n+2}-2s_{n+1}+s_{n}}
   ```

3. The algorithm epsilon of Wynn does that with many terms and many geometric series at the same time, with a table where each number needs three neighbours.

   ```math
   e_{k+1}^{n}=e_{k-1}^{n+1}+\frac{1}{e_{k}^{n+1}-e_{k}^{n}}
   ```

**What it cannot do.** It gives a number also when there is no limit, so the program tests first if the sum converges, and it compares two results.

**History.** Seki Kowa used the rule of three results in Japan before 1700, to calculate pi, and Alexander Aitken found it again in 1926. L. F. Richardson used his in 1911 for differences, and in 1927 called it the deferred approach to the limit. Daniel Shanks studied the general case in 1955, and Peter Wynn found in 1956 the short table that calculates it.

- Source: C. Brezinski and M. Redivo-Zaglia, "The genesis and early developments of Aitken's process, Shanks' transformation, the epsilon-algorithm, and related fixed point methods", Numerical Algorithms 80, 2019 [Link](https://doi.org/10.1007/s11075-018-0567-2)
- Source: Wikipedia, "Richardson extrapolation" [Link](https://en.wikipedia.org/wiki/Richardson_extrapolation)
- Code: [`src/algebra/limit.cpp`](../src/algebra/limit.cpp), [`src/algebra/sums_numbers.cpp`](../src/algebra/sums_numbers.cpp), [`src/language/evaluator.cpp`](../src/language/evaluator.cpp)

### Sums with a formula

If each term is the difference between one function at two next places, everything in the middle cancels and only both ends remain. It is the same idea as the one of an integral.

**Where it is used.** sum(n=1, N, ...) with letters, and the ones without an end.

1. Look for a function T whose difference is the term.

   ```math
   t(n)=T(n+1)-T(n)
   ```

2. Then the sum is only two values.

   ```math
   \sum _{n=a}^{b}t(n)=T(b+1)-T(a)
   ```

3. Gosper: the quotient of two next terms is a fraction of polynomials, and that says which form T must have. What remains is to find the coefficients of a polynomial, or to know that there is none.

   ```math
   r(n)=\frac{t(n+1)}{t(n)}
   ```

4. Without an end, first the tests. The terms must go to 0. If the quotient goes to less than 1, the sum converges, and if it goes to more than 1 it does not. If it is 1, the terms are compared with 1/n^p, which converges with p more than 1.
5. Then its value: partial fractions, or a series that is already known, as the one of e^x.

   ```math
   \sum _{n=0}^{\infty }\frac{x^{n}}{n!}=e^{x},\ \ \sum _{n=1}^{\infty }\frac{1}{n^{2}}=\frac{\pi ^{2}}{6}
   ```

**What it cannot do.** Many sums do not have a formula. Then the value is found with numbers, and the test says if it exists.

**History.** Bill Gosper found his algorithm in 1978, while he was working with one of the first algebra systems. Doron Zeilberger extended it to sums with a letter in 1990 and 1991. The sum of 1/n^2 was a famous problem in Basel, that Euler solved in 1734.

- Source: R. W. Gosper, "Decision procedure for indefinite hypergeometric summation", PNAS 75, 40-42, 1978 [Link](https://pmc.ncbi.nlm.nih.gov/articles/PMC411178)
- Code: [`src/algebra/sums_finite.cpp`](../src/algebra/sums_finite.cpp), [`src/algebra/sums_endless.cpp`](../src/algebra/sums_endless.cpp)

### Fourier series

Any periodic signal is a sum of waves whose frequencies are 1, 2, 3... times its own. To know how much there is of one of them, multiply the signal by it and take the mean: all the other waves give 0.

**Where it is used.** Periodic functions as a sum of waves: the coefficients c(n) with an integral, their sum, and stem(...) to draw them. The examples of the topic Fourier do it.

1. The frequency comes from the period.

   ```math
   w=\frac{2\pi }{T}
   ```

2. The mean value, and how much there is of each cosine and each sine.

   ```math
   a_{n}=\frac{2}{T}\int _{0}^{T}f(t)\cos (n w t)dt,\ \ b_{n}=\frac{2}{T}\int _{0}^{T}f(t)\sin (n w t)dt
   ```

3. Add all of them.

   ```math
   f(t)=\frac{a_{0}}{2}+\sum _{n=1}^{\infty }(a_{n}\cos (n w t)+b_{n}\sin (n w t))
   ```

4. With complex numbers both are only one coefficient, whose size is the amplitude and whose angle is the phase.

   ```math
   c_{n}=\frac{1}{T}\int _{0}^{T}f(t)e^{-j n w t}dt
   ```

**What it cannot do.** At a jump the sum gives the middle, and near it there is always an excess of about 9 % of the jump, with any number of terms (Gibbs).

**History.** Joseph Fourier presented his work about heat to the Institute in Paris on 21 December 1807. Lagrange and others did not accept that any function was a sum of waves. He won a prize in 1811 with the same ideas, and in 1822 he published his book. Dirichlet gave the first proof in 1829.

- Source: MacTutor, "Jean Baptiste Joseph Fourier" [Link](https://mathshistory.st-andrews.ac.uk/Biographies/Fourier/)
- Code: [`src/language/evaluator.cpp`](../src/language/evaluator.cpp), [`src/algebra/sums_endless.cpp`](../src/algebra/sums_endless.cpp)

### Transform of Laplace

Multiplied by e^(-s t) and integrated, a function of time becomes a function of s. There a derivative is only a product by s, so a differential equation becomes a usual one.

**Where it is used.** laplace(...), invlaplace(...), and the equations in time with switches.

1. The definition.

   ```math
   F(s)=\int _{0}^{\infty }f(t)e^{-s t}dt
   ```

2. The rules that make it useful: a derivative, a delay, and an exponential that multiplies.

   ```math
   f'(t)\to s F(s)-f(0),\ \ f(t-a)\to e^{-a s}F(s),\ \ e^{-a t}f(t)\to F(s+a)
   ```

3. To go back, divide the fraction in simple ones, one for each root of the lower part. Each of them is in the table.

   ```math
   \frac{1}{s+a}\to e^{-a t},\ \ \frac{w}{s^{2}+w^{2}}\to \sin (w t)
   ```

4. Without a formula, the way back is an integral in the complex plane. The contour of Talbot goes around the poles, where the exponential is very small, so a few tens of points are enough.

   ```math
   f(t)=\frac{1}{2\pi j}\int _{c-j\infty }^{c+j\infty }F(s)e^{s t}ds
   ```

**What it cannot do.** The integral only exists when s is large enough. The inverse with numbers has about 7 good digits, and fewer near a jump.

**History.** Euler looked at integrals like this one in 1744, and Laplace used them in 1782 and later for probabilities. Oliver Heaviside solved circuits around 1880 with rules of his own, and T. J. Bromwich and others gave them a proof with this integral. The book of Gustav Doetsch of 1937 gave it the form of today. The contour is of A. Talbot, 1979.

- Source: M. A. B. Deakin, "The development of the Laplace transform, 1737-1937. I. Euler to Spitzer", Archive for History of Exact Sciences 25, 1981 [Link](https://doi.org/10.1007/BF01395660)
- Source: J. A. C. Weideman and L. N. Trefethen, "Parabolic and hyperbolic contours for computing the Bromwich integral", Mathematics of Computation 76, 2007 [Link](https://www.ams.org/mcom/2007-76-259/S0025-5718-07-01945-X/)
- Code: [`src/algebra/transforms.cpp`](../src/algebra/transforms.cpp)

### Transform of Fourier

A signal that does not repeat is like one whose period is infinite. Its waves are so close that they are a continuous curve, the spectrum.

**Where it is used.** fourier(...), invfourier(...), the spectrum of a signal that does not repeat.

1. Multiply by the wave of each frequency, and integrate.

   ```math
   F(w)=\int _{-\infty }^{\infty }f(t)e^{-j w t}dt
   ```

2. The way back is almost the same integral.

   ```math
   f(t)=\frac{1}{2\pi }\int _{-\infty }^{\infty }F(w)e^{j w t}dw
   ```

3. The table and the rules: a delay only turns the angle, a derivative multiplies by j w, and a product by a wave moves the spectrum.

   ```math
   f(t-a)\to e^{-j w a}F(w),\ \ f'(t)\to j w F(w),\ \ f(t)e^{j b t}\to F(w-b)
   ```

4. A constant or a wave has all its energy at one frequency, so the answer is an impulse, the delta of Dirac.

   ```math
   \cos (b t)\to \pi (\delta (w-b)+\delta (w+b))
   ```

**What it cannot do.** What is short in time is wide in frequency, and nothing can be narrow in both.

**History.** Fourier wrote this integral at the end of his work of 1811 for bodies without an end. Paul Dirac introduced his delta around 1927 for quantum mechanics, and Laurent Schwartz made it a part of mathematics in the 1940s with the theory of distributions.

- Source: MacTutor, "Jean Baptiste Joseph Fourier" [Link](https://mathshistory.st-andrews.ac.uk/Biographies/Fourier/)
- Code: [`src/algebra/transforms.cpp`](../src/algebra/transforms.cpp)

### Residues

In the complex plane, the integral around a closed path is 0 when the function has no problems inside. Each pole adds the same always, whatever the path is, and that number is its residue.

**Where it is used.** residue(...), contour(...), and the inverse transforms.

1. The residue is the coefficient of 1/(z - a) in the series of the function at the pole.

   ```math
   f(z)=...+\frac{c_{-1}}{z-a}+c_{0}+c_{1}(z-a)+...
   ```

2. For a simple pole it is a limit, and for one of order m it needs derivatives.

   ```math
   R=\frac{1}{(m-1)!}\lim _{z\to a}\frac{d^{m-1}}{dz^{m-1}}((z-a)^{m}f(z))
   ```

3. The integral is the sum of the residues inside.

   ```math
   \oint _{C}f(z)dz=2\pi j\sum _{k=1}^{n}R_{k}
   ```

4. Without a formula, the program adds the function at equally spaced points of a circle, which here is as good as the best rule.

**What it cannot do.** With infinitely many poles that go to the point, as in e^(1/z), the limit does not exist, but the coefficient does.

**History.** Augustin-Louis Cauchy wrote his theorem in 1825 and gave the residues their name in 1826. He completed the theory in Turin between 1831 and 1833, while he was in exile.

- Source: F. Smithies, "Cauchy and the Creation of Complex Function Theory", Cambridge University Press, 1997 [Link](https://doi.org/10.1017/CBO9780511551697)
- Source: L. N. Trefethen and J. A. C. Weideman, "The exponentially convergent trapezoidal rule", SIAM Review 56, 2014 [Link](https://people.maths.ox.ac.uk/trefethen/sirev56-3_385.pdf)
- Code: [`src/algebra/transforms.cpp`](../src/algebra/transforms.cpp), [`src/language/evaluator.cpp`](../src/language/evaluator.cpp)

## Equations that change

### Linear differential equations

The derivative of e^(r t) is the same function, r times larger. So in a linear equation with constant numbers it leaves only a polynomial of r, and its roots say how the system moves when it is alone.

**Where it is used.** dsolve(...), circuits, springs, and any system with constant numbers.

1. Try the exponential in the equation without its right side.

   ```math
   a y''+b y'+c y=0,\ \ y=e^{r t}\ \ \to \ \ a r^{2}+b r+c=0
   ```

2. Two real roots are two exponentials. A double one needs also t e^(r t). Two complex ones, a + j w and a - j w, are a wave that grows or dies.

   ```math
   y_{h}=e^{a t}(C_{1}\cos (w t)+C_{2}\sin (w t))
   ```

3. For the right side, try a function of the same family with unknown coefficients: a polynomial for a polynomial, waves for a wave. If it is already an answer without the right side, multiply it by t. That is resonance.
4. Other right sides use the variation of the constants, and the ones with switches the transform of Laplace.
5. The answer is the sum of both, and the first values give the constants.

   ```math
   y=y_{h}+y_{p},\ \ y(0),\ y'(0)
   ```

**What it cannot do.** With numbers that change with t there is a formula only in some cases, such as the equations of Euler, Bernoulli and Bessel. For the rest, write the equation in the graph and it is followed with numbers.

**History.** Leonhard Euler told Johann Bernoulli in a letter of 1739 how to solve these equations with exponentials, and published it in 1743. Lagrange found the variation of the constants later in that century, for the movement of the planets.

- Source: MacTutor, "Leonhard Euler" [Link](https://mathshistory.st-andrews.ac.uk/Biographies/Euler/)
- Code: [`src/algebra/ode.cpp`](../src/algebra/ode.cpp)

### Runge-Kutta, of Dormand and Prince

The slope says where the solution goes now. If the step uses only that slope, it goes out through the tangent. So the slope is measured at some places inside of the step, and all of them are averaged so that their errors cancel.

**Where it is used.** Equations in time without a formula, such as a'' = -sin(a), and the ones in space with waves.

1. Write the system with first derivatives only. The speed is one more unknown.

   ```math
   y'=f(t,y)
   ```

2. Calculate the slopes one after the other, each one at a place that uses the ones before.

   ```math
   k_{1}=f(t,y),\ \ k_{2}=f\left(t+\frac{h}{5},\ y+\frac{h}{5}k_{1}\right),...
   ```

3. Join them with their weights. The error of each step is of the order of h^6, and the one of all of them of h^5.

   ```math
   y_{n+1}=y_{n}+h\left(\frac{35}{384}k_{1}+\frac{500}{1113}k_{3}+\frac{125}{192}k_{4}-\frac{2187}{6784}k_{5}+\frac{11}{84}k_{6}\right)
   ```

4. The same slopes with other weights give a result of order 4. The difference between both is the error, and it chooses the next step.

   ```math
   h\to 0.9 h\left(\frac{tolerance}{error}\right)^{\frac{1}{5}}
   ```

5. The last slope is the first one of the next step, so it is not calculated twice.

**What it cannot do.** When something decays much faster than the rest, the steps have to be very short, or the result explodes. The studies of heat use another method for that reason.

**History.** Carl Runge had the idea in 1895, Karl Heun improved it in 1900, and Wilhelm Kutta found in 1901 the method of order 4 that is in all the books. John Butcher gave it an algebra in 1963. John Dormand and Peter Prince published in 1980 the pair of orders 5 and 4 that is used here, which is also the one of ode45 in MATLAB.

- Source: J. C. Butcher, "A history of Runge-Kutta methods", Applied Numerical Mathematics 20, 1996 [Link](https://tlakoba.w3.uvm.edu/math337/paper_1996_Butcher_RKhistory.pdf)
- Source: J. R. Dormand and P. J. Prince, "A family of embedded Runge-Kutta formulae", Journal of Computational and Applied Mathematics 6, 19-26, 1980 [Link](https://doi.org/10.1016/0771-050X(80)90013-3)
- Code: [`src/physics/equations/simulation.cpp`](../src/physics/equations/simulation.cpp)

### Finite differences

A computer does not know a function at all its points. It keeps its values on a grid, and there a derivative is a difference between neighbours.

**Where it is used.** Equations with u_x, u_xx, u_t: heat, waves, reactions, in one, two and three dimensions.

1. Put points every h, and change the derivatives for differences of the points at both sides.

   ```math
   u_{x}\approx \frac{u_{i+1}-u_{i-1}}{2h},\ \ u_{x x}\approx \frac{u_{i+1}-2u_{i}+u_{i-1}}{h^{2}}
   ```

2. The equation is now a large system of ordinary ones, one for each point, and it is followed in time.

   ```math
   \frac{d u_{i}}{dt}=D\frac{u_{i+1}-2u_{i}+u_{i-1}}{h^{2}}
   ```

3. At the ends, the condition gives the value or the slope that is missing.
4. The step in time has a limit, because nothing can go more than one point in each step.

   ```math
   \frac{c k}{h}\le 1,\ \ \frac{D k}{h^{2}}\le \frac{1}{2}
   ```

5. With only first derivatives, a small fourth difference removes a saw between next points that is not real.

**What it cannot do.** The error goes with h^2: half of the distance has 4 times less error, and in 3D needs 8 times more points.

**History.** Richard Courant, Kurt Friedrichs and Hans Lewy explained in 1928 when the differences go to the true answer, and the limit of the step has their names. John von Neumann studied how the errors grow in Los Alamos during the war. The fourth difference is of H.-O. Kreiss and J. Oliger, 1973.

- Source: Wikipedia, "Courant-Friedrichs-Lewy condition" [Link](https://en.wikipedia.org/wiki/Courant%E2%80%93Friedrichs%E2%80%93Lewy_condition)
- Source: Wikipedia, "Von Neumann stability analysis" [Link](https://en.wikipedia.org/wiki/Von_Neumann_stability_analysis)
- Code: [`src/physics/equations/simulation.cpp`](../src/physics/equations/simulation.cpp)

### Runge-Kutta-Chebyshev

In heat, what limits the step is not the error but the stability: the smallest details explode if the step is too long. So more slopes are used in each step, not to have fewer errors but to keep it stable. With s slopes the step can be about s^2 times longer.

**Where it is used.** Heat and diffusion in space, that would need too many steps.

1. Measure how fast the fastest detail decays, the radius of the matrix.

   ```math
   \rho \approx \frac{4D}{h^{2}}
   ```

2. Choose how many slopes a step needs.

   ```math
   k\le \frac{0.65 s^{2}}{\rho }
   ```

3. Each part comes from the last two, with the recurrence of the polynomials of Chebyshev, which are the ones that stay between -1 and 1 during the longest interval.

   ```math
   T_{s}(x)=2x T_{s-1}(x)-T_{s-2}(x)
   ```

**What it cannot do.** It is only for problems that decay without waves. Its order is 2.

**History.** P. J. van der Houwen and B. P. Sommeijer found the stable recurrence in Amsterdam in 1980. Sommeijer, L. F. Shampine and J. G. Verwer published in 1998 the program RKC, that also chooses its step.

- Source: B. P. Sommeijer, L. F. Shampine and J. G. Verwer, "RKC: an explicit solver for parabolic PDEs", Journal of Computational and Applied Mathematics 88, 315-326, 1998 [Link](https://doi.org/10.1016/S0377-0427(97)00219-7)
- Code: [`src/physics/equations/simulation.cpp`](../src/physics/equations/simulation.cpp)

### The equations of Euler and Lagrange

Of all the ways to go from one place to another, a system takes the one where the action does not change with a small change of the way. So only one function, the kinetic energy less the potential one, has all the movement, in any coordinates.

**Where it is used.** Mechanics: write L or H, and the program finds the equations.

1. Choose coordinates q, and write both energies with them.

   ```math
   L=T-V
   ```

2. The action is its integral, and its first change must be 0 with both ends fixed.

   ```math
   S=\int _{t_{1}}^{t_{2}}L(q,q',t)dt
   ```

3. An integration by parts leaves one equation for each coordinate.

   ```math
   \frac{d}{dt}\frac{\partial L}{\partial q'}-\frac{\partial L}{\partial q}=Q
   ```

4. A restriction adds a force with an unknown size, the multiplier.

   ```math
   g(q)=0\ \ \to \ \ +\lambda \frac{\partial g}{\partial q}
   ```

5. If a coordinate is not in L, its momentum is always the same. If the time is not in L, the energy is.

**What it cannot do.** Friction is not in L, and it is added at the right side.

**History.** Euler found the equation in 1744 with a geometric reasoning. Lagrange, who was 19, wrote to him in 1755 with a better way, and his Mecanique analytique of 1788 has mechanics without a single drawing. W. R. Hamilton gave his form in 1834. Emmy Noether proved in 1915 that each symmetry has something that is conserved, and published it in 1918.

- Source: MacTutor, "Joseph-Louis Lagrange" [Link](https://mathshistory.st-andrews.ac.uk/Biographies/Lagrange/)
- Code: [`src/physics/equations/mechanics.cpp`](../src/physics/equations/mechanics.cpp)

### Variational integrator

A general method makes a small error of energy in each step, and after a long time the planet falls or escapes. Here the action itself is written with steps, and the movement that makes it stationary is exact for that action. So what a symmetry keeps is also kept by the computer.

**Where it is used.** The movement of the studies of mechanics.

1. The action of a step uses the place and the speed at its middle.

   ```math
   L_{d}(q_{0},q_{1})=h L\left(\frac{q_{0}+q_{1}}{2},\frac{q_{1}-q_{0}}{h}\right)
   ```

2. The sum of all of them does not change with a small change of each place.

   ```math
   \frac{\partial L_{d}(q_{0},q_{1})}{\partial q_{1}}+\frac{\partial L_{d}(q_{1},q_{2})}{\partial q_{1}}=0
   ```

3. That equation gives the next place, with Newton-Raphson.
4. Nine of these steps with special lengths, some of them backwards, cancel their errors until the order 6.

**What it cannot do.** The energy is not exact in each moment: it goes up and down a little, but it does not drift away.

**History.** Physicists that followed molecules and stars used methods of this family since the 1960s, before their theory. Jerrold Marsden and Matthew West joined everything in a long article of 2001. The lengths of the nine steps are of William Kahan and Ren-Cang Li.

- Source: J. E. Marsden and M. West, "Discrete mechanics and variational integrators", Acta Numerica 10, 357-514, 2001 [Link](https://doi.org/10.1017/S096249290100006X)
- Source: W. Kahan and R.-C. Li, "Composition constants for raising the orders of unconventional schemes for ordinary differential equations", Mathematics of Computation 66, 1997 [Link](https://netlib.org/ode/composition.txt)
- Code: [`src/physics/equations/mechanics.cpp`](../src/physics/equations/mechanics.cpp)

## Numbers, data and drawing

### Least squares and Levenberg-Marquardt

No curve goes through all the points of an experiment. The best one is the one with the smallest sum of the squares of what is missing at each point.

**Where it is used.** fit(...), a formula through a table of data.

1. Write how far the formula is from each point, and add the squares.

   ```math
   S=\sum _{i=1}^{n}(y_{i}-f(x_{i}))^{2}
   ```

2. For a line, the slopes of S with a and with b are 0. That is a linear system, the normal equations.

   ```math
   \begin{bmatrix}\sum x_{i}^{2}&\sum x_{i}\\\sum x_{i}&n\end{bmatrix}\cdot \begin{bmatrix}a\\b\end{bmatrix}=\begin{bmatrix}\sum x_{i}y_{i}\\\sum y_{i}\end{bmatrix}
   ```

3. A letter that is inside of a function, as b in e^(-b x), has no such system. From a guess, the formula is changed for its tangent, and the linear problem is solved again and again (Gauss-Newton).

   ```math
   (J^{T}J+\lambda D)\cdot d=J^{T}r
   ```

4. The number lambda is of Levenberg and Marquardt. When a step makes things worse it grows, and the step is shorter and goes straight down. When it goes well it decreases, and it is as fast as Newton.
5. The letters that only multiply are solved exactly each time (Golub and Pereyra), so there are fewer to look for.
6. The quality is how much of the variation of the data is explained.

   ```math
   R^{2}=1-\frac{S}{\sum (y_{i}-m)^{2}}
   ```

**What it cannot do.** One wrong point pulls a lot, because its distance is squared. A formula with many letters goes through everything and says nothing.

**History.** Adrien-Marie Legendre published the least squares in 1805 for the orbits of comets. Gauss published them in 1809 and said that he used them since 1795, and they argued about it. Kenneth Levenberg found the damped steps in 1944, and Donald Marquardt found them again in 1963.

- Source: S. M. Stigler, "Gauss and the invention of least squares", Annals of Statistics 9, 465-474, 1981 [Link](https://doi.org/10.1214/aos/1176345451)
- Source: D. W. Marquardt, "An algorithm for least-squares estimation of nonlinear parameters", SIAM Journal on Applied Mathematics 11, 431-441, 1963 [Link](https://doi.org/10.1137/0111030)
- Source: D. P. O'Leary and B. W. Rust, "Variable projection for nonlinear least squares problems", 2013 [Link](https://www.cs.umd.edu/users/oleary/software/varpro.pdf)
- Code: [`src/numeric/fit.cpp`](../src/numeric/fit.cpp)

### Many digits

A processor keeps about 16 digits. For more, a number is a list of pieces, as a person does with paper: each piece has 32 bits, and the carry goes to the next one.

**Where it is used.** digits(x, n), and the check of a formula against another one.

1. Use a method that wins many digits in each step. The number pi comes from two arctangents of small numbers.

   ```math
   \pi =16\arctan \left(\frac{1}{5}\right)-4\arctan \left(\frac{1}{239}\right)
   ```

2. Each arctangent is a series whose terms decrease quickly.

   ```math
   \arctan (x)=x-\frac{x^{3}}{3}+\frac{x^{5}}{5}-...
   ```

3. Roots and divisions use Newton, that doubles the digits in each step.

   ```math
   r\to \frac{1}{2}\left(r+\frac{a}{r}\right)
   ```

4. Everything is calculated twice, the second time with more digits. Only what is equal in both is shown.

**What it cannot do.** Two numbers that are equal cannot be proved equal in this way: it only says that they agree in all the digits.

**History.** John Machin used the formula of the two arctangents at the beginning of the 18th century. With formulas like that one the first computers found thousands of digits. In the 1970s Richard Brent and Eugene Salamin, each one alone, used the arithmetic-geometric mean of Gauss, that doubles the digits of pi in each step.

- Source: R. P. Brent, "The Borwein brothers, pi and the AGM", 2018 [Link](https://arxiv.org/abs/1802.07558)
- Code: [`src/numeric/digits.cpp`](../src/numeric/digits.cpp)

### Elliptic integrals

These integrals have no formula with simpler functions. But they do not change when their numbers are changed in a certain way, and after a few changes all the numbers are almost equal. Then the integral is trivial.

**Where it is used.** The length of an ellipse, the period of a pendulum, the field of a loop: ellipK, ellipE, ellipF, ellipPi.

1. The complete one of the first kind is a mean of 1 and the other number.

   ```math
   K(k)=\frac{\pi }{2 M(1,\sqrt{1-k^{2}})}
   ```

2. That mean, M, comes from repeating the arithmetic and the geometric mean of both. The good digits double each time.

   ```math
   a\to \frac{a+b}{2},\ \ b\to \sqrt{a b}
   ```

3. The other ones are written with the symmetric integral of Carlson.

   ```math
   R(x,y,z)=\frac{1}{2}\int _{0}^{\infty }\frac{dt}{\sqrt{(t+x)(t+y)(t+z)}}
   ```

4. It is the same with these new numbers, that are 4 times closer to each other. Then a short series ends it.

   ```math
   x\to \frac{x+\lambda }{4},\ \ \lambda =\sqrt{x y}+\sqrt{y z}+\sqrt{z x}
   ```

**What it cannot do.** Only real numbers.

**History.** They appeared with the length of the ellipse. Gauss studied the arithmetic-geometric mean since he was very young, and in 1799 he saw that it was related with these integrals and with pi. Lagrange had also found it in the 1780s. Bille Carlson published the method of duplication in 1979 and extended it to complex numbers in 1995.

- Source: B. C. Carlson, "Numerical computation of real or complex elliptic integrals", Numerical Algorithms 10, 13-26, 1995 [Link](https://arxiv.org/abs/math/9409227)
- Source: Digital Library of Mathematical Functions, 19.36 [Link](https://dlmf.nist.gov/19.36)
- Code: [`src/language/builtins.cpp`](../src/language/builtins.cpp)

### Units and dimensions

Each quantity is a number and some powers of the seven base units. The powers follow simple rules, so a formula that mixes different things is discovered before it is calculated.

**Where it is used.** Formulas with "mm, "V, "kg, and the error when metres are added to volts.

1. Change each unit for its size in the SI and its powers.

   ```math
   1mm=0.001m,\ \ 1V=1\frac{kg\cdot m^{2}}{A\cdot s^{3}}
   ```

2. In a product the powers are added, in a power they are multiplied, and in a sum both sides must have the same ones.
3. The result is written with a unit that is known, such as V, and with a prefix so its number is from 1 to 1000.

**What it cannot do.** It does not know that a torque and an energy are different things, because both are N m.

**History.** Joseph Fourier wrote in 1822 that all the terms of an equation must have the same dimensions. Lord Rayleigh used it to find laws, and Edgar Buckingham gave in 1914 the general theorem, that others had also found before in France and Russia.

- Source: Wikipedia, "Buckingham pi theorem" [Link](https://en.wikipedia.org/wiki/Buckingham_pi_theorem)
- Code: [`src/language/units.cpp`](../src/language/units.cpp)

### Graphs of equations with intervals

A few samples of a function can miss a thin curve. An interval cannot: it gives limits for all the values of the function in a square. If 0 is not between them, there is nothing of the curve in that square.

**Where it is used.** Curves and surfaces such as x^2 + y^2 = 9 or sin(x y) = z, and the volume of a solid.

1. Each operation has a rule for intervals.

   ```math
   [a,b]+[c,d]=[a+c,b+d],\ \ [a,b]^{2}=[0,max(a^{2},b^{2})]
   ```

2. Calculate the equation, as F = 0, for the whole screen as one square. If 0 can be there, divide it in 4, and each one again.
3. In the squares that remain, the graphics card calculates F at each pixel and its neighbours, and draws where the sign changes.
4. In space the cubes are divided in 8. The ray of each pixel jumps over the empty ones, and the place where it finds the surface is found with false position (Illinois).

**What it cannot do.** When a letter appears many times the intervals are too wide, and more squares than needed remain. It is slower, but nothing is lost.

**History.** Ramon Moore made interval arithmetic a tool of computers, with his book of 1966. Jeff Tupper used it for graphs in his thesis of 1996 in Toronto and in an article of 2001. Matthew Keeter took it to the graphics cards in 2020.

- Source: J. Tupper, "Reliable two-dimensional graphing methods for mathematical formulae with two free variables", SIGGRAPH 2001 [Link](https://history.siggraph.org/?p=116900)
- Source: M. Keeter, "Massively parallel rendering of complex closed-form implicit surfaces", 2020 [Link](https://www.mattkeeter.com/research/mpr/keeter_mpr20.pdf)
- Code: [`src/drawing/regions.cpp`](../src/drawing/regions.cpp), [`src/numeric/region3d.cpp`](../src/numeric/region3d.cpp), res/shaders/Implicit.shader

### Lines of a field

A line that at each place goes in the direction of the field. The difficult part is not to follow it but to choose where the lines start, so that they are at similar distances.

**Where it is used.** The lines of the magnetic field, of the air and of the simulations.

1. From a seed, follow the direction of the field in both senses, with the steps of Runge-Kutta.

   ```math
   \frac{dr}{ds}=\frac{B(r)}{|B(r)|}
   ```

2. Stop it when it closes, when it leaves the drawing, or when it is too near of another line.
3. Take new seeds at a certain distance of the lines that are already there, until there is no place for more.

**What it cannot do.** The number of lines that cross a place does not say how strong the field is, as in some books. The color does.

**History.** Bruno Jobard and Wilfrid Lefer published in 1997 how to choose the seeds.

- Source: B. Jobard and W. Lefer, "Creating evenly-spaced streamlines of arbitrary density", 1997 [Link](https://doi.org/10.1007/978-3-7091-6876-9_5)
- Code: [`src/physics/fields/magnetic.cpp`](../src/physics/fields/magnetic.cpp)

## Magnetism, waves and motors

### The law of Biot and Savart

Each small piece of a wire makes a field around it, that decreases with the square of the distance. The field of a coil is the sum of all its pieces.

**Where it is used.** The study Wires: the field of a coil, a loop or any curve with current.

1. Of one piece, with the vector r from it to the place.

   ```math
   dB=\frac{\mu _{0}I}{4\pi }\frac{dl\times r}{|r|^{3}}
   ```

2. The curve is changed for straight segments. The field of a whole segment has an exact formula, where R1 and R2 are the distances to its ends and L its length.

   ```math
   B=\frac{\mu _{0}I}{4\pi }\cdot \frac{2L(R_{1}+R_{2})}{R_{1}R_{2}((R_{1}+R_{2})^{2}-L^{2})}(e\times R_{1})
   ```

3. The ends of the segments are moved a little outside of the curve, so the error decreases with the fourth power of their length.
4. Inside of the wire the current is spread, and the field goes to 0 at its center.

**What it cannot do.** It is only for wires in the air. With iron the field changes the material, and finite elements are needed.

**History.** Hans Christian Orsted published on 21 July 1820 that a current moves a compass. On 30 October, Jean-Baptiste Biot and Felix Savart presented in Paris how the force changes with the distance, and Laplace found the law of each small piece. The formula of the segment without subtractions that lose digits is of J. D. Hanson and S. P. Hirshman, 2002.

- Source: J. D. Hanson and S. P. Hirshman, "Compact expressions for the Biot-Savart fields of a filamentary segment", Physics of Plasmas 9, 2002 [Link](https://doi.org/10.1063/1.1507589)
- Source: N. McGreivy and others, "Computation of the Biot-Savart line integral with higher-order convergence using straight segments", 2021 [Link](https://arxiv.org/abs/2105.12522)
- Code: [`src/physics/fields/magnetic.cpp`](../src/physics/fields/magnetic.cpp), [`src/physics/fields/magnetic_kernel.cpp`](../src/physics/fields/magnetic_kernel.cpp)

### Finite elements

The equation is difficult because it must be true at every point. So the space is divided in small triangles, and in each one the solution is a simple polynomial. What is asked is only that the energy of all the triangles together is the least one.

**Where it is used.** The pieces of the plane and the parts in 3D: magnets, iron, heat, electric fields and solids that bend.

1. The equation, for example of the magnetic potential A with a current J.

   ```math
   -\nabla \cdot \left(\frac{1}{\mu }\nabla A\right)=J
   ```

2. Multiply it by a test function v and integrate. Now only first derivatives are needed.

   ```math
   \iint \frac{1}{\mu }\nabla A\cdot \nabla v dA=\iint J v dA
   ```

3. Write A with one function for each point, that is 1 there and 0 at the others.

   ```math
   A=\sum _{i=1}^{n}a_{i}N_{i}(x,y)
   ```

4. Each triangle adds a small matrix to a large one, that is almost all zeros.

   ```math
   K_{i j}=\iint \frac{1}{\mu }\nabla N_{i}\cdot \nabla N_{j}dA,\ \ K a=f
   ```

5. Solve the system. With iron that saturates, mu depends on the answer, and it is repeated with Newton-Raphson.
6. Where the field jumps too much between two triangles the error is large, and those are divided. Then all is solved again.

**What it cannot do.** The error is largest at sharp corners, where the field is infinite. The outside has no end: at the last circle the field is joined with a sum of the ones that vanish far away.

**History.** Alexander Hrennikoff in 1941 and Richard Courant in 1943 had the idea before there were computers for it. Engineers of planes made it a practical method: M. J. Turner, R. W. Clough, H. C. Martin and L. J. Topp in 1956. Clough gave it its name in 1960, and Olgierd Zienkiewicz took it to every other field.

- Source: W. K. Liu, S. Li and H. S. Park, "Eighty years of the finite element method: birth, evolution, and future", 2021 [Link](https://arxiv.org/abs/2107.04960)
- Code: [`src/physics/fem/fem.cpp`](../src/physics/fem/fem.cpp), [`src/physics/solid/solid.cpp`](../src/physics/solid/solid.cpp)

### Meshes of triangles

Of all the ways to join some points with triangles, one has the fattest triangles. And if a triangle is still thin, a new point in the right place repairs it.

**Where it is used.** The triangles of all the studies in the plane.

1. Find the borders of the pieces in a grid. Each square that has a border receives one point, at the corner that the border makes there. That is dual contouring.
2. Join the points with the triangles of Delaunay: no point is inside of the circle of any triangle.

   ```math
   \det \begin{bmatrix}a_{x}&a_{y}&a_{x}^{2}+a_{y}^{2}&1\\b_{x}&b_{y}&b_{x}^{2}+b_{y}^{2}&1\\c_{x}&c_{y}&c_{x}^{2}+c_{y}^{2}&1\\d_{x}&d_{y}&d_{x}^{2}+d_{y}^{2}&1\end{bmatrix}\le 0
   ```

3. A triangle with a small angle receives a point at the center of its circle. A side of a border that would be too near is divided in two first.
4. Where the solution needs more detail, the triangles are asked to be smaller.

**What it cannot do.** Two borders with a very small angle between them always have thin triangles there.

**History.** Boris Delaunay defined these triangles in 1934, from the regions that Georgy Voronoi had studied in 1908. Adrian Bowyer and David Watson published in 1981, in the same number of a journal, how to add one point. Jim Ruppert found how to repair the thin ones, published in 1995, and L. Paul Chew had a similar way. Dual contouring is of Tao Ju and others, 2002.

- Source: J. Ruppert, "A Delaunay refinement algorithm for quality 2-dimensional mesh generation", Journal of Algorithms 18, 1995 [Link](https://doi.org/10.1006/jagm.1995.1021)
- Source: T. Ju and others, "Dual contouring of Hermite data", SIGGRAPH 2002 [Link](https://www.cs.wustl.edu/~taoju/research/dualContour.pdf)
- Code: [`src/physics/fem/mesh.cpp`](../src/physics/fem/mesh.cpp)

### Large systems: conjugate gradients

Solving K x = f is the same as finding the lowest place of a bowl. Going always straight down zigzags. If each new direction does not spoil what the last ones did, the bottom is found much sooner.

**Where it is used.** The parts in 3D, with hundreds of thousands of unknowns.

1. The bowl, whose slope is what is missing in the equation.

   ```math
   \phi (x)=\frac{1}{2}x\cdot K x-f\cdot x,\ \ r=f-K x
   ```

2. Walk along the direction p until the lowest place.

   ```math
   a=\frac{r\cdot r}{p\cdot K p},\ \ x\to x+a p,\ \ r\to r-a K p
   ```

3. The next direction is the new slope and a part of the last one, so both are independent for K.

   ```math
   p\to r+\frac{r_{1}\cdot r_{1}}{r_{0}\cdot r_{0}}p
   ```

4. A simple matrix that is similar to K, its incomplete factors, makes the bowl rounder, and it needs many times fewer steps.
5. The small systems of the plane are solved in only one time, with the factors of the matrix and an order that keeps the most zeros.

**What it cannot do.** K has to be symmetric, with a bowl that has a bottom. For the air it is not, and BiCGSTAB is used.

**History.** Magnus Hestenes and Eduard Stiefel found it at the same time and published it together in 1952, and Cornelius Lanczos had almost the same. It was forgotten because it was seen as an exact method that lost digits. J. K. Reid showed in 1971 that with large matrices it is excellent if it is stopped early. BiCGSTAB is of H. A. van der Vorst, 1992.

- Source: M. R. Hestenes and E. Stiefel, "Methods of conjugate gradients for solving linear systems", Journal of Research of the NBS 49, 409-436, 1952 [Link](https://doi.org/10.6028/jres.049.044)
- Code: [`src/physics/solid/solid_currents.cpp`](../src/physics/solid/solid_currents.cpp), [`src/physics/air/flow.cpp`](../src/physics/air/flow.cpp)

### Implicit steps in time

Some parts change in microseconds and others in minutes. If the step uses the slope at its start, it must be as short as the fastest part. If it uses the slope at its end, it is always stable, but the end is not known and each step is a system of equations.

**Where it is used.** Iron, currents and heat that change with time: switches, transformers, a core that warms up.

1. The slope at the end of the step comes from the last three values, with the parabola through them.

   ```math
   \frac{dA}{dt}\approx \frac{3A_{n}-4A_{n-1}+A_{n-2}}{2h}
   ```

2. Put it in the equations of the finite elements.

   ```math
   \left(K+\frac{3}{2h}M\right)A_{n}=f+M\frac{4A_{n-1}-A_{n-2}}{2h}
   ```

3. The first step has only two values, and it uses the line.

   ```math
   \frac{dA}{dt}\approx \frac{A_{1}-A_{0}}{h}
   ```

4. The circuit of each coil is one more equation: its voltage is the one of the resistance and the change of its flux.

   ```math
   v=R i+\frac{d\phi }{dt}
   ```

**What it cannot do.** A wave with only a few steps in each turn becomes smaller than the real one.

**History.** C. F. Curtiss and J. O. Hirschfelder used these formulas in 1952 for chemical reactions, and gave the name stiff to these problems. C. William Gear made general programs with them around 1970, and simulators of circuits such as SPICE took them.

- Source: C. F. Curtiss and J. O. Hirschfelder, "Integration of stiff equations", PNAS 38, 235-243, 1952 [Link](https://pmc.ncbi.nlm.nih.gov/articles/PMC1063538)
- Code: [`src/physics/fem/fem_time.cpp`](../src/physics/fem/fem_time.cpp), [`src/physics/solid/solid_time.cpp`](../src/physics/solid/solid_time.cpp)

### The stepper motor, from its coenergy

Two teeth and the air between them can be calculated once, with finite elements. The motor is then a circuit where the flux is the current: the teeth, the poles and the magnet are its branches. All that matters comes from one function, its energy.

**Where it is used.** The study Motor: torque, inductance, steps, and the movement with its drive.

1. Each branch has a flux that depends on its magnetic potential, as a resistance that saturates.

   ```math
   \phi =P(\theta ,F)\cdot F,\ \ \sum \phi =0
   ```

2. The coenergy of all the branches, for the angle of the rotor and both currents.

   ```math
   W(\theta ,i_{a},i_{b})=\sum \int _{0}^{F}\phi dF
   ```

3. The torque is its slope with the angle, and the flux of a coil the one with its current.

   ```math
   T=\frac{\partial W}{\partial \theta },\ \ \lambda _{a}=\frac{\partial W}{\partial i_{a}}
   ```

4. The drive gives a voltage, the current follows it with its delay, and the torque moves the rotor.

   ```math
   v=R i+\frac{d\lambda }{dt},\ \ J \theta ''=T-T_{load}
   ```

5. The turns of the coils and the magnet are not in the sheet of a maker. They are found so that the inductance and the holding torque are the written ones.

**What it cannot do.** The inside of the motor is a typical one, not the one of a certain maker. The ends of the coils and the losses in the iron are estimates.

**History.** The idea of a circuit for the magnetism was found several times between 1855 and 1886, when John and Edward Hopkinson used it to design dynamos. K. M. Feiertag, of General Electric, patented in 1952 the motor with a magnet and teeth, that turned slowly with the electric network. Snowden and Madsen, of Superior Electric, used it in 1961 to move step by step.

- Source: Machine Design, "Precision motion evolution: early history of precision motors, 1960s to 1980s" [Link](https://www.machinedesign.com/motors-drives/article/21833273/precision-motion-evolution-early-history-of-precision-motors-1960s-to-1980s)
- Source: Nidec, "History of the motor" [Link](https://www.nidec.com/en/technology/motor/history/)
- Code: [`src/physics/motor/motor.cpp`](../src/physics/motor/motor.cpp), [`src/physics/motor/tooth.cpp`](../src/physics/motor/tooth.cpp)

### Losses of a core: Steinmetz

Turning the magnets inside of the iron costs energy in each cycle. Nobody has a simple theory for it, but the measures follow a power of the frequency and a power of the largest field.

**Where it is used.** The design of a transformer or an inductor, and its iron with a square voltage.

1. The makers give three numbers for a sine.

   ```math
   P=k f^{a}B^{b}
   ```

2. A converter does not make a sine but a triangle. What matters is how fast the field changes in each moment.

   ```math
   P=\frac{1}{T}\int _{0}^{T}k_{i}\left|\frac{dB}{dt}\right|^{a}(\Delta B)^{b-a}dt
   ```

3. The number k_i makes both the same for a sine.

   ```math
   k_{i}=\frac{k}{(2\pi )^{a-1}\int _{0}^{2\pi }|\cos (x)|^{a}2^{b-a}dx}
   ```

**What it cannot do.** The numbers are valid around the frequency and the temperature of the measures. A constant field that is added makes more losses, and it is not counted.

**History.** Charles Proteus Steinmetz found in the 1890s that the losses grow with the power 1.6 of the field, by measuring many irons. The improved formula for any shape was published in 2002 by K. Venkatachalam, C. R. Sullivan, T. Abdallah and H. Tacca.

- Source: K. Venkatachalam and others, "Accurate prediction of ferrite core loss with nonsinusoidal waveforms using only Steinmetz parameters", IEEE COMPEL, 2002 [Link](https://doi.org/10.1109/CIPE.2002.1196712)
- Code: [`src/physics/solid/design.cpp`](../src/physics/solid/design.cpp)

### Currents in the windings: Dowell

An alternating current goes near the surface of the wire, because its own field pushes it there. In a coil it is worse: each layer also has the field of all the layers under it, and that makes currents that only heat.

**Where it is used.** The resistance of the coils at high frequency.

1. How deep the current goes.

   ```math
   \delta =\sqrt{\frac{\rho }{\pi f \mu _{0}}}
   ```

2. The thickness of a layer is measured with that depth.

   ```math
   X=\frac{h}{\delta }
   ```

3. Its resistance has two parts: the one of its own current, and the one of the field of the m layers.

   ```math
   \frac{R_{a c}}{R_{d c}}=X\left(\frac{\sinh (2X)+\sin (2X)}{\cosh (2X)-\cos (2X)}+\frac{2(m^{2}-1)}{3}\cdot \frac{\sinh (X)-\sin (X)}{\cosh (X)+\cos (X)}\right)
   ```

4. Here the second part uses the real field of the 3D solution at each layer, instead of a triangle.

**What it cannot do.** It is exact for sheets. Round wires use a fit of finite elements.

**History.** P. L. Dowell published it in 1966, in Copenhagen, for the first transformers of electronics. The coils of the converters of today are still designed with his curves.

- Source: P. L. Dowell, "Effects of eddy currents in transformer windings", Proceedings of the IEE 113, 1387-1394, 1966 [Link](https://doi.org/10.1049/piee.1966.0236)
- Code: [`src/physics/solid/wire.cpp`](../src/physics/solid/wire.cpp), [`src/physics/solid/design.cpp`](../src/physics/solid/design.cpp)

### The grid of Yee

The equations of Maxwell say that each field changes as the other one turns around it. If both are placed one inside of the other, and calculated by turns, each one always has the other all around.

**Where it is used.** Waves in 3D: an antenna near a body, a cavity, a wave that arrives.

1. E is at the sides of small cubes, and H at the center of their faces.
2. First H, with the turn of E.

   ```math
   H\to H-\frac{\Delta t}{\mu }(\nabla \times E)
   ```

3. Half a step later E, with the turn of H.

   ```math
   E\to E+\frac{\Delta t}{\epsilon }(\nabla \times H)
   ```

4. The step in time cannot be longer than what light needs to cross a cube.

   ```math
   c \Delta t\le \frac{1}{\sqrt{\frac{1}{\Delta x^{2}}+\frac{1}{\Delta y^{2}}+\frac{1}{\Delta z^{2}}}}
   ```

5. At the outside, a layer absorbs what arrives without reflecting it (CPML).
6. When two turns of the wave are equal, the size and the phase at each place are measured.

**What it cannot do.** A curved surface becomes a stair of cubes, and there must be at least about ten cubes in each wave.

**History.** Kane Yee published it in 1966, and it was used little until computers had enough memory. A. Taflove and M. E. Brodwin corrected its limit of the step in 1975, and Taflove gave it in 1980 its usual name, FDTD. The layer is of J. A. Roden and S. D. Gedney, 2000.

- Source: K. S. Yee, "Numerical solution of initial boundary value problems involving Maxwell's equations in isotropic media", IEEE Transactions on Antennas and Propagation 14, 302-307, 1966 [Link](https://doi.org/10.1109/TAP.1966.1138693)
- Code: [`src/physics/fields/yee.cpp`](../src/physics/fields/yee.cpp)

### Method of moments

In a wire of metal the field along it must be 0. The current is unknown, but the field of each small piece is known. So the pieces are asked to cancel the field of the source everywhere in the wire.

**Where it is used.** The study Antenna: currents, impedance and gain of wires.

1. Write the current as a sum of triangles, one for each node.

   ```math
   I(l)=\sum _{n=1}^{N}I_{n}t_{n}(l)
   ```

2. The field of each one on each other one, with the delay of light.

   ```math
   Z_{m n}=\int \int \left(j w \mu t_{m}\cdot t_{n}+\frac{1}{j w \epsilon }t_{m}' t_{n}'\right)\frac{e^{-j k r}}{4\pi r}dl dl
   ```

3. The voltage of the source is in one node. That is a system with all its numbers different from 0.

   ```math
   Z I=V
   ```

4. The impedance is the voltage divided by the current of that node. The gain comes from adding all the pieces far away.

**What it cannot do.** The wires must be thin compared with the wave and with their length. The work grows with the cube of the number of pieces.

**History.** H. C. Pocklington wrote the equation of a wire in 1897, and Erik Hallen another one in 1938. L. V. Kantorovich and others had the general idea, and Roger Harrington made it the usual tool of the engineers of antennas with an article of 1967 and a book of 1968.

- Source: R. F. Harrington, "Matrix methods for field problems", Proceedings of the IEEE 55, 136-149, 1967 [Link](https://doi.org/10.1109/PROC.1967.5433)
- Code: [`src/physics/fields/antenna.cpp`](../src/physics/fields/antenna.cpp)

### Transmission lines

In a long cable the voltage needs time to arrive. What travels is a wave, and where the impedance changes a part of it comes back.

**Where it is used.** The study Line: reflections, impedance, stubs, and pulses in time.

1. Each metre has an inductance and a capacitance. Together they give the speed and the impedance.

   ```math
   v=\frac{1}{\sqrt{L C}},\ \ Z_{0}=\sqrt{\frac{L}{C}}
   ```

2. At the load, the part that comes back.

   ```math
   \Gamma =\frac{Z_{L}-Z_{0}}{Z_{L}+Z_{0}}
   ```

3. With one frequency, the impedance that is seen at a distance l.

   ```math
   Z=Z_{0}\frac{Z_{L}+j Z_{0}\tan (k l)}{Z_{0}+j Z_{L}\tan (k l)}
   ```

4. In time, the line is divided in cells that a wave crosses in exactly one step. The two waves, one in each direction, are moved one cell each time, and they mix only where the impedance changes.
5. The chart of Smith draws the plane of Gamma with the circles of constant resistance and reactance.

**What it cannot do.** The losses are the same for all the frequencies.

**History.** Lord Kelvin studied the cable of the Atlantic in 1855, with only resistance and capacitance. Oliver Heaviside added the inductance from 1876, and found how to have no distortion. The method of the two waves comes from the pipes of water, with O. Schnyder and L. Bergeron, and Hermann Dommel took it to the computers of electric networks in 1969. Tosaku Mizuhashi in 1937, and Amiel Volpert and Phillip Smith in 1939, drew the chart, each one alone.

- Source: H. W. Dommel, "Digital computer solution of electromagnetic transients in single- and multiphase networks", IEEE Transactions on Power Apparatus and Systems 88, 1969 [Link](https://doi.org/10.1109/TPAS.1969.292459)
- Source: Wikipedia, "Smith chart" [Link](https://en.wikipedia.org/wiki/Smith_chart)
- Code: [`src/physics/fields/line.cpp`](../src/physics/fields/line.cpp)

## Air, solids and quantum

### Slow air and its heat

Air cannot be stored: what enters in a small box has to leave it. The pressure is what makes that true. So first the air is moved without knowing the pressure, and then the pressure that repairs the error is found.

**Where it is used.** The study Smoke in its slow form: rooms, fans, a processor with its cooler.

1. Newton for each piece of air: what it carries, the pressure, the friction, and its weight when it is warm.

   ```math
   \rho \left(\frac{\partial u}{\partial t}+u\cdot \nabla u\right)=-\nabla p+\nabla \cdot (\mu \nabla u)-\rho g b(T-T_{0})
   ```

2. Nothing is stored.

   ```math
   \nabla \cdot u=0
   ```

3. Put the pressure at the center of the boxes and the speeds at their faces, so each difference of pressure pushes exactly the speed between both.
4. Solve the speeds with the last pressure. They leave an excess in each box, and it says how the pressure has to change.

   ```math
   \nabla \cdot (d \nabla p')=\nabla \cdot u,\ \ u\to u-d \nabla p'
   ```

5. Repeat with the heat and the turbulence until nothing changes.

**What it cannot do.** The small swirls are not seen by the boxes, and a model adds their mixing as if the air were thicker. That is the largest error, of 10 or 20 % in a room.

**History.** Claude-Louis Navier in 1822 and George Gabriel Stokes in 1845 wrote the equations. F. H. Harlow and J. E. Welch, in Los Alamos, put the pressure and the speeds in different places in 1965. S. V. Patankar and D. B. Spalding published SIMPLE in 1972 in London, and J. P. Van Doormaal and G. D. Raithby the version SIMPLEC, which is used here, in 1984. The idea that the warm air only changes its weight is of A. Oberbeck and J. Boussinesq.

- Source: J. P. Van Doormaal and G. D. Raithby, "Enhancements of the SIMPLE method for predicting incompressible fluid flows", Numerical Heat Transfer 7, 147-163, 1984 [Link](https://doi.org/10.1080/01495728408961817)
- Source: F. H. Harlow and J. E. Welch, "Numerical calculation of time-dependent viscous incompressible flow of fluid with free surface", Physics of Fluids 8, 2182-2189, 1965 [Link](https://doi.org/10.1063/1.1761178)
- Code: [`src/physics/air/flow.cpp`](../src/physics/air/flow.cpp)

### Gas with shock waves

Mass, momentum and energy are never lost: they only go from one box to the next one. So what is calculated is what crosses each face, and what leaves a box is exactly what enters in the other.

**Where it is used.** The study Smoke as a film: smoke, sound, explosions, a wing.

1. Three quantities for each box, and what goes through its faces.

   ```math
   \frac{d U_{i}}{dt}=-\frac{F_{i+1/2}-F_{i-1/2}}{h}
   ```

2. From the mean values of the boxes, find the values at each side of a face. TENO looks at some groups of boxes, and leaves out the ones that have a jump, so it does not invent waves next to a shock.
3. At the face there are two different gases, one against the other. The answer is known: a wave to each side and a contact between them. HLLC uses those three waves with simple speeds.

   ```math
   S_{*}=\frac{p_{R}-p_{L}+\rho _{L}u_{L}(S_{L}-u_{L})-\rho _{R}u_{R}(S_{R}-u_{R})}{\rho _{L}(S_{L}-u_{L})-\rho _{R}(S_{R}-u_{R})}
   ```

4. Advance in time with a method of four parts, where each one is a mean of simple steps. So if a simple step does not invent waves, neither does it.
5. Friction and heat are added at the faces, with central differences.

**What it cannot do.** The step is limited by the speed of sound, so a minute of slow air needs many of them. In slow air the program can use a sound that is slower than the real one.

**History.** S. K. Godunov had the idea in 1959: to solve the exact problem of two gases at each face. A. Harten, P. Lax and B. van Leer made it cheaper in 1983 with two waves, and E. F. Toro, M. Spruce and W. Speares put back the contact in 1994. The rule in time comes from C.-W. Shu and S. Osher, 1988, and TENO is of L. Fu, X. Y. Hu and N. A. Adams, 2016.

- Source: E. F. Toro, M. Spruce and W. Speares, "Restoration of the contact surface in the HLL-Riemann solver", Shock Waves 4, 25-34, 1994 [Link](https://doi.org/10.1007/BF01414629)
- Source: L. Fu, X. Y. Hu and N. A. Adams, "A family of high-order targeted ENO schemes for compressible-fluid simulations", Journal of Computational Physics 305, 333-359, 2016 [Link](https://doi.org/10.1016/j.jcp.2015.10.037)
- Source: S. Gottlieb, C.-W. Shu and E. Tadmor, "Strong stability-preserving high-order time discretization methods", SIAM Review 43, 89-112, 2001 [Link](https://www.cfm.brown.edu/people/sg/SSPsiamreview.pdf)
- Code: [`src/physics/air/gas.cpp`](../src/physics/air/gas.cpp), [`src/physics/air/gas_kernel.cpp`](../src/physics/air/gas_kernel.cpp)

### Heat as light

Every surface gives light, that is not seen when it is not very hot. How much of it arrives to another surface only depends on the geometry, and it can be measured by throwing rays.

**Where it is used.** The surfaces in the studies of heat and air, and the sun.

1. What a black surface gives, with its temperature in kelvin.

   ```math
   q=\sigma T^{4},\ \ \sigma =5.67\cdot 10^{-8}
   ```

2. From each face go many rays, more of them straight up than to the sides, as the light does. The part of them that finds the other face is the view factor.

   ```math
   F_{1 2}\approx \frac{n_{2}}{n}
   ```

3. Both directions must agree, so no heat appears from nothing.

   ```math
   A_{1}F_{1 2}=A_{2}F_{2 1}
   ```

4. A gray face takes a part e of what arrives and gives back the rest. That is a system with one equation for each face.

   ```math
   J_{i}=e \sigma T_{i}^{4}+(1-e)\sum _{j=1}^{n}F_{i j}J_{j}
   ```

**What it cannot do.** The surfaces are the same for all the colors, and the air is transparent.

**History.** Josef Stefan found the fourth power in 1879 from measures, and Ludwig Boltzmann explained it in 1884. J. R. Howell and M. Perlmutter used random rays for the heat in 1964, at the NASA.

- Source: J. R. Howell, "Application of Monte Carlo to heat transfer problems", and the works of NASA [Link](https://ntrs.nasa.gov/citations/19660025144)
- Code: [`src/physics/air/radiation.cpp`](../src/physics/air/radiation.cpp)

### Solids that bend

A solid is a spring in all its points. Each triangle knows how much energy it needs to change its shape, and the solid stops where the energy of all of them and of the weights is the least one.

**Where it is used.** The study Solids: stresses, vibrations, and pieces that fall, turn and bend.

1. How much each small line inside becomes longer. This measure does not change when the piece only turns.

   ```math
   E=\frac{1}{2}(F^{T}F-I)
   ```

2. The energy of a piece, with its two numbers of Lame. For small movements it is the law of Hooke. For large ones the energy is the one of rubber, that becomes infinite before the piece is pressed to nothing.

   ```math
   W=\frac{\lambda }{2}(E_{x x}+E_{y y})^{2}+\mu (E_{x x}^{2}+E_{y y}^{2}+2E_{x y}^{2})
   ```

3. The forces are the slope of the energy with the movement of each point, and with Newton-Raphson all of them are balanced.

   ```math
   f_{i n}(u)=f_{o u t}
   ```

4. Its ways to vibrate are the movements that keep their shape.

   ```math
   K v=w^{2}M v
   ```

5. In time, each step uses the mean stress of its start and its end. So the energy and the turn do not change, also with large movements.

**What it cannot do.** It is in the plane, for something that is long or thin along z. It does not break and it does not flow.

**History.** Robert Hooke published his law in 1678: the force is as the extension. R. S. Rivlin gave the law of rubber in 1948. J. C. Simo and N. Tarnow found in 1992 the step in time that keeps the energy. The ways to vibrate are found with the method of K.-J. Bathe, 1971, that improves all of them at the same time.

- Source: J. C. Simo and N. Tarnow, "The discrete energy-momentum method. Conserving algorithms for nonlinear elastodynamics", ZAMP 43, 757-792, 1992 [Link](https://doi.org/10.1007/BF00913408)
- Source: K.-J. Bathe and E. L. Wilson, "Solution methods for eigenvalue problems in structural mechanics", International Journal for Numerical Methods in Engineering 6, 1973 [Link](https://web.mit.edu/kjb/www/Publications_Prior_to_1998/Solution_Methods_for_Eigenvalue_Problems_in_Structural_Mechanics.pdf)
- Code: [`src/physics/fem/bend.cpp`](../src/physics/fem/bend.cpp)

### The equation of Schrodinger

A particle in a hole is like a string that is fixed at its ends: only some waves fit. Each one has its energy. On a grid, those waves are the eigenvectors of a matrix.

**Where it is used.** The study Quantum: energies and states in a line, a square or an atom.

1. The equation, where E is not known.

   ```math
   -\frac{h^{2}}{2m}\nabla ^{2}u+V u=E u
   ```

2. Divide the line in pieces. Each point is only joined with its two neighbours, so the matrix has three diagonals.

   ```math
   \begin{bmatrix}d_{1}&e_{1}&0\\e_{1}&d_{2}&e_{2}\\0&e_{2}&d_{3}\end{bmatrix}u=E u
   ```

3. For any number E, elimination says how many energies are below it: as many as pivots less than 0. So each energy is found by dividing an interval in two.
4. The state comes from solving the system with a number very near to the energy, two or three times.
5. In a square the matrix is large. The method of Lanczos finds only the lowest states, with a few products by its inverse.
6. Anything that moves is a sum of states, where each one turns with its own speed.

   ```math
   u(x,t)=\sum _{n=1}^{N}c_{n}u_{n}(x)e^{-j E_{n}t/h}
   ```

**What it cannot do.** Here h is the constant of Planck divided by 2 pi. It is only one particle, without relativity.

**History.** Erwin Schrodinger found the equation in the winter of 1925 to 1926 and published it in 1926 in four articles, whose title says that the quantum is a problem of eigenvalues. Cornelius Lanczos published his method in 1950.

- Source: N. Straumann, "Schrodinger's entdeckung der Wellenmechanik", 2001 [Link](https://arxiv.org/abs/quant-ph/0110097)
- Source: C. Lanczos, "An iteration method for the solution of the eigenvalue problem of linear differential and integral operators", Journal of Research of the NBS 45, 255-282, 1950 [Link](https://doi.org/10.6028/jres.045.026)
- Code: [`src/physics/quantum/quantum.cpp`](../src/physics/quantum/quantum.cpp)

### A packet that moves

The total probability is always 1. So each step should be like a rotation, that never changes a length. A step that is a mean of the start and the end has that property.

**Where it is used.** A particle that goes against a wall, two slits or a hole, in a square.

1. The equation, with what moves (K) and what pushes (V).

   ```math
   j\frac{\partial u}{\partial t}=(K_{x}+K_{y}+V)u
   ```

2. The potential alone only turns the phase of each point. Half of it goes before, and half after.

   ```math
   u\to e^{-j V \Delta t/2}u
   ```

3. The movement along x, and then along y. Each one is a system with three diagonals for each row, which is solved very quickly.

   ```math
   \left(1+\frac{j \Delta t}{2}K_{x}\right)u_{1}=\left(1-\frac{j \Delta t}{2}K_{x}\right)u_{0}
   ```

4. Its size is always 1, whatever the step is, because above and below there is the same number with its angle changed.

   ```math
   \left|\frac{1-j a}{1+j a}\right|=1
   ```

**What it cannot do.** The probability is exact. The speed is not: a packet that moves too much in each step goes slower than the real one, so the program needs about 12 points in each wave.

**History.** John Crank and Phyllis Nicolson published the step that is a mean in 1947, for the heat. D. W. Peaceman and H. H. Rachford divided it by directions in 1955, to calculate how oil moves in the ground.

- Source: Wikipedia, "Crank-Nicolson method" [Link](https://en.wikipedia.org/wiki/Crank%E2%80%93Nicolson_method)
- Source: Wikipedia, "Alternating-direction implicit method" [Link](https://en.wikipedia.org/wiki/Alternating-direction_implicit_method)
- Code: [`src/physics/quantum/packet.cpp`](../src/physics/quantum/packet.cpp)
