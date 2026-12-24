#include "ui.h"
#include "ui_tools.h"

#include "imgui.h"
#include "imgui_internal.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <sstream>
#include <glm/gtc/matrix_transform.hpp>

namespace {

struct Example { const char* name; std::vector<std::string> lines; std::vector<std::pair<int, const char*>> styles = {}; };   // position of the line, and name=value

const std::vector<Example>& examples(int mode) {
    static const std::vector<Example> flat = {
        {"Parabola with sliders", {"y = a x^2 + b x + c", "a = 1", "b = 0", "c = -2"}},
        {"Your own function", {"f(x) = sin(x^2)", "y = f(x/2) + 3", "y = -f(x) - 3"}},
        {"Square wave (Fourier)", {"f(x) = 4/pi*(sin(x) + sin(3x)/3 + sin(5x)/5 + sin(7x)/7)", "y = sign(sin(x))"}},
        {"Circle and heart", {"x^2 + y^2 = 16", "(x^2 + y^2 - 4)^3 = x^2 y^3"}},
        {"Regions", {"y > x^2 - 3", "y <= x + 1", "x^2 + y^2 < 9"}},
        {"Pieces and limits", {"y = {x < -2: -x - 4, x < 2: x^2 - 6, 2 - x}", "y = a {-5 < x < 5}", "x^2 + y^2 = 64 {y > 0}", "a = 2 {0 <= a <= 5}"}},
        {"Integrals and derivatives", {"f(x) = x^2 sin(x)", "f'(x)", "\\int f(x) dx", "int_0^pi f(x) dx", "int_0^t e^(-x) cos(2x) dx", "\\frac{d}{dx} ln(sin(x))"}, {{1, "dash=2"}}},
        {"Colors and styles", {"C = hsv(40 x + 60 a, 0.7, 1)", "D = okhsv(25 (x^2 + y^2), 0.7, 0.9)", "a = 0", "y = 3sin(x + a)", "x^2 + y^2 <= 9", "y = 5 + cos(2x)", "y < x/3 - 6", "y = 8"},
                               {{3, "colorname=C"}, {3, "width=7"}, {4, "colorname=D"}, {4, "fillopacity=0.7"}, {5, "dash=2"}, {5, "width=4"}, {7, "dash=3"}, {7, "width=5"}}},
        {"Curves with jumps", {"y = tan(x)", "y = floor(x)", "y = 1/x"}},
        {"Fourier: square wave", {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-j n t) dt", "N = 5",
                                  "g(x) = sum_(n=-N)^N c(n) e^(j n x)"}},
        {"Fourier: any period", {"T = 4", "f(x) = mod(x, T)", "c(n) = 1/T int_0^T f(t) e^(-j 2pi n t/T) dt", "N = 8",
                                 "g(x) = sum_(n=-N)^N c(n) e^(j 2pi n x/T)"}},
        {"Fourier: magnitudes", {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-j n t) dt", "stem_(n=-9)^9 |c(n)|", "c(1)"}},
        {"Fourier: arguments", {"f(x) = sign(sin(x))", "c(n) = 1/(2pi) int_-pi^pi f(t) e^(-j n t) dt", "stem_(n=-9)^9 arg(c(n))"}},
        {"Complex plane", {"|x + j y - 3| + |x + j y + 3| = 8", "|x + j y - w| < 1", "w = 2 + j", "|w|", "arg(w)"}},
        {"Period of a pendulum", {"T(a) = 4 ellipK(sin(a/2))", "y = 2pi"}},
        {"Polar curves", {"r = 4cos(a theta)", "a = 3 {1 <= a <= 8}", "r = theta/3", "r < 1 + cos(theta)"}},
        {"Parametric curves", {"(5sin(a t), 4sin(b t))", "a = 3 {1 <= a <= 9}", "b = 2 {1 <= b <= 9}", "(6cos(t), 6sin(t)) {y > 0}", "(1, 2)"}},
        {"Fourier transform of a pulse", {"F(omega) = int_-infty^infty f(t) e^(-j omega t) dt", "f(t) = rect(t/T)", "T = 2 {0.5 <= T <= 6}",
                                          "g(t) = 1/(2pi) int_-W^W F(omega) e^(j omega t) d omega", "W = 12 {1 <= W <= 40}"}},
        {"Dirac delta", {"y = 2delta(x - a) - delta(x + 3)", "a = 1 {-6 <= a <= 6}", "f(t) = 3cos(t)", "int_-infty^infty f(t) delta(t - a) dt", "y = int_-infty^x delta(t - a) dt"}},
        {"Fourier transform of a cosine", {"f(t) = cos(a t)", "a = 3 {1 <= a <= 9}", "F(omega) = int_-infty^infty f(t) e^(-j omega t) dt"}, {{0, "opacity=0.35"}}},
        {"Discrete impulse and echo", {"h(n) = delta[n] + 0.6 delta[n - 3] - 0.4 delta[n - 5]", "u(n) = rect(n/5)", "stem_(n=-4)^9 sum_(k=-4)^9 u(k) h(n - k)"}},
        {"Laplace transform", {"f(t) = e^(-a t) sin(3t)", "a = 0.5 {0 <= a <= 3}", "F(s) = laplace(f)", "g(t) = invlaplace(F)"}, {{0, "opacity=0.35"}, {0, "width=6"}}},
        {"Response of an RLC circuit", {"H(s) = 1/(L C s^2 + R C s + 1)", "y = invlaplace(H(s)/s)", "R = 1 {0 <= R <= 8}", "L = 1 {0.1 <= L <= 3}", "C = 0.2 {0.05 <= C <= 1}", "y = invlaplace(H(s))"}, {{0, "hidden=1"}, {5, "dash=2"}}},
        {"Fourier transform and its inverse", {"f(t) = e^(-|t|) cos(a t)", "a = 4 {0 <= a <= 9}", "F(omega) = fourier(f)", "g(t) = invfourier(F)"}, {{0, "opacity=0.35"}, {0, "width=6"}}},
        {"Residues and a contour", {"x^2 + y^2 = r^2", "r = 3 {0.5 <= r <= 5}", "oint_(|z|=r) e^z/((z - 1)(z^2 + 4)) dz", "2pi j (residue(e^z/((z - 1)(z^2 + 4)), z = 1) + 2re(residue(e^z/((z - 1)(z^2 + 4)), z = 2j)))", "(1, 0)", "(0, 2)", "(0, -2)"}},
        {"Bessel functions", {"besselJ(0, x)", "besselJ(1, x)", "besselJ(2, x)", "besselY(0, x)"}},
        {"Legendre polynomials", {"legendre(n, x) {-1 <= x <= 1}", "n = 3 {0 <= n <= 12}", "r = 4|legendre(n, cos(theta))|"}},
        {"Damped oscillation", {"y = 4e^(-a|x|)cos(b x)", "a = 0.3", "b = 5"}},
        {"Vector field, divergence and curl", {"F(x,y) = (-y, a x)", "a = 1 {-2 <= a <= 2}", "div(F)", "curl(F)"}},
        {"Gradient of a potential", {"V(x,y) = 1/sqrt((x-2)^2 + y^2) - 1/sqrt((x+2)^2 + y^2)", "-grad(V)", "0.3 = V(x, y)", "-0.3 = V(x, y)"}},
        {"Green's theorem", {"F(x,y) = (x^2 - y, x + y^3)", "C = (4cos(t), 2sin(t))", "oint_C F * dr", "iint_(x^2/16 + y^2/4 < 1) curl(F) dA"}, {{1, "width=4"}}},
        {"Matrices", {"A = [2, 1; 1, 3]", "A^-1", "det(A)", "eigenvalues(A)", "A * (1, 2)", "B = [1, j; -j, 2]", "B'", "A * B"}},
        {"A matrix moves a curve", {"M = [a, b; 0, 1]", "a = 1.5 {-2 <= a <= 2}", "b = 1 {-2 <= b <= 2}", "M * (3cos(t), 3sin(t))", "(3cos(t), 3sin(t))", "det(M)"}, {{4, "dash=2"}}},
        {"Lagrange multipliers", {"x^2 + y^2 = 8", "lagrange(x y, x^2 + y^2 = 8)", "x y = 4", "x y = -4"}, {{2, "dash=2"}, {3, "dash=2"}}},
    };
    static const std::vector<Example> space = {
        {"Ripples", {"z = 4sin(a sqrt(x^2 + y^2))/sqrt(x^2 + y^2 + 1)", "a = 2"}},
        {"Saddle", {"z = (x^2 - y^2)/a", "a = 5"}},
        {"Sphere and plane", {"x^2 + y^2 + z^2 = 9", "z = x/2"}},
        {"Torus", {"(sqrt(x^2 + y^2) - 3)^2 + z^2 = a^2", "a = 1.2"}},
        {"Your own function", {"f(x, y) = sin(x) + cos(y)", "z = f(x, y) - 3"}},
        {"Magnitude of a complex function", {"z = |sin(x + j y)|"}},
        {"Poles of a Laplace transform", {"f(t) = e^(-a t) sin(b t)", "a = 1 {0 <= a <= 3}", "b = 2 {0.5 <= b <= 4}", "F(s) = laplace(f)", "z = |F(x + j y)|"}, {{0, "hidden=1"}, {3, "hidden=1"}}},
        {"Spherical coordinates", {"rho = 3 + cos(a theta) sin(phi)^3", "a = 5 {0 <= a <= 12}"}},
        {"Cylindrical coordinates", {"r = 2 + sin(2z)/2", "z = r cos(3 theta)/3 - 3"}},
        {"Curves and surfaces with parameters", {"((3 + cos(v)) cos(u), (3 + cos(v)) sin(u), sin(v))", "((3 + 1.4cos(9t)) cos(2t), (3 + 1.4cos(9t)) sin(2t), 1.4sin(9t))", "(0, 0, a)", "a = 2"}, {{1, "width=4"}}},
        {"Radiation of a dipole antenna", {"r = 4((cos(pi L cos(theta)) - cos(pi L))/sin(theta))^2/(1 - cos(pi L))^2 {0 <= phi <= 3pi/2}", "L = 0.5 {0.1 <= L <= 0.9}"}},
        {"Field of a current loop", {"B(rho, z) = int_0^pi (3 - rho cos(t))/(rho^2 + z^2 + 9 - 6rho cos(t))^(3/2) dt", "z = 2B(r, h)", "h = 1 {0.4 <= h <= 4}", "(3cos(t), 3sin(t), 0)"}, {{0, "hidden=1"}, {3, "width=4"}}},
        {"Color by height", {"C = okhsv(45 z, 0.7, 0.95)", "z = 3sin(x) cos(y)", "x^2 + y^2 + z^2 = 20"}, {{1, "colorname=C"}, {2, "opacity=0.3"}}},
        {"Gyroid", {"sin(x)cos(y) + sin(y)cos(z) + sin(z)cos(x) = 0"}},
        {"Vector field and curl", {"F(x,y,z) = (-y, x, z/2)", "curl(F)", "div(F)"}},
        {"Gauss's theorem", {"F(x,y,z) = (x^3, y^3, z^3)", "S = (2sin(v)cos(u), 2sin(v)sin(u), 2cos(v))", "oiint_S F * dS", "iiint_(x^2 + y^2 + z^2 < 4) div(F) dV"}, {{1, "opacity=0.4"}}},
        {"Stokes' theorem", {"F(x,y,z) = (-y, x, z)", "S = (u cos(v), u sin(v), 4 - u^2) {0 < u < 2, 0 < v < 2pi}", "C = (2cos(t), 2sin(t), 0)", "iint_S curl(F) * dS", "oint_C F * dr"}, {{1, "opacity=0.4"}, {2, "width=5"}}},
        {"Intersection of surfaces", {"x^2 + y^2 + z^2 = 9", "(x - 1.5)^2 + y^2 = 2.25", "z = x/2"}, {{0, "opacity=0.4"}, {1, "opacity=0.4"}, {2, "opacity=0.4"}}},
        {"Lagrange on an intersection", {"x^2 + y^2 = 4", "x + z = 1", "lagrange(x + y + z, x^2 + y^2 = 4, x + z = 1)"}, {{0, "opacity=0.4"}, {1, "opacity=0.4"}}},
    };
    // Here the names in styles that no line has are options of the field
    static const std::vector<Example> magnetic = {
        {"Current loop", {"(3cos(t), 3sin(t), 0)", "(0, 0, 1)"}},
        {"Solenoid", {"(1.5cos(t), 1.5sin(t), t/(2pi n)) {-3.5(2pi n) <= t <= 3.5(2pi n)}", "n = 3 {1 <= n <= 6}", "(0, 0, 0)"}, {{-1, "density=8"}}},
        {"Helmholtz coils", {"(R cos(t), R sin(t), d/2)", "(R cos(t), R sin(t), -d/2)", "R = 2.5 {1 <= R <= 4}", "d = 2.5 {0.5 <= d <= 6}", "(0, 0, t) {-4 <= t <= 4}"}, {{0, "current=100"}, {1, "current=100"}, {4, "probe=1"}}},
        {"Two parallel wires", {"(d/2, 0, t) {-infty <= t <= infty}", "(-d/2, 0, t) {-infty <= t <= infty}", "d = 3 {0.5 <= d <= 8}", "a = 10 {-20 <= a <= 20}"}, {{0, "current=10"}, {1, "current=-a"}, {-1, "plane=0"}}},
        {"Three-phase cable", {"(1.2cos(0), 1.2sin(0), t) {-infty <= t <= infty}", "(1.2cos(2pi/3), 1.2sin(2pi/3), t) {-infty <= t <= infty}", "(1.2cos(4pi/3), 1.2sin(4pi/3), t) {-infty <= t <= infty}", "a = 0 {0 <= a <= 6.283}"},
            {{0, "current=100cos(a)"}, {1, "current=100cos(a-2pi/3)"}, {2, "current=100cos(a-4pi/3)"}, {3, "animation=1"}, {3, "speed=0.7"}, {3, "playing=1"}, {-1, "plane=0"}}},
        {"Rotating field of a motor", {"(3, 4sin(t), 4cos(t))", "(-3, 4sin(t), 4cos(t))", "(3cos(2pi/3) - 4sin(t)sin(2pi/3), 3sin(2pi/3) + 4sin(t)cos(2pi/3), 4cos(t))", "(-3cos(2pi/3) - 4sin(t)sin(2pi/3), -3sin(2pi/3) + 4sin(t)cos(2pi/3), 4cos(t))",
            "(3cos(4pi/3) - 4sin(t)sin(4pi/3), 3sin(4pi/3) + 4sin(t)cos(4pi/3), 4cos(t))", "(-3cos(4pi/3) - 4sin(t)sin(4pi/3), -3sin(4pi/3) + 4sin(t)cos(4pi/3), 4cos(t))", "a = 0 {0 <= a <= 6.283}", "(0, 0, 0)"},
            {{0, "current=-50cos(a)"}, {1, "current=-50cos(a)"}, {2, "current=-50cos(a-2pi/3)"}, {3, "current=-50cos(a-2pi/3)"}, {4, "current=-50cos(a-4pi/3)"}, {5, "current=-50cos(a-4pi/3)"},
             {0, "color=0"}, {1, "color=0"}, {2, "color=1"}, {3, "color=1"}, {4, "color=2"}, {5, "color=2"}, {6, "animation=1"}, {6, "speed=0.7"}, {6, "playing=1"}, {-1, "plane=0"}, {-1, "arrows=1"}, {-1, "lines=0"}}},
        {"Toroid and Ampere's law", {"((3 + cos(n t))cos(t), (3 + cos(n t))sin(t), sin(n t))", "n = 24 {4 <= n <= 40}", "(3cos(t), 3sin(t), 0)"}, {{0, "current=2"}, {1, "step=1"}, {2, "probe=1"}, {-1, "plane=0"}, {-1, "density=8"}}},
        {"Knot", {"(1.3(sin(t) + 2sin(2t)), 1.3(cos(t) - 2cos(2t)), -1.3sin(3t))"}, {{0, "current=10"}, {-1, "slice=0"}, {-1, "space=1"}, {-1, "density=8"}}},
    };
    static const std::vector<Example> equations = {
        {"Heat in a rod", {"u_t = k u_{xx}", "k = 0.02 {0.005 <= k <= 0.2}"}, {{0, "at_start0=20"}, {0, "at_left=100"}, {0, "at_right=20"}, {-1, "time=20"}}},
        {"Insulated rod", {"u_t = k u_{xx}", "k = 0.1 {0.01 <= k <= 1}"}, {{0, "at_start0=e^(-x^2)"}, {0, "at_leftedge=1"}, {0, "at_rightedge=1"}, {-1, "low=-3"}, {-1, "high=3"}, {-1, "time=30"}}},
        {"Heat against its exact solution", {"u_t = k u_{xx}", "k = 0.1 {0.01 <= k <= 1}", "v = e^(-k pi^2 t) sin(pi x)"}, {{0, "at_start0=sin(pi~x)"}, {0, "width=7"}, {0, "opacity=0.5"}, {2, "dash=2"}, {-1, "time=5"}}},
        {"Pendulum", {"a'' = -(g/L) sin(a) - b a'", "(L sin(a), -L cos(a))", "L = 0.6 {0.1 <= L <= 2}", "g = 9.77 {1 <= g <= 25}", "b = 0.1 {0 <= b <= 2}"}, {{0, "at_start0=2.5"}, {-1, "plane=1"}, {-1, "rods=1"}, {-1, "time=20"}}},
        {"Double pendulum", {"a'' = \\frac{-3g sin(a) - g sin(a - 2b) - 2sin(a - b)(b'^2 + a'^2 cos(a - b))}{3 - cos(2a - 2b)}", "b'' = \\frac{2sin(a - b)(2a'^2 + 2g cos(a) + b'^2 cos(a - b))}{3 - cos(2a - 2b)}",
            "(sin(a), -cos(a))", "(sin(a) + sin(b), -cos(a) - cos(b))", "g = 9.77 {1 <= g <= 25}"}, {{0, "at_start0=2"}, {1, "at_start0=2.5"}, {-1, "plane=1"}, {-1, "rods=1"}, {-1, "time=20"}}},
        {"Oscillator with a force", {"x'' = -k x - b x' + F cos(w t)", "k = 4 {0.5 <= k <= 20}", "b = 0.2 {0 <= b <= 3}", "F = 1 {0 <= F <= 5}", "w = 1.8 {0 <= w <= 6}"}, {{0, "at_start0=0"}, {-1, "time=40"}}},
        {"Oscillator of Van der Pol", {"x'' = m(1 - x^2)x' - x", "m = 2 {0 <= m <= 6}"}, {{0, "at_start0=0.1"}, {-1, "plane=1"}, {-1, "time=30"}}},
        {"Foxes and rabbits", {"r' = 1.1r - 0.4r f", "f' = 0.1r f - 0.4f"}, {{0, "at_start0=10"}, {1, "at_start0=2"}, {-1, "time=50"}}},
        {"Attractor of Lorenz", {"x' = 10(y - x)", "y' = x(p - z) - y", "z' = x y - \\frac{8}{3} z", "(x, y, z)", "p = 28 {1 <= p <= 40}"}, {{0, "at_start0=1"}, {-1, "plane=1"}, {-1, "time=30"}}},
        {"Wave in a string", {"u_{tt} = c^2 u_{xx} - b u_t", "c = 1 {0.2 <= c <= 3}", "b = 0.1 {0 <= b <= 2}"}, {{0, "at_start0=e^(-200(x-0.3)^2)"}, {-1, "time=8"}}},
        {"Electromagnetic pulse and glass", {"E_t = -\\frac{H_x}{n^2}", "H_t = -E_x", "n = {x > 0: g, 1}", "g = 2 {1 <= g <= 4}"},
            {{2, "opacity=0.4"}, {2, "dash=2"}, {0, "at_start0=e^(-8(x+2.5)^2)"}, {1, "at_start0=e^(-8(x+2.5)^2)"}, {1, "at_leftedge=1"}, {1, "at_rightedge=1"}, {-1, "low=-5"}, {-1, "high=5"}, {-1, "points=801"}, {-1, "time=12"}}},
        {"Quantum packet and a barrier", {"a_t = -\\frac{1}{2} b_{xx} + V(x) b", "b_t = \\frac{1}{2} a_{xx} - V(x) a", "P = a^2 + b^2", "V(x) = {0 < x < 0.5: h, 0}", "h = 14 {0 <= h <= 40}"},
            {{0, "at_start0=e^(-(x+5)^2/2)cos(5x)"}, {1, "at_start0=e^(-(x+5)^2/2)sin(5x)"}, {0, "hidden=1"}, {1, "hidden=1"}, {3, "hidden=1"}, {-1, "low=-15"}, {-1, "high=15"}, {-1, "points=601"}, {-1, "time=3"}}},
        {"Heat in a plate", {"u_t = k \\nabla^2 u", "k = 0.05 {0.01 <= k <= 0.5}"}, {{0, "at_start0={(x-0.3)^2+y^2<0.16:80,20}"}, {0, "at_leftedge=1"}, {-1, "dimensions=2"}, {-1, "time=5"}}},
        {"Wave in a membrane", {"u_{tt} = c^2 \\nabla^2 u", "c = 1 {0.2 <= c <= 3}"}, {{0, "at_start0=0.5e^(-30((x-0.3)^2+(y-0.2)^2))"}, {-1, "dimensions=2"}, {-1, "time=10"}}},
        {"Waves of two antennas", {"u_{tt} = \\nabla^2 u - 6s u_t + f", "f = 60sin(w t)(e^(-60((x - d/2)^2 + y^2)) + e^(-60((x + d/2)^2 + y^2)))", "s = {x^2 + y^2 > 6: x^2 + y^2 - 6, 0}", "w = 8 {2 <= w <= 12}", "d = 0.8 {0 <= d <= 2}"},
            {{0, "at_start0=0"}, {1, "hidden=1"}, {2, "hidden=1"}, {-1, "dimensions=2"}, {-1, "low=-3"}, {-1, "high=3"}, {-1, "points=121"}, {-1, "time=10"}}},
        {"Heat in a block", {"u_t = 0.05 \\nabla^2 u", "h = 0 {-1 <= h <= 1}"}, {{0, "at_start0={x^2+y^2+z^2<0.4:100,0}"}, {-1, "dimensions=3"}, {-1, "slice=1"}, {-1, "at=h"}, {-1, "time=4"}}},
    };
    static const std::vector<Example> antennas = {
        {"Dipole of half a wave", {"(0, 0, t) {-L/2 <= t <= L/2}", "L = 4.8 {1 <= L <= 9.8}"}},
        {"Monopole over a ground", {"(0, 0, t) {0 <= t <= h}", "h = 2.4 {0.5 <= h <= 4.9}"}, {{0, "at_feed=0"}, {-1, "ground=1"}, {-1, "field=2"}, {-1, "pattern=0"}, {-1, "range=15"}}},
        {"Yagi of three elements", {"(0, 0, t) {-2.33 <= t <= 2.33}", "(-a, 0, t) {-2.5 <= t <= 2.5}", "(b, 0, t) {-2.2 <= t <= 2.2}", "a = 2 {0.5 <= a <= 4}", "b = 2 {0.5 <= b <= 4}"}, {{1, "probe=1"}, {2, "probe=1"}}},
        {"Loop of one wave", {"(R cos(t), R sin(t), 0)", "R = 1.7 {0.2 <= R <= 3}"}},
        {"Two dipoles with a phase", {"(d/2, 0, t) {-2.4 <= t <= 2.4}", "(-d/2, 0, t) {-2.4 <= t <= 2.4}", "d = 2.5 {0.5 <= d <= 9}", "a = 1.57 {-3.14 <= a <= 3.14}"}, {{0, "current=e^(-j*a)"}, {-1, "field=2"}, {-1, "plane=0"}, {-1, "pattern=0"}, {-1, "range=15"}}},
        {"Folded dipole", {"(0, 0, t) {-2.35 <= t <= 2.35}", "(0.15, 0, t) {-2.35 <= t <= 2.35}", "(t, 0, 2.35) {0 <= t <= 0.15}", "(t, 0, -2.35) {0 <= t <= 0.15}"}, {{1, "probe=1"}, {2, "probe=1"}, {3, "probe=1"}, {-1, "impedance=1"}}},
        {"Helix for 2.45 GHz", {"(R cos(t), R sin(t), 0.5 + p t/(2pi)) {0 <= t <= 2pi n}", "(R, 0, t) {0 <= t <= 0.5}", "R = 1.95 {1 <= R <= 3}", "p = 2.8 {1 <= p <= 4}", "n = 5 {1 <= n <= 7}"},
            {{0, "probe=1"}, {1, "at_feed=0"}, {4, "step=1"}, {-1, "unit=1"}, {-1, "frequency=2450"}, {-1, "radius=0.05"}, {-1, "ground=1"}, {-1, "low=1800"}, {-1, "high=3200"}, {-1, "range=16"}}},
        {"Small loop of copper", {"(R cos(t), R sin(t), 0)", "R = 0.3 {0.1 <= R <= 1}"}, {{-1, "copper=1"}, {-1, "impedance=1"}}},
    };
    return mode == UI::Antennas ? antennas : mode == UI::Equations ? equations : mode == UI::Magnetic ? magnetic : mode == UI::Space ? space : flat;
}

std::string shortNumber(double v) {
    char text[64];
    std::snprintf(text, sizeof text, "%.6g", v == 0 ? 0.0 : v);
    return text;
}

// Text with an outline of the background color, readable over the curves
void label(ImDrawList* list, ImVec2 p, const std::string& text, const Theme& t) {
    for (int dx = -1; dx <= 1; dx++)
        for (int dy = -1; dy <= 1; dy++)
            if (dx || dy) list->AddText({p.x + dx * 1.5f, p.y + dy * 1.5f}, color(t.background(), 0.9f), text.c_str());
    list->AddText(p, color(t.numbers()), text.c_str());
}

} // namespace

std::vector<std::string> UI::exampleNames(int mode) {
    std::vector<std::string> names;
    for (const Example& e : examples(mode)) names.push_back(e.name);
    return names;
}

void UI::loadFonts() {
    // Fonts of the operating system. Without them, Dear ImGui uses its own.
    auto load = [](std::initializer_list<const char*> paths) -> ImFont* {
        for (const char* path : paths) {
            std::error_code ignored;
            if (!std::filesystem::exists(path, ignored)) continue;
            if (ImFont* font = ImGui::GetIO().Fonts->AddFontFromFileTTF(path, 18)) return font;
        }
        return nullptr;
    };
    if (!load({"C:/Windows/Fonts/segoeui.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/TTF/DejaVuSans.ttf",
               "/usr/share/fonts/noto/NotoSans-Regular.ttf"}))
        ImGui::GetIO().Fonts->AddFontDefault();
    textItalic_ = load({"C:/Windows/Fonts/segoeuii.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf", "/usr/share/fonts/TTF/DejaVuSans-Oblique.ttf"});
    // Formulas: Cambria has the letters and signs of mathematics
    mathFont_ = load({"C:/Windows/Fonts/cambria.ttc", "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf", "/usr/share/fonts/TTF/DejaVuSerif.ttf"});
    mathItalic_ = load({"C:/Windows/Fonts/cambriai.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Italic.ttf", "/usr/share/fonts/TTF/DejaVuSerif-Italic.ttf"});
}

void UI::prepare(float dpi) {
    if (!restyle_ && dpi == dpi_) return;
    restyle_ = false;
    dpi_ = dpi;
    scale_ = dpi * settings.interfaceSize;
    theme_ = currentTheme(settings);
    const Theme& t = theme_;
    const glm::vec3 accent = t.palette[settings.accent];
    ImGuiStyle style;
    t.dark ? ImGui::StyleColorsDark(&style) : ImGui::StyleColorsLight(&style);
    style.WindowRounding = 6; style.ChildRounding = 5; style.FrameRounding = 4; style.PopupRounding = 6; style.GrabRounding = 4;
    style.WindowBorderSize = 0; style.FramePadding = {9, 6}; style.ItemSpacing = {8, 6}; style.WindowPadding = {10, 10};
    style.ScrollbarSize = 11; style.GrabMinSize = 16; style.WindowTitleAlign = {0.5f, 0.5f};
    auto& c = style.Colors;
    c[ImGuiCol_Text] = vec(t.text);
    c[ImGuiCol_TextDisabled] = vec(t.dimText);
    c[ImGuiCol_InputTextCursor] = vec(accent);
    c[ImGuiCol_WindowBg] = vec(t.panel);
    c[ImGuiCol_ChildBg] = {0, 0, 0, 0};
    c[ImGuiCol_PopupBg] = vec(t.window);
    c[ImGuiCol_Border] = c[ImGuiCol_Separator] = vec(t.border);
    c[ImGuiCol_TitleBg] = c[ImGuiCol_TitleBgActive] = c[ImGuiCol_TitleBgCollapsed] = vec(t.panel);
    c[ImGuiCol_FrameBg] = vec(t.field);
    c[ImGuiCol_FrameBgHovered] = c[ImGuiCol_FrameBgActive] = vec(t.fieldHovered);
    c[ImGuiCol_Button] = vec(t.fieldHovered);
    c[ImGuiCol_ButtonHovered] = vec(glm::mix(t.fieldHovered, t.text, 0.15f));
    c[ImGuiCol_ButtonActive] = vec(accent, 0.6f);
    c[ImGuiCol_SliderGrab] = c[ImGuiCol_SliderGrabActive] = c[ImGuiCol_CheckMark] = vec(accent);
    c[ImGuiCol_Header] = c[ImGuiCol_HeaderHovered] = vec(accent, 0.25f);
    c[ImGuiCol_HeaderActive] = c[ImGuiCol_TextSelectedBg] = vec(accent, 0.35f);
    c[ImGuiCol_ScrollbarBg] = {0, 0, 0, 0};
    c[ImGuiCol_ScrollbarGrab] = vec(t.dimText, 0.45f);
    c[ImGuiCol_ScrollbarGrabHovered] = c[ImGuiCol_ScrollbarGrabActive] = vec(t.dimText, 0.8f);
    c[ImGuiCol_ResizeGrip] = vec(t.dimText, 0.2f);
    c[ImGuiCol_ResizeGripHovered] = c[ImGuiCol_ResizeGripActive] = vec(accent, 0.6f);
    style.ScaleAllSizes(scale_);
    style.FontScaleDpi = scale_;
    ImGui::GetStyle() = style;
}

void UI::settingChanged() { saveSettings_ = restyle_ = true; }

bool UI::takeSettingsRequest() {
    const bool request = saveSettings_;
    saveSettings_ = false;
    return request;
}

std::string UI::number(const Value& v) const {
    auto real = [&](double x) {
        char text[64];
        std::snprintf(text, sizeof text, "%.*g", settings.digits, x == 0 ? 0.0 : x);
        return std::string(text);
    };
    if (std::isnan(v.re) || std::isnan(v.im)) return "undefined";
    if (!v.complex) return real(v.re);
    // A rounding error next to a much larger part is not shown
    const double size = std::hypot(v.re, v.im) * 1e-14;
    const double re = std::fabs(v.re) < size ? 0 : v.re, im = std::fabs(v.im) < size ? 0 : v.im;
    const std::string part = (std::fabs(im) == 1 ? "" : real(std::fabs(im))) + "j";
    if (re == 0) return im == 0 ? "0" : (im < 0 ? "-" : "") + part;
    return im == 0 ? real(re) : real(re) + (im < 0 ? " - " : " + ") + part;
}

MathView UI::mathView() const {
    MathView view;
    ImFont* text = ImGui::GetIO().Fonts->Fonts[0];
    view.regular = settings.mathFont && mathFont_ ? mathFont_ : text;
    view.italic = settings.mathFont && mathItalic_ ? mathItalic_ : textItalic_ ? textItalic_ : text;
    view.theme = &theme_;
    view.colored = settings.highlight;
    return view;
}

// The formula of an expression, read again if the text changed in another place, such as a slider
UI::Field& UI::field(const Expression& e) {
    Field& f = fields_[e.id];
    if (f.text != e.text) { f.text = e.text; f.math.set(e.text); }
    return f;
}

bool UI::animating() const {
    return dragging_ || pressing_ || (graph.magnetic && easing_) || (graph.simulate && simPlaying_ && simulator_.now()) || (graph.antenna && graph.ant.field == 2 && !simStill_ && antennaSheet_) || std::any_of(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.playing; });
}

bool UI::typing() const { return lastEdit_ >= 0 && ImGui::GetTime() - lastEdit_ < 0.2; }

bool UI::takeSaveRequest() {
    const bool request = saveRequest_;
    saveRequest_ = false;
    return request;
}

void UI::replaceAll(const std::vector<std::string>& texts) {
    graph.expressions.clear();
    for (const std::string& t : texts) graph.add(t);
    fields_.clear();
    chooseCurve_ = changed_ = true;
}

void UI::loadExample(int mode, int index) {
    setMode(mode);
    graph.field = FieldOptions{};
    graph.sim = SimulationOptions{};
    graph.ant = AntennaOptions{};
    simProblem_.clear();
    simPlaying_ = !simStill_;
    const Example& e = examples(mode).at(index);
    replaceAll(e.lines);
    for (const auto& [line, text] : e.styles) {
        const std::string s = text;
        if (line < 0) { if (mode == Antennas) graph.ant.set(s.substr(0, s.find('=')), s.substr(s.find('=') + 1)); else if (mode == Equations) graph.sim.set(s.substr(0, s.find('=')), s.substr(s.find('=') + 1)); else graph.field.set(s.substr(0, s.find('=')), s.substr(s.find('=') + 1)); continue; }
        if (s == "playing=1") { graph.expressions.at(line).playing = true; continue; }
        Graph::setProperty(graph.expressions.at(line), s.substr(0, s.find('=')), s.substr(s.find('=') + 1));
    }
    resetView();
}

void UI::resetView() {
    fitted_ = 0;                                                    // with equations, all of the solution is shown
    if (graph.is3D) { view3D = View3D{}; if (graph.antenna) view3D.range = graph.ant.range; }
    else { view2D = View2D{}; view2D.unitsPerPixel = glm::dvec2(20.0 / std::max(std::min(area_.width, area_.height), 200)); }
}

void UI::setMode(int to) {
    if (mode() == to) return;
    graph.is3D = to != Flat;
    graph.magnetic = to == Magnetic;
    graph.simulate = to == Equations;
    graph.antenna = to == Antennas;
    if (to >= Magnetic) lastSimulation_ = to;
    simProblem_.clear();
    changed_ = true;
}

// ------------------------------------------------------------------ Undo and redo

UI::Moment UI::moment() const {
    Moment m;
    std::ostringstream text;
    graph.write(text, true);
    m.key = text.str();
    m.mode = mode();
    m.field = graph.field;
    m.sim = graph.sim;
    m.ant = graph.ant;
    m.active = activeId_;
    for (const Expression& e : graph.expressions) {                // only what the user edits
        Expression c;
        c.id = e.id; c.text = e.text; c.color = e.color; c.visible = e.visible; c.style = e.style; c.domain = e.domain; c.current = e.current; c.probe = e.probe; c.start = e.start;
        c.sliderMin = e.sliderMin; c.sliderMax = e.sliderMax; c.step = e.step; c.animation = e.animation; c.speed = e.speed;
        m.lines.push_back(std::move(c));
    }
    if (const auto it = fields_.find(activeId_); it != fields_.end()) m.place = it->second.math.place();
    return m;
}

void UI::remember(bool all) {
    std::ostringstream text;
    graph.write(text, true);
    std::string key = text.str();
    const double now = ImGui::GetTime();
    if (key != changing_) { changing_ = key; changedAt_ = now; }
    if (key == now_.key) return;
    if (now_.key.empty()) { now_ = moment(); return; }             // the start
    const bool other = mode() != now_.mode || graph.expressions.size() != now_.lines.size();
    const bool typing = !other && (ImGui::GetIO().WantTextInput || focused_) && now - changedAt_ < PAUSE;
    if (!all && (typing || ImGui::IsMouseDown(ImGuiMouseButton_Left))) return;
    undo_.push_back(std::move(now_));
    if (undo_.size() > 300) undo_.erase(undo_.begin());
    redo_.clear();
    now_ = moment();
}

void UI::restore(const Moment& m) {
    setMode(m.mode);
    graph.field = m.field;
    graph.sim = m.sim;
    graph.ant = m.ant;
    graph.expressions = m.lines;
    now_ = m;
    changing_ = m.key;
    activeId_ = m.active;
    limitsId_ = movingPoint_ = 0;
    changed_ = true;
    for (const Expression& e : graph.expressions) if (e.id == m.active) {
        field(e).math.setPlace(m.place);
        focusId_ = e.id;
        return;
    }
    focused_ = 0;
}

void UI::undo() {
    remember(true);
    if (undo_.empty()) return;
    redo_.push_back(now_);
    const Moment m = std::move(undo_.back());
    undo_.pop_back();
    restore(m);
}

void UI::redo() {
    remember(true);                                                // a new change removes them
    if (redo_.empty()) return;
    undo_.push_back(now_);
    const Moment m = std::move(redo_.back());
    redo_.pop_back();
    restore(m);
}

void UI::insert(const std::string& keys) {
    int index = -1;
    for (int i = 0; i < (int)graph.expressions.size(); i++)
        if (graph.expressions[i].id == activeId_) index = i;
    if (index < 0) index = graph.add("");
    Expression& e = graph.expressions[index];
    Field& f = field(e);
    keys[0] == '\\' ? f.math.insert(keys) : f.math.type(keys);
    f.text = e.text = f.math.latex();
    activeId_ = focusId_ = e.id;
    caretTime_ = lastEdit_ = ImGui::GetTime();
    changed_ = true;
}

void UI::frame(double seconds) {
    const ImVec2 size = ImGui::GetIO().DisplaySize;
    const float panelWidth = panelOpen ? std::min(settings.panelWidth * scale_, size.x * 0.6f) : 0;
    const bool first = area_.width <= 1;
    area_ = {(int)panelWidth, 0, std::max((int)(size.x - panelWidth), 1), std::max((int)size.y, 1)};
    if (first) resetView();

    const MathOptions &a = settings.math, &b = graph.options;
    if (a.alsoI != b.alsoI || a.degrees != b.degrees || a.complexAs != b.complexAs || a.maxTerms != b.maxTerms || a.exact != b.exact || a.formulas != b.formulas) changed_ = true;
    graph.options = settings.math;
    graph.defaultMin = settings.sliderMin; graph.defaultMax = settings.sliderMax; graph.sweepTime = settings.sweepTime;

    if (graph.expressions.empty()) graph.add("");
    // Inside of a box with a number, Dear ImGui has its own
    if (!ImGui::GetIO().WantTextInput && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_Z, ImGuiInputFlags_Repeat)) undo();
        else if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_Y, ImGuiInputFlags_Repeat) || ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiMod_Shift | ImGuiKey_Z, ImGuiInputFlags_Repeat)) redo();
    }
    if (graph.animate(std::min(seconds, 0.1))) changed_ = true;
    if (graph.lookAt(graph.is3D ? view3D.range : std::max(std::fabs(view2D.center.x) + 0.5 * area_.width * view2D.unitsPerPixel.x,
                                                          std::fabs(view2D.center.y) + 0.5 * area_.height * view2D.unitsPerPixel.y)) && !changed_) graph.analyze();
    if (changed_) { graph.analyze(); changed_ = false; saveRequest_ = true; }
    if (graph.finished()) graph.analyze();

    mouse();
    if (changed_) { graph.analyze(); changed_ = false; saveRequest_ = true; }     // a point moved
    if (graph.magnetic) askField(); else { solver_.clear(); scale3D_ = {}; easing_ = false; sweep_ = {}; }
    if (graph.simulate) askEquations(seconds); else { simulator_.clear(); simSheet_ = nullptr; }
    if (graph.antenna) askAntenna(seconds); else { antennas_.clear(); antennaSheet_ = nullptr; }
    graph.is3D ? labels3D() : labels2D();
    if (graph.antenna) antennaLabels();
    if (graph.magnetic) fieldLabels();
    if (graph.simulate) drawSimulation();
    if (panelOpen) panel(panelWidth, size.y);
    toolbar();
    if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_Comma)) settingsOpen = !settingsOpen;
    if (settingsOpen) settingsWindow();
    remember(false);
    if (changed_) { graph.analyze(); changed_ = false; saveRequest_ = true; }
}

void UI::panel(float width, float height) {
    pressing_ = false;
    const Theme& t = theme_;
    ImGui::SetNextWindowPos({0, 0});
    ImGui::SetNextWindowSize({width, height});
    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    ImGui::Begin("##panel", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoBringToFrontOnFocus);
    ImGui::PopStyleVar(2);

    const float pad = 10 * scale_;
    ImGui::SetCursorPos({pad, pad});
    if (ImGui::Button("+ Add")) {
        const int i = graph.add("");
        activeId_ = focusId_ = graph.expressions[i].id;
        changed_ = true;
    }
    tooltip("Add an expression (Enter)");
    ImGui::SameLine();
    auto menu = [&](const char* name, const char* popup) {
        if (ImGui::Button(name)) ImGui::OpenPopup(popup);
        if (ImGui::IsItemClicked() || ImGui::IsItemDeactivated()) {
            popupX_ = ImGui::GetItemRectMin().x;
            popupY_ = ImGui::GetItemRectMax().y + 4 * scale_;
        }
    };
    menu("Functions", "functions");
    ImGui::SameLine();
    menu("Examples", "examples");
    const float hideWidth = ImGui::CalcTextSize("<<").x + 18 * scale_;
    ImGui::SameLine(width - hideWidth - pad);
    if (ImGui::Button("<<")) panelOpen = false;
    tooltip("Hide the list");
    functionsPopup();
    examplesPopup();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 4 * scale_);
    ImGui::Separator();

    const float footer = ImGui::GetFrameHeight() + 22 * scale_;
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    // In a short window the options move with the list, so there is always space for it
    const bool simulating = mode() >= Magnetic, together = height < (graph.antenna ? 640 : 440) * scale_;
    const auto options = [&](float wide) { if (graph.antenna) antennaPanel(wide); else if (graph.simulate) simulationPanel(wide); else fieldPanel(wide); };
    if (simulating) { ImGui::PopStyleVar(); simulationSwitch(width); if (!together) options(width); ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0}); }
    ImGui::BeginChild("##list", {width - 5 * scale_, height - ImGui::GetCursorPosY() - footer});
    ImGui::PopStyleVar();
    if (simulating && together) options(ImGui::GetContentRegionAvail().x);
    rows();
    // Like Desmos, a click on the empty part starts a new expression
    const ImVec2 rest = ImGui::GetContentRegionAvail();
    if (rest.y > 20 * scale_ && ImGui::InvisibleButton("##empty", {rest.x, rest.y - 4 * scale_})) {
        if (!graph.expressions.back().text.empty()) graph.add("");
        activeId_ = focusId_ = graph.expressions.back().id;
        changed_ = true;
    }
    ImGui::EndChild();

    ImGui::Separator();
    ImGui::SetCursorPosX(pad);
    if (ImGui::Button("Help")) ImGui::OpenPopup("help");
    ImGui::SameLine();
    if (ImGui::Button("Settings")) settingsOpen = true;
    tooltip("Ctrl + ,");
    ImGui::SameLine();
    if (ImGui::Button("Clear all")) replaceAll({""});
    // Arrows that turn back and forward
    for (const bool forward : {false, true}) {
        const bool some = forward ? !redo_.empty() : !undo_.empty();
        const float size = ImGui::GetFrameHeight();
        ImGui::SameLine(0, forward ? 2 * scale_ : 8 * scale_);
        const ImVec2 p = ImGui::GetCursorScreenPos(), c = {p.x + size / 2, p.y + size / 2 + 1.5f * scale_};
        ImGui::BeginDisabled(!some);
        if (ImGui::Button(forward ? "##redo" : "##undo", {size, size})) forward ? redo() : undo();
        ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_ForTooltip | ImGuiHoveredFlags_AllowWhenDisabled)) ImGui::SetTooltip(forward ? "Redo (Ctrl + Y)" : "Undo (Ctrl + Z)");
        ImDrawList* list = ImGui::GetWindowDrawList();
        const float r = 5.5f * scale_, side = forward ? 1.0f : -1.0f, a = 3.6f * scale_;
        const ImU32 ink = color(t.text, some ? 0.9f : 0.3f);
        list->PathArcTo(c, r, forward ? -3.6f : -2.7f, forward ? -0.45f : 0.45f, 20);
        list->PathStroke(ink, 0, 1.6f * scale_);
        const ImVec2 tip = {c.x + side * r * 0.94f, c.y - r * 0.35f};
        list->AddTriangleFilled({tip.x + side * a * 0.75f, tip.y - a * 0.9f}, {tip.x + side * a * 0.35f, tip.y + a * 0.85f}, {tip.x - side * a * 0.95f, tip.y + a * 0.1f}, ink);
    }
    helpPopup();
    // The edge can be dragged to see longer expressions
    ImGui::SetCursorPos({width - 5 * scale_, 0});
    ImGui::InvisibleButton("##edge", {5 * scale_, height});
    if (ImGui::IsItemHovered() || ImGui::IsItemActive()) {
        ImGui::SetMouseCursor(ImGuiMouseCursor_ResizeEW);
        ImGui::GetWindowDrawList()->AddRectFilled({width - 3 * scale_, 0}, {width, height}, color(t.palette[settings.accent]));
    }
    if (ImGui::IsItemActive()) settings.panelWidth = std::clamp((int)(ImGui::GetIO().MousePos.x / scale_), 280, 900);
    if (ImGui::IsItemDeactivated()) saveSettings_ = true;
    ImGui::GetWindowDrawList()->AddLine({width - 1, 0}, {width - 1, height}, color(t.border), 1);
    ImGui::End();
}

UI::Key UI::keyboard(MathField& math) {
    const ImGuiIO& io = ImGui::GetIO();
    const bool shift = io.KeyShift, control = io.KeyCtrl && !io.KeyAlt;     // Ctrl + Alt writes characters in many keyboards
    auto pressed = [](ImGuiKey key) { return ImGui::IsKeyPressed(key); };
    const MathCursor before = math.cursor();
    Key action = Key::None;
    if (control) {
        if (pressed(ImGuiKey_A)) math.selectAll();
        if (pressed(ImGuiKey_C) || pressed(ImGuiKey_X)) {
            const std::string text = math.selectedLatex();
            if (!text.empty()) ImGui::SetClipboardText(text.c_str());
            if (!text.empty() && ImGui::IsKeyDown(ImGuiKey_X)) math.removeSelection();
        }
        if (pressed(ImGuiKey_V)) if (const char* text = ImGui::GetClipboardText()) math.insert(text);
    } else {
        for (const ImWchar c : io.InputQueueCharacters) {
            // In Spanish and Portuguese keyboards, ^ followed by e gives one character
            static const std::pair<ImWchar, const char*> accents[] = {{0xE2, "^a"}, {0xEA, "^e"}, {0xEE, "^i"}, {0xF4, "^o"}, {0xFB, "^u"},
                                                                      {0xC2, "^A"}, {0xCA, "^E"}, {0xCE, "^I"}, {0xD4, "^O"}, {0xDB, "^U"}};
            const char* keys = nullptr;
            for (const auto& [accent, text] : accents) if (accent == c) keys = text;
            if (keys) math.type(keys);
            else if (c < 128) math.type(std::string(1, (char)c));
            else {
                char text[5] = "";
                ImTextCharToUtf8(text, c);
                if (symbolsToLatex(text) != text) math.insert(text);     // such as Ï
            }
        }
    }
    if (pressed(ImGuiKey_LeftArrow)) math.left(shift);
    if (pressed(ImGuiKey_RightArrow)) math.right(shift);
    if (pressed(ImGuiKey_Home)) math.home(shift);
    if (pressed(ImGuiKey_End)) math.end(shift);
    if (pressed(ImGuiKey_Tab)) math.tab(shift);
    if (pressed(ImGuiKey_UpArrow) && !math.up()) action = Key::Up;
    if (pressed(ImGuiKey_DownArrow) && !math.down()) action = Key::Down;
    if (pressed(ImGuiKey_Delete)) math.remove();
    if (pressed(ImGuiKey_Backspace)) { if (math.empty()) action = Key::Delete; else math.backspace(); }
    if (pressed(ImGuiKey_Enter) || pressed(ImGuiKey_KeypadEnter)) action = Key::Enter;
    if (before.block != math.cursor().block || before.at != math.cursor().at || !io.InputQueueCharacters.empty()) caretTime_ = ImGui::GetTime();
    return action;
}

// Button with a formula. A width of 0 is the one of the formula
bool UI::mathButton(const char* latex, float width) {
    MathField math(latex);
    const MathView view = mathView();
    view.layout(math, formulaSize() * 0.86f);
    const MathBlock& b = math.root();
    ImGui::PushID(latex);
    const ImVec2 p = ImGui::GetCursorScreenPos(), size = {width > 0 ? width : b.width + 14 * scale_, width > 0 ? 44 * scale_ : ImGui::GetFrameHeight()};
    const bool clicked = ImGui::Button("##button", size);
    view.draw(ImGui::GetWindowDrawList(), math, {p.x + (size.x - b.width) / 2, p.y + (size.y + b.ascent - b.descent) / 2});
    ImGui::PopID();
    return clicked;
}

void UI::functionsPopup() {
    // Beside the list, so it does not cover the expression
    ImGui::SetNextWindowPos({area_.x + 8 * scale_, popupY_}, ImGuiCond_Appearing);
    if (!ImGui::BeginPopup("functions")) return;
    ImGui::TextDisabled("Click to add it to the expression");
    struct Item { const char* latex; const char* keys; };      // what the button shows, and what it types
    static const std::pair<const char*, std::vector<Item>> groups[] = {
        {"Formulas", {{"\\frac{ }{ }", "/"}, {"x^{ }", "^"}, {"x_{ }", "_"}, {"\\sqrt{ }", "sqrt"}, {"\\sqrt[ ]{ }", "nthroot"}, {"\\left| \\right|", "|"},
                      {"\\sum_{ }^{ }", "sum"}, {"\\prod_{ }^{ }", "prod"}, {"\\int_{ }^{ }", "int"}, {"\\frac{d}{dx}", "\\frac{d}{dx}"}, {"\\operatorname{stem}", "stem"}, {"\\log_{ }", "log_"}, {"n!", "!"}, {"\\left\\{ \\right\\}", "{"}}},
        {"Variables and constants", {{"x", "x"}, {"y", "y"}, {"z", "z"}, {"\\pi", "pi"}, {"e", "e"}, {"j", "j"},
                      {"\\theta", "theta"}, {"\\omega", "omega"}, {"\\phi", "phi"}, {"\\rho", "rho"}, {"\\infty", "infty"}, {"\\tau", "tau"}, {"\\alpha", "alpha"}, {"\\beta", "beta"}}},
        {"Complex numbers", {{"\\operatorname{re}", "re("}, {"\\operatorname{im}", "im("}, {"\\operatorname{abs}", "abs("}, {"\\arg", "arg("}, {"\\operatorname{conj}", "conj("}}},
        {"Functions", {{"\\sin", "sin("}, {"\\cos", "cos("}, {"\\tan", "tan("}, {"\\arcsin", "arcsin("}, {"\\arccos", "arccos("}, {"\\arctan", "arctan("},
                      {"\\sinh", "sinh("}, {"\\cosh", "cosh("}, {"\\tanh", "tanh("}, {"\\exp", "exp("}, {"\\ln", "ln("}, {"\\log", "log("},
                      {"\\operatorname{floor}", "floor("}, {"\\operatorname{ceil}", "ceil("}, {"\\operatorname{round}", "round("},
                      {"\\operatorname{sign}", "sign("}, {"\\operatorname{mod}", "mod("}, {"\\min", "min("}, {"\\max", "max("}, {"\\operatorname{erf}", "erf("}, {"\\operatorname{Si}", "Si("}, {"\\operatorname{Ci}", "Ci("}, {"\\operatorname{Ei}", "Ei("},
                      {"\\operatorname{sinc}", "sinc("}, {"\\operatorname{rect}", "rect("}, {"\\operatorname{step}", "step("}, {"\\delta\\left(t\\right)", "delta("}, {"\\delta\\left[n\\right]", "delta["}}},
        {"Special functions, with their order first", {{"\\operatorname{legendre}", "legendre("}, {"\\operatorname{hermite}", "hermite("}, {"\\operatorname{laguerre}", "laguerre("}, {"\\operatorname{chebyshev}", "chebyshev("},
                      {"\\operatorname{besselJ}", "besselJ("}, {"\\operatorname{besselY}", "besselY("}, {"\\operatorname{besselI}", "besselI("}, {"\\operatorname{besselK}", "besselK("}}},
        {"Vectors and matrices", {{"\\begin{bmatrix} & \\\\ & \\end{bmatrix}", "["}, {"\\operatorname{dot}", "dot("}, {"\\operatorname{cross}", "cross("}, {"\\operatorname{norm}", "norm("}, {"\\operatorname{unit}", "unit("},
                      {"\\det", "det("}, {"\\operatorname{inv}", "inv("}, {"\\operatorname{trace}", "trace("}, {"\\operatorname{rank}", "rank("}, {"\\operatorname{rref}", "rref("}, {"\\operatorname{solve}", "solve("},
                      {"\\operatorname{expm}", "expm("}}},
        {"Transforms and residues", {{"\\operatorname{laplace}", "laplace("}, {"\\operatorname{invlaplace}", "invlaplace("}, {"\\operatorname{fourier}", "fourier("}, {"\\operatorname{invfourier}", "invfourier("},
                      {"\\operatorname{residue}", "residue("}, {"\\oint_{\\left|z\\right|=1}", "oint_(|z|=1) "}}},
        {"Several variables", {{"\\operatorname{grad}", "grad("}, {"\\operatorname{div}", "div("}, {"\\operatorname{curl}", "curl("}, {"\\frac{\\partial}{\\partial x}", "\\frac{\\partial}{\\partial x}"},
                      {"\\iint_{ }", "iint"}, {"\\iiint_{ }", "iiint"}, {"\\oint_{ }", "oint"}, {"\\oiint_{ }", "oiint"}}},
        {"Longer names", {{"\\operatorname{eigenvalues}", "eigenvalues("}, {"\\operatorname{laplacian}", "laplacian("}, {"\\operatorname{lagrange}", "lagrange("}, {"\\operatorname{extrema}", "extrema("}}},
        {"Colors", {{"\\operatorname{rgb}", "rgb("}, {"\\operatorname{hsv}", "hsv("}, {"\\operatorname{okhsv}", "okhsv("}, {"\\operatorname{oklab}", "oklab("}, {"\\operatorname{oklch}", "oklch("}}},
        {"Elliptic integrals", {{"\\operatorname{ellipK}", "ellipK("}, {"\\operatorname{ellipE}", "ellipE("}, {"\\operatorname{ellipF}", "ellipF("}, {"\\operatorname{ellipPi}", "ellipPi("}}},
        {"Signs", {{"=", "="}, {"<", "<"}, {">", ">"}, {"\\le", "<="}, {"\\ge", ">="}, {"\\cdot", "*"}, {":", ":"}, {",", ","}}},
    };
    for (const auto& [name, items] : groups) {
        ImGui::SeparatorText(name);
        int column = 0;
        for (const Item& item : items) {
            const bool wide = !std::strcmp(name, "Longer names");
            if (column++ % (wide ? 3 : 6)) ImGui::SameLine(0, 5 * scale_);
            if (mathButton(item.latex, (wide ? 137 : 66) * scale_)) insert(item.keys);
        }
    }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
}

void UI::examplesPopup() {
    ImGui::SetNextWindowPos({popupX_, popupY_}, ImGuiCond_Appearing);
    if (!ImGui::BeginPopup("examples")) return;
    // The mode that is open goes first
    for (int k = 0; k < 5; k++) {
        const int m = k == 0 ? mode() : k <= mode() ? k - 1 : k;
        ImGui::SeparatorText(m == Antennas ? "Antennas" : m == Equations ? "Equations in time" : m == Magnetic ? "Magnetic field" : m == Space ? "3D" : "2D");
        ImGui::PushID(m);
        const auto names = exampleNames(m);
        for (int i = 0; i < (int)names.size(); i++)
            if (ImGui::MenuItem(names[i].c_str())) loadExample(m, i);
        ImGui::PopID();
    }
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
}

void UI::helpPopup() {
    ImGui::SetNextWindowSize({500 * scale_, 0});
    if (!ImGui::BeginPopup("help")) return;
    auto table = [](const char* title, std::vector<std::pair<const char*, const char*>> rows) {
        ImGui::SeparatorText(title);
        if (ImGui::BeginTable(title, 2, ImGuiTableFlags_SizingStretchProp)) {
            for (const auto& [a, b] : rows) {
                ImGui::TableNextColumn(); ImGui::TextUnformatted(a);
                ImGui::TableNextColumn(); ImGui::TextDisabled("%s", b);
            }
            ImGui::EndTable();
        }
    };
    table("What you can write", {
        {"y = x^2", "A curve"}, {"f(x) = 2x + 1", "A function to use in other lines"},
        {"a = 2", "A slider"}, {"x^2 + y^2 = 9", "Any equation with x and y"},
        {"y < x", "A region"}, {"y = x^2 {0 < x < 5}", "Only a part of it"}, {"y = {x < 0: -x, x}", "A function with pieces"},
        {"a = 2 {0 <= a <= 5}", "A slider with its limits"}, {"z = x*y", "A surface, in 3D"}, {"x^2 + y^2 + z^2 = 9", "Any equation, in 3D"}});
    table("Other coordinates", {
        {"r = 1 + cos(theta)", "Polar. Also r < 2, r^2 = 9cos(2theta)"}, {"(cos(t), sin(t))", "A curve with a parameter"}, {"(1, 2)", "A point. It can be dragged"},
        {"r = 1 + z/3, z = r cos(theta)", "Cylindrical, in 3D"}, {"rho = 2 + cos(3theta)", "Spherical. phi is the angle from the z axis"},
        {"(cos(t), sin(t), t/5)", "A curve, in 3D"}, {"(u, v, u v)", "A surface, in 3D"}});
    table("Vectors, matrices and several variables", {
        {"(-y, x), (x, y, z)", "A vector field, in 2D or 3D"}, {"[1, 2; 3, 4]", "A matrix. The comma adds a column and ; a row"}, {"grad(f), div(F), curl(F)", "Also laplacian(f)"},
        {"oint_C F * dr", "A line integral, with C = (cos(t), sin(t))"}, {"iint_S F * dS", "The flux through a surface S = (u, v, u v)"}, {"iint_(x^2+y^2<4) x^2 dA", "A double integral in a region"},
        {"lagrange(x y, x^2+y^2=8)", "Extremes with a restriction. Also extrema(f)"}});
    table("Equations in time (Simulate)", {
        {"x'' = -4x", "Ordinary. Below it are its values at t = 0"}, {"E = x'^2/2 + 2x^2", "Something calculated from it"}, {"(sin(a), -cos(a)), then Plane", "A point that moves. Also with 3 parts"},
        {"u_t = 0.1 u_xx", "Heat in a rod, along x"}, {"u_tt = c^2 u_xx", "A wave. Its ends can have a value, a slope or be joined"}, {"u_t = \\nabla^2 u", "In 1D, 2D or 3D. Also u_xx + u_yy"}});
    table("Magnetic field of wires", {
        {"(3cos(t), 3sin(t), 0)", "A wire. Below it are its current and its direction"}, {"5cos(a)", "The current can use sliders, such as a"}, {"(0, 0, t) {-infty < t < infty}", "A wire without end"},
        {"(0, 0, 1)", "The field at a point"}, {"Wire, then Probe", "The curve measures the field along it"}});
    table("Antennas", {
        {"(0, 0, t) {-2.5 < t < 2.5}", "A wire, with a source in its middle"}, {"Source, then No source", "A wire that only reflects, as in a Yagi"}, {"V = e^(-j pi/2)", "A source that is behind the others"},
        {"Wires that touch", "They are joined there"}, {"(10, 0, 0)", "The field at a point"}});
    table("Transforms and residues", {
        {"F(s) = laplace(f)", "The transform of a line f(t). Also laplace(sin(3t))"}, {"y = invlaplace(1/(s^2+1))", "Its inverse, for t > 0"}, {"laplace(f(x), x, p)", "With other letters: from x to p"},
        {"fourier(f), invfourier(F)", "From t to w with e^(-jwt), and back"}, {"residue(e^z/z^3, z = 0)", "The residue at a pole"},
        {"oint_(|z-1| = 2) f(z) dz", "Around a circle. Also oint_C, with C = (3cos(t), 2sin(t))"}});
    table("Formulas are drawn while you type", {
        {"/  ^  _", "Fraction, exponent, subscript"}, {"sqrt  sum  prod  int  pi", "Change into their symbols"},
        {"Right or Tab", "Leave a fraction, exponent or root"}, {"Up and Down", "Move between the parts"},
        {"sum, then 1, Right, 9, Right", "A sum from n = 1 to 9"}, {"int, 0, Right, 1, Right, t dt", "An integral"},
        {"d/dx, Right, sin(x)", "A derivative. Also f'(x)"}, {"int x dx", "An integral without limits"}, {"delta(t), delta[n]", "The delta of Dirac, and the discrete one"}, {"infty", "Infinity, for the limits of an integral"},
        {"stem", "Like sum, but draws each value"}});
    table("Complex numbers", {
        {"j", "Imaginary unit: sqrt(-1) = j"}, {"w = 3 + 4j", "A complex number"}, {"|w|, arg(w), re(w), im(w)", "Its parts"}});
    table("Lines of the list", {
        {"Click its icon", "Show or hide it"}, {"Hold its icon, or right click it", "Color, opacity, width, dashes"}, {"Drag its icon", "Move it to another place"},
        {"Click a limit of a slider", "Change its limits and its step"}, {"C = rgb(86, 101, 179)", "A color. Also hsv, okhsv, oklab, oklch"}, {"C = hsv(40 x, 1, 1)", "A color that changes with x"}});
    table("Mouse", {{"Drag", "Move in 2D, turn in 3D"}, {"Shift + drag an axis", "Change the scale of that axis"}, {"Shift + drag", "Change both scales"}, {"Wheel", "Zoom"}, {"Point at a curve", "See its coordinates"}, {"Click a curve", "Select it, to see its points of interest"}, {"Click a point", "Keep its coordinates"}});
    table("Keyboard", {{"Enter", "New expression"}, {"Ctrl + Z, Ctrl + Y", "Undo and redo any change of the list"}, {"Ctrl + C, X, V", "Clipboard. It copies LaTeX"}, {"Backspace", "Delete an empty line"}});
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) ImGui::CloseCurrentPopup();
    ImGui::EndPopup();
}

void UI::toolbar() {
    const Theme& t = theme_;
    const float margin = 12 * scale_;
    const ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_AlwaysAutoResize |
                                   ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoSavedSettings;
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {0, 0});
    if (!panelOpen) {
        ImGui::SetNextWindowPos({margin, margin});
        ImGui::Begin("##open", nullptr, flags);
        if (ImGui::Button(">>")) panelOpen = true;
        tooltip("Show the list");
        ImGui::End();
    }

    // 2D | 3D
    // In a small window it is narrower, and next to the buttons of the right side
    const float space = area_.width - 3 * margin - ImGui::GetFrameHeight() - 4 * scale_, narrow = std::clamp((space - 76 * scale_) / 2, 34 * scale_, 58 * scale_);
    const float wide = std::clamp(space - 2 * narrow, 76 * scale_, 88 * scale_), whole = 2 * narrow + wide + 4 * scale_;
    ImGui::SetNextWindowPos({area_.x + std::max(std::min((area_.width - whole) * 0.5f, margin + space + 4 * scale_ - whole), 0.0f), margin});
    ImGui::Begin("##mode", nullptr, flags);
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, {2 * scale_, 0});
    for (const int m : {Flat, Space, Magnetic}) {
        if (m) ImGui::SameLine();
        const bool selected = m == Magnetic ? mode() >= Magnetic : mode() == m;
        if (selected) {
            const ImVec4 c = vec(t.palette[settings.accent]);
            ImGui::PushStyleColor(ImGuiCol_Button, c);
            ImGui::PushStyleColor(ImGuiCol_ButtonHovered, c);
            ImGui::PushStyleColor(ImGuiCol_Text, t.dark ? vec(t.border) : ImVec4(1, 1, 1, 1));
        }
        if (ImGui::Button(m == Magnetic ? "Simulate" : m == Space ? "3D" : "2D", {m == Magnetic ? wide : narrow, 0}) && !(m == Magnetic && selected)) setMode(m == Magnetic ? lastSimulation_ : m);
        if (m == Magnetic) tooltip("Differential equations that evolve in time, the magnetic field of wires, and antennas");
        if (selected) ImGui::PopStyleColor(3);
    }
    ImGui::PopStyleVar();
    ImGui::End();

    ImGui::SetNextWindowPos({area_.x + area_.width - margin, margin}, 0, {1, 0});
    ImGui::Begin("##view", nullptr, flags);
    const float size = ImGui::GetFrameHeight();
    auto zoom = [&](double factor) {
        if (graph.is3D) view3D.range = std::clamp(view3D.range * factor, 1e-3, 1e6);
        else view2D.zoom(factor, view2D.center);
    };
    if (ImGui::Button("+", {size, size})) zoom(0.8);
    tooltip("Zoom in");
    if (ImGui::Button("-", {size, size})) zoom(1.25);
    tooltip("Zoom out");
    if (!graph.is3D && std::fabs(view2D.unitsPerPixel.x / view2D.unitsPerPixel.y - 1) > 1e-9) {
        ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {0, 6 * scale_});
        if (ImGui::Button("1:1", {size, size})) view2D.unitsPerPixel = glm::dvec2(std::sqrt(view2D.unitsPerPixel.x * view2D.unitsPerPixel.y));
        ImGui::PopStyleVar();
        tooltip("The same scale in both axes");
    }
    const ImVec2 p = ImGui::GetCursorScreenPos();
    if (ImGui::Button("##home", {size, size})) resetView();
    tooltip("Back to the start");
    ImDrawList* list = ImGui::GetWindowDrawList();
    const ImVec2 c = {p.x + size / 2, p.y + size / 2};
    const float r = 7 * scale_;
    list->AddTriangleFilled({c.x - r, c.y}, {c.x + r, c.y}, {c.x, c.y - r}, color(t.text));
    list->AddRectFilled({c.x - r * 0.65f, c.y}, {c.x + r * 0.65f, c.y + r * 0.85f}, color(t.text));
    const ImVec2 q = ImGui::GetCursorScreenPos();
    if (ImGui::Button("##settings", {size, size})) settingsOpen = !settingsOpen;
    tooltip("Settings (Ctrl + ,)");
    const ImVec2 m = {q.x + size / 2, q.y + size / 2};
    for (int i = 0; i < 8; i++) {
        const float angle = i * 0.785398f, dx = std::cos(angle), dy = std::sin(angle);
        list->AddLine({m.x + dx * r * 0.6f, m.y + dy * r * 0.6f}, {m.x + dx * r * 1.15f, m.y + dy * r * 1.15f}, color(t.text), 3 * scale_);
    }
    list->AddCircle(m, r * 0.62f, color(t.text), 0, 2.6f * scale_);
    ImGui::End();

    if (!shaderError.empty()) {
        ImGui::SetNextWindowPos({area_.x + margin, area_.height - margin}, 0, {0, 1});
        ImGui::Begin("##error", nullptr, flags & ~ImGuiWindowFlags_NoBackground);
        ImGui::PushTextWrapPos(area_.width * 0.7f);
        ImGui::TextUnformatted(("The graphics card could not draw " + shaderError).c_str());
        ImGui::PopTextWrapPos();
        ImGui::End();
    }
    ImGui::PopStyleVar();
}

// What Shift and drag changes at this place: near an axis only that one
UI::Scaling UI::scalingAt(glm::dvec2 mouse) const {
    const glm::dvec2 low(area_.x, 0), high(area_.x + area_.width, area_.height);
    // An axis outside of the screen has its numbers at the border
    const glm::dvec2 d = glm::abs(mouse - glm::clamp(view2D.toPixel({0, 0}, area_), low, high));
    if (std::min(d.x, d.y) > 34 * scale_) return Scaling::Both;
    return d.y <= d.x ? Scaling::X : Scaling::Y;
}

// The point that was taken follows the mouse, and the origin does not move
void UI::scaleAxes(glm::dvec2 mouse) {
    const double least = 8 * scale_, smallest = view2D.precision * std::max({1.0, std::fabs(view2D.center.x), std::fabs(view2D.center.y)});
    const glm::dvec2 middle(area_.x + area_.width * 0.5, area_.height * 0.5), start = grabbed_, now = mouse - pivotPixel_;
    glm::dvec2 factor(1);
    for (int k = 0; k < 2; k++) {
        const double side = start[k] < 0 ? -1 : 1;
        if (scaling_ == (k ? Scaling::Y : Scaling::X)) factor[k] = std::max(start[k] * side, least) / std::max(now[k] * side, least);
    }
    if (scaling_ == Scaling::Both) factor = glm::dvec2(std::max(glm::length(start), least) / std::max(glm::length(now), least));
    view2D.unitsPerPixel = glm::clamp(startUnits_ * factor, smallest, 1e12);
    view2D.center = pivot_ + (middle - pivotPixel_) * view2D.unitsPerPixel * glm::dvec2(1, -1);
}

void UI::mouse() {
    const ImGuiIO& io = ImGui::GetIO();
    const bool inside = !io.WantCaptureMouse && io.MousePos.x >= area_.x;
    // A point of the list moves instead of the graph
    if (inside && !graph.is3D && !io.KeyShift && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        double distance = 14 * scale_;
        for (const Expression& e : graph.expressions) {
            if (e.kind != Kind::Point || !e.visible || !e.shape->flat() || !(Graph::movable(graph, e, 0) || Graph::movable(graph, e, 1))) continue;
            const glm::dvec2 p = view2D.toPixel(glm::dvec2(e.place), area_), mouse(io.MousePos.x, io.MousePos.y);
            if (const double d = glm::distance(p, mouse); d < distance) { distance = d; movingPoint_ = e.id; grabbed_ = p - mouse; }
        }
    }
    if (movingPoint_ && ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
        if (io.MouseDelta.x != 0 || io.MouseDelta.y != 0)
            for (Expression& e : graph.expressions) if (e.id == movingPoint_ && e.kind == Kind::Point) {
                graph.moveTo(e, view2D.toGraph(glm::dvec2(io.MousePos.x, io.MousePos.y) + grabbed_, area_), view2D.unitsPerPixel);
                changed_ = true;
                break;
            }
    } else if (inside && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        dragging_ = true;
        if (!graph.is3D && io.KeyShift) {
            const glm::dvec2 mouse(io.MousePos.x, io.MousePos.y), origin = view2D.toPixel({0, 0}, area_);
            scaling_ = scalingAt(mouse);
            startUnits_ = view2D.unitsPerPixel;
            for (int k = 0; k < 2; k++) {               // without the origin on the screen, its center
                const double low = k ? 0 : area_.x, size = k ? area_.height : area_.width;
                pivotPixel_[k] = origin[k] >= low && origin[k] <= low + size ? origin[k] : low + size * 0.5;
            }
            pivot_ = view2D.toGraph(pivotPixel_, area_);
            grabbed_ = mouse - pivotPixel_;
        }
    }
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left) || graph.is3D) scaling_ = Scaling::None;
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) dragging_ = false;
    // The numbers of the graphics card have 7 digits. Curves far from the origin are calculated by the processor
    view2D.precision = 1e-12;
    for (const Expression& e : graph.expressions) if (e.kind == Kind::Implicit && e.visible) view2D.precision = 1e-6;
    if (const Scaling s = dragging_ ? scaling_ : !graph.is3D && inside && io.KeyShift ? scalingAt({io.MousePos.x, io.MousePos.y}) : Scaling::None; s != Scaling::None)
        ImGui::SetMouseCursor(s == Scaling::X ? ImGuiMouseCursor_ResizeEW : s == Scaling::Y ? ImGuiMouseCursor_ResizeNS : ImGuiMouseCursor_ResizeNESW);
    if (dragging_ && scaling_ != Scaling::None) scaleAxes({io.MousePos.x, io.MousePos.y});
    else if (dragging_) {
        if (graph.is3D) {
            view3D.yaw = std::remainder(view3D.yaw - io.MouseDelta.x * 0.35 * settings.turnSpeed / scale_, 360.0);
            view3D.pitch = std::clamp(view3D.pitch + io.MouseDelta.y * 0.35 * settings.turnSpeed / scale_, -89.0, 89.0);
        } else {
            view2D.center.x -= io.MouseDelta.x * view2D.unitsPerPixel.x;
            view2D.center.y += io.MouseDelta.y * view2D.unitsPerPixel.y;
        }
    }
    if (inside && io.MouseWheel != 0) {
        const double factor = std::pow(1.15, (settings.invertWheel ? 1 : -1) * io.MouseWheel * settings.zoomSpeed);
        if (graph.is3D) view3D.range = std::clamp(view3D.range * factor, 1e-3, 1e6);
        else view2D.zoom(factor, view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_));
    }
}

void UI::labels2D() {
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const float right = (float)(area_.x + area_.width), bottom = (float)area_.height, gap = 5 * scale_;
    const double stepX = niceStep(settings.gridSpacing * dpi_ * view2D.unitsPerPixel.x), stepY = niceStep(settings.gridSpacing * dpi_ * view2D.unitsPerPixel.y);
    const glm::dvec2 low = view2D.toGraph({area_.x, bottom}, area_), high = view2D.toGraph({right, 0}, area_);
    const glm::dvec2 origin = view2D.toPixel({0, 0}, area_);

    auto text = [&](double v, double step) {
        // Enough digits to tell apart two consecutive numbers
        const double size = std::max(std::fabs(v), step);
        char s[64];
        if (size >= 1e6 || step < 1e-5) std::snprintf(s, sizeof s, "%.*g", (int)std::ceil(std::log10(size / step)) + 2, v);
        else std::snprintf(s, sizeof s, "%.*f", std::max(0, (int)std::ceil(-std::log10(step) - 1e-9)), v);
        return std::string(s);
    };
    const float height = ImGui::GetFontSize();
    const float y = std::clamp((float)origin.y + gap, gap, bottom - height - gap);
    if (settings.numbers) for (double i = std::ceil(low.x / stepX); i * stepX <= high.x; i++) {
        if (i == 0) continue;
        const std::string s = text(i * stepX, stepX);
        const float w = ImGui::CalcTextSize(s.c_str()).x, px = (float)view2D.toPixel({i * stepX, 0}, area_).x;
        if (px - w / 2 > area_.x + gap && px + w / 2 < right - gap) label(list, {px - w / 2, y}, s, t);
    }
    if (settings.numbers) for (double i = std::ceil(low.y / stepY); i * stepY <= high.y; i++) {
        if (i == 0) continue;
        const std::string s = text(i * stepY, stepY);
        const float w = ImGui::CalcTextSize(s.c_str()).x, py = (float)view2D.toPixel({0, i * stepY}, area_).y;
        const float x = std::clamp((float)origin.x - w - gap, area_.x + gap, right - w - gap);
        if (py > height && py < bottom - height) label(list, {x, py - height / 2}, s, t);
    }
    if (settings.numbers && origin.x > area_.x + 20 * scale_ && origin.x < right && origin.y > 0 && origin.y < bottom - height)
        label(list, {(float)origin.x - ImGui::CalcTextSize("0").x - gap, (float)origin.y + gap}, "0", t);

    const ImGuiIO& io = ImGui::GetIO();
    // Stems: a line from the axis and a point for each value
    const Expression* best = nullptr;
    double bestDistance = 14 * scale_, bestY = 0, bestX = 0;
    list->PushClipRect({(float)area_.x, 0}, {right, bottom});
    for (const Expression& e : graph.expressions) {
        if ((e.kind != Kind::Stem && e.impulses.empty()) || !e.visible) continue;
        const ImU32 c = color(colorOf(e, t), e.opacity);
        const float thick = (e.lineWidth < 0 ? settings.lineWidth : e.lineWidth) * dpi_;
        if (thick <= 0) continue;
        for (const auto& [place, area] : e.impulses) {   // deltas: arrows from the axis, as high as their area
            const bool up = e.kind == Kind::CurveY;
            const glm::dvec2 at = up ? glm::dvec2(place, area) : glm::dvec2(area, place), foot = up ? glm::dvec2(place, 0) : glm::dvec2(0, place);
            const glm::dvec2 p = glm::clamp(view2D.toPixel(at, area_), -1e5, 1e5), q = glm::clamp(view2D.toPixel(foot, area_), -1e5, 1e5);
            const double length = glm::distance(p, q);
            if (length < 0.5) continue;
            const glm::dvec2 way = (p - q) / length, side = {-way.y, way.x};
            const double head = std::min(length, 5.0 * thick + 3 * scale_), half = head * 0.42;
            const glm::dvec2 neck = p - way * head;
            const auto vec = [](glm::dvec2 v) { return ImVec2((float)v.x, (float)v.y); };
            if (length > head) styledLine(list, {vec(q), vec(neck + way)}, c, thick, dashOf(e));
            list->AddTriangleFilled(vec(p), vec(neck + side * half), vec(neck - side * half), c);
            const double d = std::hypot(io.MousePos.x - p.x, io.MousePos.y - p.y);
            if (d < bestDistance) { best = &e; bestDistance = d; bestX = at.x; bestY = at.y; }
        }
        for (const auto& [x, y] : e.points) {
            if (!std::isfinite(y)) continue;
            const glm::dvec2 p = glm::clamp(view2D.toPixel({x, y}, area_), -1e5, 1e5);
            const ImVec2 tip = {(float)p.x, (float)p.y};
            if (e.style.lines) styledLine(list, {{tip.x, (float)std::clamp(origin.y, -1e5, 1e5)}, tip}, c, thick * 0.8f, dashOf(e));
            list->AddCircleFilled(tip, thick * 1.7f, c);
            const double d = std::hypot(io.MousePos.x - p.x, io.MousePos.y - p.y);
            if (d < bestDistance) { best = &e; bestDistance = d; bestX = x; bestY = y; }
        }
    }
    list->PopClipRect();

    // Coordinates of the curve under the mouse
    interestingPoints();
    points2D();
    if (!settings.trace || overPoint_) return;
    if (io.WantCaptureMouse || dragging_ || io.MousePos.x < area_.x) return;
    const glm::dvec2 m = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_);
    Values values = graph.constants;
    values["x"] = m.x;
    for (const Expression& e : graph.expressions) {
        if (e.kind != Kind::CurveY || !e.visible) continue;
        Budget budget(300000);                         // in each frame
        const double v = evaluate(e.function, values, graph.functions);
        const double d = std::fabs(v - m.y) / view2D.unitsPerPixel.y;
        if (std::isfinite(v) && d < bestDistance) { best = &e; bestDistance = d; bestX = m.x; bestY = v; }
    }
    for (const Expression& e : graph.expressions) {
        glm::dvec2 place;
        if (e.kind == Kind::Curve && e.visible && e.style.lines && traceShape(e, {io.MousePos.x, io.MousePos.y}, bestDistance, place)) { best = &e; bestX = place.x; bestY = place.y; }
    }
    if (best) pointLabel(list, {bestX, bestY}, colorOf(*best, t), false);
}

// Coordinates next to a point. The exact ones have more digits, without the zeros at the end
void UI::pointLabel(ImDrawList* list, glm::dvec2 point, glm::vec3 tint, bool exact) {
    const Theme& t = theme_;
    const float right = (float)(area_.x + area_.width);
    const glm::dvec2 p = view2D.toPixel(point, area_);
    const ImVec2 c = {(float)p.x, (float)p.y};
    list->AddCircleFilled(c, 6 * scale_, color(t.background()));
    list->AddCircleFilled(c, 4.5f * scale_, color(tint));
    auto text = [&](double value, double pixel) {
        char s[64];
        std::snprintf(s, sizeof s, "%.*f", std::clamp((int)std::ceil(-std::log10(pixel)) + (exact ? 2 : 0), 0, 14), value);
        std::string number = s;
        if (exact && number.find('.') != std::string::npos) {
            number.erase(number.find_last_not_of('0') + 1);
            if (number.back() == '.') number.pop_back();
        }
        return number == "-0" ? "0" : number;
    };
    const std::string s = "(" + text(point.x, view2D.unitsPerPixel.x) + ", " + text(point.y, view2D.unitsPerPixel.y) + ")";
    const ImVec2 size = ImGui::CalcTextSize(s.c_str());
    const ImVec2 a = {std::min(c.x + 12 * scale_, right - size.x - 14 * scale_), std::max(c.y - size.y - 16 * scale_, 4.0f)};
    list->AddRectFilled(a, {a.x + size.x + 12 * scale_, a.y + size.y + 6 * scale_}, color(tint), 5 * scale_);
    list->AddText({a.x + 6 * scale_, a.y + 3 * scale_}, t.dark ? IM_COL32(15, 17, 20, 255) : IM_COL32_WHITE, s.c_str());
}

bool UI::traceShape(const Expression& e, glm::dvec2 mouse, double& distance, glm::dvec2& place) const {
    if (e.kind != Kind::Curve || !e.shape->flat()) return false;
    const glm::dvec2 far = glm::abs(view2D.center) + glm::dvec2(area_.width, area_.height) * 0.5 * view2D.unitsPerPixel;
    const Shape::Parameter& p = e.shape->parameters[0];
    double low = p.from(glm::length(far)), high = p.to(glm::length(far));
    const int count = 1500;
    bool found = false;
    try {
        Budget budget(1500000);
        // All the curve, and then the parts beside the nearest point
        for (int level = 0; level < 3; level++) {
            const int n = level ? 60 : count;
            std::vector<double> t(n + 1);
            for (int i = 0; i <= n; i++) t[i] = low + (high - low) * i / n;
            const double* values[] = {t.data()};
            const std::vector<glm::dvec3> points = e.shape->run(values, t.size());
            double best = 1e300, at = 0;
            for (int i = 0; i <= n; i++) if (const double d = glm::distance(view2D.toPixel(glm::dvec2(points[i]), area_), mouse); d < best) {
                best = d; at = t[i];
                if (d < distance) { distance = d; place = glm::dvec2(points[i]); found = true; }
            }
            if (best > 1e299) return found;
            const double step = (high - low) / n;
            low = at - step; high = at + step;
            low = std::max(low, p.from(glm::length(far))); high = std::min(high, p.to(glm::length(far)));
        }
    } catch (const TooHeavy&) {}
    return found;
}

// The points of the list. The ones with numbers or sliders can be moved
void UI::points2D() {
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const ImGuiIO& io = ImGui::GetIO();
    const glm::dvec2 mouse(io.MousePos.x, io.MousePos.y);
    const bool inside = !io.WantCaptureMouse && io.MousePos.x >= area_.x;
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) movingPoint_ = 0;
    Expression* near = nullptr;
    double distance = 14 * scale_;
    list->PushClipRect({(float)area_.x, 0}, {(float)(area_.x + area_.width), (float)area_.height});
    const Expression* over = nullptr;
    glm::dvec2 extreme(0);
    double closest = 12 * scale_;
    for (const Expression& e : graph.expressions) if (e.kind == Kind::Extremes && e.visible) for (const Expression::Found& x : e.extremes) {
        const float thick = (e.lineWidth < 0 ? settings.lineWidth : e.lineWidth) * dpi_;
        const glm::dvec2 p = glm::clamp(view2D.toPixel(glm::dvec2(x.place), area_), -1e5, 1e5);
        list->AddCircleFilled({(float)p.x, (float)p.y}, thick * 1.9f, color(colorOf(e, theme_), e.opacity));
        if (const double d = glm::distance(p, mouse); inside && !dragging_ && d < closest) { closest = d; over = &e; extreme = glm::dvec2(x.place); }
    }
    if (over) pointLabel(list, extreme, colorOf(*over, theme_), true);
    for (Expression& e : graph.expressions) {
        if (e.kind != Kind::Point || !e.visible || !e.shape->flat() || !std::isfinite(e.place.x)) continue;
        const float thick = (e.lineWidth < 0 ? settings.lineWidth : e.lineWidth) * dpi_;
        const glm::dvec2 p = glm::clamp(view2D.toPixel(glm::dvec2(e.place), area_), -1e5, 1e5);
        const double d = glm::distance(p, mouse);
        if (inside && !dragging_ && d < distance) { near = &e; distance = d; }
        const bool moves = Graph::movable(graph, e, 0) || Graph::movable(graph, e, 1);
        const ImVec2 c = {(float)p.x, (float)p.y};
        if (moves) list->AddCircleFilled(c, thick * 1.9f + 6 * scale_, color(colorOf(e, theme_), movingPoint_ == e.id ? 0.4f : 0.22f * e.opacity));
        list->AddCircleFilled(c, thick * 1.9f, color(colorOf(e, theme_), e.opacity));
    }
    list->PopClipRect();
    for (Expression& e : graph.expressions) if (e.id == movingPoint_) near = &e;
    if (!near) return;
    overPoint_ = true;
    if (Graph::movable(graph, *near, 0) || Graph::movable(graph, *near, 1)) ImGui::SetMouseCursor(ImGuiMouseCursor_Hand);
    pointLabel(list, glm::dvec2(near->place), colorOf(*near, theme_), true);
}

int UI::curveAt(glm::dvec2 mouse) const {
    const double reach = 9 * scale_;
    const glm::dvec2 low = view2D.toGraph(mouse - reach, area_), high = view2D.toGraph(mouse + reach, area_);
    int found = 0;
    double best = reach;
    for (const Expression& e : graph.expressions) {
        if (!e.visible || !e.function || (e.kind != Kind::CurveY && e.kind != Kind::CurveX && e.kind != Kind::Implicit)) continue;
        Budget budget(3000000);
        Values values = graph.constants;
        const int N = 6;
        if (e.kind == Kind::Implicit) {                // the sign changes near the mouse
            int up = 0, down = 0;
            for (int i = 0; i <= N; i++)
                for (int k = 0; k <= N; k++) {
                    values["x"] = glm::mix(low.x, high.x, (double)i / N); values["y"] = glm::mix(low.y, high.y, (double)k / N);
                    const double v = evaluate(e.function, values, graph.functions);
                    up += v >= 0; down += v <= 0;
                }
            if (up && down && best > 0.5 * reach) { found = e.id; best = 0.5 * reach; }
            continue;
        }
        const int along = e.kind == Kind::CurveY ? 0 : 1, across = 1 - along;
        glm::dvec2 before(NAN);
        for (int i = 0; i <= 2 * N; i++) {
            glm::dvec2 p;
            p[along] = glm::mix(low[along], high[along], (double)i / (2 * N));
            values[along ? "y" : "x"] = p[along];
            p[across] = evaluate(e.function, values, graph.functions);
            const glm::dvec2 q = view2D.toPixel(p, area_) - mouse, step = q - before;
            // Distance to the segment between two places, so the steep curves also work
            double d = glm::length(q);
            if (const double l = glm::dot(step, step); std::isfinite(l) && l > 0 && std::fabs(before.y) < 1e4 && std::fabs(q.y) < 1e4)
                d = std::min(d, glm::length(before + std::clamp(-glm::dot(before, step) / l, 0.0, 1.0) * step));
            if (d < best) { best = d; found = e.id; }
            before = q;
        }
    }
    return found;
}

void UI::interestingPoints() {
    const ImGuiIO& io = ImGui::GetIO();
    const glm::dvec2 mouse(io.MousePos.x, io.MousePos.y);
    const bool inside = !io.WantCaptureMouse && io.MousePos.x >= area_.x;
    // A line of the list that is not a curve, such as a slider, does not change the selection
    auto curve = [&](int id) -> const Expression* {
        for (const Expression& e : graph.expressions)
            if (e.id == id && (e.kind == Kind::Loading || (e.function && (e.kind == Kind::CurveY || e.kind == Kind::CurveX || e.kind == Kind::Implicit)))) return &e;
        return nullptr;
    };
    if (chooseCurve_) for (const Expression& e : graph.expressions) if (e.visible && curve(e.id)) { selected_ = e.id; chooseCurve_ = false; break; }
    const int before = selected_;
    overPoint_ = false;
    if (focused_ && curve(focused_)) selected_ = focused_;
    // Without a movement it is a click, and not the start of a drag
    if (inside && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) pressed_ = mouse;
    const bool clicked = inside && ImGui::IsMouseReleased(ImGuiMouseButton_Left) && glm::distance(pressed_, mouse) < 4 * scale_ && !io.KeyShift;
    const double reach = 10 * scale_;
    const InterestingPoint* near = nullptr;
    double distance = reach;
    if (settings.points && inside && scaling_ == Scaling::None)
        for (const InterestingPoint& p : points_.points()) {
            const double d = glm::distance(view2D.toPixel({p.x, p.y}, area_), mouse);
            if (d < distance) { distance = d; near = &p; }
        }
    if (clicked && !near) { selected_ = curveAt(mouse); pinned_.clear(); }
    if (!curve(selected_)) selected_ = 0;
    if (selected_ != before) pinned_.clear();
    const glm::dvec2 low = view2D.toGraph({area_.x, area_.height}, area_), high = view2D.toGraph({area_.x + area_.width, 0}, area_);
    if (clicked && near) {
        const glm::dvec2 p(near->x, near->y);
        const auto old = std::find_if(pinned_.begin(), pinned_.end(), [&](glm::dvec2 q) { return glm::distance(view2D.toPixel(q, area_), view2D.toPixel(p, area_)) < 3; });
        if (old == pinned_.end()) pinned_.push_back(p); else pinned_.erase(old);
    }
    const glm::dvec2 hovered = near ? glm::dvec2(near->x, near->y) : glm::dvec2(NAN);
    points_.update(graph, settings.points ? selected_ : 0, {low.x, low.y, high.x, high.y, view2D.unitsPerPixel.x, view2D.unitsPerPixel.y}, !jobs.empty());
    const Expression* e = curve(selected_);
    if (!e || !settings.points) return;

    ImDrawList* list = ImGui::GetBackgroundDrawList();
    list->PushClipRect({(float)area_.x, 0}, {(float)(area_.x + area_.width), (float)area_.height});
    for (const InterestingPoint& p : points_.points()) {
        const glm::dvec2 c = view2D.toPixel({p.x, p.y}, area_);
        const ImVec2 at = {(float)c.x, (float)c.y};
        list->AddCircleFilled(at, 4.6f * scale_, color(theme_.background()));
        list->AddCircleFilled(at, 3.6f * scale_, color(glm::mix(theme_.numbers(), theme_.background(), 0.15f)));
    }
    // While a slider moves, the coordinates follow their point
    for (glm::dvec2& pin : pinned_) {
        const InterestingPoint* best = nullptr;
        double d = 25 * scale_;
        for (const InterestingPoint& p : points_.points())
            if (const double k = glm::distance(view2D.toPixel({p.x, p.y}, area_), view2D.toPixel(pin, area_)); k < d) { d = k; best = &p; }
        if (!best) continue;
        pin = {best->x, best->y};
        pointLabel(list, pin, colorOf(*e, theme_), true);
    }
    if (near && !dragging_) pointLabel(list, hovered, colorOf(*e, theme_), true);
    list->PopClipRect();
    overPoint_ = near != nullptr;
}

JobPtr UI::jobOf(const Expression& e) const {
    if (e.kind == Kind::Evolution) return simulator_.job();
    const auto it = jobs.find(e.id);
    const JobPtr job = e.kind == Kind::Loading ? e.job : it != jobs.end() ? it->second : nullptr;
    return job && !job->done() ? job : nullptr;
}

bool UI::waiting() const {
    return (graph.magnetic && solver_.job()) || (graph.antenna && antennas_.job()) || std::any_of(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& e) { return jobOf(e) != nullptr; });
}

void UI::labels3D() {
    const Theme& t = theme_;
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    const glm::mat4 mvp = view3D.matrix(area_, settings.fieldOfView);
    auto project = [&](glm::vec3 p) {
        const glm::vec4 c = mvp * glm::vec4(p, 1);
        return ImVec2(area_.x + (c.x / c.w * 0.5f + 0.5f) * area_.width, (0.5f - c.y / c.w * 0.5f) * area_.height);
    };
    const double step = niceStep(view3D.range / 2.5);
    auto centered = [&](glm::vec3 p, const std::string& s) {
        const ImVec2 q = project(p), size = ImGui::CalcTextSize(s.c_str());
        label(list, {q.x - size.x / 2, q.y - size.y / 2}, s, t);
    };
    if (!settings.numbers3D) return;
    // Numbers on the edges of the box that the surfaces do not cover
    const glm::vec3 eye = view3D.eye();
    const float x = eye.x > 0 ? 1.0f : -1.0f, y = eye.y > 0 ? 1.0f : -1.0f, z = eye.z > 0 ? -1.0f : 1.0f;
    const float zx = project({x, -y, 0}).x < project({-x, y, 0}).x ? x : -x, zy = zx == x ? -y : y;
    for (int i = -(int)(view3D.range / step + 1e-6); i * step <= view3D.range * (1 + 1e-6); i++) {
        const float c = (float)(i * step / view3D.range);
        const std::string s = shortNumber(i * step);
        if (std::fabs(c) > 0.93f) continue;
        centered({c, 1.1f * y, z}, s);
        centered({1.1f * x, c, z}, s);
        centered({1.07f * zx, 1.07f * zy, c}, s);
    }
    centered({0, 1.27f * y, z}, "x");
    centered({1.27f * x, 0, z}, "y");
    centered({1.07f * zx, 1.07f * zy, 1.07f}, "z");
}
