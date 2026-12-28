// Formula against numbers: integrals of physics and engineering, calculated in both ways at the same places.
// cmake --build build --target benchmarks. A word after the name of the program shows only the problems that have it.
#include "algebra/symbolic.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>

struct Problem { const char* area; const char* name; const char* text; };

static const Problem PROBLEMS[] = {
    {"Magnetism", "Field in the plane of a ring", "int_0^(2pi) (L^2-L r cos(t-p))/(r^2+L^2-2r L cos(t-p))^(3/2) dt"},
    {"Magnetism", "The same, before simplifying", "int_0^(2pi) (L^2-L r cos(t-p))/((r cos(p)-L cos(t))^2+(r sin(p)-L sin(t))^2)^(3/2) dt"},
    {"Magnetism", "Field of a ring outside of its axis", "int_0^(2pi) (1-r cos(t))/(r^2+z^2+1-2r cos(t))^(3/2) dt"},
    {"Magnetism", "Radial field of a ring", "int_0^(2pi) z cos(t)/(r^2+z^2+1-2r cos(t))^(3/2) dt"},
    {"Magnetism", "Vector potential of a ring", "int_0^(2pi) cos(t)/sqrt(r^2+z^2+1-2r cos(t)) dt"},
    {"Magnetism", "Field of a wire of length 2L", "int_-L^L r/(z^2+r^2)^(3/2) dz"},
    {"Magnetism", "Field of an infinite wire", "int_-infty^infty r/(z^2+r^2)^(3/2) dz"},
    {"Magnetism", "Field in the axis of a solenoid", "int_-L^L R^2/((x-s)^2+R^2)^(3/2) ds"},
    {"Magnetism", "Mutual inductance of two rings", "int_0^pi cos(t)/sqrt(a^2+b^2+z^2-2a b cos(t)) dt"},
    {"Electrostatics", "Potential of a charged ring", "int_0^(2pi) 1/sqrt(1+r^2+z^2-2r cos(t)) dt"},
    {"Electrostatics", "Field in the axis of a disk", "int_0^R z r/(r^2+z^2)^(3/2) dr"},
    {"Electrostatics", "Potential of a charged rod", "int_-1^1 1/sqrt((x-s)^2+y^2) ds"},
    {"Electrostatics", "Potential of a sphere, by angles", "int_0^pi sin(t)/sqrt(R^2+r^2-2R r cos(t)) dt"},
    {"Electrostatics", "Coefficient of Legendre, P3", "int_-1^1 legendre(3,x) sign(x) dx"},
    {"Electrostatics", "Product of P2 and P4", "int_-1^1 legendre(2,x) legendre(4,x) dx"},
    {"Electrostatics", "Legendre with angles", "int_0^pi legendre(3,cos(t)) cos(t)^3 sin(t) dt"},
    {"Electrostatics", "Expansion of Legendre", "int_-1^1 legendre(3,x) e^(a x) dx"},
    {"Mechanics", "Period of a pendulum", "int_0^(pi/2) 1/sqrt(1-sin(a/2)^2 sin(t)^2) dt"},
    {"Mechanics", "Time of a pendulum", "int_0^x 1/sqrt(1-0.5 sin(t)^2) dt"},
    {"Mechanics", "Perimeter of an ellipse", "int_0^(2pi) sqrt(a^2 sin(t)^2+b^2 cos(t)^2) dt"},
    {"Mechanics", "Work of a spring with friction", "int_0^x e^(-s/3) (2 s - s^2) ds"},
    {"Mechanics", "Arc of a parabola", "int_0^x sqrt(1+4 s^2) ds"},
    {"Mechanics", "Moment of inertia of a sphere", "int_-R^R (R^2-z^2)^2 dz"},
    {"Mechanics", "Fall with air", "int_0^x tanh(3t) dt"},
    {"Circuits", "Energy of a discharge", "int_0^T R e^(-2 t/(R C)) dt"},
    {"Circuits", "Power of a sine wave", "int_0^T sin(w t + p)^2 dt"},
    {"Circuits", "Rectifier, first harmonic", "1/pi int_0^pi sin(t) e^(-j t) dt"},
    {"Circuits", "Response to a ramp (convolution)", "int_0^x s e^(-(x-s)/2) ds"},
    {"Circuits", "Response to a sine wave", "int_0^x sin(3s) e^(-(x-s)) ds"},
    {"Circuits", "Energy of a damped wave", "int_0^infty e^(-t/2) sin(w t)^2 dt"},
    {"Fourier series", "Square wave", "1/(2pi) int_-pi^pi sign(sin(t)) e^(-3 j t) dt"},
    {"Fourier series", "Triangle, any harmonic", "int_-pi^pi |t| cos(n t) dt"},
    {"Fourier series", "Pulse with width a", "int_-a^a e^(-j n t) dt"},
    {"Fourier transform", "Pulse", "int_-infty^infty rect(t) e^(-j w t) dt"},
    {"Fourier transform", "Triangle", "int_-infty^infty {|t|<1: 1-|t|, 0} e^(-j w t) dt"},
    {"Fourier transform", "Gaussian", "int_-infty^infty e^(-t^2/2) e^(-j w t) dt"},
    {"Fourier transform", "Gaussian by a wave", "int_-infty^infty e^(-t^2) cos(5t) e^(-j w t) dt"},
    {"Fourier transform", "Exponential of two sides", "int_-infty^infty e^(-2|t|) e^(-j w t) dt"},
    {"Fourier transform", "Exponential of one side", "int_0^infty e^(-3t) e^(-j w t) dt"},
    {"Fourier transform", "Lorentzian", "int_-infty^infty 1/(1+t^2) e^(-j w t) dt"},
    {"Fourier transform", "sinc", "int_-infty^infty sinc(t) e^(-j w t) dt"},
    {"Fourier transform", "Hyperbolic secant", "int_-infty^infty e^(-j w t)/cosh(t) dt"},
    {"Fourier transform", "Hermite, state 2", "int_-infty^infty hermite(2,t) e^(-t^2/2) e^(-j w t) dt"},
    {"Inverse transform", "Low pass filter", "1/(2pi) int_-infty^infty 1/(1+j w) e^(j w t) dw"},
    {"Inverse transform", "Lorentzian", "1/(2pi) int_-infty^infty 4/(4+w^2) e^(j w t) dw"},
    {"Inverse transform", "Ideal filter", "1/(2pi) int_-3^3 e^(j w t) dw"},
    {"Inverse transform", "Gaussian", "1/(2pi) int_-infty^infty e^(-w^2/4) e^(j w t) dw"},
    {"Laplace transform", "t^3", "int_0^infty t^3 e^(-s t) dt"},
    {"Laplace transform", "sin(3t)", "int_0^infty sin(3t) e^(-s t) dt"},
    {"Laplace transform", "Bessel J0", "int_0^infty besselJ(0,2t) e^(-s t) dt"},
    {"Waves", "Bessel J0 by angles", "1/(2pi) int_0^(2pi) e^(j x cos(t)) dt"},
    {"Waves", "Bessel J2 by angles", "1/pi int_0^pi cos(2t-x sin(t)) dt"},
    {"Waves", "Diffraction of a circle", "int_0^1 besselJ(0, k r) r dr"},
    {"Waves", "Fresnel", "int_0^x cos(t^2) dt"},
    {"Waves", "Two slits", "int_-1^1 cos(3s)^2 e^(-j k s) ds"},
    {"Antennas", "Power of a dipole", "int_0^pi (cos(L cos(t))-cos(L))^2/sin(t) dt"},
    {"Heat", "Law of Stefan and Boltzmann", "int_0^infty x^3/(e^(b x)-1) dx"},
    {"Heat", "Point source in a bar", "int_-infty^infty e^(-k^2/2) cos(k x) dk"},
    {"Heat", "Error function", "int_0^x e^(-s^2) ds"},
    {"Heat", "Potential of a line", "int_-infty^infty cos(k x)/sqrt(x^2+1) dx"},
    {"Probability", "Speed of a gas", "int_0^infty v^3 e^(-m v^2/2) dv"},
    {"Probability", "Variance", "int_-infty^infty x^2 e^(-x^2/(2 s^2)) dx"},
    {"Quantum", "Hydrogen, average radius", "int_0^infty 4 r^3 e^(-2r/a) dr"},
    {"Quantum", "Oscillator, state 2", "int_-infty^infty hermite(2,x)^2 e^(-x^2) dx"},
    {"Quantum", "Particle in a box", "int_0^1 x sin(3pi x) sin(2pi x) dx"},
    {"Several integrals", "Gaussian in the plane", "int_0^1 int_0^x e^(-s^2) ds dt"},
    {"Several integrals", "Potential of a square", "int_0^1 int_0^1 1/sqrt((x-s)^2+(y-t)^2+1) ds dt"},
};

static double milliseconds(std::chrono::steady_clock::time_point since) { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - since).count(); }

int main(int argc, char** argv) {
    int found = 0, constant = 0, faster = 0, total = 0;
    std::vector<double> gains;
    double finding = 0;
    std::printf("%-18s %-36s %9s %12s %12s %8s %9s\n", "", "", "find", "formula", "numbers", "faster", "difference");
    for (const Problem& p : PROBLEMS) {
        if (argc > 1 && !std::strstr(p.name, argv[1]) && !std::strstr(p.area, argv[1])) continue;
        total++;
        const NodePtr node = parseStatement(p.text, {}).lhs;
        std::set<std::string> letters;
        collectVariables(node, letters);
        const std::vector<std::string> names(letters.begin(), letters.end());
        const int PLACES = names.empty() ? 1 : 64;
        std::vector<std::vector<double>> places(names.size(), std::vector<double>(PLACES));
        std::vector<const double*> inputs;
        unsigned int seed = 11;
        for (auto& v : places) { for (double& x : v) { seed = seed * 1664525u + 1013904223u; x = 0.2 + 3 * (seed / 4294967296.0); } inputs.push_back(v.data()); }

        auto start = std::chrono::steady_clock::now();
        Assumptions assumptions;
        const NodePtr formula = withFormulas(node, {}, {}, assumptions);
        const double find = milliseconds(start);
        finding += find;

        std::vector<Value> numerical, b;
        // The time of a value, repeated until it can be measured. The places change a little each time, because the
        // program remembers the integrals that it did. The last ones are the same for the formula and the numbers
        const auto measure = [&](const NodePtr& n, std::vector<Value>& out) {
            out.resize(PLACES);
            const std::vector<std::vector<double>> before = places;
            double time = 0;
            int times = 0;
            do {
                for (size_t i = 0; i < places.size(); i++) for (int k = 0; k < PLACES; k++) places[i][k] = before[i][k] * (1 + 1e-7 * (times + (&out == &numerical ? 0.5 : 0)));
                const auto begin = std::chrono::steady_clock::now();
                computeMany(n, names, inputs.data(), PLACES, {}, {}, out.data());
                time += milliseconds(begin);
                times++;
            } while (time < 12 && !names.empty());
            places = before;
            for (size_t i = 0; i < places.size(); i++) inputs[i] = places[i].data();
            const double each = time * 1000 / (times * PLACES);
            if (!names.empty()) computeMany(n, names, inputs.data(), PLACES, {}, {}, out.data());
            return each;
        };
        const double numbers = measure(node, numerical);
        if (formula == node) { std::printf("%-18s %-36s %7.1fms %12s %10.2fus\n", p.area, p.name, find, "none", numbers); continue; }
        found++;
        const double exact = measure(formula, b);
        double difference = 0;
        for (int i = 0; i < PLACES; i++) {
            const double size = std::hypot(b[i].re, b[i].im), d = std::hypot(numerical[i].re - b[i].re, numerical[i].im - b[i].im) / (size + 1e-3);
            if (std::isfinite(d)) difference = std::max(difference, d);
        }
        if (names.empty()) { std::printf("%-18s %-36s %7.1fms %12s %10.2fus\n", p.area, p.name, find, "a number", numbers); constant++; continue; }
        const double gain = numbers / exact;
        gains.push_back(gain);
        faster += gain > 1;
        std::printf("%-18s %-36s %7.1fms %10.2fus %10.2fus %7.1fx %9.0e\n", p.area, p.name, find, exact, numbers, gain, difference);
    }
    std::sort(gains.begin(), gains.end());
    std::printf("\n%d problems, %d with a formula, and %d of them are only a number. In the others it is faster in %d of %d", total, found, constant, faster, found - constant);
    if (!gains.empty()) std::printf(", and usually %.0f times (from %.1f to %.0f)", gains[gains.size() / 2], gains.front(), gains.back());
    std::printf(". %.0f ms to find all of them\n", finding);
}
