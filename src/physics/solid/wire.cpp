// The table of gauges, the layers of a coil, and its resistance at high frequency. See wire.h
#include "physics/solid/wire.h"

#include <algorithm>
#include <cctype>
#include <cmath>

static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI;

double Gauge::strand() const { const double mm = copper * 1000; return copper > 0 ? (mm + 0.083 * std::pow(mm, 0.4)) / 1000 : 0; }     // close to the largest diameters of enamel of grade 2
double Gauge::outer() const { return wide > 0 ? copper + 0.05e-3 : strands > 1 ? 1.155 * std::sqrt((double)strands) * strand() : strand(); }
double Gauge::area() const { return wide > 0 ? copper * wide : strands * PI * copper * copper / 4; }
double gaugeDiameter(double awg) { return 0.127e-3 * std::pow(92.0, (36 - awg) / 39); }

bool isFoil(const std::string& text) { std::string low; for (const char c : text) if (c != ' ') low += (char)std::tolower((unsigned char)c); return low.rfind("foil", 0) == 0; }

double wireDiameter(const std::string& text, double (*value)(const std::string&, void*), void* context) {
    if (isFoil(text)) return wireDiameter(text.substr(text.find_first_not_of(' ') + 4), value, context);
    std::string low = text;
    for (char& c : low) c = (char)std::tolower((unsigned char)c);
    if (const size_t at = low.find("awg"); at != std::string::npos) {
        const std::string rest = text.substr(0, at) + text.substr(at + 3);
        const double v = value(rest, context);
        return v >= -3 && v <= 56 ? gaugeDiameter(v) : 0;
    }
    if (const size_t at = low.rfind("mm"); at != std::string::npos && low.find_first_not_of(' ', at + 2) == std::string::npos) low = text.substr(0, at); else low = text;
    const double v = value(low, context);
    return v > 0 && v < 100 ? v / 1000 : 0;
}

Layers layersOf(const Gauge& wire, double turns, double length) {
    Layers out;
    const double d = wire.outer();
    if (!(d > 0)) return out;
    out.each = wire.wide > 0 ? 1 : std::max(1, (int)(length / d + 1e-6));
    out.count = (int)std::ceil(turns / out.each - 1e-9);
    out.thick = out.count * d;
    return out;
}

Layers layersInRing(const Gauge& wire, double turns, double hole) {
    Layers out;
    const double d = wire.outer();
    if (!(d > 0)) return out;
    for (double left = turns; left > 1e-9; out.count++) {
        const double r = hole - (out.count + 0.5) * d;
        const int here = r >= d / 2 ? (int)(PI / std::asin(std::min(d / 2 / r, 1.0)) + 1e-6) : 0;
        if (here < 1) return Layers();
        if (out.count == 0) out.each = here;
        left -= here;
    }
    out.thick = out.count * d;
    return out;
}

double rowDistance(const Gauge& wire, double half) {
    if (wire.wide > 0) return (wire.outer() - wire.copper) / 2 / 3 + half;           // its insulation
    // The lines leave the wire straight up, or perpendicular to it. The truth is between both: the power 0.6 is within 5 % of finite elements
    const double r = wire.outer() / 2, enamel = r / 3.5 * std::log(2 * r / (2 * r - (wire.strand() - wire.copper)));
    if (!(r > 0)) return 0;
    double sum = 0;
    const int many = 2000;
    for (int i = 0; i < many; i++) { const double c = std::cos(PI * ((i + 0.5) / many - 0.5)); sum += r * std::pow(c, 0.6) * PI / many / (enamel + half + r * (1 - c)); }
    return 2 * r / sum;
}
double layerCapacitance(const Gauge& wire, double turns, int each, double first) {
    const int n = (int)std::lround(turns);
    if (!(wire.copper > 0) || each < 1 || n <= each) return 0;
    const double d = wire.outer(), one = 8.8541878128e-12 * (wire.wide > 0 ? wire.wide : d) / (2 * rowDistance(wire, 0));      // for each metre of two wires
    double sum = 0;
    const auto number = [&](int layer, int place) { return layer * each + (layer % 2 ? each - 1 - place : place); };
    for (int j = 0; j * each < n; j++) {
        const double around = first + 2 * PI * (j + 1) * d;
        for (int i = 0; i < each; i++) {
            if (number(j, i) >= n) continue;
            if (const int k = number(j + 1, i); k < n) sum += one * around * std::pow((k - number(j, i)) / (double)n, 2);
            if (number(j, i) + 1 < std::min(n, (j + 1) * each)) sum += one * (around - PI * d) / n / n;             // its neighbor
        }
    }
    return sum;
}

Wound woundFoil(double thickness, double fill, double conductivity, double hertz) {
    Wound out;
    if (!(thickness > 0 && fill > 0 && conductivity > 0 && hertz > 0)) return out;
    const double w = 2 * PI * hertz * conductivity * MU0 * thickness * thickness;
    const std::complex<double> z = std::sqrt(std::complex<double>(0, w)) / 2.0, t = z.real() > 300 ? 1.0 : std::tanh(z), slow = std::abs(z) < 1e-4 ? 1.0 - z * z / 3.0 : t / z;
    out.mu = 1 - fill + fill * slow;
    // The field of the coil is a ramp also inside of each sheet, and that part is already in the losses of its own current
    out.skin = std::abs(z) < 1e-4 ? 1 : (z / t).real() + w * slow.imag() / 12;
    return out;
}
Wound woundOf(const Gauge& wire, double fill, double conductivity, double hertz) { return wire.wide > 0 ? woundFoil(wire.copper, fill, conductivity, hertz) : woundMaterial(wire.copper, fill, conductivity, hertz); }

Wound woundMaterial(double diameter, double fill, double conductivity, double hertz) {
    Wound out;
    if (!(diameter > 0 && fill > 0 && conductivity > 0 && hertz > 0)) return out;
    using Complex = std::complex<double>;
    const double f = std::clamp(fill, 0.02, 0.9), W = 2 * PI * hertz * conductivity * MU0 * diameter * diameter / 8;
    const double c1 = ((-0.0714373 * f + 0.0684158) * f + 0.687385) * f + 0.775607, c2 = 3 * f / (2 * c1);
    const double c3 = ((-0.215718 * f + 0.722321) * f - 0.00860551) * f + 0.882464, c4 = 0.425218 - std::log(f) / 2 - c3 / 3;
    const auto ratio = [](Complex z) { return std::abs(z) < 1e-4 ? 1.0 - z * z / 3.0 : z.real() > 300 ? 1.0 / z : std::tanh(z) / z; };
    const Complex a = std::sqrt(Complex(0, c1 * W)), b = std::sqrt(Complex(0, c3 * W));
    out.mu = (1 - c2) + c2 * ratio(a);
    out.skin = std::max((1.0 / ratio(b) + Complex(0, c4 * W)).real(), 1.0);
    return out;
}

double woundHeat(double metal, double fill) {
    const double enamel = 0.2;
    return enamel * ((1 + fill) * metal + (1 - fill) * enamel) / ((1 - fill) * metal + (1 + fill) * enamel);
}
