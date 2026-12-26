#include "wire.h"

#include <algorithm>
#include <cctype>
#include <cmath>

static const double PI = 3.14159265358979323846, MU0 = 4e-7 * PI;

double Gauge::strand() const { const double mm = copper * 1000; return copper > 0 ? (mm + 0.083 * std::pow(mm, 0.4)) / 1000 : 0; }     // close to the largest diameters of enamel of grade 2
double Gauge::outer() const { return strands > 1 ? 1.155 * std::sqrt((double)strands) * strand() : strand(); }
double Gauge::area() const { return strands * PI * copper * copper / 4; }
double gaugeDiameter(double awg) { return 0.127e-3 * std::pow(92.0, (36 - awg) / 39); }

double wireDiameter(const std::string& text, double (*value)(const std::string&, void*), void* context) {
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
    out.each = std::max(1, (int)(length / d + 1e-6));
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
