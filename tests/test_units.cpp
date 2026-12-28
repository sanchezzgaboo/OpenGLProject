// Units: known conversions (NIST Special Publication 811, and the exact definitions), sums and products with units, laws of physics,
// errors when the units do not fit, and lists where a letter is a unit in one line and a number in another
#include "document/graph.h"
#include "language/units.h"

#include <cmath>
#include <cstdio>

static int passed = 0, total = 0;
static void result(bool good, const std::string& text) {
    total++;
    if (good) passed++; else std::printf("FAILED: %s\n", text.c_str());
}
static Expression last(const std::vector<std::string>& lines) {
    Graph g;
    for (const std::string& l : lines) g.add(l);
    g.analyze(); g.wait();
    return g.expressions.back();
}
static std::string all(const Expression& e) { std::string s; for (const Row& r : e.found) s += r.latex + "  "; return s + e.error + (e.note.empty() ? "" : " note: " + e.note); }

// text -> unit is this number
static void converts(const std::string& text, const std::string& unit, double expected) {
    const Expression e = last({text + " -> " + unit});
    std::string s = e.found.empty() ? "" : e.found[0].latex.substr(1);
    double v = std::strtod(s.c_str(), nullptr);
    if (const size_t p = s.find("\\cdot10^{"); p != std::string::npos) v *= std::pow(10.0, std::atoi(s.c_str() + p + 9));
    result(!s.empty() && std::fabs(v - expected) <= 2e-9 * std::fabs(expected), text + " -> " + unit + " = " + std::to_string(expected) + " and says " + all(e));
}
static void shows(const std::vector<std::string>& lines, const std::string& first, double value = NAN) {
    const Expression e = last(lines);
    std::string joined;
    for (const std::string& l : lines) joined += (joined.empty() ? "" : "; ") + l;
    result(!e.found.empty() && e.found[0].latex == "=" + first && e.error.empty() && (std::isnan(value) || std::fabs(e.value.re - value) <= 1e-9 * std::fabs(value)), joined + " should be " + first + " and is " + all(e) + " " + std::to_string(e.value.re));
}
static void refused(const std::vector<std::string>& lines, const std::string& part) {
    const Expression e = last(lines);
    result(e.error.find(part) != std::string::npos, lines.back() + " should say \"" + part + "\" and says " + all(e));
}

int main(int count, char** args) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    if (count > 1) { const Expression e = last({args + 1, args + count}); std::printf("kind %d  value %.12g  %s\n", (int)e.kind, e.value.re, all(e).c_str()); for (const std::string& m : e.missing) std::printf("missing %s\n", m.c_str()); return 0; }

    converts("5 inch", "mm", 127); converts("1 ft", "m", 0.3048); converts("1 mile", "km", 1.609344); converts("1 yd", "cm", 91.44); converts("10 mil", "um", 254); converts("1 nmi", "m", 1852); converts("1 acre", "m^2", 4046.8564224);
    converts("1 lb", "kg", 0.45359237); converts("16 oz", "lb", 1); converts("1 lbf", "N", 4.4482216152605); converts("1 kgf", "N", 9.80665); converts("1 psi", "kPa", 6.894757293168); converts("1 atm", "bar", 1.01325); converts("1 atm", "mmHg", 101325 / 133.322387415); converts("760 torr", "atm", 1);
    converts("1 cal", "J", 4.184); converts("1 kWh", "MJ", 3.6); converts("1 eV", "J", 1.602176634e-19); converts("1 Btu", "J", 1055.05585262); converts("1 hp", "W", 745.69987158227); converts("1 gal", "L", 3.785411784); converts("1 L", "cm^3", 1000);
    converts("100 km/h", "m/s", 27.7777777777778); converts("60 mph", "km/h", 96.56064); converts("1 knot", "km/h", 1.852); converts("3000 rpm", "rad/s", 314.159265358979); converts("180 deg", "rad", 3.14159265358979); converts("1 rev", "deg", 360);
    converts("0 degC", "K", 273.15); converts("100 degC", "degF", 212); converts("-40 degF", "degC", -40); converts("300 K", "degC", 26.85); converts("98.6 degF", "degC", 37);
    converts("10000 gauss", "T", 1); converts("1 Oe", "A/m", 79.5774715459477); converts("2500 mAh", "C", 9000); converts("1 day", "s", 86400); converts("1 year", "day", 365.25); converts("1 g/cm^3", "kg/m^3", 1000); converts("1 kg m^2/s^2", "J", 1);
    converts("1 N m", "lbf ft", 0.737562149277); converts("10 V/mm", "kV/m", 10); converts("4.7 kohm", "ohm", 4700); converts("22 uF", "nF", 22000); converts("1 ly", "au", 63241.0770842663); converts("1 uohm cm", "ohm m", 1e-8); converts("0.2 N m/A", "V/(rad/s)", 0.2);
    for (const char* t : {"5 inch \\to mm", "5 inch \\rightarrow mm", "5\\ \\operatorname{inch}\\to\\operatorname{mm}", "5inch->mm", "5 \\mathrm{inch} \\to \\mathrm{mm}"}) result(last({t}).found.size() && last({t}).found[0].latex == "=127\\ \\mathrm{mm}", std::string(t) + " " + all(last({t})));

    shows({"5 mm + 2 cm"}, "25\\ \\mathrm{mm}", 0.025);
    shows({"2 cm + 5 mm"}, "2.5\\ \\mathrm{cm}", 0.025);
    shows({"5\\ mm+2\\ cm"}, "25\\ \\mathrm{mm}", 0.025);
    shows({"\\frac{100\\ km}{2\\ h}"}, "50\\ \\frac{\\mathrm{km}}{\\mathrm{h}}", 100000.0 / 7200);
    shows({"10 k\\Omega"}, "10\\ \\mathrm{k}\\Omega", 1e4);
    shows({"10 \\mu F"}, "10\\ \\mu \\mathrm{F}", 1e-5);
    shows({"10 \xC2\xB5" "F"}, "10\\ \\mu \\mathrm{F}", 1e-5);
    shows({"20 \xC2\xB0" "C + 5 K"}, "25\\ \\mathrm{degC}", 298.15);
    shows({"V = 12 V"}, "12\\ \\mathrm{V}", 12);
    shows({"V = 12 V", "I = 2 A", "P = V I"}, "24\\ \\mathrm{W}", 24);
    shows({"P = V I", "V = 12 V", "I = 2 A", "P + 3 W"}, "27\\ \\mathrm{W}", 27);
    shows({"R = 10 kohm", "C = 10 uF", "R C"}, "100\\ \\mathrm{ms}", 0.1);
    shows({"L = 1 mH", "C = 1 uF", "f = 1/(2 pi sqrt(L C))"}, "5032.92121\\ \\frac{1}{\\mathrm{s}}", 5032.9212104487);
    shows({"m = 2 kg", "v = 3 m/s", "E = 1/2 m v^2"}, "9\\ \\mathrm{J}", 9);
    shows({"m = 2 kg", "g = 9.81 m/s^2", "h = 5 m", "m g h"}, "98.1\\ \\mathrm{J}", 98.1);
    shows({"m = 2 kg", "L = 3 m"}, "3\\ \\mathrm{m}", 3);
    shows({"m = 2 kg", "L = 3*m"}, "6\\ \\mathrm{kg}", 6);
    shows({"V = 12 V", "E = 5 V"}, "5\\ \\mathrm{V}", 5);
    shows({"m = 0.06 kg", "a = 0.5 m/s^2", "F = m a"}, "30\\ \\mathrm{mN}", 0.03);
    shows({"sqrt(16 m^2)"}, "4\\ \\mathrm{m}", 4);
    shows({"2 N * 3 m"}, "6\\ \\mathrm{N}\\ \\mathrm{m}", 6);
    shows({"5 Nm"}, "5\\ \\mathrm{N}\\ \\mathrm{m}", 5);
    shows({"F = 10 N", "A = 2 cm^2", "F/A"}, "50\\ \\mathrm{kPa}", 5e4);
    shows({"int_(0 s)^(4 s) 3 m/s dt"}, "12\\ \\mathrm{m}", 12);
    shows({"a = 9.8 m/s^2", "v(t) = a t", "v(2 s)"}, "19.6\\ \\frac{\\mathrm{m}}{\\mathrm{s}}", 19.6);
    shows({"k_t = 0.05 N m/A", "I = 3 A", "k_t I"}, "150\\ \\mathrm{mJ}", 0.15);
    shows({"B = 0.5 T", "l = 20 cm", "I = 10 A", "B I l"}, "1\\ \\mathrm{N}", 1);
    shows({"max(3 mm, 1 cm)"}, "10\\ \\mathrm{mm}", 0.01);
    shows({"3 kg 9.8 m/s^2"}, "29.4\\ \\frac{\\mathrm{kg}\\ \\mathrm{m}}{\\mathrm{s}^{2}}", 29.4);
    shows({"0 + 5 m"}, "5\\ \\mathrm{m}", 5);
    {
        Expression e = last({"sin(30 deg)"});
        result(std::fabs(e.value.re - 0.5) < 1e-12 && e.error.empty(), "sin(30 deg) = " + std::to_string(e.value.re) + e.error);
        e = last({"x_0 = 5 mm", "a = 2", "y = a x + x_0"});
        result(e.error.empty() && e.kind == Kind::CurveY, "a curve with a length: " + all(e));
        e = last({"5 inch"});
        result(e.found.size() > 1 && e.found[1].latex == "=127\\ \\mathrm{mm}", "also in the SI: " + all(e));
        // Without units everything is as before
        e = last({"3 m"}); result(e.quantity, "3 m alone is a length: " + all(e));
        e = last({"m = 4", "3 m"}); result(!e.quantity && e.value.re == 12, "3 m with m = 4: " + all(e));
        e = last({"m = 4", "a = 3 m"}); result(!e.quantity && e.value.re == 12, "a = 3 m with m = 4: " + all(e));
        e = last({"y = m x + 2"}); result(e.missing.size() == 1 && e.missing[0] == "m", "y = m x + 2 asks for m: " + all(e));
        e = last({"m g h"}); result(e.missing.size() == 3, "m g h asks for its letters: " + all(e));
        e = last({"min(3, 4)"}); result(e.value.re == 3 && !e.quantity, "min(3, 4): " + all(e));
        e = last({"2 q"}); result(e.missing.size() == 1, "2 q asks for q: " + all(e));
        e = last({"lim_(x->0) sin(x)/x"}); result(e.error.empty() && !e.quantity, "a limit keeps its arrow: " + all(e));
    }
    refused({"5 m + 3 V"}, "A length and a voltage cannot be added");
    refused({"5 m + 3"}, "A length and a number without units cannot be added");
    refused({"L = 5 m", "V = 3 V", "L - V"}, "cannot be subtracted");
    refused({"5 kg -> m"}, "This is a mass, and the unit after the arrow is of a length");
    refused({"sin(3 m)"}, "needs an angle");
    refused({"e^(2 V)"}, "exponent");
    refused({"ln(5 kg)"}, "needs a number without units");
    refused({"max(3 mm, 1 s)"}, "cannot be compared");
    std::printf("%d/%d passed\n", passed, total);
    return passed != total;
}
