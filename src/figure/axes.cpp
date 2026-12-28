// The numbers of an axis: where they are, and how they are written. See figure.h
#include "figure/figure.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace figure {

namespace {

const double PI = 3.14159265358979323846;

std::vector<std::string> split(const std::string& s) {         // at the commas that are not inside of brackets
    std::vector<std::string> out(1);
    int depth = 0;
    bool formula = false;
    for (const char c : s) {
        if (c == '$') formula = !formula;
        if (c == '(' || c == '{' || c == '[') depth++;
        if (c == ')' || c == '}' || c == ']') depth--;
        if (c == ',' && depth <= 0 && !formula) out.emplace_back(); else if (!(c == ' ' && out.back().empty())) out.back() += c;
    }
    return out;
}

std::string plain(double v, int places) {
    char t[64];
    std::snprintf(t, sizeof t, "%.*f", places, v);
    if (std::atof(t) == 0) std::snprintf(t, sizeof t, "%.*f", places, 0.0);
    return t;
}
// How many decimals the values need to be exact, up to 6
int placesFor(const std::vector<double>& values) {
    double most = 0;
    for (const double v : values) most = std::max(most, std::fabs(v));
    for (int k = 0; k < 6; k++) if (std::all_of(values.begin(), values.end(), [&](double v) { const double s = v * std::pow(10.0, k); return std::fabs(s - std::round(s)) < 1e-6 * std::max(1.0, std::fabs(s)) + 1e-9 * most * std::pow(10.0, k); })) return k;
    return 6;
}
std::string partOfPi(double v) {
    const double p = v / PI;
    for (const int d : {1, 2, 3, 4, 6, 8, 12}) {
        const double n = p * d;
        if (std::fabs(n - std::round(n)) > 1e-6) continue;
        const long k = std::lround(n);
        if (k == 0) return "$0$";
        const std::string top = std::labs(k) == 1 ? "\\pi" : std::to_string(std::labs(k)) + "\\pi";
        return std::string("$") + (k < 0 ? "-" : "") + (d == 1 ? top : "\\frac{" + top + "}{" + std::to_string(d) + "}") + "$";
    }
    return "$" + plain(p, placesFor({p})) + "\\pi$";
}
std::string withPrefix(double v) {
    if (v == 0) return "$0$";
    static const char* const names[] = {"p", "n", "\xC2\xB5", "m", "", "k", "M", "G", "T"};
    const int k = std::clamp((int)std::floor(std::log10(std::fabs(v)) / 3 + 1e-9), -4, 4);
    const double part = v / std::pow(1000.0, k);
    return "$" + plain(part, placesFor({part})) + "$" + (k ? std::string(" ") + names[k + 4] : "");
}
std::string withPower(double v, bool alone) {                   // alone: 10^3 without its 1
    if (v == 0) return "$0$";
    const int k = (int)std::floor(std::log10(std::fabs(v)) + 1e-9);
    const double part = v / std::pow(10.0, k);
    const std::string power = "10^{" + std::to_string(k) + "}";
    if (alone && std::fabs(std::fabs(part) - 1) < 1e-9) return std::string("$") + (v < 0 ? "-" : "") + power + "$";
    return "$" + plain(part, placesFor({part})) + "\\cdot " + power + "$";
}

// 1, 2 or 5 times a power of 10, at least minimum
double nice(double minimum, int* divisions) {
    const double power = std::pow(10.0, std::floor(std::log10(minimum) + 1e-12));
    for (const int m : {1, 2, 5, 10}) if (m * power >= minimum * (1 - 1e-9)) { if (divisions) *divisions = m == 2 ? 4 : 5; return m * power; }
    return 10 * power;
}

} // namespace

Ticks ticksOf(const Axis& a, double low, double high, double length, double room, const Values& constants) {
    Ticks out;
    if (!(high > low) || !(length > 0) || a.ticks == "none") return out;
    double factor = a.factor.empty() ? 1 : numberOf(a.factor, constants);
    if (!std::isfinite(factor) || factor == 0) factor = 1;
    const std::vector<std::string> names = a.names.empty() ? std::vector<std::string>{} : split(a.names);

    std::vector<double> places, small;
    double step = 0;
    int divisions = 5;
    if (!a.ticks.empty()) { for (const std::string& s : split(a.ticks)) if (const double v = numberOf(s, constants); std::isfinite(v)) places.push_back(v / factor); }
    else if (a.log) {
        const double from = std::log10(low), to = std::log10(high);
        const int each = std::max(1, (int)std::ceil((to - from) * room / length - 1e-9));
        for (int k = (int)std::ceil(from - 1e-9); k <= to + 1e-9; k++) {
            if (((k % each) + each) % each == 0) places.push_back(std::pow(10.0, k)); else small.push_back(std::pow(10.0, k));
        }
        // With less than two powers of ten the numbers 2 and 5 are also needed
        const bool few = places.size() < 2;
        for (int k = (int)std::floor(from); k <= std::ceil(to); k++) for (int m = 2; m < 10; m++) {
            const double v = m * std::pow(10.0, k);
            if (v < low * (1 - 1e-9) || v > high * (1 + 1e-9)) continue;
            if (few && (m == 2 || m == 5)) places.push_back(v); else if (each == 1 && a.minor != 0) small.push_back(v);
        }
    } else {
        const double unit = a.format == Axis::Pi ? PI : 1;
        step = a.step.empty() ? NAN : std::fabs(numberOf(a.step, constants)) / std::fabs(factor);
        if (!(step > 0) || (high - low) / step > 400) {
            const double least = (high - low) / std::max(1.0, length / room) * std::fabs(factor) / unit;
            step = nice(least, &divisions);
            if (a.format == Axis::Pi) for (const double part : {1 / 12.0, 1 / 6.0, 0.25, 1 / 3.0, 0.5, 1.0}) if (part >= least * (1 - 1e-9)) { step = part; divisions = 2; break; }
            step *= unit / std::fabs(factor);
        }
        // Very far from 0 the numbers have no digits left for the step, so the next place can be the same one
        int turns = 0;
        for (double k = std::ceil(low / step - 1e-6); k * step <= high + 1e-6 * step && turns < 1000; k++, turns++) places.push_back(k * step);
    }
    if (a.minor > 0) divisions = a.minor + 1;
    if (!a.log && a.minor != 0) {
        int turns = 0;
        if (step > 0) for (double k = std::ceil(low / step * divisions - 1e-6); k * step / divisions <= high + 1e-6 * step && turns < 10000; k++, turns++) { if (std::fmod(std::fabs(k), divisions) > 0.5) small.push_back(k * step / divisions); }
        else if (a.minor > 0) for (size_t i = 1; i < places.size(); i++) for (int k = 1; k < divisions; k++) small.push_back(places[i - 1] + (places[i] - places[i - 1]) * k / divisions);
    }

    // How the numbers are written: with the same decimals, and with a common factor when they are very large or very small
    std::vector<double> shown;
    double most = 0;
    for (const double v : places) { shown.push_back(v * factor); most = std::max(most, std::fabs(shown.back())); }
    int power = 0;
    if (a.format == Axis::Automatic && !a.log && names.empty() && (most >= 9999.5 || (most > 0 && most < 0.0095))) {
        power = 3 * (int)std::floor(std::log10(most) / 3 + 1e-9);
        out.factor = "$\\times 10^{" + std::to_string(power) + "}$";
        for (double& v : shown) v /= std::pow(10.0, power);
    }
    const int decimals = placesFor(shown);
    for (size_t i = 0; i < places.size(); i++) {
        if (places[i] < low - 1e-6 * (high - low) || places[i] > high + 1e-6 * (high - low)) continue;
        const double v = shown[i];
        std::string text;
        if (i < names.size()) text = names[i];
        else if (!names.empty()) text = "";
        else if (a.format == Axis::Pi) text = partOfPi(v);
        else if (a.format == Axis::Prefix) text = withPrefix(v);
        else if (a.format == Axis::Scientific || (a.log && a.format == Axis::Automatic)) text = withPower(v, a.log);
        else if (a.log) text = "$" + plain(v, std::max(0, -(int)std::floor(std::log10(v) + 1e-9))) + "$";
        else text = "$" + plain(v, decimals) + "$";
        out.all.push_back({places[i], text.empty() ? " " : text});
    }
    for (const double v : small) if (v >= low - 1e-9 * (high - low) && v <= high + 1e-9 * (high - low)) out.all.push_back({v, ""});
    return out;
}

glm::dvec2 Panel::toPage(glm::dvec2 v) const {
    const double x = logX ? std::log10(v.x / from.x) / std::log10(to.x / from.x) : (v.x - from.x) / (to.x - from.x);
    const double y = logY ? std::log10(v.y / from.y) / std::log10(to.y / from.y) : (v.y - from.y) / (to.y - from.y);
    return low + glm::dvec2(x, y) * (high - low);
}
glm::dvec2 Panel::toValue(glm::dvec2 p) const {
    const glm::dvec2 s = (p - low) / (high - low);
    return {logX ? from.x * std::pow(to.x / from.x, s.x) : from.x + s.x * (to.x - from.x), logY ? from.y * std::pow(to.y / from.y, s.y) : from.y + s.y * (to.y - from.y)};
}

} // namespace figure
