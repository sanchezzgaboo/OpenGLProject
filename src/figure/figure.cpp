// The options of a figure, and how they are written in the file of the graph. See figure.h
#include "figure/figure.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <sstream>

namespace figure {

const char* const FORMATS[5] = {"Automatic", "Plain", "Powers of 10", "Prefixes (m, k)", "Parts of pi"};
const char* const SIDES[9] = {"Right", "Left", "Above", "Below", "Above, right", "Above, left", "Below, right", "Below, left", "Over it"};
const char* const PLOTS[6] = {"Line", "Steps", "Bars", "Stems", "Only marks", "Filled until 0"};
const char* const MARKS[9] = {"None", "Dot", "Circle", "Square", "Triangle", "Diamond", "Cross", "Plus", "Star"};
const char* const DASHES[7] = {"As in the graph", "Solid", "Dashed", "Dotted", "Dash and dot", "Short dashes", "Long dashes"};
const char* const DASH_CODES[7] = {"", "solid", "dashed", "dotted", "dashdotted", "densely dashed", "loosely dashed"};

namespace {

// Without spaces, because the file separates the options with them
std::string packed(const std::string& s) {
    std::string out;
    for (const char c : s) { if (c == ' ') out += "%20"; else if (c == '%') out += "%25"; else if (c == '\n' || c == '\r') out += "%0A"; else if (c == '|') out += "%7C"; else out += c; }
    return out;
}
std::string unpacked(const std::string& s) {
    std::string out;
    for (size_t i = 0; i < s.size(); i++) if (s[i] == '%' && i + 2 < s.size()) { out += (char)std::strtol(s.substr(i + 1, 2).c_str(), nullptr, 16); i += 2; } else out += s[i];
    return out;
}

// Every option with the name that it has in the file, so writing and reading are the same list
struct Visitor {
    std::function<void(const std::string&, double&, double, double)> number;
    std::function<void(const std::string&, int&, int, int)> whole;
    std::function<void(const std::string&, bool&)> yes;
    std::function<void(const std::string&, std::string&)> text;
};
void each(Options& o, const Visitor& v) {
    v.number("width", o.width, 2, 60); v.number("height", o.height, 1.5, 60); v.yes("grow", o.grow); v.number("letters", o.letters, 4, 40); v.number("thick", o.thick, 0.1, 10);
    v.whole("frame", o.frame, 0, 3); v.whole("grid", o.grid, 0, 2); v.whole("marks", o.marks, 0, 2); v.whole("colors", o.colors, 0, 2);
    v.whole("legend", o.legend, 0, 8); v.whole("columns", o.columns, 1, 8); v.yes("legendframe", o.legendFrame); v.whole("scale", o.scale, 0, 2); v.whole("dots", o.dots, 50, 1200); v.yes("background", o.background);
    v.text("title", o.title); v.text("source", o.source); v.whole("output", o.output, 0, 4); v.text("file", o.file); v.yes("follow", o.follow);
    const auto axis = [&](const std::string& n, Axis& a) {
        v.text(n + "label", a.label); v.text(n + "low", a.low); v.text(n + "high", a.high); v.yes(n + "log", a.log); v.text(n + "step", a.step); v.text(n + "ticks", a.ticks);
        v.text(n + "names", a.names); v.whole(n + "minor", a.minor, -1, 20); v.whole(n + "format", a.format, 0, 4); v.text(n + "factor", a.factor); v.whole(n + "degrees", a.degrees, -90, 90);
    };
    v.yes("colorbar", o.showBar); v.yes("box", o.box); v.yes("numbers", o.numbers);
    axis("x.", o.x); axis("bar.", o.bar);
    for (int k = 0; k < PANELS; k++) { axis("y" + std::to_string(k) + ".", o.y[k]); v.number("share" + std::to_string(k), o.share[k], 0.1, 10); }
}

} // namespace

std::string Options::text() const {
    std::ostringstream s;
    s.precision(10);
    Options now = *this, normal;
    std::map<std::string, std::string> usual;
    bool first = true;
    const auto put = [&](const std::string& name, const std::string& value) { if (first) usual[name] = value; else if (usual[name] != value) s << name << '=' << value << ' '; };
    const auto written = [](double v) { std::ostringstream t; t.precision(10); t << v; return t.str(); };
    const Visitor v{[&](const std::string& n, double& x, double, double) { put(n, written(x)); }, [&](const std::string& n, int& x, int, int) { put(n, std::to_string(x)); },
                    [&](const std::string& n, bool& x) { put(n, x ? "1" : "0"); }, [&](const std::string& n, std::string& x) { put(n, packed(x)); }};
    each(normal, v);
    first = false;
    each(now, v);
    for (const Note& n : notes) s << "note=" << packed(n.x) << '|' << packed(n.y) << '|' << packed(n.text) << '|' << n.side << '|' << packed(n.toX) << '|' << packed(n.toY) << '|' << n.panel << ' ';
    for (const auto& [name, all] : series) for (const auto& [key, value] : all) if (!value.empty()) s << "line=" << packed(name) << '|' << packed(key) << '|' << packed(value) << ' ';
    std::string out = s.str();
    if (!out.empty()) out.pop_back();
    return out;
}

void Options::set(const std::string& name, const std::string& value) {
    if (name == "note" || name == "line") {
        std::vector<std::string> parts(1);
        for (const char c : value) if (c == '|') parts.emplace_back(); else parts.back() += c;
        for (std::string& p : parts) p = unpacked(p);
        if (name == "note" && parts.size() == 7 && notes.size() < 200) notes.push_back({parts[0], parts[1], parts[2], std::clamp(std::atoi(parts[3].c_str()), 0, 8), parts[4], parts[5], std::clamp(std::atoi(parts[6].c_str()), 0, PANELS - 1)});
        if (name == "line" && parts.size() == 3) series[parts[0]][parts[1]] = parts[2];
        return;
    }
    each(*this, {[&](const std::string& n, double& x, double low, double high) { if (n == name) if (const double v = std::atof(value.c_str()); std::isfinite(v)) x = std::clamp(v, low, high); },
                 [&](const std::string& n, int& x, int low, int high) { if (n == name) x = std::clamp(std::atoi(value.c_str()), low, high); },
                 [&](const std::string& n, bool& x) { if (n == name) x = value == "1"; }, [&](const std::string& n, std::string& x) { if (n == name) x = unpacked(value); }});
}

void Options::takeLook(const Options& f) {
    width = f.width; height = f.height; grow = f.grow; letters = f.letters; thick = f.thick;
    frame = f.frame; grid = f.grid; marks = f.marks; colors = f.colors; background = f.background; dots = f.dots;
    legend = f.legend; columns = f.columns; legendFrame = f.legendFrame; scale = f.scale;
    box = f.box; numbers = f.numbers; output = f.output;
}

double numberOf(const std::string& text, const Values& constants) {
    if (text.find_first_not_of(' ') == std::string::npos) return NAN;
    // 3e-6 is a number here, although in a formula it is 3 times e minus 6
    char* end = nullptr;
    const double plain = std::strtod(text.c_str(), &end);
    if (end != text.c_str() && std::string(end).find_first_not_of(' ') == std::string::npos && std::isfinite(plain)) return plain;
    try {
        const Statement s = parseStatement(text, {});
        if (!s.lhs || !s.relation.empty() || !s.defines.empty()) return NAN;
        const Value v = compute(s.lhs, constants, {});
        return v.im == 0 ? v.re : NAN;
    } catch (const ExpressionError&) { return NAN; }
}

std::vector<glm::dvec2> simpler(const std::vector<glm::dvec2>& p, double error) {
    if (p.size() < 3) return p;
    // D. Douglas and T. Peucker, 1973: the point that is farthest from the line between the ends stays, and each half is another line
    std::vector<char> keep(p.size(), 0);
    keep.front() = keep.back() = 1;
    std::vector<std::pair<size_t, size_t>> parts = {{0, p.size() - 1}};
    while (!parts.empty()) {
        const auto [a, b] = parts.back();
        parts.pop_back();
        const glm::dvec2 along = p[b] - p[a];
        const double length = glm::length(along);
        double most = error;
        size_t best = 0;
        for (size_t i = a + 1; i < b; i++) {
            const glm::dvec2 q = p[i] - p[a];
            const double s = length > 0 ? std::clamp(glm::dot(q, along) / (length * length), 0.0, 1.0) : 0, d = glm::length(q - along * s);
            if (d > most) { most = d; best = i; }
        }
        if (best) { keep[best] = 1; parts.push_back({a, best}); parts.push_back({best, b}); }
    }
    std::vector<glm::dvec2> out;
    for (size_t i = 0; i < p.size(); i++) if (keep[i]) out.push_back(p[i]);
    return out;
}

} // namespace figure
