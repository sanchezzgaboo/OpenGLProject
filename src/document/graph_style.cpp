// Colors, widths and opacity of the lines, that can be written with the names of other lines
#include "document/graph_parts.h"
#include "algebra/facts.h"
#include "algebra/series.h"
#include "algebra/vectors.h"
#include "drawing/colors.h"
#include "numeric/fit.h"
#include "numeric/region3d.h"

#include <numeric>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <thread>

using namespace reading;

// C = hsv(40x, 1, 1): the components can use x, y and z, and then the shaders calculate it in each point
void Graph::paintColor(Expression& e, const NodePtr& color) {
    std::set<std::string> names;
    collectVariables(color, names, &functions);
    Budget budget(QUICK);
    const auto at = [&](double p) {
        Values values = constants;
        for (const std::string& c : COORDINATES) values[c] = p;
        glm::vec3 c;
        for (int i = 0; i < 3; i++) {
            const Value v = compute(color->args[i], values, functions);
            if (v.im != 0) throw ExpressionError("The parts of a color must be real numbers");
            c[i] = std::isfinite(v.re) ? (float)v.re : 0;
        }
        return toRgb(color->name, c);
    };
    try {
        e.tint = at(0);
        if (std::none_of(names.begin(), names.end(), [](const std::string& n) { return COORDINATES.count(n) > 0; })) return;
        for (int i = 0; i < 16; i++) e.shades.push_back(at((i - 7.5) * 0.4));
        std::string parts[3];
        for (int i = 0; i < 3; i++) {
            const ShaderCode code = toGLSL(color->args[i], constants, functions, options, PROJECTIONS[0], reach_, true);
            if (!code.tables.empty() || code.terms > 60) throw ExpressionError("This color has too many terms");
            // The names cannot be the ones of the function that uses the color
            // Other names for its functions: f_ and s_ at the start of a word, and F
            const std::string number = std::to_string(i), &from = code.source;
            const auto start = [&](size_t k) { return k == 0 || !(std::isalnum((unsigned char)from[k - 1]) || from[k - 1] == '_'); };
            std::string source;
            for (size_t k = 0; k < from.size(); k++) {
                if ((from[k] == 'f' || from[k] == 's') && k + 1 < from.size() && from[k + 1] == '_' && start(k)) source += "k" + number;
                if (from.compare(k, 8, "float F(") == 0 && start(k)) { source += "float k_part" + number + "("; k += 7; } else source += from[k];
            }
            std::istringstream lines(source);
            for (std::string line; std::getline(lines, line);) if (line.rfind("uniform", 0) != 0 || e.paint.find(line) == std::string::npos) e.paint += line + "\n";
            for (const std::string& u : code.uniforms) e.uniforms.insert(u);
        }
        e.paint += "vec3 paint(vec3 p) { return k_" + color->name + "(vec3(k_part0(p.x, p.y, p.z), k_part1(p.x, p.y, p.z), k_part2(p.x, p.y, p.z))); }\n";
    } catch (const TooHeavy&) { throw ExpressionError("This color takes too long to calculate"); }
    catch (const NeedsProcessor& error) { throw ExpressionError(error.what()); }
    catch (const TooManyTerms&) { throw ExpressionError("This color has too many terms"); }
}

// 3e7 in a box is a number, although in a line it is 3 e 7
bool reading::plainNumber(const std::string& text, double& v) {
    if (text.find_first_not_of("0123456789.eE+- ") != std::string::npos || text.find_first_of("0123456789") == std::string::npos) return false;
    const char* start = text.c_str();
    char* end = nullptr;
    v = std::strtod(start, &end);
    while (*end == ' ') end++;
    return end != start && !*end;
}

// Colors and numbers of the styles
void Graph::applyStyles() {
    const auto number = [&](const std::string& text, float otherwise, float low, float high) {
        if (text.find_first_not_of(' ') == std::string::npos) return otherwise;
        if (double v; plainNumber(text, v)) return std::clamp((float)v, low, high);
        try {
            Budget budget(QUICK / 20);
            const Value v = compute(parseStatement(text, {}, options).lhs, constants, functions);
            return std::isfinite(v.re) ? std::clamp((float)v.re, low, high) : otherwise;
        } catch (const std::exception&) { return otherwise; } catch (const TooHeavy&) { return otherwise; }
    };
    const auto numberExactly = [&](const std::string& text) -> double {
        if (double v; plainNumber(text, v)) return v;
        try {
            Budget budget(QUICK / 20);
            const Value v = compute(parseStatement(text, {}, options).lhs, constants, functions);
            return v.im == 0 ? v.re : NAN;
        } catch (const std::exception&) { return NAN; } catch (const TooHeavy&) { return NAN; }
    };
    field.offset = number(field.at, 0, -1e9f, 1e9f);
    field.thickness = number(field.radius, (float)FieldOptions().thickness, 1e-9f, 1e9f);
    field.degrees = number(field.temperature, 20, -200, 1500);
    field.hertz = number(field.frequency, 0, 0, 1e12f);
    if (antenna) {
        const AntennaOptions normal;
        ant.megahertz = number(ant.frequency, (float)normal.megahertz, 1e-6f, 1e7f);
        ant.thickness = number(ant.radius, (float)normal.thickness, 1e-9f, 1e6f);
        ant.from = number(ant.low, (float)(ant.megahertz * 0.5), 1e-6f, 1e7f);
        ant.to = number(ant.high, (float)(ant.megahertz * 1.5), 1e-6f, 1e7f);
        ant.offset = number(ant.at, 0, -1e9f, 1e9f);
    }
    if (wave) analyzeLine([&](const std::string& text) { return (double)numberExactly(text); });
    if (motor) analyzeMotor([&](const std::string& text) { return (double)numberExactly(text); });
    if (quantum) analyzeQuantum([&](const std::string& text) { return (double)numberExactly(text); });
    for (Expression& e : expressions) e.piece = nullptr;
    analyzeCuts(numberExactly);
    // The smoke of a piece has the color of its line, so the colors are known before the pieces
    for (Expression& e : expressions) {
        if (e.kind == Kind::Color) continue;
        if (e.style.custom >= 0) e.tint = fromHex(e.style.custom);
        if (!e.style.colorName.empty()) for (const Expression& c : expressions) if (c.kind == Kind::Color && c.name == e.style.colorName) e.tint = c.tint;
    }
    if (materials) { analyzeParts(numberExactly); analyzePieces(numberExactly); }
    for (Expression& e : expressions) if (e.solid) {
        const auto axis = e.start.find("open"), at = e.start.find("openat");
        e.openAxis = axis == e.start.end() || axis->second.size() != 1 || axis->second[0] < 'x' || axis->second[0] > 'z' ? -1 : axis->second[0] - 'x';
        e.openAt = at == e.start.end() || at->second.empty() ? 0 : numberExactly(at->second);
    }
    for (Expression& e : expressions) {
        if (e.kind == Kind::Color) continue;
        if (magnetic && e.kind == Kind::Curve)
            e.amperes = number(e.current, e.current.find_first_not_of(' ') == std::string::npos ? 1 : NAN, -1e12f, 1e12f);
        if (antenna && e.kind == Kind::Curve) {
            const auto at = e.start.find("feed");
            e.feed = at == e.start.end() ? -1 : number(at->second, -1, 0, 1);
            e.volts = 1;
            if (e.current.find_first_not_of(' ') != std::string::npos) try {
                Budget budget(QUICK / 20);
                const Value v = compute(parseStatement(e.current, {}, options).lhs, constants, functions);
                e.volts = std::isfinite(v.re) && std::isfinite(v.im) ? std::complex<double>(v.re, v.im) : NAN;
            } catch (const std::exception&) { e.volts = NAN; } catch (const TooHeavy&) { e.volts = NAN; }
        }
        e.opacity = number(e.style.opacity, 1, 0, 1);
        e.lineWidth = number(e.style.width, -1, 0, 50);
        e.fillOpacity = number(e.style.fillOpacity, -1, 0, 1);
        if (e.style.colorName.empty()) continue;
        for (const Expression& c : expressions) {
            if (c.kind != Kind::Color || c.name != e.style.colorName) continue;
            e.tint = c.tint;
            e.shades = c.shades;
            if (!e.function && !e.shape) break;
            e.paint = c.paint;
            e.uniforms.insert(c.uniforms.begin(), c.uniforms.end());
        }
    }
}
