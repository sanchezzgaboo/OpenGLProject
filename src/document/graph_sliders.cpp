// Sliders: their value, their limits and their movement. Also the points that are dragged, because they change the numbers of the text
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

// "V = 24{4 <= V <= 48}" as "V = 24" and the part of the limits, which is empty when there are none. The limits can be written inside or
// after an exponent, and there can be other braces before them, such as the ones of a fraction
static std::pair<std::string, std::string> splitLimits(const std::string& text) {
    const size_t equal = text.find('=');
    if (equal == std::string::npos) return {text, ""};
    size_t brace = text.find("\\left\\{", equal);
    if (brace == std::string::npos) brace = text.find("\\{", equal);
    for (size_t i = equal + 1, depth = 0; brace == std::string::npos && i < text.size(); i++) {
        if (text[i] != '{') continue;
        size_t end = i;                                // a brace with a comparison directly inside
        for (depth = 0; end < text.size(); end++) {
            if (text[end] == '{') depth++;
            else if (text[end] == '}' && --depth == 0) break;
            else if (depth == 1 && (text[end] == '<' || text[end] == '>' || text.compare(end, 3, "\\le") == 0 || text.compare(end, 3, "\\ge") == 0) && text.compare(end, 5, "\\left") != 0) { brace = i; break; }
        }
    }
    if (brace == std::string::npos) return {text, ""};
    std::string before = text.substr(0, brace), limits = text.substr(brace);
    const auto trim = [&] { while (!before.empty() && before.back() == ' ') before.pop_back(); };
    const auto ends = [&](const char* s) { const size_t n = std::strlen(s); return before.size() >= n && before.compare(before.size() - n, n, s) == 0; };
    int open = 0;
    for (const char c : before) open += (c == '{') - (c == '}');
    for (; open > 0; open--) {                         // the ones that close after the limits
        trim();
        if (ends("^{")) before.erase(before.size() - 2); else before += "}";
        while (!limits.empty() && limits.back() == ' ') limits.pop_back();
        if (!limits.empty() && limits.back() == '}') limits.pop_back();
    }
    trim();
    for (const char* empty : {"^{}", "^{ }", "^"}) if (ends(empty)) { before.erase(before.size() - std::strlen(empty)); trim(); }
    return {before, limits};
}

void Graph::setSlider(Expression& e, double value) {
    const double range = std::fabs(e.sliderMax - e.sliderMin);
    // Three digits more than the range are enough to move smoothly
    const double step = e.step > 0 ? e.step : e.integer ? 1 : std::pow(10.0, std::floor(std::log10(range > 0 ? range : 1.0)) - 2);
    // With a step written by the user, the values are counted from the first one
    const double origin = e.step > 0 ? e.sliderMin : 0;
    value = std::clamp(origin + std::round((value - origin) / step) * step, e.sliderMin, e.sliderMax);
    if (e.step > 0 && value == e.sliderMax) value = origin + std::floor((value - origin) / step + 1e-9) * step;
    char text[64];
    std::snprintf(text, sizeof text, "%.*f", e.step > 0 ? 10 : std::clamp((int)std::ceil(-std::log10(step)), 0, 12), value);
    std::string number = text;
    if (number.find('.') != std::string::npos) {
        number.erase(number.find_last_not_of('0') + 1);
        if (number.back() == '.') number.pop_back();
    }
    if (number == "-0") number = "0";
    const std::string limits = e.limited ? splitLimits(e.text).second : "";       // { } with the limits stays as it was written
    // Braces keep a long subscript together: x_{12}
    const size_t subscript = e.name.find('_');
    e.text = (subscript == std::string::npos ? e.name : e.name.substr(0, subscript) + "_{" + e.name.substr(subscript + 1) + "}") + " = " + number + limits;
}

// A part of a point can move when it is a number, or only the name of a slider
bool Graph::movable(const Graph& graph, const Expression& e, int part) {
    if (e.kind != Kind::Point || !e.shape || part >= (int)e.shape->parts.size()) return false;
    const NodePtr& n = e.shape->parts[part];
    if (isLiteral(n)) return true;
    return n->type == Node::Type::Variable && std::any_of(graph.expressions.begin(), graph.expressions.end(), [&](const Expression& s) { return s.kind == Kind::Slider && s.name == n->name; });
}

void Graph::moveTo(Expression& e, glm::dvec2 place, glm::dvec2 pixel) {
    std::string texts[2];
    const std::shared_ptr<const Shape> shape = e.shape;
    bool numbers = false;
    for (int k = 0; k < 2; k++) {
        if (!movable(*this, e, k)) continue;
        const NodePtr& n = shape->parts[k];
        if (n->type == Node::Type::Variable) {
            for (Expression& s : expressions) if (s.kind == Kind::Slider && s.name == n->name) { s.playing = false; setSlider(s, place[k]); }
            continue;
        }
        // Only the digits that can be seen
        const int digits = std::clamp((int)std::ceil(-std::log10(pixel[k])), 0, 12);
        char text[64];
        std::snprintf(text, sizeof text, "%.*f", digits, place[k]);
        texts[k] = text;
        if (texts[k].find('.') != std::string::npos) { texts[k].erase(texts[k].find_last_not_of('0') + 1); if (texts[k].back() == '.') texts[k].pop_back(); }
        if (texts[k] == "-0") texts[k] = "0";
        numbers = true;
    }
    if (!numbers) return;
    // The other part stays as it was written
    size_t open = e.text.find('('), close = e.text.rfind(')'), comma = std::string::npos;
    if (open == std::string::npos || close == std::string::npos) return;
    if (close >= 6 && e.text.compare(close - 6, 6, "\\right") == 0) close -= 6;
    for (size_t i = open + 1, depth = 0; i < close; i++) {
        const char c = e.text[i];
        if (c == '(' || c == '{' || c == '[') depth++;
        if (c == ')' || c == '}' || c == ']') depth--;
        if (c == ',' && depth == 0) { comma = i; break; }
    }
    if (comma == std::string::npos) return;
    if (texts[0].empty()) texts[0] = e.text.substr(open + 1, comma - open - 1);
    if (texts[1].empty()) texts[1] = e.text.substr(comma + 1, close - comma - 1);
    e.text = e.text.substr(0, open + 1) + texts[0] + "," + texts[1] + e.text.substr(close);
}

bool Graph::setLimits(Expression& e, const std::string& low, const std::string& high, const std::string& step) {
    auto calculate = [&](const std::string& text, double& out) {
        try {
            Budget budget(QUICK);
            const Value v = compute(parseStatement(text, {}, options).lhs, constants, functions);
            if (v.im != 0 || !std::isfinite(v.re)) return false;
            out = v.re;
            return true;
        } catch (const ExpressionError&) { return false; }
        catch (const TooHeavy&) { return false; }
    };
    double a = 0, b = 0, c = 0;
    if (!calculate(low, a) || !calculate(high, b) || !(a < b)) return false;
    if (step.find_first_not_of(' ') != std::string::npos && (!calculate(step, c) || c < 0)) return false;
    const bool changed = a != e.sliderMin || b != e.sliderMax;
    e.step = c;
    if (e.limited && changed) {                    // they are also in the text
        const auto [before, limits] = splitLimits(e.text);
        if (!limits.empty()) e.text = before + "\\left\\{" + low + "\\le " + e.text.substr(0, e.text.find('=')) + "\\le " + high + "\\right\\}";
    }
    e.sliderMin = a; e.sliderMax = b;
    return true;
}

bool Graph::animate(double seconds) {
    bool changed = false;
    for (Expression& e : expressions) {
        if (e.kind == Kind::Empty && !e.text.empty()) continue;            // the list is new
        if (e.kind != Kind::Slider) { e.playing = false; continue; }
        if (!e.playing) continue;
        double& v = e.exactValue;
        const double range = e.sliderMax - e.sliderMin;
        if (std::fabs(v - e.value.re) > std::max(std::fabs(range) * 0.02, std::max(e.integer ? 1.0 : 0.0, e.step))) v = e.value.re;
        v += (e.animation == Animation::Bounce ? e.direction : 1) * seconds * e.speed * range / sweepTime;
        if (v >= e.sliderMax) switch (e.animation) {
        case Animation::Bounce: v = e.sliderMax; e.direction = -1; break;
        case Animation::Repeat: v = e.sliderMin + std::fmod(v - e.sliderMin, range); break;
        case Animation::Once: v = e.sliderMax; e.playing = false; break;
        case Animation::Forever: if (e.limited) { v = e.sliderMax; e.playing = false; } else { e.sliderMin += v - e.sliderMax; e.sliderMax = v; } break;
        }
        if (v <= e.sliderMin) { v = e.sliderMin; e.direction = 1; }
        const std::string before = e.text;
        setSlider(e, v);
        changed = changed || e.text != before;
    }
    return changed;
}
