// From a graph in 2D to the data of a figure. See collect.h
#include "figure/collect.h"
#include "document/mathfield.h"
#include "drawing/dashes.h"

#include <algorithm>
#include <cmath>
#include <set>

namespace figure {

using Trace = ::Path;                          // of shapes.h, in the units of the graph

glm::vec3 paperColor(glm::vec3 c, int colors) {
    if (colors != Options::Paper) return c;
    // The colors of a dark theme are light. WCAG asks for a contrast of 3 for drawings, and this is the luminance that has it with white
    const auto light = [](glm::vec3 v) { const auto one = [](float x) { return x <= 0.04045f ? x / 12.92f : std::pow((x + 0.055f) / 1.055f, 2.4f); }; return 0.2126f * one(v.r) + 0.7152f * one(v.g) + 0.0722f * one(v.b); };
    for (int i = 0; i < 60 && light(c) > 0.3f; i++) c *= 0.97f;
    return c;
}

std::string legendName(const Expression& e) {
    if (e.isTable()) return e.text;
    std::string all = MathField(e.text).latex();
    if (const size_t brace = all.find("\\left\\{"); brace != std::string::npos && brace > 0) all = all.substr(0, brace);       // without its restrictions
    int depth = 0;
    size_t equal = std::string::npos;
    for (size_t i = 0; i < all.size() && equal == std::string::npos; i++) { if (all[i] == '{' || all[i] == '(') depth++; if (all[i] == '}' || all[i] == ')') depth--; if (all[i] == '=' && !depth) equal = i; }
    if (equal == std::string::npos) return "$" + all + "$";
    std::string left = all.substr(0, equal), right = all.substr(equal + 1);
    while (!left.empty() && left.back() == ' ') left.pop_back();
    if (left == "y" || left == "x") return "$" + (left == "x" ? all : right) + "$";
    return "$" + (e.kind == Kind::CurveY || e.kind == Kind::Curve || e.kind == Kind::Point ? left : all) + "$";
}

void applyLook(Series& s, const std::map<std::string, std::string>& values, const std::string& usual) {
    const auto text = [&](const char* name) { const auto it = values.find(name); return it == values.end() ? std::string() : it->second; };
    const auto number = [&](const char* name, double normal, double low, double high) { const std::string t = text(name); if (t.empty()) return normal; const double v = std::atof(t.c_str()); return std::isfinite(v) ? std::clamp(v, low, high) : normal; };
    s.named = !text("f_name").empty();
    s.name = s.named ? text("f_name") : usual;
    if (text("f_hide") == "1") s.name.clear();
    s.panel = (int)number("f_panel", s.panel + 1, 1, PANELS) - 1;
    s.plot = (int)number("f_plot", s.plot, 0, 5);
    s.mark = (int)number("f_mark", s.mark, 0, 8);
    s.size = number("f_size", s.size, 0.2, 20);
    s.each = (int)number("f_each", s.each, 1, 10000);
    s.width = number("f_width", s.width, 0, 20);
    if (const int dash = (int)number("f_dash", 0, 0, 6)) s.dash = dash;
    s.spread = text("f_error");
    if (const std::string c = text("f_color"); c.size() == 6) s.color = fromHex((int)std::strtol(c.c_str(), nullptr, 16));
}

Request requestOf(const Graph& graph, const Theme& theme, const Settings& settings, const Options& o, Data base) {
    Request r;
    base.constants = graph.constants;
    std::string key;
    if (base.list && !base.space) for (const Expression& e : graph.expressions) {
        if (!e.visible || e.kind == Kind::Error || e.kind == Kind::Loading) continue;
        Request::Item i;
        i.kind = e.kind;
        Series& s = i.look;
        s.key = std::to_string(e.id);
        s.color = paperColor(colorOf(e, theme), o.colors);
        s.opacity = e.opacity;
        // The lines of the screen have 2.6 pixels when nothing is chosen, and that is 1 point here
        s.width = o.thick * (e.lineWidth < 0 ? 1 : e.lineWidth / std::max(settings.lineWidth, 0.1f));
        const int dash = dashOf(e);
        s.dash = dash == Style::Dashed ? 2 : dash == Style::Dotted ? 3 : 1;
        i.line = e.style.lines && s.width > 0 && s.opacity > 0;
        if (e.inequality) { s.fill = !e.style.fill ? 0 : e.fillOpacity < 0 ? settings.regionOpacity : e.fillOpacity; i.inequality = e.inequality; }
        const bool curve = e.kind == Kind::CurveY || e.kind == Kind::CurveX || e.kind == Kind::Implicit;
        if (curve && e.function) i.function = e.function;
        if (curve && base.image && e.piece) { i.inequality = 0; s.fill = 0; }          // the colors of the simulation are inside of it
        if (e.kind == Kind::Curve && e.shape && e.shape->flat()) i.shape = e.shape;
        else if (e.kind == Kind::Field && e.shape && e.shape->flat()) { i.shape = e.shape; s.ends = true; s.width *= 0.6; }
        else if (e.kind == Kind::Field && !e.shape) { for (const auto& [a, b] : e.arrows) i.arrows.push_back({glm::dvec2(a), glm::dvec2(b)}); s.ends = true; }
        else if (e.kind == Kind::Point && std::isfinite(e.place.x)) { i.points.push_back(glm::dvec2(e.place)); s.plot = 4; }
        else if (e.kind == Kind::Extremes) { for (const auto& x : e.extremes) i.points.push_back(glm::dvec2(x.place)); s.plot = 4; }
        else if (e.kind == Kind::Answers) { for (const glm::dvec3& p : e.places) i.points.push_back(glm::dvec2(p)); s.plot = 4; }
        else if (e.kind == Kind::Stem) { for (const auto& [x, y] : e.points) i.points.push_back({x, y}); s.plot = 3; }
        else if (!curve) continue;
        for (const auto& [place, area] : e.impulses) i.arrows.push_back(e.kind == Kind::CurveY ? std::pair{glm::dvec2(place, 0), glm::dvec2(place, area)} : std::pair{glm::dvec2(0, place), glm::dvec2(area, place)});
        s.data = !i.points.empty();
        applyLook(s, e.start, legendName(e));
        key += s.key + ' ' + s.name + ' ' + std::to_string(s.panel) + ' ' + std::to_string(s.plot) + ' ' + std::to_string(s.mark) + ' ' + std::to_string(s.size) + ' ' + std::to_string(s.each) + ' ' + std::to_string(s.width) + ' ' + std::to_string(s.dash) + ' ' + std::to_string(toHex(s.color)) + ' ' + std::to_string(s.opacity) + ' ' + std::to_string(s.fill) + ' ' + std::to_string(i.line) + ' ' + s.spread + ';';
        r.items.push_back(std::move(i));
    }
    // The size of the axes: the same layout, without the points
    Data empty = base;
    for (const Request::Item& i : r.items) { empty.series.push_back(i.look); empty.series.back().lines.clear(); }
    const Drawing d = layout(o, empty);
    if (d.panels.empty()) return r;
    const Panel& p = d.panels[0];
    r.size = p.high - p.low;
    r.low = p.from; r.high = p.to;
    r.logX = p.logX;
    r.logY = std::any_of(d.panels.begin(), d.panels.end(), [](const Panel& q) { return q.logY; });
    for (const Panel& q : d.panels) { r.low.y = std::min(r.low.y, q.from.y); r.high.y = std::max(r.high.y, q.to.y); }
    if (d.panels.size() > 1) r.size.y = 300;                                       // each one has its limits, that are known after this
    char text[300];
    std::snprintf(text, sizeof text, "%ld %.10g %.10g %.10g %.10g %.0f %.0f %d %d %zu|", graph.version(), r.low.x, r.low.y, r.high.x, r.high.y, r.size.x / 8, r.size.y / 8, r.logX, r.logY, d.panels.size());
    r.content = text + key;
    // What the simulations put there, by some of its numbers
    for (const Series& s : base.series) {
        double sum = 0;
        size_t count = 0;
        for (const auto& l : s.lines) for (const glm::dvec2& v : l) { count++; if (std::isfinite(v.x + v.y)) sum += v.x * 1.7 + v.y * (1 + 1e-3 * (double)(count % 997)); }
        std::snprintf(text, sizeof text, "%zu %.12g %d %d %d %g %g %d %g %d %g %d;", count, sum, s.panel, s.plot, s.mark, s.size, s.width, s.dash, s.opacity, toHex(s.color), s.fill, s.each);
        r.content += s.name + text + s.spread;
    }
    std::snprintf(text, sizeof text, "%p %g %g %g %g %g", (const void*)base.image.get(), base.imageLow.x, base.imageHigh.x, base.imageHigh.y, base.bar.low, base.bar.high);
    r.content += text + base.bar.title + base.x + base.y[0];
    r.base = std::move(base);
    r.constants = graph.constants; r.functions = graph.functions; r.complexAs = graph.options.complexAs;
    return r;
}

namespace {

// Where a grid of values is negative, as closed lines around it. value gives the function at some places, in squares of the grid,
// and with it each corner of the line moves to its exact place. Outside of the grid, and where there is no value, it is positive
std::vector<std::vector<glm::dvec2>> outlines(const std::vector<double>& grid, int w, int h, const std::function<std::vector<double>(const std::vector<glm::dvec2>&)>& value) {
    const auto inside = [&](int x, int y) { return x >= 0 && y >= 0 && x < w && y < h && grid[(size_t)y * w + x] < 0; };
    // Sides of the grid that the border crosses. Each one has the next one, with the region at the left
    std::vector<int> index(2 * (size_t)(w + 2) * (h + 2), -1), next;
    std::vector<glm::dvec2> in, out;
    const auto side = [&](int x, int y, int dx, int dy) {
        int& i = index[2 * ((size_t)(y + 1) * (w + 2) + x + 1) + dy];
        if (i < 0) { i = (int)in.size(); const glm::dvec2 a(x, y), b(x + dx, y + dy); const bool first = inside(x, y); in.push_back(first ? a : b); out.push_back(first ? b : a); next.push_back(-1); }
        return i;
    };
    for (int y = -1; y < h; y++) for (int x = -1; x < w; x++) {
        const int k = (int)inside(x, y) | inside(x + 1, y) << 1 | inside(x + 1, y + 1) << 2 | inside(x, y + 1) << 3;
        if (k == 0 || k == 15) continue;
        const auto bottom = [&] { return side(x, y, 1, 0); }; const auto right = [&] { return side(x + 1, y, 0, 1); };
        const auto top = [&] { return side(x, y + 1, 1, 0); }; const auto left = [&] { return side(x, y, 0, 1); };
        const auto join = [&](int a, int b) { next[a] = b; };
        switch (k) {
        case 1: join(bottom(), left()); break;
        case 2: join(right(), bottom()); break;
        case 3: join(right(), left()); break;
        case 4: join(top(), right()); break;
        case 5: join(bottom(), left()); join(top(), right()); break;
        case 6: join(top(), bottom()); break;
        case 7: join(top(), left()); break;
        case 8: join(left(), top()); break;
        case 9: join(bottom(), top()); break;
        case 10: join(right(), bottom()); join(left(), top()); break;
        case 11: join(right(), top()); break;
        case 12: join(left(), right()); break;
        case 13: join(bottom(), right()); break;
        case 14: join(left(), bottom()); break;
        }
    }
    // The border is between both ends: the half that has it is divided again
    std::vector<glm::dvec2> middle(in.size());
    const auto beyond = [&](glm::dvec2 p) { return p.x < 0 || p.y < 0 || p.x > w - 1 || p.y > h - 1; };
    for (int turn = 0; turn < 12; turn++) {
        for (size_t i = 0; i < in.size(); i++) middle[i] = 0.5 * (in[i] + out[i]);
        const std::vector<double> v = value(middle);
        for (size_t i = 0; i < in.size(); i++) (!beyond(middle[i]) && v[i] < 0 ? in : out)[i] = middle[i];
    }
    std::vector<std::vector<glm::dvec2>> all;
    std::vector<char> done(in.size());
    for (size_t i = 0; i < in.size(); i++) {
        std::vector<glm::dvec2> loop;
        for (int k = (int)i; k >= 0 && !done[k]; k = next[k]) { done[k] = 1; loop.push_back(0.5 * (in[k] + out[k])); }
        if (loop.size() > 2) all.push_back(std::move(loop));
    }
    return all;
}

} // namespace

// The error of each point, from what the user wrote: a number, a percentage of the value, or a formula with x and y
static std::vector<double> errorsOf(const Series& s, const Request& r) {
    std::string text = s.spread;
    while (!text.empty() && text.back() == ' ') text.pop_back();
    const bool percent = !text.empty() && text.back() == '%';
    if (percent) text.pop_back();
    std::set<std::string> names;
    for (const auto& f : r.functions) names.insert(f.first);
    const Statement formula = parseStatement(text, names);
    if (!formula.lhs || !formula.relation.empty() || !formula.defines.empty()) throw ExpressionError("The error of a line is a number, a percentage such as 5%, or a formula with x and y");
    std::vector<double> out;
    Values values = r.constants;
    for (const auto& l : s.lines) for (const glm::dvec2& v : l) {
        values["x"] = v.x; values["y"] = v.y;
        const Value e = compute(formula.lhs, values, r.functions);
        out.push_back(percent ? std::fabs(e.re * v.y) / 100 : std::fabs(e.re));
    }
    return out;
}

void collect(const Request& r, const Newest<Request, Data>::Send& send) {
    Data d = r.base;
    // The axes with logarithms are followed by their exponents
    const auto in = [](double v, bool log) { return log ? std::log10(v) : v; };
    const auto back = [](double v, bool log) { return log ? std::pow(10.0, v) : v; };
    const glm::dvec2 low(in(r.low.x, r.logX), in(r.low.y, r.logY)), high(in(r.high.x, r.logX), in(r.high.y, r.logY)), unit = (high - low) / r.size;
    Sight sight;
    const glm::dvec2 margin = 6.0 * unit;                                      // a little more than the axes, so the ends of the lines are not seen
    sight.low = glm::dvec3(low - margin, -1); sight.high = glm::dvec3(high + margin, 1);
    sight.pixel = glm::dvec3(0.2 * unit, 1);
    const bool logs = r.logX || r.logY;
    for (size_t at = 0; at < r.items.size(); at++) {
        const Request::Item& i = r.items[at];
        Background::progress((double)at / r.items.size());
        Series s = i.look;
        const auto take = [&](const std::vector<Trace>& paths) {
            for (const Trace& p : clipPaths(paths, sight.low - glm::dvec3(glm::dvec2(high - low), 0), sight.high + glm::dvec3(glm::dvec2(high - low), 0))) {
                std::vector<glm::dvec2> line;
                for (const glm::dvec3& q : p) line.push_back(glm::dvec2(q) / unit);
                line = simpler(line, 0.02);
                for (glm::dvec2& q : line) q = {back(q.x * unit.x, r.logX), back(q.y * unit.y, r.logY)};
                if (line.size() > 1) s.lines.push_back(std::move(line));
            }
        };
        const auto logged = [&](glm::dvec3 p) { if (r.logX) p.x = p.x > 0 ? std::log10(p.x) : NAN; if (r.logY) p.y = p.y > 0 ? std::log10(p.y) : NAN; if (!std::isfinite(p.x + p.y)) p = glm::dvec3(NAN); return p; };
        try {
            if (i.function && i.kind != Kind::Implicit) {
                const bool up = i.kind == Kind::CurveY;
                const auto f = LongFunction::build(i.function, r.constants, r.functions, {up ? "x" : "y"}, r.complexAs);
                const int a = up ? 0 : 1;
                const bool logAlong = up ? r.logX : r.logY, logAcross = up ? r.logY : r.logX;
                const auto run = [&](const std::vector<double>& t) {
                    std::vector<double> x(t), v(t.size());
                    if (logAlong) for (double& q : x) q = std::pow(10.0, q);
                    const double* inputs[] = {x.data()};
                    f->run(inputs, x.size(), v.data());
                    std::vector<glm::dvec3> p(t.size(), glm::dvec3(0));
                    for (size_t k = 0; k < t.size(); k++) {
                        const double q = logAcross ? v[k] > 0 ? std::log10(v[k]) : NAN : v[k];
                        p[k] = std::isfinite(q) ? up ? glm::dvec3(t[k], q, 0) : glm::dvec3(q, t[k], 0) : glm::dvec3(NAN);
                    }
                    return p;
                };
                const std::vector<Trace> paths = followPoints(run, sight.low[a], sight.high[a], sight);
                if (i.inequality && s.fill > 0) {
                    // From the curve until the border of the drawing
                    const double border = i.inequality < 0 ? sight.low[1 - a] : sight.high[1 - a];
                    for (const Trace& p : paths) {
                        std::vector<glm::dvec2> line;
                        for (const glm::dvec3& q : p) line.push_back(glm::clamp(glm::dvec2(q), glm::dvec2(sight.low), glm::dvec2(sight.high)) / unit);
                        line = simpler(line, 0.02);
                        for (const double end : {p.back()[a], p.front()[a]}) { glm::dvec2 q; q[a] = end; q[1 - a] = border; line.push_back(q / unit); }
                        for (glm::dvec2& q : line) q = {back(q.x * unit.x, r.logX), back(q.y * unit.y, r.logY)};
                        s.region.push_back(std::move(line));
                    }
                }
                if (i.line) take(paths);
            } else if (i.function) {
                const auto f = LongFunction::build(i.function, r.constants, r.functions, {"x", "y"}, -1);
                // Two values for each point of the paper, or fewer when the function takes long
                const double each = f->terms() > 200 ? 1 : 0.5;
                const int w = std::min((int)std::ceil((sight.high.x - sight.low.x) / unit.x / each) + 1, 1400), h = std::min((int)std::ceil((sight.high.y - sight.low.y) / unit.y / each) + 1, 1400);
                const glm::dvec2 corner(sight.low), cell = glm::dvec2(sight.high - sight.low) / glm::dvec2(w - 1, h - 1);
                const auto place = [&](glm::dvec2 g) { const glm::dvec2 q = corner + g * cell; return glm::dvec2(back(q.x, r.logX), back(q.y, r.logY)); };
                const auto value = [&](const std::vector<glm::dvec2>& all) {
                    std::vector<double> x(all.size()), y(all.size()), v(all.size());
                    for (size_t k = 0; k < all.size(); k++) { const glm::dvec2 q = place(all[k]); x[k] = q.x; y[k] = q.y; }
                    const double* inputs[] = {x.data(), y.data()};
                    f->run(inputs, all.size(), v.data());
                    if (i.inequality > 0) for (double& q : v) q = -q;
                    return v;
                };
                std::vector<double> x((size_t)w * h), y(x.size()), v(x.size());
                for (int b = 0; b < h; b++) for (int a = 0; a < w; a++) { const glm::dvec2 q = place({a, b}); x[(size_t)b * w + a] = q.x; y[(size_t)b * w + a] = q.y; }
                const double* inputs[] = {x.data(), y.data()};
                f->run(inputs, x.size(), v.data());
                if (i.inequality && s.fill > 0) {
                    std::vector<double> g(v);
                    if (i.inequality > 0) for (double& q : g) q = -q;
                    for (auto& loop : outlines(g, w, h, value)) {
                        for (glm::dvec2& q : loop) q = q * cell / unit;
                        loop = simpler(loop, 0.02);
                        if (loop.size() < 3) continue;
                        for (glm::dvec2& q : loop) q = place(q * unit / cell);
                        s.region.push_back(std::move(loop));
                    }
                }
                if (i.line) {
                    const std::vector<float> values(v.begin(), v.end());
                    for (const Line& l : followEquation(values, w, h, 1)) {
                        std::vector<glm::dvec2> line;
                        for (const glm::vec2& q : l) line.push_back(glm::dvec2(q) * cell / unit);
                        line = simpler(line, 0.02);
                        for (glm::dvec2& q : line) q = place(q * unit / cell);
                        if (line.size() > 1) s.lines.push_back(std::move(line));
                    }
                }
            } else if (i.shape && i.kind == Kind::Curve) {
                sight.reach = std::hypot(std::max(std::fabs(r.low.x), std::fabs(r.high.x)), std::max(std::fabs(r.low.y), std::fabs(r.high.y)));
                const auto run = [&](const std::vector<double>& t) { const double* values[] = {t.data()}; auto p = i.shape->run(values, t.size()); if (logs) for (glm::dvec3& q : p) q = logged(q); return p; };
                if (i.line) take(followPoints(run, i.shape->parameters[0].from(sight.reach), i.shape->parameters[0].to(sight.reach), sight));
            } else if (i.shape) {                                              // a field: one arrow every 22 points
                Sight all = sight;
                glm::dvec3 spacing(1);
                all.low = glm::dvec3(low, -1); all.high = glm::dvec3(high, 1);
                for (int k = 0; k < 2; k++) spacing[k] = 22 * unit[k];
                all.pixel = glm::dvec3(unit, 1);
                if (!logs) for (const Arrow& a : arrowsOf(*i.shape, all, spacing)) s.lines.push_back({glm::dvec2(a.from), glm::dvec2(a.to)});
            } else if (!i.points.empty()) s.lines.push_back(i.points);
        } catch (const ExpressionError& e) { if (d.problem.empty()) d.problem = e.what(); }
        if (!i.arrows.empty()) {
            Series arrows = s;
            arrows.ends = true; arrows.lines.clear(); arrows.region.clear(); arrows.data = true; arrows.plot = 0; arrows.mark = 0;
            for (const auto& [a, b] : i.arrows) arrows.lines.push_back({a, b});
            if (!s.lines.empty() || !s.region.empty()) arrows.name.clear();
            d.series.push_back(std::move(arrows));
        }
        if (!s.lines.empty() || !s.region.empty()) d.series.push_back(std::move(s));
    }
    for (Series& s : d.series) if (s.data && !s.ends && !s.spread.empty()) {
        try { s.errors = errorsOf(s, r); } catch (const ExpressionError& e) { if (d.problem.empty()) d.problem = e.what(); }
    }
    send(std::move(d));
}

} // namespace figure
