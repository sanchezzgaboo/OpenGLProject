// Integrals over a curve, a surface or a region become integrals with limits. When a theorem gives another way, both are kept
#include "algebra/vectors_parts.h"
#include "numeric/fit.h"
#include "numeric/matrices.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <mutex>
#include <numeric>
#include <optional>

using namespace several;

// ------------------------------------------------------------------ Curves, surfaces and regions

Vectors::Shape_ Vectors::shapeOf(const NodePtr& region, const Names& names) {
    Shape_ s;
    if (isComparison(region)) { listConditions(go(region, names).cells[0], s.conditions); return s; }
    const auto d = definitions_.find(region->name);
    const char* help = " is not a curve, a surface nor a region. For example, C = (cos(t), sin(t))";
    if (d == definitions_.end() || !d->second.node) throw ExpressionError(region->name + help);
    if (isRegionNode(d->second.node)) { listConditions(go(d->second.node, names).cells[0], s.conditions); return s; }
    const State& state = stateOf(region->name);
    if (state.is == State::Failed || state.is == State::Inline) throw ExpressionError(state.error);
    if (state.is != State::Many || (state.value.rows != 2 && state.value.rows != 3) || state.value.cols != 1) throw ExpressionError(region->name + help);
    s.names = d->second.params;
    std::set<std::string> open;
    for (const NodePtr& c : state.value.cells) collectVariables(c, open, &functions_);
    if (s.names.empty()) for (const std::string& n : open) if (!definitions_.count(n)) s.names.push_back(n);
    if (s.names.empty() || s.names.size() > 2) throw ExpressionError(region->name + help);
    // The same limits as its graph
    const double turn = options_.degrees ? 360 : 2 * PI;
    for (const NodePtr& c : state.value.cells) s.parts.push_back(simple(withoutConditions(c)));
    const int half = halfTurn(s.parts, s.names, turn, known(), functions_);
    for (const std::string& n : s.names) {
        double high = isAngle(n) ? (n == "phi" && s.names.size() == 2 ? turn / 2 : turn) : 1;
        NodePtr low, up;
        for (const NodePtr& c : state.value.cells) readLimits(c, n, low, up);
        if (const auto w = d->second.domain.find(n); w != d->second.domain.end()) {
            const auto read = [&](const std::string& text, NodePtr& out) { if (text.find_first_not_of(' ') != std::string::npos) out = parseStatement(text, {}, options_).lhs; };
            read(w->second.first, low); read(w->second.second, up);
        }
        if (!up && !low && s.names.size() == 2 && half == (int)s.high.size()) high = turn / 2;
        else if (!up && !isAngle(n)) {
            NodePtr all = num(0);
            for (const NodePtr& p : s.parts) all = add(all, p);
            double period = findPeriod(all, n, known(), functions_);
            if (s.names.size() == 1 && period <= 0) for (const NodePtr& p : s.parts) period = std::max(period, findPeriod(p, n, known(), functions_));
            if (period > 0 && period <= 200 * turn) high = period;
        }
        s.low.push_back(low ? low : num(0));
        s.high.push_back(up ? up : options_.degrees ? num(high) : angle(high));
    }
    return s;
}

bool Vectors::closed(const Shape_& s) {
    if (s.names.size() == 1) {
        for (const NodePtr& p : s.parts) {
            const double a = at(renamedIn(p, s.names, s.low)), b = at(renamedIn(p, s.names, s.high));
            if (!(std::fabs(a - b) < 1e-9 * (1 + std::fabs(a)))) return false;
        }
        return true;
    }
    // The edges of a closed surface cancel each other, for any field
    double limits[2][2];
    for (int i = 0; i < 2; i++) { limits[i][0] = at(s.low[i]); limits[i][1] = at(s.high[i]); }
    double total[3] = {}, size = 0;
    const int STEPS = 48;
    for (int side = 0; side < 4; side++) {
        const int moving = side / 2, fixed = 1 - moving;
        const double way = (moving == 0) == (side % 2 == 0) ? 1 : -1;
        double before[3];
        for (int i = 0; i <= STEPS; i++) {
            Values v;
            v[s.names[fixed]] = limits[fixed][side % 2];
            v[s.names[moving]] = limits[moving][0] + (limits[moving][1] - limits[moving][0]) * i / STEPS;
            double p[3];
            for (int k = 0; k < 3; k++) { p[k] = at(s.parts[k], v); if (!std::isfinite(p[k])) return false; }
            if (i) for (int k = 0; k < 3; k++) {
                const double middle = 0.5 * (p[(k + 1) % 3] + before[(k + 1) % 3]) + 0.3 * (p[(k + 2) % 3] + before[(k + 2) % 3]) * (p[k] + before[k]);
                total[k] += way * middle * (p[k] - before[k]);
                size += std::fabs(middle * (p[k] - before[k]));
            }
            std::copy(p, p + 3, before);
        }
    }
    return std::fabs(total[0]) + std::fabs(total[1]) + std::fabs(total[2]) <= 1e-9 * (size + 1e-9);
}

NodePtr Vectors::alongCurve(const Shape_& c, const Nodes& field) const {
    if (Listening::on() && c.names.size() == 1) Listening::tell({"curve", {c.low[0], c.high[0]}, c.names, {{(int)c.parts.size(), 1, true, c.parts}, {(int)field.size(), 1, true, field}}, {}, ""});
    NodePtr s = num(0);
    for (size_t i = 0; i < c.parts.size(); i++) s = add(s, mul(renamedIn(field[i], {XYZ.begin(), XYZ.begin() + c.parts.size()}, c.parts), slope(c.parts[i], c.names[0])));
    return loop(c.names[0], c.low[0], c.high[0], simple(s));
}

NodePtr Vectors::throughSurface(const Shape_& s, const Nodes& field) const {
    if (Listening::on()) Listening::tell({"surface", {s.low[0], s.high[0], s.low[1], s.high[1]}, s.names, {{(int)s.parts.size(), 1, true, s.parts}, {(int)field.size(), 1, true, field}}, {}, ""});
    Nodes u, v, f;
    for (const NodePtr& p : s.parts) { u.push_back(slope(p, s.names[0])); v.push_back(slope(p, s.names[1])); }
    for (const NodePtr& c : field) f.push_back(renamedIn(c, XYZ, s.parts));
    return loop(s.names[0], s.low[0], s.high[0], loop(s.names[1], s.low[1], s.high[1], simple(::dot(f, ::cross(u, v)))));
}

// Lines from the origin to each point of the edge fill the region. Their parts outside of it cancel
NodePtr Vectors::inside(const Shape_& s, const NodePtr& f) const {
    const std::string q = "q_s";
    Nodes places;
    for (const NodePtr& p : s.parts) places.push_back(mul(var(q), p));
    const size_t n = s.parts.size();
    const NodePtr body = renamedIn(f, {XYZ.begin(), XYZ.begin() + n}, places);
    NodePtr volume;
    if (n == 2) volume = sub(mul(s.parts[0], slope(s.parts[1], s.names[0])), mul(s.parts[1], slope(s.parts[0], s.names[0])));
    else {
        Nodes u, v;
        for (const NodePtr& p : s.parts) { u.push_back(slope(p, s.names[0])); v.push_back(slope(p, s.names[1])); }
        volume = ::dot(s.parts, ::cross(u, v));
    }
    volume = simple(volume);
    const NodePtr line = mul(power(var(q), (double)n - 1), body);
    // The integral along the line is usually a polynomial
    NodePtr along;
    if (const NodePtr F = antiderivativeOf(line, q, functions_)) {
        along = simple(sub(renamedIn(F, {q}, {num(1)}), renamedIn(F, {q}, {num(0)})));
        for (double v : {0.31, 0.77}) {
            Values p;
            for (const std::string& name : namesIn(along)) { p[name] = v; v = std::fmod(v * 1.7 + 0.2, 1.3); }
            bool good = false;
            try { const Value r = compute(along, p, functions_); good = std::isfinite(r.re) && std::isfinite(r.im); } catch (const ExpressionError&) {}
            if (!good) { along = nullptr; break; }
        }
    }
    NodePtr body2 = along ? simple(mul(along, volume)) : loop(q, num(0), num(1), simple(mul(line, volume)));
    for (size_t i = s.names.size(); i-- > 0;) body2 = loop(s.names[i], s.low[i], s.high[i], body2);
    return body2;
}

NodePtr Vectors::potential(const Nodes& field) const {
    const size_t n = field.size();
    for (size_t i = 0; i < n; i++) for (size_t k = 0; k < i; k++) if (!zero(sub(slope(field[i], XYZ[k]), slope(field[k], XYZ[i])))) return nullptr;
    NodePtr f = num(0);
    for (size_t i = 0; i < n; i++) {
        const NodePtr rest = simple(sub(field[i], slope(f, XYZ[i])));
        if (is(rest, 0)) continue;
        const NodePtr part = antiderivativeOf(rest, XYZ[i], functions_);
        if (!part) return nullptr;
        f = simple(add(f, part));
    }
    return f;
}

// A field with curl(A) = field, when the divergence is 0: A = int_0^1 s field(s r) ds x r
std::vector<NodePtr> Vectors::vectorPotential(const Nodes& field) const {
    if (sizeOf(field[0]) + sizeOf(field[1]) + sizeOf(field[2]) > 150) return {};
    const std::string q = "q_s";
    const Nodes r = {var("x"), var("y"), var("z")};
    Nodes places, along;
    for (const NodePtr& c : r) places.push_back(mul(var(q), c));
    for (const NodePtr& c : field) {
        const NodePtr F = antiderivativeOf(mul(var(q), renamedIn(c, XYZ, places)), q, functions_);
        if (!F) return {};
        along.push_back(simple(sub(renamedIn(F, {q}, {num(1)}), renamedIn(F, {q}, {num(0)}))));
    }
    Nodes out = ::cross(along, r);
    for (NodePtr& c : out) c = simple(c);
    return out;
}

// ------------------------------------------------------------------ Limits of a region

namespace {
struct Side { NodePtr base, factor, inside; };          // base + factor sqrt(inside)
NodePtr valueOf(const Side& s) { return s.inside ? add(s.base, mul(s.factor, fun("sqrt", s.inside))) : s.base; }
NodePtr rooted(const NodePtr& n, const std::set<std::string>& positive) {     // |r| is r, and also sqrt(r^2)
    return rewrite(n, [&](const NodePtr& a) -> NodePtr {
        return a->type == Type::Call && a->name == "abs" && a->args[0]->type == Type::Variable && positive.count(a->args[0]->name) ? a->args[0] : nullptr;
    });
}
}

// Solves the conditions g < 0 for each variable, the inner one first. What the others need goes to them.
// numbers: the last variable can have limits found with numbers
bool Vectors::bounds(Nodes g, std::vector<std::string> order, const std::set<std::string>& positive, bool numbers, Box& out) {
    out.names.clear(); out.low.clear(); out.high.clear();
    for (size_t level = 0; level < order.size(); level++) {
        const std::string& v = order[level];
        const bool last = level + 1 == order.size();
        std::vector<Side> lows, highs;
        std::vector<std::pair<size_t, size_t>> pairs;       // of the same condition
        Nodes rest;
        bool failed = false;
        for (NodePtr& raw : g) {
            const NodePtr c = rooted(simple(raw), positive);
            if (!has(c, v)) { rest.push_back(c); continue; }
            const NodePtr d1 = slope(c, v), d2 = slope(d1, v), zero_ = num(0);
            const auto start = [&](const NodePtr& e) { return simple(renamedIn(e, {v}, {zero_})); };
            if (is(d2, 0)) {
                const int s = sign(d1);
                if (!s) { failed = true; break; }
                (s > 0 ? highs : lows).push_back({simple(neg(div(start(c), d1))), nullptr, nullptr});
                continue;
            }
            NodePtr A, B, C = start(c);
            bool squares = false;
            if (is(slope(d2, v), 0)) { A = simple(div(d2, num(2))); B = start(d1); }
            else if (is(slope(slope(slope(d2, v), v), v), 0) && zero(sub(c, renamedIn(c, {v}, {neg(var(v))})))) {     // a v^4 + b v^2 + c
                squares = true;
                A = simple(div(slope(slope(d2, v), v), num(24))); B = simple(div(start(d2), num(2)));
            } else { failed = true; break; }
            const int s = sign(A);
            const NodePtr disc = simple(sub(power(B, 2), mul(num(4), mul(A, C))));
            const NodePtr middle = simple(div(neg(B), mul(num(2), A)));
            if (s > 0 && !squares) {
                NodePtr inside = simple(div(disc, mul(num(4), power(A, 2))));
                // A condition over all the plane has no edge
                const int real = sign(inside);
                if (real < 0) return false;
                pairs.push_back({lows.size(), highs.size()});
                lows.push_back({middle, num(-1), inside}); highs.push_back({middle, num(1), inside});
                if (real == 0) rest.push_back(simple(neg(disc)));
            } else if (s > 0 && sign(C) < 0) {
                const NodePtr edge = add(middle, div(fun("sqrt", disc), mul(num(2), A)));
                pairs.push_back({lows.size(), highs.size()});
                lows.push_back({num(0), num(-1), edge}); highs.push_back({num(0), num(1), edge});
            } else if (s < 0 && positive.count(v) && !squares && sign(C) > 0) lows.push_back({middle, num(1), simple(div(disc, mul(num(4), power(A, 2))))});
            else { failed = true; break; }
        }
        if (positive.count(v)) lows.push_back({num(0), nullptr, nullptr});
        if (failed || lows.empty() || highs.empty()) {
            if (!last || !numbers) return false;
            // Only numbers are left: the first interval where all of them are true
            for (const NodePtr& c : g) for (const std::string& n : namesIn(c)) if (n != v && !known().count(n)) return false;
            const auto good = [&](double x) { return std::all_of(g.begin(), g.end(), [&](const NodePtr& c) { return at(c, {{v, x}}) < 0; }) && (!positive.count(v) || x > 0); };
            const auto place = [](double u) { return std::sinh(u); };
            double a = NAN, b = NAN;
            const double STEP = 1.0 / 64;
            const auto between = [&](double no, double yes) { for (int i = 0; i < 60; i++) { const double m = 0.5 * (no + yes); (good(m) ? yes : no) = m; } return 0.5 * (no + yes); };
            for (double u = -5; u <= 5 && std::isnan(b); u += STEP) {
                if (std::isnan(a)) { if (good(place(u))) { if (u == -5) return false; a = between(place(u - STEP), place(u)); } }
                else if (!good(place(u))) b = between(place(u), place(u - STEP));
            }
            if (std::isnan(b)) return false;
            for (const auto& [name, value] : known()) for (const NodePtr& c : g) if (has(c, name)) assumed_.push_back({sub(var(name), num(value.re)), 0});      // only for these values
            out.names.push_back(v); out.low.push_back(num(std::fabs(a) < 1e-12 ? 0 : a)); out.high.push_back(num(b));
            return true;
        }
        // Every lower limit goes below every upper one, and that is a condition for the variables outside
        for (size_t i = 0; i < lows.size(); i++) for (size_t k = 0; k < highs.size(); k++) {
            if (std::find(pairs.begin(), pairs.end(), std::pair{i, k}) != pairs.end()) continue;
            const Side &a = lows[i], &b = highs[k];
            if (a.inside && b.inside) {
                // Circles with the same center: only what is inside of the roots
                if (is(simple(sub(a.base, b.base)), 0) && sign(a.factor) < 0 && sign(b.factor) > 0) continue;
                rest.push_back(sub(valueOf(a), valueOf(b)));
            } else if (a.inside || b.inside) {
                // factor sqrt(inside) > w
                const NodePtr w = simple(a.inside ? div(sub(a.base, b.base), neg(a.factor)) : div(sub(a.base, b.base), b.factor)), inside = a.inside ? a.inside : b.inside;
                const int s = is(w, 0) ? 0 : sign(w), direction = a.inside ? -sign(a.factor) : sign(b.factor);
                if (direction > 0) {
                    if (is(w, 0) || s < 0) { if (sign(inside) <= 0) rest.push_back(simple(neg(inside))); }
                    else if (s > 0) rest.push_back(simple(sub(power(w, 2), inside)));
                    else rest.push_back(sub(valueOf(a), valueOf(b)));
                } else { rest.push_back(simple(sub(inside, power(w, 2)))); rest.push_back(simple(w)); }
            } else {
                const NodePtr c = simple(sub(a.base, b.base));
                if (isNumber(c) ? c->value < 0 : sign(c) < 0) continue;
                if (isNumber(c)) throw ExpressionError("This region is empty");
                rest.push_back(c);
            }
        }
        const auto choose = [&](std::vector<Side>& all, const char* f) {
            NodePtr r = simple(valueOf(all[0]));
            for (size_t i = 1; i < all.size(); i++) {
                const NodePtr other = simple(valueOf(all[i])), d = simple(sub(r, other));
                const int s = is(d, 0) ? 1 : sign(d);
                const bool larger = std::strcmp(f, "max") == 0;
                r = s ? ((s > 0) == larger ? r : other) : callBuiltin(f, {r, other});
            }
            return rooted(r, positive);
        };
        out.names.push_back(v);
        out.low.push_back(choose(lows, "max"));
        out.high.push_back(choose(highs, "min"));
        g = rest;
    }
    for (const NodePtr& c : g) { const double v = at(c); if (!(v < 0) && !(isNumber(c) && c->value < 0)) { if (v >= 0) throw ExpressionError("This region is empty"); } }
    return true;
}

// Limits for a region given by conditions. Around an axis or a point, polar or spherical coordinates have simpler ones
bool Vectors::boxOf(Nodes conditions, int dimensions, Box& out) {
    for (NodePtr& c : conditions) c = simple(c);
    for (const NodePtr& c : conditions) {
        const auto v = namesIn(c);
        if (dimensions == 2 && v.count("z")) throw ExpressionError("This region has z, so it needs a triple integral");
    }
    const auto round = [&](const NodePtr& c, const char* a, const char* b) { return zero(sub(mul(var(a), slope(c, b)), mul(var(b), slope(c, a)))); };
    // The part of the turn that conditions such as x > 0 leave
    double from = 0, to = 2 * PI;
    Nodes around, flat;
    for (const NodePtr& c : conditions) {
        const NodePtr a = slope(c, "x"), b = slope(c, "y");
        const bool half = isNumber(a) && isNumber(b) && !has(c, "z") && (a->value != 0 || b->value != 0) && zero(renamedIn(c, {"x", "y"}, {num(0), num(0)}));
        (half ? flat : around).push_back(c);
    }
    bool turns = !around.empty() && std::all_of(around.begin(), around.end(), [&](const NodePtr& c) { return round(c, "x", "y"); });
    if (turns) for (const NodePtr& c : flat) {                              // a x + b y < 0
        double middle = std::atan2(-slope(c, "y")->value, -slope(c, "x")->value), a = middle - PI / 2, b = middle + PI / 2;
        if (to - from > 6.2) { from = a; to = b; continue; }
        while (a > to - 1e-9) { a -= 2 * PI; b -= 2 * PI; }
        while (b < from + 1e-9) { a += 2 * PI; b += 2 * PI; }
        from = std::max(from, a); to = std::min(to, b);
        if (!(from < to - 1e-9)) throw ExpressionError("This region is empty");
    }
    const auto exact = [](double a) { return angle(std::fabs(a) < 1e-12 ? 0 : a); };
    const std::string R = "r_q", T = "theta_q", F = "phi_q";
    const std::set<std::string> positive = {R};
    if (turns && dimensions == 3) {                                         // spherical, with z > 0 as the only other plane
        Nodes ball;
        double low = 0, high = PI;
        bool sphere = true;
        for (const NodePtr& c : around) {
            const NodePtr k = slope(c, "z");
            if (isNumber(k) && k->value != 0 && !has(c, "x") && !has(c, "y") && zero(renamedIn(c, {"z"}, {num(0)}))) { if (k->value < 0) high = PI / 2; else low = PI / 2; continue; }
            sphere = sphere && round(c, "y", "z");
            ball.push_back(rooted(simple(renamedIn(c, XYZ, {var(R), num(0), num(0)})), positive));
        }
        if (sphere && !ball.empty() && low < high) {
            Box b;
            if (bounds(ball, {R}, positive, true, b)) {
                out.names = {R, F, T};
                out.low = {b.low[0], exact(low), exact(from)}; out.high = {b.high[0], exact(high), exact(to)};
                out.place = {mul(mul(var(R), sine(F)), cosine(T)), mul(mul(var(R), sine(F)), sine(T)), mul(var(R), cosine(F))};
                out.turn = 1;
                return true;
            }
        }
    }
    if (turns) {
        Nodes c;
        for (const NodePtr& a : around) c.push_back(rooted(simple(renamedIn(a, {"x", "y"}, {var(R), num(0)})), positive));
        for (const bool numbers : {false, true}) {
            for (const auto& order : dimensions == 2 ? std::vector<std::vector<std::string>>{{R}} : std::vector<std::vector<std::string>>{{"z", R}, {R, "z"}}) {
                Box b;
                if (!bounds(c, order, positive, numbers, b)) continue;
                out.names.assign(b.names.rbegin(), b.names.rend());
                out.low.assign(b.low.rbegin(), b.low.rend()); out.high.assign(b.high.rbegin(), b.high.rend());
                out.names.push_back(T); out.low.push_back(exact(from)); out.high.push_back(exact(to));
                out.place = {mul(var(R), cosine(T)), mul(var(R), sine(T))};
                if (dimensions == 3) out.place.push_back(var("z"));
                return true;
            }
        }
    }
    std::vector<std::string> order(XYZ.begin(), XYZ.begin() + dimensions);
    std::reverse(order.begin(), order.end());
    const std::vector<std::string> start = order;
    std::sort(order.begin(), order.end());
    std::vector<std::vector<std::string>> orders{start};
    do if (order != start) orders.push_back(order); while (std::next_permutation(order.begin(), order.end()));
    for (const bool numbers : {false, true}) for (const auto& o : orders) {
        Box b;
        if (!bounds(conditions, o, {}, numbers, b)) continue;
        out.names.assign(b.names.rbegin(), b.names.rend());
        out.low.assign(b.low.rbegin(), b.low.rend()); out.high.assign(b.high.rbegin(), b.high.rend());
        out.place.clear();
        for (int i = 0; i < dimensions; i++) out.place.push_back(var(XYZ[i]));
        return true;
    }
    return false;
}

// Integral of f, written with x, y and z, over all the region
NodePtr Vectors::over(const Box& b, const NodePtr& f) const {
    const std::vector<std::string> names(XYZ.begin(), XYZ.begin() + b.place.size());
    NodePtr body = renamedIn(f, names, b.place);
    const auto has_ = [&](const char* n) { return std::find(b.names.begin(), b.names.end(), n) != b.names.end(); };
    if (has_("r_q")) body = mul(body, has_("phi_q") ? mul(power(var("r_q"), 2), sine("phi_q")) : var("r_q"));
    body = rooted(simple(body), {"r_q"});
    for (size_t i = b.names.size(); i-- > 0;) body = has(body, b.names[i]) ? loop(b.names[i], b.low[i], b.high[i], body) : mul(body, simple(sub(b.high[i], b.low[i])));
    return body;
}

// What crosses the edge to the outside. In a plane, the work around it, counterclockwise
NodePtr Vectors::edge(const Box& b, const Nodes& field) const {
    const size_t n = b.names.size();
    const std::vector<std::string> names(XYZ.begin(), XYZ.begin() + n);
    // Sign of the determinant of the change of coordinates
    Values middle;
    for (size_t i = 0; i < n; i++) {
        const auto value = [&](const NodePtr& e) { Values v = known_; v.insert(middle.begin(), middle.end()); for (const std::string& s : namesIn(e)) v.emplace(s, 0.7); try { return compute(e, v, functions_).re; } catch (const ExpressionError&) { return 0.5; } };
        middle[b.names[i]] = 0.45 * value(b.low[i]) + 0.55 * value(b.high[i]);
    }
    Tensor jacobian;
    jacobian.rows = jacobian.cols = (int)n;
    for (const NodePtr& p : b.place) for (const std::string& v : b.names) jacobian.cells.push_back(slope(p, v));
    double turn = 1;
    try { Values v = known_; v.insert(middle.begin(), middle.end()); turn = compute(determinant(jacobian), v, functions_).re < 0 ? -1 : 1; } catch (const ExpressionError&) {}
    NodePtr total = num(0);
    for (size_t k = 0; k < n; k++) {
        std::vector<size_t> others;
        for (size_t i = 0; i < n; i++) if (i != k) others.push_back(i);
        const auto face = [&](const NodePtr& end) {          // the function to integrate, and the limits of the others
            const auto put = [&](const NodePtr& e) { return renamedIn(e, {b.names[k]}, {end}); };
            Nodes places;
            for (const NodePtr& p : b.place) places.push_back(simple(put(p)));
            Nodes f;
            for (const NodePtr& c : field) f.push_back(renamedIn(c, names, places));
            Nodes u, v;
            for (const NodePtr& p : places) { u.push_back(slope(p, b.names[others[0]])); if (n == 3) v.push_back(slope(p, b.names[others[1]])); }
            return rooted(simple(n == 2 ? ::dot(f, u) : ::dot(f, ::cross(u, v))), {"r_q"});
        };
        const auto wrap = [&](NodePtr body, const NodePtr& end) {
            for (size_t i = others.size(); i-- > 0;) {
                const auto put = [&](const NodePtr& e) { return simple(renamedIn(e, {b.names[k]}, {end})); };
                body = loop(b.names[others[i]], put(b.low[others[i]]), put(b.high[others[i]]), body);
            }
            return body;
        };
        const NodePtr high = face(b.high[k]), low = face(b.low[k]);
        bool apart = false;                                  // the limits of the others depend on this one
        for (const size_t i : others) apart = apart || has(b.low[i], b.names[k]) || has(b.high[i], b.names[k]);
        NodePtr part;
        if (!apart) part = wrap(simple(sub(high, low)), b.low[k]);
        else part = sub(wrap(high, b.high[k]), wrap(low, b.low[k]));
        total = k % 2 ? sub(total, part) : add(total, part);
    }
    return turn < 0 ? neg(total) : total;
}

// ------------------------------------------------------------------ Integrals over them

NodePtr Vectors::integral(const Node& n, const Names& names) {
    std::vector<std::string> fields;
    const auto saved = fields_;
    fields_ = &fields;
    struct Restore { std::vector<std::string>*& place; std::vector<std::string>* value; ~Restore() { place = value; } } restore{fields_, saved};
    const Shape_ s = shapeOf(n.args[0], names);
    if (!std::strchr("rsnSAV", n.op)) {                   // f(z) dz, where z = x + jy goes along the curve
        fields_ = saved;
        if (s.names.size() != 1 || s.parts.size() != 2) throw ExpressionError("This integral needs a curve C = (x(t), y(t))");
        if (n.name == "oint" && !closed(s)) throw ExpressionError("This curve is not closed. Use int");
        const std::string letter(1, n.op);
        Names open = names;
        open.erase(letter);
        const NodePtr unit = makeNode(Type::Imaginary, "", {}), t = s.low[0];
        const NodePtr f = renamed(number(n.args[1], open, "This integral needs a function whose value is a number"), {{letter, add(s.parts[0], mul(unit, s.parts[1]))}});
        return loop(s.names[0], t, s.high[0], mul(f, add(slope(s.parts[0], s.names[0]), mul(unit, slope(s.parts[1], s.names[0])))));
    }
    Names inside_ = names;                               // x, y and z are the points of the region
    for (const std::string& c : XYZ) inside_.erase(c);
    Tensor f = go(n.args[1], inside_);
    f = cartesian(f, coordinatesOf(f, fields));
    for (NodePtr& c : f.cells) c = simple(withoutConditions(c));
    fields_ = saved;

    const char letter = n.op;
    const bool vector = !f.scalar(), region = !s.conditions.empty(), around = n.name == "oint" || n.name == "oiint";
    const size_t dimensions = region ? (letter == 'V' || letter == 'S' || n.name == "iiint" || n.name == "oiint" ? 3 : 2) : s.parts.size();
    const auto need = [&](bool good, const char* error) { if (!good) throw ExpressionError(error); };
    if (vector) {
        need(f.cells.size() == 2 || f.cells.size() == 3, "The field needs two or three components");
        if (f.cells.size() == 2 && dimensions == 3) f.cells.push_back(num(0));
        need(f.cells.size() == dimensions || (dimensions == 2 && is(f.cells[2], 0)), "The field has three components, and the region is in the plane");
        f.cells.resize(dimensions);
    }

    // What was decided with the values of the sliders is valid while they do not change that
    static std::map<std::string, std::pair<Assumptions, NodePtr>> all;
    static std::mutex mutex;
    std::string key = n.name + letter + (options_.degrees ? "d" : "");
    for (const Nodes* list : std::initializer_list<const Nodes*>{&f.cells, &s.parts, &s.low, &s.high, &s.conditions}) { key += "#"; for (const NodePtr& c : *list) key += contentOf(c, {}, functions_) + "|"; }
    for (const std::string& v : s.names) key += v + ",";
    const bool whole_ = !region && closed(s);
    key += whole_ ? "closed" : "";
    known();
    {
        std::lock_guard<std::mutex> lock(mutex);
        if (const auto it = all.find(key); it != all.end() && holds(it->second.first, known())) return it->second.second;
    }
    assumed_.clear();

    const auto theorem = [&](const NodePtr& direct, const std::vector<std::pair<std::string, NodePtr>>& ways) -> NodePtr {
        std::string words;
        Nodes args{direct};
        for (const auto& [name, node] : ways) if (node) { words += (words.empty() ? "" : "|") + name; args.push_back(node); }
        return args.size() == 1 ? direct : makeNode(Type::Theorem, words, args);
    };
    const auto turned = [&] { return Nodes{neg(f.cells[1]), f.cells[0]}; };      // so its work is the flux
    const auto curl2 = [&](const Nodes& v) { return simple(sub(slope(v[1], "x"), slope(v[0], "y"))); };
    const auto divergence = [&] { NodePtr d = num(0); for (int i = 0; i < 3; i++) d = add(d, slope(f.cells[i], XYZ[i])); return simple(d); };
    const auto build = [&]() -> NodePtr {
        if (region) {
            Box box;
            if (!boxOf(s.conditions, (int)dimensions, box)) throw ExpressionError("The limits of this region were not found. It must have an end in all directions, or write it as int_a^b int_c^d f dy dx");
            if (letter == 'A' || letter == 'V') { need(!vector, "This integral needs a function whose value is a number"); return over(box, f.cells[0]); }
            need(vector, "This integral needs a vector field, such as (x, y, z)");
            if (letter == 'S') { need(dimensions == 3, "Write oiint for the surface around a region"); return theorem(edge(box, f.cells), {{"Gauss", over(box, divergence())}}); }
            need(letter != 's' && dimensions == 2, "Around a region, write dr or dn");
            const Nodes v = letter == 'n' ? turned() : f.cells;
            return theorem(edge(box, v), {{"Green", over(box, curl2(v))}});
        }
        if (s.names.size() == 1) {                          // a curve
            need(!around || whole_, "This curve is not closed. Use int");
            if (letter == 'A') {
                need(whole_ && dimensions == 2, "The curve must be closed, and in the plane");
                need(!vector, "This integral needs a function whose value is a number");
                note = "The region inside of the curve, with Green's theorem";
                const NodePtr area = inside(s, num(1)), value = inside(s, f.cells[0]);
                return sign(area) < 0 ? neg(value) : value;
            }
            if (letter == 's' && !vector) {
                Nodes d;
                for (const NodePtr& p : s.parts) d.push_back(slope(p, s.names[0]));
                return loop(s.names[0], s.low[0], s.high[0], simple(mul(renamedIn(f.cells[0], {XYZ.begin(), XYZ.begin() + dimensions}, s.parts), simple(length(d)))));
            }
            need(vector, "This integral needs a vector field, such as (-y, x). For a number write ds");
            need(letter == 'r' || letter == 's' || letter == 'n', "A curve needs dr, ds or dn");
            need(letter != 'n' || dimensions == 2, "dn only exists in the plane");
            const Nodes v = letter == 'n' ? turned() : f.cells;
            const NodePtr direct = alongCurve(s, v);
            std::vector<std::pair<std::string, NodePtr>> ways;
            if (const NodePtr p = potential(v)) {
                const std::vector<std::string> axes(XYZ.begin(), XYZ.begin() + dimensions);
                const auto end = [&](const Nodes& t) { Nodes q; for (const NodePtr& c : s.parts) q.push_back(simple(renamedIn(c, s.names, t))); return renamedIn(p, axes, q); };
                ways.push_back({"Gradient", simple(sub(end(s.high), end(s.low)))});
            } else if (whole_ && dimensions == 2) {
                const NodePtr c = curl2(v);
                if (sizeOf(c) < sizeOf(v[0]) + sizeOf(v[1])) ways.push_back({"Green", inside(s, c)});
            }
            return theorem(direct, ways);
        }
        need(dimensions == 3, "This surface is flat. Use a region, such as D = {x^2 + y^2 < 4}");
        need(!around || whole_, "This surface is not closed. Use iint");
        // The outside of a closed surface depends on the order of its parameters
        bool turn = false;
        if (whole_ && (around || letter == 'V')) turn = sign(inside(s, num(1))) < 0;
        const auto out = [&](const NodePtr& e) { return turn ? neg(e) : e; };
        if (letter == 'V') {
            need(whole_, "The surface must be closed");
            need(!vector, "This integral needs a function whose value is a number");
            note = "The region inside of the surface, with Gauss's theorem";
            return out(inside(s, f.cells[0]));
        }
        need(letter == 'S' || letter == 'A', "A surface needs dS or dA");
        if (!vector) {
            Nodes u, v;
            for (const NodePtr& p : s.parts) { u.push_back(slope(p, s.names[0])); v.push_back(slope(p, s.names[1])); }
            const Nodes c = ::cross(u, v);
            return loop(s.names[0], s.low[0], s.high[0], loop(s.names[1], s.low[1], s.high[1], simple(mul(renamedIn(f.cells[0], XYZ, s.parts), simple(length(c))))));
        }
        const NodePtr direct = throughSurface(s, f.cells), d = divergence();
        std::vector<std::pair<std::string, NodePtr>> ways;
        if (whole_) ways.push_back({"Gauss", out(inside(s, d))});
        else if (is(d, 0)) {
            // The flux of a curl is the work around the edge
            Nodes A;
            if (n.args[1]->type == Type::Operation && n.args[1]->name == "curl") {
                std::vector<std::string> own;
                fields_ = &own;
                try { Tensor a = go(n.args[1]->args[0], inside_); a = cartesian(a, coordinatesOf(a, own)); if (a.cells.size() == 3) for (const NodePtr& c : a.cells) A.push_back(simple(withoutConditions(c))); } catch (const ExpressionError&) {}
                fields_ = saved;
            }
            if (A.empty()) A = vectorPotential(f.cells);
            if (!A.empty()) {
                NodePtr sum = num(0);
                for (int side = 0; side < 4; side++) {
                    const int moving = side / 2, fixed = 1 - moving;
                    Shape_ c;
                    c.names = {s.names[moving]}; c.low = {s.low[moving]}; c.high = {s.high[moving]};
                    for (const NodePtr& p : s.parts) c.parts.push_back(simple(renamedIn(p, {s.names[fixed]}, {side % 2 ? s.high[fixed] : s.low[fixed]})));
                    const NodePtr part = alongCurve(c, A);
                    sum = (moving == 0) == (side % 2 == 0) ? add(sum, part) : sub(sum, part);
                }
                ways.push_back({"Stokes", sum});
            }
        }
        return theorem(out(direct), ways);
    };
    const NodePtr r = build();
    std::lock_guard<std::mutex> lock(mutex);
    if (all.size() > 200) all.clear();
    all[key] = {assumed_, r};
    return r;
}
