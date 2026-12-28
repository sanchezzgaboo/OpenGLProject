// Sums of waves and exponentials as geometric series. See series.h
#include "algebra/series.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <optional>

namespace {

const double PI = 3.14159265358979323846, E = 2.71828182845904523536;
const std::set<std::string> COORDINATES = {"x", "y", "z"};
const size_t MOST = 40;                              // terms of each sum

NodePtr number(double v) { return makeNode(Node::Type::Number, "", {}, 0, v); }
NodePtr variable(const std::string& name) { return makeNode(Node::Type::Variable, name, {}); }
NodePtr call(const std::string& name, std::vector<NodePtr> args) { return makeNode(Node::Type::UserCall, "0" + name, std::move(args)); }
bool is(const NodePtr& n, double v) { return n->type == Node::Type::Number && n->value == v; }
NodePtr choose(const NodePtr& c, const NodePtr& a, const NodePtr& b) { return makeNode(Node::Type::Choose, "", {c, a, b}); }

NodePtr operation(char op, const NodePtr& a, const NodePtr& b) {
    if (a->type == Node::Type::Number && b->type == Node::Type::Number)
        return number(op == '+' ? a->value + b->value : op == '-' ? a->value - b->value : op == '*' ? a->value * b->value : a->value / b->value);
    if (op == '+') { if (is(a, 0)) return b; if (is(b, 0)) return a; }
    if (op == '-') { if (is(b, 0)) return a; if (is(a, 0)) return makeNode(Node::Type::Negate, "", {b}); }
    if (op == '*') { if (is(a, 0) || is(b, 0)) return number(0); if (is(a, 1)) return b; if (is(b, 1)) return a; }
    if (op == '/') { if (is(a, 0)) return a; if (is(b, 1)) return a; }
    return makeNode(Node::Type::Binary, "", {a, b}, op);
}
NodePtr plus(const NodePtr& a, const NodePtr& b) { return operation('+', a, b); }
NodePtr minus(const NodePtr& a, const NodePtr& b) { return operation('-', a, b); }
NodePtr times(const NodePtr& a, const NodePtr& b) { return operation('*', a, b); }
NodePtr over(const NodePtr& a, const NodePtr& b) { return operation('/', a, b); }

bool uses(const NodePtr& n, const std::string& name) { std::set<std::string> v; collectVariables(n, v); return v.count(name) > 0; }

struct Line { NodePtr start = number(0), slope = number(0); };                 // start + slope k
struct Limit { Line line; bool strict; };                                     // line > 0 or line >= 0
struct Term { NodePtr size = number(1); Line exponent; std::optional<Line> phase; std::vector<Limit> limits; };
using Terms = std::vector<Term>;
struct Unknown {};                                                            // it is not a geometric series

class Series {
public:
    Series(const Values& constants, const Functions& functions) : constants_(constants), functions_(functions) {}
    bool found = false;

    NodePtr of(const NodePtr& n, int depth = 0) {
        if (n->type == Node::Type::UserCall && depth < 20 && hasSum(n, 0)) if (const NodePtr body = opened(n)) return of(body, depth + 1);
        const bool sum = n->type == Node::Type::Loop && n->op == '+' && n->args.size() == 3;
        if (sum) if (const NodePtr r = formula(*n)) { found = true; return r; }
        if (n->args.empty()) return n;
        std::shared_ptr<Node> copy;
        for (size_t i = 0; i < n->args.size(); i++) {
            const NodePtr a = of(n->args[i], depth);
            if (a == n->args[i]) continue;
            if (!copy) copy = std::make_shared<Node>(*n);
            copy->args[i] = a;
        }
        return copy ? copy : n;
    }

private:
    const Values& constants_;
    const Functions& functions_;

    NodePtr opened(const NodePtr& n) const {
        const auto f = functions_.find(n->name);
        if (f == functions_.end() || !f->second.body || f->second.params.size() != n->args.size()) return nullptr;
        std::map<std::string, NodePtr> names;
        for (size_t i = 0; i < n->args.size(); i++) names[f->second.params[i]] = n->args[i];
        return renamed(f->second.body, names);
    }
    bool hasSum(const NodePtr& n, int depth) const {
        if (n->type == Node::Type::Loop) return n->op == '+';
        if (n->type == Node::Type::UserCall && depth < 20) if (const auto f = functions_.find(n->name); f != functions_.end() && f->second.body && hasSum(f->second.body, depth + 1)) return true;
        return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return hasSum(a, depth); });
    }

    Line line(const NodePtr& n, const std::string& k) const {
        if (!uses(n, k)) return {n, number(0)};
        switch (n->type) {
        case Node::Type::Variable: return {number(0), number(1)};
        case Node::Type::Negate: { const Line a = line(n->args[0], k); return {minus(number(0), a.start), minus(number(0), a.slope)}; }
        case Node::Type::UserCall: if (const NodePtr body = opened(n)) return line(body, k); throw Unknown{};
        case Node::Type::Binary: {
            if (n->op == '^') throw Unknown{};
            const Line a = line(n->args[0], k), b = line(n->args[1], k);
            if (n->op == '+') return {plus(a.start, b.start), plus(a.slope, b.slope)};
            if (n->op == '-') return {minus(a.start, b.start), minus(a.slope, b.slope)};
            if (n->op == '*' && is(a.slope, 0)) return {times(a.start, b.start), times(a.start, b.slope)};
            if (n->op == '*' && is(b.slope, 0)) return {times(a.start, b.start), times(a.slope, b.start)};
            if (n->op == '/' && is(b.slope, 0)) return {over(a.start, b.start), over(a.slope, b.start)};
            throw Unknown{};
        }
        default: throw Unknown{};
        }
    }

    static Line joined(const Line& a, const Line& b, bool subtract = false) {
        return subtract ? Line{minus(a.start, b.start), minus(a.slope, b.slope)} : Line{plus(a.start, b.start), plus(a.slope, b.slope)};
    }
    static Terms product(const Terms& a, const Terms& b) {
        Terms out;
        for (const Term& p : a) for (const Term& q : b) {
            Term t{times(p.size, q.size), joined(p.exponent, q.exponent), p.phase ? p.phase : q.phase, p.limits};
            t.limits.insert(t.limits.end(), q.limits.begin(), q.limits.end());
            if (p.phase && q.phase) {                // cos(a) cos(b) = (cos(a + b) + cos(a - b))/2
                t.size = times(number(0.5), t.size);
                t.phase = joined(*p.phase, *q.phase); out.push_back(t);
                t.phase = joined(*p.phase, *q.phase, true);
            }
            out.push_back(t);
            if (out.size() > MOST) throw Unknown{};
        }
        return out;
    }
    static Terms scaled(Terms t, const NodePtr& size) { for (Term& a : t) a.size = times(size, a.size); return t; }
    static Terms sum(Terms a, const Terms& b) { a.insert(a.end(), b.begin(), b.end()); if (a.size() > MOST) throw Unknown{}; return a; }

    // When the condition is true, and when it is not. Each list has the limits of a part
    using Parts = std::vector<std::vector<Limit>>;
    void condition(const NodePtr& c, const std::string& k, Parts& yes, Parts& no) const {
        if (c->type != Node::Type::Compare || c->op == '=') throw Unknown{};
        if (c->op == '&') {
            Parts y[2], n[2];
            for (const int i : {0, 1}) condition(c->args[i], k, y[i], n[i]);
            const auto both = [](const Parts& a, const Parts& b) { Parts out; for (const auto& p : a) for (const auto& q : b) { out.push_back(p); out.back().insert(out.back().end(), q.begin(), q.end()); } return out; };
            yes = both(y[0], y[1]);
            no = n[0];
            for (const auto& p : both(y[0], n[1])) no.push_back(p);
            return;
        }
        const bool less = c->op == '<' || c->op == 'L', strict = c->op == '<' || c->op == '>';
        const Line u = line(less ? minus(c->args[1], c->args[0]) : minus(c->args[0], c->args[1]), k), v{minus(number(0), u.start), minus(number(0), u.slope)};
        yes = {{{u, strict}}};
        no = {{{v, !strict}}};
    }

    Terms terms(const NodePtr& n, const std::string& k) const {
        if (n->type == Node::Type::Number && std::isnan(n->value)) throw Unknown{};
        if (!uses(n, k)) { Term t; t.size = n; return {t}; }
        switch (n->type) {
        case Node::Type::Negate: return scaled(terms(n->args[0], k), number(-1));
        case Node::Type::UserCall: if (const NodePtr body = opened(n)) return terms(body, k); throw Unknown{};
        case Node::Type::Call: {
            const std::string& f = n->name;
            if (n->args.size() != 1) throw Unknown{};
            if (f == "exp") { Term t; t.exponent = line(n->args[0], k); return {t}; }
            if (f == "cos" || f == "sin") { Term t; t.phase = line(n->args[0], k); if (f == "sin") t.phase->start = minus(t.phase->start, number(PI / 2)); return {t}; }
            if (f == "sinh" || f == "cosh") {
                Term a, b;
                a.exponent = line(n->args[0], k); b.exponent = joined({}, a.exponent, true);
                a.size = number(0.5); b.size = number(f == "cosh" ? 0.5 : -0.5);
                return {a, b};
            }
            if (f == "step") {
                Term t;
                const Line u = line(n->args[0], k);
                std::set<std::string> names;
                collectVariables(u.start, names);
                if (std::any_of(names.begin(), names.end(), [](const std::string& s) { return COORDINATES.count(s) > 0; })) { t.limits = {{u, true}}; return {t}; }
                Term s;                              // step(0) = 1/2
                t.size = s.size = number(0.5);
                t.limits = {{u, true}}; s.limits = {{u, false}};
                return {t, s};
            }
            throw Unknown{};
        }
        case Node::Type::Binary: {
            const NodePtr &a = n->args[0], &b = n->args[1];
            if (n->op == '+') return sum(terms(a, k), terms(b, k));
            if (n->op == '-') return sum(terms(a, k), scaled(terms(b, k), number(-1)));
            if (n->op == '*') return product(terms(a, k), terms(b, k));
            if (n->op == '/') { if (uses(b, k)) throw Unknown{}; return scaled(terms(a, k), over(number(1), b)); }
            if (!uses(a, k)) {                       // a^(line)
                std::set<std::string> names;
                collectVariables(a, names, &functions_);
                double base = 0;
                if (names.empty()) try { const Value v = compute(a, {}, functions_); if (v.im == 0) base = v.re; } catch (const ExpressionError&) {}
                if (base == 0 || !std::isfinite(base)) throw Unknown{};
                const Line u = line(b, k);
                Term t;
                const NodePtr rate = number(std::log(std::fabs(base)));
                if (base != E) t.exponent = {times(rate, u.start), times(rate, u.slope)}; else t.exponent = u;
                if (base < 0) { if (!is(u.start, 0) || !is(u.slope, 1)) throw Unknown{}; t.phase = {number(0), number(PI)}; }     // (-2)^k
                return {t};
            }
            if (b->type == Node::Type::Number && (b->value == 2 || b->value == 3)) { const Terms t = terms(a, k), s = product(t, t); return b->value == 2 ? s : product(s, t); }
            throw Unknown{};
        }
        case Node::Type::Choose: {
            const NodePtr& c = n->args[0];
            const Terms a = terms(n->args[1], k), b = terms(n->args[2], k);
            if (!uses(c, k)) {
                Terms out;
                for (const Term& t : a) { out.push_back(t); out.back().size = choose(c, t.size, number(0)); }
                for (const Term& t : b) if (!is(t.size, 0)) { out.push_back(t); out.back().size = choose(c, number(0), t.size); }
                return out;
            }
            Parts yes, no;
            condition(c, k, yes, no);
            Terms out;
            const auto put = [&](const Terms& from, const Parts& parts) {
                for (const Term& t : from) if (!is(t.size, 0)) for (const auto& p : parts) { out.push_back(t); out.back().limits.insert(out.back().limits.end(), p.begin(), p.end()); }
            };
            put(a, yes); put(b, no);
            if (out.size() > MOST) throw Unknown{};
            return out;
        }
        default: throw Unknown{};
        }
    }

    NodePtr whole(const NodePtr& n) const {
        if (n->type == Node::Type::Number) return number(std::floor(n->value + 0.5));
        if (n->type == Node::Type::Call && (n->name == "floor" || n->name == "ceil")) return n;
        return callBuiltin("floor", plus(n, number(0.5)));
    }

    NodePtr formula(const Node& n) const {
        for (int i = 0; i < 2; i++) if (n.args[i]->type == Node::Type::Number ? !std::isfinite(n.args[i]->value) : uses(n.args[i], "infty")) return nullptr;
        try {
            const Terms all = terms(n.args[2], n.name);
            // Only a few terms are better one by one
            try {
                const Value a = compute(n.args[0], constants_, functions_), b = compute(n.args[1], constants_, functions_);
                if (!std::isnan(b.re - a.re) && !(b.re - a.re >= 2 * (double)std::max<size_t>(all.size(), 5)) || std::isinf(b.re) || std::isinf(a.re)) return nullptr;
            } catch (const ExpressionError&) {}      // they depend on x
            const NodePtr first = whole(n.args[0]), last = whole(n.args[1]);
            NodePtr total = number(0);
            for (const Term& t : all) {
                if (is(t.size, 0)) continue;
                NodePtr from = first, to = last;
                for (const Limit& l : t.limits) {
                    from = call(l.strict ? "A" : "B", {from, l.line.start, l.line.slope});
                    to = call(l.strict ? "C" : "D", {to, first, l.line.start, l.line.slope});
                }
                const NodePtr count = plus(minus(to, from), number(1));
                const Line phase = t.phase.value_or(Line{});
                NodePtr value;
                if (is(t.exponent.slope, 0) && is(phase.slope, 0)) {
                    value = callBuiltin("max", {count, number(0)});
                    if (!is(t.exponent.start, 0)) value = times(callBuiltin("exp", t.exponent.start), value);
                    if (t.phase) value = times(callBuiltin("cos", phase.start), value);
                } else value = call("G", {plus(t.exponent.start, times(t.exponent.slope, from)), t.exponent.slope, plus(phase.start, times(phase.slope, from)), phase.slope, count});
                total = plus(total, times(t.size, value));
            }
            return total;
        } catch (const Unknown&) { return nullptr; }
    }
};

const Functions& library() {
    static const Functions known = [] {
        // S and K: sinh(x) e^(-|x|) and cosh(x) e^(-|x|), without losing digits near 0 and without numbers that are too large
        static const char* const texts[] = {
            "S(x) = {|x| < 0.5: x (1 + x^2/6 (1 + x^2/20 (1 + x^2/42 (1 + x^2/72 (1 + x^2/110 (1 + x^2/156)))))) exp(-|x|), sign(x) (1 - exp(-2|x|))/2}",
            "K(x) = (1 + exp(-2|x|))/2",
            "R(x, y, c, d, q, n) = {c^2 + d^2 = 0: n cos(q), ((x cos(q) - y sin(q)) c + (x sin(q) + y cos(q)) d)/(c^2 + d^2)}",
            "W(p, u, q, v, n) = exp(max(p, p + 2 (n - 1) u)) R(S(n u) cos(n v), K(n u) sin(n v), S(u) cos(v), K(u) sin(v), q + (n - 1) v, n)",
            "G(p, a, q, b, n) = {n < 1: 0, W(p, a/2, q, b/2 - pi floor(b/(2pi) + 0.5), n)}",
            // First and last k where u + v k > 0, or >= 0. f is the first one of the sum
            "A(k, u, v) = {v > 0: max(k, floor(-u/v) + 1), k}",
            "B(k, u, v) = {v > 0: max(k, ceil(-u/v)), k}",
            "C(k, f, u, v) = {v < 0: min(k, ceil(-u/v) - 1), v > 0: k, u > 0: k, f - 1}",
            "D(k, f, u, v) = {v < 0: min(k, floor(-u/v)), v > 0: k, u >= 0: k, f - 1}",
        };
        const std::set<std::string> names = {"S", "K", "R", "W", "G", "A", "B", "C", "D"};
        Functions out;
        for (const char* text : texts) {
            const Statement s = parseStatement(text, names);
            out["0" + s.defines] = {s.params, rewrite(s.lhs, [&](const NodePtr&) -> NodePtr { return nullptr; })};
        }
        const std::function<NodePtr(const NodePtr&)> own = [&](const NodePtr& n) -> NodePtr {
            if (n->type != Node::Type::UserCall) return nullptr;
            auto copy = std::make_shared<Node>(*n);
            copy->name = "0" + n->name;
            for (NodePtr& a : copy->args) a = rewrite(a, own);
            return copy;
        };
        for (auto& [name, f] : out) f.body = rewrite(f.body, own);
        return out;
    }();
    return known;
}

} // namespace

void addSeries(Functions& functions) { for (const auto& [name, f] : library()) functions[name] = f; }

NodePtr withoutSeries(const NodePtr& node, const Values& constants, const Functions& functions) {
    Series s(constants, functions);
    const NodePtr r = s.of(node);
    return s.found ? r : node;
}

NodePtr withConstants(const NodePtr& node, const std::string& prefix, const Functions& functions, Values& constants) {
    std::map<std::string, std::string> known;        // the same value is the same constant
    const auto fixed = [&](const NodePtr& n) {
        std::set<std::string> v;
        collectVariables(n, v, &functions);
        return std::all_of(v.begin(), v.end(), [&](const std::string& s) { return !COORDINATES.count(s) && constants.count(s) > 0; });
    };
    const std::function<bool(const NodePtr&)> open = [&](const NodePtr& n) {      // it depends on something around it
        return n->type == Node::Type::Loop || n->type == Node::Type::Transform || std::any_of(n->args.begin(), n->args.end(), open);
    };
    const std::function<NodePtr(const NodePtr&)> change = [&](const NodePtr& n) -> NodePtr {
        if (n->type == Node::Type::Variable || n->type == Node::Type::Compare || open(n)) return nullptr;
        if (n->type == Node::Type::Number && (n->value == std::floor(n->value) || std::isnan(n->value))) return n;
        if (n->type == Node::Type::Binary && n->op == '^' && !fixed(n)) return makeNode(n->type, "", {rewrite(n->args[0], change), n->args[0]->type == Node::Type::Number ? rewrite(n->args[1], change) : n->args[1]}, '^');
        if (!fixed(n)) return nullptr;
        try {
            const Value v = compute(n, constants, functions);
            if (v.im != 0 || !std::isfinite(v.re) || std::fabs(v.re) > 1e37) return nullptr;
            const std::string content = contentOf(n, {}, functions);
            auto [it, isNew] = known.try_emplace(content, prefix + std::to_string(known.size()));
            if (isNew) constants[it->second] = v.re;
            return variable(it->second);
        } catch (const ExpressionError&) { return nullptr; }
    };
    return rewrite(node, change);
}
