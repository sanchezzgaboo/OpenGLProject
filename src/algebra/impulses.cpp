// The delta of Dirac: where it is, how it is taken out of a formula, and its integrals. See impulses.h
#include "algebra/impulses.h"

#include <algorithm>
#include <cmath>
#include <set>

// In symbolic.cpp
Ex exponentialsOf(Ex e, const std::function<bool(Ex)>& which);
void partsOf(Ex e, Ex& real, Ex& imaginary);

bool hasImpulses(Ex e, const std::string& x) {
    if (e->isCall("dirac")) return has(e, x);
    return std::any_of(e->args.begin(), e->args.end(), [&](Ex a) { return hasImpulses(a, x); });
}

static bool search(const NodePtr& node, const Functions& functions, const std::function<bool(const NodePtr&)>& which) {
    std::set<std::string> seen;
    std::function<bool(const NodePtr&)> look = [&](const NodePtr& n) {
        if (which(n)) return true;
        if ((n->type == Node::Type::UserCall || n->type == Node::Type::Reference) && seen.insert(n->name).second)
            if (const auto f = functions.find(n->name); f != functions.end() && f->second.body && look(f->second.body)) return true;
        return std::any_of(n->args.begin(), n->args.end(), look);
    };
    return look(node);
}

bool mentionsImpulses(const NodePtr& node, const Functions& functions) {
    return search(node, functions, [](const NodePtr& n) { return n->type == Node::Type::Call && n->name == "dirac"; });
}

bool canHaveImpulses(const NodePtr& node, const Functions& functions) {
    const auto endless = [](const NodePtr& n) { return (n->type == Node::Type::Number && std::isinf(n->value)) || (n->type == Node::Type::Negate && n->args[0]->type == Node::Type::Number && std::isinf(n->args[0]->value)); };
    bool derivative = false, jumps = false;
    return search(node, functions, [&](const NodePtr& n) {
        derivative = derivative || n->type == Node::Type::Derivative;
        jumps = jumps || (n->type == Node::Type::Call && (n->name == "step" || n->name == "rect" || n->name == "sign" || n->name == "abs"));
        return (n->type == Node::Type::Call && n->name == "dirac") || (derivative && jumps) || (n->type == Node::Type::Loop && n->op == 'S' && endless(n->args[0]) && endless(n->args[1]));
    });
}

Impulses impulsesOf(Ex e, const std::string& x) {
    if (!hasImpulses(e, x)) return {{}, e};
    const Ex zero = num(0), one = num(1);
    if (e->isCall("dirac")) return {{{e->args[0], one, {}}}, zero};
    Impulses out;
    switch (e->form) {
    case Form::Sum: {
        std::vector<Ex> rest;
        for (Ex t : e->args) { Impulses p = impulsesOf(t, x); out.list.insert(out.list.end(), p.list.begin(), p.list.end()); rest.push_back(p.rest); }
        out.rest = add(rest);
        return out;
    }
    case Form::Product:
        // (A + a)(B + b), with A and B the ones with deltas: A (B + b) + a B. So none is counted twice
        out.rest = one;
        for (Ex f : e->args) {
            Impulses p = impulsesOf(f, x);
            for (Impulse& i : out.list) i.weight = times(i.weight, f);
            for (Impulse& i : p.list) { i.weight = times(out.rest, i.weight); out.list.push_back(i); }
            out.rest = times(out.rest, p.rest);
        }
        return out;
    case Form::Power: throw ExpressionError("A power of a delta has no value");
    case Form::Choose: {
        const Impulses a = impulsesOf(e->args[1], x), b = impulsesOf(e->args[2], x);
        if (hasImpulses(e->args[0], x)) break;
        for (Impulse i : a.list) { i.weight = choose(e->args[0], i.weight, zero); out.list.push_back(i); }
        for (Impulse i : b.list) { i.weight = choose(e->args[0], zero, i.weight); out.list.push_back(i); }
        out.rest = choose(e->args[0], a.rest, b.rest);
        return out;
    }
    case Form::Call:
        // |F| of a spectrum: where a delta is, the rest does not count
        if (e->args.size() == 1 && (e->name == "abs" || e->name == "re" || e->name == "im" || e->name == "conj")) {
            out = impulsesOf(e->args[0], x);
            for (Impulse& i : out.list) i.weight = call(e->name, {i.weight});
            out.rest = call(e->name, {out.rest});
            return out;
        }
        break;
    case Form::Loop:
        if (e->op == '+' && !hasImpulses(e->args[0], x) && !hasImpulses(e->args[1], x)) {
            const Impulses p = impulsesOf(e->args[2], x);
            for (Impulse i : p.list) { i.sums.insert(i.sums.begin(), loopOf('+', e->name, e->args[0], e->args[1], symbol(e->name))); out.list.push_back(i); }
            out.rest = p.rest->is(0) ? zero : loopOf('+', e->name, e->args[0], e->args[1], p.rest);
            return out;
        }
        break;
    default: break;
    }
    throw ExpressionError("A delta can only be added, or multiplied by a function");
}

static bool fixed(Ex e, const Values& values) {
    std::set<std::string> names;
    collectVariables(toNode(e), names);
    return std::all_of(names.begin(), names.end(), [&](const std::string& n) { return values.count(n) > 0; });
}
static bool endless(Ex e) { return e == infinity() || e == negative(infinity()); }

struct Zero { Ex place, slope; };
// Where u = 0. delta(u) is the sum of delta(x - place)/|slope|
static std::vector<Zero> zerosOf(Ex u, const std::string& x, const Values& values) {
    const Ex X = symbol(x), first = expand(differentiate(u, x));
    if (u->unit) throw ExpressionError("The inside of a delta must be real");
    if (!has(first, x)) return {{expand(negative(over(substitute(u, X, num(0)), first))), first}};
    const Ex second = expand(differentiate(first, x));
    if (!has(second, x)) {
        const Ex a = over(second, num(2)), b = substitute(first, X, num(0)), c = substitute(u, X, num(0));
        const Ex d = expand(minus(times(b, b), mul({num(4), a, c})));
        if (d->is(0)) throw ExpressionError("This delta has no value, because its inside does not change of sign");
        if (fixed(d, values)) {
            const int sign = signOf(d);
            if (sign < 0) return {};
            const Ex r = root(d);
            if (sign > 0) return {{over(minus(negative(b), r), times(num(2), a)), negative(r)}, {over(plus(negative(b), r), times(num(2), a)), r}};
        }
    }
    throw ExpressionError("The zeros inside of this delta are not known. It works with lines and parabolas, such as delta(2t - 1)");
}

static Ex absolute(Ex e, const Values& values) {
    std::vector<Ex> out;
    for (Ex f : e->form == Form::Product ? e->args : std::vector<Ex>{e}) {
        const int s = fixed(f, values) ? signOf(f) : 0;
        out.push_back(s > 0 ? f : s < 0 ? negative(f) : call("abs", {f}));
    }
    return mul(out);
}

static Ex weightAt(Ex weight, const std::string& x, Ex place) {
    Ex r = nullptr;
    try { r = substitute(weight, symbol(x), place); } catch (const AlgebraError&) {}
    if (!r || r->form == Form::Undefined) throw ExpressionError("The function has no value where the delta is");
    std::function<bool(Ex)> twice = [&](Ex e) { return (e->isCall("dirac") && e->args[0]->is(0)) || std::any_of(e->args.begin(), e->args.end(), twice); };
    if (twice(r)) throw ExpressionError("Two deltas at the same place cannot be multiplied");
    return r;
}

// 2 pi f - 6 pi as f - 3, and the number that was taken out
static Ex shorter(Ex u, Ex& scale, const Values& values) {
    scale = num(1);
    std::set<std::string> names;
    collectVariables(toNode(u), names);
    std::string free;
    for (const std::string& n : names) if (!values.count(n)) { if (!free.empty()) return u; free = n; }
    if (free.empty()) return u;
    const Ex slope = expand(differentiate(u, free));
    if (has(slope, free) || slope->unit || slope->is(0)) return u;
    scale = absolute(slope, values);
    return expand(over(u, slope));
}

Sifted sift(Ex body, const std::string& x, Ex first, Ex last, const Values& values) {
    Sifted out;
    const Ex X = symbol(x), zero = num(0), one = num(1);
    if (first && (first == infinity() || last == negative(infinity()) ||
                  (!endless(first) && !endless(last) && fixed(minus(last, first), values) && signOf(minus(last, first)) < 0))) {
        out = sift(body, x, last, first, values);
        if (out.found) { out.value = negative(out.value); out.rest = negative(out.rest); }
        return out;
    }
    const auto contains = [&](Ex e) { return has(e, x); };
    std::vector<Ex> value;
    out.rest = body;
    if (hasImpulses(body, x)) {
        const Impulses p = impulsesOf(body, x);
        out.found = true;
        out.rest = p.rest;
        for (const Impulse& i : p.list) for (const Zero& z : zerosOf(i.inside, x, values)) {
            Ex v = over(weightAt(i.weight, x, z.place), absolute(z.slope, values));
            if (!first) v = times(v, call("step", {minus(X, z.place)}));
            else for (const bool low : {true, false}) {
                if (endless(low ? first : last)) continue;
                const Ex d = expand(low ? minus(z.place, first) : minus(last, z.place));
                if (d->is(0)) { if (!low) v = zero; continue; }
                const int sign = fixed(d, values) ? signOf(d) : 0;
                if (sign < 0) v = zero;
                if (sign == 0) v = times(v, i.sums.empty() ? call("step", {d}) : choose(low ? compare('L', first, z.place) : compare('<', z.place, last), one, zero));
            }
            for (size_t k = i.sums.size(); k-- > 0;) {
                const Ex s = i.sums[k];
                if (v->is(0)) break;
                if (!s->args[0]->isNumber() || !s->args[1]->isNumber() || s->args[1]->number.value() - s->args[0]->number.value() > 40) { v = loopOf('+', s->name, s->args[0], s->args[1], v); continue; }
                std::vector<Ex> t;
                for (Rational n = s->args[0]->number; !(s->args[1]->number < n); n = n + Rational(1)) t.push_back(substitute(v, symbol(s->name), num(n)));
                v = add(t);
            }
            value.push_back(v);
        }
    }
    if (first == negative(infinity()) && last == infinity() && !out.rest->is(0)) {
        // c e^(j b x), alone or with a step or a sign
        try {
            const Ex open = expand(exponentialsOf(out.rest, contains));
            std::vector<Ex> rest;
            bool some = false;
            for (Ex t : open->form == Form::Sum ? open->args : std::vector<Ex>{open}) {
                std::vector<Ex> constant;
                Ex exponent = zero, jump = nullptr;
                bool good = true;
                for (Ex f : t->form == Form::Product ? t->args : std::vector<Ex>{t}) {
                    if (!has(f, x)) constant.push_back(f);
                    else if (f->form == Form::Power && f->args[0] == constantE()) exponent = plus(exponent, f->args[1]);
                    else if (!jump && (f->isCall("step") || f->isCall("sign"))) jump = f;
                    else good = false;
                }
                exponent = expand(exponent);
                Ex real, b = zero;
                const Ex slope = expand(differentiate(exponent, x));
                good = good && !has(slope, x);
                if (good) { partsOf(slope, real, b); good = real->is(0) && !b->is(0) && !fixed(b, {}); }
                Ex a = nullptr, place = nullptr;
                if (good && jump) {
                    a = expand(differentiate(jump->args[0], x));
                    good = !has(a, x) && fixed(a, values) && signOf(a) != 0;
                    if (good) place = expand(negative(over(substitute(jump->args[0], X, zero), a)));
                }
                if (!good) { rest.push_back(t); continue; }
                some = true;
                const Ex outside = times(mul(constant), exponential(substitute(exponent, X, zero)));
                Ex scale;
                const Ex inside = shorter(b, scale, values);
                if (!jump || jump->isCall("step")) value.push_back(mul({num(jump ? 1 : 2), constantPi(), power(scale, num(-1)), outside, call("dirac", {inside})}));
                if (jump) {                            // the integral of sign(x - p) e^(j b x) is 2j e^(j b p)/b
                    const Ex r = mul({unitJ(), num((jump->isCall("sign") ? 2 : 1) * signOf(a)), outside, exponential(expand(mul({unitJ(), b, place}))), power(b, num(-1))});
                    value.push_back(r);
                }
            }
            if (some) { out.found = true; out.rest = add(rest); }
        } catch (const AlgebraError&) {}
    }
    if (out.found) {
        std::set<std::string> names;
        out.value = add(value);
        collectVariables(toNode(out.value), names);
        for (const std::string& n : names) if (n != x) out.value = sampled(out.value, n);
    }
    return out;
}

Ex sampled(Ex e, const std::string& x) {
    if (!hasImpulses(e, x)) return e;
    if (e->form == Form::Sum) { std::vector<Ex> t; for (Ex a : e->args) t.push_back(sampled(a, x)); return add(t); }
    if (e->form != Form::Product) return e;
    Ex delta = nullptr;
    std::vector<Ex> others;
    for (Ex f : e->args) { if (!delta && f->isCall("dirac") && has(f, x)) delta = f; else others.push_back(f); }
    const Ex weight = mul(others);
    if (!delta || !has(weight, x) || hasImpulses(weight, x)) return e;
    try {
        const Ex slope = expand(differentiate(delta->args[0], x));
        if (has(slope, x)) return e;
        const Ex v = substitute(weight, symbol(x), expand(negative(over(substitute(delta->args[0], symbol(x), num(0)), slope))));
        return v->form == Form::Undefined ? e : times(v, delta);
    } catch (const AlgebraError&) { return e; }
}

std::vector<DeltaArrow> arrowsOf(const NodePtr& f, const std::string& x, const Functions& functions, const Values& values) {
    Algebra algebra;
    algebra.values = values;
    std::vector<DeltaArrow> out;
    try {
        const Impulses p = impulsesOf(fromNode(f, functions, nullptr), x);
        for (const Impulse& i : p.list) for (const Zero& z : zerosOf(i.inside, x, values)) {
            DeltaArrow a{toNode(z.place), toNode(over(weightAt(i.weight, x, z.place), absolute(z.slope, values))), {}};
            for (Ex s : i.sums) a.sums.push_back(toNode(s));
            out.push_back(a);
        }
    } catch (const AlgebraError&) { throw ExpressionError("The place of this delta was not found"); }
    return out;
}

NodePtr withoutImpulses(const NodePtr& n, const Functions& functions) {
    if (n->type == Node::Type::Call && n->name == "dirac") return makeNode(Node::Type::Number, "", {});
    if (n->type == Node::Type::UserCall && mentionsImpulses(n, functions)) {
        const auto f = functions.find(n->name);
        std::map<std::string, NodePtr> names;
        if (f != functions.end() && f->second.body && f->second.params.size() == n->args.size()) {
            for (size_t i = 0; i < n->args.size(); i++) names[f->second.params[i]] = n->args[i];
            return withoutImpulses(renamed(f->second.body, names), functions);
        }
    }
    if (n->args.empty()) return n;
    auto copy = std::make_shared<Node>(*n);
    for (NodePtr& a : copy->args) a = withoutImpulses(a, functions);
    return copy;
}
