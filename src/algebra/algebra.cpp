#include "algebra/algebra.h"
#include "algebra/facts.h"
#include "algebra/transforms.h"
#include "algebra/impulses.h"
#include "base/background.h"
#include "algebra/limit.h"
#include "algebra/sums.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <limits>
#include <numeric>

namespace {

int64_t multiply(int64_t a, int64_t b) {
    const int64_t MOST = std::numeric_limits<int64_t>::max();
    if (a == std::numeric_limits<int64_t>::min() || b == std::numeric_limits<int64_t>::min() || (a && std::abs(b) > MOST / std::abs(a))) throw AlgebraError("large number");
    return a * b;
}
int64_t addition(int64_t a, int64_t b) {
    if ((b > 0 && a > std::numeric_limits<int64_t>::max() - b) || (b < 0 && a <= std::numeric_limits<int64_t>::min() + 1 - b)) throw AlgebraError("large number");
    return a + b;
}

thread_local Algebra* current = nullptr;
thread_local bool impulsive = false;                   // see differentiateJumps

uint64_t mix(uint64_t h, uint64_t v) { return (h ^ v) * 0x9E3779B97F4A7C15ull ^ (h >> 29); }

const Rational ONE = 1, HALF(1, 2);
const double EULER_GAMMA = 0.57721566490153286061;

} // namespace

Rational::Rational(int64_t a, int64_t b) {
    if (b == 0) throw AlgebraError("division by 0");
    const int64_t g = std::max<int64_t>(std::gcd(a, b), 1);
    n = b < 0 ? -(a / g) : a / g; d = b < 0 ? -(b / g) : b / g;
}
Rational operator*(Rational a, Rational b) {
    const Rational p(a.n, b.d), q(b.n, a.d);
    Rational r; r.n = multiply(p.n, q.n); r.d = multiply(p.d, q.d);
    return r;
}
Rational operator/(Rational a, Rational b) { return a * Rational(b.d, b.n); }
Rational operator+(Rational a, Rational b) {
    const int64_t g = std::gcd(a.d, b.d);
    return Rational(addition(multiply(a.n, b.d / g), multiply(b.n, a.d / g)), multiply(a.d / g, b.d));
}
Rational operator-(Rational a, Rational b) { return a + -b; }

// ------------------------------------------------------------------ Storage

std::shared_ptr<FactTools> prepareFacts();             // in facts.cpp
Algebra::Algebra() : previous_(current) { current = this; facts = prepareFacts(); }
Algebra* currentAlgebra() { return current; }
Algebra::~Algebra() { current = previous_; }

Ex Algebra::intern(Term t) {
    uint64_t h = mix((uint64_t)t.form, (uint64_t)t.op);
    h = mix(mix(h, (uint64_t)t.number.n), (uint64_t)t.number.d);
    h = mix(h, std::hash<std::string>()(t.name));
    for (Ex a : t.args) h = mix(h, a->id);
    const auto [first, last] = known_.equal_range(h);
    for (auto it = first; it != last; ++it) {
        const Term& o = *it->second;
        if (o.form == t.form && o.op == t.op && o.number == t.number && o.name == t.name && o.args == t.args) return &o;
    }
    if (terms_.size() > 400000) throw AlgebraError("too long");
    Background::spend(4);
    t.id = (unsigned)terms_.size();
    t.unit = t.form == Form::Unit || std::any_of(t.args.begin(), t.args.end(), [](Ex a) { return a->unit; });
    terms_.push_back(std::move(t));
    known_.emplace(h, &terms_.back());
    return &terms_.back();
}

static Ex make(Form form, std::vector<Ex> args, const std::string& name = "", char op = 0) {
    Term t;
    t.form = form; t.args = std::move(args); t.name = name; t.op = op;
    return current->intern(std::move(t));
}
Ex num(Rational v) { Term t; t.number = v; return current->intern(std::move(t)); }
Ex symbol(const std::string& name) { return make(Form::Symbol, {}, name); }
Ex namedConstant(const std::string& name) { return make(Form::Constant, {}, name); }
Ex constantPi() { return make(Form::Constant, {}, "pi"); }
Ex constantE() { return make(Form::Constant, {}, "e"); }
Ex infinity() { return make(Form::Constant, {}, "infty"); }
bool isEndless(Ex e) { return e == infinity() || e == negative(infinity()); }
Ex unitJ() { return make(Form::Unit, {}); }
Ex undefined() { return make(Form::Undefined, {}); }
Ex loopOf(char op, const std::string& name, Ex first, Ex last, Ex body) {
    if (op == '+' && body->form == Form::Product) {    // constants go out
        std::vector<Ex> outside, inside;
        for (Ex f : body->args) (has(f, name) ? inside : outside).push_back(f);
        if (!outside.empty() && !inside.empty()) { outside.push_back(loopOf(op, name, first, last, mul(inside))); return mul(outside); }
    }
    return make(Form::Loop, {first, last, body}, name, op);
}
Ex compare(char op, Ex a, Ex b) { return make(Form::Compare, {a, b}, "", op); }
// 1 when the facts say that it is true, 0 when they say that it is false, and -1 when it depends
static int provenTruth(Ex c) {
    if (c->form != Form::Compare || !hasFacts()) return -1;
    if (c->op == '&') { const int a = provenTruth(c->args[0]), b = provenTruth(c->args[1]); return a == 0 || b == 0 ? 0 : a == 1 && b == 1 ? 1 : -1; }
    if (!std::strchr("<>LG", c->op)) return -1;
    const Ex d = c->op == '<' || c->op == 'L' ? minus(c->args[1], c->args[0]) : minus(c->args[0], c->args[1]);      // it must be positive
    const bool strict = c->op == '<' || c->op == '>';
    const int s = provenSign(d);
    if (s) return s > 0;
    if (!strict && neverNegative(d)) return 1;
    return strict && neverNegative(negative(d)) ? 0 : -1;
}
Ex choose(Ex condition, Ex yes, Ex no) {
    if (yes == no) return yes;
    if (current->facts) if (const int t = provenTruth(condition); t >= 0) return t ? yes : no;
    return make(Form::Choose, {condition, yes, no});
}

// ------------------------------------------------------------------ Order

static Ex denominator(Ex sum, bool roots = false);
static bool hasIntegral(const NodePtr& n);

// Any order works to simplify, but this one does not change from one time to the next
static int order(Ex a, Ex b) {
    if (a == b) return 0;
    if (a->form != b->form) return a->form < b->form ? -1 : 1;
    if (a->name != b->name) return a->name < b->name ? -1 : 1;
    if (a->number != b->number) return a->number < b->number ? -1 : 1;
    if (a->op != b->op) return a->op < b->op ? -1 : 1;
    if (a->args.size() != b->args.size()) return a->args.size() < b->args.size() ? -1 : 1;
    for (size_t i = 0; i < a->args.size(); i++) if (const int o = order(a->args[i], b->args[i])) return o;
    return 0;
}
static bool before(Ex a, Ex b) { return order(a, b) < 0; }

// The part of { } with a condition: x {0 < x < 5}
static bool restricted(Ex e) { return e->form == Form::Choose && (e->args[2]->form == Form::Undefined || restricted(e->args[2])); }

// Number in front of a product, and the rest
Rational coefficient(Ex e, Ex* rest) {
    if (e->isNumber()) { if (rest) *rest = num(1); return e->number; }
    if (e->form == Form::Product && e->args[0]->isNumber()) {
        if (rest) *rest = e->args.size() == 2 ? e->args[1] : make(Form::Product, {e->args.begin() + 1, e->args.end()});
        return e->args[0]->number;
    }
    if (rest) *rest = e;
    return 1;
}

// Highest power of a letter, to write polynomials as in a book
static double degree(Ex e) {
    if (e->form == Form::Symbol) return e->name == "x" || e->name == "t" || e->name == "y" || e->name == "z" ? 1 : 0.01;
    if (e->form == Form::Power && e->args[1]->isNumber()) return degree(e->args[0]) * e->args[1]->number.value();
    if (e->form == Form::Product) { double d = 0; for (Ex a : e->args) d += degree(a); return d; }
    if (e->form == Form::Sum) { double d = -1e9; for (Ex a : e->args) d = std::max(d, degree(a)); return d; }
    return 0;
}
// Term that gives its sign to a sum. It is the same one after changing all the signs
static Rational leading(Ex sum) {
    double best = -1e18;
    unsigned id = 0;
    Rational sign = 1;
    for (Ex t : sum->args) {
        Ex rest;
        const Rational c = coefficient(t, &rest);
        const double d = degree(rest);
        if (d > best || (d == best && rest->id < id)) { best = d; id = rest->id; sign = c; }
    }
    return sign;
}

Ex add(std::vector<Ex> terms) {
    std::vector<std::pair<Ex, Rational>> parts;
    Rational number = 0;
    for (size_t i = 0; i < terms.size(); i++) {
        const Ex t = terms[i];
        if (t->form == Form::Undefined) return t;
        if (t->form == Form::Sum) { const std::vector<Ex> inner = t->args; terms.insert(terms.end(), inner.begin(), inner.end()); continue; }
        if (restricted(t)) {                           // the condition is for all of the sum
            std::vector<Ex> yes, no;
            for (size_t k = 0; k < terms.size(); k++) {
                if (k < i && terms[k]->form == Form::Sum) continue;        // already flat
                const bool same = terms[k]->form == Form::Choose && terms[k]->args[0] == t->args[0];
                yes.push_back(same ? terms[k]->args[1] : terms[k]); no.push_back(same ? terms[k]->args[2] : terms[k]);
            }
            return choose(t->args[0], add(yes), add(no));
        }
        Ex rest;
        const Rational c = coefficient(t, &rest);
        if (rest->is(1)) number = number + c; else parts.push_back({rest, c});
    }
    std::sort(parts.begin(), parts.end(), [](const auto& a, const auto& b) { return a.first->id < b.first->id; });
    std::vector<Ex> out;
    for (size_t i = 0; i < parts.size();) {
        Rational c = 0;
        const Ex rest = parts[i].first;
        for (; i < parts.size() && parts[i].first == rest; i++) c = c + parts[i].second;
        if (c == 0) continue;
        if (c == ONE) { out.push_back(rest); continue; }
        std::vector<Ex> f{num(c)};
        if (rest->form == Form::Product) f.insert(f.end(), rest->args.begin(), rest->args.end()); else f.push_back(rest);
        out.push_back(make(Form::Product, std::move(f)));
    }
    std::sort(out.begin(), out.end(), before);
    if (number != 0 || out.empty()) out.insert(out.begin(), num(number));
    return out.size() == 1 ? out[0] : make(Form::Sum, std::move(out));
}

// Common number of all the terms, with the sign of the first one
static Rational content(Ex sum) {
    int64_t top = 0, bottom = 1;
    for (Ex t : sum->args) { const Rational c = coefficient(t); top = std::gcd(top, c.n); bottom = multiply(bottom / std::gcd(bottom, c.d), c.d); }
    const Rational c(top, bottom);
    return leading(sum).n < 0 ? -c : c;
}

Ex mul(std::vector<Ex> factors) {
    std::vector<std::pair<Ex, Ex>> parts;              // base and exponent
    Rational number = 1;
    for (size_t i = 0; i < factors.size(); i++) {
        const Ex f = factors[i];
        if (f->form == Form::Undefined) return f;
        if (f->form == Form::Product) { const std::vector<Ex> inner = f->args; factors.insert(factors.end(), inner.begin(), inner.end()); continue; }
        if (f->isNumber()) { number = number * f->number; continue; }
        if (restricted(f)) {
            std::vector<Ex> yes, no;
            for (size_t k = 0; k < factors.size(); k++) {
                if (k < i && factors[k]->form == Form::Product) continue;
                const bool same = factors[k]->form == Form::Choose && factors[k]->args[0] == f->args[0];
                yes.push_back(same ? factors[k]->args[1] : factors[k]); no.push_back(same ? factors[k]->args[2] : factors[k]);
            }
            return choose(f->args[0], mul(yes), mul(no));
        }
        if (f->form == Form::Power) parts.push_back({f->args[0], f->args[1]}); else parts.push_back({f, num(1)});
    }
    if (number == 0) return num(0);
    std::sort(parts.begin(), parts.end(), [](const auto& a, const auto& b) { return a.first->id < b.first->id; });
    std::vector<Ex> out;
    bool again = false;
    for (size_t i = 0; i < parts.size();) {
        const Ex base = parts[i].first;
        std::vector<Ex> exponents;
        for (; i < parts.size() && parts[i].first == base; i++) exponents.push_back(parts[i].second);
        const Ex p = exponents.size() == 1 && base->form != Form::Unit && !base->isNumber() ? (exponents[0]->is(1) ? base : make(Form::Power, {base, exponents[0]})) : power(base, add(exponents));
        if (p->isNumber()) number = number * p->number;
        else { again = again || p->form == Form::Product || p->form == Form::Sum; out.push_back(p); }
    }
    if (again && std::any_of(out.begin(), out.end(), [](Ex e) { return e->form == Form::Product; })) { out.push_back(num(number)); return mul(out); }
    // u sign(u) = |u|
    for (size_t i = 0; i < out.size(); i++) {
        if (!out[i]->isCall("sign") || out[i]->unit) continue;
        const Ex u = out[i]->args[0];
        for (size_t k = 0; k < out.size(); k++) {
            const bool raised = out[k]->form == Form::Power && out[k]->args[0] == u && out[k]->args[1]->isNumber() && out[k]->args[1]->number.integer() && out[k]->args[1]->number.n > 0;
            if (out[k] != u && !raised) continue;
            out[k] = raised ? power(u, num(out[k]->args[1]->number - ONE)) : num(1);
            out[i] = call("abs", {u}); out.push_back(num(number));
            return mul(out);
        }
    }
    // |u| sign(u) = u, and sign(u)^2 = 1
    for (size_t i = 0; i < out.size(); i++) {
        if (!out[i]->isCall("sign")) continue;
        for (size_t k = 0; k < out.size(); k++)
            if (out[k]->isCall("abs") && out[k]->args == out[i]->args) { out[k] = out[i]->args[0]; out[i] = num(number); return mul(out); }
    }
    if (number == 0) return num(0);
    std::sort(out.begin(), out.end(), before);
    if (out.empty()) return num(number);
    // 2 (x + 1) is 2x + 2, so equal sums are always found
    if (out.size() == 1 && out[0]->form == Form::Sum && number != ONE) {
        std::vector<Ex> terms;
        for (Ex t : out[0]->args) terms.push_back(mul({num(number), t}));
        return add(terms);
    }
    if (out.size() > 1) {                              // x (2x + 2) = 2x (x + 1)
        bool changed = false;
        for (Ex& f : out) {
            if (f->form != Form::Sum) continue;
            const Rational c = content(f);
            if (c == ONE) continue;
            std::vector<Ex> terms;
            for (Ex t : f->args) terms.push_back(mul({num(ONE / c), t}));
            f = add(terms); number = number * c; changed = true;
        }
        if (changed) { out.push_back(num(number)); return mul(out); }
    }
    if (number != ONE) out.insert(out.begin(), num(number));
    return out.size() == 1 ? out[0] : make(Form::Product, std::move(out));
}

static bool positive(Ex e) {
    if (current->facts && !e->isNumber() && provenSign(e) > 0) return true;
    switch (e->form) {
    case Form::Number: return e->number.n > 0;
    case Form::Constant: return true;
    case Form::Power: {
        const Ex p = e->args[1];
        return (positive(e->args[0]) && !p->unit);
    }
    case Form::Sum: case Form::Product: return std::all_of(e->args.begin(), e->args.end(), positive);
    case Form::Call: return (e->name == "cosh" || e->name == "abs") && !e->unit;
    default: return false;
    }
}

// n^(p/q) as a number and roots of primes, so sqrt(12) is 2 sqrt(3)
static Rational wholePower(Rational base, int64_t exponent) {
    if (std::abs(exponent) > 200) throw AlgebraError("large power");
    Rational r = 1;
    for (int64_t i = 0; i < std::abs(exponent); i++) r = r * base;
    return exponent < 0 ? ONE / r : r;
}
static Ex exactPower(Rational base, Rational exponent);
static Ex numberPower(Rational base, Rational exponent) {
    try { return exactPower(base, exponent); } catch (const AlgebraError&) {}
    return make(Form::Power, {num(base), num(exponent)});                 // too many digits: it stays as it was written
}
static Ex exactPower(Rational base, Rational exponent) {
    if (exponent.integer()) return num(wholePower(base, exponent.n));
    auto keep = [](Ex b, Rational p) { return make(Form::Power, {b, num(p)}); };
    if (base.n < 0) {
        if (exponent.d == 2) return mul({power(unitJ(), num(exponent.n)), numberPower(-base, exponent)});
        return keep(num(base), exponent);
    }
    std::vector<Ex> out;
    Rational outside = 1;
    auto factor = [&](int64_t value, int sign) {
        auto one = [&](int64_t prime, int64_t count) {
            const Rational p = Rational(count * sign) * exponent;
            const int64_t whole = (int64_t)std::floor(p.value());
            outside = outside * wholePower(prime, whole);
            if (const Rational rest = p - Rational(whole); rest != 0) out.push_back(keep(num(prime), rest));
        };
        for (int64_t prime = 2; prime * prime <= value && prime < 2000; prime++) {
            int64_t count = 0;
            while (value % prime == 0) { value /= prime; count++; }
            if (count) one(prime, count);
        }
        if (value > 1) one(value, 1);
    };
    factor(base.n, 1);
    factor(base.d, -1);
    if (out.empty()) return num(outside);
    std::sort(out.begin(), out.end(), before);
    if (outside != ONE) out.insert(out.begin(), num(outside));
    return out.size() == 1 ? out[0] : make(Form::Product, std::move(out));
}

// Common denominator of the terms of a sum, without numbers. Null when there is none
static Ex denominator(Ex sum, bool roots) {
    std::vector<std::pair<Ex, Rational>> most;
    for (Ex t : sum->args) for (Ex f : t->form == Form::Product ? t->args : std::vector<Ex>{t}) {
        if (f->form != Form::Power || !f->args[1]->isNumber() || (!roots && !f->args[1]->number.integer()) || f->args[1]->number.n > 0 || f->args[0]->isNumber()) continue;
        const auto it = std::find_if(most.begin(), most.end(), [&](const auto& m) { return m.first == f->args[0]; });
        if (it == most.end()) most.push_back({f->args[0], -f->args[1]->number}); else if (it->second < -f->args[1]->number) it->second = -f->args[1]->number;
    }
    if (most.empty()) return nullptr;
    std::vector<Ex> d;
    for (const auto& [b, n] : most) d.push_back(power(b, num(n)));
    return mul(d);
}

Ex power(Ex b, Ex p) {
    if (p->is(0)) return num(1);
    if (p->is(1) || b->form == Form::Undefined) return b;
    if (b->is(1)) return b;
    if (b->is(0)) {
        if (p->isNumber() && p->number.n > 0) return b;
        if (p->isNumber()) throw AlgebraError("division by 0");
        return make(Form::Power, {b, p});
    }
    if (restricted(b)) return choose(b->args[0], power(b->args[1], p), power(b->args[2], p));
    if (b->isNumber() && p->isNumber()) return numberPower(b->number, p->number);
    const bool integer = p->isNumber() && p->number.integer();
    const bool entire = integer || (current->facts && !p->isNumber() && isWhole(p));     // also a letter that is a whole number
    if (entire && !integer && b->is(-1)) {             // (-1)^(2n + 1) = -1, and of (-1)^(n + 2) only (-1)^n stays
        std::vector<Ex> rest;
        int turns = 0;
        const Ex q = expand(p);
        for (Ex t : q->form == Form::Sum ? q->args : std::vector<Ex>{q}) {
            const int s = parityOf(t);
            Ex inside;
            const Rational c = coefficient(t, &inside);
            if (s >= 0) turns += s; else rest.push_back(c.integer() && c.n % 2 && isWhole(inside) ? inside : t);
        }
        if (rest.size() > 1) if (const int s = parityOf(add(rest)); s >= 0) { turns += s; rest.clear(); }      // n^2 + n is even
        if (rest.empty()) return num(turns % 2 ? -1 : 1);
        const Ex r = make(Form::Power, {b, add(rest)});
        return turns % 2 ? negative(r) : r;
    }
    if (b->form == Form::Unit && integer) {
        const int k = (int)((p->number.n % 4 + 4) % 4);
        return k == 0 ? num(1) : k == 1 ? b : k == 2 ? num(-1) : make(Form::Product, {num(-1), b});
    }
    if (b->form == Form::Constant && b->name == "e") {
        // e^(2 ln x + 1) = x^2 e
        std::vector<Ex> out, rest;
        for (Ex t : p->form == Form::Sum ? p->args : std::vector<Ex>{p}) {
            Ex inside;
            const Rational c = coefficient(t, &inside);
            if (inside->isCall("ln")) out.push_back(power(inside->args[0], num(c))); else rest.push_back(t);
        }
        if (!out.empty()) { out.push_back(power(b, add(rest))); return mul(out); }
        // e^(j pi n) = (-1)^n
        if (current->facts && p->unit) {
            std::vector<Ex> turns, others;
            const Ex q = expand(p);
            for (Ex t : q->form == Form::Sum ? q->args : std::vector<Ex>{q}) { const Ex k = over(t, mul({constantPi(), unitJ()})); (!k->isNumber() && isWhole(k) ? turns : others).push_back(!k->isNumber() && isWhole(k) ? k : t); }
            if (!turns.empty()) return times(power(num(-1), add(turns)), exponential(add(others)));
        }
        // e^(j k pi / 2)
        Ex angle;
        const Rational k = coefficient(p, &angle);
        if (angle == mul({constantPi(), unitJ()}) && (k * Rational(2)).integer()) return power(unitJ(), num(k * Rational(2)));
    }
    if (b->form == Form::Power) {
        const Ex inner = b->args[1];
        if (entire || (positive(b->args[0]) && !inner->unit)) return power(b->args[0], mul({inner, p}));
        // sqrt(x^2) = |x|
        if (inner->isNumber() && inner->number.integer() && inner->number.n % 2 == 0 && p->isNumber() && !b->unit)
            return power(call("abs", {b->args[0]}), mul({inner, p}));
    }
    if (b->form == Form::Product) {
        std::vector<Ex> out, rest;
        for (Ex f : b->args) (entire || positive(f) || (f->form == Form::Power && !f->unit && f->args[1]->isNumber() && f->args[1]->number.n % 2 == 0 && f->args[1]->number.integer()) ? out : rest).push_back(f);
        if (!integer && !rest.empty() && rest[0]->isNumber() && rest[0]->number.n < 0 && rest[0]->number != Rational(-1)) { out.push_back(num(-rest[0]->number)); rest[0] = num(-1); }
        if (!out.empty()) {
            for (Ex& f : out) f = power(f, p);
            if (!rest.empty()) { const Ex inside = mul(rest); out.push_back(inside->isNumber() ? power(inside, p) : make(Form::Power, {inside, p})); }
            return mul(out);
        }
    }
    // The common number of a sum goes out: (2x + 2)^-1 = (x + 1)^-1 / 2
    if (b->form == Form::Sum && p->isNumber()) {
        Rational common = content(b);
        if (!integer && common.n < 0) common = -common;
        if (common != ONE) return mul({numberPower(common, p->number), power(mul({num(ONE / common), b}), p)});
    }
    // 1/(x + sqrt(x^2 + 1)) = sqrt(x^2 + 1) - x
    if (b->form == Form::Sum && b->args.size() == 2 && p->is(-1)) {
        auto isRoot = [](Ex t) { for (Ex f : t->form == Form::Product ? t->args : std::vector<Ex>{t}) if (f->form == Form::Power && f->args[1]->isNumber() && f->args[1]->number.d == 2) return true; return false; };
        if (isRoot(b->args[0]) || isRoot(b->args[1])) {
            const Ex q = expand(minus(power(b->args[0], num(2)), power(b->args[1], num(2))));
            if (q->isNumber() && !q->is(0)) return expand(times(num(ONE / q->number), minus(b->args[0], b->args[1])));
        }
    }
    // 1/(x^2/a^2 + 1) = a^2/(x^2 + a^2)
    if (b->form == Form::Sum && integer && p->number.n < 0) if (const Ex d = denominator(b)) {
        std::vector<Ex> terms;
        for (Ex t : b->args) terms.push_back(mul({t, d}));
        const Ex top = add(terms);
        if (!(top->form == Form::Sum && denominator(top))) return mul({power(d, num(-p->number)), power(top, p)});
    }
    if (integer && b->isCall("sign") && !b->unit) return p->number.n % 2 ? b : num(1);
    if (integer && b->isCall("abs") && !b->unit && p->number.n % 2 == 0) return power(b->args[0], p);
    if (integer && b->isCall("cbrt") && p->number.n % 3 == 0) return power(b->args[0], num(p->number / Rational(3)));
    return make(Form::Power, {b, p});
}

// sin, cos and tan of a multiple of pi / 12, or null
static Ex exactAngle(const std::string& f, Rational turns) {      // the angle is turns * pi
    const Rational twelfths = turns * Rational(12);
    if (!twelfths.integer()) return nullptr;
    int64_t k = (twelfths.n % 24 + 24) % 24;
    if (f == "cos") k = (k + 6) % 24;
    if (f == "tan") {
        if (k % 12 == 6) return nullptr;
        const Ex s = exactAngle("sin", turns), c = exactAngle("cos", turns);
        return s && c ? expand(over(s, c)) : nullptr;
    }
    const int sign = k >= 12 ? -1 : 1;
    k %= 12;
    if (k > 6) k = 12 - k;
    const Ex value = k == 0 ? num(0) : k == 2 ? num(HALF) : k == 3 ? over(root(num(2)), num(2)) : k == 4 ? over(root(num(3)), num(2)) : k == 6 ? num(1) : nullptr;
    return value ? mul({num(sign), value}) : nullptr;
}

// True when -e is nicer to write
static bool startsNegative(Ex e) {
    if (e->form == Form::Sum) return leading(e).n < 0;
    return coefficient(e).n < 0;
}

Ex call(std::string f, std::vector<Ex> args) {
    static const std::map<std::string, std::string> names = {{"arcsin", "asin"}, {"arccos", "acos"}, {"arctan", "atan"}, {"arcsinh", "asinh"}, {"arccosh", "acosh"}, {"arctanh", "atanh"}, {"real", "re"}, {"imag", "im"}};
    if (const auto it = names.find(f); it != names.end()) f = it->second;
    for (Ex a : args) if (a->form == Form::Undefined) return a;
    const Ex a = args[0];
    if (args.size() == 1 && restricted(a)) return choose(a->args[0], call(f, {a->args[1]}), call(f, {a->args[2]}));
    if (f == "sqrt") return root(a);
    if (f == "exp") return exponential(a);
    if (f == "sec") return power(call("cos", {a}), num(-1));
    if (f == "csc") return power(call("sin", {a}), num(-1));
    if (f == "cot") return over(call("cos", {a}), call("sin", {a}));
    if (f == "log") return over(ln(a), args.size() == 2 ? ln(args[1]) : ln(num(10)));
    if (args.size() == 2 && f == "mod") {
        if (args[1]->is(1) && isWhole(a)) return num(0);
        if (args[1]->is(2) && parityOf(a) >= 0) return num(parityOf(a));
        if (a->isNumber() && args[1]->isNumber() && args[1]->number.n) return minus(a, times(args[1], call("floor", {num(a->number / args[1]->number)})));
        return make(Form::Call, args, f);
    }
    if (args.size() == 2 && (f == "min" || f == "max")) {
        if (args[0] == args[1]) return a;
        if (a->isNumber() && args[1]->isNumber()) return (a->number < args[1]->number) == (f == "min") ? a : args[1];
        if (const int s = provenSign(minus(a, args[1]))) return (s < 0) == (f == "min") ? a : args[1];
        return make(Form::Call, args, f);
    }
    if (args.size() == 2 && a->isNumber() && a->number.integer()) {
        const int64_t n = a->number.n;
        const Ex x = args[1];
        if (f.compare(0, 6, "bessel") == 0) {
            if (n < 0) { const Ex r = call(f, {num(-n), x}); return n % 2 && (f[6] == 'J' || f[6] == 'Y') ? negative(r) : r; }
            if (x->is(0) && (f[6] == 'J' || f[6] == 'I')) return num(n == 0);
            if (startsNegative(x) && (f[6] == 'J' || f[6] == 'I')) { const Ex r = call(f, {a, negative(x)}); return n % 2 ? negative(r) : r; }
        } else if (n >= 0 && n <= 20 && (f == "legendre" || f == "hermite" || f == "laguerre" || f == "chebyshev")) {
            Ex p = num(1), q = f == "hermite" ? times(num(2), x) : f == "laguerre" ? minus(num(1), x) : x;
            if (n == 0) return p;
            for (int64_t k = 1; k < n; k++) {
                const Ex r = f == "legendre" ? over(minus(mul({num(2 * k + 1), x, q}), times(num(k), p)), num(k + 1))
                           : f == "laguerre" ? over(minus(times(minus(num(2 * k + 1), x), q), times(num(k), p)), num(k + 1))
                           : minus(mul({num(2), x, q}), f == "hermite" ? times(num(2 * k), p) : p);
                p = q; q = expand(r);
            }
            return q;
        }
    }
    if (args.size() == 2 && a->is(0) && (f == "ellipF" || f == "ellipE")) return a;
    if (f == "zeta") { const Ex r = exactZeta(a, args.size() == 2 ? args[1] : nullptr); if (r) return r; if (args.size() == 2 && args[1]->is(1)) args.pop_back(); return make(Form::Call, args, f); }
    if (f == "lambertw") {                             // W(z) e^W(z) = z
        const Ex z = args.back();
        if (args.size() == 2 && a->is(0)) return call(f, {z});
        if (args.size() == 1 && z->is(0)) return z;
        if (z == constantE()) return num(1);
        if (z == negative(exponential(num(-1)))) return num(-1);
        for (Ex t : z->form == Form::Product ? z->args : std::vector<Ex>{}) {      // x e^x and x ln(x)
            const Ex rest = over(z, t);
            const Ex w = t->form == Form::Power && t->args[0] == constantE() ? t->args[1] : t->isCall("ln") ? t : nullptr;
            const bool same = w && (t->isCall("ln") ? rest == t->args[0] : rest == w);
            if (same && args.size() == 1 && signOf(plus(w, num(1))) > 0) return w;
            if (same && args.size() == 2 && signOf(plus(w, num(1))) < 0) return w;
        }
        return make(Form::Call, args, f);
    }
    if (f == "harmonic") { const Ex r = exactHarmonic(a); return r ? r : make(Form::Call, args, f); }
    if (f == "binom") {
        const Ex k = args[1], rest = expand(minus(a, k));
        if (k->is(0) || rest->is(0)) return num(1);
        if (k->is(1) || rest->is(1)) return a;
        if (k->isNumber() && k->number.integer() && k->number.n < 0) return num(0);
        if (k->isNumber() && k->number.integer() && k->number.n <= 12 && !a->isNumber()) {       // a polynomial
            if (k->number.n > 4) return make(Form::Call, args, f);
            std::vector<Ex> t;
            Rational c = 1;
            for (int64_t i = 0; i < k->number.n; i++) { t.push_back(minus(a, num(i))); c = c / Rational(i + 1); }
            return times(num(c), mul(t));
        }
        if (a->isNumber() && k->isNumber() && k->number.integer() && k->number.n <= 60) {
            if (a->number.integer() && a->number.n >= 0 && a->number.n < k->number.n) return num(0);
            Rational r = 1;
            const int64_t n = a->number.integer() && a->number.n >= 0 ? std::min(k->number.n, a->number.n - k->number.n) : k->number.n;
            for (int64_t i = 0; i < n; i++) r = r * (a->number - Rational(i)) / Rational(i + 1);
            return num(r);
        }
        return make(Form::Call, args, f);
    }
    if (f == "polylog") { const Ex r = exactPolylog(a, args[1]); return r ? r : make(Form::Call, args, f); }
    if (args.size() == 2) return make(Form::Call, args, f);
    if (f == "dirac" || f == "kronecker") {
        if (!a->unit && a->isNumber() && (!a->is(0) || f == "kronecker")) return num(a->is(0));
        if (!a->unit && startsNegative(a)) return call(f, {negative(a)});
        std::set<std::string> names;
        if (!a->unit && !a->isNumber()) { collectVariables(toNode(a), names); if (names.empty() && signOf(a)) return num(0); }
        return make(Form::Call, args, f);
    }
    if (f == "sinc") return a->is(0) ? num(1) : over(call("sin", {times(constantPi(), a)}), times(constantPi(), a));
    if (current->facts && !a->unit && !a->isNumber() && a->form != Form::Constant) {
        if (f == "sin" || f == "cos" || f == "tan") {  // sin(x + pi n) = (-1)^n sin(x)
            std::vector<Ex> turns, others;
            const Ex q = expand(a);
            for (Ex t : q->form == Form::Sum ? q->args : std::vector<Ex>{q}) { const Ex k = over(t, constantPi()); const bool turn = !k->isNumber() && isWhole(k); (turn ? turns : others).push_back(turn ? k : t); }
            if (!turns.empty()) { const Ex r = call(f, {add(others)}); return f == "tan" ? r : times(power(num(-1), add(turns)), r); }
        }
        if ((f == "floor" || f == "ceil" || f == "round") && isWhole(a)) return a;
        if (f == "abs" && a->form == Form::Power && a->args[0]->is(-1) && isWhole(a->args[1])) return num(1);
        if (f == "abs" && neverNegative(a)) return a;
        if (f == "abs" || f == "sign") if (const int s = provenSign(a)) return f == "sign" ? num(s) : s > 0 ? a : negative(a);
    }
    if (a->is(0) && f == "ellipK") return over(constantPi(), num(2));
    if (a->is(0) && f == "ellipE") return over(constantPi(), num(2));
    if (!a->unit) {
        if (f == "re" || f == "conj") return a;
        if (f == "im") return num(0);
    } else if (f == "re" || f == "im" || f == "conj") {
        if (a->form == Form::Unit) return f == "re" ? num(0) : f == "im" ? num(1) : negative(a);
        if (a->form == Form::Sum) { std::vector<Ex> t; for (Ex x : a->args) t.push_back(call(f, {x})); return add(t); }
        Ex rest;
        if (const Rational c = coefficient(a, &rest); c != ONE) return mul({num(c), call(f, {rest})});
        return make(Form::Call, args, f);
    }
    const bool odd = f == "sin" || f == "tan" || f == "sinh" || f == "tanh" || f == "asin" || f == "atan" || f == "asinh" || f == "atanh" || f == "erf" || f == "sign" || f == "cbrt" || f == "Si" || f == "erfi";
    const bool even = f == "cos" || f == "cosh" || f == "abs";
    if ((odd || even) && startsNegative(a)) { const Ex r = call(f, {negative(a)}); return odd ? negative(r) : r; }
    if (a->is(0)) {
        if (odd) return a;
        if (f == "cos" || f == "cosh") return num(1);
        if (f == "ln") throw AlgebraError("logarithm of 0");
    }
    if (f == "sin" || f == "cos" || f == "tan") {
        Ex rest;
        const Rational c = coefficient(a, &rest);
        if (rest == constantPi()) if (const Ex v = exactAngle(f, c)) return v;
        if (a->form == Form::Sum) {                    // sin(x + pi / 2) = cos(x)
            for (Ex t : a->args) {
                const Rational k = coefficient(t, &rest) * Rational(2);
                if (rest != constantPi() || !k.integer()) continue;
                const int q = (int)((k.n % 4 + 4) % 4);
                const Ex u = minus(a, t);
                if (f == "tan") return q % 2 ? negative(over(call("cos", {u}), call("sin", {u}))) : call(f, {u});
                const Ex other = call((f == "sin") == (q % 2 == 0) ? "sin" : "cos", {u});
                const bool changes = f == "sin" ? q >= 2 : q == 1 || q == 2;
                return changes ? negative(other) : other;
            }
        }
        const std::string inverse = "a" + f;
        if (a->isCall(inverse.c_str())) return a->args[0];
    }
    if (f == "ln") {
        if (a->form == Form::Constant && a->name == "e") return num(1);
        if (a->isNumber() && a->number.n > 0) {
            std::vector<Ex> terms;
            auto factor = [&](int64_t v, int sign) {
                for (int64_t p = 2; p * p <= v && p < 2000; p++) { int64_t c = 0; while (v % p == 0) { v /= p; c++; } if (c) terms.push_back(mul({num(c * sign), make(Form::Call, {num(p)}, f)})); }
                if (v > 1) terms.push_back(mul({num(sign), make(Form::Call, {num(v)}, f)}));
            };
            factor(a->number.n, 1); factor(a->number.d, -1);
            return add(terms);
        }
        if (a->form == Form::Power && positive(a->args[0]) && !a->args[1]->unit && !a->args[0]->isCall("abs")) return mul({a->args[1], ln(a->args[0])});
        if (a->form == Form::Product && std::all_of(a->args.begin(), a->args.end(), positive) && std::none_of(a->args.begin(), a->args.end(), [](Ex x) { return (x->form == Form::Power ? x->args[0] : x)->isCall("abs"); })) { std::vector<Ex> t; for (Ex x : a->args) t.push_back(ln(x)); return add(t); }
    }
    if (f == "atan" || f == "asin" || f == "acos") {
        const Ex pi = constantPi(), r3 = root(num(3)), r2 = root(num(2));
        if (f == "acos" && startsNegative(a)) return minus(pi, call(f, {negative(a)}));
        if (f == "atan") {
            if (a->is(1)) return over(pi, num(4));
            if (a == r3) return over(pi, num(3));
            if (a == over(r3, num(3))) return over(pi, num(6));
        } else {
            const Rational s = a->is(0) ? Rational(0) : a == num(HALF) ? Rational(1, 6) : a == over(r2, num(2)) ? Rational(1, 4) : a == over(r3, num(2)) ? Rational(1, 3) : a->is(1) ? HALF : Rational(-1);
            if (s != Rational(-1)) return mul({num(f == "asin" ? s : HALF - s), pi});
        }
    }
    if (f == "abs") {
        if (a->isNumber() || positive(a) || a->isCall("abs")) return a;
        if (a->form == Form::Unit) return num(1);
        if (a->form == Form::Power && !a->unit && a->args[1]->isNumber()) {
            if (a->args[1]->number.integer() && a->args[1]->number.n % 2 == 0) return a;
            return power(call(f, {a->args[0]}), a->args[1]);
        }
        if (a->form == Form::Product) { std::vector<Ex> t; for (Ex x : a->args) t.push_back(call(f, {x})); return mul(t); }
        if (a->unit && a->form == Form::Power && a->args[0] == constantE()) {      // |e^(jx)| = 1
            const Ex phase = over(a->args[1], unitJ());
            if (!phase->unit) return num(1);
        }
    }
    if (f == "sign") {
        if (positive(a)) return num(1);
        if (a->form == Form::Product && !a->unit) { std::vector<Ex> t; for (Ex x : a->args) t.push_back(x->isNumber() ? num(x->number.n < 0 ? -1 : 1) : call(f, {x})); return mul(t); }
        if (a->form == Form::Power && a->args[1]->isNumber() && a->args[1]->number.integer() && a->args[1]->number.n % 2) return call(f, {a->args[0]});
    }
    if (a->isNumber()) {
        const double v = a->number.value();
        if (f == "floor") return num((int64_t)std::floor(v));
        if (f == "ceil") return num((int64_t)std::ceil(v));
        if (f == "round") return num((int64_t)std::floor(v + 0.5));
        if (f == "fact" && a->number.integer() && a->number.n >= 0 && a->number.n <= 20) { int64_t r = 1; for (int64_t i = 2; i <= a->number.n; i++) r *= i; return num(r); }
        if (f == "cbrt") { const int64_t n = std::llround(std::cbrt((double)a->number.n)), d = std::llround(std::cbrt((double)a->number.d)); if (n * n * n == a->number.n && d * d * d == a->number.d) return num({n, d}); }
    }
    return make(Form::Call, args, f);
}

// ------------------------------------------------------------------ Changes

bool has(Ex e, const std::string& name) {
    if (e->form == Form::Symbol) return e->name == name;
    if (e->form == Form::Loop && e->name == name) return has(e->args[0], name) || has(e->args[1], name);
    return std::any_of(e->args.begin(), e->args.end(), [&](Ex a) { return has(a, name); });
}

Ex rebuild(Ex e, const std::function<Ex(Ex)>& change) {
    if (e->args.empty()) return e;
    std::vector<Ex> a;
    for (Ex x : e->args) a.push_back(change(x));
    if (a == e->args) return e;
    switch (e->form) {
    case Form::Sum: return add(a);
    case Form::Product: return mul(a);
    case Form::Power: return power(a[0], a[1]);
    case Form::Call: return call(e->name, a);
    case Form::Loop: return loopOf(e->op, e->name, a[0], a[1], a[2]);
    case Form::Compare: return compare(e->op, a[0], a[1]);
    default: return choose(a[0], a[1], a[2]);
    }
}

Ex substitute(Ex e, Ex from, Ex to) {
    std::unordered_map<Ex, Ex> done;
    const Ex base = from->form == Form::Power ? from->args[0] : nullptr, exponent = base ? from->args[1] : nullptr;
    std::function<Ex(Ex)> go = [&](Ex x) -> Ex {
        if (x == from) return to;
        if (const auto it = done.find(x); it != done.end()) return it->second;
        Ex r;
        if (base && x->form == Form::Power && x->args[0] == base) {
            // x^4 with x^2 -> u, and e^(3x) with e^x -> u
            const Ex ratio = expand(over(x->args[1], exponent));
            if (ratio->isNumber() && ratio->number.integer()) return done[x] = power(to, ratio);
        }
        if (x->form == Form::Loop && from->form == Form::Symbol && x->name == from->name) r = loopOf(x->op, x->name, go(x->args[0]), go(x->args[1]), x->args[2]);
        else if (x->form == Form::Loop && has(to, x->name)) {
            std::string other = "k";                   // the index cannot be a name of the new part
            for (const char* n : {"k", "m", "p", "q", "u", "v", "w"}) if (!has(to, n) && !has(x, n)) { other = n; break; }
            r = loopOf(x->op, other, go(x->args[0]), go(x->args[1]), go(substitute(x->args[2], symbol(x->name), symbol(other))));
        } else r = rebuild(x, go);
        return done[x] = r;
    };
    return go(e);
}

Ex expand(Ex e) {
    if (e->form == Form::Power && e->args[1]->isNumber() && e->args[1]->number.integer() && e->args[1]->number.n > 1 && e->args[1]->number.n <= 24) {
        const Ex b = expand(e->args[0]);
        if (b->form != Form::Sum) return power(b, e->args[1]);
        Ex r = b;
        for (int64_t i = 1; i < e->args[1]->number.n; i++) {
            std::vector<Ex> terms;
            for (Ex x : r->form == Form::Sum ? r->args : std::vector<Ex>{r}) for (Ex y : b->args) terms.push_back(times(x, y));
            if (terms.size() > 20000) throw AlgebraError("too long");
            r = add(terms);
        }
        return r;
    }
    if (e->form == Form::Sum) { std::vector<Ex> t; for (Ex a : e->args) t.push_back(expand(a)); return add(t); }
    if (e->form == Form::Product) {
        std::vector<Ex> terms{num(1)};
        for (Ex f : e->args) {
            const Ex g = expand(f);
            std::vector<Ex> next;
            for (Ex x : terms) for (Ex y : g->form == Form::Sum ? g->args : std::vector<Ex>{g}) next.push_back(times(x, y));
            if (next.size() > 20000) throw AlgebraError("too long");
            const Ex sum = add(next);
            terms = sum->form == Form::Sum ? sum->args : std::vector<Ex>{sum};
        }
        return add(terms);
    }
    return e;
}

Ex together(Ex e) {
    if (e->form != Form::Sum) return e;
    const Ex d = denominator(e, true);
    if (!d) return e;
    std::vector<Ex> terms;
    for (Ex t : e->args) terms.push_back(expand(mul({t, d})));
    return over(add(terms), d);
}

size_t sizeOf(Ex e) {
    size_t n = 1;
    if (e->isNumber()) n += (std::abs(e->number.n) > 99) + (e->number.d > 1);
    for (Ex a : e->args) n += sizeOf(a);
    return n;
}

// ------------------------------------------------------------------ Derivative

static Ex derivativeOf(Ex e, const std::string& x) {
    const Ex zero = num(0);
    auto d = [&](Ex a) { return differentiate(a, x); };
    switch (e->form) {
    case Form::Symbol: return num(e->name == x);
    case Form::Undefined: return e;
    case Form::Sum: { std::vector<Ex> t; for (Ex a : e->args) t.push_back(d(a)); return add(t); }
    case Form::Product: {
        std::vector<Ex> t;
        for (size_t i = 0; i < e->args.size(); i++) {
            std::vector<Ex> f = e->args;
            f[i] = d(f[i]);
            if (!f[i]->is(0)) t.push_back(mul(f));
        }
        return add(t);
    }
    case Form::Power: {
        const Ex b = e->args[0], p = e->args[1];
        if (!has(p, x)) return mul({p, power(b, minus(p, num(1))), d(b)});
        if (!has(b, x)) return mul({e, ln(b), d(p)});
        return times(e, plus(times(d(p), ln(b)), mul({p, d(b), power(b, num(-1))})));
    }
    case Form::Choose: return choose(e->args[0], d(e->args[1]), d(e->args[2]));
    case Form::Loop: {
        const Ex a = e->args[0], b = e->args[1], body = e->args[2];
        if (e->op == 'S') {                            // Leibniz
            const Ex s = symbol(e->name);
            std::vector<Ex> t;
            if (has(b, x)) t.push_back(times(substitute(body, s, b), d(b)));
            if (has(a, x)) t.push_back(negative(times(substitute(body, s, a), d(a))));
            if (e->name != x && has(body, x)) t.push_back(loopOf('S', e->name, a, b, d(body)));
            return add(t);
        }
        if (e->op == 'T') {                            // s F(s) is the derivative, for t > 0
            const Ex s = symbol(e->name);
            return plus(loopOf('T', e->name, a, b, mul({s, body, d(a)})), loopOf('T', e->name, a, b, d(body)));
        }
        if (e->op == 'R') { if (has(a, x)) throw AlgebraError("residue"); return loopOf('R', e->name, a, b, d(body)); }
        if (std::strchr("bpm", e->op)) throw ExpressionError("The derivative of a limit without a formula is not available");
        if (has(a, x) || has(b, x)) throw ExpressionError("The limits of a sum cannot depend on the variable of the derivative");
        if (e->op == '+') return loopOf('+', e->name, a, b, d(body));
        return times(e, loopOf('+', e->name, a, b, over(d(body), body)));
    }
    case Form::Call: break;
    default: return zero;
    }
    const std::string& f = e->name;
    if (f == "dirac") throw ExpressionError("The derivative of a delta is not available");
    const Ex u = e->args[0], v = e->args.size() > 1 ? e->args[1] : nullptr, one = num(1);
    auto inner = [&](Ex slope) { return times(slope, d(u)); };
    const Ex square = power(u, num(2));
    if (f == "sin") return inner(call("cos", {u}));
    if (f == "cos") return inner(negative(call("sin", {u})));
    if (f == "tan") return inner(power(call("cos", {u}), num(-2)));
    if (f == "sinh") return inner(call("cosh", {u}));
    if (f == "cosh") return inner(call("sinh", {u}));
    if (f == "tanh") return inner(power(call("cosh", {u}), num(-2)));
    if (f == "asin") return inner(power(minus(one, square), num({-1, 2})));
    if (f == "acos") return inner(negative(power(minus(one, square), num({-1, 2}))));
    if (f == "asinh") return inner(power(plus(square, one), num({-1, 2})));
    if (f == "acosh") return inner(over(power(minus(u, one), num({-1, 2})), power(plus(u, one), num({1, 2}))));
    if (f == "atanh") return inner(power(minus(one, square), num(-1)));
    if (f == "atan" && !v) return inner(power(plus(one, square), num(-1)));
    if (f == "atan") return over(minus(times(v, d(u)), times(u, d(v))), plus(square, power(v, num(2))));
    if (f == "ln") {
        // ln|u| has the derivative of ln u
        if (u->isCall("abs") && !u->unit) return over(d(u->args[0]), u->args[0]);
        return inner(power(u, num(-1)));
    }
    if (f == "cbrt") return inner(over(num({1, 3}), power(e, num(2))));
    if (f == "erf") return inner(mul({num(2), power(constantPi(), num({-1, 2})), exponential(negative(square))}));
    if (f == "erfcx") return inner(minus(mul({num(2), u, e}), times(num(2), power(constantPi(), num({-1, 2})))));
    if (f == "erfi") return inner(mul({num(2), power(constantPi(), num({-1, 2})), exponential(square)}));
    if (f == "Si") return inner(over(call("sin", {u}), u));
    if (f == "Ci") return inner(over(call("cos", {u}), u));
    if (f == "Ei") return inner(over(exponential(u), u));
    if (f == "abs" && !u->unit) return inner(call("sign", {u}));
    if (f == "abs") return over(call("re", {times(call("conj", {u}), d(u))}), e);
    if (impulsive && !u->unit) {
        if (f == "step") return inner(call("dirac", {u}));
        if (f == "sign") return inner(times(num(2), call("dirac", {u})));
        if (f == "rect") return inner(minus(call("dirac", {plus(u, num(HALF))}), call("dirac", {minus(u, num(HALF))})));
    }
    if (f == "sign" || f == "kronecker" || f == "floor" || f == "ceil" || f == "round" || f == "step" || f == "rect") return zero;
    if (f == "re" || f == "im" || f == "conj") return call(f, {d(u)});
    if (f == "arg") return u->unit ? call("im", {over(d(u), u)}) : zero;
    if (f == "mod") return minus(d(u), times(call("floor", {over(u, v)}), d(v)));
    if (f == "min" || f == "max") return choose(compare(f == "min" ? '<' : '>', u, v), d(u), d(v));
    if (f == "ellipK" || (f == "ellipE" && !v)) {
        const Ex K = call("ellipK", {u}), E = call("ellipE", {u}), rest = minus(one, square);
        return inner(f == "ellipE" ? over(minus(E, K), u) : over(minus(over(E, rest), K), u));
    }
    if ((f == "ellipF" || f == "ellipE") && !has(v, x))
        return inner(power(minus(one, times(power(v, num(2)), power(call("sin", {u}), num(2)))), num(f == "ellipE" ? HALF : -HALF)));
    if (f == "fact") return inner(times(e, minus(call("harmonic", {u}), namedConstant("gamma"))));
    if (f == "harmonic") return inner(call("zeta", {num(2), plus(u, one)}));
    if (f == "binom") {
        const Ex rest = call("harmonic", {minus(u, v)});
        return times(e, plus(times(minus(call("harmonic", {u}), rest), d(u)), times(minus(rest, call("harmonic", {v})), d(v))));
    }
    if (f == "zeta" && v && !has(u, x)) return mul({num(-1), u, call("zeta", {plus(u, one), v}), d(v)});
    if (f == "lambertw") { const Ex z = v ? v : u; return times(over(exponential(negative(e)), plus(e, one)), d(z)); }
    if (f == "polylog" && !has(u, x)) return times(over(call("polylog", {minus(u, one), v}), v), d(v));
    if (v && !has(u, x)) {                             // of functions with an order
        const Ex n = u, s = d(v), less = minus(n, num(1)), more = plus(n, num(1));
        const auto g = [&](Ex order) { return call(f, {order, v}); };
        if (f.compare(0, 6, "bessel") == 0) {
            if (n->is(0)) return times(s, f[6] == 'I' ? g(more) : negative(g(more)));
            if (f[6] == 'J' || f[6] == 'Y') return times(s, over(minus(g(less), g(more)), num(2)));
            return times(s, over(plus(g(less), g(more)), num(f[6] == 'I' ? 2 : -2)));
        }
        if (f == "legendre") return times(s, over(times(n, minus(times(v, e), g(less))), minus(power(v, num(2)), one)));
        if (f == "chebyshev") return times(s, over(times(n, minus(times(v, e), g(less))), minus(power(v, num(2)), one)));
        if (f == "hermite") return mul({s, num(2), n, g(less)});
        if (f == "laguerre") return times(s, over(times(n, minus(e, g(less))), v));
    }
    throw ExpressionError("The derivative of " + std::string(f == "fact" ? "a factorial" : f) + " is not available");
}

Ex differentiate(Ex e, const std::string& x) {
    if (!has(e, x)) return num(0);
    const uint64_t key = (uint64_t)e->id << 32 | (uint64_t)impulsive << 31 | symbol(x)->id;
    if (const auto it = current->derivatives.find(key); it != current->derivatives.end()) return it->second;
    const Ex r = derivativeOf(e, x);
    return current->derivatives[key] = r;
}

Ex differentiateJumps(Ex e, const std::string& x) {
    struct Use { Use() { impulsive = true; } ~Use() { impulsive = false; } } use;
    return differentiate(e, x);
}

// ------------------------------------------------------------------ Numbers

static int calculateSign(Ex e);
const Values& valuesNow() { return current->values; }
void onlyNow(const std::string& name) { current->fixed.insert(name); }

int signOf(Ex e) {
    if (e->isNumber()) return (e->number.n > 0) - (e->number.n < 0);
    if (positive(e)) return 1;
    if (provenSign(e) < 0) return -1;
    if (const auto it = current->assumed.find(e); it != current->assumed.end()) return it->second;
    const int s = calculateSign(e);
    return current->assumed[e] = s;
}
static int calculateSign(Ex e) {
    const NodePtr n = toNode(e);
    std::set<std::string> names;
    collectVariables(n, names);
    Values values;
    double v = 1.37;                                   // names without a value are positive
    for (const std::string& name : names) {
        const auto it = current->values.find(name);
        values[name] = it != current->values.end() ? it->second : Value(v);
        v = std::fmod(v * 1.618 + 0.3, 2) + 0.4;
    }
    if (current->facts) { for (const auto& [name, value] : current->values) names.erase(name); obey(values, names); }
    try {
        const Value r = compute(n, values, {});
        if (std::fabs(r.im) > 1e-9 || !(std::fabs(r.re) > 1e-12)) return 0;
        return r.re > 0 ? 1 : -1;
    } catch (const ExpressionError&) { return 0; }
}

NodePtr toNode(Ex e) {
    auto node = [](Node::Type type, char op, std::vector<NodePtr> args, const std::string& name = "") {
        auto n = std::make_shared<Node>();
        n->type = type; n->op = op; n->args = std::move(args); n->name = name;
        return NodePtr(n);
    };
    auto number = [&](double v) { auto n = std::make_shared<Node>(); n->value = v; return NodePtr(n); };
    auto binary = [&](char op, NodePtr a, NodePtr b) { return node(Node::Type::Binary, op, {a, b}); };
    switch (e->form) {
    case Form::Number: return number(e->number.value());
    case Form::Constant: return number(e->name == "infty" ? INFINITY : e->name == "e" ? 2.71828182845904523536 : e->name == "gamma" ? EULER_GAMMA : 3.14159265358979323846);
    case Form::Unit: return node(Node::Type::Imaginary, 0, {});
    case Form::Undefined: return number(std::numeric_limits<double>::quiet_NaN());
    case Form::Symbol: return node(Node::Type::Variable, 0, {}, e->name);
    case Form::Sum: {
        NodePtr r;
        for (Ex t : e->args) {
            const bool less = r && coefficient(t).n < 0;
            const NodePtr n = toNode(less ? negative(t) : t);
            r = r ? binary(less ? '-' : '+', r, n) : n;
        }
        return r;
    }
    case Form::Product: {
        NodePtr top, bottom;
        for (Ex f : e->args) {
            const bool below = f->form == Form::Power && f->args[1]->isNumber() && f->args[1]->number.n < 0;
            NodePtr& side = below ? bottom : top;
            const NodePtr n = toNode(below ? power(f, num(-1)) : f);
            side = side ? binary('*', side, n) : n;
        }
        return !bottom ? top : binary('/', top ? top : number(1), bottom);
    }
    case Form::Power: {
        const Ex b = e->args[0], p = e->args[1];
        if (p->isNumber() && p->number.n < 0) return binary('/', number(1), toNode(power(b, num(-p->number))));
        if (p->isNumber() && p->number == HALF) return callBuiltin("sqrt", toNode(b));
        return binary('^', toNode(b), toNode(p));
    }
    case Form::Call: { std::vector<NodePtr> a; for (Ex x : e->args) a.push_back(toNode(x)); return callBuiltin(e->name, a); }
    case Form::Loop: return node(Node::Type::Loop, e->op, {toNode(e->args[0]), toNode(e->args[1]), toNode(e->args[2])}, e->name);
    case Form::Compare: return node(Node::Type::Compare, e->op, {toNode(e->args[0]), toNode(e->args[1])});
    default: return node(Node::Type::Choose, 0, {toNode(e->args[0]), toNode(e->args[1]), toNode(e->args[2])});
    }
}

void explain(const std::string& note) { if (!note.empty() && std::find(current->notes.begin(), current->notes.end(), note) == current->notes.end()) current->notes.push_back(note); }

// The fraction that was written, such as 0.25. Other numbers have no exact value
static Ex exactNumber(double v) {
    if (std::isnan(v)) return undefined();
    if (std::isinf(v)) return v > 0 ? infinity() : negative(infinity());
    if (v == 3.14159265358979323846) return constantPi();
    if (v == 2.71828182845904523536) return constantE();
    if (v == EULER_GAMMA) return namedConstant("gamma");
    if (v == 3.14159265358979323846 / 180) return over(constantPi(), num(180));
    if (v == 180 / 3.14159265358979323846) return over(num(180), constantPi());
    for (int64_t d = 1; d <= 1000000000; d *= 10) {
        const double n = v * (double)d;
        if (std::fabs(n) > 9e15) break;
        if (std::fabs(n - std::round(n)) <= 1e-15 * std::fabs(n)) return num(Rational(std::llround(n), d));
    }
    // 1/12, from an integral that was already solved. Continued fractions; a number that is not one of these has no small denominator
    double x = std::fabs(v);
    for (int64_t p0 = 1, q0 = 0, p = (int64_t)x, q = 1; q < 5000 && p < 1000000000;) {
        if (std::fabs((double)p / (double)q - std::fabs(v)) <= 1.2e-16 * std::fabs(v)) return num(Rational(v < 0 ? -p : p, q));
        const double rest = x - std::floor(x);
        if (rest < 1e-12) break;
        x = 1 / rest;
        const int64_t k = (int64_t)x, p1 = k * p + p0, q1 = k * q + q0;
        p0 = p; q0 = q; p = p1; q = q1;
    }
    throw AlgebraError("number without an exact value");
}

bool onlyNumbers(Ex e) { return (e->form == Form::Loop && (std::strchr("STRbpm", e->op) || isEndless(e->args[0]) || isEndless(e->args[1]))) || std::any_of(e->args.begin(), e->args.end(), onlyNumbers); }

static bool hasIntegral(const NodePtr& n) {
    return n->type == Node::Type::Transform || (n->type == Node::Type::Loop && n->op == 'S') || n->type == Node::Type::Antiderivative || n->type == Node::Type::UserCall || std::any_of(n->args.begin(), n->args.end(), hasIntegral);
}

// With a whole number n, sin(pi n) = 0 and cos(pi n) = (-1)^n
static Ex withIndex(Ex e, Ex n) {
    auto times_ = [&](Ex a, bool unit) -> Ex {
        const Ex k = expand(over(a, unit ? mul({constantPi(), unitJ(), n}) : mul({constantPi(), n})));
        return k->isNumber() && k->number.integer() ? k : nullptr;
    };
    if (e->isCall("sin") && times_(e->args[0], false)) return num(0);
    Ex k = nullptr;
    if (e->isCall("cos")) k = times_(e->args[0], false);
    if (e->form == Form::Power && e->args[0] == constantE() && e->args[1]->unit) k = times_(e->args[1], true);
    if (k) return k->number.n % 2 ? power(num(-1), n) : num(1);
    return rebuild(e, [&](Ex a) { return withIndex(a, n); });
}

// A limit, or a sum without an end. top: it is the whole answer, so it can be infinite
static Ex reached(Ex value, bool top, const std::string& why, const char* what) {
    if (!isEndless(value)) return value;
    if (!top) throw ExpressionError(std::string(what) + " is infinite, so nothing else can be calculated with it" + (why.empty() ? "" : ". " + why));
    return value;
}
// lim (f {a > 0}) is (lim f) {a > 0}
static Ex conditionWithout(Ex e, const std::string& x) {
    if (e->form == Form::Loop) return nullptr;
    if (e->form == Form::Choose && !has(e->args[0], x)) return e;
    for (Ex a : e->args) if (const Ex r = conditionWithout(a, x)) return r;
    return nullptr;
}
static Ex limitIn(char op, Ex body, const std::string& x, Ex place, bool top) {
    if (const Ex c = conditionWithout(body, x)) {
        const auto with = [&](Ex v) -> Ex { const Ex b = substitute(body, c, v); return v->form == Form::Undefined || b->form == Form::Undefined ? undefined() : limitIn(op, b, x, place, top); };
        return choose(c->args[0], with(c->args[1]), with(c->args[2]));
    }
    const Limit r = limitOf(body, x, place, op == 'p' ? Side::Right : op == 'm' ? Side::Left : Side::Both);
    if (r.none) throw NoValue(r.why.empty() ? "This limit does not exist" : r.why);
    if (!r.value) return loopOf(op, x, place, num(0), body);
    if (top) explain(r.why);
    return reached(r.value, top, r.why, "This limit");
}
static Ex seriesIn(char op, Ex body, const std::string& n, Ex first, Ex last, bool top) {
    const char* what = op == '+' ? "This sum" : "This product";
    const Series s = seriesOf(op, body, n, first, last);
    if (s.converges < 0) {
        if (top && s.value && isEndless(s.value)) { explain(s.why); return s.value; }
        throw NoValue(s.why.empty() ? std::string(what) + " does not converge" : s.why);
    }
    if (top) explain(s.why);
    if (s.converges > 0 && s.value && !onlyNumbers(s.value)) return s.condition ? choose(s.condition, reached(s.value, top, s.why, what), undefined()) : reached(s.value, top, s.why, what);
    const Ex r = loopOf(op, n, first, last, body);
    return s.condition ? choose(s.condition, r, undefined()) : r;
}

Ex fromNode(const NodePtr& node, const Functions& functions, const Solver& solve) {
    int depth = 0;
    const Node* whole = node.get();                    // the piece that is all the answer
    std::function<Ex(const NodePtr&, const std::map<std::string, Ex>&)> go = [&](const NodePtr& n, const std::map<std::string, Ex>& names) -> Ex {
        auto at = [&](int i) { return go(n->args[i], names); };
        switch (n->type) {
        case Node::Type::Number: return exactNumber(n->value);
        case Node::Type::Imaginary: return unitJ();
        case Node::Type::Variable: { const auto it = names.find(n->name); return it != names.end() ? it->second : symbol(n->name); }
        case Node::Type::Negate: if (whole == n.get()) whole = n->args[0].get(); return negative(at(0));
        case Node::Type::Binary: {
            const Ex a = at(0), b = at(1);
            switch (n->op) {
            case '+': return plus(a, b);
            case '-': return minus(a, b);
            case '*': return times(a, b);
            case '/': return over(a, b);
            default: return power(a, b);
            }
        }
        case Node::Type::Call: { std::vector<Ex> a; for (size_t i = 0; i < n->args.size(); i++) a.push_back(at((int)i)); return call(n->name, a); }
        case Node::Type::UserCall: {
            const auto f = functions.find(n->name);
            if (f == functions.end() || !f->second.body || f->second.params.size() != n->args.size() || depth > 40) throw AlgebraError("function");
            std::map<std::string, Ex> inner;
            for (size_t i = 0; i < n->args.size(); i++) inner[f->second.params[i]] = at((int)i);
            depth++;
            if (whole == n.get()) whole = f->second.body.get();
            const Ex r = go(f->second.body, inner);
            depth--;
            return r;
        }
        case Node::Type::Compare: return compare(n->op, at(0), at(1));
        case Node::Type::Choose: return choose(at(0), at(1), at(2));
        case Node::Type::Derivative: {
            if (n->name == "'") {                      // f'(u)
                const auto f = functions.find(n->args[0]->name);
                if (f == functions.end() || !f->second.body) throw AlgebraError("function");
                if (f->second.params.size() != 1 || n->args[0]->args.size() != 1) throw ExpressionError("With several variables, write d/dx " + n->args[0]->name + "(x, y)");
                const std::string own = f->second.params[0] + "'" + std::to_string(++depth);
                Ex r = go(f->second.body, {{f->second.params[0], symbol(own)}});
                for (int i = 0; i < (int)n->value; i++) r = sampled(differentiateJumps(r, own), own);
                depth--;
                return substitute(r, symbol(own), go(n->args[0]->args[0], names));
            }
            // The variable can be a parameter of a function that was called with another value: f(3)
            std::map<std::string, Ex> inner = names;
            const auto outside = names.find(n->name);
            const Ex x = symbol(n->name);
            const bool other = outside != names.end() && outside->second != x;
            const Ex own = symbol(other ? n->name + "'" : n->name);
            inner[n->name] = own;
            Ex r = go(n->args[0], inner);
            for (int i = 0; i < (int)n->value; i++) r = sampled(differentiateJumps(r, own->name), own->name);
            return other ? substitute(r, own, outside->second) : r;
        }
        case Node::Type::Theorem: return at(0);
        case Node::Type::Matrix: case Node::Type::Operation: case Node::Type::Reference: case Node::Type::Numeric: throw AlgebraError("matrix");
        default: {                                     // Loop and Antiderivative
            const bool indefinite = n->type == Node::Type::Antiderivative;
            const Ex first = indefinite ? nullptr : at(0), last = indefinite ? nullptr : at(1);
            std::map<std::string, Ex> inner = names;
            std::string index = n->name;
            for (const auto& [name, value] : names) while (value != symbol(name) && has(value, index)) index += "'";
            inner[n->name] = symbol(index);
            const Ex body = go(n->args[indefinite ? n->args.size() - 1 : 2], inner);
            // The conjugate of a complex variable is not itself
            if (n->type == Node::Type::Transform && n->op == 'O') {
                const std::function<bool(const NodePtr&, int)> parts = [&](const NodePtr& m, int level) {
                    if (m->type == Node::Type::Call && (m->name == "conj" || m->name == "re" || m->name == "im" || m->name == "abs" || m->name == "arg")) return true;
                    if (m->type == Node::Type::UserCall && level < 20) if (const auto f = functions.find(m->name); f != functions.end() && f->second.body && parts(f->second.body, level + 1)) return true;
                    return std::any_of(m->args.begin(), m->args.end(), [&](const NodePtr& a) { return parts(a, level); });
                };
                if (parts(n->args[2], 0)) {
                    const Ex turn = times(last, exponential(times(unitJ(), symbol("theta'"))));
                    inner[n->name] = plus(first, turn);
                    return loopOf('S', "theta'", num(0), times(num(2), constantPi()), mul({go(n->args[2], inner), unitJ(), turn}));
                }
            }
            if (std::strchr("bpm", n->op) && n->op) return limitIn(n->op, body, index, first, n.get() == whole);
            if (n->type == Node::Type::Transform) return transformOf(n->op, body, index, first, last);
            if (indefinite || n->op == 'S') {
                Ex r = solve ? solve(body, index, first, last) : nullptr;
                if (r && indefinite) if (const auto it = names.find(n->name); it != names.end() && it->second != symbol(index)) r = substitute(r, symbol(index), it->second);
                if (r) return r;
                if (indefinite) throw AlgebraError("no antiderivative");
            }
            if ((n->op == '+' || n->op == '*') && (isEndless(first) || isEndless(last))) return seriesIn(n->op, withIndex(body, symbol(index)), index, first, last, n.get() == whole);
            // An answer that has a division by 0 for some index is not valid there
            if (n->op == 'T' || n->op == 'R') return loopOf(n->op, index, first, last, body);
            if (n->op != 'S' && first->isNumber() && first->number.integer() && solve && hasIntegral(n->args[2])) for (int64_t k = 0; k < 8; k++) substitute(body, symbol(index), num(first->number + Rational(k)));
            if (n->op != 'S' && first->isNumber() && last->isNumber() && first->number.integer() && last->number.integer() && last->number.n - first->number.n < 12) {
                std::vector<Ex> parts;
                for (int64_t k = first->number.n; k <= last->number.n; k++) parts.push_back(substitute(body, symbol(index), num(k)));
                return n->op == '+' ? add(parts) : mul(parts);
            }
            if (current->closed && (n->op == '+' || n->op == '*')) if (const Ex r = closedSum(n->op, withIndex(body, symbol(index)), index, first, last)) return r;
            return loopOf(n->op, index, first, last, n->op != 'S' && first->isNumber() && first->number.integer() ? withIndex(body, symbol(index)) : body);
        }
        }
    };
    return go(node, {});
}

// ------------------------------------------------------------------ LaTeX

namespace {

// Place of a factor in a product: 2 pi a x sqrt(x) (x + 1) e^x sin(x)
int place(Ex e) {
    const Ex b = e->form == Form::Power ? e->args[0] : e;
    if (e->form == Form::Power && b->isNumber()) return 1;
    if (b->form == Form::Constant && e->form != Form::Power) return 2;
    if (b->form == Form::Unit) return 2;
    if (b->form == Form::Constant && b->name == "pi") return 2;
    if (e->form == Form::Power && e->args[1]->isNumber() && !e->args[1]->number.integer()) return 6;
    if (b->form == Form::Symbol) return degree(b) > 0.5 ? 4 : 3;
    if (b->form == Form::Sum) return 5;
    return e->form == Form::Loop ? 9 : b->form == Form::Constant ? 7 : 8;
}

std::string name(const std::string& s) {
    const size_t mark = s.find('_');
    std::string letter = s.substr(0, mark);
    if (std::find(GREEK_LETTERS.begin(), GREEK_LETTERS.end(), letter) != GREEK_LETTERS.end()) letter = "\\" + letter;
    return mark == std::string::npos ? letter : letter + "_{" + s.substr(mark + 1) + "}";
}
// Joins without making a new command: \pi x and not \pix
void append(std::string& out, const std::string& s, bool product = false) {
    if (s.empty()) return;
    const auto letter = [](char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); };
    size_t i = out.size();
    while (i > 0 && letter(out[i - 1])) i--;
    if (product && !out.empty() && s[0] >= '0' && s[0] <= '9') out += "\\cdot ";
    else if (i > 0 && i < out.size() && out[i - 1] == '\\' && letter(s[0])) out += ' ';
    out += s;
}

std::string write(Ex e);
std::string brackets(const std::string& s) { return "\\left(" + s + "\\right)"; }

std::string writePower(Ex b, Ex p) {
    if (p->isNumber() && p->number.d > 1 && p->number.n > 0) {
        const std::string order = p->number.d == 2 ? "" : "[" + std::to_string(p->number.d) + "]";
        if (p->number.n == 1) return "\\sqrt" + order + "{" + write(b) + "}";
    }
    if (b->form == Form::Call && p->isNumber() && p->number.integer() && p->number.n > 1 && b->args.size() == 1 && b->name != "abs" && b->name != "cbrt" && b->name != "fact") {
        const std::string whole = write(b);
        const size_t open = whole.find("\\left(");
        if (open != std::string::npos) return whole.substr(0, open) + "^{" + write(p) + "}" + whole.substr(open);
    }
    const bool simple = b->form == Form::Symbol || b->form == Form::Constant || b->form == Form::Unit || (b->isNumber() && b->number.integer() && b->number.n >= 0) || b->isCall("abs");
    return (simple ? write(b) : brackets(write(b))) + "^{" + write(p) + "}";
}

std::string writeProduct(std::vector<Ex> factors) {
    if (factors.empty()) return "";
    std::stable_sort(factors.begin(), factors.end(), [](Ex a, Ex b) { return place(a) < place(b); });
    std::string out;
    int64_t inside = 1;                                // sqrt(2) sqrt(3) = sqrt(6)
    for (Ex f : factors) if (f->form == Form::Power && f->args[0]->isNumber() && f->args[0]->number.integer() && f->args[1]->isNumber() && f->args[1]->number == HALF) inside *= f->args[0]->number.n;
    if (inside > 1) out = "\\sqrt{" + std::to_string(inside) + "}";
    for (size_t i = 0; i < factors.size(); i++) {
        const Ex f = factors[i];
        if (f->form == Form::Power && f->args[0]->isNumber() && f->args[0]->number.integer() && f->args[1]->isNumber() && f->args[1]->number == HALF) continue;
        const bool wrap = (f->form == Form::Sum && factors.size() > 1) || (f->form == Form::Loop && i + 1 < factors.size());
        append(out, wrap ? brackets(write(f)) : write(f), true);
    }
    return out;
}

// The value of a root that is not known in another way, or empty when it needs a power of 10
std::string decimal(Rational r) {
    char text[40];
    std::snprintf(text, sizeof text, "%.6g", r.value());
    return std::strchr(text, 'e') ? "" : text;
}

std::string write(Ex e) {
    switch (e->form) {
    case Form::Number:
        if (e->number.integer()) return std::to_string(e->number.n);
        if (e->number.d > 20000) {                     // a root that only has a decimal value
            const std::string text = decimal(e->number);
            if (!text.empty()) return text;
        }
        return (e->number.n < 0 ? "-" : "") + ("\\frac{" + std::to_string(std::abs(e->number.n))) + "}{" + std::to_string(e->number.d) + "}";
    case Form::Constant: return e->name == "e" ? "e" : "\\" + e->name;
    case Form::Unit: return "j";
    case Form::Undefined: return "undefined";
    case Form::Symbol: return name(e->name);
    case Form::Sum: {
        std::vector<Ex> terms;
        double together_ = 1;                          // ln 2 + ln 5 = ln 10
        int logarithms = 0;
        for (Ex t : e->args) {
            Ex rest;
            const Rational c = coefficient(t, &rest);
            if (rest->isCall("ln") && rest->args[0]->isNumber() && c.integer() && c.n > 0) { together_ *= std::pow(rest->args[0]->number.value(), (double)c.n); logarithms++; } else terms.push_back(t);
        }
        if (logarithms < 2 || together_ > 1e9) terms = e->args; else terms.push_back(make(Form::Call, {num(std::llround(together_))}, "ln"));
        if (terms.size() == 1) return write(terms[0]);
        std::stable_sort(terms.begin(), terms.end(), [](Ex a, Ex b) {
            const double x = degree(a), y = degree(b);
            return std::fabs(x - y) > 1e-9 ? x > y : false;
        });
        // 1 - x instead of -x + 1
        if (coefficient(terms[0]).n < 0)
            if (const auto it = std::find_if(terms.begin(), terms.end(), [](Ex t) { return coefficient(t).n > 0; }); it != terms.end()) std::rotate(terms.begin(), it, it + 1);
        std::string out;
        for (Ex t : terms) {
            const bool less = coefficient(t).n < 0;
            if (less || !out.empty()) out += less ? "-" : "+";
            const std::string s = write(less ? negative(t) : t);
            append(out, less && t->form == Form::Product && negative(t)->form == Form::Sum ? brackets(s) : s);
        }
        return out;
    }
    case Form::Power:
        if (e->args[1]->isNumber() && e->args[1]->number.n < 0) return "\\frac{1}{" + writeProduct({power(e, num(-1))}) + "}";
        return writePower(e->args[0], e->args[1]);
    case Form::Product: {
        std::vector<Ex> top, bottom;
        Rational c = 1;
        for (Ex f : e->args) {
            if (f->isNumber()) c = f->number;
            else if (f->form == Form::Power && f->args[1]->isNumber() && f->args[1]->number.n < 0) bottom.push_back(power(f, num(-1)));
            else top.push_back(f);
        }
        // 1/(1 - x^2) instead of -1/(x^2 - 1)
        for (std::vector<Ex>* side : {&bottom, &top}) for (Ex& f : *side)
            if (c.n < 0 && f->form == Form::Sum && std::any_of(f->args.begin(), f->args.end(), [](Ex t) { return coefficient(t).n < 0; })) { f = negative(f); c = -c; }
        if (c.d > 20000) for (Ex& f : top) if (f->form == Form::Sum) {      // 0.5 (1.2 x + 3) as 0.6 x + 1.5
            std::vector<Ex> t;
            for (Ex a : f->args) t.push_back(times(num(c), a));
            f = add(t); c = 1;
            break;
        }
        std::string sign = c.n < 0 ? "-" : "";
        if (c.d > 20000) if (const std::string text = decimal(c); !text.empty()) {
            if (top.empty() && bottom.empty()) return text;
            c = Rational(1);
            append(sign, text[0] == '-' ? text.substr(1) : text);
            if (top.empty() || !bottom.empty()) sign += "\\cdot ";
        }
        const int64_t n = std::abs(c.n);
        if (n != 1) top.insert(top.begin(), num(n));
        if (c.d != 1) bottom.insert(bottom.begin(), num(c.d));
        auto side = [](std::vector<Ex> f) {
            std::string number;
            if (!f.empty() && f[0]->isNumber()) { number = std::to_string(f[0]->number.n); f.erase(f.begin()); if (f.size() == 1 && f[0]->form == Form::Sum) return number + brackets(write(f[0])); }
            append(number, writeProduct(f), true);
            return number.empty() ? std::string("1") : number;
        };
        return bottom.empty() ? sign + side(top) : sign + "\\frac{" + side(top) + "}{" + side(bottom) + "}";
    }
    case Form::Call: {
        if (e->name == "ln") {                         // ln|u/v|
            std::vector<Ex> parts;
            for (Ex f : e->args[0]->form == Form::Product ? e->args[0]->args : std::vector<Ex>{e->args[0]}) {
                const Ex b = f->form == Form::Power ? f->args[0] : f;
                if (b->isCall("abs")) parts.push_back(f == b ? b->args[0] : power(b->args[0], f->args[1])); else if (f->isNumber()) parts.push_back(f); else { parts.clear(); break; }
            }
            if (!parts.empty() && !(parts.size() == 1 && parts[0]->isNumber())) return "\\ln\\left|" + write(mul(parts)) + "\\right|";
        }
        std::string inside;
        for (Ex a : e->args) inside += (inside.empty() ? "" : ",") + write(a);
        if (e->name == "abs") return "\\left|" + inside + "\\right|";
        if (e->name == "cbrt") return "\\sqrt[3]{" + inside + "}";
        if (e->name == "fact") return (e->args[0]->form == Form::Symbol ? inside : brackets(inside)) + "!";
        if (e->name == "dirac") return "\\delta" + brackets(inside);
        if (e->name == "zeta") return "\\zeta" + brackets(inside);
        if (e->name == "lambertw" && e->args.size() == 2 && e->args[0]->isNumber()) return "\\operatorname{lambertw}" + brackets(inside);
        if (e->name == "kronecker") return "\\delta\\begin{bmatrix}" + inside + "\\end{bmatrix}";
        static const std::set<std::string> latex = {"sin", "cos", "tan", "sinh", "cosh", "tanh", "ln", "min", "max", "arg"};
        if (e->name == "asin" || e->name == "acos" || e->name == "atan") return "\\arc" + e->name.substr(1) + brackets(inside);
        return (latex.count(e->name) ? "\\" + e->name : "\\operatorname{" + e->name + "}") + brackets(inside);
    }
    case Form::Loop: {
        const std::string index = name(e->name);
        std::string body = write(e->args[2]);
        if (e->args[2]->form == Form::Sum) body = brackets(body);
        if (std::strchr("bpm", e->op)) return "\\lim_{" + index + "\\to " + write(e->args[0]) + (e->op == 'p' ? "^{+}" : e->op == 'm' ? "^{-}" : "") + "}" + body;
        if (e->op == 'S') { std::string out = "\\int_{" + write(e->args[0]) + "}^{" + write(e->args[1]) + "}" + body; append(out, "d" + index); return out; }
        return (e->op == '+' ? "\\sum_{" : "\\prod_{") + index + "=" + write(e->args[0]) + "}^{" + write(e->args[1]) + "}" + body;
    }
    case Form::Compare: {
        const Ex a = e->args[0], b = e->args[1];
        if (e->op == '&') {                            // 0 < x and x < 5 is 0 < x < 5
            const std::string first = write(a), second = write(b), middle = b->form == Form::Compare ? write(b->args[0]) : "";
            const bool chain = first.size() >= middle.size() && first.compare(first.size() - middle.size(), middle.size(), middle) == 0;
            return chain ? first + second.substr(middle.size()) : first + "," + second;
        }
        return write(a) + (e->op == 'L' ? "\\le " : e->op == 'G' ? "\\ge " : std::string(1, e->op)) + write(b);
    }
    default: {
        const std::string condition = write(e->args[0]);
        if (e->args[2]->form == Form::Undefined) {
            const std::string value = write(e->args[1]);
            return (e->args[1]->form == Form::Sum ? brackets(value) : value) + "\\left\\{" + condition + "\\right\\}";
        }
        std::string out = "\\left\\{" + condition + ":" + write(e->args[1]);
        Ex rest = e->args[2];
        for (; rest->form == Form::Choose; rest = rest->args[2]) out += "," + write(rest->args[0]) + ":" + write(rest->args[1]);
        if (rest->form != Form::Undefined) out += "," + write(rest);
        return out + "\\right\\}";
    }
    }
}

} // namespace

std::string termText(Ex e) { return write(e); }
