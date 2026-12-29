// What the program uses of the exact mathematics: an expression without its derivatives and integrals, the formula of an integral with
// limits, and the shortest way to write an answer. The integrals are in integrals.cpp
#include "algebra/symbolic.h"
#include "algebra/integrals.h"
#include "algebra/facts.h"
#include "algebra/impulses.h"
#include "algebra/transforms.h"
#include "base/background.h"

#ifdef _MSC_VER
#include <intrin.h>
#endif
#include <algorithm>
#include <cmath>
#include <complex>
#include <mutex>
#include <numeric>
#include <tuple>

using namespace integrals;

// For impulses.cpp
Ex exponentialsOf(Ex e, const std::function<bool(Ex)>& which) { return asExponentials(e, which); }
Ex wavesOf(Ex e) { return singleWaves(e); }
static Ex solved(Integrator& integrator, Ex body, const std::string& x, Ex first, Ex last, const Values& values);
Ex integralOf(Ex body, const std::string& x, Ex first, Ex last) {
    Integrator integrator(valuesNow());
    return solved(integrator, body, x, first, last, valuesNow());
}
void partsOf(Ex e, Ex& real, Ex& imaginary) { sides(e, real, imaginary); }

// ------------------------------------------------------------------ What the program uses

static bool isLimit(const NodePtr& n) { return (n->type == Node::Type::Transform || n->type == Node::Type::Loop) && n->op && std::strchr("bpm", n->op); }
static bool isSeries(const NodePtr& n) { return n->type == Node::Type::Loop && (n->op == '+' || n->op == '*') && (isEndless(n->args[0]) || isEndless(n->args[1])); }
bool isWholeAnswer(const NodePtr& n) { return isLimit(n) || isSeries(n); }
bool hasLongSum(const NodePtr& n) {
    if (n->type == Node::Type::Loop && (n->op == '+' || n->op == '*') && !isSeries(n)) {
        const bool numbers = n->args[0]->type == Node::Type::Number && n->args[1]->type == Node::Type::Number;
        return !numbers || n->args[1]->value - n->args[0]->value >= 12;
    }
    return std::any_of(n->args.begin(), n->args.end(), hasLongSum);
}

bool hasCalculus(const NodePtr& node, const Functions& functions) {
    std::set<std::string> seen;
    std::function<bool(const NodePtr&)> look = [&](const NodePtr& n) {
        if (n->type == Node::Type::Derivative || n->type == Node::Type::Antiderivative || n->type == Node::Type::Transform || (n->type == Node::Type::Loop && n->op == 'S') || isLimit(n) || isSeries(n)) return true;
        if (n->type == Node::Type::UserCall && seen.insert(n->name).second)
            if (const auto f = functions.find(n->name); f != functions.end() && f->second.body && look(f->second.body)) return true;
        return std::any_of(n->args.begin(), n->args.end(), look);
    };
    return look(node);
}

bool holds(const Assumptions& assumptions, const Values& values) {
    for (const auto& [node, sign] : assumptions) {
        std::set<std::string> names;
        collectVariables(node, names);
        if (!std::all_of(names.begin(), names.end(), [&](const std::string& n) { return values.count(n) > 0; })) continue;
        const Value v = compute(node, values, {});
        const int now = std::fabs(v.im) > 1e-9 || !(std::fabs(v.re) > 1e-12) ? 0 : v.re > 0 ? 1 : -1;
        if (now != sign) return false;
    }
    return true;
}

void signsOf(const Algebra& algebra, Assumptions& out) {
    for (const std::string& name : algebra.fixed) {
        const auto it = algebra.values.find(name);
        if (it == algebra.values.end()) continue;
        const auto make = [](double v) { return makeNode(Node::Type::Number, "", {}, 0, v); };
        const NodePtr n = makeNode(Node::Type::Variable, name, {});
        const double v = it->second.re, size = v == 0 ? 1 : std::fabs(v);
        // (name - v)/size is between -1e-9 and 1e-9
        for (const int s : {1, -1}) out.push_back({makeNode(Node::Type::Binary, "", {makeNode(Node::Type::Binary, "", {n, make(v - s * 1e-9 * size)}, '-'), make(size)}, '/'), s});
    }
    for (const auto& [e, sign] : algebra.assumed) {
        std::set<std::string> names;
        const NodePtr n = toNode(e);
        collectVariables(n, names);
        if (!names.empty() && std::all_of(names.begin(), names.end(), [&](const std::string& s) { return algebra.values.count(s) > 0; })) out.push_back({n, sign});
    }
}

// e^(ju) + e^(-ju) = 2 cos(u)
Ex integrals::withoutExponentials(Ex e) {
    if (e->form == Form::Power && e->args[0] == constantE() && e->args[1]->unit) {
        std::vector<Ex> real, phase;
        const Ex u = expand(e->args[1]);
        for (Ex t : u->form == Form::Sum ? u->args : std::vector<Ex>{u}) { if (!t->unit) { real.push_back(t); continue; } const Ex p = over(t, unitJ()); if (p->unit) return e; phase.push_back(p); }
        const Ex p = add(phase);
        return times(exponential(add(real)), plus(call("cos", {p}), times(unitJ(), call("sin", {p}))));
    }
    return rebuild(e, withoutExponentials);
}

// sin(u)^2 + cos(u)^2 = 1, in all the sums
static Ex joinedSquares(Ex e) {
    e = rebuild(e, joinedSquares);
    if (e->form != Form::Sum) return e;
    std::set<Ex> angles, both;
    const std::function<void(Ex)> look = [&](Ex a) {
        if (a->form == Form::Power && a->args[1]->isNumber() && a->args[1]->number.integer() && a->args[1]->number.n >= 2 && (a->args[0]->isCall("sin") || a->args[0]->isCall("cos"))) angles.insert(a->args[0]->args[0]);
        if (a->form == Form::Sum || a->form == Form::Product || a->form == Form::Power) for (Ex b : a->args) look(b);
    };
    look(e);
    if (angles.size() > 6 || sizeOf(e) > 800) return e;
    for (int pass = 0; pass < 2; pass++) for (Ex u : angles) for (const char* f : {"sin", "cos"}) {
        const Ex a = power(call(f, {u}), num(2)), b = power(call(f[0] == 's' ? "cos" : "sin", {u}), num(2));
        const Ex other = expand(substitute(expand(e), a, minus(num(1), b)));
        if (sizeOf(other) < sizeOf(e)) e = other;
        if (e->form != Form::Sum) return e;
    }
    return e;
}

// e^(u^2) (1 - erf(u)) is a very large number by one that is rounded to 0, so with u = 7 it already has no good digit.
// With erf(u) = 1 - e^(-u^2) erfcx(u) or erf(u) = e^(-u^2) erfcx(-u) - 1, the large parts cancel here and not in the result
static Ex withoutLargeParts(Ex e) {
    if (e->form == Form::Choose) return rebuild(e, withoutLargeParts);
    std::vector<Ex> calls;
    const std::function<void(Ex)> search = [&](Ex a) { if (a->isCall("erf") && std::find(calls.begin(), calls.end(), a) == calls.end()) calls.push_back(a); for (Ex b : a->args) search(b); };
    search(e);
    if (calls.empty() || calls.size() > 4 || sizeOf(e) > 900) return e;
    const Ex flat = expand(e);
    const std::vector<Ex> terms = flat->form == Form::Sum ? flat->args : std::vector<Ex>{flat};
    const auto exponentOf = [](Ex term) {
        Ex out = num(0);
        for (Ex f : term->form == Form::Product ? term->args : std::vector<Ex>{term}) if (f->form == Form::Power && f->args[0] == constantE()) out = plus(out, f->args[1]); else if (f == constantE()) out = plus(out, num(1));
        return expand(out);
    };
    for (unsigned signs = 0; signs < 1u << calls.size(); signs++) {
        std::vector<Ex> out, large;
        for (Ex term : terms) {
            const std::vector<Ex> factors = term->form == Form::Product ? term->args : std::vector<Ex>{term};
            Ex one = nullptr;
            // The same term, with its exponent expanded: ((s + 1)/2)^2 - s^2/4 can be a number
            if (const Ex had = exponentOf(term); !had->is(0)) {
                std::vector<Ex> others{exponential(had)};
                for (Ex f : factors) if (f != constantE() && !(f->form == Form::Power && f->args[0] == constantE())) others.push_back(f);
                one = mul(others);
            }
            for (size_t i = 0; i < calls.size(); i++) {
                if (std::find(factors.begin(), factors.end(), calls[i]) == factors.end()) continue;
                const Ex u = expand(calls[i]->args[0]), had = exponentOf(term), left = expand(minus(had, expand(times(u, u))));
                if (had->isNumber() ? !left->isNumber() || had->number.value() <= 0 || left->number.value() >= had->number.value() : !left->isNumber() && sizeOf(left) >= sizeOf(had)) continue;
                std::vector<Ex> others;
                for (Ex f : factors) if (f != calls[i] && f != constantE() && !(f->form == Form::Power && f->args[0] == constantE())) others.push_back(f);
                const Ex c = mul(others), sign = num(signs >> i & 1 ? -1 : 1);
                large.push_back(had);
                one = minus(mul({sign, c, exponential(had)}), mul({sign, c, exponential(left), call("erfcx", {expand(times(sign, u))})}));
                break;
            }
            out.push_back(one ? one : term);
        }
        if (large.empty()) return e;
        const Ex r = expand(add(out));
        const std::vector<Ex> now = r->form == Form::Sum ? r->args : std::vector<Ex>{r};
        if (std::none_of(now.begin(), now.end(), [&](Ex t) { return std::find(large.begin(), large.end(), exponentOf(t)) != large.end(); })) return r;
    }
    return e;
}

static Ex shortest(Ex e) {
    try { e = withoutLargeParts(e); } catch (const AlgebraError&) {}
    // With decimals, only one fraction for all is not shorter
    const std::function<bool(Ex)> decimals = [&](Ex a) { return (a->isNumber() && a->number.d > 20000) || std::any_of(a->args.begin(), a->args.end(), decimals); };
    if (decimals(e)) return e;
    std::vector<Ex> forms{e, expand(e)};
    if (const Ex joined = joinedSquares(e); joined != e) { forms.push_back(joined); forms.push_back(expand(joined)); }
    if (e->unit) { forms.push_back(expand(withoutExponentials(e))); }
    for (size_t i = 0, n = forms.size(); i < n; i++) forms.push_back(together(forms[i]));
    return *std::min_element(forms.begin(), forms.end(), [](Ex a, Ex b) { return sizeOf(a) < sizeOf(b); });
}

// 1/n in a sum that includes n = 0. The integral of that term has another formula, so this one would be wrong
static bool singularTerm(const NodePtr& n, const Values& known) {
    if (n->type == Node::Type::Loop && (n->op == '+' || n->op == '*') && !isSeries(n)) {
        const auto limit = [&](const NodePtr& a, double unknown) {
            try { const Value v = compute(a, known, {}); return std::isfinite(v.re) ? std::clamp(v.re, -20.0, 20.0) : unknown; } catch (const ExpressionError&) { return unknown; }
        };
        std::set<std::string> names;
        collectVariables(n, names);
        Values v = known;
        for (const std::string& name : names) if (!v.count(name)) v[name] = 0.7345;
        for (double i = std::ceil(limit(n->args[0], -20)), last = limit(n->args[1], 20); i <= last; i++) {
            v[n->name] = i;
            try { if (!finite(compute(n->args[2], v, {}))) return true; } catch (const ExpressionError&) { return true; }
        }
    }
    return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return singularTerm(a, known); });
}

// {a > 0} after an integral that only exists there
static Ex withConditions(Ex r, const Integrator& integrator) {
    for (Ex e : integrator.needed()) {
        Ex a = e;                                      // 1/(2a) > 0 is a > 0
        while (a->form == Form::Product || a->form == Form::Power) {
            Ex inside = nullptr;
            for (Ex f : a->args) if (!f->isNumber() || (a->form == Form::Product && f->number.n < 0)) inside = inside ? a : f;
            if (!inside || inside == a || inside->isNumber() || (a->form == Form::Power && !(a->args[1]->isNumber() && a->args[1]->number.integer() && a->args[1]->number.n % 2))) break;
            a = inside;
        }
        const bool always = a->form == Form::Power && a->args[1]->isNumber() && a->args[1]->number.integer() && a->args[1]->number.n % 2 == 0;
        if (!always) r = choose(compare('>', a, num(0)), r, undefined());
    }
    return r;
}

std::string theoremIn(const NodePtr& n) {
    if (n->type == Node::Type::Theorem && n->value == 1) return n->name;
    for (const NodePtr& a : n->args) { const std::string t = theoremIn(a); if (!t.empty()) return t; }
    return "";
}
static bool hasTheorem(const NodePtr& n) { return n->type == Node::Type::Theorem || std::any_of(n->args.begin(), n->args.end(), hasTheorem); }

// The integral of body, or null. The deltas go first
static Ex solved(Integrator& integrator, Ex body, const std::string& x, Ex first, Ex last, const Values& values) {
    const Sifted s = sift(body, x, first, last, values);
    const Ex rest = s.found ? s.rest : body;
    Ex r = s.found && rest->is(0) ? rest : first ? integrator.between(rest, x, first, last) : integrator.find(rest, x);
    if (r && !first && !rest->is(0) && (!integrator.correct(r, rest, x) || integrator.jumps(r, rest, x))) return nullptr;
    if (r && first && !rest->is(0)) r = withConditions(r, integrator);
    return r && s.found ? plus(s.value, r) : r;
}

static bool hasLoop(Ex e) { return e->form == Form::Loop || std::any_of(e->args.begin(), e->args.end(), hasLoop); }

Exact exactForm(const NodePtr& written, const Functions& functions, const Values& values, Assumptions& assumptions) {
    Exact out;
    NodePtr node = written;
    if (hasTheorem(node)) {
        const std::function<NodePtr(const NodePtr&)> chosen = [&](const NodePtr& n) -> NodePtr {
            if (n->type == Node::Type::Theorem) return rewrite(n->args[0], chosen);
            return n->type == Node::Type::Loop && n->args.size() > 3 ? n->args[3] : nullptr;
        };
        node = rewrite(withFormulas(node, functions, values, assumptions), chosen);
    }
    try {
        Algebra algebra;
        algebra.values = values;
        algebra.closed = true;
        out.constant = node->type == Node::Type::Antiderivative;
        const Ex e = fromNode(node, functions, [&](Ex body, const std::string& x, Ex first, Ex last) -> Ex {
            Integrator integrator(values);
            Ex r = nullptr;
            try { r = solved(integrator, body, x, first, last, values); }
            catch (const AlgebraError&) {}
            catch (const ExpressionError&) {}
            if (!r) out.partial = true;
            return r;
        });
        const Ex best = shortest(e);
        signsOf(algebra, assumptions);
        for (const std::string& note : algebra.notes) out.note += (out.note.empty() ? "" : ". ") + note;
        if (sizeOf(best) > 900) return out;
        // A sum that was not found has nothing new to say, and a very long formula does not help
        if (!hasCalculus(node, functions) && (sizeOf(best) > 60 || hasLoop(best))) return out;
        if (onlyNumbers(best) || singularTerm(toNode(best), values)) { out.partial = true; return out; }
        out.latex = termText(best);
        out.found = true;
    } catch (const AlgebraError&) {}
    catch (const ExpressionError&) {}
    return out;
}

// A formula of a sum without an end, compared with the sum. Where the numbers do not converge they say nothing
static bool sameSeries(const NodePtr& n, const NodePtr& formula, const Functions& functions, const Values& values) {
    std::set<std::string> names;
    collectVariables(n, names, &functions);
    int good = 0, bad = 0;
    for (int i = 0; i < 14 && good < 6; i++) {
        Values v = values;
        double u = 0.05 + 0.137 * i;
        for (const std::string& name : names) if (!v.count(name)) { v[name] = (i % 2 ? -1 : 1) * (i < 8 ? u : 3 * u); u = std::fmod(u * 1.618 + 0.21, 2); }
        try {
            const Value a = compute(n, v, functions);
            if (!finite(a)) { if (names.empty() || std::all_of(names.begin(), names.end(), [&](const std::string& name) { return values.count(name) > 0; })) return true; continue; }
            const Value b = compute(formula, v, functions);
            // One place alone can be a mistake of the numbers
            const bool wrong = finite(b) ? distance(a, b) > 2e-5 : !std::isnan(b.re);
            if (wrong && (++bad > 1 || names.empty())) return false;
            good += finite(b) && !wrong;
        } catch (const ExpressionError&) {}
        if (names.empty()) break;
    }
    return !bad || good > 3;
}

NodePtr withoutCalculus(const NodePtr& node, const Functions& functions, const Values& values, Assumptions& assumptions) {
    std::function<NodePtr(const NodePtr&)> change = [&](const NodePtr& n) -> NodePtr {
        if (isLimit(n) || isSeries(n)) {
            try {
                Algebra algebra;
                algebra.values = values;
                const Ex e = fromNode(n, functions, [&](Ex body, const std::string& x, Ex first, Ex last) -> Ex {
                    Integrator integrator(values);
                    try { return solved(integrator, body, x, first, last, values); } catch (const AlgebraError&) { return nullptr; }
                });
                if (isEndless(e) && n != node) throw ExpressionError(isLimit(n) ? "This limit is infinite, so nothing else can be calculated with it" : "This sum is infinite, so nothing else can be calculated with it");
                const NodePtr formula = toNode(sizeOf(e) > 900 ? e : shortest(e));
                if (isLimit(n) || isEndless(e) || sameSeries(n, formula, functions, values)) { signsOf(algebra, assumptions); return formula; }
            } catch (const AlgebraError&) {}
            auto copy = std::make_shared<Node>(*n);       // with numbers
            copy->type = Node::Type::Loop;
            for (NodePtr& a : copy->args) a = change(a);
            return copy;
        }
        if (n->type == Node::Type::Derivative || n->type == Node::Type::Antiderivative) {
            const bool integral = n->type == Node::Type::Antiderivative;
            try {
                Algebra algebra;
                algebra.values = values;
                const Ex e = fromNode(n, functions, [&](Ex body, const std::string& x, Ex first, Ex) -> Ex {
                    if (first) return nullptr;         // an integral with limits stays as it is
                    Integrator integrator(values);
                    return solved(integrator, body, x, nullptr, nullptr, values);
                });
                signsOf(algebra, assumptions);
                return toNode(e);
            } catch (const AlgebraError&) {
                throw ExpressionError(integral ? "No antiderivative was found with known functions. With limits, its value can be calculated" : "This derivative is too long to calculate");
            }
        }
        if (n->type == Node::Type::Transform) {
            try {
                Algebra algebra;
                algebra.values = values;
                const Ex e = fromNode(n, functions, [&](Ex body, const std::string& x, Ex first, Ex last) -> Ex {
                    Integrator integrator(values);
                    try { return solved(integrator, body, x, first, last, values); } catch (const AlgebraError&) { return nullptr; }
                });
                signsOf(algebra, assumptions);
                return toNode(sizeOf(e) > 900 ? e : shortest(e));
            } catch (const AlgebraError&) { throw ExpressionError("This transform is too long to calculate"); }
        }
        // An integral with deltas: they are taken out, because the numbers cannot see them
        if (n->type == Node::Type::Loop && n->op == 'S' && canHaveImpulses(n, functions)) {
            const bool written = mentionsImpulses(n, functions);
            bool found = false;
            try {
                Algebra algebra;
                algebra.values = values;
                const Ex e = fromNode(n, functions, [&](Ex body, const std::string& x, Ex first, Ex last) -> Ex {
                    if (!first) { Integrator integrator(values); return solved(integrator, body, x, first, last, values); }
                    const Sifted s = sift(body, x, first, last, values);
                    if (!s.found) return nullptr;
                    found = true;
                    return s.rest->is(0) ? s.value : plus(s.value, loopOf('S', x, first, last, s.rest));
                });
                if (found) { signsOf(algebra, assumptions); return toNode(e); }
            } catch (const AlgebraError&) { if (written) throw ExpressionError("This integral with a delta is too long to calculate"); }
            catch (const ExpressionError&) { if (written || found) throw; }
        }
        if (n->args.empty()) return n;
        auto copy = std::make_shared<Node>(*n);
        for (NodePtr& a : copy->args) a = change(a);
        return copy;
    };
    return change(node);
}

NodePtr formulaOf(const NodePtr& integral, const Functions& functions, const Values& values, Assumptions& assumptions) {
    try {
        Algebra algebra;
        algebra.values = values;
        const Ex e = fromNode(integral, functions, [&](Ex body, const std::string& x, Ex first, Ex last) -> Ex {
            Integrator integrator(values);
            Ex r = nullptr;
            try { r = first ? integrator.between(body, x, first, last) : integrator.find(body, x); } catch (const ExpressionError&) {}
            if (!r) throw AlgebraError("no formula");
            return first ? withConditions(r, integrator) : r;
        });
        const NodePtr out = toNode(withoutLargeParts(e));
        if (sizeOf(e) > 400 || singularTerm(out, values)) return nullptr;
        signsOf(algebra, assumptions);
        return out;
    } catch (const AlgebraError&) {}
    catch (const ExpressionError&) {}
    return nullptr;
}

NodePtr simplified(const NodePtr& node, const Functions& functions) {
    try {
        Algebra algebra;
        const Ex e = fromNode(node, functions, nullptr);
        return toNode(sizeOf(e) > 500 ? e : shortest(e));
    } catch (const AlgebraError&) {}
    catch (const ExpressionError&) {}
    return node;
}

NodePtr derivativeOf(const NodePtr& node, const std::string& name, const Functions& functions) {
    try {
        Algebra algebra;
        return toNode(differentiate(fromNode(node, functions, nullptr), name));
    } catch (const AlgebraError& e) { throw ExpressionError(std::string("This derivative cannot be calculated ")+e.what()); }
}

bool isZero(const NodePtr& node, const Functions& functions) {
    const NodePtr n = simplified(node, functions);
    if (n->type == Node::Type::Number) return n->value == 0;
    std::set<std::string> names;
    collectVariables(n, names);
    double v = 0.37;
    for (int i = 0; i < 12; i++) {
        Values at;
        for (const std::string& name : names) { v = std::fmod(v * 7.13 + 0.519, 3.1); at[name] = i % 3 == 2 ? -v : v + 0.05; }
        Value r;
        try { r = compute(n, at, functions); } catch (const ExpressionError&) { return false; }
        if (!(std::hypot(r.re, r.im) < 1e-10)) return false;
    }
    return true;
}

NodePtr antiderivativeOf(const NodePtr& node, const std::string& name, const Functions& functions) {
    Assumptions assumptions;
    const NodePtr n = makeNode(Node::Type::Antiderivative, name, {node});
    try { return withoutCalculus(n, functions, {}, assumptions); } catch (const ExpressionError&) { return nullptr; }
}

std::string latexOf(const NodePtr& node, const Functions& functions) {
    try {
        Algebra algebra;
        const Ex e = fromNode(node, functions, nullptr);
        const Ex best = sizeOf(e) > 500 ? e : shortest(e);
        return sizeOf(best) > 300 ? "" : termText(best);
    } catch (const AlgebraError&) {}
    catch (const ExpressionError&) {}
    return "";
}

static int depthOf(const NodePtr& n);           // integrals inside of integrals
// Also for negative values, very small ones and large ones, because the letters without a value can be x or y
static bool sameValues(const NodePtr& integral, const NodePtr& formula, const Functions& functions, const Values& known) {
    std::set<std::string> names;
    collectVariables(integral, names);
    std::vector<std::string> free;
    for (const std::string& n : names) if (!known.count(n)) free.push_back(n);
    const int COUNT = free.empty() ? 1 : depthOf(integral) > 2 ? 6 : depthOf(integral) > 1 ? 14 : 28;     // the ones with several integrals take longer
    std::vector<Value> a(COUNT), b(COUNT);
    std::vector<double> sizes;
    uint64_t seed = 88172645463325252ull;
    auto random = [&] { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; return (double)(seed >> 11) / 9007199254740992.0; };
    for (int i = 0; i < COUNT; i++) {
        Values v = known;
        for (const std::string& n : free) { const double size = std::exp(random() * 5.5 - 3); v[n] = random() < 0.5 ? -size : size; }      // from 0.05 to 12
        obey(v, { free.begin(), free.end() });
        try { a[i] = compute(integral, v, functions); } catch (const ExpressionError&) { a[i] = std::nan(""); }
        try { b[i] = compute(formula, v, functions); } catch (const ExpressionError&) { b[i] = std::nan(""); }
        if (finite(a[i])) sizes.push_back(std::hypot(a[i].re, a[i].im));
    }
    if (sizes.empty()) return false;
    std::nth_element(sizes.begin(), sizes.begin() + sizes.size() / 2, sizes.end());
    const double usual = sizes[sizes.size() / 2];
    int good = 0;
    for (int i = 0; i < COUNT; i++) {
        if (!finite(a[i]) || !finite(b[i])) continue;
        const double size = std::hypot(a[i].re, a[i].im);
        if (std::hypot(a[i].re - b[i].re, a[i].im - b[i].im) > 1e-6 * size + 1e-7 * usual) return false;
        good++;
    }
    return good * 4 >= COUNT || good == (int)sizes.size();
}

static bool hasIntegrals(const NodePtr& n) {
    if (n->type == Node::Type::Loop && n->op == 'S') return n->args.size() < 4 || hasIntegrals(n->args[3]);
    return std::any_of(n->args.begin(), n->args.end(), hasIntegrals);
}
// Integrals inside of integrals
static int depthOf(const NodePtr& n) {
    if (n->type == Node::Type::Loop && n->op == 'S' && n->args.size() > 3) return depthOf(n->args[3]);
    int most = 0;
    for (const NodePtr& a : n->args) most = std::max(most, depthOf(a));
    return most + (n->type == Node::Type::Loop && n->op == 'S');
}

// The integral as it is, or the way that a theorem gives. First one with a formula, and if there is none the one with
// fewer integrals. A theorem needs a function without holes in the region, so its value is compared with the first one
static NodePtr chooseTheorem(const NodePtr& n, const Functions& functions, const Values& values, Assumptions& assumptions) {
    std::vector<NodePtr> ways;
    std::vector<Assumptions> needs(n->args.size());
    for (size_t i = 0; i < n->args.size(); i++) ways.push_back(withFormulas(n->args[i], functions, values, needs[i]));
    std::vector<size_t> order(ways.size());
    std::iota(order.begin(), order.end(), 0);
    const auto cost = [&](size_t i) { return (hasIntegrals(ways[i]) ? 1000 * depthOf(ways[i]) : 0) + (i ? 1 : 0); };
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return cost(a) < cost(b); });
    std::vector<std::string> names{""};
    { std::string word; for (const char c : n->name + "|") if (c == '|') { names.push_back(word); word.clear(); } else word += c; }
    // The numbers of the first way decide, also when it has a formula: that one was already compared
    for (const size_t i : order) {
        if (i && !sameValues(ways[0], ways[i], functions, values)) continue;
        for (const size_t k : {(size_t)0, i}) assumptions.insert(assumptions.end(), needs[k].begin(), needs[k].end());
        return i ? makeNode(Node::Type::Theorem, names[i], {ways[i]}, 0, 1) : ways[0];
    }
    return ways[0];
}

// The same double integral in the other order, when the limits are numbers
static NodePtr otherOrder(const NodePtr& n) {
    const NodePtr& inner = n->args[2];
    if (inner->type != Node::Type::Loop || inner->op != 'S') return nullptr;
    std::set<std::string> names;
    for (const int i : {0, 1}) collectVariables(inner->args[i], names);
    if (names.count(n->name) || inner->name == n->name) return nullptr;
    names.clear();
    for (const int i : {0, 1}) collectVariables(n->args[i], names);
    if (names.count(inner->name)) return nullptr;
    return makeNode(Node::Type::Loop, inner->name, {inner->args[0], inner->args[1], makeNode(Node::Type::Loop, n->name, {n->args[0], n->args[1], inner->args[2]}, 'S')}, 'S');
}

// int_0^x u(q) h(x - q) dq where u has pulses that repeat: the product of both transforms of Laplace. Null when there is no formula
static NodePtr convolutionFormula(const NodePtr& n, const Functions& functions, const Values& values, Assumptions& assumptions) {
    const NodePtr &first = n->args[0], &last = n->args[1];
    if (first->type != Node::Type::Number || first->value != 0 || last->type != Node::Type::Variable || values.count(last->name)) return nullptr;
    NodePtr formula;
    double period = 0;
    try {
        Algebra algebra;
        algebra.values = values;
        const Ex e = fromNode(n, functions, [&](Ex body, const std::string& x, Ex from, Ex to) -> Ex {
            if (!from) throw AlgebraError("no formula");
            const std::function<void(Ex)> look = [&](Ex a) {
                if (a->isCall("mod") && has(a->args[0], x) && !has(a->args[1], x)) { const Value v = compute(toNode(a->args[1]), values, {}); if (v.im == 0) period = std::fabs(v.re); }
                for (Ex b : a->args) look(b);
            };
            look(body);
            if (!(period > 0)) throw AlgebraError("no formula");
            const Ex F = transformOf('L', loopOf('S', x, from, to, body), to->name, symbol("s'"), nullptr);
            const auto open = [](Ex f) { const std::function<bool(Ex)> in = [&](Ex a) { return (a->form == Form::Loop && a->op != '+') || std::any_of(a->args.begin(), a->args.end(), in); }; return in(f); };
            if (!F || open(F)) throw AlgebraError("no formula");
            const Ex f = transformOf('l', F, "s'", to, nullptr);
            if (!f || open(f)) throw AlgebraError("no formula");
            return f;
        });
        if (sizeOf(e) > 900) return nullptr;
        signsOf(algebra, assumptions);
        formula = toNode(e);
    } catch (const AlgebraError&) { return nullptr; }
    catch (const ExpressionError&) { return nullptr; }
    // The first periods, where the numerical integral has few jumps
    double worst = 0, size = 0;
    for (const double k : {0.23, 0.61, 1.37, 2.71, 4.19}) {
        Values v = values;
        v[last->name] = k * period;
        const double a = evaluate(n, v, functions), b = evaluate(formula, v, functions);
        if (!std::isfinite(a) || !std::isfinite(b)) return nullptr;
        worst = std::max(worst, std::fabs(a - b)); size = std::max(size, std::fabs(a));
    }
    if (!(size > 0) || worst > 5e-3 * size) return nullptr;
    // Before 0 the transform does not know the function
    return makeNode(Node::Type::Choose, "", {makeNode(Node::Type::Compare, "", {last, first}, 'G'), formula, makeNode(Node::Type::Number, "", {}, 0, std::nan(""))});
}

NodePtr withFormulas(const NodePtr& node, const Functions& functions, const Values& values, Assumptions& assumptions) {
    return rewrite(node, [&](const NodePtr& n) -> NodePtr {
        if (n->type == Node::Type::Theorem && n->value == 0) return chooseTheorem(n, functions, values, assumptions);
        if (n->type != Node::Type::Loop || n->op != 'S' || n->args.size() != 3) return nullptr;
        Assumptions own;
        NodePtr formula = formulaOf(n, functions, values, own);
        if (!formula) if (const NodePtr other = otherOrder(n)) { own.clear(); formula = formulaOf(other, functions, values, own); }
        if (!formula || !sameValues(n, formula, functions, values)) {
            own.clear();
            formula = convolutionFormula(n, functions, values, own);
            if (!formula) return nullptr;            // but the ones inside can have it
            assumptions.insert(assumptions.end(), own.begin(), own.end());
            return formula;                          // in place of the integral: with many jumps the formula is the one that is exact
        }
        assumptions.insert(assumptions.end(), own.begin(), own.end());
        auto copy = std::make_shared<Node>(*n);
        copy->args.push_back(formula);
        return copy;
    });
}
