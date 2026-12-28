// Differential equations: each kind has its method, and every answer is put back in its equation before it is given. See ode.h
#include "algebra/ode.h"
#include "base/background.h"
#include "algebra/facts.h"
#include "algebra/limit.h"
#include "algebra/solve.h"
#include "algebra/transforms.h"

#include <algorithm>
#include <cmath>
#include <functional>

using List = std::vector<Ex>;

Ex integralOf(Ex body, const std::string& x, Ex first, Ex last);       // in symbolic.cpp
void partsOf(Ex e, Ex& real, Ex& imaginary);
Ex wavesOf(Ex e);

namespace {

const char* const NO_FORMULA = "The program knows no formula for this equation. The tab Equations solves it with numbers";

List termsIn(Ex e) { return e->form == Form::Sum ? e->args : List{e}; }
List factorsIn(Ex e) { return e->form == Form::Product ? e->args : List{e}; }
Ex shorter(Ex e) {
    if (e->isNumber() || sizeOf(e) < 3) return e;
    Ex best = e;
    for (int i = 0; i < 2; i++) try { const Ex o = i ? together(expand(e)) : expand(e); if (sizeOf(o) < sizeOf(best)) best = o; } catch (const AlgebraError&) {}
    return best;
}
bool hasLoop(Ex e) { return e->form == Form::Loop || std::any_of(e->args.begin(), e->args.end(), hasLoop); }
bool hasCall(Ex e, std::initializer_list<const char*> names) { return std::any_of(names.begin(), names.end(), [&](const char* n) { return e->isCall(n); }) || std::any_of(e->args.begin(), e->args.end(), [&](Ex a) { return hasCall(a, names); }); }

Values randomValues(const std::set<std::string>& names, int which) {
    Values v;
    std::set<std::string> free;
    for (const std::string& n : names) {
        const uint64_t h = (std::hash<std::string>()(n) * 31 + (uint64_t)(which + 1) * 2654435761ull) * 0x9E3779B97F4A7C15ull;
        const auto it = valuesNow().find(n);
        if (it != valuesNow().end()) v[n] = it->second; else { v[n] = 0.2 + 1.7 * (double)(h >> 40) / 16777216.0; free.insert(n); }
    }
    if (hasFacts()) obey(v, free);
    return v;
}
bool nothing(Ex e) {
    if (e->is(0)) return true;
    if (e->isNumber()) return false;
    try { if (expand(e)->is(0)) return true; } catch (const AlgebraError&) {}
    std::set<std::string> names;
    collectVariables(toNode(e), names);
    int good = 0;
    for (int i = 0; i < 16 && good < 5; i++) {
        const Values v = randomValues(names, i);
        const Value r = valueOf(e, v);
        if (!std::isfinite(r.re) || !std::isfinite(r.im)) continue;
        double size = 1e-9;
        for (Ex t : termsIn(e)) { const Value a = valueOf(t, v); if (std::isfinite(a.re)) size = std::max(size, std::hypot(a.re, a.im)); }
        if (std::hypot(r.re, r.im) > 1e-9 * size) return false;
        good++;
    }
    return good > 2;
}
std::string prime(const std::string& f, int order) { return f + std::string(order, '\''); }

class OdeSolver {
public:
    explicit OdeSolver(const OdeProblem& p) : p_(p), t_(p.t), T_(symbol(p.t)) {
        for (Ex z : p.zeros) { collectVariables(toNode(z), names_); }
        for (const auto& c : p.conditions) { collectVariables(toNode(c.at), names_); collectVariables(toNode(c.value), names_); }
    }

    OdeAnswer go() {
        if (p_.functions.size() != p_.zeros.size()) throw ExpressionError("dsolve needs one equation for each function: there are " + std::to_string(p_.zeros.size()) + " and " + std::to_string(p_.functions.size()));
        if (p_.functions.size() > 1) return checked(system());
        const Ex z = p_.zeros[0];
        const std::string& y = p_.functions[0];
        order_ = orderOf(z, y);
        if (order_ == 0) throw ExpressionError("dsolve needs an equation with a derivative, such as y' or y''");
        if ((int)p_.conditions.size() > order_) throw ExpressionError("An equation of order " + std::to_string(order_) + " needs only " + std::to_string(order_) + (order_ == 1 ? " condition" : " conditions"));
        using Method = OdeAnswer (OdeSolver::*)(Ex, const std::string&);
        for (const Method m : {&OdeSolver::linear, &OdeSolver::separable, &OdeSolver::bernoulli, &OdeSolver::quotient, &OdeSolver::reduced}) {
            try {
                const OdeAnswer a = (this->*m)(z, y);
                if (!a.functions.empty() || a.relation) return checked(a);
            } catch (const AlgebraError&) {}
        }
        throw ExpressionError(NO_FORMULA);
    }

private:
    const OdeProblem p_;
    const std::string t_;
    const Ex T_;
    std::set<std::string> names_;
    int order_ = 0, constants_ = 0;

    Ex d(Ex e, int n = 1) const { for (int i = 0; i < n; i++) e = differentiate(e, t_); return e; }
    bool in(Ex e) const { return has(e, t_); }
    static int orderOf(Ex z, const std::string& y) { int n = 0; for (int k = 1; k < 9; k++) if (has(z, prime(y, k))) n = k; return n; }
    std::string constantName() { std::string n; do n = "C_" + std::to_string(++constants_); while (names_.count(n)); return n; }
    Ex integral(Ex f, const std::string& x) const {
        if (f->is(0)) return f;
        const Ex r = integralOf(shorter(f), x, nullptr, nullptr);
        if (!r || hasLoop(r)) throw AlgebraError("no integral");
        return r;
    }
    // ln|u| as ln(u): the sign goes to the constant
    static Ex withoutAbs(Ex e) {
        if (e->isCall("ln") && e->args[0]->isCall("abs") && !e->args[0]->unit) return ln(withoutAbs(e->args[0]->args[0]));
        return e->args.empty() ? e : rebuild(e, withoutAbs);
    }

    // ------------------------------------------------------ Is it an answer

    OdeAnswer checked(OdeAnswer a) const {
        if (a.functions.empty()) return a;
        const auto fits = [&](const List& f) {
            for (Ex z : p_.zeros) {
                for (size_t i = 0; i < f.size(); i++) for (int k = 8; k >= 0; k--) if (has(z, prime(p_.functions[i], k))) z = substitute(z, symbol(prime(p_.functions[i], k)), d(f[i], k));
                std::set<std::string> names;
                const NodePtr n = toNode(z);
                collectVariables(n, names);
                int good = 0;
                for (int i = 0; i < 30 && good < 6; i++) {
                    const Values v = randomValues(names, i + 3);
                    const Value r = valueOf(z, v);
                    if (!std::isfinite(r.re)) continue;
                    double size = 1e-6;
                    for (Ex t : termsIn(z)) { const Value b = valueOf(t, v); if (std::isfinite(b.re)) size = std::max(size, std::hypot(b.re, b.im)); }
                    if (std::hypot(r.re, r.im) > 1e-7 * size) return false;
                    good++;
                }
                if (good < 2) return false;
            }
            for (const auto& c : p_.conditions) {
                const Ex g = d(f[c.function], c.order);
                std::set<std::string> names;
                collectVariables(toNode(g), names); collectVariables(toNode(c.at), names); collectVariables(toNode(c.value), names);
                names.erase(t_);
                int good = 0;
                for (int i = 0; i < 12 && good < 3; i++) {
                    Values v = randomValues(names, i);
                    const Value at = valueOf(c.at, v), value = valueOf(c.value, v);
                    // The side where time goes, because a switch can be there
                    v[t_] = at.re + 1e-9 * (1 + std::fabs(at.re));
                    const Value r = valueOf(g, v);
                    if (!std::isfinite(r.re) || !std::isfinite(value.re)) continue;
                    if (std::hypot(r.re - value.re, r.im - value.im) > 1e-5 * (1 + std::fabs(value.re))) return false;
                    good++;
                }
                if (!good) return false;
            }
            return true;
        };
        std::vector<List> all{a.functions};
        all.insert(all.end(), a.others.begin(), a.others.end());
        std::vector<List> right;
        for (const List& f : all) if (fits(f)) right.push_back(f);
        if (right.empty()) { if (a.relation) { a.functions.clear(); a.others.clear(); return a; } throw ExpressionError(NO_FORMULA); }
        a.functions = right[0];
        a.others.assign(right.begin() + 1, right.end());
        return a;
    }

    // ------------------------------------------------------ The conditions

    // y = particular + C_1 b_1 + C_2 b_2...
    void withConditions(OdeAnswer& a, Ex particular, const List& basis) {
        std::vector<std::string> names;
        List t{particular};
        for (size_t i = 0; i < basis.size(); i++) { names.push_back("C'" + std::to_string(i)); t.push_back(times(symbol(names[i]), basis[i])); }
        Ex y = add(t);
        if (!p_.conditions.empty()) {
            List zeros;
            for (const auto& c : p_.conditions) zeros.push_back(shorter(minus(substitute(d(y, c.order), T_, c.at), c.value)));
            const Solved s = solveEquations(zeros, names);
            if (s.answers.size() != 1 || s.answers[0].exact.empty()) throw ExpressionError("No function obeys all of these conditions, or many of them do");
            for (size_t i = 0; i < names.size(); i++) y = substitute(y, symbol(names[i]), s.answers[0].exact[i]);
            particular = y;
        }
        for (const std::string& n : names) if (has(y, n)) { const std::string c = constantName(); a.constants.push_back(c); y = substitute(y, symbol(n), symbol(c)); }
        a.functions = {collected(y, basis)};
    }
    // The terms with the same exponential or wave together: (t + 1) e^(-t)
    Ex collected(Ex y, const List&) const {
        const Ex open = expand(y);
        std::vector<std::pair<Ex, List>> groups;
        for (Ex a : termsIn(open)) {
            List core, rest;
            for (Ex f : factorsIn(a)) (in(f) && !(f == T_ || (f->form == Form::Power && f->args[0] == T_ && f->args[1]->isNumber())) ? core : rest).push_back(f);
            const Ex k = mul(core);
            const auto it = std::find_if(groups.begin(), groups.end(), [&](const auto& g) { return g.first == k; });
            if (it == groups.end()) groups.push_back({k, {mul(rest)}}); else it->second.push_back(mul(rest));
        }
        List t;
        for (const auto& [k, c] : groups) t.push_back(times(shorter(add(c)), k));
        const Ex r = add(t);
        return sizeOf(r) <= sizeOf(y) + 6 ? r : y;
    }

    // ------------------------------------------------------ Linear equations

    OdeAnswer linear(Ex z, const std::string& y) {
        List k;                                        // of y, y', y''...
        for (int i = 0; i <= order_; i++) k.push_back(shorter(differentiate(z, prime(y, i))));
        for (Ex c : k) for (int i = 0; i <= order_; i++) if (has(c, prime(y, i))) return {};
        Ex f = z;
        for (int i = order_; i >= 0; i--) f = substitute(f, symbol(prime(y, i)), num(0));
        f = shorter(negative(f));
        if (nothing(k[order_])) throw ExpressionError(NO_FORMULA);
        if (std::none_of(k.begin(), k.end(), [&](Ex c) { return in(c); })) return constant(k, f);
        if (order_ == 1) return firstLinear(k, f);
        return euler(k, f);
    }

    // a y' + b y = f, where a and b are functions of t
    OdeAnswer firstLinear(const List& k, Ex f) {
        const Ex p = shorter(over(k[0], k[1]));
        const Ex m = exponential(withoutAbs(integral(p, t_)));               // the integrating factor
        const Ex inside = shorter(over(times(m, f), k[1]));
        OdeAnswer a;
        a.method = "Linear of first order. Both sides are multiplied by " + plainText(m);
        withConditions(a, shorter(over(integral(inside, t_), m)), {shorter(power(m, num(-1)))});
        return a;
    }

    struct Root { Ex re, im; int times; };             // im: null when it is real. If not, there is also the one with -im
    std::vector<Root> rootsOf(const List& k) {
        std::vector<Root> out;
        if (k.size() == 2) return {{shorter(negative(over(k[0], k[1]))), nullptr, 1}};
        if (k.size() == 3) {
            const Ex D = shorter(minus(power(k[1], num(2)), mul({num(4), k[0], k[2]}))), twice = times(num(2), k[2]), middle = shorter(negative(over(k[1], twice)));
            const int s = D->is(0) || nothing(D) ? 0 : signOf(D) < 0 ? -1 : 1;      // when nobody knows it, two exponentials are always true
            if (s == 0) return {{middle, nullptr, 2}};
            const Ex square = squareRoot(s > 0 ? D : expand(negative(D)));
            const Ex half = shorter(over(square ? square : root(s > 0 ? D : expand(negative(D))), twice));
            if (s < 0) return {{middle, signOf(half) < 0 ? negative(half) : half, 1}};
            return {{shorter(plus(middle, half)), nullptr, 1}, {shorter(minus(middle, half)), nullptr, 1}};
        }
        const std::string r = "r'";
        List t;
        for (size_t i = 0; i < k.size(); i++) t.push_back(times(k[i], power(symbol(r), num((int64_t)i))));
        const Ex f = add(t);
        bool all = true;
        const List found = exactRoots(f, r, all);
        int count = 0;
        for (Ex e : found) {
            Ex re, im;
            partsOf(e, re, im);
            re = shorter(re); im = shorter(im);
            const bool real = nothing(im);
            if (!real && signOf(im) < 0) continue;
            int n = 1;
            for (Ex g = differentiate(f, r); n < (int)k.size() && nothing(substitute(g, symbol(r), e)); g = differentiate(g, r)) n++;
            out.push_back({re, real ? nullptr : im, n});
            count += real ? n : 2 * n;
        }
        if (count != (int)k.size() - 1) throw ExpressionError("The characteristic polynomial of this equation has no roots with a formula. The tab Equations solves it with numbers");
        return out;
    }

    OdeAnswer constant(const List& k, Ex f) {
        OdeAnswer a;
        const std::vector<Root> roots = rootsOf(k);
        for (const Root& r : roots) for (int i = 0; i < r.times; i++) {
            if (!r.im) { a.roots.push_back(r.re); continue; }
            a.roots.push_back(plus(r.re, times(r.im, unitJ()))); a.roots.push_back(minus(r.re, times(r.im, unitJ())));
        }
        const Ex start = p_.conditions.empty() ? num(0) : p_.conditions[0].at;
        const Ex S = minus(T_, start);
        List basis;
        for (const Root& r : roots) for (int i = 0; i < r.times; i++) {
            const Ex e = times(power(S, num(i)), exponential(times(r.re, S)));
            if (!r.im) { basis.push_back(e); continue; }
            basis.push_back(times(e, call("cos", {times(r.im, S)}))); basis.push_back(times(e, call("sin", {times(r.im, S)})));
        }
        a.method = "Linear with constant numbers";
        if (hasCall(f, {"step", "dirac", "rect", "sign", "mod", "abs", "floor"}) || f->form == Form::Choose) return switched(k, f, a);
        const Ex particular = f->is(0) ? f : sameFamily(k, f, roots) ? sameFamily(k, f, roots) : variation(k, f, basis);
        withConditions(a, particular, basis);
        if (!f->is(0) && !p_.conditions.empty() && a.constants.empty()) {
            const Ex natural = shorter(minus(a.functions[0], particular));
            if (!nothing(natural)) { a.natural = collected(natural, basis); a.forced = shorter(particular); }
        }
        return a;
    }

    // With a function of the family of f: polynomials by exponentials by waves
    Ex sameFamily(const List& k, Ex f, const std::vector<Root>& roots) const {
        struct Piece { Ex a, w; int most; };           // e^(a t), cos(w t) and sin(w t), and the highest power of t
        std::vector<Piece> pieces;
        Ex g;
        try { g = expand(waves(f)); } catch (const AlgebraError&) { return nullptr; }
        for (Ex term : termsIn(g)) {
            Ex a = num(0), w = nullptr;
            int n = 0;
            for (Ex p : factorsIn(term)) {
                if (!in(p)) continue;
                if (p == T_) { n++; continue; }
                if (p->form == Form::Power && p->args[0] == T_ && p->args[1]->isNumber() && p->args[1]->number.integer() && p->args[1]->number.n > 0) { n += (int)p->args[1]->number.n; continue; }
                if (p->form == Form::Power && !in(p->args[0])) { const Ex e = times(p->args[1], ln(p->args[0])), s = shorter(d(e)); if (in(s)) return nullptr; a = plus(a, s); continue; }
                if ((p->isCall("sin") || p->isCall("cos")) && !w) { const Ex s = shorter(d(p->args[0])); if (in(s)) return nullptr; w = s; continue; }
                return nullptr;
            }
            if (n > 12) return nullptr;
            a = shorter(a);
            if (w && signOf(w) < 0) w = negative(w);
            bool found = false;
            for (Piece& q : pieces) if (nothing(minus(q.a, a)) && (!q.w == !w) && (!w || nothing(minus(q.w, w)))) { q.most = std::max(q.most, n); found = true; }
            if (!found) pieces.push_back({a, w, n});
        }
        std::vector<std::string> names;
        List guess, bases;
        for (const Piece& q : pieces) {
            int again = 0;                             // it is also an answer of the equation alone
            for (const Root& r : roots) if (nothing(minus(r.re, q.a)) && (!r.im == !q.w) && (!q.w || nothing(minus(r.im, q.w)))) again = r.times;
            for (int i = 0; i <= q.most + again; i++) for (int s = 0; s < (q.w ? 2 : 1); s++) {
                const Ex b = mul({power(T_, num(i)), exponential(times(q.a, T_)), !q.w ? num(1) : call(s ? "sin" : "cos", {times(q.w, T_)})});
                bases.push_back(b);
                if (i < again) continue;
                names.push_back("A'" + std::to_string(names.size()));
                guess.push_back(times(symbol(names.back()), b));
            }
        }
        const Ex y = add(guess);
        List t;
        for (size_t i = 0; i < k.size(); i++) t.push_back(times(k[i], d(y, (int)i)));
        // sin(w t + c) is written with sin(w t) and cos(w t)
        const Ex all = expand(minus(add(t), opened(g)));
        List zeros;
        Ex rest = all;
        for (size_t i = bases.size(); i-- > 0;) {
            List with, without;
            for (Ex a : termsIn(rest)) { const Ex q = over(a, bases[i]); (in(q) ? without : with).push_back(in(q) ? a : q); }
            rest = add(without);
            const Ex z = add(with);
            if (!z->is(0)) zeros.push_back(z);
        }
        if (!nothing(rest)) return nullptr;
        const Solved s = solveEquations(zeros, names);
        if (s.answers.size() != 1 || s.answers[0].exact.empty()) return nullptr;
        Ex r = y;
        for (size_t i = 0; i < names.size(); i++) r = substitute(r, symbol(names[i]), has(s.answers[0].exact[i], names[i]) ? num(0) : s.answers[0].exact[i]);
        return r;
    }
    Ex waves(Ex f) const {                             // sin(t)^2 and sinh(t) as sums
        const std::function<Ex(Ex)> change = [&](Ex e) -> Ex {
            if (!in(e)) return e;
            if (e->isCall("sinh") || e->isCall("cosh")) { const Ex a = exponential(e->args[0]), b = exponential(negative(e->args[0])); return times(num({1, 2}), e->isCall("cosh") ? plus(a, b) : minus(a, b)); }
            return e->args.empty() ? e : rebuild(e, change);
        };
        const Ex g = expand(change(f));
        const Ex w = hasCall(g, {"sin", "cos"}) ? wavesOf(g) : g;
        return w ? w : g;
    }
    Ex opened(Ex e) const {                            // sin(w t + c) = sin(w t) cos(c) + cos(w t) sin(c)
        if ((e->isCall("sin") || e->isCall("cos")) && in(e)) {
            const Ex w = shorter(d(e->args[0])), c = shorter(substitute(e->args[0], T_, num(0)));
            if (c->is(0) || in(w)) return e;
            const Ex a = times(w, T_), s = call("sin", {a}), k = call("cos", {a}), sc = call("sin", {c}), kc = call("cos", {c});
            return e->isCall("sin") ? plus(times(s, kc), times(k, sc)) : minus(times(k, kc), times(s, sc));
        }
        return e->args.empty() ? e : rebuild(e, [&](Ex a) { return opened(a); });
    }
    // y = u1(t) y1 + u2(t) y2, for any f whose integrals are known
    Ex variation(const List& k, Ex f, const List& basis) const {
        const Ex g = over(f, k.back());
        if (basis.size() == 1) return shorter(times(basis[0], integral(over(g, basis[0]), t_)));
        if (basis.size() != 2) throw ExpressionError(NO_FORMULA);
        const Ex W = shorter(minus(times(basis[0], d(basis[1])), times(basis[1], d(basis[0]))));
        const Ex w = simpleWaves(W);
        return shorter(plus(negative(times(basis[0], integral(shorter(over(times(basis[1], g), w)), t_))), times(basis[1], integral(shorter(over(times(basis[0], g), w)), t_))));
    }
    // sin(a)^2 + cos(a)^2 = 1
    Ex simpleWaves(Ex e) const { const Ex w = expand(wavesOf(expand(e))); return sizeOf(w) < sizeOf(e) ? w : e; }

    // With step(t) and dirac(t) at the other side: the transform of Laplace, from 0
    OdeAnswer switched(const List& k, Ex f, OdeAnswer a) {
        for (const auto& c : p_.conditions) if (!c.at->is(0)) throw ExpressionError("With a switch, the conditions must be at " + t_ + " = 0");
        const std::string s = "s'";
        const Ex S = symbol(s);
        List values;
        for (int i = 0; i < order_; i++) {
            Ex v = nullptr;
            for (const auto& c : p_.conditions) if (c.order == i) v = c.value;
            if (!v) { const std::string n = constantName(); a.constants.push_back(n); v = symbol(n); }
            values.push_back(v);
        }
        const Ex F = transformOf('L', f, t_, S, nullptr);
        if (!F || hasLoop(F)) throw ExpressionError(NO_FORMULA);
        List below, above{F};
        for (int i = 0; i <= order_; i++) {
            below.push_back(times(k[i], power(S, num(i))));
            for (int j = 0; j < i; j++) above.push_back(mul({k[i], power(S, num(i - 1 - j)), values[j]}));
        }
        // Each delay alone has a shorter inverse
        const Ex Y = expand(add(above)), q = add(below);
        Ex y = nullptr;
        try { y = transformOf('l', over(add(above), q), s, T_, nullptr); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
        if (!y || hasLoop(y)) { List t; for (Ex b : termsIn(Y)) { const Ex r = transformOf('l', over(b, q), s, T_, nullptr); if (!r || hasLoop(r)) throw ExpressionError(NO_FORMULA); t.push_back(r); } y = add(t); }
        a.method = "Linear with constant numbers and a switch: with the transform of Laplace, from " + t_ + " = 0";
        a.functions = {y};
        return a;
    }

    // a t^2 y'' + b t y' + c y = f, and the ones of Bessel
    OdeAnswer euler(const List& k, Ex f) {
        if (order_ != 2) throw ExpressionError(NO_FORMULA);
        const Ex p = shorter(over(times(T_, k[1]), k[2])), q = shorter(expand(over(times(power(T_, num(2)), k[0]), k[2])));
        if (in(p)) throw ExpressionError(NO_FORMULA);
        OdeAnswer a;
        List basis;
        if (!in(q)) {                                  // t^r with r^2 + (p - 1) r + q = 0
            const std::vector<Root> roots = rootsOf({q, minus(p, num(1)), num(1)});
            const Ex L = ln(T_);
            for (const Root& r : roots) {
                const Ex e = power(T_, r.re);
                if (r.im) { basis.push_back(times(e, call("cos", {times(r.im, L)}))); basis.push_back(times(e, call("sin", {times(r.im, L)}))); }
                else { basis.push_back(e); if (r.times == 2) basis.push_back(times(e, L)); }
            }
            a.method = "Of Euler: with a power of " + t_;
        } else {                                       // t^2 y'' + p t y' + (k^2 t^2 - m) y = 0 is t^((1 - p)/2) J_n(k t)
            List c;
            if (!polynomialIn(q, t_, c) || c.size() != 3 || !c[1]->is(0)) throw ExpressionError(NO_FORMULA);
            const int s = signOf(c[2]);
            const Ex e = over(minus(num(1), p), num(2)), n2 = shorter(minus(power(e, num(2)), c[0])), w = root(s < 0 ? negative(c[2]) : c[2]);
            const Ex n = n2->is(0) ? n2 : root(n2);
            if (!s || n->unit) throw ExpressionError(NO_FORMULA);
            for (const char* name : {s > 0 ? "besselJ" : "besselI", s > 0 ? "besselY" : "besselK"}) basis.push_back(times(power(T_, e), call(name, {n, times(w, T_)})));
            a.method = "Of Bessel";
            if (!f->is(0)) throw ExpressionError(NO_FORMULA);
        }
        withConditions(a, f->is(0) ? f : variation(k, f, basis), basis);
        return a;
    }

    // ------------------------------------------------------ First order, not linear

    Ex slopeOf(Ex z, const std::string& y) const {     // y' = this
        const Ex c = shorter(differentiate(z, prime(y, 1)));
        if (has(c, prime(y, 1))) {
            bool all = true;
            const List r = exactRoots(z, prime(y, 1), all);
            if (r.size() != 1) throw AlgebraError("several slopes");
            return shorter(r[0]);
        }
        return shorter(negative(over(substitute(z, symbol(prime(y, 1)), num(0)), c)));
    }
    OdeAnswer separable(Ex z, const std::string& y) {
        if (order_ != 1) return {};
        return separate(slopeOf(z, y), y, p_.conditions.empty() ? nullptr : p_.conditions[0].at, p_.conditions.empty() ? nullptr : p_.conditions[0].value);
    }
    // y' = g(t) h(y)
    OdeAnswer separate(Ex F, const std::string& y, Ex t0, Ex y0) {
        const Ex Y = symbol(y);
        Ex g = nullptr, h = nullptr;
        for (Ex f : {F, together(F)}) {
            List a, b;
            bool good = true;
            for (Ex p : factorsIn(f)) if (!has(p, y)) a.push_back(p); else if (!in(p)) b.push_back(p); else good = false;
            if (good) { g = mul(a); h = mul(b); break; }
        }
        for (const int s : {1, 2, 3}) for (const int u : {1, 2, 5}) if (!g) {      // e^(t + y)
            const Ex a = substitute(F, Y, num({u, 2})), b = substitute(F, T_, num({s, 3})), c = substitute(b, Y, num({u, 2}));
            if (!nothing(c) && nothing(minus(times(F, c), times(a, b)))) { g = shorter(over(a, c)); h = shorter(b); }
        }
        if (!g) return {};
        OdeAnswer a;
        a.method = "Separable: the " + y + " at one side and the " + t_ + " at the other one";
        if (y0 && nothing(substitute(h, Y, y0))) { a.functions = {y0}; return a; }
        const Ex H = withoutAbs(expand(integral(shorter(over(num(1), h)), y))), G = withoutAbs(integral(g, t_));
        Ex C = nullptr;
        const auto constant = [&] { const std::string n = constantName(); a.constants.push_back(n); return symbol(n); };
        // k ln(u) = G + C is u = C e^(G/k)
        Ex k = nullptr;
        List inside;
        bool logs = true;
        for (Ex p : termsIn(H)) {
            if (!has(p, y)) continue;
            Ex l = nullptr;
            List rest;
            for (Ex q : factorsIn(p)) if (q->isCall("ln") && has(q, y) && !l) l = q->args[0]; else rest.push_back(q);
            const Ex c = mul(rest);
            if (!l || has(c, y)) { logs = false; break; }
            if (!k) k = c;
            const Ex r = shorter(over(c, k));
            if (!r->isNumber()) { logs = false; break; }
            inside.push_back(power(l, r));
        }
        Ex left, right;
        if (logs && k) {
            left = shorter(mul(inside));
            const Ex e = exponential(shorter(over(G, k)));
            if (y0) C = shorter(over(substitute(left, Y, y0), substitute(e, T_, t0))); else C = constant();
            right = times(C, e);
        } else {
            left = H;
            C = y0 ? shorter(minus(substitute(H, Y, y0), substitute(G, T_, t0))) : constant();
            right = plus(G, C);
        }
        a.relation = shorter(left); a.relationValue = shorter(right);
        bool all = true;
        List roots;
        try { roots = exactRoots(minus(left, right), y, all); } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
        for (Ex r : roots) {
            if (r->unit) continue;
            r = shorter(r);
            if (a.functions.empty()) a.functions = {r}; else a.others.push_back({r});
        }
        return a;
    }
    // y' + p y = q y^n, with u = y^(1 - n)
    OdeAnswer bernoulli(Ex z, const std::string& y) {
        if (order_ != 1) return {};
        const Ex Y = symbol(y), F = expand(slopeOf(z, y));
        List p, q;
        Ex n = nullptr;
        for (Ex t : termsIn(F)) {
            const Ex r = over(t, Y);
            if (!has(r, y)) { p.push_back(r); continue; }
            Ex e = num(0);
            List rest;
            for (Ex f : factorsIn(t)) if (f == Y) e = plus(e, num(1)); else if (f->form == Form::Power && f->args[0] == Y && !has(f->args[1], y)) e = plus(e, f->args[1]); else rest.push_back(f);
            if (has(mul(rest), y) || (n && !nothing(minus(n, e)))) return {};
            n = e; q.push_back(mul(rest));
        }
        if (!n || p.empty()) return {};
        const Ex m = minus(num(1), n);
        // u' = m p u + m q
        const std::string u = "u'n";
        OdeProblem next{t_, {u}, {minus(symbol(prime(u, 1)), plus(mul({m, add(p), symbol(u)}), times(m, add(q))))}, {}};
        for (const auto& c : p_.conditions) next.conditions.push_back({0, 0, c.at, power(c.value, m)});
        const OdeAnswer w = OdeSolver(next).go();
        if (w.functions.empty()) return {};
        OdeAnswer a;
        a.constants = w.constants;
        a.method = "Of Bernoulli: with u = " + y + "^(" + plainText(m) + ") it is linear";
        const Ex e = power(m, num(-1));
        a.functions = {shorter(power(shorter(w.functions[0]), e))};
        a.others.push_back({negative(a.functions[0])});
        return a;
    }
    // y' = F(y/t), with y = v t
    OdeAnswer quotient(Ex z, const std::string& y) {
        if (order_ != 1) return {};
        const std::string v = "v'q";
        const Ex F = shorter(expand(substitute(slopeOf(z, y), symbol(y), times(symbol(v), T_))));
        Ex G = F;
        if (in(G)) { G = shorter(together(G)); if (in(G)) { const Ex one = substitute(G, T_, num(1)); if (!nothing(minus(G, one))) return {}; G = one; } }
        Ex t0 = nullptr, v0 = nullptr;
        if (!p_.conditions.empty()) { t0 = p_.conditions[0].at; v0 = over(p_.conditions[0].value, t0); }
        OdeAnswer a = separate(over(minus(G, symbol(v)), T_), v, t0, v0);
        a.method = "It only depends on " + y + "/" + t_ + ": with " + y + " = v " + t_ + " it is separable";
        for (Ex& f : a.functions) f = shorter(times(f, T_));
        for (List& o : a.others) for (Ex& f : o) f = shorter(times(f, T_));
        if (a.relation) { a.relation = substitute(a.relation, symbol(v), over(symbol(y), T_)); }
        return a;
    }
    // y is not there: p = y' is an equation of one order less
    OdeAnswer reduced(Ex z, const std::string& y) {
        if (order_ < 2 || has(z, y)) return {};
        const std::string p = "p'r";
        Ex g = z;
        for (int i = order_; i > 0; i--) g = substitute(g, symbol(prime(y, i)), symbol(prime(p, i - 1)));
        OdeProblem next{t_, {p}, {g}, {}};
        for (const auto& c : p_.conditions) if (c.order > 0) next.conditions.push_back({0, c.order - 1, c.at, c.value});
        const OdeAnswer w = OdeSolver(next).go();
        if (w.functions.empty()) return {};
        OdeAnswer a;
        a.constants = w.constants;
        constants_ = (int)w.constants.size();
        const Ex Y = integral(w.functions[0], t_);
        Ex C = nullptr;
        for (const auto& c : p_.conditions) if (c.order == 0) C = shorter(minus(c.value, substitute(Y, T_, c.at)));
        if (!C) { const std::string n = constantName(); a.constants.push_back(n); C = symbol(n); }
        a.method = "Without " + y + ", its slope is an equation of one order less";
        a.functions = {shorter(plus(Y, C))};
        return a;
    }

    // ------------------------------------------------------ Systems

    OdeAnswer system() {
        const size_t n = p_.functions.size();
        const std::string s = "s'";
        const Ex S = symbol(s);
        std::vector<int> orders;
        for (const std::string& f : p_.functions) { int o = 0; for (Ex z : p_.zeros) o = std::max(o, orderOf(z, f)); if (!o) throw ExpressionError("There is no derivative of " + f + " in the equations"); orders.push_back(o); }
        Ex start = nullptr;
        for (const auto& c : p_.conditions) { if (start && !nothing(minus(start, c.at))) throw ExpressionError("The conditions of a system must all be at the same " + t_); start = c.at; }
        if (!start) start = num(0);
        OdeAnswer a;
        std::vector<List> values(n);
        for (size_t i = 0; i < n; i++) for (int k = 0; k < orders[i]; k++) {
            Ex v = nullptr;
            for (const auto& c : p_.conditions) if (c.function == i && c.order == k) v = c.value;
            if (!v) { const std::string name = constantName(); a.constants.push_back(name); v = symbol(name); }
            values[i].push_back(v);
        }
        std::vector<std::string> names;
        for (size_t i = 0; i < n; i++) names.push_back("Y'" + std::to_string(i));
        List zeros;
        for (Ex z : p_.zeros) {
            List t;
            Ex f = z;
            for (size_t i = 0; i < n; i++) for (int k = orders[i]; k >= 0; k--) {
                const Ex c = shorter(differentiate(z, prime(p_.functions[i], k)));
                if (in(c) || std::any_of(p_.functions.begin(), p_.functions.end(), [&](const std::string& g) { for (int o = 0; o < 9; o++) if (has(c, prime(g, o))) return true; return false; })) throw ExpressionError("Only systems of linear equations with constant numbers have a formula. The tab Equations solves the others with numbers");
                List L{times(power(S, num(k)), symbol(names[i]))};
                for (int j = 0; j < k; j++) L.push_back(negative(times(power(S, num(k - 1 - j)), values[i][j])));
                t.push_back(times(c, add(L)));
                f = substitute(f, symbol(prime(p_.functions[i], k)), num(0));
            }
            if (!f->is(0)) { const Ex F = transformOf('L', substitute(f, T_, plus(T_, start)), t_, S, nullptr); if (!F || hasLoop(F)) throw ExpressionError(NO_FORMULA); t.push_back(F); }
            zeros.push_back(add(t));
        }
        const Solved r = solveEquations(zeros, names);
        if (r.answers.size() != 1 || r.answers[0].exact.empty()) throw ExpressionError("These equations do not decide all of the functions");
        for (size_t i = 0; i < n; i++) {
            const Ex Y = shorter(r.answers[0].exact[i]);
            Ex y = transformOf('l', Y, s, T_, nullptr);
            if (!y || hasLoop(y)) throw ExpressionError("The characteristic polynomial of this system has no roots with a formula. The tab Equations solves it with numbers");
            y = withoutStart(y);
            a.functions.push_back(shorter(start->is(0) ? y : substitute(y, T_, minus(T_, start))));
        }
        a.method = "Linear system: with the transform of Laplace";
        return a;
    }
    // The inverse of Laplace is 0 before the start: f(t) {t > 0}. The equations also have the same function before
    Ex withoutStart(Ex y) const {
        if (y->form == Form::Choose && y->args[0]->form == Form::Compare && has(y->args[0], t_) && y->args[2]->form == Form::Undefined) return y->args[1];
        const std::function<Ex(Ex)> change = [&](Ex e) -> Ex { if (e->isCall("step") && e->args[0] == T_) return num(1); return e->args.empty() ? e : rebuild(e, change); };
        return change(y);
    }
};

} // namespace

OdeAnswer solveOde(const OdeProblem& problem) {
    try { return OdeSolver(problem).go(); }
    catch (const AlgebraError&) { throw ExpressionError(NO_FORMULA); }
}
