// solve(...) with one letter: formulas, undoing the functions, and the searches with numbers
#include "explain/parts.h"

#include <algorithm>

using C = std::complex<double>;

namespace byhand {

static std::string sub(const std::string& x, int n) { return x + "_{" + std::to_string(n) + "}"; }

// a x^2 + b x + c as text, from its coefficients
static Ex polynomial(const std::vector<Ex>& c, const std::string& x) {
    std::vector<Ex> t;
    for (size_t k = 0; k < c.size(); k++) t.push_back(times(c[k], power(symbol(x), num((int64_t)k))));
    return add(t);
}

// The two answers of a x^2 + b x + c = 0
static std::vector<C> quadratic(Writer& w, const std::vector<Ex>& c, const std::string& x, const Values& values) {
    const std::string X = letter(x);
    const Ex a = c[2], b = c[1], k = c[0], d = expand(minus(times(b, b), mul({num(4), a, k})));
    w.say("It has the form ax^2 + bx + c = 0, with these numbers.", {"a=" + termText(a) + ",\\ \\ b=" + termText(b) + ",\\ \\ c=" + termText(k)});
    if (b->is(0)) w.say("There is no term with " + x + " alone, so it is enough to leave the square alone and take its root, with both signs.", {X + "^{2}=" + termText(over(negative(k), a)), X + "=\\pm " + termText(root(over(negative(k), a)))});
    else {
        w.say("The discriminant says how many answers there are.", {"D=b^{2}-4ac=" + inside(b) + "^{2}-4\\cdot " + inside(a) + "\\cdot " + inside(k) + "=" + termText(d)});
        const double D = numberOf(d, values);
        const std::string kind = d->is(0) ? "It is 0, so both answers are the same one." : std::isnan(D) ? "Its sign depends on the letters." : D > 0 ? "It is more than 0, so there are two real answers." : "It is less than 0, so the answers are complex.";
        w.say(kind + " Put the numbers in the formula.", {X + "=\\frac{-b\\pm \\sqrt{D}}{2a}=\\frac{" + termText(negative(b)) + "\\pm \\sqrt{" + termText(d) + "}}{" + termText(times(num(2), a)) + "}"});
    }
    const Ex s = root(d), below = times(num(2), a);
    std::vector<std::string> lines;
    std::vector<C> out;
    for (const int sign : {-1, 1}) {
        if (sign == 1 && d->is(0)) break;
        const Ex r = expand(over(plus(negative(b), times(num(sign), s)), below));
        lines.push_back((d->is(0) ? X : sub(X, sign < 0 ? 1 : 2)) + "=" + termText(r));
        Value v = NAN;
        try { v = valueOf(r, values); } catch (const std::exception&) {}
        const C z(v.re, v.complex ? v.im : 0);
        if (!std::isnan(v.re) && !r->isNumber() && complexText(z) != termText(r)) lines.back() += "\\approx " + complexText(z);
        out.push_back(z);
    }
    w.say("", lines);
    return out;
}

// Horner: the quotient by (x - r), and what remains
static std::vector<Ex> divided(const std::vector<Ex>& c, Ex r, Ex& rest) {
    std::vector<Ex> q(c.size() - 1);
    Ex carry = num(0);
    for (size_t k = c.size(); k-- > 0;) { const Ex v = plus(c[k], times(carry, r)); if (k > 0) q[k - 1] = v; else rest = v; carry = v; }
    return q;
}

static std::vector<C> cardano(Writer& w, const std::vector<Ex>& c, const std::string& x) {
    const double a = numberOf(c[3]), b = numberOf(c[2]), k = numberOf(c[1]), d = numberOf(c[0]), pi = 3.14159265358979323846;
    const double p = (3 * a * k - b * b) / (3 * a * a), q = (2 * b * b * b - 9 * a * b * k + 27 * a * a * d) / (27 * a * a * a), shift = b / (3 * a), D = q * q / 4 + p * p * p / 27;
    const std::string X = letter(x);
    if (shift != 0) w.say("Move the origin, so the square disappears.", {X + "=t-\\frac{b}{3a}=t" + (shift < 0 ? "+" : "-") + shortest(std::fabs(shift)), "t^{3}+p t+q=0"});
    else w.say("There is no square, so it already has the form of Cardano.", {"t^{3}+p t+q=0,\\ \\ " + X + "=t"});
    w.say("The two numbers of the new equation, and the one that says how many real answers there are.", {"p=" + shortest(p) + ",\\ \\ q=" + shortest(q), "D=\\left(\\frac{q}{2}\\right)^{2}+\\left(\\frac{p}{3}\\right)^{3}=" + shortest(D)});
    std::vector<C> out;
    if (D > 0) {
        const double u = std::cbrt(-q / 2 + std::sqrt(D)), v = std::cbrt(-q / 2 - std::sqrt(D));
        w.say("It is more than 0: one answer is real, and it has two cube roots.", {"t_{1}=\\sqrt[3]{-\\frac{q}{2}+\\sqrt{D}}+\\sqrt[3]{-\\frac{q}{2}-\\sqrt{D}}=" + real(u) + (v < 0 ? "" : "+") + real(v) + "=" + real(u + v)});
        out = {u + v, C(-(u + v) / 2, (u - v) * std::sqrt(3.0) / 2), C(-(u + v) / 2, -(u - v) * std::sqrt(3.0) / 2)};
        w.say("The other two are complex: the same cube roots, turned a third of a turn.", {"t_{2,3}=-\\frac{u+v}{2}\\pm j\\frac{\\sqrt{3}}{2}(u-v)=" + complexText(out[1]) + ",\\ \\ " + complexText(out[2])});
    } else {
        const double r = 2 * std::sqrt(-p / 3), angle = p == 0 ? 0 : std::acos(std::clamp(3 * q / (2 * p) * std::sqrt(-3 / p), -1.0, 1.0));
        std::vector<std::string> lines = {"t_{k}=2\\sqrt{-\\frac{p}{3}}\\cos \\left(\\frac{1}{3}\\arccos \\left(\\frac{3q}{2p}\\sqrt{-\\frac{3}{p}}\\right)-\\frac{2\\pi k}{3}\\right)"};
        std::string all;
        for (int i = 0; i < 3; i++) { out.push_back(r * std::cos(angle / 3 - 2 * pi * i / 3)); all += (i ? ",\\ \\ " : "") + sub("t", i) + "=" + real(out.back().real()); }
        lines.push_back(all);
        w.say("It is not more than 0: the three answers are real, and a cosine finds them without complex numbers.", lines);
    }
    std::string back;
    for (size_t i = 0; i < 3; i++) { out[i] -= shift; back += (i ? ",\\ \\ " : "") + sub(X, (int)i + 1) + "=" + complexText(out[i]); }
    w.say(shift != 0 ? "Go back to the first letter." : "So the answers are these.", {back});
    return out;
}

// All the roots at the same time, as the program does it (polynomialRoots in solve.cpp)
static std::vector<C> durandKerner(Writer& w, const std::vector<Ex>& c, const std::string& x) {
    const int n = (int)c.size() - 1;
    std::vector<C> p, r(n);
    for (const Ex e : c) p.push_back(numberOf(e));
    const double size = std::pow(std::abs(p[0] / p[n]), 1.0 / n);
    for (int i = 0; i < n; i++) r[i] = std::polar(size, 2 * 3.14159265358979 * i / n + 0.4);
    w.say("No simple fraction is an answer, and there is no general formula that is useful from here. So its " + std::to_string(n) + " roots, also the complex ones, are found together. They start on a circle with the size of the roots.",
          {"R=\\left|\\frac{a_{0}}{a_{" + std::to_string(n) + "}}\\right|^{\\frac{1}{" + std::to_string(n) + "}}=" + real(size) + ",\\ \\ r_{k}=R\\cdot e^{j\\left(\\frac{2\\pi k}{" + std::to_string(n) + "}+0.4\\right)}"});
    auto& step = w.say("In each turn, each root is corrected with the polynomial, divided by its distance to the other ones.", {"r_{k}\\to r_{k}-\\frac{p(r_{k})}{a_{" + std::to_string(n) + "}\\prod (r_{k}-r_{i})}"});
    const int shown = std::min(n, 4);
    std::vector<std::vector<std::string>> table;
    std::vector<std::string> head = {words("turn")};
    for (int i = 0; i < shown; i++) head.push_back(sub("r", i + 1));
    head.push_back(words("change"));
    table.push_back(head);
    const auto line = [&](int turn, double change) {
        std::vector<std::string> t = {std::to_string(turn)};
        for (int i = 0; i < shown; i++) t.push_back(complexText(r[i], 7));
        t.push_back(turn ? real(change, 2) : "");
        table.push_back(t);
    };
    line(0, 0);
    for (int turn = 1; turn <= 200; turn++) {
        double change = 0;
        for (int i = 0; i < n; i++) {
            C v = p[n], d = p[n];
            for (int k = n - 1; k >= 0; k--) v = v * r[i] + p[k];
            for (int k = 0; k < n; k++) if (k != i) d *= r[i] - r[k];
            const C move = v / d;
            r[i] -= move; change = std::max(change, std::abs(move));
        }
        const bool last = change < 1e-13 * std::max(size, 1e-300) || turn == 200;
        if (turn <= 5 || turn % 5 == 0 || last) line(turn, change);
        if (last) break;
    }
    step.table = table;
    std::sort(r.begin(), r.end(), [](const C& a, const C& b) { return std::fabs(a.real() - b.real()) > 1e-9 ? a.real() < b.real() : a.imag() < b.imag(); });
    std::vector<std::string> lines;
    for (int i = 0; i < n; i++) { if (i % 3 == 0) lines.push_back(""); lines.back() += (i % 3 ? ",\\ \\ " : "") + sub(letter(x), i + 1) + "\\approx " + complexText(r[i], 8); }
    w.say("The answers are these, in order.", lines);
    return r;
}

std::vector<C> polynomialSteps(Writer& w, std::vector<Ex> c, const std::string& x, const Values& values) {
    const std::string X = letter(x);
    std::vector<C> out;
    while (c.size() > 1 && c.back()->is(0)) c.pop_back();
    if (c.size() > 2 && c[0]->is(0)) {
        size_t k = 0;
        while (c[k]->is(0)) k++;
        c.erase(c.begin(), c.begin() + (long)k);
        w.say("Every term has " + x + ", so 0 is an answer, and the rest can be divided by it.", {termText(power(symbol(x), num((int64_t)k))) + "\\cdot \\left(" + termText(polynomial(c, x)) + "\\right)=0"});
        out.push_back(0);
    }
    const size_t top = c.size() - 1;
    std::vector<C> more;
    // Only even powers, or only multiples of 3...: another letter makes it shorter
    for (size_t n = top; n > 1 && top > 2; n--) {
        bool all = top % n == 0;
        for (size_t k = 0; k < c.size() && all; k++) if (k % n && !c[k]->is(0)) all = false;
        if (!all || top / n < 2) continue;
        std::vector<Ex> small;
        for (size_t k = 0; k < c.size(); k += n) small.push_back(c[k]);
        const std::string power_ = X + "^{" + std::to_string(n) + "}";
        w.say("All the powers are multiples of " + std::to_string(n) + ". With another letter there, the equation is shorter.", {"u=" + power_, termText(polynomial(small, "u")) + "=0"});
        for (const C& u : polynomialSteps(w, small, "u", values)) {
            const double size = std::pow(std::abs(u), 1.0 / (double)n), angle = std::arg(u);
            std::string t;
            for (size_t k = 0; k < n; k++) { C z = std::polar(size, (angle + 2 * 3.14159265358979323846 * (double)k) / (double)n); if (std::fabs(z.imag()) < 1e-14 * size) z = z.real(); if (std::fabs(z.real()) < 1e-14 * size) z = C(0, z.imag()); more.push_back(z); t += (k ? ",\\ \\ " : "") + complexText(z); }
            w.say(n == 2 ? "Go back: a square root has two signs." : "Go back: a root of order " + std::to_string(n) + " has " + std::to_string(n) + " values, also the complex ones.", {power_ + "=" + complexText(u) + "\\ \\ \\to \\ \\ " + X + "=" + t});
        }
        out.insert(out.end(), more.begin(), more.end());
        return out;
    }
    const bool numbers = std::all_of(c.begin(), c.end(), [](Ex e) { return e->isNumber(); });
    // The divisors of the last number over the ones of the first
    while (c.size() > 3 && numbers) {
        int64_t common = 1;
        for (const Ex e : c) { int64_t a = common, b = e->number.d; while (b) { a %= b; std::swap(a, b); } common = common / a * e->number.d; }
        const int64_t first = std::llabs((c.back()->number * Rational(common)).n), last = std::llabs((c[0]->number * Rational(common)).n);
        if (first > 100000 || last > 1000000) break;
        Ex found = nullptr;
        int tried = 0;
        for (int64_t q = 1; q <= first && !found; q++) if (first % q == 0) for (int64_t p = 1; p <= last && !found; p++) if (last % p == 0) for (const int s : {1, -1}) {
            tried++;
            const double r = (double)(s * p) / (double)q;
            double v = 0, size = 0;
            for (size_t k = c.size(); k-- > 0;) { v = v * r + c[k]->number.value(); size = size * std::fabs(r) + std::fabs(c[k]->number.value()); }
            if (std::fabs(v) < 1e-11 * size) { found = num(Rational(s * p, q)); break; }
        }
        if (!found) { if (c.size() <= 5) w.say("Look first for a fraction: a divisor of " + std::to_string(last) + " over a divisor of " + std::to_string(first) + ". None of them is an answer."); break; }
        Ex rest = nullptr;
        const std::vector<Ex> q = divided(c, found, rest);
        w.say("Try the fractions with a divisor of " + std::to_string(last) + " over a divisor of " + std::to_string(first) + ". One of them is an answer.", {X + "=" + termText(found) + ":\\ \\ " + termText(polynomial(c, x)) + "=0"});
        auto& step = w.say("Divide by it (rule of Ruffini and Horner): each number of below is the one of above plus the last one by " + std::string("the answer. The last one is 0, so the division is exact."));
        std::vector<std::string> above, below;
        Ex carry = num(0);
        for (size_t k = c.size(); k-- > 0;) { above.push_back(termText(c[k])); carry = plus(c[k], times(carry, found)); below.push_back(termText(carry)); }
        step.table = {above, below};
        step.formulas = {termText(polynomial(c, x)) + "=\\left(" + termText(minus(symbol(x), found)) + "\\right)\\left(" + termText(polynomial(q, x)) + "\\right)"};
        out.push_back(found->number.value());
        c = q;
    }
    const size_t degree = c.size() - 1;
    if (degree == 1) {
        const Ex r = over(negative(c[0]), c[1]);
        w.say("With only the first power: move the number to the other side, and divide.", c[1]->is(1) ? std::vector<std::string>{X + "=" + termText(r)} : std::vector<std::string>{termText(times(c[1], symbol(x))) + "=" + termText(negative(c[0])), X + "=" + termText(r)});
        more = {numberOf(r, values)};
    } else if (degree == 2) more = quadratic(w, c, x, values);
    else if (degree == 3 && numbers) more = cardano(w, c, x);
    else if (degree > 3 && numbers) more = durandKerner(w, c, x);
    out.insert(out.end(), more.begin(), more.end());
    return out;
}

// ------------------------------------------------------------------ Undoing the functions

// left has x only once, and right does not have it. The answers go to "ends"
static void undo(Writer& w, Ex left, Ex right, const std::string& x, std::vector<Ex>& ends, bool& turns, int depth = 0) {
    const auto line = [&](const std::string& text, Ex l, const std::string& r) { w.say(text, {termText(l) + "=" + r}); };
    for (int guard = 0; guard < 30; guard++) {
        if (left->form == Form::Symbol) { ends.push_back(right); return; }
        if (left->form == Form::Sum) {
            std::vector<Ex> yes, no;
            for (const Ex t : left->args) (has(t, x) ? yes : no).push_back(t);
            right = expand(minus(right, add(no)));
            left = add(yes);
            line("Move what does not have " + x + " to the other side.", left, termText(right));
        } else if (left->form == Form::Product) {
            std::vector<Ex> yes, no;
            for (const Ex t : left->args) (has(t, x) ? yes : no).push_back(t);
            right = over(right, mul(no));
            left = mul(yes);
            line("Divide both sides by what multiplies it.", left, termText(right));
        } else if (left->form == Form::Power && has(left->args[1], x)) {
            const Ex base = left->args[0];
            right = base->form == Form::Constant && base->name == "e" ? ln(right) : over(ln(right), ln(base));
            left = left->args[1];
            line("It is in an exponent: take the logarithm of both sides.", left, termText(right));
        } else if (left->form == Form::Power) {
            const Ex n = left->args[1];
            if (!n->isNumber()) { right = power(right, over(num(1), n)); left = left->args[0]; line("Undo the power with the opposite one.", left, termText(right)); continue; }
            const bool even = n->number.d == 1 && n->number.n % 2 == 0;
            const Ex r = power(right, num(Rational(1) / n->number));
            left = left->args[0];
            if (n->is(-1)) { right = r; line("Turn both fractions upside down.", left, termText(right)); }
            else if (even && !right->is(0)) {
                w.say("An even power is the same with both signs, so its root has two.", {termText(left) + "=\\pm " + termText(r)});
                if (left->form == Form::Symbol) { ends.push_back(negative(r)); ends.push_back(r); return; }
                if (depth < 2) {
                    w.say("With the negative sign:");
                    undo(w, left, negative(r), x, ends, turns, depth + 1);
                    w.say("With the positive sign:");
                    right = r;
                } else return;
            } else { right = r; line(n->number.d > 1 ? "Raise both sides to the same power. This can invent answers, so they are tested at the end." : "Take the root of both sides.", left, termText(right)); }
        } else if (left->form == Form::Call && left->args.size() == 1) {
            const std::string f = left->name;
            left = left->args[0];
            const Ex n = symbol("n"), pi = constantPi();
            if (f == "ln") { right = exponential(right); line("The opposite of the logarithm is the exponential.", left, termText(right)); }
            else if (f == "log") { right = power(num(10), right); line("The opposite of this logarithm is a power of 10.", left, termText(right)); }
            else if (f == "sin" || f == "cos") {
                turns = true;
                const Ex a = call("a" + f, {right}), whole = mul({num(2), pi, n});
                const Ex one = plus(a, whole), two = plus(f == "sin" ? minus(pi, a) : negative(a), whole);
                w.say("The " + std::string(f == "sin" ? "sine" : "cosine") + " has the same value twice in each turn, and again after each turn. n is any whole number.", {termText(left) + "=" + termText(one) + ",\\ \\ " + termText(left) + "=" + termText(two)});
                if (left->form == Form::Symbol) { ends.push_back(one); if (one != two) ends.push_back(two); return; }
                if (depth < 2) { w.say("From the first one:"); undo(w, left, one, x, ends, turns, depth + 1); w.say("From the second one:"); right = two; } else return;
            }
            else if (f == "tan") { turns = true; right = plus(call("atan", {right}), times(pi, n)); line("The tangent repeats after each half turn. n is any whole number.", left, termText(right)); }
            else if (f == "asin" || f == "acos" || f == "atan" || f == "asinh" || f == "acosh" || f == "atanh") { right = call(f.substr(1), {right}); line("The opposite of this function is the one without arc.", left, termText(right)); }
            else if (f == "sinh" || f == "tanh") { right = call("a" + f, {right}); line("Undo the function with its inverse.", left, termText(right)); }
            else if (f == "abs") { w.say("An absolute value is the same with both signs.", {termText(left) + "=\\pm " + inside(right)}); if (depth >= 2) return; undo(w, left, negative(right), x, ends, turns, depth + 1); }
            else return;
        } else return;
    }
}

// Something with x that repeats, so f is a polynomial of it
static Ex repeated(Ex f, const std::string& x, std::vector<Ex>& c) {
    std::vector<Ex> tries;
    const std::function<void(Ex)> look = [&](Ex e) {
        if (!has(e, x) || e->form == Form::Symbol) return;
        if ((e->form == Form::Call || e->form == Form::Power) && std::find(tries.begin(), tries.end(), e) == tries.end()) tries.push_back(e);
        if (e->form == Form::Power && e->args[0]->form == Form::Constant) {     // e^(2x) is the square of e^x
            Ex rest = nullptr;
            const Rational n = coefficient(e->args[1], &rest);
            if (rest && n != Rational(1)) tries.push_back(power(e->args[0], rest));
        }
        for (const Ex a : e->args) look(a);
    };
    look(f);
    std::sort(tries.begin(), tries.end(), [](Ex a, Ex b) { return sizeOf(a) < sizeOf(b); });
    for (const Ex u : tries) {
        const Ex g = substitute(f, u, symbol("u"));
        if (has(g, x) || !has(g, "u")) continue;
        Ex top = nullptr, bottom = nullptr;
        fraction(g, top, bottom);
        if (polynomialIn(expand(top), "u", c) && c.size() > 2) return u;
    }
    return nullptr;
}

// a sqrt(g) + b = 0, with a, b and g polynomials
static bool radical(Worked& out, Ex f, const std::string& x, const Values& values) {
    std::vector<Ex> found;
    const std::function<void(Ex)> look = [&](Ex e) { if (e->form == Form::Power && has(e, x) && e->args[1]->is(0) == false && e->args[1]->isNumber() && e->args[1]->number == Rational(1, 2) && std::find(found.begin(), found.end(), e) == found.end()) found.push_back(e); for (const Ex a : e->args) look(a); };
    look(f);
    if (found.size() != 1) return false;
    const Ex g = substitute(f, found[0], symbol("s_1")), a = expand(differentiate(g, "s_1"));
    if (has(a, "s_1") || a->is(0)) return false;
    const Ex b = expand(substitute(g, symbol("s_1"), num(0))), inner = found[0]->args[0], other = shortest(over(negative(b), a));
    std::vector<Ex> p;
    Ex top = nullptr, bottom = nullptr;
    fraction(minus(inner, power(other, num(2))), top, bottom);
    if (!polynomialIn(expand(top), x, p) || p.size() < 2 || !std::all_of(p.begin(), p.end(), [](Ex e) { return e->isNumber(); })) return false;
    const std::string X = letter(x);
    Writer w(out, "undo", "The equation, without its root");
    w.say("Leave the root alone at one side.", {termText(found[0]) + "=" + termText(other)});
    w.say("Take the square of both sides, and put the powers in order.", {termText(inner) + "=" + termText(power(other, num(2))), termText(polynomial(p, x)) + "=0"});
    std::vector<std::string> lines;
    for (const C& r : polynomialSteps(w, p, x, values)) {
        if (std::fabs(r.imag()) > 1e-12 || std::isnan(r.real())) continue;
        const Values at = with(values, {x}, {r.real()});
        const double u = numberOf(found[0], at), v = numberOf(other, at);
        const bool good = std::fabs(u - v) < 1e-7 * (1 + std::fabs(u));
        lines.push_back(X + "=" + shortest(r.real()) + ":\\ \\ " + real(u) + (good ? "=" : "\\ne ") + real(v));
        if (good) w.part.result.push_back(r.real());
    }
    w.say("The square of a number and of its negative are the same, so it can invent answers. Only the ones where both sides are equal are valid.", lines);
    return true;
}

// ------------------------------------------------------------------ With numbers

void newtonSteps(Worked& out, Ex f, const std::string& x, double answer, const Values& values) {
    const Ex slope = differentiate(f, x);
    const auto at = [&](double v) { return numberOf(f, with(values, {x}, {v})); };
    // The slope of a long sum has too many letters to read them, and each value takes as long as many ones of f
    const bool readable = sizeOf(slope) < 300;
    const auto slopeAt = [&](double v) {
        if (readable) return numberOf(slope, with(values, {x}, {v}));
        // The side with more slope, because |x| has a corner at its answer
        const double h = 1e-7 * (1 + std::fabs(v)), here = at(v), right = (at(v + h) - here) / h, left = (here - at(v - h)) / h;
        return std::fabs(left) > std::fabs(right) ? left : right;
    };
    // A rounded place near the answer, from which it arrives
    double start = NAN;
    const double unit = std::pow(10.0, std::floor(std::log10(std::max(std::fabs(answer), 1e-3))));
    for (const double u : {unit, unit / 2, unit / 5, unit / 10, unit / 50}) for (const int s : {0, 1, -1}) {
        if (!std::isnan(start)) break;
        const double x0 = (std::round(answer / u) + s) * u;
        if (std::fabs(x0 - answer) < 0.01 * u) continue;
        double v = x0;
        for (int i = 0; i < 12 && std::isfinite(v); i++) v -= at(v) / slopeAt(v);
        if (std::fabs(v - answer) < 1e-9 * (1 + std::fabs(answer)) && std::fabs(slopeAt(x0)) > 1e-9) start = x0;
    }
    if (std::isnan(start)) return;
    const std::string X = letter(x);
    Writer w(out, "newton", "The answer, step by step, with Newton-Raphson");
    if (readable) w.say("Write the equation with 0 at one side, and find its slope.", {"f(" + X + ")=" + termText(f), "f'(" + X + ")=" + termText(slope)});
    else w.say("Write the equation with 0 at one side. The formula of its slope is too long to read it, so here it comes from two places that are near.", {"f(" + X + ")=" + termText(f), "f'(" + X + ")\\approx\\frac{f(" + X + "+h)-f(" + X + ")}{h}"});
    const double f0 = at(start), s0 = slopeAt(start), x1 = start - f0 / s0;
    w.say("Start at a rounded place near the answer. There the function is not 0 yet.", {X + "_{0}=" + real(start) + ",\\ \\ f(" + X + "_{0})=" + real(f0) + ",\\ \\ f'(" + X + "_{0})=" + real(s0)});
    w.say("The tangent at that place is 0 here:", {X + "_{1}=" + X + "_{0}-\\frac{f(" + X + "_{0})}{f'(" + X + "_{0})}=" + real(start) + "-\\frac{" + real(f0) + "}{" + real(s0) + "}=" + real(x1, 10)});
    auto& step = w.say("Repeat it from the new place, until the step is as small as the digits of the computer. The last columns say how far each one is from 0, and how much it moved.");
    step.table = {{"n", X + "_{n}", "f(" + X + "_{n})", "f'(" + X + "_{n})", words("step")}};
    double v = start, before = NAN;
    for (int i = 0; i < 25; i++) {
        const double fv = at(v), sv = slopeAt(v), move = fv == 0 ? 0 : -fv / sv;
        step.table.push_back({std::to_string(i), real(v, 15), real(fv, 3), std::isfinite(sv) ? real(sv, 6) : "", real(move, 3)});
        if (!std::isfinite(move) || std::fabs(move) <= 1e-15 * std::fabs(v) || move == 0 || (std::fabs(move) < 1e-12 * (1 + std::fabs(v)) && std::fabs(move) >= std::fabs(before))) break;
        before = move;
        v += move;
    }
    w.say("The step of each line is about the square of the last one, so the good digits double each time.", {X + "\\approx " + real(v, 15)});
    w.part.result = {v};
}

void bracketSteps(Worked& out, Ex f, const std::string& x, double answer, const Values& values) {
    const auto at = [&](double v) { return numberOf(f, with(values, {x}, {v})); };
    double a = NAN, b = NAN;
    const double unit = std::pow(10.0, std::floor(std::log10(std::max(std::fabs(answer), 1e-3))));
    for (const double u : {unit, unit / 2, unit / 5, unit / 10, unit / 100}) {
        a = std::floor(answer / u) * u; b = a + u;
        if (std::fabs(answer - a) < 1e-9 * u) a -= u / 2;
        if (at(a) * at(b) < 0) break;
        a = NAN;
    }
    if (std::isnan(a)) return;
    const std::string X = letter(x);
    Writer w(out, "bracket", "How the program finds it: between two signs");
    w.say("This equation has no formula. So the program looks at 10000 places, closer together near 0, and keeps each pair where the sign of f changes. This is one of them.",
          {"f(" + X + ")=" + termText(f), "f(" + real(a) + ")=" + real(at(a), 4) + ",\\ \\ f(" + real(b) + ")=" + real(at(b), 4)});
    auto& step = w.say("The interval is divided in 32 parts, and the one where the sign changes is the next interval. Each turn gives 5 more binary digits, one and a half decimal ones.");
    step.table = {{words("turn"), "a", "b", "f(a)", "f(b)", "b-a"}};
    double fa = at(a);
    for (int turn = 0; turn <= 12; turn++) {
        if (turn < 6 || turn == 12) step.table.push_back({std::to_string(turn), real(a, 15), real(b, 15), real(at(a), 3), real(at(b), 3), real(b - a, 2)});
        if (turn == 12) break;
        const double from = a, h = (b - a) / 32;
        for (int i = 1; i <= 32; i++) { const double c = i == 32 ? b : from + i * h, fc = at(c); if (fc == 0 || (fa < 0) != (fc < 0)) { b = c; break; } fa = fc; a = c; }
        if (b - a <= 1e-15 * std::fabs(a)) { step.table.push_back({std::to_string(turn + 1), real(a, 15), real(b, 15), real(at(a), 3), real(at(b), 3), real(b - a, 2)}); break; }
    }
    w.say("Near the answer the function goes to 0, and it does not grow as it does at a pole. So it is a true one.", {X + "\\approx " + real((a + b) / 2, 15)});
    w.part.result = {(a + b) / 2};
}

// ------------------------------------------------------------------ solve(...)

// Where the conditions are true: the zeros divide the line in pieces, and the sign is the same in all of each piece
static void inequality(Worked& out, const NodePtr& node, const std::string& x, const Context& c) {
    const Ex f = withValues(minus(read(node->args[0], c), read(node->args[1], c)), c.values, {x});
    const bool less = node->op == '<' || node->op == 'L', with0 = node->op == 'L' || node->op == 'G';
    const std::string X = letter(x), sign = less ? (with0 ? "\\le " : "<") : with0 ? "\\ge " : ">";
    Ex top = nullptr, bottom = nullptr;
    fraction(f, top, bottom);
    std::vector<double> cuts;
    const auto collect = [&](Ex e) {
        if (!has(e, x)) return;
        for (const Solved::Answer& a : solveEquations({e}, {x}).answers) { const double v = a.exact.empty() ? (a.numbers[0].complex && a.numbers[0].im != 0 ? NAN : a.numbers[0].re) : numberOf(a.exact[0], c.values); if (std::isfinite(v)) cuts.push_back(v); }
    };
    collect(top);
    const size_t zeros = cuts.size();
    collect(bottom);
    std::vector<double> sorted = cuts;
    std::sort(sorted.begin(), sorted.end());
    sorted.erase(std::unique(sorted.begin(), sorted.end(), [](double a, double b) { return std::fabs(a - b) < 1e-9; }), sorted.end());
    if (sorted.size() > 8) return;
    Writer w(out, "bracket", "An inequality: the sign between the zeros");
    w.say("Move everything to one side.", {termText(f) + sign + "0"});
    std::string list;
    for (const double v : sorted) list += (list.empty() ? "" : ",\\ \\ ") + X + "=" + shortest(v);
    w.say(zeros < cuts.size() ? "The sign can only change where it is 0, or where something is divided by 0." : "The sign can only change where it is 0.", {list.empty() ? "\\operatorname{nowhere}" : list});
    auto& step = w.say("So one place of each piece is enough to know the sign of all of it.");
    step.table = {{words("piece"), words("place"), words("value"), words("true")}};
    for (size_t i = 0; i <= sorted.size(); i++) {
        const double a = i ? sorted[i - 1] : -INFINITY, b = i < sorted.size() ? sorted[i] : INFINITY;
        const double at = std::isinf(a) && std::isinf(b) ? 0 : std::isinf(a) ? std::floor(b) - 1 : std::isinf(b) ? std::ceil(a) + 1 : (a + b) / 2;
        const double v = numberOf(f, with(c.values, {x}, {at}));
        const bool yes = less ? v < 0 : v > 0;
        step.table.push_back({(std::isinf(a) ? "" : shortest(a) + "<") + X + (std::isinf(b) ? "" : "<" + shortest(b)), shortest(at), real(v, 4), yes ? words("yes") : words("no")});
        w.part.result.push_back(yes);
    }
    w.say(with0 ? "The answer is the pieces that say yes, with their ends when the function has a value there." : "The answer is the pieces that say yes, without their ends.");
}

void solveSteps(Worked& out, const Question& q, const Context& c) {
    std::vector<NodePtr> sides;
    const std::function<void(const NodePtr&)> open = [&](const NodePtr& n) { if (n->type == Node::Type::Compare && n->op == '&') { open(n->args[0]); open(n->args[1]); } else sides.push_back(n); };
    for (const NodePtr& n : q.nodes) open(n);
    std::vector<std::string> unknowns = q.names;
    if (unknowns.empty()) {                                // as solveAnswer guesses them
        std::set<std::string> names;
        for (const NodePtr& n : sides) collectVariables(n, names, &c.functions);
        for (const char* v : {"x", "y", "z"}) if (names.count(v) && unknowns.size() < sides.size()) unknowns.push_back(v);
        for (const std::string& n : names) if (!c.values.count(n) && unknowns.size() < sides.size() && std::find(unknowns.begin(), unknowns.end(), n) == unknowns.end()) unknowns.push_back(n);
    }
    if (sides.empty() || unknowns.empty()) return;
    Values values = c.values;
    for (const std::string& n : unknowns) values.erase(n);
    const Context here{c.functions, values};
    if (sides[0]->type == Node::Type::Compare && sides[0]->op != '=') { if (sides.size() == 1) inequality(out, sides[0], unknowns[0], here); return; }
    std::vector<Ex> zeros;
    std::vector<std::pair<Ex, Ex>> written;
    for (const NodePtr& n : sides) {
        const Ex a = withValues(read(n->type == Node::Type::Compare ? n->args[0] : n, here), values, unknowns), b = n->type == Node::Type::Compare ? withValues(read(n->args[1], here), values, unknowns) : num(0);
        written.push_back({a, b});
        zeros.push_back(minus(a, b));
    }
    if (unknowns.size() > 1 || zeros.size() > 1) { systemSteps(out, zeros, unknowns, values); return; }
    const std::string& x = unknowns[0];
    const std::string X = letter(x);
    const Ex f = zeros[0];
    if (!has(f, x)) return;
    const Solved solved = solveEquations({f}, {x});
    double answer = NAN;                                   // a real one, not 0 if possible
    bool exact = false;
    std::vector<double> all;
    for (const Solved::Answer& a : solved.answers) {
        double v = NAN;
        if (!a.exact.empty()) { Ex e = a.exact[0]; if (!solved.whole.empty()) e = substitute(e, symbol(solved.whole), num(0)); v = numberOf(e, values); exact = true; }
        else if (!a.numbers.empty() && !(a.numbers[0].complex && std::fabs(a.numbers[0].im) > 1e-12)) v = a.numbers[0].re;
        if (std::isfinite(v)) { all.push_back(v); if (std::isnan(answer) || (std::fabs(answer) < 1e-9 && std::fabs(v) > 1e-9)) answer = v; }
    }
    Ex top = nullptr, bottom = nullptr;
    fraction(f, top, bottom);
    std::vector<Ex> p;
    const bool isPolynomial = polynomialIn(expand(top), x, p) && p.size() > 1;
    if (isPolynomial) {
        const size_t degree = p.size() - 1;
        size_t low = 0;
        while (low < degree && p[low]->is(0)) low++;
        const size_t rest = degree - low;
        Writer w(out, rest <= 1 ? "gauss" : rest == 2 ? "quadratic" : rest <= 4 ? "cubic" : "all-roots", "The equation, by hand");
        const std::string first = termText(written[0].first) + "=" + termText(written[0].second), order = termText(polynomial(p, x)) + "=0";
        if (first == order) w.say("Everything is at one side already, with its powers in order.", {order});
        else w.say("Move everything to one side, and put the powers in order.", {first, order});
        if (has(bottom, x)) w.say("Both sides were multiplied by this, so an answer that makes it 0 is not valid.", {termText(bottom)});
        const std::vector<C> roots = polynomialSteps(w, p, x, values);
        const bool table = std::any_of(w.part.steps.begin(), w.part.steps.end(), [](const Worked::Step& s) { return s.table.size() > 3; });
        if (table && rest <= 4) w.part.method = "all-roots";
        for (const C& r : roots) { w.part.result.push_back(r.real()); w.part.result.push_back(r.imag()); }
        std::vector<std::string> tests;
        for (const C& r : roots) {
            if (tests.size() == 3 || std::fabs(r.imag()) > 1e-12 || std::isnan(r.real()) || has(bottom, x)) continue;
            const Values at = with(values, {x}, {r.real()});
            const double left = numberOf(written[0].first, at), right = numberOf(written[0].second, at), size = 1e-9 * (1 + std::fabs(r.real()));
            tests.push_back(X + "=" + shortest(r.real()) + ":\\ \\ " + termText(written[0].first) + "\\to " + real(std::fabs(left) < size ? 0 : left) + (written[0].second->isNumber() ? "" : ",\\ \\ " + termText(written[0].second) + "\\to " + real(std::fabs(right) < size ? 0 : right)));
        }
        if (!tests.empty()) w.say("Put each real answer back in the first equation: both sides must be equal.", tests);
    } else if (timesInside(f, x) == 1 || (written[0].second->isNumber() && timesInside(written[0].first, x) == 1)) {
        bool turns = false;
        std::vector<Ex> ends;
        Writer w(out, "undo", "The equation, from the outside to the inside");
        const Ex left = has(written[0].first, x) ? written[0].first : written[0].second, right = has(written[0].first, x) ? written[0].second : written[0].first;
        const bool one = timesInside(left, x) == 1 && !has(right, x);
        w.say("The letter is only in one place. So each function around it can be undone, one after the other.", {termText(one ? left : f) + "=" + termText(one ? right : num(0))});
        undo(w, one ? left : f, one ? right : num(0), x, ends, turns);
        std::vector<std::string> lines;
        for (const Ex e : ends) {
            const double v = numberOf(turns ? substitute(e, symbol("n"), num(0)) : e, values);
            lines.push_back(X + "=" + termText(e) + (std::isnan(v) || e->isNumber() || turns ? "" : "\\approx " + real(v)));
            const double test = std::isnan(v) ? NAN : numberOf(f, with(values, {x}, {v}));
            if (!std::isnan(v) && !(std::fabs(test) < 1e-6 * (1 + std::fabs(v)))) lines.back() += "\\ \\ \\operatorname{not\\ valid}";
            else if (!std::isnan(v)) w.part.result.push_back(v);
        }
        if (!lines.empty()) w.say("The answers, tested in the first equation.", lines);
        else w.part.steps.clear();
    } else if (!radical(out, f, x, values)) {
        std::vector<Ex> coefficients;
        if (const Ex u = repeated(f, x, coefficients)) {
            Writer w(out, coefficients.size() == 3 ? "quadratic" : "cubic", "The equation, with another letter");
            w.say("The same piece appears more than once. Call it u.", {"u=" + termText(u), termText(polynomial(coefficients, "u")) + "=0"});
            const std::vector<C> roots = polynomialSteps(w, coefficients, "u", values);
            for (const C& r : roots) {
                if (std::fabs(r.imag()) > 1e-12 || std::isnan(r.real())) continue;
                Ex value = exactOf(r.real());
                if (!value) value = symbol("u_1");         // only its name
                w.say("Now go back.", {termText(u) + "=" + shortest(r.real())});
                bool turns = false;
                std::vector<Ex> ends;
                undo(w, u, value, x, ends, turns);
                for (const Ex e : ends) { const double v = numberOf(turns ? substitute(e, symbol("n"), num(0)) : e, with(values, {"u_1"}, {r.real()})); if (!std::isnan(v)) { w.add(X + "\\approx " + real(v)); w.part.result.push_back(v); } else w.say("That is not a real number, so it is not an answer."); }
            }
        }
    }
    const bool lambert = std::any_of(solved.answers.begin(), solved.answers.end(), [](const Solved::Answer& a) { return !a.exact.empty() && termText(a.exact[0]).find("lambertw") != std::string::npos; });
    if (lambert) {
        Writer w(out, "lambert", "The letter alone and in an exponent");
        std::vector<std::string> lines;
        for (const Solved::Answer& a : solved.answers) lines.push_back(X + "=" + termText(a.exact[0]) + "\\approx " + real(numberOf(a.exact[0], values), 10));
        w.say("No usual function can leave " + x + " alone, because it is outside and inside of an exponent. The function W of Lambert is defined for that: w = W(z) is the number with w e^w = z.", {termText(f) + "=0"});
        w.say("Written like that, the answers are these.", lines);
    }
    if (std::isfinite(answer)) {
        if (!exact && !isPolynomial) bracketSteps(out, f, x, answer, values);
        if (out.parts.empty() || !exact || lambert) newtonSteps(out, f, x, answer, values);
    }
}

} // namespace byhand
