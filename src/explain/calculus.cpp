// Derivatives, integrals and series of powers
#include "algebra/integrals.h"
#include "algebra/power_series.h"
#include "algebra/steps.h"
#include "explain/parts.h"

#include <algorithm>
#include <cstring>

namespace byhand {

// ------------------------------------------------------------------ Derivatives

static std::string slopeOf(Ex e, const std::string& x) { return "\\frac{d}{d" + letter(x) + "}" + (e->form == Form::Symbol || e->form == Form::Call ? termText(e) : "\\left(" + termText(e) + "\\right)"); }

// f = u(w), in the table of the usual functions: the slope with w as the letter
static bool usual(Ex e, const std::string& x, Ex& inner, Ex& outer, std::string& rule) {
    const Ex w = symbol("w");
    if (e->form == Form::Power && !has(e->args[1], x)) { inner = e->args[0]; outer = power(w, e->args[1]); rule = "Power: the exponent goes down, and it loses 1"; return true; }
    if (e->form == Form::Power && !has(e->args[0], x)) { inner = e->args[1]; outer = power(e->args[0], w); rule = e->args[0]->form == Form::Constant ? "The exponential is its own derivative" : "An exponential, by the logarithm of its base"; return true; }
    if (e->form == Form::Call && e->args.size() == 1) { inner = e->args[0]; outer = call(e->name, {w}); rule = "The derivative of " + e->name + ", from the table"; return true; }
    return false;
}

static void rules(Writer& w, Ex f, const std::string& x, int& left) {
    if (left <= 0 || !has(f, x) || f->form == Form::Symbol) return;
    left--;
    const auto simple = [&](Ex e) { return !has(e, x) || e->form == Form::Symbol; };
    const auto dive = [&](const std::vector<Ex>& parts) { for (const Ex p : parts) if (!simple(p)) rules(w, p, x, left); };
    if (f->form == Form::Sum) {
        std::string t;
        for (const Ex a : f->args) { const std::string s = slopeOf(a, x); t += (t.empty() ? "" : "+") + s; }
        w.say("A sum: the derivative of each part.", {slopeOf(f, x) + "=" + t});
        dive(f->args);
        return;
    }
    if (f->form == Form::Product) {
        std::vector<Ex> yes, no, under;
        for (const Ex a : f->args) {
            if (!has(a, x)) no.push_back(a);
            else if (a->form == Form::Power && coefficient(a->args[1]).n < 0) under.push_back(power(a->args[0], negative(a->args[1])));
            else yes.push_back(a);
        }
        const Ex number = mul(no), top = yes.empty() ? num(1) : mul(yes), bottom = under.empty() ? num(1) : mul(under), whole = over(top, bottom);
        const std::string before = number->is(1) ? "" : inside(number);
        if (!no.empty()) w.say("What does not have " + x + " stays outside.", {slopeOf(f, x) + "=" + before + "\\cdot " + slopeOf(whole, x)});
        if (!under.empty()) {
            const Ex a = differentiate(top, x), b = differentiate(bottom, x);
            w.say("A quotient: the derivative of the top by the bottom, less the top by the derivative of the bottom, over the square of the bottom.",
                  {slopeOf(whole, x) + "=\\frac{" + inside(a) + "\\cdot " + inside(bottom) + "-" + inside(top) + "\\cdot " + inside(b) + "}{" + (bottom->form == Form::Symbol ? termText(bottom) : "\\left(" + termText(bottom) + "\\right)") + "^{2}}"});
            dive({top, bottom});
            return;
        }
        if (yes.size() > 1) {
            std::string t;
            for (size_t i = 0; i < yes.size(); i++) { t += i ? "+" : ""; for (size_t k = 0; k < yes.size(); k++) t += (k ? "\\cdot " : "") + (k == i ? slopeOf(yes[k], x) : inside(yes[k])); }
            w.say("A product: the derivative of one factor at a time, by the other ones.", {slopeOf(top, x) + "=" + t});
        }
        dive(yes);
        return;
    }
    Ex inner = nullptr, outer = nullptr;
    std::string rule;
    if (usual(f, x, inner, outer, rule)) {
        const Ex d = differentiate(outer, "w");
        if (inner == symbol(x)) { w.say(rule + ".", {slopeOf(f, x) + "=" + termText(substitute(d, symbol("w"), inner))}); return; }
        w.say("One function inside of another one (chain rule). " + rule + ". Then multiply by the derivative of what is inside.",
              {"w=" + termText(inner), slopeOf(f, x) + "=" + inside(d) + "\\cdot \\frac{dw}{d" + letter(x) + "}=" + inside(substitute(d, symbol("w"), inner)) + "\\cdot " + slopeOf(inner, x)});
        dive({inner});
        return;
    }
    if (f->form == Form::Power) {
        w.say("The letter is below and in the exponent. Write it as an exponential, and use the chain rule.", {termText(f) + "=e^{" + termText(times(f->args[1], ln(f->args[0]))) + "}", slopeOf(f, x) + "=" + termText(f) + "\\cdot " + slopeOf(times(f->args[1], ln(f->args[0])), x)});
        dive({times(f->args[1], ln(f->args[0]))});
        return;
    }
    w.say("From the table of the program.", {slopeOf(f, x) + "=" + termText(differentiate(f, x))});
}

void derivativeSteps(Worked& out, Ex f, const std::string& x, int order, const Context& c) {
    if (!has(f, x)) return;
    Writer w(out, "derivative", "The derivative, rule by rule");
    const Ex d = differentiate(f, x);
    if (f->form == Form::Symbol) w.say("The slope of " + x + " alone is 1.", {slopeOf(f, x) + "=1"});
    int left = 14;
    rules(w, f, x, left);
    if (left <= 0) w.say("The other pieces follow the same rules.");
    Ex best = d;
    for (const Ex other : {expand(d), together(d)}) if (sizeOf(other) < sizeOf(best)) best = other;
    w.say("Put all the pieces in their places, and simplify.", {slopeOf(f, x) + "=" + termText(best)});
    for (int i = 2; i <= std::min(order, 8); i++) {
        best = differentiate(best, x);
        for (const Ex other : {expand(best), together(best)}) if (sizeOf(other) < sizeOf(best)) best = other;
        w.say(i == 2 ? "The second derivative is the derivative of that one, with the same rules." : "And again.", {"\\frac{d^{" + std::to_string(i) + "}}{d" + letter(x) + "^{" + std::to_string(i) + "}}=" + termText(best)});
    }
    // A test: the slope between two near places
    for (const double at : {1.0, 0.5, 2.0, 0.25, -1.0}) {
        const double h = 1e-4, a = numberOf(f, with(c.values, {x}, {at - h})), b = numberOf(f, with(c.values, {x}, {at + h})), exact = numberOf(d, with(c.values, {x}, {at}));
        if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(exact) || std::fabs(exact) < 1e-3 || order != 1) continue;
        w.say("A test with numbers at " + x + " = " + real(at) + ": how much it grows between two places that are very near.", {"\\frac{f(" + real(at + h) + ")-f(" + real(at - h) + ")}{" + real(2 * h) + "}=" + real((b - a) / (2 * h), 8) + ",\\ \\ f'(" + real(at) + ")=" + real(exact, 8)});
        w.part.result = {(b - a) / (2 * h), exact};
        break;
    }
}

// ------------------------------------------------------------------ Integrals

static const double PLACES[8] = {0.9914553711208126, 0.9491079123427585, 0.8648644233597691, 0.7415311855993944, 0.5860872354676911, 0.4058451513773972, 0.2077849550078985, 0};
static const double KRONROD[8] = {0.0229353220105292, 0.0630920926299786, 0.1047900103222502, 0.1406532597155259, 0.1690047266392679, 0.1903505780647854, 0.2044329400752989, 0.2094821410847278};
static const double GAUSS[4] = {0.1294849661688697, 0.2797053914892767, 0.3818300505051189, 0.4179591836734694};     // of the places 2, 4, 6 and 8

struct Piece { double a, b, kronrod, gauss; };
static Piece piece(const std::function<double(double)>& f, double a, double b, std::vector<std::vector<std::string>>* table = nullptr) {
    Piece p{a, b, 0, 0};
    const double c = (a + b) / 2, h = (b - a) / 2;
    for (int i = 0; i < 15; i++) {
        const int k = i < 8 ? i : 14 - i;
        const double at = i < 8 ? c - h * PLACES[k] : c + h * PLACES[k], v = f(at);
        p.kronrod += h * KRONROD[k] * v;
        if (k % 2) p.gauss += h * GAUSS[k / 2] * v;
        if (table) table->push_back({real(at, 8), real(v, 8), real(KRONROD[k], 8), k % 2 ? real(GAUSS[k / 2], 8) : ""});
    }
    return p;
}

static void quadrature(Worked& out, const NodePtr& body, const std::string& x, double a, double b, const Context& c, bool known) {
    const auto f = [&](double v) { Values values = c.values; values[x] = v; try { const Value r = compute(body, values, c.functions); return r.complex && std::fabs(r.im) > 1e-9 ? (double)NAN : r.re; } catch (const ExpressionError&) { return (double)NAN; } };
    std::vector<std::vector<std::string>> table = {{letter(x), "f(" + letter(x) + ")", words("weight of 15"), words("weight of 7")}};
    const Piece first = piece(f, a, b, &table);
    if (!std::isfinite(first.kronrod)) return;
    Writer w(out, "quadrature", known ? "The same integral, with numbers" : "The integral, with numbers");
    auto& step = w.say("Calculate the function at 15 places, that are closer together near the ends. Multiply each value by its weight, and by half of the length.", {"\\int_{" + shortest(a) + "}^{" + shortest(b) + "}f(" + letter(x) + ")d" + letter(x) + "\\approx " + shortest((b - a) / 2) + "\\sum w_{i}f(" + letter(x) + "_{i})"});
    step.table = table;
    w.say("With the 15 weights, and with the 7 of the last column, which use values that are already there. Their difference says how good it is.", {"\\operatorname{15}:\\ \\ " + real(first.kronrod, 14), "\\operatorname{7}:\\ \\ " + real(first.gauss, 14), "\\operatorname{difference}:\\ \\ " + real(std::fabs(first.kronrod - first.gauss), 2)});
    std::vector<Piece> all = {first};
    const auto total = [&] { double s = 0; for (const Piece& p : all) s += p.kronrod; return s; };
    const auto wrong = [&](const Piece& p) { return std::fabs(p.kronrod - p.gauss); };
    int cuts = 0;
    for (; cuts < 60; cuts++) {
        const auto worst = std::max_element(all.begin(), all.end(), [&](const Piece& p, const Piece& q) { return wrong(p) < wrong(q); });
        if (wrong(*worst) < 1e-10 * std::max(std::fabs(total()), 1e-3)) break;
        const Piece p = *worst;
        *worst = piece(f, p.a, (p.a + p.b) / 2);
        all.push_back(piece(f, (p.a + p.b) / 2, p.b));
    }
    if (cuts) {
        std::sort(all.begin(), all.end(), [](const Piece& p, const Piece& q) { return p.a < q.a; });
        auto& more = w.say("That is not enough. So the piece with the largest difference is cut in two halves, again and again, until all of them are good. After " + std::to_string(cuts) + (cuts == 1 ? " cut" : " cuts") + " there are these pieces" + (all.size() > 10 ? ", and more." : "."));
        more.table = {{words("from"), words("to"), words("integral"), words("difference")}};
        for (size_t i = 0; i < std::min<size_t>(all.size(), 10); i++) more.table.push_back({real(all[i].a), real(all[i].b), real(all[i].kronrod, 10), real(wrong(all[i]), 2)});
    } else w.say("The difference is already smaller than the digits that are shown, so nothing is cut.");
    w.say("Add all the pieces.", {"\\approx " + real(total(), 12)});
    w.part.result = {total()};
    w.part.note = known ? "The program has a formula for this integral, so it does not need these numbers. They are a test of it." : "The program does it in the same way, with several pieces from the start, and with a change of the letter when an end is infinite or the function grows without a limit there.";
}

// The integral of each formula, between the places where the function jumps
static void piecesSteps(Worked& out, Ex f, const std::string& x, const NodePtr& integral, const Context& c) {
    const Ex first = withValues(read(integral->args[0], c), c.values), last = withValues(read(integral->args[1], c), c.values);
    std::vector<IntegralPiece> pieces;
    const Ex answer = integralInPieces(f, x, first, last, c.values, pieces);
    if (pieces.size() < 2 || pieces.size() > 24) return;
    const std::string X = letter(x);
    const auto limits = [&](Ex a, Ex b) { return "\\int _{" + termText(a) + "}^{" + termText(b) + "}"; };
    Writer w(out, "integral", "The integral, piece by piece");
    auto& where = w.say("The function jumps, or it has a corner, so one formula is not enough. Cut the integral at those places: in the middle of each piece it is only one of its formulas.", {limits(first, last) + inside(f) + "d" + X});
    where.table = {{words("from"), words("to"), words("the function there")}};
    for (const IntegralPiece& p : pieces) where.table.push_back({termText(p.first), termText(p.last), termText(p.inside)});
    std::set<Ex> done;
    for (const IntegralPiece& p : pieces) {
        if (p.inside->is(0) || !done.insert(p.inside).second || done.size() > 3) continue;
        const IntegralSteps s = stepsOf(p.inside, x, 60);
        if (!s.answer) continue;
        w.say(done.size() == 1 ? "Look for a function whose slope is the formula." : "The same for the next formula.", {"\\int " + inside(p.inside) + "d" + X});
        for (const IntegralSteps::Line& l : s.lines) w.say(l.rule + "." + (l.help.empty() ? "" : " " + l.help + (l.help.back() == '.' ? "" : ".")), {"=" + l.latex});
    }
    auto& values = w.say("The value of each piece is the difference between its ends.");
    std::vector<Ex> all;
    for (const IntegralPiece& p : pieces) { all.push_back(p.value); if (values.formulas.size() < 10 && !p.inside->is(0)) values.formulas.push_back(limits(p.first, p.last) + inside(p.inside) + "d" + X + "=" + termText(shortest(p.value))); }
    const Ex total = answer ? answer : add(all);
    w.say("Add all of them.", {"=" + termText(shortest(total))});
    if (const double v = numberOf(total, c.values); std::isfinite(v)) { w.add("\\approx " + real(v, 12)); w.part.result = {v}; }
}

void integralSteps(Worked& out, const NodePtr& integral, const Context& c) {
    const bool open = integral->type == Node::Type::Antiderivative;
    const std::string x = integral->name, X = letter(x);
    const NodePtr body = open ? integral->args[0] : integral->args[2];
    Values values = c.values;
    values.erase(x);
    const Context here{c.functions, values};
    Ex f = nullptr;
    try { f = withValues(read(body, here), values, {x}); } catch (const std::exception&) {}
    IntegralSteps s;
    const auto number = [&](const NodePtr& n) { try { const Value v = compute(n, values, c.functions); return v.complex && v.im != 0 ? (double)NAN : v.re; } catch (const std::exception&) { return (double)NAN; } };
    // A function with jumps has no formula for all of it
    static const std::set<std::string> breaks = {"sign", "abs", "floor", "ceil", "round", "mod", "min", "max", "step", "rect"};
    const std::function<bool(Ex)> broken = [&](Ex e) { return ((e->form == Form::Call && breaks.count(e->name)) || e->form == Form::Choose ? has(e, x) : false) || std::any_of(e->args.begin(), e->args.end(), broken); };
    const bool pieces = f && broken(f);
    if (f && !onlyNumbers(f) && (open || !pieces) && !(f->unit && std::isinf(number(integral->args[open ? 0 : 1])))) try { s = stepsOf(f, x, 200); } catch (const std::exception&) {}
    const double a = open ? NAN : number(integral->args[0]), b = open ? NAN : number(integral->args[1]);
    double answer = NAN;
    if (pieces && !open) piecesSteps(out, f, x, integral, here);
    if (s.answer) {
        Writer w(out, "integral", open ? "The integral, rule by rule" : "The integral, with its formula");
        w.say("Find a function whose slope is this one.", {"\\int " + inside(f) + "d" + X});
        size_t count = 0;
        for (const IntegralSteps::Line& l : s.lines) { if (++count > 24) { w.say("The other lines use the same rules."); break; } w.say(l.rule + "." + (l.help.empty() ? "" : " " + l.help + (l.help.back() == '.' ? "" : ".")), {"=" + l.latex}); }
        if (open) w.say("Any number can be added, because its slope is 0.", {termText(s.answer) + "+C"});
        else {
            const auto end = [&](const NodePtr& n) -> Ex { try { return withValues(read(n, here), values); } catch (const std::exception&) { return nullptr; } };
            const Ex first = end(integral->args[0]), last = end(integral->args[1]);
            Ex top = nullptr, bottom = nullptr;
            if (first && last && std::isfinite(a) && std::isfinite(b)) { try { top = substitute(s.answer, symbol(x), last); bottom = substitute(s.answer, symbol(x), first); } catch (const AlgebraError&) {} }
            const double A = bottom ? numberOf(bottom, values) : NAN, B = top ? numberOf(top, values) : NAN;
            // The formula can jump between both ends, and then the difference is not the integral
            Values at = values;
            const double exact = number(integral);
            if (std::isfinite(A) && std::isfinite(B) && std::fabs(B - A - exact) < 1e-6 * (1 + std::fabs(exact))) {
                w.say("The integral is the difference between both ends.", {"F(" + X + ")=" + termText(s.answer), "F\\left(" + termText(last) + "\\right)-F\\left(" + termText(first) + "\\right)=" + real(B, 10) + "-" + signedPart(real(A, 10)) + "=" + real(B - A, 12)});
                answer = B - A;
                w.part.result = {answer};
            } else if (std::isfinite(exact)) {
                w.say(std::isfinite(a) && std::isfinite(b) ? "This formula cannot be used at both ends as it is, because it jumps, or it has no value there. The program uses its limits at each side of those places." : "An end is infinite, so the value there is the limit of this formula.", {"\\approx " + real(exact, 12)});
                answer = exact;
            }
        }
    }
    if (!open && std::isfinite(a) && std::isfinite(b) && a < b) quadrature(out, body, x, a, b, here, s.answer != nullptr || pieces);
    else if (!open && (std::isinf(a) || std::isinf(b))) {
        const double exact = number(integral);
        if (!std::isfinite(exact) || !f) return;
        Writer w(out, "quadrature", "The same integral, with numbers");
        const bool both = std::isinf(a) && std::isinf(b);
        w.say("An end is infinite. Another letter takes all of that to a piece with two ends.", {both ? X + "=\\frac{u}{1-u^{2}},\\ \\ d" + X + "=\\frac{1+u^{2}}{(1-u^{2})^{2}}du" : std::isinf(b) ? X + "=" + shortest(a) + "+\\frac{u}{1-u},\\ \\ d" + X + "=\\frac{1}{(1-u)^{2}}du" : X + "=" + shortest(b) + "-\\frac{u}{1-u},\\ \\ d" + X + "=\\frac{1}{(1-u)^{2}}du"});
        const auto g = [&](double u) {
            const double v = both ? u / (1 - u * u) : std::isinf(b) ? a + u / (1 - u) : b - u / (1 - u), d = both ? (1 + u * u) / ((1 - u * u) * (1 - u * u)) : 1 / ((1 - u) * (1 - u));
            const double r = numberOf(f, with(values, {x}, {v})) * d;
            return std::isfinite(r) ? r : 0;
        };
        const double low = both ? -1 : 0;
        auto& step = w.say("Then it is as any other one: 15 places in each piece, and more pieces until nothing changes.");
        step.table = {{words("pieces"), words("integral"), words("difference with 7 places")}};
        double sum = 0;
        for (int n = 1; n <= 256; n *= 2) {
            double s15 = 0, s7 = 0;
            for (int i = 0; i < n; i++) { const Piece p = piece(g, low + (1 - low) * i / n, low + (1 - low) * (i + 1) / n); s15 += p.kronrod; s7 += p.gauss; }
            step.table.push_back({std::to_string(n), real(s15, 14), real(std::fabs(s15 - s7), 2)});
            const bool done = std::fabs(s15 - s7) < 1e-10 * std::max(std::fabs(s15), 1e-6);
            sum = s15;
            if (done) break;
        }
        if (std::fabs(sum - exact) > 1e-4 * (1 + std::fabs(exact))) { w.part.steps.clear(); return; }     // a wave that does not end needs another method
        w.part.result = {sum};
        w.say("", {"\\approx " + real(sum, 12)});
    }
}

// ------------------------------------------------------------------ Series of powers

void taylorSteps(Worked& out, const Question& q, const Context& c) {
    const std::string x = q.names[0], X = letter(x);
    Values values = c.values;
    values.erase(x);
    const Context here{c.functions, values};
    const Ex f = withValues(read(q.nodes[0], here), values, {x}), at = withValues(read(q.nodes[1], here), values);
    const int last = (int)q.numbers[0];
    if (isEndless(at)) return;
    const PowerSeries s = powerSeries(f, x, at, last);
    const bool usual = !s.logs && std::all_of(s.terms.begin(), s.terms.end(), [](const PowerSeries::Term& t) { return t.power.integer() && t.power.n >= 0; });
    Writer w(out, "taylor", "The series, term by term");
    const Ex base = minus(symbol(x), at);
    if (!usual) {
        w.say("The function has no value at this place, or its slope is infinite there. So the series also has powers under 0 or fractions of them, and the derivatives cannot be used.", {termText(f)});
        w.say("The program divides and multiplies the known series of its pieces, as polynomials. These are the terms.");
        auto& step = w.part.steps.back();
        step.table = {{words("power"), words("coefficient")}};
        for (const PowerSeries::Term& t : s.terms) if (step.table.size() < 14) step.table.push_back({termText(num(t.power)), termText(t.c)});
        return;
    }
    auto& step = w.say("Take one derivative after the other, and calculate each one at " + x + " = " + std::string(at->isNumber() ? real(at->number.value()) : "a") + ". Its term is that number, over the factorial.", {"\\frac{f^{(n)}(a)}{n!}(" + X + "-a)^{n},\\ \\ a=" + termText(at)});
    step.table = {{"n", "f^{(n)}(" + X + ")", "f^{(n)}(a)", "n!", words("term")}};
    Ex d = f;
    double factorial = 1;
    std::vector<Ex> sum;
    for (int n = 0; n <= last && n <= 12; n++) {
        if (n) { d = differentiate(d, x); for (const Ex other : {expand(d), together(d)}) if (sizeOf(other) < sizeOf(d)) d = other; factorial *= n; }
        if (sizeOf(d) > 400) { w.say("The next derivatives are too long to write. The program does not need them: it multiplies the known series of the pieces."); break; }
        Ex coefficient = num(0);
        for (const PowerSeries::Term& t : s.terms) if (t.power == Rational(n)) coefficient = t.c;
        Ex value = nullptr;
        try { value = expand(times(coefficient, num((int64_t)factorial))); } catch (const AlgebraError&) { break; }
        const Ex term = times(coefficient, power(base, num(n)));
        sum.push_back(term);
        const std::string text = termText(d);
        step.table.push_back({std::to_string(n), text.size() > 150 ? "..." : text, termText(value), real(factorial, 12), termText(term)});
    }
    w.say("Add the terms that are not 0.", {termText(f) + "\\approx " + termText(add(sum))});
    if (std::isfinite(s.radius) || std::isinf(s.radius)) w.say(s.whole ? "It is a polynomial, so the series ends, and it is equal everywhere." : std::isinf(s.radius) ? "With more terms it follows the function everywhere." : "It only follows the function until the nearest place where the function breaks, also between the complex numbers.", std::isinf(s.radius) ? std::vector<std::string>{} : std::vector<std::string>{"\\left|" + termText(base) + "\\right|<" + shortest(s.radius)});
    // How good it is
    const double a = numberOf(at, values), r = std::isfinite(s.radius) ? s.radius : 2;
    if (!std::isfinite(a) || s.whole) return;
    auto& test = w.say("How near it is, at some places.");
    test.table = {{X, words("function"), words("series"), words("difference")}};
    const Ex all = add(sum);
    for (const double k : {0.1, 0.25, 0.5}) {
        const double p = a + k * r, u = numberOf(f, with(values, {x}, {p})), v = numberOf(all, with(values, {x}, {p}));
        if (std::isfinite(u) && std::isfinite(v)) { test.table.push_back({real(p), real(u, 10), real(v, 10), real(std::fabs(u - v), 2)}); if (k == 0.1) w.part.result = {u, v}; }
    }
    if (test.table.size() == 1) w.part.steps.pop_back();
}

} // namespace byhand
