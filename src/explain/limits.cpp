// Limits, sums, transforms and residues
#include "algebra/limit.h"
#include "algebra/sums.h"
#include "algebra/transforms.h"
#include "explain/parts.h"

#include <algorithm>
#include <cstring>

namespace byhand {

using C = std::complex<double>;

static std::string valueText(Ex e) { return e == infinity() ? "\\infty " : e == negative(infinity()) ? "-\\infty " : termText(e); }
static std::string limitText(const std::string& x, Ex a, Side side, const std::string& body) {
    return "\\lim _{" + letter(x) + "\\to " + valueText(a) + (side == Side::Right ? "^{+}" : side == Side::Left ? "^{-}" : "") + "}" + body;
}
static std::string whole(const std::string& t) { return "\\left(" + t + "\\right)"; }

static std::string quotient(Ex top, Ex bottom) { return bottom->is(1) ? whole(termText(top)) : "\\frac{" + termText(top) + "}{" + termText(bottom) + "}"; }

// 0/0 as the tables of a book write it
static std::string kindOf(Ex v) { return !v ? "?" : isEndless(v) ? "\\infty " : v->is(0) ? "0" : "c"; }

// What it does near the place, with numbers, and the jump to the end
static void approach(Worked& out, Ex f, const std::string& x, Ex a, Side side, const Values& values, bool known) {
    const bool far = isEndless(a);
    const double place = far ? 0 : numberOf(a, values), sign = far ? (a == infinity() ? 1 : -1) : side == Side::Left ? -1 : 1;
    if (!std::isfinite(place)) return;
    const auto at = [&](double h) { return numberOf(f, with(values, {x}, {far ? sign / h : place + sign * h})); };
    std::vector<double> s;
    const double first = 0.5;
    for (int k = 0; k < 7; k++) s.push_back(at(std::ldexp(first, -k)));
    if (std::any_of(s.begin(), s.end(), [](double v) { return !std::isfinite(v); })) return;
    Writer w(out, "extrapolation", known ? "The same limit, with numbers" : "The limit, with numbers");
    auto& step = w.say(far ? "Calculate the function each time two times farther." : "Calculate the function at places that are each time at half of the distance.");
    const auto grow = std::fabs(s[6] - s[5]) >= 0.97 * std::fabs(s[5] - s[4]) && std::fabs(s[6]) > 1.4 * std::fabs(s[3]);
    // Richardson: the error is proportional to h, then to h^2...
    std::vector<std::vector<double>> t = {s};
    if (!grow) for (int j = 1; j <= 3; j++) { std::vector<double> n; for (size_t i = 1; i < t.back().size(); i++) n.push_back((std::ldexp(t.back()[i], j) - t.back()[i - 1]) / (std::ldexp(1.0, j) - 1)); t.push_back(n); }
    step.table = {{"h", letter(x), "f(" + letter(x) + ")"}};
    if (!grow) for (const char* n : {"without h", "without h squared", "without h cubed"}) step.table[0].push_back(words(n));
    for (int k = 0; k < 7; k++) {
        const double h = std::ldexp(first, -k);
        std::vector<std::string> line = {real(h), real(far ? sign / h : place + sign * h, 8), real(s[k], 10)};
        for (size_t j = 1; j < t.size(); j++) line.push_back(k >= (int)j ? real(t[j][k - j], 10) : "");
        step.table.push_back(line);
    }
    if (grow) { w.say("Each value is larger than the one before, and it does not slow down. So it has no end.", {s[6] > 0 ? "\\infty " : "-\\infty "}); return; }
    const double end = known ? numberOf(limitOf(f, x, a, side).value, values) : NAN;
    if (std::isfinite(end) && std::fabs(t[3].back() - end) > 1e-3 * (1 + std::fabs(end))) {
        w.say("The other columns remove the parts of the error that are proportional to h, to its square and to its cube. Here the error is of another kind, such as a logarithm or a root, so they help less, and the values go slowly to the limit.", {"\\to " + real(end)});
        return;
    }
    w.say("The other columns remove the part of the error that is proportional to h, to its square and to its cube, with the two values of the left. So they arrive before.", {"\\frac{2^{p}A(h/2)-A(h)}{2^{p}-1}", "\\approx " + real(t[3].back(), 9)});
    w.part.result = {t[3].back()};
    w.part.note = "The program halves the distance up to 40 times. It has three tables: this one, one for square roots, and the one of Wynn, and it takes the value that changes least.";
}

static void oneSide(Writer& w, Ex f, const std::string& x, Ex a, Side side, const Values& values) {
    const Limit answer = limitOf(f, x, a, side);
    const auto limit = [&](Ex e) -> Ex { const Limit l = limitOf(e, x, a, side); return l.value; };
    if (!isEndless(a)) {
        Ex direct = nullptr;
        try { direct = expand(substitute(f, symbol(x), a)); } catch (const std::exception&) {}
        const double v = direct ? numberOf(direct, values) : NAN;
        if (direct && std::isfinite(v) && answer.value && !isEndless(answer.value) && std::fabs(v - numberOf(answer.value, values)) < 1e-9 * (1 + std::fabs(v))) {
            w.say("Put the place in the function. Nothing strange happens there, so its value is the limit.", {limitText(x, a, side, whole(termText(f))) + "=" + termText(answer.value)});
            return;
        }
    }
    Ex now = f;
    std::string before;
    for (int turn = 0; turn < 6; turn++) {
        Ex top = nullptr, bottom = nullptr;
        // e^(...) and a power with the letter in both: the limit goes inside of the exponential
        if (now->form == Form::Power && has(now->args[1], x) && turn == 0) {
            const Ex exponent = now->args[0]->form == Form::Constant ? now->args[1] : times(now->args[1], ln(now->args[0])), inner = limit(exponent);
            if (!inner) break;
            w.say(now->args[0]->form == Form::Constant ? "The exponential has no jumps, so it is enough to know the limit of its exponent." : "The letter is below and in the exponent. Write it as an exponential, and look for the limit of the exponent.", {termText(now) + "=e^{" + termText(exponent) + "}"});
            oneSide(w, exponent, x, a, side, values);
            w.say("Go back to the exponential.", {limitText(x, a, side, whole(termText(now))) + "=" + (inner == infinity() ? "e^{\\infty }=\\infty " : inner == negative(infinity()) ? "e^{-\\infty }=0" : "e^{" + termText(inner) + "}=" + (answer.value ? valueText(answer.value) : ""))});
            return;
        }
        fraction(now, top, bottom);
        Ex u = has(top, x) ? limit(top) : top, v = has(bottom, x) ? limit(bottom) : bottom;
        if (!has(bottom, x) && now->form == Form::Product) {                           // infinity by 0: one of them goes below
            for (const Ex g : now->args) {
                const Ex l = has(g, x) ? limit(g) : nullptr, rest = over(now, g), r = l && l->is(0) ? limit(rest) : nullptr;
                if (!r || !isEndless(r)) continue;
                // The infinite part goes below when it is a power, because its derivative is simpler
                const bool power_ = rest->form == Form::Symbol || rest->form == Form::Power;
                top = power_ ? g : rest; bottom = power(power_ ? rest : g, num(-1));
                w.say("One factor goes to 0 and the rest grows without an end. Write one of them below, so it is a quotient.", {termText(now) + "=\\frac{" + termText(top) + "}{" + termText(bottom) + "}"});
                u = limit(top); v = limit(bottom);
                break;
            }
        }
        if (!u || !v) break;
        const bool zero = u->is(0) && v->is(0), endless = isEndless(u) && isEndless(v);
        if (!zero && !endless) {
            if (!answer.value) break;
            if (!has(bottom, x) && bottom->isNumber() && turn == 0) break;
            const std::string kind = "\\frac{" + valueText(u) + "}{" + valueText(v) + "}";
            w.say(isEndless(u) ? "Now only the top grows without an end." : isEndless(v) ? "Now only the bottom grows without an end, so the quotient goes to 0." : v->is(0) ? "The bottom goes to 0 and the top does not, so the quotient grows without an end. Its sign is the one of both near the place." : "Now both parts have a limit, and the bottom does not go to 0. So the limit is their quotient.",
                  {limitText(x, a, side, quotient(top, bottom)) + "=" + (isEndless(answer.value) || answer.value->is(0) || v->is(1) || termText(answer.value) == kind ? "" : kind + "=") + valueText(answer.value)});
            return;
        }
        const Ex dt = differentiate(top, x), db = differentiate(bottom, x);
        if (sizeOf(dt) > 60 || sizeOf(db) > 60 || db->is(0)) break;
        Ex next = nullptr;
        try { next = together(over(dt, db)); const Ex e = expand(next); if (sizeOf(e) < sizeOf(next)) next = e; } catch (const AlgebraError&) { break; }
        if (next == now) break;
        w.say(std::string(turn ? "It is again " : "Both parts go to ") + (zero ? (turn ? "0/0" : "0") : turn ? "infinity over infinity" : "infinity") + (turn ? ", so do the same again." : ", so the quotient does not say anything yet. With the rule of L'Hopital, the derivatives of both have the same limit."),
              {limitText(x, a, side, quotient(top, bottom)) + "=\\frac{" + kindOf(u) + "}{" + kindOf(v) + "}", "\\to " + limitText(x, a, side, quotient(dt, db)) + (termText(next) == termText(over(dt, db)) || termText(next) == quotient(dt, db) ? "" : "=" + limitText(x, a, side, whole(termText(next))))});
        now = next;
    }
    if (!w.part.steps.empty() && w.part.steps.back().formulas.size() > 1) w.say("These derivatives do not become simpler. So the program does it in another way:");
    // The way of the program: the part that grows most
    if (!isEndless(a)) {
        const Ex t = symbol("t"), place = side == Side::Left ? minus(a, over(num(1), t)) : plus(a, over(num(1), t));
        try { w.say("Move the place to infinity.", {letter(x) + "=" + termText(place), termText(f) + "\\to " + termText(together(substitute(f, symbol(x), place)))}); } catch (const AlgebraError&) {}
    }
    if (answer.value) w.say("Compare how fast each part changes. A logarithm is slower than any power, a power is slower than any exponential, and only the fastest part decides.", {limitText(x, a, side, whole(termText(f))) + "=" + valueText(answer.value)});
    else if (!answer.why.empty()) w.say(answer.why + ".");
}

void limitSteps(Worked& out, const NodePtr& node, const Context& c) {
    const std::string x = node->name;
    Values values = c.values;
    values.erase(x);
    const Context here{c.functions, values};
    const Ex f = withValues(read(node->args[2], here), values, {x}), a = withValues(read(node->args[0], here), values);
    const Side side = node->op == 'p' ? Side::Right : node->op == 'm' ? Side::Left : Side::Both;
    if (!has(f, x)) return;
    const Limit answer = limitOf(f, x, a, side);
    {
        Writer w(out, "limit", "The limit, by hand");
        const bool both = side == Side::Both && !isEndless(a);
        const Limit left = both ? limitOf(f, x, a, Side::Left) : answer, right = both ? limitOf(f, x, a, Side::Right) : answer;
        if (both && left.value != right.value && (left.value || right.value)) {
            w.say("Look at each side alone, because they are different.");
            w.say("From the left:"); oneSide(w, f, x, a, Side::Left, values);
            w.say("From the right:"); oneSide(w, f, x, a, Side::Right, values);
            w.say(!answer.why.empty() ? answer.why + "." : left.value && right.value ? "Both sides do not arrive at the same place, so there is no limit." : "One of the sides has no limit, so there is none.");
        } else {
            oneSide(w, f, x, a, both ? Side::Right : side, values);
            if (both && answer.value) w.say("From the left it is the same, so this is the limit from both sides.");
        }
        if (answer.value && !isEndless(answer.value)) w.part.result = {numberOf(answer.value, values)};
    }
    if (answer.none && !answer.left) return;
    approach(out, f, x, a, side, values, answer.value != nullptr);
}

void manyLimitSteps(Worked& out, const Question& q, const Context& c) {
    Values values = c.values;
    for (const std::string& n : q.names) values.erase(n);
    const Context here{c.functions, values};
    std::vector<Ex> places;
    for (size_t i = 0; i + 1 < q.nodes.size(); i++) places.push_back(read(q.nodes[i], here));
    const Ex f = withValues(read(q.nodes.back(), here), values, q.names);
    const ManyLimit m = limitOfMany(f, q.names, places);
    Writer w(out, "limit", "The limit, by the paths");
    std::string point, letters;
    for (size_t i = 0; i < places.size(); i++) { point += (i ? "," : "") + termText(places[i]); letters += (i ? "," : "") + letter(q.names[i]); }
    w.say("A point of the plane has infinitely many ways to arrive, and the limit must be the same with all of them. So first try some.", {"(" + letters + ")\\to (" + point + "):\\ \\ " + termText(f)});
    if (!m.paths.empty()) {
        auto& step = w.say("Put each path in the function, so only one letter remains.");
        step.table = {{words("path"), words("limit")}};
        for (const auto& [path, value] : m.paths) step.table.push_back({symbolsToLatex(path), value ? valueText(value) : words("none")});
    }
    if (m.none) w.say((m.why.empty() ? std::string("Two paths have different values") : m.why) + ". So there is no limit.");
    else if (m.value) {
        w.say(std::string(m.proven ? "All of them agree, and that is not a proof. This one is: " : "All of them agree, but that is not a proof. ") + m.proof + (m.proof.empty() || m.proof.back() == '.' ? "" : "."), {"\\to " + valueText(m.value)});
        if (!isEndless(m.value)) w.part.result = {numberOf(m.value, values)};
    }
}

// ------------------------------------------------------------------ Sums

void sumSteps(Worked& out, const NodePtr& node, const Context& c) {
    const std::string n = node->name, N = letter(n);
    const char op = node->op;
    Values values = c.values;
    values.erase(n);
    const Context here{c.functions, values};
    Ex t = nullptr, first = nullptr, last = nullptr;
    try { t = withValues(read(node->args[2], here), values, {n}); first = withValues(read(node->args[0], here), values); last = withValues(read(node->args[1], here), values); } catch (const std::exception&) {}
    if (!t || !first || !last || isEndless(first)) return;
    const std::string sign = op == '*' ? "\\prod " : "\\sum ", text = sign + "_{" + N + "=" + termText(first) + "}^{" + valueText(last) + "}" + inside(t);
    const double from = numberOf(first, values);
    const auto term = [&](double k) { return numberOf(t, with(values, {n}, {k})); };
    if (!isEndless(last)) {
        const Ex closed = closedSum(op, t, n, first, last);
        const double to = numberOf(last, values);
        if (std::isfinite(from) && std::isfinite(to) && to - from < 1e6 && to >= from && std::isfinite(term(from))) {
            Writer w(out, "sum", op == '*' ? "The product, one after the other" : "The sum, one after the other");
            auto& step = w.say(op == '*' ? "Multiply the terms in order." : "Add the terms in order.", {text});
            step.table = {{N, words("term"), op == '*' ? words("product") : words("sum")}};
            double s = op == '*' ? 1 : 0;
            for (double k = from; k <= to + 1e-9; k++) {
                const double v = term(k);
                s = op == '*' ? s * v : s + v;
                if (k < from + 8 || k > to - 2) step.table.push_back({real(k), real(v, 8), real(s, 12)});
                else if (k == from + 8) step.table.push_back({"...", "...", "..."});
            }
            w.part.result = {s};
        }
        if (closed && op == '+' && !has(closed, n)) {
            Writer w(out, "sum", "The sum, with a formula");
            w.say("Look for a function T whose difference between two places is the term. Then everything in the middle cancels.", {"T(" + N + "+1)-T(" + N + ")=" + termText(t)});
            // T is the sum until n - 1
            Ex T = nullptr;
            try { T = closedSum(op, t, n, first, minus(symbol("m"), num(1))); } catch (const std::exception&) {}
            if (T && !has(T, "m")) T = nullptr;
            if (T) {
                T = substitute(T, symbol("m"), symbol(n));
                w.say("This one does it.", {"T(" + N + ")=" + termText(T)});
                Ex difference = nullptr;
                try { difference = minus(substitute(T, symbol(n), plus(symbol(n), num(1))), T); } catch (const std::exception&) {}
                if (difference) {
                    std::string test;
                    for (const double k : {1.0, 2.0, 3.0}) { const double a = numberOf(difference, with(values, {n}, {k})), b = term(k); if (std::isfinite(a) && std::isfinite(b)) test += (test.empty() ? "" : ",\\ \\ ") + N + "=" + real(k) + ":\\ " + real(a) + "=" + real(b); }
                    if (!test.empty()) w.say("A test: its difference, and the term.", {test});
                }
            }
            w.say("So the sum only needs both ends.", {text + "=" + termText(closed)});
        }
        return;
    }
    const Series s = seriesOf(op, t, n, first, last);
    {
        Writer w(out, "sum", op == '*' ? "Does the product have an end?" : "Does the sum have an end?");
        Ex go = limitOf(t, n, infinity(), Side::Both).value;
        const bool signs = !go && op == '+' && (go = limitOf(call("abs", {t}), n, infinity(), Side::Both).value) != nullptr;      // they alternate, so only their size can have a limit
        const bool dies = go && go->is(op == '*' ? 1 : 0);
        w.say(op == '*' ? "First, the factors must go to 1." : signs ? "First, the terms must go to 0. Their signs change, so look only at their size." : "First, the terms must go to 0.", {"\\lim _{" + N + "\\to \\infty }" + (signs ? "\\left|" + termText(t) + "\\right|" : inside(t)) + "=" + (go ? valueText(go) : "\\operatorname{none}")});
        if (!dies && go) w.say(op == '*' ? "They do not, so the product does not converge to a number that is not 0." : "They do not, so the sum has no end.");
        else if (op == '+') {
            Ex r = nullptr, limit = nullptr;
            try { r = together(over(substitute(t, symbol(n), plus(symbol(n), num(1))), t)); limit = limitOf(call("abs", {r}), n, infinity(), Side::Both).value; } catch (const std::exception&) {}
            if (r && limit) {
                const double v = isEndless(limit) ? INFINITY : numberOf(limit, values);
                w.say("Then, the quotient of two terms that are next to each other.", {"\\left|\\frac{t(" + N + "+1)}{t(" + N + ")}\\right|=\\left|" + termText(r) + "\\right|\\to " + valueText(limit)});
                if (!std::isnan(v)) w.say(std::fabs(v - 1) < 1e-12 ? "It is 1, and this test does not decide. So look at how fast the terms go to 0: they must be faster than 1/n." : v < 1 ? "It is less than 1, so the terms decrease as the ones of a geometric series, and the sum converges." : "It is more than 1, so the terms grow, and the sum has no end.");
                else w.say("It must be less than 1.");
            }
        }
        if (!s.why.empty()) w.say(s.why + ".");
        if (s.condition) w.say("So it only converges here.", {termText(s.condition)});
        if (s.value) w.say(s.converges < 0 ? "It grows without an end." : "Its value comes from a series that is known, or from partial fractions.", {text + "=" + valueText(s.value)});
    }
    if (op != '+' || s.converges < 0 || !std::isfinite(from)) return;
    // The partial sums, and Aitken or Wynn
    std::vector<double> sums;
    double total = 0;
    for (int k = 0; k < 13; k++) { const double v = term(from + k); if (!std::isfinite(v)) return; total += v; sums.push_back(total); }
    const double answer = s.value && !isEndless(s.value) ? numberOf(s.value, values) : NAN;
    Writer w(out, "extrapolation", "The sum, with numbers");
    auto& step = w.say("Add the first terms. The next columns are the algorithm of Wynn: each number needs the one before in its column, and the ones of two columns to the left. Only one of every two columns is an answer, and these are the ones here.", {"e_{k+1}^{n}=e_{k-1}^{n+1}+\\frac{1}{e_{k}^{n+1}-e_{k}^{n}}"});
    std::vector<std::vector<double>> good = {sums};
    std::vector<double> a(sums.size() + 1, 0.0), b = sums;
    for (int j = 1; j <= 6; j++) {
        std::vector<double> next;
        bool lost = false;
        for (size_t i = 0; i + 1 < b.size(); i++) { const double d = b[i + 1] - b[i]; if (std::fabs(d) < 1e-13 * std::max(std::fabs(total), 1e-3) && j % 2) { lost = true; break; } next.push_back(a[i + 1] + 1 / d); }
        if (lost || next.empty()) break;
        a = b; b = next;
        if (j % 2 == 0) good.push_back(b);
    }
    step.table = {{N, words("term"), words("sum")}};
    for (size_t j = 1; j < good.size(); j++) step.table[0].push_back("e_{" + std::to_string(2 * j) + "}");
    for (size_t k = 0; k < sums.size(); k++) {
        std::vector<std::string> line = {real(from + (double)k), real(term(from + (double)k), 6), real(sums[k], 11)};
        for (size_t j = 1; j < good.size(); j++) line.push_back(k >= 2 * j && k - 2 * j < good[j].size() ? real(good[j][k - 2 * j], 11) : "");
        step.table.push_back(line);
    }
    const double best = good.back().back();
    std::vector<std::string> ends = {"\\operatorname{sum\\ of\\ 13\\ terms}:\\ \\ " + real(sums.back(), 11), "\\operatorname{last\\ column}:\\ \\ " + real(best, 11)};
    if (!std::isnan(answer)) ends.push_back("\\operatorname{exact}:\\ \\ " + real(answer, 11));
    w.say("With the same terms, the last column is nearer to the end than the sum alone.", ends);
    if (!std::isnan(answer) && std::fabs(best - answer) > 1e-4 * (1e-3 + std::fabs(answer))) w.part.steps.back().text = "Here the terms decrease as a power of 1/n, and the algorithm of Wynn does not win much. The program also tries the ones of Levin, and compares them.";
    else if (!std::isnan(answer)) w.part.result = {best, answer};
    w.part.note = "The program adds up to 400 terms, or thousands when they decrease slowly, and tries three methods: Levin, Wynn, and Levin with groups of terms.";
}

// ------------------------------------------------------------------ Transforms and residues

// One piece of the table
static std::string pieceRule(Ex t, const std::string& x, bool laplace) {
    std::vector<Ex> parts;
    if (t->form == Form::Product) parts = t->args; else parts = {t};
    bool exponent = false, wave = false, powers = false, step = false, delta = false;
    for (const Ex p : parts) {
        if (!has(p, x)) continue;
        if (p->form == Form::Power && p->args[0]->form == Form::Constant) exponent = true;
        else if (p->isCall("sin") || p->isCall("cos")) wave = true;
        else if (p->isCall("delta")) delta = true;
        else if (p->form == Form::Call || p->form == Form::Choose) step = true;
        else powers = true;
    }
    if (delta) return "A delta only takes the value at its place";
    if (step) return "A switch: the integral starts or ends there, which gives a delay";
    if (laplace) return exponent && (wave || powers) ? "The exponential moves s in the transform of the rest" : exponent ? "An exponential gives a simple pole" : wave && powers ? "Multiplied by " + x + ": the derivative of the transform, with the other sign" : wave ? "A wave gives two poles at its frequency, over the imaginary axis" : powers ? "A power: n! over s^(n+1)" : "A constant: over s";
    return exponent && wave ? "The wave moves the spectrum of the rest to both sides" : wave ? "A wave that never ends has all its energy at its frequency" : exponent ? "An exponential that dies away, from the table" : powers ? "From the table" : "A constant has only the frequency 0";
}

static void residueParts(Writer& w, Ex f, const std::string& z, const std::vector<Ex>& poles, std::vector<std::pair<Ex, Ex>>& found) {
    for (const Ex a : poles) {
        // Its order: how many times it must be multiplied until it is finite
        for (int m = 1; m <= 5; m++) {
            Ex g = nullptr, value = nullptr;
            try {
                g = together(times(power(minus(symbol(z), a), num(m)), f));
                // A factor of the bottom that cancels
                Ex d = g;
                double factorial = 1;
                for (int k = 1; k < m; k++) { d = together(differentiate(d, z)); factorial *= k; }
                const Limit l = limitOf(d, z, a, Side::Both);
                if (!l.value || isEndless(l.value)) { const Ex direct = substitute(d, symbol(z), a); const Value v = valueOf(direct, {}); if (std::isfinite(v.re) && std::isfinite(v.im)) value = direct; }
                else value = l.value;
                if (value) value = expand(over(value, num((int64_t)factorial)));
            } catch (const std::exception&) { continue; }
            if (!value) continue;
            const std::string Z = letter(z), limit = "\\lim _{" + Z + "\\to " + termText(a) + "}", base = a->is(0) ? Z : "(" + Z + (coefficient(a).n < 0 ? "+" + termText(negative(a)) : "-" + inside(a)) + ")", open = m > 1 ? "\\left(" : "", close = m > 1 ? "\\right)" : "";
            w.say(m == 1 ? "A simple pole: multiply by what makes it infinite, and take the limit." : "A pole of order " + std::to_string(m) + ": multiply by that power, and take " + std::to_string(m - 1) + (m == 2 ? " derivative" : " derivatives") + ".",
                  {"\\operatorname{Res}_{" + Z + "=" + termText(a) + "}=" + (m <= 2 ? "" : "\\frac{1}{" + std::to_string(m - 1) + "!}") + limit + (m == 1 ? "" : "\\frac{d" + (m == 2 ? "" : "^{" + std::to_string(m - 1) + "}") + "}{d" + Z + (m == 2 ? "" : "^{" + std::to_string(m - 1) + "}") + "}") + open + base + (m > 1 ? "^{" + std::to_string(m) + "}" : "") + "\\cdot " + inside(f) + close + "=" + termText(value)});
            found.push_back({a, value});
            break;
        }
    }
}

void transformSteps(Worked& out, const NodePtr& node, const Context& c) {
    const std::string x = node->name, X = letter(x);
    const char op = node->op;
    Values values = c.values;
    values.erase(x);
    std::set<std::string> targets;
    collectVariables(node->args[0], targets);
    if (std::strchr("LlFf", op)) for (const std::string& t : targets) values.erase(t);
    const Context here{c.functions, values};
    const Ex f = withValues(read(node->args[2], here), values, {x}), target = read(node->args[0], here), second = node->args[1] ? read(node->args[1], here) : num(0);
    const auto of = [&](Ex e) -> Ex { try { const Ex r = transformOf(op, e, x, target, second); return r && !onlyNumbers(r) && r->form != Form::Loop ? r : nullptr; } catch (const std::exception&) { return nullptr; } };
    if (op == 'R' || op == 'O') {
        Writer w(out, "residue", op == 'R' ? "The residue" : "The integral around the circle, with residues");
        Ex top = nullptr, bottom = nullptr;
        fraction(f, top, bottom);
        std::vector<std::pair<Ex, Ex>> found;
        if (op == 'R') residueParts(w, f, x, {target}, found);
        else {
            bool all = false;
            const std::vector<Ex> poles = has(bottom, x) ? exactRoots(bottom, x, all) : std::vector<Ex>{};
            const Value center = valueOf(target, values), radius = valueOf(second, values);
            std::vector<Ex> in;
            std::string text;
            for (const Ex p : poles) {
                const Value v = valueOf(p, values);
                const double far = std::hypot(v.re - center.re, v.im - center.im);
                const bool yes = far < radius.re;
                text += (text.empty() ? "" : ",\\ \\ ") + termText(p) + "\\ \\operatorname{" + (yes ? "inside" : "outside") + "}";
                if (yes && std::find(in.begin(), in.end(), p) == in.end()) in.push_back(p);
            }
            if (poles.empty()) { if (has(bottom, x)) { w.part.steps.clear(); return; } w.say("The function has no poles, so the integral around any closed path is 0.", {"\\oint f(" + X + ")d" + X + "=0"}); return; }
            w.say("The poles are where the bottom is 0. Only the ones inside of the circle matter.", {termText(bottom) + "=0", text});
            residueParts(w, f, x, in, found);
            if (found.size() < in.size()) { w.part.steps.clear(); return; }
            Ex sum = num(0);
            for (const auto& [a, r] : found) sum = plus(sum, r);
            const Ex result = expand(mul({num(2), constantPi(), unitJ(), sum}));
            w.say("Add them, and multiply by a whole turn.", {"\\oint f(" + X + ")d" + X + "=2\\pi j\\cdot " + inside(expand(sum)) + "=" + termText(result)});
            const Value v = valueOf(result, values);
            w.part.result = {v.re, v.im};
        }
        if (op == 'R' && found.empty()) { const Ex r = of(f); if (r) w.say("Write the series of the function at that place, and take the number of 1/(z - a).", {"\\operatorname{Res}=" + termText(r)}); }
        if (op == 'R' && !found.empty()) { const Value v = valueOf(found[0].second, values); w.part.result = {v.re, v.im}; }
        return;
    }
    const bool laplace = op == 'L' || op == 'l', back = op == 'l' || op == 'f';
    Writer w(out, laplace ? "laplace" : "fourier-transform", back ? "The way back, piece by piece" : "The transform, piece by piece");
    const std::string S = termText(target);
    w.say("The definition. It is almost never calculated directly, because a table and a few rules are enough.",
          {op == 'L' ? "F(" + S + ")=\\int _{0}^{\\infty }f(" + X + ")e^{-" + S + " " + X + "}d" + X : op == 'l' ? "f(" + S + ")=\\frac{1}{2\\pi j}\\int _{c-j\\infty }^{c+j\\infty }F(" + X + ")e^{" + X + " " + S + "}d" + X
           : op == 'F' ? "F(" + S + ")=\\int _{-\\infty }^{\\infty }f(" + X + ")e^{-j" + S + " " + X + "}d" + X : "f(" + S + ")=\\frac{1}{2\\pi }\\int _{-\\infty }^{\\infty }F(" + X + ")e^{j" + X + " " + S + "}d" + X});
    Ex all = of(f);
    if (op == 'l') {
        // Simple fractions, by the residues of F(s) e^(s t) at each pole
        Ex top = nullptr, bottom = nullptr;
        fraction(f, top, bottom);
        std::vector<Ex> p, q;
        bool complete = false;
        if (polynomialIn(expand(bottom), x, p) && polynomialIn(expand(top), x, q) && p.size() > 1 && q.size() < p.size()) {
            const std::vector<Ex> poles = exactRoots(bottom, x, complete);
            std::vector<Ex> different;
            for (const Ex a : poles) if (std::find(different.begin(), different.end(), a) == different.end()) different.push_back(a);
            if (!different.empty() && different.size() <= 5 && complete) {
                std::string text;
                for (const Ex a : different) text += (text.empty() ? "" : ",\\ \\ ") + X + "=" + termText(a);
                w.say("The bottom is 0 at the poles. Each one gives an exponential: its real part says if it dies away, and its imaginary part is its frequency.", {termText(bottom) + "=0", text});
                std::vector<std::pair<Ex, Ex>> found;
                residueParts(w, times(f, exponential(times(symbol(x), target))), x, different, found);
                if (found.size() == different.size()) w.say("Add them. A pair of complex poles joins in a wave.");
            }
        }
    } else {
        Ex wide = f;
        try { wide = expand(f); } catch (const AlgebraError&) {}
        std::vector<Ex> pieces;
        if (wide->form == Form::Sum) pieces = wide->args; else pieces = {wide};
        if (pieces.size() <= 8) {
            auto& step = w.say(pieces.size() > 1 ? "The transform of a sum is the sum of the transforms. So take each piece alone." : "Look for it in the table.");
            std::vector<std::vector<std::string>> table = {{words("piece"), words("transform"), words("rule")}};
            for (const Ex p : pieces) {
                const Ex r = of(p);
                if (!r) { table.clear(); break; }
                table.push_back({termText(p), termText(r), words(pieceRule(p, x, laplace))});
            }
            if (table.empty()) w.part.steps.pop_back(); else step.table = table;
        }
    }
    if (!all) { w.part.steps.clear(); return; }
    for (const Ex other : {together(all), expand(all)}) if (sizeOf(other) < sizeOf(all)) all = other;
    w.say("Together.", {(back ? "f(" : "F(") + S + ")=" + termText(all)});
    // A test with the definition, when all of it is real
    if (op == 'L' && target->form == Form::Symbol) for (const double s : {2.0, 3.0, 5.0}) {
        const double answer = numberOf(all, with(values, {target->name}, {s}));
        if (!std::isfinite(answer)) continue;
        double sum = 0;
        const int n = 40000;
        const double end = 40 / s;
        for (int i = 0; i <= n && std::isfinite(sum); i++) { const double t = end * i / n; double v = numberOf(f, with(values, {x}, {t})); if (i == 0 && !std::isfinite(v)) { sum = NAN; break; } sum += (i == 0 || i == n ? 1 : i % 2 ? 4 : 2) * v * std::exp(-s * t); }
        sum *= end / n / 3;
        if (!std::isfinite(sum) || std::fabs(sum - answer) > 1e-3 * (1 + std::fabs(answer))) break;      // a delta, or it grows too fast for this s
        w.say("A test with numbers at " + target->name + " = " + real(s) + ": the integral of the definition, and the answer.", {real(sum, 8) + "\\approx " + real(answer, 8)});
        w.part.result = {sum, answer};
        break;
    }
}

} // namespace byhand
