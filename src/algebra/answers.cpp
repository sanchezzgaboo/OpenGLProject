// The operations whose answer has several rows: how each one is read, who solves it, and how its rows are written. See answers.h
#include "algebra/answers.h"
#include "algebra/solve.h"
#include "algebra/power_series.h"
#include "algebra/steps.h"
#include "algebra/ode.h"
#include "numeric/digits.h"
#include "numeric/fit.h"
#include "algebra/limit.h"
#include "base/background.h"
#include "algebra/facts.h"

#include <algorithm>
#include <cmath>
#include <mutex>

using Type = Node::Type;

Ex integralOf(Ex body, const std::string& x, Ex first, Ex last);       // in symbolic.cpp
static bool startsWithMinus(Ex e) { return coefficient(e).n < 0; }

std::string decimals(double x, int digits) {
    char text[80];
    std::snprintf(text, sizeof text, "%.*g", digits, x);
    std::string t = text;
    if (const size_t p = t.find('e'); p != std::string::npos) t = t.substr(0, p) + "\\cdot10^{" + std::to_string(std::atoi(t.c_str() + p + 1)) + "}";
    return t;
}

namespace {

NodePtr variable(const std::string& name) { return makeNode(Type::Variable, name, {}); }
NodePtr number(const Value& v) {
    const auto real = [](double x) { return makeNode(Type::Number, "", {}, 0, x); };
    if (!v.complex || v.im == 0) return real(v.re);
    return makeNode(Type::Binary, "", {real(v.re), makeNode(Type::Binary, "", {real(v.im), makeNode(Type::Imaginary, "", {})}, '*')}, '+');
}
std::string plainDecimals(double x, int digits = 12) { char t[40]; std::snprintf(t, sizeof t, "%.*g", digits, x); return t; }
std::string nameText(const std::string& name) { Algebra algebra; return termText(symbol(name)); }

// The answers that were already calculated. They are valid while the signs that they used do not change
AnswerPtr remembered(std::string key, const Values& known, const std::function<void(Answer&, Assumptions&)>& work) {
    struct Old { Assumptions needs; AnswerPtr answer; };
    static std::map<std::string, std::vector<Old>> all;
    static std::mutex mutex;                           // a Job can also be here
    for (const auto& [name, value] : known) key += ";" + name;       // the others are any number
    {
        std::lock_guard<std::mutex> lock(mutex);
        if (const auto it = all.find(key); it != all.end()) for (const Old& o : it->second) if (holds(o.needs, known)) return o.answer;
    }
    auto answer = std::make_shared<Answer>();
    Assumptions needs;
    work(*answer, needs);
    std::lock_guard<std::mutex> lock(mutex);
    if (all.size() > 300) all.clear();
    std::vector<Old>& list = all[key];
    if (list.size() > 30) list.clear();
    list.push_back({needs, answer});
    return answer;
}
std::string keyOf(const char* what, const std::vector<NodePtr>& nodes, const std::vector<std::string>& names, const Functions& functions) {
    std::string key = what;
    for (const NodePtr& n : nodes) key += contentOf(n, {}, functions) + "|";
    for (const std::string& n : names) key += n + ",";
    return key;
}
// Only the values of the letters that it uses, and not the ones that it looks for
Values only(const Values& known, const std::vector<NodePtr>& nodes, const std::vector<std::string>& without, const Functions& functions) {
    std::set<std::string> names;
    for (const NodePtr& n : nodes) collectVariables(n, names, &functions);
    Values out;
    for (const std::string& n : names) if (const auto it = known.find(n); it != known.end() && std::find(without.begin(), without.end(), n) == without.end()) out[n] = it->second;
    return out;
}
bool plainNumber(Ex e) { return e->isNumber(); }
// The integrals inside of an equation
Ex integrals(Ex body, const std::string& x, Ex first, Ex last) { try { return integralOf(body, x, first, last); } catch (const AlgebraError&) { return nullptr; } }

} // namespace

// 2 pi/3 and sqrt(5)/2, or six digits
static std::string niceText(double v, bool& exact) {
    exact = true;
    const auto write = [&](double p, double q, const std::string& factor) {
        char t[60];
        const auto whole = [&](double n) { std::snprintf(t, sizeof t, "%.0f", n); return std::string(t); };
        const std::string top = factor.empty() ? whole(std::fabs(p)) : std::fabs(p) == 1 ? factor : whole(std::fabs(p)) + factor;
        return (p < 0 ? "-" : "") + (q == 1 ? top : "\\frac{" + top + "}{" + whole(q) + "}");
    };
    const auto fraction = [](double x, double& p, double& q) { for (q = 1; q <= 60; q++) { p = std::round(x * q); if (std::fabs(x * q - p) < 1e-10 * std::max(1.0, std::fabs(p)) && std::fabs(p) < 1e6) return true; } return false; };
    double p, q;
    if (fraction(v, p, q)) return write(p, q, "");
    if (fraction(v / 3.14159265358979323846, p, q)) return write(p, q, "\\pi");
    for (const int r : {2, 3, 5, 6, 7, 10, 11, 13}) if (fraction(v / std::sqrt((double)r), p, q)) return write(p, q, "\\sqrt{" + std::to_string(r) + "}");
    exact = false;
    return decimals(v, 6);
}

AnswerPtr seriesAnswer(const NodePtr& f, const std::string& x, const NodePtr& at, int n, const Functions& functions, const Values& known) {
    const Values values = only(known, {f, at}, {x}, functions);
    return remembered(keyOf(("series " + std::to_string(n) + x).c_str(), {f, at}, {}, functions), values, [&](Answer& out, Assumptions& needs) {
        const NodePtr plain = withoutCalculus(f, functions, values, needs);
        Algebra algebra;
        algebra.values = values;
        try {
            const Ex e = fromNode(plain, functions, integrals), X = symbol(x);
            double place = 0;                          // infinity is not a number for the formulas
            try { place = compute(at, values, functions).re; } catch (const ExpressionError&) {}
            const Ex a = std::isinf(place) ? (place > 0 ? infinity() : negative(infinity())) : fromNode(at, functions, integrals);
            if (has(a, x)) throw ExpressionError("The point of a series cannot depend on " + x);
            const PowerSeries s = powerSeries(e, x, a, n);
            // Each term, with H in the place of x - a
            const Ex H = symbol("zserie");
            const std::string mark = termText(H), base = s.base->form == Form::Sum ? "\\left(" + termText(s.base) + "\\right)" : termText(s.base);
            const auto put = [&](std::string t) { for (size_t p = 0; (p = t.find(mark, p)) != std::string::npos; p += base.size()) t.replace(p, mark.size(), base); return t; };
            const auto term = [&](const PowerSeries::Term& t) { return put(termText(times(t.c, power(H, num(s.far ? -t.power : t.power))))); };
            std::string text;
            std::vector<Ex> all;
            for (const PowerSeries::Term& t : s.terms) {
                const std::string one = term(t);
                text += (text.empty() || one[0] == '-' ? "" : "+") + one;
                all.push_back(times(t.c, power(s.base, num(s.far ? -t.power : t.power))));
            }
            if (text.empty()) text = "0";
            if (s.next.c) text += "+O\\left(" + put(termText(power(H, num(s.far ? -s.next.power : s.next.power)))) + "\\right)";
            Row first{"", "=" + text, nullptr};
            first.help = s.next.c ? "The terms near the point. O(...) is the size of what is left out" : "All of the function";
            out.rows.push_back(first);
            out.cells = {toNode(add(all))};
            out.function = true;
            if (s.next.c) out.rows.push_back({"First term left out", term(s.next), nullptr, "Near the point, the error is almost this term"});
            for (const PowerSeries::Term& t : s.terms) if (!s.far && t.power == Rational(-1)) out.rows.push_back({"Residue", termText(t.c), nullptr, "The number that goes with 1/(x - a). An integral around the point is 2 pi j times it"});
            const std::string distance = s.base->form == Form::Sum ? "\\left|" + termText(s.base) + "\\right|" : "\\left|" + base + "\\right|";
            if (std::isinf(s.radius)) out.rows.push_back({s.terms.empty() || s.terms[0].power.n >= 0 ? "It converges for every " + x : "It converges for every " + x + " except the point", "", nullptr});
            else if (s.radius > 0) {
                bool exact, same;
                const std::string r = niceText(s.radius, exact);
                const std::string help = "Farther than that, more terms make it worse. The end is the nearest place of the complex plane where the function breaks";
                out.rows.push_back({"It converges for", (s.terms.empty() || s.terms[0].power.n >= 0 ? "" : "0<") + distance + "<" + (exact ? "" : "\\approx ") + r, nullptr, help});
                const double re = s.edge.real(), im = s.edge.imag();
                std::string place;
                if (re != 0 || im == 0) place = niceText(re, same);
                if (im != 0) { const std::string i = niceText(std::fabs(im), same); place += (im < 0 ? "-" : place.empty() ? "" : "+") + (i == "1" ? "" : i) + "j"; }
                out.rows.push_back({"It breaks at", termText(X) + "=" + place, nullptr, "A division by 0, or a place where a root or a logarithm begins"});
            }
            // The largest difference that there is near the point, with numbers
            std::set<std::string> letters;
            collectVariables(plain, letters, &functions); collectVariables(at, letters, &functions);
            letters.erase(x);
            if (s.next.c && !s.far && s.radius > 0 && std::all_of(letters.begin(), letters.end(), [&](const std::string& l) { return values.count(l) > 0; })) {
                const double center = compute(at, values, functions).re, reach = std::isinf(s.radius) ? 1 : s.radius / 2;
                double worst = 0;
                bool real = true;
                for (int i = 1; i <= 40; i++) for (const int side : {-1, 1}) {
                    Values v = values;
                    v[x] = center + side * reach * i / 40;
                    const Value p = compute(plain, v, functions), q = compute(out.cells[0], v, functions);
                    real = real && std::isfinite(p.re) && std::fabs(p.im) < 1e-9 * (1 + std::fabs(p.re));
                    if (i > 4) worst = std::max(worst, std::fabs(p.re - q.re));
                }
                for (const std::string& l : letters) onlyNow(l);
                bool exact;
                const std::string r = niceText(reach, exact);
                if (real && std::isfinite(worst)) out.rows.push_back({"Largest error for", distance + "\\le " + r + ":\\ " + decimals(worst, 2), nullptr, "Compared with the function in 80 places"});
            }
            if (s.whole) out.note = "There are no more terms: this is all of the function";
            else if (s.logs) out.note = "It has a logarithm, so it is not only a series of powers";
            else if (std::any_of(s.terms.begin(), s.terms.end(), [](const auto& t) { return !t.power.integer(); })) out.note = "The powers are fractions, so it is a series of Puiseux";
        } catch (const AlgebraError&) { throw ExpressionError("The numbers of this series are too long. Try with fewer terms"); }
        signsOf(algebra, needs);
    });
}

AnswerPtr stepsAnswer(const NodePtr& node, const Functions& functions, const Values& known) {
    const bool ends = node->type == Type::Loop, open = node->type == Type::Antiderivative;
    if (node->type == Type::Derivative) throw ExpressionError("steps explains integrals, such as steps(int x e^x dx)");
    if (ends && node->op != 'S') throw ExpressionError("steps explains integrals, such as steps(int x e^x dx)");
    const std::string x = ends || open ? node->name : "x";
    const NodePtr body = ends ? node->args[2] : open ? node->args[0] : node;
    const Values values = only(known, {node}, {x}, functions);
    return remembered(keyOf("steps ", {node}, {x}, functions), values, [&](Answer& out, Assumptions& needs) {
        const NodePtr plain = withoutCalculus(body, functions, values, needs);
        Algebra algebra;
        algebra.values = values;
        try {
            const Ex f = fromNode(plain, functions, integrals), X = symbol(x);
            const IntegralSteps s = stepsOf(f, x);
            if (!s.answer) throw ExpressionError("Nobody knows a formula for this integral, or the program does not. Its value can still be calculated with numbers");
            for (const IntegralSteps::Line& l : s.lines) out.rows.push_back({l.rule, "=" + l.latex, nullptr, l.help});
            if (!s.known) out.note = "The rules of a first course are not enough for this one";
            if (!ends) {
                if (!out.rows.empty()) out.rows.back().latex += "+C";
                out.cells = {toNode(s.answer)};
                out.function = true;
                signsOf(algebra, needs);
                return;
            }
            const Ex a = fromNode(node->args[0], functions, integrals), b = fromNode(node->args[1], functions, integrals);
            const auto at = [&](Ex place, Side side) -> Ex {
                if (!isEndless(place)) try { const Ex v = substitute(s.answer, X, place); if (v->form != Form::Undefined) return v; } catch (const AlgebraError&) {} catch (const ExpressionError&) {}
                const Limit l = limitOf(s.answer, x, place, side);
                if (l.none || !l.value) return nullptr;
                return l.value;
            };
            const Ex high = at(b, Side::Left), low = at(a, Side::Right);
            out.rows.push_back({"Put the ends: the value at the last one, less the value at the first one", "=\\left[" + termText(s.answer) + "\\right]_{" + termText(a) + "}^{" + termText(b) + "}", nullptr, "The fundamental theorem of calculus. An end that is infinite is a limit"});
            Ex value = nullptr;
            if (high && low && !isEndless(high) && !isEndless(low)) {
                out.rows.push_back({"", "=" + (high->form == Form::Sum ? "\\left(" + termText(high) + "\\right)" : termText(high)) + "-" + (low->form == Form::Sum || startsWithMinus(low) ? "\\left(" + termText(low) + "\\right)" : termText(low)), nullptr});
                value = minus(high, low);
                const Ex other = expand(value);
                if (sizeOf(other) < sizeOf(value)) value = other;
            }
            // The antiderivative can have a jump between the ends, as the one of 1/(2 + cos(x)). The integral with numbers says it
            std::set<std::string> letters;
            const NodePtr number_ = makeNode(Type::Loop, x, {node->args[0], node->args[1], plain}, 'S');
            collectVariables(number_, letters, &functions);
            Values v = values;
            double u = 0.7;
            for (const std::string& n : letters) if (!v.count(n)) { v[n] = u; u += 0.61; }
            { std::set<std::string> free; for (const std::string& n : letters) if (!values.count(n)) free.insert(n); obey(v, free); }
            Value real = std::nan("");
            bool counted = true;
            const auto fits = [&](Ex e) { if (!e || !counted) return e != nullptr; if (!std::isfinite(real.re)) return false; try { const Value w = compute(toNode(e), v, {}); return std::hypot(w.re - real.re, w.im - real.im) < 1e-6 * (1 + std::fabs(real.re)); } catch (const ExpressionError&) { return false; } };
            try { real = compute(number_, v, functions); } catch (const ExpressionError&) { counted = false; }
            if (!fits(value)) {
                const Ex other = integrals(f, x, a, b);
                if (!other || !fits(other)) throw ExpressionError((high && low && (isEndless(high) || isEndless(low))) || !std::isfinite(real.re) ? "This integral is infinite, or it does not exist" : "This antiderivative jumps between the ends, so they cannot be used");
                value = other;
                out.rows.push_back({"The antiderivative jumps between the ends, so each piece is calculated alone", "=" + termText(value), nullptr, "Between two jumps, the theorem can be used"});
            } else out.rows.push_back({"", "=" + termText(value), toNode(value)});
            out.cells = {toNode(value)};
            out.function = true;
        } catch (const AlgebraError&) { throw ExpressionError("This integral is too long for the steps"); }
        signsOf(algebra, needs);
    });
}

AnswerPtr fitAnswer(const std::string& table, const std::vector<double>& cells, int cols, const NodePtr& f, int column, const Functions& functions, const Values& known) {
    std::set<std::string> names;
    collectVariables(f, names, &functions);
    const bool two = names.count("y") && cols > 2;
    if (names.count("y") && !two) throw ExpressionError("This formula has x and y, so the table needs three columns: x, y and the value");
    if (names.count("z")) throw ExpressionError("The formula can have x, or x and y. Use another letter for z");
    std::vector<std::string> letters;
    // In the order in which they are written
    const std::function<void(const NodePtr&)> look = [&](const NodePtr& n) {
        if (n->type == Type::Variable && names.count(n->name) && n->name != "x" && n->name != "y" && !known.count(n->name) && !std::count(letters.begin(), letters.end(), n->name)) letters.push_back(n->name);
        for (const NodePtr& a : n->args) if (a) look(a);
    };
    look(f);
    for (const std::string& n : names) if (n != "x" && n != "y" && !known.count(n) && !std::count(letters.begin(), letters.end(), n)) letters.push_back(n);
    const Values values = only(known, {f}, {}, functions);
    std::string key = "fit " + table + " " + std::to_string(column) + " " + contentOf(f, values, functions);
    return remembered(key, {}, [&](Answer& out, Assumptions&) {
        if (column < 0 || column > cols) throw ExpressionError("The table has " + std::to_string(cols) + " columns");
        std::vector<double> data;
        const size_t rows = cells.size() / (size_t)cols;
        for (size_t i = 0; i < rows; i++) {
            const double* r = &cells[i * (size_t)cols];
            if (cols == 1) { data.push_back((double)i + 1); data.push_back(r[0]); continue; }
            data.push_back(r[0]);
            if (two) data.push_back(r[1]);
            data.push_back(r[column ? column - 1 : two ? 2 : 1]);
        }
        const Fit fit = fitOf(f, letters, data, two ? 3 : 2, values, functions);
        std::map<std::string, NodePtr> places, rounded;
        for (size_t i = 0; i < letters.size(); i++) {
            // The error with two digits, and the value until the same place
            const double v = fit.values[i], error = fit.errors[i];
            std::string text = decimals(v, 6);
            if (std::isfinite(error) && error > 0 && v != 0) {
                const int digits = (int)std::clamp(std::floor(std::log10(std::fabs(v))) - std::floor(std::log10(error)) + 2, 1.0, 12.0);
                text = decimals(v, digits) + "\\pm " + decimals(error, 2);
            }
            out.rows.push_back({"", nameText(letters[i]) + "=" + text, nullptr, "Its value is " + plainDecimals(v) + (std::isfinite(error) ? ", and " + plainDecimals(error) + " is one standard deviation: when the differences are only noise, the true value is nearer than two of them 95 times of 100" : "")});
            places[letters[i]] = makeNode(Type::Number, "", {}, 0, v);
            // For the text there is a letter in its place, because the algebra would write 47.564 as 11891/250
            const NodePtr mark = makeNode(Type::Variable, "m_" + std::to_string(900 + i), {});
            const double five = std::strtod(plainDecimals(v, 5).c_str(), nullptr);
            rounded[letters[i]] = five == std::rint(five) && std::fabs(five) < 1e5 ? makeNode(Type::Number, "", {}, 0, five) : v < 0 ? makeNode(Type::Negate, "", {mark}) : mark;
        }
        std::string latex = latexOf(renamed(f, rounded), functions);
        for (size_t i = 0; i < letters.size(); i++) {
            const std::string name = nameText("m_" + std::to_string(900 + i));
            std::string number = decimals(std::fabs(fit.values[i]), 5);
            for (size_t at = 0; (at = latex.find(name, at)) != std::string::npos;) {
                const char next = at + name.size() < latex.size() ? latex[at + name.size()] : ' ';
                const size_t before = latex.find_last_not_of(' ', at ? at - 1 : 0);
                std::string text = next == '^' && number.find('\\') != std::string::npos ? "\\left(" + number + "\\right)" : number;
                if (at && before != std::string::npos && std::isdigit((unsigned char)latex[before])) text = "\\cdot " + text;
                if (std::isdigit((unsigned char)next)) text += "\\cdot ";
                latex.replace(at, name.size(), text);
                at += text.size();
            }
        }
        if (!latex.empty()) out.rows.insert(out.rows.begin(), {"", std::string(two ? "z" : "y") + "=" + latex, nullptr, "The formula with its numbers, with 5 digits. The curve uses all of them"});
        out.rows.push_back({"", "R^{2}=" + decimals(fit.r2, 6), nullptr, "The part of the changes of the data that the formula explains: 1 is everything, and 0 is the same as a constant. A formula with more letters always has a larger one"});
        out.rows.push_back({"Distance to the points", decimals(fit.deviation, 4), nullptr, "The root of the mean of the squares of the differences between the points and the curve, with the units of the values. " + std::to_string(fit.points) + " points"});
        out.cells = {renamed(f, places)};
        out.function = true;
        out.note = fit.note;
    });
}

AnswerPtr digitsAnswer(const NodePtr& f, int count, const Functions& functions, const Values& known) {
    const Values values = only(known, {f}, {}, functions);
    return remembered("digits " + std::to_string(count) + " " + contentOf(f, values, functions), {}, [&](Answer& out, Assumptions&) {
        const Digits d = digitsOf(f, count, values, functions);
        // In rows of 30, and in groups of 5
        const size_t cut = d.text.find('e');
        const std::string number = d.text.substr(0, cut), power = cut == std::string::npos ? "" : "\\cdot10^{" + d.text.substr(cut + 1) + "}";
        const size_t point = number.find('.');
        std::vector<std::string> rows{number.substr(0, point)};
        if (point != std::string::npos) {
            rows[0] += ".";
            for (size_t i = point + 1, n = 0; i < number.size(); i++, n++) {
                if (n && n % 30 == 0) rows.push_back("\\ \\ \\ "); else if (n && n % 5 == 0) rows.back() += "\\ ";
                rows.back() += number[i];
            }
        }
        rows.back() += power;
        for (size_t i = 0; i < rows.size(); i++) out.rows.push_back({"", (i ? "" : "=") + rows[i], nullptr, d.zero ? "It is smaller than all of its digits, so with this calculation it is 0" : d.text});
        double quick = std::nan("");
        try { quick = compute(f, values, functions).re; } catch (const ExpressionError&) {}
        if (std::isfinite(quick)) {
            const double lost = std::fabs(quick - d.value) / (d.value != 0 ? std::fabs(d.value) : 1);
            const int good = lost == 0 ? 16 : (int)std::clamp(std::floor(-std::log10(lost)), 0.0, 16.0);
            out.rows.push_back({good >= 14 ? "The normal calculation has the same first digits" : good > 0 ? "The normal calculation has only " + std::to_string(good) + " correct digits" : "The normal calculation has no correct digit", decimals(quick, 16), nullptr, "The processor works with 16 digits, and some are lost when two numbers that are almost equal are subtracted"});
        }
        out.cells = {makeNode(Type::Number, "", {}, 0, d.value)};
    });
}

AnswerPtr limitAnswer(const NodePtr& f, const std::vector<std::string>& names, const std::vector<NodePtr>& places, const Functions& functions, const Values& known) {
    std::vector<NodePtr> nodes{f};
    nodes.insert(nodes.end(), places.begin(), places.end());
    const Values values = only(known, nodes, names, functions);
    return remembered(keyOf("limit ", nodes, names, functions), values, [&](Answer& out, Assumptions& needs) {
        const NodePtr plain = withoutCalculus(f, functions, values, needs);
        Algebra algebra;
        algebra.values = values;
        try {
            std::vector<Ex> at;
            for (const NodePtr& p : places) at.push_back(fromNode(p, functions, integrals));
            const ManyLimit l = limitOfMany(fromNode(plain, functions, integrals), names, at);
            const auto text = [](Ex v) { return v == infinity() ? std::string("\\infty") : v == negative(infinity()) ? std::string("-\\infty") : termText(v); };
            if (l.value) out.rows.push_back({"", "=" + text(l.value), isEndless(l.value) ? nullptr : toNode(l.value), l.proof});
            if (l.none) {
                out.rows.push_back({"It has no limit", "", nullptr, l.why});
                for (const auto& [path, v] : l.paths) out.rows.push_back({"Along " + path, v ? "\\to " + text(v) : "", nullptr, v ? "The limit of the function with only the points of this path" : "It has no limit with only the points of this path"});
            }
            if (!l.value && !l.none) throw ExpressionError(l.why);
            if (l.value && !l.proof.empty()) out.rows.push_back({l.proven ? "Proved" : "Checked, but not proved", "", nullptr, l.proof});
            out.note = l.none ? l.why : l.proof;
            if (l.value) { out.cells = {isEndless(l.value) ? makeNode(Type::Number, "", {}, 0, l.value == infinity() ? INFINITY : -INFINITY) : toNode(l.value)}; }
        } catch (const AlgebraError&) { throw ExpressionError("This function is too long to find its limit"); }
        signsOf(algebra, needs);
    });
}

AnswerPtr odeAnswer(const std::vector<NodePtr>& zeros, const std::vector<std::string>& unknowns, const std::vector<OdeStart>& starts, const std::string& t, const Functions& functions, const Values& known) {
    std::vector<NodePtr> nodes = zeros;
    std::string key = "ode " + t + " ";
    for (const OdeStart& s : starts) { nodes.push_back(s.at); nodes.push_back(s.value); key += std::to_string(s.function) + "'" + std::to_string(s.order) + " "; }
    std::vector<std::string> without{t};
    for (const std::string& f : unknowns) for (int k = 0; k < 9; k++) without.push_back(f + std::string(k, '\''));
    const Values values = only(known, nodes, without, functions);
    return remembered(keyOf(key.c_str(), nodes, unknowns, functions), values, [&](Answer& out, Assumptions& needs) {
        std::vector<NodePtr> plain;
        for (const NodePtr& n : nodes) plain.push_back(withoutCalculus(n, functions, values, needs));
        Algebra algebra;
        algebra.values = values;
        OdeProblem p;
        p.t = t; p.functions = unknowns;
        try {
            for (size_t i = 0; i < zeros.size(); i++) p.zeros.push_back(fromNode(plain[i], functions, integrals));
            for (size_t i = 0; i < starts.size(); i++) p.conditions.push_back({starts[i].function, starts[i].order, fromNode(plain[zeros.size() + 2 * i], functions, integrals), fromNode(plain[zeros.size() + 2 * i + 1], functions, integrals)});
        } catch (const AlgebraError&) { throw ExpressionError("This equation is too long for a formula"); }
        const OdeAnswer a = solveOde(p);
        const std::string T = nameText(t);
        const auto line = [&](size_t i, Ex f, const std::string& label) { out.rows.push_back({label, nameText(unknowns[i]) + "\\left(" + T + "\\right)=" + termText(f), nullptr, a.method}); };
        for (size_t i = 0; i < a.functions.size(); i++) { line(i, a.functions[i], ""); out.cells.push_back(toNode(a.functions[i])); }
        for (const std::vector<Ex>& o : a.others) for (size_t i = 0; i < o.size(); i++) line(i, o[i], "Also");
        if (a.functions.empty()) out.rows.push_back({"", termText(a.relation) + "=" + termText(a.relationValue), nullptr, a.method + ". This equation cannot be written with " + unknowns[0] + " alone"});
        if (!a.constants.empty()) {
            std::string c;
            for (const std::string& n : a.constants) c += (c.empty() ? "" : ",") + nameText(n);
            out.rows.push_back({a.constants.size() > 1 ? "Any numbers" : "Any number", c, nullptr, "Each one gives another answer. Write " + a.constants[0] + " = 1 in another line to draw it, or add a condition such as " + unknowns[0] + "(0) = 1"});
        }
        if (!a.roots.empty()) {
            std::string r;
            for (size_t i = 0; i < a.roots.size(); i++) if (std::find(a.roots.begin(), a.roots.begin() + i, a.roots[i]) == a.roots.begin() + i) r += (r.empty() ? "" : ",\\ ") + termText(a.roots[i]);
            out.rows.push_back({"Roots of its polynomial", r, nullptr, "With y = e^(r t) the equation becomes a polynomial of r. A real part below 0 dies away, and the imaginary part is the frequency of its waves"});
        }
        if (a.natural) {
            out.rows.push_back({"Natural part", termText(a.natural), nullptr, "It would also be there without the other side of the equation. It comes from the start"});
            out.rows.push_back({"Forced part", termText(a.forced), nullptr, "It follows the other side of the equation. When the natural part dies away, only this one stays"});
        }
        out.function = !out.cells.empty();
        out.vector = out.cells.size() > 1;
        signsOf(algebra, needs);
    });
}

AnswerPtr simplifyAnswer(const NodePtr& node, const Functions& functions, const Values& known) {
    const Values values = only(known, {node}, {}, functions);
    return remembered(keyOf("simplify ", {node}, {}, functions), values, [&](Answer& out, Assumptions& needs) {
        const NodePtr plain = withoutCalculus(node, functions, values, needs);
        NodePtr whole = plain;
        try {                                          // also the integrals with limits
            Algebra algebra;
            algebra.values = values;
            algebra.closed = true;
            whole = toNode(fromNode(plain, functions, integrals));
            signsOf(algebra, needs);
        } catch (const AlgebraError&) {}
        out.cells = {simplified(whole, functions)};
        out.function = true;
        const std::string latex = latexOf(out.cells[0], functions);
        if (!latex.empty()) out.rows.push_back({"", "=" + latex, nullptr});
    });
}

AnswerPtr solveAnswer(const std::vector<NodePtr>& equations, std::vector<std::string> unknowns, const Functions& functions, const Values& known) {
    std::vector<NodePtr> sides;                        // one with & is two
    bool order = false, equal = false;
    const std::function<void(const NodePtr&)> open = [&](const NodePtr& n) {
        if (n->type == Type::Compare && n->op == '&') { open(n->args[0]); open(n->args[1]); return; }
        if (n->type == Type::Compare) ((n->op == '=') ? equal : order) = true; else equal = true;
        sides.push_back(n);
    };
    for (const NodePtr& n : equations) open(n);
    if (sides.empty()) throw ExpressionError("solve needs an equation, such as solve(x^2 = 4, x)");
    if (unknowns.empty()) {
        std::set<std::string> names;
        for (const NodePtr& n : sides) collectVariables(n, names, &functions);
        for (const char* c : {"x", "y", "z"}) if (names.count(c) && unknowns.size() < sides.size()) unknowns.push_back(c);
        for (const std::string& n : names) if (!known.count(n) && unknowns.size() < sides.size() && std::find(unknowns.begin(), unknowns.end(), n) == unknowns.end()) unknowns.push_back(n);
        if (unknowns.empty()) throw ExpressionError("Say what to find, such as solve(a x = 4, x)");
    }
    if (order && equal) throw ExpressionError("solve needs only equations, or only inequalities");
    if (order && unknowns.size() != 1) throw ExpressionError("An inequality can only be solved for one letter");
    if (unknowns.size() > 6) throw ExpressionError("solve can find up to 6 letters");
    std::vector<NodePtr> nodes = sides;
    const Values values = only(known, nodes, unknowns, functions);
    return remembered(keyOf("solve ", sides, unknowns, functions), values, [&](Answer& out, Assumptions& needs) {
        const NodePtr height = sides[0]->type == Type::Compare ? sides[0]->args[0] : nullptr;
        for (NodePtr& n : nodes) n = withoutCalculus(n, functions, values, needs);
        Algebra algebra;
        algebra.values = values;
        try {
            std::vector<Ex> f;
            for (const NodePtr& n : nodes) {
                if (n->type != Type::Compare) { f.push_back(fromNode(n, functions, integrals)); continue; }
                const Ex a = fromNode(n->args[0], functions, integrals), b = fromNode(n->args[1], functions, integrals);
                f.push_back(order ? compare(n->op, a, b) : minus(a, b));
            }
            if (order) {
                const std::string& x = unknowns[0];
                const Ranges r = solveInequality(f, x);
                for (const Ranges::Range& p : r.ranges) {
                    if (!p.low && !p.high) { out.rows.push_back({"Any value of " + x, "", nullptr}); continue; }
                    if (p.low == p.high) { out.rows.push_back({"", nameText(x) + "=" + termText(p.low), nullptr}); continue; }
                    std::string s = p.low ? termText(p.low) + (p.withLow ? "\\le " : "<") : "";
                    s += termText(symbol(x));
                    if (p.high) s += (p.withHigh ? "\\le " : "<") + termText(p.high);
                    if (!p.high) s = termText(symbol(x)) + (p.withLow ? "\\ge " : ">") + termText(p.low);
                    out.rows.push_back({"", s, nullptr});
                }
                out.note = r.note;
            } else {
                const Solved s = solveEquations(f, unknowns);
                if (s.always) { out.rows.push_back({"Any value of " + unknowns[0], "", nullptr}); out.note = "Both sides are always equal"; }
                const bool places = unknowns.size() > 1 && std::all_of(unknowns.begin(), unknowns.end(), [](const std::string& n) { return n == "x" || n == "y" || n == "z"; });
                out.height = (int)s.answers.size();
                out.vector = unknowns.size() > 1 && s.answers.size() == 1;
                for (const Solved::Answer& a : s.answers) {
                    Row row;
                    std::vector<NodePtr> cells;
                    bool plain = true;
                    for (size_t i = 0; i < unknowns.size(); i++) {
                        const Ex e = a.exact.empty() ? nullptr : a.exact[i];
                        const std::string name = termText(symbol(unknowns[i]));
                        if (e) row.latex += (i ? ",\\," : "") + name + "=" + termText(e);
                        else row.latex += (i ? ",\\," : "") + name + "\\approx ";
                        const bool family = e && !s.whole.empty() && has(e, s.whole);
                        const Ex first = family ? substitute(e, symbol(s.whole), num(0)) : e;
                        cells.push_back(e ? toNode(first) : number(a.numbers[i]));
                        if (!e) {                      // its digits
                            const Value v = a.numbers[i];
                            const auto real = [](double x) { return decimals(x, 10); };
                            row.latex += v.im == 0 ? real(v.re) : (v.re == 0 ? std::string(v.im < 0 ? "-" : "") : real(v.re) + (v.im < 0 ? "-" : "+")) + real(std::fabs(v.im)) + "j";
                        }
                        plain = plain && (!e || plainNumber(e)) && !family;
                        if (family || (e && std::any_of(unknowns.begin(), unknowns.end(), [&](const std::string& n) { return has(e, n); }))) plain = true;
                    }
                    if (unknowns.size() == 1 && !plain) row.value = cells[0];
                    out.rows.push_back(row);
                    out.cells.insert(out.cells.end(), cells.begin(), cells.end());
                    // Where it is in the graph: a system at its place, and an equation of x where both sides meet
                    if (places) {
                        std::vector<NodePtr> p(3);
                        for (size_t i = 0; i < unknowns.size(); i++) p[unknowns[i][0] - 'x'] = cells[i];
                        if (unknowns.size() == 2 && p[2]) continue;
                        for (NodePtr& c : p) if (!c) c = number(0);
                        out.places.push_back(p);
                    } else if (unknowns.size() == 1 && unknowns[0] == "x") {
                        const Ex e = a.exact.empty() ? nullptr : a.exact[0];
                        const bool family = e && !s.whole.empty() && has(e, s.whole);
                        for (int k = family ? -10 : 0; k <= (family ? 10 : 0); k++) {
                            const NodePtr at = family ? toNode(substitute(e, symbol(s.whole), num(k))) : cells[0];
                            out.places.push_back({at, height ? renamed(height, {{"x", at}}) : number(0), number(0)});
                        }
                    }
                }
                if (out.rows.empty()) out.rows.push_back({s.answers.empty() && s.all ? "No answers" : "None was found", "", nullptr});
                out.note = s.note;
            }
        } catch (const AlgebraError&) { throw ExpressionError("This equation is too long for the program"); }
        signsOf(algebra, needs);
    });
}
