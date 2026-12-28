// Differential equations, their steps in time, fits, and numbers with many digits
#include "algebra/ode.h"
#include "explain/parts.h"
#include "numeric/digits.h"
#include "numeric/fit.h"
#include "physics/equations/simulation.h"

#include <algorithm>
#include <numeric>

Ex integralOf(Ex body, const std::string& x, Ex first, Ex last);       // in symbolic.cpp

namespace byhand {

using C = std::complex<double>;

static std::string primes(const std::string& y, int order) { return letter(y) + std::string((size_t)order, '\''); }
static std::string symbolOf(const std::string& y, int order) { return y + std::string((size_t)order, '\''); }

// ------------------------------------------------------------------ dsolve

void odeSteps(Worked& out, const Question& q, const Context& c) {
    const size_t count = (size_t)q.numbers[0];
    const std::string& t = q.text;
    Values values = c.values;
    values.erase(t);
    for (const std::string& f : q.names) for (int k = 0; k < 9; k++) values.erase(symbolOf(f, k));
    const Context here{c.functions, values};
    OdeProblem p;
    p.t = t; p.functions = q.names;
    std::vector<std::string> except = {t};
    for (const std::string& f : q.names) for (int k = 0; k < 9; k++) except.push_back(symbolOf(f, k));
    for (size_t i = 0; i < count; i++) p.zeros.push_back(withValues(read(q.nodes[i], here), values, except));
    for (size_t i = count, k = 1; i + 1 < q.nodes.size(); i += 2, k += 2) p.conditions.push_back({(size_t)q.numbers[k], (int)q.numbers[k + 1], withValues(read(q.nodes[i], here), values), withValues(read(q.nodes[i + 1], here), values)});
    const OdeAnswer a = solveOde(p);
    const std::string T = letter(t), y = q.names[0], Y = letter(y);
    // The numbers of a linear equation with only one function
    std::vector<Ex> numbers;
    Ex right = nullptr;
    bool constant = count == 1 && q.names.size() == 1;
    if (constant) {
        Ex rest = p.zeros[0];
        int order = 0;
        for (int k = 0; k < 9; k++) if (has(rest, symbolOf(y, k))) order = k;
        for (int k = 0; k <= order; k++) {
            const Ex d = differentiate(p.zeros[0], symbolOf(y, k));
            for (int j = 0; j <= order; j++) if (has(d, symbolOf(y, j))) constant = false;
            if (has(d, t)) constant = false;
            numbers.push_back(shortest(d));
            rest = substitute(rest, symbol(symbolOf(y, k)), num(0));
        }
        right = shortest(negative(rest));
    }
    const auto conditions = [&](Writer& w) {
        if (p.conditions.empty()) { if (!a.constants.empty()) w.say("There are no conditions, so each number can have any value. Each of them gives another curve."); return; }
        std::vector<std::string> lines;
        for (const auto& s : p.conditions) lines.push_back(primes(q.names[s.function], s.order) + "(" + termText(s.at) + ")=" + termText(s.value));
        w.say(p.conditions.size() > 1 ? "The conditions choose the numbers. Put each one in the answer and in its derivatives, and solve the system." : "The condition chooses the number.", lines);
    };
    const auto answers = [&](Writer& w) {
        std::vector<std::string> lines;
        for (size_t i = 0; i < a.functions.size(); i++) lines.push_back(letter(q.names[i]) + "(" + T + ")=" + termText(a.functions[i]));
        for (const auto& o : a.others) for (size_t i = 0; i < o.size(); i++) lines.push_back(letter(q.names[i]) + "(" + T + ")=" + termText(o[i]));
        if (a.relation) lines.push_back(termText(a.relation) + "=" + termText(a.relationValue));
        w.say(a.functions.empty() ? "The function cannot be left alone, so this relation is the answer." : lines.size() > 1 && a.others.size() ? "The answers." : "The answer.", lines);
        // Each answer goes back to the equation
        if (a.functions.empty()) return;
        double worst = 0;
        std::vector<std::string> tests;
        for (const double at : {0.5, 1.0, 2.0}) {
            Values v = values;
            for (const std::string& n : a.constants) v[n] = 1;
            v[t] = at;
            for (size_t i = 0; i < a.functions.size(); i++) { Ex d = a.functions[i]; for (int k = 0; k < 5; k++) { v[symbolOf(q.names[i], k)] = numberOf(d, v); d = differentiate(d, t); } }
            for (size_t i = 0; i < p.zeros.size(); i++) { const double z = numberOf(p.zeros[i], v); if (!std::isfinite(z)) continue; worst = std::max(worst, std::fabs(z)); if (tests.size() < 3) tests.push_back(T + "=" + real(at) + ":\\ \\ " + real(std::fabs(z) < 1e-9 ? 0 : z, 3)); }
        }
        if (!tests.empty() && worst < 1e-6) { std::string all; for (const std::string& s : tests) all += (all.empty() ? "" : ",\\ \\ ") + s; w.say("A test: put it in the equation, with everything at one side. It must be 0.", {all}); w.part.result = {worst}; }
    };
    if (constant && numbers.size() > 1) {
        Writer w(out, "characteristic", "The equation, with its polynomial");
        std::string left;
        for (size_t k = numbers.size(); k-- > 0;) if (!numbers[k]->is(0)) { const std::string n = termText(numbers[k]); left += (left.empty() || n[0] == '-' ? "" : "+") + (n == "1" ? "" : n == "-1" ? "-" : numbers[k]->form == Form::Sum ? "\\left(" + n + "\\right)" : n) + primes(y, (int)k); }
        w.say("The numbers do not change with " + t + ", so it is linear with constant numbers.", {left + "=" + termText(right)});
        const Ex r = symbol("r");
        std::vector<Ex> parts;
        for (size_t k = 0; k < numbers.size(); k++) parts.push_back(times(numbers[k], power(r, num((int64_t)k))));
        w.say("Without the other side, try an exponential. Each derivative only multiplies it by r, so a polynomial of r remains.", {Y + "=e^{r" + T + "}", termText(add(parts)) + "=0"});
        const std::vector<C> roots = polynomialSteps(w, numbers, "r", values);
        const bool complex = std::any_of(roots.begin(), roots.end(), [](const C& z) { return std::fabs(z.imag()) > 1e-12; });
        if (!a.roots.empty()) {
            std::string list;
            bool twice = false;
            for (size_t i = 0; i < a.roots.size(); i++) { list += (i ? ",\\ \\ " : "") + termText(a.roots[i]); twice = twice || std::find(a.roots.begin(), a.roots.begin() + (long)i, a.roots[i]) != a.roots.begin() + (long)i; }
            w.say(std::string("Each root gives an exponential.") + (complex ? " A complex pair a + b j and a - b j gives e^(a " + t + ") by a cosine and a sine of b " + t + "." : "") + (twice ? " A root that appears again also has " + t + " as a factor." : ""), {"r=" + list});
        }
        if (a.natural && a.forced) w.say("The other side makes a part of its own, that follows it. Look for something with the same shape, with numbers that are not known, and put it in the equation.", {Y + "_{f}=" + termText(a.forced), Y + "_{n}=" + termText(a.natural)});
        else if (!right->is(0)) w.say("The other side adds a part with its own shape, whose numbers come from putting it in the equation.");
        conditions(w);
        answers(w);
    } else {
        Writer w(out, a.method.find("Laplace") != std::string::npos ? "laplace" : "characteristic", q.names.size() > 1 ? "The system" : "The equation");
        std::vector<std::string> lines;
        for (const Ex z : p.zeros) lines.push_back(termText(z) + "=0");
        w.say("Everything at one side.", lines);
        bool shown = false;                    // its steps, and not only the name of the method
        if (count == 1 && q.names.size() == 1 && has(p.zeros[0], symbolOf(y, 1)) && !has(p.zeros[0], symbolOf(y, 2))) {
            const Ex d = differentiate(p.zeros[0], symbolOf(y, 1));
            if (!has(d, symbolOf(y, 1))) {
                const Ex slope = shortest(over(negative(substitute(p.zeros[0], symbol(symbolOf(y, 1)), num(0))), d));
                w.say("Leave the derivative alone.", {primes(y, 1) + "=" + termText(slope)});
                const Ex k = shortest(differentiate(slope, y));
                if (a.method.find("Linear of first order") == 0 && !has(k, y)) {
                    const Ex P = negative(k), Q = shortest(substitute(slope, symbol(y), num(0)));
                    w.say("It is linear in " + y + ": a function of " + t + " by it, and another one alone.", {primes(y, 1) + "+P" + Y + "=Q,\\ \\ P=" + termText(P) + ",\\ \\ Q=" + termText(Q)});
                    Ex I = nullptr;
                    try { I = integralOf(P, t, nullptr, nullptr); } catch (const std::exception&) {}
                    if (I) {
                        const Ex m = shortest(exponential(I));
                        w.say("Multiply both sides by this, so the left one is only a derivative.", {"m=e^{\\int P d" + T + "}=" + termText(m), "\\frac{d}{d" + T + "}\\left(m" + Y + "\\right)=mQ=" + termText(shortest(times(m, Q)))});
                        shown = true;
                        w.say("Integrate both sides and divide by m.", {Y + "=\\frac{1}{m}\\left(\\int mQd" + T + "+C\\right)"});
                    }
                } else if (a.method.find("Separable") == 0) {
                    // slope = g(t) h(y)
                    std::vector<Ex> g, h;
                    bool both = false;
                    const std::vector<Ex> parts = slope->form == Form::Product ? slope->args : std::vector<Ex>{slope};
                    for (const Ex e : parts) { if (has(e, y) && has(e, t)) both = true; (has(e, y) ? h : g).push_back(e); }
                    shown = !both && !h.empty();
                    if (shown) w.say("It is a function of " + t + " by a function of " + y + ". Put each letter at its side, and integrate both.", {"\\int \\frac{d" + Y + "}{" + termText(mul(h)) + "}=\\int " + inside(mul(g)) + "d" + T});
                }
            }
        }
        if (q.names.size() > 1) w.say("With the transform of Laplace each derivative is a product by s, so the system is linear, and Cramer gives each function. The poles are the eigenvalues of the matrix of the system.");
        if (!a.method.empty() && !shown) w.say("The way: " + std::string(1, (char)std::tolower(a.method[0])) + a.method.substr(1) + ".");
        conditions(w);
        answers(w);
    }
}

// ------------------------------------------------------------------ One step in time

void stepInTime(Worked& out, const SimulationRequest& r) {
    if (r.dimensions > 0 || r.mechanics || r.equations.empty()) return;
    // The state: each function and its derivatives
    std::vector<std::string> names;
    std::vector<double> y;
    std::vector<int> owner;
    for (size_t i = 0; i < r.equations.size(); i++) for (int k = 0; k < r.equations[i].order; k++) {
        names.push_back(r.equations[i].name + (k ? "_" + std::string((size_t)k, 't') : "")); owner.push_back(k + 1 < r.equations[i].order ? -1 : (int)i);
        double v = 0;
        if (k < (int)r.equations[i].start.size() && r.equations[i].start[k]) { try { v = compute(r.equations[i].start[k], r.constants, r.functions).re; } catch (const ExpressionError&) {} }
        y.push_back(v);
    }
    const size_t n = y.size();
    if (n > 6) return;
    const auto slope = [&](double t, const std::vector<double>& s) {
        Values v = r.constants;
        v["t"] = t;
        for (size_t i = 0; i < n; i++) v[names[i]] = s[i];
        std::vector<double> d(n);
        for (size_t i = 0; i < n; i++) { if (owner[i] < 0) { d[i] = s[i + 1]; continue; } try { d[i] = compute(r.equations[owner[i]].right, v, r.functions).re; } catch (const ExpressionError&) { d[i] = NAN; } }
        return d;
    };
    static const double c[] = {0, 1 / 5.0, 3 / 10.0, 4 / 5.0, 8 / 9.0, 1, 1};
    static const double a[7][6] = {{}, {1 / 5.0}, {3 / 40.0, 9 / 40.0}, {44 / 45.0, -56 / 15.0, 32 / 9.0}, {19372 / 6561.0, -25360 / 2187.0, 64448 / 6561.0, -212 / 729.0},
        {9017 / 3168.0, -355 / 33.0, 46732 / 5247.0, 49 / 176.0, -5103 / 18656.0}, {35 / 384.0, 0, 500 / 1113.0, 125 / 192.0, -2187 / 6784.0, 11 / 84.0}};
    static const double e[] = {71 / 57600.0, 0, -71 / 16695.0, 71 / 1920.0, -17253 / 339200.0, 22 / 525.0, -1 / 40.0};
    const auto step = [&](double t, double h, const std::vector<double>& s, std::vector<std::vector<double>>& k, std::vector<double>& wrong, std::vector<std::vector<double>>* places = nullptr) {
        k.assign(7, {});
        std::vector<double> next = s;
        for (int i = 0; i < 7; i++) {
            next = s;
            for (int j = 0; j < i; j++) for (size_t m = 0; m < n; m++) next[m] += h * a[i][j] * k[j][m];
            if (places) places->push_back(next);
            k[i] = slope(t + c[i] * h, next);
        }
        wrong.assign(n, 0);
        for (int j = 0; j < 7; j++) for (size_t m = 0; m < n; m++) wrong[m] += h * e[j] * k[j][m];
        return next;
    };
    const auto errorOf = [&](const std::vector<double>& wrong, const std::vector<double>& s, const std::vector<double>& next) { double most = 0; for (size_t m = 0; m < n; m++) most = std::max(most, std::fabs(wrong[m]) / (1e-9 * std::max({std::fabs(s[m]), std::fabs(next[m]), 1e-3}))); return most; };
    std::vector<std::vector<double>> k, places;
    std::vector<double> wrong;
    double h = r.seconds / 1000;
    for (int i = 0; i < 12; i++) { const auto next = step(0, h, y, k, wrong); const double w = errorOf(wrong, y, next); if (!std::isfinite(w)) return; if (w <= 1) break; h *= std::clamp(0.9 * std::pow(w, -0.2), 0.1, 0.9); }
    h = std::stod([&] { char text[40]; std::snprintf(text, sizeof text, "%.1g", h); return std::string(text); }());
    Writer w(out, "runge-kutta", "The first step in time, with Dormand and Prince");
    std::vector<std::string> system, start;
    for (size_t i = 0; i < n; i++) {
        const std::string left = "\\frac{d}{dt}" + letter(names[i]) + "=";
        if (owner[i] < 0) system.push_back(left + letter(names[i + 1]));
        else { std::string right = "..."; try { right = termText(read(r.equations[owner[i]].right, {r.functions, {}})); } catch (const std::exception&) {} system.push_back(left + right); }
        start.push_back(letter(names[i]) + "(0)=" + real(y[i]));
    }
    w.say(n > r.equations.size() ? "An equation with a second derivative is written as two: the speed is another letter. So there are only first derivatives." : "Each equation says how fast its letter changes now.", system);
    std::string all;
    for (const std::string& s : start) all += (all.empty() ? "" : ",\\ \\ ") + s;
    w.say("The start, and the length of the first step. The program begins with a thousandth of the time, and shortens it until the error is small enough.", {all + ",\\ \\ h=" + real(h)});
    const std::vector<double> next = step(0, h, y, k, wrong, &places);
    auto& table = w.say("The slope is not the same during the step. So it is calculated at 7 places of it, each one with the slopes before it. The first one is the one of now.");
    table.table = {{"i", "t"}};
    for (size_t m = 0; m < n; m++) table.table[0].push_back(letter(names[m]));
    for (size_t m = 0; m < n; m++) table.table[0].push_back("k_{i}" + (n > 1 ? std::string("(") + letter(names[m]) + ")" : ""));
    for (int i = 0; i < 7; i++) {
        std::vector<std::string> line = {std::to_string(i + 1), real(c[i] * h, 5)};
        for (size_t m = 0; m < n; m++) line.push_back(real(places[i][m], 9));
        for (size_t m = 0; m < n; m++) line.push_back(real(k[i][m], 9));
        table.table.push_back(line);
    }
    std::string v = "\\begin{bmatrix}";
    for (size_t m = 0; m < n; m++) v += (m ? "\\\\" : "") + real(next[m], 12);
    std::string l = "\\begin{bmatrix}";
    for (size_t m = 0; m < n; m++) l += (m ? "\\\\" : "") + letter(names[m]);
    w.say("Their mean, with these weights, gives a result whose error goes with the sixth power of h.", {"y_{1}=y_{0}+h\\left(\\frac{35}{384}k_{1}+\\frac{500}{1113}k_{3}+\\frac{125}{192}k_{4}-\\frac{2187}{6784}k_{5}+\\frac{11}{84}k_{6}\\right)", l + "\\end{bmatrix}=" + v + "\\end{bmatrix}"});
    double most = 0;
    for (const double x : wrong) most = std::max(most, std::fabs(x));
    const double relative = errorOf(wrong, y, next), better = h * std::clamp(0.9 * std::pow(std::max(relative, 1e-10), -0.2), 0.3, 5.0);
    w.say("Other weights, with the same slopes, give a result of one order less. The difference is an estimate of the error, and it needs nothing more.", {"\\operatorname{error}\\approx " + real(most, 2)});
    w.say(relative <= 1 ? "It is small enough, so the step is valid. The next one can be as long as this:" : "It is too large, so the step is done again, shorter:", {"h\\to 0.9h\\left(\\frac{\\operatorname{allowed}}{\\operatorname{error}}\\right)^{\\frac{1}{5}}=" + real(better, 3)});
    // Until a tenth of the time
    const double end = r.seconds / 10;
    std::vector<double> s = y;
    double t = 0;
    int steps = 0, again = 0;
    double g = h;
    while (t < end && steps + again < 4000) {
        const double b = std::min(g, end - t);
        const auto to = step(t, b, s, k, wrong);
        const double q = errorOf(wrong, s, to);
        if (!std::isfinite(q)) return;
        const double f = std::clamp(0.9 * std::pow(std::max(q, 1e-10), -0.2), 0.2, 5.0);
        if (q <= 1) { t += b; s = to; steps++; if (b == g) g *= f; } else { again++; g = b * f; }
    }
    if (t < end) return;
    std::vector<std::string> ends;
    for (size_t m = 0; m < n; m++) ends.push_back(letter(names[m]) + "(" + real(end) + ")=" + real(s[m], 9));
    w.say("In the same way until t = " + real(end) + " it needs " + std::to_string(steps) + " steps, and " + std::to_string(again) + " of them were done again.", ends);
    w.part.result = s;
    w.part.note = "When the equation is stiff, which means that a very short time and a long one are together, the program changes to a method that is made for that. The title of the panel says which one it used.";
}

// ------------------------------------------------------------------ Fits

void fitSteps(Worked& out, const Question& q, const Context& c) {
    const int cols = (int)q.numbers[0], column = (int)q.numbers[1];
    const std::vector<double> cells(q.numbers.begin() + 2, q.numbers.end());
    const NodePtr f = q.nodes[0];
    std::set<std::string> names;
    collectVariables(f, names, &c.functions);
    if (cols < 1 || cols > 8 || (names.count("y") && cols > 2)) return;                            // only y against x
    std::vector<double> X, Y;
    const size_t rows = cells.size() / (size_t)cols;
    for (size_t i = 0; i < rows; i++) { const double* r = &cells[i * (size_t)cols]; X.push_back(cols == 1 ? (double)i + 1 : r[0]); Y.push_back(cols == 1 ? r[0] : r[column ? column - 1 : 1]); }
    std::vector<std::string> letters;
    for (const std::string& n : names) if (n != "x" && !c.values.count(n)) letters.push_back(n);
    if (letters.empty() || letters.size() > 5 || rows < letters.size()) return;
    std::vector<double> data;
    for (size_t i = 0; i < rows; i++) { data.push_back(X[i]); data.push_back(Y[i]); }
    const Fit fit = fitOf(f, letters, data, 2, c.values, c.functions);
    Ex e = nullptr;
    try { e = withValues(read(f, c), c.values, {"x"}); } catch (const std::exception&) { return; }
    const size_t n = letters.size();
    std::vector<Ex> d;
    bool linear = true;
    for (const std::string& l : letters) { d.push_back(shortest(differentiate(e, l))); for (const std::string& m : letters) if (has(d.back(), m)) linear = false; }
    const auto at = [&](Ex g, size_t i, const std::vector<double>& p) { Values v = with(c.values, letters, p); v["x"] = X[i]; return numberOf(g, v); };
    const auto rest = [&](const std::vector<double>& p) { double s = 0; for (size_t i = 0; i < rows; i++) { const double r = Y[i] - at(e, i, p); s += r * r; } return s; };
    std::string list;
    for (size_t i = 0; i < n; i++) list += (i ? ",\\ \\ " : "") + letter(letters[i]) + "=" + real(fit.values[i], 8);
    const auto quality = [&](Writer& w) {
        w.say("What is missing at each point, squared and added, and compared with how much the data move around their mean.", {"S=" + real(fit.rest, 5) + ",\\ \\ R^{2}=" + real(fit.r2, 8)});
        w.part.result = fit.values;
    };
    if (linear) {
        Writer w(out, "fit", "The fit, with the normal equations");
        std::vector<std::string> lines;
        for (size_t i = 0; i < n; i++) lines.push_back("\\frac{\\partial f}{\\partial " + letter(letters[i]) + "}=" + termText(d[i]));
        w.say("Every letter only multiplies something that is known at each point. So the best ones come from a linear system.", {"f=" + termText(e)});
        w.say("What multiplies each letter:", lines);
        Cells m((int)n, (int)n + 1);
        const std::vector<double> zero(n, 0.0);
        for (size_t i = 0; i < n; i++) {
            for (size_t k = 0; k < n; k++) { double s = 0; for (size_t j = 0; j < rows; j++) s += at(d[i], j, zero) * at(d[k], j, zero); m.at((int)i, (int)k) = Cell(s); }
            double s = 0;
            for (size_t j = 0; j < rows; j++) s += at(d[i], j, zero) * (Y[j] - at(e, j, zero));
            m.at((int)i, (int)n) = Cell(s);
        }
        w.say("Multiply these columns two by two and add over the " + std::to_string(rows) + " points. The last column has the data.", {"\\sum f_{i}f_{k}\\ \\ \\operatorname{and}\\ \\ \\sum f_{i}y:\\ \\ " + m.text()});
        if (n <= 4) {
            eliminate(w, m, (int)n);
            std::vector<std::string> r;
            for (size_t i = 0; i < n; i++) r.push_back(letter(letters[i]) + "=" + (m.at((int)i, (int)n).e ? m.at((int)i, (int)n).text() + "\\approx " : "") + real(m.at((int)i, (int)n).v, 8));
            w.say("The answer is the last column.", r);
        } else w.say("Gauss gives the answer.", {list});
        quality(w);
        w.part.note = "The program does not write this system, because it loses half of the digits. It divides the matrix in a part with right angles and a triangle (QR), which gives the same letters.";
        return;
    }
    // Levenberg and Marquardt from rounded letters
    std::vector<double> p;
    for (const double v : fit.values) { const double u = std::pow(10.0, std::floor(std::log10(std::max(std::fabs(v), 1e-6)))); p.push_back(std::round(v / u) * u * (std::fabs(std::round(v / u) * u / v - 1) < 0.02 ? 1.2 : 1)); }
    Writer w(out, "fit", "The fit, step by step (Levenberg-Marquardt)");
    std::vector<std::string> lines, J;
    for (size_t i = 0; i < n; i++) lines.push_back("\\frac{\\partial f}{\\partial " + letter(letters[i]) + "}=" + termText(d[i]));
    w.say("Some letter is inside of a function, so no linear system gives the answer. Start with a guess, and make it better.", {"f=" + termText(e)});
    w.say("How the formula changes with each letter. These are the columns of the matrix J.", lines);
    auto& step = w.say("In each turn, solve this system for the step d. r is what is missing at each point, and D the diagonal of J^T J. When the sum of the squares decreases, the step is valid and lambda is 10 times smaller. If it does not, lambda is 10 times larger.", {"(J^{T}J+\\lambda D)d=J^{T}r"});
    step.table = {{words("turn")}};
    for (const std::string& l : letters) step.table[0].push_back(letter(l));
    step.table[0].push_back("S"); step.table[0].push_back("\\lambda "); step.table[0].push_back(words("step"));
    double lambda = 1e-3, s = rest(p);
    const auto line = [&](int turn, const std::string& what) { std::vector<std::string> t = {std::to_string(turn)}; for (const double v : p) t.push_back(real(v, 9)); t.push_back(real(s, 8)); t.push_back(real(lambda, 2)); t.push_back(words(what)); step.table.push_back(t); };
    line(0, "the guess");
    for (int turn = 1; turn <= 40; turn++) {
        Cells m((int)n, (int)n + 1);
        for (size_t i = 0; i < n; i++) for (size_t k = 0; k <= n; k++) m.at((int)i, (int)k) = Cell::decimal(0);
        for (size_t j = 0; j < rows; j++) { std::vector<double> g; for (const Ex x : d) g.push_back(at(x, j, p)); const double r = Y[j] - at(e, j, p); for (size_t i = 0; i < n; i++) { for (size_t k = 0; k < n; k++) m.at((int)i, (int)k).v += g[i] * g[k]; m.at((int)i, (int)n).v += g[i] * r; } }
        for (size_t i = 0; i < n; i++) m.at((int)i, (int)i).v *= 1 + lambda;
        { Worked no; Writer quiet(no, "", ""); eliminate(quiet, m, (int)n); }
        std::vector<double> to = p;
        double move = 0;
        for (size_t i = 0; i < n; i++) { to[i] += m.at((int)i, (int)n).v; move = std::max(move, std::fabs(m.at((int)i, (int)n).v) / (std::fabs(to[i]) + 1e-12)); }
        const double now = rest(to);
        const bool good = std::isfinite(now) && now <= s * (1 + 1e-14);
        if (good) { p = to; s = now; lambda /= 10; } else lambda *= 10;
        if (turn <= 10 || move < 1e-10) line(turn, good ? "valid" : "not valid");
        if (move < 1e-10 || lambda > 1e12) break;
    }
    w.say("The steps are now too small to change the digits.", {list});
    quality(w);
    w.part.result = p;
    w.part.note = "The program does it from 14 guesses that it finds alone, and in each turn it solves exactly the letters that only multiply.";
}

// ------------------------------------------------------------------ Many digits

void digitsSteps(Worked& out, const Question& q, const Context& c) {
    const int count = std::min((int)q.numbers[0], 60);
    const auto text = [&](int digits) { try { return digitsOf(q.nodes[0], digits, c.values, c.functions).text; } catch (const ExpressionError&) { return std::string(); } };
    const std::string last = text(count);
    if (last.empty()) return;
    Writer w(out, "digits", "The digits, with longer numbers each time");
    double usual = NAN;
    try { usual = compute(q.nodes[0], c.values, c.functions).re; } catch (const ExpressionError&) {}
    char number[64];
    std::snprintf(number, sizeof number, "%.17g", usual);
    w.say("A usual number of the computer has 53 binary digits, which are almost 16 decimal ones. The others are noise.", {number});
    auto& step = w.say("So the program writes each number with pieces of 32 bits, and does all of it again with more pieces. Only the digits that do not change are right.");
    step.table = {{words("digits"), words("value")}};
    for (const int d : {10, 20, 35, 60}) if (d < count) step.table.push_back({std::to_string(d), words(text(d))});
    step.table.push_back({std::to_string(count), words(last)});
    // A root by Newton: the digits double
    const NodePtr n = q.nodes[0];
    if (n->type == Node::Type::Call && n->name == "sqrt") {
        const double a = [&] { try { return compute(n->args[0], c.values, c.functions).re; } catch (const ExpressionError&) { return (double)NAN; } }();
        if (a > 0 && std::isfinite(a)) {
            double r = std::max(1.0, std::round(std::sqrt(a)));
            auto& root = w.say("A root is found with Newton. Each turn is the mean of a guess and of the number divided by it, and it doubles the good digits.", {"r\\to \\frac{1}{2}\\left(r+\\frac{" + real(a) + "}{r}\\right)"});
            root.table = {{words("turn"), "r", words("error")}};
            for (int i = 0; i < 7; i++) { root.table.push_back({std::to_string(i), real(r, 16), real(std::fabs(r - std::sqrt(a)), 2)}); if (std::fabs(r - std::sqrt(a)) < 1e-15 * r) break; r = (r + a / r) / 2; }
            w.part.result = {r, std::sqrt(a)};
        }
    }
}

} // namespace byhand
