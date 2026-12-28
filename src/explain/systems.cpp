// solve(...) with several letters: Gauss when it is linear, and if not substitution and Newton-Raphson
#include "explain/parts.h"

#include <algorithm>

namespace byhand {

static std::string column(const std::vector<std::string>& v) {
    std::string t = "\\begin{bmatrix}";
    for (size_t i = 0; i < v.size(); i++) t += (i ? "\\\\" : "") + v[i];
    return t + "\\end{bmatrix}";
}
static std::string column(const std::vector<double>& v, int digits = 6) {
    std::vector<std::string> t;
    for (const double d : v) t.push_back(real(d, digits));
    return column(t);
}

// a x = b with numbers. False when it has no only answer
static bool solveNumbers(std::vector<std::vector<double>> a, std::vector<double> b, std::vector<double>& x) {
    const size_t n = b.size();
    for (size_t k = 0; k < n; k++) {
        size_t best = k;
        for (size_t i = k; i < n; i++) if (std::fabs(a[i][k]) > std::fabs(a[best][k])) best = i;
        if (!(std::fabs(a[best][k]) > 1e-300)) return false;
        std::swap(a[best], a[k]); std::swap(b[best], b[k]);
        for (size_t i = k + 1; i < n; i++) { const double f = a[i][k] / a[k][k]; for (size_t c = k; c < n; c++) a[i][c] -= f * a[k][c]; b[i] -= f * b[k]; }
    }
    x.assign(n, 0);
    for (size_t k = n; k-- > 0;) { double s = b[k]; for (size_t c = k + 1; c < n; c++) s -= a[k][c] * x[c]; x[k] = s / a[k][k]; }
    return true;
}

static bool linear(Worked& out, const std::vector<Ex>& zeros, const std::vector<std::string>& unknowns, const Values& values) {
    const int n = (int)unknowns.size(), rows = (int)zeros.size();
    Cells m(rows, n + 1);
    for (int i = 0; i < rows; i++) {
        Ex rest = zeros[i];
        for (int k = 0; k < n; k++) {
            const Ex d = differentiate(zeros[i], unknowns[k]);
            for (const std::string& u : unknowns) if (has(d, u)) return false;
            m.at(i, k) = Cell(d);
            rest = substitute(rest, symbol(unknowns[k]), num(0));
        }
        m.at(i, n) = Cell(expand(negative(rest)));
    }
    Writer w(out, "gauss", "The system, with Gauss and Jordan");
    std::string names;
    for (const std::string& u : unknowns) names += (names.empty() ? "" : ",\\ ") + letter(u);
    w.say("Only the numbers matter. Each row is an equation, each column a letter, in the order that is below, and the last column is the right side.", {names, m.text()});
    std::vector<int> pivots;
    eliminate(w, m, n, &pivots);
    for (int i = (int)pivots.size(); i < rows; i++) if (!m.at(i, n).zero()) { w.say("The last row says that 0 is equal to a number, which is impossible. So the system has no answer.", {"0=" + m.at(i, n).text()}); return true; }
    if ((int)pivots.size() < n) {
        std::vector<std::string> lines;
        for (size_t i = 0; i < pivots.size(); i++) {
            std::string t = letter(unknowns[pivots[i]]) + "=" + m.at((int)i, n).text();
            for (int k = 0; k < n; k++) if (k != pivots[i] && !m.at((int)i, k).zero()) { const std::string v = (Cell(0.0) - m.at((int)i, k)).text(); t += (v[0] == '-' ? "" : "+") + (v == "1" ? "" : v == "-1" ? "-" : v) + letter(unknowns[k]); }
            lines.push_back(t);
        }
        w.say("There are fewer pivots than letters, so some letters can have any value, and the others depend on them.", lines);
        return true;
    }
    std::vector<std::string> lines;
    for (int k = 0; k < n; k++) { lines.push_back(letter(unknowns[k]) + "=" + m.at(k, n).text()); w.part.result.push_back(m.at(k, n).e ? numberOf(m.at(k, n).e, values) : m.at(k, n).v); }
    w.say("The left side is the identity, so the last column is the answer.", lines);
    return true;
}

// One equation gives a letter, and it goes into the other one
static void substitution(Worked& out, const std::vector<Ex>& zeros, const std::vector<std::string>& unknowns, const Values& values) {
    if (zeros.size() != 2 || unknowns.size() != 2) return;
    for (int i = 0; i < 2; i++) for (int k = 1; k >= 0; k--) {
        const std::string &y = unknowns[k], &x = unknowns[1 - k];
        std::vector<Ex> c;
        Ex top = nullptr, bottom = nullptr;
        fraction(zeros[i], top, bottom);
        if (!polynomialIn(expand(top), y, c) || c.size() != 2 || has(c[1], x)) continue;
        const Ex value = expand(over(negative(c[0]), c[1]));
        const Ex other = substitute(zeros[1 - i], symbol(y), value);
        if (has(other, y) || !has(other, x)) continue;
        std::vector<Ex> p;
        fraction(other, top, bottom);
        const bool polynomial = polynomialIn(expand(top), x, p) && p.size() > 1 && std::all_of(p.begin(), p.end(), [](Ex e) { return e->isNumber(); });
        Writer w(out, "elimination", "The system, with one letter less");
        w.say("Equation " + std::to_string(i + 1) + " gives " + y + " alone.", {letter(y) + "=" + termText(value)});
        w.say("Put it in the other equation. Now there is only " + x + ".", {termText(other) + "=0"});
        if (!polynomial) { w.say("This one has no formula, so it is solved with numbers."); return; }
        const auto roots = polynomialSteps(w, p, x, values);
        std::vector<std::string> lines;
        for (const auto& r : roots) {
            if (std::fabs(r.imag()) > 1e-10 || std::isnan(r.real())) continue;
            const double v = numberOf(value, with(values, {x}, {r.real()}));
            lines.push_back(letter(x) + "=" + shortest(r.real()) + "\\ \\ \\to \\ \\ " + letter(y) + "=" + shortest(v));
            if (k == 1) { w.part.result.push_back(r.real()); w.part.result.push_back(v); } else { w.part.result.push_back(v); w.part.result.push_back(r.real()); }
        }
        if (lines.empty()) w.say("None of its answers is real."); else w.say("Each real answer gives the other letter.", lines);
        return;
    }
    // Two polynomials: the determinant of Sylvester
    std::vector<Ex> a, b;
    const std::string &x = unknowns[0], &y = unknowns[1];
    if (!polynomialIn(expand(zeros[0]), y, a) || !polynomialIn(expand(zeros[1]), y, b) || a.size() < 2 || b.size() < 2 || a.size() + b.size() > 7) return;
    const int n = (int)a.size() - 1, m = (int)b.size() - 1;
    Cells s(n + m, n + m);
    for (int i = 0; i < m; i++) for (int k = 0; k <= n; k++) s.at(i, i + k) = Cell(a[n - k]);
    for (int i = 0; i < n; i++) for (int k = 0; k <= m; k++) s.at(m + i, i + k) = Cell(b[m - k]);
    const std::function<Ex(std::vector<std::vector<Ex>>)> det = [&](std::vector<std::vector<Ex>> d) -> Ex {
        if (d.size() == 1) return d[0][0];
        std::vector<Ex> t;
        for (size_t k = 0; k < d.size(); k++) {
            if (d[0][k]->is(0)) continue;
            std::vector<std::vector<Ex>> small;
            for (size_t i = 1; i < d.size(); i++) { small.push_back(d[i]); small.back().erase(small.back().begin() + (long)k); }
            t.push_back(times(num(k % 2 ? -1 : 1), times(d[0][k], det(small))));
        }
        return expand(add(t));
    };
    std::vector<std::vector<Ex>> d(n + m, std::vector<Ex>(n + m));
    for (int i = 0; i < n + m; i++) for (int k = 0; k < n + m; k++) d[i][k] = s.at(i, k).e;
    const Ex r = det(d);
    std::vector<Ex> p;
    if (!polynomialIn(r, x, p) || p.size() < 2 || !std::all_of(p.begin(), p.end(), [](Ex e) { return e->isNumber(); })) return;
    Writer w(out, "elimination", "The system, with the resultant");
    w.say("Both equations are polynomials of " + y + ". Its coefficients have only " + x + ".", {termText(expand(zeros[0])) + "=0", termText(expand(zeros[1])) + "=0"});
    w.say("They have a common " + y + " only where this determinant is 0. The rows are the coefficients of both, each time one place to the right.", {"\\det " + s.text() + "=0"});
    w.say("Its value does not have " + y + " any more.", {termText(r) + "=0"});
    const auto roots = polynomialSteps(w, p, x, values);
    std::vector<std::string> lines;
    std::vector<double> done;
    for (const auto& root : roots) {
        if (std::fabs(root.imag()) > 1e-7 || std::isnan(root.real()) || std::any_of(done.begin(), done.end(), [&](double v) { return std::fabs(v - root.real()) < 1e-7; })) continue;
        done.push_back(root.real());
        // Of the answers of the first equation there, the ones that are also of the second one
        std::vector<std::complex<double>> c;
        for (const Ex e : a) c.push_back(numberOf(e, with(values, {x}, {root.real()})));
        for (const auto& v : polynomialRoots(c)) if (std::fabs(v.imag()) < 1e-6) {
            const double test = numberOf(zeros[1], with(values, unknowns, {root.real(), v.real()}));
            if (std::fabs(test) < 1e-5) { lines.push_back(letter(x) + "=" + shortest(root.real()) + ",\\ \\ " + letter(y) + "=" + shortest(v.real())); w.part.result.push_back(root.real()); w.part.result.push_back(v.real()); }
        }
    }
    w.say(lines.empty() ? "None of them gives a real " + y + "." : "Put each real answer in the first equation, and keep the " + y + " that is also valid in the second one.", lines);
}

void newtonSystem(Worked& out, const std::vector<Ex>& zeros, const std::vector<std::string>& unknowns, const std::vector<double>& answer, const Values& values) {
    const size_t n = unknowns.size();
    std::vector<std::vector<Ex>> J(n, std::vector<Ex>(n));
    for (size_t i = 0; i < n; i++) for (size_t k = 0; k < n; k++) J[i][k] = differentiate(zeros[i], unknowns[k]);
    const auto F = [&](const std::vector<double>& v) { std::vector<double> f; for (const Ex e : zeros) f.push_back(numberOf(e, with(values, unknowns, v))); return f; };
    const auto slopes = [&](const std::vector<double>& v) { std::vector<std::vector<double>> j(n, std::vector<double>(n)); for (size_t i = 0; i < n; i++) for (size_t k = 0; k < n; k++) j[i][k] = numberOf(J[i][k], with(values, unknowns, v)); return j; };
    const auto next = [&](std::vector<double>& v, std::vector<double>& d) {
        std::vector<double> f = F(v);
        for (double& e : f) e = -e;
        if (!solveNumbers(slopes(v), f, d)) return false;
        for (size_t i = 0; i < n; i++) v[i] += d[i];
        return std::all_of(v.begin(), v.end(), [](double x) { return std::isfinite(x); });
    };
    const auto distance = [&](const std::vector<double>& a, const std::vector<double>& b) { double s = 0; for (size_t i = 0; i < n; i++) s += (a[i] - b[i]) * (a[i] - b[i]); return std::sqrt(s); };
    std::vector<double> start;
    for (const double unit : {1.0, 0.5, 0.2, 0.1}) {
        for (int trial = 0; trial < 5 && start.empty(); trial++) {
            std::vector<double> v(n), d;
            for (size_t i = 0; i < n; i++) { const double u = unit * std::pow(10.0, std::max(0.0, std::floor(std::log10(std::max(std::fabs(answer[i]), 1.0))))); v[i] = (std::round(answer[i] / u) + (trial == 0 ? 0 : trial == 1 ? 1 : trial == 2 ? -1 : trial == 3 ? (i % 2 ? 1 : 0) : (i % 2 ? 0 : 1))) * u; }
            if (distance(v, answer) < 0.02 * unit) continue;
            const std::vector<double> first = v;
            bool good = true;
            for (int i = 0; i < 15 && good; i++) good = next(v, d);
            if (good && distance(v, answer) < 1e-8 * (1 + distance(answer, std::vector<double>(n)))) start = first;
        }
        if (!start.empty()) break;
    }
    if (start.empty()) return;
    std::vector<std::string> X, X0;
    for (const std::string& u : unknowns) { X.push_back(letter(u)); X0.push_back(letter(u) + "_{0}"); }
    Writer w(out, "newton", "The system, with Newton-Raphson");
    std::vector<std::string> f, row;
    for (const Ex e : zeros) f.push_back(termText(e));
    w.say("Write each equation with 0 at one side.", {"F=" + column(f) + "=" + column(std::vector<double>(n, 0.0))});
    std::string j = "\\begin{bmatrix}", names = "\\begin{bmatrix}";
    for (size_t i = 0; i < n; i++) for (size_t k = 0; k < n; k++) {
        const std::string between = k ? "&" : i ? "\\\\" : "";
        j += between + termText(J[i][k]);
        names += between + "\\frac{\\partial F_{" + std::to_string(i + 1) + "}}{\\partial " + X[k] + "}";
    }
    w.say("The Jacobian has the slope of each equation with each letter.", {"J=" + names + "\\end{bmatrix}=" + j + "\\end{bmatrix}"});
    std::vector<double> v = start, d;
    const std::vector<double> f0 = F(start);
    const auto j0 = slopes(start);
    std::string numbers = "\\begin{bmatrix}";
    for (size_t i = 0; i < n; i++) for (size_t k = 0; k < n; k++) numbers += (k ? "&" : i ? "\\\\" : "") + real(j0[i][k], 5);
    numbers += "\\end{bmatrix}";
    w.say("Start at a rounded place near an answer, and calculate both there.", {column(X0) + "=" + column(start) + ",\\ \\ F=" + column(f0, 5) + ",\\ \\ J=" + numbers});
    next(v, d);
    std::vector<std::string> D;
    for (const std::string& u : unknowns) D.push_back("d_{" + letter(u) + "}");
    std::vector<double> right = f0;
    for (double& e : right) e = -e;
    w.say("The step d is the answer of a linear system, that is solved with Gauss.", {numbers + column(D) + "=" + column(right, 5) + "\\ \\ \\to \\ \\ " + column(D) + "=" + column(d)});
    std::vector<std::string> X1;
    for (const std::string& u : unknowns) X1.push_back(letter(u) + "_{1}");
    w.say("Add it to the start. That is the end of the first turn.", {column(X1) + "=" + column(start) + "+" + column(d) + "=" + column(v, 8)});
    auto& step = w.say("The next turns are the same, from the new place. |F| is how far the equations are from being true, and |d| how much the place moved.");
    step.table = {{"n"}};
    for (const std::string& x : X) step.table[0].push_back(x);
    step.table[0].push_back("|F|"); step.table[0].push_back("|d|");
    const auto size = [](const std::vector<double>& a) { double s = 0; for (const double e : a) s += e * e; return std::sqrt(s); };
    v = start;
    for (int i = 0; i < 25; i++) {
        std::vector<std::string> line = {std::to_string(i)};
        for (const double e : v) line.push_back(real(e, n > 3 ? 8 : 12));
        line.push_back(real(size(F(v)), 3));
        std::vector<double> to = v;
        const double before = size(v);
        if (!next(to, d)) break;
        line.push_back(real(size(d), 3));
        step.table.push_back(line);
        if (size(d) <= 1e-14 * (1 + before)) break;
        v = to;
    }
    std::vector<std::string> ends;
    for (size_t i = 0; i < n; i++) ends.push_back(X[i] + "\\approx " + real(v[i], 12));
    std::string all;
    for (const std::string& e : ends) all += (all.empty() ? "" : ",\\ \\ ") + e;
    w.say("The size of the step is about the square of the last one, so the good digits double each time.", {all});
    w.part.result = v;
}

void systemSteps(Worked& out, const std::vector<Ex>& zeros, const std::vector<std::string>& unknowns, const Values& values) {
    if (unknowns.size() <= 6 && zeros.size() <= 6 && linear(out, zeros, unknowns, values)) return;
    const Solved solved = solveEquations(zeros, unknowns);
    std::vector<double> best;
    size_t count = 0;
    for (const Solved::Answer& a : solved.answers) {
        std::vector<double> v;
        for (size_t i = 0; i < unknowns.size(); i++) {
            if (!a.exact.empty()) v.push_back(numberOf(solved.whole.empty() ? a.exact[i] : substitute(a.exact[i], symbol(solved.whole), num(0)), values));
            else v.push_back(a.numbers[i].complex && std::fabs(a.numbers[i].im) > 1e-10 ? NAN : a.numbers[i].re);
        }
        if (std::any_of(v.begin(), v.end(), [](double x) { return !std::isfinite(x); })) continue;
        count++;
        // One without zeros is a better example
        const auto zeros0 = [](const std::vector<double>& a) { return std::count_if(a.begin(), a.end(), [](double x) { return std::fabs(x) < 1e-9; }); };
        if (best.empty() || zeros0(v) < zeros0(best)) best = v;
    }
    substitution(out, zeros, unknowns, values);
    if (best.empty() || zeros.size() != unknowns.size()) return;
    const size_t before = out.parts.size();
    newtonSystem(out, zeros, unknowns, best, values);
    if (out.parts.size() > before) {
        const bool formula = std::any_of(solved.answers.begin(), solved.answers.end(), [](const Solved::Answer& a) { return !a.exact.empty(); });
        out.parts.back().note = std::string(formula ? "The program found the answers of this system with formulas, and here is the same with numbers. " : "The program starts from 160 places, takes only a part of a step when a whole one makes things worse, and calculates the slopes with small differences. ") +
                                (count > 1 ? "This start goes to one of the " + std::to_string(count) + " real answers. Other starts go to the other ones." : "");
        if (!formula) std::rotate(out.parts.begin(), out.parts.end() - 1, out.parts.end());
    }
}

} // namespace byhand
