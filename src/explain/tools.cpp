// Texts, exact numbers and elimination, for all the explanations
#include "explain/tools.h"

#include <algorithm>
#include <cstring>

Ex integralOf(Ex body, const std::string& x, Ex first, Ex last);       // in symbolic.cpp

namespace byhand {

std::string real(double v, int digits) {
    if (std::isnan(v)) return "?";
    if (std::isinf(v)) return v > 0 ? "\\infty" : "-\\infty";
    return decimals(v == 0 ? 0.0 : v, digits);
}

Ex exactOf(double v) {
    if (!std::isfinite(v) || std::fabs(v) > 1e9) return nullptr;
    // The decimals that a person writes, and simple fractions
    for (int64_t d = 1; d <= 1000000; d *= 10) if (const double n = v * (double)d; std::fabs(n - std::round(n)) <= 1e-13 * std::max(1.0, std::fabs(n))) return num(Rational((int64_t)std::llround(n), d));
    for (int64_t d = 3; d <= 200; d++) if (const double n = v * (double)d; std::fabs(n - std::round(n)) <= 1e-13 * std::max(1.0, std::fabs(n))) return num(Rational((int64_t)std::llround(n), d));
    return nullptr;
}

std::string shortest(double v, int digits) {
    Algebra algebra;
    const auto good = [](Ex e) { return e && e->number.d <= 200 && std::llabs(e->number.n) < 100000; };
    if (const Ex e = exactOf(v); good(e)) return termText(e);
    if (const Ex e = exactOf(v / 3.14159265358979323846); good(e)) return termText(times(e, constantPi()));
    for (const int r : {2, 3, 5, 6, 7, 10}) if (const Ex e = exactOf(v / std::sqrt((double)r)); good(e) && e->number.d <= 20) return termText(times(e, root(num(r))));
    return real(v, digits);
}

std::string complexText(std::complex<double> z, int digits) {
    const double small = 1e-13 * std::abs(z);
    if (std::fabs(z.imag()) <= small) return real(z.real(), digits);
    const std::string im = std::fabs(z.imag()) == 1 ? "" : real(std::fabs(z.imag()), digits);
    return (std::fabs(z.real()) <= small ? (z.imag() < 0 ? "-" : "") : real(z.real(), digits) + (z.imag() < 0 ? "-" : "+")) + im + "j";
}

std::string letter(const std::string& name) {
    if (currentAlgebra()) return termText(symbol(name));
    Algebra algebra;
    return termText(symbol(name));
}
std::string inside(Ex e) { return e->form == Form::Sum || coefficient(e).n < 0 ? "\\left(" + termText(e) + "\\right)" : termText(e); }
std::string signedPart(const std::string& latex) { return !latex.empty() && latex[0] == '-' ? "\\left(" + latex + "\\right)" : latex; }

Ex shortest(Ex e) {
    Ex best = e;
    try { for (const Ex other : {expand(e), together(e)}) if (sizeOf(other) < sizeOf(best)) best = other; } catch (const AlgebraError&) {}
    return best;
}

Ex withValues(Ex e, const Values& values, const std::vector<std::string>& except) {
    for (const auto& [name, v] : values) {
        if (v.complex || std::find(except.begin(), except.end(), name) != except.end() || !has(e, name)) continue;
        if (const Ex n = exactOf(v.re)) e = substitute(e, symbol(name), n);
    }
    return e;
}

Ex read(const NodePtr& node, const Context& c) {
    Assumptions needs;
    const NodePtr plain = withoutCalculus(node, c.functions, c.values, needs);
    return fromNode(plain, c.functions, [](Ex body, const std::string& x, Ex first, Ex last) -> Ex { try { return integralOf(body, x, first, last); } catch (const AlgebraError&) { return nullptr; } });
}

void fraction(Ex e, Ex& top, Ex& bottom) {
    e = together(e);
    std::vector<Ex> over, under;
    const auto put = [&](Ex f) {
        if (f->isNumber()) { over.push_back(num(f->number.n)); under.push_back(num(f->number.d)); }
        else if (f->form == Form::Power && coefficient(f->args[1]).n < 0) under.push_back(power(f->args[0], negative(f->args[1])));
        else over.push_back(f);
    };
    if (e->form == Form::Product) for (const Ex f : e->args) put(f); else put(e);
    top = over.empty() ? num(1) : mul(over);
    bottom = under.empty() ? num(1) : mul(under);
}

int timesInside(Ex e, const std::string& x) {
    if (e->form == Form::Symbol) return e->name == x;
    int n = 0;
    for (const Ex a : e->args) n += timesInside(a, x);
    return n;
}

double numberOf(Ex e, const Values& values) {
    try { const Value v = valueOf(e, values); return v.complex && std::fabs(v.im) > 1e-12 * (1 + std::fabs(v.re)) ? NAN : v.re; }
    catch (const std::exception&) { return NAN; }
}
Values with(Values values, const std::vector<std::string>& names, const std::vector<double>& numbers) {
    for (size_t i = 0; i < names.size(); i++) values[names[i]] = numbers[i];
    return values;
}

// ------------------------------------------------------------------ Cells

Cell::Cell(Ex exact) : e(exact), v(numberOf(exact)) {}
bool Cell::zero() const { return e ? e->is(0) : std::fabs(v) < 1e-12; }
std::string Cell::text() const {
    if (e && (!e->isNumber() || (e->number.d < 100000 && std::llabs(e->number.n) < 10000000))) return termText(e);
    return real(v, 5);
}
static Cell join(const Cell& a, const Cell& b, char op) {
    const double v = op == '+' ? a.v + b.v : op == '-' ? a.v - b.v : op == '*' ? a.v * b.v : a.v / b.v;
    if (a.e && b.e) {
        try {
            Ex r = op == '+' ? plus(a.e, b.e) : op == '-' ? minus(a.e, b.e) : op == '*' ? times(a.e, b.e) : over(a.e, b.e);
            if (!r->isNumber()) { r = together(r); const Ex other = expand(r); if (sizeOf(other) < sizeOf(r)) r = other; }
            Cell c(r);
            if (r->isNumber() || std::isnan(v)) return c;
            c.v = v;
            return c;
        } catch (const AlgebraError&) {}                   // numbers that are too large
    }
    return Cell::decimal(v);
}
Cell operator+(const Cell& a, const Cell& b) { return join(a, b, '+'); }
Cell operator-(const Cell& a, const Cell& b) { return join(a, b, '-'); }
Cell operator*(const Cell& a, const Cell& b) { return join(a, b, '*'); }
Cell operator/(const Cell& a, const Cell& b) { return join(a, b, '/'); }

std::string Cells::text() const {
    std::string t = "\\begin{bmatrix}";
    for (int i = 0; i < rows; i++) for (int k = 0; k < cols; k++) t += (k ? "&" : i ? "\\\\" : "") + at(i, k).text();
    return t + "\\end{bmatrix}";
}
Cells operator*(const Cells& a, const Cells& b) {
    Cells r(a.rows, b.cols);
    for (int i = 0; i < a.rows; i++) for (int k = 0; k < b.cols; k++) {
        Cell s(0.0);
        for (int m = 0; m < a.cols; m++) s = s + a.at(i, m) * b.at(m, k);
        r.at(i, k) = s;
    }
    return r;
}
Cells transposed(const Cells& a) {
    Cells r(a.cols, a.rows);
    for (int i = 0; i < a.rows; i++) for (int k = 0; k < a.cols; k++) r.at(k, i) = a.at(i, k);
    return r;
}
Cells cellsOf(const Question::Grid& g, const Context& c) {
    Cells m(g.rows, g.cols);
    for (size_t i = 0; i < m.all.size() && i < g.cells.size(); i++) {
        const Value v = [&] { try { return compute(g.cells[i], c.values, c.functions); } catch (const ExpressionError&) { return Value(NAN); } }();
        if (!v.complex && std::isfinite(v.re) && exactOf(v.re)) { m.all[i] = Cell(v.re); continue; }
        try { m.all[i] = Cell(read(g.cells[i], c)); } catch (const std::exception&) { m.all[i] = Cell::decimal(v.re); }
        if (!v.complex) m.all[i].v = v.re;
    }
    return m;
}

void eliminate(Writer& w, Cells& m, int cols, std::vector<int>* pivots) {
    int row = 0;
    double size = 0;
    for (const Cell& c : m.all) if (!std::isnan(c.v)) size = std::max(size, std::fabs(c.v));
    for (Cell& c : m.all) if (!c.e && std::fabs(c.v) < 1e-13 * size) c = Cell(0.0);
    const auto name = [](int i) { return "R_{" + std::to_string(i + 1) + "}"; };
    for (int k = 0; k < cols && row < m.rows; k++) {
        // By hand the simplest number is the best one: a 1, or the one with the shortest text. With decimals the largest one
        int best = -1;
        const auto cost = [&](const Cell& c) { return !c.e ? 1e3 - std::fabs(c.v) / (size + 1e-300) : c.one() ? 0.0 : c.e->is(-1) ? 1.0 : 2.0 + (double)c.text().size(); };
        for (int i = row; i < m.rows; i++) if (!m.at(i, k).zero() && (best < 0 || cost(m.at(i, k)) < cost(m.at(best, k)) - 1e-9)) best = i;
        if (best < 0) continue;
        std::vector<std::string> moves;
        if (best != row) {
            for (int c = 0; c < m.cols; c++) std::swap(m.at(best, c), m.at(row, c));
            moves.push_back(name(row) + "\\to " + name(best) + ",\\ \\ " + name(best) + "\\to " + name(row));
        }
        const Cell pivot = m.at(row, k);
        if (!pivot.one()) {
            for (int c = 0; c < m.cols; c++) m.at(row, c) = m.at(row, c) / pivot;
            m.at(row, k) = Cell(1.0);
            moves.push_back(name(row) + "\\to \\frac{" + name(row) + "}{" + pivot.text() + "}");
        }
        for (int i = 0; i < m.rows; i++) {
            if (i == row || m.at(i, k).zero()) continue;
            const Cell factor = m.at(i, k);
            for (int c = 0; c < m.cols; c++) {
                m.at(i, c) = m.at(i, c) - factor * m.at(row, c);
                if (!m.at(i, c).e && std::fabs(m.at(i, c).v) < 1e-13 * size) m.at(i, c) = Cell(0.0);
            }
            m.at(i, k) = Cell(0.0);
            const std::string t = factor.text();
            const bool minus = !t.empty() && t[0] == '-';
            const std::string part = minus ? t.substr(1) : t;
            const bool sum = factor.e && factor.e->form == Form::Sum;
            moves.push_back(name(i) + "\\to " + name(i) + (minus && !sum ? "+" : "-") + (sum ? "\\left(" + t + "\\right)" : part == "1" ? "" : part) + name(row));
        }
        if (moves.empty()) moves.push_back("");
        std::string all;
        for (const std::string& s : moves) all += (all.empty() ? "" : ",\\ \\ ") + s;
        auto& step = w.say("Column " + std::to_string(k + 1) + ": the pivot is in row " + std::to_string(row + 1) + (moves[0].empty() ? ", and the column is already ready." : ". These changes leave a 1 there and 0 in the rest of the column."));
        // Many changes go in several lines
        if (moves.size() <= 3) { if (!all.empty()) step.formulas.push_back(all); }
        else for (size_t i = 0; i < moves.size(); i += 3) { std::string line; for (size_t j = i; j < std::min(i + 3, moves.size()); j++) line += (line.empty() ? "" : ",\\ \\ ") + moves[j]; step.formulas.push_back(line); }
        step.formulas.push_back(m.text());
        if (pivots) pivots->push_back(k);
        row++;
    }
}

} // namespace byhand
