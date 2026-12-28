#ifndef EXPLAIN_TOOLS_H
#define EXPLAIN_TOOLS_H

#include "algebra/answers.h"
#include "algebra/question.h"
#include "algebra/solve.h"
#include "explain/worked.h"

#include <cmath>
#include <complex>

// What all the explanations share. Only for the files of explain/
namespace byhand {

// Everything that a line can use
struct Context {
    const Functions& functions;
    const Values& values;                                  // of the sliders and the constants
};

// Writes one part
class Writer {
public:
    Writer(Worked& all, const std::string& method, const std::string& title) : all_(all) { part.method = method; part.title = title; }
    ~Writer() { if (!part.steps.empty()) all_.parts.push_back(std::move(part)); }
    Writer(const Writer&) = delete;
    Worked::Step& say(const std::string& text, std::vector<std::string> formulas = {}) { part.steps.push_back({text, std::move(formulas), {}}); return part.steps.back(); }
    void add(const std::string& formula) { if (part.steps.empty()) say(""); part.steps.back().formulas.push_back(formula); }
    Worked::Part part;

private:
    Worked& all_;
};

// ---- Numbers and names as LaTeX
std::string real(double v, int digits = 6);
std::string shortest(double v, int digits = 6);            // 3/4 and 2 pi when it is one of them
std::string complexText(std::complex<double> z, int digits = 6);
std::string letter(const std::string& name);               // omega as \omega
std::string inside(Ex e);                                  // with ( ) when it is a sum
std::string signedPart(const std::string& latex);          // with ( ) when it starts with -
inline std::string words(const std::string& text) { return "\"" + text; }      // a cell of a table that is not a formula
inline std::string equal(const std::string& a, const std::string& b) { return a == b ? a : a + "=" + b; }
Ex shortest(Ex e);                                         // the shortest of some ways to write it
Ex exactOf(double v);                                      // a fraction, or null when it is not one with few digits

// ---- Algebra
Ex read(const NodePtr& node, const Context& c);            // with its integrals and its functions. The values of the letters that are fractions are put in it
Ex withValues(Ex e, const Values& values, const std::vector<std::string>& except = {});
void fraction(Ex e, Ex& top, Ex& bottom);
int timesInside(Ex e, const std::string& x);               // how many times a letter is written
double numberOf(Ex e, const Values& values = {});          // NaN when it is not real
Values with(Values values, const std::vector<std::string>& names, const std::vector<double>& numbers);

// ---- A number of a matrix: exact while it can be, and with decimals when not
struct Cell {
    Ex e = nullptr;                                        // null: only v
    double v = 0;
    Cell() = default;
    Cell(Ex exact);
    explicit Cell(double number) : e(exactOf(number)), v(number) {}
    static Cell decimal(double number) { Cell c; c.v = number; return c; }
    bool zero() const;
    bool one() const { return e ? e->is(1) : std::fabs(v - 1) < 1e-14; }
    std::string text() const;
};
Cell operator+(const Cell& a, const Cell& b);
Cell operator-(const Cell& a, const Cell& b);
Cell operator*(const Cell& a, const Cell& b);
Cell operator/(const Cell& a, const Cell& b);

struct Cells {
    int rows = 0, cols = 0;
    std::vector<Cell> all;
    Cells(int r = 0, int c = 0) : rows(r), cols(c), all((size_t)r * c, Cell(0.0)) {}
    Cell& at(int i, int k) { return all[(size_t)i * cols + k]; }
    const Cell& at(int i, int k) const { return all[(size_t)i * cols + k]; }
    std::string text() const;                              // LaTeX
};
Cells operator*(const Cells& a, const Cells& b);
Cells transposed(const Cells& a);
Cells cellsOf(const Question::Grid& g, const Context& c);

// Gauss and Jordan, until the first "cols" columns are the ones of the identity. Every step is written. pivots: the columns that have one
void eliminate(Writer& w, Cells& m, int cols, std::vector<int>* pivots = nullptr);

} // namespace byhand

#endif // EXPLAIN_TOOLS_H
