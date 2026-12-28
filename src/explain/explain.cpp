// Chooses what to explain of a line. Its operations with vectors and matrices, solve, dsolve... are done again while a Listening writes
// what each one was asked. The integrals, derivatives, sums, limits and transforms are found in the tree of the line
#include "explain/explain.h"

#include "algebra/vectors.h"
#include "explain/parts.h"

#include <algorithm>
#include <cstring>

namespace {

using byhand::Context;
using Type = Node::Type;

const size_t MOST = 8;                         // parts of a line

void question(Worked& out, const Question& q, const Context& c) {
    Algebra algebra;
    algebra.values = c.values;
    if (!q.grids.empty() && byhand::matrixSteps(out, q, c)) return;
    if (q.what == "solve") byhand::solveSteps(out, q, c);
    else if (q.what == "steps") byhand::integralSteps(out, q.nodes[0], c);
    else if (q.what == "series") byhand::taylorSteps(out, q, c);
    else if (q.what == "limit") byhand::manyLimitSteps(out, q, c);
    else if (q.what == "dsolve") byhand::odeSteps(out, q, c);
    else if (q.what == "fit") byhand::fitSteps(out, q, c);
    else if (q.what == "digits") byhand::digitsSteps(out, q, c);
    else if (q.what == "lagrange") byhand::extremeSteps(out, q, c);
    else if (q.what == "curve" || q.what == "surface") byhand::pathSteps(out, q, c);
    else if (!q.grids.empty()) byhand::fieldSteps(out, q, c);
}

// The pieces of calculus of a tree, from the inside to the outside
void calculusOf(const NodePtr& n, std::vector<NodePtr>& out) {
    if (!n) return;
    for (const NodePtr& a : n->args) calculusOf(a, out);
    const bool loop = n->type == Type::Loop && n->op != 'L';
    if (n->type == Type::Derivative || n->type == Type::Antiderivative || n->type == Type::Transform || loop) out.push_back(n);
}

void calculus(Worked& out, const NodePtr& n, const Context& c) {
    Algebra algebra;
    algebra.values = c.values;
    if (n->type == Type::Derivative) {
        NodePtr body = n->args[0];
        std::string x = n->name;
        if (x == "'") {                        // f'(3): the slope of f, and its place does not matter
            const auto f = c.functions.find(body->name);
            if (body->type != Type::UserCall || f == c.functions.end() || !f->second.body || f->second.params.empty()) return;
            body = f->second.body; x = f->second.params[0];
        }
        Values values = c.values;
        values.erase(x);
        byhand::derivativeSteps(out, byhand::withValues(byhand::read(body, {c.functions, values}), values, {x}), x, (int)std::max(n->value, 1.0), {c.functions, values});
    } else if (n->type == Type::Antiderivative || (n->type == Type::Loop && n->op == 'S')) byhand::integralSteps(out, n, c);
    else if (n->op && std::strchr("bpm", n->op)) byhand::limitSteps(out, n, c);
    else if (n->type == Type::Loop) byhand::sumSteps(out, n, c);
    else byhand::transformSteps(out, n, c);
}

std::string methodOf(const NodePtr& n) {
    if (n->type == Type::Derivative) return "derivative";
    if (n->type == Type::Antiderivative || (n->type == Type::Loop && n->op == 'S')) return "integral";
    if (n->type == Type::Transform) return n->op == 'L' || n->op == 'l' ? "laplace" : n->op == 'R' || n->op == 'O' ? "residue" : "fourier-transform";
    return n->op && std::strchr("bpm", n->op) ? "limit" : "sum";
}

// Anything that fails only leaves its part out
template <class F> void careful(Worked& out, F work) {
    const size_t before = out.parts.size();
    try { work(); }
    catch (const Cancelled&) { throw; }
    catch (const std::exception& error) { out.parts.resize(std::min(before, out.parts.size())); out.problems.push_back(error.what()); }
    catch (...) { out.parts.resize(std::min(before, out.parts.size())); out.problems.push_back("too long"); }
}

std::vector<NodePtr> sidesOf(const Statement& s) {
    if (s.point.size() > 1) return s.point;
    std::vector<NodePtr> out;
    if (s.lhs) out.push_back(s.lhs);
    if (s.rhs) out.push_back(s.rhs);
    return out;
}

} // namespace

Worked explained(const Graph::Asked& line) {
    Worked out;
    const Context c{line.functions, line.values};
    if (line.request) {
        careful(out, [&] { Algebra algebra; byhand::stepInTime(out, *line.request); });
        return out;
    }
    const Statement& s = line.statement;
    std::vector<NodePtr> trees = sidesOf(s);
    if (trees.empty()) return out;

    // The operations
    std::vector<Question> heard;
    careful(out, [&] {
        Vectors vectors(line.definitions, line.functions, line.is3D, line.options);
        if (std::none_of(trees.begin(), trees.end(), [&](const NodePtr& n) { return vectors.needed(n); })) return;
        // The other lines first, without listening: what they did belongs to them
        const std::function<void(const NodePtr&)> others = [&](const NodePtr& n) {
            if (!n->name.empty() && n->name != s.defines) if (const auto d = line.definitions.find(n->name); d != line.definitions.end() && d->second.params.empty()) { try { vectors.value(n->name); } catch (const ExpressionError&) {} }
            for (const NodePtr& a : n->args) if (a) others(a);
        };
        for (const NodePtr& n : trees) others(n);
        Listening listening;
        std::vector<NodePtr> lowered;
        try {
            if (s.point.size() > 1) for (const NodePtr& cell : vectors.lower(makeNode(Type::Matrix, "", s.point, 'v', (double)s.point.size()), s.params).cells) lowered.push_back(cell);
            else for (const NodePtr& n : trees) for (const NodePtr& cell : vectors.lower(n, s.params).cells) lowered.push_back(cell);
        } catch (const ExpressionError&) {}
        heard = listening.heard;
        trees = lowered;
        // Their answers do not have to be explained again
        if (!heard.empty() && std::none_of(heard.begin(), heard.end(), [](const Question& q) { return q.what == "curve" || q.what == "surface"; })) trees.clear();
    });
    std::set<std::string> done;
    for (const Question& q : heard) {
        std::string key = q.what + q.text;
        for (const NodePtr& n : q.nodes) if (n) key += contentOf(n, {}, {});
        for (const auto& g : q.grids) for (const NodePtr& n : g.cells) key += contentOf(n, {}, {}) + ",";
        if (out.parts.size() < MOST && done.insert(key).second) careful(out, [&] { question(out, q, c); });
    }

    std::vector<NodePtr> pieces;
    for (const NodePtr& n : trees) calculusOf(n, pieces);
    for (const NodePtr& n : pieces) if (out.parts.size() < MOST && done.insert(contentOf(n, {}, {})).second) careful(out, [&] { calculus(out, n, c); });
    if (out.parts.empty() && !pieces.empty()) out.method = methodOf(pieces.back());
    if (!out.parts.empty() || !heard.empty() || !pieces.empty()) return out;

    // y = f(x): where it is 0
    NodePtr f;
    if (s.relation == "=" && s.defines.empty() && s.rhs) {
        if (s.lhs->type == Type::Variable && s.lhs->name == "y") f = s.rhs;
        else if (s.rhs->type == Type::Variable && s.rhs->name == "y") f = s.lhs;
    } else if (s.point.empty() && s.relation.empty()) f = s.lhs;
    if (!f) return out;
    std::set<std::string> names;
    collectVariables(f, names, &line.functions);
    if (!names.count("x") || names.count("y") || names.count("z")) return out;
    careful(out, [&] {
        Question q;
        q.what = "solve"; q.nodes = {f}; q.names = {"x"};
        try {
            Budget budget(200000000);                          // about two seconds. A sum of a thousand terms would need many minutes
            question(out, q, c);
        } catch (const TooHeavy&) { out.parts.clear(); out.method = "bracket"; }
        for (Worked::Part& p : out.parts) p.title = "Where the curve crosses the axis: " + std::string(1, (char)std::tolower(p.title[0])) + p.title.substr(1);
    });
    return out;
}

std::string methodOf(const Expression& e) {
    switch (e.kind) {
    case Kind::Implicit: case Kind::Implicit3D: case Kind::Crossing: return "intervals";
    case Kind::Field: return "streamlines";
    case Kind::Evolution: return e.coordinates.empty() ? "runge-kutta" : "lagrangian";
    case Kind::Extremes: return "lagrange";
    case Kind::Stem: return "fourier-series";
    default: return e.quantity ? "units" : "";
    }
}

bool canExplain(const Expression& e) {
    if (!e.error.empty() || e.kind == Kind::Loading || e.kind == Kind::Empty || e.kind == Kind::Part || e.kind == Kind::Color) return false;
    return !e.solution.empty() || !e.found.empty() || !e.extremes.empty() || e.result || e.unsolved || !methodOf(e).empty();
}

std::vector<std::string> methodsOf(const Graph& g) {
    if (g.motor) return {"stepper", "runge-kutta"};
    if (g.wave) return {"line"};
    if (g.quantum) { if (g.quant.packet) return {"packet", "schrodinger"}; return {"schrodinger"}; }
    if (g.antenna) return {"moments"};
    if (g.materials) {
        const MaterialOptions& o = g.mat;
        const auto solids = [&](std::vector<std::string> first) { if (o.moves()) first.push_back("implicit-steps"); first.push_back(o.space ? "conjugate-gradients" : "mesh"); return first; };
        switch (o.study) {
        case FemProblem::Gas: return {"gas"};
        case FemProblem::Air: return {"flow", "radiation"};
        case FemProblem::Wave: if (o.space) return {"yee"}; return {"finite-elements", "mesh"};
        case FemProblem::Solid: return solids({"bending", "finite-elements"});
        case FemProblem::Heat: return solids({"finite-elements", "radiation"});
        case FemProblem::Magnetic: { std::vector<std::string> all = solids({"finite-elements"}); if (o.space) { all.push_back("core-losses"); all.push_back("windings"); } return all; }
        default: return solids({"finite-elements"});
        }
    }
    if (g.simulate) {
        if (g.request && g.request->mechanics) return {"lagrangian", "variational"};
        if (!g.request || g.request->dimensions == 0) return {"runge-kutta"};
        return {"differences", "runge-kutta", "chebyshev"};
    }
    if (g.magnetic) return {"biot-savart", "streamlines"};
    return {};
}

// ------------------------------------------------------------------ For a document

static std::string plain(const std::string& text) {        // the words, with the signs that mean something else in LaTeX
    std::string out;
    for (const char c : text) {
        if (std::strchr("&%$#_{}", c) && c) out += std::string("\\") + c;
        else if (c == '^') out += "\\textasciicircum{}";
        else if (c == '~') out += "\\textasciitilde{}";
        else if (c == '\\') out += "\\textbackslash{}";
        else if (c == '<' || c == '>' || c == '|') out += std::string("$") + c + "$";
        else out += c;
    }
    return out;
}

std::string latexOf(const Worked& w) {
    std::string out = "% Needs \\usepackage{amsmath}\n";
    for (const Worked::Part& p : w.parts) {
        out += "\\subsection*{" + plain(p.title) + "}\n\\begin{enumerate}\n";
        bool item = false;
        for (const Worked::Step& s : p.steps) {
            if (!s.text.empty() || !item) out += "\\item " + plain(s.text) + "\n";
            item = true;
            if (s.formulas.size() == 1) out += "\\[ " + s.formulas[0] + " \\]\n";
            else if (!s.formulas.empty()) { out += "\\begin{gather*}\n"; for (size_t i = 0; i < s.formulas.size(); i++) out += s.formulas[i] + (i + 1 < s.formulas.size() ? " \\\\\n" : "\n"); out += "\\end{gather*}\n"; }
            if (s.table.empty()) continue;
            out += "\\begin{center}\\begin{tabular}{" + std::string(s.table[0].size(), 'l') + "}\n\\hline\n";
            for (size_t i = 0; i < s.table.size(); i++) {
                for (size_t k = 0; k < s.table[i].size(); k++) { const std::string& c = s.table[i][k]; out += (k ? " & " : "") + (c.empty() ? "" : c[0] == '"' ? plain(c.substr(1)) : "$" + c + "$"); }
                out += i ? " \\\\\n" : " \\\\ \\hline\n";
            }
            out += "\\hline\n\\end{tabular}\\end{center}\n";
        }
        out += "\\end{enumerate}\n";
        if (!p.note.empty()) out += plain(p.note) + "\n";
    }
    return out;
}
