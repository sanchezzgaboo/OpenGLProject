// Vectors, matrices and tables of the list, and the lines whose answer has several rows: solve, fit, lagrange...
#include "document/graph_parts.h"
#include "algebra/facts.h"
#include "algebra/series.h"
#include "algebra/vectors.h"
#include "drawing/colors.h"
#include "numeric/fit.h"
#include "numeric/region3d.h"

#include <numeric>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <thread>

using namespace reading;

// A number such as 0.5, 3 or 1.41421, as LaTeX
std::string reading::numberText(const Value& v) {
    const auto real = [](double x) {
        if (std::isnan(x)) return std::string("?");
        if (std::isinf(x)) return std::string(x > 0 ? "\\infty" : "-\\infty");
        char text[64];
        std::snprintf(text, sizeof text, "%.6g", x == 0 ? 0.0 : x);
        std::string s = text;
        const size_t e = s.find('e');
        if (e == std::string::npos) return s;
        return s.substr(0, e) + "\\cdot10^{" + std::to_string(std::atoi(s.c_str() + e + 1)) + "}";
    };
    if (!v.complex || v.im == 0 || std::isnan(v.im)) return real(v.re);
    const std::string im = std::fabs(v.im) == 1 ? "" : real(std::fabs(v.im));
    return (v.re == 0 ? (v.im < 0 ? "-" : "") : real(v.re) + (v.im < 0 ? "-" : "+")) + im + "j";
}

std::string reading::matrixText(const std::vector<std::string>& cells, int rows) {
    const size_t cols = cells.size() / rows;
    std::string s = "\\begin{bmatrix}";
    for (size_t i = 0; i < cells.size(); i++) s += (i ? i % cols ? "&" : "\\\\" : "") + cells[i];
    return s + "\\end{bmatrix}";
}

bool reading::hasTensors(const NodePtr& n, const std::set<std::string>& points) {
    if (n->type == Node::Type::Matrix || n->type == Node::Type::Operation || n->type == Node::Type::Reference || (n->type == Node::Type::Binary && n->name == "x")) return true;
    if ((n->type == Node::Type::Variable || n->type == Node::Type::UserCall) && points.count(n->name.substr(0, n->name.find('_')))) return true;
    return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return hasTensors(a, points); });
}

// Writes the vectors of all the lines with numbers. forms: f for a field, m for a matrix, a for an arrow, o for lagrange, d for a
// line that only other lines can use, r for the answers of solve, and 0 for the others. The cells of the first three go to Statement::point
// The points of a table. In 2D each column after the first one is a group of points, and in 3D the columns are x, y and z
void Graph::readTable(Expression& e, std::set<std::string>& points) {
    e.kind = Kind::Empty;                                   // until the end of the analysis
    e.places.clear(); e.found.clear();
    try {
        const std::string name = e.text.empty() ? "" : nameIn(e.text);
        const std::string& data = e.start["data"];
        if (data.find_first_not_of(" \t\n") == std::string::npos) throw ExpressionError("Copy the numbers in a spreadsheet and paste them here, or write them");
        const std::string kept = keepTable(data);
        const auto t = keptTable(kept);
        if (name.empty() || tables_.count(name)) throw ExpressionError(name.empty() ? "Give it a name, such as T" : name + " is already defined in another line");
        for (const Expression& other : expressions) if (&other != &e && !other.isTable()) {
            const size_t p = other.text.find('=');
            if (p != std::string::npos && nameIn(other.text.substr(0, p)) == name) throw ExpressionError(name + " is already defined in another line");
        }
        tables_[name] = makeNode(Node::Type::Operation, "table", {variable(kept)});
        points.insert(name);
        e.name = name;
        const size_t rows = t->rows(), cols = (size_t)t->cols;
        for (size_t i = 0; i < rows; i++) {
            const double* r = &t->cells[i * cols];
            if (cols == 1) e.places.push_back({(double)i + 1, r[0], 0});
            else if (is3D && cols > 2) e.places.push_back({r[0], r[1], r[2]});
            else for (size_t c = 1; c < cols; c++) if (e.places.size() < 200000) e.places.push_back({r[0], r[c], 0});
        }
    } catch (const ExpressionError& error) { e.error = error.what(); }
}
int Graph::addTable(const std::string& data, int position) {
    std::set<std::string> used;
    for (const Expression& e : expressions) used.insert(e.isTable() ? e.text : nameIn(e.text.substr(0, e.text.find('='))));
    std::string name;
    for (const char* c : {"T", "D", "M", "Q", "U", "T_1", "T_2", "T_3", "T_4", "T_5", "T_6", "T_7", "T_8", "T_9"}) if (name.empty() && !used.count(c)) name = c;
    const int i = add(name, position);
    expressions[i].start["table"] = "1";
    expressions[i].start["data"] = data;
    return i;
}

void Graph::lowerVectors(std::vector<Statement>& statements, std::map<std::string, size_t>& definedBy, std::set<std::string>& points, std::vector<Tensor>& tensors, std::vector<char>& forms) {
    const size_t count = expressions.size();
    const auto works = [&](size_t i) { return expressions[i].kind != Kind::Empty && expressions[i].error.empty() && statements[i].lhs; };
    // (-y, x) is a field
    const auto isField = [&](const Statement& s) {
        if (s.point.size() < 2) return false;
        const auto coordinate = [](const std::string& p) { return COORDINATES.count(p) > 0; };
        if (s.params.size() > 1 && s.params.size() == s.point.size()) return true;
        if (std::any_of(s.params.begin(), s.params.end(), coordinate)) return true;
        std::set<std::string> names;
        for (const NodePtr& p : s.point) collectVariables(withoutConditions(p), names, &functions);
        return s.params.empty() && std::any_of(names.begin(), names.end(), coordinate);
    };
    bool some = false;
    for (size_t i = 0; i < count; i++) if (works(i)) {
        Statement& s = statements[i];
        some = some || isField(s) || (s.point.empty() && s.relation.empty() && !s.defines.empty() && s.params.empty() && isRegionNode(s.lhs));
        for (const NodePtr* side : sidesOf(s)) some = some || hasTensors(*side, points);
    }
    if (!some) return;

    std::map<std::string, Definition> definitions;
    std::string key = "vectors " + std::to_string(is3D) + std::to_string(options.degrees);
    std::vector<NodePtr> all;
    std::vector<Statement> lines(count);
    for (size_t i = 0; i < count; i++) if (works(i)) {
        const Statement& s = lines[i] = statements[i];
        key += "\n" + std::to_string(i) + s.defines + "(";
        for (const std::string& p : s.params) key += p + ",";
        key += ")" + s.relation;
        for (const NodePtr* side : sidesOf(statements[i])) key += "|" + contentOf(*side, {}, {});
        if (s.defines.empty()) continue;
        Definition d;
        d.params = s.params;
        d.node = s.point.empty() ? s.lhs : makeNode(Node::Type::Matrix, "", s.point, 'v', (double)s.point.size());
        d.domain = expressions[i].domain;
        for (const auto& [name, limits] : d.domain) key += name + ":" + limits.first + "," + limits.second + ";";
        definitions[s.defines] = d;
    }
    for (size_t i = 0; i < count; i++) if (!statements[i].defines.empty() && !works(i)) definitions[statements[i].defines] = {};
    for (const auto& [name, node] : tables_) if (!definitions.count(name)) { definitions[name] = {{}, node, {}}; key += "\n" + name + "=" + node->args[0]->name; }
    definitions_ = definitions;
    std::shared_ptr<const Result> result;
    JobPtr pending;
    std::vector<char> fields(count);
    for (size_t i = 0; i < count; i++) fields[i] = works(i) && isField(statements[i]);
    try {
        result = solve(key, makeNode(Node::Type::Number, "", {}), {}, {}, [=, functions = functions, options = options, is3D = is3D](Result& r) {
            Vectors vectors(definitions, functions, is3D, options);
            r.lines.assign(count, {});
            for (size_t i = 0; i < count; i++) {
                Statement s = lines[i];
                if (!s.lhs) continue;
                Result::Line& line = r.lines[i];
                vectors.note.clear();
                try {
                    std::vector<NodePtr> sides;
                    for (const NodePtr* side : sidesOf(s)) sides.push_back(*side);
                    if (!fields[i] && std::none_of(sides.begin(), sides.end(), [&](const NodePtr& n) { return vectors.needed(n); })) continue;
                    if (!s.defines.empty() && s.point.empty() && s.params.empty() && isRegionNode(s.lhs)) continue;
                    if (!s.defines.empty()) {
                        line.sides = {vectors.value(s.defines)};
                        if (vectors.later(s.defines)) { line.later = true; continue; }
                    } else if (!s.point.empty()) line.sides = {vectors.lower(makeNode(Node::Type::Matrix, "", s.point, 'v', (double)s.point.size()))};
                    else for (const NodePtr& side : sides) line.sides.push_back(vectors.lower(side));
                    Tensor& t = line.sides[0];
                    if (sides.size() > 1 && s.point.empty()) for (const Tensor& side : line.sides) if (!side.scalar()) throw ExpressionError("An equation needs numbers at both sides, and this has a vector or a matrix");
                    // A field in other coordinates is shown with them, and drawn with x, y and z
                    if (t.solved && s.point.empty()) {
                        std::vector<std::string> texts;
                        size_t length = 0;
                        for (const NodePtr& c : t.cells) { texts.push_back(hasCalculus(c, {}) ? "" : latexOf(c, functions)); length += texts.back().size(); if (texts.back().empty()) length = 100000; }
                        const bool numeric = std::any_of(t.cells.begin(), t.cells.end(), [](const NodePtr& c) { return c->type == Node::Type::Numeric; });
                        if (length < 1500 && !numeric) line.solution = t.scalar() ? texts[0] : matrixText(texts, t.rows);
                    }
                    if (t.vector && !t.list) {
                        std::vector<std::string> names = t.basis.empty() ? s.params : t.basis;
                        if (t.basis.empty() && fields[i] == 0) names.clear();
                        if (!names.empty()) t = vectors.cartesian(t, names);
                    }
                } catch (const ExpressionError& error) { line.error = error.what(); }
                line.note = vectors.note;
            }
        });
    } catch (const Loading& l) { pending = l.job; }

    std::set<std::string> open;                             // names that are not ready
    for (size_t i = 0; i < count; i++) {
        if (!works(i)) continue;
        Expression& e = expressions[i];
        Statement& s = statements[i];
        const auto forget = [&] { if (s.point.empty()) { definedBy.erase(s.defines); functions.erase(s.defines); } };
        if (s.point.empty() && s.relation.empty() && s.params.empty() && !s.defines.empty() && isRegionNode(s.lhs)) {
            std::set<std::string> names;
            collectVariables(s.lhs, names);
            const NodePtr c = s.lhs;
            forget();
            if (is3D && !names.count("z")) { forms[i] = 'd'; continue; }
            s.lhs = regionFunction(c);
            s.rhs = makeNode(Node::Type::Number, "", {});
            s.relation = is3D ? (magnetic || materials || quantum || antenna || simulate ? "=" : "<") : c->args[0]->op == 'L' || c->args[0]->op == 'G' ? "<=" : "<";
            s.defines.clear();
            continue;
        }
        if (pending) {
            bool uses = fields[i] != 0;
            for (const NodePtr* side : sidesOf(s)) uses = uses || hasTensors(*side, points);
            if (uses) { e.job = pending; if (!s.defines.empty()) { open.insert(s.defines); if (!s.params.empty()) functions.erase(s.defines); } }
            continue;
        }
        const Result::Line& line = result->lines[i];
        if (!line.error.empty()) { e.error = line.error; if (s.point.empty()) functions.erase(s.defines); continue; }
        if (line.sides.empty()) continue;
        e.note = line.note;
        e.solution = line.solution;
        e.result = line.sides[0].solved;
        for (const Tensor& side : line.sides) if (e.found.empty()) e.found = side.found;
        if (line.later) { forms[i] = 'd'; if (s.point.empty()) functions.erase(s.defines); continue; }
        if (line.sides.size() > 1) { s.lhs = line.sides[0].cells[0]; s.rhs = line.sides[1].cells[0]; continue; }
        const Tensor& t = tensors[i] = line.sides[0];
        if (!t.found.empty() && s.defines.empty() && s.relation.empty()) {      // only the rows, and what they need to be drawn
            const auto ready = [&](const NodePtr& n) { std::set<std::string> names; collectVariables(n, names, &functions); return std::all_of(names.begin(), names.end(), [&](const std::string& v) { return definedBy.count(v) && statements[definedBy.at(v)].params.empty(); }); };
            if (t.function) {                          // f(x) is also drawn, when its letters have a value
                std::set<std::string> names;
                for (const NodePtr& c : t.cells) collectVariables(c, names, &functions);
                // f(t) is drawn with t at the horizontal axis, and x(t), y(t) as a curve
                const bool time = names.count("t") && !names.count("x") && !definedBy.count("t");
                if (time) names.erase("t");
                for (const std::string& n : COORDINATES) names.erase(n);
                NodePtr rest = makeNode(Node::Type::Number, "", {});
                for (const std::string& n : names) rest = makeNode(Node::Type::Binary, "", {rest, makeNode(Node::Type::Variable, n, {})}, '+');
                if (ready(rest) && t.cells.size() == 1) { s.lhs = time ? renamed(t.cells[0], {{"t", makeNode(Node::Type::Variable, "x", {})}}) : t.cells[0]; continue; }
                if (ready(rest) && time && t.cells.size() == (is3D ? 3u : 2u)) { s.point = t.cells; s.lhs = t.cells[0]; continue; }
            }
            forms[i] = 'r';
            s.lhs = makeNode(Node::Type::Number, "", {});
            for (const Row& r : t.found) if (r.value && ready(r.value)) s.point.push_back(r.value);
            std::vector<std::vector<NodePtr>> places;
            for (const auto& p : t.places) if (std::all_of(p.begin(), p.end(), ready)) { places.push_back(p); s.point.insert(s.point.end(), p.begin(), p.end()); }
            tensors[i].places = places;
            continue;
        }
        if (t.scalar() && t.restrictions.empty()) {
            s.lhs = t.cells[0];
            if (!s.params.empty()) functions[s.defines] = {s.params, s.lhs};
            continue;
        }
        if (!s.defines.empty() && s.point.empty()) { forget(); points.insert(s.defines); }
        s.point = t.cells;
        s.lhs = t.cells[0];
        Statement plain = s;
        if (!t.restrictions.empty()) {
            forms[i] = 'o';
            if (!s.defines.empty()) e.error = "The result of lagrange has several points, so it cannot have a name";
        } else if (t.arrow) forms[i] = 'a';
        else if (!t.vector || t.list || t.cells.size() > 3) forms[i] = 'm';
        else if (!t.basis.empty() || fields[i] || isField(plain)) { forms[i] = 'f'; s.params.clear(); }
        e.name = s.defines;
    }
    if (!pending) return;
    for (bool more = true; more;) {
        more = false;
        for (size_t i = 0; i < count; i++) {
            if (!works(i) || expressions[i].job) continue;
            std::set<std::string> names;
            for (const NodePtr* side : sidesOf(statements[i])) { collectFunctions(*side, names); collectVariables(*side, names); }
            if (std::none_of(names.begin(), names.end(), [&](const std::string& n) { return open.count(n.substr(0, n.find('_'))) || open.count(n); })) continue;
            expressions[i].job = pending;
            more = true;
            if (!statements[i].defines.empty()) { open.insert(statements[i].defines); if (!statements[i].params.empty()) functions.erase(statements[i].defines); }
        }
    }
}

// 2, 3/4, 2 sqrt(3), 1/sqrt(2)... or 6 digits, and then exact is false
static std::string shortText(double x, bool& exact) {
    const auto fraction = [](double v, int most, double& p, double& q) {
        for (q = 1; q <= most; q++) { p = std::round(v * q); if (std::fabs(v * q - p) < 1e-10 * std::max(1.0, std::fabs(p))) return true; }
        return false;
    };
    const auto write = [](double p, double q, const std::string& factor) {
        char text[80];
        const std::string top = factor.empty() ? "" : std::fabs(p) == 1 ? factor : "";
        std::snprintf(text, sizeof text, "%.0f", std::fabs(p));
        const std::string above = top.empty() ? text + factor : top;
        std::snprintf(text, sizeof text, "%.0f", q);
        return (p < 0 ? "-" : "") + (q == 1 ? above : "\\frac{" + above + "}{" + text + "}");
    };
    double p, q;
    if (!std::isfinite(x)) { exact = false; return numberText(Value(x)); }
    if (std::fabs(x) < 1e6 && fraction(x, 200, p, q)) return write(p, q, "");
    if (std::fabs(x) < 1e3 && fraction(x * x, 1000, p, q) && p < 20000) {      // sqrt(p/q) = sqrt(p q)/q
        double in = p * q, out = 1;
        for (double k = 2; k * k <= in; k++) while (std::fmod(in, k * k) == 0) { in /= k * k; out *= k; }
        const double common = (double)std::gcd((long long)out, (long long)q);
        return write((x < 0 ? -1 : 1) * out / common, q / common, "\\sqrt{" + write(in, 1, "") + "}");
    }
    if (std::fabs(x) < 1e3 && fraction(x / 3.14159265358979323846, 24, p, q)) return write(p, q, "\\pi");
    if (std::fabs(x) < 100) for (int half = 1; half <= 40; half++) for (const double a : {half / 2.0, -half / 2.0}) {     // 1 + sqrt(2)
        if (!fraction((x - a) * (x - a), 16, p, q) || p > 400) continue;
        bool same = true;
        const std::string root = shortText(std::fabs(x - a), same);
        return shortText(a, same) + (x < a ? "-" : "+") + root;
    }
    exact = false;
    return numberText(Value(x));
}

void Graph::interpretExtremes(Expression& e, const std::vector<NodePtr>& cells, const std::string& signs, const std::set<std::string>& own) {
    if (own.count("z") && !is3D) { e.error = "Switch to 3D to see this expression"; return; }
    const std::vector<std::string> names(own.begin(), own.end());      // in alphabetical order: x, y, z
    if (names.empty()) { e.error = "The function must use x, y or z"; return; }
    const auto result = calculate("extremes " + signs, cells, [cells, names, signs](Result& r, const Values& c, const Functions& f) {
        std::vector<Restriction> g;
        for (size_t i = 1; i < cells.size(); i++) g.push_back({cells[i], signs[i - 1] != '=', signs[i - 1] == '<'});
        r.extremes = findExtremes(cells[0], g, names, c, f);
    });
    e.kind = Kind::Extremes;
    e.extremes.clear();
    bool families = false, singular = false;
    for (const Extreme& x : result->extremes.points) {
        Expression::Found found{x.type, x.singular, "", "", glm::dvec3(0), x.value, x.local};
        bool exact = true;
        std::string place;
        for (size_t i = 0; i < names.size(); i++) {
            place += (i ? "," : "") + shortText(x.place[i], exact);
            found.place[names[i][0] - 'x'] = x.place[i];
        }
        // With one coordinate less than the graph, the other one is the value of the function
        const size_t size = is3D ? 3 : 2;
        if (names.size() + 1 == size) for (size_t i = 0; i < size; i++) if (!own.count(std::string(1, (char)('x' + i)))) found.place[(int)i] = x.value;
        bool plain = true;
        const std::string value = shortText(x.value, plain);
        found.text = value + "\\operatorname{at}" + (names.size() == 1 ? names[0] + "=" + place : "\\left(" + place + "\\right)");
        int equations = 0;
        for (const auto& [i, l] : x.multipliers) {
            bool same = true;
            if (!std::isfinite(l)) continue;
            equations++;
            found.multipliers += (found.multipliers.empty() ? "" : ",") + std::string("\\lambda") + (cells.size() > 2 ? "_{" + std::to_string(i + 1) + "}" : "") + "=" + shortText(l, same);
        }
        families = families || x.equal; singular = singular || x.singular;
        e.extremes.push_back(found);
    }
    if (e.extremes.empty()) e.note = "No maximums or minimums were found";
    if (result->extremes.more) e.note = "There are many. These are the nearest to the origin";
    else if (families) e.note = "There is a whole curve or surface with the same value, and this shows one of its points";
    else if (singular) e.note = "Without a multiplier: the gradient of the restriction is zero there, or they are parallel";
}

void Graph::interpretTensor(Expression& e, const Statement& s, const Tensor& t, char form, const std::set<std::string>& own) {
    std::vector<NodePtr> cells = s.point;
    const auto values = [&] {
        const auto r = calculate("values", cells, [cells](Result& r, const Values& c, const Functions& f) { for (const NodePtr& n : cells) r.values.push_back(compute(n, c, f)); });
        return r->values;
    };
    if (form == 'a') {
        const std::vector<Value> v = values();
        const size_t n = v.size() / 2;
        if (n == 3 && !is3D) { e.error = "Switch to 3D to see this expression"; return; }
        glm::dvec3 a(0), b(0);
        for (size_t i = 0; i < n; i++) { a[(int)i] = v[i].re; b[(int)i] = v[i + n].re; }
        e.kind = Kind::Field;
        e.arrows = {{a, b}};
        return;
    }
    if (form == 'r') {
        e.kind = Kind::Answers;
        Budget budget(QUICK);
        for (const auto& p : t.places) {
            glm::dvec3 at(0);
            bool real = true;
            for (int i = 0; i < 3; i++) try { const Value v = compute(p[i], constants, functions); real = real && std::fabs(v.im) < 1e-9 * (1 + std::fabs(v.re)) && std::isfinite(v.re); at[i] = v.re; } catch (const ExpressionError&) { real = false; } catch (const TooHeavy&) { real = false; }
            if (real) e.places.push_back(at);
        }
        return;
    }
    if (form == 'o') { interpretExtremes(e, cells, t.restrictions, own); return; }
    if (form == 'm') {
        e.rows = t.rows;
        e.kind = Kind::Matrix;
        e.name = s.defines;
        if (!own.empty() || !s.params.empty()) {              // it changes from point to point
            if (e.solution.empty()) {
                std::vector<std::string> texts;
                for (const NodePtr& c : t.cells) texts.push_back(latexOf(c, functions));
                if (std::none_of(texts.begin(), texts.end(), [](const std::string& x) { return x.empty(); })) e.solution = matrixText(texts, t.rows);
            }
            e.kind = Kind::Definition;
            return;
        }
        e.cells = values();
        std::vector<std::string> texts;
        for (const Value& v : e.cells) texts.push_back(numberText(v));
        e.numbers = e.cells.size() <= 400 ? matrixText(texts, t.rows) : "";
        return;
    }
    // A field
    const size_t size = is3D ? 3 : 2;
    if (cells.size() > size) { if (is3D || !e.result) e.error = "Switch to 3D to see this field"; else e.kind = Kind::Definition; return; }
    if (own.count("z") && !is3D) { e.error = "Switch to 3D to see this field"; return; }
    while (cells.size() < size) cells.push_back(makeNode(Node::Type::Number, "", {}));
    std::vector<std::string> names = {"x", "y", "z"};
    names.resize(size);
    char id[40];
    std::snprintf(id, sizeof id, "field %d ", options.complexAs);
    const auto result = calculate(id, cells, [cells, names, as = options.complexAs](Result& r, const Values& c, const Functions& f) {
        for (const NodePtr& p : cells) r.functions.push_back(LongFunction::build(p, c, f, names, as));
    });
    Shape shape;
    shape.parts = cells;
    shape.functions = result->functions;
    for (const std::string& n : names) { Shape::Parameter p; p.name = n; shape.parameters.push_back(p); }
    shape.content = id;
    for (const NodePtr& p : cells) shape.content += contentOf(p, constants, functions) + "|";
    for (const auto& f : shape.functions) if (f->complex()) e.note = PROJECTION_NOTES[options.complexAs];
    e.shape = std::make_shared<Shape>(shape);
    e.kind = Kind::Field;
}
