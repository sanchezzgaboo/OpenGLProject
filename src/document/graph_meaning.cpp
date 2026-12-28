// What a line draws, after its names are known: a curve, a region, a surface, a solid... and its code for the graphics card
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

// Surface with two of its cylindrical coordinates as parameters. place: the one that value gives
static Shape cylindrical(const std::string& radius, const std::string& angle, const std::string& height, const NodePtr& value, int place) {
    Shape s;
    s.system = Shape::System::Cylindrical;
    const std::string names[] = {radius, angle, height};
    for (int k = 0; k < 3; k++) {
        s.parts.push_back(k == place ? value : variable(names[k]));
        if (k != place) { Shape::Parameter p; p.name = names[k]; s.parameters.push_back(p); }
    }
    return s;
}

// Points, and curves and surfaces with parameters or in polar, cylindrical or spherical coordinates.
// own: the coordinates and parameters that it uses
void Graph::interpretShape(Expression& e, const Statement& s, const std::set<std::string>& own) {
    if (!s.point.empty()) {
        Shape shape;
        shape.parts = s.point;
        if (shape.parts.size() == 3 && !is3D) { e.error = "Switch to 3D to see this expression"; return; }
        e.flat = shape.parts.size() == 2;
        if (e.flat && is3D) shape.parts.push_back(std::make_shared<Node>());       // z = 0
        // In the order of the function, or in the alphabet
        const std::vector<std::string> names = s.params.empty() ? std::vector<std::string>(own.begin(), own.end()) : s.params;
        for (const std::string& n : names) { Shape::Parameter p; p.name = n; shape.parameters.push_back(p); }
        makeShape(e, shape);
        return;
    }
    NodePtr a = s.lhs, b = s.rhs;
    std::string name;                              // r in r = f(theta)
    if (s.relation == "=") {
        const auto uses = [&](const NodePtr& n, const std::string& v) { std::set<std::string> names; collectVariables(n, names, &functions); return names.count(v) != 0; };
        const auto isolated = [&](const NodePtr& one, const NodePtr& other) {
            return one->type == Node::Type::Variable && (own.count(one->name) || (is3D && one->name == "z")) && !uses(replaceInConditions(other, one->name), one->name);
        };
        if (!isolated(a, b) && isolated(b, a)) std::swap(a, b);
        if (isolated(a, b)) { name = a->name; b = replaceInConditions(b, name); }
        // Without its conditions, because rho = 4 {z > 0} is half a sphere
        const NodePtr value = withoutConditions(b);
        if (uses(value, "x") || uses(value, "y")) name.clear();
        const bool z = uses(value, "z");
        // The conditions with x, y and z are written with the coordinates of the shape
        const auto draw = [&](Shape shape) {
            std::map<std::string, NodePtr> places, parts;
            const auto isB = [&](size_t i) { return i < shape.parts.size() && shape.parts[i] == b; };
            const char* const letters[] = {"A", "B", "C"};
            for (size_t i = 0; i < shape.parts.size(); i++) parts[letters[i]] = isB(i) ? value : shape.parts[i];
            const bool round = shape.system != Shape::System::Cylindrical;
            const char* const across = !round ? "A" : shape.system == Shape::System::Spherical ? "A sin(C)" : "A sin(B)";
            const std::string around = !round || shape.system == Shape::System::Spherical ? "(B)" : "(C)";
            const auto write = [&](const std::string& text) { return renamed(parseStatement(text, {}, options).lhs, parts); };
            places["x"] = write(across + (" cos" + around)); places["y"] = write(across + (" sin" + around));
            if (round) places["z"] = write(shape.system == Shape::System::Spherical ? "A cos(C)" : "A cos(B)");
            for (size_t i = 0; i < shape.parts.size(); i++) if (isB(i)) { shape.parts[i] = renamed(b, places); break; }
            makeShape(e, shape);
        };
        const auto has = [&](const char* n) { return own.count(n) && uses(b, n); };
        const bool theta = has("theta"), phi = has("phi"), radius = RADII.count(name) != 0;
        const std::string angle = theta || !phi ? "theta" : "phi";
        if (!is3D && !name.empty() && !z) {
            Shape shape;
            shape.system = Shape::System::Cylindrical;
            Shape::Parameter p;
            p.name = radius ? angle : has("rho") ? "rho" : "r";
            if (radius || has(p.name.c_str())) {
                shape.parameters = {p};
                if (radius) shape.parts = {b, variable(p.name)}; else shape.parts = {variable(p.name), b};
                draw(shape);
                return;
            }
        }
        if (is3D && !name.empty()) {
            // A surface has the two coordinates that are not name, and nothing else
            const auto spherical = [&](Shape::System system, const std::string& radial, int place) {
                Shape shape;
                shape.system = system;
                const std::string names[] = {radial, "theta", "phi"};
                for (int k = 0; k < 3; k++) {
                    shape.parts.push_back(k == place ? b : variable(names[k]));
                    if (k != place) { Shape::Parameter p; p.name = names[k]; shape.parameters.push_back(p); }
                }
                return shape;
            };
            std::optional<Shape> shape;
            if (radius) {
                const std::string other = name == "r" ? "rho" : "r";
                if (has(other.c_str())) {}
                else if (theta && phi) { if (!z) shape = spherical(name == "r" ? Shape::System::Physics : Shape::System::Spherical, name, 0); }
                else if (name == "r" || z) shape = cylindrical(name, angle, "z", b, 0);
                else shape = spherical(Shape::System::Spherical, name, 0);
            } else if (name == "z") {
                if (!z) shape = cylindrical(has("rho") ? "rho" : "r", angle, "z", b, 2);
            } else {
                const bool r = has("r"), rho = has("rho"), other = name == "theta" ? phi : theta;
                if (!r && !z && (rho || other)) shape = spherical(Shape::System::Spherical, "rho", name == "theta" ? 1 : 2);
                else if (!other && !(r && rho)) shape = cylindrical(rho ? "rho" : "r", name, "z", b, 1);
            }
            if (shape) { draw(*shape); return; }
        }
    }
    // Any other equation: each coordinate is written with x, y and z
    static const std::map<std::string, const char*> flat = {{"r", "sqrt(x^2+y^2)"}, {"rho", "sqrt(x^2+y^2)"}, {"theta", "mod(arg(x+j y),"}, {"phi", "mod(arg(x+j y),"}},
                                                   space = {{"r", "sqrt(x^2+y^2)"}, {"rho", "sqrt(x^2+y^2+z^2)"}, {"theta", "mod(arg(x+j y),"}, {"phi", "arccos(z/sqrt(x^2+y^2+z^2))"}};
    std::map<std::string, NodePtr> names;
    for (const std::string& n : own) {
        std::string text = (is3D ? space : flat).at(n);
        if (text.back() == ',') text += options.degrees ? "360)" : "2pi)";
        names[n] = parseStatement(text, {}, options).lhs;
    }
    Statement plain = s;
    // The functions that this line uses have their coordinates as values, so only the names of the line change
    plain.lhs = renamed(s.lhs, names); plain.rhs = renamed(s.rhs, names);
    interpret(e, plain);
}

// Its limits and its functions
void Graph::makeShape(Expression& e, Shape shape) {
    const size_t count = shape.parameters.size();
    e.kind = count == 0 ? Kind::Point : count == 1 ? Kind::Curve : Kind::Patch;
    std::vector<std::string> names;
    for (const Shape::Parameter& p : shape.parameters) names.push_back(p.name);
    const bool direct = shape.system == Shape::System::Cartesian;
    char id[80];
    std::snprintf(id, sizeof id, "shape %d %d %d ", options.complexAs, options.degrees, (int)shape.system);
    std::string kind = id;
    for (const std::string& n : names) kind += n + " ";
    const double turn = options.degrees ? 360 : 6.283185307179586476925;
    const auto result = calculate(kind, shape.parts, [=, parts = shape.parts, options = options](Result& r, const Values& c, const Functions& f) {
        for (const NodePtr& p : parts) r.functions.push_back(LongFunction::build(p, c, f, names, options.complexAs));
        // (cos(t), sin(t)) is drawn once, and also r = cos(theta/3)
        for (const std::string& n : names) {
            NodePtr all = parts[0];
            if (direct) for (size_t i = 1; i < parts.size(); i++) all = plus(all, parts[i]);
            else if (count == 1) all = plus(all, callBuiltin("cos", options.degrees ? times(variable(n), 3.14159265358979323846 / 180) : variable(n)));
            double period = direct || count == 1 ? findPeriod(all, n, c, f) : 0;
            // A helix does not repeat, but one turn is a good start
            if (direct && count == 1 && period <= 0) for (const NodePtr& p : parts) period = std::max(period, findPeriod(p, n, c, f));
            r.periods.push_back(period);
        }
    });
    shape.functions = result->functions;
    shape.degrees = options.degrees;
    shape.content = kind;
    for (const NodePtr& p : shape.parts) shape.content += contentOf(p, constants, functions) + "|";
    for (const auto& f : shape.functions) if (f->complex()) e.note = PROJECTION_NOTES[options.complexAs];
    if (shape.system == Shape::System::Physics) e.note = "Here theta is the angle from the z axis";

    const auto limit = [&](const NodePtr& n) {
        Budget budget(QUICK);
        std::set<std::string> letters;
        collectVariables(n, letters, &functions);
        for (const std::string& l : letters) if (!constants.count(l)) throw ExpressionError("No value for " + l + " in the limits");
        const Value v = compute(n, constants, functions);
        if (v.im != 0 || std::isnan(v.re)) throw ExpressionError("The limits must be real numbers");
        return v.re;
    };
    std::vector<NodePtr> free;
    if (direct && count == 2) for (const NodePtr& p : shape.parts) free.push_back(withoutConditions(p));
    const int half = free.empty() ? -1 : halfTurn(free, names, turn, constants, functions);
    for (size_t i = 0; i < count; i++) {
        Shape::Parameter& p = shape.parameters[i];
        using Edge = Shape::Parameter;
        // The angle from the z axis is phi, or theta in the other convention
        const bool down = (shape.system == Shape::System::Spherical && p.name == "phi") || (shape.system == Shape::System::Physics && p.name == "theta");
        if (direct) {
            const double period = result->periods[i];
            p.high = ANGLES.count(p.name) ? (p.name == "phi" && count == 2 ? turn / 2 : turn) : 1;
            if (period > 0 && period <= 200 * turn && !ANGLES.count(p.name)) p.high = period;
            if (ANGLES.count(p.name)) p.line = turn / 24;
            else if (std::fabs(p.high / turn - std::round(p.high / turn)) < 1e-9) p.line = p.high / 24;
        } else if (ANGLES.count(p.name)) {
            p.high = down ? turn / 2 : turn;
            if (count == 1) { const double period = result->periods[i]; p.high = period > 0 && period <= 50 * turn ? period : 6 * turn; }
            p.line = turn / 24;
        } else {
            p.highEdge = Edge::Reach;
            if (p.name == "z") p.lowEdge = Edge::MinusReach;
        }
        NodePtr low, high;
        for (const NodePtr& part : shape.parts) readLimits(part, p.name, low, high);
        if (half == (int)i && !low && !high) { p.high = turn / 2; if (p.line > 0) p.line = turn / 24; }
        e.shape = std::make_shared<Shape>(shape);                  // so the limits can be corrected, also when they are half written
        try {
            const auto written = e.domain.find(p.name);
            const auto read = [&](const std::string& text, NodePtr& n) {
                std::string only;
                for (const char c : text) if (c != ' ' && c != '\\') only += c;
                if (only == "infty" || only == "+infty" || only == "-infty") {
                    auto edge = std::make_shared<Node>();
                    edge->value = only[0] == '-' ? -INFINITY : INFINITY;
                    n = edge;
                }
                else if (text.find_first_not_of(' ') != std::string::npos) n = parseStatement(text, {}, options).lhs;
            };
            if (written != e.domain.end()) { read(written->second.first, low); read(written->second.second, high); }
            // Infinity is the edge of the graph
            if (low) { p.low = limit(low); p.lowEdge = p.low == -INFINITY ? Edge::MinusReach : Edge::Number; }
            if (high) { p.high = limit(high); p.highEdge = p.high == INFINITY ? Edge::Reach : Edge::Number; }
        } catch (const TooHeavy&) { throw ExpressionError("The limits take too long to calculate"); }
        if (p.lowEdge == Edge::Number && p.highEdge == Edge::Number && !(p.low < p.high)) throw ExpressionError("The first limit must be smaller than the last one");
        char text[80];
        std::snprintf(text, sizeof text, "%d %.17g %d %.17g ", p.lowEdge, p.low, p.highEdge, p.high);
        shape.content += text;
    }
    e.shape = std::make_shared<Shape>(shape);
    if (count > 0) return;
    e.place = shape.run(nullptr, 1)[0];
    if (!e.result) return;
    std::vector<std::string> texts;                                // the result of an operation
    bool complex = false;
    for (const NodePtr& p : shape.parts) {
        Budget budget(QUICK);
        try { const Value v = compute(p, constants, functions); complex = complex || (v.complex && v.im != 0); texts.push_back(numberText(v)); } catch (const TooHeavy&) { return; }
    }
    if (e.flat && texts.size() == 3) texts.pop_back();             // written with two values
    e.numbers = matrixText(texts, (int)texts.size());
    if (complex) { e.kind = Kind::Matrix; e.shape = nullptr; e.note.clear(); }      // it has no place
}

void Graph::interpret(Expression& e, const Statement& s) {
    std::set<std::string> v;
    collectVariables(s.lhs, v);
    if (s.rhs) collectVariables(s.rhs, v);
    const bool x = v.count("x"), y = v.count("y"), z = v.count("z");
    const char* only3D = "Switch to 3D to see this expression";

    if (!s.params.empty()) {                       // f(x) = ... or f(x, y) = ...
        const size_t count = s.params.size();
        // c(n) is a function to use in other lines. The others are drawn, with any letter in the place of x
        if (counter(s.params[0]) || (count == 2 && counter(s.params[1]))) { e.kind = Kind::Definition; return; }
        if (is3D && RADII.count(s.params[0]) && (count == 1 || (count == 2 && ANGLES.count(s.params[1])))) {
            makeShape(e, cylindrical(s.params[0], count == 2 ? s.params[1] : "theta", "", callOf(s.defines, s.params), 2));
            return;
        }
        if (is3D && s.params[0] != "x" && (count == 1 || ANGLES.count(s.params[0]) || ANGLES.count(s.params[1]))) { e.kind = Kind::Definition; return; }
        if (count == 1 && !is3D) { e.kind = Kind::CurveY; e.function = callOf(s.defines, {"x"}); }
        else if (count == 1) { e.kind = Kind::Surface; e.function = callOf(s.defines, {"x"}); }
        else if (count == 2 && is3D) { e.kind = Kind::Surface; e.function = callOf(s.defines, {"x", "y"}); }
        else e.kind = Kind::Definition;
        return;
    }
    if (!s.defines.empty()) {
        if (s.lhs->type == Node::Type::Loop && s.lhs->op == 'L') { e.error = "Write stem without a name"; return; }
        e.kind = isLiteral(s.lhs) && !s.solved ? Kind::Slider : Kind::Constant;
        e.value = constants[s.defines];
        return;
    }
    if (s.relation.empty() && s.lhs->type == Node::Type::Loop && s.lhs->op == 'L') { calculateStems(e, s.lhs); return; }
    if (s.relation.empty()) {                      // only an expression
        if (!x && !y && !z) {
            e.kind = Kind::Constant;
            e.value = calculate("value", {s.lhs}, [node = s.lhs](Result& r, const Values& c, const Functions& f) { r.value = compute(node, c, f); })->value;
            if (e.value.complex && e.value.im == 0) e.value = e.value.re;
            return;
        }
        if (e.result && (z || (y && !is3D))) { e.kind = Kind::Definition; return; }      // its solution is what matters
        if (z) { e.error = is3D ? "Write an equation, such as z = x + y" : only3D; return; }
        if (y && !is3D) { e.error = "Write an equation, or switch to 3D"; return; }
        e.kind = is3D ? Kind::Surface : Kind::CurveY;
        e.function = s.lhs;
        return;
    }

    NodePtr a = s.lhs, b = s.rhs;
    if (s.relation == "=" && !is3D) {               // y = x^2 {1 < y < 5}
        if (isVariable(a, "y")) b = replaceInConditions(b, "y");
        else if (isVariable(a, "x")) b = replaceInConditions(b, "x");
    } else if (s.relation == "=" && isVariable(a, "z")) b = replaceInConditions(b, "z");
    if (s.relation[0] == '<') e.inequality = -1;
    if (s.relation[0] == '>') e.inequality = 1;
    e.strict = s.relation == "<" || s.relation == ">";
    const bool body = is3D && e.inequality && materials && mat.study == FemProblem::Gas;       // a solid in the wind
    if (is3D && e.inequality && !body && materials) { e.error = "Inequalities are only drawn in 2D"; return; }
    if (!x && !y && !z) { e.error = "This equation has no x, y or z"; return; }
    if (is3D && e.inequality && !body) { interpretSolid(e, a, b); return; }

    auto uses = [](const NodePtr& n, const char* name) {
        std::set<std::string> vars; collectVariables(n, vars); return vars.count(name) != 0;
    };
    // name = f(others), also when it is written as f(others) = name
    auto isolated = [&](const char* name) {
        if (isVariable(b, name) && !uses(a, name)) { std::swap(a, b); e.inequality = -e.inequality; }
        return isVariable(a, name) && !uses(b, name);
    };
    if (body) { e.kind = Kind::Implicit3D; e.function = minus(a, b); }
    else if (is3D) {
        const auto flat = [&](const NodePtr& n) { return uses(n, "x") || uses(n, "y"); };
        if (isolated("z")) { e.kind = Kind::Surface; e.function = b; }
        // Two heights that are equal. y = x^2 and x^2 + y^2 = 9 are still surfaces
        else if (s.relation == "=" && !z && !e.wall && flat(a) && flat(b) && !isolated("x") && !isolated("y")) { e.kind = Kind::Crossing; e.sides = {a, b}; e.function = minus(a, b); }
        else { e.kind = Kind::Implicit3D; e.function = minus(a, b); }
    } else if (z) {
        e.error = only3D;
    } else if (isolated("y")) { e.kind = Kind::CurveY; e.function = b; }
    else if (isolated("x")) { e.kind = Kind::CurveX; e.function = b; }
    else { e.kind = Kind::Implicit; e.function = minus(a, b); }
}

// x^2 + y^2 + z^2 < 4 {z > 0}: where F, the largest of all the differences, is negative
void Graph::interpretSolid(Expression& e, const NodePtr& a, const NodePtr& b) {
    const auto minus = [](const NodePtr& p, const NodePtr& q) { return makeNode(Node::Type::Binary, "", {p, q}, '-'); };
    const NodePtr p = withoutConditions(a), q = withoutConditions(b);
    NodePtr F = e.inequality < 0 ? minus(p, q) : minus(q, p);
    const std::function<void(const NodePtr&)> look = [&](const NodePtr& n) {
        if (n->type == Node::Type::Choose && n->args[1]->type == Node::Type::Number && n->args[2]->type == Node::Type::Number && std::isnan(n->args[2]->value)) F = callBuiltin("max", {F, regionFunction(n->args[0])});
        for (const NodePtr& c : n->args) if (c) look(c);
    };
    look(a); look(b);
    e.kind = Kind::Implicit3D;
    e.function = F;
    e.inequality = -1;
    e.solid = true;
    if (hasCalculus(F, {})) return;
    try {
        const auto r = calculate("solid", {F}, [F](Result& r, const Values& c, const Functions& f) {
            const auto tape = Tape::build(F, c, f, {"x", "y", "z"});
            if (!tape || tape->complex()) return;
            const SolidSize s = measureSolid(*tape);
            if (!s.unsure) r.values = {s.closed ? 1.0 : 0.0, s.empty ? 1.0 : 0.0, s.volume, s.centre.x, s.centre.y, s.centre.z};
        });
        if (r->values.empty()) return;
        const auto short_ = [](double v) { char t[40]; std::snprintf(t, sizeof t, "%.4g", v); std::string s = t; if (const size_t at = s.find('e'); at != std::string::npos) s = s.substr(0, at) + "\\cdot 10^{" + std::to_string(std::atoi(s.c_str() + at + 1)) + "}"; return s; };
        if (r->values[0].re == 0) e.found.push_back({"It goes on without end, so it has no volume", "", nullptr, "The box of the view is what is drawn. With a restriction such as {0 < z < 2} it would have an end"});
        else if (r->values[1].re != 0) e.note = "No point obeys this, so there is nothing to draw";
        else {
            e.found.push_back({"Volume", short_(r->values[2].re), nullptr, "Calculated with small boxes, so its last digit can be wrong. iiint_R 1 dV gives the exact one of a region R = {...}"});
            e.found.push_back({"Centre", "\\left(" + short_(r->values[3].re) + ",\\ " + short_(r->values[4].re) + ",\\ " + short_(r->values[5].re) + "\\right)", nullptr, "Where it would be in balance, when it has the same density everywhere"});
        }
    } catch (const Loading&) {}
}

void Graph::generate(Expression& e) {
    if (e.kind == Kind::Crossing) return;                          // the processor finds it
    const Kind kind = e.kind;
    const bool implicit = kind == Kind::Implicit || kind == Kind::Implicit3D;
    // Sums that are geometric series, and formulas with many decimals, such as the ones of a filter of order 3
    if (options.formulas) {
        const NodePtr closed = withoutSeries(e.function, constants, functions);
        const std::function<bool(const NodePtr&)> decimals = [&](const NodePtr& n) { return n->type == Node::Type::Number ? std::fabs(n->value * 1e8 - std::round(n->value * 1e8)) > 1e-3 : std::any_of(n->args.begin(), n->args.end(), decimals); };
        if (closed != e.function || (!constants.empty() && decimals(closed))) e.function = withConstants(closed, "0k" + std::to_string(std::abs(e.id)) + "_", functions, constants);
    }
    char id[120];
    std::snprintf(id, sizeof id, "graph %d %d %d %d %d", (int)kind, options.complexAs, options.maxTerms, options.degrees, options.alsoI);
    const std::string name = id;
    std::snprintf(id, sizeof id, " %.17g", reach_);
    const auto result = calculate(name + id, {e.function}, [=, node = e.function, options = options, reach = reach_](Result& r, const Values& c, const Functions& f) {
        // Work for each frame that a modest graphics card can do. Curves need few points, the others all the pixels
        const double most = kind == Kind::Implicit3D ? 30 : kind == Kind::Surface || kind == Kind::Implicit ? 600 : 20000;
        try {
            const std::string projection = implicit ? "" : PROJECTIONS[options.complexAs];
            try { r.code = toGLSL(node, c, f, options, projection, reach); }
            catch (const NeedsProcessor&) { if (kind != Kind::Implicit3D) throw; r.code = toGLSL(node, c, f, options, projection, reach, true); }
            if (r.code.terms > most) {
                char text[160];
                std::snprintf(text, sizeof text, "This needs %.0f terms for each point, and the maximum here is %.0f. Use fewer terms", r.code.terms, most);
                throw TooManyTerms(text);
            }
            if (implicit) r.tape = Tape::build(node, c, f, {"x", "y", "z"});
            if (r.tape && r.tape->complex()) r.tape = nullptr;
        } catch (const TooManyTerms& reason) {
            if (kind == Kind::Implicit3D && dynamic_cast<const NeedsProcessor*>(&reason)) throw ExpressionError(reason.what());
            if (kind == Kind::Implicit3D) throw ExpressionError("An equation in 3D can have up to 30 terms. A surface such as z = f(x, y) can have more");
            r.code = {};
            const std::vector<std::string> inputs = kind == Kind::CurveY ? std::vector<std::string>{"x"} : kind == Kind::CurveX ? std::vector<std::string>{"y"} : std::vector<std::string>{"x", "y"};
            r.slow = LongFunction::build(node, c, f, inputs, implicit ? -1 : options.complexAs);
            r.code.complex = r.slow->complex() && !implicit;
        }
    });
    const ShaderCode& code = result->code;
    e.glsl = code.source;
    e.uniforms = code.uniforms;
    e.tables = code.tables;
    e.terms = result->slow ? result->slow->terms() : code.terms;
    e.tape = result->tape;
    e.slow = result->slow;
    if (e.slow) e.content = name + contentOf(e.function, constants, functions);
    usesReach_ = usesReach_ || code.usesReach;
    if (code.complex) {
        e.function = callBuiltin(PROJECTIONS[options.complexAs], e.function);
        e.note = PROJECTION_NOTES[options.complexAs];
    }
}

void Graph::prepareExact(const Expression& e) const {
    if (e.prepared || e.slow) return;
    e.prepared = true;
    if (e.kind == Kind::CurveY || e.kind == Kind::CurveX) {
        e.period = findPeriod(e.function, e.kind == Kind::CurveY ? "x" : "y", constants, functions);
        e.exact = Tape::build(e.function, constants, functions, {e.kind == Kind::CurveY ? "x" : "y"});
        if (e.exact && e.exact->complex()) e.exact = nullptr;
    }
}

// The deltas of a curve become arrows, and the curve is drawn without them
void Graph::takeImpulses(Expression& e) {
    if (!mentionsImpulses(e.function, functions)) return;
    if (e.kind != Kind::CurveY && e.kind != Kind::CurveX) throw ExpressionError("A delta is only drawn in a curve, such as y = delta(x)");
    const std::string x = e.kind == Kind::CurveY ? "x" : "y";
    const auto result = calculate("arrows " + x, {e.function}, [x, node = e.function](Result& r, const Values& c, const Functions& f) { r.arrows = arrowsOf(node, x, f, c); });
    Budget budget(QUICK);
    std::map<double, Value> all;
    bool complex = false;
    try {
        for (const DeltaArrow& a : result->arrows) {
            Values v = constants;
            std::function<void(size_t)> next = [&](size_t k) {
                if (k < a.sums.size()) {
                    const NodePtr& s = a.sums[k];
                    const double first = std::round(compute(s->args[0], v, functions).re), last = std::round(compute(s->args[1], v, functions).re);
                    if (!(last - first < 5000)) throw ExpressionError("There are too many deltas");
                    for (double i = first; i <= last; i++) { v[s->name] = i; next(k + 1); }
                    v.erase(s->name);
                    return;
                }
                const Value place = compute(a.place, v, functions), weight = compute(a.weight, v, functions);
                if (!std::isfinite(place.re) || std::fabs(place.im) > 1e-9 || !std::isfinite(weight.re) || !std::isfinite(weight.im)) return;
                Value& total = all[place.re];
                total = Value(total.re + weight.re, total.im + weight.im);
                complex = complex || std::fabs(weight.im) > 1e-12;
            };
            next(0);
        }
    } catch (const TooHeavy&) { throw ExpressionError("These deltas take too long to calculate"); }
    for (const auto& [place, w] : all) {
        const double shown = !complex ? w.re : options.complexAs == 0 ? w.re : options.complexAs == 1 ? w.im : options.complexAs == 2 ? std::hypot(w.re, w.im) : std::atan2(w.im, w.re);
        if (std::fabs(shown) > 1e-12) e.impulses.push_back({place, shown});
    }
    if (complex) e.note = PROJECTION_NOTES[options.complexAs];
    e.function = withoutImpulses(e.function, functions);
}

void Graph::calculateStems(Expression& e, const NodePtr& loop) {
    if (mentionsImpulses(loop, functions)) throw ExpressionError("With whole numbers write delta[n], which is 1 at n = 0");
    std::set<std::string> names;
    collectVariables(loop, names);
    for (const std::string& name : names)
        if (COORDINATES.count(name)) throw ExpressionError("A stem cannot depend on " + name);
    const auto result = calculate((is3D ? "stem in space " : "stem ") + std::to_string(options.complexAs) + " " + std::to_string(options.maxTerms), {loop},
                                  [loop, options = options, space = is3D](Result& r, const Values& c, const Functions& f) {
        const Value first = compute(loop->args[0], c, f), last = compute(loop->args[1], c, f);
        if (first.im != 0 || last.im != 0) throw ExpressionError("The limits must be real numbers");
        const double a = std::floor(first.re + 0.5), b = std::floor(last.re + 0.5);
        if (b - a >= options.maxTerms) throw ExpressionError("There are too many stems. You can change the maximum in Settings");
        if (space) {                                   // with two letters they stand on the plane, and complex ones turn around the axis of n
            const NodePtr inner = loop->args[2]->type == Node::Type::Loop && loop->args[2]->op == 'L' ? loop->args[2] : nullptr;
            Values v = c;
            for (double n = a; n <= b; n++) {
                v[loop->name] = n;
                if (!inner) { const Value w = compute(loop->args[2], v, f); r.arrows3.push_back({{n, 0, 0}, {n, w.re, w.im}}); if (std::fabs(w.im) > 1e-12 * std::fabs(w.re)) r.note = "Complex values: the real part goes with y, and the imaginary one with z"; continue; }
                const double low = std::floor(compute(inner->args[0], v, f).re + 0.5), high = std::floor(compute(inner->args[1], v, f).re + 0.5);
                if ((b - a + 1) * (high - low + 1) > 10000) throw ExpressionError("There are too many stems");
                for (double m = low; m <= high; m++) { v[inner->name] = m; const Value w = compute(inner->args[2], v, f); r.arrows3.push_back({{n, m, 0}, {n, m, w.complex && w.im != 0 ? std::hypot(w.re, w.im) : w.re}}); if (w.complex && w.im != 0) r.note = "Complex values: showing the magnitude"; }
            }
            if (!inner && r.note.empty()) for (auto& [from, to] : r.arrows3) to = {to.x, 0, to.y};
            return;
        }
        // The body is calculated as a function of the index
        Functions all = f;
        all["stem"] = {{loop->name}, loop->args[2]};
        for (double k = a; k <= b; k++) {
            auto index = std::make_shared<Node>();
            index->value = k;
            auto call = std::make_shared<Node>();
            call->type = Node::Type::UserCall; call->name = "stem"; call->args = {index};
            Value v = compute(call, c, all);
            if (v.complex && v.im != 0) {
                v = compute(callBuiltin(PROJECTIONS[options.complexAs], call), c, all);
                r.note = PROJECTION_NOTES[options.complexAs];
            }
            r.points.push_back({k, v.re});
            Background::progress((k - a + 1) / (b - a + 1));
        }
    });
    e.points = result->points;
    e.note = result->note;
    e.stems = result->arrows3;
    e.kind = Kind::Stem;
}
