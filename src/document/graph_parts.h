#ifndef GRAPH_PARTS_H
#define GRAPH_PARTS_H

#include "document/graph.h"

// What the files graph*.cpp share. Nobody else uses it:
//   graph.cpp             the list, the calculations in other threads, and what the names of all the lines are
//   graph_meaning.cpp     what each line draws, and its code for the graphics card
//   graph_style.cpp       colors, widths and opacity
//   graph_sliders.cpp     sliders, their limits and their movement, and points that are dragged
//   graph_file.cpp        saved files
//   graph_vectors.cpp     vectors, matrices, tables, and the answers of solve and similar ones
//   graph_units.cpp       units
//   graph_simulation.cpp, graph_materials.cpp, graph_line.cpp, graph_motor.cpp, graph_quantum.cpp     the lines of each simulation
namespace reading {

inline bool isVariable(const NodePtr& n, const char* name) {
    return n && n->type == Node::Type::Variable && n->name == name;
}

inline bool isLiteral(const NodePtr& n) {
    if (n->type == Node::Type::Negate) return n->args[0]->type == Node::Type::Number;
    return n->type == Node::Type::Number;
}

inline NodePtr minus(const NodePtr& a, const NodePtr& b) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Binary; n->op = '-'; n->args = {a, b};
    return n;
}

inline NodePtr plus(const NodePtr& a, const NodePtr& b) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Binary; n->op = '+'; n->args = {a, b};
    return n;
}

inline NodePtr times(const NodePtr& a, double b) {
    auto number = std::make_shared<Node>(), n = std::make_shared<Node>();
    number->value = b;
    n->type = Node::Type::Binary; n->op = '*'; n->args = {a, number};
    return n;
}

inline NodePtr callOf(const std::string& name, const std::vector<std::string>& variables) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::UserCall; n->name = name;
    for (const std::string& v : variables) {
        auto a = std::make_shared<Node>();
        a->type = Node::Type::Variable; a->name = v;
        n->args.push_back(a);
    }
    return n;
}

const std::set<std::string> COORDINATES = {"x", "y", "z"};
const std::set<std::string> RADII = {"r", "rho"}, ANGLES = {"theta", "phi"};
inline bool polar(const std::string& name) { return RADII.count(name) || ANGLES.count(name); }
// They count things, so a function of them is not drawn over the x axis
inline bool counter(const std::string& name) { return name.size() == 1 && std::string("nmkli").find(name) != std::string::npos; }

inline NodePtr variable(const std::string& name) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Variable; n->name = name;
    return n;
}

// The parts of a line that are calculated
inline std::vector<NodePtr*> sidesOf(Statement& s) {
    std::vector<NodePtr*> sides;
    if (s.point.empty()) { for (NodePtr* side : {&s.lhs, &s.rhs}) if (*side) sides.push_back(side); }
    else for (NodePtr& p : s.point) sides.push_back(&p);
    return sides;
}

// The letter of a text such as T or \theta_{1}, or nothing
inline std::string nameIn(const std::string& text) {
    try { const Statement s = parseStatement(text, {}); return s.lhs && s.lhs->type == Node::Type::Variable && s.relation.empty() && s.defines.empty() ? s.lhs->name : ""; } catch (const ExpressionError&) { return ""; }
}

const long QUICK = 1500000;              // steps that the window can wait for, about 0.02 s

// Of the complex values, in graph_vectors.cpp
std::string numberText(const Value& v);
std::string matrixText(const std::vector<std::string>& cells, int rows);
bool hasTensors(const NodePtr& n, const std::set<std::string>& points);
const char* const PROJECTIONS[] = {"re", "im", "abs", "arg"};
const char* const PROJECTION_NOTES[] = {"Complex values: showing the real part", "Complex values: showing the imaginary part",
                                        "Complex values: showing the magnitude", "Complex values: showing the argument"};
bool plainNumber(const std::string& text, double& v);  // in graph_style.cpp

} // namespace reading

#endif // GRAPH_PARTS_H
