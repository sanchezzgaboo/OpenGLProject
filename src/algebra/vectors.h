#ifndef VECTORS_H
#define VECTORS_H

#include "algebra/answers.h"
#include "algebra/question.h"

// Vectors, matrices and calculus with several variables. Everything becomes expressions with numbers, one for each
// component, so the rest of the program (graphics card, tapes, formulas of integrals) does not know about vectors.
// An integral over a curve, a surface or a region becomes integrals with limits. When a theorem gives another way to
// calculate it, both are kept in a node Theorem, and withFormulas chooses after comparing them.

struct Tensor {
    int rows = 1, cols = 1;
    std::vector<NodePtr> cells;                  // row by row
    bool vector = false;                         // a column that is a vector
    bool list = false;                           // of numbers that are not a place, such as the eigenvalues
    bool arrow = false;                          // from the first half of the cells to the other
    std::string restrictions;                    // of lagrange: the cells are the function and one g for each letter: = or L (g <= 0) or <
    bool solved = false;                         // it is the result of an operation, so it is useful to show it
    std::vector<std::string> basis;              // coordinates of a field that is not written with x, y and z
    std::vector<Row> found;                      // the answers of solve and of similar operations, for the list
    std::vector<std::vector<NodePtr>> places;    // to draw them
    bool function = false;                       // the cell is also a normal expression, to draw it
    bool scalar() const { return cells.size() == 1 && !vector; }
};

struct Definition {
    std::vector<std::string> params;
    NodePtr node;
    std::map<std::string, std::pair<std::string, std::string>> domain;   // see Expression
};

class Vectors {
public:
    Vectors(std::map<std::string, Definition> definitions, Functions functions, bool is3D, const MathOptions& options);
    // It has vectors, or it uses a line that has them
    bool needed(const NodePtr& node);
    Tensor lower(const NodePtr& node, const std::vector<std::string>& params = {});
    Tensor value(const std::string& name);       // of a line that defines something
    bool later(const std::string& name) { return stateOf(name).is == State::Inline; }     // f(A) = det(A), which needs its values
    bool isTensor(const std::string& name);      // the line that defines it is a vector or a matrix
    bool isRegion(const std::string& name) const;
    Tensor cartesian(const Tensor& t, const std::vector<std::string>& names) const;   // names: its coordinates, in order
    std::string note;                            // about the last one

private:
    using Names = std::map<std::string, Tensor>;
    struct State { enum { Unknown, Working, Scalar, Many, Inline, Failed } is = Unknown; Tensor value; std::string error; };
    struct Shape_ { std::vector<NodePtr> parts; std::vector<std::string> names; std::vector<NodePtr> low, high; std::vector<NodePtr> conditions; };
    struct Box { std::vector<std::string> names; std::vector<NodePtr> low, high, place; double turn = 1; };   // from the outer variable to the inner one
    struct Frame { std::vector<std::string> names; std::vector<NodePtr> sizes; double hand = 1; bool curved = false; };

    std::map<std::string, Definition> definitions_;
    std::map<std::string, State> states_;
    Functions functions_;
    bool is3D_;
    MathOptions options_;
    Values known_;
    bool knownReady_ = false;
    std::vector<std::string>* fields_ = nullptr; // coordinates of the functions without values, when they are allowed
    std::vector<std::string> calling_;
    Assumptions assumed_;

    State& stateOf(const std::string& name);
    const Values& known();
    Tensor go(const NodePtr& n, const Names& names);
    NodePtr number(const NodePtr& n, const Names& names, const char* error);
    Tensor binary(const Node& n, const Tensor& a, const Tensor& b);
    Tensor operation(const Node& n, const Names& names);
    Tensor differential(const Node& n, const Names& names, std::vector<std::string>& coordinates);
    Tensor extremes(const Node& n, const Names& names);
    Tensor answers(const Node& n, const Names& names);
    Tensor tensorOf(const Answer& r);
    Tensor call(const std::string& name, const std::vector<Tensor>& values);
    Tensor each(const Tensor& t, const std::function<NodePtr(const NodePtr&)>& change) const;
    Tensor numeric(const std::string& operation, const Tensor& a, double extra = 0) const;
    Tensor product(const Tensor& a, const Tensor& b) const;
    Tensor inverse(const Tensor& a) const;
    NodePtr determinant(const Tensor& a) const;
    Frame frame(const std::vector<std::string>& names) const;
    std::vector<std::string> coordinatesOf(const Tensor& t, const std::vector<std::string>& fields) const;

    NodePtr integral(const Node& n, const Names& names);
    Shape_ shapeOf(const NodePtr& region, const Names& names);
    double at(const NodePtr& n, Values values = {});
    int sign(const NodePtr& n);
    NodePtr simple(const NodePtr& n) const;
    NodePtr slope(const NodePtr& n, const std::string& name) const;
    bool zero(const NodePtr& n) const;
    bool boxOf(std::vector<NodePtr> conditions, int dimensions, Box& out);
    bool bounds(std::vector<NodePtr> conditions, std::vector<std::string> order, const std::set<std::string>& positive, bool numbers, Box& out);
    NodePtr over(const Box& box, const NodePtr& f) const;
    NodePtr edge(const Box& box, const std::vector<NodePtr>& field) const;    // of a region of two or three dimensions
    NodePtr alongCurve(const Shape_& c, const std::vector<NodePtr>& field) const;
    NodePtr throughSurface(const Shape_& s, const std::vector<NodePtr>& field) const;
    NodePtr inside(const Shape_& s, const NodePtr& f) const;                  // of a closed curve or surface
    NodePtr potential(const std::vector<NodePtr>& field) const;               // f with grad(f) = field, or null
    std::vector<NodePtr> vectorPotential(const std::vector<NodePtr>& field) const;
    bool closed(const Shape_& s);
};

// For the explanations
inline Question::Grid gridOf(const Tensor& t) { return {t.rows, t.cols, t.vector, t.cells}; }

// The parameter that only needs half a turn, as the angle from the axis in a sphere: with whole turns in both, every point is
// there twice. -1 when there is none. parts: of a surface with two parameters
int halfTurn(const std::vector<NodePtr>& parts, const std::vector<std::string>& names, double turn, const Values& constants, const Functions& functions);
// Without its conditions: x^2 {x > 0} is x^2
NodePtr withoutConditions(const NodePtr& node);
// The limits that the conditions give to a name, or null
void readLimits(const NodePtr& n, const std::string& name, NodePtr& low, NodePtr& high);
bool isRegionNode(const NodePtr& node);          // {x^2 + y^2 < 4}
// F < 0 inside of a region
NodePtr regionFunction(const NodePtr& condition);

#endif // VECTORS_H
