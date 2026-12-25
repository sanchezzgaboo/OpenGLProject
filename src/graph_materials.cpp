// The regions of the list as pieces of a material
#include "graph.h"

#include <algorithm>
#include <cmath>

// value is false where the result is not a number: {0 < y < 2} becomes 0 - y and y - 2, which are negative inside
static bool conditionSides(const NodePtr& n, std::vector<NodePtr>& sides) {
    if (n->type != Node::Type::Compare) return false;
    const NodePtr &a = n->args[0], &b = n->args[1];
    const auto minus = [](const NodePtr& x, const NodePtr& y) { return makeNode(Node::Type::Binary, "", {x, y}, '-'); };
    switch (n->op) {
    case '&': return conditionSides(a, sides) && conditionSides(b, sides);
    case '<': case 'L': sides.push_back(minus(a, b)); return true;
    case '>': case 'G': sides.push_back(minus(b, a)); return true;
    }
    return false;
}

std::vector<NodePtr> regionSides(const Expression& e) {
    const auto variable = [](const char* name) { return makeNode(Node::Type::Variable, name, {}); };
    std::vector<NodePtr> sides;
    // The restrictions become sides, so the mesh knows exactly where their borders are
    NodePtr f = rewrite(e.function, [&](const NodePtr& n) -> NodePtr {
        if (n->type != Node::Type::Choose || n->args[2]->type != Node::Type::Number || !std::isnan(n->args[2]->value)) return nullptr;
        std::vector<NodePtr> some;
        if (!conditionSides(n->args[0], some)) return nullptr;
        sides.insert(sides.end(), some.begin(), some.end());
        return n->args[1];
    });
    int sign = -e.inequality;                                        // 1: inside where f is negative
    if (e.kind == Kind::CurveY || e.kind == Kind::CurveX) f = makeNode(Node::Type::Binary, "", {variable(e.kind == Kind::CurveY ? "y" : "x"), f}, '-');
    static const int max = callBuiltin("max", {f, f})->builtin;
    const std::function<void(const NodePtr&)> split = [&](const NodePtr& n) {
        if (sign > 0 && n->type == Node::Type::Call && n->builtin == max && n->args.size() == 2) { split(n->args[0]); split(n->args[1]); }
        else if (n->type == Node::Type::Binary && n->op == '*' && n->args[1]->type == Node::Type::Number && n->args[1]->value == 1) split(n->args[0]);
        else sides.push_back(sign > 0 ? n : makeNode(Node::Type::Negate, "", {n}));
    };
    split(f);
    return sides;
}

MaterialRequest Graph::pieces() const {
    MaterialRequest r;
    r.options = mat;
    for (const Expression& e : expressions) if (e.piece && e.visible) r.pieces.push_back(*e.piece);
    return r;
}

void Graph::analyzePieces(const std::function<double(const std::string&)>& number) {
    const auto written = [](const std::string& s) { return s.find_first_not_of(' ') != std::string::npos; };
    const auto option = [&](const std::string& text, double usual, double low, double high) { if (!written(text)) return usual; const double v = number(text); return std::isfinite(v) ? std::clamp(v, low, high) : usual; };
    mat.length = option(mat.depth, 0, 0, 1e9);
    mat.hertz = option(mat.frequency, 0, 0, 1e12);
    const bool wave = mat.study == FemProblem::Wave;
    if (wave && !(mat.hertz > 0)) mat.hertz = 1e9;
    // Without currents, something has to arrive
    const bool sources = std::any_of(expressions.begin(), expressions.end(), [&](const Expression& e) { return e.inequality && e.visible && written(e.current); });
    mat.strength = option(mat.arrives, sources ? 0 : 1, -1e9, 1e9);
    mat.angle = option(mat.direction, 0, -1e6, 1e6) * 3.14159265358979323846 / 180;
    mat.outside = {option(mat.outsideX, 0, -1e9, 1e9), option(mat.outsideY, 0, -1e9, 1e9)};
    mat.celsius = option(mat.air, 20, -273, 5000);
    mat.exchange = option(mat.cooling, 10, 1e-6, 1e7);
    const bool magnetic = mat.study == FemProblem::Magnetic;
    mat.lapse = option(mat.span, magnetic ? mat.hertz > 0 ? 5 / mat.hertz : 0.1 : 3600, 1e-12, 1e12);
    mat.parts = option(mat.steps, 0, 0, 20000);
    static const std::vector<std::string> names = {"turns", "angle", "remanence", "mu", "saturation", "conductivity", "epsilon", "conduction", "volts", "free", "charge", "watts", "hot", "phase", "winding", "feed", "ohms", "farads", "begins", "capacity"};
    for (Expression& e : expressions) {
        e.piece = nullptr;
        if (!e.inequality || !e.function) continue;
        auto piece = std::make_shared<MaterialPiece>();
        piece->id = e.id;
        const auto of = e.start.find("of");
        piece->material = findMaterial(of == e.start.end() ? "" : of->second).id;
        if (written(e.current)) piece->amounts["current"] = number(e.current);
        for (const std::string& name : names) if (const auto it = e.start.find(name); it != e.start.end() && written(it->second)) piece->amounts[name] = number(it->second);
        // A formula with t
        if (magnetic && mat.moves()) for (const char* name : {"current", "feed", "ohms"}) {
            const auto it = piece->amounts.find(name);
            if (it == piece->amounts.end()) continue;
            try {
                const NodePtr f = parseStatement(std::string(name) == "current" ? e.current : e.start[name], {}, options).lhs;
                bool moves = false;
                rewrite(f, [&](const NodePtr& n) -> NodePtr { moves = moves || (n->type == Node::Type::Variable && n->name == "t" && !constants.count("t")); return nullptr; });
                if (!moves) continue;
                const auto tape = Tape::build(f, constants, functions, {"t"});
                if (!tape) continue;
                double most = 0;
                for (int i = 0; i <= 200; i++) { const double t = mat.lapse * i / 200, *in[] = {&t}; double re = 0, im = 0; if (tape->run(in, 1, &re, tape->complex() ? &im : nullptr) && std::isfinite(re)) most = std::max(most, std::fabs(re)); }
                piece->formulas[name] = tape;
                it->second = most;
                piece->content += std::string(name) + "(t)=" + contentOf(f, constants, functions) + ";";
            } catch (const std::exception&) {}
        }
        for (const NodePtr& side : regionSides(e)) {
            const auto tape = Tape::build(side, constants, functions, {"x", "y"});
            if (!tape) { e.note = "This region is too complex for a piece"; piece = nullptr; break; }
            piece->sides.push_back(tape);
            piece->content += contentOf(side, constants, functions) + ";";
        }
        e.piece = piece;
    }
}
