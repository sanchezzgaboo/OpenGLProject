#include "graph.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>

namespace {

bool isVariable(const NodePtr& n, const char* name) {
    return n && n->type == Node::Type::Variable && n->name == name;
}

bool isLiteral(const NodePtr& n) {
    if (n->type == Node::Type::Negate) return n->args[0]->type == Node::Type::Number;
    return n->type == Node::Type::Number;
}

NodePtr minus(const NodePtr& a, const NodePtr& b) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Binary; n->op = '-'; n->args = {a, b};
    return n;
}

NodePtr callOf(const std::string& name, const std::vector<std::string>& variables) {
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

} // namespace

int Graph::add(const std::string& text, int position) {
    Expression e;
    e.text = text;
    e.id = nextId_++;
    // First color that no other expression uses
    int uses[PALETTE_SIZE] = {};
    for (const Expression& other : expressions) uses[other.color]++;
    e.color = (int)(std::min_element(uses, uses + PALETTE_SIZE) - uses);
    if (position < 0 || position > (int)expressions.size()) position = (int)expressions.size();
    expressions.insert(expressions.begin() + position, e);
    return position;
}

void Graph::analyze() {
    constants.clear();
    functions.clear();

    // 1. Names of the functions, needed to know if a(x) is a function or a product
    std::set<std::string> names;
    for (Expression& e : expressions) {
        std::string name;
        std::vector<std::string> params;
        if (functionHeader(e.text, name, params)) names.insert(name);
    }

    // 2. Syntax
    std::vector<Statement> statements(expressions.size());
    std::map<std::string, size_t> definedBy;
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        e.error.clear(); e.missing.clear(); e.name.clear(); e.function = nullptr;
        e.glsl.clear(); e.uniforms.clear(); e.inequality = 0; e.kind = Kind::Error;
        if (e.text.find_first_not_of(" \t") == std::string::npos) { e.kind = Kind::Empty; continue; }
        try {
            Statement& s = statements[i];
            s = parseStatement(e.text, names);
            if (!s.defines.empty()) {
                if (!definedBy.emplace(s.defines, i).second)
                    throw ExpressionError(s.defines + " is already defined in another line");
                e.name = s.defines;
                if (!s.params.empty()) functions[s.defines] = {s.params, s.lhs};
            }
        } catch (const ExpressionError& error) {
            e.error = error.what();
        }
    }

    // 3. Every function must exist, receive the right number of values and not call itself
    std::map<std::string, std::string> functionErrors;
    std::function<std::string(const NodePtr&, std::vector<std::string>&)> check =
        [&](const NodePtr& n, std::vector<std::string>& stack) -> std::string {
        if (n->type == Node::Type::UserCall) {
            const auto it = functions.find(n->name);
            if (it == functions.end()) return "The definition of " + n->name + " has an error";
            if (it->second.params.size() != n->args.size())
                return n->name + " needs " + std::to_string(it->second.params.size()) +
                       (it->second.params.size() == 1 ? " value" : " values");
            if (std::find(stack.begin(), stack.end(), n->name) != stack.end())
                return n->name + " cannot depend on itself";
            stack.push_back(n->name);
            const std::string inner = check(it->second.body, stack);
            stack.pop_back();
            if (!inner.empty()) return inner;
        }
        for (const NodePtr& a : n->args) {
            const std::string inner = check(a, stack);
            if (!inner.empty()) return inner;
        }
        return "";
    };
    // Letters that an expression needs, also inside the functions that it calls
    std::function<void(const NodePtr&, const std::set<std::string>&, std::set<std::string>&)> freeVariables =
        [&](const NodePtr& n, const std::set<std::string>& locals, std::set<std::string>& out) {
        if (n->type == Node::Type::Variable && !locals.count(n->name)) out.insert(n->name);
        if (n->type == Node::Type::UserCall) {
            const UserFunction& f = functions.at(n->name);
            freeVariables(f.body, {f.params.begin(), f.params.end()}, out);
        }
        for (const NodePtr& a : n->args) freeVariables(a, locals, out);
    };

    std::vector<std::set<std::string>> needs(expressions.size());
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        const Statement& s = statements[i];
        if (e.kind == Kind::Empty || !e.error.empty()) continue;
        std::vector<std::string> stack;
        if (!s.params.empty()) stack.push_back(s.defines);
        e.error = check(s.lhs, stack);
        if (e.error.empty() && s.rhs) e.error = check(s.rhs, stack);
        if (!e.error.empty()) continue;
        const std::set<std::string> locals(s.params.begin(), s.params.end());
        freeVariables(s.lhs, locals, needs[i]);
        if (s.rhs) freeVariables(s.rhs, locals, needs[i]);
        for (const std::string& v : needs[i]) {
            const bool coordinate = COORDINATES.count(v) != 0;
            if (coordinate && !s.params.empty()) {
                e.error = "Add " + v + " to the variables: " + s.defines + "(" + s.params[0] + ", " + v + ")";
                break;
            }
            if (coordinate && !s.defines.empty()) {
                e.error = s.defines + " must be a number. For a function write " +
                          (s.defines == "f" ? "f" : s.defines) + "(" + v + ") = ...";
                break;
            }
            if (!coordinate && (!definedBy.count(v) || !statements[definedBy[v]].params.empty()))
                e.missing.push_back(v);
        }
        if (e.error.empty() && !e.missing.empty()) {
            e.error = "No value for ";
            for (size_t k = 0; k < e.missing.size(); k++) e.error += (k ? ", " : "") + e.missing[k];
        }
    }

    // 4. Constants, in the order in which they depend on each other
    std::set<std::string> visiting;
    std::function<bool(const std::string&)> resolve = [&](const std::string& name) {
        if (constants.count(name)) return true;
        const auto it = definedBy.find(name);
        if (it == definedBy.end()) return false;
        Expression& e = expressions[it->second];
        if (!e.error.empty() || !visiting.insert(name).second) return false;
        bool ok = true;
        for (const std::string& v : needs[it->second]) ok = ok && resolve(v);
        visiting.erase(name);
        if (ok) constants[name] = evaluate(statements[it->second].lhs, constants, functions);
        return ok;
    };
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        if (e.kind == Kind::Empty || !e.error.empty()) continue;
        for (const std::string& v : needs[i])
            if (!COORDINATES.count(v) && !resolve(v)) { e.error = "The definition of " + v + " has an error"; break; }
        if (e.error.empty()) {
            if (!statements[i].defines.empty() && statements[i].params.empty()) resolve(statements[i].defines);
            interpret(e, statements[i]);
        }
        if (e.error.empty() && e.function) generate(e);
        if (!e.error.empty()) e.kind = Kind::Error;
    }
}

void Graph::interpret(Expression& e, const Statement& s) {
    std::set<std::string> v;
    collectVariables(s.lhs, v);
    if (s.rhs) collectVariables(s.rhs, v);
    const bool x = v.count("x"), y = v.count("y"), z = v.count("z");
    const char* only3D = "Switch to 3D to see this expression";

    if (!s.params.empty()) {                       // f(x) = ... or f(x, y) = ...
        const size_t count = s.params.size();
        if (count == 1 && !is3D) { e.kind = Kind::CurveY; e.function = callOf(s.defines, {"x"}); }
        else if (count == 1) { e.kind = Kind::Surface; e.function = callOf(s.defines, {"x"}); }
        else if (count == 2 && is3D) { e.kind = Kind::Surface; e.function = callOf(s.defines, {"x", "y"}); }
        else e.kind = Kind::Definition;
        return;
    }
    if (!s.defines.empty()) {
        e.kind = isLiteral(s.lhs) ? Kind::Slider : Kind::Constant;
        e.value = constants[s.defines];
        return;
    }
    if (s.relation.empty()) {                      // only an expression
        if (!x && !y && !z) { e.kind = Kind::Constant; e.value = evaluate(s.lhs, constants, functions); return; }
        if (z) { e.error = is3D ? "Write an equation, such as z = x + y" : only3D; return; }
        if (y && !is3D) { e.error = "Write an equation, or switch to 3D"; return; }
        e.kind = is3D ? Kind::Surface : Kind::CurveY;
        e.function = s.lhs;
        return;
    }

    NodePtr a = s.lhs, b = s.rhs;
    if (s.relation[0] == '<') e.inequality = -1;
    if (s.relation[0] == '>') e.inequality = 1;
    if (is3D && e.inequality) { e.error = "Inequalities are only drawn in 2D"; return; }
    if (!x && !y && !z) { e.error = "This equation has no x, y or z"; return; }

    auto uses = [](const NodePtr& n, const char* name) {
        std::set<std::string> vars; collectVariables(n, vars); return vars.count(name) != 0;
    };
    // name = f(others), also when it is written as f(others) = name
    auto isolated = [&](const char* name) {
        if (isVariable(b, name) && !uses(a, name)) { std::swap(a, b); e.inequality = -e.inequality; }
        return isVariable(a, name) && !uses(b, name);
    };
    if (is3D) {
        if (isolated("z")) { e.kind = Kind::Surface; e.function = b; }
        else { e.kind = Kind::Implicit3D; e.function = minus(a, b); }
    } else if (z) {
        e.error = only3D;
    } else if (isolated("y")) { e.kind = Kind::CurveY; e.function = b; }
    else if (isolated("x")) { e.kind = Kind::CurveX; e.function = b; }
    else { e.kind = Kind::Implicit; e.function = minus(a, b); }
}

void Graph::generate(Expression& e) {
    std::set<std::string> called, constantsUsed;
    std::vector<NodePtr> pending{e.function};
    std::string prototypes, bodies;
    auto constantsOf = [&](const NodePtr& n, const std::set<std::string>& locals) {
        std::set<std::string> v;
        collectVariables(n, v);
        for (const std::string& name : v) if (!locals.count(name)) constantsUsed.insert(name);
    };
    constantsOf(e.function, COORDINATES);
    while (!pending.empty()) {
        std::set<std::string> names;
        collectFunctions(pending.back(), names);
        pending.pop_back();
        for (const std::string& name : names) {
            if (!called.insert(name).second) continue;
            const UserFunction& f = functions.at(name);
            const std::set<std::string> locals(f.params.begin(), f.params.end());
            std::string header = "float f_" + name + "(";
            for (size_t i = 0; i < f.params.size(); i++) header += (i ? ", float v_" : "float v_") + f.params[i];
            header += ")";
            prototypes += header + ";\n";
            bodies += header + " { return " + toGLSL(f.body, locals) + "; }\n";
            constantsOf(f.body, locals);
            pending.push_back(f.body);
        }
    }
    for (const std::string& name : constantsUsed) e.glsl += "uniform float u_" + name + ";\n";
    e.uniforms.assign(constantsUsed.begin(), constantsUsed.end());
    e.glsl += prototypes + bodies +
              "float F(float v_x, float v_y, float v_z) { return " + toGLSL(e.function, COORDINATES) + "; }\n";
}

void Graph::setSlider(Expression& e, double value) {
    const double range = std::fabs(e.sliderMax - e.sliderMin);
    // Three digits more than the range are enough to move smoothly
    const double step = std::pow(10.0, std::floor(std::log10(range > 0 ? range : 1.0)) - 2);
    value = std::round(value / step) * step;
    char text[64];
    std::snprintf(text, sizeof text, "%.*f", std::clamp((int)std::ceil(-std::log10(step)), 0, 12), value);
    std::string number = text;
    if (number.find('.') != std::string::npos) {
        number.erase(number.find_last_not_of('0') + 1);
        if (number.back() == '.') number.pop_back();
    }
    if (number == "-0") number = "0";
    e.text = e.name + " = " + number;
}

bool Graph::animate(double seconds) {
    bool changed = false;
    for (Expression& e : expressions) {
        if (e.kind != Kind::Slider) { e.playing = false; continue; }
        if (!e.playing) continue;
        double& v = e.exactValue;
        if (std::fabs(v - e.value) > std::fabs(e.sliderMax - e.sliderMin) * 0.02) v = e.value;
        v += e.direction * seconds * (e.sliderMax - e.sliderMin) / 6.0;
        if (v >= e.sliderMax) { v = e.sliderMax; e.direction = -1; }
        if (v <= e.sliderMin) { v = e.sliderMin; e.direction = 1; }
        setSlider(e, v);
        changed = true;
    }
    return changed;
}

bool Graph::save(const std::string& path) const {
    std::ofstream file(std::filesystem::u8path(path));
    file << "OpenGLGrapher 1\n" << (is3D ? "3D" : "2D") << (dark ? " dark" : " light") << '\n';
    for (const Expression& e : expressions)
        file << e.color << ' ' << e.visible << ' ' << e.sliderMin << ' ' << e.sliderMax << ' ' << e.text << '\n';
    return file.good();
}

bool Graph::load(const std::string& path) {
    std::ifstream file(std::filesystem::u8path(path));
    std::string line;
    if (!std::getline(file, line) || line.rfind("OpenGLGrapher 1", 0) != 0 || !std::getline(file, line)) return false;
    is3D = line.rfind("3D", 0) == 0;
    dark = line.find("dark") != std::string::npos;
    expressions.clear();
    while (std::getline(file, line)) {
        std::istringstream in(line);
        Expression e;
        if (!(in >> e.color >> e.visible >> e.sliderMin >> e.sliderMax)) continue;
        std::getline(in >> std::ws, e.text);
        if (!e.text.empty() && e.text.back() == '\r') e.text.pop_back();
        e.color = std::clamp(e.color, 0, PALETTE_SIZE - 1);
        if (!(e.sliderMin < e.sliderMax)) { e.sliderMin = -10; e.sliderMax = 10; }
        e.id = nextId_++;
        expressions.push_back(e);
    }
    return true;
}
