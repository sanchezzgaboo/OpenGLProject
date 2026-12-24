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
    e.sliderMin = defaultMin; e.sliderMax = defaultMax;
    // First color that no other expression uses
    int uses[PALETTE_SIZE] = {};
    for (const Expression& other : expressions) uses[other.color]++;
    e.color = (int)(std::min_element(uses, uses + PALETTE_SIZE) - uses);
    if (position < 0 || position > (int)expressions.size()) position = (int)expressions.size();
    expressions.insert(expressions.begin() + position, e);
    return position;
}

bool Graph::lookAt(double largest) {
    if (!(largest > 0) || !std::isfinite(largest)) return false;
    const double needed = std::pow(2.0, std::ceil(std::log2(largest * 1.05)));
    if (needed <= reach_ && needed >= reach_ / 4) return false;
    reach_ = needed;
    return usesReach_;
}

void Graph::analyze() {
    version_++;
    usesReach_ = false;
    constants.clear();
    functions.clear();

    // 1. Names of the functions, needed to know if a(x) is a function or a product
    std::set<std::string> names;
    for (Expression& e : expressions) {
        std::string name;
        std::vector<std::string> params;
        if (functionHeader(e.text, name, params, options)) names.insert(name);
    }

    // 2. Syntax
    std::map<size_t, std::pair<NodePtr, NodePtr>> limits;   // of the sliders, when they are in the text
    std::vector<Statement> statements(expressions.size());
    std::map<std::string, size_t> definedBy;
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        e.error.clear(); e.missing.clear(); e.name.clear(); e.function = nullptr;
        e.glsl.clear(); e.uniforms.clear(); e.tables.clear(); e.points.clear(); e.note.clear(); e.tape = e.exact = nullptr; e.period = 0; e.prepared = false; e.limited = false; e.terms = 0; e.value = {}; e.integer = false; e.inequality = 0; e.kind = Kind::Error;
        if (e.text.find_first_not_of(" \t") == std::string::npos) { e.kind = Kind::Empty; continue; }
        try {
            Statement& s = statements[i];
            s = parseStatement(e.text, names, options);
            if (!s.defines.empty()) {
                if (!definedBy.emplace(s.defines, i).second)
                    throw ExpressionError(s.defines + " is already defined in another line");
                e.name = s.defines;
                if (!s.params.empty()) functions[s.defines] = {s.params, s.lhs};
                else if (std::pair<NodePtr, NodePtr> l; sliderLimits(s.lhs, s.defines, l.first, l.second)) limits[i] = l;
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
        collectVariables(s.lhs, needs[i], &functions);
        if (limits.count(i)) for (const NodePtr& l : {limits[i].first, limits[i].second}) if (l) collectVariables(l, needs[i], &functions);
        for (const std::string& p : s.params) needs[i].erase(p);
        if (s.rhs) collectVariables(s.rhs, needs[i], &functions);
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
            if (std::count(e.missing.begin(), e.missing.end(), "i")) e.note = "The imaginary unit is j";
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
        if (!ok) return false;
        try {
            Value v = compute(statements[it->second].lhs, constants, functions);
            if (v.complex && v.im == 0) v = v.re;
            if (const auto l = limits.find(it->second); l != limits.end()) {
                const auto limit = [&](const NodePtr& n, double other) {
                    if (!n) return other;
                    const Value r = compute(n, constants, functions);
                    if (r.im != 0 || !std::isfinite(r.re)) throw ExpressionError("The limits must be real numbers");
                    return r.re;
                };
                const double range = std::max(std::fabs(e.sliderMax - e.sliderMin), 1e-9);
                const double low = limit(l->second.first, NAN), high = limit(l->second.second, NAN);
                if (low >= high) throw ExpressionError("The first limit must be smaller than the last one");
                e.limited = true;
                e.sliderMin = !std::isnan(low) ? low : e.sliderMin < high ? e.sliderMin : high - range;
                e.sliderMax = !std::isnan(high) ? high : e.sliderMax > low ? e.sliderMax : low + range;
                if (v.re < e.sliderMin || v.re > e.sliderMax) {
                    v = std::clamp(v.re, e.sliderMin, e.sliderMax);
                    char text[64];
                    std::snprintf(text, sizeof text, "Outside of its limits, so it is %.6g", v.re);
                    e.note = text;
                }
            }
            constants[name] = v;
        }
        catch (const ExpressionError& error) { e.error = error.what(); return false; }
        return true;
    };
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        if (e.kind == Kind::Empty || !e.error.empty()) continue;
        for (const std::string& v : needs[i])
            if (!COORDINATES.count(v) && !resolve(v)) { e.error = "The definition of " + v + " has an error"; break; }
        try {
            if (e.error.empty() && !statements[i].defines.empty() && statements[i].params.empty()) resolve(statements[i].defines);
            if (e.error.empty()) interpret(e, statements[i]);
            if (e.error.empty() && e.function) generate(e);
        } catch (const ExpressionError& error) {
            e.error = error.what();
        }
        if (!e.error.empty()) e.kind = Kind::Error;
    }

    // 5. The limits of the sums are integers, so their sliders move from one to the next
    std::set<std::string> counters;
    std::function<void(const NodePtr&)> findLimits = [&](const NodePtr& n) {
        if (!n) return;
        if (n->type == Node::Type::Loop && n->op != 'S') { collectVariables(n->args[0], counters); collectVariables(n->args[1], counters); }
        for (const NodePtr& a : n->args) findLimits(a);
    };
    for (const Statement& s : statements) { findLimits(s.lhs); findLimits(s.rhs); }
    for (Expression& e : expressions) {
        if (e.kind != Kind::Slider || !counters.count(e.name)) continue;
        e.integer = true;
        if (!e.limited && e.sliderMin == defaultMin && e.sliderMax == defaultMax) { e.sliderMin = 0; e.sliderMax = 50; }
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
        // c(n) is a function to use in other lines, only the ones of x and y are drawn
        if (s.params[0] != "x" || (count == 2 && s.params[1] != "y")) { e.kind = Kind::Definition; return; }
        if (count == 1 && !is3D) { e.kind = Kind::CurveY; e.function = callOf(s.defines, {"x"}); }
        else if (count == 1) { e.kind = Kind::Surface; e.function = callOf(s.defines, {"x"}); }
        else if (count == 2 && is3D) { e.kind = Kind::Surface; e.function = callOf(s.defines, {"x", "y"}); }
        else e.kind = Kind::Definition;
        return;
    }
    if (!s.defines.empty()) {
        if (s.lhs->type == Node::Type::Loop && s.lhs->op == 'L') { e.error = "Write stem without a name"; return; }
        e.kind = isLiteral(s.lhs) ? Kind::Slider : Kind::Constant;
        e.value = constants[s.defines];
        return;
    }
    if (s.relation.empty() && s.lhs->type == Node::Type::Loop && s.lhs->op == 'L') { calculateStems(e, s.lhs); return; }
    if (s.relation.empty()) {                      // only an expression
        if (!x && !y && !z) {
            e.kind = Kind::Constant;
            e.value = compute(s.lhs, constants, functions);
            if (e.value.complex && e.value.im == 0) e.value = e.value.re;
            return;
        }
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

static const char* const PROJECTIONS[] = {"re", "im", "abs", "arg"};
static const char* const PROJECTION_NOTES[] = {"Complex values: showing the real part", "Complex values: showing the imaginary part",
                                               "Complex values: showing the magnitude", "Complex values: showing the argument"};

void Graph::generate(Expression& e) {
    const bool implicit = e.kind == Kind::Implicit || e.kind == Kind::Implicit3D;
    const ShaderCode code = toGLSL(e.function, constants, functions, options, implicit ? "" : PROJECTIONS[options.complexAs], reach_);
    // Work for each frame that a modest graphics card can do. Curves need few points, the others all the pixels
    const double most = e.kind == Kind::Implicit3D ? 30 : e.kind == Kind::Surface ? 600 : e.kind == Kind::Implicit ? 600 : 20000;
    if (code.terms > most) {
        char text[160];
        std::snprintf(text, sizeof text, "This needs %.0f terms for each point, and the maximum here is %.0f. Use fewer terms", code.terms, most);
        throw ExpressionError(text);
    }
    e.glsl = code.source;
    e.uniforms = code.uniforms;
    e.tables = code.tables;
    e.terms = code.terms;
    usesReach_ = usesReach_ || code.usesReach;
    if (implicit) e.tape = Tape::build(e.function, constants, functions, {"x", "y", "z"});
    if (e.tape && e.tape->complex()) e.tape = nullptr;
    if (code.complex) {
        e.function = callBuiltin(PROJECTIONS[options.complexAs], e.function);
        e.note = PROJECTION_NOTES[options.complexAs];
    }
}

void Graph::prepareExact(const Expression& e) const {
    if (e.prepared) return;
    e.prepared = true;
    if (e.kind == Kind::CurveY || e.kind == Kind::CurveX) {
        e.period = findPeriod(e.function, e.kind == Kind::CurveY ? "x" : "y", constants, functions);
        e.exact = Tape::build(e.function, constants, functions, {e.kind == Kind::CurveY ? "x" : "y"});
        if (e.exact && e.exact->complex()) e.exact = nullptr;
    }
}

void Graph::calculateStems(Expression& e, const NodePtr& loop) {
    if (is3D) throw ExpressionError("Stems are only drawn in 2D");
    const Value first = compute(loop->args[0], constants, functions), last = compute(loop->args[1], constants, functions);
    if (first.im != 0 || last.im != 0) throw ExpressionError("The limits must be real numbers");
    std::set<std::string> names;
    collectVariables(loop, names);
    for (const std::string& name : names)
        if (COORDINATES.count(name)) throw ExpressionError("A stem cannot depend on " + name);
    const double a = std::floor(first.re + 0.5), b = std::floor(last.re + 0.5);
    if (b - a >= options.maxTerms) throw ExpressionError("There are too many stems. You can change the maximum in Settings");
    // The body is calculated as a function of the index
    Functions all = functions;
    all["stem"] = {{loop->name}, loop->args[2]};
    for (double k = a; k <= b; k++) {
        auto index = std::make_shared<Node>();
        index->value = k;
        auto call = std::make_shared<Node>();
        call->type = Node::Type::UserCall; call->name = "stem"; call->args = {index};
        Value v = compute(call, constants, all);
        if (v.complex && v.im != 0) {
            v = compute(callBuiltin(PROJECTIONS[options.complexAs], call), constants, all);
            e.note = PROJECTION_NOTES[options.complexAs];
        }
        e.points.push_back({k, v.re});
    }
    e.kind = Kind::Stem;
}

void Graph::setSlider(Expression& e, double value) {
    const double range = std::fabs(e.sliderMax - e.sliderMin);
    // Three digits more than the range are enough to move smoothly
    const double step = e.step > 0 ? e.step : e.integer ? 1 : std::pow(10.0, std::floor(std::log10(range > 0 ? range : 1.0)) - 2);
    // With a step written by the user, the values are counted from the first one
    const double origin = e.step > 0 ? e.sliderMin : 0;
    value = std::clamp(origin + std::round((value - origin) / step) * step, e.sliderMin, e.sliderMax);
    if (e.step > 0 && value == e.sliderMax) value = origin + std::floor((value - origin) / step + 1e-9) * step;
    char text[64];
    std::snprintf(text, sizeof text, "%.*f", e.step > 0 ? 10 : std::clamp((int)std::ceil(-std::log10(step)), 0, 12), value);
    std::string number = text;
    if (number.find('.') != std::string::npos) {
        number.erase(number.find_last_not_of('0') + 1);
        if (number.back() == '.') number.pop_back();
    }
    if (number == "-0") number = "0";
    std::string limits;                            // { } with the limits stays as it was written
    if (const size_t equal = e.text.find('='); e.limited && equal != std::string::npos) {
        size_t brace = std::min(e.text.find("\\left\\{", equal), std::min(e.text.find("\\{", equal), e.text.find('{', equal)));
        if (brace != std::string::npos) limits = e.text.substr(brace);
    }
    // Braces keep a long subscript together: x_{12}
    const size_t subscript = e.name.find('_');
    e.text = (subscript == std::string::npos ? e.name : e.name.substr(0, subscript) + "_{" + e.name.substr(subscript + 1) + "}") + " = " + number + limits;
}

bool Graph::setLimits(Expression& e, const std::string& low, const std::string& high, const std::string& step) {
    auto calculate = [&](const std::string& text, double& out) {
        try {
            const Value v = compute(parseStatement(text, {}, options).lhs, constants, functions);
            if (v.im != 0 || !std::isfinite(v.re)) return false;
            out = v.re;
            return true;
        } catch (const ExpressionError&) { return false; }
    };
    double a = 0, b = 0, c = 0;
    if (!calculate(low, a) || !calculate(high, b) || !(a < b)) return false;
    if (step.find_first_not_of(' ') != std::string::npos && (!calculate(step, c) || c < 0)) return false;
    const bool changed = a != e.sliderMin || b != e.sliderMax;
    e.step = c;
    if (e.limited && changed) {                    // they are also in the text
        const size_t brace = std::min(e.text.find("\\left\\{"), e.text.find('{', e.text.find('=')));
        if (brace != std::string::npos) e.text = e.text.substr(0, brace) + "\\left\\{" + low + "\\le " + e.text.substr(0, e.text.find('=')) + "\\le " + high + "\\right\\}";
    }
    e.sliderMin = a; e.sliderMax = b;
    return true;
}

bool Graph::animate(double seconds) {
    bool changed = false;
    for (Expression& e : expressions) {
        if (e.kind != Kind::Slider) { e.playing = false; continue; }
        if (!e.playing) continue;
        double& v = e.exactValue;
        if (std::fabs(v - e.value.re) > std::max(std::fabs(e.sliderMax - e.sliderMin) * 0.02, e.integer ? 1.0 : 0.0)) v = e.value.re;
        v += e.direction * seconds * (e.sliderMax - e.sliderMin) / sweepTime;
        if (v >= e.sliderMax) { v = e.sliderMax; e.direction = -1; }
        if (v <= e.sliderMin) { v = e.sliderMin; e.direction = 1; }
        const std::string before = e.text;
        setSlider(e, v);
        changed = changed || e.text != before;
    }
    return changed;
}

bool Graph::save(const std::string& path) const {
    std::ofstream file(std::filesystem::u8path(path));
    file << "OpenGLGrapher 2\n" << (is3D ? "3D" : "2D") << '\n';
    for (const Expression& e : expressions)
        file << e.color << ' ' << e.visible << ' ' << e.sliderMin << ' ' << e.sliderMax << ' ' << e.step << ' ' << e.text << '\n';
    return file.good();
}

bool Graph::load(const std::string& path) {
    std::ifstream file(std::filesystem::u8path(path));
    std::string line;
    if (!std::getline(file, line) || (line.rfind("OpenGLGrapher 1", 0) != 0 && line.rfind("OpenGLGrapher 2", 0) != 0)) return false;
    const bool steps = line.rfind("OpenGLGrapher 2", 0) == 0;     // the first version did not have them
    if (!std::getline(file, line)) return false;
    is3D = line.rfind("3D", 0) == 0;
    expressions.clear();
    while (std::getline(file, line)) {
        std::istringstream in(line);
        Expression e;
        if (!(in >> e.color >> e.visible >> e.sliderMin >> e.sliderMax) || (steps && !(in >> e.step))) continue;
        std::getline(in >> std::ws, e.text);
        if (!e.text.empty() && e.text.back() == '\r') e.text.pop_back();
        e.color = std::clamp(e.color, 0, PALETTE_SIZE - 1);
        if (!(e.sliderMin < e.sliderMax)) { e.sliderMin = -10; e.sliderMax = 10; }
        e.id = nextId_++;
        expressions.push_back(e);
    }
    return true;
}
