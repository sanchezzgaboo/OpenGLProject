#include "graph.h"
#include "colors.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <regex>
#include <sstream>
#include <thread>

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

const long QUICK = 1500000;              // steps that the window can wait for, about 0.02 s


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

void Graph::move(int from, int to) {
    const auto b = expressions.begin();
    if (from < to) std::rotate(b + from, b + from + 1, b + to + 1);
    else std::rotate(b + to, b + from, b + from + 1);
}

void Graph::play(Expression& e, bool on) {
    e.playing = on;
    e.exactValue = e.value.re;
    if (!on) return;
    e.direction = 1;
    if (e.animation == Animation::Once && e.value.re >= e.sliderMax) { e.exactValue = e.sliderMin; setSlider(e, e.sliderMin); e.value = e.sliderMin; }
}

bool Graph::lookAt(double largest) {
    if (!(largest > 0) || !std::isfinite(largest)) return false;
    const double needed = std::pow(2.0, std::ceil(std::log2(largest * 1.05)));
    if (needed <= reach_ && needed >= reach_ / 4) return false;
    reach_ = needed;
    return usesReach_;
}

std::shared_ptr<const Graph::Result> Graph::calculate(const std::string& kind, const std::vector<NodePtr>& nodes,
                                                     std::function<void(Result&, const Values&, const Functions&)> work) {
    std::string key;
    auto makeKey = [&] {
        key = kind;
        for (const NodePtr& n : nodes) key += "|" + contentOf(n, constants, functions);
    };
    if (!tasks_.empty()) {
        makeKey();
        const auto known = tasks_.find(key);
        if (known != tasks_.end()) {
            Task& t = known->second;
            t.used = true;
            if (!t.job->done()) throw Loading{t.job};
            if (t.result->valid) {
                if (!t.result->error.empty()) throw ExpressionError(t.result->error);
                return t.result;
            }
            tasks_.erase(known);                       // it was cancelled
        }
    }
    auto result = std::make_shared<Result>();
    try {
        Budget budget(QUICK);
        work(*result, constants, functions);
        return result;
    } catch (const TooHeavy&) {}
    if (key.empty()) makeKey();
    result = std::make_shared<Result>();
    const JobPtr job = Background::start([result, work, c = constants, f = functions] {
        try { work(*result, c, f); }
        catch (const ExpressionError& error) { result->error = error.what(); }
        catch (const std::exception&) { result->error = "There is not enough memory for this calculation"; }
        result->valid = true;
    });
    tasks_[key] = {job, result, true, true};
    throw Loading{job};
}

std::shared_ptr<const Graph::Result> Graph::solve(const std::string& kind, const NodePtr& node, const Values& values, const Functions& all, std::function<void(Result&)> work) {
    const std::string key = kind + contentOf(node, {}, all);
    if (const auto known = solved_.find(key); known != solved_.end()) {
        Task& t = known->second;
        t.used = true;
        if (t.job && !t.job->done()) throw Loading{t.job};
        if (t.result->valid && holds(t.result->assumptions, values)) {
            if (!t.result->error.empty()) throw ExpressionError(t.result->error);
            return t.result;
        }
        solved_.erase(known);
    }
    auto result = std::make_shared<Result>();
    const auto run = [work](Result& r) {
        try { work(r); } catch (const ExpressionError& error) { r.error = error.what(); }
        r.valid = true;
    };
    try {
        Budget budget(QUICK);
        run(*result);
        solved_[key] = {nullptr, result, true, false};
        if (!result->error.empty()) throw ExpressionError(result->error);
        return result;
    } catch (const TooHeavy&) {}
    result = std::make_shared<Result>();
    const JobPtr job = Background::start([result, run] {
        try { run(*result); } catch (const std::bad_alloc&) { result->error = "There is not enough memory for this calculation"; result->valid = true; }
    });
    solved_[key] = {job, result, true, true};
    throw Loading{job};
}

bool Graph::finished() {
    bool some = false;
    for (auto* tasks : {&tasks_, &solved_}) for (auto& [key, t] : *tasks) if (t.waiting && t.job->done()) { t.waiting = false; some = true; }
    return some;
}

bool Graph::loading() const {
    const auto waits = [](const auto& t) { return t.second.waiting; };
    return std::any_of(tasks_.begin(), tasks_.end(), waits) || std::any_of(solved_.begin(), solved_.end(), waits);
}

void Graph::wait() {
    while (loading()) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
        if (finished()) analyze();
    }
}

void Graph::analyze() {
    version_++;
    for (auto& [key, t] : tasks_) t.used = false;
    for (auto& [key, t] : solved_) t.used = false;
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
        e.glsl.clear(); e.uniforms.clear(); e.tables.clear(); e.points.clear(); e.note.clear(); e.tape = e.exact = nullptr; e.period = 0; e.prepared = false; e.limited = false; e.terms = 0; e.slow = nullptr; e.content.clear(); e.job = nullptr; e.solution.clear(); e.tint.reset(); e.shades.clear(); e.paint.clear(); e.strict = false; e.unsolved = false; e.value = {}; e.integer = false; e.inequality = 0; e.kind = Kind::Error;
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
        if (n->type == Node::Type::Call && isColorSpace(n->name)) return "Give a name to the color, such as C = " + n->name + "( )";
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
        const bool color = !s.defines.empty() && s.params.empty() && s.lhs->type == Node::Type::Call && isColorSpace(s.lhs->name);
        if (color) for (const NodePtr& a : s.lhs->args) { if (e.error.empty()) e.error = check(a, stack); }
        else e.error = check(s.lhs, stack);
        if (color && e.error.empty()) e.kind = Kind::Color;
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
            if (coordinate && !s.defines.empty() && !color) {
                e.error = s.defines + " must be a number. For a function write " +
                          (s.defines == "f" ? "f" : s.defines) + "(" + v + ") = ...";
                break;
            }
            if (!coordinate && (!definedBy.count(v) || !statements[definedBy[v]].params.empty() || isColorSpace(statements[definedBy[v]].lhs ? statements[definedBy[v]].lhs->name : "")))
                e.missing.push_back(v);
        }
        if (e.error.empty() && !e.missing.empty()) {
            e.error = "No value for ";
            for (size_t k = 0; k < e.missing.size(); k++) e.error += (k ? ", " : "") + e.missing[k];
            if (std::count(e.missing.begin(), e.missing.end(), "i")) e.note = "The imaginary unit is j";
        }
    }

    // The derivatives and the integrals without limits become normal expressions, so they can be drawn.
    // Their formulas can depend on the sign of the sliders
    const Functions written = functions;
    std::vector<bool> calculus(expressions.size());
    for (size_t i = 0; i < expressions.size(); i++) {
        const Statement& s = statements[i];
        if (expressions[i].kind != Kind::Empty && s.lhs && (expressions[i].error.empty() || !expressions[i].missing.empty())) calculus[i] = hasCalculus(s.lhs, written) || (s.rhs && hasCalculus(s.rhs, written));
    }
    if (std::count(calculus.begin(), calculus.end(), true)) {
        Values known;
        for (bool more = true; more;) {
            more = false;
            for (const auto& [name, i] : definedBy) {
                const Statement& s = statements[i];
                if (known.count(name) || !s.params.empty() || expressions[i].kind == Kind::Color || calculus[i] || !expressions[i].error.empty() || !std::all_of(needs[i].begin(), needs[i].end(), [&](const std::string& n) { return known.count(n) > 0; })) continue;
                try { Budget budget(QUICK / 20); known[name] = compute(s.lhs, known, functions); more = true; } catch (const ExpressionError&) {} catch (const TooHeavy&) {}
            }
        }
        JobPtr pending;
        const std::vector<Statement> before = statements;
        for (const bool definitions : {true, false}) for (size_t i = 0; i < expressions.size(); i++) {
            Expression& e = expressions[i];
            Statement& s = statements[i];
            if (!calculus[i] || !e.error.empty() || s.params.empty() == definitions) continue;
            try {
                for (NodePtr* side : {&s.lhs, &s.rhs}) if (*side)
                    *side = solve("replace ", *side, known, written, [node = *side, known, written](Result& r) { r.node = withoutCalculus(node, written, known, r.assumptions); })->node;
                if (definitions) functions[s.defines].body = s.lhs;
            } catch (const ExpressionError& error) { e.error = error.what(); e.unsolved = true; }
            catch (const Loading& l) { e.job = pending = l.job; e.kind = Kind::Loading; }
            if (!e.error.empty() || e.kind == Kind::Loading || !options.formulas) continue;
            // The integrals with limits are calculated with numbers until their formulas are ready
            for (NodePtr* side : {&s.lhs, &s.rhs}) if (*side && hasCalculus(*side, {})) {
                try { *side = solve("formulas ", *side, known, functions, [node = *side, known, all = functions](Result& r) { r.node = withFormulas(node, all, known, r.assumptions); })->node; }
                catch (const ExpressionError&) {} catch (const Loading&) {}
            }
            if (definitions) functions[s.defines].body = s.lhs;
        }
        // The lines that use a function that is not ready
        std::function<bool(const NodePtr&, int)> open = [&](const NodePtr& n, int depth) {
            if (n->type == Node::Type::Derivative || n->type == Node::Type::Antiderivative) return true;
            if (n->type == Node::Type::UserCall && depth < 40) if (const auto f = functions.find(n->name); f != functions.end() && open(f->second.body, depth + 1)) return true;
            return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return open(a, depth); });
        };
        for (size_t i = 0; pending && i < expressions.size(); i++) {
            Expression& e = expressions[i];
            if (calculus[i] && e.error.empty() && !e.job && (open(statements[i].lhs, 0) || (statements[i].rhs && open(statements[i].rhs, 0)))) { e.job = pending; e.kind = Kind::Loading; }
        }
        if (options.exact) for (size_t i = 0; i < expressions.size(); i++) {
            Expression& e = expressions[i];
            const Statement& s = before[i];
            if (!calculus[i] || (!e.error.empty() && e.missing.empty())) continue;
            const NodePtr node = s.relation.empty() || !s.defines.empty() ? s.lhs : isVariable(s.lhs, "y") || isVariable(s.lhs, "x") || isVariable(s.lhs, "z") ? s.rhs : nullptr;
            if (!node || !hasCalculus(node, written) || e.kind == Kind::Color || (node->type == Node::Type::Loop && node->op == 'L')) continue;
            try {
                const Exact exact = solve("exact ", node, known, written, [node, known, written](Result& r) { r.exact = exactForm(node, written, known, r.assumptions); })->exact;
                const bool found = exact.found && !exact.partial;
                e.unsolved = !found && hasCalculus(node, {});     // when it is only in a function, that line already says it
                if (found) e.solution = exact.latex + (exact.constant ? "+C" : "");
            } catch (const ExpressionError&) {} catch (const Loading&) {}
        }
    }

    // 4. Constants, in the order in which they depend on each other
    std::set<std::string> visiting;
    std::map<std::string, JobPtr> waiting;                  // constants that a Job is calculating
    std::function<bool(const std::string&)> resolve = [&](const std::string& name) {
        if (constants.count(name)) return true;
        if (waiting.count(name)) return false;
        const auto it = definedBy.find(name);
        if (it == definedBy.end()) return false;
        Expression& e = expressions[it->second];
        if (e.job) { waiting[name] = e.job; return false; }
        if (!e.error.empty() || e.kind == Kind::Color || !visiting.insert(name).second) return false;
        bool ok = true;
        for (const std::string& v : needs[it->second]) {
            ok = ok && resolve(v);
            if (waiting.count(v)) { waiting[name] = waiting[v]; break; }
        }
        visiting.erase(name);
        if (!ok) return false;
        try {
            const NodePtr node = statements[it->second].lhs;
            Value v = node->type == Node::Type::Number ? Value(node->value)
                    : calculate("value", {node}, [node](Result& r, const Values& c, const Functions& f) { r.value = compute(node, c, f); })->value;
            if (v.complex && v.im == 0) v = v.re;
            if (const auto l = limits.find(it->second); l != limits.end()) {
                Budget budget(QUICK);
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
        catch (const TooHeavy&) { e.error = "The limits take too long to calculate"; return false; }
        catch (const Loading& l) { waiting[name] = l.job; return false; }
        return true;
    };
    for (size_t i = 0; i < expressions.size(); i++) {
        Expression& e = expressions[i];
        if (e.kind == Kind::Empty || e.kind == Kind::Loading || !e.error.empty()) continue;
        for (const std::string& v : needs[i]) {
            if (COORDINATES.count(v) || resolve(v)) continue;
            if (const auto w = waiting.find(v); w != waiting.end()) e.job = w->second;
            else { e.job = nullptr; e.error = "The definition of " + v + " has an error"; break; }
        }
        if (e.job) { e.kind = Kind::Loading; continue; }
        try {
            if (e.error.empty() && e.kind == Kind::Color) { paintColor(e, statements[i].lhs); continue; }
            if (e.error.empty() && !statements[i].defines.empty() && statements[i].params.empty() && !resolve(statements[i].defines) && waiting.count(statements[i].defines)) throw Loading{waiting[statements[i].defines]};
            if (e.error.empty()) interpret(e, statements[i]);
            if (e.error.empty() && e.function) generate(e);
        } catch (const ExpressionError& error) {
            e.error = error.what();
        } catch (const Loading& l) {
            e.job = l.job;
            e.kind = Kind::Loading;
            e.function = nullptr;
            e.note.clear();
        }
        if (!e.error.empty()) e.kind = Kind::Error;
    }
    applyStyles();
    // The results that no line needs now. The last ones stay, to go back to them
    for (auto it = tasks_.begin(); it != tasks_.end();) {
        Task& t = it->second;
        if (!t.used && !t.job->done()) t.job->cancel();
        if (!t.used && (t.waiting || tasks_.size() > 100)) it = tasks_.erase(it); else ++it;
    }

    for (auto it = solved_.begin(); it != solved_.end();) {
        Task& t = it->second;
        if (!t.used && t.job && !t.job->done()) { t.job->cancel(); it = solved_.erase(it); }
        else if (!t.used && solved_.size() > 200) it = solved_.erase(it);
        else ++it;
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
            e.value = calculate("value", {s.lhs}, [node = s.lhs](Result& r, const Values& c, const Functions& f) { r.value = compute(node, c, f); })->value;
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
    e.strict = s.relation == "<" || s.relation == ">";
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
    const Kind kind = e.kind;
    const bool implicit = kind == Kind::Implicit || kind == Kind::Implicit3D;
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

// C = hsv(40x, 1, 1): the components can use x, y and z, and then the shaders calculate it in each point
void Graph::paintColor(Expression& e, const NodePtr& color) {
    std::set<std::string> names;
    collectVariables(color, names, &functions);
    Budget budget(QUICK);
    const auto at = [&](double p) {
        Values values = constants;
        for (const std::string& c : COORDINATES) values[c] = p;
        glm::vec3 c;
        for (int i = 0; i < 3; i++) {
            const Value v = compute(color->args[i], values, functions);
            if (v.im != 0) throw ExpressionError("The parts of a color must be real numbers");
            c[i] = std::isfinite(v.re) ? (float)v.re : 0;
        }
        return toRgb(color->name, c);
    };
    try {
        e.tint = at(0);
        if (std::none_of(names.begin(), names.end(), [](const std::string& n) { return COORDINATES.count(n) > 0; })) return;
        for (int i = 0; i < 16; i++) e.shades.push_back(at((i - 7.5) * 0.4));
        std::string parts[3];
        for (int i = 0; i < 3; i++) {
            const ShaderCode code = toGLSL(color->args[i], constants, functions, options, PROJECTIONS[0], reach_, true);
            if (!code.tables.empty() || code.terms > 60) throw ExpressionError("This color has too many terms");
            // The names cannot be the ones of the function that uses the color
            std::string source = std::regex_replace(code.source, std::regex("\\b([fs])_"), "k" + std::to_string(i) + "$1_");
            source = std::regex_replace(source, std::regex("\\bfloat F\\("), "float k_part" + std::to_string(i) + "(");
            std::istringstream lines(source);
            for (std::string line; std::getline(lines, line);) if (line.rfind("uniform", 0) != 0 || e.paint.find(line) == std::string::npos) e.paint += line + "\n";
            for (const std::string& u : code.uniforms) e.uniforms.insert(u);
        }
        e.paint += "vec3 paint(vec3 p) { return k_" + color->name + "(vec3(k_part0(p.x, p.y, p.z), k_part1(p.x, p.y, p.z), k_part2(p.x, p.y, p.z))); }\n";
    } catch (const TooHeavy&) { throw ExpressionError("This color takes too long to calculate"); }
    catch (const NeedsProcessor& error) { throw ExpressionError(error.what()); }
    catch (const TooManyTerms&) { throw ExpressionError("This color has too many terms"); }
}

// Colors and numbers of the styles
void Graph::applyStyles() {
    const auto number = [&](const std::string& text, float otherwise, float low, float high) {
        if (text.find_first_not_of(' ') == std::string::npos) return otherwise;
        try {
            Budget budget(QUICK / 20);
            const Value v = compute(parseStatement(text, {}, options).lhs, constants, functions);
            return std::isfinite(v.re) ? std::clamp((float)v.re, low, high) : otherwise;
        } catch (const std::exception&) { return otherwise; } catch (const TooHeavy&) { return otherwise; }
    };
    for (Expression& e : expressions) {
        if (e.kind == Kind::Color) continue;
        e.opacity = number(e.style.opacity, 1, 0, 1);
        e.lineWidth = number(e.style.width, -1, 0, 50);
        e.fillOpacity = number(e.style.fillOpacity, -1, 0, 1);
        if (e.style.custom >= 0) e.tint = fromHex(e.style.custom);
        if (e.style.colorName.empty()) continue;
        for (const Expression& c : expressions) {
            if (c.kind != Kind::Color || c.name != e.style.colorName) continue;
            e.tint = c.tint;
            e.shades = c.shades;
            if (!e.function) break;
            e.paint = c.paint;
            e.uniforms.insert(c.uniforms.begin(), c.uniforms.end());
        }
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

void Graph::calculateStems(Expression& e, const NodePtr& loop) {
    if (is3D) throw ExpressionError("Stems are only drawn in 2D");
    std::set<std::string> names;
    collectVariables(loop, names);
    for (const std::string& name : names)
        if (COORDINATES.count(name)) throw ExpressionError("A stem cannot depend on " + name);
    const auto result = calculate("stem " + std::to_string(options.complexAs) + " " + std::to_string(options.maxTerms), {loop},
                                  [loop, options = options](Result& r, const Values& c, const Functions& f) {
        const Value first = compute(loop->args[0], c, f), last = compute(loop->args[1], c, f);
        if (first.im != 0 || last.im != 0) throw ExpressionError("The limits must be real numbers");
        const double a = std::floor(first.re + 0.5), b = std::floor(last.re + 0.5);
        if (b - a >= options.maxTerms) throw ExpressionError("There are too many stems. You can change the maximum in Settings");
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
            Budget budget(QUICK);
            const Value v = compute(parseStatement(text, {}, options).lhs, constants, functions);
            if (v.im != 0 || !std::isfinite(v.re)) return false;
            out = v.re;
            return true;
        } catch (const ExpressionError&) { return false; }
        catch (const TooHeavy&) { return false; }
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
        const double range = e.sliderMax - e.sliderMin;
        if (std::fabs(v - e.value.re) > std::max(std::fabs(range) * 0.02, std::max(e.integer ? 1.0 : 0.0, e.step))) v = e.value.re;
        v += (e.animation == Animation::Bounce ? e.direction : 1) * seconds * e.speed * range / sweepTime;
        if (v >= e.sliderMax) switch (e.animation) {
        case Animation::Bounce: v = e.sliderMax; e.direction = -1; break;
        case Animation::Repeat: v = e.sliderMin + std::fmod(v - e.sliderMin, range); break;
        case Animation::Once: v = e.sliderMax; e.playing = false; break;
        case Animation::Forever: if (e.limited) { v = e.sliderMax; e.playing = false; } else { e.sliderMin += v - e.sliderMax; e.sliderMax = v; } break;
        }
        if (v <= e.sliderMin) { v = e.sliderMin; e.direction = 1; }
        const std::string before = e.text;
        setSlider(e, v);
        changed = changed || e.text != before;
    }
    return changed;
}

// Each line has its properties, " : " and the text. The ones with their normal value are not written
bool Graph::save(const std::string& path) const {
    std::ofstream file(std::filesystem::u8path(path));
    file << "OpenGLGrapher 3\n" << (is3D ? "3D" : "2D") << '\n';
    file.precision(17);
    const auto text = [&](const char* name, std::string value) {
        value.erase(std::remove(value.begin(), value.end(), ' '), value.end());
        if (!value.empty()) file << name << '=' << value << ' ';
    };
    for (const Expression& e : expressions) {
        const Style& s = e.style;
        file << "color=" << e.color << ' ';
        if (!e.visible) file << "hidden=1 ";
        if (e.sliderMin != -10 || e.sliderMax != 10) file << "min=" << e.sliderMin << " max=" << e.sliderMax << ' ';
        if (e.step != 0) file << "step=" << e.step << ' ';
        if (e.animation != Animation::Bounce) file << "animation=" << (int)e.animation << ' ';
        if (e.speed != 1) file << "speed=" << e.speed << ' ';
        if (!s.lines) file << "lines=0 ";
        if (!s.fill) file << "fill=0 ";
        if (s.dash) file << "dash=" << s.dash << ' ';
        if (s.custom >= 0) file << "custom=" << s.custom << ' ';
        text("opacity", s.opacity); text("width", s.width); text("fillopacity", s.fillOpacity); text("colorname", s.colorName);
        file << ": " << e.text << '\n';
    }
    return file.good();
}

void Graph::setProperty(Expression& e, const std::string& name, const std::string& value) {
    Style& s = e.style;
    const double number = std::atof(value.c_str());
    const int whole = (int)std::clamp(number, -1.0, 16777215.0);
    if (name == "color") e.color = whole;
    else if (name == "hidden") e.visible = whole == 0;
    else if (name == "min") e.sliderMin = number;
    else if (name == "max") e.sliderMax = number;
    else if (name == "step") e.step = number;
    else if (name == "animation") e.animation = (Animation)std::clamp(whole, 0, 3);
    else if (name == "speed") e.speed = std::clamp(number, 0.05, 20.0);
    else if (name == "lines") s.lines = whole != 0;
    else if (name == "fill") s.fill = whole != 0;
    else if (name == "dash") s.dash = std::clamp(whole, 0, 3);
    else if (name == "custom") s.custom = whole;
    else if (name == "opacity") s.opacity = value;
    else if (name == "width") s.width = value;
    else if (name == "fillopacity") s.fillOpacity = value;
    else if (name == "colorname") s.colorName = value;
}

bool Graph::load(const std::string& path) {
    std::ifstream file(std::filesystem::u8path(path));
    std::string line;
    if (!std::getline(file, line) || line.rfind("OpenGLGrapher ", 0) != 0 || line.size() < 15 || line[14] < '1' || line[14] > '3') return false;
    const int version = line[14] - '0';
    if (!std::getline(file, line)) return false;
    is3D = line.rfind("3D", 0) == 0;
    expressions.clear();
    while (std::getline(file, line)) {
        std::istringstream in(line);
        Expression e;
        if (version < 3) {                             // the first one did not have the step
            if (!(in >> e.color >> e.visible >> e.sliderMin >> e.sliderMax) || (version == 2 && !(in >> e.step))) continue;
        } else {
            for (std::string word; in >> word && word != ":";) {
                const size_t equal = word.find('=');
                if (equal == std::string::npos) continue;
                const std::string name = word.substr(0, equal), value = word.substr(equal + 1);
                setProperty(e, name, value);
            }
        }
        std::getline(in >> std::ws, e.text);
        if (!e.text.empty() && e.text.back() == '\r') e.text.pop_back();
        e.color = std::clamp(e.color, 0, PALETTE_SIZE - 1);
        if (!(e.sliderMin < e.sliderMax)) { e.sliderMin = -10; e.sliderMax = 10; }
        if (!(e.step >= 0)) e.step = 0;
        e.id = nextId_++;
        expressions.push_back(e);
    }
    return true;
}
