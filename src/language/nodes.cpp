// Tools for the trees of expressions: to make them, to look for the letters that they have, and to change a part of them
#include "language/builtins.h"

#include <functional>
#include <set>

using namespace language;

NodePtr makeNode(Node::Type type, const std::string& name, std::vector<NodePtr> args, char op, double value) {
    auto n = std::make_shared<Node>();
    n->type = type; n->name = name; n->args = std::move(args); n->op = op; n->value = value;
    return n;
}

namespace language {

NodePtr number(double v) {
    auto n = std::make_shared<Node>();
    n->value = v;
    return n;
}
NodePtr make(Node::Type type, const std::string& name, std::vector<NodePtr> args, char op) {
    auto n = std::make_shared<Node>();
    n->type = type; n->name = name; n->args = std::move(args); n->op = op;
    return n;
}
NodePtr binary(char op, NodePtr a, NodePtr b) {
    return make(Node::Type::Binary, "", {std::move(a), std::move(b)}, op);
}

bool hasVariable(const NodePtr& n, const std::string& name) {
    std::set<std::string> v;
    collectVariables(n, v);
    return v.count(name) != 0;
}

} // namespace language

void collectVariables(const NodePtr& node, std::set<std::string>& variables, const Functions* functions) {
    auto addWithout = [&](const NodePtr& body, const std::vector<std::string>& names) {
        std::set<std::string> inner;
        collectVariables(body, inner, functions);
        for (const std::string& name : names) inner.erase(name);
        variables.insert(inner.begin(), inner.end());
    };
    if (node->type == Node::Type::Variable) variables.insert(node->name);
    if (node->type == Node::Type::Antiderivative) variables.insert(node->name);
    if (node->type == Node::Type::Loop || node->type == Node::Type::Transform) {
        collectVariables(node->args[0], variables, functions);
        collectVariables(node->args[1], variables, functions);
        addWithout(node->args[2], {node->name});
        return;
    }
    if (node->type == Node::Type::UserCall && functions) {
        const auto it = functions->find(node->name);
        if (it != functions->end() && it->second.body) addWithout(it->second.body, it->second.params);
    }
    for (const NodePtr& a : node->args) collectVariables(a, variables, functions);
}

void collectFunctions(const NodePtr& node, std::set<std::string>& functions) {
    if (node->type == Node::Type::UserCall) functions.insert(node->name);
    for (const NodePtr& a : node->args) collectFunctions(a, functions);
}

NodePtr rewrite(const NodePtr& n, const std::function<NodePtr(const NodePtr&)>& change) {
    if (const NodePtr r = change(n)) return r;
    auto copy = std::make_shared<Node>(*n);
    bool same = true;
    for (NodePtr& a : copy->args) { const NodePtr r = rewrite(a, change); same = same && r == a; a = r; }
    return same ? n : copy;
}

NodePtr renamed(const NodePtr& n, const std::map<std::string, NodePtr>& names) {
    if (names.empty()) return n;
    if (n->type == Node::Type::Variable) { const auto it = names.find(n->name); return it == names.end() ? n : it->second; }
    if (n->args.empty()) return n;
    auto copy = std::make_shared<Node>(*n);
    std::map<std::string, NodePtr> inner = names;
    const bool loop = n->type == Node::Type::Loop || n->type == Node::Type::Transform;
    if (loop) {
        inner.erase(n->name);
        // Its index can have the name of something that enters
        std::set<std::string> used;
        for (const auto& [name, value] : inner) collectVariables(value, used);
        if (used.count(n->name)) {
            auto index = std::make_shared<Node>();
            index->type = Node::Type::Variable; index->name = copy->name = n->name + "'";
            inner[n->name] = index;
        }
    }
    for (size_t i = 0; i < copy->args.size(); i++) copy->args[i] = renamed(copy->args[i], loop && i == 2 ? inner : names);
    return copy;
}

namespace {

// 3, and also pi/2 or 7.5*10^-8
bool isNumber(const NodePtr& n) {
    if (n->type == Node::Type::Number) return true;
    return (n->type == Node::Type::Negate || n->type == Node::Type::Binary || n->type == Node::Type::Call) && std::all_of(n->args.begin(), n->args.end(), isNumber);
}

} // namespace

NodePtr replaceInConditions(const NodePtr& node, const std::string& name) {
    const NodePtr value = rewrite(node, [&](const NodePtr& n) -> NodePtr {
        const bool restriction = n->type == Node::Type::Choose && n->args[1]->type == Node::Type::Number && n->args[2]->type == Node::Type::Number;
        return restriction && hasVariable(n->args[0], name) ? n->args[1] : nullptr;
    });
    if (hasVariable(value, name)) return node;
    return rewrite(node, [&](const NodePtr& n) -> NodePtr { return n->type == Node::Type::Variable && n->name == name ? value : nullptr; });
}

bool sliderLimits(NodePtr& value, const std::string& name, NodePtr& low, NodePtr& high) {
    if (value->type != Node::Type::Binary || value->op != '*' || !isNumber(value->args[0])) return false;
    const NodePtr& limits = value->args[1];
    if (limits->type != Node::Type::Choose || limits->args[2]->type != Node::Type::Number || !std::isnan(limits->args[2]->value)) return false;
    std::function<bool(const NodePtr&)> read = [&](const NodePtr& c) {
        if (c->type != Node::Type::Compare || c->op == '=') return false;
        if (c->op == '&') return read(c->args[0]) && read(c->args[1]);
        const auto itself = [&](int i) { return c->args[i]->type == Node::Type::Variable && c->args[i]->name == name; };
        if (itself(0) == itself(1)) return false;
        const bool less = c->op == '<' || c->op == 'L';
        const NodePtr& other = c->args[itself(0) ? 1 : 0];
        if (hasVariable(other, name)) return false;
        (less == itself(0) ? high : low) = other;
        return true;
    };
    if (!read(limits->args[0])) { low = high = nullptr; return false; }
    value = value->args[0];
    try { if (const Value v = compute(value, {}, {}); v.im == 0 && std::isfinite(v.re)) { value = makeNode(Node::Type::Number, "", {}, 0, std::fabs(v.re)); if (v.re < 0) value = makeNode(Node::Type::Negate, "", {value}); } } catch (const ExpressionError&) {}
    return true;
}
