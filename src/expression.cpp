#include "expression.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace {

const double PI = 3.14159265358979323846;
const double E = 2.71828182845904523536;
const double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();

struct Builtin {
    const char* name;
    const char* glsl;
    int minArgs, maxArgs;
};

// Longer names must be found first ("asin" before "sin"), see longestName.
const Builtin BUILTINS[] = {
    {"sin", "sin", 1, 1},     {"cos", "cos", 1, 1},     {"tan", "tan", 1, 1},
    {"sec", "m_sec", 1, 1},   {"csc", "m_csc", 1, 1},   {"cot", "m_cot", 1, 1},
    {"asin", "m_asin", 1, 1}, {"acos", "m_acos", 1, 1}, {"atan", "m_atan", 1, 2},
    {"arcsin", "m_asin", 1, 1}, {"arccos", "m_acos", 1, 1}, {"arctan", "m_atan", 1, 2},
    {"sinh", "sinh", 1, 1},   {"cosh", "cosh", 1, 1},   {"tanh", "m_tanh", 1, 1},
    {"exp", "exp", 1, 1},     {"ln", "m_ln", 1, 1},     {"log", "m_log", 1, 2},
    {"sqrt", "m_sqrt", 1, 1}, {"cbrt", "m_cbrt", 1, 1}, {"abs", "abs", 1, 1},
    {"floor", "floor", 1, 1}, {"ceil", "ceil", 1, 1},   {"round", "m_round", 1, 1},
    {"sign", "sign", 1, 1},   {"min", "min", 2, 2},     {"max", "max", 2, 2},
    {"mod", "mod", 2, 2},
};

const Builtin* findBuiltin(const std::string& name) {
    for (const Builtin& b : BUILTINS)
        if (name == b.name) return &b;
    return nullptr;
}

NodePtr number(double v) {
    auto n = std::make_shared<Node>();
    n->value = v;
    return n;
}
NodePtr make(Node::Type type, const std::string& name, std::vector<NodePtr> args, char op = 0) {
    auto n = std::make_shared<Node>();
    n->type = type; n->name = name; n->args = std::move(args); n->op = op;
    return n;
}
NodePtr binary(char op, NodePtr a, NodePtr b) {
    return make(Node::Type::Binary, "", {std::move(a), std::move(b)}, op);
}

struct Token {
    enum class Type { Number, Name, Symbol, End };
    Type type = Type::End;
    double value = 0;
    std::string text;
};

bool isLetter(char c) { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z'); }
bool isDigit(char c) { return c >= '0' && c <= '9'; }

// Characters that people paste from other programs
std::string normalize(std::string s) {
    static const std::pair<const char*, const char*> table[] = {
        {"\xCF\x80", " pi "}, {"\xCE\xB8", " theta "}, {"\xC2\xB2", "^2"}, {"\xC2\xB3", "^3"},
        {"\xC2\xB7", "*"}, {"\xE2\x8B\x85", "*"}, {"\xC3\x97", "*"}, {"\xC3\xB7", "/"},
        {"\xE2\x88\x92", "-"}, {"\xE2\x89\xA4", "<="}, {"\xE2\x89\xA5", ">="}, {"\xE2\x88\x9A", " sqrt "},
    };
    for (const auto& [from, to] : table)
        for (size_t p = 0; (p = s.find(from, p)) != std::string::npos; p += std::string(to).size())
            s.replace(p, std::string(from).size(), to);
    return s;
}

// Longest known word at the start of s, or an empty string
std::string longestName(const std::string& s) {
    std::string best;
    auto test = [&](const std::string& word) {
        if (word.size() > best.size() && s.compare(0, word.size(), word) == 0) best = word;
    };
    for (const Builtin& b : BUILTINS) test(b.name);
    test("pi"); test("theta");
    return best;
}

std::vector<Token> tokenize(const std::string& input) {
    const std::string s = normalize(input);
    std::vector<Token> out;
    size_t i = 0;
    while (i < s.size()) {
        const char c = s[i];
        if (c == ' ' || c == '\t') { i++; continue; }
        Token t;
        if (isDigit(c) || (c == '.' && i + 1 < s.size() && isDigit(s[i + 1]))) {
            const size_t start = i;
            while (i < s.size() && isDigit(s[i])) i++;
            if (i < s.size() && s[i] == '.') { i++; while (i < s.size() && isDigit(s[i])) i++; }
            t.type = Token::Type::Number;
            t.text = s.substr(start, i - start);
            t.value = std::strtod(t.text.c_str(), nullptr);
        } else if (isLetter(c)) {
            t.type = Token::Type::Name;
            t.text = longestName(s.substr(i, 8));
            if (t.text.empty()) t.text = std::string(1, c);
            i += t.text.size();
            // Subscripts: a_1, v_max
            if (t.text.size() == 1 && i + 1 < s.size() && s[i] == '_' && (isLetter(s[i + 1]) || isDigit(s[i + 1]))) {
                t.text += s[i++];
                const bool digits = isDigit(s[i]);  // a_1x is a_1 times x
                while (i < s.size() && (isDigit(s[i]) || (!digits && isLetter(s[i])))) t.text += s[i++];
            }
        } else if (std::string("+-*/^(),|=<>").find(c) != std::string::npos) {
            t.type = Token::Type::Symbol;
            t.text = std::string(1, c);
            i++;
            if ((c == '<' || c == '>') && i < s.size() && s[i] == '=') { t.text += '='; i++; }
        } else {
            throw ExpressionError("This character cannot be used here");
        }
        out.push_back(t);
    }
    out.push_back({});
    return out;
}

class Parser {
public:
    Parser(std::vector<Token> tokens, const std::set<std::string>& functions)
        : tokens_(std::move(tokens)), functions_(functions) {}

    size_t position = 0;

    bool is(const char* symbol) const {
        return peek().type == Token::Type::Symbol && peek().text == symbol;
    }
    bool accept(const char* symbol) {
        if (!is(symbol)) return false;
        position++;
        return true;
    }
    bool atEnd() const { return peek().type == Token::Type::End; }
    const Token& peek() const { return tokens_[position]; }

    NodePtr sum() {
        if (++depth_ > 200) throw ExpressionError("This expression is too long");
        NodePtr left = product();
        while (is("+") || is("-")) {
            const char op = tokens_[position++].text[0];
            left = binary(op, left, product());
        }
        depth_--;
        return left;
    }

private:
    std::vector<Token> tokens_;
    const std::set<std::string>& functions_;
    int absDepth_ = 0, depth_ = 0;

    // True when the next token can start a factor, so 2x means 2*x
    bool startsFactor() const {
        const Token& t = peek();
        if (t.type == Token::Type::Number || t.type == Token::Type::Name) return true;
        return is("(") || (is("|") && absDepth_ == 0);
    }

    NodePtr product() {
        NodePtr left = unary();
        for (;;) {
            if (accept("*")) left = binary('*', left, unary());
            else if (accept("/")) left = binary('/', left, unary());
            else if (startsFactor()) left = binary('*', left, power());
            else return left;
        }
    }

    NodePtr unary() {
        if (++depth_ > 200) throw ExpressionError("This expression is too long");
        NodePtr n;
        if (accept("-")) n = make(Node::Type::Negate, "", {unary()});
        else if (accept("+")) n = unary();
        else n = power();
        depth_--;
        return n;
    }

    NodePtr power() {
        NodePtr base = primary();
        if (accept("^")) return binary('^', base, unary());
        return base;
    }

    NodePtr primary() {
        const Token t = peek();
        if (t.type == Token::Type::Number) { position++; return number(t.value); }
        if (accept("(")) {
            const int saved = absDepth_;
            absDepth_ = 0;
            NodePtr n = sum();
            absDepth_ = saved;
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
            return n;
        }
        if (accept("|")) {
            absDepth_++;
            NodePtr n = sum();
            if (!accept("|")) throw ExpressionError("A closing | is missing");
            absDepth_--;
            return make(Node::Type::Call, "abs", {n});
        }
        if (t.type == Token::Type::Name) {
            position++;
            if (findBuiltin(t.text)) return builtinCall(t.text);
            if (functions_.count(t.text) && is("("))
                return make(Node::Type::UserCall, t.text, arguments());
            if (functions_.count(t.text)) throw ExpressionError(t.text + " is a function, write " + t.text + "(x)");
            if (t.text == "pi") return number(PI);
            if (t.text == "e") return number(E);
            return make(Node::Type::Variable, t.text, {});
        }
        if (t.type == Token::Type::End) throw ExpressionError("The expression is not finished");
        throw ExpressionError("Unexpected \"" + t.text + "\"");
    }

    std::vector<NodePtr> arguments() {
        accept("(");
        const int saved = absDepth_;
        absDepth_ = 0;
        std::vector<NodePtr> args{sum()};
        while (accept(",")) args.push_back(sum());
        absDepth_ = saved;
        if (!accept(")")) throw ExpressionError("A closing ) is missing");
        return args;
    }

    NodePtr builtinCall(std::string name) {
        NodePtr exponent;
        if (accept("^")) {  // sin^2(x), and sin^-1(x) as the inverse
            const bool negative = accept("-");
            const Token t = peek();
            if (t.type != Token::Type::Number) throw ExpressionError("Write a number after " + name + "^");
            position++;
            if (negative && t.value == 1 && (name == "sin" || name == "cos" || name == "tan")) name = "a" + name;
            else exponent = number(negative ? -t.value : t.value);
        }
        std::vector<NodePtr> args;
        if (is("(")) {
            args = arguments();
        } else if (startsFactor() || is("-")) {  // sin 2x
            NodePtr n = is("-") ? unary() : power();
            while (peek().type == Token::Type::Number ||
                   (peek().type == Token::Type::Name && !findBuiltin(peek().text)))
                n = binary('*', n, power());
            args = {n};
        } else {
            throw ExpressionError("Write what goes inside " + name + "( )");
        }
        const Builtin* b = findBuiltin(name);
        const int count = (int)args.size();
        if (count < b->minArgs || count > b->maxArgs)
            throw ExpressionError(name + " needs " + std::to_string(b->minArgs) + (b->minArgs == 1 ? " value" : " values"));
        NodePtr call = make(Node::Type::Call, name, args);
        return exponent ? binary('^', call, exponent) : call;
    }
};

bool isReserved(const std::string& name) {
    return name == "x" || name == "y" || name == "z" || name == "e" || name == "pi";
}

// Checks the tokens "f ( x , y ) =". Returns the position after "=", or 0.
size_t readHeader(const std::vector<Token>& t, std::string& name, std::vector<std::string>& params) {
    auto symbol = [&](size_t i, const char* s) { return t[i].type == Token::Type::Symbol && t[i].text == s; };
    auto isName = [&](size_t i) { return t[i].type == Token::Type::Name && !findBuiltin(t[i].text); };
    if (!isName(0) || isReserved(t[0].text) || !symbol(1, "(")) return 0;
    size_t i = 2;
    params.clear();
    for (;;) {
        if (!isName(i)) return 0;
        params.push_back(t[i++].text);
        if (symbol(i, ",")) { i++; continue; }
        if (symbol(i, ")") && symbol(i + 1, "=")) { name = t[0].text; return i + 2; }
        return 0;
    }
}

} // namespace

bool isBuiltinFunction(const std::string& name) { return findBuiltin(name) != nullptr; }

bool functionHeader(const std::string& text, std::string& name, std::vector<std::string>& params) {
    try { return readHeader(tokenize(text), name, params) != 0; }
    catch (const ExpressionError&) { return false; }
}

Statement parseStatement(const std::string& text, const std::set<std::string>& functions) {
    const std::vector<Token> tokens = tokenize(text);
    Statement s;
    Parser parser(tokens, functions);

    if (const size_t start = readHeader(tokens, s.defines, s.params)) {
        if (std::set<std::string>(s.params.begin(), s.params.end()).size() != s.params.size())
            throw ExpressionError("The variables of a function must have different names");
        for (const std::string& p : s.params)
            if (p == "e" || p == "pi") throw ExpressionError(p + " is a constant, use another name");
        parser.position = start;
        s.lhs = parser.sum();
    } else {
        s.params.clear();
        s.lhs = parser.sum();
        for (const char* r : {"=", "<=", ">=", "<", ">"})
            if (parser.accept(r)) { s.relation = r; s.rhs = parser.sum(); break; }
        if (s.relation == "=" && s.lhs->type == Node::Type::Variable && !isReserved(s.lhs->name)) {
            s.defines = s.lhs->name;
            s.lhs = s.rhs;
            s.rhs = nullptr;
            s.relation.clear();
        }
    }
    if (!parser.atEnd()) throw ExpressionError("Unexpected \"" + parser.peek().text + "\"");
    return s;
}

void collectVariables(const NodePtr& node, std::set<std::string>& variables) {
    if (node->type == Node::Type::Variable) variables.insert(node->name);
    for (const NodePtr& a : node->args) collectVariables(a, variables);
}

void collectFunctions(const NodePtr& node, std::set<std::string>& functions) {
    if (node->type == Node::Type::UserCall) functions.insert(node->name);
    for (const NodePtr& a : node->args) collectFunctions(a, functions);
}

double evaluate(const NodePtr& n, const Values& values, const Functions& functions, int depth) {
    if (depth > 64) return NOT_A_NUMBER;
    auto arg = [&](size_t i) { return evaluate(n->args[i], values, functions, depth); };
    switch (n->type) {
    case Node::Type::Number: return n->value;
    case Node::Type::Variable: {
        const auto it = values.find(n->name);
        return it == values.end() ? NOT_A_NUMBER : it->second;
    }
    case Node::Type::Negate: return -arg(0);
    case Node::Type::Binary: {
        const double a = arg(0), b = arg(1);
        switch (n->op) {
        case '+': return a + b;
        case '-': return a - b;
        case '*': return a * b;
        case '/': return a / b;
        default: return std::pow(a, b);
        }
    }
    case Node::Type::UserCall: {
        const auto it = functions.find(n->name);
        if (it == functions.end() || !it->second.body || it->second.params.size() != n->args.size()) return NOT_A_NUMBER;
        Values inner = values;
        for (size_t i = 0; i < n->args.size(); i++) inner[it->second.params[i]] = arg(i);
        return evaluate(it->second.body, inner, functions, depth + 1);
    }
    case Node::Type::Call: break;
    }
    const std::string& f = n->name;
    const double a = arg(0);
    if (n->args.size() == 2) {
        const double b = arg(1);
        if (f == "min") return std::min(a, b);
        if (f == "max") return std::max(a, b);
        if (f == "mod") return a - b * std::floor(a / b);
        if (f == "log") return std::log(a) / std::log(b);
        return std::atan2(a, b);
    }
    if (f == "sin") return std::sin(a);
    if (f == "cos") return std::cos(a);
    if (f == "tan") return std::tan(a);
    if (f == "sec") return 1 / std::cos(a);
    if (f == "csc") return 1 / std::sin(a);
    if (f == "cot") return std::cos(a) / std::sin(a);
    if (f == "asin" || f == "arcsin") return std::asin(a);
    if (f == "acos" || f == "arccos") return std::acos(a);
    if (f == "atan" || f == "arctan") return std::atan(a);
    if (f == "sinh") return std::sinh(a);
    if (f == "cosh") return std::cosh(a);
    if (f == "tanh") return std::tanh(a);
    if (f == "exp") return std::exp(a);
    if (f == "ln") return std::log(a);
    if (f == "log") return std::log10(a);
    if (f == "sqrt") return std::sqrt(a);
    if (f == "cbrt") return std::cbrt(a);
    if (f == "abs") return std::fabs(a);
    if (f == "floor") return std::floor(a);
    if (f == "ceil") return std::ceil(a);
    if (f == "round") return std::floor(a + 0.5);
    if (f == "sign") return (a > 0) - (a < 0);
    return NOT_A_NUMBER;
}

std::string toGLSL(const NodePtr& n, const std::set<std::string>& locals) {
    auto arg = [&](size_t i) { return toGLSL(n->args[i], locals); };
    auto list = [&]() {
        std::string s = "(";
        for (size_t i = 0; i < n->args.size(); i++) s += (i ? ", " : "") + arg(i);
        return s + ")";
    };
    switch (n->type) {
    case Node::Type::Number: {
        char text[64];
        // Numbers larger than a GPU float would not compile
        std::snprintf(text, sizeof text, "%.9g", std::min(n->value, 3e38));
        std::string s = text;
        if (s.find_first_of(".e") == std::string::npos) s += ".0";
        return s;
    }
    case Node::Type::Variable: return (locals.count(n->name) ? "v_" : "u_") + n->name;
    case Node::Type::Negate: return "(-" + arg(0) + ")";
    case Node::Type::Binary: {
        if (n->op != '^') return "(" + arg(0) + " " + n->op + " " + arg(1) + ")";
        const NodePtr& p = n->args[1];
        if (p->type == Node::Type::Number && p->value == std::floor(p->value) && p->value >= 1 && p->value <= 4)
            return "m_pow" + std::to_string((int)p->value) + "(" + arg(0) + ")";
        return "m_pow(" + arg(0) + ", " + arg(1) + ")";
    }
    case Node::Type::Call: return findBuiltin(n->name)->glsl + list();
    case Node::Type::UserCall: return "f_" + n->name + list();
    }
    return "0.0";
}

// GLSL leaves the result undefined outside the domain of these functions.
const char* const GLSL_LIBRARY = R"(
float m_nan() { return uintBitsToFloat(0x7fc00000u); }
bool m_isnan(float a) { return (floatBitsToUint(a) & 0x7fffffffu) > 0x7f800000u; }
bool m_bad(float a) { return (floatBitsToUint(a) & 0x7f800000u) == 0x7f800000u; }
float m_pow1(float a) { return a; }
float m_pow2(float a) { return a * a; }
float m_pow3(float a) { return a * a * a; }
float m_pow4(float a) { return (a * a) * (a * a); }
float m_pow(float a, float b) {
    if (b == 0.0) return 1.0;
    if (a > 0.0) return pow(a, b);
    if (a == 0.0) return b > 0.0 ? 0.0 : m_nan();
    if (b != floor(b)) return m_nan();
    float r = pow(-a, b);
    return mod(b, 2.0) == 0.0 ? r : -r;
}
float m_sqrt(float a) { return a < 0.0 ? m_nan() : sqrt(a); }
float m_cbrt(float a) { return sign(a) * pow(abs(a), 1.0 / 3.0); }
float m_ln(float a) { return a <= 0.0 ? m_nan() : log(a); }
float m_log(float a) { return m_ln(a) / 2.302585093; }
float m_log(float a, float b) { return m_ln(a) / m_ln(b); }
float m_asin(float a) { return abs(a) > 1.0 ? m_nan() : asin(a); }
float m_acos(float a) { return abs(a) > 1.0 ? m_nan() : acos(a); }
float m_atan(float a) { return atan(a); }
float m_atan(float a, float b) { return atan(a, b); }
float m_tanh(float a) { return tanh(clamp(a, -20.0, 20.0)); }
float m_sec(float a) { return 1.0 / cos(a); }
float m_csc(float a) { return 1.0 / sin(a); }
float m_cot(float a) { return cos(a) / sin(a); }
float m_round(float a) { return floor(a + 0.5); }
)";
