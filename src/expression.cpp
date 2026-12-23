#include "expression.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <queue>

namespace {

const double PI = 3.14159265358979323846;
const double E = 2.71828182845904523536;
const double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();

using Complex = std::complex<double>;

struct Builtin {
    const char* name;
    const char* glsl;
    int minArgs, maxArgs;
    double (*real)(double);                    // null: see twoValues
    const char* glslComplex = nullptr;         // null: it does not accept complex numbers
    Complex (*complex)(const Complex&) = nullptr;
    bool realResult = false;                   // also with a complex value
};

double sign(double a) { return (a > 0) - (a < 0); }

// The sum of 0 changes -0 to 0: without it, sqrt(-4) could be -2j
Complex positiveZero(const Complex& a) { return {a.real() + 0.0, a.imag() + 0.0}; }
Complex root(const Complex& a) { return std::sqrt(positiveZero(a)); }
Complex logarithm(const Complex& a) { return std::log(positiveZero(a)); }
Complex timesJ(const Complex& a) { return {-a.imag(), a.real()}; }
Complex arcsine(const Complex& a) {
    const Complex r = logarithm(timesJ(a) + root(1.0 - a * a));
    return {r.imag(), -r.real()};
}
Complex arctangent(const Complex& a) {
    const Complex r = logarithm(1.0 - timesJ(a)) - logarithm(1.0 + timesJ(a));
    return {-r.imag() / 2, r.real() / 2};
}

#define REAL [](double a) -> double
#define COMPLEX [](const Complex& a) -> Complex
const Builtin BUILTINS[] = {
    {"sin", "sin", 1, 1, REAL { return std::sin(a); }, "c_sin", COMPLEX { return std::sin(a); }},
    {"cos", "cos", 1, 1, REAL { return std::cos(a); }, "c_cos", COMPLEX { return std::cos(a); }},
    {"tan", "tan", 1, 1, REAL { return std::tan(a); }, "c_tan", COMPLEX { return std::tan(a); }},
    {"sec", "m_sec", 1, 1, REAL { return 1 / std::cos(a); }, "c_sec", COMPLEX { return 1.0 / std::cos(a); }},
    {"csc", "m_csc", 1, 1, REAL { return 1 / std::sin(a); }, "c_csc", COMPLEX { return 1.0 / std::sin(a); }},
    {"cot", "m_cot", 1, 1, REAL { return std::cos(a) / std::sin(a); }, "c_cot", COMPLEX { return std::cos(a) / std::sin(a); }},
    {"asin", "m_asin", 1, 1, REAL { return std::asin(a); }, "c_asin", COMPLEX { return arcsine(a); }},
    {"acos", "m_acos", 1, 1, REAL { return std::acos(a); }, "c_acos", COMPLEX { return PI / 2 - arcsine(a); }},
    {"atan", "m_atan", 1, 2, REAL { return std::atan(a); }, "c_atan", COMPLEX { return arctangent(a); }},
    {"arcsin", "m_asin", 1, 1, REAL { return std::asin(a); }, "c_asin", COMPLEX { return arcsine(a); }},
    {"arccos", "m_acos", 1, 1, REAL { return std::acos(a); }, "c_acos", COMPLEX { return PI / 2 - arcsine(a); }},
    {"arctan", "m_atan", 1, 2, REAL { return std::atan(a); }, "c_atan", COMPLEX { return arctangent(a); }},
    {"sinh", "sinh", 1, 1, REAL { return std::sinh(a); }, "c_sinh", COMPLEX { return std::sinh(a); }},
    {"cosh", "cosh", 1, 1, REAL { return std::cosh(a); }, "c_cosh", COMPLEX { return std::cosh(a); }},
    {"tanh", "m_tanh", 1, 1, REAL { return std::tanh(a); }, "c_tanh", COMPLEX { return std::tanh(a); }},
    {"exp", "exp", 1, 1, REAL { return std::exp(a); }, "c_exp", COMPLEX { return std::exp(a); }},
    {"ln", "m_ln", 1, 1, REAL { return std::log(a); }, "c_ln", COMPLEX { return logarithm(a); }},
    {"log", "m_log", 1, 2, REAL { return std::log10(a); }, "c_log", COMPLEX { return logarithm(a) / std::log(10.0); }},
    {"sqrt", "m_sqrt", 1, 1, REAL { return std::sqrt(a); }, "c_sqrt", COMPLEX { return root(a); }},
    {"cbrt", "m_cbrt", 1, 1, REAL { return std::cbrt(a); }},
    {"abs", "abs", 1, 1, REAL { return std::fabs(a); }, "length", COMPLEX { return std::abs(a); }, true},
    {"floor", "floor", 1, 1, REAL { return std::floor(a); }},
    {"ceil", "ceil", 1, 1, REAL { return std::ceil(a); }},
    {"round", "m_round", 1, 1, REAL { return std::floor(a + 0.5); }},
    {"sign", "sign", 1, 1, REAL { return sign(a); }},
    {"fact", "m_fact", 1, 1, REAL { return a < 0 && a == std::floor(a) ? NOT_A_NUMBER : std::tgamma(a + 1); }},   // n!
    {"min", "min", 2, 2, nullptr}, {"max", "max", 2, 2, nullptr}, {"mod", "mod", 2, 2, nullptr},
    // Complex numbers
    {"re", "m_re", 1, 1, REAL { return a; }, "c_re", COMPLEX { return a.real(); }, true},
    {"im", "m_im", 1, 1, REAL { return a * 0; }, "c_im", COMPLEX { return a.imag(); }, true},
    {"real", "m_re", 1, 1, REAL { return a; }, "c_re", COMPLEX { return a.real(); }, true},
    {"imag", "m_im", 1, 1, REAL { return a * 0; }, "c_im", COMPLEX { return a.imag(); }, true},
    {"arg", "m_arg", 1, 1, REAL { return a < 0 ? PI : a * 0; }, "c_arg", COMPLEX { return std::atan2(a.imag(), a.real()); }, true},
    {"conj", "m_re", 1, 1, REAL { return a; }, "c_conj", COMPLEX { return std::conj(a); }},
};
#undef REAL
#undef COMPLEX

const char* const LOOPS[] = {"sum", "prod", "int", "stem"};
bool isLoop(const std::string& name) {
    return std::find(std::begin(LOOPS), std::end(LOOPS), name) != std::end(LOOPS);
}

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
NodePtr makeCall(const Builtin* b, std::vector<NodePtr> args) {
    auto n = std::make_shared<Node>();
    n->type = Node::Type::Call; n->name = b->name; n->builtin = (int)(b - BUILTINS); n->args = std::move(args);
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

void replaceAll(std::string& s, const std::string& from, const std::string& to) {
    for (size_t p = 0; (p = s.find(from, p)) != std::string::npos; p += to.size()) s.replace(p, from.size(), to);
}

// LaTeX to the names and signs that the parser reads
std::string normalize(const std::string& text) {
    static const std::pair<const char*, const char*> table[] = {
        {"\\left|", " abs("}, {"\\right|", ")"}, {"\\left", ""}, {"\\right", ""}, {"\\cdot", "*"}, {"\\times", "*"},
        {"\\leq", "<="}, {"\\geq", ">="}, {"\\le", "<="}, {"\\ge", ">="}, {"\\dfrac", " frac"}, {"\\tfrac", " frac"},
        {"\\,", " "}, {"\\;", " "}, {"\\", " "},
    };
    std::string s = symbolsToLatex(text);
    for (const std::string name : {"\\operatorname{", "\\mathrm{"})
        for (size_t p = 0; (p = s.find(name, p)) != std::string::npos;) {
            s.replace(p, name.size(), " ");
            if (const size_t end = s.find('}', p); end != std::string::npos) s.erase(end, 1);
        }
    for (const auto& [from, to] : table) replaceAll(s, from, to);
    return s;
}

} // namespace

const std::vector<std::string> GREEK_LETTERS = {"pi", "theta", "alpha", "beta", "gamma", "delta", "epsilon", "lambda",
                                                "mu", "rho", "sigma", "tau", "phi", "omega", "Delta", "Omega"};

// Characters that people paste from other programs
std::string symbolsToLatex(std::string s) {
    static const char* const letters[] = {"\xCF\x80", "\xCE\xB8", "\xCE\xB1", "\xCE\xB2", "\xCE\xB3", "\xCE\xB4", "\xCE\xB5", "\xCE\xBB",
                                          "\xCE\xBC", "\xCF\x81", "\xCF\x83", "\xCF\x84", "\xCF\x86", "\xCF\x89", "\xCE\x94", "\xCE\xA9"};
    static const std::pair<const char*, const char*> table[] = {
        {"\xC2\xB2", "^2"}, {"\xC2\xB3", "^3"}, {"\xC2\xB7", "*"}, {"\xE2\x8B\x85", "*"}, {"\xC3\x97", "*"}, {"\xC3\xB7", "/"},
        {"\xE2\x88\x92", "-"}, {"\xE2\x89\xA4", "<="}, {"\xE2\x89\xA5", ">="}, {"\xE2\x88\x9A", "\\sqrt "}, {"\xE2\x88\x91", "\\sum "},
        {"\xCE\xA3", "\\sum "}, {"\xE2\x88\x8F", "\\prod "}, {"\xE2\x88\xAB", "\\int "}, {"\xE2\x88\x9E", "\\infty "}, {"\xC2\xB5", "\\mu "},
    };
    for (size_t i = 0; i < GREEK_LETTERS.size(); i++) replaceAll(s, letters[i], "\\" + GREEK_LETTERS[i] + " ");
    for (const auto& [from, to] : table) replaceAll(s, from, to);
    return s;
}

std::string knownWord(const std::string& s, size_t i) {
    std::string best;
    auto test = [&](const std::string& word, const char* next) {
        if (word.size() <= best.size() || s.compare(i, word.size(), word) != 0) return;
        if (next) {   // im(x) is a function, but im x is i times m times x
            const size_t after = s.find_first_not_of(' ', i + word.size());
            if (after == std::string::npos ? !isLoop(word) : !std::strchr(next, s[after])) return;
        }
        best = word;
    };
    static const std::set<std::string> strict = {"re", "im", "real", "imag", "arg", "conj", "fact"};
    for (const Builtin& b : BUILTINS) test(b.name, strict.count(b.name) ? "({" : nullptr);
    for (const char* loop : LOOPS) test(loop, "(_");
    test("frac", "{(");
    for (const std::string& letter : GREEK_LETTERS) test(letter, nullptr);
    return best;
}

namespace {

bool isGreek(const std::string& name) { return std::find(GREEK_LETTERS.begin(), GREEK_LETTERS.end(), name) != GREEK_LETTERS.end(); }

std::vector<Token> tokenize(const std::string& input) {
    if (symbolsToLatex(input).find("\\infty") != std::string::npos)
        throw ExpressionError("Infinity cannot be calculated. Use a large number, such as 50");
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
            t.text = knownWord(s, i);
            if (t.text.empty()) t.text = std::string(1, c);
            i += t.text.size();
            // Subscripts: a_1, v_max, x_{12}
            const bool canHave = t.text.size() == 1 || (isGreek(t.text) && t.text != "pi");
            size_t inside = i + 2;
            if (canHave && s.compare(i, 2, "_{") == 0) while (inside < s.size() && (isLetter(s[inside]) || isDigit(s[inside]))) inside++;
            if (inside > i + 2 && inside < s.size() && s[inside] == '}') {
                t.text += "_" + s.substr(i + 2, inside - i - 2);
                i = inside + 1;
            } else if (canHave && i + 1 < s.size() && s[i] == '_' && (isLetter(s[i + 1]) || isDigit(s[i + 1]))) {
                t.text += s[i++];
                const bool digits = isDigit(s[i]);  // a_1x is a_1 times x
                while (i < s.size() && (isDigit(s[i]) || (!digits && isLetter(s[i])))) t.text += s[i++];
            }
        } else if (std::string("+-*/^(),|=<>_{}[]!").find(c) != std::string::npos) {
            t.type = Token::Type::Symbol;
            t.text = std::string(1, c == '{' ? '(' : c == '}' ? ')' : c);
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
    Parser(std::vector<Token> tokens, const std::set<std::string>& functions, const MathOptions& options)
        : tokens_(std::move(tokens)), functions_(functions), options_(options) {}

    size_t position = 0;
    std::vector<std::string> bound;            // variables of the function and of the sums around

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
    const MathOptions& options_;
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
        while (accept("!")) base = makeCall(findBuiltin("fact"), {base});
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
            return makeCall(findBuiltin("abs"), {n});
        }
        if (t.type == Token::Type::Name) {
            position++;
            const bool isBound = std::find(bound.begin(), bound.end(), t.text) != bound.end();
            if (isLoop(t.text)) return loop(t.text);
            if (t.text == "frac") {
                NodePtr top = group();
                return binary('/', top, group());
            }
            if (t.text == "sqrt" && accept("[")) {     // the root of order n
                NodePtr order = sum();
                if (!accept("]")) throw ExpressionError("A closing ] is missing");
                return nthRoot(order, group());
            }
            if (findBuiltin(t.text)) return builtinCall(t.text);
            if (isBound) return make(Node::Type::Variable, t.text, {});
            if (functions_.count(t.text) && is("("))
                return make(Node::Type::UserCall, t.text, arguments());
            if (functions_.count(t.text)) throw ExpressionError(t.text + " is a function, write " + t.text + "(x)");
            if (t.text == "pi") return number(PI);
            if (t.text == "e") return number(E);
            if (t.text == "j" || (options_.alsoI && t.text == "i")) return make(Node::Type::Imaginary, "", {});
            return make(Node::Type::Variable, t.text, {});
        }
        if (t.type == Token::Type::End) throw ExpressionError("The expression is not finished");
        if (t.text == ")" || t.text == "]") throw ExpressionError("Something is missing. Fill the empty space");
        throw ExpressionError("Unexpected \"" + t.text + "\"");
    }

    // { a }
    NodePtr group() {
        if (!accept("(")) throw ExpressionError("The expression is not finished");
        const int saved = absDepth_;
        absDepth_ = 0;
        NodePtr n = sum();
        absDepth_ = saved;
        if (!accept(")")) throw ExpressionError("A closing } is missing");
        return n;
    }

    // An odd root of a real number is real, such as the cube root of -8. Its power of 1/3 is complex.
    static NodePtr nthRoot(const NodePtr& order, const NodePtr& n) {
        const double k = order->type == Node::Type::Number ? order->value : 0;
        if (k == 2) return makeCall(findBuiltin("sqrt"), {n});
        if (k == 3) return makeCall(findBuiltin("cbrt"), {n});
        if (k > 3 && k < 1000 && std::fmod(k, 2) == 1)
            return binary('*', makeCall(findBuiltin("sign"), {n}), binary('^', makeCall(findBuiltin("abs"), {n}), number(1 / k)));
        return binary('^', n, binary('/', number(1), order));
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

    // Name of the index at this position, which can be any letter except the constants
    std::string index() {
        const Token t = peek();
        if (t.type != Token::Type::Name || findBuiltin(t.text) || isLoop(t.text) || t.text == "e" || t.text == "pi")
            throw ExpressionError("Write a letter for the index, such as n");
        position++;
        return t.text;
    }

    // -N, 10 or (2N + 1)
    NodePtr limit() {
        if (accept("-")) return make(Node::Type::Negate, "", {primary()});
        return primary();
    }

    // Position of the d of "dt" that closes this integral, or 0
    size_t differential() const {
        int depth = 0, integrals = 0;
        for (size_t i = position; tokens_[i].type != Token::Type::End; i++) {
            const Token& t = tokens_[i];
            if (t.type == Token::Type::Symbol && t.text == "(") depth++;
            if (t.type == Token::Type::Symbol && t.text == ")" && --depth < 0) return 0;
            if (depth || t.type != Token::Type::Name) continue;
            const bool open = t.text == "int" && tokens_[i + 1].text == "_";
            const bool named = open && tokens_[i + 2].text == "(" && tokens_[i + 3].type == Token::Type::Name && tokens_[i + 4].text == "=";
            if (open && !named) integrals++;
            if (t.text == "d" && tokens_[i + 1].type == Token::Type::Name && integrals-- == 0) return i;
        }
        return 0;
    }

    // sum_(n=1)^N body    sum(n=1, N, body)    int_0^1 body dt    int(t=0, 1, body)
    NodePtr loop(const std::string& name) {
        const char op = name == "sum" ? '+' : name == "prod" ? '*' : name == "int" ? 'S' : 'L';
        const std::string help = op == 'S' ? "Write the limits, and dt at the end" : "Write a letter with its first value below, such as n = 1, and the last value above";
        const int saved = absDepth_;
        absDepth_ = 0;
        NodePtr first, last, body;
        std::string variable;
        auto inside = [&](auto parse) {
            bound.push_back(variable);
            NodePtr n = parse();
            bound.pop_back();
            return n;
        };
        if (accept("(")) {
            variable = index();
            if (!accept("=") && !accept(",")) throw ExpressionError(help);
            first = sum();
            if (!accept(",")) throw ExpressionError(help);
            last = sum();
            if (!accept(",")) throw ExpressionError(help);
            body = inside([&] { return sum(); });
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
        } else {
            if (!accept("_")) throw ExpressionError(help);
            const bool named = is("(") && tokens_[position + 1].type == Token::Type::Name &&
                               tokens_[position + 2].type == Token::Type::Symbol && tokens_[position + 2].text == "=";
            if (named) {
                position++;
                variable = index();
                position++;
                first = sum();
                if (!accept(")")) throw ExpressionError("A closing ) is missing");
            } else if (op == 'S') {
                first = limit();
            } else {
                throw ExpressionError(help);
            }
            if (!accept("^")) throw ExpressionError(help);
            last = limit();
            if (!named) {
                const size_t start = position, end = differential();
                if (!end) throw ExpressionError("Write dt at the end, or the letter of your variable");
                tokens_[end].type = Token::Type::Symbol;   // so the body ends here
                position = end + 1;
                variable = index();
                position = start;
                body = inside([&] { return sum(); });
                if (position != end) throw ExpressionError("Unexpected \"" + peek().text + "\"");
                position = end + 2;
            } else {
                body = inside([&] { return product(); });
            }
        }
        absDepth_ = saved;
        auto n = std::make_shared<Node>();
        n->type = Node::Type::Loop; n->op = op; n->name = variable; n->args = {first, last, body};
        return n;
    }

    NodePtr builtinCall(std::string name) {
        NodePtr exponent;
        if (accept("^")) {  // sin^2(x), and sin^-1(x) as the inverse
            const bool braces = accept("("), negative = accept("-");
            const Token t = peek();
            if (t.type != Token::Type::Number) throw ExpressionError("Write a number after " + name + "^");
            position++;
            if (braces && !accept(")")) throw ExpressionError("Write only a number after " + name + "^");
            if (negative && t.value == 1 && (name == "sin" || name == "cos" || name == "tan")) name = "a" + name;
            else exponent = number(negative ? -t.value : t.value);
        }
        NodePtr base;                               // log_2(8)
        if (name == "log" && accept("_")) base = primary();
        std::vector<NodePtr> args;
        if (is("(")) {
            args = arguments();
        } else if (startsFactor() || is("-")) {  // sin 2x
            NodePtr n = is("-") ? unary() : power();
            // Like in Desmos, sin 2 pi x and sin 2 * x take everything up to the next function
            auto continues = [&](size_t i) {
                const Token& t = tokens_[i];
                return t.type == Token::Type::Number || (t.type == Token::Type::Name && !findBuiltin(t.text) && !isLoop(t.text)) ||
                       (t.type == Token::Type::Symbol && t.text == "(");
            };
            for (;;) {
                if (is("*") && continues(position + 1)) position++;
                else if (!continues(position)) break;
                n = binary('*', n, power());
            }
            args = {n};
        } else {
            throw ExpressionError("Write what goes inside " + name + "( )");
        }
        if (base) args.push_back(base);
        const Builtin* b = findBuiltin(name);
        const int count = (int)args.size();
        if (count < b->minArgs || count > b->maxArgs)
            throw ExpressionError(name + " needs " + std::to_string(b->minArgs) + (b->minArgs == 1 ? " value" : " values"));
        const auto among = [&](std::initializer_list<const char*> names) {
            return std::find(names.begin(), names.end(), name) != names.end();
        };
        if (options_.degrees && among({"sin", "cos", "tan", "sec", "csc", "cot"})) args[0] = binary('*', args[0], number(PI / 180));
        NodePtr call = makeCall(b, args);
        if (options_.degrees && among({"asin", "acos", "atan", "arcsin", "arccos", "arctan", "arg"}))
            call = binary('*', call, number(180 / PI));
        return exponent ? binary('^', call, exponent) : call;
    }
};

bool isReserved(const std::string& name) {
    return name == "x" || name == "y" || name == "z" || name == "e" || name == "pi" || name == "j";
}

// Checks the tokens "f ( x , y ) =". Returns the position after "=", or 0.
size_t readHeader(const std::vector<Token>& t, const MathOptions& options, std::string& name, std::vector<std::string>& params) {
    auto symbol = [&](size_t i, const char* s) { return t[i].type == Token::Type::Symbol && t[i].text == s; };
    auto isName = [&](size_t i) { return t[i].type == Token::Type::Name && !findBuiltin(t[i].text) && !isLoop(t[i].text); };
    if (!isName(0) || isReserved(t[0].text) || (options.alsoI && t[0].text == "i") || !symbol(1, "(")) return 0;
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

NodePtr callBuiltin(const std::string& name, const NodePtr& argument) { return makeCall(findBuiltin(name), {argument}); }

bool functionHeader(const std::string& text, std::string& name, std::vector<std::string>& params,
                    const MathOptions& options) {
    try { return readHeader(tokenize(text), options, name, params) != 0; }
    catch (const ExpressionError&) { return false; }
}

Statement parseStatement(const std::string& text, const std::set<std::string>& functions, const MathOptions& options) {
    const std::vector<Token> tokens = tokenize(text);
    Statement s;
    Parser parser(tokens, functions, options);
    const std::string imaginary = tokens[0].text;
    if ((imaginary == "j" || (options.alsoI && imaginary == "i")) && tokens.size() > 1 && (tokens[1].text == "=" || tokens[1].text == "(") &&
        text.find('=') != std::string::npos)
        throw ExpressionError(imaginary + " is the imaginary unit. Use another letter");

    if (const size_t start = readHeader(tokens, options, s.defines, s.params)) {
        if (std::set<std::string>(s.params.begin(), s.params.end()).size() != s.params.size())
            throw ExpressionError("The variables of a function must have different names");
        for (const std::string& p : s.params)
            if (p == "e" || p == "pi" || p == "j") throw ExpressionError(p + " is a constant, use another name");
        parser.position = start;
        parser.bound = s.params;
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

void collectVariables(const NodePtr& node, std::set<std::string>& variables, const Functions* functions) {
    auto addWithout = [&](const NodePtr& body, const std::vector<std::string>& names) {
        std::set<std::string> inner;
        collectVariables(body, inner, functions);
        for (const std::string& name : names) inner.erase(name);
        variables.insert(inner.begin(), inner.end());
    };
    if (node->type == Node::Type::Variable) variables.insert(node->name);
    if (node->type == Node::Type::Loop) {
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

// ---------------------------------------------------------------- Processor

namespace {

const char* const STEM_ERROR = "stem must be alone in its line";
const char* const LIMITS_ERROR = "The limits must be real numbers";

Complex toComplex(const Value& v) { return {v.re, v.im + 0.0}; }
Value fromComplex(const Complex& c) { return {c.real(), c.imag()}; }
bool isInteger(double v) { return std::fabs(v) < 1e15 && v == std::floor(v); }

// The real number, also when a complex calculation gave a real result
double onlyReal(const Value& v, const std::string& error) {
    if (v.complex && std::fabs(v.im) > 1e-12 * std::fabs(v.re)) throw ExpressionError(error);
    return v.re;
}

double twoValues(const char* name, double a, double b) {
    const std::string f = name;
    if (f == "min") return std::min(a, b);
    if (f == "max") return std::max(a, b);
    if (f == "mod") return a - b * std::floor(a / b);
    if (f == "log") return std::log(a) / std::log(b);
    return std::atan2(a, b);
}

Value power(const Value& a, const Value& b) {
    if (!a.complex && !b.complex) {
        const double r = std::pow(a.re, b.re);
        if (!std::isnan(r) || std::isnan(a.re) || std::isnan(b.re)) return r;
        const double size = std::pow(-a.re, b.re);      // (-1)^0.5 = j
        const double quarter = std::fmod(b.re, 2) * 2;  // exact for square roots
        if (quarter == std::floor(quarter)) return Value(0, std::fabs(quarter) == 1 ? size * quarter : -size * quarter / 3);
        return Value(size * std::cos(PI * b.re), size * std::sin(PI * b.re));
    }
    if (!b.complex && isInteger(b.re) && std::fabs(b.re) <= 64) {   // exact: i^2 = -1
        Complex r = 1;
        for (int i = 0; i < (int)std::fabs(b.re); i++) r *= toComplex(a);
        return fromComplex(b.re < 0 ? 1.0 / r : r);
    }
    if (a.re == E && a.im == 0) return fromComplex(std::exp(toComplex(b)));
    if (a.re == 0 && a.im == 0) return Value(b.re == 0 && b.im == 0 ? 1 : 0, 0);
    return fromComplex(std::exp(toComplex(b) * logarithm(toComplex(a))));
}

Value arithmetic(char op, const Value& a, const Value& b) {
    const bool complex = a.complex || b.complex;
    switch (op) {
    case '+': return complex ? Value(a.re + b.re, a.im + b.im) : Value(a.re + b.re);
    case '-': return complex ? Value(a.re - b.re, a.im - b.im) : Value(a.re - b.re);
    case '*': return complex ? Value(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re) : Value(a.re * b.re);
    case '/':
        if (!complex) return a.re / b.re;
        if (!b.complex) return {a.re / b.re, a.im / b.re};
        return fromComplex(toComplex(a) / toComplex(b));
    default: return power(a, b);
    }
}

// Text that is equal only for equal expressions
void describe(const NodePtr& n, std::string& out) {
    char value[40];
    std::snprintf(value, sizeof value, "%d%c%.17g", (int)n->type, n->op ? n->op : ' ', n->value);
    out += value + n->name + "(";
    for (const NodePtr& a : n->args) { describe(a, out); out += ','; }
    out += ')';
}

using Remembered = std::map<std::vector<double>, Value>;

// Calculates with the processor. The names are replaced by positions first, because
// a Fourier coefficient evaluates the same expression thousands of times.
class Evaluator {
public:
    Evaluator(const Values& constants, const Functions& functions) : constants_(constants), functions_(functions), stack_(20000) {}

    // index: name with a value from outside, or empty
    Value eval(const NodePtr& n, const std::string& index = "", double value = 0) {
        Scope& scope = roots_[{n.get(), index}];
        if (!scope.body) {
            if (!index.empty()) scope.names.push_back(index);
            scope.size = scope.names.size();
            scope.body = compile(n, scope);
        }
        stack_[0] = value;
        size_ = scope.size;
        return run(*scope.body, stack_.data());
    }

    double limit(const NodePtr& n) {
        return onlyReal(eval(n), LIMITS_ERROR);
    }

private:
    struct Scope;
    struct Step {
        Node::Type type = Node::Type::Number;
        char op = 0;
        int builtin = -1;
        size_t slot = 0;                       // Variable, and the index of a Loop
        Value value;                           // Number
        std::vector<std::unique_ptr<Step>> args;
        Scope* function = nullptr;             // UserCall
        NodePtr node;                          // integral
        std::vector<size_t> locals;            // integral: names that change its value
        std::shared_ptr<Remembered> known;     // integral
    };
    using StepPtr = std::unique_ptr<Step>;
    struct Scope {                             // a function, with the positions of its names
        std::vector<std::string> names;        // the ones visible at this point
        size_t size = 0;
        StepPtr body;
    };

    const Values& constants_;
    const Functions& functions_;
    std::vector<Value> stack_;
    size_t size_ = 0;
    long steps_ = 0;
    std::map<std::pair<const Node*, std::string>, Scope> roots_;
    std::map<std::string, Scope> compiled_;

    StepPtr compile(const NodePtr& n, Scope& scope) {
        auto s = std::make_unique<Step>();
        s->type = n->type; s->op = n->op; s->builtin = n->builtin; s->value = n->value;
        switch (n->type) {
        case Node::Type::Number: return s;
        case Node::Type::Imaginary: s->type = Node::Type::Number; s->value = {0, 1}; return s;
        case Node::Type::Variable: {
            for (size_t i = scope.names.size(); i-- > 0;)
                if (scope.names[i] == n->name) { s->slot = i; return s; }
            const auto it = constants_.find(n->name);
            s->type = Node::Type::Number;
            s->value = it == constants_.end() ? Value(NOT_A_NUMBER) : it->second;
            return s;
        }
        case Node::Type::Loop:
            if (n->op == 'L') throw ExpressionError(STEM_ERROR);
            s->args.push_back(compile(n->args[0], scope));
            s->args.push_back(compile(n->args[1], scope));
            if (n->op == 'S') remember(n, scope, *s);
            s->slot = scope.names.size();
            scope.names.push_back(n->name);
            scope.size = std::max(scope.size, scope.names.size());
            s->args.push_back(compile(n->args[2], scope));
            scope.names.pop_back();
            return s;
        case Node::Type::UserCall: {
            const auto f = functions_.find(n->name);
            if (f == functions_.end() || !f->second.body || f->second.params.size() != n->args.size()) {
                s->type = Node::Type::Number; s->value = NOT_A_NUMBER;
                return s;
            }
            const auto [it, isNew] = compiled_.try_emplace(n->name);
            s->function = &it->second;
            if (isNew) {
                it->second.names = f->second.params;
                it->second.size = f->second.params.size();
                it->second.body = compile(f->second.body, it->second);
            }
            break;
        }
        case Node::Type::Binary:
            if (n->op == '^' && n->args[0]->type == Node::Type::Number && n->args[0]->value == E) {
                s->type = Node::Type::Call; s->builtin = (int)(findBuiltin("exp") - BUILTINS);
                s->args.push_back(compile(n->args[1], scope));
                break;
            }
            break;
        default: break;
        }
        if (s->args.empty()) for (const NodePtr& a : n->args) s->args.push_back(compile(a, scope));
        // An operation between constants is done only once
        const bool constant = std::all_of(s->args.begin(), s->args.end(), [](const StepPtr& a) { return a->type == Node::Type::Number; });
        if (constant && s->type != Node::Type::UserCall) {
            s->value = run(*s, stack_.data());
            s->type = Node::Type::Number;
            s->args.clear();
        }
        return s;
    }

    Value run(const Step& s, Value* base) {
        if (++steps_ > 60000000) throw ExpressionError("This takes too long to calculate. Use fewer terms");
        switch (s.type) {
        case Node::Type::Variable: return base[s.slot];
        case Node::Type::Negate: {
            const Value a = run(*s.args[0], base);
            return a.complex ? Value(-a.re, -a.im) : Value(-a.re);
        }
        case Node::Type::Binary: {
            const Value a = run(*s.args[0], base);
            return arithmetic(s.op, a, run(*s.args[1], base));
        }
        case Node::Type::Call: {
            const Builtin& b = BUILTINS[s.builtin];
            const Value a = run(*s.args[0], base);
            if (s.args.size() == 2) {
                const Value second = run(*s.args[1], base);
                const std::string error = b.name + std::string(" does not accept complex numbers");
                if (std::strcmp(b.name, "log") == 0) {
                    const Complex r = logarithm(toComplex(a)) / logarithm(toComplex(second));
                    return !a.complex && !second.complex && a.re >= 0 && second.re >= 0 ? twoValues(b.name, a.re, second.re) : fromComplex(r);
                }
                return twoValues(b.name, onlyReal(a, error), onlyReal(second, error));
            }
            if (!a.complex) {
                const double r = b.real(a.re);
                if (!std::isnan(r) || std::isnan(a.re) || !b.complex) return r;   // sqrt(-1) continues
            }
            if (!b.complex) return b.real(onlyReal(a, b.name + std::string(" does not accept complex numbers")));
            const Complex r = b.complex(toComplex(a));
            return b.realResult ? Value(r.real()) : fromComplex(r);
        }
        case Node::Type::UserCall: {
            // The names of the function go after the ones of the function that calls it
            const size_t before = size_;
            Value* const inner = base + before;
            if (inner + s.function->size + 1 > stack_.data() + stack_.size()) return NOT_A_NUMBER;
            Value values[8];
            if (s.args.size() > 8) throw ExpressionError("This function has too many variables");
            for (size_t i = 0; i < s.args.size(); i++) values[i] = run(*s.args[i], base);
            std::copy(values, values + s.args.size(), inner);
            size_ = s.function->size;
            const Value v = run(*s.function->body, inner);
            size_ = before;
            return v;
        }
        case Node::Type::Loop: return s.op == 'S' ? integral(s, base) : sum(s, base);
        default: return s.value;
        }
    }

    double limit(const Step& s, Value* base) {
        return onlyReal(run(s, base), LIMITS_ERROR);
    }

    Value sum(const Step& s, Value* base) {
        const double first = std::floor(limit(*s.args[0], base) + 0.5), last = std::floor(limit(*s.args[1], base) + 0.5);
        if (std::isnan(first) || std::isnan(last)) return NOT_A_NUMBER;
        if (last - first > 1e6) throw ExpressionError("This sum has too many terms");
        Value total = s.op == '+' ? 0 : 1;
        for (double k = first; k <= last; k++) {
            base[s.slot] = k;
            total = arithmetic(s.op, total, run(*s.args[2], base));
        }
        return total;
    }

    // The value of an integral depends on the local names that it uses, which are the key,
    // and on the constants and functions, which are in the description. So it is kept
    // between frames: moving N does not calculate the previous coefficients again.
    void remember(const NodePtr& n, const Scope& scope, Step& s) {
        static std::map<std::string, std::shared_ptr<Remembered>> all;
        std::string text;
        describe(n, text);
        std::set<std::string> own, names, called, locals;
        collectVariables(n, own);
        for (const std::string& name : own)
            for (size_t i = scope.names.size(); i-- > 0;)
                if (scope.names[i] == name) { s.locals.push_back(i); locals.insert(name); break; }
        std::vector<NodePtr> pending{n};
        auto addConstants = [&](const NodePtr& body, const std::set<std::string>& without) {
            std::set<std::string> v;
            collectVariables(body, v);
            for (const std::string& name : v) if (!without.count(name)) names.insert(name);
        };
        addConstants(n, locals);
        while (!pending.empty()) {
            std::set<std::string> functions;
            collectFunctions(pending.back(), functions);
            pending.pop_back();
            for (const std::string& name : functions) {
                const auto f = functions_.find(name);
                if (f == functions_.end() || !f->second.body || !called.insert(name).second) continue;
                text += ";" + name;
                for (const std::string& p : f->second.params) text += "," + p;
                text += "=";
                describe(f->second.body, text);
                addConstants(f->second.body, {f->second.params.begin(), f->second.params.end()});
                pending.push_back(f->second.body);
            }
        }
        for (const std::string& name : names) {
            const auto it = constants_.find(name);
            char value[80] = "";
            if (it != constants_.end()) std::snprintf(value, sizeof value, "%.17g %.17g %d", it->second.re, it->second.im, it->second.complex);
            text += ";" + name + "=" + value;
        }
        for (const std::string& name : locals) text += ";local " + name;
        if (all.size() > 300) all.clear();
        std::shared_ptr<Remembered>& known = all[text];
        if (!known) known = std::make_shared<Remembered>();
        s.known = known;
    }

    Value integral(const Step& s, Value* base) {
        const double from = limit(*s.args[0], base), to = limit(*s.args[1], base);
        std::vector<double> key{from, to};
        for (const size_t slot : s.locals) key.insert(key.end(), {base[slot].re, base[slot].im, (double)base[slot].complex});
        const auto it = s.known->find(key);
        if (it != s.known->end()) return it->second;
        const Value v = integrate(s, from, to, base);
        if (s.known->size() > 20000) s.known->clear();
        return (*s.known)[key] = v;
    }

    // Adaptive Gauss-Kronrod: divides the pieces with the largest error, such as those with a jump
    Value integrate(const Step& s, double from, double to, Value* base) {
        if (!std::isfinite(from) || !std::isfinite(to)) return NOT_A_NUMBER;
        static const double X[8] = {0.9914553711208126, 0.9491079123427585, 0.8648644233597691, 0.7415311855993944,
                                    0.5860872354676911, 0.4058451513773972, 0.2077849550078985, 0};
        static const double K[8] = {0.0229353220105292, 0.0630920926299786, 0.1047900103222502, 0.1406532597155259,
                                    0.1690047266392679, 0.1903505780647854, 0.2044329400752989, 0.2094821410847278};
        static const double G[4] = {0.1294849661688697, 0.2797053914892767, 0.3818300505051189, 0.4179591836734694};
        struct Part {
            double a, b, error, size; Complex value;
            bool operator<(const Part& other) const { return error < other.error; }
        };
        bool complex = false;
        auto part = [&](double a, double b) {
            const double c = 0.5 * (a + b), h = 0.5 * (b - a);
            Complex kronrod = 0, gauss = 0;
            double size = 0;
            for (int i = 0; i < 8; i++)
                for (int side = -1; side <= (i == 7 ? -1 : 1); side += 2) {
                    base[s.slot] = c + side * h * X[i];
                    const Value v = run(*s.args[2], base);
                    complex = complex || v.complex;
                    kronrod += K[i] * toComplex(v);
                    if (i % 2) gauss += G[i / 2] * toComplex(v);
                    size += K[i] * std::abs(toComplex(v));
                }
            // Difference between both rules, corrected as in QUADPACK because Kronrod is much better
            double error = std::abs(kronrod - gauss);
            if (size > 0) error = std::min(error, size * std::pow(200 * error / size, 1.5));
            return Part{a, b, error * std::fabs(h), std::fabs(size * h), kronrod * h};
        };
        std::priority_queue<Part> parts;
        Complex total = 0;
        double error = 0, size = 0;
        auto add = [&](const Part& p, double sign) { total += sign * p.value; error += sign * p.error; size += sign * p.size; };
        const int START = 16;
        for (int i = 0; i < START; i++) {
            const Part p = part(from + (to - from) * i / START, from + (to - from) * (i + 1) / START);
            add(p, 1);
            parts.push(p);
        }
        while (error > 1e-9 * size && parts.size() < 600) {
            const Part p = parts.top();
            const double middle = 0.5 * (p.a + p.b);
            if (middle == p.a || middle == p.b) break;
            parts.pop();
            add(p, -1);
            for (const Part& half : {part(p.a, middle), part(middle, p.b)}) { add(half, 1); parts.push(half); }
        }
        // What is left after two halves cancel is rounding: without this, arg(0) would be random
        double re = total.real(), im = total.imag();
        if (std::fabs(re) < 1e-9 * size) re = 0;
        if (std::fabs(im) < 1e-9 * size) im = 0;
        return complex ? Value(re, im) : Value(re);
    }
};

} // namespace

Value compute(const NodePtr& node, const Values& values, const Functions& functions) {
    return Evaluator(values, functions).eval(node);
}

double evaluate(const NodePtr& node, const Values& values, const Functions& functions) {
    try {
        const Value v = compute(node, values, functions);
        return onlyReal(v, "");
    } catch (const ExpressionError&) {
        return NOT_A_NUMBER;
    }
}

// ------------------------------------------------------------ Graphics card

namespace {

class Emitter {
public:
    // Partial: complex only because a real function left its domain, such as sqrt(x) with x < 0
    enum Type { Real, Partial, Full };
    struct Code { std::string text; Type type = Real; double terms = 0; bool complex() const { return type != Real; } };
    struct Local { Type type = Real; bool integer = false; };
    using Locals = std::map<std::string, Local>;

    Emitter(const Values& constants, const Functions& functions, const MathOptions& options)
        : constants_(constants), functions_(functions), options_(options), evaluator_(constants, functions) {}

    std::set<std::string> uniforms;
    std::string prototypes, bodies;
    std::vector<std::vector<float>> tables;

    Code emit(const NodePtr& n, const Locals& locals) {
        Code table;
        if (calculated(n, locals, table)) return table;
        switch (n->type) {
        case Node::Type::Number: return {literal(n->value)};
        case Node::Type::Imaginary: return {"vec2(0.0, 1.0)", Full};
        case Node::Type::Variable: {
            const auto it = locals.find(n->name);
            if (it != locals.end()) return {"v_" + n->name, it->second.type};
            uniforms.insert(n->name);
            const auto constant = constants_.find(n->name);
            return {"u_" + n->name, constant != constants_.end() && constant->second.complex ? Full : Real};
        }
        case Node::Type::Negate: {
            const Code a = emit(n->args[0], locals);
            return {"(-" + a.text + ")", a.type, a.terms};
        }
        case Node::Type::Binary: return arithmetic(*n, locals);
        case Node::Type::Call: return call(*n, locals);
        case Node::Type::UserCall: return userCall(*n, locals);
        case Node::Type::Loop: return loop(*n, locals);
        }
        return {"0.0"};
    }

private:
    const Values& constants_;
    const Functions& functions_;
    const MathOptions& options_;
    Evaluator evaluator_;
    std::map<std::string, Code> instances_;              // functions already written, for each type of values
    struct Index { std::string name; double first; int count; };
    std::vector<Index> indices_;                         // sums around with limits that do not depend on x
    int loops_ = 0;

    static std::string literal(double value) {
        char text[64];
        // Numbers larger than a GPU float would not compile
        std::snprintf(text, sizeof text, "%.9g", std::min(value, 3e38));
        std::string s = text;
        if (s.find_first_of(".e") == std::string::npos) s += ".0";
        return s;
    }
    static std::string asComplex(const Code& c) { return c.complex() ? c.text : "vec2(" + c.text + ", 0.0)"; }
    static const char* typeName(Type type) { return type != Real ? "vec2" : "float"; }

    static bool integer(const NodePtr& n, const Locals& locals) {
        if (n->type == Node::Type::Number) return isInteger(n->value);
        if (n->type == Node::Type::Variable) { const auto it = locals.find(n->name); return it != locals.end() && it->second.integer; }
        if (n->type == Node::Type::Negate || (n->type == Node::Type::Binary && std::strchr("+-*", n->op)))
            return std::all_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return integer(a, locals); });
        return false;
    }

    // True when the value is surely real and not negative, so its root needs no complex numbers
    bool notNegative(const NodePtr& n, const Locals& locals) const {
        auto both = [&] { return notNegative(n->args[0], locals) && notNegative(n->args[1], locals); };
        switch (n->type) {
        case Node::Type::Number: return n->value >= 0;
        case Node::Type::Variable: {
            const auto it = constants_.find(n->name);
            return !locals.count(n->name) && it != constants_.end() && !it->second.complex && it->second.re >= 0;
        }
        case Node::Type::Binary:
            if (n->op == '^') {
                const NodePtr& power = n->args[1];
                if (notNegative(n->args[0], locals)) return true;
                return power->type == Node::Type::Number && isInteger(power->value / 2);
            }
            return n->op != '-' && both();
        case Node::Type::Call: return n->name == "abs";
        default: return false;
        }
    }

    bool hasLoop(const NodePtr& n) const {
        if (n->type == Node::Type::Loop) return true;
        if (n->type == Node::Type::UserCall) {
            const auto f = functions_.find(n->name);
            if (f != functions_.end() && f->second.body && hasLoop(f->second.body)) return true;
        }
        return std::any_of(n->args.begin(), n->args.end(), [&](const NodePtr& a) { return hasLoop(a); });
    }

    // Sums and integrals that only depend on constants, or also on the index of one sum
    bool calculated(const NodePtr& n, const Locals& locals, Code& out) {
        if (n->type == Node::Type::Number || n->type == Node::Type::Variable || !hasLoop(n)) return false;
        std::set<std::string> names;
        collectVariables(n, names);
        std::string local;
        for (const std::string& name : names)
            if (locals.count(name)) { if (!local.empty()) return false; local = name; }
        Index index{"", 0, 1};
        if (!local.empty()) {
            const auto it = std::find_if(indices_.rbegin(), indices_.rend(), [&](const Index& i) { return i.name == local; });
            if (it == indices_.rend() || it->count < 0) return false;
            index = *it;
        }
        std::vector<float> row{(float)index.first, 0};
        for (int k = 0; k < index.count; k++) {
            const Value v = evaluator_.eval(n, local, index.first + k);
            if (v.complex && v.im != 0) out.type = Full;
            row.push_back((float)v.re);
            row.push_back((float)v.im);
        }
        out.text = "m_table(" + std::to_string(tables.size()) + ", " + (local.empty() ? "0.0" : "v_" + local) + ")" + (out.complex() ? "" : ".x");
        tables.push_back(row);
        return true;
    }

    Code arithmetic(const Node& n, const Locals& locals) {
        const Code a = emit(n.args[0], locals), b = emit(n.args[1], locals);
        const double terms = a.terms + b.terms;
        const Type type = std::max(a.type, b.type);
        const NodePtr &base = n.args[0], &power = n.args[1];
        if (n.op == '^') {
            if (base->type == Node::Type::Number && base->value == E)
                return {(b.complex() ? "c_exp(" : "exp(") + b.text + ")", type, terms};
            const bool small = power->type == Node::Type::Number && isInteger(power->value) && power->value >= 1 && power->value <= 4;
            if (type == Real && small) return {"m_pow" + std::to_string((int)power->value) + "(" + a.text + ")", Real, terms};
            if (type == Real) {
                const bool real = integer(power, locals) || notNegative(base, locals);
                return {(real ? "m_pow(" : "r_pow(") + a.text + ", " + b.text + ")", real ? Real : Partial, terms};
            }
            if (small && power->value == 2) return {"c_square(" + a.text + ")", type, terms};
            return {"c_pow(" + asComplex(a) + ", " + b.text + ")", type, terms};
        }
        if (n.op == '*' && a.complex() && b.complex()) return {"c_mul(" + a.text + ", " + b.text + ")", type, terms};
        if (n.op == '/' && b.complex()) return {"c_div(" + asComplex(a) + ", " + b.text + ")", type, terms};
        if ((n.op == '+' || n.op == '-') && type != Real) return {"(" + asComplex(a) + " " + n.op + " " + asComplex(b) + ")", type, terms};
        return {"(" + a.text + " " + n.op + " " + b.text + ")", type, terms};
    }

    // For the functions that only accept real numbers
    static Code onlyReal(const Code& a, const std::string& function) {
        if (a.type == Full) throw ExpressionError(function + " does not accept complex numbers");
        return a.type == Real ? a : Code{"c_real(" + a.text + ")", Real, a.terms};
    }

    Code call(const Node& n, const Locals& locals) {
        const Builtin& b = BUILTINS[n.builtin];
        const Code first = emit(n.args[0], locals);
        if (n.args.size() == 2) {
            const Code second = emit(n.args[1], locals);
            const double terms = first.terms + second.terms;
            if (n.name == "log" && (first.complex() || second.complex() || !notNegative(n.args[0], locals) || !notNegative(n.args[1], locals)))
                return {"c_div(c_ln(" + asComplex(first) + "), c_ln(" + asComplex(second) + "))", std::max({first.type, second.type, Partial}), terms};
            return {b.glsl + ("(" + onlyReal(first, n.name).text) + ", " + onlyReal(second, n.name).text + ")", Real, terms};
        }
        if (!first.complex()) {
            const bool root = n.name == "sqrt" || n.name == "ln" || n.name == "log";
            const bool arc = n.name == "asin" || n.name == "arcsin" || n.name == "acos" || n.name == "arccos";
            if (arc || (root && !notNegative(n.args[0], locals))) return {b.glslComplex + ("(vec2(" + first.text + ", 0.0))"), Partial, first.terms};
        }
        if (!b.glslComplex) return {b.glsl + ("(" + onlyReal(first, n.name).text + ")"), Real, first.terms};
        return {(first.complex() ? b.glslComplex : b.glsl) + ("(" + first.text + ")"), b.realResult ? Real : first.type, first.terms};
    }

    void define(const std::string& header, const std::string& body) {
        prototypes += header + ";\n";
        bodies += header + " { " + body + " }\n";
    }

    Code userCall(const Node& n, const Locals& locals) {
        const UserFunction& f = functions_.at(n.name);
        std::string name = "f_" + n.name, values, params, types;
        double terms = 0;
        Locals inner;
        for (size_t i = 0; i < n.args.size(); i++) {
            const Code a = emit(n.args[i], locals);
            terms += a.terms;
            const bool whole = a.type == Real && integer(n.args[i], locals);
            inner[f.params[i]] = {a.type, whole};
            types += whole ? 'i' : "rpc"[a.type];
            values += (i ? ", " : "") + a.text;
            params += (i ? ", " : "") + std::string(typeName(a.type)) + " v_" + f.params[i];
        }
        if (types.find_first_not_of('r') != std::string::npos) name += "_" + types;
        auto instance = instances_.find(name);
        if (instance == instances_.end()) {
            std::vector<Index> outside;
            outside.swap(indices_);                      // the function does not see the sums around the call
            const Code body = emit(f.body, inner);
            outside.swap(indices_);
            define(std::string(typeName(body.type)) + " " + name + "(" + params + ")", "return " + body.text + ";");
            instance = instances_.emplace(name, body).first;
        }
        return {name + "(" + values + ")", instance->second.type, terms + instance->second.terms};
    }

    Code loop(const Node& n, const Locals& locals) {
        if (n.op == 'L') throw ExpressionError(STEM_ERROR);
        Code first = emit(n.args[0], locals), last = emit(n.args[1], locals);
        if (first.type == Full || last.type == Full) throw ExpressionError(LIMITS_ERROR);
        first = onlyReal(first, n.name);
        last = onlyReal(last, n.name);

        // Number of terms, when it does not depend on x
        Index index{n.name, 0, -1};
        std::set<std::string> names;
        collectVariables(n.args[0], names);
        collectVariables(n.args[1], names);
        const bool known = std::none_of(names.begin(), names.end(), [&](const std::string& s) { return locals.count(s) != 0; });
        double count = n.op == 'S' ? 200 : options_.maxTerms;
        if (known && n.op != 'S') {
            index.first = std::floor(evaluator_.limit(n.args[0]) + 0.5);
            count = std::max(0.0, std::floor(evaluator_.limit(n.args[1]) + 0.5) - index.first + 1);
            if (count > options_.maxTerms) {
                char text[160];
                std::snprintf(text, sizeof text, "This sum has %.0f terms and the maximum is %d. You can change it in Settings", count, options_.maxTerms);
                throw ExpressionError(text);
            }
            if (std::isnan(count)) count = 0;
            index.count = (int)count;
        }
        Locals inner = locals;
        inner[n.name] = {Real, n.op != 'S'};
        indices_.push_back(index);
        const Code body = emit(n.args[2], inner);
        indices_.pop_back();

        const std::string name = "s_" + std::to_string(loops_++), type = typeName(body.type), variable = "v_" + n.name;
        std::string params = "float first, float last", values = first.text + ", " + last.text;
        for (const auto& [local, information] : locals) {
            if (local == n.name) continue;
            params += std::string(", ") + typeName(information.type) + " v_" + local;
            values += ", v_" + local;
        }
        std::string code = type + " total = " + type + (n.op == '*' ? (body.complex() ? "(1.0, 0.0)" : "(1.0)") : "(0.0)") + ";\n";
        if (n.op == 'S') {
            code += "    float h = 0.5 * (last - first) / 40.0;\n"
                    "    for (int k = 0; k < 40; k++) for (int j = 0; j < 5; j++) {\n"
                    "        float " + variable + " = first + h * (float(2 * k + 1) + G_X[j]);\n"
                    "        total += G_W[j] * " + body.text + ";\n    }\n    return total * h;";
        } else {
            code += "    first = m_round(first);\n    float count = m_round(last) - first + 1.0;\n"
                    "    if (!(count <= " + literal(options_.maxTerms) + ")) return " + type + "(m_nan());\n"
                    "    for (int k = 0; float(k) < count; k++) {\n"
                    "        float " + variable + " = first + float(k);\n        " +
                    (n.op == '+' ? "total += " + body.text : body.complex() ? "total = c_mul(total, " + body.text + ")" : "total *= " + body.text) +
                    ";\n    }\n    return total;";
        }
        define(type + " " + name + "(" + params + ")", code);
        return {name + "(" + values + ")", body.type, first.terms + last.terms + count * std::max(1.0, body.terms)};
    }
};

} // namespace

ShaderCode toGLSL(const NodePtr& node, const Values& constants, const Functions& functions,
                  const MathOptions& options, const std::string& projection) {
    Emitter emitter(constants, functions, options);
    Emitter::Code code = emitter.emit(node, {{"x", {}}, {"y", {}}, {"z", {}}});
    ShaderCode out;
    out.complex = code.type == Emitter::Full;
    if (code.type == Emitter::Partial) code.text = "c_real(" + code.text + ")";
    if (out.complex) {
        if (projection.empty()) throw ExpressionError("Both sides must be real. Use abs( ), arg( ), re( ) or im( )");
        code.text = findBuiltin(projection)->glslComplex + ("(" + code.text + ")");
    }
    for (const std::string& name : emitter.uniforms) {
        const auto it = constants.find(name);
        out.source += std::string("uniform ") + (it != constants.end() && it->second.complex ? "vec2" : "float") + " u_" + name + ";\n";
    }
    out.source += emitter.prototypes + emitter.bodies +
                  "float F(float v_x, float v_y, float v_z) { return " + code.text + "; }\n";
    out.uniforms = emitter.uniforms;
    out.tables = emitter.tables;
    out.terms = code.terms;
    return out;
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
float m_fact(float a) {                     // Stirling, after moving to larger numbers
    if (a < -30.0 || (a < 0.0 && a == floor(a))) return m_nan();
    float x = a + 1.0, p = 1.0;
    for (int i = 0; i < 40 && x < 7.0; i++) { p *= x; x += 1.0; }
    float r = exp((x - 0.5) * log(x) - x + 0.918938533 + 1.0 / (12.0 * x) - 1.0 / (360.0 * x * x * x)) / p;
    return a == floor(a) && r < 1e6 ? m_round(r) : r;
}

// Complex numbers are vec2(real part, imaginary part)
float m_re(float a) { return a; }
float m_im(float a) { return 0.0; }
float m_arg(float a) { return a < 0.0 ? 3.141592654 : 0.0; }
float c_re(vec2 a) { return a.x; }
float c_im(vec2 a) { return a.y; }
float c_arg(vec2 a) { return a.y == 0.0 ? (a.x < 0.0 ? 3.141592654 : 0.0) : atan(a.y, a.x); }
// The value where it is real: what a curve such as sqrt(x) can show
float c_real(vec2 a) { return abs(a.y) <= 1e-5 * abs(a.x) ? a.x : m_nan(); }
vec2 c_conj(vec2 a) { return vec2(a.x, -a.y); }
vec2 c_mul(vec2 a, vec2 b) { return vec2(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }
vec2 c_div(vec2 a, vec2 b) { return vec2(dot(a, b), a.y * b.x - a.x * b.y) / dot(b, b); }
vec2 c_exp(vec2 a) { return exp(a.x) * vec2(cos(a.y), sin(a.y)); }
vec2 c_square(vec2 a) { return vec2(a.x * a.x - a.y * a.y, 2.0 * a.x * a.y); }
vec2 c_ln(vec2 a) { return a == vec2(0.0) ? vec2(m_nan(), 0.0) : vec2(log(length(a)), c_arg(a)); }
vec2 c_log(vec2 a) { return c_ln(a) / 2.302585093; }
vec2 c_sqrt(vec2 a) {
    if (a.y == 0.0) return a.x >= 0.0 ? vec2(sqrt(a.x), 0.0) : vec2(0.0, sqrt(-a.x));
    float s = sqrt(0.5 * (length(a) + abs(a.x)));
    if (s == 0.0) return vec2(0.0);
    return a.x >= 0.0 ? vec2(s, 0.5 * a.y / s) : vec2(0.5 * abs(a.y) / s, a.y < 0.0 ? -s : s);
}
vec2 c_pow(vec2 a, vec2 b) { return a == vec2(0.0) ? vec2(b == vec2(0.0) ? 1.0 : 0.0, 0.0) : c_exp(c_mul(b, c_ln(a))); }
vec2 r_pow(float a, float b) {              // of real numbers, also when the result is complex
    if (a >= 0.0 || b == floor(b)) return vec2(m_pow(a, b), 0.0);
    return pow(-a, b) * vec2(cos(3.141592654 * b), sin(3.141592654 * b));
}
vec2 c_pow(vec2 a, float b) { return a.y == 0.0 ? r_pow(a.x, b) : c_pow(a, vec2(b, 0.0)); }
vec2 c_sinh(vec2 a) { return vec2(sinh(a.x) * cos(a.y), cosh(a.x) * sin(a.y)); }
vec2 c_cosh(vec2 a) { return vec2(cosh(a.x) * cos(a.y), sinh(a.x) * sin(a.y)); }
vec2 c_tanh(vec2 a) { return c_div(c_sinh(a), c_cosh(a)); }
vec2 c_sin(vec2 a) { return vec2(sin(a.x) * cosh(a.y), cos(a.x) * sinh(a.y)); }
vec2 c_cos(vec2 a) { return vec2(cos(a.x) * cosh(a.y), -sin(a.x) * sinh(a.y)); }
vec2 c_tan(vec2 a) { return c_div(c_sin(a), c_cos(a)); }
vec2 c_sec(vec2 a) { return c_div(vec2(1.0, 0.0), c_cos(a)); }
vec2 c_csc(vec2 a) { return c_div(vec2(1.0, 0.0), c_sin(a)); }
vec2 c_cot(vec2 a) { return c_div(c_cos(a), c_sin(a)); }
vec2 c_asin(vec2 a) {
    if (a.y == 0.0 && abs(a.x) <= 1.0) return vec2(asin(a.x), 0.0);
    vec2 r = c_ln(vec2(-a.y, a.x) + c_sqrt(vec2(1.0, 0.0) - c_square(a)));
    return vec2(r.y, -r.x);
}
vec2 c_acos(vec2 a) { return a.y == 0.0 && abs(a.x) <= 1.0 ? vec2(acos(a.x), 0.0) : vec2(1.570796327, 0.0) - c_asin(a); }
vec2 c_atan(vec2 a) {
    vec2 r = c_ln(vec2(1.0 + a.y, -a.x)) - c_ln(vec2(1.0 - a.y, a.x));
    return 0.5 * vec2(-r.y, r.x);
}

// Values that do not depend on x, y or z, such as Fourier coefficients: the processor
// calculates them once. Each row has the first index and then one value for each index.
uniform sampler2D u_tables;
vec2 m_table(int row, float n) {
    float first = texelFetch(u_tables, ivec2(0, row), 0).x;
    return texelFetch(u_tables, ivec2(1 + int(m_round(n - first)), row), 0).xy;
}

// Points and weights of Gauss-Legendre for the integrals
const float G_X[5] = float[5](-0.906179846, -0.538469310, 0.0, 0.538469310, 0.906179846);
const float G_W[5] = float[5](0.236926885, 0.478628670, 0.568888889, 0.478628670, 0.236926885);
)";
