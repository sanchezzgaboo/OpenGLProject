// The text that the user writes, or its LaTeX, becomes a tree. Three steps: normalize changes LaTeX into plain signs, tokenize
// separates numbers, names and signs, and Parser reads them with one function for each level: sums, products, powers, atoms
#include "language/builtins.h"
#include "language/units.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <sstream>

using namespace language;

namespace {

struct Token {
    enum class Type { Number, Name, Symbol, End };
    Type type = Type::End;
    double value = 0;
    std::string text;
};

void replaceAll(std::string& s, const std::string& from, const std::string& to) {
    for (size_t p = 0; (p = s.find(from, p)) != std::string::npos; p += to.size()) s.replace(p, from.size(), to);
}

// LaTeX to the names and signs that the parser reads
std::string normalize(const std::string& text) {
    static const std::pair<const char*, const char*> table[] = {
        {"\\{", "\x01"}, {"\\}", "\x02"},     // conditions, see Parser::conditions
        {"\\longrightarrow", "\x04"}, {"\\rightarrow", "\x04"}, {"\\to", "\x04"}, {"->", "\x04"},                     // of a limit
        {"\\left|", " abs("}, {"\\right|", ")"}, {"\\left", ""}, {"\\right", ""}, {"\\cdot", "*"}, {"\\times", "\x03"},
        {"\\begin{bmatrix}", "["}, {"\\end{bmatrix}", "]"}, {"\\begin{pmatrix}", "["}, {"\\end{pmatrix}", "]"}, {"\\\\", ";"}, {"&", ","}, {"\\partial", " d"},
        {"\\leq", "<="}, {"\\geq", ">="}, {"\\le", "<="}, {"\\ge", ">="}, {"\\dfrac", " frac"}, {"\\tfrac", " frac"},
        {"\\varphi", "\\phi"}, {"\\varepsilon", "\\epsilon"}, {"\\vartheta", "\\theta"}, {"\\,", " "}, {"\\;", " "}, {"\\", " "},
    };
    std::string s = symbolsToLatex(text);
    for (const std::string name : {"\\operatorname{", "\\mathrm{"})
        for (size_t p = 0; (p = s.find(name, p)) != std::string::npos;) {
            s.replace(p, name.size(), " ");
            if (const size_t end = s.find('}', p); end != std::string::npos) s.erase(end, 1);
        }
    for (const auto& [from, to] : table) replaceAll(s, from, to);
    // The other braces are groups, such as x^{2}. In plain text x^2{0<x<5}, what is inside tells the difference
    std::vector<size_t> open;
    std::vector<bool> condition;
    char before = 0;
    for (size_t i = 0; i < s.size(); i++) {
        const char c = s[i];
        if (c == '{' || c == '(' || c == '\x01') { open.push_back(i); condition.push_back(false); if (c == '{' && (before == '_' || before == '^')) open.back() = std::string::npos; }
        else if ((c == '}' || c == ')' || c == '\x02') && !open.empty()) {
            if (c == '}' && condition.back() && open.back() != std::string::npos && s[open.back()] == '{') { s[open.back()] = '\x01'; s[i] = '\x02'; }
            open.pop_back(); condition.pop_back();
        } else if ((c == '<' || c == '>' || c == ':' || c == '=') && !open.empty()) condition.back() = true;
        if (c != ' ') before = c;
    }
    return s;
}

} // namespace

const std::vector<std::string> GREEK_LETTERS = {"pi", "theta", "alpha", "beta", "gamma", "delta", "epsilon", "lambda",
                                                "mu", "rho", "sigma", "tau", "phi", "omega", "Delta", "Omega", "zeta", "psi", "kappa"};

// Characters that people paste from other programs
std::string symbolsToLatex(std::string s) {
    static const char* const letters[] = {"\xCF\x80", "\xCE\xB8", "\xCE\xB1", "\xCE\xB2", "\xCE\xB3", "\xCE\xB4", "\xCE\xB5", "\xCE\xBB",
                                          "\xCE\xBC", "\xCF\x81", "\xCF\x83", "\xCF\x84", "\xCF\x86", "\xCF\x89", "\xCE\x94", "\xCE\xA9", "\xCE\xB6", "\xCF\x88", "\xCE\xBA"};
    static const std::pair<const char*, const char*> table[] = {
        {"\xC2\xB2", "^2"}, {"\xC2\xB3", "^3"}, {"\xC2\xB7", "*"}, {"\xE2\x8B\x85", "*"}, {"\xC3\x97", "\\times "}, {"\xC3\xB7", "/"},
        {"\xE2\x88\x92", "-"}, {"\xE2\x89\xA4", "<="}, {"\xE2\x89\xA5", ">="}, {"\xE2\x88\x9A", "\\sqrt "}, {"\xE2\x88\x91", "\\sum "},
        {"\xCE\xA3", "\\sum "}, {"\xE2\x88\x8F", "\\prod "}, {"\xE2\x88\xAB", "\\int "}, {"\xE2\x88\x9E", "\\infty "}, {"\xC2\xB5", "\\mu "}, {"\xE2\x84\xA6", "\\Omega "}, {"\xC2\xB0" "C", " degC "}, {"\xC2\xB0" "F", " degF "}, {"\xC2\xB0", " deg "}, {"\xCF\x95", "\\phi "},
        {"\xE2\x88\x87", "\\nabla "}, {"\xE2\x88\x82", "\\partial "}, {"\xE2\x88\xAC", "\\iint "}, {"\xE2\x88\xAD", "\\iiint "}, {"\xE2\x88\xAE", "\\oint "}, {"\xE2\x88\xAF", "\\oiint "}, {"\xE2\x86\x92", "\\to "},
    };
    for (size_t i = 0; i < GREEK_LETTERS.size(); i++) replaceAll(s, letters[i], "\\" + GREEK_LETTERS[i] + " ");
    for (const auto& [from, to] : table) replaceAll(s, from, to);
    return s;
}

namespace {

bool isGreek(const std::string& name) { return std::find(GREEK_LETTERS.begin(), GREEK_LETTERS.end(), name) != GREEK_LETTERS.end(); }

std::vector<Token> tokenize(const std::string& input, const MathOptions* options = nullptr) {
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
        } else if (size_t next = i; options && options->units && isLetter(c) && [&] {
            const std::vector<std::string> units = unitsAt(s, i, next);
            if (const size_t after = s.find_first_not_of(' ', next); out.empty() && after != std::string::npos && s[after] == '=') return false;      // V = 12 V
            // The m of 1/2 m v^2 is the one of its line. mm is always a unit, and N m written as Nm only when they are not two letters
            if (const std::string word = knownWord(s, i); word.size() > 1 && word != "mu" && !(units.size() == 1 && units[0] == word)) return false;       // sin is not s in
            if (units.empty() || (options->units == 1 && std::all_of(units.begin(), units.end(), [&](const std::string& u) { return options->letters && options->letters->count(u) != 0; }))) return false;
            if (units.size() > 1 && options->units == 1 && std::any_of(units.begin(), units.end(), [&](const std::string& u) { return options->letters && options->letters->count(u) != 0; })) return false;
            if (options->units == 2 && !out.empty() && out.back().text == "*" && options->letters && options->letters->count(units[0])) return false;
            if (units.size() == 1 && units[0].size() > 1 && options->letters && options->letters->count(units[0])) return false;
            // kg m of m kg/(m^2): together inside of a denominator, as (N m)
            for (const std::string& u : units) { Token one; one.type = Token::Type::Name; one.text = "\"" + u; out.push_back(one); }
            return true;
        }()) {
            i = next;
            continue;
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
        } else if (c == '.' && i + 1 < s.size() && s[i + 1] >= 'x' && s[i + 1] <= 'z') {      // v.x
            t.type = Token::Type::Symbol;
            t.text = s[i++];
        } else if (std::string("+-*/^(),|=<>_{}[]!:;'\x01\x02\x03\x04").find(c) != std::string::npos) {
            t.type = Token::Type::Symbol;
            t.text = std::string(1, c == '{' ? '(' : c == '}' ? ')' : c == '\x01' ? '{' : c == '\x02' ? '}' : c);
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
    std::vector<std::string> own;              // only the ones of the function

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
    const Token& token(size_t i) const { return tokens_[std::min(i, tokens_.size() - 1)]; }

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

    // {0 < x < 5} is 1 where it is true and undefined in the rest, so it hides part of a graph.
    // {x < 0: -x, x < 2: 5, 3} takes the first value whose condition is true, or the last one
    NodePtr conditions() {
        struct Allow { bool& now; const bool before; ~Allow() { now = before; } } allow{infinite_, infinite_};
        infinite_ = true;                          // such as {-infty < t < infty}, all the curve
        if (accept("}")) return number(1);
        const int saved = absDepth_;
        absDepth_ = 0;
        std::vector<std::pair<NodePtr, NodePtr>> cases;
        NodePtr otherwise = number(NOT_A_NUMBER);
        for (bool more = true; more;) {
            NodePtr left = sum(), condition;
            while (const char op = comparison()) {
                const NodePtr right = sum();
                const NodePtr one = make(Node::Type::Compare, "", {left, right}, op);
                condition = condition ? make(Node::Type::Compare, "", {condition, one}, '&') : one;
                left = right;
            }
            if (!condition) {
                if (cases.empty() || is(":")) throw ExpressionError("Write a condition inside { }, such as 0 < x < 5");
                if (is(",")) throw ExpressionError("Only the last value inside { } can have no condition");
                otherwise = left;
                break;
            }
            cases.push_back({condition, accept(":") ? sum() : number(1)});
            more = accept(",");
        }
        absDepth_ = saved;
        if (!accept("}")) throw ExpressionError("A closing } is missing");
        for (size_t i = cases.size(); i-- > 0;) otherwise = make(Node::Type::Choose, "", {cases[i].first, cases[i].second, otherwise});
        return otherwise;
    }

private:
    std::vector<Token> tokens_;
    const std::set<std::string>& functions_;
    const MathOptions& options_;
    int absDepth_ = 0, depth_ = 0, transforms_ = 0;
    struct Odes { std::set<std::string> functions; std::string time; };
    Odes* odes_ = nullptr;                     // inside of dsolve( )
    bool infinite_ = false;                    // infinity can be written here

    // laplace(f(t)), laplace(f), or with the variables: laplace(f(t), t, s). The last one can be any expression.
    // residue(f(z), z, place)
    NodePtr transform(const std::string& name) {
        const std::string help = name == "residue" ? "Write residue(f(z), z = a), with the place a of the pole" : "Write " + name + "(f), or " + name + (name.compare(0, 3, "inv") == 0 ? "(F(s), s, t)" : "(f(t), t, s)") + " with your variables";
        if (!accept("(")) throw ExpressionError(help);
        const int saved = absDepth_;
        absDepth_ = 0;
        transforms_++;
        NodePtr body = sum(), target;
        transforms_--;
        std::string from;
        if (accept(",")) {
            if (peek().type != Token::Type::Name) throw ExpressionError(help);
            from = index();
            if (accept(",") || (name == "residue" && accept("="))) target = sum();
        }
        absDepth_ = saved;
        if (!accept(")")) throw ExpressionError(peek().type == Token::Type::End ? "A closing ) is missing" : help);
        const bool laplace = name.find("laplace") != std::string::npos, back = name[0] == 'i';
        if (from.empty()) {                            // the usual letters
            std::set<std::string> names;
            collectVariables(body, names);
            const std::vector<std::string> usual = name == "residue" ? std::vector<std::string>{"z", "s", "w", "x"} : !back ? std::vector<std::string>{"t", "x", "tau", "u"}
                                                 : laplace ? std::vector<std::string>{"s", "p", "z", "x"} : std::vector<std::string>{"w", "omega", "f", "k", "s", "x"};
            for (const std::string& n : usual) if (from.empty() && names.count(n)) from = n;
            if (from.empty()) from = usual[0];
        }
        if (!target) {
            if (name == "residue") throw ExpressionError(help);
            // One inside another uses the usual letter: invlaplace(laplace(f)) goes through s
            target = make(Node::Type::Variable, own.size() == 1 && !transforms_ ? own[0] : back ? "t" : laplace ? "s" : "w", {});
        }
        if (body->type == Node::Type::Reference) body = make(Node::Type::UserCall, body->name, {make(Node::Type::Variable, from, {})});
        return make(Node::Type::Transform, from, {target, number(0), body}, name == "residue" ? 'R' : laplace ? (back ? 'l' : 'L') : back ? 'f' : 'F');
    }

    // oint_(|z - a| = r) f(z) dz. Null when it is not a circle
    NodePtr aroundCircle(const NodePtr& region, const NodePtr& body, const std::string& z) {
        if (!region || region->type != Node::Type::Compare || region->op != '=') return nullptr;
        for (const int i : {0, 1}) {
            const NodePtr& u = region->args[i];
            if (u->type != Node::Type::Call || u->name != "abs") continue;
            const auto at = [&](double v) { return renamed(u->args[0], {{z, number(v)}}); };
            const NodePtr start = at(0), slope = binary('-', at(1), start);
            const NodePtr center = binary('/', make(Node::Type::Negate, "", {start}), slope), radius = binary('/', region->args[1 - i], makeCall(findBuiltin("abs"), {slope}));
            return make(Node::Type::Transform, z, {center, radius, body}, 'O');
        }
        return nullptr;
    }

    // True when the next token can start a factor, so 2x means 2*x
    bool startsFactor() const {
        const Token& t = peek();
        if (t.type == Token::Type::Number || t.type == Token::Type::Name) return true;
        return is("(") || is("{") || is("[") || (is("|") && absDepth_ == 0);
    }

    NodePtr product() {
        NodePtr left = unary();
        for (;;) {
            if (accept("*")) left = binary('*', left, unary());
            else if (accept("\x03")) left = make(Node::Type::Binary, "x", {left, unary()}, '*');     // of two vectors, see vectors.cpp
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
        for (;;) {
            if (accept("!")) base = makeCall(findBuiltin("fact"), {base});
            else if (accept("'")) base = make(Node::Type::Operation, "adjoint", {base});           // A' as in MATLAB
            else if (is("_") && tokens_[position + 1].text == "(") {                               // A_{1,2}
                position++;
                std::vector<NodePtr> args = arguments();
                args.insert(args.begin(), base);
                base = make(Node::Type::Operation, "cell", args);
            } else if (is(".") && peek().type == Token::Type::Symbol) {                            // v.x
                position++;
                base = make(Node::Type::Operation, "cell", {base, number(tokens_[position++].text[0] - 'x' + 1)});
            } else break;
        }
        if (accept("^")) return binary('^', base, unary());
        return base;
    }

    NodePtr primary() {
        const Token t = peek();
        if (t.type == Token::Type::Number) {
            position++;
            const NodePtr n = number(t.value);
            if (t.text.size() < 17) return n;
            auto all = std::make_shared<Node>(*n);     // digits(...) also uses the ones that do not fit in 16
            all->name = t.text;
            return all;
        }
        if (accept("(")) {
            const int saved = absDepth_;
            absDepth_ = 0;
            NodePtr n = sum();
            if (is(",")) {                                     // the vector (a, b)
                std::vector<NodePtr> cells{n};
                while (accept(",")) cells.push_back(sum());
                const double rows = (double)cells.size();
                n = makeNode(Node::Type::Matrix, "", cells, 'v', rows);
            }
            absDepth_ = saved;
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
            return n;
        }
        if (accept("[")) {                                     // [1, 2; 3, 4]
            const int saved = absDepth_;
            absDepth_ = 0;
            std::vector<NodePtr> cells;
            size_t rows = 0, cols = 0;
            do {
                size_t count = 0;
                if (rows && is("]")) break;
                do { cells.push_back(sum()); count++; } while (accept(","));
                if (rows++ && count != cols) throw ExpressionError("All the rows of a matrix need the same number of values");
                cols = count;
            } while (accept(";"));
            absDepth_ = saved;
            if (!accept("]")) throw ExpressionError("A closing ] is missing");
            return makeNode(Node::Type::Matrix, "", cells, 0, (double)rows);
        }
        if (accept("{")) return conditions();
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
            if (odes_ && !isBound) {                   // y'', y'(0), d/dt y and dy/dt
                size_t after = position - 1;
                std::string f, time;
                const int order = ratio(after, f, time);
                if (order) position = after; else if (odes_->functions.count(t.text)) f = t.text;
                if (!f.empty()) {
                    std::string name = f + std::string(order, '\'');
                    while (accept("'")) name += '\'';
                    if (is("(")) return make(Node::Type::UserCall, name, arguments());
                    return make(Node::Type::Variable, name, {});
                }
            }
            if (isLoop(t.text)) return loop(t.text);
            if (!isBound) if (const NodePtr n = derivative()) return n;
            if (t.text == "frac") {
                NodePtr top = group();
                return binary('/', top, group());
            }
            if (t.text == "sqrt" && accept("[")) {     // the root of order n
                NodePtr order = sum();
                if (!accept("]")) throw ExpressionError("A closing ] is missing");
                return nthRoot(order, group());
            }
            if (t.text == "nabla") return nabla();
            if (t.text == "binom" && is("(")) {        // binom(n, k), and \binom{n}{k} of LaTeX
                std::vector<NodePtr> args = arguments();
                if (args.size() == 1 && is("(")) args.push_back(arguments()[0]);
                if (args.size() != 2) throw ExpressionError("binom needs 2 values: binom(n, k) is how many groups of k there are in n things");
                return makeCall(findBuiltin("binom"), args);
            }
            if (t.text == "dsolve" && is("(")) return differentialEquations();
            if (t.text == "assume" && is("(")) throw ExpressionError("assume must be alone in its line, such as assume(n, integer)");
            if ((t.text == "lagrange" || t.text == "extrema" || t.text == "solve" || t.text == "series" || t.text == "steps" || t.text == "fit") && is("(")) return extremes(t.text == "extrema" ? "lagrange" : t.text.c_str());
            if (t.text == "laplace" || t.text == "invlaplace" || t.text == "fourier" || t.text == "invfourier" || t.text == "residue") return transform(t.text);
            if (isVectorWord(t.text)) {
                std::vector<NodePtr> args = is("(") ? arguments() : std::vector<NodePtr>{power()};
                return evaluated(make(Node::Type::Operation, t.text == "eig" ? "eigenvalues" : t.text, args));
            }
            if (wordOfFunction(t.text) || (t.text == "zeta" && is("(") && !isBound && !functions_.count(t.text) && !options_.zetaIsLetter)) return builtinCall(t.text);
            if (t.text == "delta" && !isBound && !functions_.count(t.text) && !options_.deltaIsLetter) {
                if (is("(")) return builtinCall("dirac");
                if (accept("[")) {
                    const NodePtr n = sum();
                    if (!accept("]")) throw ExpressionError("Write only one number in delta[ ]");
                    return makeCall(findBuiltin("kronecker"), {n});
                }
            }
            if (isBound) return make(Node::Type::Variable, t.text, {});
            if (functions_.count(t.text) && is("("))
                return make(Node::Type::UserCall, t.text, arguments());
            if (functions_.count(t.text) && is("'")) {  // f'(x)
                int order = 0;
                while (accept("'")) order++;
                if (!is("(")) throw ExpressionError("Write " + t.text + "'(x)");
                auto n = std::make_shared<Node>();
                n->type = Node::Type::Derivative; n->name = "'"; n->value = order;
                n->args = {make(Node::Type::UserCall, t.text, arguments())};
                return n;
            }
            if (functions_.count(t.text)) return make(Node::Type::Reference, t.text, {});
            if (t.text == "pi") return number(PI);
            if (t.text == "e") return number(E);
            if (t.text == "infty" || t.text == "infinity") {
                if (!infinite_) throw ExpressionError("Infinity can only be an end of an integral or of a sum, or the place of a limit");
                return number(INFINITY);
            }
            if (t.text == "j" || (options_.alsoI && t.text == "i")) return make(Node::Type::Imaginary, "", {});
            return make(Node::Type::Variable, t.text, {});
        }
        if (t.type == Token::Type::End) throw ExpressionError("The expression is not finished");
        if (t.text == ")" || t.text == "]" || t.text == "}" || t.text == ",") throw ExpressionError("Something is missing. Fill the empty space");
        throw ExpressionError("Unexpected \"" + t.text + "\"");
    }

    // dy/dt, d/dt y and their fractions, from the word at i, which goes to the end of it. The order, or 0 when it is another thing
    int ratio(size_t& i, std::string& f, std::string& time) const {
        size_t p = i;
        const auto symbol = [&](const char* s) { if (tokens_[p].type != Token::Type::Symbol || tokens_[p].text != s) return false; p++; return true; };
        const auto name = [&](std::string* to) { if (tokens_[p].type != Token::Type::Name || wordOfFunction(tokens_[p].text)) return false; if (to) *to = tokens_[p].text; p++; return true; };
        const auto d = [&] { if (tokens_[p].type != Token::Type::Name || tokens_[p].text != "d") return false; p++; return true; };
        const auto power = [&](int& n) { if (!symbol("^")) return true; const bool b = symbol("("); if (tokens_[p].type != Token::Type::Number) return false; n = (int)tokens_[p++].value; return !b || symbol(")"); };
        int above = 1, below = 1;
        f.clear();
        const bool fraction = tokens_[p].type == Token::Type::Name && tokens_[p].text == "frac";
        if (fraction) { p++; if (!symbol("(")) return 0; }
        if (!d() || !power(above)) return 0;
        name(&f);
        if (!(fraction ? symbol(")") && symbol("(") : symbol("/")) || !d() || !name(&time) || !power(below) || below != above || above < 1 || above > 8) return 0;
        if (fraction && !symbol(")")) return 0;
        if (f.empty()) { const bool b = symbol("("); if (!name(&f) || (b && !symbol(")"))) return 0; }
        i = p;
        return above;
    }

    // dsolve(y'' + y = sin(t), y(0) = 1, y'(0) = 0). The functions are the letters with a prime, or the ones of dy/dt. They become
    // letters such as y'', and their values are y''(0)
    NodePtr differentialEquations() {
        Odes odes;
        int depth = 0;
        for (size_t i = position; tokens_[i].type != Token::Type::End; i++) {
            const Token& t = tokens_[i];
            if (t.type == Token::Type::Symbol) { if (t.text == "(") depth++; else if (t.text == ")" && --depth == 0) break; continue; }
            if (t.type != Token::Type::Name) continue;
            size_t after = i;
            std::string f, time;
            if (ratio(after, f, time)) { odes.functions.insert(f); odes.time = time; } else if (tokens_[i + 1].type == Token::Type::Symbol && tokens_[i + 1].text == "'" && !wordOfFunction(t.text)) odes.functions.insert(t.text);
        }
        if (odes.functions.empty()) throw ExpressionError("dsolve needs an equation with a derivative, such as dsolve(y'' + y = 0, y(0) = 1, y'(0) = 0)");
        struct Inside { Odes*& now; Odes* before; ~Inside() { now = before; } } inside{odes_, odes_};
        odes_ = &odes;
        NodePtr all = extremes("dsolve");
        std::vector<NodePtr> args = all->args;
        if (odes.time.empty() && own.size() == 1 && !odes.functions.count(own[0])) odes.time = own[0];       // f(x) = dsolve(...)
        std::string names;
        for (const std::string& f : odes.functions) names += (names.empty() ? "" : ",") + f;
        auto n = std::make_shared<Node>();
        n->type = Node::Type::Operation; n->name = "dsolve"; n->args = args;
        // At the end, the names of the functions and of the time
        n->args.push_back(make(Node::Type::Variable, names, {}));
        n->args.push_back(make(Node::Type::Variable, odes.time.empty() ? "?" : odes.time, {}));
        return n;
    }

    // lagrange(f, g = c, h < d)
    // lagrange(f, g = c) and solve(f = g, x)
    NodePtr extremes(const char* name) {
        accept("(");
        const int saved = absDepth_;
        absDepth_ = 0;
        std::vector<NodePtr> args;
        do {
            struct Allow { bool& now; const bool before; ~Allow() { now = before; } } allow{infinite_, infinite_};
            infinite_ = infinite_ || !std::strcmp(name, "series");         // series(f, x = infinity)
            NodePtr left = sum(), all;
            while (const char op = comparison()) {
                const NodePtr right = sum(), one = make(Node::Type::Compare, "", {left, right}, op);
                all = all ? make(Node::Type::Compare, "", {all, one}, '&') : one;
                left = right;
            }
            args.push_back(all ? all : left);
        } while (accept(","));
        absDepth_ = saved;
        if (!accept(")")) throw ExpressionError("A closing ) is missing");
        return make(Node::Type::Operation, name, args);
    }

    // grad(f)(1, 2)
    NodePtr evaluated(const NodePtr& operation) {
        static const std::set<std::string> fields = {"grad", "div", "curl", "laplacian", "jacobian", "hessian"};
        if (!fields.count(operation->name) || !is("(")) return operation;
        std::vector<NodePtr> args = arguments();
        args.insert(args.begin(), operation);
        return make(Node::Type::Operation, "at", args);
    }
    // After the symbol: grad f, div F with a dot, curl F with a cross, and laplacian f with a 2
    NodePtr nabla() {
        std::string name = "grad";
        if (accept("*")) name = "div";
        else if (accept("\x03")) name = "curl";
        else if (accept("^")) {
            const bool braces = accept("(");
            if (peek().type != Token::Type::Number || tokens_[position++].value != 2 || (braces && !accept(")"))) throw ExpressionError("After this symbol only the exponent 2 can be used");
            name = "laplacian";
        }
        const NodePtr f = power();
        // The operation goes first: in \nabla f(1, 2) those are the values of the gradient
        if (f->type == Node::Type::UserCall) {
            std::vector<NodePtr> args = f->args;
            args.insert(args.begin(), make(Node::Type::Operation, name, {make(Node::Type::Reference, f->name, {})}));
            return make(Node::Type::Operation, "at", args);
        }
        return evaluated(make(Node::Type::Operation, name, {f}));
    }

    // An integral over a curve, a surface or a region: int_C F * dr, iint_(x^2 + y^2 < 4) f dA. False when it has limits
    bool overRegion(const std::string& name) const {
        if (!isIntegral(name)) return false;
        if (name != "int") return true;
        if (!is("_")) return false;
        size_t i = position + 1;
        if (tokens_[i].text == "(") {
            bool condition = false;
            int depth = 0;
            for (;; i++) {
                const Token& t = tokens_[i];
                if (t.type == Token::Type::End) return false;
                if (t.type != Token::Type::Symbol) continue;
                if (t.text == "(" || t.text == "{") depth++;
                if (t.text == "<" || t.text == ">" || t.text == "<=" || t.text == ">=") condition = true;
                if ((t.text == ")" || t.text == "}") && --depth == 0) break;
            }
            if (!condition && !(i == position + 3 && tokens_[position + 2].type == Token::Type::Name)) return false;
        } else if (tokens_[i].type != Token::Type::Name) return false;
        // With nothing above. The editor always writes that place
        const auto& next = tokens_[i + 1];
        return next.text != "^" || (tokens_[i + 2].text == "(" && tokens_[i + 3].text == ")");
    }
    NodePtr regionIntegral(const std::string& name) {
        const int saved = absDepth_;
        absDepth_ = 0;
        const std::string help = name == "int" || name == "oint" ? "Write the curve below, and dr, ds or dn at the end" : name == "iiint" ? "Write the region below, and dV at the end" : "Write the surface or the region below, and dS or dA at the end";
        if (!accept("_")) throw ExpressionError(help);
        NodePtr region;
        const bool group = accept("("), set = accept("{");
        if (!group && !set) {
            if (peek().type != Token::Type::Name) throw ExpressionError(help);
            region = make(Node::Type::Variable, tokens_[position++].text, {});       // S (x, y, z) is not a function here
        } else if (group && !set && peek().type == Token::Type::Name && tokens_[position + 1].text == ")") region = make(Node::Type::Variable, tokens_[position++].text, {});
        else {                                         // x^2 + y^2 < 4, z > 0
            for (bool more = true; more;) {
                NodePtr left = sum();
                bool some = false;
                while (const char op = comparison()) {
                    const NodePtr right = sum(), one = make(Node::Type::Compare, "", {left, right}, op);
                    region = region ? make(Node::Type::Compare, "", {region, one}, '&') : one;
                    left = right;
                    some = true;
                }
                if (!some) throw ExpressionError(help);
                more = accept(",");
            }
            if (set && !accept("}")) throw ExpressionError("A closing } is missing");
        }
        if (group && !accept(")")) throw ExpressionError("A closing ) is missing");
        if (accept("^")) { accept("("); if (!accept(")")) throw ExpressionError(help); }
        const size_t start = position, end = differential();
        if (!end) throw ExpressionError(help);
        std::string letter = tokens_[end + 1].text;
        size_t after = end + 2;
        std::string all = letter;
        while (tokens_[after].text == "d" && tokens_[after + 1].type == Token::Type::Name && letter.size() == 1 && letter[0] >= 'x') { all += tokens_[after + 1].text; after += 2; }    // dx dy
        if (all.size() > 1) letter = all.size() == 2 ? "A" : "V";
        const bool complex = (name == "int" || name == "oint") && letter.size() == 1 && !std::strchr("rsnSAV", letter[0]);
        if (letter.size() != 1 || (!complex && !std::strchr("rsnSAV", letter[0]))) throw ExpressionError(help);
        tokens_[end].type = Token::Type::Symbol;       // so the body ends here
        if (end > start && (tokens_[end - 1].text == "*")) { tokens_[end - 1].type = Token::Type::Symbol; tokens_[end - 1].text = ";"; }
        const NodePtr body = position == end ? number(1) : sum();
        if (position != end && !(position == end - 1 && is(";"))) throw ExpressionError("Unexpected \"" + peek().text + "\"");
        position = after;
        absDepth_ = saved;
        if (complex) {
            if (const NodePtr circle = name == "oint" ? aroundCircle(region, body, letter) : nullptr) return circle;
            if (region->type == Node::Type::Compare) throw ExpressionError("Write a circle, such as oint_(|z| = 2) f(z) dz, or the name of a curve C = (x(t), y(t))");
        }
        return make(Node::Type::Operation, name, {region, body}, letter[0]);
    }

    // d/dx of what follows, also d^2/dx^2. It is written as \frac{d}{dx} or as d/dx, and the first word was read.
    // Null when it is another thing
    NodePtr derivative() {
        const size_t start = position;
        const auto giveUp = [&]() -> NodePtr { position = start; return nullptr; };
        const auto name = [&](const char* text) { if (peek().type != Token::Type::Name || (text && peek().text != text)) return false; position++; return true; };
        const auto order = [&](double& n) {
            if (!accept("^")) return true;
            const bool braces = accept("(");
            if (peek().type != Token::Type::Number) return false;
            n = tokens_[position++].value;
            return !braces || accept(")");
        };
        const bool fraction = tokens_[position - 1].text == "frac";
        double n = 1, again = 1;
        if (fraction) { if (!accept("(") || !name("d")) return giveUp(); }
        else if (tokens_[position - 1].text != "d") return nullptr;
        if (!order(n) || (fraction && !accept(")")) || !(fraction ? accept("(") : accept("/")) || !name("d")) return giveUp();
        const std::string variable = peek().text;
        if (!name(nullptr) || wordOfFunction(variable) || isLoop(variable) || variable == "e" || variable == "pi") return giveUp();
        if (!order(again) || again != n || (fraction && !accept(")"))) return giveUp();
        if (n < 1 || n > 10 || n != std::floor(n)) throw ExpressionError("The order of a derivative is a number from 1 to 10");
        if (atEnd()) throw ExpressionError("Write a function after the derivative");
        auto r = std::make_shared<Node>();
        r->type = Node::Type::Derivative; r->name = variable; r->value = n; r->args = {product()};
        return r;
    }

    // The comparison at this position, or 0
    char comparison() {
        for (const auto& [text, op] : {std::pair{"<", '<'}, {">", '>'}, {"<=", 'L'}, {">=", 'G'}, {"=", '='}}) if (accept(text)) return op;
        return 0;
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
        if (t.type != Token::Type::Name || wordOfFunction(t.text) || isLoop(t.text) || t.text == "e" || t.text == "pi")
            throw ExpressionError("Write a letter for the index, such as n");
        position++;
        return t.text;
    }

    // -N, 10 or (2N + 1)
    NodePtr limit() {
        if (accept("-")) return make(Node::Type::Negate, "", {primary()});
        return primary();
    }

    // int(t=0, 1, body)
    bool listed(size_t i) const {
        return tokens_[i].text == "(" && tokens_[i + 1].type == Token::Type::Name && tokens_[i + 2].type == Token::Type::Symbol && (tokens_[i + 2].text == "=" || tokens_[i + 2].text == ",");
    }

    // Position of the d of "dt" that closes this integral, or 0
    size_t differential() const {
        int depth = 0, integrals = 0;
        for (size_t i = position; tokens_[i].type != Token::Type::End; i++) {
            const Token& t = tokens_[i];
            if (t.type == Token::Type::Symbol && (t.text == "(" || t.text == "{" || t.text == "[")) depth++;
            if (t.type == Token::Type::Symbol && (t.text == ")" || t.text == "}" || t.text == "]") && --depth < 0) return 0;
            if (depth || t.type != Token::Type::Name) continue;
            const bool open = isIntegral(t.text) && !listed(i + 1);
            const bool named = open && tokens_[i + 2].text == "(" && tokens_[i + 3].type == Token::Type::Name && tokens_[i + 4].text == "=";
            if (open && !named) integrals++;
            if (t.text == "d" && tokens_[i + 1].type == Token::Type::Name && integrals-- == 0) return i;
        }
        return 0;
    }

    // lim_(x->0) f    lim_(x->0^+) f    lim_(x->0-) f    lim(x->0, f)
    NodePtr approach() {
        const std::string help = "Write below where the letter goes, such as x -> 0, x -> 0^+ or x -> infty, and then the function";
        const bool below = accept("_");
        if (!accept("(")) throw ExpressionError(help);
        if (is("(") && tokens_[position + 1].type == Token::Type::Name && tokens_[position + 2].text == ",") {       // lim_((x,y)->(0,0)) f
            const std::string together = "Write several letters as lim_((x, y) -> (0, 0)) and then the function";
            std::vector<NodePtr> parts, places;
            position++;
            do parts.push_back(make(Node::Type::Variable, index(), {})); while (accept(","));
            if (!accept(")") || (!accept("\x04") && !accept("=")) || !is("(")) throw ExpressionError(together);
            places = arguments();
            if (places.size() != parts.size() || parts.size() > 3) throw ExpressionError(together);
            if (!accept(below ? ")" : ",")) throw ExpressionError(together);
            const size_t before = bound.size();
            for (const NodePtr& p : parts) bound.push_back(p->name);
            const NodePtr body = below ? product() : sum();
            bound.resize(before);
            if (!below && !accept(")")) throw ExpressionError("A closing ) is missing");
            const double count = (double)parts.size();
            parts.insert(parts.end(), places.begin(), places.end());
            parts.push_back(body);
            return makeNode(Node::Type::Operation, "limit", parts, 0, count);
        }
        const std::string variable = index();
        if (!accept("\x04") && !accept("=")) throw ExpressionError(help);
        // The side is a sign at the end: 0^+, 0^{+} or 0+
        size_t end = position;
        for (int depth = 0; tokens_[end].type != Token::Type::End; end++) {
            if (tokens_[end].type != Token::Type::Symbol) continue;
            if (tokens_[end].text == "(" || tokens_[end].text == "{") depth++;
            else if ((tokens_[end].text == ")" || tokens_[end].text == "}") && depth-- == 0) break;
            else if (tokens_[end].text == "," && !depth) break;
        }
        const auto symbol = [&](size_t i, const char* s) { return i > position && i < end && tokens_[i].type == Token::Type::Symbol && tokens_[i].text == s; };
        size_t last = end;
        if (symbol(end - 1, ")") && symbol(end - 3, "(") && symbol(end - 4, "^") && (symbol(end - 2, "+") || symbol(end - 2, "-"))) last = end - 4;
        else if (symbol(end - 1, "+") || symbol(end - 1, "-")) last = symbol(end - 2, "^") ? end - 2 : end - 1;
        const char side = last == end ? 'b' : tokens_[symbol(end - 1, ")") ? end - 2 : end - 1].text == "+" ? 'p' : 'm';
        if (last != end) { tokens_[last].type = Token::Type::Symbol; tokens_[last].text = "\x05"; }
        const bool allowed = infinite_;
        const int saved = absDepth_;
        absDepth_ = 0;
        infinite_ = true;
        const NodePtr place = sum();
        infinite_ = false;
        if (position != last) throw ExpressionError(help);
        position = end;
        bound.push_back(variable);
        NodePtr body;
        if (below) {
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
            absDepth_ = saved;
            body = product();
            // lim_(x->infty) sqrt(x^2 + x) - x: the last term also has the letter, so it is inside
            NodePtr all = body;
            size_t whole = position;
            try {
                while (tokens_[position].type == Token::Type::Symbol && (tokens_[position].text == "+" || tokens_[position].text == "-")) {
                    const char op = tokens_[position++].text[0];
                    const NodePtr term = product();
                    all = make(Node::Type::Binary, "", {all, term}, op);
                    std::set<std::string> names;
                    collectVariables(term, names);
                    if (names.count(variable)) { body = all; whole = position; }
                }
            } catch (const ExpressionError&) {}
            position = whole;
        } else {
            if (!accept(",")) throw ExpressionError(help);
            body = sum();
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
        }
        bound.pop_back();
        absDepth_ = saved;
        infinite_ = allowed;
        return make(Node::Type::Transform, variable, {place, number(0), body}, side);
    }

    // sum_(n=1)^N body    sum(n=1, N, body)    int_0^1 body dt    int(t=0, 1, body)
    NodePtr loop(const std::string& name) {
        if (name == "lim") return approach();
        if (overRegion(name)) return regionIntegral(name);
        const char op = name == "sum" ? '+' : name == "prod" ? '*' : name == "int" ? 'S' : 'L';
        const std::string help = op == 'S' ? "Write the limits, and dt at the end" : "Write a letter with its first value below, such as n = 1, and the last value above";
        const int saved = absDepth_;
        const bool allowed = infinite_;
        absDepth_ = 0;
        NodePtr first, last, body;
        const auto upTo = [&](auto parse) { infinite_ = op != 'L'; const NodePtr n = parse(); infinite_ = false; return n; };
        std::string variable;
        auto inside = [&](auto parse) {
            bound.push_back(variable);
            NodePtr n = parse();
            bound.pop_back();
            return n;
        };
        // Without limits, or with both of them empty
        const auto empty = [&] { if (!is("(") || tokens_[position + 1].text != ")") return false; position += 2; return true; };
        bool indefinite = false;
        if (op == 'S' && !is("_") && !is("^") && !listed(position)) indefinite = true;
        else if (op == 'S' && is("_") && tokens_[position + 1].text == "(" && tokens_[position + 2].text == ")") {
            position++; empty();
            if (accept("^") && !empty()) throw ExpressionError("Write both limits, or leave both empty");
            indefinite = true;
        }
        if (!indefinite && accept("(")) {
            variable = index();
            if (!accept("=") && !accept(",")) throw ExpressionError(help);
            first = upTo([&] { return sum(); });
            if (!accept(",")) throw ExpressionError(help);
            last = upTo([&] { return sum(); });
            if (!accept(",")) throw ExpressionError(help);
            body = inside([&] { return sum(); });
            if (!accept(")")) throw ExpressionError("A closing ) is missing");
        } else {
            if (!indefinite && !accept("_")) throw ExpressionError(help);
            const bool named = !indefinite && is("(") && tokens_[position + 1].type == Token::Type::Name &&
                               tokens_[position + 2].type == Token::Type::Symbol && tokens_[position + 2].text == "=";
            if (named) {
                position++;
                variable = index();
                position++;
                first = upTo([&] { return sum(); });
                if (!accept(")")) throw ExpressionError("A closing ) is missing");
            } else if (op == 'S') {
                if (!indefinite) first = upTo([&] { return limit(); });
            } else {
                throw ExpressionError(help);
            }
            if (!indefinite) {
                if (!accept("^")) throw ExpressionError(help);
                if (op == 'S' && is("(") && tokens_[position + 1].text == ")") throw ExpressionError("Write both limits, or leave both empty");
                last = upTo([&] { return limit(); });
            }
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
                absDepth_ = saved;                       // the body has no end, so in |sum_(n=1)^3 n| the last bar closes the first one
                body = inside([&] { return product(); });
            }
        }
        absDepth_ = saved;
        infinite_ = allowed;
        auto n = std::make_shared<Node>();
        if (indefinite) { n->type = Node::Type::Antiderivative; n->name = variable; n->args = {body}; return n; }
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
                return t.type == Token::Type::Number || (t.type == Token::Type::Name && !wordOfFunction(t.text) && !isLoop(t.text)) ||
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
        // min(a, b, c) = min(min(a, b), c)
        while (args.size() > 2 && (name == "min" || name == "max")) { args[0] = makeCall(b, {args[0], args[1]}); args.erase(args.begin() + 1); }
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
    auto isName = [&](size_t i) { return t[i].type == Token::Type::Name && !wordOfFunction(t[i].text) && !isLoop(t[i].text) && !isVectorWord(t[i].text) && t[i].text != "nabla"; };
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

NodePtr callBuiltin(const std::string& name, const NodePtr& argument) { return callBuiltin(name, std::vector<NodePtr>{argument}); }
NodePtr callBuiltin(const std::string& name, const std::vector<NodePtr>& arguments) { return makeCall(findBuiltin(name), arguments); }

bool functionHeader(const std::string& text, std::string& name, std::vector<std::string>& params,
                    const MathOptions& options) {
    try { return readHeader(tokenize(text), options, name, params) != 0; }
    catch (const ExpressionError&) { return false; }
}

// (a, b) or (a, b, c), and a condition after it. False when it is another thing, such as (x + 1)^2
// {0 < u < 2, 0 < v < pi}: written as cases, but each one is about another letter, so all of them are needed
static NodePtr joinedConditions(const NodePtr& n) {
    std::vector<NodePtr> all;
    std::set<std::string> known;
    for (const NodePtr* c = &n; ; c = &(*c)->args[2]) {
        const Node& node = **c;
        if (node.type == Node::Type::Number && std::isnan(node.value)) break;
        if (node.type != Node::Type::Choose || node.args[1]->type != Node::Type::Number || node.args[1]->value != 1) return n;
        std::set<std::string> names;
        collectVariables(node.args[0], names);
        for (const std::string& name : names) if (!known.insert(name).second) return n;
        all.push_back(node.args[0]);
    }
    if (all.size() < 2) return n;
    NodePtr condition = all[0];
    for (size_t i = 1; i < all.size(); i++) condition = makeNode(Node::Type::Compare, "", {condition, all[i]}, '&');
    return makeNode(Node::Type::Choose, "", {condition, number(1), number(NOT_A_NUMBER)});
}

static bool readPoint(Parser& parser, Statement& s) {
    const size_t start = parser.position;
    if (!parser.is("(")) return false;
    int depth = 0;
    bool comma = false;
    size_t end = start;
    for (;; end++) {
        const Token& t = parser.token(end);
        if (t.type == Token::Type::End) return false;
        if (t.type != Token::Type::Symbol) continue;
        if (t.text == "(" || t.text == "{" || t.text == "[") depth++;
        if ((t.text == ")" || t.text == "}" || t.text == "]") && --depth == 0) break;
        if (t.text == "," && depth == 1) comma = true;
    }
    if (!comma || (parser.token(end + 1).type != Token::Type::End && parser.token(end + 1).text != "{")) return false;
    int commas = 0, level = 0;
    for (size_t i = start; i < end; i++) {
        const Token& t = parser.token(i);
        if (t.type != Token::Type::Symbol) continue;
        level += (t.text == "(" || t.text == "{" || t.text == "[") - (t.text == ")" || t.text == "}" || t.text == "]");
        commas += t.text == "," && level == 1;
    }
    if (commas > 2) return false;                                  // a vector that is not drawn
    parser.accept("(");
    s.point = {parser.sum()};
    while (parser.accept(",")) s.point.push_back(parser.sum());
    if (!parser.accept(")")) throw ExpressionError("A closing ) is missing");
    if (s.point.size() > 3) throw ExpressionError("A point has two or three coordinates");
    while (parser.accept("{")) s.point[0] = binary('*', s.point[0], joinedConditions(parser.conditions()));
    s.lhs = s.point[0];
    return true;
}

Statement parseStatement(const std::string& text, const std::set<std::string>& functions, const MathOptions& options) {
    const std::vector<Token> tokens = tokenize(text, &options);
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
        parser.bound = parser.own = s.params;
        readPoint(parser, s) || (s.lhs = parser.sum());
    } else {
        s.params.clear();
        const bool named = tokens.size() > 3 && tokens[0].type == Token::Type::Name && !isReserved(tokens[0].text) && !wordOfFunction(tokens[0].text) && tokens[1].text == "=";
        if (named) parser.position = 2;
        if (readPoint(parser, s)) {
            if (named) s.defines = tokens[0].text;
            if (!parser.atEnd()) throw ExpressionError("Unexpected \"" + parser.peek().text + "\"");
            return s;
        }
        parser.position = 0;
        s.lhs = parser.sum();
        for (const char* r : {"=", "<=", ">=", "<", ">"})
            if (parser.accept(r)) { s.relation = r; s.rhs = parser.sum(); break; }
        // 1 < x < 3 {0 < y < 2}: the region where the largest of 1 - x and x - 3 is negative
        if (const size_t length = s.relation.size(); length && s.relation[0] != '=') {
            const char way = s.relation[0];
            const auto minus = [&](const NodePtr& a, const NodePtr& b) { return way == '<' ? binary('-', a, b) : binary('-', b, a); };
            NodePtr last = s.rhs, whole, limits;
            bool strict = length == 1;
            for (bool more = true; more;) {
                more = false;
                for (const char* r : {"<=", ">=", "<", ">"}) if (r[0] == way && parser.accept(r)) {
                    if (!whole) whole = minus(s.lhs, s.rhs);
                    NodePtr next = parser.sum();
                    strict = strict && !r[1];
                    // The restrictions of the last one are of all of it
                    while (next->type == Node::Type::Binary && next->op == '*' && next->args[1]->type == Node::Type::Choose) { limits = limits ? binary('*', limits, next->args[1]) : next->args[1]; next = next->args[0]; }
                    whole = makeCall(findBuiltin("max"), {whole, minus(last, next)});
                    last = next;
                    more = true;
                    break;
                }
            }
            if (whole) { s.lhs = limits ? binary('*', whole, limits) : whole; s.rhs = number(0); s.relation = strict ? "<" : "<="; }
        }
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

bool isEndless(const NodePtr& n) { return n->type == Node::Type::Negate ? isEndless(n->args[0]) : n->type == Node::Type::Number && std::isinf(n->value); }
