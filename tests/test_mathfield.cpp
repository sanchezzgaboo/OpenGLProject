// Tests of the formula editor. The expected results of the first part were read from the Desmos
// calculator, by typing the same keys in it.
#include "language/expression.h"
#include "document/mathfield.h"

#include <cmath>
#include <cstring>
#include <iostream>

static int failures = 0, checks = 0;

// Keys without a character: { left, } right, ~ up, @ down, # backspace
static std::string typed(const std::string& keys) {
    MathField f;
    for (const char c : keys) {
        if (c == '{') f.left();
        else if (c == '}') f.right();
        else if (c == '~') f.up();
        else if (c == '@') f.down();
        else if (c == '#') f.backspace();
        else f.type(std::string(1, c));
    }
    return f.latex();
}
static void check(const std::string& what, const std::string& got, const std::string& expected) {
    checks++;
    if (got != expected) { failures++; std::cout << "FAILED: " << what << "\n   got      " << got << "\n   expected " << expected << '\n'; }
}
static void keys(const std::string& k, const std::string& expected) { check(k, typed(k), expected); }

static double value(const std::string& text, bool& ok) {
    try {
        const Value v = compute(parseStatement(text, {"f"}).lhs, {{"x", 0.7}, {"y", 2.5}, {"N", 4}, {"n", 3}, {"w", Value(3, 4)}, {"a_1", 5}, {"a", 3}},
                                {{"f", {{"t"}, parseStatement("t^2 + 1", {}).lhs}}});
        ok = true;
        return v.re + 1000 * v.im;
    } catch (const ExpressionError&) { ok = false; return 0; }
}
// The plain text and the formula made from it must have the same value
static void same(const std::string& plain) {
    bool a, b;
    const std::string latex = MathField(plain).latex();
    const double before = value(plain, a), after = value(latex, b);
    checks++;
    if (a && b && (std::fabs(before - after) < 1e-9 * (1 + std::fabs(before)) || (std::isnan(before) && std::isnan(after)))) {
        check("read again " + plain, MathField(latex).latex(), latex);
        return;
    }
    failures++;
    std::cout << "FAILED: " << plain << " = " << before << ", but " << latex << " = " << after << (a ? "" : " (error in the text)") << (b ? "" : " (error in the formula)") << '\n';
}

int main(int argc, char** argv) {
    if (argc > 1 && !std::strcmp(argv[1], "--type")) {          // to compare with Desmos: prints the formula and re + 1000 im
        for (int i = 2; i < argc; i++) {
            bool ok;
            const std::string latex = typed(argv[i]);
            const double v = value(latex, ok);
            std::cout << argv[i] << '\t' << latex << '\t' << (ok ? std::to_string(v) : "error") << '\n';
        }
        return 0;
    }
#include "desmos_keys.inc"

    // Different from Desmos on purpose
    keys("(x^2)", "\\left(x^{2}\\right)");              keys("sin(x^2)+1", "\\sin\\left(x^{2}\\right)+1");
    keys("(a+b/c)", "\\left(a+\\frac{b}{c}\\right)");   keys("(1+1/2)x", "\\left(1+\\frac{1}{2}\\right)x");
    keys("f_1(x)=2", "f_{1}\\left(x\\right)=2");        keys("x_1/3", "\\frac{x_{1}}{3}");      keys("x_1^2", "x_{1}^{2}");
    keys("sum1}5}n", "\\sum_{n=1}^{5}n");               keys("int0}1}t^2}dt", "\\int_{0}^{1}t^{2}dt");
    keys("sum_(n=1)^10 n^2", "\\sum_{n=1}^{10}n^{2}");  keys("int_0^1 t^2}dt", "\\int_{0}^{1}t^{2}dt");
    keys("lim_(x->0) sin(x)/x", "\\lim_{x\\to0}\\frac{\\sin\\left(x\\right)}{x}");  keys("lim0 x", "\\lim_{x\\to0}x");
    keys("lim0^+ 1/x", "\\lim_{x\\to0^{+}}\\frac{1}{x}");    keys("limn->infty 1/n", "\\lim_{n\\to\\infty}\\frac{1}{n}");
    keys("lim_(h->0^-)|h|/h", "\\lim_{h\\to0^{-}}\\frac{\\left|h\\right|}{h}"); keys("sum_(n=1)^infty 1/n^2", "\\sum_{n=1}^{\\infty}\\frac{1}{n^{2}}");
    keys("e^(j2pi f t)", "e^{\\left(j2\\pi\\ f\\ t\\right)}"); keys("omega0", "\\omega_{0}");    keys("|x^2|", "\\left|x^{2}\\right|");
    keys("re(x)", "\\operatorname{re}\\left(x\\right)"); keys("stem1}5}n", "\\operatorname{stem}_{n=1}^{5}n");
    keys("x + 1", "x+1");                               keys("sin x", "\\sin x");               keys("f(x^2,3)", "f\\left(x^{2},3\\right)");
    keys("x12#", "x_{1}");                              keys("x12##", "x");                     keys("mu", "\\mu");
    // Conditions. Here { and } are the characters
    auto plain = [](const std::string& k, const std::string& expected) {
        MathField f;
        for (const char c : k) { if (c == '#') f.backspace(); else f.type(std::string(1, c)); }
        check(k, f.latex(), expected);
        check("read " + k, MathField(f.latex()).latex(), expected);
    };
    plain("x{0<x<5}+1", "x\\left\\{0<x<5\\right\\}+1");  plain("x{0<x<5", "x\\left\\{0<x<5\\right\\}");
    plain("x^2{1<=y}", "x^{2}\\left\\{1\\le y\\right\\}"); plain("{x<0:-x,3}", "\\left\\{x<0:-x,3\\right\\}");
    plain("{x<0:1/2,3}", "\\left\\{x<0:\\frac{1}{2,3}\\right\\}"); plain("x{y<1}#", "x\\left\\{y<1\\right\\}");
    plain("a=2{0<=a<=5}", "a=2\\left\\{0\\le a\\le5\\right\\}"); plain("2}", "2");
    check("text", MathField("y = x^2 {0 < x < 5}").latex(), "y=x^{2}\\left\\{0<x<5\\right\\}");
    check("text with pieces", MathField("{x < -2: 1/2, (x+1)/3}").latex(), "\\left\\{x<-2:\\frac{1}{2},\\frac{x+1}{3}\\right\\}");
    keys("(sum_(n=1)^3 n)/2", "\\frac{\\left(\\sum_{n=1}^{3}n\\right)}{2}"); keys("a_max", "a_{max}");

    // Selection, undo and clipboard
    MathField f("x + 1");
    f.selectAll(); f.type("/2");                check("fraction of a selection", f.latex(), "\\frac{x+1}{2}");
    f.selectAll(); f.type("(");                 check("bracket around a selection", f.latex(), "\\left(\\frac{x+1}{2}\\right)");
    f.undo();                                   check("undo", f.latex(), "\\frac{x+1}{2}");
    f.undo(); f.undo();                         check("undo all", f.latex(), "x+1");
    f.redo();                                   check("redo", f.latex(), "\\frac{x+1}{2}");
    f.end(); f.left(true);                      check("select", f.selectedLatex(), "\\frac{x+1}{2}");
    f.type("y");                                check("type over a selection", f.latex(), "y");
    f.insert("=\\frac{1}{2}x^2/3");             check("paste", f.latex(), "y=\\frac{\\frac{1}{2}x^{2}}{3}");
    f.home(); f.remove();                       check("delete", f.latex(), "=\\frac{\\frac{1}{2}x^{2}}{3}");
    f.set("a/(b+c)"); f.end(); f.down(); f.home(true); check("select from inside", f.selectedLatex(), "\\frac{a}{b+c}");
    checks++;                                   // any movement, in any order, keeps a tree that can be written and read
    for (int seed = 0; seed < 3000; seed++) {
        MathField g(seed % 2 ? "sum_(n=1)^N x_1^2/sqrt(n) + |a|" : "");
        unsigned r = seed * 2654435761u;
        for (int i = 0; i < 40; i++) {
            r = r * 1664525u + 1013904223u;
            const unsigned k = (r >> 16) % 44;
            static const char* const texts[] = {"x", "2", "/", "^", "_", "(", ")", "|", "+", "sum", "sqrt", "sin", "pi", "=", " ", "int", "*", "e", "nthroot", ","};
            if (k < 20) g.type(texts[k]);
            else if (k < 23) g.backspace(); else if (k < 25) g.remove(); else if (k < 27) g.left(); else if (k < 29) g.right();
            else if (k == 29) g.up(); else if (k == 30) g.down(); else if (k == 31) g.left(true); else if (k == 32) g.right(true);
            else if (k == 33) g.undo(); else if (k == 34) g.redo(); else if (k == 35) g.tab(false); else if (k == 36) g.tab(true);
            else if (k > 39) g.type(std::string(1, "[;],"[k - 40]));
            else if (k == 37) g.insert(g.selectedLatex()); else if (k == 38) g.home(); else g.end();
        }
        const std::string text = g.latex(), again = MathField(text).latex();
        const bool names = text.find('_') != std::string::npos;      // letters that leave a subscript can become a word
        if (names ? MathField(again).latex() != again : text != again) { failures++; std::cout << "FAILED: random typing\n   " << text << "\n   " << again << '\n'; break; }
    }

    for (const char* t : {"2+3*4", "2^3^2", "-x^2", "2^-1", "8/4/2", "1-2-3", "2x", "2x^2", "xy", "2(x+1)", "(x+1)(x-1)", "x(x+1)", "3x*2", "a_1x", "2pi",
             "2e^x", ".5x", "--x", "sin(pi/2)", "sin x", "sin 2x", "sin(x)^2", "sin^2(x)+cos^2(x)", "sin^-1(x)", "sinxcosx", "2sin(x)cos(x)", "arctan(1)",
             "atan(1,-1)", "asin(x)", "ln(e)", "log(1000)", "log(8,2)", "cbrt(-8)", "mod(-1,3)", "min(2,max(1,5))", "|x|", "|x-1|+|x+1|", "2|x|", "|(|x|)-5|",
             "1/2 x", "1/2x", "1/(2x)", "1/x^2", "(x+1)/(x-1)", "x^2/3", "x^(1/2)", "2^(x+1)", "x/2/3*4", "a b/x y", "1/sin(x)", "1/sin x", "sin(x)/x", "-x/2", "e^(-a|x|)cos(3 x)",
             "sqrt(-4)", "sqrt x", "sqrt(x)/2", "1/sqrt(x)", "|3+4j|", "arg(1+j)", "re(w)", "im(w)", "e^(j pi)", "w^2", "conj(w)", "2^(1+j)",
             "sum(n=1, 10, n)", "sum(n, 1, 10, n^2)", "sum_(n=1)^10 n", "sum_(n=1)^N n + 100", "sum_(n=1)^(2N) n", "sum_(n=-2)^2 n^2", "\\sum_{n=1}^{10} n",
             "2sum_(n=1)^3 2n", "prod_(n=1)^5 n", "sum_(n=1)^3 sum_(k=1)^n k", "sum_(n=0)^3 j^n", "sum_(n=1)^5 sin(n x)/n", "4/pi*(sin(x) + sin(3x)/3)",
             "int_0^1 t^2 dt", "int_0^pi sin(t) dt", "int(t=0, 1, t^2)", "int_-1^1 |t| dt", "1/(2pi) int_-pi^pi t e^(-2 pi j t) dt", "int_0^1 int_0^2 x y dx dy",
             "f(3)", "f(x)^2", "1/f(x)", "x^f(1)", "5!", "n!/2", "1/n!", "x^2!", "4sin(2 sqrt(x^2 + y^2))/sqrt(x^2 + y^2 + 1)", "x\xC2\xB2 + \xCF\x80", "\xE2\x88\x9A(9)",
             "x{0<x<5}", "2{x>1}", "{x<0: -x, x<1: x^2/2, 3}", "x^2 {y>=1}/3", "{x=y: 1, 2}", "3{0<x}{y<3}", "1/x{x>0}", "sin(x){x<1}^2",
             "2^x^2/3", "x^-2/y", "log_2(8)", "sin 2 * 3", "\\frac{1}{2}x", "\\sqrt[3]{x}", "Si(x)"}) same(t);
    // These have a value only in a list, so the formula is compared
    for (const auto& [plain, latex] : std::vector<std::pair<const char*, const char*>>{{"d/dx x^2", "\\frac{d}{dx}x^{2}"}, {"d/dt sin(t)", "\\frac{d}{dt}\\sin\\left(t\\right)"}, {"d^2/dx^2 sin(x)", "\\frac{d^{2}}{dx^{2}}\\sin\\left(x\\right)"},
             {"int x dx", "\\int_{ }^{ }xdx"}, {"f'(x)", "f'\\left(x\\right)"}, {"f''(2)", "f''\\left(2\\right)"}, {"d/2", "\\frac{d}{2}"}}) check(plain, MathField(plain).latex(), latex);
    { MathField g; g.type("d/dx"); g.right(); g.type("x^3"); check("typing d/dx", g.latex(), "\\frac{d}{dx}x^{3}"); }
    // The place of the cursor in another formula, or none, such as after opening a file
    {
        const std::vector<const char*> formulas = {"", "x", "\\frac{1}{x^{2}+1}", "\\sqrt[3]{x}", "\\begin{bmatrix}1&2\\\\3&4\\end{bmatrix}", "\\sum_{n=1}^{5}\\left(n+\\frac{n}{2}\\right)", "\\int_{0}^{t}xdx"};
        std::vector<std::vector<int>> places = {{}, {0}, {-1}, {99}, {0, 0, 0}, {0, 1, 5}, {0, 7, 0}, {3, 0, 0, 1, 2}, {0, 0}, {-2, 0, 0}, {0, -1, 0}, {1, 1, 1, 1, 1, 1, 1}};
        for (const char* f : formulas) { MathField g(f); g.end(); places.push_back(g.place()); for (int i = 0; i < 12; i++) { g.left(); places.push_back(g.place()); } }
        bool good = true;
        for (const char* f : formulas) for (const auto& p : places) { MathField g(f); g.setPlace(p); g.type("1"); g.backspace(); good = good && g.latex() == MathField(f).latex() && !g.place().empty(); }
        check("the cursor in a place of another formula", good ? "good" : "different", "good");
        MathField g("x+1"); g.setPlace({}); g.type("2"); check("without a place it is at the end", g.latex(), "x+12");
    }
    // The name of any function is drawn as a function: when it is typed, after other letters, before a bracket that exists,
    // when its last letter is written again, and from a file that has only its letters
    for (const std::string& name : functionNames()) {
        if (name == "sqrt" || name == "cbrt" || name == "sqrtm") continue;                   // they change into a root
        const std::set<std::string> latex = {"sin", "cos", "tan", "sec", "csc", "cot", "arcsin", "arccos", "arctan", "sinh", "cosh", "tanh", "exp", "ln", "log", "min", "max", "arg"};
        const bool isShort = name.size() > 3 && name[0] == 'a' && latex.count(name.substr(1));      // a sin(x), as in Desmos
        const std::string word = isShort ? "a\\" + name.substr(1) : latex.count(name) ? "\\" + name : "\\operatorname{" + name + "}", all = word + "\\left(x\\right)";
        const auto same = [&](const std::string& what, const std::string& got, const std::string& expected) { check(name + " " + what, got, expected); check(name + " " + what + ", read again", MathField(got).latex(), got); };
        MathField g;
        g.type(name + "(x)");                   same("typed", g.latex(), all);
        g.set("(x)"); g.home(); g.type(name);   same("before a bracket", g.latex(), all);
        g.set(""); g.type("w" + name + "(x)");  same("after a letter", g.latex(), "w" + all);
        g.set(""); g.type("infourier" + name + "(x)"); check(name + " is a word there", g.latex().size() >= all.size() ? g.latex().substr(g.latex().size() - all.size()) : "", all);
        g.set(""); g.type(name + "(x)"); g.home(); for (int i = isShort ? 2 : 1; i > 0; i--) g.right(); g.backspace(); g.type(name.substr(name.size() - 1)); same("written again", g.latex(), all);
        if (!isShort) check(name + " in letters", MathField(name + "\\left(x\\right)").latex(), all);
        g.set(""); g.type("2" + name + "(" + name + "(x))"); same("inside of itself", g.latex(), "2" + word + "\\left(" + all + "\\right)");
    }
    for (const auto& [text, latex] : std::vector<std::pair<const char*, const char*>>{{"step", "\\operatorname{step}"}, {"fourier", "\\operatorname{fourier}"}, {"erf", "erf"}, {"pin", "\\pi n"}, {"pinv", "\\pi nv"}, {"2pinx", "2\\pi nx"}, {"fourierf", "\\operatorname{fourier}f"},
             {"infourier", "in\\operatorname{fourier}"}, {"asinc(x)", "a\\operatorname{sinc}\\left(x\\right)"}, {"sinc^2}(x)", "\\operatorname{sinc}^{2}\\left(x\\right)"}, {"erf^2}(x)", "\\operatorname{erf}^{2}\\left(x\\right)"},
             {"arcsinh(x)", "\\operatorname{arcsinh}\\left(x\\right)"}, {"inv[1,2]", "\\operatorname{inv}\\begin{bmatrix}1&2\\end{bmatrix}"}, {"v_step", "v_{step}"}, {"imx", "imx"}, {"laplacian f", "\\operatorname{laplacian}f"}}) {
        MathField g;
        for (const char c : std::string(text)) if (c == '}') g.right(); else g.type(std::string(1, c));
        check(std::string("typing ") + text, g.latex(), latex);
        check(std::string("reading ") + latex, MathField(latex).latex(), latex);
    }
    { MathField g; g.type("sinh"); g.backspace(); check("sinh without its h", g.latex(), "\\sin"); g.set("sixn"); g.left(); g.backspace(); check("sin without a letter in the middle", g.latex(), "\\sin"); }
    { MathField g; g.type("inv(A)"); g.home(); g.right(); g.right(); g.backspace(); check("a name without its bracket", g.latex(), "invA"); }
    for (int seed = 0; seed < 4000; seed++) {          // the parser and the editor find the same names
        const std::vector<std::string> names = functionNames();
        unsigned r = seed * 2654435761u + 7;
        const auto next = [&](unsigned n) { r = r * 1664525u + 1013904223u; return (r >> 12) % n; };
        MathField g;
        for (int i = 0; i < 6; i++) {
            const unsigned k = next(8);
            if (k < 3) { const std::string& name = names[next((unsigned)names.size())]; if (name != "sqrt" && name != "cbrt") g.type(name); }
            else if (k == 3) g.type(std::string(1, (char)('a' + next(26))));
            else if (k == 4) g.type("("); else if (k == 5) g.left(); else if (k == 6) g.backspace(); else g.remove();
        }
        const std::string text = g.latex();
        checks++;
        if (MathField(text).latex() != text) { failures++; std::cout << "FAILED: random names\n   " << text << "\n   " << MathField(text).latex() << '\n'; break; }
    }
    // Vectors and matrices
    const auto typed = [](const char* text, const char* latex) { MathField g; g.type(text); check(std::string("typing ") + text, g.latex(), latex); };
    typed("[1,2;3,4]+1", "\\begin{bmatrix}1&2\\\\3&4\\end{bmatrix}+1");
    typed("[x^2,1/2]", "\\begin{bmatrix}x^{2}&\\frac{1}{2}\\end{bmatrix}");
    typed("[(1,2),3]", "\\begin{bmatrix}\\left(1,2\\right)&3\\end{bmatrix}");
    typed("[1;2;3]", "\\begin{bmatrix}1\\\\2\\\\3\\end{bmatrix}");
    typed("det[1,0;0,1]", "\\operatorname{det}\\begin{bmatrix}1&0\\\\0&1\\end{bmatrix}");
    typed("nablaf", "\\nabla f"); typed("nablatimesF", "\\nabla\\times F"); typed("partial", "\\partial");
    typed("laplace(f)", "\\operatorname{laplace}\\left(f\\right)"); typed("invlaplace(1/s", "\\operatorname{invlaplace}\\left(\\frac{1}{s}\\right)"); typed("fourier(f)", "\\operatorname{fourier}\\left(f\\right)"); typed("invfourier(f)", "\\operatorname{invfourier}\\left(f\\right)"); typed("residue(f,z=0)", "\\operatorname{residue}\\left(f,z=0\\right)");
    typed("ointC", "\\oint_{C}^{ }"); typed("iiintV", "\\iiint_{V}^{ }"); typed("oiintS", "\\oiint_{S}^{ }");
    typed("transpose(A)", "\\operatorname{transpose}\\left(A\\right)"); typed("eigenvalues(A)", "\\operatorname{eigenvalues}\\left(A\\right)"); typed("curl(F)", "\\operatorname{curl}\\left(F\\right)");
    for (const char* t : {"[1,2;3,4]", "\\begin{bmatrix}1&2\\\\3&4\\end{bmatrix}", "\\begin{pmatrix}1&2\\\\3&4\\end{pmatrix}", "[1, 2; 3, 4]"}) check(t, MathField(t).latex(), "\\begin{bmatrix}1&2\\\\3&4\\end{bmatrix}");
    check("short row", MathField("[1;2,3]").latex(), "\\begin{bmatrix}1&\\\\2&3\\end{bmatrix}");
    check("vector over a number", MathField("(x,y)/2").latex(), "\\frac{\\left(x,y\\right)}{2}");
    {
        MathField g("[1,2;3,4]");
        g.home(); g.right(); g.down(); g.type("5");   check("down in a matrix", g.latex(), "\\begin{bmatrix}1&2\\\\35&4\\end{bmatrix}");
        g.set("[1,2;3,4]"); g.left(); g.backspace(); g.up(); g.backspace(); g.backspace(); g.type("+"); check("removing a column", g.latex(), "\\begin{bmatrix}1+\\\\3\\end{bmatrix}");
        g.set("[1,2]"); g.left(); g.type(";"); g.backspace(); g.end(); g.type("^2"); check("removing a row", g.latex(), "\\begin{bmatrix}1&2\\end{bmatrix}^{2}");
        g.set("[1,2;3,4]"); g.left(); g.left(); g.type("9"); g.undo(); g.type("8"); check("undo in a matrix", g.latex(), "\\begin{bmatrix}1&2\\\\3&84\\end{bmatrix}");
    }
    std::cout << checks - failures << " of " << checks << " checks passed\n";
    return failures != 0;
}
