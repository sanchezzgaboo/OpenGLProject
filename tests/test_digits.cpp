// digits: values with 50 digits from another program (the module decimal of Python, with other formulas), and published constants.
// Also equalities that are true for every number, with 200 digits
#include "algebra/answers.h"
#include "document/graph.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>

static int passed = 0, total = 0;
static double slowest = 0;
static std::string slow;
static void result(bool good, const std::string& text) {
    total++;
    if (good) passed++; else std::printf("FAILED: %s\n", text.c_str());
}
static Expression last(const std::vector<std::string>& lines) {
    Graph g;
    for (const std::string& l : lines) g.add(l);
    const auto start = std::chrono::steady_clock::now();
    g.analyze(); g.wait();
    const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (t > slowest) { slowest = t; slow = lines.back(); }
    return g.expressions.back();
}
static std::string numberOf(const Expression& e) { return e.found.empty() ? "" : e.found[0].help; }

static const char* const KNOWN[][2] = {
    // Published ones
    {"pi", "3.1415926535897932384626433832795028841971693993751"},
    {"e", "2.7182818284590452353602874713526624977572470937000"},
    {"sqrt(2)", "1.4142135623730950488016887242096980785696718753769"},
    {"ln(2)", "0.69314718055994530941723212145817656807550013436026"},
    {"(1+sqrt(5))/2", "1.6180339887498948482045868343656381177203091798058"},
    {"zeta(3)", "1.2020569031595942853997381615114499907649862923405"},
    {"(-2/3)!", "2.6789385347077476336556929409746776441286893779573"},           // gamma(1/3)
    {"int_0^1 arctan(x)/x dx", "0.91596559417721901505460351493238411077414937428167"},      // the constant of Catalan
    {"-int_0^infinity e^(-x) ln(x) dx", "0.57721566490153286060651209008240243104215933593992"},      // the constant of Euler
    {"Ci(1) - int_0^1 (cos(x) - 1)/x dx", "0.57721566490153286060651209008240243104215933593992"},
    // From Python
    {"e^(1/3)", "1.3956124250860895286281253196025868375979065151994"},
    {"ln(7)", "1.9459101490553133051053527434431797296370847295819"},
    {"log(3)", "0.47712125471966243729502790325511530920012886419070"},
    {"3^(1/5)", "1.2457309396155173259666803366403050809393099930688"},
    {"sin(1)", "0.84147098480789650665250232163029899962256306079837"},
    {"cos(20)", "0.40808206181339198606226786092764495709929951031625"},
    {"tan(3/2)", "14.101419947171719387646083651987756445659543577236"},
    {"sin(1000000)", "-0.34999350217129295211765248678077146906140660532872"},
    {"arctan(1/2)", "0.46364760900080611621425623146121440202853705428612"},
    {"arctan(20)", "1.5208379310729538578213154046049065606073076192640"},
    {"arcsin(1/3)", "0.33983690945412193709639251339176406638824469033246"},
    {"sinh(0.001)", "0.0010000001666666750000001984127011684303601491103097"},
    {"erf(1/2)", "0.52049987781304653768274665389196452873645157575796"},
    {"erf(3)", "0.99997790950300141455862722387041767962015229291260"},
    {"Si(2)", "1.6054129768026948485767201481985889408485834223285"},
    {"besselJ(0, 5)", "-0.17759677131433830434739701307475871107113035600851"},
    {"besselI(1, 2)", "1.5906368546373290633822544249996662479544781594955"},
    {"int_0^1 e^(-x^2) dx", "0.74682413281242702539946743613185300535449968681261"},
    {"int_0^1 x^x dx", "0.78343051071213440705926438652697546940768199014693"},
    {"int_0^infinity 1/(1+x^4) dx", "1.1107207345395915617539702475151734246536554223439"},
    {"int_0^1 ln(x)/(1+x) dx", "-0.82246703342411321823620758332301259460947495060340"},
    {"int_0^2 sqrt(4-x^2) dx", "3.1415926535897932384626433832795028841971693993751"},
    {"zeta(2)", "1.6449340668482264364724151666460251892189499012068"},
    {"zeta(-3)", "0.0083333333333333333333333333333333333333333333333333"},
    {"besselJ(1/2, 1)", "0.67139670714180309041636401204046708054564081676935"},
    {"(1/2)!", "0.88622692545275801364908374167057259139877472806119"},
    {"sum_(n=0)^infinity 1/n!", "2.7182818284590452353602874713526624977572470937000"},
    {"sum_(n=1)^1000 1/n", "7.4854708605503449126565182043339001765216791697088"},
    {"lambertw(1)", "0.56714329040978387299996866221035554975381578718651"},
    {"333.75 33096^6 + 77617^2 (11*77617^2*33096^2 - 33096^6 - 121*33096^4 - 2) + 5.5*33096^8 + 77617/(2*33096)", "-0.82739605994682136814116509547981629199903311578438"},
    {"e^(pi sqrt(163))", "262537412640768743.99999999999925007259719818568888"},
};

int main(int count, char** args) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    if (count > 1) { const Expression e = last({args + 1, args + count}); std::printf("%s %s %.17g\n", numberOf(e).c_str(), e.error.c_str(), e.value.re); return 0; }
    for (const auto& [text, value] : KNOWN) {
        const Expression e = last({std::string("digits(") + text + ", 50)"});
        result(numberOf(e) == value, std::string(text) + " = " + numberOf(e) + ", expected " + value + "  " + e.error);
        // Also with fewer digits
        const Expression few = last({std::string("digits(") + text + ", 20)"});
        result(numberOf(few).size() > 19 && std::fabs(std::strtod(numberOf(few).c_str(), nullptr) - std::strtod(value, nullptr)) <= 1.2e-16 * std::fabs(std::strtod(value, nullptr)), std::string(text) + " with 20: " + numberOf(few) + few.error);
        const double v = last({std::string("a = digits(") + text + ", 30)", "a + 0"}).value.re;
        result(std::fabs(v - std::strtod(value, nullptr)) <= 1e-15 * std::fabs(v), std::string("the value of ") + text);
    }
    // All of these are 0
    for (const char* text : {"sin(1.7)^2 + cos(1.7)^2 - 1", "sin(2.4) - 2 sin(1.2) cos(1.2)", "arctan(1/2) + arctan(1/3) - pi/4", "ln(6) - ln(2) - ln(3)", "e^(ln(5)/3) - 5^(1/3)", "4 arctan(1/5) - arctan(1/239) - pi/4",
                             "0.3! (-0.3)! - 0.3 pi/sin(0.3 pi)", "2.5! - 2.5 1.5!", "tan(arctan(7)) - 7", "sinh(0.7)^2 + 1 - cosh(0.7)^2", "arcsinh(3) - ln(3 + sqrt(10))", "lambertw(3) e^(lambertw(3)) - 3", "sqrt(2 + sqrt(3)) - (sqrt(6) + sqrt(2))/2",
                             "besselJ(0, 3)^2 + 2 sum_(n=1)^120 besselJ(n, 3)^2 - 1", "ellipE(0.6) ellipK(0.8) + ellipE(0.8) ellipK(0.6) - ellipK(0.6) ellipK(0.8) - pi/2", "zeta(4) - pi^4/90", "int_0^1 x^2 e^x dx - e + 2", "int_1^3 1/x dx - ln(3)", "binom(20, 7) - 77520"}) {
        const Expression e = last({std::string("digits(") + text + ", 200)"});
        result(numberOf(e).find("so with this calculation it is 0") != std::string::npos || (e.found.size() && e.found[0].latex == "=0"), std::string(text) + " should be 0: " + (e.found.empty() ? "" : e.found[0].latex) + e.error);
    }
    // With more digits, the first ones do not change
    for (const char* text : {"pi", "e^(1/3)", "zeta(3)", "(1/4)!", "erf(0.3)", "Si(20)", "besselJ(2, 40)"}) {
        const std::string a = numberOf(last({std::string("digits(") + text + ", 60)"})), b = numberOf(last({std::string("digits(") + text + ", 500)"}));
        result(a.size() > 50 && b.size() > 480 && b.compare(0, 58, a.substr(0, 58)) == 0, std::string(text) + " with 60 and with 500: " + a + " and " + b.substr(0, 62));
    }
    Expression e = last({"digits(pi, 1000)"});
    result(numberOf(e).size() == 1001 && numberOf(e).substr(992) == "216420199", "the last digits of 1000 of pi: " + (numberOf(e).size() > 990 ? numberOf(e).substr(980) : numberOf(e)));
    e = last({"a = sqrt(2)", "digits(a^2, 40)"});
    result(numberOf(e) == "2.000000000000000000000000000000000000000", "with the definition of another line: " + numberOf(e) + e.error);
    e = last({"f(x) = e^x", "digits(f(1), 30)"});
    result(numberOf(e) == "2.71828182845904523536028747135", "with a function of another line: " + numberOf(e) + e.error);
    e = last({"digits(1.234567890123456789012345678901 * 2, 31)"});
    result(numberOf(e) == "2.469135780246913578024691357802", "a long number that was written: " + numberOf(e) + e.error);
    e = last({"digits(0.1 + 0.2, 30)"});
    result(numberOf(e) == "0.300000000000000000000000000000", "0.1 + 0.2 = " + numberOf(e) + e.error);
    e = last({"digits(10^30/7, 20)"});
    result(numberOf(e) == "1.4285714285714285714e29", "a large one: " + numberOf(e) + e.error);
    e = last({"digits(e^(-100), 20)"});
    result(numberOf(e) == "3.7200759760208359630e-44", "a small one: " + numberOf(e) + e.error);
    e = last({"digits(333.75 33096^6 + 77617^2 (11*77617^2*33096^2 - 33096^6 - 121*33096^4 - 2) + 5.5*33096^8 + 77617/(2*33096))"});
    result(e.found.size() > 1 && e.found.back().label.find("no correct digit") != std::string::npos, "the example of Rump: " + (e.found.empty() ? "" : e.found.back().label + e.found.back().latex));
    for (const auto& [text, word] : std::vector<std::pair<std::string, std::string>>{{"digits(sqrt(-2))", "complex"}, {"digits(1/0)", "divides by 0"}, {"digits(ln(0))", "infinite"}, {"digits(pi, 5000)", "until 1000"}, {"digits(pi, 2.5)", "whole number"},
             {"digits(sum_(n=1)^infinity 1/n^2)", "too slowly"}, {"digits(int_0^1 1/x dx)", "converge"}, {"digits(legendre(2, x))", "No value for x"}, {"digits(q)", "No value for q"}}) {
        e = last({text});
        result(e.error.find(word) != std::string::npos, text + " should say \"" + word + "\" and says " + e.error + " " + numberOf(e));
    }
    std::printf("%d/%d passed. The slowest took %.2f s: %s\n", passed, total, slowest, slow.c_str());
    return passed != total;
}
