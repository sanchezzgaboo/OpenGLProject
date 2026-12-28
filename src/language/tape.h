#ifndef TAPE_H
#define TAPE_H

// An expression as a list of steps, for many points at the same time. It also gives all the values between two places (Interval)

#include "base/background.h"
#include "language/expression.h"

#include <functional>
#include <limits>
#include <vector>

// All the values between low and high. Used to know that a function has no zero in a region
struct Interval {
    double low = -std::numeric_limits<double>::infinity(), high = std::numeric_limits<double>::infinity();
    static Interval everything() { return {}; }
};

// An expression as a flat list of operations between real numbers: sums are written out,
// functions are replaced by their body, complex numbers are two real ones, and an operation
// that appears twice is done once. It calculates many points together, which lets the
// processor use its vector instructions, or a whole interval of points.
class Tape {
public:
    enum class Op : unsigned char {
        Constant, Input, Neg, Add, Sub, Mul, Div, Pow, Min, Max, Mod, Atan2, Hypot,
        Sin, Cos, Tan, Sinh, Cosh, Tanh, Exp, Ln, Sqrt, Cbrt, Asin, Acos, Atan, Abs, Floor, Ceil, Round, Sign, Call,
        Less, LessEqual, Equal, When          // 1 or 0. When(a, b) is b if a is not 0, and if not 0
    };

    // Null when it has something that is not supported, such as another integral
    static std::shared_ptr<const Tape> build(const NodePtr& node, const Values& constants, const Functions& functions,
                                             const std::vector<std::string>& inputs);

    static const int BLOCK = 256;                // most points in each call

    bool complex() const { return im_ >= 0; }
    bool usesFormulas() const { return formulas_; }  // of integrals: they can be 0/0 where the integral has a value
    double cost() const;                         // about the additions that take the same time
    size_t size() const { return code_.size(); }
    bool jumps() const { return jumps_; }        // it can have jumps or poles
    // inputs[i] has n values. im can be null in a real tape. False when a real function
    // left its domain, such as sqrt(-1): then the result can be complex and Evaluator must do it
    bool run(const double* const* inputs, int n, double* re, double* im) const;
    // The same with the precision of a graphics card
    bool runSingle(const double* const* inputs, int n, double* re, double* im) const;
    // Contains all the values of a real tape, with a margin for the rounding of the graphics card.
    // inputs[i] has n intervals, one for each region, and n can be up to BLOCK
    void run(const Interval* const* inputs, int n, Interval* results) const;
    Interval run(const Interval* inputs) const;   // only one region
    // The same in two parts. The first one has the operations that are equal for many calls of the second one
    // in the same thread, see LongFunction
    bool start(const double* const* inputs, int n) const { return execute(0, split_, inputs, n); }
    bool finish(const double* const* inputs, int n, double* re, double* im) const;

private:
    struct Instruction {
        Op op;
        int a = -1, b = -1;                      // registers
        int out = 0;
        int input = 0;                           // Input
        double value = 0;                        // Constant
        double (*function)(double) = nullptr;    // Call
        double (*two)(double, double) = nullptr; // Call with two values
    };
    std::vector<Instruction> code_;
    size_t split_ = 0;
    int registers_ = 0, constants_ = 0;          // the first registers are the constants, which are kept
    int re_ = 0, im_ = -1;
    bool jumps_ = false, formulas_ = false;
    bool execute(size_t from, size_t to, const double* const* inputs, int n, bool single = false) const;
    friend class TapeBuilder;
};

// A real function of x, y and z that can have very long sums, such as one of 500000 terms. The terms are
// not written out: the sum is a tape with the index, and it runs over blocks of the index with all the
// cores. What does not depend on x, such as the coefficients of a Fourier series, is calculated once.
class LongFunction {
public:
    // Never null. inputs: names of the coordinates. complexAs: see MathOptions, or -1 when only real values are accepted
    static std::shared_ptr<const LongFunction> build(const NodePtr& node, const Values& constants, const Functions& functions,
                                                     const std::vector<std::string>& inputs, int complexAs);
    bool complex() const { return complex_; }    // and one part of the values is shown
    double terms() const { return terms_; }      // of all the sums, for each point
    double steps() const;                        // of each point, as the ones of Background::spend. About
    // inputs[i] has count values. Where there is no real value it gives NaN.
    // part: how much of the progress of the Job this is
    void run(const double* const* inputs, size_t count, double* results, double from = 0, double part = 1) const;

private:
    // The terms c(n) e^(n A + B), where A and B depend on the coordinates and c only on the index: sines and cosines whose angle
    // grows with n, as in any Fourier series. With z = e^A the sum is a polynomial, and each term is only a product and an addition
    struct Wave {
        std::shared_ptr<const Tape> slope, shift;    // A and B, or null when they are 0
        std::shared_ptr<const std::vector<double>> re, im;    // c(n)
        bool real = false;                       // only its real part, for the cosines
    };
    struct Sum {
        std::vector<Wave> waves;                 // when all the terms are of that kind. Then there is no body
        bool complex = false;                    // of the waves
        std::shared_ptr<const Tape> body;        // of the inputs, the index and the tables
        std::vector<NodePtr> tables;             // parts that only depend on the index and that a Tape cannot calculate
        std::string index;
        double first = 0, count = 0;
        bool product = false;
    };
    NodePtr node_;
    Values constants_;
    Functions functions_;
    std::vector<std::string> names_;
    std::shared_ptr<const Tape> tape_;           // of the inputs and the results of the sums. Null when Evaluator does it all
    std::shared_ptr<const Tape> defined_;        // 0 where a restriction leaves it without a value, or null when there are none
    std::vector<Sum> sums_;
    int complexAs_ = -1;
    bool complex_ = false;
    double terms_ = 0;
    bool formulas_ = false;                      // see Tape::usesFormulas
    void slow(const double* const* inputs, size_t count, double* results, double from, double share) const;   // with Evaluator
    friend class TapeBuilder;
    friend class WaveFinder;
    bool addWaves(const Sum& sum, const double* const* inputs, size_t count, double* re, double* im, const std::function<void(double)>& progress) const;
    bool add(const Sum& sum, const double* const* inputs, size_t count, double* re, double* im, const std::function<void(double)>& progress) const;
};

#endif // TAPE_H
