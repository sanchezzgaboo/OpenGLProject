#ifndef TAPE_H
#define TAPE_H

#include "expression.h"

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
    size_t size() const { return code_.size(); }
    bool jumps() const { return jumps_; }        // it can have jumps or poles
    // inputs[i] has n values. im can be null in a real tape. False when a real function
    // left its domain, such as sqrt(-1): then the result can be complex and Evaluator must do it
    bool run(const double* const* inputs, int n, double* re, double* im) const;
    // Contains all the values of a real tape, with a margin for the rounding of the graphics card.
    // inputs[i] has n intervals, one for each region, and n can be up to BLOCK
    void run(const Interval* const* inputs, int n, Interval* results) const;
    Interval run(const Interval* inputs) const;   // only one region

private:
    struct Instruction {
        Op op;
        int a = -1, b = -1;                      // registers
        int out = 0;
        int input = 0;                           // Input
        double value = 0;                        // Constant
        double (*function)(double) = nullptr;    // Call
    };
    std::vector<Instruction> code_;
    int registers_ = 0, constants_ = 0;          // the first registers are the constants, which are kept
    int re_ = 0, im_ = -1;
    bool jumps_ = false;
    friend class TapeBuilder;
};

// Calls work(i) for every i < count, with all the cores of the processor
void parallelFor(int count, const std::function<void(int)>& work);

#endif // TAPE_H
