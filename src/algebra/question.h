#ifndef QUESTION_H
#define QUESTION_H

#include "language/expression.h"

// What an operation was asked, when the names of the other lines are already replaced. The explanations (explain/) read it to do the
// same by hand. Nobody else listens, and then nothing is kept.

struct Question {
    struct Grid { int rows = 1, cols = 1; bool vector = false; std::vector<NodePtr> cells; };      // a vector or a matrix, row by row
    std::string what;                          // the name of the operation: solve, det, lagrange...
    std::vector<NodePtr> nodes;
    std::vector<std::string> names;
    std::vector<Grid> grids;
    std::vector<double> numbers;
    std::string text;
};

// While it exists, the operations of this thread are written in "heard"
class Listening {
public:
    Listening() : before_(now()) { now() = this; }
    ~Listening() { now() = before_; }
    Listening(const Listening&) = delete;
    static void tell(Question q) { if (now() && now()->heard.size() < 40) now()->heard.push_back(std::move(q)); }
    static bool on() { return now() != nullptr; }
    std::vector<Question> heard;

    // An operation that uses other ones inside: only the first one is written
    struct Pause {
        Pause() : before(now()) { now() = nullptr; }
        ~Pause() { now() = before; }
        Pause(const Pause&) = delete;
        Listening* before;
    };

private:
    static Listening*& now() { static thread_local Listening* one = nullptr; return one; }
    Listening* before_;
};

#endif // QUESTION_H
