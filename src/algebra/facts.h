#ifndef FACTS_H
#define FACTS_H

#include "language/expression.h"

// What the lines assume(n, integer) and assume(a > 0) say about the letters. The formulas use it: sqrt(a^2) is a, and sin(pi n) is 0

struct Facts {
    std::set<std::string> letters, whole, even, odd;
    std::vector<NodePtr> conditions;           // each one a Compare with < > L G
    std::string text;                          // the name of an answer that uses them has it
};
using FactsPtr = std::shared_ptr<const Facts>;

// Of this thread. A Job has the ones that there were when it was started
const FactsPtr& factsNow();
class UseFacts {
public:
    explicit UseFacts(FactsPtr facts);
    ~UseFacts();
    UseFacts(const UseFacts&) = delete;

private:
    FactsPtr before_;
};

bool isAssumption(const std::string& text);                                 // assume(...)
// Adds what the line says, and returns it in words, a piece for each thing. Throws ExpressionError
struct SaidFact { std::string latex, words; };
std::vector<SaidFact> readFacts(const std::string& text, Facts& facts, const MathOptions& options);
// The values that do not obey, such as "a = -2". Empty when all of them do. Letters without a value are not looked at
std::string disobeyed(const Facts& facts, const Values& values);
// Random values for the letters that have facts, which obey them. The other ones stay as they are
void obey(Values& values, const std::set<std::string>& letters);

#endif // FACTS_H
