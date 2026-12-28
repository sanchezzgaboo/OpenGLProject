#ifndef WORKED_H
#define WORKED_H

#include <string>
#include <vector>

// What the algorithms do with the numbers of a line, step by step

struct Worked {
    struct Step {
        std::string text;                                  // words. It can be empty
        std::vector<std::string> formulas;                 // LaTeX, one below the other
        std::vector<std::vector<std::string>> table;       // LaTeX. Its first row has the names of the columns
    };
    struct Part {
        std::string method;                                // key of methods.h
        std::string title;
        std::vector<Step> steps;
        std::vector<double> result;                        // what it finds, to compare it with the answer of the program (tests/test_explain.cpp)
        std::string note;                                  // what the program does in another way
    };
    std::vector<Part> parts;
    std::string method;                                    // when there are no parts: the method of the line, for its general text
    std::vector<std::string> problems;                     // parts that could not be written. Only for the tests
};

#endif // WORKED_H
