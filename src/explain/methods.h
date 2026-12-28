#ifndef METHODS_H
#define METHODS_H

#include <string>
#include <vector>

// The methods that the program uses, in words: the idea, its steps, what it cannot do, who invented it, and where that is written.
// The texts are in res/methods, one file for each group, and they are inside of the program. docs/METHODS.md is made from the same files.

struct Method {
    struct Step { std::string text; std::vector<std::string> formulas; };     // LaTeX, one below the other
    struct Source { std::string text, link; };
    std::string key, name, group;
    std::string use, code;                     // where the program uses it, and the files that do it
    std::string idea, limit, history;
    std::vector<Step> steps;
    std::vector<Source> sources;
};

const std::vector<Method>& methods();          // in the order of the files
const Method* methodNamed(const std::string& key);       // or null
std::vector<Method> readMethods(const std::string& text);

#endif // METHODS_H
