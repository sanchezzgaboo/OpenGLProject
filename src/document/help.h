#ifndef HELP_H
#define HELP_H

#include <vector>

// What each row of the options does, and each function. The program shows them when the mouse is over a name, and docs/make.py writes
// them in docs/OPTIONS.md and docs/FUNCTIONS.md, so both always say the same
struct RowHelp { const char *panel, *row, *text; };
struct FunctionHelp { const char *keys, *group, *text, *example; };       // keys: what its button types

const std::vector<RowHelp>& rowHelps();
const std::vector<FunctionHelp>& functionHelps();
const char* rowHelp(const char* panel, const char* row);                  // "" when there is none
const FunctionHelp* functionHelp(const char* keys);                       // or null

#endif // HELP_H
