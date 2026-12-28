#ifndef EXPLAIN_H
#define EXPLAIN_H

#include "document/graph.h"
#include "explain/worked.h"

// What was done to answer a line, by hand, with its own numbers. It can take some seconds, so the window calls it from a Job.
// Throws nothing: a part that cannot be done is not there

Worked explained(const Graph::Asked& line);
std::string methodOf(const Expression& e);          // key of the method of a line that is not calculated by steps, such as a field. Or empty
bool canExplain(const Expression& e);               // it has something to explain, so the list shows its button
std::vector<std::string> methodsOf(const Graph& g); // keys of the methods of the simulation that is open, with its options. Empty in the graphs
std::string latexOf(const Worked& w);               // to paste it in a document

#endif // EXPLAIN_H
