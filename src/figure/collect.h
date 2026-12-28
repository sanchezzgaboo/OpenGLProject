#ifndef COLLECT_H
#define COLLECT_H

#include "base/newest.h"
#include "document/graph.h"
#include "figure/figure.h"

// The lines, the regions and the points of a graph in 2D, as numbers and not as pixels, for a figure. Each curve has the points that it
// needs on the paper: more of them where it turns. The simulations add their own ones to base, see ui/figure_data.cpp
namespace figure {

struct Request {
    struct Item {
        Series look;                           // its color, its width... without points
        Kind kind = Kind::Empty;
        NodePtr function;
        std::shared_ptr<const Shape> shape;
        int inequality = 0;
        bool line = true;                      // of a region: its border
        std::vector<glm::dvec2> points;
        std::vector<std::pair<glm::dvec2, glm::dvec2>> arrows;
    };
    Data base;                                 // what is already known
    std::vector<Item> items;
    Values constants;
    Functions functions;
    int complexAs = 0;
    glm::dvec2 low{0}, high{1}, size{100};     // of the axes, and their length in points
    bool logX = false, logY = false;
    std::string content;
    const std::string& key() const { return content; }
};
// low, high: what is seen on the screen. ratio: see Data. base has what the simulations draw
Request requestOf(const Graph& graph, const Theme& theme, const Settings& settings, const Options& options, Data base);
void collect(const Request& request, const Newest<Request, Data>::Send& send);
using Collector = Newest<Request, Data>;

// What the user chose for a line. values: start of an expression, or Options::series. usual: its name for the legend when none is written
void applyLook(Series& s, const std::map<std::string, std::string>& values, const std::string& usual);
std::string legendName(const Expression& e);   // $\sin(x)$ of y = sin(x), or $f(x)$ of f(x) = sin(x)
glm::vec3 paperColor(glm::vec3 color, int colors);      // darker when it could not be seen on white

} // namespace figure

#endif // COLLECT_H
