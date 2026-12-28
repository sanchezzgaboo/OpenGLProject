#ifndef FIGURE_H
#define FIGURE_H

#include "figure/page.h"
#include "language/expression.h"

#include <map>

// A figure for a document: what the user chose (Options), what there is to draw (Data) and the drawing on paper (Page).
//   figure.cpp     the options, and how they are kept in the file of the graph
//   axes.cpp       the numbers of the axes
//   layout.cpp     from both to a page
//   letters.cpp    the texts, with the letters of LaTeX
//   write.cpp      the page as PDF, SVG, PNG, or PDF with the texts of LaTeX
//   pgfplots.cpp   the same figure as code of PGFPlots
//   collect.cpp    the data of a graph
namespace figure {

const int PANELS = 6;                          // graphs one over the other, with the same x axis

// The texts can be empty, and then the program decides. Where a number is expected they can be a formula such as pi/2
struct Axis {
    std::string label, low, high;
    bool log = false;
    std::string step;                          // distance between two numbers
    std::string ticks;                         // their places, separated by commas. It wins over step. none: without numbers
    std::string names;                         // what is written at those places, separated by commas
    int minor = -1;                            // small marks between two numbers, or -1
    enum Format { Automatic, Plain, Scientific, Prefix, Pi };
    int format = Automatic;
    std::string factor;                        // the numbers are the values multiplied by it: 1000 shows seconds as milliseconds
    int degrees = 0;                           // of the numbers
};
extern const char* const FORMATS[5];

struct Note { std::string x, y, text; int side = 0; std::string toX, toY; int panel = 0; };     // side: position in SIDES. to: an arrow until there
extern const char* const SIDES[9];             // of the text, from its point: right, above...

struct Options {
    double width = 8.6, height = 6;            // centimetres, of everything. 8.6 is one column of an article
    bool grow = true;                          // taller with several graphs, so each one keeps space for its names
    double letters = 9;                        // size in points
    double thick = 1;                          // of the lines, in points
    enum Frame { Box, Left, Middle, Open };
    int frame = Box;
    int grid = 1;                              // 0: none, 1: at the numbers, 2: also at the small marks
    int marks = 0;                             // of the axes: 0 inside, 1 outside, 2 none
    enum Colors { Paper, Theme, Black };       // Theme: the ones of the graph
    int colors = Paper;
    enum Legend { Automatic, TopRight, TopLeft, BottomRight, BottomLeft, Above, Below, Right, None };
    int legend = Automatic, columns = 1;
    bool legendFrame = true;
    enum Scale { Screen, Equal, Free };
    int scale = Screen;                        // Screen: a circle has the shape that it has there. Equal: it is round. Free: the limits fill the figure
    bool background = false;                   // white. If not, the paper is seen
    int dots = 300;                            // of the images, in each inch
    std::string title;
    Axis x, y[PANELS], bar;                    // bar: the scale of the colors
    bool showBar = true;
    bool box = true, numbers = true;           // around a drawing in space
    double share[PANELS] = {1, 1, 1, 1, 1, 1}; // height of each panel, compared with the others
    std::vector<Note> notes;
    enum Output { Pdf, Texts, Code, Svg, Png };          // Texts: a PDF with the lines, and LaTeX writes the texts
    int output = Pdf;
    std::string file;                          // the last one that was written, from the folder of the graph when it is near
    bool follow = false;                       // it is written again when the graph is saved
    std::string source;                        // which plot of the program. Empty: the graph
    // Of the lines that are not an expression of the list, by their name. The ones of an expression are in its start, with the
    // same names: see SERIES_KEYS
    std::map<std::string, std::map<std::string, std::string>> series;

    std::string text() const;                  // only what is not normal: name=value name=value
    void set(const std::string& name, const std::string& value);
    void takeLook(const Options& from);        // its size, letters, frame, colors... but not what is of its graph: names, limits, notes and file
};
// What can be chosen for each line: f_name (of the legend), f_panel, f_plot, f_mark, f_size, f_each, f_dash, f_width, f_color, f_hide, and
// f_error: what goes over and under each point of data, such as 0.1, 5% or 0.02 y + 0.1
extern const char* const PLOTS[6];             // Line, Steps, Bars, Stems, Marks, Filled
extern const char* const MARKS[9];             // None, Dot, Circle, Square...
extern const char* const DASHES[7];            // As in the graph, Solid, Dashed, Dotted, Dash and dot...
extern const char* const DASH_CODES[7];        // the names that TikZ gives them

struct Series {
    std::string key, name;                     // name: for the legend. Empty: it is not there
    bool named = false;                        // the user wrote the name
    glm::vec3 color{0};
    double width = 1, opacity = 1, fill = 0;   // width: in points
    int dash = 1, plot = 0, mark = 0;          // positions in the lists above
    double size = 2;                           // of the marks, in points
    int each = 1;                              // one mark for each so many points, or so many marks along a curve
    bool data = false;                         // its points are data, and not samples of a curve
    bool ends = false;                         // an arrow at the end of each line
    int panel = 0;
    std::vector<std::vector<glm::dvec2>> lines;    // cut where there is no value
    std::vector<std::vector<glm::dvec2>> region;   // closed. One inside of another one is a hole
    std::string spread;                        // f_error, and with it:
    std::vector<double> errors;                // of the points of data, or empty
};

struct ColorBar { std::string title; double low = 0, high = 1; std::vector<glm::vec3> colors; bool log = false; bool used() const { return !colors.empty(); } };

struct Data {
    std::vector<Series> series;
    std::string x, y[PANELS];                  // names of the axes, when the user does not write others
    glm::dvec2 low{NAN}, high{NAN};            // the limits when they are not written. NaN: the ones of the points
    double ratio = 0;                          // of the screen: units of y in a millimetre, divided by the ones of x. 0: it does not matter
    bool list = true;                          // the lines of the list are also drawn
    std::shared_ptr<const Image> image;        // behind the lines
    glm::dvec2 imageLow{0}, imageHigh{0};
    ColorBar bar;
    Values constants;                          // for the numbers that are formulas
    std::string problem;                       // why there is nothing to draw
    // In space the image has everything, and the box around it is drawn with lines
    bool space = false, upright = false;
    glm::mat4 matrix{1};
    struct Track { glm::vec3 color; double width; std::vector<glm::dvec3> points; };
    std::vector<Track> tracks;                 // lines over the image, such as the path of a particle
    glm::vec3 eye{0};
    double range = 1;
};

double numberOf(const std::string& text, const Values& constants);     // NaN when it is not a number

struct Tick { double value; std::string text; };                       // without a text it is a small mark
struct Ticks { std::vector<Tick> all; std::string factor; };           // factor: such as $\times 10^{3}$, for the end of the axis
// length: of the axis in points. room: how much each number needs
Ticks ticksOf(const Axis& axis, double low, double high, double length, double room, const Values& constants);

// Where each panel is, for the mouse and for the code of PGFPlots
struct Panel {
    int index = 0;
    glm::dvec2 low, high;                      // on the page
    glm::dvec2 from, to;                       // the values at those corners
    bool logX = false, logY = false;
    Ticks x, y;
    int legend = Options::None, columns = 1;   // the place and the columns that were chosen
    glm::dvec2 toPage(glm::dvec2 value) const;
    glm::dvec2 toValue(glm::dvec2 page) const;
};
struct Drawing { Page page; std::vector<Panel> panels; };
Drawing layout(const Options& options, const Data& data);

// The shape of a line with a smaller number of points, that differs less than error from it
std::vector<glm::dvec2> simpler(const std::vector<glm::dvec2>& line, double error);

// name: the file, for the image that it can need
std::string pgfplots(const Options& options, const Data& data, const std::string& name);

} // namespace figure

#endif // FIGURE_H
