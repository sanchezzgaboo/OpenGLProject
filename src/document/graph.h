#ifndef GRAPH_H
#define GRAPH_H

// The graph: the list of lines, what each one is, and the options of the simulations. It does not know the window or the graphics card

#include "numeric/optimize.h"
#include "document/settings.h"
#include "figure/figure.h"
#include "drawing/shapes.h"
#include "physics/equations/simulation.h"
#include "algebra/symbolic.h"
#include "algebra/impulses.h"
#include "physics/fields/antenna.h"
#include "physics/fem/materials.h"
#include "physics/fields/line.h"
#include "physics/motor/motor.h"
#include "physics/quantum/quantum.h"
#include "language/tape.h"
#include "document/theme.h"
#include "algebra/vectors.h"

#include <map>
#include <optional>

// What an expression draws, after looking at the whole list
enum class Kind {
    Empty,
    Error,
    Definition,   // function that is not drawn
    Slider,       // a = 2
    Constant,     // b = 2a, or only a number
    Color,        // C = rgb(86, 101, 179)
    CurveY,       // y = f(x)
    CurveX,       // x = f(y)
    Implicit,     // F(x, y) = 0
    Stem,         // stem_(n=1)^10 f(n)
    Point,        // (1, 2), also in 3D. This one and the next two use Expression::shape
    Curve,        // (cos(t), sin(t)) or r = f(theta), also in 3D
    Surface,      // z = f(x, y)
    Implicit3D,   // F(x, y, z) = 0
    Patch,        // surface with two parameters
    Crossing,     // f(x, y) = g(x, y) in 3D: the line where z = f and z = g cross. See Expression::sides
    Field,        // a vector for each point, or one arrow
    Matrix,       // a matrix, or a list of numbers. Expression::solution has its values
    Extremes,     // the maximums and minimums of lagrange(f, g = c)
    Answers,      // of solve(f = g, x). Expression::found has them, and places the ones that can be drawn
    Evolution,    // u_t = ..., an equation that evolves in time
    Measure,      // calculated from the unknowns of the equations
    Cut,          // a straight line where the field is measured. Its text is a formula to compare with
    Part,         // a core, a block, a cylinder or a coil, see build.h. Its text is its name
    Loading       // it needs a long calculation, and Expression::job is doing it
};

// How an expression looks. The numbers are texts because they can use the names of other lines, and empty ones
// are the values of the settings
struct Style {
    enum Dash { Automatic, Solid, Dashed, Dotted };      // automatic: dashed for < and >
    bool lines = true, fill = true;
    int dash = Automatic;
    std::string opacity, width, fillOpacity;
    int custom = -1;                     // 0xRRGGBB, or -1 for the palette
    std::string colorName;               // of a line such as C = rgb(86, 101, 179). It goes before the others
};

enum class Animation { Bounce, Repeat, Once, Forever };

struct Expression {
    // Edited by the user
    std::string text;
    int color = 0;                       // position in the palette
    bool visible = true;
    double sliderMin = -10, sliderMax = 10;
    double step = 0;                     // of the slider. 0: as small as needed
    Style style;
    std::map<std::string, std::pair<std::string, std::string>> domain;   // limits of the parameters of a shape, when they are written
    Animation animation = Animation::Bounce;
    double speed = 1;
    bool playing = false;
    int direction = 1;                   // of the animation
    double exactValue = 0;               // of the animation, because the text is rounded
    std::string current;                 // of a wire, in amperes. It can use the names of other lines. Empty: 1
    bool probe = false;                  // the curve is not a wire: it measures the field
    bool wall = false;                   // of f(x, y) = g(x, y) in 3D: all the points where it is true, and not only the line
    std::map<std::string, std::string> start;   // of an equation: start0, start1... at t = 0, left and right at the ends, leftedge and rightedge

    // Written by Graph::analyze
    Kind kind = Kind::Empty;
    std::string error;
    std::vector<std::string> missing;    // letters without a value
    std::string name;                    // constant or function that it defines
    Value value;                         // Slider and Constant
    bool quantity = false;               // it has units, and found says its value with them
    std::string solution;                // LaTeX of the solution of its integrals and derivatives
    bool result = false;                 // of an operation with vectors: it is useful although it cannot be drawn
    bool flat = false;                   // Point with two values
    int rows = 0;                        // of a Matrix
    std::vector<Value> cells;
    std::string numbers;                 // LaTeX of its values, or of the ones of a vector
    std::vector<std::pair<glm::dvec3, glm::dvec3>> arrows;   // of a Field that is only one arrow
    struct Found {
        Extreme::Type type; bool singular; std::string text, multipliers; glm::dvec3 place;   // texts: LaTeX of its value and place
        double value = 0; bool local = false;
        std::string name() const { return local ? type == Extreme::Maximum ? "Local maximum" : "Local minimum" : type == Extreme::Maximum ? "Maximum" : type == Extreme::Minimum ? "Minimum" : type == Extreme::Saddle ? "Saddle" : "Point"; }
    };
    std::vector<Found> extremes;         // from the largest value to the smallest one
    NodePtr exactly;                     // of an equation in time that has a formula: its value at t
    std::vector<Row> found;              // what solve and similar operations found, one below the other
    std::vector<glm::dvec3> places;      // of Answers
    bool unsolved = false;               // it has an integral without a known formula
    std::string note;                    // something that the user should know, not an error
    std::vector<std::pair<double, double>> points;  // Stem
    std::vector<std::pair<double, double>> impulses;   // of a curve: place and area of its deltas, drawn as arrows
    // Its style, with the values of the other lines
    int order = 0;                       // of an equation, in time
    std::vector<std::string> coordinates, speeds;    // of a line with L or H: the unknowns that are inside of it, and their derivatives or momenta
    std::vector<std::string> laws, kept;             // LaTeX of its equations, and of what does not change with time
    bool restricts = false;              // an equation without derivatives that the movement respects
    std::complex<double> volts = 1;      // of an antenna, or NAN. Its text is also current, and with probe it has no source
    double feed = -1;                    // place of its source. See AntennaWire
    // What is written about these two is also in start: "part" or "cut", its sizes and its places
    bool isPart() const { return start.count("part") != 0; }
    bool isCut() const { return start.count("cut") != 0; }
    // Data that were pasted. Its text is its name, and start has the rows in "data": 1,2;3,4
    bool isTable() const { return start.count("table") != 0; }
    bool blank() const { return text.empty() && !isPart() && !isCut() && !isTable(); }
    std::shared_ptr<const BuildPart> part;
    std::vector<Section> sections;       // of a part, with the plane of the drawing
    std::vector<std::shared_ptr<const MaterialPiece>> more;    // the pieces of a part after the first one
    struct Line { glm::dvec3 from{0}, to{0}; std::shared_ptr<const Tape> formula; std::string content; };   // formula: of x, y, z and s, the distance from its start
    std::shared_ptr<const Line> cut;
    std::shared_ptr<const MaterialPiece> piece;   // of a region, see materials.h. What is written about it is in current and start
    double amperes = 1;                  // of a wire, or NAN when its text is wrong
    float opacity = 1, lineWidth = -1, fillOpacity = -1;   // -1: the ones of the settings
    std::optional<glm::vec3> tint;       // color that is not in the palette. Of a Color: its value
    std::vector<glm::vec3> shades;       // of a color that changes with x, y or z: some of them, to show it
    std::string paint;                   // the same: code for the shaders, with paint(p)
    bool solid = false;                  // an inequality in 3D: its inside is also there
    int openAxis = -1;                   // of the plane that cuts it, 0 for x. "open" and "openat" of start
    double openAt = 0;
    std::vector<std::pair<glm::dvec3, glm::dvec3>> stems;    // of a Stem in 3D: from where and until where
    bool strict = false;                 // < or >: its border is not part of it
    int inequality = 0;                  // -1: fill where F < 0, 1: where F > 0
    NodePtr function;                    // f or F, see Kind
    std::pair<NodePtr, NodePtr> sides;   // of a Crossing
    std::shared_ptr<const Shape> shape;  // Point, Curve and Patch
    glm::dvec3 place{0};                 // Point
    bool drawn() const { return kind == Kind::Stem || kind == Kind::Evolution || kind == Kind::Measure || kind == Kind::Extremes || (kind == Kind::Answers && !places.empty()) || kind == Kind::Cut || kind == Kind::Part || shape || (function && kind != Kind::Definition); }
    std::string glsl;                    // functions and uniforms for the shaders, with F(x, y, z)
    std::set<std::string> uniforms;      // constants used by the code
    std::vector<std::vector<float>> tables;  // values calculated by the processor, see GLSL_LIBRARY
    std::shared_ptr<const Tape> tape;    // of an equation, to find the regions without solutions
    double terms = 0;                    // of the sums, for each point
    std::shared_ptr<const LongFunction> slow;   // when it has too many terms for the graphics card. Then there is no glsl
    std::string content;                 // of slow: equal only when its values are equal
    JobPtr job;                          // Loading
    bool integer = false;                // Slider that is the limit of a sum
    bool limited = false;                // Slider with its limits in the text: a = 2 {0 <= a <= 5}
    // Of a curve, for the places where the graphics card has few digits. See Graph::prepareExact
    mutable bool prepared = false;
    mutable double period = 0;           // or 0
    mutable std::shared_ptr<const Tape> exact;

    int id = 0;                          // does not change while the program runs
};

inline glm::vec3 colorOf(const Expression& e, const Theme& t) { return e.tint ? *e.tint : t.palette[e.color]; }
inline int dashOf(const Expression& e) { return e.style.dash ? e.style.dash : e.strict ? Style::Dashed : Style::Solid; }

std::vector<NodePtr> regionSides(const Expression& e);    // functions that are negative inside of a region

class Graph {
public:
    std::vector<Expression> expressions;
    bool is3D = false;
    bool magnetic = false;               // also is3D: the curves are wires
    FieldOptions field;
    bool antenna = false;                // also is3D: the curves are the wires of an antenna
    AntennaOptions ant;
    bool materials = false;              // the regions are pieces of a material
    MaterialOptions mat;
    MaterialRequest pieces() const;
    int cutPart = 0;                     // what the graph of the cuts has: the strength, or the part along x, y or z
    bool cutLog = false;
    void addCut(const glm::dvec3& from, const glm::dvec3& to);
    int addTable(const std::string& data, int position = -1);     // with the first letter that is free
    int addPart(const std::string& part, const std::string& name, const std::map<std::string, std::string>& sizes = {});    // returns its position
    std::string fitCoil(Expression& coil);         // around a leg of a core, or a message
    bool quantum = false;                // a particle in the potential V
    QuantumOptions quant;
    bool wave = false;                   // a transmission line, with Z(x) and V(t)
    LineOptions tl;
    LineRequest cable() const;
    const std::string& lineError() const { return lineError_; }
    bool motor = false;                  // a stepper motor with its drive
    MotorOptions mot;
    MotorRequest machine() const;
    const std::string& motorError() const { return motorError_; }
    QuantumRequest particle() const;
    const std::string& quantumError() const { return quantumError_; }
    bool simulate = false;               // some lines are equations that evolve in time. Then analyze() decides is3D
    SimulationOptions sim;
    std::shared_ptr<const SimulationRequest> request;   // of the equations, or null when they are not complete
    MathOptions options;
    double defaultMin = -10, defaultMax = 10;  // of new sliders
    double sweepTime = 6;                // seconds that a playing slider takes from side to side
    Values constants;
    Functions functions;

    void analyze();                      // call it after any change
    double exactAt(const Expression& e, double t) const;      // of an equation in time that has a formula. If not, NaN
    long version() const { return version_; }   // changes with each analysis
    bool lookAt(double largest);         // largest visible coordinate. True when analyze is needed
    bool finished();                     // some Job of analyze() finished. True when analyze is needed
    bool loading() const;                // some Job is still running
    void wait();                         // for all of them
    int add(const std::string& text, int position = -1);
    void move(int from, int to);         // changes the order of the list
    void play(Expression& e, bool on);
    void setSlider(Expression& e, double value);  // also rewrites the text
    void prepareExact(const Expression& e) const;  // only when it is needed, because it takes time in long sums
    void moveTo(Expression& e, glm::dvec2 place, glm::dvec2 pixel);   // a point: changes its numbers, or the sliders in them
    static bool movable(const Graph& graph, const Expression& e, int part);
    bool setLimits(Expression& e, const std::string& low, const std::string& high, const std::string& step);   // false when they are not numbers
    bool animate(double seconds);        // moves the sliders that are playing

    bool save(const std::string& path) const;
    enum Written { Everything, Still, Lines };                   // Still: without the values of the sliders that are playing. Lines: of any slider
    void write(std::ostream& file, Written what = Everything) const;
    bool load(const std::string& path);
    bool read(std::istream& file);
    std::string notes;                   // the lines that start with # in the file, after the first one
    figure::Options figure;              // how it is drawn in a document. See figure/figure.h
    std::string view;                    // part of the graph that was visible. The interface writes it and reads it
    static void setProperty(Expression& e, const std::string& name, const std::string& value);   // the ones of the file

    // What the explanations need of a line: see explain/explain.h
    struct Asked {
        Statement statement;
        std::map<std::string, Definition> definitions;    // of all the lines, when some of them have vectors
        Functions functions;
        Values values;
        MathOptions options;
        bool is3D = false;
        std::shared_ptr<const SimulationRequest> request; // of an equation in time
    };
    Asked asked(const Expression& e) const;

private:
    std::vector<Statement> written_;     // as they were read, before their operations were done
    std::map<std::string, Definition> definitions_;
    int nextId_ = 1;
    long version_ = 0;
    double reach_ = 0;                   // power of two, see toGLSL
    bool usesReach_ = false;
    void analyzeLines();                 // all except the equations
    void analyzeEquations();             // in graph_simulation.cpp
    void findFormulas(const SimulationRequest& r);      // of the ordinary equations, with the letters of the sliders
    void interpret(Expression& e, const Statement& s);
    void generate(Expression& e);
    void readTable(Expression& e, std::set<std::string>& points);
    std::map<std::string, NodePtr> tables_;      // the letters that are tables
    void readUnits(std::vector<Statement>& statements, std::map<std::string, size_t>& definedBy, std::vector<size_t>& polars, const std::set<std::string>& names, std::vector<bool>& done);     // in graph_units.cpp
    void lowerVectors(std::vector<Statement>& statements, std::map<std::string, size_t>& definedBy, std::set<std::string>& points, std::vector<Tensor>& tensors, std::vector<char>& forms);
    void interpretTensor(Expression& e, const Statement& s, const Tensor& t, char form, const std::set<std::string>& own);
    void interpretExtremes(Expression& e, const std::vector<NodePtr>& cells, const std::string& signs, const std::set<std::string>& own);
    void interpretShape(Expression& e, const Statement& s, const std::set<std::string>& own);
    void makeShape(Expression& e, Shape shape);
    void paintColor(Expression& e, const NodePtr& color);
    void applyStyles();
    void analyzeCuts(const std::function<double(const std::string&)>& number);
    void analyzeParts(const std::function<double(const std::string&)>& number);
    void analyzePieces(const std::function<double(const std::string&)>& number);   // in graph_materials.cpp
    void analyzeQuantum(const std::function<double(const std::string&)>& number);  // in graph_quantum.cpp
    double partDepth_ = 0;               // of the largest core, for the drawing in 2D
    std::shared_ptr<const Tape> potential_;
    std::string potentialText_, quantumError_;
    void analyzeLine(const std::function<double(const std::string&)>& number);      // in graph_line.cpp
    std::shared_ptr<const Tape> lineOhms_, lineVolts_;
    void analyzeMotor(const std::function<double(const std::string&)>& number);     // in graph_motor.cpp
    std::shared_ptr<const Tape> motorTapes_[4];
    std::string motorText_, motorError_;
    std::string lineText_, lineError_;
    void takeImpulses(Expression& e);
    void interpretSolid(Expression& e, const NodePtr& a, const NodePtr& b);
    void calculateStems(Expression& e, const NodePtr& loop);

    // What takes time in an expression. It is calculated here when it is quick, and if not in a Job
    struct Result {
        std::string error, note;
        Value value;
        std::vector<std::pair<double, double>> points;
        ShaderCode code;
        std::shared_ptr<const Tape> tape;
        std::shared_ptr<const LongFunction> slow;
        std::vector<std::shared_ptr<const LongFunction>> functions;   // of a shape
        std::vector<double> periods;     // of its parameters
        std::vector<Value> values;       // of a matrix
        Extremes extremes;
        NodePtr node;                    // of solve
        Exact exact;
        std::vector<DeltaArrow> arrows;
        std::vector<std::pair<glm::dvec3, glm::dvec3>> arrows3;      // of the stems in 3D
        struct Line { std::vector<Tensor> sides; std::string error, note, solution; bool later = false; };
        std::vector<Line> lines;         // of lowerVectors
        Assumptions assumptions;
        bool valid = false;
    };
    struct Task { JobPtr job; std::shared_ptr<Result> result; bool used = false, waiting = false; };
    struct Loading { JobPtr job; };      // thrown while a Job is calculating it
    class Tasks : public std::map<std::string, Task> {   // by what they calculate
    public:
        ~Tasks() { for (auto& [key, t] : *this) if (t.job) t.job->cancel(); }
    } tasks_, solved_;
    // kind and the content of the nodes identify the result. work must not use this Graph, nor anything that can change
    std::shared_ptr<const Result> calculate(const std::string& kind, const std::vector<NodePtr>& nodes, std::function<void(Result&, const Values&, const Functions&)> work);
    // The same for symbolic mathematics. All the results stay, because they are valid while the signs of the sliders do not change
    std::shared_ptr<const Result> solve(const std::string& kind, const NodePtr& node, const Values& values, const Functions& functions, std::function<void(Result&)> work);
};

#endif // GRAPH_H
