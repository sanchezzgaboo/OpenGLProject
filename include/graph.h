#ifndef GRAPH_H
#define GRAPH_H

#include "settings.h"
#include "tape.h"

#include <map>

// What an expression draws, after looking at the whole list
enum class Kind {
    Empty,
    Error,
    Definition,   // function that is not drawn
    Slider,       // a = 2
    Constant,     // b = 2a, or only a number
    CurveY,       // y = f(x)
    CurveX,       // x = f(y)
    Implicit,     // F(x, y) = 0
    Stem,         // stem_(n=1)^10 f(n)
    Surface,      // z = f(x, y)
    Implicit3D,   // F(x, y, z) = 0
    Loading       // it needs a long calculation, and Expression::job is doing it
};

struct Expression {
    // Edited by the user
    std::string text;
    int color = 0;                       // position in the palette
    bool visible = true;
    double sliderMin = -10, sliderMax = 10;
    double step = 0;                     // of the slider. 0: as small as needed
    bool playing = false;
    int direction = 1;                   // of the animation
    double exactValue = 0;               // of the animation, because the text is rounded

    // Written by Graph::analyze
    Kind kind = Kind::Empty;
    std::string error;
    std::vector<std::string> missing;    // letters without a value
    std::string name;                    // constant or function that it defines
    Value value;                         // Slider and Constant
    std::string note;                    // something that the user should know, not an error
    std::vector<std::pair<double, double>> points;  // Stem
    int inequality = 0;                  // -1: fill where F < 0, 1: where F > 0
    NodePtr function;                    // f or F, see Kind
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

class Graph {
public:
    std::vector<Expression> expressions;
    bool is3D = false;
    MathOptions options;
    double defaultMin = -10, defaultMax = 10;  // of new sliders
    double sweepTime = 6;                // seconds that a playing slider takes from side to side
    Values constants;
    Functions functions;

    void analyze();                      // call it after any change
    long version() const { return version_; }   // changes with each analysis
    bool lookAt(double largest);         // largest visible coordinate. True when analyze is needed
    bool finished();                     // some Job of analyze() finished. True when analyze is needed
    bool loading() const;                // some Job is still running
    void wait();                         // for all of them
    int add(const std::string& text, int position = -1);
    void setSlider(Expression& e, double value);  // also rewrites the text
    void prepareExact(const Expression& e) const;  // only when it is needed, because it takes time in long sums
    bool setLimits(Expression& e, const std::string& low, const std::string& high, const std::string& step);   // false when they are not numbers
    bool animate(double seconds);        // moves the sliders that are playing

    bool save(const std::string& path) const;
    bool load(const std::string& path);

private:
    int nextId_ = 1;
    long version_ = 0;
    double reach_ = 0;                   // power of two, see toGLSL
    bool usesReach_ = false;
    void interpret(Expression& e, const Statement& s);
    void generate(Expression& e);
    void calculateStems(Expression& e, const NodePtr& loop);

    // What takes time in an expression. It is calculated here when it is quick, and if not in a Job
    struct Result {
        std::string error, note;
        Value value;
        std::vector<std::pair<double, double>> points;
        ShaderCode code;
        std::shared_ptr<const Tape> tape;
        std::shared_ptr<const LongFunction> slow;
        bool valid = false;
    };
    struct Task { JobPtr job; std::shared_ptr<Result> result; bool used = false, waiting = false; };
    struct Loading { JobPtr job; };      // thrown while a Job is calculating it
    class Tasks : public std::map<std::string, Task> {   // by what they calculate
    public:
        ~Tasks() { for (auto& [key, t] : *this) t.job->cancel(); }
    } tasks_;
    // kind and the content of the nodes identify the result. work must not use this Graph, nor anything that can change
    std::shared_ptr<const Result> calculate(const std::string& kind, const std::vector<NodePtr>& nodes, std::function<void(Result&, const Values&, const Functions&)> work);
};

#endif // GRAPH_H
