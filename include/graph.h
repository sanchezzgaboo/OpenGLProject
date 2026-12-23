#ifndef GRAPH_H
#define GRAPH_H

#include "expression.h"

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
    Surface,      // z = f(x, y)
    Implicit3D    // F(x, y, z) = 0
};

struct Expression {
    // Edited by the user
    std::string text;
    int color = 0;                       // position in the palette
    bool visible = true;
    double sliderMin = -10, sliderMax = 10;
    bool playing = false;
    int direction = 1;                   // of the animation
    double exactValue = 0;               // of the animation, because the text is rounded

    // Written by Graph::analyze
    Kind kind = Kind::Empty;
    std::string error;
    std::vector<std::string> missing;    // letters without a value
    std::string name;                    // constant or function that it defines
    double value = 0;                    // Slider and Constant
    int inequality = 0;                  // -1: fill where F < 0, 1: where F > 0
    NodePtr function;                    // f or F, see Kind
    std::string glsl;                    // functions and uniforms for the shaders, with F(x, y, z)
    std::vector<std::string> uniforms;   // constants used by the code

    int id = 0;                          // does not change while the program runs
};

class Graph {
public:
    std::vector<Expression> expressions;
    bool is3D = false;
    bool dark = false;                   // colors of the interface
    Values constants;
    Functions functions;

    void analyze();                      // call it after any change
    int add(const std::string& text, int position = -1);
    void setSlider(Expression& e, double value);  // also rewrites the text
    bool animate(double seconds);        // moves the sliders that are playing

    bool save(const std::string& path) const;
    bool load(const std::string& path);

private:
    int nextId_ = 1;
    void interpret(Expression& e, const Statement& s);
    void generate(Expression& e);
};

const int PALETTE_SIZE = 7;

#endif // GRAPH_H
