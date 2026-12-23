#ifndef RENDERER_H
#define RENDERER_H

#include "graph.h"
#include "theme.h"

#include <glm/glm.hpp>
#include <map>
#include <string>

// Part of the window where the graph is drawn, in pixels from the top left corner
struct Viewport { int x = 0, y = 0, width = 1, height = 1; };

struct View2D {
    glm::dvec2 center{0, 0};
    double unitsPerPixel = 0.02;

    void zoom(double factor, glm::dvec2 around);   // the point "around" does not move
    glm::dvec2 toGraph(glm::dvec2 pixel, const Viewport& v) const;
    glm::dvec2 toPixel(glm::dvec2 point, const Viewport& v) const;
};

struct View3D {
    double yaw = -60, pitch = 25;                  // degrees
    double range = 5;                              // the cube shows from -range to range

    glm::vec3 eye() const;
    glm::mat4 matrix(const Viewport& v, float fieldOfView) const;  // from the cube [-1, 1] to the screen
};

// Distance 1, 2 or 5 (times a power of ten) that is at least minimum
double niceStep(double minimum, int* minorDivisions = nullptr);

class Renderer {
public:
    bool create(std::string& error);
    void destroy();

    // Compiling a function takes about 0.2 s, so only one is compiled in each frame, and none
    // while the user types. Until then the last version of the expression stays on the screen.
    bool typing = false;
    bool pending() const { return pending_; }      // some function is waiting to be compiled

    // windowHeight and scale are in framebuffer pixels. Returns the first error of a shader, if any
    std::string draw(const Graph& graph, const View2D& view, const Viewport& v, int windowHeight, float scale, const Settings& settings);
    std::string draw(const Graph& graph, const View3D& view, const Viewport& v, int windowHeight, float scale, const Settings& settings);

private:
    struct Program { unsigned int id = 0; std::string error; bool used = false; };
    std::map<std::string, Program> programs_;      // by source, to compile each function once
    unsigned int grid_ = 0, basic_ = 0, curve_ = 0;
    unsigned int samples_ = 0, samplesTarget_ = 0, tables_ = 0;   // textures and framebuffer
    int samplesSize_ = 0;
    unsigned int quadVao_ = 0, quadVbo_ = 0, meshVao_ = 0, meshVbo_ = 0, meshEbo_ = 0, lineVao_ = 0, lineVbo_ = 0;
    int meshIndices_ = 0, meshSize_ = 0;
    std::map<int, Expression> shown_;              // last version drawn, by id
    bool pending_ = false, compiled_ = false;

    // Returns null when there is nothing to draw yet. e can change to the last version
    const Program* program(const Expression*& e, std::string& error);
    void startFrame() { pending_ = compiled_ = false; }
    void removeUnused();
    void createMesh(int size);
    void setValues(unsigned int program, const Graph& graph, const Expression& e);
};

#endif // RENDERER_H
