#ifndef RENDERER_PARTS_H
#define RENDERER_PARTS_H

#include "render/renderer.h"

#include "render/gl_debug.h"
#include <glm/gtc/type_ptr.hpp>
#include <initializer_list>

// What the files renderer*.cpp share. Nobody else uses it:
//   view.cpp            the part of the graph that is visible
//   renderer.cpp        the programs of the graphics card, what the processor calculates for them, and the image that is kept
//   renderer_2d.cpp     the plane: grid, regions, curves, dashes, points
//   renderer_3d.cpp     the space: surfaces, solids, curves, arrows, fields, meshes
//   renderer_gas.cpp    smoke and hot air
namespace painting {

inline int at(unsigned int program, const char* name) { return glGetUniformLocation(program, name); }
struct PathVertex { glm::vec4 place; glm::vec3 point, side; };    // see Path.shader

void begin(const Viewport& v, glm::vec3 background);
unsigned long long contentKey(const Graph& graph, const Expression& e, double range);      // it changes with everything that its function depends on
std::string placeText(std::initializer_list<double> numbers);
bool manyTerms(const Expression& e);
bool storedHeights(const Expression& e);
bool smokes(const Graph& graph, const Expression& e);                 // the regions of air where the smoke comes from would hide it

} // namespace painting

glm::vec3 signedColor(double part);        // in ui/simulation.cpp
void set(unsigned int p, const char* name, float v);                  // a value of a program
void set(unsigned int p, const char* name, int v);
void set(unsigned int p, const char* name, glm::vec2 v);
void set(unsigned int p, const char* name, glm::vec3 v);
void set(unsigned int p, const char* name, const glm::mat4& v);

#endif // RENDERER_PARTS_H
