// The part of the graph that is visible, in 2D and in 3D, and the numbers of the axes
#include "render/renderer.h"

#include <cmath>
#include <glm/gtc/matrix_transform.hpp>

double niceStep(double minimum, int* minorDivisions) {
    const double power = std::pow(10.0, std::floor(std::log10(minimum)));
    const double m = minimum / power;
    const double digit = m <= 1.000001 ? 1 : m <= 2.000001 ? 2 : m <= 5.000001 ? 5 : 10;
    if (minorDivisions) *minorDivisions = digit == 2 ? 4 : 5;
    return digit * power;
}

void View2D::zoom(double factor, glm::dvec2 around) {
    // The same factor in both axes, so their proportion does not change
    const double smallest = precision * std::max({1.0, std::fabs(center.x), std::fabs(center.y)});
    const double low = std::min(unitsPerPixel.x, unitsPerPixel.y), high = std::max(unitsPerPixel.x, unitsPerPixel.y);
    if (factor < 1) factor = std::min(1.0, std::max(factor, smallest / low));
    else factor = std::max(1.0, std::min(factor, 1e12 / high));
    center = around + (center - around) * factor;
    unitsPerPixel *= factor;
}
glm::dvec2 View2D::toGraph(glm::dvec2 p, const Viewport& v) const {
    return {center.x + (p.x - v.x - v.width * 0.5) * unitsPerPixel.x, center.y - (p.y - v.y - v.height * 0.5) * unitsPerPixel.y};
}
glm::dvec2 View2D::toPixel(glm::dvec2 g, const Viewport& v) const {
    return {(g.x - center.x) / unitsPerPixel.x + v.x + v.width * 0.5, (center.y - g.y) / unitsPerPixel.y + v.y + v.height * 0.5};
}

static glm::vec3 turnedEye(const View3D& v) {
    const double a = glm::radians(v.yaw), b = glm::radians(v.pitch);
    return glm::vec3(glm::dvec3(std::cos(b) * std::cos(a), std::cos(b) * std::sin(a), std::sin(b)) * 5.0);
}

glm::vec3 View3D::eye() const {
    const glm::vec3 e = turnedEye(*this);
    return (upright ? glm::vec3(e.x, e.z, -e.y) : e) / (float)nearer + glm::vec3(center / range);
}
glm::mat4 View3D::matrix(const Viewport& v, float fieldOfView) const {
    const float aspect = (float)v.width / (float)std::max(v.height, 1);
    // In a narrow window the angle grows, so the cube always fits
    const float fov = 2 * std::atan(std::tan(glm::radians(fieldOfView * 0.5f)) / std::min(aspect, 1.0f));
    const glm::mat4 turn = upright ? glm::mat4(glm::vec4(1, 0, 0, 0), glm::vec4(0, 0, 1, 0), glm::vec4(0, -1, 0, 0), glm::vec4(0, 0, 0, 1)) : glm::mat4(1);
    const float by = (float)enlarge;
    const glm::mat4 place = glm::scale(glm::mat4(1), glm::vec3(by, by, 1)) * glm::translate(glm::mat4(1), glm::vec3(glm::vec2(shift), 0));      // of what is already on the image
    return place * glm::perspective(fov, aspect, 0.5f, 40.0f) * glm::lookAt(turnedEye(*this), glm::vec3(0), glm::vec3(0, 0, 1)) * turn * glm::translate(glm::scale(glm::mat4(1), glm::vec3((float)nearer)), glm::vec3(-center / range));
}
