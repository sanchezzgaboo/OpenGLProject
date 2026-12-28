#ifndef COLORS_H
#define COLORS_H

#include <glm/glm.hpp>
#include <string>
#include <vector>

// Colors written by the user, such as C = rgb(86, 101, 179)
extern const std::vector<std::string> COLOR_SPACES;      // rgb, hsv, okhsv, oklab, oklch
bool isColorSpace(const std::string& name);
glm::vec3 toRgb(const std::string& space, glm::vec3 c);  // from 0 to 1

#endif // COLORS_H
