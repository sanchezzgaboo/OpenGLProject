// From rgb, hsv, okhsv, oklab and oklch to the numbers of the screen
#include "drawing/colors.h"

#include <algorithm>

namespace {
using namespace glm;
#include "../../res/shaders/Colors.glsl"
} // namespace

const std::vector<std::string> COLOR_SPACES = {"rgb", "hsv", "okhsv", "oklab", "oklch"};

bool isColorSpace(const std::string& name) { return std::find(COLOR_SPACES.begin(), COLOR_SPACES.end(), name) != COLOR_SPACES.end(); }

glm::vec3 toRgb(const std::string& space, glm::vec3 c) {
    const glm::vec3 r = space == "rgb" ? k_rgb(c) : space == "hsv" ? k_hsv(c) : space == "okhsv" ? k_okhsv(c) : space == "oklab" ? k_oklab(c) : k_oklch(c);
    return glm::any(glm::isnan(r)) ? glm::vec3(0) : r;
}
