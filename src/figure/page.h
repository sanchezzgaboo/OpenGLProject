#ifndef PAGE_H
#define PAGE_H

#include <glm/glm.hpp>
#include <memory>
#include <string>
#include <vector>

// A drawing on paper: lines, regions, texts and images, in points (1/72 of an inch) from the lower left corner.
// figure.h makes it, and write.h writes it as PDF, SVG, PNG or LaTeX
namespace figure {

struct Path {
    std::string verbs;                         // M: move, L: line, C: curve of Bezier, Z: back to the start
    std::vector<glm::dvec2> points;            // one for M and for L, and three for C
    void move(glm::dvec2 p) { verbs += 'M'; points.push_back(p); }
    void line(glm::dvec2 p) { verbs += 'L'; points.push_back(p); }
    void curve(glm::dvec2 a, glm::dvec2 b, glm::dvec2 c) { verbs += 'C'; points.push_back(a); points.push_back(b); points.push_back(c); }
    void close() { verbs += 'Z'; }
    void add(const Path& other, glm::dvec2 at = glm::dvec2(0), double degrees = 0);      // moved and turned
    bool empty() const { return verbs.empty(); }
};
Path circle(glm::dvec2 center, double radius);
Path box(glm::dvec2 low, glm::dvec2 high);
// As lines, for the ones that do not have curves. Each piece says if it is closed
struct Flat { std::vector<glm::dvec2> points; bool closed; };
std::vector<Flat> flatten(const Path& path, double error);

struct Image { int width = 0, height = 0; std::vector<unsigned char> pixels; };       // rows from the top, with red, green, blue and opacity

struct Item {
    enum Type { Stroke, Fill, Text, Picture } type = Stroke;
    glm::vec3 color{0};
    double opacity = 1;
    int clip = -1;                             // position in Page::clips: nothing of it is drawn outside
    Path path;                                 // of Stroke and Fill
    bool holes = false;                        // of Fill: a region inside of another one is a hole
    double width = 1;                          // of Stroke
    std::vector<double> dash;                  // lengths of the lines and of the spaces
    bool round = true;                         // the ends of the lines
    // Text. at is the place, and side says which part of the text is there: 0 its left or its bottom, 0.5 its middle, 1 its right or its top.
    // side.y < 0: the baseline
    std::string text;
    double size = 9, degrees = 0;
    glm::dvec2 at{0}, side{0};
    // Picture
    std::shared_ptr<const Image> image;
    glm::dvec2 low{0}, high{0};
};

struct Page {
    double width = 0, height = 0;
    std::vector<Item> items;
    struct Box { glm::dvec2 low, high; };
    std::vector<Box> clips;

    Item& stroke(Path path, glm::vec3 color, double width) { Item i; i.path = std::move(path); i.color = color; i.width = width; items.push_back(std::move(i)); return items.back(); }
    Item& fill(Path path, glm::vec3 color) { Item i; i.type = Item::Fill; i.path = std::move(path); i.color = color; items.push_back(std::move(i)); return items.back(); }
    Item& text(const std::string& text, glm::dvec2 at, glm::dvec2 side, double size, glm::vec3 color) { Item i; i.type = Item::Text; i.text = text; i.at = at; i.side = side; i.size = size; i.color = color; items.push_back(std::move(i)); return items.back(); }
};

} // namespace figure

#endif // PAGE_H
