#ifndef MATH_LAYOUT_H
#define MATH_LAYOUT_H

#include "document/mathfield.h"
#include "document/theme.h"

// The places of the pieces of a formula: fractions, roots, limits of a sum... The window (ui/math_view.h) and the figures
// (figure/letters.h) draw it with their own letters, so this part does not know any font.
namespace formula {

// All these are multiples of the size of the letters
const float AXIS = 0.24f;                      // height of the minus sign and of the fraction bars
const float ASCENT = 0.66f, DESCENT = 0.2f;    // of a row with only letters

// Who knows the font. y goes down, and the baseline of the formula is y = 0
struct Letters {
    virtual ~Letters() = default;
    virtual float width(bool italic, float size, const std::string& text) const = 0;
    virtual glm::vec2 extent(float size, const std::string& symbol) const = 0;     // its upper and its lower side, from the baseline
    float smallest = 0;                        // of an exponent
    float fraction = 0.88f;                    // size of the parts of a fraction
    float thinnest = 1, thick = 0.055f;        // of the lines: at least, and for each unit of the size
};
struct Pen {
    virtual ~Pen() = default;
    virtual void text(bool italic, float size, glm::vec2 baseline, Piece piece, const std::string& text) = 0;
    virtual void line(const std::vector<glm::vec2>& points, Piece piece, float width, bool faded) = 0;     // faded: a bracket that is still open
    virtual bool bracket(glm::vec2, float, float, float, bool) { return false; }        // its outer side and the baseline, its upper and lower ends, the size, and if it closes. False: it is drawn with lines
    virtual void empty(glm::vec2, glm::vec2) {}                                     // a place to fill: two corners
};

void layout(MathField& field, float size, const Letters& letters);
// limits: also the places of the limits of an integral that does not have them
void paint(const MathField& field, const Letters& letters, Pen& pen, bool limits = false);

} // namespace formula

#endif // MATH_LAYOUT_H
