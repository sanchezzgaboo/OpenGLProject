#ifndef LETTERS_H
#define LETTERS_H

#include "figure/page.h"

// A text with formulas between $, as in LaTeX, written with the letters of LaTeX: Voltage $v_L$ (V).
// They are drawn as paths, so the file needs no font
namespace figure {

struct Written { Path ink; double width = 0, ascent = 0, descent = 0; };    // y goes up, and the baseline starts at 0, 0
Written write(const std::string& text, double size);

// The same text without what LaTeX would not understand outside of the formulas: % & # _ and the signs that its fonts do not have
std::string forLatex(const std::string& text);

} // namespace figure

#endif // LETTERS_H
