#ifndef WRITE_H
#define WRITE_H

// The files of a figure: PDF, SVG, PNG, and the ones of LaTeX

#include "figure/page.h"

namespace figure {

// The contents of a file with the drawing
std::string pdf(const Page& page, bool letters = true);        // letters: false for the one that LaTeX completes
std::string svg(const Page& page);
std::string png(const Page& page, double dpi, bool transparent);
// The texts, that LaTeX writes over the drawing with the letters of the document. picture: the name of the PDF without them
std::string latexText(const Page& page, const std::string& picture);

// The points of the drawing. scale: pixels for each point. paper: a white background
Image paint(const Page& page, double scale, bool paper);

} // namespace figure

#endif // WRITE_H
