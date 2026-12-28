#ifndef THEME_H
#define THEME_H

// The colors of the interface, of the graph and of the formulas

#include "document/settings.h"

#include <glm/glm.hpp>

// Kinds of pieces of a formula, to color them
enum class Piece { Text, Number, Function, Keyword, Constant, Variable, Operator };

struct Theme {
    glm::vec3 graph[THEME_COLORS];        // background, small grid, large grid, axes and numbers
    glm::vec3 palette[PALETTE_SIZE];      // of the expressions
    // Interface
    glm::vec3 panel, window, field, fieldHovered, border, title, text, dimText, error;
    // Pieces of an expression, in the order of Piece
    glm::vec3 syntax[7];
    bool dark;

    glm::vec3 background() const { return graph[0]; }
    glm::vec3 minorGrid() const { return graph[1]; }
    glm::vec3 majorGrid() const { return graph[2]; }
    glm::vec3 axis() const { return graph[3]; }
    glm::vec3 numbers() const { return graph[4]; }
};

const int THEME_COUNT = 4;
extern const char* const THEME_NAMES[THEME_COUNT];

const Theme& baseTheme(int index);
Theme currentTheme(const Settings& settings);     // with the colors changed by the user

glm::vec3 fromHex(int color);
int toHex(glm::vec3 color);

#endif // THEME_H
