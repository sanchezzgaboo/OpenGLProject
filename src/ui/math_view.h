#ifndef MATH_VIEW_H
#define MATH_VIEW_H

#include "imgui.h"
#include "document/mathfield.h"
#include "document/theme.h"

// Draws the formulas of MathField: fractions, roots, limits of a sum...
struct MathView {
    ImFont* regular = nullptr;
    ImFont* italic = nullptr;                  // of the letters
    const Theme* theme = nullptr;
    bool colored = true;
    bool limits = true;                        // places of the limits of an integral that does not have them

    // Calculates the size and the position of everything. The baseline of the formula is y = 0
    void layout(MathField& field, float size) const;
    // position: left end of the baseline
    void draw(ImDrawList* list, const MathField& field, ImVec2 position, float alpha = 1) const;
    void drawCursor(ImDrawList* list, const MathField& field, ImVec2 position, ImU32 color, float width) const;
    void drawSelection(ImDrawList* list, const MathField& field, ImVec2 position, ImU32 color) const;
    // Place of the cursor for a click, relative to the same position
    static MathCursor hit(MathField& field, ImVec2 point);
    static float cursorX(const MathCursor& cursor);

private:
    void measure(MathBlock& block, float size) const;
    void place(MathBlock& block, float x, float y) const;
    void paint(ImDrawList* list, const MathBlock& block, ImVec2 origin, float alpha) const;
};

#endif // MATH_VIEW_H
