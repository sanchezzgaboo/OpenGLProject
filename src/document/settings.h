#ifndef SETTINGS_H
#define SETTINGS_H

// What the user chooses in the window Settings, and the last place of the windows. It is saved in a text file

#include "language/expression.h"

#include <string>

const int PALETTE_SIZE = 7;
const int THEME_COLORS = 5;      // background, small grid, large grid, axes and numbers

// Everything that the user can change in the Settings window. The names used in
// the file are in settings.cpp, in eachSetting.
struct Settings {
    // Appearance
    int theme = 0;               // position in THEME_NAMES
    int accent = 0;              // color of the buttons, position in the palette
    float interfaceSize = 1;
    int panelWidth = 440;        // of the windows at the left side, when their layout is the first one
    bool showList = true, showOptions = true, showCuts = true, showTime = true, showCircuit = true, showLegend = true, showButtons = true, showNotes = true;   // windows that are not closed
    bool fitOptions = true;      // the options of the simulations have the height that they need
    bool mathFont = true;        // expressions with letters like the ones of a book
    bool highlight = true;       // colors in the expressions
    int colors[THEME_COLORS + PALETTE_SIZE] = {-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1};  // 0xRRGGBB, or -1 for the ones of the theme

    // Graph in 2D
    float lineWidth = 2.6f;
    float regionOpacity = 0.22f;
    bool minorGrid = true, majorGrid = true, axes = true, numbers = true;
    bool trace = true;           // coordinates of the curve under the mouse
    bool points = true;          // roots, maximums, minimums and intersections of the selected curve
    float gridSpacing = 90;      // smallest distance between numbers, in pixels

    // Graph in 3D
    bool box = true, floorGrid = true, axes3D = true, numbers3D = true, surfaceLines = true;
    bool mesh = false;           // the points and lines where the simulations calculate, also in 2D
    bool crossings = true;       // curves where two surfaces cross
    int meshSize = 240;          // squares on each side of a surface
    float fieldOfView = 46;      // degrees

    // Mouse
    float zoomSpeed = 1, turnSpeed = 1;
    bool invertWheel = false;

    // Numbers and sliders
    MathOptions math;
    int digits = 6;
    bool polar = true;           // also show the magnitude and argument of complex results
    double sliderMin = -10, sliderMax = 10, sweepTime = 6;

    // Program
    bool vsync = true;
    bool restore = true;         // open the last list
    bool performance = false;    // window with the speed and what the program uses

    bool set(const std::string& name, const std::string& value);   // false if the name does not exist
    bool save(const std::string& path) const;
    void load(const std::string& path);

private:
    void correct();              // values out of range, for example in an edited file
};

#endif // SETTINGS_H
