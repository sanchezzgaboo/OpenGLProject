// Reads and writes the file of the settings. See settings.h
#include "document/settings.h"
#include "document/theme.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <type_traits>

// Calls f("name", value) for every setting
template <class S, class F>
static void eachSetting(S& s, F f) {
    f("theme", s.theme); f("accent", s.accent); f("interfaceSize", s.interfaceSize); f("panelWidth", s.panelWidth);
    f("showList", s.showList); f("showOptions", s.showOptions); f("showCuts", s.showCuts); f("showTime", s.showTime); f("showCircuit", s.showCircuit); f("showLegend", s.showLegend); f("showButtons", s.showButtons); f("showNotes", s.showNotes); f("fitOptions", s.fitOptions);
    f("mathFont", s.mathFont); f("highlight", s.highlight);
    for (int i = 0; i < THEME_COLORS + PALETTE_SIZE; i++) f(("color" + std::to_string(i)).c_str(), s.colors[i]);
    f("lineWidth", s.lineWidth); f("regionOpacity", s.regionOpacity); f("minorGrid", s.minorGrid); f("majorGrid", s.majorGrid);
    f("axes", s.axes); f("numbers", s.numbers); f("trace", s.trace); f("points", s.points); f("gridSpacing", s.gridSpacing);
    f("box", s.box); f("floorGrid", s.floorGrid); f("axes3D", s.axes3D); f("numbers3D", s.numbers3D);
    f("surfaceLines", s.surfaceLines); f("crossings", s.crossings); f("mesh", s.mesh); f("meshSize", s.meshSize); f("fieldOfView", s.fieldOfView);
    f("zoomSpeed", s.zoomSpeed); f("turnSpeed", s.turnSpeed); f("invertWheel", s.invertWheel);
    f("alsoI", s.math.alsoI); f("degrees", s.math.degrees); f("complexAs", s.math.complexAs); f("maxTerms", s.math.maxTerms); f("exact", s.math.exact); f("formulas", s.math.formulas);
    f("digits", s.digits); f("polar", s.polar); f("sliderMin", s.sliderMin); f("sliderMax", s.sliderMax); f("sweepTime", s.sweepTime);
    f("vsync", s.vsync); f("restore", s.restore); f("performance", s.performance);
}

bool Settings::set(const std::string& name, const std::string& value) {
    bool found = false;
    eachSetting(*this, [&](const char* key, auto& target) {
        if (name != key) return;
        found = true;
        std::istringstream in(value);
        std::remove_reference_t<decltype(target)> v;
        if (in >> v) target = v;
    });
    correct();
    return found;
}

void Settings::correct() {
    auto limit = [](auto& value, auto low, auto high) {
        if (!(value >= low)) value = low;
        if (value > high) value = high;
    };
    limit(theme, 0, THEME_COUNT - 1); limit(accent, 0, PALETTE_SIZE - 1); limit(interfaceSize, 0.7f, 2.0f); limit(panelWidth, 280, 900);
    for (int& c : colors) limit(c, -1, 0xFFFFFF);
    limit(lineWidth, 1.0f, 8.0f); limit(regionOpacity, 0.05f, 0.8f); limit(gridSpacing, 50.0f, 200.0f);
    limit(meshSize, 60, 480); limit(fieldOfView, 20.0f, 90.0f); limit(zoomSpeed, 0.2f, 4.0f); limit(turnSpeed, 0.2f, 4.0f);
    limit(math.complexAs, 0, 3); limit(math.maxTerms, 10, 5000); limit(digits, 2, 15); limit(sweepTime, 1.0, 60.0);
    if (!(sliderMin < sliderMax) || !std::isfinite(sliderMax - sliderMin)) { sliderMin = -10; sliderMax = 10; }
}

bool Settings::save(const std::string& path) const {
    std::ofstream file(std::filesystem::u8path(path));
    file.precision(9);
    eachSetting(*this, [&](const char* key, const auto& value) { file << key << ' ' << value << '\n'; });
    return file.good();
}

void Settings::load(const std::string& path) {
    std::ifstream file(std::filesystem::u8path(path));
    std::string key, value;
    while (file >> key >> value) set(key, value);
}
