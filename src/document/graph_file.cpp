// The file of a graph (.graph), which is also the one of each example: a line of text for each thing
#include "document/graph_parts.h"
#include "algebra/facts.h"
#include "algebra/series.h"
#include "algebra/vectors.h"
#include "drawing/colors.h"
#include "numeric/fit.h"
#include "numeric/region3d.h"

#include <numeric>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <sstream>
#include <thread>

using namespace reading;

// Each line has its properties, " : " and the text. The ones with their normal value are not written
bool Graph::save(const std::string& path) const {
    std::ofstream file(std::filesystem::u8path(path));
    write(file);
    file.flush();
    return file.good();
}

void Graph::write(std::ostream& file, Written what) const {
    file << "OpenGLGrapher 3\n";
    if (what == Everything) { std::istringstream in(notes); for (std::string line; std::getline(in, line);) file << "# " << line << '\n'; }
    file << (motor ? "Motor " + mot.text() : wave ? "Line " + tl.text() : quantum ? "Quantum " + quant.text() : simulate ? "Equations " + sim.text() : materials ? "Materials " + mat.text() : antenna ? "Antenna " + ant.text() : magnetic ? "Magnetic " + field.text() : is3D ? "3D" : "2D");
    if (cutPart) file << " cutpart=" << cutPart;
    if (cutLog) file << " cutlog=1";
    if (what == Everything && !view.empty()) file << " view=" << view;
    if (what != Lines) { std::istringstream all(figure.text()); for (std::string word; all >> word;) file << " figure." << word; }
    file << '\n';
    file.precision(17);
    const auto text = [&](const char* name, std::string value) {
        value.erase(std::remove(value.begin(), value.end(), ' '), value.end());
        if (!value.empty()) file << name << '=' << value << ' ';
    };
    for (const Expression& e : expressions) {
        const Style& s = e.style;
        const bool moves = (what == Still && e.playing) || (what == Lines && e.kind == Kind::Slider);
        file << "color=" << e.color << ' ';
        if (!e.visible) file << "hidden=1 ";
        if (!moves && (e.sliderMin != -10 || e.sliderMax != 10)) file << "min=" << e.sliderMin << " max=" << e.sliderMax << ' ';
        if (e.step != 0) file << "step=" << e.step << ' ';
        if (e.animation != Animation::Bounce) file << "animation=" << (int)e.animation << ' ';
        if (e.speed != 1) file << "speed=" << e.speed << ' ';
        if (what == Everything && e.playing) file << "playing=1 ";
        if (!s.lines) file << "lines=0 ";
        if (!s.fill) file << "fill=0 ";
        if (s.dash) file << "dash=" << s.dash << ' ';
        if (s.custom >= 0) file << "custom=" << s.custom << ' ';
        text("current", e.current);
        if (e.probe) file << "probe=1 ";
        if (e.wall) file << "wall=1 ";
        for (auto [name, value] : e.start) if (value.find_first_not_of(' ') != std::string::npos) { std::replace(value.begin(), value.end(), ' ', '~'); file << "at_" << name << '=' << value << ' '; }
        text("opacity", s.opacity); text("width", s.width); text("fillopacity", s.fillOpacity); text("colorname", s.colorName);
        for (const auto& [name, limits] : e.domain) { text(("from_" + name).c_str(), limits.first); text(("to_" + name).c_str(), limits.second); }
        file << ": " << (moves ? e.name : e.text) << '\n';
    }
}

void Graph::setProperty(Expression& e, const std::string& name, const std::string& value) {
    Style& s = e.style;
    const double number = std::atof(value.c_str());
    const int whole = (int)std::clamp(number, -1.0, 16777215.0);
    if (name == "color") e.color = whole;
    else if (name == "hidden") e.visible = whole == 0;
    else if (name == "min") e.sliderMin = number;
    else if (name == "max") e.sliderMax = number;
    else if (name == "step") e.step = number;
    else if (name == "animation") e.animation = (Animation)std::clamp(whole, 0, 3);
    else if (name == "playing") e.playing = whole != 0;
    else if (name == "speed") e.speed = std::clamp(number, 0.05, 20.0);
    else if (name == "lines") s.lines = whole != 0;
    else if (name == "fill") s.fill = whole != 0;
    else if (name == "dash") s.dash = std::clamp(whole, 0, 3);
    else if (name == "custom") s.custom = whole;
    else if (name == "current") e.current = value;
    else if (name == "probe") e.probe = whole != 0;
    else if (name == "wall") e.wall = whole != 0;
    else if (name.rfind("at_", 0) == 0) { std::string& t = e.start[name.substr(3)]; t = value; std::replace(t.begin(), t.end(), '~', ' '); }
    else if (name == "opacity") s.opacity = value;
    else if (name == "width") s.width = value;
    else if (name == "fillopacity") s.fillOpacity = value;
    else if (name == "colorname") s.colorName = value;
    else if (name.rfind("from_", 0) == 0) e.domain[name.substr(5)].first = value;
    else if (name.rfind("to_", 0) == 0) e.domain[name.substr(3)].second = value;
}

bool Graph::load(const std::string& path) {
    std::ifstream file(std::filesystem::u8path(path));
    return read(file);
}

bool Graph::read(std::istream& file) {
    std::string line;
    if (!std::getline(file, line) || line.rfind("OpenGLGrapher ", 0) != 0 || line.size() < 15 || line[14] < '1' || line[14] > '3') return false;
    const int version = line[14] - '0';
    std::string text;
    while (std::getline(file, line) && line[0] == '#') {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        text += (text.empty() ? "" : "\n") + line.substr(std::min<size_t>(line.size(), line.size() > 1 && line[1] == ' ' ? 2 : 1));
    }
    if (!file) return false;
    notes = text;
    view.clear();
    figure = ::figure::Options{};
    magnetic = line.rfind("Magnetic", 0) == 0;
    antenna = line.rfind("Antenna", 0) == 0;
    materials = line.rfind("Materials", 0) == 0;
    mat = MaterialOptions{};
    cutPart = 0; cutLog = false;
    quantum = line.rfind("Quantum", 0) == 0;
    quant = QuantumOptions{};
    wave = line.rfind("Line", 0) == 0;
    tl = LineOptions{};
    motor = line.rfind("Motor", 0) == 0;
    mot = MotorOptions{};
    is3D = magnetic || antenna || line.rfind("3D", 0) == 0;
    simulate = line.rfind("Equations", 0) == 0;
    field = FieldOptions{};
    ant = AntennaOptions{};
    sim = SimulationOptions{};
    {
        std::istringstream in(line);
        for (std::string word; in >> word;) if (const size_t equal = word.find('='); equal != std::string::npos) {
            if (word.rfind("view=", 0) == 0) view = word.substr(5);
            else if (word.rfind("figure.", 0) == 0) figure.set(word.substr(7, equal - 7), word.substr(equal + 1));
            else if (word.rfind("cutpart=", 0) == 0) cutPart = std::clamp(std::atoi(word.c_str() + 8), 0, 3);
            else if (word.rfind("cutlog=", 0) == 0) cutLog = word[7] == '1';
            else if (motor) mot.set(word.substr(0, equal), word.substr(equal + 1));
            else if (wave) tl.set(word.substr(0, equal), word.substr(equal + 1));
            else if (quantum) quant.set(word.substr(0, equal), word.substr(equal + 1));
            else if (materials) mat.set(word.substr(0, equal), word.substr(equal + 1));
            else if (antenna) ant.set(word.substr(0, equal), word.substr(equal + 1));
            else if (magnetic) field.set(word.substr(0, equal), word.substr(equal + 1));
            else if (simulate) sim.set(word.substr(0, equal), word.substr(equal + 1));
        }
    }
    expressions.clear();
    while (std::getline(file, line)) {
        std::istringstream in(line);
        Expression e;
        if (version < 3) {                             // the first one did not have the step
            if (!(in >> e.color >> e.visible >> e.sliderMin >> e.sliderMax) || (version == 2 && !(in >> e.step))) continue;
        } else {
            for (std::string word; in >> word && word != ":";) {
                const size_t equal = word.find('=');
                if (equal == std::string::npos) continue;
                const std::string name = word.substr(0, equal), value = word.substr(equal + 1);
                setProperty(e, name, value);
            }
        }
        std::getline(in >> std::ws, e.text);
        if (!e.text.empty() && e.text.back() == '\r') e.text.pop_back();
        e.color = std::clamp(e.color, 0, PALETTE_SIZE - 1);
        if (!(e.sliderMin < e.sliderMax)) { e.sliderMin = -10; e.sliderMax = 10; }
        if (!(e.step >= 0)) e.step = 0;
        e.id = nextId_++;
        expressions.push_back(e);
    }
    return true;
}
