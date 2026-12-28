// What the list says about a quantum particle: its potential V
#include "document/graph.h"

#include <algorithm>
#include <cmath>

QuantumRequest Graph::particle() const {
    QuantumRequest r;
    r.options = quant;
    r.potential = potential_;
    r.content = potentialText_;
    return r;
}

void Graph::analyzeQuantum(const std::function<double(const std::string&)>& number) {
    QuantumOptions& o = quant;
    const auto option = [&](const std::string& text, double usual, double low, double high) { if (text.find_first_not_of(' ') == std::string::npos) return usual; const double v = number(text); return std::isfinite(v) ? std::clamp(v, low, high) : usual; };
    o.heavy = option(o.mass, 1, 1e-6, 1e9);
    o.from = option(o.low, -10, -1e9, 1e9);
    o.to = option(o.high, 10, -1e9, 1e9);
    o.reach = option(o.high, 0, 0, 1e9);
    o.protons = option(o.charge, 1, 1e-3, 1e6);
    const double size = o.to - o.from;
    o.x0 = option(o.place, o.from + 0.3 * size, -1e9, 1e9);
    o.sigma = option(o.width, 0.05 * size, 1e-9, 1e9);
    o.wave = option(o.speed, 0, -1e9, 1e9);
    o.y0 = option(o.placeY, (o.from + o.to) / 2, -1e9, 1e9);
    o.waveY = option(o.speedY, 0, -1e9, 1e9);
    o.span = option(o.time, 0, 0, 1e12);
    o.screen = option(o.detector, o.from + 0.8 * size, o.from, o.to);
    o.seconds = option(o.rate, 0, 0, 1e12);
    potential_ = nullptr;
    potentialText_.clear();
    quantumError_.clear();
    const auto f = functions.find("V");
    if (f == functions.end() || !f->second.body) return;
    const size_t needed = o.space == QuantumOptions::Plane ? 2 : 1;
    std::vector<std::string> names = f->second.params;
    if (names.size() > needed) { quantumError_ = "V has more letters than this space"; return; }
    std::set<std::string> used;
    collectVariables(f->second.body, used, &functions);
    if (names.size() < needed && !names.empty()) names.push_back("y");
    // It is only drawn along a line. In the others it would be a curve or a surface over the drawing
    if (o.space != QuantumOptions::Line) for (Expression& e : expressions) if (e.name == "V" && e.kind != Kind::Error) { e.kind = Kind::Definition; e.shape = nullptr; }
    potential_ = Tape::build(f->second.body, constants, functions, names);
    if (!potential_) { quantumError_ = "This potential is too complex"; return; }
    potentialText_ = contentOf(f->second.body, constants, functions) + ';';
    for (const std::string& n : names) potentialText_ += n + ',';
}
