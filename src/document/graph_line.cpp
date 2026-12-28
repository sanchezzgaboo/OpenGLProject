// What the list says about a transmission line: its impedance Z(x) and its source V(t)
#include "document/graph.h"

#include <algorithm>
#include <cmath>

LineRequest Graph::cable() const {
    LineRequest r;
    r.options = tl;
    r.impedance = lineOhms_; r.voltage = lineVolts_;
    r.content = lineText_;
    return r;
}

void Graph::analyzeLine(const std::function<double(const std::string&)>& number) {
    LineOptions& o = tl;
    const auto option = [&](const std::string& text, double usual, double low, double high) { if (text.find_first_not_of(' ') == std::string::npos) return usual; const double v = number(text); return std::isnan(v) ? usual : std::clamp(v, low, high); };
    o.megahertz = option(o.frequency, 100, 1e-6, 1e7);
    o.metres = option(o.length, 3, 1e-6, 1e9);
    o.speed = option(o.factor, 0.66, 0.01, 1);
    o.decibels = option(o.loss, 0, 0, 1e4);
    o.amplitude = option(o.volts, 1, -1e9, 1e9);
    o.inside = option(o.source, 50, 0, 1e9);
    o.R = option(o.ohms, 100, 0, 1e12);
    o.L = option(o.henries, 0, 0, 1e12);
    o.C = option(o.farads, 0, 0, 1e12);
    o.from = option(o.place, 0.2 * o.wave(), 0, 1e9);
    o.size = option(o.piece, 0.1 * o.wave(), 1e-9, 1e9);
    o.stubOhms = option(o.own, o.inside > 0 ? o.inside : 50, 1e-3, 1e9);
    o.nanoseconds = option(o.span, 0, 0, 1e15);
    o.first = option(o.low, o.megahertz * 0.5, 1e-9, 1e9);
    o.last = option(o.high, o.megahertz * 1.5, 1e-9, 1e9);
    lineOhms_ = lineVolts_ = nullptr;
    lineText_.clear();
    lineError_.clear();
    for (const auto& [name, variable, place] : {std::tuple<const char*, const char*, std::shared_ptr<const Tape>*>{"Z", "x", &lineOhms_}, {"V", "t", &lineVolts_}}) {
        const auto f = functions.find(name);
        if (f == functions.end() || !f->second.body) continue;
        for (Expression& e : expressions) if (e.name == name && e.kind != Kind::Error) { e.kind = Kind::Definition; e.shape = nullptr; }
        if (f->second.params.size() != 1) { lineError_ = std::string("Write it as ") + name + "(" + variable + ") = ..."; continue; }
        *place = Tape::build(f->second.body, constants, functions, f->second.params);
        if (!*place) { lineError_ = std::string(name) + " is too complex"; continue; }
        lineText_ += contentOf(f->second.body, constants, functions) + ' ' + f->second.params[0] + ';';
    }
}
