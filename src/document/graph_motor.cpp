// What the list says about a stepper motor: the shape of its currents A(u) and B(u), the movement theta(t) and the load M(t)
#include "document/graph.h"

#include <algorithm>
#include <cmath>

MotorRequest Graph::machine() const {
    MotorRequest r;
    r.options = mot;
    r.A = motorTapes_[0]; r.B = motorTapes_[1]; r.angle = motorTapes_[2]; r.load = motorTapes_[3];
    r.content = motorText_;
    return r;
}

void Graph::analyzeMotor(const std::function<double(const std::string&)>& number) {
    MotorOptions& o = mot;
    const auto written = [](const std::string& text) { return text.find_first_not_of(' ') != std::string::npos; };
    const auto option = [&](const std::string& text, double usual, double low, double high) { if (!written(text)) return usual; const double v = number(text); return std::isnan(v) ? usual : std::clamp(v, low, high); };
    motorText_.clear(); motorError_.clear();
    const auto& list = motorList();
    const auto known = std::find_if(list.begin(), list.end(), [&](const MotorData& d) { return d.id == o.motor; });
    if (known != list.end()) o.data = *known;
    else {
        o.data = list[0];
        o.motor = o.data.id = "own"; o.data.name = "Your motor"; o.data.source = "The numbers that you wrote";
        o.data.amperes = option(o.rated, 1, 0.01, 100);
        o.data.ohms = option(o.ohms, o.data.ohms, 1e-3, 1e4);
        o.data.henries = 1e-3 * option(o.henries, 1e3 * o.data.henries, 1e-3, 1e4);
        o.data.holding = option(o.holding, o.data.holding, 1e-4, 1e3);
        o.data.inertia = 1e-7 * option(o.inertia, 1e7 * o.data.inertia, 1e-2, 1e6);
        o.data.radius = 1e-3 * option(o.radius, 1e3 * o.data.radius, 2, 60);
        const double by = o.data.radius / 0.012;             // the iron has the same shape. The air does not grow with it
        o.data.depth *= by; o.data.pole *= by; o.data.tall *= by; o.data.outer *= by; o.data.thick *= by;
        // One magnet for each 13 mm of the rotor
        o.data.stacks = 1;
        o.data.stacks = std::clamp((int)std::lround((2 * o.data.wheel() + o.data.thick) / 0.0165), 1, 6);
        o.data.body = o.data.grams = 0;
    }
    o.A = option(o.amperes, o.data.amperes, 0, 10 * o.data.amperes);
    o.V = option(o.volts, 24, 0.1, 1000);
    o.rate = option(o.speed, 200, -1e5, 1e5);
    o.faster = option(o.ramp, 0, 0, 1e9);
    o.goes = written(o.travel);
    o.steps = option(o.travel, 0, -1e6, 1e6);
    o.M = option(o.load, 0, -1e3, 1e3);
    o.J = 1e-7 * option(o.extra, 0, 0, 1e9);
    o.rubs = 1e-3 * option(o.friction, 2, 0, 1e5);
    o.pause = 1e-6 * option(o.off, 20, 1, 1000);
    o.fastest = option(o.last, 10000, 100, 1e5);
    // All the movement and 40 ms more, to see how it stops
    const double rate = std::max(std::fabs(o.rate), 1e-3), far = std::fabs(o.steps), up = o.faster > 0 ? rate / o.faster : 0;
    const double lasts = up * rate > far && o.faster > 0 ? 2 * std::sqrt(far / o.faster) : far / rate + up;
    o.seconds = 1e-3 * option(o.span, 1e3 * std::clamp(o.goes ? lasts + 0.04 : 0.1, 0.01, 10.0), 0.1, 20000);

    static const std::pair<const char*, const char*> names[] = {{"A", "u"}, {"B", "u"}, {"theta", "t"}, {"M", "t"}};
    for (int k = 0; k < 4; k++) {
        const auto& [name, variable] = names[k];
        motorTapes_[k] = nullptr;
        auto f = functions.find(name);
        if (f == functions.end() && k == 2) f = functions.find("\\theta");
        if (f == functions.end() || !f->second.body) continue;
        for (Expression& e : expressions) if (e.name == f->first && e.kind != Kind::Error) { e.kind = Kind::Definition; e.shape = nullptr; }
        if (f->second.params.size() != 1) { motorError_ = std::string("Write it as ") + name + "(" + variable + ") = ..."; continue; }
        motorTapes_[k] = Tape::build(f->second.body, constants, functions, f->second.params);
        if (!motorTapes_[k]) { motorError_ = std::string(name) + " is too complex"; continue; }
        motorText_ += std::to_string(k) + contentOf(f->second.body, constants, functions) + ' ' + f->second.params[0] + ';';
    }
}
