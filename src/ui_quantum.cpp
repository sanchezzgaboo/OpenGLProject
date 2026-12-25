// The part of the interface that is only for a quantum particle: its states, packets and atoms
#include "ui.h"
#include "ui_tools.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;
static std::string text(const char* format, double v) { char t[60]; std::snprintf(t, sizeof t, format, v); return t; }

// The phase as a color, all with the same light
static glm::vec3 phaseColor(double angle) {
    const auto part = [&](double turn) { return (float)(0.62 + 0.33 * std::cos(angle - turn * 2 * PI / 3)); };
    return {part(0), part(1), part(2)};
}

// The states that are seen. An atom always has one
std::pair<int, int> UI::quantumChosen(const QuantumPicture& p) const {
    const int last = (int)p.states.size() - 1, least = graph.quant.space == QuantumOptions::Line ? -1 : 0;
    const int a = std::clamp(graph.quant.state, least, last), b = a < 0 || graph.quant.mix > last || graph.quant.mix == a ? -1 : graph.quant.mix;
    return {a, b};
}

// Units of time in a second of the screen
double UI::quantumRate(const QuantumPicture& p) const {
    const QuantumOptions& o = graph.quant;
    if (o.seconds > 0) return o.seconds;
    if (o.packet && o.space == QuantumOptions::Line) return (o.to - o.from) / 6 / std::max(2 * o.kinetic() * std::fabs(o.wave) / o.action(), 2 * o.kinetic() / (2 * o.sigma * o.action()));
    const auto [a, b] = quantumChosen(p);
    const double difference = b >= 0 ? std::fabs(p.states[a].energy - p.states[b].energy) : a >= 0 ? std::fabs(p.states[a].energy) : 0;
    return difference > 1e-12 ? 2 * PI * o.action() / difference / 4 : 1;
}

void UI::askQuantum(double seconds) {
    const bool fresh = quantum_.receive();
    quantum_.ask(graph.particle());
    const auto p = quantum_.now();
    const QuantumOptions& o = graph.quant;
    if (o.space == QuantumOptions::Plane && o.packet) {                // a film
        quantumPainting_ = nullptr; quantumBlock_ = nullptr;
        quantumMoves_ = false;
        if (!p || !p->error.empty() || p->film.empty()) return;
        const double last = p->film.back()->time;
        if (quantumStart_ != p->request.key()) { quantumStart_ = p->request.key(); if (!simStill_) simTime_ = 0; }
        // Ten seconds in all. While it is still calculated, it waits at the last frame
        if (simPlaying_) { simTime_ += std::min(seconds, 0.1) * (o.seconds > 0 ? o.seconds : p->total / 10); if (simTime_ > p->total) simTime_ = 0; }
        simTime_ = std::clamp(simTime_, 0.0, simPlaying_ ? std::max(last, 1e-300) : p->total);
        if (fitMaterials_ && p->request.key() == graph.particle().key()) {
            fitMaterials_ = false;
            const double size = o.to - o.from;
            view2D.center = {(o.from + o.to) / 2 + 0.09 * size, (o.from + o.to) / 2};
            view2D.unitsPerPixel = glm::dvec2(std::max(1.08 * size / std::max((double)(bottomEdge() - area_.y), 200.0), 1.3 * size / std::max(area_.width, 200)));
        }
        return;
    }
    if (!p || !p->error.empty() || p->states.empty() || p->request.options.space != o.space) { quantumPainting_ = nullptr; quantumBlock_ = nullptr; return; }
    const auto [a, b] = quantumChosen(*p);
    const bool packet = o.space == QuantumOptions::Line && o.packet && !p->parts.empty();
    quantumMoves_ = packet || b >= 0 || (a >= 0 && o.show == 0);
    quantumTime_ = simStill_ ? simTime_ : quantumMoves_ ? quantumTime_ + (quantumPause_ ? 0 : std::min(seconds, 0.1) * quantumRate(*p)) : 0;
    if (fresh && packet && quantumStart_ != p->request.key() && !simStill_) { quantumTime_ = 0; quantumStart_ = p->request.key(); }
    if (fitMaterials_ && p->request.key() == graph.particle().key()) {
        fitMaterials_ = false;
        const QuantumOptions& q = p->request.options;
        if (o.space == QuantumOptions::Plane) { view2D.center = glm::dvec2((q.from + q.to) / 2); view2D.unitsPerPixel = glm::dvec2(1.08 * (q.to - q.from) / std::max(std::min(area_.width, area_.height), 200)); }
        else if (o.space == QuantumOptions::Line) {
            // All the levels, and the bottom of the potential
            double high = packet ? p->energy() + 1 : p->states.back().energy, low = packet ? 0 : p->states.front().energy;
            if (const auto& f = p->request.potential) for (int i = 1; i < 200; i++) { const double x = q.from + (q.to - q.from) * i / 200; const double* in[] = {&x}; double y, im; if (f->run(in, 1, &y, &im) && std::isfinite(y)) low = std::min(low, std::max(y, low - 0.6 * (high - low) - 1e-9)); }
            if (packet) high = std::max(p->energy(), low + 1e-9);
            const double size = std::max((high - low) * (packet ? 3 : 1.45), 1e-9);
            view2D.center = {(q.from + q.to) / 2, low + 0.44 * size};
            view2D.unitsPerPixel = {1.05 * (q.to - q.from) / std::max(area_.width, 100), size / std::max((double)(bottomEdge() - area_.y), 100.0)};
        }
    }
    const std::string look = std::to_string(o.show) + ' ' + std::to_string(a) + ' ' + std::to_string(b) + ' ' + std::to_string(o.m) + ' ' + std::to_string(o.mixM) + ' ' + std::to_string(o.opacity);
    const bool changes = fresh || look != quantumLook_;
    quantumLook_ = look;
    if (o.space == QuantumOptions::Plane) {
        quantumBlock_ = nullptr;
        const double one = p->states[a].energy * quantumTime_ / o.action(), two = b >= 0 ? p->states[b].energy * quantumTime_ / o.action() : 0;
        quantumTurn_ = o.show ? glm::dvec2(1, -std::cos(two - one)) : glm::dvec2(std::cos(one), -std::cos(two));
        if (!changes && quantumPainting_) return;
        // Pieces of 2 x 2 squares, each one with two triangles of second order
        auto out = std::make_shared<Painting>();
        out->center = glm::dvec2(o.from + o.to) * 0.5;
        const int n = p->size;
        const auto &u = p->states[a].values, *w = b >= 0 ? &p->states[b].values : nullptr;
        double high = 0;
        std::vector<double> values(u.size()), beside(u.size(), 0);
        for (size_t i = 0; i < u.size(); i++) {
            if (o.show == 1) { values[i] = w ? (u[i] * u[i] + (*w)[i] * (*w)[i]) / 2 : u[i] * u[i]; beside[i] = w ? u[i] * (*w)[i] : 0; high = std::max(high, values[i] + std::fabs(beside[i])); }
            else if (w) { values[i] = u[i] / std::sqrt(2.0); beside[i] = (*w)[i] / std::sqrt(2.0); high = std::max(high, (std::fabs(u[i]) + std::fabs((*w)[i])) / std::sqrt(2.0)); }
            else { values[i] = u[i]; high = std::max(high, std::fabs(u[i])); }
        }
        for (int j = 0; j + 2 < n; j += 2) for (int i = 0; i + 2 < n; i += 2) for (const auto& c : {std::array<int, 12>{0, 0, 2, 0, 2, 2, 2, 1, 1, 1, 1, 0}, std::array<int, 12>{0, 0, 2, 2, 0, 2, 1, 2, 0, 1, 1, 1}}) {
            Painting::Vertex v;
            for (int k = 0; k < 6; k++) { const size_t at = (size_t)(j + c[2 * k + 1]) * n + i + c[2 * k]; v.value[k / 3][k % 3] = (float)values[at]; v.line[k / 3][k % 3] = (float)beside[at]; }
            for (int k = 0; k < 3; k++) { v.place = glm::vec2(glm::dvec2(p->from) + p->step * glm::dvec2(i + c[2 * k], j + c[2 * k + 1]) - out->center); v.inside = {k == 0, k == 1}; out->vertices.push_back(v); }
        }
        out->both = o.show == 0; out->mean = !out->both;
        out->turns = true; out->sum = o.show == 1;
        out->high = high; out->low = out->both ? -high : 0;
        for (int k = 0; k < n; k += 2) { const float x = (float)(p->from + k * p->step - out->center.x), e = (float)((o.to - o.from) / 2); for (const glm::vec2 q : {glm::vec2(x, -e), {x, e}, {-e, x}, {e, x}}) out->mesh.push_back(q); }
        quantumPainting_ = out;
        return;
    }
    quantumPainting_ = nullptr;
    if (o.space != QuantumOptions::Atom) { quantumBlock_ = nullptr; return; }

    // An atom: the space where almost all of the electron is
    const int n = 56;
    const int m = std::clamp(o.m, -p->states[a].l, p->states[a].l), k = b >= 0 ? std::clamp(o.mixM, -p->states[b].l, p->states[b].l) : 0;
    if (changes || !quantumBlock_) {
        double reach = 0;
        for (const int s : {a, b}) if (s >= 0) { double sum = 0; const auto& u = p->states[s].values; for (int i = 0; i < p->size; i++) { sum += u[i] * u[i] * p->step; if (sum > 0.992) { reach = std::max(reach, i * p->step); break; } } }
        quantumReach_ = reach * 1.05;
        orbitalA_.assign((size_t)n * n * n, 0); orbitalB_.assign(b >= 0 ? orbitalA_.size() : 0, 0);
        parallelFor(n, [&](int z) {
            for (int y = 0; y < n; y++) for (int x = 0; x < n; x++) {
                const glm::dvec3 at = quantumReach_ * (2.0 * glm::dvec3(x, y, z) / (n - 1.0) - 1.0);
                const size_t i = ((size_t)z * n + y) * n + x;
                orbitalA_[i] = (float)orbital(*p, a, m, at);
                if (b >= 0) orbitalB_[i] = (float)orbital(*p, b, k, at);
            }
        });
        // The center can be much stronger than the rest, so the colors go between the densities around the first 15 % and the first 96 %
        std::vector<float> all(orbitalA_.size());
        double sum = 0, part = 0;
        for (size_t i = 0; i < all.size(); i++) { all[i] = b >= 0 ? (orbitalA_[i] * orbitalA_[i] + orbitalB_[i] * orbitalB_[i]) / 2 : orbitalA_[i] * orbitalA_[i]; sum += all[i]; }
        std::sort(all.begin(), all.end(), std::greater<float>());
        orbitalHigh_ = orbitalLow_ = 0;
        for (const float v : all) { part += v; if (!(orbitalHigh_ > 0) && part > (o.show && b >= 0 ? 0.4 : 0.15) * sum) orbitalHigh_ = v; if (part > 0.96 * sum) { orbitalLow_ = v; break; } }
        if (quantumFit_ != std::to_string(a) + ' ' + std::to_string(b) + std::to_string(document_) && keepRange_ == 0) view3D.range = quantumReach_ * 1.02;
        keepRange_ = 0;
        quantumFit_ = std::to_string(a) + ' ' + std::to_string(b) + std::to_string(document_);
    } else if (!quantumMoves_ && quantumRange_ == view3D.range) return;
    quantumRange_ = view3D.range;
    auto block = std::make_shared<Block>();
    block->size = n;
    block->low = (float)(-quantumReach_ / view3D.range); block->high = -block->low;
    block->values.resize(orbitalA_.size());
    // The function turns with its energy, and only a difference of energies changes the probability
    const double hbar = o.action(), one = p->states[a].energy * quantumTime_ / hbar, two = b >= 0 ? p->states[b].energy * quantumTime_ / hbar : 0;
    const float ca = (float)std::cos(one), cb = (float)std::cos(two), beat = (float)std::cos(two - one);
    for (size_t i = 0; i < orbitalA_.size(); i++) {
        const float x = orbitalA_[i], y = b >= 0 ? orbitalB_[i] : 0;
        block->values[i] = o.show ? (b >= 0 ? (x * x + y * y) / 2 + x * y * beat : x * x) : (b >= 0 ? (x * ca + y * cb) * 0.7071f : x * ca);
    }
    const float high = std::max(o.show ? orbitalHigh_ : std::sqrt(orbitalHigh_), 1e-30f), least = std::min((o.show ? orbitalLow_ : std::sqrt(orbitalLow_)) / high, 0.9f);
    for (float& v : block->values) { const float part = std::pow(std::clamp((std::fabs(v) / high - least) / (1 - least), 0.0f, 1.0f), o.show ? 0.6f : 1.0f); v = v < 0 ? -part : part; }
    block->both = o.show == 0;
    block->haze = 0;
    block->density = (float)(-14 * std::log(1 - 0.97 * o.opacity));
    for (int i = 0; i < 9; i++) block->colors[i] = block->both ? signedColor(i / 8.0) : strengthColor(i / 8.0);
    quantumBlock_ = block;
}

void UI::quantumPanel(float width) {
    QuantumOptions& o = graph.quant;
    const float pad = 10 * scale_, gap = 6 * scale_;
    const ImVec4 accent = vec(theme_.palette[settings.accent], 0.45f);
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, {8 * scale_, 4 * scale_});
    const auto choice = [&](const char* name, bool selected, const char* help) {
        if (selected) { ImGui::PushStyleColor(ImGuiCol_Button, accent); ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent); }
        ImGui::PushID(row_);                       // two rows can have the same word
        const bool pressed = ImGui::Button(name);
        ImGui::PopID();
        if (selected) ImGui::PopStyleColor(2);
        tooltip(help);
        if (pressed) changed_ = true;
        return pressed;
    };
    const auto label = [&](const char* t) { if (*t) row_ = t; ImGui::SetCursorPosX(pad); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); ImGui::SameLine(pad + 72 * scale_); };
    const auto word = [&](const char* t) { ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("%s", t); ImGui::SameLine(0, gap); };
    const auto rest = [&](float most) { return std::clamp(width - ImGui::GetCursorPosX() - pad, 30 * scale_, most * scale_); };
    const bool line = o.space == QuantumOptions::Line, atom = o.space == QuantumOptions::Atom, packet = !atom && o.packet, film = packet && !line;
    const char* const energy = o.nano ? "eV" : "Eh", * const length = o.nano ? "nm" : "a0", * const time = o.nano ? "fs" : "";
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 4 * scale_);
    label("Space");
    static const char* const spaces[] = {"Line", "Plane", "Atom"}, * const about[] = {"The particle moves along x. Write its potential as V(x) = ...", "It moves in a square. Write its potential as V(x, y) = ...", "An electron around a nucleus. Write V(r) = ... to change the attraction"};
    for (int i = 0; i < 3; i++) {
        if (i) ImGui::SameLine(0, 2 * scale_);
        if (choice(spaces[i], o.space == i, about[i])) { o.space = i; o.state = i ? 0 : -1; o.mix = -1; fitMaterials_ = true; }
    }
    label("Units");
    if (choice(o.nano ? "nm, eV, fs" : "Atomic", false, "Atomic: hbar, the mass of the electron and its charge are 1. The length is 0.0529 nm and the energy 27.2 eV.\nClick to change them")) { o.nano = !o.nano; fitMaterials_ = true; }
    word("Mass");
    textBox(0, "mass", o.mass, "1", rest(50), "Of the particle, where 1 is an electron. In a semiconductor it is another one, such as 0.067 in GaAs");
    if (!atom) {
        label("From");
        textBox(0, "low", o.low, "-10", 55 * scale_, "The particle cannot leave this space: there is a wall at each end");
        word("to");
        textBox(0, "high", o.high, "10", 55 * scale_, "The particle cannot leave this space: there is a wall at each end");
    } else {
        label("Protons");
        textBox(0, "charge", o.charge, "1", rest(55), "Charge of the nucleus, with only one electron. It does not count when there is a line V(r)");
    }
    if (!atom) {
        label("Look at");
        if (choice("States", !o.packet, "The energies that it can have, and the function of each one")) { o.packet = false; fitMaterials_ = true; }
        ImGui::SameLine(0, 2 * scale_);
        if (choice("Packet", o.packet, "A particle that starts at some place, and moves")) { o.packet = true; if (line) o.show = 1; else { o.show = 0; simPlaying_ = true; simStill_ = false; quantumStart_.clear(); } fitMaterials_ = true; }
    }
    if (packet) {
        label("Starts at");
        textBox(0, "place", o.place, text("%.3g", o.x0).c_str(), 50 * scale_, film ? "x of the center of the packet" : "Center of the packet");
        if (film) { word(","); textBox(0, "placey", o.placeY, text("%.3g", o.y0).c_str(), 50 * scale_, "y of the center of the packet"); }
        word("width");
        textBox(0, "width", o.width, text("%.3g", o.sigma).c_str(), rest(50), "Its standard deviation. With a small one its speed is less known, so it grows faster");
        label("Moves");
        textBox(0, "speed", o.speed, "0", 50 * scale_, "k, the radians of its phase for each unit of length. Its speed is hbar k / m. Positive is to the right");
        if (film) { word(","); textBox(0, "speedy", o.speedY, "0", 50 * scale_, "The same, along y"); }
        ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled(o.nano ? "rad/nm" : "rad/a0");
        if (film) {
            const auto now = quantum_.now();
            const double whole = now && now->total > 0 ? now->total : 1;
            label("Time");
            textBox(0, "time", o.time, text("%.3g", whole).c_str(), 50 * scale_, "How long it is followed");
            if (o.nano) word("fs, screen"); else word("screen at x");
            textBox(0, "screen", o.detector, text("%.3g", o.screen).c_str(), rest(50), "x of a line that counts where the particle arrives. The curve at the right of the space is what it has seen");
            timeBar(whole, width);
        }
    } else {
        label("States");
        std::string count = o.count ? std::to_string(o.count) : "";
        if (textBox(0, "count", count, atom ? "4" : line ? "8" : "12", 40 * scale_, atom ? "Shells: up to which n" : "How many, from the lowest one")) o.count = std::clamp(std::atoi(count.c_str()), 0, atom ? 7 : 40);
    }
    label("Show");
    if (choice("Function", o.show == 0, packet ? "The real part, and the size. The color is the phase" : "Blue is negative and red is positive. It turns with time")) o.show = 0;
    ImGui::SameLine(0, 2 * scale_);
    if (choice("Probability", o.show == 1, "The square of the function: where the particle can be found")) o.show = 1;

    if (quantumMoves_) {
        label("Time");
        if (choice(quantumPause_ ? "Play" : "Pause", false, "Stop the time, or let it run")) quantumPause_ = !quantumPause_;
        ImGui::SameLine(0, gap);
        textBox(0, "rate", o.rate, quantum_.now() && !quantum_.now()->states.empty() ? text("%.3g", quantumRate(*quantum_.now())).c_str() : "1", 55 * scale_, "How much time goes by in each second of the screen");
        ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding(); ImGui::TextDisabled(o.nano ? "fs each second" : "each second");
    }
    const auto p = quantum_.now();
    ImGui::SetCursorPos({pad, ImGui::GetCursorPosY() + 2 * scale_});
    ImGui::PushTextWrapPos(width - pad);
    const std::string problem = !graph.quantumError().empty() ? graph.quantumError() : p ? p->error : "";
    if (!problem.empty()) { ImGui::PushStyleColor(ImGuiCol_Text, vec(theme_.error)); ImGui::TextUnformatted(problem.c_str()); ImGui::PopStyleColor(); }
    else if (film && p && !p->film.empty()) {
        const auto& f = quantumFrame(*p);
        const auto result = [&](const std::string& name, const char* help) { ImGui::SetCursorPosX(pad); ImGui::TextUnformatted(name.c_str()); tooltip(help); };
        result("Energy " + text("%.4g", p->mean) + " " + energy, "Its mean, that does not change");
        result("Place (" + text("%.3f", f.x) + ", " + text("%.3f", f.y) + ") " + length, "The mean");
        result("Right of 0: " + text("%.2f", 100 * f.right) + " %", "Probability of finding it at x > 0. With a barrier at 0 it is the part that went through");
        if (quantum_.job()) { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("Calculating the rest..."); }
    } else if (p && p->request.options.space == o.space && !film && !p->states.empty()) {
        const auto result = [&](const std::string& name, const std::string& help) { ImGui::SetCursorPosX(pad); ImGui::TextUnformatted(name.c_str()); tooltip(help.c_str()); };
        if (packet && !p->parts.empty()) {
            const auto u = p->packet(quantumTime_);
            double sum = 0, x = 0, xx = 0, right = 0, kx = 0, kk = 0;
            for (int i = 0; i < p->size; i++) {
                const double at = p->from + i * p->step, w = std::norm(u[i]) * p->step;
                sum += w; x += w * at; xx += w * at * at; right += at > 0 ? w : 0;
                if (i) { const Complex d = (u[i] - u[i - 1]) / p->step, middle = (u[i] + u[i - 1]) * 0.5; kx += (std::conj(middle) * d).imag() * p->step; kk += std::norm(d) * p->step; }
            }
            x /= sum; kx /= sum; kk /= sum;
            const double dx = std::sqrt(std::max(xx / sum - x * x, 0.0)), dk = std::sqrt(std::max(kk - kx * kx, 0.0));
            result("Time " + text("%.3g", quantumTime_) + " " + time, "");
            result("Energy " + text("%.4g", p->energy()) + " " + energy, "Its mean, that does not change");
            result("Place " + text("%.3f", x) + " \xC2\xB1 " + text("%.3f", dx) + " " + length, "Mean, and standard deviation");
            result("k " + text("%.3f", kx) + " \xC2\xB1 " + text("%.3f", dk) + ",  product " + text("%.3f", dx * dk), "Momentum divided by hbar. The product of the two deviations is never less than 0.5 (Heisenberg)");
            result("Right of 0: " + text("%.2f", 100 * right / sum) + " %", "Probability of finding it there. With a barrier at 0 it is the part that went through");
            ImGui::SetCursorPosX(pad);
            if (choice("Start again", false, "Time 0")) quantumTime_ = 0;
            ImGui::SameLine(0, gap); ImGui::AlignTextToFramePadding();
            ImGui::TextDisabled("%d states", (int)p->states.size());
        } else {
            const auto [a, b] = quantumChosen(*p);
            if (atom) {
                label("Direction");
                const int l = p->states[a].l;
                if (l == 0) { ImGui::AlignTextToFramePadding(); ImGui::TextDisabled("The same in all of them"); }
                else for (int m = -l; m <= l; m++) {
                    if (m > -l) ImGui::SameLine(0, 2 * scale_);
                    ImGui::PushID(m + 50);
                    if (choice(orbitalName(p->states[a].n, l, m).substr(2).c_str(), std::clamp(o.m, -l, l) == m, "Another direction of the same energy")) o.m = m;
                    ImGui::PopID();
                    if (l > 2 && ImGui::GetItemRectMax().x > width - 50 * scale_ && m < l) { ImGui::NewLine(); ImGui::SetCursorPosX(pad); }
                }
            }
            // Click to choose one, and with Shift another one is added
            const float cell = (width - 2 * pad - gap) / 2;
            for (int i = 0; i < (int)p->states.size(); i++) {
                if (i % 2) ImGui::SameLine(pad + cell + gap); else ImGui::SetCursorPosX(pad);
                const auto& s = p->states[i];
                const std::string name = (atom ? std::to_string(s.n) + "spdfghi"[std::min(s.l, 6)] : std::to_string(i + 1)) + "   " + text("%.6g", s.energy) + " " + energy;
                ImGui::PushID(i);
                const bool on = i == a || i == b;
                if (on) ImGui::PushStyleColor(ImGuiCol_Header, vec(theme_.palette[settings.accent], i == a ? 0.45f : 0.22f));
                if (ImGui::Selectable(name.c_str(), on, 0, {cell, 0})) {
                    changed_ = true;
                    if (ImGui::GetIO().KeyShift && a >= 0 && i != a) o.mix = i == b ? -1 : i;
                    else { o.state = i == a && line && b < 0 ? -1 : i; o.mix = -1; }
                }
                if (on) ImGui::PopStyleColor();
                const std::string other = i > 0 ? "\n" + text("%.5g", s.energy - p->states[0].energy) + " " + energy + " over the first one: " + withUnit(1.23984198e-6 / std::max((s.energy - p->states[0].energy) * (o.nano ? 1 : 27.211386), 1e-12), "m", 4) + " of light" : "";
                tooltip(((atom ? "Mean radius " : "Mean place ") + text("%.4g", std::fabs(s.mean) < 1e-9 * s.spread ? 0 : s.mean) + " \xC2\xB1 " + text("%.3g", s.spread) + " " + length + other + "\nShift + click adds it to the chosen one, and they beat").c_str());
                ImGui::PopID();
            }
            if (b >= 0) {
                const double e = std::fabs(p->states[a].energy - p->states[b].energy);
                if (atom) {
                    ImGui::SetCursorPosX(pad);
                    const int l = p->states[b].l, m = std::clamp(o.mixM, -l, l);
                    if (choice(("With " + orbitalName(p->states[b].n, l, m)).c_str(), false, "The direction of the second one. Click to change it")) o.mixM = m >= l ? -l : m + 1;
                }
                result(e > 1e-9 ? "They beat every " + (o.nano ? withUnit(2 * PI * o.action() / e * 1e-15, "s", 4) : text("%.4g", 2 * PI / e)) : "They have the same energy, so nothing moves", "Period of the probability: h / (difference of energies). With this frequency an atom sends light");
            } else { ImGui::SetCursorPosX(pad); ImGui::TextDisabled(line && a < 0 ? "Click on one to see it alone" : "Shift + click on another one mixes them"); }
        }
    } else { ImGui::SetCursorPosX(pad); ImGui::TextDisabled("Calculating..."); }
    ImGui::PopTextWrapPos();
    ImGui::PopStyleVar();
    ImGui::SetCursorPosY(ImGui::GetCursorPosY() + 2 * scale_);
    ImGui::Separator();
}

const QuantumPicture::Frame& UI::quantumFrame(const QuantumPicture& p) const {
    return *p.film[std::clamp((int)std::lround(simTime_ / std::max(p.total, 1e-300) * 200), 0, (int)p.film.size() - 1)];
}

// A packet in a square: its phase is the color, and its size how strong the color is
void UI::drawPacket(const QuantumPicture& p) {
    const QuantumOptions& o = p.request.options;
    const auto& f = quantumFrame(p);
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    const auto at = [&](double x, double y) { const glm::dvec2 q = glm::clamp(view2D.toPixel({x, y}, area_), -1e5, 1e5); return ImVec2((float)q.x, (float)q.y); };
    const int n = p.side;
    const ImVec2 white = ImGui::GetFontTexUvWhitePixel();
    const glm::vec3 stone = theme_.dimText;
    const float most = (float)std::max(f.high, 1e-30);
    list->PrimReserve((n - 1) * (n - 1) * 6, n * n);
    const unsigned int first = list->_VtxCurrentIdx;
    for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
        const size_t k = (size_t)j * n + i;
        const std::complex<float> u = f.values[k];
        const float part = std::min(std::abs(u) / most, 1.0f), shown = graph.quant.show ? std::sqrt(part) * 0.95f : part, under = 0.55f * p.cover[k];
        const glm::vec3 c = graph.quant.show ? strengthColor(part * part) : phaseColor(std::arg(u));
        const float all = 1 - (1 - shown) * (1 - under);
        const glm::vec3 mixed = all > 1e-4f ? (c * shown + stone * under * (1 - shown)) / all : c;
        list->PrimWriteVtx(at(p.from + i * p.apart, p.from + j * p.apart), white, color(mixed, all));
    }
    for (int j = 0; j + 1 < n; j++) for (int i = 0; i + 1 < n; i++) {
        const unsigned int k = first + (unsigned)(j * n + i);
        for (const unsigned int v : {k, k + 1, k + n + 1, k, k + n + 1, k + n}) list->PrimWriteIdx((ImDrawIdx)v);
    }
    const ImVec2 a = at(o.from, o.to), b = at(o.to, o.from);
    list->AddRect(a, b, color(theme_.text, 0.6f), 0, 0, 1.5f * dpi_);
    // The screen, and what it has seen until now
    list->AddLine(at(o.screen, o.from), at(o.screen, o.to), color(theme_.text, 0.45f), dpi_);
    float high = 0;
    for (const float v : p.film.back()->marks) high = std::max(high, v);
    if (high > 0) {
        std::vector<ImVec2> points;
        for (size_t i = 0; i < f.marks.size(); i++) points.push_back(at(o.to + (0.02 + 0.15 * f.marks[i] / high) * (o.to - o.from), o.from + (i + 1) * p.step));
        list->AddPolyline(points.data(), (int)points.size(), color(theme_.palette[settings.accent]), 0, 2 * dpi_);
    }
    const ImGuiIO& io = ImGui::GetIO();
    const glm::dvec2 place = view2D.toGraph({io.MousePos.x, io.MousePos.y}, area_);
    if (!io.WantCaptureMouse && !dragging_ && place.x > o.from && place.x < o.to && place.y > o.from && place.y < o.to) {
        const int i = std::clamp((int)std::lround((place.x - p.from) / p.apart), 0, n - 1), j = std::clamp((int)std::lround((place.y - p.from) / p.apart), 0, n - 1);
        const std::complex<float> u = f.values[(size_t)j * n + i];
        ImGui::SetTooltip("Probability %.3g for each square %s\nPhase %.0f degrees", std::norm(u), graph.quant.nano ? "nm" : "a0", std::arg(u) * 180 / PI);
    }
    list->PopClipRect();
}

// The functions over their energies, the walls and the potential
void UI::quantumLabels() {
    const auto p = quantum_.now();
    const QuantumOptions& o = graph.quant;
    if (p && p->error.empty() && !p->film.empty() && o.space == QuantumOptions::Plane && o.packet) { drawPacket(*p); return; }
    if (!p || !p->error.empty() || p->states.empty() || p->request.options.space != o.space) return;
    const QuantumOptions& used = p->request.options;
    const char* const energy = o.nano ? " eV" : " Eh";
    ImDrawList* list = ImGui::GetBackgroundDrawList();
    if (o.space == QuantumOptions::Atom) return;
    list->PushClipRect({(float)area_.x, (float)area_.y}, {(float)(area_.x + area_.width), bottomEdge()});
    const auto at = [&](double x, double y) { const glm::dvec2 q = glm::clamp(view2D.toPixel({x, y}, area_), -1e5, 1e5); return ImVec2((float)q.x, (float)q.y); };
    if (o.space == QuantumOptions::Plane) {
        const ImVec2 a = at(used.from, used.to), b = at(used.to, used.from);
        list->AddRect(a, b, color(theme_.text, 0.6f), 0, 0, 1.5f * dpi_);
        list->PopClipRect();
        return;
    }
    const float bottom = bottomEdge();
    // The areas are made of thin pieces, and with soft sides there would be lines between them
    const auto fill = [&](const ImVec2* q, ImU32 c) { const ImDrawListFlags before = list->Flags; list->Flags &= ~ImDrawListFlags_AntiAliasedFill; list->AddConvexPolyFilled(q, 4, c); list->Flags = before; };
    for (const double x : {used.from, used.to}) {
        const float q = at(x, 0).x, side = x == used.from ? -1.0f : 1.0f;
        list->AddRectFilled({std::min(q, q + side * 1e5f), (float)area_.y}, {std::max(q, q + side * 1e5f), bottom}, color(theme_.dimText, 0.13f));
        list->AddLine({q, (float)area_.y}, {q, bottom}, color(theme_.dimText, 0.8f), 1.5f * dpi_);
    }
    const auto line = std::find_if(graph.expressions.begin(), graph.expressions.end(), [](const Expression& e) { return e.name == "V"; });
    if (p->request.potential && (line == graph.expressions.end() || line->visible)) {
        std::vector<ImVec2> points;
        const int count = std::max(200, area_.width / 2);
        for (int i = 0; i <= count; i++) {
            const double x = used.from + (used.to - used.from) * (i + 1e-6) / (count + 2e-6);
            const double* in[] = {&x};
            double y = NAN, im = 0;
            if (!p->request.potential->run(in, 1, &y, &im) || std::isnan(y)) y = 1e9;
            points.push_back(at(x, std::clamp(y, -1e9, 1e9)));
        }
        list->AddPolyline(points.data(), (int)points.size(), color(line == graph.expressions.end() ? theme_.text : colorOf(*line, theme_)), 0, 2 * dpi_);
    }
    // The height of the functions: a part of the space between the levels
    const int skip = std::max(1, p->size / std::max(area_.width, 400));
    if (o.packet && !p->parts.empty()) {
        const auto u = p->packet(quantumTime_);
        const double base = p->energy(), high = (o.show ? 0.17 : 0.25) * view2D.unitsPerPixel.y * (bottom - area_.y), most = std::pow(2 * PI * used.sigma * used.sigma, -0.25), scale = high / (o.show ? most * most : most);
        list->AddLine(at(used.from, base), at(used.to, base), color(theme_.dimText, 0.7f), dpi_);
        for (int i = skip; i < p->size; i += skip) {
            const Complex a = u[i - skip], b = u[i];
            if (std::norm(a) + std::norm(b) < 1e-7 * most * most) continue;
            const double x = p->from + (i - skip) * p->step, y = p->from + i * p->step;
            const auto size = [&](const Complex& c) { return scale * (o.show ? std::norm(c) : std::abs(c)); };
            const ImVec2 q[4] = {at(x, base), at(x, base + size(a)), at(y, base + size(b)), at(y, base)};
            fill(q, color(phaseColor(std::arg(b)), 0.75f));
            list->AddLine(q[1], q[2], color(theme_.text, 0.9f), 1.5f * dpi_);
            if (!o.show) list->AddLine(at(x, base + scale * a.real()), at(y, base + scale * b.real()), color(theme_.text, 0.9f), 1.2f * dpi_);
        }
    } else {
        const auto [chosen, other] = quantumChosen(*p);
        const int count = (int)p->states.size();
        double space = 1e300;
        for (int i = 1; i < count; i++) if (const double d = p->states[i].energy - p->states[i - 1].energy; d > 0.02 * (p->states[count - 1].energy - p->states[0].energy) / count) space = std::min(space, d);
        if (space > 1e299) space = std::max(std::fabs(p->states[0].energy), 1e-9);
        space = std::max(space, 26 * scale_ * view2D.unitsPerPixel.y);
        if (chosen >= 0) space = std::max(space, 0.2 * view2D.unitsPerPixel.y * (bottom - area_.y));
        const float labels = std::min(at(used.to, 0).x, (float)(area_.x + area_.width) - 46 * scale_) - 8 * scale_;
        float lastLabel = 1e9f;
        const auto label = [&](double energyThere, const std::string& name) {
            const float y = at(0, energyThere).y - ImGui::GetTextLineHeight() - 2 * scale_;
            if (lastLabel - y < 0.8f * ImGui::GetTextLineHeight()) return;       // it would be over the last one
            lastLabel = y;
            list->AddText({labels - ImGui::CalcTextSize(name.c_str()).x, y}, color(theme_.text, 0.85f), name.c_str());
        };
        const auto draw = [&](double base, const std::function<double(int)>& f, double most, glm::vec3 c, const std::string& name) {
            const double scale = 0.75 * space / most;
            std::vector<ImVec2> points;
            for (int i = 0; i < p->size; i += skip) points.push_back(at(p->from + i * p->step, base + scale * f(i)));
            const float zero = at(0, base).y;
            for (size_t i = 1; i < points.size(); i++) if (std::fabs(points[i].y - zero) + std::fabs(points[i - 1].y - zero) > 0.6f) { const ImVec2 q[4] = {{points[i - 1].x, zero}, points[i - 1], points[i], {points[i].x, zero}}; fill(q, color(c, 0.28f)); }
            list->AddLine(at(used.from, base), at(used.to, base), color(c, 0.55f), dpi_);
            list->AddPolyline(points.data(), (int)points.size(), color(c), 0, 2 * dpi_);
            label(base, name);
        };
        const double hbar = used.action();
        for (int i = 0; i < count; i++) {
            if (chosen >= 0 && i != chosen && i != other) { list->AddLine(at(used.from, p->states[i].energy), at(used.to, p->states[i].energy), color(theme_.dimText, 0.35f), dpi_); continue; }
            if (other >= 0) continue;
            const std::string name = "E = " + text("%.5g", p->states[i].energy) + energy;
            if (chosen < 0 && count > 16) { list->AddLine(at(used.from, p->states[i].energy), at(used.to, p->states[i].energy), color(theme_.palette[i % 6]), 1.5f * dpi_); label(p->states[i].energy, name); continue; }    // only the levels
            const auto& u = p->states[i].values;
            double most = 0;
            for (const double v : u) most = std::max(most, std::fabs(v));
            const double turn = chosen >= 0 && !o.show ? std::cos(p->states[i].energy * quantumTime_ / hbar) : 1;
            draw(p->states[i].energy, [&](int k) { return o.show ? u[k] * u[k] : u[k] * turn; }, o.show ? most * most : most, theme_.palette[i % 6], name);
        }
        if (other >= 0) {
            const auto &u = p->states[chosen].values, &w = p->states[other].values;
            double most = 0;
            for (size_t i = 0; i < u.size(); i++) most = std::max(most, std::fabs(u[i]) + std::fabs(w[i]));
            const double one = p->states[chosen].energy * quantumTime_ / hbar, two = p->states[other].energy * quantumTime_ / hbar;
            const double mean = (p->states[chosen].energy + p->states[other].energy) / 2;
            draw(mean, [&](int k) { return o.show ? (u[k] * u[k] + w[k] * w[k]) / 2 + u[k] * w[k] * std::cos(two - one) : (u[k] * std::cos(one) + w[k] * std::cos(two)) / std::sqrt(2.0); }, o.show ? most * most / 2 : most / std::sqrt(2.0), theme_.palette[settings.accent], "Mean E = " + text("%.5g", mean) + energy);
        }
    }
    list->PopClipRect();
}
