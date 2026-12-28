// The table of materials, and the pieces of the plane as a problem for fem.h. See materials.h
#include "physics/fem/materials.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <sstream>

using glm::dvec2;
using Complex = std::complex<double>;
static const double PI = 3.14159265358979323846;

// Usual values. The ones of a real piece depend on its maker
const std::vector<NamedMaterial>& materialList() {
    const auto of = [](double mu, double saturation, double conductivity, double epsilon, double heat, double magnet = 0, double warmer = 0) {
        FemMaterial m;
        m.mu = mu; m.saturation = saturation; m.conductivity = conductivity; m.epsilon = epsilon; m.heat = heat; m.remanence = {0, magnet}; m.warmer = warmer;
        return m;
    };
    static const std::vector<NamedMaterial> all = [&] { std::vector<NamedMaterial> list = {
        {"copper", "Copper", of(1, 0, 5.8e7, 1, 400, 0, 0.00393)},
        {"aluminium", "Aluminium", of(1, 0, 3.5e7, 1, 235, 0, 0.004)},
        {"iron", "Pure iron", of(5000, 2.15, 1.0e7, 1, 76, 0, 0.005)},
        {"steel", "Low carbon steel", of(1500, 2.05, 6.0e6, 1, 50, 0, 0.004)},
        {"sheets", "Electrical steel sheets", of(7000, 1.95, 2.0e6, 1, 25), true},
        {"ferrite", "Power ferrite (MnZn)", of(2300, 0.48, 0.2, 1, 4), true},
        {"stainless", "Stainless steel (304)", of(1.02, 0, 1.4e6, 1, 16)},
        {"neodymium", "Neodymium magnet (N42)", of(1.05, 0, 6.7e5, 1, 8, 1.3), false, 90},
        {"ceramic", "Ferrite magnet", of(1.06, 0, 1e-4, 1, 4, 0.4), false, 90},
        {"alnico", "Alnico magnet", of(3, 0, 2e6, 1, 13, 1.25), false, 90},
        {"superconductor", "Superconductor", of(1e-6, 0, 0, 1, 1)},
        {"air", "Air", of(1, 0, 0, 1, 0.026)},
        {"water", "Water", of(1, 0, 0, 80, 0.6)},
        {"glass", "Glass", of(1, 0, 0, 6, 1)},
        {"fr4", "Circuit board (FR-4)", of(1, 0, 0, 4.4, 0.3)},
        {"teflon", "Teflon", of(1, 0, 0, 2.1, 0.25)},
        {"plastic", "Polyethylene", of(1, 0, 0, 2.3, 0.4)},
        {"ceramics", "Alumina", of(1, 0, 0, 9.8, 30)},
        {"wood", "Wood", of(1, 0, 0, 2, 0.15)},
        {"wool", "Mineral wool", of(1, 0, 0, 1.2, 0.04)},
        {"tungsten", "Tungsten alloy (90 %)", of(1, 0, 8e6, 1, 100)},
        {"silicon", "Silicon", of(1, 0, 0, 11.7, 150)},
        {"brick", "Brick", of(1, 0, 0, 4, 0.7)},
        {"concrete", "Concrete", of(1, 0, 0, 5, 1.6)},
        {"rubber", "Rubber", of(1, 0, 0, 3, 0.16)},
        {"pla", "PLA (3D printed)", of(1, 0, 0, 2.7, 0.13)},
        {"titanium", "Titanium (Ti-6Al-4V)", of(1, 0, 5.8e5, 1, 6.7)},
        {"custom", "Your own values", of(1, 0, 0, 1, 1)},
    };
    // Density by specific heat
    static const std::map<std::string, double> capacity = {{"copper", 3.45e6}, {"aluminium", 2.42e6}, {"iron", 3.54e6}, {"steel", 3.8e6}, {"sheets", 3.5e6}, {"ferrite", 3.6e6}, {"stainless", 4e6}, {"neodymium", 3.4e6}, {"ceramic", 3.7e6}, {"alnico", 3.2e6},
        {"superconductor", 3e6}, {"air", 1.2e3}, {"water", 4.18e6}, {"glass", 2.1e6}, {"fr4", 2e6}, {"teflon", 2.2e6}, {"plastic", 2.1e6}, {"ceramics", 3.4e6}, {"wood", 1e6}, {"wool", 8e4}, {"custom", 2e6}, {"rubber", 2e6}, {"pla", 2.2e6}, {"titanium", 2.33e6}, {"tungsten", 2.4e6}, {"silicon", 1.65e6}, {"brick", 1.5e6}, {"concrete", 2e6}};
    // Part of the heat of a black body that a usual surface radiates. Clean metals almost nothing, and anything that is painted 0.9
    static const std::map<std::string, double> emits = {{"copper", 0.05}, {"aluminium", 0.09}, {"iron", 0.3}, {"steel", 0.6}, {"sheets", 0.7}, {"stainless", 0.3}, {"neodymium", 0.1}, {"alnico", 0.3}, {"superconductor", 0.1}, {"air", 0}, {"tungsten", 0.2}, {"silicon", 0.7}, {"ceramics", 0.8}};
    static const std::map<std::string, double> takes = {{"copper", 0.3}, {"aluminium", 0.15}, {"stainless", 0.4}, {"steel", 0.7}, {"brick", 0.65}, {"concrete", 0.6}, {"wood", 0.6}, {"wool", 0.5}, {"plastic", 0.4}, {"teflon", 0.2}, {"ceramics", 0.25}, {"ferrite", 0.9}, {"glass", 0.1}};
    static const std::map<std::string, double> density = {{"copper", 8960}, {"aluminium", 2700}, {"iron", 7870}, {"steel", 7850}, {"sheets", 7650}, {"ferrite", 4800}, {"stainless", 7900}, {"neodymium", 7500}, {"ceramic", 4900}, {"alnico", 7200},
        {"superconductor", 6300}, {"air", 0}, {"water", 1000}, {"glass", 2500}, {"fr4", 1900}, {"teflon", 2200}, {"plastic", 950}, {"ceramics", 3900}, {"wood", 600}, {"wool", 50}, {"custom", 1000}, {"rubber", 1100}, {"pla", 1240}, {"titanium", 4430}, {"tungsten", 17000}, {"silicon", 2330}, {"brick", 1800}, {"concrete", 2300}};
    // Stiffness in GPa, Poisson, growth for each degree in 1e-6, and strength in MPa: where a metal starts to stay bent, or where a brittle one breaks when it is pulled
    static const std::map<std::string, std::array<double, 4>> stiff = {{"copper", {120, 0.34, 16.5, 200}}, {"aluminium", {69, 0.33, 23.6, 275}}, {"iron", {211, 0.29, 11.8, 120}}, {"steel", {205, 0.29, 11.7, 250}}, {"sheets", {190, 0.29, 12, 300}}, {"ferrite", {130, 0.28, 10, 50}},
        {"stainless", {193, 0.29, 17.2, 215}}, {"neodymium", {160, 0.24, 5, 80}}, {"ceramic", {150, 0.28, 10, 40}}, {"alnico", {150, 0.3, 11.5, 37}}, {"superconductor", {150, 0.3, 11, 30}}, {"glass", {70, 0.22, 9, 40}}, {"fr4", {22, 0.15, 14, 300}}, {"teflon", {0.5, 0.46, 125, 20}},
        {"plastic", {1, 0.42, 130, 25}}, {"ceramics", {370, 0.22, 8, 300}}, {"wood", {11, 0.35, 5, 40}}, {"wool", {1e-4, 0, 10, 0.01}}, {"custom", {1, 0.3, 0, 0}}, {"rubber", {0.005, 0.48, 150, 15}}, {"pla", {3.5, 0.36, 68, 50}}, {"titanium", {114, 0.34, 8.6, 880}},
        {"tungsten", {345, 0.28, 5.2, 600}}, {"silicon", {160, 0.22, 2.6, 300}}, {"brick", {15, 0.2, 6, 3}}, {"concrete", {30, 0.2, 10, 3}}};
    for (NamedMaterial& m : list) {
        if (const auto it = stiff.find(m.id); it != stiff.end()) m.solid = {it->second[0] * 1e9, it->second[1], density.at(m.id), it->second[2] * 1e-6, it->second[3] * 1e6};
        else m.flows = true;
        m.material.capacity = capacity.at(m.id); m.density = density.at(m.id);
        if (const auto it = emits.find(m.id); it != emits.end()) m.emits = it->second;
        if (const auto it = takes.find(m.id); it != takes.end()) m.takes = it->second;
        if (!std::strcmp(m.id, "glass")) m.clear = 0.8;
        // Sheets of 0.35 mm of a good quality: about 2.7 W/kg at 1.5 T and 50 Hz. Ferrite at 100 degrees: about 375 kW/m3 at 0.2 T and 100 kHz
        if (!std::strcmp(m.id, "sheets")) { m.material.lossK = 35.3; m.material.lossF = 1.4; m.material.lossB = 2.2; }
        if (!std::strcmp(m.id, "ferrite")) { m.material.lossK = 1.57; m.material.lossF = 1.46; m.material.lossB = 2.75; }
    }
    return list; }();
    return all;
}
const NamedMaterial& findMaterial(const std::string& id) {
    for (const NamedMaterial& m : materialList()) if (id == m.id) return m;
    return materialList()[0];
}

std::string MaterialOptions::text() const {
    const MaterialOptions normal;
    std::ostringstream out;
    const auto whole = [&](const char* name, int v, int usual) { if (v != usual) out << name << '=' << v << ' '; };
    whole("study", study, normal.study); whole("round", round, normal.round); whole("unit", unit, normal.unit); whole("show", show, normal.show);
    whole("lines", lines, normal.lines); whole("moving", moving, normal.moving); whole("detail", detail, normal.detail); whole("draft", draft, normal.draft); whole("flat", flat, normal.flat); whole("thick", thick, normal.thick); whole("large", large, normal.large); whole("vibrates", vibrates, normal.vibrates); whole("mode", mode, normal.mode); whole("warm", warm, normal.warm); whole("pushes", pushes, normal.pushes); whole("wet", wet, normal.wet); whole("evolves", evolves, normal.evolves); whole("plot", plot, normal.plot); whole("swirls", swirls, normal.swirls); whole("square", square, normal.square);
    for (auto [name, value] : {std::pair<const char*, std::string>{"depth", depth}, {"frequency", frequency}, {"outsidex", outsideX}, {"outsidey", outsideY}, {"air", air}, {"cooling", cooling}, {"weight", weight}, {"damping", damping}, {"times", times}, {"floor", floorAt}, {"arrives", arrives}, {"direction", direction}, {"cut", cutAt}, {"scale", scale}, {"span", span}, {"steps", steps}, {"otherspan", otherSpan}, {"othersteps", otherSteps}, {"hurry", hurry}, {"pulse", pulse}, {"x0", edges[0]}, {"x1", edges[1]}, {"y0", edges[2]}, {"y1", edges[3]}, {"z0", edges[4]}, {"z1", edges[5]}, {"rows", lineCount}, {"sticky", sticky}, {"pace", pace}, {"sun", sun}, {"high", high}, {"from", from}})
        if (value.find_first_not_of(' ') != std::string::npos) { std::replace(value.begin(), value.end(), ' ', '~'); out << name << '=' << value << ' '; }
    whole("sides", sides, normal.sides); whole("smoke", smoke, normal.smoke); whole("fast", fast, normal.fast);
    if (bright != normal.bright) out << "bright=" << bright << ' ';
    whole("stage", stage, normal.stage); whole("space", space, normal.space); whole("painted", painted, normal.painted); whole("open", open, normal.open);
    // The ones of the drawing in 3D that are not the usual ones
    const auto words = [](const FieldOptions& f) { std::vector<std::string> all; std::istringstream in(f.text()); for (std::string w; in >> w;) all.push_back(w); return all; };
    const std::vector<std::string> usual = words(normal.look), now = words(look);
    for (const std::string& w : now) if (std::find(usual.begin(), usual.end(), w) == usual.end()) out << "look_" << w << ' ';
    for (const std::string& w : usual) if (const std::string name = w.substr(0, w.find('=') + 1); std::none_of(now.begin(), now.end(), [&](const std::string& q) { return q.rfind(name, 0) == 0; })) out << "look_" << name << (name == "plane=" ? "1" : "0") << ' ';
    return out.str();
}

void MaterialOptions::set(const std::string& name, const std::string& value) {
    const int whole = std::atoi(value.c_str());
    std::string text = value;
    std::replace(text.begin(), text.end(), '~', ' ');
    if (name.rfind("look_", 0) == 0) { look.set(name.substr(5), value); return; }
    if (name == "stage") stage = std::clamp(whole, 0, 3);
    else if (name == "space") space = whole != 0;
    else if (name == "painted") painted = whole != 0;
    else if (name == "open") open = whole != 0;
    else if (name == "study") study = std::clamp(whole, 0, 6);
    else if (name == "round") round = whole != 0;
    else if (name == "square") square = whole != 0;
    else if (name == "pulse") pulse = text;
    else if (name == "swirls") swirls = std::clamp(whole, -1, 2);
    else if (name == "unit") unit = std::clamp(whole, 0, 2);
    else if (name == "show") show = std::clamp(whole, 0, 5);
    else if (name == "lines") lines = whole != 0;
    else if (name == "moving") moving = whole != 0;
    else if (name == "detail") detail = std::clamp(whole, 0, 2);
    else if (name == "draft") draft = whole != 0;
    else if (name == "cut") cutAt = text;
    else if (name == "scale") scale = text;
    else if (name == "depth") depth = text;
    else if (name == "frequency") frequency = text;
    else if (name == "outsidex") outsideX = text;
    else if (name == "outsidey") outsideY = text;
    else if (name == "air") air = text;
    else if (name == "cooling") cooling = text;
    else if (name == "arrives") arrives = text;
    else if (name == "direction") direction = text;
    else if (name == "sun") sun = text;
    else if (name == "high") high = text;
    else if (name == "from") from = text;
    else if (name == "flat") flat = whole != 0;
    else if (name == "thick") thick = whole != 0;
    else if (name == "large") large = whole != 0;
    else if (name == "vibrates") vibrates = whole != 0;
    else if (name == "mode") mode = std::clamp(whole, 0, 5);
    else if (name == "warm") warm = whole != 0;
    else if (name == "pushes") pushes = std::clamp(whole, 0, 3);
    else if (name == "wet") wet = whole;
    else if (name == "weight") weight = text;
    else if (name == "damping") damping = text;
    else if (name == "times") times = text;
    else if (name == "floor") floorAt = text;
    else if (name == "evolves") evolves = whole != 0;
    else if (name == "plot") plot = std::clamp(whole, 0, 4);
    else if (name == "span") span = text;
    else if (name == "steps") steps = text;
    else if (name == "sides") sides = std::clamp(whole, 0, 3);
    else if (name == "smoke") smoke = std::clamp(whole, 0, 3);
    else if (name == "fast") fast = whole != 0;
    else if (name == "bright") bright = std::clamp(std::atof(value.c_str()), 0.1, 5.0);
    else if (name == "rows") lineCount = text;
    else if (name == "sticky") sticky = text;
    else if (name == "pace") pace = text;
    else if (name == "hurry") hurry = text;
    else if (name == "otherspan") otherSpan = text;
    else if (name == "othersteps") otherSteps = text;
    else if (name.size() == 2 && name[0] >= 'x' && name[0] <= 'z' && (name[1] == '0' || name[1] == '1')) edges[2 * (name[0] - 'x') + name[1] - '0'] = text;
}

std::string MaterialRequest::key() const {
    std::ostringstream out;
    out.precision(17);
    const MaterialOptions& o = options;
    out << o.study << ' ' << o.round << ' ' << o.unit << ' ' << o.detail << ' ' << o.length << ' ' << o.hertz << ' ' << o.celsius << ' ' << o.exchange << ' ' << o.outside.x << ' ' << o.outside.y << ' ' << o.strength << ' ' << o.angle << ' ' << o.flat << ' ' << o.airModel() << ' ' << (o.square ? o.on : 0);
    if (o.light != glm::dvec3(0)) out << " sun " << o.light.x << ' ' << o.light.y << ' ' << o.light.z;
    if (o.moves()) out << " t " << o.lapse << ' ' << o.parts;
    if (o.bends()) out << " bends " << o.thick << o.large << o.vibrates << o.warm << o.pushes << o.wet << ' ' << o.falls << ' ' << o.damped << ' ' << o.floor;
    for (const MaterialPiece& p : pieces) { out << '\n' << p.id << ' ' << p.material << ' ' << p.content; for (const auto& [name, v] : p.amounts) out << ' ' << name << '=' << v; }
    for (const BuildPart& p : parts) out << "\nin 3D " << p.kind << ' ' << p.shape << ' ' << p.around << ' ' << p.axis << ' ' << p.at.x << ' ' << p.at.y << ' ' << p.at.z << ' ' << p.width << ' ' << p.height << ' ' << p.depth << ' ' << p.leg << ' ' << p.gap << ' ' << p.radius << ' ' << p.hole << ' ' << p.length << ' ' << p.thick << ' ' << p.turns << ' ' << p.contact;
    return out.str();
}

FemProblem problemOf(const MaterialRequest& request, int study) {
    const MaterialOptions& o = request.options;
    FemProblem p;
    p.kind = study;
    const bool wave = study == FemProblem::Wave;
    p.axial = o.round && !wave;
    p.unit = o.unit == 0 ? 1 : o.unit == 1 ? 0.01 : 0.001;
    p.depth = o.length > 0 && !wave ? o.length * p.unit : 1;
    p.frequency = study == FemProblem::Magnetic || wave ? o.hertz : 0;
    if (wave || study == FemProblem::Air) { p.arrives = o.strength; p.angle = o.angle; p.flat = o.flat; }
    if (o.uses(study)) p.outside = o.round ? dvec2(0, o.outside.y) : o.outside;
    if (study == FemProblem::Heat || wave) p.outside = dvec2(0);
    p.air = o.celsius; p.exchange = o.exchange;
    for (const MaterialPiece& piece : request.pieces) {
        const NamedMaterial& named = findMaterial(piece.material);
        FemPart q;
        q.material = named.material;
        const auto amount = [&](const char* name, double usual) { const auto it = piece.amounts.find(name); return it == piece.amounts.end() || !std::isfinite(it->second) ? usual : it->second; };
        const bool given = piece.amounts.count("current") != 0;
        FemMaterial& m = q.material;
        if (piece.material == "custom") {
            m.mu = std::max(amount("mu", 1), 1e-9); m.saturation = std::max(amount("saturation", 0), 0.0); m.conductivity = std::max(amount("conductivity", 0), 0.0);
            m.epsilon = std::max(amount("epsilon", 1), 1e-6); m.heat = std::max(amount("conduction", 1), 1e-6);
        }
        const double magnet = amount("remanence", glm::length(m.remanence)), angle = amount("angle", 90) * PI / 180;
        m.remanence = magnet * dvec2(o.round ? 0 : std::cos(angle), o.round ? (std::sin(angle) < 0 ? -1 : 1) : std::sin(angle));
        // Without field the slope of a magnet is all that matters
        q.turns = std::max(amount("turns", 1), 1e-9);
        q.driven = given;
        q.phase = amount("phase", 0) * PI / 180;
        q.amperes = amount("current", 0) * q.turns;
        const auto formula = [&](const char* name) -> std::function<double(double)> {
            const auto it = piece.formulas.find(name);
            if (it == piece.formulas.end() || !o.moves() || study != FemProblem::Magnetic || !o.uses(study)) return nullptr;
            return [tape = it->second](double t) { const double* in[] = {&t}; double re = 0, im = 0; return tape->run(in, 1, &re, tape->complex() ? &im : nullptr) && std::isfinite(re) ? re : 0; };
        };
        if (const auto f = formula("current")) q.amperesAt = [f, turns = q.turns](double t) { return f(t) * turns; };
        q.start = amount("begins", NAN);
        q.solid = m.conductivity > 0 && !named.sheets && piece.amounts.count("turns") == 0;
        if (named.sheets) m.conductivity = 0;
        q.metal = m.conductivity > 1 || piece.material == "superconductor";
        q.floating = q.metal && amount("free", 0) != 0;
        q.volts = amount("volts", 0); q.charge = amount("charge", 0);
        q.watts = amount("watts", 0);
        if (piece.material == "custom") m.capacity = std::max(amount("capacity", m.capacity), 1.0);
        q.fixed = piece.amounts.count("hot") != 0;
        q.temperature = amount("hot", 0);
        if (const int number = (int)std::lround(std::clamp(amount("winding", 0), -99.0, 99.0)); number && study == FemProblem::Magnetic) {
            // All the pieces with this number, or with its negative, are one coil. Its circuit can be written in any of them
            size_t k = 0;
            while (k < p.windings.size() && p.windings[k].number != std::abs(number)) k++;
            if (k == p.windings.size()) { p.windings.emplace_back(); p.windings[k].number = std::abs(number); }
            FemWinding& w = p.windings[k];
            q.winding = (int)k; q.sense = number < 0 ? -1 : 1; q.solid = false;
            q.amperes = 0; q.phase = 0;
            if (number > 0) {
                w.open = w.open && !piece.amounts.count("feed") && !piece.amounts.count("ohms");
                w.volts += amount("feed", 0); w.ohms += std::max(amount("ohms", 0), 0.0);
                if (piece.amounts.count("feed")) w.phase = amount("phase", 0) * PI / 180;
                if (const double c = amount("farads", 0); c > 0) w.farads = c;
                if (const auto f = formula("feed")) w.voltsAt = f;
                if (const auto f = formula("ohms")) w.ohmsAt = f;
            }
        }
        // The wires of a coil with a gauge, and the enamel and the air between them
        q.wire.copper = std::max(amount("wire", 0), 0.0); q.wire.strands = std::max((int)std::lround(amount("strands", 1)), 1); q.wire.wide = std::max(amount("foil", 0), 0.0);
        if (const double fill = amount("fill", 0); q.wire.copper > 0 && fill > 0 && m.conductivity > 0 && !q.solid) {
            q.fill = std::min(fill, 0.95);
            if (study == FemProblem::Magnetic) {
                if (!(o.uses(FemProblem::Magnetic) && o.moves())) q.wound = woundOf(q.wire, q.fill, m.conductivity, p.frequency);
                m.conductivity *= q.fill / q.wound.skin;
            } else if (study == FemProblem::Heat) { m.heat = woundHeat(m.heat, q.fill); m.capacity = q.fill * m.capacity + (1 - q.fill) * 1.6e6; }
        }
        p.parts.push_back(q);
    }
    return p;
}

// In time. First one result that does not move, to choose the triangles, and then all the steps with them
static void evolve(const MaterialRequest& request, const MeshRequest& shape, const std::function<void(MaterialPicture)>& send) {
    MaterialPicture picture;
    picture.request = request;
    const MaterialOptions& o = request.options;
    const auto fail = [&](const std::string& error) { picture.error = error; picture.finished = true; send(picture); };
    Mesher mesher(shape);
    if (!mesher.error().empty()) return fail(mesher.error());
    static const double errors[] = {0.05, 0.02, 0.007};
    static const int most[] = {1500, 3500, 10000};
    const bool heat = o.study == FemProblem::Heat;
    const FemProblem problem = problemOf(request, o.study);
    const bool formulas = std::any_of(request.pieces.begin(), request.pieces.end(), [](const MaterialPiece& p) { return !p.formulas.empty(); });
    const double turns = heat ? 0 : o.hertz * o.lapse;
    double steps = std::max(std::array<double, 3>{100, 200, 400}[o.detail] * (formulas ? 2 : 1), turns * std::array<double, 3>{24, 40, 80}[o.detail]);
    if (o.parts >= 1) steps = std::round(o.parts);
    if (steps > 20000) return fail("There are too many turns in this time. Use a shorter one");
    if (steps < 8 * turns) return fail("These steps are too long for this frequency: there have to be 8 or more in each turn");
    FemProblem first = problem;
    if (!heat && !(first.frequency > 0)) first.frequency = 1 / o.lapse;
    FemProblem currents = problemOf(request, FemProblem::Magnetic);
    std::shared_ptr<FemSolution> field;
    std::vector<double> given;
    for (const FemPart& p : problem.parts) given.push_back(p.watts);
    if (heat && std::any_of(currents.parts.begin(), currents.parts.end(), [](const FemPart& p) { return p.amperes != 0 || p.winding >= 0; })) {
        field = solveFem(currents, mesher, errors[o.detail], most[o.detail]);
        if (!field->error.empty()) return fail(field->error);
        for (size_t i = 0; i < given.size(); i++) first.parts[i].watts = given[i] + field->parts[i].lost;
    }
    if (heat && std::all_of(first.parts.begin(), first.parts.end(), [](const FemPart& p) { return p.watts == 0 && !p.fixed; })) for (FemPart& p : first.parts) p.watts = 1;     // so there is something to follow
    const auto s = solveFem(first, mesher, errors[o.detail], most[o.detail]);
    if (!s->error.empty()) return fail(s->error);
    const FemProblem cold = currents;
    bool started = false;
    const auto heats = [&](const std::vector<double>& degrees, std::vector<double>& watts) {
        if (!field) { watts = given; if (started) return false; return started = true; }
        bool changes = !started;
        for (size_t i = 0; i < cold.parts.size(); i++) if (const double a = cold.parts[i].material.warmer; a > 0 && field->parts[i].lost > 0) {
            const double next = cold.parts[i].material.conductivity / std::max(1 + a * (degrees[i] - 20), 0.05);
            if (std::fabs(next / currents.parts[i].material.conductivity - 1) > 0.005) { currents.parts[i].material.conductivity = next; changes = true; }
        }
        if (!changes) return false;
        started = true;
        field = solveFem(currents, s->mesh);
        for (size_t i = 0; i < given.size(); i++) watts[i] = given[i] + field->parts[i].lost;
        return true;
    };
    moveFem(problem, s->mesh, o.lapse, (int)steps, 250, heat ? FemWatts(heats) : FemWatts(), [&](const FemMovie& m) {
        picture.movie = std::make_shared<FemMovie>(m);
        picture.solution = m.base; picture.magnetic = field; picture.error = m.error; picture.finished = m.finished;
        send(picture);
    });
}

void solveMaterials(const MaterialRequest& request, const std::function<void(MaterialPicture)>& send) {
    MaterialPicture picture;
    picture.request = request;
    if (request.pieces.empty()) return;
    const MaterialOptions& o = request.options;
    MeshRequest shape;
    shape.half = o.round;
    for (const MaterialPiece& p : request.pieces) {
        MeshRegion region;
        for (const auto& tape : p.sides) region.sides.push_back([tape](const double* x, const double* y, int n, double* out) {
            const double* inputs[] = {x, y};
            double im[256];
            if (!tape->run(inputs, n, out, tape->complex() ? im : nullptr)) for (int i = 0; i < n; i++) {     // some of them are not in the domain of the function
                const double* one[] = {x + i, y + i};
                if (!tape->run(one, 1, out + i, tape->complex() ? im + i : nullptr)) { out[i] = NAN; im[i] = 0; }
            }
            if (tape->complex()) for (int i = 0; i < n; i++) if (std::fabs(im[i]) > 1e-12 * (1 + std::fabs(out[i]))) out[i] = NAN;
        });
        shape.regions.push_back(std::move(region));
    }
    if (o.study == FemProblem::Wave) {
        // Small pieces need the space of half a wave around, and all of it triangles that are smaller than the wave
        const FemProblem problem = problemOf(request, o.study);
        const double wave = 299792458.0 / o.hertz / problem.unit, part = std::array<double, 3>{4, 5, 8}[o.detail];
        shape.half = false;
        shape.margin = 1.1; shape.space = wave / 2;
        double triangles = 0;
        {
            const Mesher first(shape);
            if (!first.error().empty()) { picture.error = first.error(); send(picture); return; }
            const Mesh& m = first.mesh();
            shape.sides.assign(request.pieces.size() + 1, wave / part);
            for (size_t i = 0; i < request.pieces.size(); i++) if (const FemPart& q = problem.parts[i]; !q.driven) shape.sides[i] = reflects(q.material) ? 0 : wave / part / std::clamp(waveIndex(q.material, o.hertz).real(), 1.0, 12.0);
            for (const auto& t : m.triangles) {
                const dvec2 a = m.points[t.v[1]] - m.points[t.v[0]], b = m.points[t.v[2]] - m.points[t.v[0]];
                if (const double side = shape.sides[t.region < 0 ? request.pieces.size() : t.region]; side > 0) triangles += std::fabs(a.x * b.y - a.y * b.x) / 2 / (0.3 * side * side);
            }
        }
        if (triangles > 70000) { picture.error = "The wave is too small for these pieces, and it would need too many triangles. Use a lower frequency"; send(picture); return; }
        Mesher mesher(shape);
        const auto s = solveFem(problem, mesher, std::array<double, 3>{0.06, 0.02, 0.006}[o.detail], std::array<int, 3>{12000, 30000, 80000}[o.detail], [&](std::shared_ptr<FemSolution> part) { picture.solution = part; picture.error = part->error; send(picture); });
        picture.solution = s; picture.error = s->error; picture.finished = true;
        send(picture);
        return;
    }
    if (o.bends()) { solveBending(request, shape, send); return; }
    if (o.moves()) { evolve(request, shape, send); return; }
    static const double errors[] = {0.03, 0.007, 0.0015};
    static const int most[] = {5000, 16000, 60000};
    Mesher mesher(shape);
    if (!mesher.error().empty()) { picture.error = mesher.error(); send(picture); return; }
    FemProblem problem = problemOf(request, o.study);
    const auto show = [&](std::shared_ptr<FemSolution> s, bool finished) { picture.solution = s; picture.error = s->error; picture.finished = finished; send(picture); };
    if (o.study != FemProblem::Heat) {
        const auto s = solveFem(problem, mesher, errors[o.detail], most[o.detail], [&](std::shared_ptr<FemSolution> part) { show(part, false); });
        if (s->error.empty() && o.study == FemProblem::Electric && !o.round && problem.outside == dvec2(0)) {
            FemProblem vacuum = problem;
            for (FemPart& p : vacuum.parts) p.material.epsilon = 1;
            picture.empty = solveFem(vacuum, s->mesh)->energy;
        }
        show(s, true);
        return;
    }
    // The currents heat the pieces, and the copper has more resistance when it is hot
    FemProblem currents = problemOf(request, FemProblem::Magnetic);
    const bool heated = std::any_of(currents.parts.begin(), currents.parts.end(), [](const FemPart& p) { return p.amperes != 0 || p.winding >= 0; });
    std::shared_ptr<FemSolution> field, last;
    std::vector<double> given;
    for (const FemPart& p : problem.parts) given.push_back(p.watts);
    const auto heat = [&](const FemSolution& f) { for (size_t i = 0; i < given.size(); i++) problem.parts[i].watts = given[i] + f.parts[i].lost; };
    if (heated) {
        field = solveFem(currents, mesher, errors[o.detail], most[o.detail] * 2 / 3);
        if (!field->error.empty()) { show(field, true); return; }
        heat(*field);
    }
    last = solveFem(problem, mesher, errors[o.detail], most[o.detail], [&](std::shared_ptr<FemSolution> part) { show(part, false); });
    for (int k = 0; heated && last->error.empty() && k < 25; k++) {
        const FemProblem cold = problemOf(request, FemProblem::Magnetic);
        bool changes = false;
        for (size_t i = 0; i < cold.parts.size(); i++) if (const double a = cold.parts[i].material.warmer; a > 0 && !last->mesh->empty[i] && field->parts[i].lost > 0) {
            const double more = 1 + a * (last->parts[i].mean - 20), before = currents.parts[i].material.conductivity;
            currents.parts[i].material.conductivity = cold.parts[i].material.conductivity / std::max(more, 0.05);
            changes = changes || std::fabs(before / currents.parts[i].material.conductivity - 1) > 1e-4;
            if (more > 20) { picture.error = "It becomes hotter without end: the resistance grows faster than the cooling"; send(picture); return; }
        }
        if (!changes) break;
        field = solveFem(currents, last->mesh);
        heat(*field);
        last = solveFem(problem, last->mesh);
        if (k == 24) last->warning = "The temperature did not settle";
    }
    picture.magnetic = field;
    show(last, true);
}

double niceAbove(double v) {
    if (!(v > 0) || !std::isfinite(v)) return 1;
    const double power = std::pow(10, std::floor(std::log10(v)));
    for (const double k : {1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0}) if (k * power >= v * 0.9999) return k * power;
    return 10 * power;
}

// The triangles, and the border of each piece
static void outline(Painting& out, const Mesh& mesh, bool heat) {
    const auto line = [&](int a, int b) { out.mesh.push_back(glm::vec2(mesh.points[a] - out.center)); out.mesh.push_back(glm::vec2(mesh.points[b] - out.center)); };
    for (const auto& t : mesh.triangles) if (!heat || t.region >= 0) for (int i = 0; i < 3; i++) { const int a = t.v[(i + 1) % 3], b = t.v[(i + 2) % 3]; line(a, t.v[3 + i]); line(t.v[3 + i], b); }
    // The borders, joined in long lines
    std::map<int, std::vector<int>> starts;
    std::vector<char> done(mesh.borders.size(), 0);
    for (size_t i = 0; i < mesh.borders.size(); i++) { starts[mesh.borders[i].side.a].push_back((int)i); starts[mesh.borders[i].side.b].push_back((int)i); }
    for (size_t i = 0; i < mesh.borders.size(); i++) if (!done[i]) {
        const int piece = std::max(mesh.borders[i].left, mesh.borders[i].right);
        std::vector<int> list;
        for (const bool back : {false, true}) {
            int at = back ? mesh.borders[i].side.a : mesh.borders[i].side.b;
            if (!back) { done[i] = 1; list = {mesh.borders[i].side.a, mesh.borders[i].side.middle, at}; }
            for (bool more = true; more;) {
                more = false;
                for (const int k : starts[at]) if (!done[k] && std::max(mesh.borders[k].left, mesh.borders[k].right) == piece) {
                    const Mesh::Side& next = mesh.borders[k].side;
                    done[k] = 1;
                    at = next.a == at ? next.b : next.a;
                    if (back) { list.insert(list.begin(), next.middle); list.insert(list.begin(), at); } else { list.push_back(next.middle); list.push_back(at); }
                    more = true;
                    break;
                }
            }
        }
        Painting::Border b{{}, piece};
        for (const int k : list) b.points.push_back(mesh.points[k]);
        out.borders.push_back(std::move(b));
    }
}

// A side that is curved is divided in two. The other ones are not, or there would be points without color between neighbors
static void addTriangle(Painting& out, const dvec2* p, const double* v, const double* l) {
    Painting::Vertex w;
    for (int k = 0; k < 2; k++) for (int i = 0; i < 3; i++) { w.value[k][i] = (float)v[k * 3 + i]; w.line[k][i] = (float)l[k * 3 + i]; }
    static const glm::vec2 inside[6] = {{1, 0}, {0, 1}, {0, 0}, {0, 0.5f}, {0.5f, 0}, {0.5f, 0.5f}};
    const auto add = [&](const dvec2& place, const glm::vec2& in) { w.place = glm::vec2(place - out.center); w.inside = in; out.vertices.push_back(w); };
    int around[6], count = 0;
    for (int i = 0; i < 3; i++) {
        const int next = (i + 1) % 3, middle = 3 + (i + 2) % 3;
        around[count++] = i;
        if (glm::length(p[middle] - (p[i] + p[next]) * 0.5) > 1e-6 * glm::length(p[next] - p[i])) around[count++] = middle;
    }
    if (count == 3) { for (int i = 0; i < 3; i++) add(p[i], inside[i]); return; }
    const dvec2 center = (4.0 * (p[3] + p[4] + p[5]) - (p[0] + p[1] + p[2])) / 9.0;
    for (int i = 0; i < count; i++) { add(center, glm::vec2(1 / 3.0f)); for (const int k : {around[i], around[(i + 1) % count]}) add(p[k], inside[k]); }
}

// Real and imaginary part, so the wave can move without calculating it again
static std::shared_ptr<Painting> paintWave(const FemSolution& s, int show) {
    auto out = std::make_shared<Painting>();
    const Mesh& mesh = *s.mesh;
    out->center = mesh.center;
    out->turns = show < 2;
    out->both = show == 0; out->mean = show == 1;
    const double wave = 299792458.0 / s.problem.frequency / s.problem.unit;
    std::vector<std::pair<double, double>> places;
    if (show < 2) {
        // Outside of the triangles, up to some distance
        const double from = mesh.radius * 0.998, step = std::min(wave / 3, mesh.radius / 6), most = std::max(2.6 * mesh.radius, mesh.radius + 2 * wave);
        const int rings = std::clamp((int)std::ceil((most - from) / step), 4, 60), around = std::clamp((int)std::ceil(2 * PI * most / step), 48, 400), wide = 2 * around + 1;
        std::vector<dvec2> places;
        std::vector<Complex> values;
        for (int i = 0; i <= 2 * rings; i++) {
            const double r = from + (most - from) * i / (2 * rings);
            const auto ring = s.waveCircle(r, wide, 0, PI / around);
            for (int j = 0; j < wide; j++) places.push_back(mesh.center + r * dvec2(std::cos(PI / around * j), std::sin(PI / around * j)));
            values.insert(values.end(), ring.begin(), ring.end());
        }
        for (int i = 0; i < rings; i++) for (int j = 0; j < around; j++) for (const auto& c : {std::array<int, 6>{0, 0, 2, 0, 2, 2}, std::array<int, 6>{0, 0, 2, 2, 0, 2}}) {
            int k[6];
            for (int n = 0; n < 3; n++) k[n] = (2 * i + c[2 * n]) * wide + 2 * j + c[2 * n + 1];
            for (int n = 0; n < 3; n++) { const int a = (n + 1) % 3, b = (n + 2) % 3; k[3 + n] = (2 * i + (c[2 * a] + c[2 * b]) / 2) * wide + 2 * j + (c[2 * a + 1] + c[2 * b + 1]) / 2; }
            dvec2 p[6];
            double x[6], y[6];
            for (int n = 0; n < 6; n++) { p[n] = places[k[n]]; x[n] = values[k[n]].real(); y[n] = values[k[n]].imag(); }
            addTriangle(*out, p, x, y);
        }
    }
    for (const auto& e : mesh.triangles) {
        if (show > 1 || (e.region >= 0 && !s.problem.parts[e.region].driven && reflects(s.problem.parts[e.region].material))) continue;
        dvec2 p[6];
        double x[6], y[6];
        for (int i = 0; i < 6; i++) { p[i] = mesh.points[e.v[i]]; x[i] = s.value[e.v[i]].real(); y[i] = s.value[e.v[i]].imag(); }
        const dvec2 a = p[1] - p[0], b = p[2] - p[0];
        places.push_back({std::hypot(x[3], y[3]), std::fabs(a.x * b.y - a.y * b.x)});
        addTriangle(*out, p, x, y);
    }
    std::sort(places.begin(), places.end());
    double whole = 0, until = 0, top = 1;
    for (const auto& q : places) whole += q.second;
    for (const auto& q : places) if ((until += q.second) >= 0.985 * whole) { top = q.first; break; }
    out->high = niceAbove(top);
    out->low = out->both ? -out->high : 0;
    outline(*out, mesh, false);
    return out;
}

std::shared_ptr<Painting> paint(const MaterialPicture& picture, int show, bool lines, double phase) {
    auto out = std::make_shared<Painting>();
    if (!picture.solution || !picture.solution->error.empty()) return out;
    const FemSolution& s = *picture.solution;
    if (s.problem.kind == FemProblem::Wave) return paintWave(s, show);
    const Mesh& mesh = *s.mesh;
    const FemProblem& problem = s.problem;
    const bool alternating = problem.kind == FemProblem::Magnetic && problem.frequency > 0, moves = alternating && std::isfinite(phase);
    const Complex turn = moves ? std::polar(1.0, phase) : 1.0;
    const bool potential = problem.kind == FemProblem::Electric ? show == 1 : problem.kind == FemProblem::Heat && show == 0;
    const bool current = problem.kind == FemProblem::Magnetic && show == 1, bends = problem.kind == FemProblem::Solid, heat = problem.kind == FemProblem::Heat || bends;     // heat: nothing is drawn outside of the pieces
    const double NOTHING = -1e30;
    const auto length = [&](const FemSolution::Field& f) {
        if (!alternating) return std::hypot(f.x.real(), f.y.real());
        if (moves) return std::hypot((f.x * turn).real(), (f.y * turn).real());
        return std::sqrt((std::norm(f.x) + std::norm(f.y) + std::abs(f.x * f.x + f.y * f.y)) / 2);
    };
    const auto shown = [&](Complex value, const FemSolution::Field& f, const dvec2& place, int region, Complex rate = 0) -> double {
        if (show == 2 || (heat && region < 0)) return NOTHING;
        if (bends) {
            if (show == 1) return std::abs(value);
            const BendSolution::Stress t{f.x.real(), f.x.imag(), f.y.real(), f.y.imag()};
            if (show != 3) return t.mises();
            double high, low, angle;
            t.main(high, low, angle);
            high = std::max(high, t.z); low = std::min(low, t.z);
            return high > -low ? high : low;
        }
        if (potential) return value.real();
        if (!current) return length(f);
        if (region < 0) return NOTHING;
        const Complex j = s.current(place, region, value, rate);
        if (j == 0.0 && !(problem.parts[region].material.conductivity > 0 && problem.parts[region].solid && (alternating || !s.rate.empty())) && !problem.parts[region].driven) return NOTHING;
        return !alternating ? j.real() : moves ? (j * turn).real() : std::abs(j);
    };
    out->center = mesh.center;
    out->both = (current && (!alternating || moves)) || (bends && show == 3);
    out->mean = !out->both && !potential;

    std::vector<std::pair<double, double>> places;       // the values and how much each one counts
    std::vector<double> values;                  // near the pieces, for the colors
    // Lines of the field, equal voltage or equal temperature
    double least = 1e300, largest = -1e300;
    const bool twoPi = problem.kind == FemProblem::Magnetic && problem.axial;
    // The lines are the ones of the moment with the strongest field: the one of a transformer is 0 when its voltage is the largest
    Complex squares = 0, still = 1;
    if (alternating && !moves) for (size_t t = 0; t < mesh.triangles.size(); t++) {
        const auto& v = mesh.triangles[t].v;
        const dvec2 a = mesh.points[v[1]] - mesh.points[v[0]], b = mesh.points[v[2]] - mesh.points[v[0]];
        for (int i = 3; i < 6; i++) { const auto& f = s.field[s.smooth[t * 6 + i]]; squares += (f.x * f.x + f.y * f.y) * std::fabs(a.x * b.y - a.y * b.x); }
    }
    if (std::abs(squares) > 0) still = std::polar(1.0, -std::arg(squares) / 2);
    const auto lineOf = [&](Complex value, const dvec2& place) { return ((twoPi ? 2 * PI * place.x * problem.unit : 1) * value * (moves ? turn : still)).real(); };
    for (size_t t = 0; t < mesh.triangles.size(); t++) {
        const auto& e = mesh.triangles[t];
        if (heat && (e.region < 0 || (bends && !s.smooth[t * 6]))) continue;
        dvec2 p[6];
        double v[6], l[6];
        for (int i = 0; i < 6; i++) {
            p[i] = mesh.points[e.v[i]];
            v[i] = shown(s.value[e.v[i]], s.field[s.smooth[t * 6 + i]], p[i], e.region, s.rate.empty() ? Complex(0) : s.rate[e.v[i]]);
            l[i] = lineOf(s.value[e.v[i]], p[i]);
            least = std::min(least, l[i]); largest = std::max(largest, l[i]);
        }
        if (v[0] > NOTHING / 2) {
            const dvec2 a = p[1] - p[0], b = p[2] - p[0];
            values.push_back((v[3] + v[4] + v[5]) / 3);
            if (!current && !moves) places.push_back({values.back(), std::sqrt(std::fabs(a.x * b.y - a.y * b.x))});
        }
        addTriangle(*out, p, v, l);
    }
    // Rings outside of the mesh, larger and larger. They start a little inside, so there is no space between them
    const size_t inside = out->vertices.size();
    if (!heat) {
        const int around = 48, rings = 22;
        const double from = problem.axial ? -PI / 2 : 0, step = (problem.axial ? PI : 2 * PI) / around;
        std::vector<dvec2> places;
        std::vector<double> v, l;
        const int wide = 2 * around + 1;
        for (int i = 0; i <= 2 * rings; i++) for (int j = 0; j < wide; j++) {
            const double r = mesh.radius * 0.998 * std::pow(1.25, i / 2.0), a = from + step * j / 2;
            dvec2 q = mesh.center + r * dvec2(std::cos(a), std::sin(a));
            if (problem.axial) q.x = j == 0 || j == wide - 1 ? 0 : q.x;
            Complex value;
            FemSolution::Field f;
            s.outside(q, value, f);
            places.push_back(q); v.push_back(shown(value, f, q, -1)); l.push_back(lineOf(value, q));
        }
        for (int i = 0; i < rings; i++) for (int j = 0; j < around; j++) for (const auto& c : {std::array<int, 6>{0, 0, 2, 0, 2, 2}, std::array<int, 6>{0, 0, 2, 2, 0, 2}}) {
            int k[6];
            for (int n = 0; n < 3; n++) k[n] = (2 * i + c[2 * n]) * wide + 2 * j + c[2 * n + 1];
            for (int n = 0; n < 3; n++) { const int a = (n + 1) % 3, b = (n + 2) % 3; k[3 + n] = (2 * i + (c[2 * a] + c[2 * b]) / 2) * wide + 2 * j + (c[2 * a + 1] + c[2 * b + 1]) / 2; }
            dvec2 p[6];
            double x[6], y[6];
            for (int n = 0; n < 6; n++) { p[n] = places[k[n]]; x[n] = v[k[n]]; y[n] = l[k[n]]; }
            addTriangle(*out, p, x, y);
        }
    }
    std::rotate(out->vertices.begin(), out->vertices.begin() + inside, out->vertices.end());       // under the mesh
    if (alternating) {                           // the same lines while it moves
        least = 1e300; largest = 0;
        for (size_t i = 0; i < mesh.points.size(); i++) largest = std::max(largest, std::abs(s.flux[i]));
        least = -largest;
    }
    if (lines && !bends && largest > least) out->spacing = (largest - least) / 24;
    if (!values.empty()) {
        if (alternating && moves) {              // of all the turn
            values.clear();
            for (size_t t = 0; t < mesh.triangles.size(); t++) if (!current) {
                const auto& f = s.field[s.smooth[t * 6 + 3]];
                const auto& e = mesh.triangles[t];
                const dvec2 a = mesh.points[e.v[1]] - mesh.points[e.v[0]], b = mesh.points[e.v[2]] - mesh.points[e.v[0]];
                values.push_back(std::sqrt((std::norm(f.x) + std::norm(f.y) + std::abs(f.x * f.x + f.y * f.y)) / 2));
                places.push_back({values.back(), std::sqrt(std::fabs(a.x * b.y - a.y * b.x))});
            }
                else if (const int r = mesh.triangles[t].region; r >= 0) if (const double j = std::abs(s.current(mesh.points[mesh.triangles[t].v[3]], r, s.value[mesh.triangles[t].v[3]])); j > 0) values.push_back(j);
            if (values.empty()) values.push_back(1);
        }
        if (out->both) for (double& v : values) v = std::fabs(v);
        std::sort(values.begin(), values.end());
        if (potential) { out->low = values.front(); out->high = values.back(); for (const FemSolution::Part& q : s.parts) if (heat && q.area > 0) { out->low = std::min(out->low, q.coldest); out->high = std::max(out->high, q.hottest); } }
        else {
            // The field has no end at a sharp corner, so the largest values do not count
            // There the triangles are many and small
            double whole = 0, until = 0;
            if (!places.empty()) { std::sort(places.begin(), places.end()); for (const auto& q : places) whole += q.second; }
            double top = values.back();
            for (const auto& q : places) if ((until += q.second) >= 0.97 * whole) { top = q.first; break; }
            if (bends && show == 1) top = values.back();
            out->high = niceAbove(top);
            out->low = out->both ? -out->high : 0;
        }
        if (!(out->high > out->low)) out->high = out->low + std::max(std::fabs(out->low) * 1e-6, 1e-12);
    }
    outline(*out, mesh, heat);
    return out;
}
