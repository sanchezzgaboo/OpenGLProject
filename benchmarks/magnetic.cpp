// The magnetic field of some wires at some points, to compare it with other programs. See fem/compare.py
// benchmarks_magnetic unit radius < file, where the unit is in metres and each line of the file is one of these:
//   wire 10 (3cos(t), 3sin(t), 0)        point 0 0 1
// It writes the three parts of B in each point, and "time": segments, milliseconds to make the wires and for each point
#include "document/graph.h"
#include "physics/fields/magnetic.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>

int main(int argc, char** argv) {
    if (argc < 3) { std::cerr << "benchmarks_magnetic unit radius < file\n"; return 1; }
    using Clock = std::chrono::steady_clock;
    const auto since = [](Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); };
    Graph graph;
    graph.is3D = graph.magnetic = true;
    std::vector<double> currents;
    std::vector<glm::dvec3> places;
    for (std::string line, word; std::getline(std::cin, line);) {
        std::istringstream in(line);
        in >> word;
        if (word == "wire") { double i; in >> i; currents.push_back(i); std::getline(in, line); graph.add(line); }
        else if (word == "point") { glm::dvec3 p; in >> p.x >> p.y >> p.z; places.push_back(p); }
    }
    graph.analyze(); graph.wait(); graph.analyze();
    auto start = Clock::now();
    std::vector<Wire> wires;
    for (size_t i = 0; i < currents.size(); i++) {
        const Expression& e = graph.expressions[i];
        if (!e.shape) { std::cerr << e.text << ": " << e.error << '\n'; return 1; }
        for (Wire& w : makeWires(*e.shape, currents[i], 5)) wires.push_back(std::move(w));
    }
    const MagneticField field(wires, std::atof(argv[1]), std::atof(argv[2]));
    const double first = since(start);
    const auto b = field.at(places);
    std::vector<glm::dvec3> many;
    while (many.size() < 20000) many.insert(many.end(), places.begin(), places.end());
    field.at(many);                                                  // the processor raises its speed
    start = Clock::now();
    field.at(many);
    const double second = since(start);
    for (const glm::dvec3& v : b) std::printf("%.12g %.12g %.12g\n", v.x, v.y, v.z);
    std::printf("time %d %.4f %.6f\n", field.segments(), first, second / many.size());
    // The pictures of the window: milliseconds until each one, the best of 5
    FieldRequest request;
    request.range = 5;
    request.options.radius = argv[2];
    request.options.thickness = std::atof(argv[2]);
    for (size_t i = 0; i < currents.size(); i++) request.wires.push_back({(int)i + 1, graph.expressions[i].shape, currents[i]});
    std::vector<double> best;
    for (int k = 0; k < 5; k++) {
        std::vector<double> times;
        start = Clock::now();
        solveField(request, [&](const FieldPicture&) { times.push_back(since(start)); return true; });
        if (best.empty() || times.back() < best.back()) best = times;
    }
    std::printf("pictures");
    for (const double t : best) std::printf(" %.1f", t);
    std::printf("\n");
}
