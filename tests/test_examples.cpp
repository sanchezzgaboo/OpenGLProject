// The files: every example must open without errors, and saving a list and opening it again must give the same one
#include "graph.h"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <set>
#include <sstream>

static int passed = 0, failed = 0;
static void check(bool ok, const std::string& what) {
    ok ? passed++ : failed++;
    if (!ok) std::cout << "FAILED " << what << std::endl;
}

static std::string text(const Graph& g, Graph::Written what = Graph::Everything) { std::ostringstream out; g.write(out, what); return out.str(); }

int main(int argc, char** argv) {
    namespace fs = std::filesystem;
    const fs::path folder = argc > 1 ? argv[1] : "examples";
    std::set<std::string> topics;
    int files = 0;
    std::error_code error;
    for (const auto& entry : fs::recursive_directory_iterator(folder, error)) {
        if (entry.path().extension() != ".graph") continue;
        const std::string name = entry.path().parent_path().filename().u8string() + "/" + entry.path().stem().u8string();
        files++;
        topics.insert(entry.path().parent_path().filename().u8string());
        Graph g;
        check(g.load(entry.path().u8string()), name + " opens");
        check(!g.notes.empty(), name + " has notes");
        check(!g.expressions.empty(), name + " has lines");
        g.analyze();
        g.wait();
        g.analyze();
        for (const Expression& e : g.expressions) {
            check(e.error.empty(), name + ": " + e.text + ": " + e.error);
            check(e.kind != Kind::Empty, name + ": " + e.text + " does nothing");
        }
        if (g.simulate) check(g.request != nullptr, name + " has equations");
        // The same after writing it and reading it
        const std::string before = text(g);
        Graph again;
        std::istringstream in(before);
        check(again.read(in), name + " opens again");
        check(text(again) == before, name + " is the same");
        std::ifstream original(entry.path(), std::ios::binary);
        const std::string bytes((std::istreambuf_iterator<char>(original)), {});
        check(bytes.find('\r') == std::string::npos || bytes.find("\r\n") != std::string::npos, name + " has normal ends of line");
    }
    check(files > 100, "there are more than 100 examples, in " + folder.u8string());
    for (const char* topic : {"Laplace", "Fourier", "Vector calculus", "Optics", "Waves", "Mechanics", "Heat", "Circuits", "Magnetism", "Antennas"}) check(topics.count(topic) == 1, std::string("topic ") + topic);

    // What a file keeps
    Graph g;
    g.add("a = 2"); g.add("y = a x");
    g.analyze();
    g.expressions[0].playing = true;
    g.notes = "First line\nSecond line";
    g.view = "1,2,3,4";
    std::istringstream in(text(g));
    Graph h;
    check(h.read(in) && h.notes == g.notes && h.view == g.view && h.expressions[0].playing && h.expressions[1].text == g.expressions[1].text, "notes, view and movement");
    check(text(g, Graph::Still).find("a = 2") == std::string::npos, "the value of a slider that moves is not a change");
    g.expressions[0].playing = false;
    check(text(g, Graph::Still).find("2") != std::string::npos && text(g, Graph::Lines).find("= 2") == std::string::npos, "Lines does not have the values of the sliders");
    for (const char* bad : {"", "Another thing", "OpenGLGrapher 9\n2D\n", "OpenGLGrapher 3\n", "OpenGLGrapher 3\n# only notes"}) {
        std::istringstream wrong(bad);
        Graph k;
        k.add("y = x");
        check(!k.read(wrong) && k.expressions.size() == 1, std::string("not a file: ") + bad);
    }
    std::istringstream windows("OpenGLGrapher 3\r\n# Notes\r\n2D view=0,0,1,1\r\ncolor=1 : y = x\r\n");
    check(h.read(windows) && h.notes == "Notes" && h.view == "0,0,1,1" && h.expressions[0].text == "y = x", "ends of line of Windows");

    std::cout << passed << "/" << passed + failed << " passed, " << files << " examples in " << topics.size() << " topics" << std::endl;
    return failed != 0;
}
