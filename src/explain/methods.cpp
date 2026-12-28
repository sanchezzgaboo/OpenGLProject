// Reads the texts of res/methods. Each line starts with the name of its part, and the ones with $ are formulas of the last step
#include "explain/methods.h"

#include <algorithm>
#include <sstream>

extern const char* const EMBEDDED_METHODS[];   // lines, with null at the end. Written by cmake/EmbedMethods.cmake

std::vector<Method> readMethods(const std::string& text) {
    std::vector<Method> all;
    std::string group, line;
    std::istringstream in(text);
    while (std::getline(in, line)) {
        while (!line.empty() && (line.back() == '\r' || line.back() == ' ')) line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '#') { group = line.substr(line.find_first_not_of("# ")); continue; }
        if (line[0] == '=') {
            const size_t bar = line.find('|');
            Method m;
            m.group = group;
            m.key = line.substr(2, line.find(' ', 2) - 2);
            m.name = bar == std::string::npos ? m.key : line.substr(line.find_first_not_of(' ', bar + 1));
            all.push_back(m);
            continue;
        }
        if (all.empty()) continue;
        Method& m = all.back();
        if (line[0] == '$') { if (!m.steps.empty()) m.steps.back().formulas.push_back(line.substr(2)); continue; }
        const size_t colon = line.find(':');
        if (colon == std::string::npos) continue;
        const std::string part = line.substr(0, colon), rest = colon + 2 <= line.size() ? line.substr(colon + 2) : "";
        if (part == "use") m.use = rest;
        else if (part == "code") m.code = rest;
        else if (part == "idea") m.idea = rest;
        else if (part == "limit") m.limit = rest;
        else if (part == "history") m.history = rest;
        else if (part == "step") m.steps.push_back({rest, {}});
        else if (part == "source") {
            const size_t bar = rest.rfind(" | ");
            m.sources.push_back({rest.substr(0, bar), bar == std::string::npos ? "" : rest.substr(bar + 3)});
        }
    }
    return all;
}

const std::vector<Method>& methods() {
    static const std::vector<Method> all = [] {
        std::string text;
        for (const char* const* line = EMBEDDED_METHODS; *line; line++) text += std::string(*line) + "\n";
        return readMethods(text);
    }();
    return all;
}

const Method* methodNamed(const std::string& key) {
    const auto it = std::find_if(methods().begin(), methods().end(), [&](const Method& m) { return m.key == key; });
    return it == methods().end() ? nullptr : &*it;
}
