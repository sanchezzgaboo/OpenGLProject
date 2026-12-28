// Folders, recent files, and the windows of Windows to open and save. See files.h
#include "ui/files.h"
#include "examples_embedded.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <commdlg.h>
#include <shellapi.h>
#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>
#define GLFW_EXPOSE_NATIVE_WIN32
#include <GLFW/glfw3native.h>
#endif

namespace fs = std::filesystem;

namespace files {

std::string dataPath(const char* name) {
    fs::path folder;
#ifdef _WIN32
    if (const wchar_t* appData = _wgetenv(L"APPDATA")) folder = appData;
#else
    if (const char* config = std::getenv("XDG_CONFIG_HOME")) folder = config;
    else if (const char* home = std::getenv("HOME")) folder = fs::path(home) / ".config";
#endif
    if (folder.empty()) return "";
    folder /= "OpenGL Grapher";
    std::error_code error;
    fs::create_directories(folder, error);
    return error ? "" : (folder / name).u8string();
}

std::string nameOf(const std::string& path) { return fs::u8path(path).stem().u8string(); }

bool exists(const std::string& path) {
    std::error_code error;
    return !path.empty() && fs::is_regular_file(fs::u8path(path), error);
}

std::string examplesFolder() {
    static const std::string found = [] {
        fs::path place;
#ifdef _WIN32
        wchar_t name[2048];
        const DWORD size = GetModuleFileNameW(nullptr, name, 2048);
        if (size > 0 && size < 2048) place = fs::path(std::wstring(name, size)).parent_path();
#else
        std::error_code ignored;
        place = fs::read_symlink("/proc/self/exe", ignored).parent_path();
#endif
        for (int i = 0; i < 4 && !place.empty(); i++, place = place.parent_path()) {
            std::error_code error;
            // Another program could have a folder with this name
            if (fs::is_regular_file(place / "examples" / "Functions" / "Parabola with sliders.graph", error)) return (place / "examples").u8string();
        }
        return std::string();
    }();
    return found;
}

static std::string notesOf(std::istream& file) {
    std::string line, notes;
    std::getline(file, line);
    while (std::getline(file, line) && !line.empty() && line[0] == '#') {
        if (line.back() == '\r') line.pop_back();
        notes += (notes.empty() ? "" : "\n") + line.substr(std::min<size_t>(line.size(), line.size() > 1 && line[1] == ' ' ? 2 : 1));
    }
    return notes;
}

std::vector<Topic> readExamples(const std::string& folder) {
    std::vector<Topic> topics;
    if (folder.empty()) {
        for (const auto& e : EMBEDDED_EXAMPLES) {
            if (topics.empty() || topics.back().name != e.topic) topics.push_back({e.topic, {}});
            std::istringstream text(e.text);
            topics.back().examples.push_back({e.name, notesOf(text), "", e.text});
        }
    } else {
        std::error_code error;
        for (fs::directory_iterator topic(fs::u8path(folder), error), end; !error && topic != end; topic.increment(error)) {
            std::error_code inside;
            if (!topic->is_directory(inside)) continue;
            Topic t{topic->path().filename().u8string(), {}};
            for (fs::directory_iterator file(topic->path(), inside); !inside && file != end; file.increment(inside)) {
                if (file->path().extension() != EXTENSION) continue;
                std::ifstream text(file->path());
                t.examples.push_back({file->path().stem().u8string(), notesOf(text), file->path().u8string(), ""});
            }
            if (!t.examples.empty()) topics.push_back(std::move(t));
        }
    }
    const auto before = [](const auto& a, const auto& b) { return a.name < b.name; };
    std::sort(topics.begin(), topics.end(), before);
    for (Topic& t : topics) std::sort(t.examples.begin(), t.examples.end(), before);
    return topics;
}

#ifdef _WIN32
static std::string ask(void* window, bool save, const std::string& name, const std::string& extension = EXTENSION, const std::string& kind = "Graphs") {
    wchar_t path[4096] = L"";
    const std::wstring first = fs::u8path(name).wstring();
    if (first.size() < 4000) std::copy(first.begin(), first.end(), path);
    OPENFILENAMEW o = {};
    o.lStructSize = sizeof o;
    o.hwndOwner = window ? glfwGetWin32Window((GLFWwindow*)window) : nullptr;
    std::string filter = kind + " (*" + extension + ")";
    filter += '\0'; filter += "*" + extension; filter += '\0'; filter += "All the files"; filter += '\0'; filter += "*.*"; filter += '\0';
    const std::wstring filters(filter.begin(), filter.end()), ending(extension.begin() + 1, extension.end());      // both only have ASCII
    o.lpstrFilter = filters.c_str();
    o.lpstrFile = path;
    o.nMaxFile = 4096;
    o.lpstrDefExt = ending.c_str();
    o.lpstrTitle = save ? L"Save as" : L"Open";
    o.Flags = OFN_NOCHANGEDIR | OFN_HIDEREADONLY | OFN_PATHMUSTEXIST | (save ? OFN_OVERWRITEPROMPT : OFN_FILEMUSTEXIST);
    return (save ? GetSaveFileNameW(&o) : GetOpenFileNameW(&o)) ? fs::path(path).u8string() : "";
}
void showFolder(const std::string& path) { ShellExecuteW(nullptr, L"open", fs::u8path(path).wstring().c_str(), nullptr, nullptr, SW_SHOWNORMAL); }
#else
static std::string quoted(const std::string& s) {
    std::string out = "'";
    for (const char c : s) out += c == '\'' ? std::string("'\\''") : std::string(1, c);
    return out + "'";
}
// The window of GNOME, or the one of KDE
static std::string ask(void*, bool save, const std::string& name, const std::string& extension = EXTENSION, const std::string& kind = "Graphs") {
    const std::string first = quoted(name.empty() ? "." : name);
    for (const std::string& command : {std::string("zenity --file-selection --file-filter='" + kind + " | *" + extension + "' ") + (save ? "--save --confirm-overwrite --filename=" + first : "") + " 2>/dev/null",
                                       std::string("kdialog ") + (save ? "--getsavefilename " : "--getopenfilename ") + first + " '*" + extension + "' 2>/dev/null"}) {
        FILE* pipe = popen(command.c_str(), "r");
        if (!pipe) continue;
        std::string path;
        for (int c; (c = std::fgetc(pipe)) != EOF;) if (c != '\n') path += (char)c;
        const int status = pclose(pipe);
        if (status >> 8 == 127) continue;                        // it is not installed
        if (save && !path.empty() && fs::u8path(path).extension().empty()) path += extension;
        return path;
    }
    return "";
}
void showFolder(const std::string& path) { if (std::system(("xdg-open " + quoted(path) + " >/dev/null 2>&1 &").c_str())) {} }
#endif

std::string askOpen(void* window) { return ask(window, false, ""); }
std::string askSave(void* window, const std::string& name, const std::string& extension, const std::string& kind) { return ask(window, true, name, extension, kind); }

} // namespace files
