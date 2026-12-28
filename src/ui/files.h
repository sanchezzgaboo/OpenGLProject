#ifndef FILES_H
#define FILES_H

#include <string>
#include <vector>

// The files of the user, the examples, and the windows of the system that choose a file. All the paths are UTF-8.
namespace files {

const char* const EXTENSION = ".graph";

// File where the session or the settings are kept, or "" when there is no place for it
std::string dataPath(const char* name);
std::string nameOf(const std::string& path);         // without its folder and the extension
bool exists(const std::string& path);

struct Example {
    std::string name, notes;                         // notes: what it shows, from its lines with #
    std::string path, text;                          // text: only of the ones inside of the program
};
struct Topic { std::string name; std::vector<Example> examples; };

// The folder "examples" next to the program, or in a folder above it. "" when there is none
std::string examplesFolder();
// A topic for each folder inside of it. Without the folder, the ones that were compiled with the program
std::vector<Topic> readExamples(const std::string& folder);

// They wait until the user chooses. "" when it is closed. window: a GLFWwindow, or null
std::string askOpen(void* window);
std::string askSave(void* window, const std::string& name, const std::string& extension = EXTENSION, const std::string& kind = "Graphs");
void showFolder(const std::string& path);

} // namespace files

#endif // FILES_H
