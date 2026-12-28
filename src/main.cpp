// Opens the window and repeats: read the mouse and the keyboard, draw the graph, and draw the interface. Also the options of the command line
#define GLAD_GL_IMPLEMENTATION
#include <sstream>
#include <glad/gl.h>
#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>

#include "ui/ui.h"

#include "imgui.h"
#include "imgui_internal.h"
#include "backends/imgui_impl_glfw.h"
#include "backends/imgui_impl_opengl3.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <thread>
#include <vector>

#ifdef _WIN32
#undef APIENTRY   // GLFW and Windows define it with the same value
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <dwmapi.h>
#include <shellapi.h>
#define GLFW_EXPOSE_NATIVE_WIN32
#include <GLFW/glfw3native.h>
#endif

static const char* const TITLE = "OpenGL Grapher";

static void showError(const std::string& message) {
    std::cerr << message << std::endl;
#ifdef _WIN32
    MessageBoxA(nullptr, message.c_str(), TITLE, MB_OK | MB_ICONERROR);
#endif
}

// The title bar of Windows follows the theme
static void setTitleBar(GLFWwindow* window, bool dark) {
#ifdef _WIN32
    const BOOL value = dark;
    DwmSetWindowAttribute(glfwGetWin32Window(window), 20 /* DWMWA_USE_IMMERSIVE_DARK_MODE */, &value, sizeof value);
#else
    (void)window; (void)dark;
#endif
}

struct App {
    GLFWwindow* window = nullptr;
    UI ui;
    Renderer renderer, paper;                    // paper: for the figures, so the image of the window stays
    bool paperReady = false;
    double lastTime = 0;
    bool capturing = false, saying = false;      // saying: all that the windows say is also written as text
    static constexpr int QUERIES = 4;
    unsigned int queries_[2 * QUERIES] = {};
    int frames_ = 0;
    double graphics_ = 0;

    void draw() {
        int width, height, windowWidth, windowHeight;
        glfwGetFramebufferSize(window, &width, &height);
        glfwGetWindowSize(window, &windowWidth, &windowHeight);
        if (width == 0 || height == 0 || windowWidth == 0) return;   // minimized

        const double now = glfwGetTime(), seconds = now - lastTime;
        lastTime = now;
        float dpi = 1, dpiY = 1;
        if (!capturing) glfwGetWindowContentScale(window, &dpi, &dpiY);
        // The time of the graphics card arrives some images later, so nothing waits for it
        const bool measure = ui.settings.performance;
        const int slot = frames_ % QUERIES;
        if (measure) {
            if (!queries_[0]) glGenQueries(2 * QUERIES, queries_);
            if (frames_ >= QUERIES) {
                GLuint64 a = 0, b = 0;
                glGetQueryObjectui64v(queries_[2 * slot], GL_QUERY_RESULT, &a);
                glGetQueryObjectui64v(queries_[2 * slot + 1], GL_QUERY_RESULT, &b);
                graphics_ = (double)(b - a) / 1e6;
            }
            glQueryCounter(queries_[2 * slot], GL_TIMESTAMP);
        } else frames_ = 0;
        ui.prepare(dpi);
        ui.jobs = renderer.jobs();
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        // Two things under the mouse with the same name, in the last image
        if (capturing && ImGui::GetCurrentContext()->HoveredIdPreviousFrameItemCount > 1) std::cout << "Repeated name at " << ImGui::GetIO().MousePos.x << " " << ImGui::GetIO().MousePos.y << std::endl;
        ImGui::NewFrame();
        if (saying) ImGui::LogToTTY(0);
        ui.frame(seconds);
        if (saying) ImGui::LogFinish();
        connect(renderer);
        ImGui::Render();

        // Window units to pixels: they are different on some screens
        const float ratio = (float)width / (float)windowWidth;
        Viewport v = ui.graphArea();
        v = {(int)(v.x * ratio), (int)(v.y * ratio), std::max((int)std::ceil(v.width * ratio), 1), std::max((int)std::ceil(v.height * ratio), 1)};
        v.width = std::max(std::min(v.width, width - v.x), 1);
        v.height = std::max(std::min(v.height, height - v.y), 1);
        renderer.typing = ui.typing();
        if (ui.graph.is3D) {
            ui.shaderError = renderer.draw(ui.graph, ui.view3D, v, height, dpi, ui.settings);
        } else {
            View2D view = ui.view2D;
            view.unitsPerPixel /= ratio;
            ui.shaderError = renderer.draw(ui.graph, view, v, height, dpi, ui.settings);
        }
        if (const UI::Picture* p = ui.pictureWanted()) {
            std::string error;
            if (!paperReady) paperReady = paper.create(error);
            connect(paper);
            const auto image = !paperReady ? nullptr : ui.graph.is3D ? paper.picture(ui.graph, p->space, p->width, p->height, p->scale, p->settings) : paper.picture(ui.graph, p->flat, p->width, p->height, p->scale, p->settings);
            if (image) ui.takePicture(p->key, image);
            glBindFramebuffer(GL_FRAMEBUFFER, 0);
        }
        glViewport(0, 0, width, height);
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        if (measure) { glQueryCounter(queries_[2 * slot + 1], GL_TIMESTAMP); frames_++; }
        ui.frameDone((glfwGetTime() - now) * 1000, graphics_, renderer.pending() || working());
    }

    // What the simulations have
    void connect(Renderer& r) const {
        r.field = ui.fieldPicture();
        r.fieldScale = ui.fieldScale();
        r.sheet = ui.sheet();
        r.block = ui.block();
        r.model = ui.model();
        r.painting = ui.painting();
        r.gas = ui.gas();
        r.paintingTurn = ui.paintingTurn();
    }

    // Long calculations continue in other threads
    bool working() const { return ui.graph.loading() || ui.searching() || !renderer.jobs().empty() || ui.figureBusy(); }
    void drawAll() {
        // The end of a calculation can start another one in the next frame
        const double start = glfwGetTime();
        for (int idle = 0; idle < 3; idle++) {
            if (ui.animating() && glfwGetTime() - start > 1.5) break;      // a slider that plays has no end
            draw();
            if (renderer.pending() || working()) idle = -1;
            if (working()) std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    }

    bool capture(const std::string& path) {
        for (int i = 0; i < 4; i++) draw();
        int width, height;
        glfwGetFramebufferSize(window, &width, &height);
        std::vector<unsigned char> pixels((size_t)width * height * 3);
        glPixelStorei(GL_PACK_ALIGNMENT, 1);
        glReadPixels(0, 0, width, height, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());
        std::ofstream file(std::filesystem::u8path(path), std::ios::binary);
        file << "P6\n" << width << ' ' << height << "\n255\n";
        for (int y = height - 1; y >= 0; y--) file.write((const char*)&pixels[(size_t)y * width * 3], width * 3);
        return file.good();
    }
};

static void finish(App& app) {
    Background::finish();
    app.renderer.destroy();
    if (app.paperReady) app.paper.destroy();
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
    glfwDestroyWindow(app.window);
    glfwTerminate();
}

// Times on this computer, in milliseconds: grapher --bench [--3d] "z = x y" ...
static void benchmark(App& app) {
    using Clock = std::chrono::steady_clock;
    auto since = [](Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); };
    auto median = [](std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; };
    Graph& graph = app.ui.graph;
    glfwSwapInterval(0);
    int width, height;
    glfwGetFramebufferSize(app.window, &width, &height);
    const Viewport v{0, 0, width, height};
    unsigned int query;
    glGenQueries(1, &query);
    // The image ends in a simple buffer, which is what the screen receives
    unsigned int shown[2];
    glGenFramebuffers(1, &shown[0]); glGenRenderbuffers(1, &shown[1]);
    glBindRenderbuffer(GL_RENDERBUFFER, shown[1]);
    glRenderbufferStorage(GL_RENDERBUFFER, GL_RGBA8, width, height);
    glBindFramebuffer(GL_FRAMEBUFFER, shown[0]);
    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_RENDERBUFFER, shown[1]);
    glBindFramebuffer(GL_FRAMEBUFFER, 0);
    std::vector<double> gpu, whole;
    auto frame = [&] {
        app.renderer.receive();
        const auto start = Clock::now();
        glBeginQuery(GL_TIME_ELAPSED, query);
        app.ui.shaderError = graph.is3D ? app.renderer.draw(graph, app.ui.view3D, v, height, 1, app.ui.settings)
                                        : app.renderer.draw(graph, app.ui.view2D, v, height, 1, app.ui.settings);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, shown[0]);
        glBlitFramebuffer(0, 0, width, height, 0, 0, width, height, GL_COLOR_BUFFER_BIT, GL_NEAREST);
        glBindFramebuffer(GL_FRAMEBUFFER, 0);
        glEndQuery(GL_TIME_ELAPSED);
        GLuint64 ns = 0;
        glGetQueryObjectui64v(query, GL_QUERY_RESULT, &ns);
        glFinish();
        gpu.push_back(ns / 1e6); whole.push_back(since(start));
    };
    auto start = Clock::now();
    graph.lookAt(graph.is3D ? app.ui.view3D.range : app.ui.view2D.unitsPerPixel.x * width / 2);
    graph.analyze();
    graph.wait();
    const double analysis = since(start);
    start = Clock::now();
    do frame(); while (app.renderer.pending() || app.working());
    const double first = since(start);

    std::printf("analysis %.2f, first frame %.1f", analysis, first);
    auto test = [&](const char* name, auto&& change) {
        for (int i = 0; i < 10; i++) { change(i); frame(); }        // the graphics card raises its speed
        gpu.clear(); whole.clear();
        const auto limit = Clock::now();
        for (int i = 0; i < 100 && since(limit) < 1500; i++) { change(i); frame(); }
        std::printf(", %s %.2f (gpu %.2f)", name, median(whole), median(gpu));
    };
    test("still", [](int) {});
    test("moving", [&](int i) {
        app.ui.view2D.center.x += (i % 50 < 25 ? 3 : -3) * app.ui.view2D.unitsPerPixel.x;
        app.ui.view3D.yaw += 1;
    });
    for (Expression& e : graph.expressions) {
        if (e.kind != Kind::Slider) continue;
        std::vector<double> work;
        const double value = e.value.re, step = (value < 0.5 * (e.sliderMin + e.sliderMax) ? 1 : -1) * std::fabs(e.sliderMax - e.sliderMin) / 200;     // smaller ones are rounded
        const auto limit = Clock::now();
        test("slider", [&](int i) {
            const auto t = Clock::now();
            graph.setSlider(e, e.integer ? value + i % 10 : value + step * (i % 50));
            graph.analyze();
            work.push_back(since(t));
        });
        std::printf(" (analysis %.2f)", median(work));
        // With a long calculation the last picture stays on the screen. This is the time until the new one is complete
        std::vector<double> ready;
        for (int i = 0; i < 15; i++) {
            const auto t = Clock::now();
            graph.setSlider(e, e.integer ? value + i % 10 + 1 : value + step * (i + 51));
            graph.analyze();
            do frame(); while (app.renderer.pending() || app.working());
            ready.push_back(since(t));
            if (since(limit) > 6000) break;
        }
        std::printf(", complete after a slider %.1f", median(ready));
        break;
    }
    std::printf(", memory %.0f MB\n", Monitor::processMemory());
    for (const Expression& e : graph.expressions) if (!e.error.empty()) std::printf("  %s: %s\n", e.text.c_str(), e.error.c_str());
    if (!app.ui.shaderError.empty()) std::printf("  %s\n", app.ui.shaderError.c_str());
    glDeleteQueries(1, &query);
    glDeleteFramebuffers(1, &shown[0]); glDeleteRenderbuffers(1, &shown[1]);
}

// Moves the mouse and the keyboard by itself, to test the interface: "move 20 90, down, move 20 300, up, wait 0.5, text y=x"
static void play(App& window, const std::string& input) {
    ImGuiIO& io = ImGui::GetIO();
    // Each frame is measured, because a long one is seen as a jump
    struct { App& app; UI& ui; std::vector<double> times; void draw() { const double start = glfwGetTime(); app.draw(); glFinish(); times.push_back((glfwGetTime() - start) * 1000); } void drawAll() { app.drawAll(); } } app{window, window.ui, {}};
    std::istringstream steps(input);
    for (std::string step; std::getline(steps, step, ',');) {
        std::istringstream in(step);
        std::string name;
        float a = 0, b = 0;
        in >> name;
        if (name == "move") {                  // little by little, as with the hand
            in >> a >> b;
            const ImVec2 from = io.MousePos.x < 0 ? ImVec2(a, b) : io.MousePos;
            for (int i = 1; i <= 8; i++) { io.AddMousePosEvent(from.x + (a - from.x) * i / 8, from.y + (b - from.y) * i / 8); app.draw(); }
        } else if (name == "down" || name == "up") io.AddMouseButtonEvent(0, name == "down");
        else if (name == "right") { io.AddMouseButtonEvent(1, true); app.draw(); io.AddMouseButtonEvent(1, false); }
        else if (name == "click") { io.AddMouseButtonEvent(0, true); app.draw(); io.AddMouseButtonEvent(0, false); }
        else if (name == "wheel") { in >> a; io.AddMouseWheelEvent(0, a); }
        else if (name == "enter") { io.AddKeyEvent(ImGuiKey_Enter, true); app.draw(); io.AddKeyEvent(ImGuiKey_Enter, false); }
        else if (name == "tab") { io.AddKeyEvent(ImGuiKey_Tab, true); app.draw(); io.AddKeyEvent(ImGuiKey_Tab, false); }
        else if (name == "undo" || name == "redo") {
            const ImGuiKey key = name == "undo" ? ImGuiKey_Z : ImGuiKey_Y;
            io.AddKeyEvent(ImGuiMod_Ctrl, true); io.AddKeyEvent(key, true); app.draw(); io.AddKeyEvent(key, false); io.AddKeyEvent(ImGuiMod_Ctrl, false);
        } else if (name == "key") {            // Ctrl + letter, or shift and a letter with both
            std::string letter; in >> letter;
            const bool shift = letter == "shift"; if (shift) in >> letter;
            const ImGuiKey key = letter == "F1" ? ImGuiKey_F1 : letter == "Escape" ? ImGuiKey_Escape : (ImGuiKey)(ImGuiKey_A + letter[0] - 'A');
            const bool control = letter.size() == 1;
            if (control) io.AddKeyEvent(ImGuiMod_Ctrl, true);
            if (shift) io.AddKeyEvent(ImGuiMod_Shift, true);
            io.AddKeyEvent(key, true); app.draw(); io.AddKeyEvent(key, false); io.AddKeyEvent(ImGuiMod_Shift, false); io.AddKeyEvent(ImGuiMod_Ctrl, false);
        } else if (name == "title") std::cout << app.ui.title() << (app.ui.wantsDialog() ? " (dialog)" : "") << (app.ui.quitting() ? " (quits)" : "") << std::endl;
        else if (name == "show") { for (const Expression& e : app.ui.graph.expressions) std::cout << e.text << (e.current.empty() ? "" : " I=" + e.current) << (e.probe ? " probe" : "") << " | "; std::cout << "mode " << app.ui.mode() << std::endl; }
        else if (name == "scale") {           // the colors of the magnetic field, each frame
            in >> a;
            for (const double end = glfwGetTime() + a; glfwGetTime() < end;) { app.draw(); std::cout << "scale " << glfwGetTime() << ' ' << app.ui.fieldScale().low << ' ' << app.ui.fieldScale().high << ' ' << (app.ui.fieldPicture() ? app.ui.fieldPicture()->size : 0) << std::endl; }
        } else if (name == "text") { std::string text; in >> text; io.AddInputCharactersUTF8(text.c_str()); }
        else if (name == "wait") { in >> a; for (const double end = glfwGetTime() + a; glfwGetTime() < end;) app.draw(); }
        for (int i = 0; i < 3; i++) app.draw();
    }
    app.drawAll();
    std::vector<double> times = app.times;
    std::sort(times.begin(), times.end());
    if (!times.empty()) std::cout << "Frames: " << times.size() << ", half of them in " << times[times.size() / 2] << " ms, 99% in " << times[times.size() * 99 / 100] << " ms, the longest " << times.back()
                                  << " ms, " << std::count_if(times.begin(), times.end(), [](double t) { return t > 25; }) << " longer than 25 ms" << std::endl;
    // The messages of Dear ImGui about a wrong use of it, which only happen with some sizes
    if (ImGui::GetCurrentContext()->ErrorCountCurrentFrame) std::cout << "Error of the interface" << std::endl;
    for (const Expression& e : app.ui.graph.expressions) std::cout << "  " << (e.visible ? "" : "(hidden) ") << e.text << "  [" << e.sliderMin << ", " << e.sliderMax << "] dash " << e.style.dash << " custom " << e.style.custom << " " << e.style.colorName << std::endl;
}

// In UTF-8, because the ones of Windows lose letters such as the ones with accents
static std::vector<std::string> argumentsOf(int argc, char** argv) {
    std::vector<std::string> all;
#ifdef _WIN32
    int count = 0;
    if (wchar_t** wide = CommandLineToArgvW(GetCommandLineW(), &count)) {
        for (int i = 0; i < count; i++) all.push_back(std::filesystem::path(wide[i]).u8string());
        LocalFree(wide);
        return all;
    }
#endif
    all.assign(argv, argv + argc);
    return all;
}

int main(int count, char** given) {
    std::vector<std::string> arguments = argumentsOf(count, given);
    std::vector<char*> argv;
    for (std::string& a : arguments) argv.push_back(a.data());
    const int argc = (int)argv.size();
    // For the images of the documentation:
    // grapher --capture image.ppm [--size 1280x800] [--3d] [--magnetic] [--field name value] [--simulate] [--sim name value] [--time seconds] [--antenna] [--ant name value] [--materials] [--mat name value] [--quantum] [--quant name value] [--line] [--tl name value] [--set name value] [--settings page] [--no-panel] [--no-menu] [--notes] [--text] [--example Topic/Name] [--zoom units per pixel] "y = x^2" ... or a file .graph
    std::string capturePath;
    bool bench = false;
    std::string example, file;
    std::vector<std::string> figures;
    std::string input, layoutFile;
    std::vector<std::string> texts;
    std::vector<std::pair<int, std::string>> styles;
    std::vector<std::pair<std::string, std::string>> simulation;   // options of the equations in time
    std::vector<std::pair<std::string, std::string>> field;    // options of the magnetic field
    std::vector<std::pair<std::string, std::string>> antenna, materials, quantum, wave, motor, look;
    int width = 1280, height = 800;
    double unitsPerPixel = 0, unitsPerPixelY = 0;
    glm::dvec2 center(NAN);
    App app;
    bool notes = false, words = false;
    for (int i = 1; i < argc; i++) {
        if (!std::strcmp(argv[i], "--capture") && i + 1 < argc) capturePath = argv[++i];
        else if (!std::strcmp(argv[i], "--size") && i + 1 < argc) std::sscanf(argv[++i], "%dx%d", &width, &height);
        else if (!std::strcmp(argv[i], "--zoom") && i + 1 < argc) { if (std::sscanf(argv[++i], "%lf,%lf", &unitsPerPixel, &unitsPerPixelY) < 2) unitsPerPixelY = unitsPerPixel; }
        else if (!std::strcmp(argv[i], "--center") && i + 1 < argc) std::sscanf(argv[++i], "%lf,%lf", &center.x, &center.y);
        else if (!std::strcmp(argv[i], "--bench")) bench = true;
        else if (!std::strcmp(argv[i], "--example") && i + 1 < argc) example = argv[++i];
        else if (!std::strcmp(argv[i], "--3d")) app.ui.graph.is3D = true;
        else if (!std::strcmp(argv[i], "--magnetic")) app.ui.graph.is3D = app.ui.graph.magnetic = true;
        else if (!std::strcmp(argv[i], "--simulate")) app.ui.graph.simulate = true;
        else if (!std::strcmp(argv[i], "--antenna")) app.ui.graph.is3D = app.ui.graph.antenna = true;
        else if (!std::strcmp(argv[i], "--materials")) app.ui.graph.materials = true;
        else if (!std::strcmp(argv[i], "--line")) app.ui.graph.wave = true;
        else if (!std::strcmp(argv[i], "--motor")) app.ui.graph.motor = true;
        else if (!std::strcmp(argv[i], "--mot") && i + 2 < argc) { motor.push_back({argv[i + 1], argv[i + 2]}); i += 2; }
        else if (!std::strcmp(argv[i], "--tl") && i + 2 < argc) { wave.push_back({argv[i + 1], argv[i + 2]}); i += 2; }
        else if (!std::strcmp(argv[i], "--quantum")) app.ui.graph.quantum = true;
        else if (!std::strcmp(argv[i], "--quant") && i + 2 < argc) { quantum.push_back({argv[i + 1], argv[i + 2]}); i += 2; }
        else if (!std::strcmp(argv[i], "--mat") && i + 2 < argc) { materials.push_back({argv[i + 1], argv[i + 2]}); i += 2; }
        else if (!std::strcmp(argv[i], "--ant") && i + 2 < argc) { antenna.push_back({argv[i + 1], argv[i + 2]}); i += 2; }
        else if (!std::strcmp(argv[i], "--sim") && i + 2 < argc) { simulation.push_back({argv[i + 1], argv[i + 2]}); i += 2; }
        else if (!std::strcmp(argv[i], "--time") && i + 1 < argc) app.ui.stopAt(std::atof(argv[++i]));
        else if (!std::strcmp(argv[i], "--field") && i + 2 < argc) { field.push_back({argv[i + 1], argv[i + 2]}); i += 2; }
        else if (!std::strcmp(argv[i], "--set") && i + 2 < argc) { app.ui.settings.set(argv[i + 1], argv[i + 2]); i += 2; }
        else if (!std::strcmp(argv[i], "--settings") && i + 1 < argc) { app.ui.settingsOpen = true; app.ui.settingsPage = std::atoi(argv[++i]); }
        else if (!std::strcmp(argv[i], "--no-panel")) app.ui.settings.showList = app.ui.settings.showOptions = false;
        else if (!std::strcmp(argv[i], "--notes")) notes = true;      // the window About this graph, that is not in the other captures
        else if (!std::strcmp(argv[i], "--text")) words = true;      // also writes what the windows say
        else if (!std::strcmp(argv[i], "--film")) app.ui.calculateNow = true;      // of the smoke, before the capture
        else if (!std::strcmp(argv[i], "--fig") && i + 2 < argc) { look.push_back({argv[i + 1], argv[i + 2]}); i += 2; }      // an option of the figure, with the name that it has in the file
        else if (!std::strcmp(argv[i], "--figure") && i + 1 < argc) figures.push_back(argv[++i]);      // writes it: file.pdf, .svg, .png, .tex, or .pgf.tex with the code of PGFPlots
        else if (!std::strcmp(argv[i], "--no-menu")) app.ui.menuOpen = false;
        else if (!std::strcmp(argv[i], "--help")) app.ui.helpOpen = true;
        else if (!std::strcmp(argv[i], "--style") && i + 1 < argc) styles.push_back({(int)texts.size() - 1, argv[++i]});    // of the expression before it: name=value
        else if (!std::strcmp(argv[i], "--layout") && i + 1 < argc) layoutFile = argv[++i];      // of the windows, only for the captures
        else if (!std::strcmp(argv[i], "--input") && i + 1 < argc) input = argv[++i];      // see play
        else if (std::filesystem::u8path(argv[i]).extension() == files::EXTENSION) file = argv[i];
        else texts.push_back(argv[i]);
    }

    app.capturing = bench || !capturePath.empty() || !figures.empty();
    if (app.capturing) app.ui.settings.showNotes = notes;
    const std::string settingsPath = app.capturing ? "" : files::dataPath("settings.txt");
    if (!settingsPath.empty()) app.ui.settings.load(settingsPath);

    glfwSetErrorCallback([](int code, const char* message) { std::cerr << "GLFW " << code << ": " << message << std::endl; });
    if (!glfwInit()) { showError("The window system could not start."); return 1; }
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
    glfwWindowHint(GLFW_SAMPLES, 0);           // the renderer smooths the graph by itself
    glfwWindowHint(GLFW_SCALE_TO_MONITOR, !app.capturing ? GLFW_TRUE : GLFW_FALSE);
    glfwWindowHint(GLFW_VISIBLE, GLFW_FALSE);
    glfwWindowHintString(GLFW_WAYLAND_APP_ID, "opengl-grapher");
    app.window = glfwCreateWindow(width, height, TITLE, nullptr, nullptr);
    if (!app.window) {
        showError("This computer could not open an OpenGL 3.3 window.\n\n"
                  "Update the driver of the graphics card from the web page of its maker (Intel, AMD or NVIDIA) and try again.");
        glfwTerminate();
        return 1;
    }
    if (!app.capturing) {
        // The window must fit in the screen, without the taskbar
        int x, y, w, h, ww, wh, left, top, right, bottom;
        glfwGetMonitorWorkarea(glfwGetPrimaryMonitor(), &x, &y, &w, &h);
        glfwGetWindowSize(app.window, &ww, &wh);
        glfwGetWindowFrameSize(app.window, &left, &top, &right, &bottom);
        ww = std::min(ww, w * 9 / 10);
        wh = std::min(wh, h * 9 / 10 - top - bottom);
        glfwSetWindowSize(app.window, ww, wh);
        glfwSetWindowPos(app.window, x + (w - ww) / 2, y + (h - wh + top - bottom) / 2);
        setTitleBar(app.window, baseTheme(app.ui.settings.theme).dark);
        glfwShowWindow(app.window);
    }
    glfwSetWindowSizeLimits(app.window, 480, 320, GLFW_DONT_CARE, GLFW_DONT_CARE);
    glfwMakeContextCurrent(app.window);
    glfwSwapInterval(app.ui.settings.vsync);
    std::string error;
    if (!gladLoadGL(glfwGetProcAddress) || !app.renderer.create(error)) {
        showError("OpenGL could not start. " + error);
        glfwTerminate();
        return 1;
    }
    std::cout << "OpenGL " << glGetString(GL_VERSION) << ", " << glGetString(GL_RENDERER) << std::endl;

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGui::GetIO().ConfigDebugHighlightIdConflicts = false;      // a message for programmers. The captures write it instead
    ImGui::GetIO().ConfigFlags |= ImGuiConfigFlags_DockingEnable;
    ImGui::GetIO().ConfigWindowsMoveFromTitleBarOnly = true;
    static const std::string layout = app.capturing ? layoutFile : files::dataPath("layout.ini");      // where each window is
    ImGui::GetIO().IniFilename = layout.empty() ? nullptr : layout.c_str();
    app.ui.loadFonts();
    ImGui_ImplGlfw_InitForOpenGL(app.window, true);
    ImGui_ImplOpenGL3_Init("#version 330");

    // Draw also while the user drags the border of the window
    glfwSetWindowUserPointer(app.window, &app);
    glfwSetWindowRefreshCallback(app.window, [](GLFWwindow* w) {
        ((App*)glfwGetWindowUserPointer(w))->draw();
        glfwSwapBuffers(w);
    });

    // From other threads, when a part of a long calculation is ready
    Background::wake = [] { glfwPostEmptyEvent(); };
    int result = 0;
    const std::string session = !app.capturing ? files::dataPath("session.txt") : "", list = !app.capturing ? files::dataPath("files.txt") : "";
    if (!texts.empty()) for (const std::string& t : texts) app.ui.graph.add(t);
    else if (!example.empty()) { if (!app.ui.openExample(example)) { std::cerr << "There is no example " << example << std::endl; result = 1; } }
    else {
        if (!app.capturing || file.empty()) app.ui.openSession(session, list);
        if (!file.empty()) app.ui.start(UI::Todo::Open, file);
    }
    for (const auto& [i, text] : styles) if (const size_t equal = text.find('='); i >= 0 && equal != std::string::npos) Graph::setProperty(app.ui.graph.expressions[i], text.substr(0, equal), text.substr(equal + 1));

    for (const auto& [name, value] : field) app.ui.graph.field.set(name, value);
    for (const auto& [name, value] : simulation) app.ui.graph.sim.set(name, value);
    for (const auto& [name, value] : materials) app.ui.graph.mat.set(name, value);
    for (const auto& [name, value] : wave) app.ui.graph.tl.set(name, value);
    for (const auto& [name, value] : motor) app.ui.graph.mot.set(name, value);
    for (const auto& [name, value] : quantum) app.ui.graph.quant.set(name, value);
    for (const auto& [name, value] : antenna) app.ui.graph.ant.set(name, value);
    for (const auto& [name, value] : look) app.ui.graph.figure.set(name, value);

    if (bench) {
        if (std::isfinite(center.x)) app.ui.view2D.center = center;
        if (unitsPerPixel > 0) { app.ui.view2D.unitsPerPixel = {unitsPerPixel, unitsPerPixelY}; app.ui.view3D.range = unitsPerPixel; }
        benchmark(app);
    } else if (app.capturing) {
        app.draw();
        if (std::isfinite(center.x)) app.ui.view2D.center = center;
        if (unitsPerPixel > 0) { app.ui.view2D.unitsPerPixel = {unitsPerPixel, unitsPerPixelY}; app.ui.view3D.range = unitsPerPixel; }
        const double start = glfwGetTime();
        app.drawAll();
        if (!input.empty()) play(app, input);
        for (const std::string& path : figures) {
            const std::string kind = std::filesystem::u8path(path).extension().string();
            const bool code = path.size() > 8 && path.substr(path.size() - 8) == ".pgf.tex";
            app.ui.askFigure(path, kind == ".svg" ? figure::Options::Svg : kind == ".png" ? figure::Options::Png : code ? figure::Options::Code : kind == ".tex" ? figure::Options::Texts : figure::Options::Pdf);
            app.drawAll();
            // Something that moves does not stop the drawing, but the file still needs its picture
            while (app.ui.figureWaits()) { app.draw(); std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
            std::cout << app.ui.figureNote() << std::endl;
            if (app.ui.figureFailed()) result = 1;
        }
        if (capturePath.empty()) { finish(app); return result; }
        glFinish();
        const double first = glfwGetTime();
        for (int i = 0; i < 20; i++) { app.draw(); glFinish(); }
        if (words) { app.saying = true; app.draw(); app.saying = false; std::cout << std::endl; }
        std::cout << "First frame: " << (first - start) * 1000 << " ms, next frames: "
                  << (glfwGetTime() - first) * 50 << " ms" << std::endl;
        if (!app.capture(capturePath) || !app.ui.shaderError.empty()) result = 1;
        for (const Expression& e : app.ui.graph.expressions)
            if (!e.error.empty()) std::cout << e.text << ": " << e.error << std::endl;
    } else {
        int pending = 5;   // Dear ImGui needs some frames after each event
        double savedAt = 0;
        bool unsaved = false, fast = false;         // fast: a test of the speed, without waiting for the screen
        std::string title;
        glfwSetDropCallback(app.window, [](GLFWwindow* w, int count, const char** paths) { if (count > 0) ((App*)glfwGetWindowUserPointer(w))->ui.start(UI::Todo::Open, paths[0]); });
        const auto saveSession = [&] { if (!session.empty()) app.ui.saveSession(session, list); };
        while (!app.ui.quitting()) {
            if (glfwWindowShouldClose(app.window)) {               // first it asks for the changes without saving
                glfwSetWindowShouldClose(app.window, GLFW_FALSE);
                app.ui.start(UI::Todo::Quit);
                pending = 5;
            }
            // Without events nothing changes, so the program waits instead of using the processor
            if (app.ui.animating() || app.renderer.pending() || pending > 0) glfwPollEvents();
            else {
                const double before = glfwGetTime();
                const double limit = app.ui.waiting() ? 1.0 / 30 : 0.25;       // the wheels turn
                glfwWaitEventsTimeout(limit);
                if (glfwGetTime() - before < limit - 0.01) pending = 5;
            }
            pending--;
            if (app.ui.testing() != fast) { fast = !fast; glfwSwapInterval(fast ? 0 : app.ui.settings.vsync); }
            app.draw();
            glfwSwapBuffers(app.window);
            if (app.ui.wantsDialog()) {
                app.ui.runDialog(app.window);
                app.lastTime = glfwGetTime();
                pending = 5;
            }
            if (const std::string now = app.ui.title() + " - " + TITLE; now != title) glfwSetWindowTitle(app.window, (title = now).c_str());
            if (app.ui.takeSettingsRequest()) {
                app.ui.settings.save(settingsPath);
                glfwSwapInterval(app.ui.settings.vsync);
                setTitleBar(app.window, baseTheme(app.ui.settings.theme).dark);
                pending = 5;
            }
            unsaved |= app.ui.takeSaveRequest() | app.ui.takeFilesRequest();
            if (unsaved && !session.empty() && glfwGetTime() - savedAt > 1) {
                saveSession();
                savedAt = glfwGetTime();
                unsaved = false;
            }
        }
        saveSession();
    }

    finish(app);
    return result;
}
