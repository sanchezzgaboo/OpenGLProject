#define GLAD_GL_IMPLEMENTATION
#include <glad/gl.h>
#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>

#include "ui.h"

#include "imgui.h"
#include "backends/imgui_impl_glfw.h"
#include "backends/imgui_impl_opengl3.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>

#ifdef _WIN32
#undef APIENTRY   // GLFW and Windows define it with the same value
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <dwmapi.h>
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

// File where the list or the settings are kept between sessions
static std::string dataPath(const char* name) {
    std::filesystem::path folder;
#ifdef _WIN32
    if (const wchar_t* appData = _wgetenv(L"APPDATA")) folder = appData;
#else
    if (const char* config = std::getenv("XDG_CONFIG_HOME")) folder = config;
    else if (const char* home = std::getenv("HOME")) folder = std::filesystem::path(home) / ".config";
#endif
    if (folder.empty()) return "";
    folder /= "OpenGL Grapher";
    std::error_code error;
    std::filesystem::create_directories(folder, error);
    return error ? "" : (folder / name).u8string();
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
    Renderer renderer;
    double lastTime = 0;
    bool capturing = false;

    void draw() {
        int width, height, windowWidth, windowHeight;
        glfwGetFramebufferSize(window, &width, &height);
        glfwGetWindowSize(window, &windowWidth, &windowHeight);
        if (width == 0 || height == 0 || windowWidth == 0) return;   // minimized

        const double now = glfwGetTime(), seconds = now - lastTime;
        lastTime = now;
        float dpi = 1, dpiY = 1;
        if (!capturing) glfwGetWindowContentScale(window, &dpi, &dpiY);
        ui.prepare(dpi);
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();
        ui.frame(seconds);
        ImGui::Render();

        // Window units to pixels: they are different on some screens
        const float ratio = (float)width / (float)windowWidth;
        Viewport v = ui.graphArea();
        v = {(int)(v.x * ratio), (int)(v.y * ratio), 0, 0};
        v.width = width - v.x;
        v.height = height - v.y;
        renderer.typing = ui.typing();
        if (ui.graph.is3D) {
            ui.shaderError = renderer.draw(ui.graph, ui.view3D, v, height, dpi, ui.settings);
        } else {
            View2D view = ui.view2D;
            view.unitsPerPixel /= ratio;
            ui.shaderError = renderer.draw(ui.graph, view, v, height, dpi, ui.settings);
        }
        glViewport(0, 0, width, height);
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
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

int main(int argc, char** argv) {
    // For the images of the documentation:
    // grapher --capture image.ppm [--size 1280x800] [--3d] [--set name value] [--settings page] [--no-panel] [--zoom units per pixel] "y = x^2" ...
    std::string capturePath;
    std::vector<std::string> texts;
    int width = 1280, height = 800;
    double unitsPerPixel = 0;
    App app;
    for (int i = 1; i < argc; i++) {
        if (!std::strcmp(argv[i], "--capture") && i + 1 < argc) capturePath = argv[++i];
        else if (!std::strcmp(argv[i], "--size") && i + 1 < argc) std::sscanf(argv[++i], "%dx%d", &width, &height);
        else if (!std::strcmp(argv[i], "--zoom") && i + 1 < argc) unitsPerPixel = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--3d")) app.ui.graph.is3D = true;
        else if (!std::strcmp(argv[i], "--set") && i + 2 < argc) { app.ui.settings.set(argv[i + 1], argv[i + 2]); i += 2; }
        else if (!std::strcmp(argv[i], "--settings") && i + 1 < argc) { app.ui.settingsOpen = true; app.ui.settingsPage = std::atoi(argv[++i]); }
        else if (!std::strcmp(argv[i], "--no-panel")) app.ui.panelOpen = false;
        else texts.push_back(argv[i]);
    }

    app.capturing = !capturePath.empty();
    const std::string settingsPath = app.capturing ? "" : dataPath("settings.txt");
    if (!settingsPath.empty()) app.ui.settings.load(settingsPath);

    glfwSetErrorCallback([](int code, const char* message) { std::cerr << "GLFW " << code << ": " << message << std::endl; });
    if (!glfwInit()) { showError("The window system could not start."); return 1; }
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
    glfwWindowHint(GLFW_SAMPLES, 4);
    glfwWindowHint(GLFW_SCALE_TO_MONITOR, capturePath.empty() ? GLFW_TRUE : GLFW_FALSE);
    glfwWindowHint(GLFW_VISIBLE, GLFW_FALSE);
    glfwWindowHintString(GLFW_WAYLAND_APP_ID, "opengl-grapher");
    app.window = glfwCreateWindow(width, height, TITLE, nullptr, nullptr);
    if (!app.window) {
        showError("This computer could not open an OpenGL 3.3 window.\n\n"
                  "Update the driver of the graphics card from the web page of its maker (Intel, AMD or NVIDIA) and try again.");
        glfwTerminate();
        return 1;
    }
    if (capturePath.empty()) {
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
    ImGui::GetIO().IniFilename = nullptr;
    app.ui.loadFonts();
    ImGui_ImplGlfw_InitForOpenGL(app.window, true);
    ImGui_ImplOpenGL3_Init("#version 330");

    // Draw also while the user drags the border of the window
    glfwSetWindowUserPointer(app.window, &app);
    glfwSetWindowRefreshCallback(app.window, [](GLFWwindow* w) {
        ((App*)glfwGetWindowUserPointer(w))->draw();
        glfwSwapBuffers(w);
    });

    int result = 0;
    const std::string session = capturePath.empty() ? dataPath("session.txt") : "";
    if (!texts.empty()) for (const std::string& t : texts) app.ui.graph.add(t);
    else if (session.empty() || !app.ui.settings.restore || !app.ui.graph.load(session)) app.ui.loadExample(app.ui.graph.is3D, 0);

    if (!capturePath.empty()) {
        if (unitsPerPixel > 0) { app.draw(); app.ui.view2D.unitsPerPixel = unitsPerPixel; app.ui.view3D.range = unitsPerPixel; }
        const double start = glfwGetTime();
        do app.draw(); while (app.renderer.pending());
        glFinish();
        const double first = glfwGetTime();
        for (int i = 0; i < 20; i++) { app.draw(); glFinish(); }
        std::cout << "First frame: " << (first - start) * 1000 << " ms, next frames: "
                  << (glfwGetTime() - first) * 50 << " ms" << std::endl;
        result = app.capture(capturePath) && app.ui.shaderError.empty() ? 0 : 1;
        for (const Expression& e : app.ui.graph.expressions)
            if (!e.error.empty()) std::cout << e.text << ": " << e.error << std::endl;
    } else {
        int pending = 5;   // Dear ImGui needs some frames after each event
        double savedAt = 0;
        bool unsaved = false;
        while (!glfwWindowShouldClose(app.window)) {
            // Without events nothing changes, so the program waits instead of using the processor
            if (app.ui.animating() || app.renderer.pending() || pending > 0) glfwPollEvents();
            else {
                const double before = glfwGetTime();
                glfwWaitEventsTimeout(0.25);
                if (glfwGetTime() - before < 0.24) pending = 5;
            }
            pending--;
            app.draw();
            glfwSwapBuffers(app.window);
            if (app.ui.takeSettingsRequest()) {
                app.ui.settings.save(settingsPath);
                glfwSwapInterval(app.ui.settings.vsync);
                setTitleBar(app.window, baseTheme(app.ui.settings.theme).dark);
                pending = 5;
            }
            unsaved |= app.ui.takeSaveRequest();
            if (unsaved && !session.empty() && glfwGetTime() - savedAt > 1) {
                app.ui.graph.save(session);
                savedAt = glfwGetTime();
                unsaved = false;
            }
        }
        if (unsaved && !session.empty()) app.ui.graph.save(session);
    }

    app.renderer.destroy();
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
    glfwDestroyWindow(app.window);
    glfwTerminate();
    return result;
}
