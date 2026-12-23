#ifndef UI_H
#define UI_H

#include "renderer.h"

#include <optional>
#include <string>
#include <vector>

struct ImFont;

// Interface: list of expressions, switch between 2D and 3D, and mouse on the graph.
// All positions are in window units; main converts them to framebuffer pixels.
class UI {
public:
    Graph graph;
    View2D view2D;
    View3D view3D;
    Settings settings;
    bool settingsOpen = false;
    int settingsPage = 0;
    bool panelOpen = true;
    std::string shaderError;              // of the last frame

    void loadFonts();
    void prepare(float dpi);              // before ImGui::NewFrame
    void frame(double seconds);           // between ImGui::NewFrame and ImGui::Render
    Viewport graphArea() const { return area_; }
    bool animating() const;
    bool typing() const;                  // the text changed a moment ago
    bool takeSaveRequest();               // true once after a change
    bool takeSettingsRequest();           // the same for the settings

    static std::vector<std::string> exampleNames(bool is3D);
    void loadExample(bool is3D, int index);

private:
    Viewport area_;
    Theme theme_ = baseTheme(0);
    ImFont* codeFont_ = nullptr;
    float scale_ = 1, dpi_ = 0;
    bool restyle_ = true, saveSettings_ = false;
    std::optional<Settings> previousSettings_;  // for Undo
    float popupX_ = 0, popupY_ = 0;       // where the next menu opens
    int focusId_ = 0;                     // expression that will receive the keyboard
    int caretId_ = 0;                     // expression whose cursor moves to the end
    int rowId_ = 0;                       // expression that is being drawn
    int activeId_ = 0;                    // last expression that was edited
    bool changed_ = true, saveRequest_ = false, dragging_ = false;
    double lastEdit_ = -1;                // when the text changed, in seconds
    std::optional<std::vector<Expression>> previous_;  // for Undo

    void panel(float width, float height);
    bool row(int index, float width);     // false when it must be deleted
    void sliderRow(Expression& e, float width);
    void functionsPopup();
    void examplesPopup();
    void helpPopup();
    void toolbar();
    void colorText(const std::string& text, float x, float y, float right, float scroll);
    void settingsWindow();
    void settingChanged();
    std::string number(const Value& v) const;
    void mouse();
    void labels2D();
    void labels3D();
    void insert(const std::string& text);
    void replaceAll(const std::vector<std::string>& texts);
    void set3D(bool is3D);
    void resetView();
};

#endif // UI_H
