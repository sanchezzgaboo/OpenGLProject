#ifndef UI_H
#define UI_H

// The interface. Its functions are in the other files of this folder, one for each window or study

#include "ui/files.h"
#include "physics/air/gas_room.h"
#include "physics/air/gas_view.h"
#include "ui/math_view.h"
#include "ui/monitor.h"
#include "document/points.h"
#include "explain/explain.h"
#include "figure/collect.h"
#include "render/renderer.h"
#include "physics/solid/design.h"
#include "physics/solid/solid.h"

#include <array>
#include <deque>
#include <map>
#include <optional>
#include <string>
#include <vector>

struct ImFont;
struct ImDrawList;
struct Method;

// What is drawn of a field in 3D
struct SolidLook { std::shared_ptr<const SolidSolution> solution; FieldOptions options; double range = 5; long serial = 0; double turn = NAN; SolidSolution::Quantity quantity = SolidSolution::Field; std::string key() const; };
struct SolidShown { std::shared_ptr<const FieldPicture> picture; };
using SolidLooks = Newest<SolidLook, SolidShown>;
SolidLooks makeSolidLooks();

// Interface: list of expressions, switch between 2D and 3D, and mouse on the graph.
// All positions are in window units; main converts them to framebuffer pixels.
std::string lasting(double seconds);           // with the unit that is easy to read. In build.cpp

class UI {
public:
    Graph graph;
    View2D view2D;
    View3D view3D;
    Settings settings;
    bool settingsOpen = false, helpOpen = false;
    int settingsPage = 0;
    bool menuOpen = true;
    std::map<int, JobPtr> jobs;           // of the renderer, by the id of the expression
    std::string shaderError;              // of the last frame
    std::shared_ptr<const FieldPicture> fieldPicture() const {
        if (graph.materials) return graph.mat.space && graph.mat.stage == MaterialOptions::Field && looks_.now() ? looks_.now()->picture : nullptr;
        return graph.magnetic ? solver_.now() : nullptr;
    }
    const FieldScale& fieldScale() const { return graph.materials ? solidScale_ : scale3D_; }
    std::shared_ptr<const Model> model() const { return graph.materials && graph.mat.space ? model_ : nullptr; }
    std::shared_ptr<const Sheet> sheet() const { return graph.simulate ? simSheet_ : graph.antenna ? antennaSheet_ : nullptr; }
    glm::dvec2 paintingTurn() const { return graph.quantum ? quantumTurn_ : glm::dvec2(std::cos(antennaPhase_), std::sin(antennaPhase_)); }
    std::shared_ptr<const Painting> painting() const { return graph.materials ? painting_ : graph.quantum ? quantumPainting_ : nullptr; }
    std::shared_ptr<const GasView> gas() const { return smoky() && graph.mat.stage != MaterialOptions::Build ? gas_.view : nullptr; }
    bool smoky() const { return graph.materials && graph.mat.study == FemProblem::Gas; }
    bool calculateNow = false;            // the film of the graph is calculated without asking, for the images
    std::shared_ptr<const Block> block() const { return graph.simulate ? simBlock_ : graph.quantum ? quantumBlock_ : fieldBlock_; }
    void stopAt(double time) { simTime_ = time; simPlaying_ = false; simStill_ = true; }    // of the equations, for the images

    void loadFonts();
    void prepare(float dpi);              // before ImGui::NewFrame
    void frame(double seconds);           // between ImGui::NewFrame and ImGui::Render
    Viewport graphArea() const { return area_; }
    bool animating() const;
    void frameDone(double milliseconds, double graphics, bool busy);     // work of the processor and of the graphics card. busy: a calculation continues
    bool testing() const { return test_.running; }
    bool waiting() const;                 // some wheel is turning
    bool searching() const { return (smoky() && ((gas_.reading && !gas_.reading->done()) || (gas_.shaping && !gas_.shaping->done()) || (gas_.measuring && !gas_.measuring->done()) || (calculateNow && gas_.run.busy()))) || points_.searching() || (graph.magnetic && (solver_.job() || easing_)) || (graph.simulate && simulator_.job()) || (graph.antenna && antennas_.job()) || (graph.materials && (solids_.job() || looks_.job() || designs_.job())) || (graph.materials && materials_.job()) || (graph.quantum && quantum_.job()) || (graph.wave && lines_.job()) || (graph.motor && motors_.job()); }
    bool typing() const;                  // the text changed a moment ago
    bool takeSaveRequest();               // true once after a change
    bool takeSettingsRequest();           // the same for the settings

    enum Mode { Flat, Space, Magnetic, Equations, Antennas, Materials, Quantum, Cable, Motor };
    int mode() const { return graph.motor ? Motor : graph.wave ? Cable : graph.quantum ? Quantum : graph.materials ? Materials : graph.simulate ? Equations : graph.antenna ? Antennas : graph.magnetic ? Magnetic : graph.is3D ? Space : Flat; }
    void setMode(int mode);

    // The files, in file_menu.cpp
    static constexpr const char* FIRST_EXAMPLE = "Functions/Parabola with sliders";
    enum class Todo { None, New, Open, Example, Film, Quit };      // Film: the graph that made it
    void start(Todo what, const std::string& path = "");    // asks before losing changes. Without a path, Open shows the window of the system
    bool open(std::string path);
    bool openFilm(const std::string& path);
    bool openExample(const std::string& place);              // Topic/Name
    bool wantsDialog() const { return dialog_ != Dialog::None; }
    void runDialog(void* window);         // between two frames, because it waits for the user
    bool quitting() const { return quitting_; }
    std::string title() const;            // name of the file, with * after a change
    // The figure for a document, in figure_window.cpp
    bool figureOpen = false;
    void askFigure(const std::string& path, int kind = -1);          // writes it when everything is calculated. kind: see figure::Options::Output
    bool figureWaits() const { return !figureAsked_.path.empty(); }  // it is not written yet
    bool figureFailed() const { return figureFailed_; }
    bool figureBusy() const;              // it does not show the last changes yet
    const std::string& figureNote() const { return figureNote_; }    // what happened with the last file
    struct Picture { std::string key; View2D flat; View3D space; int width = 0, height = 0; float scale = 1; Settings settings; };
    const Picture* pictureWanted() const { return picture_ && !pictureTaken_ ? &*picture_ : nullptr; }      // the part that is not lines: the renderer draws it
    void takePicture(const std::string& key, const std::shared_ptr<const figure::Image>& image) { if (picture_ && picture_->key == key) pictureTaken_ = image; }
    // How it works, in how_window.cpp: the steps of a line, and the methods
    bool howOpen = false;
    void explainLine(int id);
    void showMethod(const std::string& key);
    void openSession(const std::string& session, const std::string& list);
    void saveSession(const std::string& session, const std::string& list);
    bool takeFilesRequest() { const bool request = filesChanged_; filesChanged_ = false; return request; }

private:
    // The figure: its data are in figure_data.cpp
    struct FigureSource { std::string id, name; };
    struct FigureRequest { figure::Request data; figure::Options options; double scale; std::string content; const std::string& key() const { return content; } };
    struct FigureResult { std::string key; figure::Data data; figure::Drawing drawing; figure::Image preview; };
    static void makeFigure(const FigureRequest& request, const std::function<void(FigureResult)>& send);
    Newest<FigureRequest, FigureResult> figures_{makeFigure};
    std::string figureState_, figureNext_, figureMade_, figureKey_;  // what is being drawn, what will be drawn, and what is already on the paper
    double figureChanged_ = 0, figureStarted_ = 0, figureSaved_ = -100, figureScale_ = 2;       // scale: pixels of the preview for each point
    std::optional<figure::Data> figureBase_;
    std::optional<FigureRequest> figureWanted_;
    std::optional<Picture> picture_;
    std::shared_ptr<const figure::Image> pictureTaken_;
    struct { std::string path; int kind = 0; bool started = false; } figureAsked_;
    std::string figureNote_, figureLine_;  // the message, and the line whose options are open
    bool figureFailed_ = false, figureFresh_ = false, figurePlacing_ = false, grabbedTip_ = false;
    int figureTab_ = 0, figureGoTo_ = -1, figureNoteAt_ = -1, grabbedNote_ = -1;
    unsigned int figureTexture_ = 0;
    Settings paperSettings() const;
    std::vector<FigureSource> figureSources() const;
    figure::Data figureData(const std::string& source);
    using FigureLine = std::function<figure::Series&(const std::string&, const std::string&, glm::vec3, int)>;      // adds one: key, name, color and panel
    void simulationFigure(figure::Data& d, const FigureLine& line) const;
    void quantumFigure(figure::Data& d, const FigureLine& line) const;
    void smithFigure(figure::Data& d, const LinePicture& p, const FigureLine& line) const;
    std::string figureState() const;
    void figureStep();
    void figureWindow();
    void figurePreview(ImVec2 size);
    void figureFiles(float width);
    void figureOptions(float width);
    static const char* figureEnding(int kind);
    std::string writeFigure(const std::string& path, int kind) const;
    std::string figurePath() const;
    std::string figureLatex() const;
    void exportFigure(bool as);
    void saveFigureAs(void* window);
    // How it works
    struct How {
        struct Formula { MathField field; float size = 0, room = 0; };      // size: 0 when it is not read yet
        int line = 0;                     // whose steps are seen, by its id
        std::string method;               // or this method, by its key
        long version = -1;                // of the graph, when the steps were asked
        double asked = 0;
        std::shared_ptr<Worked> now, next;
        JobPtr job;
        std::map<std::string, Formula> formulas, cells;
        char search[60] = "";
        bool top = false;                 // it starts from above
    } how_;
    void askSteps();
    void howWindow();
    void howLine();
    void howMethod(const Method& m);
    void howStep(int number, const std::string& text, const std::vector<std::string>& formulas, const std::vector<std::vector<std::string>>& table);
    void howFormula(const std::string& latex);
    void howTable(const std::vector<std::vector<std::string>>& rows);
    void howTitle(const std::string& text, float size);
    // Performance, in performance.cpp
    static constexpr double TEST_SECONDS = 4;
    struct Frame { double time, milliseconds, graphics; };
    struct Test { bool running = false, moved = false; int slider = 0, step = 0, skip = 0; std::string text; double start = 0, asked = 0, last = 0; std::vector<double> frames, curves; } test_;
    struct TestResult { std::string name; double rate = 0, slowest = 0, curve = NAN; };
    std::deque<Frame> frames_;
    std::vector<TestResult> results_;
    Monitor monitor_;
    void startTest();
    void advanceTest();
    void performanceWindow();
    std::string name_() const;

    // The windows, in windows.cpp
    struct Floating { bool known = false, moved = false; ImVec2 at, size; };     // moved: by the user, so it does not follow its corner
    std::map<std::string, Floating> floating_;
    bool layoutAsked_ = false;            // the first layout again
    float fitOptions_ = 0, fitTotal_ = 0; // height that the options received, and the one of both windows
    int starting_ = 0;                     // the first ones, when the space of the graph is not known yet
    void space();
    void restoreLayout();
    void optionsWindow();
    void listWindow();
    bool beginFloating(const char* name, const std::string& title, bool& open, ImVec2 corner, ImVec2 size);

    Viewport area_;                       // the one that the windows leave
    float bottomEdge() const { return (float)(area_.y + area_.height); }
    Theme theme_ = baseTheme(0);
    ImFont *mathFont_ = nullptr, *mathItalic_ = nullptr, *textItalic_ = nullptr;
    struct Solution { MathField solution; std::string text; };
    struct Field { MathField math; std::string text; float scroll = 0, height = 0;    // text: the one that math contains
                   std::vector<Solution> solutions; };
    struct Domain { char text[2][64] = {}; bool active[2] = {}; };
    std::map<std::pair<int, std::string>, Domain> domains_;   // what is written in the limits of a parameter
    std::map<int, Field> fields_;         // formula of each expression, by its id
    int focused_ = 0;                     // expression that has the keyboard
    double caretTime_ = 0;                // of the last movement of the cursor, for the blinking
    float scale_ = 1, dpi_ = 0;
    bool restyle_ = true, saveSettings_ = false;
    enum class Scaling { None, X, Y, Both } scaling_ = Scaling::None;   // Shift and drag
    glm::dvec2 grabbed_{0}, pivot_{0}, pivotPixel_{0}, startUnits_{1};   // of the point under the mouse, and the one that does not move
    int limitsId_ = 0;                    // slider whose limits are being written
    int limitsFocus_ = -1;                // box that will receive the keyboard
    bool limitsWrong_ = false;
    char limits_[3][64] = {};             // smallest value, largest value, step
    std::optional<Settings> previousSettings_;  // for Undo
    float popupY_ = 0;                    // where the next menu opens
    int focusId_ = 0;                     // expression that will receive the keyboard
    int caretId_ = 0;                     // expression whose cursor moves to the end
    int selected_ = 0;                    // curve that shows its points of interest
    PointsFinder points_;
    std::vector<glm::dvec2> pinned_;      // points whose coordinates stay visible
    bool chooseCurve_ = true;             // the first one of a new list
    bool overPoint_ = false;
    int movingPoint_ = 0;                 // id of the point that follows the mouse
    glm::dvec2 pressed_{0};               // where the button of the mouse went down
    int activeId_ = 0;                    // last expression that was edited
    int dragId_ = 0;                      // line that is moving to another place of the list
    float grab_ = 0;                      // from its upper side to the mouse. Also of a slider, from its circle
    bool held_ = false, pressing_ = false, picking_ = false;   // the left side of a line, and the picker of colors is visible
    bool changed_ = true, saveRequest_ = false, dragging_ = false;
    const char* row_ = "";                // of the options that are being drawn, for the names of its buttons
    double lastEdit_ = -1;                // when the text changed, in seconds
    // Ctrl + Z and Ctrl + Y: the whole list after each change. One that is still happening, such as a drag, waits until it ends
    static constexpr double PAUSE = 0.6;  // seconds without typing that end a change
    std::string changing_;                // the key of the last frame
    double changedAt_ = 0;
    FieldSolver solver_;
    FieldScale scale3D_;                  // colors of the field
    bool easing_ = false;                 // the colors are changing
    // The limits of the colors for all the range of the sliders that move. See UI::sweep
    struct Sweep {
        std::string situation;            // everything, without the values of these sliders
        std::set<int> sliders;            // by id
        std::map<int, double> values;     // of all the sliders, in the last frame
        std::shared_ptr<Graph> graph;     // a copy, whose sliders are moved
        std::vector<FieldRequest> requests;
        int next = 0;
        JobPtr job;
        std::shared_ptr<FieldLimits> limits;
    } sweep_;
    struct Edge { char text[300] = {}; bool active = false; };
    std::map<std::pair<int, std::string>, Edge> edges_;   // what is written in the boxes of the field, 0, and of the wires
    struct Moment { std::string key; std::vector<Expression> lines; int mode = 0, document = 0; FieldOptions field; SimulationOptions sim; AntennaOptions ant; MaterialOptions mat; QuantumOptions quant; LineOptions tl; MotorOptions mot; int cutPart = 0; bool cutLog = false; figure::Options figure; int active = 0; std::vector<int> place; };
    std::vector<Moment> undo_, redo_;
    Moment now_;
    Moment moment() const;
    void remember(bool all);              // all: also the change that is still happening
    void restore(const Moment& m);
    // What is open: a file, an example, or nothing yet
    struct Document { std::string path, name, place, notes; bool example = false; std::string saved, lines; };    // saved and lines: see Graph::write
    std::map<int, Document> documents_ = {{1, {}}};
    int document_ = 1, nextDocument_ = 2, settled_ = 0;      // settled: the one whose texts were already read
    bool modified_ = false, keepView_ = false;
    const Document& document() const { return documents_.at(document_); }
    std::vector<files::Topic> topics_;
    std::vector<std::string> recent_;
    enum class Dialog { None, Open, Save, Figure } dialog_ = Dialog::None;
    struct { Todo what = Todo::None; std::string path; } asked_;    // it waits until the changes are saved or not
    bool question_ = false, quitting_ = false, discarded_ = false, filesChanged_ = false;
    std::string problem_;                 // of a file
    char helpSearch_[60] = "";
    bool writing_ = false;                // the notes of the graph
    void notesWindow();
    int helpPage_ = 0;
    bool modified() const;
    void startDocument(Document d);
    void newFile();
    bool saveTo(std::string path);
    void save(bool as);
    void addRecent(std::string path);
    const std::vector<files::Topic>& examples();
    std::string viewText() const;
    void applyView();
    void carryOut();
    void questions();
    void shortcuts();
    void menus();
    void helpWindow();
    void zoom(double factor);
    void addLine();
    void undo();
    void redo();

    void panel(float width);
    void rows();
    bool row(int index, float width);     // false when it must be deleted
    bool handle(const Expression& e, float width, float height, float top, bool styled);
    void icon(ImDrawList* list, const Expression& e, float x, float y);
    void styleMenu(Expression& e, float y);
    void solutionRow(const Expression& e, const std::string& latex, const char* sign, int which, float width);
    void sliderRow(Expression& e, float side, float width);
    void limitsRow(Expression& e, float width);
    void domainRow(Expression& e, int parameter, float width);
    void animationMenu(Expression& e);
    bool track(const char* id, double& value, double low, double high, float width, const char* text = nullptr, float room = 0);
    bool toggle(const char* id, bool& value);
    void functionsPopup();
    void functionGroups(bool menus);
    void toolbar();
    enum class Key { None, Enter, Delete, Up, Down };   // what the row must do after the keyboard
    std::string suggestion(const Expression& e, int index) const;     // the gray formula of an empty list, that Tab writes
    Key keyboard(MathField& math);
    MathView mathView() const;
    Field& field(const Expression& e);
    float formulaSize() const { return 21 * scale_; }
    bool mathButton(const char* latex, float width);
    void settingsWindow();
    void settingChanged();
    std::string number(const Value& v) const;
    void mouse();
    Scaling scalingAt(glm::dvec2 mouse) const;
    void scaleAxes(glm::dvec2 mouse);
    void labels2D();
    void interestingPoints();
    void points2D();
    bool traceShape(const Expression& e, glm::dvec2 mouse, double& distance, glm::dvec2& place) const;   // nearest point of a curve with a parameter
    int curveAt(glm::dvec2 mouse) const;  // id of the nearest one, or 0
    void extremeLabel(ImDrawList* list, const Expression& e, const Expression::Found& x, ImVec2 p) const;
    // Values of a curve that is a function, also when it has thousands of terms. NaN where it has none, or when it takes too long
    void curveValues(const Expression& e, const double* at, int count, double* values) const;
    mutable std::map<int, std::pair<long, std::shared_ptr<const LongFunction>>> measured_;       // of curveValues, by the version of the graph
    JobPtr jobOf(const Expression& e) const;
    void pointLabel(ImDrawList* list, glm::dvec2 point, glm::vec3 color, bool exact);
    void labels3D();
    void meshNodes(const std::vector<glm::dvec3>& nodes);
    void askField();
    const FieldLimits* sweep();
    void fieldPanel(float width);         // options of the magnetic field
    void wireRow(Expression& e, float width);
    void measureRow(const Expression& e, float width);
    // The equations that evolve in time, in simulation.cpp
    Simulator simulator_;
    double simTime_ = 0;
    bool simPlaying_ = true, simStill_ = false;
    std::string simProblem_;              // when it changes, the time and the view start again
    int fitted_ = 2;                      // the view shows it: 1 with a part of the time, 2 with all
    int lastSimulation_ = Equations;      // the part of the tab that was open
    std::shared_ptr<const Sheet> simSheet_;
    std::shared_ptr<const Block> simBlock_;
    double simHigh_ = 0, simHeight_ = 1;  // largest value of the colors, and the height for each unit
    bool simSigned_ = false;              // the colors have two sides
    int simShown_ = 0;                    // series with colors
    int seriesOf(const Simulation& s, const Expression& e, int part) const;    // or -1
    std::pair<int, int> phase(const Simulation& s) const;
    struct Curve { int series; glm::vec3 color; std::string name; };         // name: only when a line has several
    std::vector<Curve> curvesOf(const Simulation& s, const Expression& e) const;
    void askEquations(double seconds);
    void fitView(const Simulation& s);
    void makeSheet(const Simulation& s);
    void makeBlock(const Simulation& s);
    glm::vec3 simColor(double part) const;
    void simulationSwitch(float width);
    void simulationPanel(float width);
    void equationRow(Expression& e, float width);
    void simulationRow(const Expression& e);
    void drawSimulation();
    void colorBar(const Simulation& s);
    // The antennas, in antenna.cpp
    AntennaSolver antennas_;
    std::shared_ptr<const Sheet> antennaSheet_;
    std::string antennaLook_;             // the options of the last drawing
    double antennaPhase_ = 0;             // of the wave that moves
    void askAntenna(double seconds);
    void drawAntenna(const AntennaPicture& p);
    void antennaPanel(float width);
    void antennaPlot(const AntennaPicture& p, float width);
    void antennaRow(Expression& e, float width);
    void antennaResults(const Expression& e, float width);
    void antennaLabels();
    // Pieces of a material, in materials.cpp
    MaterialSolver materials_{solveMaterials};
    std::shared_ptr<const Painting> painting_;
    std::string paintingLook_;
    bool fitMaterials_ = false;           // the view will show all the pieces
    double materialHigh_ = 0;             // of the colors
    std::string materialKind_;            // what they are
    void askMaterials(double seconds);
    void materialsPanel(float width);
    void materialRow(Expression& e, float width);
    void materialResults(const Expression& e, float width);
    // Solids that bend, see bend.cpp
    bool bendingNow(double seconds, bool fresh);
    void bendingRows(float width);
    void bendingLook(float width);
    void bendingResults(float width);
    void bendingRow(Expression& e, const std::function<void(const char*, std::string&, const char*, const char*, const char*, float, const char*)>& box, const std::function<void(float)>& next);
    void bendingPiece(const Expression& e, float width);
    void bendingLabels();
    std::vector<std::string> bendingPlace(const std::complex<double>& moved, const FemSolution::Field& stress) const;
    void materialLabels();
    float timeHeight() const;             // of its window, before it is changed
    void materialGraph();                 // of what changes with time, over the bottom of the drawing
    struct TimeGraph {
        struct Curve { std::string name; glm::vec3 ink; std::vector<double> t, v; };
        std::string title, unit;
        std::vector<Curve> curves;
        bool any = false, heat = false;
        double seconds = 0, faster = 1;   // faster: how many times more the solids have advanced
    };
    TimeGraph timeGraph() const;
    void airResults(float width);
    // Smoke, in gas.cpp
    struct GasNow {
        struct Shared { std::mutex mutex; std::map<int, std::shared_ptr<const GasFrame>> frames; float most[GasView::SHOWS] = {1, 1, 1, 1, 1, 1}, coldest = 1; };
        struct Shape { std::shared_ptr<const std::vector<unsigned char>> cover; std::vector<GasRoom::Outline> lines; int c[3] = {0, 0, 0}; };
        struct Shapes { std::mutex mutex; std::shared_ptr<const Shape> next; };
        std::string key, shaped, note;           // key: of the problem. shaped: of the one whose shapes are known
        MaterialRequest request;
        GasRoom room;
        std::shared_ptr<GasFilm> film;           // of this problem, or null
        GasRun run;                              // it can be the one of another film
        std::shared_ptr<Shared> shared = std::make_shared<Shared>();
        std::shared_ptr<Shapes> shapes = std::make_shared<Shapes>();
        std::shared_ptr<const Shape> shape;
        JobPtr reading, shaping, measuring;
        std::shared_ptr<const GasFrame> a, b;    // the pictures that are seen
        float part = 0;
        bool follow = false;                     // the last picture, while it is calculated
        int measured = 0;                        // how many pictures there were when the colors were chosen
        double rate[2] = {0, 0};                 // of the last calculation, in 2D and in 3D
        std::string wanted, wantedFor;           // the film that was chosen in the list, and the key of its graph
        bool other = false;                      // it was made by another version of the program, so it can be seen but not continued
        bool begin = false, more = false;        // begin: as soon as the problem is known. more: all the options are seen
        std::string quickFor;                    // key whose draft is known
        double quick = 0;                        // its time, with a rate of 1
        std::shared_ptr<const GasView> view;
        std::vector<films::Saved> list;
        bool listed = false, told = false;       // told: the user already knows that it is over
        std::string sure;                        // film whose button was pressed once
        std::vector<std::string> trash;          // files that are deleted when nobody uses them
    } gas_;
    void askGas(double seconds);
    void startGas();
    void deleteFilm(const std::string& path);
    void gasPanel(float width);
    double gasRate() const { const double r = gas_.rate[graph.mat.space]; return r > 0 ? r : graph.mat.space ? 1.3e6 : 3e6; }      // bricks each second
    void gasCard();                              // over the drawing: what to do with a film that does not exist yet
    void busyNote();                             // over the drawing: something takes long
    void section(const char* name, const char* help, float width);     // title of some rows of the options
    void filmList();
    void gasForces(float width);
    void gasResults(const Expression& e, float width);        // its temperature and its heat
    void airWay(int study, bool evolves);        // how the study Smoke is calculated, see MaterialOptions::airy
    void gasLabels();
    void gasProgress();                  // over the drawing, when its panel is not seen
    void gasModel();                     // the parts in 3D
    void leaveGas();                     // its memory. A calculation goes on
    void solidPanel(float width);         // the same in 3D, in build.cpp
    void solidResults(const Expression& e, float width);
    void solidLabels();
    // The parts that are built, in build.cpp
    SolidSolver solids_{solveSolids};
    DesignSolver designs_{solveDesign};   // the circuit, in design.cpp
    void askDesign();
    void designPanel(float width);
    void designWindow();
    std::shared_ptr<const SolidPicture> solidNow_;       // the last one, or one of its moments
    SolidLooks looks_ = makeSolidLooks();
    long solidSerial_ = 0;                // of the solution
    SolidSolution::Quantity solidQuantity() const;           // what is drawn of it
    FieldScale solidScale_;
    std::shared_ptr<const Model> model_;
    std::string modelLook_;
    std::shared_ptr<const Block> fieldBlock_;                // the whole field, also of the wires
    std::shared_ptr<const std::vector<float>> cloudShown_;
    std::array<double, 7> cloudLook_{};
    std::pair<int, std::string> fitNote_;                    // of the last coil that was fitted
    struct Handle { int id; glm::dvec2 place; std::function<void(Expression&, glm::dvec2)> apply; bool moves; };
    std::vector<Handle> handlesNow_;
    int grabbedHandle_ = -1, movingPart_ = 0;                // with the mouse
    std::vector<int> movingWith_;                            // that one, and the coils that are on it
    glm::dvec2 partStart_{0}, partMoved_{0}, grabbedAt_{0};
    bool writable(const Expression& e, const char* name) const;
    void write(Expression& e, const char* name, double v);
    void build(const std::string& what);
    void partRow(Expression& e, float width);
    void fitParts();
    void drawBuild();
    std::vector<Handle> handlesOf(const Expression& e);
    bool moveParts();
    void askSolids();
    void makeCloud();
    void lookRows(FieldOptions& o, float width, float after);
    void mouseLabel(const std::vector<std::string>& texts);
    // The straight cuts, in cuts.cpp
    struct CutCurve { std::string look; glm::dvec3 from{0}, to{0}; std::vector<double> value, formula; };
    std::map<int, CutCurve> cuts_;        // by the id of the expression
    struct CutGraph { struct Line { const Expression* cut; std::vector<double> x, value, formula; }; std::string name, unit; int axis = -1; std::vector<Line> lines; };
    CutGraph cutGraph() const;            // what is seen in their graph
    int drawingCut_ = 0;                  // 1: it waits for the mouse. 2: its start is already there
    glm::dvec3 cutStart_{0}, cutEnd_{0};
    double cutHover_ = NAN;
    bool measures() const;                // there is a field to measure
    std::vector<const char*> cutNames(const char*& unit) const;
    std::vector<double> measure(const std::vector<glm::dvec3>& places, int part) const;
    glm::dvec2 projected(const glm::dvec3& p) const;
    bool onPlane(const FieldOptions& o, glm::dvec3& place) const;
    void cutPanel(float width);
    void cutRow(Expression& e, float width);
    void openRow(Expression& e, float width);                // in table.cpp
    void tableRow(Expression& e, int index, float width);
    static bool tableIn(const std::string& text);            // numbers of a spreadsheet
    double graph3DRange() const { return view3D.range; }
    struct TableText { std::string text, data; bool active = false; };
    std::map<int, TableText> tables_;                        // what is written in each one
    void drawCuts();
    void timeBar(double total, float width);      // play, back to the start and the time
    std::shared_ptr<const MaterialPicture> materialNow_;     // the last one, at the moment that is seen
    std::shared_ptr<const BendSolution> bentLargest_;    // the moment when they move more
    std::shared_ptr<const BendSolution> bentNow_;        // the moment of the solids that is seen
    double bentTimes_ = 0, bentShown_ = 1, bentFar_ = 0; // how many times larger the movement is seen
    std::string bentKey_, bentLook_;
    std::string materialMovie_;           // the problem of the time that is seen
    int materialFrame_ = -1;
    double materialSpacing_ = 0;          // between the lines, equal in all the frames
    // A quantum particle, in quantum.cpp
    QuantumSolver quantum_{solveQuantum};
    std::shared_ptr<const Painting> quantumPainting_;
    std::shared_ptr<const Block> quantumBlock_;
    std::vector<float> orbitalA_, orbitalB_;
    float orbitalLow_ = 0, orbitalHigh_ = 1;       // densities of the first color and the last one
    std::string quantumLook_, quantumStart_, quantumFit_;      // what was drawn, which packet, and which atom chose the view
    glm::dvec2 quantumTurn_{1, 0};
    double quantumTime_ = 0, quantumReach_ = 1, quantumRange_ = 0;
    bool quantumMoves_ = false, quantumPause_ = false, keepRange_ = false;
    std::pair<int, int> quantumChosen(const QuantumPicture& p) const;
    double quantumRate(const QuantumPicture& p) const;
    void askQuantum(double seconds);
    void quantumPanel(float width);
    void quantumLabels();
    void drawPacket(const QuantumPicture& p);                 // in a square
    const QuantumPicture::Frame& quantumFrame(const QuantumPicture& p) const;     // of this moment
    // A transmission line, in line.cpp
    LineSolver lines_{solveLine};
    double lineHigh_ = 0;                 // largest voltage
    float lineStrip() const;
    void askLine(double seconds);
    void linePanel(float width);
    void drawLine();
    // A stepper motor, in motor.cpp
    MotorSolver motors_{solveMotor};
    struct Teeth { std::mutex mutex; std::map<std::pair<int, int>, std::vector<glm::vec2>> fields; std::string key; JobPtr job; };
    std::shared_ptr<Teeth> teeth_ = std::make_shared<Teeth>();       // the finite elements that were already drawn
    double motorFrom_ = 0, motorTo_ = 0;  // seconds that the graphs show. Equal: all of them
    float motorStrip() const;
    bool motorMouse();                    // true when the mouse is for the graphs
    void askMotor(double seconds);
    void motorPanel(float width);
    void drawMotor();
    void drawTeeth(const MotorPicture& p, const MotorNetwork::State& s, double electric, int pole, int wheel, ImVec2 a, ImVec2 b);
    void motorGraphs(const MotorPicture& p, ImVec2 a, ImVec2 b, std::vector<std::string>& under);
    void motorCurves(const MotorPicture& p, ImVec2 a, ImVec2 b, std::vector<std::string>& under);
    struct ColorScale { std::string title, unit; double low, high; std::function<std::string(double)> written; std::function<glm::vec3(double)> ink; bool log = false; };     // ink: of 0 (low) to 1 (high)
    float legend(float bottom, const ColorScale& scale, bool busy = false);
    std::vector<figure::ColorBar> bars_;  // the ones of this frame
    void fieldLabels();                   // the colors, and the field under the mouse
    bool textBox(int id, const char* name, std::string& text, const char* hint, float width, const char* help, bool wrong = false);
    void insert(const std::string& keys);
    void replaceAll(const std::vector<std::string>& texts);
    void resetView();
};

#endif // UI_H
