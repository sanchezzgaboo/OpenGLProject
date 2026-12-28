#ifndef RENDERER_H
#define RENDERER_H

// Draws the graph with the graphics card. The interface is drawn over it, and it is not here

#include "physics/solid/build.h"
#include "drawing/dashes.h"
#include "physics/air/gas_view.h"
#include "document/graph.h"
#include "document/theme.h"
#include "figure/page.h"

#include <glm/glm.hpp>
#include <functional>
#include <map>
#include <mutex>
#include <string>

// Part of the window where the graph is drawn, in pixels from the top left corner
struct Viewport { int x = 0, y = 0, width = 1, height = 1; };

struct View2D {
    glm::dvec2 center{0, 0};
    glm::dvec2 unitsPerPixel{0.02, 0.02};          // different when one axis was scaled

    double precision = 1e-12;                      // smallest pixel, for each unit of distance to the origin
    void zoom(double factor, glm::dvec2 around);   // the point "around" does not move
    glm::dvec2 toGraph(glm::dvec2 pixel, const Viewport& v) const;
    glm::dvec2 toPixel(glm::dvec2 point, const Viewport& v) const;
};

struct View3D {
    double yaw = -60, pitch = 25;                  // degrees
    double range = 5;                              // the cube shows from -range to range
    bool upright = false;                          // y goes up, as in the drawings in 2D, and z comes to the viewer
    glm::dvec3 center{0};                          // what is in the middle, and how many times larger it is
    double nearer = 1;
    glm::dvec2 shift{0};                           // of the image, and how many times larger it is, so a figure has no empty paper
    double enlarge = 1;

    glm::vec3 eye() const;
    glm::mat4 matrix(const Viewport& v, float fieldOfView) const;  // from the cube [-1, 1] to the screen
};

// Distance 1, 2 or 5 (times a power of ten) that is at least minimum
double niceStep(double minimum, int* minorDivisions = nullptr);

// Colors in the space: size x size points of a surface, in the cube [-1, 1]
struct Sheet {
    int size = 0;
    std::vector<glm::vec3> points, colors;
    bool light = false;                            // darker where it is steep
    int rows = 0;                                  // of points, when they are not size
    float opacity = 1;
    bool floor = false;                            // the lines of the plane z = 0 stay
    std::shared_ptr<const Sheet> next;             // it is drawn after this one
    bool mesh = false;                             // the lines that join its points
};

// A block with a value in each place, that can be seen through: size x size x size values from low to high, in the cube [-1, 1]
struct Block {
    int size = 0;
    float low = -1, high = 1;
    std::vector<float> values;                     // of the largest one: from 0 to 1, or from -1 when it has two sides
    bool both = false;
    float density = 1, haze = 0.1f;                // haze: where the value is 0
    glm::vec3 colors[9];
    bool grid = true;                              // the mesh is seen on its faces, when it is on
    int normal = -1;                               // of the plane that is also seen: x, y or z
    float at = 0;
};

class Renderer {
public:
    bool create(std::string& error);
    void destroy();

    // Compiling a function takes about 0.1 s. The driver does it in other threads when it can,
    // and if not only one is compiled in each frame. None is compiled while the user types.
    // Until then the last version of the expression stays on the screen.
    bool typing = false;
    bool pending() const { return pending_; }      // some function is waiting to be compiled

    // Expressions with too many terms for the graphics card are calculated by the processor, in a Job for each
    // one. Until it ends, the previous values stay on the screen.
    std::shared_ptr<const FieldPicture> field;     // of the wires, or null
    FieldScale fieldScale;                         // its colors
    std::shared_ptr<const Sheet> sheet;            // of the equations in time, or null
    std::shared_ptr<const Block> block;            // the same, in the whole space

    std::shared_ptr<const Model> model;            // the parts in 3D, or null

    glm::dvec2 paintingTurn{1, 0};                // of a wave: cos and sin of its phase, or the parts of two states
    std::shared_ptr<const Painting> painting;      // of the materials in 2D, or null
    std::shared_ptr<const GasView> gas;            // or null. In 2D and in 3D

    bool receive();                                // new values from the Jobs
    std::map<int, JobPtr> jobs() const;            // the ones that are running, by the id of the expression

    // The finished image is kept, so a frame where nothing changed only copies it.
    // windowHeight and scale are in framebuffer pixels. Returns the first error of a shader, if any
    std::string draw(const Graph& graph, const View2D& view, const Viewport& v, int windowHeight, float scale, const Settings& settings);
    std::string draw(const Graph& graph, const View3D& view, const Viewport& v, int windowHeight, float scale, const Settings& settings);

    // The same without the screen, for a figure: only what is not a curve of the plane, and with the background transparent. Null while
    // something is still being calculated. Another Renderer does it, so the image of the window stays
    std::shared_ptr<const figure::Image> picture(const Graph& graph, const View2D& view, int width, int height, float scale, const Settings& settings);
    std::shared_ptr<const figure::Image> picture(const Graph& graph, const View3D& view, int width, int height, float scale, const Settings& settings);

private:
    const glm::vec3* paper_ = nullptr;             // the color behind a picture
    std::shared_ptr<const figure::Image> twice(int width, int height, const std::function<unsigned int()>& draw);
    struct Program { unsigned int id = 0; std::string error; bool used = false, compiling = false; };
    struct Stored { unsigned int texture = 0; int size = 0; unsigned long long key = 0; bool used = false; };
    // Values of a LongFunction. The Job fills "values", and the frame after it copies them to the texture
    struct Values {
        std::string content;                       // what was calculated
        Kind kind = Kind::Empty;
        glm::dvec2 center{0}, step{1};             // of the samples. origin: subtracted from the values
        double origin = 0;
        int width = 0, height = 0;
        std::vector<float> data;
    };
    template <class T> struct Shared { std::mutex mutex; std::shared_ptr<T> next; };   // from the Job to the window
    using Channel = Shared<Values>;
    struct Slow {
        JobPtr job;
        std::string wanted;                        // what the Job calculates
        std::shared_ptr<Channel> channel;
        Values shown;                              // without the data
        std::shared_ptr<const Values> kept;        // the same with them, of a curve. When the view moves most of them are still useful
        std::string heavy;                         // content that took longer than expected in the window
        unsigned int texture = 0;
        bool used = false;
    };
    static void upload(Slow& s, std::shared_ptr<Values> v);
    // Points of a curve or triangles of a surface with parameters. A Job calculates them when they take long
    struct Drawing { std::vector<Path> paths; PatchMesh mesh; std::vector<Arrow> arrows; };
    struct Traced {
        JobPtr job;
        std::string wanted;                        // what it shows, or what the Job calculates
        std::string content;                       // the last one that needed a Job
        std::shared_ptr<Shared<Drawing>> channel;
        std::shared_ptr<const Drawing> now;
        unsigned int vao = 0, buffers[2] = {};     // of the triangles
        int indices = 0;
        double radius = 0;                         // of the tube of a wire
        bool used = false, copied = false;
    };
    struct Image { unsigned int target = 0, color = 0, depth = 0; int width = 0, height = 0; };
    std::map<std::string, Program> programs_;      // by source, to compile each function once
    std::map<int, Slow> slow_;                     // by id of the expression
    std::map<int, Traced> traced_;                 // the same
    unsigned int slice_ = 0, sliceTexture_ = 0, colored_ = 0;   // of the magnetic field. colored: path_ with a color for each point
    std::shared_ptr<const std::vector<float>> sliceShown_;
    unsigned int volume_ = 0, blockTexture_ = 0, meshLinesVao_ = 0, meshLinesVbo_ = 0, meshLinesEbo_ = 0;
    int meshColumns_ = 0, meshRows_ = 0;           // of the lines that meshLinesEbo_ has
    std::shared_ptr<const Block> blockShown_;
    unsigned int painting_ = 0, paintingVao_ = 0, paintingVbo_ = 0, paintingColors_ = 0, paintingMesh_ = 0, paintingLines_ = 0;
    std::shared_ptr<const Painting> paintingShown_;
    void drawPainting(const View2D& view, const Viewport& v, float scale, const Settings& settings, const Theme& t);
    unsigned int patch_ = 0, path_ = 0, pathVao_ = 0, pathVbo_ = 0;
    std::map<int, std::vector<DashAnchor>> anchors_, newAnchors_;   // by id of the expression
    unsigned int dash_ = 0, mask_ = 0, maskTexture_ = 0, dashVao_ = 0, dashVbo_ = 0, grid2D_ = 0;   // see Dash.shader
    int maskWidth_ = 0, maskHeight_ = 0;
    std::map<int, Stored> heights_, cells_;        // by id of the expression, see Heights.shader and Regions
    unsigned int grid_ = 0, basic_ = 0, curve_ = 0, surface_ = 0, contour_ = 0;
    unsigned int samples_ = 0, samplesTarget_ = 0, tables_ = 0;   // textures and framebuffer
    int samplesSize_ = 0;
    unsigned int values_ = 0;                      // see Values.shader
    int valuesWidth_ = 0, valuesHeight_ = 0;
    unsigned int heightsTarget_ = 0, tilesVao_ = 0, tilesVbo_ = 0;
    Image image_, smooth_;                         // the finished one, and the one with 4 samples for 3D
    std::string error_;
    bool ready_ = false, parallel_ = false;
    // What the image shows
    struct Shown { long version = -1; bool is3D = false; double view[4] = {}; int width = 0, height = 0; float scale = 0; Settings settings; std::shared_ptr<const FieldPicture> field; double low = 0, high = 0; std::shared_ptr<const Sheet> sheet; std::shared_ptr<const Block> block; std::shared_ptr<const Painting> painting; glm::dvec2 turn{1, 0}; std::shared_ptr<const Model> model; std::shared_ptr<const GasView> gas; } last_;
    unsigned int quadVao_ = 0, quadVbo_ = 0, meshVao_ = 0, meshVbo_ = 0, meshEbo_ = 0, lineVao_ = 0, lineVbo_ = 0;
    int meshIndices_ = 0, meshSize_ = 0;
    std::map<int, Expression> shown_;              // last version drawn, by id
    bool pending_ = false, compiled_ = false;

    // Returns null when there is nothing to draw yet. e can change to the last version
    const Program* program(const Expression*& e, std::string& error);
    Program* compile(const std::string& key, const std::function<std::string()>& text);     // null until it is ready
    // One of the general programs, or its version with the color map of the expression
    unsigned int painted(unsigned int general, const char* shader, const Expression& e);
    void drawDashes(const Graph& graph, const Expression& e, const std::vector<Line>& lines, const View2D& view, const Viewport& v, float width, glm::vec3 color);
    const Expression* last(const Expression& e) const;
    bool same(const Shown& now);
    void prepare(Image& image, int width, int height, int samples);
    void show(const Viewport& v, int windowHeight);
    void draw2D(const Graph& graph, const View2D& view, const Viewport& v, float scale, const Settings& settings);
    void draw3D(const Graph& graph, const View3D& view, const Viewport& v, float scale, const Settings& settings);
    const Stored& heights(const Program& p, const Graph& graph, const Expression& e, double range);
    const Stored& cells(const Graph& graph, const Expression& e, double range);
    void removeUnused();
    // Asks for the values, and returns the last ones, or null
    const Slow* slow(const Expression& e, const std::string& wanted, std::function<void(const std::function<void(Values)>&)> work);
    const Slow* slowCurve(const Expression& e, const View2D& view, const Viewport& v);
    const Slow* slowEquation(const Expression& e, const View2D& view, const Viewport& v);
    const Slow* slowSurface(const Expression& e, double range);
    // The last drawing of a shape, or null. key: what it depends on
    Traced* trace(const Expression& e, const std::string& key, std::function<void(const std::function<void(Drawing)>&)> work);
    Traced* traceArrows(const Expression& e, const Sight& sight, glm::dvec3 spacing);
    Traced* tracePaths(const Expression& e, const Sight& sight);
    void drawPaths3D(const Graph& graph, const Expression& e, const std::vector<Path>& paths, const glm::mat4& mvp, float range, const Viewport& v, float width, glm::vec3 color);
    void drawCrossings(const Graph& graph, const glm::mat4& mvp, double range, const Viewport& v, float scale, const Settings& settings, bool search);
    void drawArrows(const Graph& graph, const Expression& e, const std::vector<Arrow>& arrows, const glm::mat4& matrix, const Viewport& v, float width, glm::vec3 color);
    void drawVertices(const Graph& graph, const Expression& e, const void* vertices, size_t count, float width, glm::vec3 color, bool dashes);
    void drawField(const View3D& view, const glm::mat4& mvp, const Viewport& v, float scale, const Settings& settings, bool plane);
    void drawCurrent(const Expression& e, const std::vector<Path>& paths, const glm::mat4& mvp, float range, const Viewport& v, float width, glm::vec3 color, const View3D& view, double radius);
    void drawBlock(const View3D& view, const glm::mat4& mvp, const Settings& settings, const Theme& t);
    unsigned int model_ = 0, modelVao_ = 0, modelVbo_ = 0, modelEbo_ = 0;
    std::shared_ptr<const Model> modelShown_;
    void drawModel(const View3D& view, const glm::mat4& mvp, const Theme& t);
    // Of the gas: two pictures, each one with three textures. In 3D they are blocks
    unsigned int gasFlat_ = 0, gasCloud_ = 0, gasTextures_[2][3] = {}, gasCover_ = 0, gasNoise_ = 0;
    std::shared_ptr<const GasFrame> gasFrames_[2];
    int gasShow_[2] = {-1, -1};
    bool gasPlane_ = true;                         // the kind of these textures
    void gasKind(bool plane);
    std::shared_ptr<const std::vector<unsigned char>> gasCovered_;
    int gasOf(const GasView& g, const std::shared_ptr<const GasFrame>& frame, int other);     // which of both has it, after it is copied
    void copyCover(const GasView& g);
    void drawGas(const View2D& view, const Viewport& v);
    bool brickWalls() const { return gas && gas->c[2] > 1 && gas->cover && gas->walls; }     // the solids of a film are drawn from its bricks
    void darkBox(const View3D& view, const glm::mat4& mvp);
    void drawCloud(const View3D& view, const glm::mat4& mvp);
    void drawSheetMesh(const Sheet& sheet, const glm::mat4& mvp, const Theme& t);
    void copyMesh(Traced& t, const PatchMesh& mesh);
    void createMesh(int size);
    void setValues(unsigned int program, const Graph& graph, const Expression& e);
};

#endif // RENDERER_H
