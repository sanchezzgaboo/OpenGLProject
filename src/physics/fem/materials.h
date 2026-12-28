#ifndef MATERIALS_H
#define MATERIALS_H

#include "physics/fem/bend.h"
#include "physics/solid/build.h"
#include "physics/fem/fem.h"
#include "physics/fields/magnetic.h"
#include "base/newest.h"
#include "language/tape.h"

// The part of the program where the regions of the plane, such as 1 < x < 3 {0 < y < 2}, are pieces of a material. See fem.h

struct NamedMaterial {
    const char *id, *name;
    FemMaterial material;
    bool sheets = false;                         // laminated: without induced currents
    double angle = NAN;                          // of a magnet, in degrees
    double density = 0;                          // kg/m3
    double emits = 0.9;                          // emissivity of its surface
    double takes = 0.7, clear = 0;               // part of the light of the sun that its surface takes, and that goes through it
    BendMaterial solid;                          // how it bends. Of air and water nothing: they only push
    bool flows = false;
};
const std::vector<NamedMaterial>& materialList();
const NamedMaterial& findMaterial(const std::string& id);    // copper when it does not exist

struct MaterialOptions {
    int study = FemProblem::Magnetic;            // see FemProblem::Kind
    bool round = false;                          // the shape turns around the axis y
    int unit = 1;                                // m, cm or mm
    int show = 0;                                // strength of the field, the other one of each study, or nothing
    bool lines = true, moving = false;
    int detail = 1;                              // 0: quick, 2: fine
    bool draft = false;                          // of the film: larger bricks than Quick, to see soon if the idea is good
    std::string depth, frequency, outsideX, outsideY, air, cooling;
    // Waves. The one that arrives (V/m, and its direction in degrees), and if E is in the plane
    std::string arrives, direction;              // of the air: the wind, in m/s
    std::string sun, high, from;                 // of the air: W/m2 of the sun, degrees over the horizon, and from where. 0: from the right, 90: from the front
    bool flat = false;
    // In time, for the magnetic study and the heat. span: seconds. steps: empty for the usual ones. plot: what the graph of below has, 0 for nothing
    bool evolves = false;
    std::string span, steps, otherSpan, otherSteps;      // other: of the film, while the hours are seen, and the other way around
    int plot = 1;
    // The voltage of the source in the circuit of a transformer: a sine, or a square one that is on for this part of each half turn
    bool square = false;
    std::string pulse;                           // %
    double on = 1;                               // calculated from it
    double lapse = 0, parts = 0;                 // calculated from those two
    bool moves() const { return evolves && (study == FemProblem::Magnetic || study == FemProblem::Heat || study == FemProblem::Air || bends()); }
    // How the small swirls of the air are counted. -1: Rooms when the unit is a metre, and if not Layers. See FlowProblem::Model
    int swirls = -1;
    int airModel() const { return swirls >= 0 ? swirls : unit == 0 ? 1 : 2; }
    // Solids that bend, see bend.h
    bool thick = false;                          // it is long along z, and it cannot become thicker. If not, it is a plate
    bool large = false;                          // it can turn and bend without a limit
    bool vibrates = false;                       // its ways to vibrate, and "mode" is the one that is seen
    int mode = 0;
    bool warm = false;                           // the heat of its pieces makes them grow
    enum Pushes { Nothing, MagneticField, ElectricField, Wind };
    int pushes = Nothing;
    bool wet = false;                           // the wind is water
    std::string weight, damping, times, floorAt; // m/s2 down, %, how many times more the movement is seen, and y of the floor
    double falls = 9.81, damped = 0.02, more = 0, floor = NAN;           // calculated from them. more: 0 when the program chooses it
    bool bends() const { return study == FemProblem::Solid; }
    // The studies that say something about the pieces: with the solids there can be more than one
    bool uses(int other) const { return study == other || (bends() && (other == FemProblem::Heat ? warm : other == FemProblem::Magnetic ? pushes == MagneticField : other == FemProblem::Electric && pushes == ElectricField)); }
    // The steps of the work: what is built, its elements, and the field. In 3D the parts are seen as "look" says
    enum Stage { Build, Elements, Field, Circuit };       // Circuit: only in 3D, see design.h
    int stage = Field;
    bool space = false;                          // in 3D
    std::string cutAt;                           // z of the plane that is seen in 2D
    double cut = 0;                              // calculated from it
    std::string scale;                           // of the colors of the air: the value of the last one. Empty: it is chosen
    double top = 0;                              // calculated from it, or 0
    bool painted = true, open = true;            // the parts have the color of the field, and they are cut by the plane
    FieldOptions look = [] { FieldOptions f; f.plane = 0; f.lines = true; return f; }();
    // The air has one study, Smoke, and two ways to calculate it. FemProblem::Gas is a film with the complete equations, see gas_room.h. FemProblem::Air is
    // for slow air in 3D: how it ends, or minutes and hours of it, see solid_air.cpp. The parts are the same ones for both
    bool airy() const { return study == FemProblem::Air || study == FemProblem::Gas; }
    // Of the film. The space is written as from and to, along x, y and z
    enum Sides { OpenSides, Ground, Tunnel, Closed };
    enum Smoke { Rainbow, Two, White, NoSmoke };
    int sides = OpenSides, smoke = Rainbow;
    bool fast = false;                           // the real speed of the sound, also with slow air
    std::string edges[6], lineCount, sticky, pace;       // pace: seconds of the clock that the film takes
    std::string hurry;                           // how many times faster than the real ones the solids become warm
    double faster = 0;                           // calculated from it. 0: it is chosen for the length of the film
    double around[6] = {NAN, NAN, NAN, NAN, NAN, NAN}, rows = 0, thicker = 1, gasSpan = 0, pictures = 0, lasts = 10;      // calculated from the texts
    double bright = 1;                           // of the smoke
    // Calculated from the texts. depth: 0 when it is not written, then the results are for each metre
    double strength = 0, angle = 0;              // of that wave, in radians
    double length = 0, hertz = 0, celsius = 20, exchange = 10;
    glm::dvec2 outside{0};
    glm::dvec3 light{0};                         // towards the sun, with its W/m2

    std::string text() const;
    void set(const std::string& name, const std::string& value);
};

// A region of the list
struct MaterialPiece {
    int id = 0;
    std::string content;                         // equal only when the shape is equal
    std::vector<std::shared_ptr<const Tape>> sides;      // it is where all of them are negative
    std::string material;
    std::map<std::string, double> amounts;       // of what is written in its boxes
    glm::vec3 color{1};                          // of its smoke
    int kind = -1;                               // of the part that made it, see BuildPart, or -1
    double thin = 0;                             // its thinnest side, or 0 when it is not known
    std::map<std::string, std::shared_ptr<const Tape>> formulas;     // the ones that change with t. Then "amounts" has their largest value
};
struct MaterialRequest {
    MaterialOptions options;
    std::vector<MaterialPiece> pieces;
    std::vector<BuildPart> parts;                // in 3D: the body of each piece
    std::string key() const;
};
// The air, or the water, that goes around the solids of a drawing and pushes them. In the plane, as if they were long along z. See bend_wind.cpp
struct Breeze {
    std::string error;
    std::shared_ptr<const FemSolution> air;      // velocity, pressure and turning, in units of the wind and of the solids
    glm::dvec2 center{0};                        // of its drawing, m
    double size = 1, fast = 0, density = 1.2;    // of its drawing, m, and of the wind
    double reynolds = 0, friction = 0, least = 0;          // friction: viscosity of the real air, in those units. least: side of the triangles next to the solids
    int rounds = 0;
    bool settled = true;
    std::vector<std::vector<glm::vec2>> lines;   // that the air follows, in the units of the drawing
    std::vector<glm::dvec2> parts;               // N on each piece
    glm::dvec2 whole() const { glm::dvec2 f(0); for (const auto& q : parts) f += q; return f; }
    // The forces on each point of a mesh, and on each piece
    void on(const BendProblem& given, const Mesh& mesh, const std::vector<glm::dvec2>& moved, std::vector<glm::dvec2>& push, std::vector<glm::dvec2>& parts) const;
    bool at(const glm::dvec2& place, glm::dvec2& speed, double& pressure, double& turns) const;       // of a place in m
    void paths(const glm::dvec2& along, double unit);
};
std::shared_ptr<Breeze> breezeOf(const BendProblem& problem, const Mesh& mesh, const std::vector<glm::dvec2>& moved, glm::dvec2 wind, bool water, int detail, const Breeze* before = nullptr);

struct MaterialPicture {
    MaterialRequest request;
    std::string error;
    std::shared_ptr<const FemSolution> solution;         // what is seen
    std::shared_ptr<const FemSolution> magnetic;         // of the currents that heat it
    std::shared_ptr<const FemMovie> movie;               // when it changes with time. Then "solution" is one moment
    std::shared_ptr<const BendSolution> bent;            // of solids that bend. Then "solution" is what is seen of it
    std::shared_ptr<const BendMovie> bending;
    std::shared_ptr<const Breeze> breeze;                // the wind that pushes them
    double empty = 0;                                    // energy without the insulators, for the impedance of a line. 0: not known
    bool finished = false;                               // if not, the mesh is still changing
    int pieceOf(int id) const { for (size_t i = 0; i < request.pieces.size(); i++) if (request.pieces[i].id == id) return (int)i; return -1; }
};

FemProblem problemOf(const MaterialRequest& request, int study);
BendProblem bendingOf(const MaterialRequest& request);   // without its fields and its heat
void solveBending(const MaterialRequest& request, const MeshRequest& shape, const std::function<void(MaterialPicture)>& send);
std::shared_ptr<Mesh> followed(const BendSolution& s);   // the same mesh, where the air follows the solids that moved
void solveMaterials(const MaterialRequest& request, const std::function<void(MaterialPicture)>& send);

using MaterialSolver = Newest<MaterialRequest, MaterialPicture>;

// What the graphics card draws, see Painting.shader. Each triangle has the values of its corners and of the middles of its sides
struct Painting {
    struct Vertex { glm::vec2 place, inside; glm::vec3 value[2], line[2]; };
    glm::dvec2 center{0};                        // the places are from here
    std::vector<Vertex> vertices;
    std::vector<glm::vec2> mesh;                 // pairs
    bool wire = false;                           // it is always seen
    struct Border { std::vector<glm::dvec2> points; int piece; };
    std::vector<Border> borders;                 // in the graph, of the piece that is over the other one
    double low = 0, high = 1;                    // values of the first and the last color
    bool both = false;                           // the colors have two sides
    bool mean = false;                           // the values cannot be negative
    bool turns = false;                          // a wave: "line" is the imaginary part of the values. See Painting.shader
    bool sum = false;                            // of a wave: also when it cannot be negative, its two parts are added
    double phase = 0;                            // of it. NAN: its strength
    double spacing = 0;                          // between the lines. 0: without them
};
// phase: of the alternating fields, or NAN for the largest value
std::shared_ptr<Painting> paint(const MaterialPicture& picture, int show, bool lines, double phase);
double niceAbove(double v);                      // 1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6 or 8 by a power of 10

#endif // MATERIALS_H
