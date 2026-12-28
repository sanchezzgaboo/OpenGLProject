#ifndef MESH_H
#define MESH_H

#include <glm/glm.hpp>

#include <array>
#include <functional>
#include <memory>
#include <string>
#include <vector>

// Triangles that follow the borders of any shape in the plane.
//
// The borders are found in a grid as in "Dual contouring of Hermite data" (Ju and others, 2002): each cell where the material
// changes has one point, at the corner that the borders make there. So two regions that touch share their points, and the corners
// are not cut. Then the triangles are the ones of Delaunay, with points added until none is thin (Ruppert, 1995).

struct MeshRegion {
    // One value for each point. It is inside where all of them are below 0
    using Side = std::function<void(const double* x, const double* y, int n, double* out)>;
    std::vector<Side> sides;
};

struct MeshRequest {
    std::vector<MeshRegion> regions;             // the last ones are over the first ones
    bool half = false;                           // only x > 0, for what turns around the axis y
    double detail = 1;                           // 2: sides of half the length
    double most = 0;                             // farthest place where a region is searched. 0: automatic
    std::vector<double> sides;                   // longest side in each region, and at the end in the air. Empty: automatic
    double space = 0;                            // least distance from the regions to the end of the space
    double margin = 1.5;                         // radius of the space, compared with the one of the regions
};

struct Mesh {
    static constexpr int AIR = -1;
    struct Triangle { int v[6]; int region; };   // corners, and the middle of the side in front of each one
    struct Side { int a, b, middle; };
    std::vector<glm::dvec2> points;
    int corners = 0;                             // the first points. The others are in the middle of the sides
    std::vector<Triangle> triangles;
    std::vector<Side> rim;                       // the end of the space: a circle around center
    std::vector<int> axis;                       // points with x = 0, when it is half
    struct Border { Side side; int left, right; };   // between two materials. left: at the left side from a to b
    std::vector<Border> borders;
    glm::dvec2 center{0};
    double radius = 1;
    std::vector<char> cut;                       // for each region, 1 when it does not end inside of the space
    std::vector<char> empty;                     // for each region, 1 when it has no triangles
};

class Mesher {
public:
    explicit Mesher(MeshRequest request);
    ~Mesher();
    const Mesh& mesh() const;
    void refine(const std::vector<char>& triangles);     // the ones that are not 0 get smaller
    const std::string& error() const;

private:
    struct Work;
    std::unique_ptr<Work> work_;
};

#endif // MESH_H
