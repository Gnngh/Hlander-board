#pragma once
// Painted surface regions.
//
// In the app the user paints with the S Pen; in the core a painted region is simply a set of
// triangle indices of the input mesh. These helpers build such sets from rules (used by the
// CLI and tests) and from pen input (brush strokes, tap-fill).

#include <cstdint>
#include <string>
#include <vector>

#include "latticer/bvh.hpp"
#include "latticer/mesh.hpp"

namespace lat {

struct PaintRule {
    enum class Kind { All, Normal, Sphere, Box, Seed };
    Kind kind = Kind::All;
    Vec3 a, b;        // normal / centre / box corners / seed point
    float radius = 0;
    float angleDeg = 0;
};

// Parses: "all", "normal:nx,ny,nz[:angle]", "sphere:x,y,z:r", "box:x0,y0,z0:x1,y1,z1",
//         "seed:x,y,z[:angle]" (tap-fill from the face nearest the point).
bool parsePaintRule(const std::string& text, PaintRule& out, std::string& error);

// Union of the triangles selected by all rules (sorted, unique).
std::vector<uint32_t> selectTriangles(const TriMesh& mesh, const Bvh& bvh,
                                      const std::vector<PaintRule>& rules);

// Tap-fill: grows from `startTri` across edges where neighbouring faces differ by less than
// `maxAngleDeg`, i.e. selects one smooth CAD face.
std::vector<uint32_t> growSmoothRegion(const TriMesh& mesh, uint32_t startTri, float maxAngleDeg);

// Brush: triangles within `radius` of any of the stroke points.
std::vector<uint32_t> brushSelect(const TriMesh& mesh, const std::vector<Vec3>& stroke, float radius);

struct PaintInfo {
    double area = 0;  // mm^2
    Vec3 centroid;    // area-weighted
    Vec3 normal;      // area-weighted average, unit length
};
PaintInfo paintInfo(const TriMesh& mesh, const std::vector<uint32_t>& tris);

}  // namespace lat
