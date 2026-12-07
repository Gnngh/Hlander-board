#pragma once
// Stochastic lattices: seeds, 3D Voronoi cells and the fields built from them.
//
//  * Seeds: Poisson-disk sampling with a *spatially varying* spacing, so cell size can be
//    toned (dense at a painted sole, open further away). Deterministic for a given seed.
//  * Voronoi cells: each seed's cell is a box clipped by the bisector planes of its nearest
//    neighbours, until no farther seed can cut it. Cells are independent (parallel). A
//    Voronoi edge is identified by the three seeds whose cells meet there, and emitted once,
//    by the cell of the smallest seed; Delaunay edges are the seed pairs that share a face.
//  * Wall field: distance to the nearest bisector wall, from per-cell candidate lists, for
//    closed-cell foam and perforated plates.

#include <algorithm>
#include <cstdint>
#include <functional>
#include <vector>

#include "latticer/math.hpp"
#include "latticer/mesh.hpp"

namespace lat {

struct SeedParams {
    Box3 domain;
    std::function<float(const Vec3&)> spacing;  // local cell size (mm)
    float minSpacing = 1, maxSpacing = 1;       // bounds of spacing()
    std::function<bool(const Vec3&)> keep;      // optional: only place seeds where true
    uint32_t randomSeed = 1;
    size_t maxSeeds = 4000000;
};
std::vector<Vec3> poissonSeeds(const SeedParams& params);

struct VoronoiEdge {
    Vec3 a, b;
    uint32_t s[3];  // seeds whose cells share this edge (ascending)
};

struct SurfaceEdge {
    Vec3 a, b;
    // Into the part: moving by r * inward puts a point r below the surface. The unit facet
    // normal, or for an edge where two mirror planes meet, (n1 + n2) / (1 + n1.n2).
    Vec3 inward;
    Vec3 n1, n2;  // unit normals of the mirror plane(s) the edge lies on, into the part (n2 = n1 if one)
};

struct VoronoiDiagram {
    std::vector<VoronoiEdge> edges;                  // edges inside the domain box
    std::vector<std::pair<uint32_t, uint32_t>> pairs;  // Delaunay edges (seeds sharing a face)
    std::vector<double> cellVolume;                  // per seed, clipped to the domain box
    std::vector<SurfaceEdge> surfaceEdges;           // with mirrored seeds: the pattern on the surface
    size_t degenerateCuts = 0;                       // clips that could not be applied (expect 0)
};

// Mirrored seeds (optional): seeds [0, interior) are inside the part, the rest are mirror
// images across the surface; owner[m - interior] is the interior seed mirror m belongs to (a
// seed near an edge or in a thin wall has one mirror per face). Then only interior cells are
// built, edges on a mirror plane (they lie *on* the surface) are left out of `edges`/`pairs`
// (pairs of a seed and its own mirror are kept, as anchors), and the cells' faces on their
// mirror planes give `surfaceEdges`: the Voronoi pattern traced on the surface.
struct MirrorInfo {
    size_t interior = 0;
    std::vector<uint32_t> owner;
    // The interior seed i stands for (itself, or the owner of a mirror).
    int64_t family(int64_t i) const {
        return i >= 0 && size_t(i) >= interior && size_t(i) - interior < owner.size() ? owner[size_t(i) - interior] : i;
    }
};
VoronoiDiagram computeVoronoi(const std::vector<Vec3>& seeds, const Box3& domain, int threads = 0,
                              const MirrorInfo* mirror = nullptr);

// The Voronoi diagram of `seeds` traced on a closed surface (the restricted Voronoi diagram's
// curves): where the nearest seed changes. Exact up to the mesh resolution on any shape (curved
// panels, thin walls, rods), and consistent with the 3D diagram: a Voronoi edge that crosses
// the surface does so at a junction of the trace. The mesh is refined until no edge is longer
// than `maxEdge`, so cells smaller than a facet still show; each curve between junctions is
// simplified to within `simplify`.
struct TraceCurve {
    std::vector<Vec3> points;   // on the surface
    std::vector<Vec3> normals;  // outward unit surface normals at the points
    bool closed = false;        // a loop (last point joins the first)
};
struct SurfaceTraceParams {
    float maxEdge = 1;
    float simplify = 0.05f;
    // Distances are measured after this linear map (e.g. the support-free build frame with the
    // vertical squashed); seeds are given already mapped. Identity if empty.
    std::function<Vec3(const Vec3&)> metric;
    // Also trace the part's sharp edges (faces meeting at more than this angle; 0 = none):
    // borders where a net meets a rim. Pieces shorter than creaseMinLength are left out.
    float creaseDeg = 0;
    float creaseMinLength = 0;
    float creaseSimplify = 0;  // tolerance for crease lines (they zig-zag along facets); <=0 = simplify
};
struct SurfaceTrace {
    std::vector<TraceCurve> curves;
    std::vector<TraceCurve> creases;  // sharp edges (creaseDeg > 0)
    size_t junctions = 0;      // points where three cells meet on the surface
    size_t refinedTriangles = 0;
};
SurfaceTrace traceVoronoiOnSurface(const TriMesh& mesh, const std::vector<Vec3>& seeds,
                                   const SurfaceTraceParams& params, int threads = 0);

// Pointed-cell gauge for Voronoi walls that print without supports. The "distance" from a
// seed to a point at height h above it (along `up`) and rho across is
//     t = max(h + k rho, -h + eps rho),   k = 2 roofSlope + eps
// a tall cone over a nearly flat base. Where two cells meet side by side the wall is vertical;
// where a cell meets one above it, its roof is a pointed cone at least roofSlope steep (rise
// per run). So every cell ceiling is a gothic arch, steep enough to build on.
//
// A seed in the middle of a thin, near-vertical wall measures rho only along the wall
// (`PlateAxis`), so its cell is the same through the wall's thickness: holes go straight
// through it as prisms with gothic tops, instead of cones around the seed.
struct PlateAxis {
    Vec3 across;             // horizontal unit vector in the wall
    Vec3 through;            // wall normal divided by the length of its horizontal part
    float halfWidth = -1;    // |v . through| below this is inside the wall; < 0: not a wall seed
    bool on() const { return halfWidth >= 0; }
};

struct ConeGauge {
    Vec3 up{0, 0, 1};
    float roofSlope = 0;  // tan(minimum ceiling angle); 0 = ordinary (Euclidean) cells
    float eps = 0.1f;
    bool on() const { return roofSlope > 0; }
    float k() const { return 2 * roofSlope + eps; }
    // t as the largest of four planes through the point: h + k rho, h - k rho, -h + eps rho,
    // -h - eps rho, rho taken along its own gradient (so the "minus" planes, smaller here,
    // model the crease where rho turns over on the seed's axis).
    struct Pieces {
        float v[4];
        Vec3 g[4];  // gradients with respect to the point
        float t() const { return std::max(v[0], v[2]); }
    };
    Pieces eval(const Vec3& v, const PlateAxis* plate = nullptr) const;
    float t(const Vec3& v, const PlateAxis* plate = nullptr) const;  // just the value
    float lipschitz(float throughScale = 1) const;  // max |grad t| (throughScale: max |through|)
    float minRatio() const;                         // min t / sqrt(h^2 + rho^2)
};

// Nearest-wall distance field over a seed set. Give it the interior seeds only: inside the
// part a mirror is never nearer than its owner, so mirrors add no walls there, only planes
// touching the surface that would thicken the walls next to it.
class SeedSet {
public:
    // cutoff: the wall distance is exact up to this value (larger values are lower bounds;
    // with a cone gauge, a first-order estimate of the distance to the curved walls).
    // plates: per seed (or empty), the thin wall a seed sits in (cone gauge only).
    void build(std::vector<Vec3> seeds, const Box3& domain, float cutoff, int threads = 0,
               const ConeGauge& gauge = {}, std::vector<PlateAxis> plates = {});
    float wallDistance(const Vec3& p) const;
    const std::vector<Vec3>& seeds() const { return seeds_; }
    size_t memoryBytes() const;
    size_t candidates() const { return start_.empty() ? 0 : index_.size(); }

private:
    ConeGauge::Pieces gaugeOf(const Vec3& p, uint32_t i) const {
        return gauge_.eval(p - seeds_[i], plates_.empty() || !plates_[i].on() ? nullptr : &plates_[i]);
    }
    float gaugeT(const Vec3& p, uint32_t i) const {
        return gauge_.t(p - seeds_[i], plates_.empty() || !plates_[i].on() ? nullptr : &plates_[i]);
    }
    std::vector<Vec3> seeds_;
    std::vector<PlateAxis> plates_;
    ConeGauge gauge_;
    float lip_ = 1;    // Lipschitz constant of the gauge over all seeds
    float prune_ = 0;  // gauge planes this far below t cannot bring a wall within the cutoff
    Vec3 origin_;
    float cell_ = 1, invCell_ = 1, cutoff_ = 1;
    int dims_[3] = {0, 0, 0};
    std::vector<uint32_t> start_, index_;  // CSR candidate lists per grid cell
};

}  // namespace lat
