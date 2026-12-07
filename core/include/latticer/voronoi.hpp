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

#include <cstdint>
#include <functional>
#include <vector>

#include "latticer/math.hpp"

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

// Nearest-wall distance field over a seed set. Give it the interior seeds only: inside the
// part a mirror is never nearer than its owner, so mirrors add no walls there, only planes
// touching the surface that would thicken the walls next to it.
class SeedSet {
public:
    // cutoff: the wall distance is exact up to this value (larger values are lower bounds).
    void build(std::vector<Vec3> seeds, const Box3& domain, float cutoff, int threads = 0);
    float wallDistance(const Vec3& p) const;
    const std::vector<Vec3>& seeds() const { return seeds_; }
    size_t memoryBytes() const;

private:
    std::vector<Vec3> seeds_;
    Vec3 origin_;
    float cell_ = 1, invCell_ = 1, cutoff_ = 1;
    int dims_[3] = {0, 0, 0};
    std::vector<uint32_t> start_, index_;  // CSR candidate lists per grid cell
};

}  // namespace lat
