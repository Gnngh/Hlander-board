#pragma once
// Beam engine: an explicit beam graph as a distance field.
//
// Beams are tapered (a sphere of radius ra at a, rb at b, joined by a cone: the exact
// "round cone" distance). Nodes get fillets from a smooth union of the two nearest beams.
// A uniform grid lists, per cell, the beams that can be within `reach` of the cell, so a
// query only tests a handful of beams. Beyond `reach` the field returns a positive lower
// bound, which is all the mesher needs far from the surface.
//
// Used by stochastic lattices (Voronoi, Delaunay) now, and later by surface-mesh (geodesic)
// lattices and boundary closing.

#include <cstdint>
#include <vector>

#include "latticer/math.hpp"

namespace lat {

struct Beam {
    Vec3 a, b;
    float ra = 0.5f, rb = 0.5f;
};

class BeamSet {
public:
    // fillet: node fillet radius as a fraction of the beam radius.
    // reach: distances are exact up to this far from the beam surfaces (mm).
    void build(std::vector<Beam> beams, float fillet, float reach);

    float distance(const Vec3& p) const;

    const std::vector<Beam>& beams() const { return beams_; }
    size_t size() const { return beams_.size(); }
    Box3 bounds() const { return bounds_; }
    size_t memoryBytes() const;
    float maxRadius() const { return maxRadius_; }

private:
    struct Prep {  // per-beam constants of the round-cone distance
        float ax, ay, az, bax, bay, baz;
        float l2, rr, a2, il2, r1, r2, k;
    };
    std::vector<Beam> beams_;
    std::vector<Prep> prep_;
    Box3 bounds_;
    float maxRadius_ = 0, reach_ = 0, fillet_ = 0;
    Vec3 origin_;
    float cell_ = 1, invCell_ = 1;
    int dims_[3] = {0, 0, 0};
    std::vector<uint32_t> start_;  // CSR: beams of cell c are index_[start_[c] .. start_[c+1])
    std::vector<uint32_t> index_;
};

// Exact distance to a round cone (sphere ra at a, sphere rb at b, tangent cone between).
float roundConeDistance(const Vec3& p, const Vec3& a, const Vec3& b, float ra, float rb);

}  // namespace lat
