#pragma once
// Sampled distance field of a triangle mesh (the input part, or a painted region).
//
// Two layers:
//  * a fine, sparse "narrow band" of 8x8x8-cell bricks near the surface, storing distances
//    clamped to +-band. Only bricks within `band` of a triangle exist, so memory scales with
//    surface area, not volume.
//  * an optional coarse dense grid covering the whole domain, giving long-range distance for
//    grading (e.g. "depth below the skin" or "distance from the painted face").
//
// Signed fields use the fast generalized winding number for inside/outside, so imperfect
// STLs (small holes, flipped patches) still work.

#include <cstdint>
#include <vector>

#include "latticer/bvh.hpp"
#include "latticer/parallel.hpp"

namespace lat {

struct DistanceFieldParams {
    float voxel = 0.2f;       // fine band spacing (mm)
    float band = 2.0f;        // half-width of the fine band (mm)
    bool isSigned = true;     // negative inside (part) vs unsigned (painted region)
    float coarseVoxel = 0;    // spacing of the coarse grid; 0 disables it
    Box3 domain;              // region the field must cover
    int threads = 0;
};

class DistanceField {
public:
    void build(const Bvh& bvh, const DistanceFieldParams& params, const ProgressFn& progress = {});

    // Distance at p. Within the band: accurate (trilinear). Beyond it: +-band, or the coarse
    // grid's value if one was built. Negative inside for signed fields.
    float sample(const Vec3& p) const;

    // True if every point of `box` is guaranteed outside the solid and beyond the band
    // (signed fields only). Used to skip empty space during meshing.
    bool boxOutside(const Box3& box) const;

    float band() const { return params_.band; }
    float voxel() const { return params_.voxel; }
    bool hasCoarse() const { return !coarse_.empty(); }
    size_t brickCount() const { return data_.size() / kNodes; }
    size_t memoryBytes() const {
        return data_.size() * sizeof(float) + flags_.size() * sizeof(int32_t) +
               coarse_.size() * sizeof(float);
    }

    static constexpr int kCells = 8;                 // cells per brick edge
    static constexpr int kSide = kCells + 1;         // nodes per brick edge
    static constexpr int kNodes = kSide * kSide * kSide;
    static constexpr int32_t kOutside = -1;
    static constexpr int32_t kInside = -2;

private:
    float sampleFine(const Vec3& p, bool& inBand) const;
    float sampleCoarse(const Vec3& p) const;
    size_t brickIndex(int x, int y, int z) const { return (size_t(z) * dims_[1] + y) * dims_[0] + x; }

    DistanceFieldParams params_;
    Vec3 origin_;
    int dims_[3] = {0, 0, 0};       // bricks per axis
    std::vector<int32_t> flags_;     // per brick: >=0 data slot, kOutside, kInside
    std::vector<float> data_;        // kNodes floats per allocated brick
    // Coarse grid.
    Vec3 coarseOrigin_;
    float coarseVoxel_ = 0;
    int cdims_[3] = {0, 0, 0};      // nodes per axis
    std::vector<float> coarse_;
};

}  // namespace lat
