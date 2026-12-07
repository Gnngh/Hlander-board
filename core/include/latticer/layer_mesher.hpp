#pragma once
// Layer-by-layer meshing along the build direction, with support analysis and the
// overhang guard.
//
// The grid is aligned with the build direction (the app's build arrow), so every grid layer
// is a printer layer. Only two layers are in memory at a time.
//
//  * Support analysis: a solid point in layer k is supported if layer k-1 has material within
//    the overhang reach r = h / tan(limit). The test interpolates layer k-1 at sub-voxel
//    accuracy. It catches shallow overhangs *and* mid-air starts (dangling stubs, island tips)
//    that a surface-angle check misses.
//  * Overhang guard (two passes). Pass A sweeps the raw design bottom-up and gives every
//    unsupported point a straight gusset to the highest material inside its downward cone
//    (slope = guard angle, steeper than the limit). The cone search propagates "landing points"
//    up through the layers, so it finds a beam that is coming towards the point several
//    layers down instead of chasing the nearest one. Flat ceilings grow cones onto the beam
//    tops; dangling stubs get a strut to a beam. Gussets never leave the part (clipped ones
//    are left out and reported). Pass B meshes design + gussets and re-checks every layer,
//    so the reported leftovers are measured on the final geometry.

#include "latticer/mesher.hpp"

namespace lat {

struct SupportParams {
    bool analyze = true;
    bool guard = false;
    float overhangDeg = 45;      // limit for the analysis
    float guardDeg = 50;         // angle the guard builds at (steeper than the limit)
    float guardRadius = 0;       // gusset line radius (mm); 0 = 0.8 voxel
    float plateZ = 0;            // build-plate height in the build frame
    const DistanceField* part = nullptr;  // keeps guard material inside the part; classifies leftovers
};

struct SupportStats {
    double unsupportedArea = 0;   // mm^2 (projected) of the design with nothing within reach below
    // Measured on the final output (after the guard, if on):
    double residualInterior = 0;  // mm^2 unsupported inside the part
    double residualExterior = 0;  // mm^2 on the part's own outer surface (an orientation issue)
    double addedVolume = 0;       // mm^3 of material added by the guard
    uint64_t gussets = 0;
    uint64_t layers = 0;
};

struct LayerMeshParams {
    Frame frame;          // build frame: axisZ = build direction ("up")
    Box3 localDomain;     // meshing region in build-frame coordinates
    float voxel = 0.1f;   // grid spacing = layer spacing (mm)
    int threads = 0;
    SupportParams support;
};

MeshStats meshFieldLayered(const Program& program, const FieldContext& ctx,
                           const LayerMeshParams& params, const TriangleSink& sink,
                           SupportStats* supportStats = nullptr, const ChunkSkip& skipWorldBox = {},
                           const ProgressFn& progress = {});

// Build frame for a build direction: identity when up is +Z.
Frame buildFrame(const Vec3& up);

}  // namespace lat
