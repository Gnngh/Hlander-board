#pragma once
// Chunked, streamed iso-surface extraction (marching cubes).
//
// The marching-cubes table is generated at start-up with a single face-ambiguity rule that
// depends only on the four corners of a cube face. Neighbouring cells therefore always agree,
// so the output is crack-free, closed and 2-manifold. Vertices on shared grid edges are
// computed from the edge's canonical orientation, so chunks produce bit-identical positions
// and a plain triangle soup (binary STL) stays watertight without any welding.

#include <array>
#include <cstdint>
#include <functional>
#include <vector>

#include "latticer/field.hpp"
#include "latticer/mesh.hpp"
#include "latticer/parallel.hpp"

namespace lat {

struct MeshParams {
    Box3 domain;           // region to mesh; the surface is closed at the domain boundary
    float voxel = 0.1f;    // grid spacing (mm)
    int chunkCells = 48;   // chunk edge length in cells
    int threads = 0;
};

struct MeshStats {
    uint64_t triangles = 0;
    double volume = 0;     // enclosed volume of the output (mm^3)
    double area = 0;       // surface area (mm^2)
    Box3 bounds;
    uint64_t gridNodes = 0;
    uint64_t chunks = 0, chunksSkipped = 0;
};

// Receives finished triangles. Calls are serialised (never concurrent).
using TriangleSink = std::function<void(const Triangle* tris, size_t count)>;
// Returns true if the field is known to be positive (empty) everywhere in the box.
using ChunkSkip = std::function<bool(const Box3& box)>;

MeshStats meshField(const Program& program, const FieldContext& ctx, const MeshParams& params,
                    const TriangleSink& sink, const ChunkSkip& skip = {},
                    const ProgressFn& progress = {});

// Convenience: mesh into memory (for tests and small parts).
TriangleSoup meshFieldToSoup(const Program& program, const FieldContext& ctx,
                             const MeshParams& params, MeshStats* stats = nullptr);

// The generated case table: for each of the 256 corner masks, a list of triangles given as
// cube-edge indices (0..11). Exposed for tests.
struct McTable {
    std::array<std::vector<std::array<uint8_t, 3>>, 256> tris;
    std::array<std::array<uint8_t, 2>, 12> edgeCorners;  // corner indices (low, high)
    std::array<uint8_t, 12> edgeAxis;
};
const McTable& marchingCubesTable();

}  // namespace lat
