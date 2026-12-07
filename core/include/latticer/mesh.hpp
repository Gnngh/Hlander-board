#pragma once
// Triangle meshes: a plain triangle soup (what STL stores) and an indexed mesh.

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "latticer/math.hpp"

namespace lat {

struct Triangle {
    Vec3 v[3];
    Vec3 normal() const { return normalize(cross(v[1] - v[0], v[2] - v[0])); }
};

using TriangleSoup = std::vector<Triangle>;

struct TriMesh {
    std::vector<Vec3> verts;
    std::vector<std::array<uint32_t, 3>> tris;

    size_t triCount() const { return tris.size(); }
    Triangle triangle(size_t i) const {
        const auto& t = tris[i];
        return {{verts[t[0]], verts[t[1]], verts[t[2]]}};
    }
    // Unit normal of triangle i (zero for degenerate triangles).
    Vec3 faceNormal(size_t i) const;
    // Area-weighted normal (|n| = area).
    Vec3 areaNormal(size_t i) const;
    Vec3 centroid(size_t i) const;
    Box3 bounds() const;
    double area() const;
    // Signed volume via the divergence theorem (positive for outward-facing closed meshes).
    double volume() const;
};

// Merge vertices that share exactly the same position.
TriMesh weld(const TriangleSoup& soup);

// Topology report for a mesh.
struct MeshCheck {
    size_t triangles = 0;
    size_t vertices = 0;
    size_t degenerate = 0;        // zero-area triangles
    size_t boundaryEdges = 0;     // edges used by one triangle only
    size_t nonManifoldEdges = 0;  // edges used by more than two triangles
    size_t misorientedEdges = 0;  // edges whose two triangles disagree on direction
    bool watertight() const {
        return boundaryEdges == 0 && nonManifoldEdges == 0 && misorientedEdges == 0;
    }
};
MeshCheck checkMesh(const TriMesh& mesh);

// Simple primitive generators (for samples and tests). Outward-facing, closed.
TriMesh makeBox(const Vec3& lo, const Vec3& hi);
TriMesh makeSphere(const Vec3& center, float radius, int subdivisions = 4);
TriMesh makeCylinder(const Vec3& baseCenter, float radius, float height, int segments = 64);
// An L-shaped bracket with a hole-free web: handy realistic-ish test part.
TriMesh makeBracket(float size);

}  // namespace lat
