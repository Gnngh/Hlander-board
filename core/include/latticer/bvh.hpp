#pragma once
// Bounding volume hierarchy over (a subset of) a mesh's triangles.
// Supports closest-point queries and the fast generalized winding number
// (Barill et al. 2018), which tells inside from outside even for meshes with
// small holes, flipped patches or self-intersections.

#include <cstdint>
#include <functional>
#include <vector>

#include "latticer/mesh.hpp"

namespace lat {

struct ClosestHit {
    float dist2 = std::numeric_limits<float>::max();
    uint32_t tri = UINT32_MAX;
    Vec3 point;
    bool found() const { return tri != UINT32_MAX; }
};

class Bvh {
public:
    // Builds over all triangles, or only those listed in `subset`.
    void build(const TriMesh& mesh, const std::vector<uint32_t>* subset = nullptr);

    // Closest point on the mesh within sqrt(maxDist2) of p.
    ClosestHit closest(const Vec3& p, float maxDist2 = std::numeric_limits<float>::max()) const;
    // Same, over the triangles (mesh indices) for which accept() is true.
    ClosestHit closestIf(const Vec3& p, float maxDist2, const std::function<bool(uint32_t)>& accept) const;

    // Generalized winding number: ~1 inside a closed outward-facing mesh, ~0 outside.
    float windingNumber(const Vec3& p) const;

    bool empty() const { return tris_.empty(); }
    Box3 bounds() const { return nodes_.empty() ? Box3{} : nodes_[0].box; }
    const TriMesh& mesh() const { return *mesh_; }
    // Triangle indices covered by this BVH (in BVH order).
    const std::vector<uint32_t>& triangles() const { return tris_; }

private:
    struct Node {
        Box3 box;
        uint32_t a = 0;      // inner: left child; leaf: first entry in tris_
        uint32_t b = 0;      // inner: right child
        uint32_t count = 0;  // leaf: number of triangles; inner: 0
        // Far-field data for the winding number.
        Vec3 areaNormal;     // sum of area-weighted normals
        Vec3 center;         // area-weighted centroid
        float radius = 0;    // radius of a ball around `center` containing the node
    };
    uint32_t buildRecursive(uint32_t first, uint32_t count, std::vector<Vec3>& centroids);
    template <class Accept>
    ClosestHit closestImpl(const Vec3& p, float maxDist2, const Accept& accept) const;
    float windingRecursive(uint32_t node, const Vec3& p) const;

    const TriMesh* mesh_ = nullptr;
    std::vector<uint32_t> tris_;  // triangle indices, reordered
    std::vector<Node> nodes_;
};

// Closest point on triangle (a,b,c) to p (Ericson, Real-Time Collision Detection).
Vec3 closestPointOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c);

}  // namespace lat
