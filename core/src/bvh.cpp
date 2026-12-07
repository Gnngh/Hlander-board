#include "latticer/bvh.hpp"

#include <algorithm>
#include <numeric>

namespace lat {

void Bvh::build(const TriMesh& mesh, const std::vector<uint32_t>* subset) {
    mesh_ = &mesh;
    nodes_.clear();
    if (subset) {
        tris_ = *subset;
    } else {
        tris_.resize(mesh.triCount());
        std::iota(tris_.begin(), tris_.end(), 0u);
    }
    if (tris_.empty()) return;
    std::vector<Vec3> centroids(tris_.size());
    for (size_t i = 0; i < tris_.size(); ++i) centroids[i] = mesh.centroid(tris_[i]);
    nodes_.reserve(tris_.size() * 2);
    buildRecursive(0, uint32_t(tris_.size()), centroids);
}

uint32_t Bvh::buildRecursive(uint32_t first, uint32_t count, std::vector<Vec3>& centroids) {
    const uint32_t index = uint32_t(nodes_.size());
    nodes_.emplace_back();
    Node node;
    Box3 cbox;
    Vec3d an, ac;
    double totalArea = 0;
    for (uint32_t i = first; i < first + count; ++i) {
        const auto& t = mesh_->tris[tris_[i]];
        for (int k = 0; k < 3; ++k) node.box.expand(mesh_->verts[t[k]]);
        cbox.expand(centroids[i]);
        Vec3 n = mesh_->areaNormal(tris_[i]);
        double a = length(n);
        an += Vec3d(n);
        ac += Vec3d(centroids[i]) * a;
        totalArea += a;
    }
    node.areaNormal = an.toFloat();
    node.center = totalArea > 0 ? (ac * (1.0 / totalArea)).toFloat() : node.box.center();
    float r2 = 0;
    for (uint32_t i = first; i < first + count; ++i) {
        const auto& t = mesh_->tris[tris_[i]];
        for (int k = 0; k < 3; ++k) r2 = std::max(r2, length2(mesh_->verts[t[k]] - node.center));
    }
    node.radius = std::sqrt(r2);

    if (count <= 4) {
        node.a = first;
        node.count = count;
        nodes_[index] = node;
        return index;
    }
    const int axis = cbox.longestAxis();
    const uint32_t half = count / 2;
    // Sort the (tri, centroid) pairs of this range around the median along `axis`.
    std::vector<uint32_t> order(count);
    std::iota(order.begin(), order.end(), 0u);
    std::nth_element(order.begin(), order.begin() + half, order.end(), [&](uint32_t x, uint32_t y) {
        return centroids[first + x][axis] < centroids[first + y][axis];
    });
    std::vector<uint32_t> t2(count);
    std::vector<Vec3> c2(count);
    for (uint32_t i = 0; i < count; ++i) {
        t2[i] = tris_[first + order[i]];
        c2[i] = centroids[first + order[i]];
    }
    std::copy(t2.begin(), t2.end(), tris_.begin() + first);
    std::copy(c2.begin(), c2.end(), centroids.begin() + first);

    node.count = 0;
    node.a = buildRecursive(first, half, centroids);
    node.b = buildRecursive(first + half, count - half, centroids);
    nodes_[index] = node;
    return index;
}

Vec3 closestPointOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const float d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    const Vec3 bp = p - b;
    const float d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + ab * (d1 / (d1 - d3));
    const Vec3 cp = p - c;
    const float d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + ac * (d2 / (d2 - d6));
    const float va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    const float denom = 1.0f / (va + vb + vc);
    return a + ab * (vb * denom) + ac * (vc * denom);
}

ClosestHit Bvh::closest(const Vec3& p, float maxDist2) const {
    return closestImpl(p, maxDist2, [](uint32_t) { return true; });
}

ClosestHit Bvh::closestIf(const Vec3& p, float maxDist2, const std::function<bool(uint32_t)>& accept) const {
    return closestImpl(p, maxDist2, accept);
}

template <class Accept>
ClosestHit Bvh::closestImpl(const Vec3& p, float maxDist2, const Accept& accept) const {
    ClosestHit best;
    best.dist2 = maxDist2;
    if (nodes_.empty()) return best;
    uint32_t stack[128];
    int sp = 0;
    stack[sp++] = 0;
    while (sp > 0) {
        const Node& n = nodes_[stack[--sp]];
        if (n.box.distance2(p) > best.dist2) continue;
        if (n.count > 0) {
            for (uint32_t i = n.a; i < n.a + n.count; ++i) {
                if (!accept(tris_[i])) continue;
                const auto& t = mesh_->tris[tris_[i]];
                Vec3 q = closestPointOnTriangle(p, mesh_->verts[t[0]], mesh_->verts[t[1]],
                                                mesh_->verts[t[2]]);
                float d2 = length2(q - p);
                if (d2 <= best.dist2) {
                    best.dist2 = d2;
                    best.tri = tris_[i];
                    best.point = q;
                }
            }
        } else {
            float da = nodes_[n.a].box.distance2(p), db = nodes_[n.b].box.distance2(p);
            // Push the farther child first so the nearer one is visited first.
            if (da < db) {
                if (db <= best.dist2) stack[sp++] = n.b;
                if (da <= best.dist2) stack[sp++] = n.a;
            } else {
                if (da <= best.dist2) stack[sp++] = n.a;
                if (db <= best.dist2) stack[sp++] = n.b;
            }
        }
    }
    return best;
}

namespace {

// Solid angle of triangle (a,b,c) seen from the origin, divided by 4*pi (Van Oosterom & Strackee).
float triangleWinding(const Vec3& a, const Vec3& b, const Vec3& c) {
    const double la = length(a), lb = length(b), lc = length(c);
    const double det = dot(Vec3d(a), cross(Vec3d(b), Vec3d(c)));
    const double den = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
    return float(std::atan2(det, den) * 2.0 / (4.0 * 3.14159265358979323846));
}

}  // namespace

float Bvh::windingNumber(const Vec3& p) const {
    if (nodes_.empty()) return 0;
    return windingRecursive(0, p);
}

float Bvh::windingRecursive(uint32_t index, const Vec3& p) const {
    const Node& n = nodes_[index];
    if (n.count > 0) {
        float w = 0;
        for (uint32_t i = n.a; i < n.a + n.count; ++i) {
            const auto& t = mesh_->tris[tris_[i]];
            w += triangleWinding(mesh_->verts[t[0]] - p, mesh_->verts[t[1]] - p,
                                 mesh_->verts[t[2]] - p);
        }
        return w;
    }
    const Vec3 d = n.center - p;
    const float dist = length(d);
    constexpr float kBeta = 2.0f;  // accuracy/speed trade-off of the far-field approximation
    if (dist > kBeta * n.radius) {
        return dot(n.areaNormal, d) / (4.0f * kPi * dist * dist * dist);
    }
    return windingRecursive(n.a, p) + windingRecursive(n.b, p);
}

}  // namespace lat
