#include "latticer/mesh.hpp"

#include <cstring>
#include <unordered_map>

namespace lat {

Vec3 TriMesh::areaNormal(size_t i) const {
    const auto& t = tris[i];
    return cross(verts[t[1]] - verts[t[0]], verts[t[2]] - verts[t[0]]) * 0.5f;
}

Vec3 TriMesh::faceNormal(size_t i) const { return normalize(areaNormal(i)); }

Vec3 TriMesh::centroid(size_t i) const {
    const auto& t = tris[i];
    return (verts[t[0]] + verts[t[1]] + verts[t[2]]) / 3.0f;
}

Box3 TriMesh::bounds() const {
    Box3 b;
    for (const auto& v : verts) b.expand(v);
    return b;
}

double TriMesh::area() const {
    double a = 0;
    for (const auto& t : tris) {
        Vec3d e1 = Vec3d(verts[t[1]]) - Vec3d(verts[t[0]]);
        Vec3d e2 = Vec3d(verts[t[2]]) - Vec3d(verts[t[0]]);
        Vec3d c = cross(e1, e2);
        a += 0.5 * std::sqrt(dot(c, c));
    }
    return a;
}

double TriMesh::volume() const {
    double v = 0;
    for (const auto& t : tris) {
        v += dot(Vec3d(verts[t[0]]), cross(Vec3d(verts[t[1]]), Vec3d(verts[t[2]])));
    }
    return v / 6.0;
}

namespace {

struct PosKey {
    uint32_t x, y, z;
    bool operator==(const PosKey& o) const { return x == o.x && y == o.y && z == o.z; }
};
struct PosKeyHash {
    size_t operator()(const PosKey& k) const {
        uint64_t h = k.x * 0x9E3779B97F4A7C15ull;
        h ^= (k.y + 0x7F4A7C15ull + (h << 6) + (h >> 2)) * 0xBF58476D1CE4E5B9ull;
        h ^= (k.z + 0x94D049BBull + (h << 6) + (h >> 2)) * 0x94D049BB133111EBull;
        return size_t(h ^ (h >> 31));
    }
};
uint32_t floatBits(float f) {
    if (f == 0.0f) f = 0.0f;  // fold -0 into +0
    uint32_t u;
    std::memcpy(&u, &f, 4);
    return u;
}

}  // namespace

TriMesh weld(const TriangleSoup& soup) {
    TriMesh m;
    std::unordered_map<PosKey, uint32_t, PosKeyHash> map;
    map.reserve(soup.size() * 2);
    m.tris.reserve(soup.size());
    for (const auto& t : soup) {
        std::array<uint32_t, 3> idx{};
        for (int k = 0; k < 3; ++k) {
            PosKey key{floatBits(t.v[k].x), floatBits(t.v[k].y), floatBits(t.v[k].z)};
            auto [it, inserted] = map.emplace(key, uint32_t(m.verts.size()));
            if (inserted) m.verts.push_back(t.v[k]);
            idx[k] = it->second;
        }
        m.tris.push_back(idx);
    }
    return m;
}

MeshCheck checkMesh(const TriMesh& mesh) {
    MeshCheck r;
    r.triangles = mesh.tris.size();
    r.vertices = mesh.verts.size();
    struct Count { uint32_t fwd = 0, bwd = 0; };
    std::unordered_map<uint64_t, Count> edges;
    edges.reserve(mesh.tris.size() * 2);
    for (size_t i = 0; i < mesh.tris.size(); ++i) {
        const auto& t = mesh.tris[i];
        if (t[0] == t[1] || t[1] == t[2] || t[0] == t[2] || length2(mesh.areaNormal(i)) == 0.0f)
            ++r.degenerate;
        for (int k = 0; k < 3; ++k) {
            uint32_t a = t[k], b = t[(k + 1) % 3];
            if (a == b) continue;
            uint64_t key = (uint64_t(std::min(a, b)) << 32) | std::max(a, b);
            auto& c = edges[key];
            (a < b ? c.fwd : c.bwd)++;
        }
    }
    for (const auto& [key, c] : edges) {
        uint32_t total = c.fwd + c.bwd;
        if (total == 1) ++r.boundaryEdges;
        else if (total > 2) ++r.nonManifoldEdges;
        else if (c.fwd != 1) ++r.misorientedEdges;
    }
    return r;
}

// ---------------------------------------------------------------------------------------------
// Primitives

namespace {

// Adds a triangle, flipping it if needed so its normal points away from `inside`.
void addOutward(TriMesh& m, uint32_t a, uint32_t b, uint32_t c, const Vec3& inside) {
    Vec3 n = cross(m.verts[b] - m.verts[a], m.verts[c] - m.verts[a]);
    Vec3 cen = (m.verts[a] + m.verts[b] + m.verts[c]) / 3.0f;
    if (dot(n, cen - inside) < 0) std::swap(b, c);
    m.tris.push_back({a, b, c});
}

}  // namespace

TriMesh makeBox(const Vec3& lo, const Vec3& hi) {
    TriMesh m;
    for (int i = 0; i < 8; ++i)
        m.verts.push_back({(i & 1) ? hi.x : lo.x, (i & 2) ? hi.y : lo.y, (i & 4) ? hi.z : lo.z});
    const int quads[6][4] = {{0, 2, 6, 4}, {1, 3, 7, 5}, {0, 1, 5, 4},
                             {2, 3, 7, 6}, {0, 1, 3, 2}, {4, 5, 7, 6}};
    Vec3 c = (lo + hi) * 0.5f;
    for (const auto& q : quads) {
        addOutward(m, q[0], q[1], q[2], c);
        addOutward(m, q[0], q[2], q[3], c);
    }
    return m;
}

TriMesh makeSphere(const Vec3& center, float radius, int subdivisions) {
    const float t = (1.0f + std::sqrt(5.0f)) / 2.0f;
    std::vector<Vec3> v = {{-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0},
                           {0, -1, t}, {0, 1, t}, {0, -1, -t}, {0, 1, -t},
                           {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1}};
    std::vector<std::array<uint32_t, 3>> f = {
        {0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
        {11, 10, 2}, {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8},
        {3, 8, 9}, {4, 9, 5}, {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}};
    for (auto& p : v) p = normalize(p);
    for (int s = 0; s < subdivisions; ++s) {
        std::unordered_map<uint64_t, uint32_t> mid;
        auto midpoint = [&](uint32_t a, uint32_t b) {
            uint64_t key = (uint64_t(std::min(a, b)) << 32) | std::max(a, b);
            auto it = mid.find(key);
            if (it != mid.end()) return it->second;
            v.push_back(normalize((v[a] + v[b]) * 0.5f));
            return mid[key] = uint32_t(v.size() - 1);
        };
        std::vector<std::array<uint32_t, 3>> nf;
        for (auto& tri : f) {
            uint32_t a = midpoint(tri[0], tri[1]), b = midpoint(tri[1], tri[2]),
                     c = midpoint(tri[2], tri[0]);
            nf.push_back({tri[0], a, c});
            nf.push_back({tri[1], b, a});
            nf.push_back({tri[2], c, b});
            nf.push_back({a, b, c});
        }
        f.swap(nf);
    }
    TriMesh m;
    for (auto& p : v) m.verts.push_back(center + p * radius);
    for (auto& tri : f) addOutward(m, tri[0], tri[1], tri[2], center);
    return m;
}

TriMesh makeCylinder(const Vec3& base, float radius, float height, int segments) {
    TriMesh m;
    Vec3 inside = base + Vec3{0, 0, height * 0.5f};
    for (int i = 0; i < segments; ++i) {
        float a = 2.0f * kPi * float(i) / float(segments);
        Vec3 p = base + Vec3{radius * std::cos(a), radius * std::sin(a), 0};
        m.verts.push_back(p);
        m.verts.push_back(p + Vec3{0, 0, height});
    }
    uint32_t cb = uint32_t(m.verts.size());
    m.verts.push_back(base);
    m.verts.push_back(base + Vec3{0, 0, height});
    for (int i = 0; i < segments; ++i) {
        uint32_t j = (i + 1) % segments;
        uint32_t a0 = 2 * i, a1 = 2 * i + 1, b0 = 2 * j, b1 = 2 * j + 1;
        addOutward(m, a0, b0, b1, inside);
        addOutward(m, a0, b1, a1, inside);
        addOutward(m, cb, a0, b0, inside);
        addOutward(m, cb + 1, a1, b1, inside);
    }
    return m;
}

TriMesh makeBracket(float s) {
    // L-shaped profile in XY, extruded along Z. Profile is CCW seen from +Z.
    const float t = s * 0.3f, depth = s * 0.6f;
    const std::vector<Vec3> poly = {{0, 0, 0}, {s, 0, 0}, {s, t, 0}, {t, t, 0}, {t, s, 0}, {0, s, 0}};
    TriMesh m;
    const uint32_t n = uint32_t(poly.size());
    for (const auto& p : poly) m.verts.push_back(p);
    for (const auto& p : poly) m.verts.push_back(p + Vec3{0, 0, depth});
    for (uint32_t i = 0; i < n; ++i) {
        uint32_t j = (i + 1) % n;
        m.tris.push_back({i, j, j + n});
        m.tris.push_back({i, j + n, i + n});
    }
    // Caps: fan from vertex 0 (the profile is star-shaped around it).
    for (uint32_t i = 1; i + 1 < n; ++i) {
        m.tris.push_back({n, i + n, i + 1 + n});  // top, +Z
        m.tris.push_back({0, i + 1, i});          // bottom, -Z
    }
    return m;
}

}  // namespace lat
