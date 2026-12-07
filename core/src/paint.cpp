#include "latticer/paint.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <unordered_map>

namespace lat {

namespace {

std::vector<std::string> split(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::string cur;
    std::istringstream in(s);
    while (std::getline(in, cur, sep)) out.push_back(cur);
    return out;
}

bool parseFloat(const std::string& s, float& v) {
    try {
        size_t pos;
        v = std::stof(s, &pos);
        return pos == s.size();
    } catch (...) {
        return false;
    }
}

bool parseVec(const std::string& s, Vec3& v) {
    auto p = split(s, ',');
    return p.size() == 3 && parseFloat(p[0], v.x) && parseFloat(p[1], v.y) && parseFloat(p[2], v.z);
}

}  // namespace

bool parsePaintRule(const std::string& text, PaintRule& r, std::string& error) {
    auto parts = split(text, ':');
    if (parts.empty()) { error = "empty paint rule"; return false; }
    const std::string& kind = parts[0];
    auto fail = [&](const char* usage) { error = "bad paint rule '" + text + "', expected " + usage; return false; };
    if (kind == "all") {
        r.kind = PaintRule::Kind::All;
        return true;
    }
    if (kind == "normal") {
        r.kind = PaintRule::Kind::Normal;
        r.angleDeg = 10;
        if (parts.size() < 2 || parts.size() > 3 || !parseVec(parts[1], r.a) ||
            (parts.size() == 3 && !parseFloat(parts[2], r.angleDeg)) || length(r.a) == 0)
            return fail("normal:nx,ny,nz[:angleDeg]");
        r.a = normalize(r.a);
        return true;
    }
    if (kind == "sphere") {
        r.kind = PaintRule::Kind::Sphere;
        if (parts.size() != 3 || !parseVec(parts[1], r.a) || !parseFloat(parts[2], r.radius))
            return fail("sphere:x,y,z:radius");
        return true;
    }
    if (kind == "box") {
        r.kind = PaintRule::Kind::Box;
        if (parts.size() != 3 || !parseVec(parts[1], r.a) || !parseVec(parts[2], r.b))
            return fail("box:x0,y0,z0:x1,y1,z1");
        return true;
    }
    if (kind == "seed") {
        r.kind = PaintRule::Kind::Seed;
        r.angleDeg = 20;
        if (parts.size() < 2 || parts.size() > 3 || !parseVec(parts[1], r.a) ||
            (parts.size() == 3 && !parseFloat(parts[2], r.angleDeg)))
            return fail("seed:x,y,z[:angleDeg]");
        return true;
    }
    error = "unknown paint rule '" + kind + "' (use all, normal, sphere, box, seed)";
    return false;
}

std::vector<uint32_t> growSmoothRegion(const TriMesh& mesh, uint32_t startTri, float maxAngleDeg) {
    std::unordered_map<uint64_t, std::vector<uint32_t>> edgeTris;
    edgeTris.reserve(mesh.triCount() * 2);
    for (uint32_t i = 0; i < mesh.triCount(); ++i)
        for (int k = 0; k < 3; ++k) {
            uint32_t a = mesh.tris[i][k], b = mesh.tris[i][(k + 1) % 3];
            edgeTris[(uint64_t(std::min(a, b)) << 32) | std::max(a, b)].push_back(i);
        }
    const float cosMax = std::cos(maxAngleDeg * kPi / 180.0f);
    std::vector<uint8_t> seen(mesh.triCount(), 0);
    std::vector<uint32_t> out, stack{startTri};
    seen[startTri] = 1;
    while (!stack.empty()) {
        uint32_t t = stack.back();
        stack.pop_back();
        out.push_back(t);
        const Vec3 n = mesh.faceNormal(t);
        for (int k = 0; k < 3; ++k) {
            uint32_t a = mesh.tris[t][k], b = mesh.tris[t][(k + 1) % 3];
            for (uint32_t o : edgeTris[(uint64_t(std::min(a, b)) << 32) | std::max(a, b)]) {
                if (seen[o]) continue;
                if (dot(n, mesh.faceNormal(o)) >= cosMax) {
                    seen[o] = 1;
                    stack.push_back(o);
                }
            }
        }
    }
    std::sort(out.begin(), out.end());
    return out;
}

std::vector<uint32_t> brushSelect(const TriMesh& mesh, const std::vector<Vec3>& stroke, float radius) {
    std::vector<uint32_t> out;
    const float r2 = radius * radius;
    for (uint32_t i = 0; i < mesh.triCount(); ++i) {
        const auto& t = mesh.tris[i];
        for (const Vec3& p : stroke) {
            Vec3 q = closestPointOnTriangle(p, mesh.verts[t[0]], mesh.verts[t[1]], mesh.verts[t[2]]);
            if (length2(q - p) <= r2) {
                out.push_back(i);
                break;
            }
        }
    }
    return out;
}

std::vector<uint32_t> selectTriangles(const TriMesh& mesh, const Bvh& bvh,
                                      const std::vector<PaintRule>& rules) {
    std::vector<uint8_t> sel(mesh.triCount(), 0);
    for (const auto& r : rules) {
        switch (r.kind) {
            case PaintRule::Kind::All:
                std::fill(sel.begin(), sel.end(), 1);
                break;
            case PaintRule::Kind::Normal: {
                const float c = std::cos(r.angleDeg * kPi / 180.0f);
                for (uint32_t i = 0; i < mesh.triCount(); ++i)
                    if (dot(mesh.faceNormal(i), r.a) >= c) sel[i] = 1;
                break;
            }
            case PaintRule::Kind::Sphere:
                for (uint32_t i : brushSelect(mesh, {r.a}, r.radius)) sel[i] = 1;
                break;
            case PaintRule::Kind::Box: {
                Box3 b(vmin(r.a, r.b), vmax(r.a, r.b));
                for (uint32_t i = 0; i < mesh.triCount(); ++i)
                    if (b.distance2(mesh.centroid(i)) == 0) sel[i] = 1;
                break;
            }
            case PaintRule::Kind::Seed: {
                ClosestHit hit = bvh.closest(r.a);
                if (hit.found())
                    for (uint32_t i : growSmoothRegion(mesh, hit.tri, r.angleDeg)) sel[i] = 1;
                break;
            }
        }
    }
    std::vector<uint32_t> out;
    for (uint32_t i = 0; i < sel.size(); ++i)
        if (sel[i]) out.push_back(i);
    return out;
}

PaintInfo paintInfo(const TriMesh& mesh, const std::vector<uint32_t>& tris) {
    PaintInfo info;
    Vec3d c, n;
    for (uint32_t i : tris) {
        Vec3 an = mesh.areaNormal(i);
        double a = length(an);
        info.area += a;
        c += Vec3d(mesh.centroid(i)) * a;
        n += Vec3d(an);
    }
    if (info.area > 0) info.centroid = (c * (1.0 / info.area)).toFloat();
    info.normal = normalize(n.toFloat());
    return info;
}

}  // namespace lat
