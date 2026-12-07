// Beam engine and Voronoi geometry.
#include <cmath>
#include <random>

#include "latticer/beams.hpp"
#include "latticer/voronoi.hpp"
#include "test.hpp"

using namespace lat;

namespace {

float capsule(const Vec3& p, const Vec3& a, const Vec3& b, float r) {
    const Vec3 ab = b - a;
    const float t = clampf(dot(p - a, ab) / dot(ab, ab), 0, 1);
    return length(p - (a + ab * t)) - r;
}

// Brute-force round cone: union of spheres along the axis is a lower-quality stand-in, so
// instead check the exact formula's defining properties on a dense set of surface points.
float roundConeBrute(const Vec3& p, const Vec3& a, const Vec3& b, float ra, float rb) {
    // The round cone is the union over t of spheres (lerp(a,b,t), lerp(ra,rb,t)) for a
    // tangent-continuous cone only when |ra - rb| < |b - a|; that union equals the round cone.
    float d = 1e30f;
    for (int i = 0; i <= 4000; ++i) {
        const float t = i / 4000.0f;
        d = std::min(d, length(p - (a + (b - a) * t)) - (ra + (rb - ra) * t));
    }
    return d;
}

}  // namespace

TEST_CASE("round cone distance: capsule case and tapered outside distance") {
    std::mt19937 rng(3);
    std::uniform_real_distribution<float> u(-3, 3);
    const Vec3 a{0, 0, 0}, b{2, 1, 0.5f};
    for (int i = 0; i < 300; ++i) {
        const Vec3 p{u(rng), u(rng), u(rng)};
        CHECK_NEAR(roundConeDistance(p, a, b, 0.4f, 0.4f), capsule(p, a, b, 0.4f), 1e-4);
        // Outside, the sphere-sweep union has the same distance as the round cone.
        const float exact = roundConeDistance(p, a, b, 0.6f, 0.2f);
        if (exact > 0.05f) CHECK_NEAR(exact, roundConeBrute(p, a, b, 0.6f, 0.2f), 2e-3);
    }
}

TEST_CASE("beam set: grid query matches brute force near the beams") {
    std::mt19937 rng(5);
    std::uniform_real_distribution<float> u(0, 10);
    std::vector<Beam> beams;
    for (int i = 0; i < 60; ++i) {
        const Vec3 a{u(rng), u(rng), u(rng)};
        const Vec3 d{u(rng) * 0.3f - 1.5f, u(rng) * 0.3f - 1.5f, u(rng) * 0.3f - 1.5f};
        beams.push_back({a, a + d, 0.3f, 0.2f});
    }
    BeamSet set;
    set.build(beams, 0.0f, 0.5f);  // no fillet: plain union
    int near = 0;
    for (int i = 0; i < 4000; ++i) {
        const Vec3 p{u(rng), u(rng), u(rng)};
        float brute = 1e30f;
        for (const Beam& b : beams) brute = std::min(brute, roundConeDistance(p, b.a, b.b, b.ra, b.rb));
        const float got = set.distance(p);
        if (brute < 0.5f) {
            CHECK_NEAR(got, brute, 1e-4);
            ++near;
        } else {
            CHECK(got >= 0.5f - 1e-4f);  // a positive lower bound far away
            CHECK(got <= brute + 1e-4f);
        }
    }
    CHECK(near > 100);
}

TEST_CASE("poisson seeds: density follows the spacing, graded too") {
    SeedParams sp;
    sp.domain = Box3({0, 0, 0}, {20, 20, 20});
    sp.minSpacing = sp.maxSpacing = 2;
    std::vector<Vec3> seeds = poissonSeeds(sp);
    // One seed per spacing^3: 1000 in this box.
    CHECK_NEAR(double(seeds.size()), 1000.0, 150.0);
    double minD = 1e9;
    for (size_t i = 0; i < seeds.size(); ++i)
        for (size_t j = i + 1; j < seeds.size(); ++j) minD = std::min(minD, double(length(seeds[i] - seeds[j])));
    CHECK(minD >= 0.88 * 2 - 1e-3);

    // Graded along x: 1.5 mm cells at x = 0 to 3 mm at x = 20.
    sp.minSpacing = 1.5f;
    sp.maxSpacing = 3;
    sp.spacing = [](const Vec3& p) { return 1.5f + 1.5f * p.x / 20.0f; };
    seeds = poissonSeeds(sp);
    int lowX = 0, highX = 0;
    for (const auto& p : seeds) (p.x < 5 ? lowX : (p.x > 15 ? highX : lowX)) += p.x < 5 || p.x > 15;
    // Spacing ~1.69 vs ~2.81 in the two slabs: density ratio ~4.6.
    CHECK(lowX > 3 * highX);
}

TEST_CASE("voronoi: cells tile the box and edges are equidistant to their seeds") {
    SeedParams sp;
    sp.domain = Box3({0, 0, 0}, {12, 10, 8});
    sp.minSpacing = sp.maxSpacing = 2;
    sp.randomSeed = 7;
    const std::vector<Vec3> seeds = poissonSeeds(sp);
    VoronoiDiagram vd = computeVoronoi(seeds, sp.domain, 4);
    double total = 0;
    for (double v : vd.cellVolume) {
        CHECK(v > 0);
        total += v;
    }
    CHECK_NEAR(total, 12.0 * 10 * 8, 1e-3 * 960);
    CHECK(vd.edges.size() > seeds.size() * 3);
    CHECK(vd.pairs.size() > seeds.size() * 4);
    for (const auto& e : vd.edges) {
        for (const Vec3& p : {e.a, e.b, (e.a + e.b) * 0.5f}) {
            const float d0 = length(p - seeds[e.s[0]]), d1 = length(p - seeds[e.s[1]]),
                        d2 = length(p - seeds[e.s[2]]);
            CHECK_NEAR(d0, d1, 1e-3);
            CHECK_NEAR(d0, d2, 1e-3);
            // No other seed is closer: the edge is on the Voronoi diagram.
            float nearest = 1e30f;
            for (const auto& s : seeds) nearest = std::min(nearest, length(p - s));
            CHECK(nearest > d0 - 1e-3f);
        }
    }
}

TEST_CASE("voronoi wall distance matches brute force below the cutoff") {
    SeedParams sp;
    sp.domain = Box3({0, 0, 0}, {10, 10, 10});
    sp.minSpacing = sp.maxSpacing = 2.5f;
    const std::vector<Vec3> seeds = poissonSeeds(sp);
    SeedSet set;
    set.build(seeds, sp.domain, 0.6f, 4);
    std::mt19937 rng(9);
    std::uniform_real_distribution<float> u(1, 9);
    int near = 0;
    for (int i = 0; i < 3000; ++i) {
        const Vec3 p{u(rng), u(rng), u(rng)};
        size_t n1 = 0;
        for (size_t j = 1; j < seeds.size(); ++j)
            if (length2(seeds[j] - p) < length2(seeds[n1] - p)) n1 = j;
        float brute = 1e30f;
        for (size_t j = 0; j < seeds.size(); ++j) {
            if (j == n1) continue;
            const float sep = length(seeds[j] - seeds[n1]);
            brute = std::min(brute, (length2(seeds[j] - p) - length2(seeds[n1] - p)) / (2 * sep));
        }
        const float got = set.wallDistance(p);
        if (brute < 0.6f) {
            CHECK_NEAR(got, brute, 1e-3);
            ++near;
        } else {
            CHECK_NEAR(got, 0.6, 1e-5);
        }
    }
    CHECK(near > 500);
}

TEST_CASE("cone gauge: pointed roofs at the minimum slope, vertical walls side by side") {
    const float T = std::tan(50.0f * kPi / 180);
    ConeGauge g;
    g.up = {0, 0, 1};
    g.roofSlope = T;
    // s1 at the origin, s2 straight above it, s3 beside it at the same height.
    const std::vector<Vec3> seeds = {{0, 0, 0}, {0, 0, 20}, {8, 0, 0}};
    SeedSet set;
    set.build(seeds, Box3({-12, -12, -12}, {20, 12, 32}), 1.0f, 2, g);
    // s1's roof under s2 is the cone z = 10 - T rho: a gothic arch at the minimum slope.
    for (float x : {0.5f, 1.0f, 2.0f})
        for (float y : {0.0f, 1.0f}) {
            const float rho = std::sqrt(x * x + y * y);
            CHECK(set.wallDistance({x, y, 10 - T * rho}) < 1e-3f);
            // Just above or below it the distance grows as across a plane that steep.
            CHECK_NEAR(set.wallDistance({x, y, 10 - T * rho + 0.3f}), 0.3f / std::sqrt(1 + T * T), 1e-3);
            CHECK_NEAR(set.wallDistance({x, y, 10 - T * rho - 0.3f}), 0.3f / std::sqrt(1 + T * T), 1e-3);
        }
    // s1 and s3 side by side: the wall between them is the vertical plane x = 4.
    for (float z : {-2.0f, 0.0f, 2.0f}) {
        CHECK(set.wallDistance({4, 0, z}) < 1e-3f);
        CHECK_NEAR(set.wallDistance({4.4f, 0, z}), 0.4f, 1e-3);
        CHECK_NEAR(set.wallDistance({3.5f, 0, z}), 0.5f, 1e-3);
    }
}

// The gauge wall distance by its definition, over every seed (no candidate lists, no pruning).
float bruteGaugeWall(const ConeGauge& g, const std::vector<Vec3>& seeds, const std::vector<PlateAxis>& plates,
                     const Vec3& p, float cutoff) {
    auto pieces = [&](size_t i) { return g.eval(p - seeds[i], plates.empty() || !plates[i].on() ? nullptr : &plates[i]); };
    size_t n1 = 0;
    for (size_t i = 1; i < seeds.size(); ++i)
        if (pieces(i).t() < pieces(n1).t()) n1 = i;
    const ConeGauge::Pieces p1 = pieces(n1);
    float wall = cutoff;
    for (size_t q = 0; q < seeds.size(); ++q) {
        if (q == n1) continue;
        const ConeGauge::Pieces pq = pieces(q);
        float dq = cutoff;
        for (int u = 0; u < 4; ++u) {
            float m = 0;
            for (int v = 0; v < 4; ++v) {
                const float diff = pq.v[v] - p1.v[u];
                if (diff <= 0) continue;
                const float gl = length(pq.g[v] - p1.g[u]);
                m = std::max(m, gl > 1e-6f ? diff / gl : cutoff);
            }
            dq = std::min(dq, m);
        }
        wall = std::min(wall, dq);
    }
    return wall;
}

TEST_CASE("cone gauge wall distance matches its definition over all seeds") {
    ConeGauge g;
    g.up = normalize(Vec3{0.2f, 0.1f, 1});  // a tilted build direction
    g.roofSlope = std::tan(50.0f * kPi / 180);
    std::mt19937 rng(5);
    for (int config = 0; config < 3; ++config) {
        // 0: seeds through a block (cones); 1: seeds on the mid-plane of a vertical wall
        // (plate axes); 2: a wall leaning 20 deg (slanted plate axes).
        const bool wall = config > 0;
        std::vector<Vec3> seeds;
        if (wall) {  // jittered 4 mm grid over the wall
            std::uniform_real_distribution<float> jit(-1.2f, 1.2f);
            for (int i = 0; i < 8; ++i)
                for (int k = 0; k < 8; ++k) seeds.push_back({2 + 4.0f * i + jit(rng), 0, 2 + 4.0f * k + jit(rng)});
        } else {
            SeedParams sp;
            sp.domain = Box3({0, 0, 0}, {12, 12, 12});
            sp.minSpacing = sp.maxSpacing = 3.0f;
            seeds = poissonSeeds(sp);
        }
        std::vector<PlateAxis> plates;
        if (wall) {
            const Vec3 nf = config == 1 ? Vec3{0, 1, 0} : normalize(Vec3{0, 1, 0.36f});
            const float vert = dot(nf, g.up), horiz = std::sqrt(1 - vert * vert);
            for (auto& s : seeds) s.y = 1.5f + (s.z - 15) * (config == 2 ? -0.36f : 0.0f);
            PlateAxis pa;
            pa.across = normalize(cross(g.up, nf));
            pa.through = nf * (1 / horiz);
            pa.halfWidth = 2.5f / horiz;
            plates.assign(seeds.size(), pa);
        }
        const float cutoff = 0.8f;
        SeedSet set;
        set.build(seeds, wall ? Box3({-2, -6, -2}, {32, 9, 32}) : Box3({0, 0, 0}, {12, 12, 12}), cutoff, 2, g, plates);
        std::uniform_real_distribution<float> u(0.5f, wall ? 29.5f : 11.5f), uy(0, 3);
        int near = 0, bad = 0;
        for (int i = 0; i < 3000; ++i) {
            Vec3 p{u(rng), u(rng), u(rng)};
            if (wall) p.y = uy(rng) + (p.z - 15) * (config == 2 ? -0.36f : 0.0f);
            const float brute = bruteGaugeWall(g, seeds, plates, p, cutoff);
            const float got = set.wallDistance(p);
            if (std::fabs(got - brute) > 1e-4f) ++bad;
            near += brute < cutoff;
        }
        CHECK(bad == 0);
        CHECK(near > 500);
    }
}

TEST_CASE("mirrored seeds: cells tile the part and every cut edge meets the surface net") {
    // Seeds inside a box, each mirrored across every face within reach (as buildStochastic does
    // for a box): the interior cells must end exactly on the faces.
    const Box3 box({0, 0, 0}, {12, 10, 8});
    SeedParams sp;
    sp.domain = box;
    sp.minSpacing = sp.maxSpacing = 2.5f;
    sp.randomSeed = 11;
    std::vector<Vec3> seeds = poissonSeeds(sp);
    MirrorInfo mirror;
    mirror.interior = seeds.size();
    const float reach = 5;
    for (size_t i = 0; i < mirror.interior; ++i)
        for (int a = 0; a < 3; ++a) {
            const Vec3 s = seeds[i];
            if (s[a] - box.lo[a] < reach) {
                Vec3 m = s;
                m[a] = 2 * box.lo[a] - s[a];
                seeds.push_back(m);
                mirror.owner.push_back(uint32_t(i));
            }
            if (box.hi[a] - s[a] < reach) {
                Vec3 m = s;
                m[a] = 2 * box.hi[a] - s[a];
                seeds.push_back(m);
                mirror.owner.push_back(uint32_t(i));
            }
        }
    const VoronoiDiagram vd = computeVoronoi(seeds, box.padded(reach), 4, &mirror);

    CHECK(vd.degenerateCuts == 0);
    double total = 0;
    for (size_t i = 0; i < mirror.interior; ++i) total += vd.cellVolume[i];
    CHECK_NEAR(total, 960.0, 1.0);

    const float eps = 1e-3f;
    auto onFace = [&](const Vec3& p) {
        for (int a = 0; a < 3; ++a)
            if (std::fabs(p[a] - box.lo[a]) < eps || std::fabs(p[a] - box.hi[a]) < eps) return true;
        return false;
    };
    auto inside = [&](const Vec3& p) {
        for (int a = 0; a < 3; ++a)
            if (p[a] < box.lo[a] - eps || p[a] > box.hi[a] + eps) return false;
        return true;
    };
    CHECK(!vd.surfaceEdges.empty());
    int edgeRibs = 0;
    for (const auto& e : vd.surfaceEdges) {
        CHECK(onFace(e.a));
        CHECK(onFace(e.b));
        // Moving 1 mm along `inward` lands 1 mm below every face the rib lies on.
        const Vec3 mid = (e.a + e.b) * 0.5f, m = mid + e.inward;
        int faces = 0;
        for (int a = 0; a < 3; ++a) {
            if (std::fabs(mid[a] - box.lo[a]) < eps) {
                CHECK_NEAR(m[a] - box.lo[a], 1.0, 1e-3);
                ++faces;
            }
            if (std::fabs(mid[a] - box.hi[a]) < eps) {
                CHECK_NEAR(box.hi[a] - m[a], 1.0, 1e-3);
                ++faces;
            }
        }
        CHECK(faces >= 1);
        edgeRibs += faces >= 2;
    }
    CHECK(edgeRibs > 0);  // ribs along the box edges too
    // Every Voronoi edge stays in the part, and where one ends on the surface a surface edge
    // ends there as well: closing beams leave no dangling strut ends.
    std::vector<Vec3> ends;
    for (const auto& e : vd.surfaceEdges) {
        ends.push_back(e.a);
        ends.push_back(e.b);
    }
    int cut = 0;
    for (const auto& e : vd.edges) {
        CHECK(inside(e.a));
        CHECK(inside(e.b));
        for (const Vec3& p : {e.a, e.b}) {
            if (!onFace(p)) continue;
            ++cut;
            float best = 1e30f;
            for (const auto& q : ends) best = std::min(best, length(q - p));
            CHECK(best < 1e-2f);  // micro edges (< 1e-3 of the spacing) are dropped
        }
    }
    CHECK(cut > 20);
    // No edge lies on a mirror plane (seed and own mirror); Delaunay pairs with a mirror are
    // only a seed and its own mirror.
    for (const auto& e : vd.edges)
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                if (a != b && e.s[b] >= mirror.interior) CHECK(mirror.family(e.s[b]) != int64_t(e.s[a]));
    for (const auto& [i, j] : vd.pairs) CHECK(j < mirror.interior || mirror.family(j) == int64_t(i));
}

TEST_CASE("surface trace: curves are equidistant to two seeds and meet where Voronoi edges cross") {
    const Box3 box({0, 0, 0}, {10, 10, 10});
    const TriMesh mesh = makeBox(box.lo, box.hi);
    SeedParams sp;
    sp.domain = box.padded(-0.5f);
    sp.minSpacing = sp.maxSpacing = 3;
    sp.randomSeed = 5;
    const std::vector<Vec3> seeds = poissonSeeds(sp);
    SurfaceTraceParams tp;
    tp.maxEdge = 0.25f;
    tp.simplify = 0;  // raw points
    const SurfaceTrace tr = traceVoronoiOnSurface(mesh, seeds, tp, 4);
    CHECK(!tr.curves.empty());
    CHECK(tr.creases.empty());

    auto twoNearest = [&](const Vec3& p, float& d1, float& d2) {
        d1 = d2 = 1e30f;
        for (const auto& s : seeds) {
            const float d = length(p - s);
            if (d < d1) d2 = d1, d1 = d;
            else if (d < d2) d2 = d;
        }
    };
    auto onSurface = [&](const Vec3& p) {
        float m = 1e30f;
        for (int a = 0; a < 3; ++a) m = std::min({m, std::fabs(p[a] - box.lo[a]), std::fabs(p[a] - box.hi[a])});
        return m < 1e-4f;
    };
    size_t points = 0, exact = 0;
    std::vector<Vec3> ends;
    for (const auto& c : tr.curves) {
        CHECK(c.points.size() == c.normals.size());
        for (size_t i = 0; i < c.points.size(); ++i) {
            CHECK(onSurface(c.points[i]));
            CHECK_NEAR(length(c.normals[i]), 1.0, 1e-3);
            float d1, d2;
            twoNearest(c.points[i], d1, d2);
            ++points;
            exact += d2 - d1 < 1e-3f;
            CHECK(d2 - d1 < tp.maxEdge);
        }
        if (!c.closed) ends.push_back(c.points.front()), ends.push_back(c.points.back());
    }
    // The rest sit next to junctions, where a third seed is nearer between two mesh vertices:
    // off by less than a mesh edge (checked above).
    CHECK(exact > 0.93 * double(points));

    // Every Voronoi edge that crosses the surface does so at a junction of the trace.
    const VoronoiDiagram vd = computeVoronoi(seeds, box.padded(6), 4);
    size_t crossings = 0;
    for (const auto& e : vd.edges) {
        // Crossing points of the segment with the box surface (entry / exit).
        float t0 = 0, t1 = 1;
        const Vec3 d = e.b - e.a;
        bool hit = true;
        for (int a = 0; a < 3 && hit; ++a) {
            if (std::fabs(d[a]) < 1e-9f) {
                hit = e.a[a] >= box.lo[a] && e.a[a] <= box.hi[a];
                continue;
            }
            float ta = (box.lo[a] - e.a[a]) / d[a], tb = (box.hi[a] - e.a[a]) / d[a];
            if (ta > tb) std::swap(ta, tb);
            t0 = std::max(t0, ta), t1 = std::min(t1, tb);
            hit = t0 <= t1;
        }
        if (!hit) continue;
        for (float t : {t0, t1}) {
            if (t <= 0 || t >= 1) continue;  // that end is inside the box
            const Vec3 p = e.a + d * t;
            float best = 1e30f;
            for (const auto& q : ends) best = std::min(best, length(q - p));
            CHECK(best < 2 * tp.maxEdge);
            ++crossings;
        }
    }
    CHECK(crossings > 20);
    CHECK_NEAR(double(tr.junctions), double(crossings), 0.03 * double(crossings) + 2);
}

TEST_CASE("surface trace: creases follow a box's edges, none on a sphere") {
    const TriMesh cube = makeBox({0, 0, 0}, {10, 10, 10});
    const std::vector<Vec3> seeds = {{3, 3, 3}, {7, 7, 7}};
    SurfaceTraceParams tp;
    tp.maxEdge = 1;
    tp.creaseDeg = 30;
    tp.creaseMinLength = 2;
    const SurfaceTrace tr = traceVoronoiOnSurface(cube, seeds, tp);
    double total = 0;
    for (const auto& c : tr.creases) {
        for (size_t i = 0; i + 1 < c.points.size(); ++i) total += length(c.points[i + 1] - c.points[i]);
        if (c.closed) total += length(c.points.front() - c.points.back());
    }
    CHECK_NEAR(total, 120.0, 0.5);  // twelve 10 mm edges
    const SurfaceTrace sphere = traceVoronoiOnSurface(makeSphere({5, 5, 5}, 5, 4), seeds, tp);
    CHECK(sphere.creases.empty());
    CHECK(!sphere.curves.empty());  // the two seeds' cells meet in a ring
}
