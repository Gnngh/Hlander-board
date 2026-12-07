#include <random>

#include "latticer/field.hpp"
#include "latticer/paint.hpp"
#include "test.hpp"

using namespace lat;

namespace {
float boxSdf(const Vec3& p, const Vec3& lo, const Vec3& hi) {
    Vec3 c = (lo + hi) * 0.5f, e = (hi - lo) * 0.5f;
    Vec3 q{std::fabs(p.x - c.x) - e.x, std::fabs(p.y - c.y) - e.y, std::fabs(p.z - c.z) - e.z};
    Vec3 qp = vmax(q, {0, 0, 0});
    return length(qp) + std::min(std::max({q.x, q.y, q.z}), 0.0f);
}
}  // namespace

TEST_CASE("part distance field matches analytic box SDF") {
    const Vec3 lo{0, 0, 0}, hi{20, 14, 10};
    TriMesh box = makeBox(lo, hi);
    Bvh bvh;
    bvh.build(box);
    DistanceFieldParams p;
    p.voxel = 0.25f;
    p.band = 2.0f;
    p.coarseVoxel = 1.0f;
    p.domain = box.bounds().padded(3);
    DistanceField f;
    f.build(bvh, p);
    std::mt19937 rng(2);
    std::uniform_real_distribution<float> ux(-2, 22), uy(-2, 16), uz(-2, 12);
    int checked = 0;
    for (int it = 0; it < 3000; ++it) {
        Vec3 q{ux(rng), uy(rng), uz(rng)};
        float exact = boxSdf(q, lo, hi);
        float got = f.sample(q);
        if (std::fabs(exact) < 1.8f) {
            // Trilinear interpolation of an SDF: tiny error on faces, up to ~h/2 at edges.
            CHECK_NEAR(got, exact, 0.15);
            ++checked;
        } else {
            CHECK((got < 0) == (exact < 0));
            // Coarse grid gives long-range depth.
            CHECK_NEAR(got, exact, 1.0);
        }
    }
    CHECK(checked > 500);
    CHECK_NEAR(f.sample({10, 7, 5}), -5.0, 0.6);  // centre: 5 mm below the skin
    CHECK(f.boxOutside(Box3({30, 30, 30}, {40, 40, 40})));
    CHECK(!f.boxOutside(Box3({5, 5, 5}, {6, 6, 6})));
}

TEST_CASE("unsigned painted-region field") {
    TriMesh box = makeBox({0, 0, 0}, {10, 10, 10});
    Bvh all;
    all.build(box);
    PaintRule top;
    std::string err;
    CHECK(parsePaintRule("normal:0,0,1", top, err));
    auto tris = selectTriangles(box, all, {top});
    CHECK(tris.size() == 2);
    PaintInfo info = paintInfo(box, tris);
    CHECK_NEAR(info.area, 100, 1e-3);
    CHECK_NEAR(info.normal.z, 1, 1e-5);
    CHECK_NEAR(info.centroid.z, 10, 1e-5);

    Bvh pb;
    pb.build(box, &tris);
    DistanceFieldParams p;
    p.voxel = 0.25f;
    p.band = 1.5f;
    p.isSigned = false;
    p.coarseVoxel = 0.5f;
    p.domain = box.bounds().padded(2);
    DistanceField f;
    f.build(pb, p);
    CHECK_NEAR(f.sample({5, 5, 9}), 1.0, 0.05);
    CHECK_NEAR(f.sample({5, 5, 3}), 7.0, 0.3);   // from the coarse grid
    CHECK_NEAR(f.sample({5, 5, 10}), 0.0, 0.05);
}

TEST_CASE("paint rules: seed tap-fill and sphere brush") {
    TriMesh br = makeBracket(20);  // L profile in XY, extruded along Z
    Bvh bvh;
    bvh.build(br);
    PaintRule seed, dab;
    std::string err;
    CHECK(parsePaintRule("seed:10,0,6", seed, err));  // the y=0 face
    auto face = selectTriangles(br, bvh, {seed});
    CHECK(face.size() == 2);
    for (uint32_t t : face) CHECK_NEAR(br.faceNormal(t).y, -1, 1e-5);
    CHECK(parsePaintRule("sphere:0,0,0:1", dab, err));
    CHECK(!selectTriangles(br, bvh, {dab}).empty());
    PaintRule bad;
    CHECK(!parsePaintRule("sphere:1,2:3", bad, err));
}

TEST_CASE("TPMS distance estimate is close to true distance near the surface") {
    for (TpmsType t : {TpmsType::Gyroid, TpmsType::Diamond, TpmsType::SchwarzP, TpmsType::Neovius}) {
        const float cell = 6;
        std::mt19937 rng(3);
        std::uniform_real_distribution<float> u(0, cell);
        int tested = 0;
        for (int it = 0; it < 4000 && tested < 200; ++it) {
            Vec3 p{u(rng), u(rng), u(rng)};
            float d = tpmsDistance(t, p.x, p.y, p.z, cell);
            if (std::fabs(d) > 0.02f) continue;
            // Numerical normal, then step 0.2 mm along it: estimate should read ~0.2.
            const float e = 1e-3f;
            Vec3 g{tpmsDistance(t, p.x + e, p.y, p.z, cell) - tpmsDistance(t, p.x - e, p.y, p.z, cell),
                   tpmsDistance(t, p.x, p.y + e, p.z, cell) - tpmsDistance(t, p.x, p.y - e, p.z, cell),
                   tpmsDistance(t, p.x, p.y, p.z + e, cell) - tpmsDistance(t, p.x, p.y, p.z - e, cell)};
            if (length(g) < 1e-6f) continue;
            Vec3 n = normalize(g);
            float d2 = tpmsDistance(t, p.x + n.x * 0.2f, p.y + n.y * 0.2f, p.z + n.z * 0.2f, cell);
            CHECK_NEAR(d2 - d, 0.2, 0.03);
            ++tested;
        }
        CHECK(tested > 50);
    }
}

TEST_CASE("evaluator matches hand-written expression") {
    FieldBuilder b;
    auto P = b.position();
    Frame fr = Frame::fromEulerDeg({0, 0, 90});
    fr.origin = {1, 0, 0};
    auto L = b.transform(P, fr);
    Arg g = b.tpms(TpmsType::Gyroid, L, FieldBuilder::k(4));
    Arg sheet = b.sub(b.abs(g), FieldBuilder::k(0.3f));
    Arg blob = b.smin(sheet, b.sub(P.x, FieldBuilder::k(2)), FieldBuilder::k(0.5f));
    Program prog = b.finish(b.lerp(blob, sheet, b.smoothstep(FieldBuilder::k(0), FieldBuilder::k(5), P.z)));
    FieldContext ctx;
    Evaluator ev(prog, ctx);
    std::mt19937 rng(4);
    std::uniform_real_distribution<float> u(-5, 5);
    std::vector<float> xs(1000), ys(1000), zs(1000), out(1000);
    for (int i = 0; i < 1000; ++i) { xs[i] = u(rng); ys[i] = u(rng); zs[i] = u(rng); }
    ev.eval(xs.data(), ys.data(), zs.data(), out.data(), 1000);
    for (int i = 0; i < 1000; ++i) {
        Vec3 l = fr.toLocal({xs[i], ys[i], zs[i]});
        float sh = std::fabs(tpmsDistance(TpmsType::Gyroid, l.x, l.y, l.z, 4)) - 0.3f;
        float a = sh, c = xs[i] - 2, k = 0.5f;
        float hh = std::max(k - std::fabs(a - c), 0.0f) / k;
        float bl = std::min(a, c) - hh * hh * k * 0.25f;
        float t = smoothstepf(0, 5, zs[i]);
        CHECK_NEAR(out[i], bl + (sh - bl) * t, 1e-4);
    }
    // Rotation check: a 90 deg turn about Z maps the world Y offset onto the local X axis.
    Vec3 q = fr.toLocal({1, 1, 0});
    CHECK_NEAR(std::fabs(q.x), 1, 1e-5);
    CHECK_NEAR(q.y, 0, 1e-5);
}
