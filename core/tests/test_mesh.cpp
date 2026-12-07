#include <filesystem>
#include <fstream>
#include <random>

#include "latticer/bvh.hpp"
#include "latticer/stl.hpp"
#include "test.hpp"

using namespace lat;

TEST_CASE("primitives are closed with correct volume") {
    TriMesh box = makeBox({0, 0, 0}, {2, 3, 4});
    CHECK(checkMesh(box).watertight());
    CHECK_NEAR(box.volume(), 24.0, 1e-4);
    CHECK_NEAR(box.area(), 2 * (6 + 8 + 12), 1e-4);

    TriMesh sph = makeSphere({1, 2, 3}, 5, 4);
    CHECK(checkMesh(sph).watertight());
    CHECK_NEAR(sph.volume(), 4.0 / 3.0 * 3.14159265 * 125, 4.0 / 3.0 * 3.14159265 * 125 * 0.01);

    TriMesh cyl = makeCylinder({0, 0, 0}, 2, 5, 128);
    CHECK(checkMesh(cyl).watertight());
    CHECK_NEAR(cyl.volume(), 3.14159265 * 4 * 5, 3.14159265 * 4 * 5 * 0.01);

    const float s = 10, t = 3, depth = 6;
    TriMesh br = makeBracket(s);
    CHECK(checkMesh(br).watertight());
    CHECK_NEAR(br.volume(), (s * t + (s - t) * t) * depth, 1e-3);
}

TEST_CASE("STL binary round trip and ASCII parsing") {
    auto dir = std::filesystem::temp_directory_path();
    TriMesh box = makeBox({0, 0, 0}, {1, 2, 3});
    std::string bin = (dir / "latticer_test_bin.stl").string();
    writeStl(bin, box);
    TriMesh back = loadStl(bin);
    CHECK(back.triCount() == box.triCount());
    CHECK(back.verts.size() == 8);
    CHECK(checkMesh(back).watertight());
    CHECK_NEAR(back.volume(), 6.0, 1e-5);

    std::string asc = (dir / "latticer_test_ascii.stl").string();
    {
        std::ofstream f(asc);
        f << "solid t\n";
        for (size_t i = 0; i < box.triCount(); ++i) {
            Triangle tr = box.triangle(i);
            f << " facet normal 0 0 0\n  outer loop\n";
            for (auto& v : tr.v) f << "   vertex " << v.x << " " << v.y << " " << v.z << "\n";
            f << "  endloop\n endfacet\n";
        }
        f << "endsolid t\n";
    }
    TriMesh a = loadStl(asc);
    CHECK(a.triCount() == 12);
    CHECK_NEAR(a.volume(), 6.0, 1e-5);
}

TEST_CASE("BVH closest point matches brute force") {
    TriMesh m = makeSphere({0, 0, 0}, 3, 3);
    Bvh bvh;
    bvh.build(m);
    std::mt19937 rng(1);
    std::uniform_real_distribution<float> u(-6, 6);
    for (int it = 0; it < 200; ++it) {
        Vec3 p{u(rng), u(rng), u(rng)};
        float best = 1e30f;
        for (size_t i = 0; i < m.triCount(); ++i) {
            Triangle t = m.triangle(i);
            best = std::min(best, length2(closestPointOnTriangle(p, t.v[0], t.v[1], t.v[2]) - p));
        }
        CHECK_NEAR(bvh.closest(p).dist2, best, 1e-4);
    }
}

TEST_CASE("winding number classifies inside/outside, even with holes") {
    TriMesh m = makeSphere({0, 0, 0}, 5, 4);
    Bvh bvh;
    bvh.build(m);
    CHECK_NEAR(bvh.windingNumber({0, 0, 0}), 1.0, 0.05);  // far-field approx; only used vs 0.5
    CHECK_NEAR(bvh.windingNumber({1, 2, -1}), 1.0, 0.05);
    CHECK_NEAR(bvh.windingNumber({9, 0, 0}), 0.0, 0.05);
    CHECK_NEAR(bvh.windingNumber({0, -20, 3}), 0.0, 0.05);
    // Punch a hole: drop 10 triangles. Inside points must still read as inside.
    TriMesh holed = m;
    holed.tris.erase(holed.tris.begin(), holed.tris.begin() + 10);
    CHECK(!checkMesh(holed).watertight());
    Bvh hb;
    hb.build(holed);
    CHECK(hb.windingNumber({0, 0, 0}) > 0.9f);
    CHECK(hb.windingNumber({0, 0, 3}) > 0.5f);
    CHECK(hb.windingNumber({8, 8, 8}) < 0.1f);
}
