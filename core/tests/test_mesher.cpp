#include "latticer/mesher.hpp"
#include "test.hpp"

using namespace lat;

TEST_CASE("marching cubes table is complete") {
    const McTable& t = marchingCubesTable();
    CHECK(t.tris[0].empty());
    CHECK(t.tris[255].empty());
    for (int m = 1; m < 255; ++m) CHECK(!t.tris[m].empty());
    CHECK(t.tris[1].size() == 1);  // single corner: one triangle
}

namespace {
// A gyroid sheet clipped by a box, sampled deliberately coarsely: lots of ambiguous faces.
MeshCheck meshGyroidBox(float voxel, int chunk, int threads, MeshStats* statsOut, size_t* tris) {
    TriMesh box = makeBox({0, 0, 0}, {12, 10, 8});
    Bvh bvh;
    bvh.build(box);
    DistanceFieldParams p;
    p.voxel = 0.25f;
    p.band = 1.5f;
    p.domain = box.bounds().padded(2);
    DistanceField part;
    part.build(bvh, p);
    FieldBuilder b;
    auto P = b.position();
    Arg g = b.tpms(TpmsType::Gyroid, P, FieldBuilder::k(3));
    Arg sheet = b.sub(b.abs(g), FieldBuilder::k(0.2f));
    Program prog = b.finish(b.max(sheet, b.partDist(P)));
    FieldContext ctx;
    ctx.part = &part;
    MeshParams mp;
    mp.domain = box.bounds().padded(0.5f);
    mp.voxel = voxel;
    mp.chunkCells = chunk;
    mp.threads = threads;
    MeshStats st;
    TriangleSoup soup = meshFieldToSoup(prog, ctx, mp, &st);
    if (statsOut) *statsOut = st;
    if (tris) *tris = soup.size();
    return checkMesh(weld(soup));
}
}  // namespace

TEST_CASE("mesher output is watertight across chunks, even when under-sampled") {
    for (float voxel : {0.37f, 0.21f, 0.1f}) {
        MeshStats st;
        MeshCheck c = meshGyroidBox(voxel, 7, 4, &st, nullptr);
        CHECK(c.triangles > 1000);
        CHECK(c.watertight());
        CHECK(st.volume > 0);
    }
}

TEST_CASE("chunk size does not change the result") {
    size_t a, b;
    MeshStats sa, sb;
    meshGyroidBox(0.15f, 5, 3, &sa, &a);
    meshGyroidBox(0.15f, 64, 1, &sb, &b);
    CHECK(a == b);
    CHECK_NEAR(sa.volume, sb.volume, 1e-3 * sa.volume);
}

TEST_CASE("solid remesh of a sphere preserves volume") {
    TriMesh s = makeSphere({0, 0, 0}, 6, 5);
    Bvh bvh;
    bvh.build(s);
    DistanceFieldParams p;
    p.voxel = 0.15f;
    p.band = 0.6f;
    p.domain = s.bounds().padded(1);
    DistanceField part;
    part.build(bvh, p);
    FieldBuilder b;
    Program prog = b.finish(b.partDist(b.position()));
    FieldContext ctx;
    ctx.part = &part;
    MeshParams mp;
    mp.domain = s.bounds().padded(0.5f);
    mp.voxel = 0.15f;
    MeshStats st;
    TriangleSoup soup = meshFieldToSoup(prog, ctx, mp, &st);
    CHECK(checkMesh(weld(soup)).watertight());
    CHECK_NEAR(st.volume, s.volume(), s.volume() * 0.01);
    CHECK_NEAR(weld(soup).volume(), st.volume, st.volume * 1e-4);
}
