// Layer meshing in the build frame, support analysis and the overhang guard.
#include <cmath>

#include "latticer/layer_mesher.hpp"
#include "latticer/pipeline.hpp"
#include "test.hpp"

using namespace lat;

namespace {

TriMesh merge(const TriMesh& a, const TriMesh& b) {
    TriMesh m = a;
    const uint32_t off = uint32_t(m.verts.size());
    m.verts.insert(m.verts.end(), b.verts.begin(), b.verts.end());
    for (auto t : b.tris) m.tris.push_back({t[0] + off, t[1] + off, t[2] + off});
    return m;
}

struct Shape {
    DistanceField field;
    Program prog;
    FieldContext ctx;
};

// Program = signed distance to a mesh.
void makeShape(Shape& s, const TriMesh& mesh, float voxel) {
    Bvh bvh;
    bvh.build(mesh);
    DistanceFieldParams p;
    p.voxel = voxel;
    p.band = 4 * voxel;
    p.domain = mesh.bounds().padded(1);
    s.field.build(bvh, p);
    FieldBuilder b;
    s.prog = b.finish(b.partDist(b.position()));
    s.ctx.part = &s.field;
}

struct LayerResult {
    MeshStats stats;
    SupportStats support;
    MeshCheck check;
};

LayerResult meshLayered(const Shape& s, const TriMesh& mesh, Vec3 up, float voxel, bool guard) {
    LayerMeshParams lp;
    lp.frame = buildFrame(up);
    Box3 local;
    for (const auto& v : mesh.verts) local.expand(lp.frame.toLocal(v));
    lp.localDomain = local.padded(2 * voxel);
    lp.voxel = voxel;
    lp.support.analyze = true;
    lp.support.guard = guard;
    lp.support.plateZ = local.lo.z;
    TriangleSoup soup;
    LayerResult r;
    r.stats = meshFieldLayered(s.prog, s.ctx, lp, [&](const Triangle* t, size_t n) { soup.insert(soup.end(), t, t + n); },
                               &r.support);
    r.check = checkMesh(weld(soup));
    return r;
}

}  // namespace

TEST_CASE("layer mesher: closed output with the right volume in any build direction") {
    const TriMesh sphere = makeSphere({10, 10, 10}, 6, 5);
    Shape s;
    makeShape(s, sphere, 0.2f);
    const double v = 4.0 / 3.0 * kPi * 6 * 6 * 6;
    for (Vec3 up : {Vec3{0, 0, 1}, Vec3{1, 1, 1}, Vec3{0, -1, 0}}) {
        LayerResult r = meshLayered(s, sphere, up, 0.2f, false);
        CHECK(r.check.watertight());
        CHECK_NEAR(r.stats.volume, v, v * 0.02);
        // A sphere on the plate has a down-facing cap: the layer check must see it.
        CHECK(r.support.unsupportedArea > 1.0);
    }
}

TEST_CASE("support analysis: floating slab is unsupported, the guard lands it") {
    // A pedestal on the plate and a 10 x 10 mm slab floating 4 mm above it.
    const TriMesh m = merge(makeBox({0, 0, 0}, {20, 20, 4}), makeBox({5, 5, 8}, {15, 15, 10}));
    Shape s;
    makeShape(s, m, 0.2f);
    LayerResult a = meshLayered(s, m, {0, 0, 1}, 0.2f, false);
    CHECK(a.check.watertight());
    CHECK_NEAR(a.support.unsupportedArea, 100.0, 15.0);  // the slab's underside; the plate is excluded
    CHECK_NEAR(a.support.residualInterior + a.support.residualExterior, a.support.unsupportedArea, 1e-6);

    LayerResult g = meshLayered(s, m, {0, 0, 1}, 0.2f, true);
    CHECK(g.check.watertight());
    CHECK(g.support.gussets > 0);
    CHECK(g.support.residualInterior + g.support.residualExterior < 1.0);
    // Everything below the slab has the pedestal straight underneath: a 10 x 10 x 4 block.
    CHECK_NEAR(g.support.addedVolume, 400.0, 60.0);
    CHECK_NEAR(g.stats.volume, a.stats.volume + g.support.addedVolume, 40.0);

    // Turned upside down (slab on the plate side), the pedestal overhangs the slab.
    LayerResult f = meshLayered(s, m, {0, 0, -1}, 0.2f, false);
    CHECK(f.support.unsupportedArea > 300.0);
}

TEST_CASE("guard: support-free strut lattice under a skin ceiling and TPMS") {
    const TriMesh cube = makeBox({0, 0, 0}, {16, 16, 16});
    for (LatticeType t : {LatticeType::Bcc, LatticeType::Gyroid}) {
        Recipe r;
        r.lattice = t;
        r.cell = 4;
        r.supportFree = true;
        TriangleSoup soup;
        PipelineReport rep = runPipeline(cube, {}, r, [&](const Triangle* tr, size_t n) { soup.insert(soup.end(), tr, tr + n); });
        CHECK(rep.layered);
        CHECK(rep.resolved.guard);
        CHECK(rep.support.unsupportedArea > 20.0);  // the ceiling / flat TPMS patches
        CHECK(rep.support.addedVolume > 0.0);
        CHECK(rep.support.residualInterior < 1.0);
        CHECK(rep.support.residualExterior < 1.0);
        CHECK(checkMesh(weld(soup)).watertight());
        // The guard is local: it adds a few percent, not a solid fill.
        CHECK(rep.support.addedVolume < 0.1 * rep.mesh.volume);
    }
}

TEST_CASE("guard: the part's own overhangs are reported, not filled") {
    // L bracket printed with its long leg overhanging (build direction -Y).
    const TriMesh br = makeBracket(20);
    Recipe r;
    r.lattice = LatticeType::Bcc;
    r.cell = 3;
    r.supportFree = true;
    r.buildDir = {0, -1, 0};
    PipelineReport rep = runPipeline(br, {}, r, [](const Triangle*, size_t) {});
    // Underside of the overhanging leg: (20 - 6) x 12 mm.
    CHECK_NEAR(rep.support.residualExterior, 168.0, 17.0);
    CHECK(rep.support.residualInterior < 1.0);
}
