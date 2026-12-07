#include "latticer/pipeline.hpp"
#include "test.hpp"

using namespace lat;

namespace {

struct Result {
    PipelineReport rep;
    MeshCheck check;
};

Result run(const TriMesh& part, const Recipe& r, const std::vector<PaintRule>& rules = {}) {
    std::vector<uint32_t> painted;
    if (!rules.empty()) {
        Bvh bvh;
        bvh.build(part);
        painted = selectTriangles(part, bvh, rules);
    }
    TriangleSoup soup;
    Result res;
    res.rep = runPipeline(part, painted, r, [&](const Triangle* t, size_t n) { soup.insert(soup.end(), t, t + n); });
    res.check = checkMesh(weld(soup));
    return res;
}

PaintRule rule(const char* text) {
    PaintRule r;
    std::string err;
    if (!parsePaintRule(text, r, err)) throw std::runtime_error(err);
    return r;
}

const TriMesh& cube() {
    static TriMesh m = makeBox({0, 0, 0}, {20, 20, 20});
    return m;
}

}  // namespace

TEST_CASE("pipeline: shell + gyroid infill on a cube") {
    Recipe r;
    r.shell = 1.0f;
    r.cell = 5;
    r.wall = 0.5f;
    r.voxel = 0.1f;
    Result res = run(cube(), r);
    CHECK(res.check.watertight());
    CHECK(res.check.triangles == res.rep.mesh.triangles);
    // Expected: skin (8000 - 18^3) + inner 18^3 x relative density (~wall * 3.09 / cell).
    const double expected = (8000 - 5832) + 5832 * 0.5 * 3.09 / 5;
    CHECK_NEAR(res.rep.mesh.volume, expected, expected * 0.12);
    CHECK(res.rep.weightSaved > 0.4 && res.rep.weightSaved < 0.7);
    CHECK_NEAR(res.rep.partMass, 8000 * 7.95 / 1000, 1e-3);
    CHECK(res.rep.mesh.chunks > 0);
    // Triangle estimate should be in the right ballpark (within 2x).
    CHECK(res.rep.estimatedTriangles > res.rep.mesh.triangles * 0.5);
    CHECK(res.rep.estimatedTriangles < res.rep.mesh.triangles * 2.0);
}

TEST_CASE("pipeline: exposed lattice volume matches TPMS relative density") {
    for (LatticeType t : {LatticeType::Gyroid, LatticeType::Diamond, LatticeType::SchwarzP, LatticeType::Neovius}) {
        Recipe r;
        r.mode = DesignMode::LatticeOnly;
        r.process = Process::PA12;
        r.lattice = t;
        r.cell = 5;
        r.wall = 0.5f;
        r.voxel = 0.1f;
        Result res = run(cube(), r);
        CHECK(res.check.watertight());
        // Thin-sheet approximation: volume ~ wall x mid-surface area (curvature makes real
        // sheets a few % lighter, more so for thick walls).
        const double expected = 8000 * 0.5 * tpmsAreaFactor(latticeInfo(t).tpms) / 5;
        CHECK_NEAR(res.rep.mesh.volume, expected * 0.95, expected * 0.08);
    }
}

TEST_CASE("pipeline: network form and rotation") {
    Recipe r;
    r.mode = DesignMode::LatticeOnly;
    r.form = LatticeForm::Network;
    r.cell = 6;
    r.rotationDeg = {30, 15, 0};
    r.voxel = 0.15f;
    Result res = run(cube(), r);
    CHECK(res.check.watertight());
    CHECK_NEAR(res.rep.mesh.volume / 8000, 0.5, 0.08);  // offset 0 -> ~half solid
}

TEST_CASE("pipeline: solid pad on a painted face adds material there") {
    Recipe r;
    r.shell = 1.0f;
    r.cell = 5;
    r.wall = 0.5f;
    r.voxel = 0.12f;
    Result base = run(cube(), r);
    r.solidPad = 3.0f;
    Result pad = run(cube(), r, {rule("normal:0,0,1")});
    CHECK(pad.check.watertight());
    // The top 3 mm become solid: roughly 18 x 18 x 2 mm of lattice region turns solid.
    const double gained = pad.rep.mesh.volume - base.rep.mesh.volume;
    CHECK(gained > 18 * 18 * 2 * 0.5);
    CHECK(gained < 18 * 18 * 2 * 1.0);
}

TEST_CASE("pipeline: wall grading from skin and from paint") {
    Recipe r;
    r.mode = DesignMode::LatticeOnly;
    r.cell = 5;
    r.voxel = 0.1f;
    r.wall = 0.45f;
    double thin = run(cube(), r).rep.mesh.volume;
    r.wall = 1.2f;
    double thick = run(cube(), r).rep.mesh.volume;
    r.ramp.source = WallRamp::Source::Skin;
    r.ramp.nearWall = 1.2f;
    r.ramp.farWall = 0.45f;
    r.ramp.distance = 6;
    Result skin = run(cube(), r);
    CHECK(skin.check.watertight());
    CHECK(skin.rep.mesh.volume > thin * 1.1);
    CHECK(skin.rep.mesh.volume < thick * 0.95);

    r.ramp.source = WallRamp::Source::Paint;
    Result fromPaint = run(cube(), r, {rule("normal:0,0,-1")});
    CHECK(fromPaint.check.watertight());
    CHECK(fromPaint.rep.mesh.volume > thin * 1.05);
    CHECK(fromPaint.rep.mesh.volume < skin.rep.mesh.volume);  // one face vs. all six
}

TEST_CASE("pipeline: align lattice to painted face") {
    TriMesh br = makeBracket(30);
    Recipe r;
    r.cell = 4;
    r.wall = 0.5f;
    r.voxel = 0.12f;
    r.alignToPaint = true;
    Result res = run(br, r, {rule("seed:15,0,9")});
    CHECK(res.check.watertight());
    CHECK(res.rep.paintedTriangles == 2);
    CHECK_NEAR(res.rep.paint.normal.y, -1, 1e-4);
    CHECK(res.rep.weightSaved > 0.2);
}

TEST_CASE("pipeline: leaky input mesh still gives a closed part") {
    TriMesh leaky = cube();
    leaky.tris.pop_back();  // open one triangle
    Recipe r;
    r.mode = DesignMode::Solid;
    r.voxel = 0.25f;
    Result res = run(leaky, r);
    CHECK(res.check.watertight());
    CHECK_NEAR(res.rep.mesh.volume, 8000, 8000 * 0.02);
    bool warned = false;
    for (auto& w : res.rep.warnings) warned |= w.find("not watertight") != std::string::npos;
    CHECK(warned);
}

TEST_CASE("pipeline: printability warnings") {
    Recipe r;
    r.process = Process::Metal316L;
    r.wall = 0.3f;
    r.cell = 2.0f;
    ResolvedRecipe rr = resolveRecipe(r);
    auto w = validateRecipe(rr, cube().bounds());
    bool wallWarn = false, cellWarn = false;
    for (auto& s : w) {
        wallWarn |= s.find("wall 0.30") != std::string::npos;
        cellWarn |= s.find("powder") != std::string::npos;
    }
    CHECK(wallWarn);
    CHECK(cellWarn);
    CHECK_NEAR(resolveRecipe(Recipe{}).r.voxel, 0.125, 1e-4);  // 316L default wall 0.5 / 4
}
