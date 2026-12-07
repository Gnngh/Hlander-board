// Stochastic lattices through the whole pipeline: Voronoi foam, Voronoi cell walls, Delaunay.
#include <cmath>

#include "latticer/pipeline.hpp"
#include "test.hpp"

using namespace lat;

namespace {

struct Result {
    PipelineReport rep;
    MeshCheck check;
    TriangleSoup soup;
};

Result run(const TriMesh& part, const Recipe& r, const char* paint = nullptr) {
    std::vector<uint32_t> painted;
    if (paint) {
        PaintRule rule;
        std::string err;
        if (!parsePaintRule(paint, rule, err)) throw std::runtime_error(err);
        Bvh bvh;
        bvh.build(part);
        painted = selectTriangles(part, bvh, {rule});
    }
    Result res;
    res.rep = runPipeline(part, painted, r, [&](const Triangle* t, size_t n) { res.soup.insert(res.soup.end(), t, t + n); });
    res.check = checkMesh(weld(res.soup));
    return res;
}

// Surface area of the output whose triangle centroids satisfy pred, optionally only facing
// along `dir` (normal . dir > 0.9).
template <class Pred>
double area(const TriangleSoup& soup, Pred pred, const Vec3* dir = nullptr) {
    double a = 0;
    for (const auto& t : soup) {
        const Vec3 c = (t.v[0] + t.v[1] + t.v[2]) * (1.0f / 3);
        if (!pred(c)) continue;
        const Vec3 n = cross(t.v[1] - t.v[0], t.v[2] - t.v[0]);
        const float len = length(n);
        if (len <= 0) continue;
        if (dir && dot(n, *dir) < 0.9f * len) continue;
        a += 0.5 * len;
    }
    return a;
}

Recipe foam() {
    Recipe r;
    r.process = Process::PA12;
    r.mode = DesignMode::LatticeOnly;
    r.lattice = LatticeType::Voronoi;
    r.cell = 4;
    r.wall = 0.8f;
    r.voxel = 0.15f;
    return r;
}

}  // namespace

TEST_CASE("stochastic: voronoi foam, graded from paint, closing beams") {
    const TriMesh cube = makeBox({0, 0, 0}, {20, 20, 20});
    Recipe r = foam();
    Result open = run(cube, r);
    CHECK(open.check.watertight());
    CHECK(open.rep.seeds > 80);  // ~8000 / 4^3 = 125 seeds
    CHECK(open.rep.seeds < 180);
    CHECK(open.rep.beams > open.rep.seeds * 2);
    // Relative density of a Voronoi foam: ~edge length per volume x beam area.
    const double rho = open.rep.mesh.volume / 8000;
    CHECK(rho > 0.03);
    CHECK(rho < 0.2);

    // Closing beams: ribs along all six faces, more material, still one closed mesh.
    r.closeBeams = true;
    Result closed = run(cube, r);
    CHECK(closed.check.watertight());
    CHECK(closed.rep.seeds == open.rep.seeds);
    CHECK(closed.rep.beams > open.rep.beams + 100);
    CHECK(closed.rep.mesh.volume > open.rep.mesh.volume * 1.15);

    // Graded: 2.5 mm cells at the painted bottom, 6 mm cells from 12 mm up.
    r.closeBeams = false;
    r.cellRamp.source = WallRamp::Source::Paint;
    r.cellRamp.nearCell = 2.5f;
    r.cellRamp.farCell = 6;
    r.cellRamp.distance = 12;
    Result graded = run(cube, r, "normal:0,0,-1");
    CHECK(graded.check.watertight());
    const double low = area(graded.soup, [](const Vec3& c) { return c.z < 6; });
    const double high = area(graded.soup, [](const Vec3& c) { return c.z > 14; });
    CHECK(low > 2 * high);  // much denser foam near the paint
    CHECK(graded.rep.warnings.size() < 10);
}

TEST_CASE("stochastic: closing beams keep a rod thinner than a cell in one piece") {
    // A stiletto-like rod: seeds must not line up on its axis (rings only), and the pattern
    // traced on its surface must tie the cells together.
    const TriMesh rod = makeCylinder({0, 0, 0}, 2.5f, 30, 48);
    Recipe r = foam();
    r.cell = 4;
    r.wall = 0.7f;
    r.voxel = 0.12f;
    r.closeBeams = true;
    Result res = run(rod, r);
    CHECK(res.check.watertight());
    CHECK(res.rep.closingBeams > 50);
    // Connected pieces of the output (triangles sharing vertices).
    const TriMesh m = weld(res.soup);
    std::vector<uint32_t> parent(m.verts.size());
    for (uint32_t i = 0; i < parent.size(); ++i) parent[i] = i;
    auto find = [&](uint32_t a) {
        while (parent[a] != a) a = parent[a] = parent[parent[a]];
        return a;
    };
    for (const auto& t : m.tris) parent[find(t[0])] = find(t[1]), parent[find(t[1])] = find(t[2]);
    size_t pieces = 0;
    for (uint32_t i = 0; i < parent.size(); ++i) pieces += find(i) == i;
    CHECK(pieces == 1);
    // It reaches both ends.
    const Box3 b = m.bounds();
    CHECK(b.lo.z < 0.5f);
    CHECK(b.hi.z > 29.5f);
}

TEST_CASE("stochastic: voronoi cell walls perforate a thin plate straight through") {
    const TriMesh plate = makeBox({0, 0, 0}, {40, 40, 3});
    Recipe r = foam();
    r.lattice = LatticeType::VoronoiCells;
    r.cell = 6;
    r.wall = 1.0f;
    r.voxel = 0.12f;
    Result res = run(plate, r);
    CHECK(res.check.watertight());
    const double vol = res.rep.mesh.volume;
    CHECK(vol > 0.1 * 4800);
    CHECK(vol < 0.5 * 4800);
    // Seeds in a plate thinner than a cell sit on its mid-plane, so the walls run square
    // through it: prisms. The top face is about volume / thickness (less the bevels marching
    // cubes puts on the wall edges), the bottom matches it, and the walls are vertical.
    const Vec3 up{0, 0, 1}, down{0, 0, -1};
    auto all = [](const Vec3&) { return true; };
    const double top = area(res.soup, all, &up), bottom = area(res.soup, all, &down);
    CHECK(top > 0.8 * vol / 3);
    CHECK(top < 1.02 * vol / 3);
    CHECK_NEAR(bottom, top, 0.05 * top);
    double side = 0, tilt = 0;  // walls: area-weighted mean |nz| over steep facets
    for (const auto& t : res.soup) {
        const Vec3 nrm = cross(t.v[1] - t.v[0], t.v[2] - t.v[0]);
        const float len = length(nrm);
        if (len <= 0 || std::fabs(nrm.z) > 0.5f * len) continue;
        side += 0.5 * len;
        tilt += 0.5 * std::fabs(nrm.z);
    }
    CHECK(tilt / side < 0.05);
}

TEST_CASE("stochastic: support-free delaunay prints without supports in the build direction") {
    const TriMesh cube = makeBox({0, 0, 0}, {20, 20, 20});
    Recipe r;
    r.process = Process::Metal316L;  // 45 deg limit, layer analysis on
    r.mode = DesignMode::LatticeOnly;
    r.lattice = LatticeType::Delaunay;
    r.cell = 5;
    r.voxel = 0.15f;
    r.guard = 0;
    Result plain = run(cube, r);
    CHECK(plain.check.watertight());
    CHECK(plain.rep.layered);
    CHECK(plain.rep.support.unsupportedArea > 20);  // random beams run every way

    r.supportFree = true;
    r.guard = -1;  // auto: on with support-free
    Result sf = run(cube, r);
    CHECK(sf.check.watertight());
    CHECK(sf.rep.resolved.guard);
    CHECK(sf.rep.beams > sf.rep.seeds);
    CHECK(sf.rep.support.unsupportedArea < 0.1 * plain.rep.support.unsupportedArea);
    CHECK(sf.rep.support.residualInterior < 1.0);
    CHECK(sf.rep.support.residualExterior < 1.0);

    // Shell mode: the skin's ceiling over the random struts is held up by the guard.
    r.mode = DesignMode::ShellInfill;
    r.shell = 1.0f;
    Result shell = run(cube, r);
    CHECK(shell.check.watertight());
    CHECK(shell.rep.support.unsupportedArea > 100);
    CHECK(shell.rep.support.residualInterior < 1.0);
    CHECK(shell.rep.guardMass > 0);
}

TEST_CASE("stochastic: support-free voronoi foam: pointed arches and struts, in the build direction") {
    const TriMesh cube = makeBox({0, 0, 0}, {20, 20, 20});
    Recipe r = foam();
    r.process = Process::Metal316L;  // 45 deg limit, layer analysis on
    r.cell = 5;
    r.wall = 0.8f;
    r.guard = 0;  // the raw lattice first
    Result plain = run(cube, r);
    CHECK(plain.check.watertight());
    CHECK(plain.rep.support.unsupportedArea > 100);  // random edges run every way

    r.supportFree = true;
    Result sf = run(cube, r);
    CHECK(sf.check.watertight());
    CHECK(sf.rep.arches > 50);         // flat edges became pointed arches
    CHECK(sf.rep.supportStruts > 20);  // nodes with nothing below got struts
    CHECK(sf.rep.unsupportedNodes < sf.rep.seeds / 4);
    CHECK(sf.rep.support.unsupportedArea < 0.05 * plain.rep.support.unsupportedArea);
    CHECK(sf.rep.overhangArea < 0.15 * plain.rep.overhangArea);
    const double rho = sf.rep.mesh.volume / 8000;
    CHECK(rho > 0.03);  // still a light foam
    CHECK(rho < 0.2);

    // The guard props up the few nodes left.
    r.guard = -1;
    Result guarded = run(cube, r);
    CHECK(guarded.check.watertight());
    CHECK(guarded.rep.support.residualInterior < 1.0);

    // Built sideways: the same foam turned with the arrow, support-free along x.
    r.guard = 0;
    r.buildDir = {1, 0, 0};
    Result side = run(cube, r);
    CHECK(side.check.watertight());
    CHECK(std::abs(double(side.rep.arches) - double(sf.rep.arches)) <= 0.05 * double(sf.rep.arches));
    CHECK(side.rep.support.unsupportedArea < 0.05 * plain.rep.support.unsupportedArea);
}

TEST_CASE("stochastic: pointed voronoi cells: straight gothic holes through a vertical wall") {
    const TriMesh wall = makeBox({0, 0, 0}, {40, 3, 30});
    Recipe r = foam();
    r.process = Process::Metal316L;
    r.lattice = LatticeType::VoronoiCells;
    r.cell = 7;
    r.wall = 1.0f;
    r.guard = 0;
    Result plain = run(wall, r);
    CHECK(plain.check.watertight());
    CHECK(plain.rep.support.unsupportedArea > 50);  // flat-topped holes

    r.supportFree = true;
    Result sf = run(wall, r);
    CHECK(sf.check.watertight());
    CHECK(sf.rep.support.unsupportedArea < 0.05 * plain.rep.support.unsupportedArea);
    const double vol = sf.rep.mesh.volume;
    CHECK(vol > 0.1 * 3600);
    CHECK(vol < 0.5 * 3600);
    // The holes go straight through the wall (prisms): every facet but the wall's two faces
    // has its normal across the wall, not slanted through it as cones around the seeds would.
    double side = 0, slant = 0;
    for (const auto& t : sf.soup) {
        const Vec3 n = cross(t.v[1] - t.v[0], t.v[2] - t.v[0]);
        const float len = length(n);
        if (len <= 0 || std::fabs(n.y) > 0.95f * len) continue;
        side += 0.5 * len;
        slant += 0.5 * std::fabs(n.y);
    }
    CHECK(slant / side < 0.08);  // marching-cubes bevels only (cones around the seeds: ~0.23)
}
