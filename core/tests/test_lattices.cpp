#include "latticer/pipeline.hpp"
#include "test.hpp"

using namespace lat;

TEST_CASE("strut unit cells have the expected beams") {
    CHECK(strutCell(LatticeType::Cubic).size() == 3);
    CHECK(strutCell(LatticeType::Bcc).size() == 8);
    CHECK(strutCell(LatticeType::Fcc).size() == 6);
    CHECK(strutCell(LatticeType::Octet).size() == 24);
    CHECK(strutCell(LatticeType::DiamondStrut).size() == 16);
    for (const auto& li : latticeCatalogue())
        if (li.family == LatticeFamily::Strut) CHECK(strutsConnected3D(strutCell(li.type)));
    CHECK_NEAR(minStrutAngleDeg(strutCell(LatticeType::Bcc), 1), 35.26, 0.05);
    CHECK_NEAR(minStrutAngleDeg(strutCell(LatticeType::Cubic), 1), 0, 1e-4);
}

TEST_CASE("support-free transform") {
    SupportFreeResult bcc = makeSupportFree(strutCell(LatticeType::Bcc), 50);
    CHECK(bcc.eligible);
    CHECK(bcc.removed == 0);
    CHECK_NEAR(bcc.zStretch, std::tan(50 * kPi / 180) * std::sqrt(2.0), 1e-3);
    CHECK(minStrutAngleDeg(bcc.segments, bcc.zStretch) >= 50 - 1e-3);

    SupportFreeResult octet = makeSupportFree(strutCell(LatticeType::Octet), 50);
    CHECK(octet.eligible);
    CHECK(octet.removed == 8);
    for (const auto& s : octet.segments) CHECK(std::fabs(s.b.z - s.a.z) > 1e-4);

    CHECK(!makeSupportFree(strutCell(LatticeType::Cubic), 50).eligible);  // pillars only

    // TPMS: support-free through the overhang guard (no transform of the surface itself).
    Recipe r;
    r.lattice = LatticeType::Gyroid;
    r.supportFree = true;
    ResolvedRecipe rr = resolveRecipe(r);
    CHECK(rr.guard);
    CHECK_NEAR(rr.overhangDeg, 45.0, 1e-6);
    CHECK_NEAR(rr.guardDeg, 50.0, 1e-6);
    r.guard = 0;
    CHECK(!resolveRecipe(r).guard);
    // A strut lattice that cannot be transformed still refuses support-free mode.
    r.lattice = LatticeType::Cubic;
    bool threw = false;
    try { resolveRecipe(r); } catch (const std::invalid_argument&) { threw = true; }
    CHECK(threw);
}

namespace {
PipelineReport runLattice(LatticeType t, bool sf, Vec3 up, MeshCheck* check) {
    static TriMesh cube = makeBox({0, 0, 0}, {18, 18, 18});
    Recipe r;
    r.mode = DesignMode::LatticeOnly;
    r.lattice = t;
    r.cell = 6;
    r.wall = 0.8f;
    r.voxel = 0.15f;
    r.supportFree = sf;
    r.buildDir = up;
    TriangleSoup soup;
    PipelineReport rep = runPipeline(cube, {}, r, [&](const Triangle* tr, size_t n) { soup.insert(soup.end(), tr, tr + n); });
    if (check) *check = checkMesh(weld(soup));
    return rep;
}
}  // namespace

TEST_CASE("strut lattices mesh watertight with plausible density") {
    for (LatticeType t : {LatticeType::Bcc, LatticeType::Octet, LatticeType::Kelvin}) {
        MeshCheck c;
        PipelineReport rep = runLattice(t, false, {0, 0, 1}, &c);
        CHECK(c.watertight());
        const double expected = latticeRelativeDensity(rep.resolved) * 18 * 18 * 18;
        // Overlap at nodes removes volume, fillets add some: within 35%.
        CHECK_NEAR(rep.mesh.volume, expected, expected * 0.35);
    }
}

TEST_CASE("support-free lattice removes overhangs in the build direction") {
    MeshCheck c1, c2;
    PipelineReport normal = runLattice(LatticeType::Bcc, false, {0, 0, 1}, &c1);
    PipelineReport sf = runLattice(LatticeType::Bcc, true, {0, 0, 1}, &c2);
    CHECK(c1.watertight() && c2.watertight());
    CHECK(normal.overhangChecked && sf.overhangChecked);
    CHECK(normal.overhangArea > 0.10 * normal.mesh.area);
    CHECK(sf.overhangArea < 0.02 * sf.mesh.area);
    CHECK(sf.overhangArea < 0.15 * normal.overhangArea);

    // Printing on its side: the lattice follows the build direction.
    MeshCheck c3;
    PipelineReport side = runLattice(LatticeType::Octet, true, {1, 0, 0}, &c3);
    CHECK(c3.watertight());
    CHECK(side.overhangArea < 0.03 * side.mesh.area);
}
