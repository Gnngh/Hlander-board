// latticer: command-line front end for the lattice engine.

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>

#include "latticer/pipeline.hpp"
#include "latticer/stl.hpp"
#include "render.hpp"

using namespace lat;

namespace {

const char* kUsage = R"(latticer - lightweight lattice parts for SLS (PA12) and metal LPBF (316L)

Usage:
  latticer run <in.stl> -o <out.stl> [options]   build a latticed part
  latticer info <file.stl>                       mesh statistics and watertightness
  latticer render <file.stl> -o <out.png>        preview image (occlusion + shadows), see below
  latticer gen <box|sphere|cylinder|bracket> <size_mm> -o <out.stl>
                                                 generate a test part
  latticer presets                               list process presets
  latticer lattices [--overhang DEG]             lattice gallery, incl. support-free eligibility

Run options:
  --preset 316L|PA12        process preset (default 316L)
  --mode shell|lattice|solid
                            shell  = skin + lattice inside (default)
                            lattice = exposed lattice clipped to the part, no skin
                            solid  = remesh only
  --shell MM                skin thickness (default: preset)
  --lattice TYPE[:FORM]     see 'latticer lattices'; TPMS FORM sheet|network
  --cell MM                 cell size (default 5)
  --wall MM                 sheet wall / beam diameter (default from preset minimum)
  --net-offset MM           network form: grow (+) or shrink (-) the solid side
  --blend MM                fillet radius between skin and lattice (default auto)
  --rotate X,Y,Z            rotate the lattice (degrees)
  --shift X,Y,Z             shift the lattice origin (mm)
  --grade SRC:NEAR:FAR:DIST grade wall thickness from NEAR to FAR over DIST mm,
                            SRC = skin (depth below the surface) or paint
  --cell-grade SRC:NEAR:FAR:DIST
                            stochastic lattices: cell size NEAR at the source growing to
                            FAR over DIST mm (e.g. paint:2:6:15 = dense at a painted sole)
  --close-beams             voronoi in lattice mode: beams along the surface join the cut
                            beam ends (no dangling strut ends)
  --crease DEG              with --close-beams: border beams along the part's sharp edges
                            (faces meeting at more than DEG; default 30, 0 = none)
  --seed N                  random seed for stochastic lattices (default 1)
Print orientation (the app's build-direction arrow):
  --build-dir X,Y,Z         "up" on the printer, away from the plate (default 0,0,1)
  --support-free            make the lattice print without supports in that direction
                            (struts: removes flat beams, stretches the cell; voronoi:
                            pointed arches + struts; voronoi-cells: pointed cells;
                            all: guard on)
  --overhang DEG            overhang limit from the plate (default: preset, 316L = 45)
  --guard / --no-guard      overhang guard: grow gussets under anything unsupported, inside
                            the part (default: on with --support-free)
  --guard-deg DEG           angle the guard builds at (default: limit + 5)
Painted regions (S Pen emulation; repeat --paint to combine):
  --paint normal:nx,ny,nz[:deg]   faces pointing along a direction
  --paint seed:x,y,z[:deg]        tap-fill: the smooth face nearest a point
  --paint sphere:x,y,z:r          brush dab
  --paint box:x0,y0,z0:x1,y1,z1   faces with centroid in a box
  --paint all
  --align-paint             orient the lattice to the painted surface
  --solid-pad MM            keep material solid within MM of the painted surface
Quality / performance:
  --res MM                  output grid spacing (default: thinnest wall / 4)
  --part-res MM             part distance-field spacing (default auto)
  --threads N               worker threads (default: all cores)
  --json FILE               write a JSON report
  --dry-run                 resolve settings and estimate size only
  --quiet                   no progress output

Render options:
  --size PX                 image size (default 1200)
  --az DEG / --el DEG       camera azimuth around Z (0 = from +X) and elevation (default 35 / 25)
  --fov DEG                 perspective with this field of view (default 0 = orthographic)
  --zoom F                  closer (F > 1)
  --target X,Y,Z            view centre (default: centre of the part)
  --clip "x<V" | "z>V"      drop triangles past a plane (section / one side); repeatable
  --overhang X,Y,Z:DEG      tint faces facing the plate flatter than DEG red (X,Y,Z = up)
  --ao MM                   occlusion radius (default 1.2% of the diagonal, 0 = off)
  --no-shadows              no shadow map
  --supersample N           samples per pixel along each axis (default 2)
)";

[[noreturn]] void die(const std::string& msg) {
    std::fprintf(stderr, "error: %s\n", msg.c_str());
    std::exit(2);
}

float toFloat(const std::string& s, const char* what) {
    try {
        size_t pos;
        float v = std::stof(s, &pos);
        if (pos != s.size()) throw 0;
        return v;
    } catch (...) {
        die(std::string("invalid number for ") + what + ": '" + s + "'");
    }
}

Vec3 toVec(const std::string& s, const char* what) {
    std::vector<std::string> p;
    std::string cur;
    std::istringstream in(s);
    while (std::getline(in, cur, ',')) p.push_back(cur);
    if (p.size() != 3) die(std::string(what) + " expects X,Y,Z");
    return {toFloat(p[0], what), toFloat(p[1], what), toFloat(p[2], what)};
}

std::string human(double v) {
    char buf[64];
    if (v >= 1e9) std::snprintf(buf, sizeof buf, "%.2f G", v / 1e9);
    else if (v >= 1e6) std::snprintf(buf, sizeof buf, "%.2f M", v / 1e6);
    else if (v >= 1e3) std::snprintf(buf, sizeof buf, "%.1f k", v / 1e3);
    else std::snprintf(buf, sizeof buf, "%.0f", v);
    return buf;
}

void printCheck(const MeshCheck& c) {
    std::printf("  triangles      %zu\n  vertices       %zu\n", c.triangles, c.vertices);
    std::printf("  watertight     %s", c.watertight() ? "yes" : "NO");
    if (!c.watertight())
        std::printf(" (boundary edges %zu, non-manifold %zu, mis-oriented %zu)", c.boundaryEdges,
                    c.nonManifoldEdges, c.misorientedEdges);
    std::printf("\n  degenerate     %zu\n", c.degenerate);
}

int cmdInfo(int argc, char** argv) {
    if (argc < 3) die("info needs a file");
    TriMesh m = loadStl(argv[2]);
    Box3 b = m.bounds();
    Vec3 s = b.size();
    std::printf("%s\n", argv[2]);
    printCheck(checkMesh(m));
    std::printf("  size           %.2f x %.2f x %.2f mm\n", s.x, s.y, s.z);
    std::printf("  bounds         (%.2f, %.2f, %.2f) - (%.2f, %.2f, %.2f)\n", b.lo.x, b.lo.y, b.lo.z,
                b.hi.x, b.hi.y, b.hi.z);
    std::printf("  volume         %.1f mm3\n  area           %.1f mm2\n", m.volume(), m.area());
    return 0;
}

int cmdRender(int argc, char** argv) {
    if (argc < 3) die("render needs a file");
    RenderOptions o;
    std::string out;
    for (int i = 3; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) die(a + " needs a value");
            return argv[++i];
        };
        if (a == "-o") out = next();
        else if (a == "--size") o.size = int(toFloat(next(), "--size"));
        else if (a == "--az") o.azimuthDeg = toFloat(next(), "--az");
        else if (a == "--el") o.elevationDeg = toFloat(next(), "--el");
        else if (a == "--fov") o.fovDeg = toFloat(next(), "--fov");
        else if (a == "--zoom") o.zoom = toFloat(next(), "--zoom");
        else if (a == "--target") o.hasTarget = true, o.target = toVec(next(), "--target");
        else if (a == "--ao") o.aoRadius = toFloat(next(), "--ao");
        else if (a == "--no-shadows") o.shadows = false;
        else if (a == "--supersample") o.supersample = int(toFloat(next(), "--supersample"));
        else if (a == "--threads") o.threads = int(toFloat(next(), "--threads"));
        else if (a == "--clip") {
            const std::string c = next();
            if (c.size() < 3 || !std::strchr("xyz", c[0]) || (c[1] != '<' && c[1] != '>'))
                die("--clip expects e.g. \"z>18\" (drops z > 18) or \"x<0\"");
            o.clips.push_back({int(c[0] - 'x'), c[1] == '>', toFloat(c.substr(2), "--clip")});
        } else if (a == "--overhang") {
            const std::string v = next();
            const size_t colon = v.find(':');
            if (colon == std::string::npos) die("--overhang expects X,Y,Z:DEG");
            o.overhang = true;
            o.overhangUp = toVec(v.substr(0, colon), "--overhang");
            o.overhangDeg = toFloat(v.substr(colon + 1), "--overhang");
        } else die("unknown render option '" + a + "'");
    }
    if (out.empty()) die("render needs -o <out.png>");
    if (o.size < 16 || o.size > 8192) die("--size must be 16..8192");
    if (o.supersample < 1 || o.supersample > 4) die("--supersample must be 1..4");
    const auto t0 = std::chrono::steady_clock::now();
    RenderStats st;
    const std::vector<uint8_t> rgb = renderSoup(readStl(argv[2]), o, &st);
    writePng(out, rgb.data(), o.size, o.size);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%s: %s triangles, occlusion radius %.2f mm", out.c_str(), human(double(st.triangles)).c_str(),
                double(st.aoRadius));
    if (o.overhang) std::printf(", %zu overhang triangles", st.overhangTriangles);
    std::printf(" (%.1f s)\n", secs);
    return 0;
}

int cmdGen(int argc, char** argv) {
    if (argc < 4) die("gen needs a shape and a size");
    std::string shape = argv[2];
    float size = toFloat(argv[3], "size");
    std::string out;
    for (int i = 4; i < argc; ++i)
        if (!std::strcmp(argv[i], "-o") && i + 1 < argc) out = argv[++i];
    if (out.empty()) die("gen needs -o <out.stl>");
    TriMesh m;
    if (shape == "box") m = makeBox({0, 0, 0}, {size, size, size});
    else if (shape == "sphere") m = makeSphere({0, 0, 0}, size / 2, 5);
    else if (shape == "cylinder") m = makeCylinder({0, 0, 0}, size / 2, size, 96);
    else if (shape == "bracket") m = makeBracket(size);
    else die("unknown shape '" + shape + "'");
    writeStl(out, m);
    std::printf("wrote %s (%zu triangles)\n", out.c_str(), m.triCount());
    return 0;
}

int cmdPresets() {
    for (Process p : {Process::Metal316L, Process::PA12}) {
        const ProcessPreset& s = processPreset(p);
        std::printf("%-5s %s\n", s.id, s.name);
        std::printf("      min wall %.2f mm, min strut %.2f mm, min cell %.1f mm, shell %.1f mm,\n"
                    "      escape hole %.1f mm, overhang limit %s, density %.2f g/cm3\n",
                    s.minWall, s.minStrut, s.minCell, s.shell, s.escapeHole,
                    s.overhangDeg > 0 ? (std::to_string(int(s.overhangDeg)) + " deg").c_str() : "n/a",
                    s.density);
    }
    return 0;
}

int cmdLattices(int argc, char** argv) {
    float limit = 45;
    for (int i = 2; i < argc; ++i)
        if (!std::strcmp(argv[i], "--overhang") && i + 1 < argc) limit = toFloat(argv[++i], "--overhang");
    std::printf("%-15s %-22s %-6s %-34s %s\n", "id", "name", "family",
                ("support-free at " + std::to_string(int(limit)) + " deg (+5 margin)").c_str(), "look");
    for (const auto& li : latticeCatalogue()) {
        std::string sf;
        if (li.family == LatticeFamily::Tpms) {
            sf = "via guard (thickens flat patches)";
        } else if (li.family == LatticeFamily::Stochastic) {
            sf = li.type == LatticeType::Delaunay  ? "YES  steep random edges only"
                 : li.type == LatticeType::Voronoi ? "YES  pointed arches + struts"
                                                   : "YES  pointed (gothic) cells";
        } else {
            auto beams = strutCell(li.type);
            SupportFreeResult r = makeSupportFree(beams, limit + 5);
            char buf[96];
            if (r.eligible)
                std::snprintf(buf, sizeof buf, "YES  stretch %.2fx, -%d beams", r.zStretch, r.removed);
            else
                std::snprintf(buf, sizeof buf, "no (%s)", r.reason.c_str());
            sf = buf;
            if (sf.size() > 34) sf = sf.substr(0, 31) + "...";
        }
        std::printf("%-15s %-22s %-6s %-34s %s\n", li.id, li.name,
                    li.family == LatticeFamily::Tpms ? "TPMS" : (li.family == LatticeFamily::Strut ? "strut" : "random"),
                    sf.c_str(), li.look);
    }
    return 0;
}

int cmdRun(int argc, char** argv) {
    if (argc < 3) die("run needs an input STL");
    std::string in = argv[2], out, jsonPath;
    Recipe r;
    std::vector<PaintRule> paintRules;
    PipelineOptions opt;
    bool quiet = false;
    for (int i = 3; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) die("missing value after " + a);
            return argv[++i];
        };
        if (a == "-o") out = next();
        else if (a == "--preset") { if (!parseProcess(next(), r.process)) die("unknown preset"); }
        else if (a == "--mode") { if (!parseDesignMode(next(), r.mode)) die("unknown mode"); }
        else if (a == "--shell") r.shell = toFloat(next(), "--shell");
        else if (a == "--lattice") {
            std::string v = next(), form;
            auto c = v.find(':');
            if (c != std::string::npos) { form = v.substr(c + 1); v = v.substr(0, c); }
            if (!parseLatticeType(v, r.lattice)) die("unknown lattice '" + v + "' (see latticer lattices)");
            if (form == "network") r.form = LatticeForm::Network;
            else if (form.empty() || form == "sheet") r.form = LatticeForm::Sheet;
            else die("unknown lattice form '" + form + "'");
        }
        else if (a == "--cell") r.cell = toFloat(next(), "--cell");
        else if (a == "--wall") r.wall = toFloat(next(), "--wall");
        else if (a == "--net-offset") r.networkOffset = toFloat(next(), "--net-offset");
        else if (a == "--blend") r.blend = toFloat(next(), "--blend");
        else if (a == "--rotate") r.rotationDeg = toVec(next(), "--rotate");
        else if (a == "--shift") r.offset = toVec(next(), "--shift");
        else if (a == "--grade" || a == "--cell-grade") {
            std::string v = next();
            std::vector<std::string> p;
            std::string cur;
            std::istringstream s(v);
            while (std::getline(s, cur, ':')) p.push_back(cur);
            if (p.size() != 4) die(a + " expects SRC:NEAR:FAR:DIST");
            WallRamp::Source src = WallRamp::Source::None;
            if (p[0] == "skin") src = WallRamp::Source::Skin;
            else if (p[0] == "paint") src = WallRamp::Source::Paint;
            else die(a + " source must be skin or paint");
            const float nearV = toFloat(p[1], (a + " near").c_str()), farV = toFloat(p[2], (a + " far").c_str());
            const float dist = toFloat(p[3], (a + " distance").c_str());
            if (a == "--grade") r.ramp = {src, nearV, farV, dist};
            else r.cellRamp = {src, nearV, farV, dist};
        }
        else if (a == "--close-beams") r.closeBeams = true;
        else if (a == "--crease") r.creaseDeg = toFloat(next(), "--crease");
        else if (a == "--seed") r.randomSeed = uint32_t(toFloat(next(), "--seed"));
        else if (a == "--paint") {
            PaintRule rule;
            std::string err;
            if (!parsePaintRule(next(), rule, err)) die(err);
            paintRules.push_back(rule);
        }
        else if (a == "--align-paint") r.alignToPaint = true;
        else if (a == "--build-dir") r.buildDir = toVec(next(), "--build-dir");
        else if (a == "--support-free") r.supportFree = true;
        else if (a == "--overhang") r.overhangDeg = toFloat(next(), "--overhang");
        else if (a == "--guard") r.guard = 1;
        else if (a == "--no-guard") r.guard = 0;
        else if (a == "--guard-deg") r.guardDeg = toFloat(next(), "--guard-deg");
        else if (a == "--solid-pad") r.solidPad = toFloat(next(), "--solid-pad");
        else if (a == "--res") r.voxel = toFloat(next(), "--res");
        else if (a == "--part-res") r.partVoxel = toFloat(next(), "--part-res");
        else if (a == "--threads") opt.threads = int(toFloat(next(), "--threads"));
        else if (a == "--json") jsonPath = next();
        else if (a == "--dry-run") opt.dryRun = true;
        else if (a == "--quiet") quiet = true;
        else die("unknown option '" + a + "' (see latticer help)");
    }
    if (out.empty() && !opt.dryRun) die("run needs -o <out.stl>");

    const auto t0 = std::chrono::steady_clock::now();
    TriMesh part = loadStl(in);
    std::vector<uint32_t> painted;
    if (!paintRules.empty()) {
        Bvh bvh;
        bvh.build(part);
        painted = selectTriangles(part, bvh, paintRules);
        if (painted.empty()) die("--paint rules selected no triangles");
    }

    StlStreamWriter writer;
    if (!opt.dryRun) writer.open(out);
    std::mutex progressMutex;
    std::string lastStage;
    int lastPct = -1;
    ProgressFn progress;
    if (!quiet) {
        progress = [&](const std::string& stage, double f) {
            std::lock_guard<std::mutex> lock(progressMutex);
            int pct = int(f * 100);
            if (stage != lastStage || pct != lastPct) {
                std::fprintf(stderr, "\r%-28s %3d%%", stage.c_str(), pct);
                if (pct >= 100) std::fprintf(stderr, "\n");
                std::fflush(stderr);
                lastStage = stage;
                lastPct = pct;
            }
        };
    }
    PipelineReport rep = runPipeline(
        part, painted, r, [&](const Triangle* t, size_t n) { writer.write(t, n); }, opt, progress);
    if (!opt.dryRun) writer.close();
    const double total =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    const Recipe& rc = rep.resolved.r;
    const Vec3 sz = rep.partBounds.size();
    std::printf("\nInput     %s  (%.1f x %.1f x %.1f mm, %zu tris%s)\n", in.c_str(), sz.x, sz.y, sz.z,
                rep.partCheck.triangles, rep.partCheck.watertight() ? "" : ", NOT watertight");
    std::printf("Process   %s\n", rep.resolved.preset.name);
    const bool strut = rep.resolved.info.family == LatticeFamily::Strut;
    const bool tpms = rep.resolved.info.family == LatticeFamily::Tpms;
    const bool beamLike = strut || (!tpms && rc.lattice != LatticeType::VoronoiCells);
    std::printf("Design    %s, %s%s, cell %.2f mm, %s %.2f mm, shell %.2f mm, blend %.2f mm\n",
                designModeName(rc.mode), rep.resolved.info.name,
                !tpms ? "" : (rc.form == LatticeForm::Sheet ? " sheet" : " network"), rc.cell,
                beamLike ? "beam" : "wall", rc.wall, rc.shell, rc.blend);
    const Vec3 bd = rep.resolved.buildDir;
    std::printf("Build     up = (%.2f, %.2f, %.2f)", bd.x, bd.y, bd.z);
    if (rep.resolved.overhangDeg > 0) std::printf(", overhang limit %.0f deg", rep.resolved.overhangDeg);
    if (rc.supportFree && strut)
        std::printf(", SUPPORT-FREE (cell stretched %.2fx up, %d flat beams removed, flattest beam %.0f deg)",
                    rep.resolved.zStretch, rep.resolved.removedBeams, rep.resolved.minBeamAngleDeg);
    else if (rc.supportFree && rep.resolved.info.family == LatticeFamily::Stochastic)
        std::printf(", SUPPORT-FREE (cells %.1fx taller, every beam/ceiling >= %.0f deg)", rep.resolved.zStretch,
                    rep.resolved.minBeamAngleDeg);
    else if (rc.supportFree)
        std::printf(", SUPPORT-FREE (upright lattice)");
    else if (strut)
        std::printf(", flattest beam %.0f deg", rep.resolved.minBeamAngleDeg);
    if (rep.resolved.guard) std::printf(", guard at %.0f deg", rep.resolved.guardDeg);
    std::printf("\n");
    if (rc.ramp.source != WallRamp::Source::None)
        std::printf("Grading   wall %.2f -> %.2f mm over %.1f mm from %s\n", rc.ramp.nearWall,
                    rc.ramp.farWall, rc.ramp.distance,
                    rc.ramp.source == WallRamp::Source::Skin ? "skin" : "painted surface");
    if (!painted.empty())
        std::printf("Painted   %zu triangles, %.1f mm2, normal (%.2f, %.2f, %.2f)%s%s\n", painted.size(),
                    rep.paint.area, rep.paint.normal.x, rep.paint.normal.y, rep.paint.normal.z,
                    rc.alignToPaint ? ", lattice aligned" : "",
                    rc.solidPad > 0 ? (", solid pad " + std::to_string(rc.solidPad).substr(0, 4) + " mm").c_str() : "");
    if (rc.cellRamp.source != WallRamp::Source::None)
        std::printf("Cells     %.2f -> %.2f mm over %.1f mm from %s\n", rc.cellRamp.nearCell, rc.cellRamp.farCell,
                    rc.cellRamp.distance, rc.cellRamp.source == WallRamp::Source::Skin ? "skin" : "painted surface");
    if (rep.seeds) {
        std::printf("Random    %zu seeds, %zu beams (%.1f s)\n", rep.seeds, rep.beams, rep.secondsLattice);
        if (rc.closeBeams && rc.lattice == LatticeType::Voronoi)
            std::printf("Surface   %zu closing beams trace the cells on the surface (%zu junctions)%s\n",
                        rep.closingBeams, rep.traceJunctions,
                        rep.creaseCurves ? (", " + std::to_string(rep.creaseCurves) + " sharp edges bordered").c_str() : "");
        if (rc.supportFree && rc.lattice == LatticeType::Voronoi)
            std::printf("Support   %zu flat edges made pointed arches, %zu struts under hanging nodes, %zu left "
                        "to the guard; every beam >= %.0f deg\n",
                        rep.arches, rep.supportStruts, rep.unsupportedNodes, rep.resolved.minBeamAngleDeg);
        if (rc.supportFree && rc.lattice == LatticeType::VoronoiCells)
            std::printf("Support   pointed cells: vertical walls, roofs >= %.0f deg, %.1fx taller than wide\n",
                        rep.resolved.minBeamAngleDeg, rep.resolved.zStretch);
    }
    std::printf("Grid      %.3f mm (part field %.3f mm)\n", rc.voxel, rc.partVoxel);
    if (opt.dryRun) {
        std::printf("Estimate  ~%s triangles (~%.0f MB STL)\n", human(rep.estimatedTriangles).c_str(),
                    rep.estimatedTriangles * 50 / 1e6);
    } else {
        std::printf("Output    %s  (%s triangles, %.1f MB)\n", out.c_str(),
                    human(double(rep.mesh.triangles)).c_str(), (84 + 50.0 * rep.mesh.triangles) / 1e6);
        std::printf("Mass      %.2f g -> %.2f g  (%.1f%% lighter)\n", rep.partMass, rep.outputMass,
                    rep.weightSaved * 100);
        if (rep.overhangChecked) {
            const double total = rep.mesh.area;
            std::printf("Overhang  %.1f mm2 below %.0f deg (%.2f%% of the surface; %.0f mm2 faces down, "
                        "%.0f mm2 on the plate)\n",
                        rep.overhangArea, rep.resolved.overhangDeg,
                        total > 0 ? 100.0 * rep.overhangArea / total : 0.0, rep.downFacingArea, rep.plateArea);
        }
        if (rep.layered) {
            const SupportStats& s = rep.support;
            std::printf("Support   layer check: %.1f mm2 of the design has nothing within %.0f deg below it\n",
                        s.unsupportedArea, rep.resolved.overhangDeg);
            if (rep.resolved.guard)
                std::printf("Guard     added %.1f mm3 (%.2f g); still unsupported: %.1f mm2 inside the part, "
                            "%.1f mm2 on its outer surface\n",
                            s.addedVolume, rep.guardMass, s.residualInterior, s.residualExterior);
            else if (s.unsupportedArea > 0)
                std::printf("          (%.1f mm2 inside the part, %.1f mm2 on its outer surface; --guard fixes "
                            "the inside)\n", s.residualInterior, s.residualExterior);
        }
        std::printf("Time      %.1f s total (fields %.1f s, meshing %.1f s), field memory %.0f MB\n",
                    total, rep.secondsFields, rep.secondsMeshing, rep.fieldMemoryBytes / 1048576.0);
    }
    for (const auto& w : rep.warnings) std::printf("Warning   %s\n", w.c_str());
    if (!jsonPath.empty()) {
        std::ofstream j(jsonPath);
        j << reportToJson(rep);
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fputs(kUsage, stdout);
        return 1;
    }
    std::string cmd = argv[1];
    try {
        if (cmd == "run") return cmdRun(argc, argv);
        if (cmd == "info") return cmdInfo(argc, argv);
        if (cmd == "render") return cmdRender(argc, argv);
        if (cmd == "gen") return cmdGen(argc, argv);
        if (cmd == "presets") return cmdPresets();
        if (cmd == "lattices") return cmdLattices(argc, argv);
        if (cmd == "help" || cmd == "--help" || cmd == "-h") {
            std::fputs(kUsage, stdout);
            return 0;
        }
    } catch (const std::exception& e) {
        die(e.what());
    }
    die("unknown command '" + cmd + "' (see latticer help)");
}
