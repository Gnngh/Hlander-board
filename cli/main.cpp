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

using namespace lat;

namespace {

const char* kUsage = R"(latticer - lightweight lattice parts for SLS (PA12) and metal LPBF (316L)

Usage:
  latticer run <in.stl> -o <out.stl> [options]   build a latticed part
  latticer info <file.stl>                       mesh statistics and watertightness
  latticer gen <box|sphere|cylinder|bracket> <size_mm> -o <out.stl>
                                                 generate a test part
  latticer presets                               list process presets

Run options:
  --preset 316L|PA12        process preset (default 316L)
  --mode shell|lattice|solid
                            shell  = skin + lattice inside (default)
                            lattice = exposed lattice clipped to the part, no skin
                            solid  = remesh only
  --shell MM                skin thickness (default: preset)
  --lattice TYPE[:FORM]     gyroid | diamond | schwarzp | neovius ; FORM sheet|network
  --cell MM                 cell size (default 5)
  --wall MM                 sheet wall thickness (default 1.25 x preset minimum)
  --net-offset MM           network form: grow (+) or shrink (-) the solid side
  --blend MM                fillet radius between skin and lattice (default auto)
  --rotate X,Y,Z            rotate the lattice (degrees)
  --shift X,Y,Z             shift the lattice origin (mm)
  --grade SRC:NEAR:FAR:DIST grade wall thickness from NEAR to FAR over DIST mm,
                            SRC = skin (depth below the surface) or paint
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
            if (!parseTpmsType(v, r.lattice)) die("unknown lattice '" + v + "'");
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
        else if (a == "--grade") {
            std::string v = next();
            std::vector<std::string> p;
            std::string cur;
            std::istringstream s(v);
            while (std::getline(s, cur, ':')) p.push_back(cur);
            if (p.size() != 4) die("--grade expects SRC:NEAR:FAR:DIST");
            if (p[0] == "skin") r.ramp.source = WallRamp::Source::Skin;
            else if (p[0] == "paint") r.ramp.source = WallRamp::Source::Paint;
            else die("--grade source must be skin or paint");
            r.ramp.nearWall = toFloat(p[1], "--grade near");
            r.ramp.farWall = toFloat(p[2], "--grade far");
            r.ramp.distance = toFloat(p[3], "--grade distance");
        }
        else if (a == "--paint") {
            PaintRule rule;
            std::string err;
            if (!parsePaintRule(next(), rule, err)) die(err);
            paintRules.push_back(rule);
        }
        else if (a == "--align-paint") r.alignToPaint = true;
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
    std::printf("Design    %s, %s %s, cell %.2f mm, wall %.2f mm, shell %.2f mm, blend %.2f mm\n",
                designModeName(rc.mode), tpmsName(rc.lattice),
                rc.form == LatticeForm::Sheet ? "sheet" : "network", rc.cell, rc.wall, rc.shell, rc.blend);
    if (rc.ramp.source != WallRamp::Source::None)
        std::printf("Grading   wall %.2f -> %.2f mm over %.1f mm from %s\n", rc.ramp.nearWall,
                    rc.ramp.farWall, rc.ramp.distance,
                    rc.ramp.source == WallRamp::Source::Skin ? "skin" : "painted surface");
    if (!painted.empty())
        std::printf("Painted   %zu triangles, %.1f mm2, normal (%.2f, %.2f, %.2f)%s%s\n", painted.size(),
                    rep.paint.area, rep.paint.normal.x, rep.paint.normal.y, rep.paint.normal.z,
                    rc.alignToPaint ? ", lattice aligned" : "",
                    rc.solidPad > 0 ? (", solid pad " + std::to_string(rc.solidPad).substr(0, 4) + " mm").c_str() : "");
    std::printf("Grid      %.3f mm (part field %.3f mm)\n", rc.voxel, rc.partVoxel);
    if (opt.dryRun) {
        std::printf("Estimate  ~%s triangles (~%.0f MB STL)\n", human(rep.estimatedTriangles).c_str(),
                    rep.estimatedTriangles * 50 / 1e6);
    } else {
        std::printf("Output    %s  (%s triangles, %.1f MB)\n", out.c_str(),
                    human(double(rep.mesh.triangles)).c_str(), (84 + 50.0 * rep.mesh.triangles) / 1e6);
        std::printf("Mass      %.2f g -> %.2f g  (%.1f%% lighter)\n", rep.partMass, rep.outputMass,
                    rep.weightSaved * 100);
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
        if (cmd == "gen") return cmdGen(argc, argv);
        if (cmd == "presets") return cmdPresets();
        if (cmd == "help" || cmd == "--help" || cmd == "-h") {
            std::fputs(kUsage, stdout);
            return 0;
        }
    } catch (const std::exception& e) {
        die(e.what());
    }
    die("unknown command '" + cmd + "' (see latticer help)");
}
