#include "latticer/pipeline.hpp"

#include <chrono>
#include <cmath>
#include <limits>
#include <cstdio>
#include <sstream>
#include <stdexcept>

namespace lat {

namespace {

double secondsSince(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

std::string fmt(const char* f, double a) {
    char buf[256];
    std::snprintf(buf, sizeof buf, f, a);
    return buf;
}

}  // namespace

double estimateTriangles(const ResolvedRecipe& rr, double partVolume, double partArea) {
    const Recipe& r = rr.r;
    const double h = r.voxel;
    double area = partArea;  // outer skin
    if (r.mode != DesignMode::Solid) {
        double innerVol = partVolume;
        if (r.mode == DesignMode::ShellInfill) {
            innerVol = std::max(0.0, partVolume - partArea * r.shell);
            area *= 2;  // inner face of the skin
        }
        if (rr.info.family == LatticeFamily::Stochastic) {
            const double s = 0.5 * (rr.minCell + rr.maxCell);
            if (r.lattice == LatticeType::VoronoiCells) area += innerVol * 2 * 2.9 / s;
            else area += innerVol * (r.lattice == LatticeType::Delaunay ? 10.0 : 5.8) / (s * s) * kPi * r.wall;
        } else if (rr.info.family == LatticeFamily::Strut) {
            const double len = strutLengthPerCell(rr.beams, rr.zStretch) * r.cell;  // per cell
            const double cellVol = double(r.cell) * r.cell * r.cell * rr.zStretch;
            area += innerVol * len * kPi * r.wall / cellVol;
        } else {
            const double perVolume = tpmsAreaFactor(rr.info.tpms) / r.cell;
            area += innerVol * perVolume * (r.form == LatticeForm::Sheet ? 2.0 : 1.0);
        }
    }
    // Marching cubes emits roughly one triangle per 0.45 h^2 of surface.
    return area / (0.45 * h * h);
}

PipelineReport runPipeline(const TriMesh& part, const std::vector<uint32_t>& painted,
                           const Recipe& recipe, const TriangleSink& sink,
                           const PipelineOptions& opt, const ProgressFn& progress) {
    PipelineReport rep;
    if (part.triCount() == 0) throw std::invalid_argument("input part has no triangles");
    rep.resolved = resolveRecipe(recipe);
    const Recipe& r = rep.resolved.r;
    rep.partBounds = part.bounds();
    rep.partVolume = part.volume();
    rep.partArea = part.area();
    rep.partCheck = checkMesh(part);
    rep.paintedTriangles = painted.size();
    rep.warnings = validateRecipe(rep.resolved, rep.partBounds);
    if (rep.partVolume < 0) {
        rep.warnings.push_back("input mesh is inside-out (negative volume); results may be inverted");
        rep.partVolume = -rep.partVolume;
    }
    if (!rep.partCheck.watertight())
        rep.warnings.push_back("input mesh is not watertight; inside/outside uses the generalized "
                               "winding number, check the result");
    if (rep.resolved.usesPaint && painted.empty())
        throw std::invalid_argument("recipe uses a painted region but nothing is painted");

    rep.estimatedTriangles = estimateTriangles(rep.resolved, rep.partVolume, rep.partArea);
    if (rep.estimatedTriangles > 50e6)
        rep.warnings.push_back(fmt("large output: ~%.0f million triangles", rep.estimatedTriangles / 1e6) +
                               fmt(" (~%.1f GB STL); consider a larger cell or coarser --res",
                                   rep.estimatedTriangles * 50 / 1e9));

    const auto t0 = std::chrono::steady_clock::now();
    Bvh bvh;
    bvh.build(part);

    // Part distance field: the band must cover the skin, the blend and a little margin.
    const bool skinRamp = r.ramp.source == WallRamp::Source::Skin || r.cellRamp.source == WallRamp::Source::Skin;
    const float diag = rep.partBounds.diagonal();
    DistanceFieldParams pp;
    pp.voxel = r.partVoxel;
    pp.band = (r.mode == DesignMode::ShellInfill ? r.shell : 0.0f) + r.blend + 3 * r.partVoxel;
    pp.isSigned = true;
    pp.coarseVoxel = skinRamp ? std::max(diag / 128.0f, r.partVoxel * 4) : 0.0f;
    pp.domain = rep.partBounds.padded(pp.band + r.partVoxel);
    pp.threads = opt.threads;

    DistanceField paintField;
    Bvh paintBvh;
    Frame paintFrame;
    const bool usePaint = rep.resolved.usesPaint && !painted.empty();
    if (!painted.empty()) rep.paint = paintInfo(part, painted);

    if (opt.dryRun) {
        rep.program = buildProgram(rep.resolved, rep.partBounds, usePaint ? &paintFrame : nullptr).disassemble();
        return rep;
    }

    DistanceField partField;
    partField.build(bvh, pp, progress ? [&](const std::string& s, double f) { progress("part " + s, f); }
                                      : ProgressFn{});

    if (usePaint) {
        paintBvh.build(part, &painted);
        DistanceFieldParams qp;
        qp.voxel = r.partVoxel;
        qp.band = r.solidPad + r.blend + 3 * r.partVoxel;
        qp.isSigned = false;
        const bool paintRamp =
            r.ramp.source == WallRamp::Source::Paint || r.cellRamp.source == WallRamp::Source::Paint;
        qp.coarseVoxel = paintRamp ? std::max(diag / 128.0f, r.partVoxel * 4) : 0.0f;
        qp.domain = pp.domain;
        qp.threads = opt.threads;
        paintField.build(paintBvh, qp, progress ? [&](const std::string& s, double f) { progress("paint " + s, f); }
                                                : ProgressFn{});
        // Lattice frame: Z along the painted surface's average normal, origin on the surface.
        paintFrame = Frame::fromNormal(rep.paint.centroid, rep.paint.normal);
    }
    rep.fieldMemoryBytes = partField.memoryBytes() + paintField.memoryBytes();
    rep.secondsFields = secondsSince(t0);

    StochasticLattice stochastic;
    const bool isStochastic = rep.resolved.info.family == LatticeFamily::Stochastic && r.mode != DesignMode::Solid;
    if (isStochastic) {
        const auto ts = std::chrono::steady_clock::now();
        if (progress) progress("seeds + Voronoi", 0.0);
        buildStochastic(rep.resolved, rep.partBounds, bvh, partField, usePaint ? &paintField : nullptr, opt.threads,
                        stochastic);
        if (progress) progress("seeds + Voronoi", 1.0);
        rep.seeds = stochastic.interiorSeeds;
        rep.beams = stochastic.beams.size();
        rep.closingBeams = stochastic.closingBeams;
        rep.traceJunctions = stochastic.traceJunctions;
        rep.creaseCurves = stochastic.creaseCurves;
        rep.arches = stochastic.arches;
        rep.supportStruts = stochastic.supportStruts;
        rep.unsupportedNodes = stochastic.unsupportedNodes;
        rep.fieldMemoryBytes += stochastic.memoryBytes();
        rep.secondsLattice = secondsSince(ts);
    }

    const Program prog = buildProgram(rep.resolved, rep.partBounds, usePaint ? &paintFrame : nullptr);
    rep.program = prog.disassemble();
    FieldContext ctx;
    ctx.part = &partField;
    if (usePaint) ctx.paint.push_back(&paintField);
    ctx.beams.push_back(&stochastic.beams);
    ctx.seeds.push_back(&stochastic.walls);

    MeshParams mp;
    mp.voxel = r.voxel;
    mp.domain = rep.partBounds.padded(2 * r.voxel);
    mp.chunkCells = opt.chunkCells;
    mp.threads = opt.threads;
    // Overhang check on the fly: classify every output triangle by how it faces the plate.
    const Vec3 up = rep.resolved.buildDir;
    rep.overhangChecked = rep.resolved.overhangDeg > 0;
    const float cosLimit = std::cos(rep.resolved.overhangDeg * kPi / 180.0f);
    float plate = std::numeric_limits<float>::max();
    for (const auto& v : part.verts) plate = std::min(plate, dot(v, up));
    const float plateTol = 1.5f * r.voxel;
    TriangleSink checkedSink = sink;
    if (rep.overhangChecked) {
        checkedSink = [&](const Triangle* tris, size_t n) {
            for (size_t i = 0; i < n; ++i) {
                const Triangle& t = tris[i];
                const Vec3 c = cross(t.v[1] - t.v[0], t.v[2] - t.v[0]);
                const float len = length(c);
                if (len <= 0) continue;
                const double area = 0.5 * len;
                if (std::max({dot(t.v[0], up), dot(t.v[1], up), dot(t.v[2], up)}) <= plate + plateTol) {
                    rep.plateArea += area;
                    continue;
                }
                const float facing = dot(c, up) / len;  // -1 = facing straight down
                if (facing < 0) rep.downFacingArea += area;
                if (-facing > cosLimit) rep.overhangArea += area;
            }
            sink(tris, n);
        };
    }

    const auto t1 = std::chrono::steady_clock::now();
    const ChunkSkip skip = [&](const Box3& box) { return partField.boxOutside(box); };
    rep.layered = opt.layers && rep.overhangChecked;
    if (rep.resolved.guard && !rep.layered)
        throw std::invalid_argument("the overhang guard needs layer meshing (an overhang limit)");
    if (rep.layered) {
        // Grid aligned with the build direction: every grid layer is a printer layer.
        LayerMeshParams lp;
        lp.frame = buildFrame(up);
        Box3 local;
        for (const auto& v : part.verts) local.expand(lp.frame.toLocal(v));
        lp.localDomain = local.padded(2 * r.voxel);
        lp.voxel = r.voxel;
        lp.threads = opt.threads;
        lp.support.analyze = true;
        lp.support.guard = rep.resolved.guard;
        lp.support.overhangDeg = rep.resolved.overhangDeg;
        lp.support.guardDeg = rep.resolved.guardDeg;
        lp.support.plateZ = local.lo.z;
        lp.support.part = &partField;
        rep.mesh = meshFieldLayered(prog, ctx, lp, checkedSink, &rep.support, skip, progress);
    } else {
        rep.mesh = meshField(prog, ctx, mp, checkedSink, skip, progress);
    }
    rep.secondsMeshing = secondsSince(t1);

    const double density = rep.resolved.preset.density / 1000.0;  // g/mm^3
    rep.partMass = rep.partVolume * density;
    rep.outputMass = rep.mesh.volume * density;
    rep.weightSaved = rep.partVolume > 0 ? 1.0 - rep.mesh.volume / rep.partVolume : 0.0;
    rep.guardMass = rep.support.addedVolume * density;
    return rep;
}

std::string reportToJson(const PipelineReport& r) {
    std::ostringstream o;
    auto esc = [](const std::string& s) {
        std::string out;
        for (char c : s) {
            if (c == '"' || c == '\\') out += '\\';
            if (c == '\n') { out += "\\n"; continue; }
            out += c;
        }
        return out;
    };
    const Recipe& rc = r.resolved.r;
    o << "{\n";
    o << "  \"process\": \"" << r.resolved.preset.id << "\",\n";
    o << "  \"mode\": \"" << designModeName(rc.mode) << "\",\n";
    o << "  \"lattice\": \"" << r.resolved.info.id << "\",\n";
    o << "  \"support_free\": " << (rc.supportFree ? "true" : "false") << ",\n";
    o << "  \"z_stretch\": " << r.resolved.zStretch << ",\n";
    o << "  \"build_dir\": [" << r.resolved.buildDir.x << ", " << r.resolved.buildDir.y << ", " << r.resolved.buildDir.z << "],\n";
    o << "  \"overhang_limit_deg\": " << r.resolved.overhangDeg << ",\n";
    o << "  \"overhang_area_mm2\": " << r.overhangArea << ",\n";
    o << "  \"down_facing_area_mm2\": " << r.downFacingArea << ",\n";
    o << "  \"layered\": " << (r.layered ? "true" : "false") << ",\n";
    o << "  \"guard\": " << (r.resolved.guard ? "true" : "false") << ",\n";
    o << "  \"guard_deg\": " << r.resolved.guardDeg << ",\n";
    o << "  \"unsupported_area_mm2\": " << r.support.unsupportedArea << ",\n";
    o << "  \"residual_interior_mm2\": " << r.support.residualInterior << ",\n";
    o << "  \"residual_exterior_mm2\": " << r.support.residualExterior << ",\n";
    o << "  \"guard_volume_mm3\": " << r.support.addedVolume << ",\n";
    o << "  \"guard_mass_g\": " << r.guardMass << ",\n";
    o << "  \"seeds\": " << r.seeds << ",\n";
    o << "  \"closing_beams\": " << r.closingBeams << ",\n";
    o << "  \"trace_junctions\": " << r.traceJunctions << ",\n";
    o << "  \"crease_borders\": " << r.creaseCurves << ",\n";
    o << "  \"arches\": " << r.arches << ",\n";
    o << "  \"support_struts\": " << r.supportStruts << ",\n";
    o << "  \"unsupported_nodes\": " << r.unsupportedNodes << ",\n";
    o << "  \"beams\": " << r.beams << ",\n";
    o << "  \"seconds_lattice\": " << r.secondsLattice << ",\n";
    o << "  \"form\": \"" << (rc.form == LatticeForm::Sheet ? "sheet" : "network") << "\",\n";
    o << "  \"cell_mm\": " << rc.cell << ",\n";
    o << "  \"wall_mm\": " << rc.wall << ",\n";
    o << "  \"shell_mm\": " << rc.shell << ",\n";
    o << "  \"blend_mm\": " << rc.blend << ",\n";
    o << "  \"voxel_mm\": " << rc.voxel << ",\n";
    o << "  \"part_voxel_mm\": " << rc.partVoxel << ",\n";
    o << "  \"part_volume_mm3\": " << r.partVolume << ",\n";
    o << "  \"part_mass_g\": " << r.partMass << ",\n";
    o << "  \"output_volume_mm3\": " << r.mesh.volume << ",\n";
    o << "  \"output_mass_g\": " << r.outputMass << ",\n";
    o << "  \"weight_saved\": " << r.weightSaved << ",\n";
    o << "  \"triangles\": " << r.mesh.triangles << ",\n";
    o << "  \"estimated_triangles\": " << uint64_t(r.estimatedTriangles) << ",\n";
    o << "  \"painted_triangles\": " << r.paintedTriangles << ",\n";
    o << "  \"painted_area_mm2\": " << r.paint.area << ",\n";
    o << "  \"seconds_fields\": " << r.secondsFields << ",\n";
    o << "  \"seconds_meshing\": " << r.secondsMeshing << ",\n";
    o << "  \"field_memory_mb\": " << r.fieldMemoryBytes / 1048576.0 << ",\n";
    o << "  \"warnings\": [";
    for (size_t i = 0; i < r.warnings.size(); ++i)
        o << (i ? ", " : "") << "\"" << esc(r.warnings[i]) << "\"";
    o << "]\n}\n";
    return o.str();
}

}  // namespace lat
