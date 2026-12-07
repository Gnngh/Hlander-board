#include "latticer/recipe.hpp"

#include <cstdio>
#include <stdexcept>

namespace lat {

namespace {

const ProcessPreset kPresets[] = {
    // id      name                     wall  strut cell  shell hole  overhang density
    {"316L", "316L stainless (LPBF)", 0.40f, 0.50f, 2.5f, 1.0f, 1.5f, 45.0f, 7.95f},
    {"PA12", "PA12 nylon (SLS)", 0.80f, 1.00f, 3.5f, 1.5f, 4.0f, 0.0f, 1.01f},
};

std::string fmt(const char* f, double a, double b = 0, double c = 0) {
    char buf[256];
    std::snprintf(buf, sizeof buf, f, a, b, c);
    return buf;
}

}  // namespace

const ProcessPreset& processPreset(Process p) { return kPresets[int(p)]; }

bool parseProcess(const std::string& s, Process& out) {
    if (s == "316L" || s == "316l" || s == "metal") { out = Process::Metal316L; return true; }
    if (s == "PA12" || s == "pa12" || s == "sls") { out = Process::PA12; return true; }
    return false;
}

const char* designModeName(DesignMode m) {
    switch (m) {
        case DesignMode::ShellInfill: return "shell";
        case DesignMode::LatticeOnly: return "lattice";
        case DesignMode::Solid: return "solid";
    }
    return "?";
}

bool parseDesignMode(const std::string& s, DesignMode& out) {
    for (DesignMode m : {DesignMode::ShellInfill, DesignMode::LatticeOnly, DesignMode::Solid})
        if (s == designModeName(m)) { out = m; return true; }
    return false;
}

float tpmsAreaFactor(TpmsType t) {
    switch (t) {
        case TpmsType::Gyroid: return 3.09f;
        case TpmsType::Diamond: return 3.84f;
        case TpmsType::SchwarzP: return 2.35f;
        case TpmsType::Neovius: return 3.50f;
    }
    return 3.0f;
}

ResolvedRecipe resolveRecipe(const Recipe& in) {
    ResolvedRecipe rr;
    rr.r = in;
    rr.preset = processPreset(in.process);
    rr.info = latticeInfo(in.lattice);
    Recipe& r = rr.r;
    const bool strut = rr.info.family == LatticeFamily::Strut;
    if (!(r.cell > 0)) throw std::invalid_argument("cell size must be positive");
    if (length(r.buildDir) < 1e-6f) throw std::invalid_argument("build direction must be non-zero");
    rr.buildDir = normalize(r.buildDir);
    rr.overhangDeg = r.overhangDeg >= 0 ? r.overhangDeg : rr.preset.overhangDeg;
    rr.guard = r.guard < 0 ? r.supportFree : r.guard > 0;
    if ((r.supportFree || rr.guard) && rr.overhangDeg <= 0) rr.overhangDeg = 45.0f;
    if (rr.overhangDeg >= 89.0f) throw std::invalid_argument("overhang limit must be below 89 deg");
    rr.guardDeg = r.guardDeg > 0 ? r.guardDeg : std::min(rr.overhangDeg + r.supportFreeMarginDeg, 89.0f);
    if (rr.guard && rr.guardDeg < rr.overhangDeg)
        throw std::invalid_argument("guard angle must be at least the overhang limit");

    if (r.shell < 0) r.shell = rr.preset.shell;
    if (r.wall < 0) r.wall = strut ? rr.preset.minStrut * 1.3f : rr.preset.minWall * 1.25f;
    if (r.ramp.source != WallRamp::Source::None) {
        if (r.ramp.nearWall <= 0) r.ramp.nearWall = r.wall;
        if (r.ramp.farWall <= 0) r.ramp.farWall = r.wall;
    }
    if (r.blend < 0) r.blend = r.mode == DesignMode::ShellInfill ? std::min(r.shell, r.cell * 0.15f) : 0.0f;

    if (strut && r.mode != DesignMode::Solid) {
        rr.beams = strutCell(r.lattice);
        if (r.supportFree) {
            SupportFreeResult sf = makeSupportFree(rr.beams, rr.overhangDeg + r.supportFreeMarginDeg);
            if (!sf.eligible)
                throw std::invalid_argument(std::string(rr.info.name) + " cannot be made support-free: " +
                                            sf.reason + " (run 'latticer lattices' for eligible ones)");
            rr.beams = sf.segments;
            rr.zStretch = sf.zStretch;
            rr.removedBeams = sf.removed;
        }
        rr.minBeamAngleDeg = minStrutAngleDeg(rr.beams, rr.zStretch);
    }
    // TPMS in support-free mode: the lattice stays upright (spins about the build axis only)
    // and the overhang guard thickens the shallow down-facing patches.
    const bool graded = r.ramp.source != WallRamp::Source::None;
    float minFeature = r.mode == DesignMode::Solid ? 1.0f : r.wall;
    float maxFeature = r.wall;
    if (!strut && r.form == LatticeForm::Network) minFeature = maxFeature = r.cell * 0.25f;
    if (graded && (strut || r.form == LatticeForm::Sheet)) {
        minFeature = std::min(r.ramp.nearWall, r.ramp.farWall);
        maxFeature = std::max(r.ramp.nearWall, r.ramp.farWall);
    }
    if (r.mode == DesignMode::ShellInfill) minFeature = std::min(minFeature, r.shell);
    rr.minFeature = minFeature;
    rr.maxFeature = maxFeature;

    if (r.voxel <= 0) r.voxel = clampf(minFeature / 4.0f, 0.02f, 0.25f);
    if (r.partVoxel <= 0) {
        // The part field only needs to resolve the skin and the part's own edges.
        float pv = r.mode == DesignMode::ShellInfill ? r.shell / 5.0f : 0.2f;
        r.partVoxel = clampf(std::max(pv, r.voxel), r.voxel, 0.25f);
    }
    rr.usesPaint = r.alignToPaint || r.solidPad > 0 || r.ramp.source == WallRamp::Source::Paint;
    return rr;
}

double latticeRelativeDensity(const ResolvedRecipe& rr) {
    const Recipe& r = rr.r;
    if (rr.info.family == LatticeFamily::Strut) {
        const double d = r.wall;
        return strutLengthPerCell(rr.beams, rr.zStretch) * r.cell * kPi * d * d / 4.0 /
               (double(r.cell) * r.cell * r.cell * rr.zStretch);
    }
    if (r.form == LatticeForm::Network) return 0.5;
    return r.wall * tpmsAreaFactor(rr.info.tpms) / r.cell;
}

std::vector<std::string> validateRecipe(const ResolvedRecipe& rr, const Box3& bounds) {
    std::vector<std::string> w;
    const Recipe& r = rr.r;
    const ProcessPreset& p = rr.preset;
    if (r.mode == DesignMode::Solid) return w;
    const bool strut = rr.info.family == LatticeFamily::Strut;
    if (strut) {
        const float dmin = r.ramp.source != WallRamp::Source::None ? std::min(r.ramp.nearWall, r.ramp.farWall) : r.wall;
        if (dmin < p.minStrut)
            w.push_back(fmt("beam diameter %.2f mm is below the %.2f mm minimum for this process", dmin, p.minStrut));
        if (rr.maxFeature > r.cell * 0.35f)
            w.push_back(fmt("beams %.2f mm are thick for a %.1f mm cell; openings may close up", rr.maxFeature, r.cell));
        if (rr.overhangDeg > 0 && !r.supportFree && rr.minBeamAngleDeg < rr.overhangDeg)
            w.push_back(fmt("some beams are only %.0f deg above horizontal (limit %.0f deg): ", rr.minBeamAngleDeg,
                            rr.overhangDeg) +
                        (rr.guard ? "the guard adds gussets under them (support-free mode is lighter)"
                                  : "use support-free mode or --guard"));
    }
    if (r.supportFree && !rr.guard && r.mode == DesignMode::ShellInfill)
        w.push_back("support-free without the guard: the skin's ceiling has to bridge between beam tops");
    if (r.supportFree && !strut && !rr.guard)
        w.push_back("support-free TPMS without the guard: the sheets have shallow down-facing patches");
    if (!strut && r.form == LatticeForm::Sheet) {
        if (r.wall < p.minWall)
            w.push_back(fmt("wall %.2f mm is below the %.2f mm minimum for this process", r.wall, p.minWall));
        if (r.ramp.source != WallRamp::Source::None &&
            std::min(r.ramp.nearWall, r.ramp.farWall) < p.minWall)
            w.push_back(fmt("graded wall goes down to %.2f mm, below the %.2f mm minimum",
                            std::min(r.ramp.nearWall, r.ramp.farWall), p.minWall));
        if (r.wall > r.cell * 0.4f)
            w.push_back(fmt("wall %.2f mm is thick for a %.1f mm cell; channels may close up", r.wall, r.cell));
    }
    if (r.cell < p.minCell)
        w.push_back(fmt("cell %.1f mm is below %.1f mm; powder may not escape", r.cell, p.minCell));
    if (r.mode == DesignMode::ShellInfill) {
        if (r.shell < p.minWall)
            w.push_back(fmt("shell %.2f mm is below the %.2f mm minimum", r.shell, p.minWall));
        w.push_back(fmt("closed skin: add escape holes (>= %.1f mm) so powder can be removed", p.escapeHole));
    }
    const Vec3 s = bounds.size();
    const float minDim = std::min({s.x, s.y, s.z});
    if (r.mode == DesignMode::ShellInfill && minDim < 2 * r.shell + r.cell * 0.5f)
        w.push_back(fmt("part is only %.1f mm thick; little room for lattice inside a %.1f mm skin",
                        minDim, r.shell));
    return w;
}

Program buildProgram(const ResolvedRecipe& rr, const Box3& bounds, const Frame* paintFrame) {
    const Recipe& r = rr.r;
    FieldBuilder b;
    const auto P = b.position();
    const Arg part = b.partDist(P);
    if (r.mode == DesignMode::Solid) return b.finish(part);

    // Lattice coordinate frame. Its Z axis is the build direction, so "vertical" in the
    // lattice is vertical on the printer. Support-free lattices may only spin about Z.
    const bool zUp = rr.buildDir.z > 0.99999f;
    auto upright = [&](const Vec3& origin) {
        Frame f = zUp ? Frame{} : Frame::fromNormal(origin, rr.buildDir);
        f.origin = origin;
        return f;
    };
    Frame frame;
    if (r.supportFree) {
        const Vec3 origin = (r.alignToPaint && paintFrame) ? paintFrame->origin : bounds.center();
        frame = Frame::compose(Frame::fromEulerDeg({0, 0, r.rotationDeg.z}), upright(origin));
    } else if (r.alignToPaint && paintFrame) {
        frame = Frame::compose(Frame::fromEulerDeg(r.rotationDeg), *paintFrame);
    } else {
        frame = Frame::compose(Frame::fromEulerDeg(r.rotationDeg), upright(bounds.center()));
    }
    frame.origin += r.offset;
    const auto L = b.transform(P, frame);

    const bool paint = paintFrame != nullptr;
    Arg wall = FieldBuilder::k(r.wall);
    if (r.ramp.source == WallRamp::Source::Skin ||
        (r.ramp.source == WallRamp::Source::Paint && paint)) {
        const Arg src = r.ramp.source == WallRamp::Source::Skin ? b.neg(part) : b.paintDist(P, 0);
        const Arg t = b.smoothstep(FieldBuilder::k(0), FieldBuilder::k(r.ramp.distance), src);
        wall = b.lerp(FieldBuilder::k(r.ramp.nearWall), FieldBuilder::k(r.ramp.farWall), t);
    }

    Arg lattice;
    if (rr.info.family == LatticeFamily::Strut) {
        // Include every periodic image that can reach into a cell (beam radius + fillet).
        const float reach = 0.5f * rr.maxFeature * 1.3f / r.cell + 0.02f;
        std::vector<Vec3> pts;
        for (const auto& sgm : periodicImages(rr.beams, std::min(0.5f, reach))) {
            pts.push_back(sgm.a);
            pts.push_back(sgm.b);
        }
        lattice = b.struts(L, pts, rr.zStretch, 0.6f, FieldBuilder::k(r.cell),
                           b.mul(wall, FieldBuilder::k(0.5f)));
    } else {
        const Arg g = b.tpms(rr.info.tpms, L, FieldBuilder::k(r.cell));
        lattice = r.form == LatticeForm::Sheet ? b.sub(b.abs(g), b.mul(wall, FieldBuilder::k(0.5f)))
                                               : b.sub(g, FieldBuilder::k(r.networkOffset));
    }

    Arg body;
    if (r.mode == DesignMode::ShellInfill) {
        const Arg inner = b.add(part, FieldBuilder::k(r.shell));  // region deeper than the skin
        const Arg skin = b.max(part, b.neg(inner));
        const Arg clipped = b.max(lattice, inner);
        body = b.unite(skin, clipped, r.blend);
    } else {
        body = lattice;
    }
    if (r.solidPad > 0 && paint) {
        const Arg pad = b.sub(b.paintDist(P, 0), FieldBuilder::k(r.solidPad));
        body = b.unite(body, pad, r.blend);
    }
    return b.finish(b.max(body, part));  // never grow outside the original part
}

}  // namespace lat
