#pragma once
// High-level design recipe (what the UI edits) and process presets.

#include <string>
#include <vector>

#include "latticer/lattices.hpp"

namespace lat {

enum class Process { Metal316L, PA12 };

struct ProcessPreset {
    const char* id;
    const char* name;
    float minWall;      // mm, thinnest reliable sheet wall
    float minStrut;     // mm, thinnest reliable strut diameter
    float minCell;      // mm, smallest cell that still depowders
    float shell;        // mm, default skin thickness
    float escapeHole;   // mm, minimum escape-hole diameter
    float overhangDeg;  // max unsupported overhang from the plate (0 = not relevant)
    float density;      // g/cm^3, printed material
};

const ProcessPreset& processPreset(Process p);
bool parseProcess(const std::string& s, Process& out);

enum class DesignMode {
    ShellInfill,  // skin of `shell` thickness, lattice inside, blended together
    LatticeOnly,  // lattice clipped to the part, no skin (exposed, decorative)
    Solid,        // pass-through (remesh the part)
};
const char* designModeName(DesignMode m);
bool parseDesignMode(const std::string& s, DesignMode& out);

enum class LatticeForm { Sheet, Network };

// Wall-thickness grading.
struct WallRamp {
    enum class Source { None, Skin, Paint };
    Source source = Source::None;
    float nearWall = 0;   // wall thickness at the source
    float farWall = 0;    // wall thickness at `distance` and beyond
    float distance = 10;  // ramp length (mm)
};

// Cell-size grading (stochastic lattices: seed spacing), from the skin or the painted region.
struct CellRamp {
    WallRamp::Source source = WallRamp::Source::None;
    float nearCell = 0;   // cell size at the source; <=0 = cell
    float farCell = 0;    // cell size at `distance` and beyond; <=0 = cell
    float distance = 10;  // ramp length (mm)
};

struct Recipe {
    Process process = Process::Metal316L;
    DesignMode mode = DesignMode::ShellInfill;
    float shell = -1;  // mm; <0 = preset default

    LatticeType lattice = LatticeType::Gyroid;
    LatticeForm form = LatticeForm::Sheet;  // TPMS only
    float cell = 5;            // mm
    float wall = -1;           // mm: sheet wall (TPMS) or beam diameter (struts); <0 = auto
    float networkOffset = 0;   // mm (network): shifts the solid side; 0 = ~50% solid
    Vec3 rotationDeg{0, 0, 0}; // lattice rotation
    Vec3 offset{0, 0, 0};      // lattice origin shift (mm)

    float blend = -1;          // smooth fillet between skin and lattice (mm); <0 = auto
    WallRamp ramp;
    CellRamp cellRamp;         // stochastic lattices
    bool closeBeams = false;   // voronoi, exposed mode: beams along the surface join cut beams
    float creaseDeg = 30;      // with closeBeams: also along the part's sharp edges (0 = not)
    uint32_t randomSeed = 1;   // stochastic lattices

    // Painted-region effects (need a non-empty painted region).
    bool alignToPaint = false; // orient the lattice to the painted surface
    float solidPad = 0;        // keep material solid within this distance of the paint (mm)

    // Print orientation. The lattice's vertical axis follows the build direction.
    Vec3 buildDir{0, 0, 1};    // "up" on the printer (away from the build plate)
    float overhangDeg = -1;    // overhang limit from the plate; <0 = preset (0 = not checked)
    bool supportFree = false;  // transform the lattice so it prints without supports
    float supportFreeMarginDeg = 5;  // safety margin added to the limit for beams
    // Overhang guard: adds small ramps/gussets under anything unsupported, inside the part.
    int guard = -1;            // -1 = auto (on with supportFree), 0 = off, 1 = on
    float guardDeg = -1;       // angle the guard builds at; <0 = limit + margin

    float voxel = 0;           // output grid spacing (mm); 0 = auto
    float partVoxel = 0;       // part distance-field spacing (mm); 0 = auto
};

// Concrete values after applying presets and auto rules.
struct ResolvedRecipe {
    Recipe r;
    ProcessPreset preset;
    LatticeInfo info;
    float minFeature = 0;   // thinnest designed wall (mm)
    float maxFeature = 0;   // thickest designed wall/beam (mm)
    bool usesPaint = false;
    Vec3 buildDir{0, 0, 1}; // normalised
    float overhangDeg = 0;  // resolved limit (0 = not checked)
    bool guard = false;     // overhang guard on
    float guardDeg = 0;
    // Strut lattices: beams actually used (after the support-free transform) and Z stretch.
    std::vector<Segment> beams;
    float zStretch = 1;
    float minBeamAngleDeg = 90;
    int removedBeams = 0;
    // Stochastic lattices: range of the (graded) cell size.
    float minCell = 0, maxCell = 0;
};

ResolvedRecipe resolveRecipe(const Recipe& recipe);

// Printability and sanity warnings (empty = all good).
std::vector<std::string> validateRecipe(const ResolvedRecipe& rr, const Box3& partBounds);

// Builds the field program for a resolved recipe. `paintFrame` is used when aligning to paint.
Program buildProgram(const ResolvedRecipe& rr, const Box3& partBounds, const Frame* paintFrame);

// Surface area per unit cell volume factor for sheet TPMS (area per volume = k / cell).
float tpmsAreaFactor(TpmsType t);
// Rough relative density (solid fraction) of the lattice alone.
double latticeRelativeDensity(const ResolvedRecipe& rr);

}  // namespace lat
