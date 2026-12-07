#pragma once
// High-level design recipe (what the UI edits) and process presets.

#include <string>
#include <vector>

#include "latticer/field.hpp"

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

struct Recipe {
    Process process = Process::Metal316L;
    DesignMode mode = DesignMode::ShellInfill;
    float shell = -1;  // mm; <0 = preset default

    TpmsType lattice = TpmsType::Gyroid;
    LatticeForm form = LatticeForm::Sheet;
    float cell = 5;            // mm
    float wall = -1;           // mm (sheet); <0 = 1.25 x preset minimum
    float networkOffset = 0;   // mm (network): shifts the solid side; 0 = ~50% solid
    Vec3 rotationDeg{0, 0, 0}; // lattice rotation
    Vec3 offset{0, 0, 0};      // lattice origin shift (mm)

    float blend = -1;          // smooth fillet between skin and lattice (mm); <0 = auto
    WallRamp ramp;

    // Painted-region effects (need a non-empty painted region).
    bool alignToPaint = false; // orient the lattice to the painted surface
    float solidPad = 0;        // keep material solid within this distance of the paint (mm)

    float voxel = 0;           // output grid spacing (mm); 0 = auto
    float partVoxel = 0;       // part distance-field spacing (mm); 0 = auto
};

// Concrete values after applying presets and auto rules.
struct ResolvedRecipe {
    Recipe r;
    ProcessPreset preset;
    float minFeature = 0;  // thinnest designed wall (mm)
    bool usesPaint = false;
};

ResolvedRecipe resolveRecipe(const Recipe& recipe);

// Printability and sanity warnings (empty = all good).
std::vector<std::string> validateRecipe(const ResolvedRecipe& rr, const Box3& partBounds);

// Builds the field program for a resolved recipe. `paintFrame` is used when aligning to paint.
Program buildProgram(const ResolvedRecipe& rr, const Box3& partBounds, const Frame* paintFrame);

// Surface area per unit cell volume factor for sheet TPMS (area per volume = k / cell).
float tpmsAreaFactor(TpmsType t);

}  // namespace lat
