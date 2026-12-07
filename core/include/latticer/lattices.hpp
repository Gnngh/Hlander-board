#pragma once
// Lattice catalogue: every lattice the user can pick, its family, and (for strut lattices)
// its unit-cell beams. Also the generic "support-free" transform for a build direction.

#include <string>
#include <vector>

#include "latticer/field.hpp"

namespace lat {

// Stochastic: random seeds (Voronoi foam, Delaunay struts, Voronoi cell walls).
enum class LatticeFamily : uint8_t { Tpms, Strut, Stochastic };

enum class LatticeType : uint8_t {
    // TPMS (sheet / network)
    Gyroid, Diamond, SchwarzP, Neovius,
    // Strut (beam) unit cells
    Cubic, Bcc, Bccz, Fcc, Fccz, Octet, DiamondStrut, Kelvin, RhombicDodeca, Octahedron,
    // Stochastic (seeded)
    Voronoi, Delaunay, VoronoiCells,
    Count
};

struct LatticeInfo {
    LatticeType type;
    const char* id;       // CLI / project-file name
    const char* name;     // display name
    LatticeFamily family;
    TpmsType tpms;        // for TPMS family
    const char* look;     // one-line description for the gallery
};

const std::vector<LatticeInfo>& latticeCatalogue();
const LatticeInfo& latticeInfo(LatticeType t);
bool parseLatticeType(const std::string& s, LatticeType& out);

// A beam in unit-cell coordinates (the cell is [0,1]^3; Z is the lattice's vertical axis,
// which is aligned with the build direction).
struct Segment {
    Vec3 a, b;
};

// Canonical beams of a strut lattice: one per translation class (periodic images are implied).
std::vector<Segment> strutCell(LatticeType t);

// Smallest beam angle above horizontal (degrees) when the cell is stretched by `zStretch`.
float minStrutAngleDeg(const std::vector<Segment>& segs, float zStretch);
// Total beam length per cell, in units of the (unstretched) cell size.
double strutLengthPerCell(const std::vector<Segment>& segs, float zStretch);
// True if the beams form one connected network that extends in all three directions.
bool strutsConnected3D(const std::vector<Segment>& segs);

// Support-free transform for powder-bed metal: removes beams that are horizontal (no stretch
// can make them printable), then stretches the cell along Z so every remaining beam is at
// least `minAngleDeg` above horizontal. Eligible only if the result is still a connected 3D
// lattice and the stretch stays reasonable.
struct SupportFreeResult {
    bool eligible = false;
    float zStretch = 1;
    int removed = 0;
    std::vector<Segment> segments;
    std::string reason;
};
SupportFreeResult makeSupportFree(const std::vector<Segment>& segs, float minAngleDeg,
                                  float maxStretch = 2.5f);

// All periodic images of `segs` that come within `margin` (unit-cell units) of the unit cell.
// Evaluating these is enough to get exact distances inside one cell.
std::vector<Segment> periodicImages(const std::vector<Segment>& segs, float margin);

}  // namespace lat
