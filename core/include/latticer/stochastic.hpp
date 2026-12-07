#pragma once
// Builds the data behind stochastic lattices for a resolved recipe: graded seeds, the beam
// graph (Voronoi edges or Delaunay pairs, radii toned per end) and the Voronoi wall field.
// The field program reads them from context slot 0 (Op::Beams, Op::VoronoiWall).

#include "latticer/beams.hpp"
#include "latticer/bvh.hpp"
#include "latticer/distance_field.hpp"
#include "latticer/recipe.hpp"
#include "latticer/voronoi.hpp"

namespace lat {

struct StochasticLattice {
    std::vector<Vec3> seeds;     // interior seeds first, then their mirror images
    size_t interiorSeeds = 0;
    BeamSet beams;
    SeedSet walls;
    size_t candidateBeams = 0;  // before trimming to the part / the support-free angle filter
    size_t closingBeams = 0;    // beams along the surface joining cut ends (closeBeams)
    size_t traceJunctions = 0;  // closeBeams: points where three cells meet on the surface
    size_t creaseCurves = 0;    // closeBeams: sharp edges of the part given a border beam
    // Support-free Voronoi foam: flat edges turned into pointed arches, struts added under
    // nodes with nothing below them, nodes left for the guard, closing beams dropped (their
    // arch would leave the part).
    size_t arches = 0, supportStruts = 0, unsupportedNodes = 0, droppedClosing = 0;
    size_t memoryBytes() const { return beams.memoryBytes() + walls.memoryBytes(); }
};

// part: signed part field; paint: unsigned painted-region field (if the recipe grades from it).
void buildStochastic(const ResolvedRecipe& rr, const Box3& partBounds, const Bvh& partBvh,
                     const DistanceField& part, const DistanceField* paint, int threads,
                     StochasticLattice& out);

}  // namespace lat
