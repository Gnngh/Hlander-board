#pragma once
// End-to-end: part mesh + painted region + recipe -> streamed output triangles + report.
// This is the single entry point the CLI (and later the Android JNI bridge) calls.

#include <string>
#include <vector>

#include "latticer/layer_mesher.hpp"
#include "latticer/mesher.hpp"
#include "latticer/paint.hpp"
#include "latticer/recipe.hpp"
#include "latticer/stochastic.hpp"

namespace lat {

struct PipelineReport {
    ResolvedRecipe resolved;
    std::vector<std::string> warnings;

    // Input part.
    Box3 partBounds;
    double partVolume = 0;      // mm^3
    double partArea = 0;        // mm^2
    MeshCheck partCheck;
    PaintInfo paint;
    size_t paintedTriangles = 0;

    // Output.
    MeshStats mesh;
    double partMass = 0;        // g
    double outputMass = 0;      // g
    double weightSaved = 0;     // fraction 0..1
    double estimatedTriangles = 0;

    // Overhang check of the generated surface against the build direction (if a limit is set).
    // Areas in mm^2. Surfaces resting on the build plate are not counted.
    bool overhangChecked = false;
    double downFacingArea = 0;  // all surfaces facing downward
    double overhangArea = 0;    // downward surfaces flatter than the limit
    double plateArea = 0;       // surfaces on the build plate

    // Layer-by-layer support analysis (when meshed in build-direction layers) and the guard.
    bool layered = false;
    SupportStats support;
    double guardMass = 0;       // g added by the overhang guard

    // Stochastic lattices.
    size_t seeds = 0;
    size_t beams = 0;
    size_t closingBeams = 0;      // Voronoi close-beams: beams along the surface pattern and creases
    size_t traceJunctions = 0;    //   points where three cells meet on the surface
    size_t creaseCurves = 0;      //   sharp edges of the part given a border
    size_t arches = 0;            // support-free Voronoi: flat edges made pointed arches
    size_t supportStruts = 0;     //   struts added under hanging nodes
    size_t unsupportedNodes = 0;  //   hanging nodes left to the guard
    double secondsLattice = 0;

    // Internals / performance.
    size_t fieldMemoryBytes = 0;
    double secondsFields = 0;
    double secondsMeshing = 0;
    std::string program;        // disassembled field program
};

struct PipelineOptions {
    int threads = 0;
    bool dryRun = false;        // resolve + estimate only, no meshing
    int chunkCells = 48;
    // Mesh in build-direction layers (support analysis + guard) when an overhang limit is set.
    // false forces the chunked mesher (no layer analysis, no guard).
    bool layers = true;
};

PipelineReport runPipeline(const TriMesh& part, const std::vector<uint32_t>& painted,
                           const Recipe& recipe, const TriangleSink& sink,
                           const PipelineOptions& options = {}, const ProgressFn& progress = {});

// Rough output triangle count before meshing (for size warnings).
double estimateTriangles(const ResolvedRecipe& rr, double partVolume, double partArea);

std::string reportToJson(const PipelineReport& r);

}  // namespace lat
