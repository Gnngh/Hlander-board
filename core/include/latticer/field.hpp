#pragma once
// Implicit field IR.
//
// A design ("recipe") compiles to a Program: a flat list of register instructions operating
// on batches of points. The same Program is executed by the CPU evaluator here and, later,
// by a Vulkan compute shader that interprets the identical bytecode.
//
// Convention: the field is a signed distance (or a good approximation, in mm):
//   value < 0 inside material, value > 0 outside.

#include <cstdint>
#include <string>
#include <vector>

#include "latticer/distance_field.hpp"
#include "latticer/math.hpp"

namespace lat {

class BeamSet;
class SeedSet;

enum class Op : uint8_t {
    // dst = f(a, b, c)
    Copy, Add, Sub, Mul, Div, Min, Max, Abs, Neg,
    SMin,        // smooth union of a, b with radius c
    SMax,        // smooth intersection of a, b with radius c
    Clamp,       // clamp(a, b, c)
    Lerp,        // a + (b - a) * c
    SmoothStep,  // smoothstep(a, b, c)  (edges a, b; value c)
    Hypot,       // sqrt(a^2 + b^2)
    // Geometry
    Transform,   // dst..dst+2 = frame.toLocal(a..a+2); frame from params[ival]
    PartDist,    // dst = part distance field at (a..a+2)
    PaintDist,   // dst = painted-region distance field #ival at (a..a+2)
    Tpms,        // dst = TPMS distance estimate at (a..a+2), cell size b; type = ival
    Struts,      // dst = periodic beam lattice at (a..a+2), cell size b, beam radius c;
                 //       beams/stretch/fillet in params[ival..]
    Beams,       // dst = distance to beam set #ival (explicit beam graph) at (a..a+2)
    VoronoiWall, // dst = distance to the nearest Voronoi wall of seed set #ival at (a..a+2)
};

enum class TpmsType : uint8_t { Gyroid, Diamond, SchwarzP, Neovius };
const char* tpmsName(TpmsType t);
bool parseTpmsType(const std::string& s, TpmsType& out);

// An operand: a register (reg >= 0) or an immediate constant.
struct Arg {
    int16_t reg = -1;
    float imm = 0;
    static Arg r(int16_t reg) { return {reg, 0}; }
    static Arg k(float v) { return {-1, v}; }
    bool isReg() const { return reg >= 0; }
};

struct Instr {
    Op op;
    int16_t dst;
    Arg a, b, c;
    int32_t ival = 0;
};

struct Program {
    std::vector<Instr> code;
    std::vector<float> params;  // frames etc. (12 floats per frame)
    int numRegs = 3;            // registers 0..2 hold x, y, z
    Arg out;
    std::string disassemble() const;
};

// External data a program may read.
struct FieldContext {
    const DistanceField* part = nullptr;
    std::vector<const DistanceField*> paint;  // painted regions, indexed by PaintDist.ival
    std::vector<const BeamSet*> beams;        // beam graphs, indexed by Beams.ival
    std::vector<const SeedSet*> seeds;        // seed sets, indexed by VoronoiWall.ival
};

// Builds programs with an expression-style API.
class FieldBuilder {
public:
    struct P3 { Arg x, y, z; };

    P3 position() const { return {Arg::r(0), Arg::r(1), Arg::r(2)}; }
    static Arg k(float v) { return Arg::k(v); }

    Arg add(Arg a, Arg b) { return emit(Op::Add, a, b); }
    Arg sub(Arg a, Arg b) { return emit(Op::Sub, a, b); }
    Arg mul(Arg a, Arg b) { return emit(Op::Mul, a, b); }
    Arg div(Arg a, Arg b) { return emit(Op::Div, a, b); }
    Arg min(Arg a, Arg b) { return emit(Op::Min, a, b); }
    Arg max(Arg a, Arg b) { return emit(Op::Max, a, b); }
    Arg abs(Arg a) { return emit(Op::Abs, a); }
    Arg neg(Arg a) { return emit(Op::Neg, a); }
    Arg smin(Arg a, Arg b, Arg r) { return emit(Op::SMin, a, b, r); }
    Arg smax(Arg a, Arg b, Arg r) { return emit(Op::SMax, a, b, r); }
    Arg clamp(Arg v, Arg lo, Arg hi) { return emit(Op::Clamp, v, lo, hi); }
    Arg lerp(Arg a, Arg b, Arg t) { return emit(Op::Lerp, a, b, t); }
    Arg smoothstep(Arg e0, Arg e1, Arg x) { return emit(Op::SmoothStep, e0, e1, x); }
    Arg hypot(Arg a, Arg b) { return emit(Op::Hypot, a, b); }

    // Boolean helpers on distance fields.
    Arg unite(Arg a, Arg b, float blend = 0) { return blend > 0 ? smin(a, b, k(blend)) : min(a, b); }
    Arg intersect(Arg a, Arg b, float blend = 0) { return blend > 0 ? smax(a, b, k(blend)) : max(a, b); }
    Arg subtract(Arg a, Arg b, float blend = 0) { return intersect(a, neg(b), blend); }

    P3 transform(const P3& p, const Frame& f);
    Arg partDist(const P3& p);
    Arg paintDist(const P3& p, int index);
    Arg tpms(TpmsType type, const P3& p, Arg cellSize);
    // Periodic strut lattice. `beams` holds endpoint pairs in unit-cell coordinates (all
    // periodic images needed for one cell); the cell is stretched by `zStretch` along Z.
    // `fillet` is the node fillet radius as a fraction of the beam radius.
    Arg struts(const P3& p, const std::vector<Vec3>& beams, float zStretch, float fillet,
               Arg cellSize, Arg radius);
    Arg beams(const P3& p, int index);
    Arg voronoiWall(const P3& p, int index);

    Program finish(Arg out);

private:
    Arg emit(Op op, Arg a, Arg b = {}, Arg c = {}, int32_t ival = 0, int width = 1);
    int16_t loadToReg(Arg a);
    Program prog_;
};

// Executes a Program on the CPU. One instance per thread (it owns scratch registers).
class Evaluator {
public:
    static constexpr int kBatch = 256;
    Evaluator(const Program& prog, const FieldContext& ctx);
    // Evaluates n points (any n). Inputs and output are plain arrays.
    void eval(const float* x, const float* y, const float* z, float* out, size_t n);
    float evalPoint(const Vec3& p);

private:
    void evalBatch(const float* x, const float* y, const float* z, float* out, int n);
    const Program& prog_;
    const FieldContext& ctx_;
    std::vector<float> regs_;
};

// TPMS evaluation: returns the implicit value divided by its world-space gradient length,
// i.e. a first-order signed distance to the mid-surface (mm).
float tpmsDistance(TpmsType type, float x, float y, float z, float cell);

}  // namespace lat
