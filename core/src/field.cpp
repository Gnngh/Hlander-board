#include "latticer/field.hpp"

#include "latticer/beams.hpp"
#include "latticer/voronoi.hpp"

#include <cmath>
#include <sstream>
#include <stdexcept>

namespace lat {

const char* tpmsName(TpmsType t) {
    switch (t) {
        case TpmsType::Gyroid: return "gyroid";
        case TpmsType::Diamond: return "diamond";
        case TpmsType::SchwarzP: return "schwarzp";
        case TpmsType::Neovius: return "neovius";
    }
    return "?";
}

bool parseTpmsType(const std::string& s, TpmsType& out) {
    for (TpmsType t : {TpmsType::Gyroid, TpmsType::Diamond, TpmsType::SchwarzP, TpmsType::Neovius})
        if (s == tpmsName(t)) { out = t; return true; }
    if (s == "schwarz-p" || s == "primitive" || s == "p") { out = TpmsType::SchwarzP; return true; }
    return false;
}

namespace {

// Implicit value and gradient in "unit" space (period 2*pi).
inline float tpmsEval(TpmsType type, float X, float Y, float Z, float& gx, float& gy, float& gz) {
    const float sx = std::sin(X), cx = std::cos(X);
    const float sy = std::sin(Y), cy = std::cos(Y);
    const float sz = std::sin(Z), cz = std::cos(Z);
    switch (type) {
        case TpmsType::Gyroid:
            gx = cx * cy - sz * sx;
            gy = cy * cz - sx * sy;
            gz = cz * cx - sy * sz;
            return sx * cy + sy * cz + sz * cx;
        case TpmsType::Diamond:
            gx = cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz;
            gy = sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz;
            gz = sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz;
            return sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz;
        case TpmsType::SchwarzP:
            gx = -sx; gy = -sy; gz = -sz;
            return cx + cy + cz;
        case TpmsType::Neovius:
        default:
            gx = -3.0f * sx - 4.0f * sx * cy * cz;
            gy = -3.0f * sy - 4.0f * cx * sy * cz;
            gz = -3.0f * sz - 4.0f * cx * cy * sz;
            return 3.0f * (cx + cy + cz) + 4.0f * cx * cy * cz;
    }
}

}  // namespace

float tpmsDistance(TpmsType type, float x, float y, float z, float cell) {
    // First-order estimate f/|grad f|, refined by one Newton projection onto the surface:
    // step to the estimated surface point, re-estimate there, and measure the actual distance
    // to the refined point. This keeps sheet walls accurate where |grad f| varies strongly.
    const float s = 2.0f * kPi / cell;
    const float X = x * s, Y = y * s, Z = z * s;
    float gx, gy, gz;
    const float f = tpmsEval(type, X, Y, Z, gx, gy, gz);
    const float g2 = gx * gx + gy * gy + gz * gz;
    const float g = std::sqrt(std::max(g2, 1e-4f));
    const float d0 = f / g;  // unit-space distance estimate
    if (std::fabs(d0) > 0.8f) return d0 / s;  // far from the surface: first order is plenty
    // Newton step towards the surface.
    const float k = f / std::max(g2, 1e-4f);
    const float QX = X - gx * k, QY = Y - gy * k, QZ = Z - gz * k;
    float hx, hy, hz;
    const float f1 = tpmsEval(type, QX, QY, QZ, hx, hy, hz);
    const float h2 = std::max(hx * hx + hy * hy + hz * hz, 1e-4f);
    const float k1 = f1 / h2;
    const float SX = QX - hx * k1, SY = QY - hy * k1, SZ = QZ - hz * k1;
    const float dx = X - SX, dy = Y - SY, dz = Z - SZ;
    const float d1 = std::sqrt(dx * dx + dy * dy + dz * dz);
    return (f < 0 ? -d1 : d1) / s;
}

// ---------------------------------------------------------------------------------------------
// Builder

Arg FieldBuilder::emit(Op op, Arg a, Arg b, Arg c, int32_t ival, int width) {
    Instr in;
    in.op = op;
    in.dst = int16_t(prog_.numRegs);
    in.a = a;
    in.b = b;
    in.c = c;
    in.ival = ival;
    prog_.numRegs += width;
    if (prog_.numRegs > 30000) throw std::runtime_error("field program too large");
    prog_.code.push_back(in);
    return Arg::r(in.dst);
}

static void requireP3(const FieldBuilder::P3& p) {
    if (!p.x.isReg() || p.y.reg != p.x.reg + 1 || p.z.reg != p.x.reg + 2)
        throw std::logic_error("point operand must be 3 consecutive registers");
}

FieldBuilder::P3 FieldBuilder::transform(const P3& p, const Frame& f) {
    requireP3(p);
    const int32_t offset = int32_t(prog_.params.size());
    for (const Vec3& v : {f.origin, f.axisX, f.axisY, f.axisZ}) {
        prog_.params.push_back(v.x);
        prog_.params.push_back(v.y);
        prog_.params.push_back(v.z);
    }
    Arg r = emit(Op::Transform, p.x, {}, {}, offset, 3);
    return {r, Arg::r(int16_t(r.reg + 1)), Arg::r(int16_t(r.reg + 2))};
}

Arg FieldBuilder::partDist(const P3& p) {
    requireP3(p);
    return emit(Op::PartDist, p.x);
}

Arg FieldBuilder::paintDist(const P3& p, int index) {
    requireP3(p);
    return emit(Op::PaintDist, p.x, {}, {}, index);
}

Arg FieldBuilder::tpms(TpmsType type, const P3& p, Arg cellSize) {
    requireP3(p);
    return emit(Op::Tpms, p.x, cellSize, {}, int32_t(type));
}

Arg FieldBuilder::struts(const P3& p, const std::vector<Vec3>& beams, float zStretch, float fillet,
                         Arg cellSize, Arg radius) {
    requireP3(p);
    if (beams.empty() || beams.size() % 2) throw std::invalid_argument("struts: need endpoint pairs");
    const int32_t offset = int32_t(prog_.params.size());
    prog_.params.push_back(float(beams.size() / 2));
    prog_.params.push_back(zStretch);
    prog_.params.push_back(fillet);
    for (size_t i = 0; i < beams.size(); i += 2) {
        const Vec3 a = beams[i], d = beams[i + 1] - beams[i];
        for (float v : {a.x, a.y, a.z, d.x, d.y, d.z}) prog_.params.push_back(v);
    }
    return emit(Op::Struts, p.x, cellSize, radius, offset);
}

Arg FieldBuilder::beams(const P3& p, int index) {
    requireP3(p);
    return emit(Op::Beams, p.x, {}, {}, index);
}

Arg FieldBuilder::voronoiWall(const P3& p, int index) {
    requireP3(p);
    return emit(Op::VoronoiWall, p.x, {}, {}, index);
}

Program FieldBuilder::finish(Arg out) {
    prog_.out = out;
    Program p = std::move(prog_);
    prog_ = Program{};
    return p;
}

std::string Program::disassemble() const {
    static const char* names[] = {"copy", "add", "sub", "mul", "div", "min", "max", "abs", "neg",
                                  "smin", "smax", "clamp", "lerp", "smoothstep", "hypot", "transform",
                                  "partdist", "paintdist", "tpms", "struts", "beams", "voronoiwall"};
    auto arg = [](const Arg& a) {
        std::ostringstream s;
        if (a.isReg()) s << "r" << a.reg; else s << a.imm;
        return s.str();
    };
    std::ostringstream out;
    for (const auto& in : code) {
        out << "r" << in.dst << " = " << names[int(in.op)] << " " << arg(in.a) << ", " << arg(in.b)
            << ", " << arg(in.c);
        if (in.op == Op::Tpms) out << "  [" << tpmsName(TpmsType(in.ival)) << "]";
        if (in.op == Op::PaintDist || in.op == Op::Transform || in.op == Op::Beams || in.op == Op::VoronoiWall)
            out << "  [" << in.ival << "]";
        if (in.op == Op::Struts) out << "  [" << int(params[size_t(in.ival)]) << " beams, z-stretch " << params[size_t(in.ival) + 1] << "]";
        out << "\n";
    }
    out << "out = " << arg(this->out) << "\n";
    return out.str();
}

// ---------------------------------------------------------------------------------------------
// CPU evaluator

Evaluator::Evaluator(const Program& prog, const FieldContext& ctx) : prog_(prog), ctx_(ctx) {
    for (const auto& in : prog.code) {
        if (in.op == Op::PartDist && !ctx.part)
            throw std::runtime_error("program reads the part field but none was provided");
        if (in.op == Op::PaintDist && (in.ival < 0 || size_t(in.ival) >= ctx.paint.size() ||
                                       !ctx.paint[in.ival]))
            throw std::runtime_error("program reads a painted region that was not provided");
        if (in.op == Op::Beams && (in.ival < 0 || size_t(in.ival) >= ctx.beams.size() || !ctx.beams[in.ival]))
            throw std::runtime_error("program reads a beam set that was not provided");
        if (in.op == Op::VoronoiWall && (in.ival < 0 || size_t(in.ival) >= ctx.seeds.size() || !ctx.seeds[in.ival]))
            throw std::runtime_error("program reads a seed set that was not provided");
    }
    regs_.assign(size_t(prog.numRegs + 3) * kBatch, 0.0f);
}

void Evaluator::eval(const float* x, const float* y, const float* z, float* out, size_t n) {
    for (size_t i = 0; i < n; i += kBatch) {
        int m = int(std::min<size_t>(kBatch, n - i));
        evalBatch(x + i, y + i, z + i, out + i, m);
    }
}

float Evaluator::evalPoint(const Vec3& p) {
    float out;
    evalBatch(&p.x, &p.y, &p.z, &out, 1);
    return out;
}

namespace {

inline float sminf(float a, float b, float k) {
    if (k <= 0) return std::min(a, b);
    const float h = std::max(k - std::fabs(a - b), 0.0f) / k;
    return std::min(a, b) - h * h * k * 0.25f;
}

}  // namespace

void Evaluator::evalBatch(const float* x, const float* y, const float* z, float* out, int n) {
    float* R = regs_.data();
    const int scratchBase = prog_.numRegs;  // 3 scratch rows for immediates
    for (int i = 0; i < n; ++i) {
        R[0 * kBatch + i] = x[i];
        R[1 * kBatch + i] = y[i];
        R[2 * kBatch + i] = z[i];
    }
    auto get = [&](const Arg& a, int slot) -> const float* {
        if (a.isReg()) return R + size_t(a.reg) * kBatch;
        float* s = R + size_t(scratchBase + slot) * kBatch;
        for (int i = 0; i < n; ++i) s[i] = a.imm;
        return s;
    };
    for (const Instr& in : prog_.code) {
        float* d = R + size_t(in.dst) * kBatch;
        switch (in.op) {
            case Op::Copy: { auto a = get(in.a, 0); for (int i = 0; i < n; ++i) d[i] = a[i];
                break; }
            case Op::Add: { auto a = get(in.a, 0); auto b = get(in.b, 1); for (int i = 0; i < n; ++i) d[i] = a[i] + b[i];
                break; }
            case Op::Sub: { auto a = get(in.a, 0); auto b = get(in.b, 1); for (int i = 0; i < n; ++i) d[i] = a[i] - b[i];
                break; }
            case Op::Mul: { auto a = get(in.a, 0); auto b = get(in.b, 1); for (int i = 0; i < n; ++i) d[i] = a[i] * b[i];
                break; }
            case Op::Div: { auto a = get(in.a, 0); auto b = get(in.b, 1); for (int i = 0; i < n; ++i) d[i] = a[i] / b[i];
                break; }
            case Op::Min: { auto a = get(in.a, 0); auto b = get(in.b, 1); for (int i = 0; i < n; ++i) d[i] = std::min(a[i], b[i]);
                break; }
            case Op::Max: { auto a = get(in.a, 0); auto b = get(in.b, 1); for (int i = 0; i < n; ++i) d[i] = std::max(a[i], b[i]);
                break; }
            case Op::Abs: { auto a = get(in.a, 0); for (int i = 0; i < n; ++i) d[i] = std::fabs(a[i]);
                break; }
            case Op::Neg: { auto a = get(in.a, 0); for (int i = 0; i < n; ++i) d[i] = -a[i];
                break; }
            case Op::SMin: { auto a = get(in.a, 0); auto b = get(in.b, 1); auto c = get(in.c, 2);
                for (int i = 0; i < n; ++i) d[i] = sminf(a[i], b[i], c[i]);
                break; }
            case Op::SMax: { auto a = get(in.a, 0); auto b = get(in.b, 1); auto c = get(in.c, 2);
                for (int i = 0; i < n; ++i) d[i] = -sminf(-a[i], -b[i], c[i]);
                break; }
            case Op::Clamp: { auto a = get(in.a, 0); auto b = get(in.b, 1); auto c = get(in.c, 2);
                for (int i = 0; i < n; ++i) d[i] = std::min(std::max(a[i], b[i]), c[i]);
                break; }
            case Op::Lerp: { auto a = get(in.a, 0); auto b = get(in.b, 1); auto c = get(in.c, 2);
                for (int i = 0; i < n; ++i) d[i] = a[i] + (b[i] - a[i]) * c[i];
                break; }
            case Op::SmoothStep: { auto a = get(in.a, 0); auto b = get(in.b, 1); auto c = get(in.c, 2);
                for (int i = 0; i < n; ++i) d[i] = smoothstepf(a[i], b[i], c[i]);
                break; }
            case Op::Hypot: { auto a = get(in.a, 0); auto b = get(in.b, 1);
                for (int i = 0; i < n; ++i) d[i] = std::sqrt(a[i] * a[i] + b[i] * b[i]);
                break; }
            case Op::Transform: {
                const float* f = &prog_.params[size_t(in.ival)];
                const float* px = R + size_t(in.a.reg) * kBatch;
                const float* py = px + kBatch;
                const float* pz = py + kBatch;
                float* dx = d; float* dy = d + kBatch; float* dz = dy + kBatch;
                for (int i = 0; i < n; ++i) {
                    const float qx = px[i] - f[0], qy = py[i] - f[1], qz = pz[i] - f[2];
                    const float lx = f[3] * qx + f[4] * qy + f[5] * qz;
                    const float ly = f[6] * qx + f[7] * qy + f[8] * qz;
                    const float lz = f[9] * qx + f[10] * qy + f[11] * qz;
                    dx[i] = lx; dy[i] = ly; dz[i] = lz;
                }
                break;
            }
            case Op::PartDist: {
                const float* px = R + size_t(in.a.reg) * kBatch;
                for (int i = 0; i < n; ++i)
                    d[i] = ctx_.part->sample({px[i], px[i + kBatch], px[i + 2 * kBatch]});
                break;
            }
            case Op::PaintDist: {
                const DistanceField* f = ctx_.paint[size_t(in.ival)];
                const float* px = R + size_t(in.a.reg) * kBatch;
                for (int i = 0; i < n; ++i)
                    d[i] = f->sample({px[i], px[i + kBatch], px[i + 2 * kBatch]});
                break;
            }
            case Op::Beams: {
                const BeamSet* bs = ctx_.beams[size_t(in.ival)];
                const float* px = R + size_t(in.a.reg) * kBatch;
                for (int i = 0; i < n; ++i) d[i] = bs->distance({px[i], px[i + kBatch], px[i + 2 * kBatch]});
                break;
            }
            case Op::VoronoiWall: {
                const SeedSet* ss = ctx_.seeds[size_t(in.ival)];
                const float* px = R + size_t(in.a.reg) * kBatch;
                for (int i = 0; i < n; ++i) d[i] = ss->wallDistance({px[i], px[i + kBatch], px[i + 2 * kBatch]});
                break;
            }
            case Op::Tpms: {
                const float* px = R + size_t(in.a.reg) * kBatch;
                auto cell = get(in.b, 1);
                const TpmsType t = TpmsType(in.ival);
                for (int i = 0; i < n; ++i)
                    d[i] = tpmsDistance(t, px[i], px[i + kBatch], px[i + 2 * kBatch], cell[i]);
                break;
            }
            case Op::Struts: {
                const float* P = &prog_.params[size_t(in.ival)];
                const int nb = int(P[0]);
                const float zs = P[1], fillet = P[2];
                const float* S = P + 3;
                const float* px = R + size_t(in.a.reg) * kBatch;
                auto cell = get(in.b, 1);
                auto rad = get(in.c, 2);
                for (int i = 0; i < n; ++i) {
                    const float cx = cell[i], cz = cell[i] * zs;
                    // Position inside the current cell, in world units.
                    const float ux = px[i] / cx, uy = px[i + kBatch] / cx, uz = px[i + 2 * kBatch] / cz;
                    const float lx = (ux - std::floor(ux)) * cx, ly = (uy - std::floor(uy)) * cx,
                                lz = (uz - std::floor(uz)) * cz;
                    float d1 = 1e30f, d2 = 1e30f;
                    for (int k = 0; k < nb; ++k) {
                        const float* b = S + 6 * k;
                        const float ax = b[0] * cx, ay = b[1] * cx, az = b[2] * cz;
                        const float bx = b[3] * cx, by = b[4] * cx, bz = b[5] * cz;
                        const float pax = lx - ax, pay = ly - ay, paz = lz - az;
                        const float bb = bx * bx + by * by + bz * bz;
                        float h = (pax * bx + pay * by + paz * bz) / bb;
                        h = h < 0 ? 0 : (h > 1 ? 1 : h);
                        const float qx = pax - bx * h, qy = pay - by * h, qz = paz - bz * h;
                        const float dd = qx * qx + qy * qy + qz * qz;
                        if (dd < d1) { d2 = d1; d1 = dd; }
                        else if (dd < d2) d2 = dd;
                    }
                    const float r = rad[i];
                    // Smooth union of the two nearest beams gives filleted nodes.
                    d[i] = sminf(std::sqrt(d1) - r, std::sqrt(d2) - r, fillet * r);
                }
                break;
            }
        }
    }
    const float* o = get(prog_.out, 0);
    for (int i = 0; i < n; ++i) out[i] = o[i];
}

}  // namespace lat
