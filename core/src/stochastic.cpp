#include "latticer/stochastic.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <unordered_map>
#include <stdexcept>

#include "latticer/parallel.hpp"

namespace lat {

void buildStochastic(const ResolvedRecipe& rr, const Box3& partBounds, const Bvh& partBvh,
                     const DistanceField& part, const DistanceField* paint, int threads,
                     StochasticLattice& out) {
    const Recipe& r = rr.r;
    if (rr.info.family != LatticeFamily::Stochastic) throw std::invalid_argument("not a stochastic lattice");
    const bool needPaint = r.cellRamp.source == WallRamp::Source::Paint || r.ramp.source == WallRamp::Source::Paint;
    if (needPaint && !paint) throw std::invalid_argument("grading from paint needs a painted region");

    auto source = [&](WallRamp::Source s, const Vec3& p) {
        return s == WallRamp::Source::Skin ? -part.sample(p) : paint->sample(p);
    };
    auto cellAt = [&](const Vec3& p) {
        if (r.cellRamp.source == WallRamp::Source::None) return r.cell;
        const float t = smoothstepf(0, r.cellRamp.distance, source(r.cellRamp.source, p));
        return r.cellRamp.nearCell + (r.cellRamp.farCell - r.cellRamp.nearCell) * t;
    };
    // Same toning as the field program uses for walls (buildProgram).
    auto wallAt = [&](const Vec3& p) {
        if (r.ramp.source == WallRamp::Source::None) return r.wall;
        const float t = smoothstepf(0, r.ramp.distance, source(r.ramp.source, p));
        return r.ramp.nearWall + (r.ramp.farWall - r.ramp.nearWall) * t;
    };

    // Seeds fill the part; seeds near the surface are then mirrored across it, so the cells
    // end exactly on the surface (beams end on it, closing beams trace the cell pattern on it).
    const Box3 domain = partBounds.padded(rr.maxCell);
    auto keep = [&](const Vec3& p) { return part.sample(p) < 0; };

    // Support-free Delaunay: seeds are spread taller (sampled in z-compressed space), so more
    // neighbour pairs are steep; then only steep pairs are kept.
    const float zs = rr.zStretch;
    auto toReal = [&](const Vec3& q) { return Vec3{q.x, q.y, q.z * zs}; };
    SeedParams sp;
    sp.domain = Box3({domain.lo.x, domain.lo.y, domain.lo.z / zs}, {domain.hi.x, domain.hi.y, domain.hi.z / zs});
    sp.minSpacing = rr.minCell;
    sp.maxSpacing = rr.maxCell;
    sp.spacing = [&](const Vec3& q) { return cellAt(toReal(q)); };
    sp.keep = [&](const Vec3& q) { return keep(toReal(q)); };
    sp.randomSeed = r.randomSeed;
    std::vector<Vec3> seedsQ = poissonSeeds(sp);
    out.seeds.clear();
    for (const auto& q : seedsQ) out.seeds.push_back(toReal(q));
    // Each seed within reach of the surface is mirrored across its nearest face, and also
    // across other faces it sits squarely over (box edges and corners, both sides of a thin
    // plate), so its cell ends on every face it could reach.
    MirrorInfo mirror;
    {
        struct Plane {
            Vec3 foot, n;  // a point on the face and its outward unit normal
        };
        constexpr int kMaxPlanes = 4;
        const float cosSameFace = std::cos(30.0f * kPi / 180.0f);  // a different face: > 30 deg off
        const float cosSquare = std::cos(5.0f * kPi / 180.0f);     // foot square to the face plane
        const float maxDepth = rr.maxCell;
        const TriMesh& mesh = partBvh.mesh();
        std::vector<Vec3> triNormal(mesh.tris.size());
        parallelFor(mesh.tris.size(), threads, [&](size_t t, int) {
            const auto& tri = mesh.tris[t];
            const Vec3 n = cross(mesh.verts[tri[1]] - mesh.verts[tri[0]], mesh.verts[tri[2]] - mesh.verts[tri[0]]);
            const float len = length(n);
            triNormal[t] = len > 0 ? n * (1.0f / len) : Vec3{0, 0, 0};
        });
        auto facesOf = [&](const Vec3& s, std::array<Plane, kMaxPlanes>& pl) {
            int k = 0;
            const ClosestHit first = partBvh.closest(s, maxDepth * maxDepth);
            if (!first.found() || first.dist2 < 1e-12f) return 0;
            pl[size_t(k++)] = {first.point, (first.point - s) * (1.0f / std::sqrt(first.dist2))};
            // Plane normal of triangle t, turned away from the seed.
            auto away = [&](uint32_t t) {
                const Vec3& nt = triNormal[t];
                return dot(nt, mesh.verts[mesh.tris[t][0]] - s) >= 0 ? nt : nt * -1.0f;
            };
            while (k < kMaxPlanes) {
                const ClosestHit hit = partBvh.closestIf(s, maxDepth * maxDepth, [&](uint32_t t) {
                    const Vec3 nt = away(t);
                    for (int u = 0; u < k; ++u)
                        if (dot(nt, pl[size_t(u)].n) > cosSameFace) return false;
                    return true;
                });
                if (!hit.found() || hit.dist2 < 1e-12f) break;
                const Vec3 dir = (hit.point - s) * (1.0f / std::sqrt(hit.dist2));
                const Vec3 nt = away(hit.tri);
                // Only a face the seed sits squarely over (on curved parts the next facet's
                // closest point is its rim, which is not a face to mirror across).
                if (dot(dir, nt) < cosSquare) break;
                pl[size_t(k++)] = {hit.point, nt};
            }
            return k;
        };
        size_t n = out.seeds.size();
        std::vector<std::array<Plane, kMaxPlanes>> planes(n);
        std::vector<uint8_t> nplanes(n, 0);
        parallelFor(n, threads, [&](size_t i, int) { nplanes[i] = uint8_t(facesOf(out.seeds[i], planes[i])); });

        // Thin walls (two opposite faces closer than the local cell size: one layer of cells):
        // the seed moves onto the mid-surface, so its cell walls run square through the wall
        // (straight holes in a perforated plate, straight posts between its faces).
        std::vector<uint8_t> flat(n, 0);
        parallelFor(n, threads, [&](size_t i, int) {
            const Vec3 s = out.seeds[i];
            for (int a = 0; a < nplanes[i]; ++a)
                for (int b = a + 1; b < nplanes[i]; ++b) {
                    const Plane& pa = planes[i][size_t(a)];
                    const Plane& pb = planes[i][size_t(b)];
                    if (dot(pa.n, pb.n) > -0.8f) continue;
                    const float da = dot(pa.foot - s, pa.n), db = dot(pb.foot - s, pb.n);
                    if (da + db >= cellAt(s)) continue;
                    out.seeds[i] = s + pa.n * (0.5f * (da - db));
                    flat[i] = 1;
                    return;
                }
        });
        if (std::find(flat.begin(), flat.end(), 1) != flat.end()) {
            // Flattening crowds seeds that sat at different depths: thin them out, keeping
            // the others and then the flattened ones in order (deterministic).
            const float h = 0.75f * rr.maxCell;
            std::unordered_map<uint64_t, std::vector<uint32_t>> grid;
            auto key = [&](int x, int y, int z) {
                return (uint64_t(uint32_t(x) & 0x1fffff) << 42) | (uint64_t(uint32_t(y) & 0x1fffff) << 21) |
                       uint64_t(uint32_t(z) & 0x1fffff);
            };
            auto cellOf = [&](const Vec3& p, int c[3]) {
                for (int a = 0; a < 3; ++a) c[a] = int(std::floor(p[a] / h));
            };
            std::vector<uint8_t> kept(n, 0);
            auto tryKeep = [&](uint32_t i) {
                const Vec3 p = out.seeds[i];
                const float rad = 0.75f * cellAt(p);
                int c[3];
                cellOf(p, c);
                if (flat[i])
                    for (int dz = -1; dz <= 1; ++dz)
                        for (int dy = -1; dy <= 1; ++dy)
                            for (int dx = -1; dx <= 1; ++dx) {
                                auto it = grid.find(key(c[0] + dx, c[1] + dy, c[2] + dz));
                                if (it == grid.end()) continue;
                                for (uint32_t j : it->second)
                                    if (length2(out.seeds[j] - p) < rad * rad) return;
                            }
                grid[key(c[0], c[1], c[2])].push_back(i);
                kept[i] = 1;
            };
            for (uint32_t i = 0; i < n; ++i)
                if (!flat[i]) tryKeep(i);
            for (uint32_t i = 0; i < n; ++i)
                if (flat[i]) tryKeep(i);
            size_t w = 0;
            for (size_t i = 0; i < n; ++i)
                if (kept[i]) {
                    out.seeds[w] = out.seeds[i];
                    flat[w] = flat[i];
                    ++w;
                }
            n = w;
            out.seeds.resize(n);
            flat.resize(n);
            planes.resize(n);
            nplanes.resize(n);
            // Faces as seen from the new positions.
            parallelFor(n, threads, [&](size_t i, int) { nplanes[i] = uint8_t(facesOf(out.seeds[i], planes[i])); });
        }
        out.interiorSeeds = n;
        mirror.interior = n;
        for (size_t i = 0; i < n; ++i) {
            const Vec3 s = out.seeds[i];
            for (int a = 0; a < nplanes[i]; ++a) {
                const Plane& pl = planes[i][size_t(a)];
                const Vec3 m = s + pl.n * (2.0f * dot(pl.foot - s, pl.n));
                if (part.sample(m) <= 0) continue;  // concave spot: the mirror would land inside
                out.seeds.push_back(m);
                mirror.owner.push_back(uint32_t(i));
            }
        }
    }
    seedsQ.clear();
    for (const auto& p : out.seeds) seedsQ.push_back({p.x, p.y, p.z / zs});

    const float voxel = r.voxel;
    const bool cells = r.lattice == LatticeType::VoronoiCells;
    const float maxWall = std::max({r.wall, r.ramp.nearWall, r.ramp.farWall});
    if (!cells) {
        std::vector<Beam> beams;
        VoronoiDiagram vd = computeVoronoi(seedsQ, sp.domain, threads, &mirror);
        auto addBeam = [&](const Vec3& a, const Vec3& b) {
            const Vec3 d = b - a;
            const float len = length(d);
            if (len < 1e-4f) return;
            if (rr.minBeamAngleDeg > 0 &&
                std::asin(std::min(1.0f, std::fabs(d.z) / len)) * 180.0f / kPi < rr.minBeamAngleDeg)
                return;
            // Skip beams that cannot reach the part.
            const float reach = 0.5f * len + maxWall;
            if (part.sample(a) > reach && part.sample(b) > reach && part.sample((a + b) * 0.5f) > reach) return;
            beams.push_back({a, b, 0.5f * wallAt(a), 0.5f * wallAt(b)});
        };
        if (r.lattice == LatticeType::Voronoi) {
            out.candidateBeams = vd.edges.size();
            for (const auto& e : vd.edges) addBeam(toReal(e.a), toReal(e.b));
            if (r.closeBeams) {
                // The cell pattern traced on the surface, as beams lying just under it: they
                // join the ends of the beams the surface cuts ("closing open beams").
                for (const auto& e : vd.surfaceEdges) {
                    const Vec3 a = toReal(e.a), b = toReal(e.b);
                    const float ra = 0.5f * wallAt(a), rb = 0.5f * wallAt(b);
                    const Beam beam{a + e.inward * ra, b + e.inward * rb, ra, rb};
                    if (length(beam.b - beam.a) > 1e-4f) beams.push_back(beam);
                }
                out.closingBeams = vd.surfaceEdges.size();
            }
        } else {
            out.candidateBeams = vd.pairs.size();
            for (const auto& [i, j] : vd.pairs) addBeam(out.seeds[i], out.seeds[j]);
        }
        const float reach = std::max(4 * voxel, r.blend + 2 * voxel);
        out.beams.build(std::move(beams), 0.6f, reach);
    }
    if (cells) {
        const float cutoff = 0.5f * maxWall + std::max(4 * voxel, r.blend + 2 * voxel);
        const std::vector<Vec3> interior(out.seeds.begin(), out.seeds.begin() + ptrdiff_t(out.interiorSeeds));
        out.walls.build(interior, partBounds.padded(2 * voxel + r.blend), cutoff, threads);
    }
}

}  // namespace lat
