#include "latticer/stochastic.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <unordered_map>

#include "latticer/layer_mesher.hpp"
#include "latticer/parallel.hpp"

namespace lat {

namespace {

uint64_t cellKey(int x, int y, int z) {
    return (uint64_t(uint32_t(x) & 0x1fffff) << 42) | (uint64_t(uint32_t(y) & 0x1fffff) << 21) |
           uint64_t(uint32_t(z) & 0x1fffff);
}

// A Voronoi edge (or closing beam) before the support-free rewrite. `ka`, `kb` are the Voronoi
// vertices it joins (for closing beams: before the offset under the surface), used to find
// which edges meet at a node; a, b is the beam itself.
struct Edge {
    Vec3 a, b, ka, kb;
    float ra, rb;
    bool closing;
};

struct SelfSupportParams {
    Vec3 up;
    float slope = 1;        // tan of the minimum beam angle
    float plate = 0;        // height of the build plate along up
    float plateTol = 0.1f;  // nodes this close to the plate stand on it
    float skin = 0;         // > 0: nodes this deep in the part are held by its skin
    float weldTol = 1e-3f;  // edge ends closer than this are one node
    float searchDepth = 8;  // how far below a node to look for something to stand on (mm)
    float probe = 0.5f;     // sampling step along candidate beams (mm)
};

// Rewrites a beam graph so it builds up from the plate without supports, every beam at least
// `slope` steep:
//  - an edge flatter than that becomes a pointed arch, two legs at exactly the minimum angle
//    meeting above it (closing beams whose arch would leave the part are dropped: no flat
//    bridges along the top);
//  - a node with nothing under it (every beam leaves it upward) gets a support strut down to
//    the highest point of a beam below it, inside its downward cone and inside the part.
// Nodes left without one are counted; the overhang guard props them up.
std::vector<Beam> selfSupporting(const std::vector<Edge>& edges, const SelfSupportParams& sp,
                                 const DistanceField& part, const std::function<float(const Vec3&)>& radiusAt,
                                 StochasticLattice& st) {
    const Vec3 up = sp.up;
    const float T = sp.slope;
    auto height = [&](const Vec3& p) { return dot(p, up); };
    auto across = [&](const Vec3& d) { return length(d - up * dot(d, up)); };

    // Nodes: edge ends welded on a hash grid.
    std::vector<Vec3> node;
    std::unordered_map<uint64_t, std::vector<uint32_t>> weldGrid;
    const float wcell = 4 * sp.weldTol;
    auto weld = [&](const Vec3& p) {
        const int c[3] = {int(std::floor(p.x / wcell)), int(std::floor(p.y / wcell)), int(std::floor(p.z / wcell))};
        for (int dz = -1; dz <= 1; ++dz)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    auto it = weldGrid.find(cellKey(c[0] + dx, c[1] + dy, c[2] + dz));
                    if (it == weldGrid.end()) continue;
                    for (uint32_t n : it->second)
                        if (length2(node[n] - p) <= sp.weldTol * sp.weldTol) return n;
                }
        node.push_back(p);
        weldGrid[cellKey(c[0], c[1], c[2])].push_back(uint32_t(node.size() - 1));
        return uint32_t(node.size() - 1);
    };

    // Arcs: every beam directed from its lower node `lo` (at a) to its upper node `hi` (at b).
    struct Arc {
        uint32_t lo, hi;
        Vec3 a, b;
        float ra, rb;
    };
    constexpr uint32_t kNone = 0xffffffffu;
    std::vector<Arc> arcs;
    arcs.reserve(edges.size() * 3 / 2);
    for (const Edge& e : edges) {
        uint32_t u = weld(e.ka), v = weld(e.kb);
        if (u == v) continue;
        Vec3 a = e.a, b = e.b;
        float ra = e.ra, rb = e.rb;
        float dh = height(b) - height(a);
        if (dh < 0) {
            std::swap(u, v);
            std::swap(a, b);
            std::swap(ra, rb);
            dh = -dh;
        }
        const float D = across(b - a);
        if (dh >= T * D) {
            arcs.push_back({u, v, a, b, ra, rb});
            continue;
        }
        // Pointed arch over the edge: the peak sits at the fraction t of the way across where
        // both legs climb at exactly the minimum slope.
        const float t = (dh + D * T) / (2 * D * T);
        const Vec3 m = a + (b - a) * t + up * (t * (D * T - dh));
        if (e.closing && part.sample(m) > 0) {
            ++st.droppedClosing;
            continue;
        }
        node.push_back(m);
        const uint32_t peak = uint32_t(node.size() - 1);
        const float rm = radiusAt(m);
        arcs.push_back({u, peak, a, m, ra, rm});
        arcs.push_back({v, peak, b, m, rb, rm});
        ++st.arches;
    }

    // Per node: how many beams come up into it, and the beams leaving it upward (CSR).
    const size_t nn = node.size();
    std::vector<uint32_t> incoming(nn, 0), outStart(nn + 1, 0);
    for (const Arc& a : arcs) {
        ++incoming[a.hi];
        ++outStart[a.lo + 1];
    }
    for (size_t i = 0; i < nn; ++i) outStart[i + 1] += outStart[i];
    std::vector<uint32_t> outArcs(arcs.size());
    {
        std::vector<uint32_t> fo(outStart.begin(), outStart.end() - 1);
        for (uint32_t k = 0; k < arcs.size(); ++k) outArcs[fo[arcs[k].lo]++] = k;
    }
    std::vector<uint32_t> order(nn);
    for (uint32_t i = 0; i < nn; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](uint32_t x, uint32_t y) {
        const float hx = height(node[x]), hy = height(node[y]);
        return hx < hy || (hx == hy && x < y);
    });

    // Beams already built (their lower end is below the current node), on a coarse grid.
    const float gcell = sp.searchDepth;
    std::unordered_map<uint64_t, std::vector<uint32_t>> built;
    auto gridOf = [&](float v) { return int(std::floor(v / gcell)); };
    auto addBuilt = [&](uint32_t k) {
        const Arc& a = arcs[k];
        const Vec3 lo = vmin(a.a, a.b), hi = vmax(a.a, a.b);
        for (int z = gridOf(lo.z); z <= gridOf(hi.z); ++z)
            for (int y = gridOf(lo.y); y <= gridOf(hi.y); ++y)
                for (int x = gridOf(lo.x); x <= gridOf(hi.x); ++x) built[cellKey(x, y, z)].push_back(k);
    };
    std::vector<uint32_t> stamp(arcs.size(), kNone);
    struct Candidate {
        float score;
        Vec3 p;
    };
    std::vector<Candidate> cand;
    auto insidePart = [&](const Vec3& a, const Vec3& b) {
        const int n = std::max(2, int(std::ceil(length(b - a) / sp.probe)));
        for (int k = 1; k < n; ++k)
            if (part.sample(a + (b - a) * (float(k) / float(n))) >= 0) return false;
        return true;
    };
    const float boxR = sp.searchDepth * std::sqrt(1 + 1 / (T * T));

    for (uint32_t ni : order) {
        const Vec3 p = node[ni];
        const float h = height(p);
        const float sd = part.sample(p);
        bool held = incoming[ni] > 0                     // a beam comes up into it
                    || sd > 0.5f * radiusAt(p)           // outside the part: nothing to print here
                    || h <= sp.plate + sp.plateTol       // on the build plate
                    || (sp.skin > 0 && sd >= -sp.skin);  // in the skin
        if (!held) {
            // Something to stand on: the highest point of a built beam inside the downward cone.
            cand.clear();
            const int lo[3] = {gridOf(p.x - boxR), gridOf(p.y - boxR), gridOf(p.z - boxR)};
            const int hi[3] = {gridOf(p.x + boxR), gridOf(p.y + boxR), gridOf(p.z + boxR)};
            for (int z = lo[2]; z <= hi[2]; ++z)
                for (int y = lo[1]; y <= hi[1]; ++y)
                    for (int x = lo[0]; x <= hi[0]; ++x) {
                        auto it = built.find(cellKey(x, y, z));
                        if (it == built.end()) continue;
                        for (uint32_t k : it->second) {
                            if (stamp[k] == ni) continue;
                            stamp[k] = ni;
                            const Arc& a = arcs[k];
                            const int n = std::clamp(int(std::ceil(length(a.b - a.a) / sp.probe)), 1, 64);
                            for (int s = 0; s <= n; ++s) {
                                const Vec3 q = a.a + (a.b - a.a) * (float(s) / float(n));
                                const float dz = h - height(q);
                                if (dz <= 0 || dz > sp.searchDepth || dz < T * across(q - p)) continue;
                                cand.push_back({height(q), q});
                            }
                        }
                    }
            if (h - sp.plate <= sp.searchDepth) cand.push_back({sp.plate - 1, p - up * (h - sp.plate)});
            std::sort(cand.begin(), cand.end(), [](const Candidate& x, const Candidate& y) { return x.score > y.score; });
            const size_t tries = std::min<size_t>(cand.size(), 12);
            for (size_t c = 0; c < tries && !held; ++c) {
                if (!insidePart(cand[c].p, p)) continue;
                arcs.push_back({kNone, ni, cand[c].p, p, radiusAt(cand[c].p), radiusAt(p)});
                stamp.push_back(kNone);
                addBuilt(uint32_t(arcs.size() - 1));
                ++st.supportStruts;
                held = true;
            }
            if (!held) ++st.unsupportedNodes;  // left to the guard
        }
        // Its beams upward are built from here on (a node without support still counts as
        // built: the guard props it up, so nothing above has to be strutted twice).
        for (uint32_t k = outStart[ni]; k < outStart[ni + 1]; ++k) addBuilt(outArcs[k]);
    }

    std::vector<Beam> out;
    out.reserve(arcs.size());
    for (const Arc& a : arcs)
        if (length2(a.b - a.a) > 1e-8f) out.push_back({a.a, a.b, a.ra, a.rb});
    return out;
}

}  // namespace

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

    // Seeds are placed in "Q space": the build frame (z along the build direction) with z
    // divided by the stretch, so cells come out zStretch times taller than wide in the build
    // direction (support-free variants: more steep edges, taller pointed cells).
    const Vec3 up = rr.buildDir;
    const Frame F = buildFrame(up);
    const float zs = rr.zStretch;
    auto rotate = [&](const Vec3& v) { return Vec3{dot(F.axisX, v), dot(F.axisY, v), dot(F.axisZ, v)}; };
    auto unrotate = [&](const Vec3& l) { return F.axisX * l.x + F.axisY * l.y + F.axisZ * l.z; };
    auto toQ = [&](const Vec3& p) {
        const Vec3 l = rotate(p);
        return Vec3{l.x, l.y, l.z / zs};
    };
    auto fromQ = [&](const Vec3& q) { return unrotate({q.x, q.y, q.z * zs}); };
    // A plane's normal maps to Q space as S R n (S = diag(1, 1, zs)).
    auto normalToQ = [&](const Vec3& n) {
        const Vec3 l = rotate(n);
        return normalize(Vec3{l.x, l.y, l.z * zs});
    };

    // Seeds fill the part; seeds near the surface are then mirrored across it, so the cells
    // end exactly on the surface (beams end on it, closing beams trace the cell pattern on it).
    const Box3 domain = partBounds.padded(rr.maxCell);
    Box3 domainQ(toQ(domain.lo), toQ(domain.lo));
    for (int c = 0; c < 8; ++c)
        domainQ.expand(toQ({c & 1 ? domain.hi.x : domain.lo.x, c & 2 ? domain.hi.y : domain.lo.y,
                            c & 4 ? domain.hi.z : domain.lo.z}));
    auto keep = [&](const Vec3& p) { return part.sample(p) < 0; };

    SeedParams sp;
    sp.domain = domainQ;
    sp.minSpacing = rr.minCell;
    sp.maxSpacing = rr.maxCell;
    sp.spacing = [&](const Vec3& q) { return cellAt(fromQ(q)); };
    sp.keep = [&](const Vec3& q) { return keep(fromQ(q)); };
    sp.randomSeed = r.randomSeed;
    std::vector<Vec3> seedsQ = poissonSeeds(sp);
    out.seeds.clear();
    for (const auto& q : seedsQ) out.seeds.push_back(fromQ(q));
    // Each seed within reach of the surface is mirrored across its nearest face, and also
    // across other faces it sits squarely over (box edges and corners, both sides of a thin
    // plate), so its cell ends on every face it could reach.
    MirrorInfo mirror;
    std::vector<PlateAxis> plates;
    const bool traceSurface = r.lattice == LatticeType::Voronoi && r.closeBeams;
    {
        struct Plane {
            Vec3 foot, n;  // a point on the face and its outward unit normal
        };
        constexpr int kMaxPlanes = 4;
        const float cosSameFace = std::cos(30.0f * kPi / 180.0f);  // a different face: > 30 deg off
        const float cosSquare = std::cos(5.0f * kPi / 180.0f);     // foot square to the face plane
        const float maxDepth = rr.maxCell * std::max(1.0f, zs);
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
        std::vector<Vec3> wallNormal(n);  // flattened seeds: the wall's normal and half thickness
        std::vector<float> wallHalf(n, 0);
        parallelFor(n, threads, [&](size_t i, int) {
            const Vec3 s = out.seeds[i];
            auto thin = [&](int a, int b) {
                const Plane& pa = planes[i][size_t(a)];
                const Plane& pb = planes[i][size_t(b)];
                return dot(pa.n, pb.n) <= -0.8f && dot(pa.foot - s, pa.n) + dot(pb.foot - s, pb.n) < cellAt(s);
            };
            // Thin across two directions (a rod: a stiletto, a strut of the part): flattening
            // would line its seeds up on the axis, leaving only rings around it. Left as is.
            for (int a = 0; a < nplanes[i]; ++a)
                for (int b = a + 1; b < nplanes[i]; ++b) {
                    if (!thin(a, b)) continue;
                    for (int c = 0; c < nplanes[i]; ++c)
                        for (int d = c + 1; d < nplanes[i]; ++d)
                            if (c != a && c != b && d != a && d != b && thin(c, d) &&
                                std::fabs(dot(planes[i][size_t(c)].n, planes[i][size_t(a)].n)) < 0.5f)
                                return;
                }
            for (int a = 0; a < nplanes[i]; ++a)
                for (int b = a + 1; b < nplanes[i]; ++b) {
                    const Plane& pa = planes[i][size_t(a)];
                    const Plane& pb = planes[i][size_t(b)];
                    if (!thin(a, b)) continue;
                    const float da = dot(pa.foot - s, pa.n), db = dot(pb.foot - s, pb.n);
                    out.seeds[i] = s + pa.n * (0.5f * (da - db));
                    flat[i] = 1;
                    wallNormal[i] = normalize(pa.n - pb.n);
                    wallHalf[i] = 0.5f * (da + db);
                    return;
                }
        });
        if (std::find(flat.begin(), flat.end(), 1) != flat.end()) {
            // Flattening crowds seeds that sat at different depths: thin them out (in Q space,
            // where the spacing was set), keeping the others and then the flattened ones in
            // order (deterministic).
            const float h = 0.75f * rr.maxCell;
            std::unordered_map<uint64_t, std::vector<uint32_t>> grid;
            std::vector<Vec3> q(n);
            for (size_t i = 0; i < n; ++i) q[i] = toQ(out.seeds[i]);
            auto cellOf = [&](const Vec3& p, int c[3]) {
                for (int a = 0; a < 3; ++a) c[a] = int(std::floor(p[a] / h));
            };
            std::vector<uint8_t> kept(n, 0);
            auto tryKeep = [&](uint32_t i) {
                const Vec3 p = q[i];
                const float rad = 0.75f * cellAt(out.seeds[i]);
                int c[3];
                cellOf(p, c);
                if (flat[i])
                    for (int dz = -1; dz <= 1; ++dz)
                        for (int dy = -1; dy <= 1; ++dy)
                            for (int dx = -1; dx <= 1; ++dx) {
                                auto it = grid.find(cellKey(c[0] + dx, c[1] + dy, c[2] + dz));
                                if (it == grid.end()) continue;
                                for (uint32_t j : it->second)
                                    if (length2(q[j] - p) < rad * rad) return;
                            }
                grid[cellKey(c[0], c[1], c[2])].push_back(i);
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
                    wallNormal[w] = wallNormal[i];
                    wallHalf[w] = wallHalf[i];
                    ++w;
                }
            n = w;
            out.seeds.resize(n);
            flat.resize(n);
            wallNormal.resize(n);
            wallHalf.resize(n);
            planes.resize(n);
            nplanes.resize(n);
            // Faces as seen from the new positions.
            parallelFor(n, threads, [&](size_t i, int) { nplanes[i] = uint8_t(facesOf(out.seeds[i], planes[i])); });
        }
        out.interiorSeeds = n;
        mirror.interior = n;
        // Pointed cells: a seed in a near-vertical thin wall measures across the wall only, so
        // its holes go straight through (see PlateAxis).
        if (r.lattice == LatticeType::VoronoiCells && r.supportFree) {
            plates.assign(n, PlateAxis{});
            const float maxWall = std::max({r.wall, r.ramp.nearWall, r.ramp.farWall});
            for (size_t i = 0; i < n; ++i) {
                if (!flat[i]) continue;
                const Vec3 nf = wallNormal[i];
                const float vert = dot(nf, up);
                if (std::fabs(vert) > 0.6f) continue;  // flatter than ~37 deg from vertical: plain cones
                const float horiz = std::sqrt(1 - vert * vert);
                plates[i].across = normalize(cross(up, nf));
                plates[i].through = nf * (1.0f / horiz);
                plates[i].halfWidth = (wallHalf[i] + maxWall) / horiz;
            }
        }
        // Mirrors are reflections in Q space (where the diagram is computed), so that the
        // bisector of a seed and its mirror is the face plane there too. Not with closing beams:
        // there the pattern is traced on the surface itself, and the cut edges must run on to
        // meet it.
        for (size_t i = 0; i < n && !traceSurface; ++i) {
            const Vec3 s = toQ(out.seeds[i]);
            for (int a = 0; a < nplanes[i]; ++a) {
                const Plane& pl = planes[i][size_t(a)];
                const Vec3 nq = normalToQ(pl.n);
                const Vec3 m = fromQ(s + nq * (2.0f * dot(toQ(pl.foot) - s, nq)));
                if (part.sample(m) <= 0) continue;  // concave spot: the mirror would land inside
                out.seeds.push_back(m);
                mirror.owner.push_back(uint32_t(i));
            }
        }
    }
    seedsQ.clear();
    for (const auto& p : out.seeds) seedsQ.push_back(toQ(p));

    const float voxel = r.voxel;
    const bool cells = r.lattice == LatticeType::VoronoiCells;
    const bool supportFree = r.supportFree && rr.minBeamAngleDeg > 0;
    const float slope = std::tan(std::min(rr.minBeamAngleDeg, 89.0f) * kPi / 180.0f);
    const float maxWall = std::max({r.wall, r.ramp.nearWall, r.ramp.farWall});
    if (!cells) {
        std::vector<Beam> beams;
        VoronoiDiagram vd = computeVoronoi(seedsQ, domainQ, threads, &mirror);
        // Skip beams that cannot reach the part.
        auto reaches = [&](const Vec3& a, const Vec3& b) {
            const float reach = 0.5f * length(b - a) + maxWall;
            return part.sample(a) <= reach || part.sample(b) <= reach || part.sample((a + b) * 0.5f) <= reach;
        };
        if (r.lattice == LatticeType::Voronoi) {
            out.candidateBeams = vd.edges.size();
            std::vector<Edge> edges;
            for (const auto& e : vd.edges) {
                const Vec3 a = fromQ(e.a), b = fromQ(e.b);
                if (length(b - a) < 1e-4f || !reaches(a, b)) continue;
                edges.push_back({a, b, a, b, 0.5f * wallAt(a), 0.5f * wallAt(b), false});
            }
            if (r.closeBeams) {
                // The cell pattern traced on the surface (where the nearest seed changes), as
                // beams lying just under it: the edges the surface cuts end on its junctions.
                const float minWall = r.ramp.source == WallRamp::Source::None
                                          ? r.wall
                                          : std::min({r.wall, r.ramp.nearWall, r.ramp.farWall});
                SurfaceTraceParams tp;
                tp.maxEdge = 0.3f * rr.minCell;
                tp.simplify = std::max(0.01f, 0.08f * minWall);
                tp.metric = toQ;
                tp.creaseDeg = r.creaseDeg;
                tp.creaseMinLength = rr.minCell;
                tp.creaseSimplify = 0.5f * minWall;
                const std::vector<Vec3> interiorQ(seedsQ.begin(), seedsQ.begin() + ptrdiff_t(out.interiorSeeds));
                const SurfaceTrace trace = traceVoronoiOnSurface(partBvh.mesh(), interiorQ, tp, threads);
                size_t closing = 0;
                std::vector<const TraceCurve*> curves;
                for (const TraceCurve& c : trace.curves) curves.push_back(&c);
                for (const TraceCurve& c : trace.creases) curves.push_back(&c);
                for (const TraceCurve* cp : curves) {
                    const TraceCurve& c = *cp;
                    const size_t m = c.points.size();
                    for (size_t k = 0; k + 1 < m + (c.closed ? 1 : 0); ++k) {
                        const size_t k1 = (k + 1) % m;
                        const Vec3 a = c.points[k], b = c.points[k1];
                        const float ra = 0.5f * wallAt(a), rb = 0.5f * wallAt(b);
                        const Vec3 ba = a - c.normals[k] * ra, bb = b - c.normals[k1] * rb;
                        if (length(bb - ba) < 1e-4f) continue;
                        edges.push_back({ba, bb, a, b, ra, rb, true});
                        ++closing;
                    }
                }
                out.closingBeams = closing;
                out.traceJunctions = trace.junctions;
                out.creaseCurves = trace.creases.size();
            }
            if (supportFree) {
                SelfSupportParams ss;
                ss.up = up;
                ss.slope = slope;
                float plate = std::numeric_limits<float>::max();
                for (const auto& v : partBvh.mesh().verts) plate = std::min(plate, dot(v, up));
                ss.plate = plate;
                ss.plateTol = std::max(voxel, 0.02f * rr.minCell);
                ss.skin = r.mode == DesignMode::ShellInfill ? r.shell : 0.0f;
                ss.weldTol = 0.01f * rr.minCell;
                ss.searchDepth = 1.5f * rr.maxCell * zs;
                ss.probe = std::max(0.1f * rr.minCell, voxel);
                beams = selfSupporting(edges, ss, part, [&](const Vec3& p) { return 0.5f * wallAt(p); }, out);
            } else {
                for (const Edge& e : edges) beams.push_back({e.a, e.b, e.ra, e.rb});
            }
        } else {
            out.candidateBeams = vd.pairs.size();
            for (const auto& [i, j] : vd.pairs) {
                const Vec3 a = out.seeds[i], b = out.seeds[j];
                const Vec3 d = b - a;
                const float len = length(d);
                if (len < 1e-4f || !reaches(a, b)) continue;
                // Support-free Delaunay: only pairs steep enough are kept.
                if (supportFree && std::fabs(dot(d, up)) < slope * length(d - up * dot(d, up))) continue;
                beams.push_back({a, b, 0.5f * wallAt(a), 0.5f * wallAt(b)});
            }
        }
        const float reach = std::max(4 * voxel, r.blend + 2 * voxel);
        out.beams.build(std::move(beams), 0.6f, reach);
    }
    if (cells) {
        const float cutoff = 0.5f * maxWall + std::max(4 * voxel, r.blend + 2 * voxel);
        const std::vector<Vec3> interior(out.seeds.begin(), out.seeds.begin() + ptrdiff_t(out.interiorSeeds));
        ConeGauge gauge;
        if (supportFree) {
            gauge.up = up;
            gauge.roofSlope = slope;
        }
        out.walls.build(interior, partBounds.padded(2 * voxel + r.blend), cutoff, threads, gauge, std::move(plates));
    }
}

}  // namespace lat
