#include "latticer/mesher.hpp"

#include <atomic>
#include <cmath>
#include <memory>
#include <mutex>
#include <stdexcept>

namespace lat {

// ---------------------------------------------------------------------------------------------
// Table generation
//
// Corner c has offset (c&1, (c>>1)&1, (c>>2)&1). A corner is "inside" when its value is < 0.
// For every cube face the iso-curve is a set of segments joining crossing edges; on an
// ambiguous face (inside corners on a diagonal) the inside corners are cut off individually.
// Each crossing edge then touches exactly two segments, so segments chain into closed loops,
// which are oriented to face outward and fan-triangulated.

namespace {

McTable buildTable() {
    McTable t;
    int edgeId[8][8];
    for (auto& row : edgeId) for (int& e : row) e = -1;
    int ne = 0;
    for (int axis = 0; axis < 3; ++axis)
        for (int c = 0; c < 8; ++c)
            if (!(c & (1 << axis))) {
                const int d = c | (1 << axis);
                t.edgeCorners[ne] = {uint8_t(c), uint8_t(d)};
                t.edgeAxis[ne] = uint8_t(axis);
                edgeId[c][d] = edgeId[d][c] = ne++;
            }

    // Faces as cyclic corner lists.
    std::vector<std::array<int, 4>> faces;
    for (int axis = 0; axis < 3; ++axis) {
        const int u = (axis + 1) % 3, v = (axis + 2) % 3;
        for (int side = 0; side < 2; ++side) {
            auto corner = [&](int bu, int bv) {
                return (side << axis) | (bu << u) | (bv << v);
            };
            faces.push_back({corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)});
        }
    }

    auto cornerPos = [](int c) { return Vec3{float(c & 1), float((c >> 1) & 1), float((c >> 2) & 1)}; };

    for (int mask = 0; mask < 256; ++mask) {
        auto inside = [&](int c) { return (mask >> c) & 1; };
        std::vector<std::vector<int>> adj(12);
        for (const auto& q : faces) {
            int e[4];
            bool cross[4];
            int count = 0;
            for (int i = 0; i < 4; ++i) {
                e[i] = edgeId[q[i]][q[(i + 1) % 4]];
                cross[i] = inside(q[i]) != inside(q[(i + 1) % 4]);
                count += cross[i];
            }
            auto link = [&](int a, int b) { adj[a].push_back(b); adj[b].push_back(a); };
            if (count == 2) {
                int a = -1, b = -1;
                for (int i = 0; i < 4; ++i)
                    if (cross[i]) (a < 0 ? a : b) = e[i];
                link(a, b);
            } else if (count == 4) {
                for (int i = 0; i < 4; ++i)
                    if (inside(q[i])) link(e[(i + 3) % 4], e[i]);
            }
        }
        std::vector<bool> used(12, false);
        for (int start = 0; start < 12; ++start) {
            if (adj[start].empty() || used[start]) continue;
            if (adj[start].size() != 2) throw std::logic_error("MC table: bad edge valence");
            std::vector<int> loop;
            int prev = -1, cur = start;
            do {
                loop.push_back(cur);
                used[cur] = true;
                const int next = adj[cur][0] != prev ? adj[cur][0] : adj[cur][1];
                prev = cur;
                cur = next;
            } while (cur != start);
            // Orientation: Newell normal of the loop vs. inside->outside direction.
            Vec3 n, g;
            for (size_t i = 0; i < loop.size(); ++i) {
                const auto& ea = t.edgeCorners[loop[i]];
                const auto& eb = t.edgeCorners[loop[(i + 1) % loop.size()]];
                const Vec3 pa = (cornerPos(ea[0]) + cornerPos(ea[1])) * 0.5f;
                const Vec3 pb = (cornerPos(eb[0]) + cornerPos(eb[1])) * 0.5f;
                n += cross(pa, pb);
                const int in = inside(ea[0]) ? ea[0] : ea[1];
                const int out = inside(ea[0]) ? ea[1] : ea[0];
                g += cornerPos(out) - cornerPos(in);
            }
            if (dot(n, g) < 0) std::reverse(loop.begin(), loop.end());
            for (size_t i = 1; i + 1 < loop.size(); ++i)
                t.tris[mask].push_back({uint8_t(loop[0]), uint8_t(loop[i]), uint8_t(loop[i + 1])});
        }
    }
    return t;
}

}  // namespace

const McTable& marchingCubesTable() {
    static const McTable table = buildTable();
    return table;
}

// ---------------------------------------------------------------------------------------------
// Meshing

MeshStats meshField(const Program& program, const FieldContext& ctx, const MeshParams& params,
                    const TriangleSink& sink, const ChunkSkip& skip, const ProgressFn& progress) {
    const McTable& table = marchingCubesTable();
    const double h = params.voxel;
    if (!(h > 0)) throw std::invalid_argument("mesher: voxel must be positive");
    if (!params.domain.valid()) throw std::invalid_argument("mesher: invalid domain");
    const Vec3d lo(params.domain.lo);
    int64_t N[3];
    for (int a = 0; a < 3; ++a)
        N[a] = std::max<int64_t>(1, int64_t(std::ceil(params.domain.size()[a] / h)));
    const int C = std::max(4, params.chunkCells);
    int64_t nc[3];
    for (int a = 0; a < 3; ++a) nc[a] = (N[a] + C - 1) / C;
    const size_t totalChunks = size_t(nc[0] * nc[1] * nc[2]);
    const Vec3d volOrigin(params.domain.center());

    MeshStats stats;
    stats.gridNodes = uint64_t((N[0] + 1) * (N[1] + 1) * (N[2] + 1));
    stats.chunks = totalChunks;
    std::mutex sinkMutex;
    std::atomic<size_t> done{0};
    std::atomic<uint64_t> skipped{0};

    const int threads = params.threads > 0 ? params.threads : defaultThreadCount();
    std::vector<std::unique_ptr<Evaluator>> evaluators(static_cast<size_t>(threads));

    auto coord = [&](int a, int64_t i) { return float(lo.x * (a == 0) + lo.y * (a == 1) + lo.z * (a == 2) + double(i) * h); };

    parallelFor(totalChunks, threads, [&](size_t chunk, int tid) {
        if (!evaluators[tid]) evaluators[tid] = std::make_unique<Evaluator>(program, ctx);
        Evaluator& ev = *evaluators[tid];
        const int64_t cx = int64_t(chunk % nc[0]), cy = int64_t((chunk / nc[0]) % nc[1]),
                      cz = int64_t(chunk / (nc[0] * nc[1]));
        const int64_t g0[3] = {cx * C, cy * C, cz * C};
        int64_t g1[3];
        for (int a = 0; a < 3; ++a) g1[a] = std::min<int64_t>(g0[a] + C, N[a]);
        const int nx = int(g1[0] - g0[0]) + 1, ny = int(g1[1] - g0[1]) + 1, nz = int(g1[2] - g0[2]) + 1;

        auto finish = [&] {
            size_t d = ++done;
            if (progress && (d % 16 == 0 || d == totalChunks)) progress("meshing", double(d) / totalChunks);
        };
        const Box3 box({coord(0, g0[0]), coord(1, g0[1]), coord(2, g0[2])},
                       {coord(0, g1[0]), coord(1, g1[1]), coord(2, g1[2])});
        if (skip && skip(box)) {
            ++skipped;
            finish();
            return;
        }

        // Evaluate the field at all chunk nodes.
        const size_t count = size_t(nx) * ny * nz;
        std::vector<float> xs(count), ys(count), zs(count), vals(count);
        for (int k = 0, n = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i, ++n) {
                    xs[n] = coord(0, g0[0] + i);
                    ys[n] = coord(1, g0[1] + j);
                    zs[n] = coord(2, g0[2] + k);
                }
        ev.eval(xs.data(), ys.data(), zs.data(), vals.data(), count);
        // Close the surface at the domain boundary.
        const float tiny = float(h) * 1e-3f;
        for (int k = 0, n = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i, ++n) {
                    const int64_t gi = g0[0] + i, gj = g0[1] + j, gk = g0[2] + k;
                    if (gi == 0 || gj == 0 || gk == 0 || gi == N[0] || gj == N[1] || gk == N[2])
                        vals[n] = std::max(vals[n], tiny);
                    if (std::isnan(vals[n])) vals[n] = tiny;
                }

        auto idx = [&](int i, int j, int k) { return (size_t(k) * ny + j) * nx + i; };
        std::vector<Triangle> out;
        double vol = 0, area = 0;
        Box3 bounds;
        for (int k = 0; k + 1 < nz; ++k)
            for (int j = 0; j + 1 < ny; ++j)
                for (int i = 0; i + 1 < nx; ++i) {
                    float v[8];
                    int mask = 0;
                    for (int c = 0; c < 8; ++c) {
                        v[c] = vals[idx(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1))];
                        mask |= (v[c] < 0) << c;
                    }
                    if (mask == 0 || mask == 255) continue;
                    Vec3 ev3[12];
                    uint16_t have = 0;
                    auto edgeVertex = [&](int e) -> const Vec3& {
                        if (!(have & (1 << e))) {
                            const int c0 = table.edgeCorners[e][0], c1 = table.edgeCorners[e][1];
                            const int axis = table.edgeAxis[e];
                            float t = v[c0] / (v[c0] - v[c1]);
                            t = std::min(std::max(t, 1e-3f), 1.0f - 1e-3f);
                            const int64_t gc[3] = {g0[0] + i + (c0 & 1), g0[1] + j + ((c0 >> 1) & 1),
                                                   g0[2] + k + ((c0 >> 2) & 1)};
                            Vec3 p;
                            for (int a = 0; a < 3; ++a) {
                                const double base = (a == 0 ? lo.x : a == 1 ? lo.y : lo.z);
                                p[a] = float(base + (double(gc[a]) + (a == axis ? double(t) : 0.0)) * h);
                            }
                            ev3[e] = p;
                            have |= uint16_t(1 << e);
                        }
                        return ev3[e];
                    };
                    for (const auto& tri : table.tris[mask]) {
                        Triangle T{{edgeVertex(tri[0]), edgeVertex(tri[1]), edgeVertex(tri[2])}};
                        const Vec3d a = Vec3d(T.v[0]) - volOrigin, b = Vec3d(T.v[1]) - volOrigin,
                                    c = Vec3d(T.v[2]) - volOrigin;
                        vol += dot(a, cross(b, c));
                        const Vec3d cr = cross(b - a, c - a);
                        area += 0.5 * std::sqrt(dot(cr, cr));
                        for (const auto& p : T.v) bounds.expand(p);
                        out.push_back(T);
                    }
                }
        if (!out.empty()) {
            std::lock_guard<std::mutex> lock(sinkMutex);
            sink(out.data(), out.size());
            stats.triangles += out.size();
            stats.volume += vol / 6.0;
            stats.area += area;
            stats.bounds.expand(bounds);
        }
        finish();
    });
    stats.chunksSkipped = skipped;
    return stats;
}

TriangleSoup meshFieldToSoup(const Program& program, const FieldContext& ctx,
                             const MeshParams& params, MeshStats* stats) {
    TriangleSoup soup;
    MeshStats s = meshField(program, ctx, params, [&](const Triangle* t, size_t n) {
        soup.insert(soup.end(), t, t + n);
    });
    if (stats) *stats = s;
    return soup;
}

}  // namespace lat
