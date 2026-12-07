#include "latticer/layer_mesher.hpp"

#include <algorithm>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <exception>
#include <mutex>
#include <thread>
#include <memory>
#include <stdexcept>

namespace lat {

Frame buildFrame(const Vec3& up) {
    const Vec3 u = normalize(up);
    if (u.z > 0.99999f) return Frame{};
    return Frame::fromNormal({0, 0, 0}, u);
}

namespace {

// A gusset: straight segment from an unsupported point (top) down to its landing point.
// Coordinates are grid units: x, y in pixels, z in layers.
struct Gusset {
    float tx, ty;
    int tz;
    float bx, by;
    int bz;
};

// Best landing point found below a pixel (z < 0: none).
struct Landing {
    float x = 0, y = 0;
    int z = -1;
};

// Hands triangle batches to the sink on a background thread, so writing the STL overlaps with
// evaluating and meshing the next layers. The queue is bounded to keep memory flat.
class AsyncSink {
public:
    explicit AsyncSink(const TriangleSink& sink) : sink_(sink), thread_([this] { run(); }) {}
    ~AsyncSink() {
        try { finish(); } catch (...) {}
    }
    void push(std::vector<Triangle>&& tris) {
        if (tris.empty()) return;
        std::unique_lock<std::mutex> lock(m_);
        space_.wait(lock, [&] { return queue_.size() < kMaxQueued || error_; });
        if (error_) std::rethrow_exception(error_);
        queue_.push_back(std::move(tris));
        ready_.notify_one();
    }
    void finish() {
        {
            std::lock_guard<std::mutex> lock(m_);
            if (done_) return;
            done_ = true;
        }
        ready_.notify_one();
        thread_.join();
        if (error_) std::rethrow_exception(error_);
    }

private:
    static constexpr size_t kMaxQueued = 16;
    void run() {
        for (;;) {
            std::vector<Triangle> batch;
            {
                std::unique_lock<std::mutex> lock(m_);
                ready_.wait(lock, [&] { return !queue_.empty() || done_; });
                if (queue_.empty()) return;
                batch = std::move(queue_.front());
                queue_.pop_front();
            }
            space_.notify_one();
            if (error_) continue;  // drain without writing after a failure
            try {
                sink_(batch.data(), batch.size());
            } catch (...) {
                std::lock_guard<std::mutex> lock(m_);
                error_ = std::current_exception();
                space_.notify_all();
            }
        }
    }
    const TriangleSink& sink_;
    std::mutex m_;
    std::condition_variable ready_, space_;
    std::deque<std::vector<Triangle>> queue_;
    std::exception_ptr error_;
    bool done_ = false;
    std::thread thread_;
};

// Shared layer grid: evaluation, support test and slab meshing in the build frame.
class LayerGrid {
public:
    LayerGrid(const Program& program, const FieldContext& ctx, const LayerMeshParams& p, const ChunkSkip& skip)
        : program_(program), ctx_(ctx), skip_(skip), F_(p.frame) {
        h = p.voxel;
        if (!(h > 0)) throw std::invalid_argument("layer mesher: voxel must be positive");
        if (!p.localDomain.valid()) throw std::invalid_argument("layer mesher: invalid domain");
        lo = Vec3d(p.localDomain.lo);
        for (int a = 0; a < 3; ++a) N[a] = std::max(2, int(std::ceil(p.localDomain.size()[a] / h)));
        W = N[0] + 1;
        H = N[1] + 1;
        L = N[2] + 1;
        P = size_t(W) * H;
        threads = p.threads > 0 ? p.threads : defaultThreadCount();
        evaluators_.resize(static_cast<size_t>(threads));
        fo_ = Vec3d(F_.origin);
        fx_ = Vec3d(F_.axisX);
        fy_ = Vec3d(F_.axisY);
        fz_ = Vec3d(F_.axisZ);
    }

    Vec3 world(double i, double j, double k) const {
        const double x = lo.x + i * h, y = lo.y + j * h, z = lo.z + k * h;
        return {float(fo_.x + fx_.x * x + fy_.x * y + fz_.x * z), float(fo_.y + fx_.y * x + fy_.y * y + fz_.y * z),
                float(fo_.z + fx_.z * x + fy_.z * y + fz_.z * z)};
    }
    double layerZ(int k) const { return lo.z + k * h; }
    bool interior(int i, int j) const { return i > 0 && j > 0 && i < N[0] && j < N[1]; }

    // Raw design field of layer k (boundary forced positive so the output is closed).
    void eval(int k, std::vector<float>& out) {
        const int T = 32;
        const int tilesX = (W + T - 1) / T, tilesY = (H + T - 1) / T;
        std::vector<uint8_t> skipTile(size_t(tilesX) * tilesY, 0);
        if (skip_) {
            parallelFor(skipTile.size(), threads, [&](size_t t, int) {
                const int tx = int(t % size_t(tilesX)), ty = int(t / size_t(tilesX));
                Box3 b;
                for (int c = 0; c < 4; ++c)
                    b.expand(world(std::min(W - 1, tx * T + ((c & 1) ? T : 0)),
                                   std::min(H - 1, ty * T + ((c & 2) ? T : 0)), k));
                skipTile[t] = skip_(b.padded(float(h))) ? 1 : 0;
            });
        }
        const float far = float(4 * h), tiny = float(h * 1e-3);
        const bool edgeLayer = k == 0 || k == N[2];
        parallelFor(size_t(H), threads, [&](size_t j, int tid) {
            auto& ev = evaluators_[size_t(tid)];
            if (!ev) ev = std::make_unique<Evaluator>(program_, ctx_);
            std::vector<float> xs, ys, zs, vs;
            std::vector<int> idx;
            const size_t ty = j / T;
            for (int i = 0; i < W; ++i) {
                if (skipTile[ty * size_t(tilesX) + size_t(i / T)]) {
                    out[j * W + i] = far;
                    continue;
                }
                const Vec3 p = world(i, double(j), k);
                xs.push_back(p.x);
                ys.push_back(p.y);
                zs.push_back(p.z);
                idx.push_back(i);
            }
            vs.resize(xs.size());
            if (!xs.empty()) ev->eval(xs.data(), ys.data(), zs.data(), vs.data(), xs.size());
            for (size_t n = 0; n < idx.size(); ++n) out[j * W + size_t(idx[n])] = vs[n];
            const bool edgeRow = j == 0 || int(j) == N[1];
            for (int i = 0; i < W; ++i) {
                float& v = out[j * W + i];
                if (std::isnan(v)) v = tiny;
                if (edgeLayer || edgeRow || i == 0 || i == N[0]) v = std::max(v, tiny);
            }
        });
    }

    float bilinear(const std::vector<float>& f, double x, double y) const {
        x = std::min(std::max(x, 0.0), double(W - 1) - 1e-6);
        y = std::min(std::max(y, 0.0), double(H - 1) - 1e-6);
        const int i = int(x), j = int(y);
        const double tx = x - i, ty = y - j;
        const float* r0 = &f[size_t(j) * W + i];
        const float* r1 = r0 + W;
        return float((r0[0] * (1 - tx) + r0[1] * tx) * (1 - ty) + (r1[0] * (1 - tx) + r1[1] * tx) * ty);
    }

    // Is there material in `below` within `reach` pixels of (i, j)? Pixel scan plus sub-pixel rings.
    bool supported(const std::vector<float>& below, int i, int j, double reach) const {
        if (below[size_t(j) * W + i] < 0) return true;
        const int R = int(std::ceil(reach));
        for (int dj = -R; dj <= R; ++dj)
            for (int di = -R; di <= R; ++di) {
                if (di * di + dj * dj > reach * reach + 1e-6) continue;
                const int x = i + di, y = j + dj;
                if (x < 0 || y < 0 || x >= W || y >= H) continue;
                if (below[size_t(y) * W + x] < 0) return true;
            }
        for (double rr : {reach, reach * 0.5})
            for (int a = 0; a < 16; ++a) {
                const double ang = 2.0 * 3.14159265358979 * a / 16.0;
                if (bilinear(below, i + rr * std::cos(ang), j + rr * std::sin(ang)) < 0) return true;
            }
        return false;
    }

    // Marching cubes between layers k and k+1.
    void meshSlab(int k, const std::vector<float>& lower, const std::vector<float>& upper,
                  AsyncSink& sink, MeshStats& stats, const Vec3d& volOrigin) {
        const McTable& table = marchingCubesTable();
        std::vector<std::vector<Triangle>> buf(static_cast<size_t>(threads));
        std::vector<double> vol(static_cast<size_t>(threads), 0.0), area(static_cast<size_t>(threads), 0.0);
        std::vector<Box3> bounds(static_cast<size_t>(threads));
        parallelFor(size_t(N[1]), threads, [&](size_t j, int tid) {
            auto& out = buf[size_t(tid)];
            // Row-local sums: per-thread slots written per triangle would share cache lines.
            double rowVol = 0, rowArea = 0;
            Box3 rowBounds;
            for (int i = 0; i < N[0]; ++i) {
                float v[8];
                int mask = 0;
                for (int c = 0; c < 8; ++c) {
                    const auto& layer = (c & 4) ? upper : lower;
                    v[c] = layer[(j + size_t((c >> 1) & 1)) * W + size_t(i + (c & 1))];
                    mask |= (v[c] < 0) << c;
                }
                if (mask == 0 || mask == 255) continue;
                Vec3 ev[12];
                uint16_t have = 0;
                auto edgeVertex = [&](int e) -> const Vec3& {
                    if (!(have & (1 << e))) {
                        const int c0 = table.edgeCorners[e][0], c1 = table.edgeCorners[e][1];
                        float t = v[c0] / (v[c0] - v[c1]);
                        t = std::min(std::max(t, 1e-3f), 1.0f - 1e-3f);
                        double g[3] = {double(i + (c0 & 1)), double(j + size_t((c0 >> 1) & 1)),
                                       double(k + ((c0 >> 2) & 1))};
                        g[table.edgeAxis[e]] += t;
                        ev[e] = world(g[0], g[1], g[2]);
                        have |= uint16_t(1 << e);
                    }
                    return ev[e];
                };
                for (const auto& tri : table.tris[mask]) {
                    Triangle tr{{edgeVertex(tri[0]), edgeVertex(tri[1]), edgeVertex(tri[2])}};
                    const Vec3d a = Vec3d(tr.v[0]) - volOrigin, b = Vec3d(tr.v[1]) - volOrigin,
                                c = Vec3d(tr.v[2]) - volOrigin;
                    rowVol += dot(a, cross(b, c));
                    const Vec3d cr = cross(b - a, c - a);
                    rowArea += 0.5 * std::sqrt(dot(cr, cr));
                    for (const auto& p : tr.v) rowBounds.expand(p);
                    out.push_back(tr);
                }
            }
            vol[size_t(tid)] += rowVol;
            area[size_t(tid)] += rowArea;
            if (rowBounds.valid()) bounds[size_t(tid)].expand(rowBounds);
        });
        for (int t = 0; t < threads; ++t) {
            if (buf[size_t(t)].empty()) continue;
            stats.triangles += buf[size_t(t)].size();
            stats.volume += vol[size_t(t)] / 6.0;
            stats.area += area[size_t(t)];
            stats.bounds.expand(bounds[size_t(t)]);
            sink.push(std::move(buf[size_t(t)]));
        }
    }

    double h = 0;
    Vec3d lo;
    int N[3] = {0, 0, 0};
    int W = 0, H = 0, L = 0;
    size_t P = 0;
    int threads = 1;

private:
    const Program& program_;
    const FieldContext& ctx_;
    const ChunkSkip& skip_;
    Frame F_;
    Vec3d fo_, fx_, fy_, fz_;
    std::vector<std::unique_ptr<Evaluator>> evaluators_;
};

// Pass A (bottom-up over the raw design): find unsupported points and give each a straight
// gusset to the highest material inside its downward cone (slope = guard angle).
//
// Landing map: for every pixel of layer k, the highest material point (x, y, layer) below it
// that a line no flatter than the guard angle can reach. It propagates upward layer by layer:
// a pixel takes the best valid candidate among the material and the landing points of its
// 3x3 neighbourhood in the layer below, checked exactly against its own cone.
std::vector<Gusset> planGuard(LayerGrid& g, const SupportParams& sp, double reach, double step, int plateLayer,
                              double& unsupportedArea, const ProgressFn& progress) {
    const int W = g.W, H = g.H;
    std::vector<float> below(g.P), cur(g.P);
    std::vector<Landing> landBelow(g.P), land(g.P);
    std::vector<std::vector<Gusset>> found(static_cast<size_t>(g.threads));
    std::vector<double> area(static_cast<size_t>(g.threads), 0.0);
    const double pix2 = g.h * g.h;
    // Gusset centres must stay this far inside the part (mm).
    const float inset = float(0.75 * g.h);

    g.eval(0, below);
    for (int k = 1; k < g.L; ++k) {
        g.eval(k, cur);
        parallelFor(size_t(H), g.threads, [&](size_t jj, int) {
            const int j = int(jj);
            for (int i = 0; i < W; ++i) {
                Landing best;
                double bestD2 = 0;
                for (int dj = -1; dj <= 1; ++dj)
                    for (int di = -1; di <= 1; ++di) {
                        const int x = i + di, y = j + dj;
                        if (x < 0 || y < 0 || x >= W || y >= H) continue;
                        const size_t p = size_t(y) * W + x;
                        auto consider = [&](float lx, float ly, int lz) {
                            const double dx = lx - i, dy = ly - j, d2 = dx * dx + dy * dy;
                            const double r = (k - lz) * step + 1e-4;
                            if (d2 > r * r) return;
                            if (lz > best.z || (lz == best.z && d2 < bestD2)) {
                                best = {lx, ly, lz};
                                bestD2 = d2;
                            }
                        };
                        if (below[p] < 0) consider(float(x), float(y), k - 1);
                        if (landBelow[p].z >= 0) consider(landBelow[p].x, landBelow[p].y, landBelow[p].z);
                    }
                land[size_t(j) * W + i] = best;
            }
        });

        const bool onPlate = g.layerZ(k - 1) < double(sp.plateZ) + 0.25 * g.h;
        if (!onPlate) {
            parallelFor(size_t(H), g.threads, [&](size_t jj, int tid) {
                const int j = int(jj);
                for (int i = 0; i < W; ++i) {
                    if (cur[size_t(j) * W + i] >= 0 || g.supported(below, i, j, reach)) continue;
                    area[size_t(tid)] += pix2;
                    Landing l = land[size_t(j) * W + i];
                    if (l.z < 0) {
                        if (plateLayer < 0 || plateLayer >= k) continue;
                        l = {float(i), float(j), plateLayer};  // straight down to the plate
                    }
                    // The gusset must stay inside the part: sample it every couple of layers.
                    bool inside = true;
                    if (sp.part) {
                        const int n = std::max(1, (k - l.z) / 2);
                        for (int s = 0; s <= n && inside; ++s) {
                            const double t = double(s) / n;
                            const Vec3 w = g.world(i + (l.x - i) * t, j + (l.y - j) * t, k + (l.z - k) * t);
                            inside = sp.part->sample(w) < -inset;
                        }
                    }
                    if (inside) found[size_t(tid)].push_back({float(i), float(j), k, l.x, l.y, l.z});
                }
            });
        }
        below.swap(cur);
        landBelow.swap(land);
        if (progress && (k % 16 == 0 || k == g.L - 1)) progress("support plan", double(k) / double(g.L - 1));
    }
    std::vector<Gusset> all;
    for (auto& f : found) all.insert(all.end(), f.begin(), f.end());
    for (double a : area) unsupportedArea += a;
    return all;
}

}  // namespace

MeshStats meshFieldLayered(const Program& program, const FieldContext& ctx, const LayerMeshParams& params,
                           const TriangleSink& sink, SupportStats* supportStatsOut, const ChunkSkip& skip,
                           const ProgressFn& progress) {
    LayerGrid g(program, ctx, params, skip);
    const SupportParams& sp = params.support;
    if (sp.guard && sp.guardDeg < sp.overhangDeg)
        throw std::invalid_argument("guard angle must be at least the overhang limit");
    const double reach = 1.0 / std::tan(double(sp.overhangDeg) * kPi / 180.0);
    const double step = 1.0 / std::tan(double(std::max(sp.guardDeg, sp.overhangDeg)) * kPi / 180.0);
    const int W = g.W, H = g.H;
    const double h = g.h, pix2 = h * h;
    const bool check = sp.analyze || sp.guard;
    SupportStats ss;

    // Lowest layer at or above the plate.
    int plateLayer = int(std::ceil((double(sp.plateZ) - g.lo.z) / h));
    if (plateLayer < 1 || plateLayer >= g.N[2]) plateLayer = -1;

    // Pass A: plan the gussets.
    std::vector<Gusset> gussets;
    if (sp.guard) {
        gussets = planGuard(g, sp, reach, step, plateLayer, ss.unsupportedArea, progress);
        std::sort(gussets.begin(), gussets.end(), [](const Gusset& a, const Gusset& b) { return a.bz < b.bz; });
    }
    // Gusset cross-section radius (pixels) and the stamp window around it.
    const double rho = std::max(0.8, double(sp.guardRadius) / h);
    const int win = int(std::ceil(rho + 2.0));

    // Pass B: final field = raw design + gussets; mesh it and re-check every layer.
    MeshStats stats;
    stats.gridNodes = uint64_t(g.P) * uint64_t(g.L);
    stats.chunks = uint64_t(g.L - 1);
    const Vec3d volOrigin(params.frame.toWorld(params.localDomain.center()));
    std::vector<float> below(g.P), cur(g.P);
    std::vector<const Gusset*> active;
    size_t nextGusset = 0;
    const int band = 16;
    const int bands = (H + band - 1) / band;
    std::vector<std::vector<std::pair<float, float>>> centres(static_cast<size_t>(bands));
    std::vector<double> addedPix(static_cast<size_t>(g.threads)), interior(static_cast<size_t>(g.threads)),
        exterior(static_cast<size_t>(g.threads)), unsup(static_cast<size_t>(g.threads));

    AsyncSink writer(sink);
    g.eval(0, below);
    for (int k = 1; k < g.L; ++k) {
        g.eval(k, cur);

        // Stamp the gussets crossing this layer (layers bz .. tz-1 of each).
        if (!gussets.empty() && k < g.N[2]) {
            while (nextGusset < gussets.size() && gussets[nextGusset].bz <= k) active.push_back(&gussets[nextGusset++]);
            active.erase(std::remove_if(active.begin(), active.end(), [&](const Gusset* s) { return s->tz <= k; }),
                         active.end());
            for (auto& c : centres) c.clear();
            for (const Gusset* s : active) {
                const double t = s->tz == s->bz ? 0.0 : double(k - s->bz) / double(s->tz - s->bz);
                const float cx = float(s->bx + (s->tx - s->bx) * t), cy = float(s->by + (s->ty - s->by) * t);
                const int b0 = std::max(0, int(std::floor(cy - win)) / band);
                const int b1 = std::min(bands - 1, int(std::ceil(cy + win)) / band);
                for (int b = b0; b <= b1; ++b) centres[size_t(b)].push_back({cx, cy});
            }
            parallelFor(size_t(bands), g.threads, [&](size_t b, int tid) {
                const int y0 = int(b) * band, y1 = std::min(H - 1, y0 + band - 1);
                double added = 0;
                for (const auto& c : centres[b]) {
                    const int ylo = std::max(y0, int(std::floor(c.second)) - win);
                    const int yhi = std::min(y1, int(std::ceil(c.second)) + win);
                    const int xlo = std::max(0, int(std::floor(c.first)) - win);
                    const int xhi = std::min(W - 1, int(std::ceil(c.first)) + win);
                    for (int y = ylo; y <= yhi; ++y)
                        for (int x = xlo; x <= xhi; ++x) {
                            if (!g.interior(x, y)) continue;
                            const double dx = x - c.first, dy = y - c.second;
                            const float a = float((std::sqrt(dx * dx + dy * dy) - rho) * h);
                            float& v = cur[size_t(y) * W + x];
                            if (a < v) {
                                if (a < 0 && v >= 0) added += 1;
                                v = a;
                            }
                        }
                }
                addedPix[size_t(tid)] += added;
            });
        }

        // Re-check: every solid point of this (final) layer against the final layer below.
        const bool onPlate = g.layerZ(k - 1) < double(sp.plateZ) + 0.25 * h;
        if (check && !onPlate) {
            parallelFor(size_t(H), g.threads, [&](size_t jj, int tid) {
                const int j = int(jj);
                for (int i = 0; i < W; ++i) {
                    if (cur[size_t(j) * W + i] >= 0 || g.supported(below, i, j, reach)) continue;
                    unsup[size_t(tid)] += pix2;
                    const float pd = sp.part ? sp.part->sample(g.world(i, j, k)) : -1.0f;
                    (pd > -1.5 * h ? exterior : interior)[size_t(tid)] += pix2;
                }
            });
        }

        g.meshSlab(k - 1, below, cur, writer, stats, volOrigin);
        below.swap(cur);
        ++ss.layers;
        if (progress && (k % 16 == 0 || k == g.L - 1)) progress("layers", double(k) / double(g.L - 1));
    }
    writer.finish();
    for (int t = 0; t < g.threads; ++t) {
        ss.addedVolume += addedPix[size_t(t)] * pix2 * h;
        ss.residualInterior += interior[size_t(t)];
        ss.residualExterior += exterior[size_t(t)];
        if (!sp.guard) ss.unsupportedArea += unsup[size_t(t)];
    }
    ss.gussets = gussets.size();
    if (supportStatsOut) *supportStatsOut = ss;
    return stats;
}

}  // namespace lat
