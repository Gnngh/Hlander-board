#include "latticer/voronoi.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <unordered_map>

#include "latticer/parallel.hpp"

namespace lat {

namespace {

// Static point grid (CSR) for range and nearest queries.
class PointGrid {
public:
    void build(const std::vector<Vec3>& pts, const Box3& bounds, float cell) {
        pts_ = &pts;
        Box3 b = bounds;
        for (const auto& p : pts) b.expand(p);
        origin_ = b.lo;
        cell_ = cell;
        for (;;) {
            for (int a = 0; a < 3; ++a) dims_[a] = std::max(1, int(std::ceil(b.size()[a] / cell_)) + 1);
            if (double(dims_[0]) * dims_[1] * dims_[2] <= 8e6) break;
            cell_ *= 1.25f;
        }
        inv_ = 1.0f / cell_;
        const size_t n = size_t(dims_[0]) * dims_[1] * dims_[2];
        start_.assign(n + 1, 0);
        for (const auto& p : pts) ++start_[cellOf(p) + 1];
        for (size_t c = 0; c < n; ++c) start_[c + 1] += start_[c];
        index_.resize(pts.size());
        std::vector<uint32_t> fill(start_.begin(), start_.end() - 1);
        for (size_t i = 0; i < pts.size(); ++i) index_[fill[cellOf(pts[i])]++] = uint32_t(i);
    }
    // Calls fn(index, dist2) for every point within r of p (and possibly a few beyond).
    template <class Fn>
    void forEachNear(const Vec3& p, float r, Fn&& fn) const {
        int lo[3], hi[3];
        for (int a = 0; a < 3; ++a) {
            lo[a] = std::max(0, int(std::floor((p[a] - r - origin_[a]) * inv_)));
            hi[a] = std::min(dims_[a] - 1, int(std::floor((p[a] + r - origin_[a]) * inv_)));
        }
        const float r2 = r * r;
        for (int k = lo[2]; k <= hi[2]; ++k)
            for (int j = lo[1]; j <= hi[1]; ++j)
                for (int i = lo[0]; i <= hi[0]; ++i) {
                    const size_t c = (size_t(k) * dims_[1] + j) * dims_[0] + i;
                    for (uint32_t n = start_[c]; n < start_[c + 1]; ++n) {
                        const float d2 = length2((*pts_)[index_[n]] - p);
                        if (d2 <= r2) fn(index_[n], d2);
                    }
                }
    }
    // Distance to the nearest point (inf if none).
    float nearest(const Vec3& p) const {
        float best2;
        nearestIndex(p, best2);
        return std::sqrt(best2);
    }
    // Index of the nearest point (-1 if none) and its squared distance.
    int64_t nearestIndex(const Vec3& p, float& best2) const {
        best2 = std::numeric_limits<float>::max();
        int64_t best = -1;
        const int ci[3] = {std::clamp(int(std::floor((p.x - origin_.x) * inv_)), 0, dims_[0] - 1),
                           std::clamp(int(std::floor((p.y - origin_.y) * inv_)), 0, dims_[1] - 1),
                           std::clamp(int(std::floor((p.z - origin_.z) * inv_)), 0, dims_[2] - 1)};
        // A query outside the grid is this far from its clamped cell already.
        float outside2 = 0;
        for (int a = 0; a < 3; ++a) {
            const float lo = origin_[a] + float(ci[a]) * cell_, hi = lo + cell_;
            const float d = p[a] < lo ? lo - p[a] : (p[a] > hi ? p[a] - hi : 0.0f);
            outside2 += d * d;
        }
        const int maxRing = std::max({dims_[0], dims_[1], dims_[2]});
        for (int ring = 0; ring <= maxRing; ++ring) {
            for (int k = ci[2] - ring; k <= ci[2] + ring; ++k)
                for (int j = ci[1] - ring; j <= ci[1] + ring; ++j)
                    for (int i = ci[0] - ring; i <= ci[0] + ring; ++i) {
                        if (std::max({std::abs(i - ci[0]), std::abs(j - ci[1]), std::abs(k - ci[2])}) != ring) continue;
                        if (i < 0 || j < 0 || k < 0 || i >= dims_[0] || j >= dims_[1] || k >= dims_[2]) continue;
                        const size_t c = (size_t(k) * dims_[1] + j) * dims_[0] + i;
                        for (uint32_t n = start_[c]; n < start_[c + 1]; ++n) {
                            const float d2 = length2((*pts_)[index_[n]] - p);
                            if (d2 < best2 || (d2 == best2 && int64_t(index_[n]) < best)) {
                                best2 = d2;
                                best = int64_t(index_[n]);
                            }
                        }
                    }
            const float reached = ring * cell_;
            if (best >= 0 && best2 <= reached * reached + outside2) break;
        }
        return best;
    }
    float cell() const { return cell_; }

private:
    size_t cellOf(const Vec3& p) const {
        int c[3];
        for (int a = 0; a < 3; ++a) c[a] = std::clamp(int(std::floor((p[a] - origin_[a]) * inv_)), 0, dims_[a] - 1);
        return (size_t(c[2]) * dims_[1] + c[1]) * dims_[0] + c[0];
    }
    const std::vector<Vec3>* pts_ = nullptr;
    Vec3 origin_;
    float cell_ = 1, inv_ = 1;
    int dims_[3] = {1, 1, 1};
    std::vector<uint32_t> start_, index_;
};

// ---- convex cell clipping -------------------------------------------------------------

struct Face {
    int id;                    // plane: neighbour seed index, or -1..-6 for the domain box
    std::vector<Vec3d> v;      // polygon, counter-clockwise seen from outside
    std::vector<int> nb;       // nb[i]: plane of the face across edge v[i] -> v[i+1]
};

struct Cell {
    std::vector<Face> faces;

    void initBox(const Box3& b) {
        const Vec3d lo(b.lo), hi(b.hi);
        auto P = [&](int i) { return Vec3d((i & 1) ? hi.x : lo.x, (i & 2) ? hi.y : lo.y, (i & 4) ? hi.z : lo.z); };
        // Faces CCW seen from outside; ids: -1 x-, -2 x+, -3 y-, -4 y+, -5 z-, -6 z+.
        faces = {
            {-1, {P(0), P(4), P(6), P(2)}, {-5, -4, -6, -3}},
            {-2, {P(1), P(3), P(7), P(5)}, {-5, -4, -6, -3}},
            {-3, {P(0), P(1), P(5), P(4)}, {-5, -2, -6, -1}},
            {-4, {P(2), P(6), P(7), P(3)}, {-1, -6, -2, -5}},
            {-5, {P(0), P(2), P(3), P(1)}, {-1, -4, -2, -3}},
            {-6, {P(4), P(5), P(7), P(6)}, {-3, -2, -4, -1}},
        };
        // Neighbour ids per edge (fixed up below from shared vertices, simplest and exact).
        for (auto& f : faces)
            for (size_t i = 0; i < f.v.size(); ++i) {
                const Vec3d& a = f.v[i];
                const Vec3d& c = f.v[(i + 1) % f.v.size()];
                for (const auto& g : faces) {
                    if (g.id == f.id) continue;
                    bool hasA = false, hasC = false;
                    for (const auto& w : g.v) {
                        hasA |= w.x == a.x && w.y == a.y && w.z == a.z;
                        hasC |= w.x == c.x && w.y == c.y && w.z == c.z;
                    }
                    if (hasA && hasC) f.nb[i] = g.id;
                }
            }
    }

    // Keeps the half-space dot(n, x) <= c. Returns false if the cell did not change.
    // `ok` is set false on a degenerate cut (left unapplied).
    bool clip(const Vec3d& n, double c, int id, bool& ok) {
        ok = true;
        bool cuts = false;
        for (const auto& f : faces) {
            for (const auto& v : f.v)
                if (dot(n, v) - c > 0) {
                    cuts = true;
                    break;
                }
            if (cuts) break;
        }
        if (!cuts) return false;

        struct Seg {
            int face;
            Vec3d entry;
            int exitNb;
        };
        std::vector<Seg> segs;
        std::vector<Face> out;
        out.reserve(faces.size() + 1);
        for (const auto& f : faces) {
            const size_t m = f.v.size();
            std::vector<double> s(m);
            int nin = 0;
            for (size_t i = 0; i < m; ++i) {
                s[i] = dot(n, f.v[i]) - c;
                nin += s[i] <= 0;
            }
            if (nin == int(m)) {
                out.push_back(f);
                continue;
            }
            if (nin == 0) continue;
            Face g;
            g.id = f.id;
            int exits = 0, entries = 0;
            Seg seg{f.id, {}, 0};
            for (size_t i = 0; i < m; ++i) {
                const size_t j = (i + 1) % m;
                const bool inI = s[i] <= 0, inJ = s[j] <= 0;
                if (inI) {
                    g.v.push_back(f.v[i]);
                    g.nb.push_back(f.nb[i]);
                }
                if (inI != inJ) {
                    const double t = s[i] / (s[i] - s[j]);
                    const Vec3d x = f.v[i] + (f.v[j] - f.v[i]) * t;
                    if (inI) {  // exit: the cut edge follows
                        g.v.push_back(x);
                        g.nb.push_back(id);
                        seg.exitNb = f.nb[i];
                        ++exits;
                    } else {  // entry
                        g.v.push_back(x);
                        g.nb.push_back(f.nb[i]);
                        seg.entry = x;
                        ++entries;
                    }
                }
            }
            if (exits != 1 || entries != 1) {
                ok = false;
                return false;
            }
            out.push_back(std::move(g));
            segs.push_back(seg);
        }
        // New face: entry points chained face -> face across its exit edge.
        Face nf;
        nf.id = id;
        if (segs.size() < 3) {
            ok = false;
            return false;
        }
        size_t cur = 0;
        for (size_t step = 0; step < segs.size(); ++step) {
            nf.v.push_back(segs[cur].entry);
            nf.nb.push_back(segs[cur].face);
            const int next = segs[cur].exitNb;
            size_t k = 0;
            while (k < segs.size() && segs[k].face != next) ++k;
            if (k == segs.size()) {
                ok = false;
                return false;
            }
            cur = k;
        }
        if (cur != 0) {
            ok = false;
            return false;
        }
        out.push_back(std::move(nf));
        faces.swap(out);
        return true;
    }

    double maxDist2(const Vec3d& s) const {
        double m = 0;
        for (const auto& f : faces)
            for (const auto& v : f.v) {
                const Vec3d d = v - s;
                m = std::max(m, dot(d, d));
            }
        return m;
    }

    double volume(const Vec3d& s) const {
        double vol = 0;
        for (const auto& f : faces)
            for (size_t i = 1; i + 1 < f.v.size(); ++i)
                vol += dot(f.v[0] - s, cross(f.v[i] - s, f.v[i + 1] - s));
        return vol / 6.0;
    }
};

}  // namespace

// ---- seeds -------------------------------------------------------------------------------

std::vector<Vec3> poissonSeeds(const SeedParams& sp) {
    if (!sp.domain.valid()) throw std::invalid_argument("seeds: invalid domain");
    if (!(sp.minSpacing > 0) || sp.maxSpacing < sp.minSpacing) throw std::invalid_argument("seeds: bad spacing");
    // Poisson-disk radius relative to the cell size: a maximal sampling with radius r has
    // about 0.7 / r^3 points per volume, so r = 0.88 s gives one seed per s^3.
    constexpr float kRadius = 0.88f;
    const float rmin = kRadius * sp.minSpacing, rmax = kRadius * sp.maxSpacing;
    auto radius = [&](const Vec3& p) {
        const float s = sp.spacing ? sp.spacing(p) : sp.minSpacing;
        return kRadius * clampf(s, sp.minSpacing, sp.maxSpacing);
    };

    const Box3 D = sp.domain;
    const Vec3 size = D.size();
    float cell = rmax * 0.5f;
    cell = std::max(cell, float(std::cbrt(double(size.x) * size.y * size.z / 8e6)));
    int dims[3];
    for (int a = 0; a < 3; ++a) dims[a] = std::max(1, int(std::ceil(size[a] / cell)));
    const float inv = 1.0f / cell;
    std::vector<int32_t> head(size_t(dims[0]) * dims[1] * dims[2], -1);
    std::vector<int32_t> next;
    std::vector<Vec3> pts;
    std::vector<float> rad;
    auto cellIndex = [&](const Vec3& p, int c[3]) {
        for (int a = 0; a < 3; ++a) c[a] = std::clamp(int(std::floor((p[a] - D.lo[a]) * inv)), 0, dims[a] - 1);
    };
    auto inside = [&](const Vec3& p) {
        return p.x >= D.lo.x && p.y >= D.lo.y && p.z >= D.lo.z && p.x <= D.hi.x && p.y <= D.hi.y && p.z <= D.hi.z;
    };
    auto free = [&](const Vec3& p, float rp) {
        const float R = 0.5f * (rp + rmax);
        int lo[3], hi[3];
        cellIndex(p - Vec3::splat(R), lo);
        cellIndex(p + Vec3::splat(R), hi);
        for (int k = lo[2]; k <= hi[2]; ++k)
            for (int j = lo[1]; j <= hi[1]; ++j)
                for (int i = lo[0]; i <= hi[0]; ++i)
                    for (int32_t q = head[(size_t(k) * dims[1] + j) * dims[0] + i]; q >= 0; q = next[size_t(q)]) {
                        const float m = 0.5f * (rp + rad[size_t(q)]);
                        if (length2(pts[size_t(q)] - p) < m * m) return false;
                    }
        return true;
    };
    auto add = [&](const Vec3& p, float rp) {
        int c[3];
        cellIndex(p, c);
        const size_t ci = (size_t(c[2]) * dims[1] + c[1]) * dims[0] + c[0];
        next.push_back(head[ci]);
        head[ci] = int32_t(pts.size());
        pts.push_back(p);
        rad.push_back(rp);
    };

    std::mt19937 rng(sp.randomSeed);
    std::uniform_real_distribution<float> uni(0.0f, 1.0f);
    std::normal_distribution<float> gauss(0.0f, 1.0f);
    std::vector<uint32_t> active;
    const int kTries = 24;
    auto grow = [&]() {
        while (!active.empty() && pts.size() < sp.maxSeeds) {
            const size_t ai = size_t(uni(rng) * float(active.size())) % active.size();
            const Vec3 p = pts[active[ai]];
            const float rp = rad[active[ai]];
            bool placed = false;
            // kTries candidates that land in the region; ones that fall outside it (most of
            // them, in a wall thinner than a cell) do not count, up to a cap.
            for (int t = 0, valid = 0; valid < kTries && t < 8 * kTries && !placed; ++t) {
                Vec3 dir{gauss(rng), gauss(rng), gauss(rng)};
                const float l = length(dir);
                if (l < 1e-6f) continue;
                // Uniform in volume over the shell [rp, 2 rp].
                const float u = uni(rng);
                const float rr = rp * std::cbrt(1.0f + 7.0f * u);
                const Vec3 c = p + dir * (rr / l);
                if (!inside(c) || (sp.keep && !sp.keep(c))) continue;
                ++valid;
                const float rc = radius(c);
                if (!free(c, rc)) continue;
                add(c, rc);
                active.push_back(uint32_t(pts.size() - 1));
                placed = true;
            }
            if (!placed) {
                active[ai] = active.back();
                active.pop_back();
            }
        }
    };
    // Start points on a coarse jittered grid, so disconnected regions are all covered; each
    // grid cell gets several tries, so thin walls and small parts are found too.
    const float step = std::max(rmin * 2.0f, sp.maxSpacing);
    int cd[3];
    for (int a = 0; a < 3; ++a) cd[a] = std::max(1, int(std::ceil(size[a] / step)));
    for (int k = 0; k < cd[2]; ++k)
        for (int j = 0; j < cd[1]; ++j)
            for (int i = 0; i < cd[0]; ++i)
                for (int t = 0; t < 32 && pts.size() < sp.maxSeeds; ++t) {
                    const Vec3 p = D.lo + Vec3{(i + uni(rng)) * step, (j + uni(rng)) * step, (k + uni(rng)) * step};
                    if (!inside(p) || (sp.keep && !sp.keep(p))) continue;
                    const float rp = radius(p);
                    if (free(p, rp)) {
                        add(p, rp);
                        active.push_back(uint32_t(pts.size() - 1));
                        grow();
                    }
                    break;
                }
    // Coverage: growth stalls in features thinner than a cell (a stiletto, a rib: few
    // candidates land inside), leaving a stretch that one far-away cell covers, so no beam
    // crosses it and the lattice falls apart there. Probe a fine jittered grid and start a
    // seed wherever there is still room.
    const float pstep = std::max(0.5f * rmin, float(std::cbrt(double(size.x) * size.y * size.z / 2e7)));
    for (int a = 0; a < 3; ++a) cd[a] = std::max(1, int(std::ceil(size[a] / pstep)));
    for (int k = 0; k < cd[2]; ++k)
        for (int j = 0; j < cd[1]; ++j)
            for (int i = 0; i < cd[0] && pts.size() < sp.maxSeeds; ++i) {
                const Vec3 p = D.lo + Vec3{(i + uni(rng)) * pstep, (j + uni(rng)) * pstep, (k + uni(rng)) * pstep};
                if (!inside(p) || (sp.keep && !sp.keep(p))) continue;
                const float rp = radius(p);
                if (!free(p, rp)) continue;
                add(p, rp);
                active.push_back(uint32_t(pts.size() - 1));
                grow();
            }
    return pts;
}

// ---- Voronoi -----------------------------------------------------------------------------

VoronoiDiagram computeVoronoi(const std::vector<Vec3>& seeds, const Box3& domain, int threads,
                              const MirrorInfo* mirror) {
    VoronoiDiagram out;
    const size_t n = seeds.size();
    out.cellVolume.assign(n, 0.0);
    if (n == 0) return out;
    const Vec3 size = domain.size();
    const float mean = float(std::cbrt(double(size.x) * size.y * size.z / double(n)));
    PointGrid grid;
    grid.build(seeds, domain, mean);
    if (threads <= 0) threads = defaultThreadCount();
    std::vector<std::vector<VoronoiEdge>> edges(static_cast<size_t>(threads));
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> pairs(static_cast<size_t>(threads));
    std::vector<std::vector<SurfaceEdge>> surface(static_cast<size_t>(threads));
    std::vector<size_t> degenerate(static_cast<size_t>(threads), 0);
    const float diag = domain.diagonal();
    const size_t interior = mirror ? mirror->interior : n;
    // Interior seed a cell stands for (a mirror stands for its owner).
    auto family = [&](int64_t i) -> int64_t { return mirror ? mirror->family(i) : i; };
    // Is j one of seed i's mirrors?
    auto mirrorOf = [&](int64_t j, int64_t i) { return j >= int64_t(interior) && family(j) == i; };
    // A seed, its mirror, a neighbour and the neighbour's mirror always lie on one circle, so
    // every surface vertex would be exactly degenerate. Each mirror is pushed out from its owner
    // by its own tiny amount ((1 .. 5) x 1e-5 of the mean spacing, under a micron for any real
    // cell size); edges shorter than 1e-3 of the spacing (the slivers this leaves) are dropped.
    std::vector<Vec3d> pos(n);
    for (size_t i = 0; i < n; ++i) {
        pos[i] = Vec3d(seeds[i]);
        const int64_t o = family(int64_t(i));
        if (o == int64_t(i) || o < 0) continue;
        const Vec3d os(seeds[size_t(o)]);
        const Vec3d d = pos[i] - os;
        const double len = std::sqrt(dot(d, d));
        if (len <= 0) continue;
        const uint32_t h = uint32_t(i) * 2654435761u;
        const double push = 1e-5 * mean * (1.0 + 4.0 * double(h >> 22) / 1024.0);
        pos[i] = pos[i] + d * (push / len);
    }
    const double minEdge2 = (1e-3 * mean) * (1e-3 * mean);

    parallelFor(interior, threads, [&](size_t si, int tid) {
        const Vec3d s = pos[si];
        Cell cell;
        cell.initBox(domain);
        float R = 1.6f * mean, usedR = 0;
        std::vector<std::pair<float, uint32_t>> cand;
        for (;;) {
            cand.clear();
            grid.forEachNear(seeds[si], R, [&](uint32_t j, float d2) {
                if (j == si) return;
                const float d = std::sqrt(d2);
                if (d > usedR && d > 1e-9f) cand.push_back({d, j});
            });
            std::sort(cand.begin(), cand.end());
            bool done = false;
            for (const auto& [d, j] : cand) {
                if (double(d) * d > 4.0 * cell.maxDist2(s)) {
                    done = true;
                    break;
                }
                const Vec3d q = pos[j];
                const Vec3d nrm = q - s;
                const double c = dot(nrm, (s + q) * 0.5);
                bool ok = true;
                cell.clip(nrm, c, int(j), ok);
                // A plane through an existing vertex (several seeds equidistant, which mirrored
                // seeds produce on purpose) can be classified differently by the faces sharing
                // it; nudge the plane off the vertex rather than skip the cut.
                for (double nudge : {1e-7, -1e-7, 1e-6, -1e-6}) {
                    if (ok) break;
                    cell.clip(nrm, c + nudge * mean * double(d), int(j), ok);
                }
                if (!ok) ++degenerate[size_t(tid)];
            }
            const float maxV = float(std::sqrt(cell.maxDist2(s)));
            if (done || 2 * maxV <= R || R > 2 * diag) break;
            usedR = R;
            R = std::max(2 * maxV, 1.5f * R);
        }
        out.cellVolume[si] = cell.volume(s);
        auto inwardOf = [&](uint32_t m) {  // unit normal of the mirror plane, into the part
            const Vec3d d = s - pos[m];
            const double len = std::sqrt(dot(d, d));
            return len > 0 ? d * (1.0 / len) : Vec3d(0, 0, 0);
        };
        for (const auto& f : cell.faces) {
            if (f.id < 0) continue;
            const uint32_t fi = uint32_t(f.id);
            const bool onSurface = mirrorOf(fi, int64_t(si));
            if (si < fi && (fi < interior || onSurface)) pairs[size_t(tid)].push_back({uint32_t(si), fi});
            if (onSurface) {
                // This face is the surface: its edges trace the Voronoi pattern on it. An edge
                // is shared with one other interior cell (emitted from the smaller one) or, along
                // a sharp edge of the part, with another of this cell's mirror faces.
                const Vec3d nin = inwardOf(fi);
                if (dot(nin, nin) == 0) continue;
                for (size_t i = 0; i < f.v.size(); ++i) {
                    const int64_t nb = f.nb[i];
                    Vec3d inward = nin, n2 = nin;
                    if (mirrorOf(nb, int64_t(si))) {
                        if (uint64_t(nb) <= fi) continue;
                        // Offset along the bisector, the same depth below both faces.
                        n2 = inwardOf(uint32_t(nb));
                        inward = (nin + n2) * (1.0 / std::max(0.2, 1.0 + dot(nin, n2)));
                    } else {
                        const int64_t other = family(nb);
                        if (other < 0 || uint64_t(other) <= si) continue;
                    }
                    const Vec3d& a = f.v[i];
                    const Vec3d& b = f.v[(i + 1) % f.v.size()];
                    const Vec3d d = b - a;
                    if (dot(d, d) < minEdge2) continue;
                    surface[size_t(tid)].push_back({a.toFloat(), b.toFloat(), inward.toFloat(), nin.toFloat(), n2.toFloat()});
                }
                continue;
            }
            if (fi < si) continue;
            for (size_t i = 0; i < f.v.size(); ++i) {
                const int g = f.nb[i];
                if (g < 0 || uint32_t(g) < fi) continue;  // emit once: from face min(f, g)
                // Edges on a mirror plane lie on the surface (see surfaceEdges).
                if (mirrorOf(g, int64_t(si)) || mirrorOf(g, int64_t(fi)) || mirrorOf(int64_t(fi), g)) continue;
                const Vec3d& a = f.v[i];
                const Vec3d& b = f.v[(i + 1) % f.v.size()];
                const Vec3d d = b - a;
                if (dot(d, d) < minEdge2) continue;
                VoronoiEdge e{a.toFloat(), b.toFloat(), {uint32_t(si), fi, uint32_t(g)}};
                edges[size_t(tid)].push_back(e);
            }
        }
    });
    for (auto& e : edges) out.edges.insert(out.edges.end(), e.begin(), e.end());
    for (auto& p : pairs) out.pairs.insert(out.pairs.end(), p.begin(), p.end());
    for (auto& e : surface) out.surfaceEdges.insert(out.surfaceEdges.end(), e.begin(), e.end());
    for (size_t d : degenerate) out.degenerateCuts += d;
    return out;
}

// ---- wall distance field -------------------------------------------------------------------

ConeGauge::Pieces ConeGauge::eval(const Vec3& v, const PlateAxis* plate) const {
    const float h = dot(v, up);
    float rho;
    Vec3 grho{0, 0, 0};
    if (plate) {
        // Across the wall only; through it, only beyond its half width.
        const float a = dot(v, plate->across), b = dot(v, plate->through);
        const float q = std::max(0.0f, std::fabs(b) - plate->halfWidth);
        rho = std::sqrt(a * a + q * q);
        if (rho > 1e-12f) grho = (plate->across * a + plate->through * (b < 0 ? -q : q)) * (1.0f / rho);
    } else {
        const Vec3 across = v - up * h;
        rho = length(across);
        if (rho > 1e-12f) grho = across * (1.0f / rho);
    }
    const float kk = k();
    return {{h + kk * rho, h - kk * rho, -h + eps * rho, -h - eps * rho},
            {up + grho * kk, up - grho * kk, grho * eps - up, grho * -eps - up}};
}

float ConeGauge::t(const Vec3& v, const PlateAxis* plate) const {
    const float h = dot(v, up);
    float rho;
    if (plate) {
        const float a = dot(v, plate->across), q = std::max(0.0f, std::fabs(dot(v, plate->through)) - plate->halfWidth);
        rho = std::sqrt(a * a + q * q);
    } else {
        rho = length(v - up * h);
    }
    return std::max(h + k() * rho, -h + eps * rho);
}

float ConeGauge::lipschitz(float throughScale) const {
    const float kk = k();
    // grad rho is horizontal with unit length, or (wall seeds) up to |through| long.
    return throughScale > 1 ? 1 + kk * throughScale : std::sqrt(1 + kk * kk);
}

float ConeGauge::minRatio() const {
    // Smallest t / sqrt(h^2 + rho^2): where the two branches meet (h = -roofSlope rho), or
    // straight up / down.
    const float a = roofSlope;
    return std::min(1.0f, (a + eps) / std::sqrt(1 + a * a));
}

void SeedSet::build(std::vector<Vec3> seeds, const Box3& domain, float cutoff, int threads, const ConeGauge& gauge,
                    std::vector<PlateAxis> plates) {
    seeds_ = std::move(seeds);
    gauge_ = gauge;
    plates_.clear();
    if (gauge_.on()) {
        gauge_.up = normalize(gauge_.up);
        if (plates.size() == seeds_.size()) plates_ = std::move(plates);
    }
    cutoff_ = cutoff;
    start_.clear();
    index_.clear();
    if (seeds_.empty()) return;
    const Vec3 size = domain.size();
    const float mean = float(std::cbrt(double(size.x) * size.y * size.z / double(seeds_.size())));
    PointGrid grid;
    grid.build(seeds_, domain, mean);
    // The cone gauge is strongly anisotropic (its candidate bound is loose), so it gets a finer
    // grid: shorter candidate lists for a little more memory.
    cell_ = std::max(mean * (gauge_.on() ? 0.3f : 0.5f), cutoff * 0.5f);
    for (;;) {
        for (int a = 0; a < 3; ++a) dims_[a] = std::max(1, int(std::ceil(size[a] / cell_)));
        if (double(dims_[0]) * dims_[1] * dims_[2] <= 16e6) break;
        cell_ *= 1.25f;
    }
    origin_ = domain.lo;
    invCell_ = 1.0f / cell_;
    const size_t ncell = size_t(dims_[0]) * dims_[1] * dims_[2];
    const float hd = cell_ * 0.8660254f;
    auto centre = [&](size_t c) {
        const int i = int(c % size_t(dims_[0])), j = int((c / size_t(dims_[0])) % size_t(dims_[1])),
                  k = int(c / (size_t(dims_[0]) * dims_[1]));
        return origin_ + Vec3{(i + 0.5f) * cell_, (j + 0.5f) * cell_, (k + 0.5f) * cell_};
    };
    // Candidates of a cell: every seed that can be nearest, or have its wall within the cutoff,
    // somewhere in the cell.
    //  Euclidean: within d1 + 2 hd + 2 cutoff of the centre.
    //  Gauge (G-Lipschitz): t_j(c) <= t_1(c) + 2 G (hd + cutoff), since the wall distance is
    //  (t_j - t_1) / |grad t_j - grad t_1| and |grad t_j - grad t_1| <= 2 G. A seed with
    //  t <= B lies within B / gmin (wall seeds: (2 + c) B / gmin + half width, c = |through|
    //  vertical part) of the point.
    float throughScale = 1, slant = 0, halfWidth = 0;
    for (const auto& pa : plates_)
        if (pa.on()) {
            const float ts = length(pa.through);
            throughScale = std::max(throughScale, ts);
            slant = std::max(slant, std::sqrt(std::max(0.0f, ts * ts - 1)));
            halfWidth = std::max(halfWidth, pa.halfWidth);
        }
    const bool wallSeeds = throughScale > 1 || halfWidth > 0;
    const float G = gauge_.on() ? gauge_.lipschitz(throughScale) : 1, gmin = gauge_.on() ? gauge_.minRatio() : 1;
    prune_ = 2 * G * cutoff;
    lip_ = G;
    auto radiusOf = [&](float B) { return wallSeeds ? (2 + slant) * B / gmin + halfWidth : B / gmin; };
    std::vector<float> reach(ncell), bound(ncell);
    std::vector<uint32_t> count(ncell + 1, 0);
    auto visit = [&](size_t c, auto&& fn) {
        const Vec3 p = centre(c);
        if (!gauge_.on()) {
            grid.forEachNear(p, reach[c], [&](uint32_t j, float) { fn(j); });
            return;
        }
        grid.forEachNear(p, reach[c], [&](uint32_t j, float) {
            if (gaugeT(p, j) <= bound[c]) fn(j);
        });
    };
    parallelFor(ncell, threads, [&](size_t c, int) {
        const Vec3 p = centre(c);
        const float d1 = grid.nearest(p);
        if (gauge_.on()) {
            float t1 = std::numeric_limits<float>::max();
            grid.forEachNear(p, radiusOf(G * d1) * 1.0001f + 1e-6f,
                             [&](uint32_t j, float) { t1 = std::min(t1, gaugeT(p, j)); });
            bound[c] = t1 + 2 * G * (hd + cutoff);
            reach[c] = radiusOf(bound[c]);
        } else {
            reach[c] = d1 + 2 * hd + 2 * cutoff;
        }
        uint32_t m = 0;
        visit(c, [&](uint32_t) { ++m; });
        count[c + 1] = m;
    });
    for (size_t c = 0; c < ncell; ++c) count[c + 1] += count[c];
    start_ = std::move(count);
    index_.resize(start_[ncell]);
    parallelFor(ncell, threads, [&](size_t c, int) {
        uint32_t w = start_[c];
        visit(c, [&](uint32_t j) { index_[w++] = j; });
    });
}

float SeedSet::wallDistance(const Vec3& p) const {
    constexpr uint32_t kNoSeed = 0xffffffffu;
    if (seeds_.empty()) return cutoff_;
    const int i = int(std::floor((p.x - origin_.x) * invCell_));
    const int j = int(std::floor((p.y - origin_.y) * invCell_));
    const int k = int(std::floor((p.z - origin_.z) * invCell_));
    if (i < 0 || j < 0 || k < 0 || i >= dims_[0] || j >= dims_[1] || k >= dims_[2]) return cutoff_;
    const size_t c = (size_t(k) * dims_[1] + j) * dims_[0] + i;
    const uint32_t b = start_[c], e = start_[c + 1];
    if (e - b < 2) return cutoff_;
    float wall = cutoff_;
    if (gauge_.on()) {
        // Values first (kept for the usual short lists), then the full planes only for cells
        // close enough to matter: a wall within w needs t_q - t_1 < |grad diff| w <= 2 G w.
        constexpr uint32_t kBuf = 256;
        float tv[kBuf];
        const uint32_t cnt = e - b;
        const bool buffered = cnt <= kBuf;
        uint32_t nearest = index_[b], second = kNoSeed;
        float t1 = std::numeric_limits<float>::max(), t2 = t1;
        for (uint32_t n = 0; n < cnt; ++n) {
            const float t = gaugeT(p, index_[b + n]);
            if (buffered) tv[n] = t;
            if (t < t1) {
                t2 = t1;
                second = nearest;
                t1 = t;
                nearest = index_[b + n];
            } else if (t < t2) {
                t2 = t;
                second = index_[b + n];
            }
        }
        // Cell q is where t_q < t_1. Both are the largest of four planes (Pieces), so it is
        // the union over t_1's planes c of {all of t_q's planes below c}. First-order distance
        // to it: min over c of max over q's planes of (plane - c) / |grad plane - grad c|.
        const ConeGauge::Pieces p1 = gaugeOf(p, nearest);
        auto wallTo = [&](uint32_t q) {
            const ConeGauge::Pieces pq = gaugeOf(p, q);
            float dq = wall;
            for (int u = 0; u < 4; ++u) {
                if (t1 - p1.v[u] > prune_) continue;  // only reaches beyond the cutoff
                float m = 0;
                for (int v = 0; v < 4 && m < dq; ++v) {
                    const float diff = pq.v[v] - p1.v[u];
                    if (diff <= 0) continue;
                    const float gl = length(pq.g[v] - p1.g[u]);
                    m = std::max(m, gl > 1e-6f ? diff / gl : cutoff_);
                }
                dq = std::min(dq, m);
            }
            wall = std::min(wall, dq);
        };
        // The second nearest first: its wall is usually the nearest, which then rules out
        // most of the others by their values alone.
        const float reach = 2 * lip_;
        if (second != kNoSeed && t2 - t1 < reach * wall) wallTo(second);
        for (uint32_t n = 0; n < cnt; ++n) {
            const uint32_t q = index_[b + n];
            if (q == nearest || q == second) continue;
            const float tq = buffered ? tv[n] : gaugeT(p, q);
            if (tq - t1 < reach * wall) wallTo(q);
        }
        return wall;
    }
    uint32_t nearest = index_[b];
    float d1 = length2(seeds_[nearest] - p);
    for (uint32_t n = b + 1; n < e; ++n) {
        const float d2 = length2(seeds_[index_[n]] - p);
        if (d2 < d1) {
            d1 = d2;
            nearest = index_[n];
        }
    }
    const Vec3 s1 = seeds_[nearest];
    for (uint32_t n = b; n < e; ++n) {
        const uint32_t q = index_[n];
        if (q == nearest) continue;
        const Vec3 sq = seeds_[q];
        const float sep = length(sq - s1);
        if (sep <= 1e-9f) continue;
        // Distance from p to the bisector plane of s1 and sq.
        wall = std::min(wall, (length2(sq - p) - d1) / (2.0f * sep));
    }
    return std::min(wall, cutoff_);
}

size_t SeedSet::memoryBytes() const {
    return seeds_.size() * sizeof(Vec3) + plates_.size() * sizeof(PlateAxis) +
           (start_.size() + index_.size()) * sizeof(uint32_t);
}

// ---- Voronoi traced on a surface -----------------------------------------------------------

namespace {

constexpr uint32_t kNone = 0xffffffffu;

uint64_t edgeKey(uint32_t a, uint32_t b) {
    if (a > b) std::swap(a, b);
    return (uint64_t(a) << 32) | b;
}

// Splits every edge longer than maxEdge at its midpoint (shared by both triangles, so the
// result has no T-junctions) until none is left; winding is kept.
void refine(std::vector<Vec3>& V, std::vector<std::array<uint32_t, 3>>& T, float maxEdge) {
    const float h2 = maxEdge * maxEdge;
    for (int pass = 0; pass < 16; ++pass) {
        std::vector<uint64_t> longEdges;
        for (const auto& t : T)
            for (int k = 0; k < 3; ++k) {
                const uint32_t a = t[size_t(k)], b = t[size_t((k + 1) % 3)];
                if (length2(V[a] - V[b]) > h2) longEdges.push_back(edgeKey(a, b));
            }
        if (longEdges.empty()) return;
        std::sort(longEdges.begin(), longEdges.end());
        longEdges.erase(std::unique(longEdges.begin(), longEdges.end()), longEdges.end());
        std::unordered_map<uint64_t, uint32_t> mid;
        mid.reserve(longEdges.size() * 2);
        for (uint64_t k : longEdges) {
            const uint32_t a = uint32_t(k >> 32), b = uint32_t(k & 0xffffffffu);
            mid.emplace(k, uint32_t(V.size()));
            V.push_back((V[a] + V[b]) * 0.5f);
        }
        std::vector<std::array<uint32_t, 3>> out;
        out.reserve(T.size() * 2);
        for (const auto& t : T) {
            uint32_t m[3];
            int ns = 0;
            for (int k = 0; k < 3; ++k) {
                const auto it = mid.find(edgeKey(t[size_t(k)], t[size_t((k + 1) % 3)]));
                m[k] = it == mid.end() ? kNone : it->second;
                ns += m[k] != kNone;
            }
            if (ns == 0) {
                out.push_back(t);
            } else if (ns == 3) {
                out.push_back({t[0], m[0], m[2]});
                out.push_back({m[0], t[1], m[1]});
                out.push_back({m[2], m[1], t[2]});
                out.push_back({m[0], m[1], m[2]});
            } else if (ns == 1) {
                int k = 0;
                while (m[k] == kNone) ++k;
                const uint32_t a = t[size_t(k)], b = t[size_t((k + 1) % 3)], c = t[size_t((k + 2) % 3)];
                out.push_back({a, m[k], c});
                out.push_back({m[k], b, c});
            } else {
                int k = 0;  // the edge that is not split: (a, b)
                while (m[k] != kNone) ++k;
                const uint32_t a = t[size_t(k)], b = t[size_t((k + 1) % 3)], c = t[size_t((k + 2) % 3)];
                const uint32_t mbc = m[(k + 1) % 3], mca = m[(k + 2) % 3];
                out.push_back({a, b, mbc});
                out.push_back({a, mbc, mca});
                out.push_back({mca, mbc, c});
            }
        }
        T.swap(out);
    }
}

// Douglas-Peucker: indices of the points kept (endpoints always).
void simplifyRange(const std::vector<Vec3>& p, size_t i, size_t j, float tol2, std::vector<uint8_t>& keep) {
    if (j <= i + 1) return;
    const Vec3 a = p[i], d = p[j] - p[i];
    const float l2 = length2(d);
    float worst = -1;
    size_t at = i;
    for (size_t k = i + 1; k < j; ++k) {
        const Vec3 v = p[k] - a;
        const float t = l2 > 0 ? clampf(dot(v, d) / l2, 0, 1) : 0;
        const float e = length2(v - d * t);
        if (e > worst) worst = e, at = k;
    }
    if (worst <= tol2) return;
    keep[at] = 1;
    simplifyRange(p, i, at, tol2, keep);
    simplifyRange(p, at, j, tol2, keep);
}

}  // namespace

SurfaceTrace traceVoronoiOnSurface(const TriMesh& mesh, const std::vector<Vec3>& seeds,
                                   const SurfaceTraceParams& tp, int threads) {
    SurfaceTrace out;
    if (seeds.size() < 2 || mesh.tris.empty()) return out;
    std::vector<Vec3> V = mesh.verts;
    std::vector<std::array<uint32_t, 3>> T = mesh.tris;
    refine(V, T, std::max(1e-3f, tp.maxEdge));
    out.refinedTriangles = T.size();
    const size_t nv = V.size();

    // Outward vertex normals (area weighted) and positions in the metric space.
    std::vector<Vec3> N(nv, Vec3{0, 0, 0});
    for (const auto& t : T) {
        const Vec3 an = cross(V[t[1]] - V[t[0]], V[t[2]] - V[t[0]]);
        for (uint32_t v : t) N[v] += an;
    }
    std::vector<Vec3> Q(nv);
    parallelFor(nv, threads, [&](size_t i, int) {
        N[i] = normalize(N[i]);
        Q[i] = tp.metric ? tp.metric(V[i]) : V[i];
    });

    // Nearest seed of every vertex.
    Box3 b(Q[0], Q[0]);
    for (const auto& q : Q) b.expand(q);
    for (const auto& s : seeds) b.expand(s);
    const Vec3 sz = b.size();
    const float cell = std::max(1e-3f, float(std::cbrt(std::max(1e-9, double(sz.x) * sz.y * sz.z / double(seeds.size())))));
    PointGrid grid;
    grid.build(seeds, b, cell);
    std::vector<uint32_t> label(nv);
    parallelFor(nv, threads, [&](size_t i, int) {
        float d2;
        label[i] = uint32_t(grid.nearestIndex(Q[i], d2));
    });

    // Trace points: one per mesh edge whose ends belong to different seeds (where the two
    // seeds are equally near), one per triangle with three different seeds (the junction).
    std::vector<Vec3> P, PN;
    std::unordered_map<uint64_t, uint32_t> edgePoint;
    auto pointOnEdge = [&](uint32_t u, uint32_t v) {
        const uint64_t key = edgeKey(u, v);
        const auto it = edgePoint.find(key);
        if (it != edgePoint.end()) return it->second;
        if (u > v) std::swap(u, v);  // the same point from both triangles
        const Vec3 sa = seeds[label[u]], sb = seeds[label[v]];
        const float f0 = length2(Q[u] - sa) - length2(Q[u] - sb);
        const float f1 = length2(Q[v] - sa) - length2(Q[v] - sb);
        const float t = f0 == f1 ? 0.5f : clampf(f0 / (f0 - f1), 0, 1);
        const uint32_t id = uint32_t(P.size());
        P.push_back(V[u] + (V[v] - V[u]) * t);
        PN.push_back(normalize(N[u] * (1 - t) + N[v] * t));
        edgePoint.emplace(key, id);
        return id;
    };
    std::vector<std::array<uint32_t, 2>> seg;
    for (const auto& t : T) {
        const uint32_t l0 = label[t[0]], l1 = label[t[1]], l2 = label[t[2]];
        if (l0 == l1 && l1 == l2) continue;
        if (l0 != l1 && l1 != l2 && l0 != l2) {
            // Junction: the point of the triangle's plane equally near all three seeds.
            const Vec3 q0 = Q[t[0]], e1 = Q[t[1]] - q0, e2 = Q[t[2]] - q0;
            const Vec3 sa = seeds[l0], sb = seeds[l1], sc = seeds[l2];
            const Vec3 A1 = (sb - sa) * 2.0f, A2 = (sc - sa) * 2.0f;
            const float c1 = length2(sb) - length2(sa) - dot(A1, q0), c2 = length2(sc) - length2(sa) - dot(A2, q0);
            const float m00 = dot(A1, e1), m01 = dot(A1, e2), m10 = dot(A2, e1), m11 = dot(A2, e2);
            const float det = m00 * m11 - m01 * m10;
            float al = 1.0f / 3, be = 1.0f / 3;
            if (std::fabs(det) > 1e-12f * (std::fabs(m00 * m11) + std::fabs(m01 * m10) + 1e-30f)) {
                al = (c1 * m11 - m01 * c2) / det;
                be = (m00 * c2 - m10 * c1) / det;
                al = std::max(0.0f, al);
                be = std::max(0.0f, be);
                if (al + be > 1) {
                    const float s = 1 / (al + be);
                    al *= s, be *= s;
                }
            }
            const uint32_t j = uint32_t(P.size());
            const Vec3 v0 = V[t[0]];
            P.push_back(v0 + (V[t[1]] - v0) * al + (V[t[2]] - v0) * be);
            PN.push_back(normalize(N[t[0]] * (1 - al - be) + N[t[1]] * al + N[t[2]] * be));
            ++out.junctions;
            for (int k = 0; k < 3; ++k) seg.push_back({j, pointOnEdge(t[size_t(k)], t[size_t((k + 1) % 3)])});
        } else {
            uint32_t e[2];
            int ne = 0;
            for (int k = 0; k < 3; ++k) {
                const uint32_t u = t[size_t(k)], v = t[size_t((k + 1) % 3)];
                if (label[u] != label[v]) e[ne++] = pointOnEdge(u, v);
            }
            if (ne == 2) seg.push_back({e[0], e[1]});
        }
    }

    // Chain segments into curves between junctions (or closed loops), then simplify.
    auto chain = [&](const std::vector<Vec3>& P, const std::vector<Vec3>& PN,
                     const std::vector<std::array<uint32_t, 2>>& seg, float minLength, float tol,
                     std::vector<TraceCurve>& curves) {
        const float tol2 = tol * tol;
        const size_t np = P.size();
        std::vector<uint32_t> start(np + 1, 0), adj(2 * seg.size());
        for (const auto& s : seg) ++start[s[0] + 1], ++start[s[1] + 1];
        for (size_t i = 0; i < np; ++i) start[i + 1] += start[i];
        {
            std::vector<uint32_t> fill(start.begin(), start.end() - 1);
            for (uint32_t s = 0; s < seg.size(); ++s) adj[fill[seg[s][0]]++] = s, adj[fill[seg[s][1]]++] = s;
        }
        auto degree = [&](uint32_t p) { return start[p + 1] - start[p]; };
        std::vector<uint8_t> used(seg.size(), 0);
        auto emit = [&](std::vector<uint32_t>& ids, bool closed) {
            if (ids.size() < 2) return;
            std::vector<Vec3> pts(ids.size());
            float len = 0;
            for (size_t i = 0; i < ids.size(); ++i) {
                pts[i] = P[ids[i]];
                if (i > 0) len += length(pts[i] - pts[i - 1]);
            }
            if (len < minLength) return;
            std::vector<uint8_t> keep(ids.size(), 0);
            keep.front() = keep.back() = 1;
            if (closed && ids.size() > 3) {
                // Split the loop at its farthest point from the start, so both halves simplify.
                size_t far = 0;
                for (size_t i = 1; i < pts.size(); ++i)
                    if (length2(pts[i] - pts[0]) > length2(pts[far] - pts[0])) far = i;
                keep[far] = 1;
                simplifyRange(pts, 0, far, tol2, keep);
                simplifyRange(pts, far, pts.size() - 1, tol2, keep);
            } else {
                simplifyRange(pts, 0, pts.size() - 1, tol2, keep);
            }
            TraceCurve c;
            c.closed = closed;
            for (size_t i = 0; i < ids.size(); ++i)
                if (keep[i] && !(closed && i + 1 == ids.size())) {
                    c.points.push_back(P[ids[i]]);
                    c.normals.push_back(PN[ids[i]]);
                }
            if (c.points.size() >= 2) curves.push_back(std::move(c));
        };
        auto walk = [&](uint32_t from, uint32_t s0, std::vector<uint32_t>& ids) {
            ids.assign(1, from);
            uint32_t p = from, s = s0;
            for (;;) {
                used[s] = 1;
                const uint32_t q = seg[s][0] == p ? seg[s][1] : seg[s][0];
                ids.push_back(q);
                if (degree(q) != 2 || q == from) return;
                const uint32_t s1 = adj[start[q]] == s ? adj[start[q] + 1] : adj[start[q]];
                if (used[s1]) return;
                p = q, s = s1;
            }
        };
        std::vector<uint32_t> ids;
        for (uint32_t p = 0; p < np; ++p) {
            if (degree(p) == 2) continue;
            for (uint32_t k = start[p]; k < start[p + 1]; ++k)
                if (!used[adj[k]]) {
                    walk(p, adj[k], ids);
                    emit(ids, false);
                }
        }
        for (uint32_t s = 0; s < seg.size(); ++s)
            if (!used[s]) {
                walk(seg[s][0], s, ids);
                const bool closed = ids.size() > 2 && ids.back() == ids.front();
                emit(ids, closed);
            }
    };
    chain(P, PN, seg, 0.0f, tp.simplify, out.curves);

    // Sharp edges: mesh edges whose two faces meet at more than creaseDeg.
    if (tp.creaseDeg > 0) {
        const float cosMax = std::cos(tp.creaseDeg * kPi / 180.0f);
        std::unordered_map<uint64_t, uint32_t> firstFace;
        firstFace.reserve(T.size() * 2);
        std::vector<std::array<uint32_t, 2>> cseg;
        auto faceNormal = [&](uint32_t f) {
            const auto& t = T[f];
            return normalize(cross(V[t[1]] - V[t[0]], V[t[2]] - V[t[0]]));
        };
        for (uint32_t f = 0; f < T.size(); ++f)
            for (int k = 0; k < 3; ++k) {
                const uint32_t u = T[f][size_t(k)], v = T[f][size_t((k + 1) % 3)];
                const auto [it, fresh] = firstFace.emplace(edgeKey(u, v), f);
                if (!fresh && dot(faceNormal(it->second), faceNormal(f)) < cosMax) cseg.push_back({u, v});
            }
        // Keep whole connected crease lines that are long enough (a rounded or faceted rim
        // zig-zags and branches, so its pieces between branch points are short).
        std::vector<uint32_t> parent(nv);
        for (uint32_t i = 0; i < nv; ++i) parent[i] = i;
        auto find = [&](uint32_t a) {
            while (parent[a] != a) a = parent[a] = parent[parent[a]];
            return a;
        };
        for (const auto& e : cseg) parent[find(e[0])] = find(e[1]);
        std::unordered_map<uint32_t, float> compLength;
        for (const auto& e : cseg) compLength[find(e[0])] += length(V[e[0]] - V[e[1]]);
        std::vector<std::array<uint32_t, 2>> kept;
        for (const auto& e : cseg)
            if (compLength[find(e[0])] >= tp.creaseMinLength) kept.push_back(e);
        chain(V, N, kept, 0.0f, tp.creaseSimplify > 0 ? tp.creaseSimplify : tp.simplify, out.creases);
    }
    return out;
}

}  // namespace lat
