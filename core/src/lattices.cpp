#include "latticer/lattices.hpp"

#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

namespace lat {

const std::vector<LatticeInfo>& latticeCatalogue() {
    static const std::vector<LatticeInfo> cat = {
        {LatticeType::Gyroid, "gyroid", "Gyroid", LatticeFamily::Tpms, TpmsType::Gyroid,
         "smooth wavy channels, the all-rounder"},
        {LatticeType::Diamond, "diamond", "Schwarz Diamond", LatticeFamily::Tpms, TpmsType::Diamond,
         "stiff, dense interlocking channels"},
        {LatticeType::SchwarzP, "schwarzp", "Schwarz Primitive", LatticeFamily::Tpms, TpmsType::SchwarzP,
         "round pores in a cubic grid"},
        {LatticeType::Neovius, "neovius", "Neovius", LatticeFamily::Tpms, TpmsType::Neovius,
         "busy cubic pattern, high surface area"},
        {LatticeType::Cubic, "cubic", "Cubic", LatticeFamily::Strut, TpmsType::Gyroid,
         "simple grid of beams"},
        {LatticeType::Bcc, "bcc", "BCC", LatticeFamily::Strut, TpmsType::Gyroid,
         "body-centred diagonals, X pattern from every side"},
        {LatticeType::Bccz, "bccz", "BCC-Z", LatticeFamily::Strut, TpmsType::Gyroid,
         "BCC plus vertical pillars, stiffer upright"},
        {LatticeType::Fcc, "fcc", "FCC", LatticeFamily::Strut, TpmsType::Gyroid,
         "X on every cell face"},
        {LatticeType::Fccz, "fccz", "FCC-Z", LatticeFamily::Strut, TpmsType::Gyroid,
         "FCC plus vertical pillars"},
        {LatticeType::Octet, "octet", "Octet truss", LatticeFamily::Strut, TpmsType::Gyroid,
         "very stiff triangulated truss"},
        {LatticeType::DiamondStrut, "diamond-strut", "Diamond (strut)", LatticeFamily::Strut,
         TpmsType::Gyroid, "tetrahedral 4-way nodes, light and open"},
        {LatticeType::Kelvin, "kelvin", "Kelvin foam", LatticeFamily::Strut, TpmsType::Gyroid,
         "edges of truncated octahedra, foam-like"},
        {LatticeType::RhombicDodeca, "rhombic", "Rhombic dodecahedron", LatticeFamily::Strut,
         TpmsType::Gyroid, "diamond-shaped windows, organic"},
        {LatticeType::Octahedron, "octahedron", "Octahedron", LatticeFamily::Strut, TpmsType::Gyroid,
         "octahedra joined at their tips"},
        {LatticeType::Voronoi, "voronoi", "Voronoi foam", LatticeFamily::Stochastic, TpmsType::Gyroid,
         "random open-cell foam, bone-like; cell size can be toned"},
        {LatticeType::Delaunay, "delaunay", "Random struts (Delaunay)", LatticeFamily::Stochastic,
         TpmsType::Gyroid, "random triangulated struts, stiff; support-free capable"},
        {LatticeType::VoronoiCells, "voronoi-cells", "Voronoi cell walls", LatticeFamily::Stochastic,
         TpmsType::Gyroid, "closed cells; in thin plates a perforated Voronoi pattern"},
    };
    return cat;
}

const LatticeInfo& latticeInfo(LatticeType t) {
    for (const auto& i : latticeCatalogue())
        if (i.type == t) return i;
    throw std::invalid_argument("unknown lattice type");
}

bool parseLatticeType(const std::string& s, LatticeType& out) {
    for (const auto& i : latticeCatalogue())
        if (s == i.id) { out = i.type; return true; }
    TpmsType t;
    if (parseTpmsType(s, t)) {
        for (const auto& i : latticeCatalogue())
            if (i.family == LatticeFamily::Tpms && i.tpms == t) { out = i.type; return true; }
    }
    return false;
}

// ---------------------------------------------------------------------------------------------
// Unit cells

namespace {

struct Key {
    int v[6];
    bool operator<(const Key& o) const { return std::lexicographical_compare(v, v + 6, o.v, o.v + 6); }
};

int q(float x) { return int(std::lround(x * 10000.0f)); }

bool lexLess(const Vec3& a, const Vec3& b) {
    if (q(a.x) != q(b.x)) return q(a.x) < q(b.x);
    if (q(a.y) != q(b.y)) return q(a.y) < q(b.y);
    return q(a.z) < q(b.z);
}

Vec3 floorV(const Vec3& v) {
    return {std::floor(v.x + 1e-5f), std::floor(v.y + 1e-5f), std::floor(v.z + 1e-5f)};
}

// Canonical representative of a beam modulo lattice translation: endpoints ordered, first
// endpoint translated into [0,1)^3.
Segment canonical(Segment s) {
    if (lexLess(s.b, s.a)) std::swap(s.a, s.b);
    Vec3 t = floorV(s.a);
    return {s.a - t, s.b - t};
}

std::vector<Segment> dedupe(const std::vector<Segment>& in) {
    std::set<Key> seen;
    std::vector<Segment> out;
    for (const auto& s0 : in) {
        if (length2(s0.b - s0.a) < 1e-10f) continue;
        Segment s = canonical(s0);
        Key k{{q(s.a.x), q(s.a.y), q(s.a.z), q(s.b.x), q(s.b.y), q(s.b.z)}};
        if (seen.insert(k).second) out.push_back(s);
    }
    return out;
}

// Edges between all vertex pairs at a given distance.
void edgesAtDistance(const std::vector<Vec3>& v, float dist, std::vector<Segment>& out) {
    for (size_t i = 0; i < v.size(); ++i)
        for (size_t j = i + 1; j < v.size(); ++j)
            if (std::fabs(length(v[i] - v[j]) - dist) < 1e-4f) out.push_back({v[i], v[j]});
}

const Vec3 kFccNodes[4] = {{0, 0, 0}, {0.5f, 0.5f, 0}, {0.5f, 0, 0.5f}, {0, 0.5f, 0.5f}};

}  // namespace

std::vector<Segment> strutCell(LatticeType t) {
    std::vector<Segment> s;
    const Vec3 c{0.5f, 0.5f, 0.5f};
    switch (t) {
        case LatticeType::Cubic:
            s = {{{0, 0, 0}, {1, 0, 0}}, {{0, 0, 0}, {0, 1, 0}}, {{0, 0, 0}, {0, 0, 1}}};
            break;
        case LatticeType::Bccz:
            s.push_back({{0, 0, 0}, {0, 0, 1}});
            [[fallthrough]];
        case LatticeType::Bcc:
            for (int k = 0; k < 8; ++k)
                s.push_back({c, {float(k & 1), float((k >> 1) & 1), float((k >> 2) & 1)}});
            break;
        case LatticeType::Fccz:
            s.push_back({{0, 0, 0}, {0, 0, 1}});
            [[fallthrough]];
        case LatticeType::Fcc:
            s.push_back({{0, 0, 0}, {1, 1, 0}}); s.push_back({{1, 0, 0}, {0, 1, 0}});
            s.push_back({{0, 0, 0}, {1, 0, 1}}); s.push_back({{1, 0, 0}, {0, 0, 1}});
            s.push_back({{0, 0, 0}, {0, 1, 1}}); s.push_back({{0, 1, 0}, {0, 0, 1}});
            break;
        case LatticeType::Octet:
            for (const Vec3& n : kFccNodes)
                for (int a = 0; a < 3; ++a)
                    for (int sa : {-1, 1})
                        for (int sb : {-1, 1}) {
                            Vec3 d;
                            d[a] = 0.5f * sa;
                            d[(a + 1) % 3] = 0.5f * sb;
                            s.push_back({n, n + d});
                        }
            break;
        case LatticeType::DiamondStrut: {
            const Vec3 offs[4] = {{-0.25f, -0.25f, -0.25f}, {0.25f, 0.25f, -0.25f},
                                  {0.25f, -0.25f, 0.25f}, {-0.25f, 0.25f, 0.25f}};
            for (const Vec3& n : kFccNodes) {
                const Vec3 m = n + Vec3{0.25f, 0.25f, 0.25f};
                for (const Vec3& d : offs) s.push_back({m, m + d});
            }
            break;
        }
        case LatticeType::Kelvin: {
            // Truncated octahedra (Voronoi cells of BCC) centred at the corner and the centre.
            for (const Vec3& cen : {Vec3{0, 0, 0}, c}) {
                std::vector<Vec3> v;
                const float vals[2] = {0.25f, 0.5f};
                for (int zero = 0; zero < 3; ++zero)
                    for (int swap = 0; swap < 2; ++swap)
                        for (int sa : {-1, 1})
                            for (int sb : {-1, 1}) {
                                Vec3 p;
                                p[(zero + 1) % 3] = sa * vals[swap];
                                p[(zero + 2) % 3] = sb * vals[1 - swap];
                                v.push_back(cen + p);
                            }
                edgesAtDistance(v, std::sqrt(2.0f) / 4.0f, s);
            }
            break;
        }
        case LatticeType::RhombicDodeca: {
            // Rhombic dodecahedra (Voronoi cells of FCC).
            for (const Vec3& cen : kFccNodes) {
                std::vector<Vec3> v;
                for (int k = 0; k < 8; ++k)
                    v.push_back(cen + Vec3{(k & 1) ? 0.25f : -0.25f, (k & 2) ? 0.25f : -0.25f,
                                           (k & 4) ? 0.25f : -0.25f});
                for (int a = 0; a < 3; ++a)
                    for (int sg : {-1, 1}) {
                        Vec3 p;
                        p[a] = 0.5f * sg;
                        v.push_back(cen + p);
                    }
                edgesAtDistance(v, std::sqrt(3.0f) / 4.0f, s);
            }
            break;
        }
        case LatticeType::Octahedron: {
            std::vector<Vec3> v = {{0.5f, 0.5f, 0}, {0.5f, 0.5f, 1}, {0.5f, 0, 0.5f},
                                   {0.5f, 1, 0.5f}, {0, 0.5f, 0.5f}, {1, 0.5f, 0.5f}};
            edgesAtDistance(v, std::sqrt(0.5f), s);
            break;
        }
        default:
            throw std::invalid_argument("not a strut lattice");
    }
    return dedupe(s);
}

float minStrutAngleDeg(const std::vector<Segment>& segs, float zStretch) {
    float best = 90;
    for (const auto& s : segs) {
        Vec3 d = s.b - s.a;
        const float h = std::sqrt(d.x * d.x + d.y * d.y);
        const float v = std::fabs(d.z) * zStretch;
        best = std::min(best, std::atan2(v, h) * 180.0f / kPi);
    }
    return best;
}

double strutLengthPerCell(const std::vector<Segment>& segs, float zStretch) {
    double total = 0;
    for (const auto& s : segs) {
        Vec3 d = s.b - s.a;
        d.z *= zStretch;
        total += length(d);
    }
    return total;
}

bool strutsConnected3D(const std::vector<Segment>& segs) {
    // Nodes are endpoints modulo translation; each beam links two node classes with an
    // integer "jump". The network is connected in 3D iff it has one component and its
    // cycle jumps span all three directions.
    std::map<std::tuple<int, int, int>, int> nodeId;
    auto node = [&](const Vec3& p, Vec3& off) {
        off = floorV(p);
        Vec3 f = p - off;
        auto key = std::make_tuple(q(f.x) % 10000, q(f.y) % 10000, q(f.z) % 10000);
        auto it = nodeId.find(key);
        if (it != nodeId.end()) return it->second;
        int id = int(nodeId.size());
        nodeId[key] = id;
        return id;
    };
    struct Edge { int a, b; Vec3 jump; };
    std::vector<Edge> edges;
    for (const auto& s : segs) {
        Vec3 oa, ob;
        int a = node(s.a, oa), b = node(s.b, ob);
        edges.push_back({a, b, ob - oa});
    }
    const int n = int(nodeId.size());
    if (n == 0) return false;
    std::vector<std::vector<std::pair<int, Vec3>>> adj(static_cast<size_t>(n));
    for (const auto& e : edges) {
        adj[size_t(e.a)].push_back({e.b, e.jump});
        adj[size_t(e.b)].push_back({e.a, -e.jump});
    }
    std::vector<int> seen(static_cast<size_t>(n), 0);
    std::vector<Vec3> pos(static_cast<size_t>(n));
    std::vector<Vec3> cycles;
    std::vector<int> stack{0};
    seen[0] = 1;
    while (!stack.empty()) {
        int u = stack.back();
        stack.pop_back();
        for (const auto& [v, j] : adj[size_t(u)]) {
            Vec3 expect = pos[size_t(u)] + j;
            if (!seen[size_t(v)]) {
                seen[size_t(v)] = 1;
                pos[size_t(v)] = expect;
                stack.push_back(v);
            } else {
                Vec3 cyc = expect - pos[size_t(v)];
                if (length2(cyc) > 0.25f) cycles.push_back(cyc);
            }
        }
    }
    for (int s : seen)
        if (!s) return false;
    // Rank of the cycle vectors (Gaussian elimination).
    std::vector<std::array<double, 3>> m;
    for (const auto& c : cycles) m.push_back({c.x, c.y, c.z});
    int rank = 0;
    for (int col = 0; col < 3 && rank < int(m.size()); ++col) {
        int piv = -1;
        for (int r = rank; r < int(m.size()); ++r)
            if (std::fabs(m[size_t(r)][size_t(col)]) > 1e-6 &&
                (piv < 0 || std::fabs(m[size_t(r)][size_t(col)]) > std::fabs(m[size_t(piv)][size_t(col)])))
                piv = r;
        if (piv < 0) continue;
        std::swap(m[size_t(rank)], m[size_t(piv)]);
        for (int r = 0; r < int(m.size()); ++r) {
            if (r == rank) continue;
            const double f = m[size_t(r)][size_t(col)] / m[size_t(rank)][size_t(col)];
            for (int c2 = 0; c2 < 3; ++c2) m[size_t(r)][size_t(c2)] -= f * m[size_t(rank)][size_t(c2)];
        }
        ++rank;
    }
    return rank == 3;
}

SupportFreeResult makeSupportFree(const std::vector<Segment>& segs, float minAngleDeg, float maxStretch) {
    SupportFreeResult r;
    const float t = std::tan(minAngleDeg * kPi / 180.0f);
    float need = 1.0f;
    for (const auto& s : segs) {
        Vec3 d = s.b - s.a;
        const float h = std::sqrt(d.x * d.x + d.y * d.y);
        if (std::fabs(d.z) < 1e-5f) {
            ++r.removed;  // horizontal: never printable without support
            continue;
        }
        need = std::max(need, t * h / std::fabs(d.z));
        r.segments.push_back(s);
    }
    r.zStretch = need;
    if (r.segments.empty()) {
        r.reason = "every beam is horizontal";
    } else if (!strutsConnected3D(r.segments)) {
        r.reason = "removing horizontal beams leaves disconnected pillars or layers";
    } else if (need > maxStretch) {
        char buf[128];
        std::snprintf(buf, sizeof buf, "would need a %.2fx vertical stretch", need);
        r.reason = buf;
    } else {
        r.eligible = true;
    }
    return r;
}

std::vector<Segment> periodicImages(const std::vector<Segment>& segs, float margin) {
    std::vector<Segment> out;
    const Box3 cell(Vec3::splat(-margin), Vec3::splat(1 + margin));
    for (const auto& s : segs)
        for (int z = -2; z <= 2; ++z)
            for (int y = -2; y <= 2; ++y)
                for (int x = -2; x <= 2; ++x) {
                    const Vec3 t{float(x), float(y), float(z)};
                    Segment im{s.a + t, s.b + t};
                    Box3 b;
                    b.expand(im.a);
                    b.expand(im.b);
                    if (b.overlaps(cell)) out.push_back(im);
                }
    return out;
}

}  // namespace lat
