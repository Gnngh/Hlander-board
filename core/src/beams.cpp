#include "latticer/beams.hpp"

#include <cmath>
#include <stdexcept>

namespace lat {

namespace {

inline float sminf(float a, float b, float k) {
    if (k <= 0) return std::min(a, b);
    const float h = std::max(k - std::fabs(a - b), 0.0f) / k;
    return std::min(a, b) - h * h * k * 0.25f;
}

// Distance from a point to a segment (squared), for grid registration.
float segmentDistance2(const Vec3& p, const Vec3& a, const Vec3& b) {
    const Vec3 ab = b - a;
    const float l2 = dot(ab, ab);
    float t = l2 > 0 ? dot(p - a, ab) / l2 : 0.0f;
    t = clampf(t, 0.0f, 1.0f);
    return length2(p - (a + ab * t));
}

}  // namespace

float roundConeDistance(const Vec3& p, const Vec3& a, const Vec3& b, float r1, float r2) {
    // Inigo Quilez's exact round-cone distance.
    const Vec3 ba = b - a;
    const float l2 = dot(ba, ba);
    const float rr = r1 - r2;
    const float a2 = l2 - rr * rr;
    if (l2 <= 1e-12f || a2 <= 0) {  // one sphere swallows the other
        return r1 >= r2 ? length(p - a) - r1 : length(p - b) - r2;
    }
    const float il2 = 1.0f / l2;
    const Vec3 pa = p - a;
    const float y = dot(pa, ba);
    const float z = y - l2;
    const Vec3 xv = pa * l2 - ba * y;
    const float x2 = dot(xv, xv);
    const float y2 = y * y * l2;
    const float z2 = z * z * l2;
    const float k = (rr > 0 ? 1.0f : (rr < 0 ? -1.0f : 0.0f)) * rr * rr * x2;
    if ((z > 0 ? 1.0f : (z < 0 ? -1.0f : 0.0f)) * a2 * z2 > k) return std::sqrt(x2 + z2) * il2 - r2;
    if ((y > 0 ? 1.0f : (y < 0 ? -1.0f : 0.0f)) * a2 * y2 < k) return std::sqrt(x2 + y2) * il2 - r1;
    return (std::sqrt(x2 * a2 * il2) + y * rr) * il2 - r1;
}

void BeamSet::build(std::vector<Beam> beams, float fillet, float reach) {
    beams_ = std::move(beams);
    fillet_ = fillet;
    reach_ = reach;
    prep_.clear();
    start_.clear();
    index_.clear();
    bounds_ = Box3{};
    maxRadius_ = 0;
    if (beams_.empty()) return;

    double lenSum = 0;
    for (const Beam& b : beams_) {
        bounds_.expand(b.a);
        bounds_.expand(b.b);
        maxRadius_ = std::max({maxRadius_, b.ra, b.rb});
        lenSum += length(b.b - b.a);
        Prep q;
        q.ax = b.a.x; q.ay = b.a.y; q.az = b.a.z;
        const Vec3 ba = b.b - b.a;
        q.bax = ba.x; q.bay = ba.y; q.baz = ba.z;
        q.l2 = dot(ba, ba);
        q.rr = b.ra - b.rb;
        q.a2 = q.l2 - q.rr * q.rr;
        q.il2 = q.l2 > 0 ? 1.0f / q.l2 : 0.0f;
        q.r1 = b.ra;
        q.r2 = b.rb;
        q.k = fillet * 0.5f * (b.ra + b.rb);
        prep_.push_back(q);
    }
    // Registration distance: a beam is listed in every cell that a point within `reach` of
    // its surface (plus the fillet blend) can be in.
    const float pad = reach + maxRadius_ * (1.0f + fillet);
    bounds_ = bounds_.padded(maxRadius_);
    const double meanLen = lenSum / double(beams_.size());
    cell_ = float(std::max(double(pad), 0.75 * meanLen));
    const Vec3 lo = bounds_.lo - Vec3::splat(pad);
    const Vec3 size = bounds_.size() + Vec3::splat(2 * pad);
    // Keep the grid bounded (~16M cells) for huge, fine beam sets.
    for (;;) {
        for (int a = 0; a < 3; ++a) dims_[a] = std::max(1, int(std::ceil(size[a] / cell_)));
        if (double(dims_[0]) * dims_[1] * dims_[2] <= 16e6) break;
        cell_ *= 1.25f;
    }
    origin_ = lo;
    invCell_ = 1.0f / cell_;
    const size_t ncell = size_t(dims_[0]) * dims_[1] * dims_[2];
    const float halfDiag = cell_ * 0.8660254f;

    // Two passes: count, then fill (CSR).
    std::vector<uint32_t> count(ncell + 1, 0);
    auto visit = [&](size_t bi, auto&& fn) {
        const Beam& b = beams_[bi];
        const float r = std::max(b.ra, b.rb) + pad;
        const Vec3 blo = vmin(b.a, b.b) - Vec3::splat(r), bhi = vmax(b.a, b.b) + Vec3::splat(r);
        int c0[3], c1[3];
        for (int a = 0; a < 3; ++a) {
            c0[a] = std::max(0, int(std::floor((blo[a] - origin_[a]) * invCell_)));
            c1[a] = std::min(dims_[a] - 1, int(std::floor((bhi[a] - origin_[a]) * invCell_)));
        }
        const float lim = r + halfDiag;
        for (int k = c0[2]; k <= c1[2]; ++k)
            for (int j = c0[1]; j <= c1[1]; ++j)
                for (int i = c0[0]; i <= c1[0]; ++i) {
                    const Vec3 c = origin_ + Vec3{(i + 0.5f) * cell_, (j + 0.5f) * cell_, (k + 0.5f) * cell_};
                    if (segmentDistance2(c, b.a, b.b) > lim * lim) continue;
                    fn((size_t(k) * dims_[1] + j) * dims_[0] + i);
                }
    };
    for (size_t bi = 0; bi < beams_.size(); ++bi) visit(bi, [&](size_t c) { ++count[c + 1]; });
    for (size_t c = 0; c < ncell; ++c) count[c + 1] += count[c];
    start_ = count;
    index_.resize(start_[ncell]);
    std::vector<uint32_t> fill(start_.begin(), start_.end() - 1);
    for (size_t bi = 0; bi < beams_.size(); ++bi) visit(bi, [&](size_t c) { index_[fill[c]++] = uint32_t(bi); });
}

float BeamSet::distance(const Vec3& p) const {
    const float far = reach_ + 1e-3f;
    if (beams_.empty()) return far;
    const int i = int(std::floor((p.x - origin_.x) * invCell_));
    const int j = int(std::floor((p.y - origin_.y) * invCell_));
    const int k = int(std::floor((p.z - origin_.z) * invCell_));
    if (i < 0 || j < 0 || k < 0 || i >= dims_[0] || j >= dims_[1] || k >= dims_[2]) return far;
    const size_t c = (size_t(k) * dims_[1] + j) * dims_[0] + i;
    float d1 = far, d2 = far, k1 = 0;
    for (uint32_t n = start_[c]; n < start_[c + 1]; ++n) {
        const Prep& q = prep_[index_[n]];
        const float pax = p.x - q.ax, pay = p.y - q.ay, paz = p.z - q.az;
        float d;
        if (q.a2 <= 0 || q.l2 <= 1e-12f) {
            d = q.r1 >= q.r2 ? std::sqrt(pax * pax + pay * pay + paz * paz) - q.r1
                             : roundConeDistance(p, {q.ax, q.ay, q.az},
                                                 {q.ax + q.bax, q.ay + q.bay, q.az + q.baz}, q.r1, q.r2);
        } else {
            const float y = pax * q.bax + pay * q.bay + paz * q.baz;
            const float z = y - q.l2;
            const float xx = pax * q.l2 - q.bax * y, xy = pay * q.l2 - q.bay * y, xz = paz * q.l2 - q.baz * y;
            const float x2 = xx * xx + xy * xy + xz * xz;
            const float y2 = y * y * q.l2, z2 = z * z * q.l2;
            const float kk = (q.rr > 0 ? 1.0f : (q.rr < 0 ? -1.0f : 0.0f)) * q.rr * q.rr * x2;
            if ((z > 0 ? 1.0f : (z < 0 ? -1.0f : 0.0f)) * q.a2 * z2 > kk)
                d = std::sqrt(x2 + z2) * q.il2 - q.r2;
            else if ((y > 0 ? 1.0f : (y < 0 ? -1.0f : 0.0f)) * q.a2 * y2 < kk)
                d = std::sqrt(x2 + y2) * q.il2 - q.r1;
            else
                d = (std::sqrt(x2 * q.a2 * q.il2) + y * q.rr) * q.il2 - q.r1;
        }
        if (d < d1) {
            d2 = d1;
            d1 = d;
            k1 = q.k;
        } else if (d < d2) {
            d2 = d;
        }
    }
    return std::min(sminf(d1, d2, k1), far);
}

size_t BeamSet::memoryBytes() const {
    return beams_.size() * (sizeof(Beam) + sizeof(Prep)) + (start_.size() + index_.size()) * sizeof(uint32_t);
}

}  // namespace lat
