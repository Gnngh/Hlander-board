#pragma once
// Small, dependency-free vector math used throughout the core.

#include <algorithm>
#include <cmath>
#include <limits>

namespace lat {

constexpr float kPi = 3.14159265358979323846f;

struct Vec3 {
    float x = 0, y = 0, z = 0;

    constexpr Vec3() = default;
    constexpr Vec3(float x_, float y_, float z_) : x(x_), y(y_), z(z_) {}
    static constexpr Vec3 splat(float v) { return {v, v, v}; }

    float& operator[](int i) { return i == 0 ? x : (i == 1 ? y : z); }
    float operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }

    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(float s) const { return {x * s, y * s, z * s}; }
    Vec3 operator/(float s) const { return {x / s, y / s, z / s}; }
    Vec3 operator-() const { return {-x, -y, -z}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    Vec3& operator*=(float s) { x *= s; y *= s; z *= s; return *this; }
    bool operator==(const Vec3& o) const { return x == o.x && y == o.y && z == o.z; }
    bool operator!=(const Vec3& o) const { return !(*this == o); }
};

inline Vec3 operator*(float s, const Vec3& v) { return v * s; }
inline float dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline float length2(const Vec3& v) { return dot(v, v); }
inline float length(const Vec3& v) { return std::sqrt(dot(v, v)); }
inline Vec3 normalize(const Vec3& v) {
    float l = length(v);
    return l > 0 ? v / l : Vec3{0, 0, 0};
}
inline Vec3 vmin(const Vec3& a, const Vec3& b) {
    return {std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)};
}
inline Vec3 vmax(const Vec3& a, const Vec3& b) {
    return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)};
}
inline Vec3 vmul(const Vec3& a, const Vec3& b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }

// Double-precision vector for accumulations (volume, area, centroids).
struct Vec3d {
    double x = 0, y = 0, z = 0;
    Vec3d() = default;
    Vec3d(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    explicit Vec3d(const Vec3& v) : x(v.x), y(v.y), z(v.z) {}
    Vec3d operator+(const Vec3d& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3d operator-(const Vec3d& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3d operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3d& operator+=(const Vec3d& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3 toFloat() const { return {float(x), float(y), float(z)}; }
};
inline double dot(const Vec3d& a, const Vec3d& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3d cross(const Vec3d& a, const Vec3d& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

struct Box3 {
    Vec3 lo = Vec3::splat(std::numeric_limits<float>::max());
    Vec3 hi = Vec3::splat(-std::numeric_limits<float>::max());

    Box3() = default;
    Box3(const Vec3& l, const Vec3& h) : lo(l), hi(h) {}

    bool valid() const { return lo.x <= hi.x && lo.y <= hi.y && lo.z <= hi.z; }
    void expand(const Vec3& p) { lo = vmin(lo, p); hi = vmax(hi, p); }
    void expand(const Box3& b) { lo = vmin(lo, b.lo); hi = vmax(hi, b.hi); }
    Box3 padded(float r) const { return {lo - Vec3::splat(r), hi + Vec3::splat(r)}; }
    Vec3 size() const { return hi - lo; }
    Vec3 center() const { return (lo + hi) * 0.5f; }
    float diagonal() const { return length(size()); }
    int longestAxis() const {
        Vec3 s = size();
        return (s.x >= s.y && s.x >= s.z) ? 0 : (s.y >= s.z ? 1 : 2);
    }
    // Squared distance from a point to the box (0 if inside).
    float distance2(const Vec3& p) const {
        float dx = std::max({lo.x - p.x, 0.0f, p.x - hi.x});
        float dy = std::max({lo.y - p.y, 0.0f, p.y - hi.y});
        float dz = std::max({lo.z - p.z, 0.0f, p.z - hi.z});
        return dx * dx + dy * dy + dz * dz;
    }
    bool overlaps(const Box3& b) const {
        return lo.x <= b.hi.x && hi.x >= b.lo.x && lo.y <= b.hi.y && hi.y >= b.lo.y &&
               lo.z <= b.hi.z && hi.z >= b.lo.z;
    }
};

// Rigid frame: maps world points into a local coordinate system.
//   local = R * (p - origin), rows of R are the local axes expressed in world space.
struct Frame {
    Vec3 origin{0, 0, 0};
    Vec3 axisX{1, 0, 0}, axisY{0, 1, 0}, axisZ{0, 0, 1};

    Vec3 toLocal(const Vec3& p) const {
        Vec3 d = p - origin;
        return {dot(axisX, d), dot(axisY, d), dot(axisZ, d)};
    }
    Vec3 toWorld(const Vec3& l) const { return origin + axisX * l.x + axisY * l.y + axisZ * l.z; }
    // Build an orthonormal frame whose Z axis is `normal`.
    static Frame fromNormal(const Vec3& origin, const Vec3& normal) {
        Frame f;
        f.origin = origin;
        f.axisZ = normalize(normal);
        Vec3 helper = std::fabs(f.axisZ.z) < 0.9f ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
        f.axisX = normalize(cross(helper, f.axisZ));
        f.axisY = cross(f.axisZ, f.axisX);
        return f;
    }
    // Rotation from Euler angles in degrees (applied X, then Y, then Z).
    static Frame fromEulerDeg(const Vec3& deg) {
        auto rx = [](float a) { float c = std::cos(a), s = std::sin(a);
            return Frame{{0, 0, 0}, {1, 0, 0}, {0, c, -s}, {0, s, c}}; };
        auto ry = [](float a) { float c = std::cos(a), s = std::sin(a);
            return Frame{{0, 0, 0}, {c, 0, s}, {0, 1, 0}, {-s, 0, c}}; };
        auto rz = [](float a) { float c = std::cos(a), s = std::sin(a);
            return Frame{{0, 0, 0}, {c, -s, 0}, {s, c, 0}, {0, 0, 1}}; };
        const float k = kPi / 180.0f;
        return compose(rz(deg.z * k), compose(ry(deg.y * k), rx(deg.x * k)));
    }
    // Returns the frame equivalent to applying `inner` first, then `outer` (rotations only
    // for `outer`; translation of `inner` is kept).
    static Frame compose(const Frame& outer, const Frame& inner) {
        Frame f;
        f.origin = inner.origin;
        auto row = [&](const Vec3& r) {
            // (outer.R * inner.R) row = sum_k r[k] * inner.axis_k
            return inner.axisX * r.x + inner.axisY * r.y + inner.axisZ * r.z;
        };
        f.axisX = row(outer.axisX);
        f.axisY = row(outer.axisY);
        f.axisZ = row(outer.axisZ);
        return f;
    }
};

inline float clampf(float v, float lo, float hi) { return std::min(std::max(v, lo), hi); }
inline float smoothstepf(float e0, float e1, float x) {
    if (e1 == e0) return x < e0 ? 0.0f : 1.0f;
    float t = clampf((x - e0) / (e1 - e0), 0.0f, 1.0f);
    return t * t * (3.0f - 2.0f * t);
}

}  // namespace lat
