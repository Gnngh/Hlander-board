#include "render.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "latticer/parallel.hpp"

namespace lat {
namespace {

constexpr uint32_t kNoTri = 0xffffffffu;
constexpr float kInf = std::numeric_limits<float>::infinity();

struct Camera {
    Vec3 right, up, fwd, eye;
    bool persp = false;
    float half = 1;        // orthographic: half the view span (mm); perspective: tan(fov / 2)
    float tx = 0, ty = 0;  // orthographic: view centre in camera coordinates
    int W = 1;

    // Screen position (pixels, y down) and view depth (mm along fwd). False behind the eye.
    bool project(const Vec3& p, float& sx, float& sy, float& z) const {
        if (persp) {
            const Vec3 v = p - eye;
            z = dot(v, fwd);
            if (z <= 1e-3f) return false;
            const float s = 0.5f * float(W) / (half * z);
            sx = 0.5f * float(W) + dot(v, right) * s;
            sy = 0.5f * float(W) - dot(v, up) * s;
        } else {
            z = dot(p, fwd);
            const float s = 0.5f * float(W) / half;
            sx = 0.5f * float(W) + (dot(p, right) - tx) * s;
            sy = 0.5f * float(W) - (dot(p, up) - ty) * s;
        }
        return true;
    }
    Vec3 unproject(float sx, float sy, float z) const {
        if (persp) {
            const float k = half * z / (0.5f * float(W));
            return eye + right * ((sx - 0.5f * float(W)) * k) + up * ((0.5f * float(W) - sy) * k) + fwd * z;
        }
        const float k = half / (0.5f * float(W));
        return right * (tx + (sx - 0.5f * float(W)) * k) + up * (ty + (0.5f * float(W) - sy) * k) + fwd * z;
    }
    Vec3 toEye(const Vec3& p) const { return persp ? normalize(eye - p) : fwd * -1.0f; }
};

// An orthonormal basis looking along `fwd` (up as close to `hint` as possible).
void basis(const Vec3& fwd, const Vec3& hint, Vec3& right, Vec3& up) {
    Vec3 r = cross(fwd, hint);
    if (length2(r) < 1e-8f) r = cross(fwd, std::fabs(fwd.x) < 0.9f ? Vec3{1, 0, 0} : Vec3{0, 1, 0});
    right = normalize(r);
    up = cross(right, fwd);
}

// Z-buffer rasterization in horizontal bands (in parallel). For each pixel whose centre is
// inside a triangle and nearer than the buffer: depth is updated and write(pixel, tri, b0, b1)
// is called with perspective-correct barycentrics.
template <class Write>
void rasterize(const TriangleSoup& tris, const Camera& cam, std::vector<float>& depth, int threads,
               const Write& write) {
    const int W = cam.W;
    constexpr int kBand = 16;
    const int bands = (W + kBand - 1) / kBand;
    struct P {
        float x, y, z, w;  // w: 1/z for perspective interpolation, 1 otherwise
    };
    auto setup = [&](size_t t, P p[3]) {
        for (int k = 0; k < 3; ++k) {
            if (!cam.project(tris[t].v[k], p[k].x, p[k].y, p[k].z)) return false;
            p[k].w = cam.persp ? 1.0f / p[k].z : 1.0f;
        }
        return true;
    };
    auto bandRange = [&](const P p[3], int& b0, int& b1) {
        const float lo = std::min({p[0].y, p[1].y, p[2].y}), hi = std::max({p[0].y, p[1].y, p[2].y});
        const float loX = std::min({p[0].x, p[1].x, p[2].x}), hiX = std::max({p[0].x, p[1].x, p[2].x});
        if (hi < 0 || lo > float(W) || hiX < 0 || loX > float(W)) return false;
        b0 = std::max(0, int(std::floor(lo)) / kBand);
        b1 = std::min(bands - 1, int(std::floor(std::min(hi, float(W) - 1))) / kBand);
        return b0 <= b1;
    };
    // Bin triangles by band (counting pass, then fill).
    std::vector<uint32_t> start(size_t(bands) + 1, 0);
    for (size_t t = 0; t < tris.size(); ++t) {
        P p[3];
        int b0, b1;
        if (!setup(t, p) || !bandRange(p, b0, b1)) continue;
        for (int b = b0; b <= b1; ++b) ++start[size_t(b) + 1];
    }
    for (int b = 0; b < bands; ++b) start[size_t(b) + 1] += start[size_t(b)];
    std::vector<uint32_t> ids(start.back());
    {
        std::vector<uint32_t> cursor(start.begin(), start.end() - 1);
        for (size_t t = 0; t < tris.size(); ++t) {
            P p[3];
            int b0, b1;
            if (!setup(t, p) || !bandRange(p, b0, b1)) continue;
            for (int b = b0; b <= b1; ++b) ids[cursor[size_t(b)]++] = uint32_t(t);
        }
    }
    parallelFor(size_t(bands), threads, [&](size_t band, int) {
        const int y0 = int(band) * kBand, y1 = std::min(W, y0 + kBand);
        for (uint32_t i = start[band]; i < start[band + 1]; ++i) {
            const uint32_t t = ids[i];
            P p[3];
            setup(t, p);
            const float area = (p[1].x - p[0].x) * (p[2].y - p[0].y) - (p[1].y - p[0].y) * (p[2].x - p[0].x);
            if (std::fabs(area) < 1e-12f) continue;
            const float inv = 1.0f / area;
            const int xa = std::max(0, int(std::ceil(std::min({p[0].x, p[1].x, p[2].x}) - 0.5f)));
            const int xb = std::min(W - 1, int(std::floor(std::max({p[0].x, p[1].x, p[2].x}) - 0.5f)));
            const int ya = std::max(y0, int(std::ceil(std::min({p[0].y, p[1].y, p[2].y}) - 0.5f)));
            const int yb = std::min(y1 - 1, int(std::floor(std::max({p[0].y, p[1].y, p[2].y}) - 0.5f)));
            for (int y = ya; y <= yb; ++y) {
                const float cy = float(y) + 0.5f;
                for (int x = xa; x <= xb; ++x) {
                    const float cx = float(x) + 0.5f;
                    const float w0 = ((p[2].x - p[1].x) * (cy - p[1].y) - (p[2].y - p[1].y) * (cx - p[1].x)) * inv;
                    const float w1 = ((p[0].x - p[2].x) * (cy - p[2].y) - (p[0].y - p[2].y) * (cx - p[2].x)) * inv;
                    const float w2 = 1.0f - w0 - w1;
                    if (w0 < -1e-6f || w1 < -1e-6f || w2 < -1e-6f) continue;
                    float z, b0 = w0, b1 = w1;
                    if (cam.persp) {
                        const float iz = w0 * p[0].w + w1 * p[1].w + w2 * p[2].w;
                        z = 1.0f / iz;
                        b0 = w0 * p[0].w * z;
                        b1 = w1 * p[1].w * z;
                    } else {
                        z = w0 * p[0].z + w1 * p[1].z + w2 * p[2].z;
                    }
                    const size_t px = size_t(y) * size_t(W) + size_t(x);
                    if (z >= depth[px]) continue;
                    depth[px] = z;
                    write(px, t, b0, b1);
                }
            }
        }
    });
}

// Vertex normals: corners at exactly the same position share a vertex; its normal is the
// area-weighted mean of the faces around it. vid[3t + k] = vertex of corner k of triangle t.
void vertexNormals(const TriangleSoup& tris, int threads, std::vector<uint32_t>& vid, std::vector<Vec3>& vn) {
    struct Key {
        float x, y, z;
        uint32_t c;
        bool operator<(const Key& o) const {
            if (x != o.x) return x < o.x;
            if (y != o.y) return y < o.y;
            return z < o.z;
        }
        bool same(const Key& o) const { return x == o.x && y == o.y && z == o.z; }
    };
    const size_t n = tris.size() * 3;
    std::vector<Key> keys(n);
    for (size_t t = 0; t < tris.size(); ++t)
        for (int k = 0; k < 3; ++k) {
            const Vec3& v = tris[t].v[k];
            keys[3 * t + size_t(k)] = {v.x, v.y, v.z, uint32_t(3 * t + size_t(k))};
        }
    // Sort chunks in parallel, then merge them pairwise.
    const size_t chunks = size_t(std::max(1, std::min(threads <= 0 ? defaultThreadCount() : threads, 16)));
    std::vector<size_t> bounds(chunks + 1);
    for (size_t i = 0; i <= chunks; ++i) bounds[i] = n * i / chunks;
    parallelFor(chunks, threads, [&](size_t i, int) {
        std::sort(keys.begin() + ptrdiff_t(bounds[i]), keys.begin() + ptrdiff_t(bounds[i + 1]));
    });
    for (size_t width = 1; width < chunks; width *= 2)
        for (size_t i = 0; i + width < chunks; i += 2 * width)
            std::inplace_merge(keys.begin() + ptrdiff_t(bounds[i]), keys.begin() + ptrdiff_t(bounds[i + width]),
                               keys.begin() + ptrdiff_t(bounds[std::min(chunks, i + 2 * width)]));
    vid.assign(n, 0);
    uint32_t nv = 0;
    for (size_t i = 0; i < n; ++i) {
        if (i > 0 && !keys[i].same(keys[i - 1])) ++nv;
        vid[keys[i].c] = nv;
    }
    keys.clear();
    keys.shrink_to_fit();
    vn.assign(size_t(nv) + 1, Vec3{0, 0, 0});
    for (size_t t = 0; t < tris.size(); ++t) {
        const Triangle& tr = tris[t];
        const Vec3 an = cross(tr.v[1] - tr.v[0], tr.v[2] - tr.v[0]);
        for (int k = 0; k < 3; ++k) vn[vid[3 * t + size_t(k)]] += an;
    }
    for (auto& v : vn) v = normalize(v);
}

inline float hash01(uint32_t x, uint32_t y) {
    uint32_t h = x * 0x8da6b343u ^ y * 0xd8163841u;
    h ^= h >> 13;
    h *= 0x5bd1e995u;
    h ^= h >> 15;
    return float(h & 0xffffffu) / float(0x1000000);
}

}  // namespace

std::vector<uint8_t> renderSoup(TriangleSoup soup, const RenderOptions& opt, RenderStats* stats) {
    const int threads = opt.threads;
    // Overhang flags use the plate of the whole part, before clipping.
    const Vec3 upPrint = normalize(opt.overhangUp);
    float plate = kInf;
    if (opt.overhang)
        for (const auto& t : soup)
            for (const auto& v : t.v) plate = std::min(plate, dot(v, upPrint));
    for (const RenderClip& c : opt.clips) {
        soup.erase(std::remove_if(soup.begin(), soup.end(),
                                  [&](const Triangle& t) {
                                      const float m = (t.v[0][c.axis] + t.v[1][c.axis] + t.v[2][c.axis]) / 3;
                                      return c.dropAbove ? m > c.value : m < c.value;
                                  }),
                   soup.end());
    }
    if (soup.empty()) throw std::runtime_error("nothing to render (clipped away?)");
    const size_t nt = soup.size();
    std::vector<uint8_t> red(nt, 0);
    size_t redCount = 0;
    if (opt.overhang) {
        const float c = std::cos(opt.overhangDeg * kPi / 180.0f);
        for (size_t t = 0; t < nt; ++t) {
            const Vec3 n = soup[t].normal();
            float top = -kInf;
            for (const auto& v : soup[t].v) top = std::max(top, dot(v, upPrint));
            if (-dot(n, upPrint) > c && top > plate + 0.3f) {
                red[t] = 1;
                ++redCount;
            }
        }
    }

    // Camera.
    const float el = std::clamp(opt.elevationDeg, -89.0f, 89.0f) * kPi / 180.0f;
    const float az = opt.azimuthDeg * kPi / 180.0f;
    Camera cam;
    cam.W = opt.size * std::max(1, opt.supersample);
    cam.fwd = Vec3{std::cos(el) * std::cos(az), std::cos(el) * std::sin(az), std::sin(el)} * -1.0f;
    basis(cam.fwd, {0, 0, 1}, cam.right, cam.up);
    float xlo = kInf, xhi = -kInf, ylo = kInf, yhi = -kInf, zlo = kInf, zhi = -kInf;
    Box3 bounds(soup[0].v[0], soup[0].v[0]);
    for (const auto& t : soup)
        for (const auto& v : t.v) {
            const float x = dot(v, cam.right), y = dot(v, cam.up), z = dot(v, cam.fwd);
            xlo = std::min(xlo, x), xhi = std::max(xhi, x);
            ylo = std::min(ylo, y), yhi = std::max(yhi, y);
            zlo = std::min(zlo, z), zhi = std::max(zhi, z);
            bounds.expand(v);
        }
    const float diag = length(bounds.size());
    cam.tx = opt.hasTarget ? dot(opt.target, cam.right) : 0.5f * (xlo + xhi);
    cam.ty = opt.hasTarget ? dot(opt.target, cam.up) : 0.5f * (ylo + yhi);
    const float tz = opt.hasTarget ? dot(opt.target, cam.fwd) : 0.5f * (zlo + zhi);
    const float halfSpan = 0.53f * std::max(xhi - xlo, yhi - ylo) / std::max(0.01f, opt.zoom);
    if (opt.fovDeg > 0) {
        cam.persp = true;
        cam.half = std::tan(0.5f * std::clamp(opt.fovDeg, 1.0f, 150.0f) * kPi / 180.0f);
        // Back off until every point is in view (with a margin), then dolly in by the zoom.
        const float th = 0.94f * cam.half;
        float dist = 0;
        for (const auto& t : soup)
            for (const auto& v : t.v) {
                const float x = std::fabs(dot(v, cam.right) - cam.tx), y = std::fabs(dot(v, cam.up) - cam.ty);
                const float z = dot(v, cam.fwd) - tz;
                dist = std::max(dist, std::max(x, y) / th - z);
            }
        dist /= std::max(0.01f, opt.zoom);
        cam.eye = cam.right * cam.tx + cam.up * cam.ty + cam.fwd * (tz - dist);
    } else {
        cam.half = halfSpan;
    }
    const int W = cam.W;
    const size_t npx = size_t(W) * size_t(W);

    // Visibility.
    std::vector<float> depth(npx, kInf);
    std::vector<uint32_t> triOf(npx, kNoTri);
    std::vector<float> bary(2 * npx);
    rasterize(soup, cam, depth, threads, [&](size_t px, uint32_t t, float b0, float b1) {
        triOf[px] = t;
        bary[2 * px] = b0;
        bary[2 * px + 1] = b1;
    });

    // Shading normals (smooth, with creases kept) facing the eye; back faces flagged.
    std::vector<uint32_t> vid;
    std::vector<Vec3> vn;
    vertexNormals(soup, threads, vid, vn);
    std::vector<Vec3> nrm(npx);
    std::vector<uint8_t> back(npx, 0);
    parallelFor(size_t(W), threads, [&](size_t y, int) {
        for (size_t x = 0; x < size_t(W); ++x) {
            const size_t px = y * size_t(W) + x;
            const uint32_t t = triOf[px];
            if (t == kNoTri) continue;
            const Vec3 fn = soup[t].normal();
            const float b0 = bary[2 * px], b1 = bary[2 * px + 1], b2 = 1 - b0 - b1;
            Vec3 c[3];
            for (int k = 0; k < 3; ++k) {
                const Vec3& v = vn[vid[3 * size_t(t) + size_t(k)]];
                c[k] = dot(v, fn) > 0.5f ? v : fn;
            }
            Vec3 n = normalize(c[0] * b0 + c[1] * b1 + c[2] * b2);
            const Vec3 P = cam.unproject(float(x) + 0.5f, float(y) + 0.5f, depth[px]);
            if (dot(fn, cam.toEye(P)) < 0) {
                n = n * -1.0f;
                back[px] = 1;
            }
            nrm[px] = n;
        }
    });
    bary.clear();
    bary.shrink_to_fit();

    // Key light from the upper left, in front of the camera.
    const Vec3 L = normalize(cam.fwd * -0.45f + cam.up * 0.8f - cam.right * 0.5f);
    const Vec3 F = normalize(cam.fwd * -0.7f + cam.right * 0.6f - cam.up * 0.15f);  // fill

    // Shadow map (orthographic, from the key light).
    Camera lc;
    std::vector<float> smap;
    float texel = 0;
    if (opt.shadows) {
        lc.fwd = L * -1.0f;
        basis(lc.fwd, cam.up, lc.right, lc.up);
        float a0 = kInf, a1 = -kInf, c0 = kInf, c1 = -kInf;
        for (const auto& t : soup)
            for (const auto& v : t.v) {
                const float x = dot(v, lc.right), y = dot(v, lc.up);
                a0 = std::min(a0, x), a1 = std::max(a1, x), c0 = std::min(c0, y), c1 = std::max(c1, y);
            }
        lc.W = std::clamp(2 * W, 1024, 6144);
        lc.tx = 0.5f * (a0 + a1);
        lc.ty = 0.5f * (c0 + c1);
        lc.half = 0.51f * std::max(a1 - a0, c1 - c0);
        texel = 2 * lc.half / float(lc.W);
        smap.assign(size_t(lc.W) * size_t(lc.W), kInf);
        rasterize(soup, lc, smap, threads, [](size_t, uint32_t, float, float) {});
    }

    // Ambient occlusion (screen space, world-sized radius).
    const float R = opt.aoRadius >= 0 ? opt.aoRadius : 0.012f * diag;
    std::vector<float> ao(npx, 1.0f);
    if (R > 0) {
        constexpr int K = 16;
        Vec3 kernel[K];
        for (int k = 0; k < K; ++k) {
            const float u = (float(k) + 0.5f) / K;
            const float zc = 0.15f + 0.85f * std::sqrt(1 - u);  // biased towards the normal
            const float rxy = std::sqrt(std::max(0.0f, 1 - zc * zc));
            const float phi = float(k) * 2.39996f;
            const float s = 0.15f + 0.85f * u * u;  // more samples close in
            kernel[k] = Vec3{rxy * std::cos(phi), rxy * std::sin(phi), zc} * s;
        }
        std::vector<float> raw(npx, 1.0f);
        parallelFor(size_t(W), threads, [&](size_t y, int) {
            for (size_t x = 0; x < size_t(W); ++x) {
                const size_t px = y * size_t(W) + x;
                if (triOf[px] == kNoTri) continue;
                const Vec3 n = nrm[px];
                const Vec3 P = cam.unproject(float(x) + 0.5f, float(y) + 0.5f, depth[px]);
                Vec3 t0, b0;
                basis(n, {0.3f, 0.5f, 0.8f}, t0, b0);
                const float a = 6.2831853f * hash01(uint32_t(x), uint32_t(y));
                const Vec3 T = t0 * std::cos(a) + b0 * std::sin(a), B = cross(n, T);
                float occ = 0;
                for (int k = 0; k < K; ++k) {
                    const Vec3 Q = P + (T * kernel[k].x + B * kernel[k].y + n * kernel[k].z) * R + n * (0.03f * R);
                    float sx, sy, qz;
                    if (!cam.project(Q, sx, sy, qz)) continue;
                    const int ix = int(sx), iy = int(sy);
                    if (ix < 0 || iy < 0 || ix >= W || iy >= W) continue;
                    const float d = depth[size_t(iy) * size_t(W) + size_t(ix)];
                    if (d < qz - 0.02f * R) occ += smoothstepf(0, 1, R / std::max(1e-6f, std::fabs(depth[px] - d)));
                }
                raw[px] = 1 - occ / K;
            }
        });
        // Depth-aware 5x5 blur (removes the per-pixel rotation noise).
        parallelFor(size_t(W), threads, [&](size_t y, int) {
            for (size_t x = 0; x < size_t(W); ++x) {
                const size_t px = y * size_t(W) + x;
                if (triOf[px] == kNoTri) continue;
                float sum = 0, wsum = 0;
                for (int dy = -2; dy <= 2; ++dy)
                    for (int dx = -2; dx <= 2; ++dx) {
                        const int xx = int(x) + dx, yy = int(y) + dy;
                        if (xx < 0 || yy < 0 || xx >= W || yy >= W) continue;
                        const size_t q = size_t(yy) * size_t(W) + size_t(xx);
                        if (triOf[q] == kNoTri || std::fabs(depth[q] - depth[px]) > 0.3f * R) continue;
                        sum += raw[q];
                        wsum += 1;
                    }
                ao[px] = wsum > 0 ? sum / wsum : raw[px];
            }
        });
    }

    // Shading (linear), then box-filter down and gamma-encode.
    const int ss = std::max(1, opt.supersample);
    const int out = opt.size;
    std::vector<uint8_t> rgb(size_t(out) * size_t(out) * 3);
    const Vec3 steel{0.50f, 0.52f, 0.56f}, redTint{0.70f, 0.07f, 0.05f};
    auto shadeAt = [&](size_t x, size_t y) -> Vec3 {
        const size_t px = y * size_t(W) + x;
        if (triOf[px] == kNoTri) {
            const float g = 0.50f - 0.14f * float(y) / float(W);
            return {g, g, g * 1.02f};
        }
        const Vec3 n = nrm[px];
        const Vec3 P = cam.unproject(float(x) + 0.5f, float(y) + 0.5f, depth[px]);
        const Vec3 V = cam.toEye(P);
        float lit = 1;
        if (opt.shadows) {
            float sx, sy, sz;
            lc.project(P + n * (1.5f * texel), sx, sy, sz);
            int hits = 0;
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    const int ix = int(sx) + dx, iy = int(sy) + dy;
                    if (ix < 0 || iy < 0 || ix >= lc.W || iy >= lc.W) {
                        ++hits;
                        continue;
                    }
                    if (sz - 2 * texel <= smap[size_t(iy) * size_t(lc.W) + size_t(ix)]) ++hits;
                }
            lit = float(hits) / 9;
        }
        const float occ = ao[px];
        const float diff = std::max(0.0f, dot(n, L)) * lit;
        const float fill = std::max(0.0f, dot(n, F));
        const float sky = 0.55f + 0.45f * dot(n, cam.up);
        const Vec3 H = normalize(L + V);
        const float spec = std::pow(std::max(0.0f, dot(n, H)), 40.0f) * lit;
        const Vec3 albedo = red[triOf[px]] ? redTint : steel;
        Vec3 c = albedo * (1.05f * diff * (0.55f + 0.45f * occ) + 0.22f * fill * occ + 0.42f * sky * occ) +
                 Vec3{1, 1, 1} * (0.28f * spec * (0.5f + 0.5f * occ));
        if (back[px]) c = c * 0.5f;
        return c;
    };
    parallelFor(size_t(out), threads, [&](size_t oy, int) {
        for (size_t ox = 0; ox < size_t(out); ++ox) {
            Vec3 acc{0, 0, 0};
            for (int sy = 0; sy < ss; ++sy)
                for (int sx = 0; sx < ss; ++sx) acc += shadeAt(ox * size_t(ss) + size_t(sx), oy * size_t(ss) + size_t(sy));
            acc = acc * (1.0f / float(ss * ss));
            for (int ch = 0; ch < 3; ++ch) {
                const float v = std::pow(std::clamp(acc[ch], 0.0f, 1.0f), 1 / 2.2f);
                rgb[(oy * size_t(out) + ox) * 3 + size_t(ch)] = uint8_t(std::lround(v * 255));
            }
        }
    });
    if (stats) {
        stats->triangles = nt;
        stats->overhangTriangles = redCount;
        stats->aoRadius = R;
    }
    return rgb;
}

namespace {

uint32_t crc32(const uint8_t* d, size_t n, uint32_t crc = 0) {
    static uint32_t table[256];
    static bool init = false;
    if (!init) {
        for (uint32_t i = 0; i < 256; ++i) {
            uint32_t c = i;
            for (int k = 0; k < 8; ++k) c = c & 1 ? 0xedb88320u ^ (c >> 1) : c >> 1;
            table[i] = c;
        }
        init = true;
    }
    crc = ~crc;
    for (size_t i = 0; i < n; ++i) crc = table[(crc ^ d[i]) & 0xff] ^ (crc >> 8);
    return ~crc;
}

void put32(std::vector<uint8_t>& v, uint32_t x) {
    for (int s = 24; s >= 0; s -= 8) v.push_back(uint8_t(x >> s));
}

void chunk(std::FILE* f, const char* type, const std::vector<uint8_t>& data) {
    std::vector<uint8_t> buf;
    put32(buf, uint32_t(data.size()));
    buf.insert(buf.end(), type, type + 4);
    buf.insert(buf.end(), data.begin(), data.end());
    put32(buf, crc32(buf.data() + 4, buf.size() - 4));
    std::fwrite(buf.data(), 1, buf.size(), f);
}

}  // namespace

void writePng(const std::string& path, const uint8_t* rgb, int width, int height) {
    std::FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) throw std::runtime_error("cannot write " + path);
    static const uint8_t sig[8] = {0x89, 'P', 'N', 'G', 0x0d, 0x0a, 0x1a, 0x0a};
    std::fwrite(sig, 1, 8, f);
    std::vector<uint8_t> ihdr;
    put32(ihdr, uint32_t(width));
    put32(ihdr, uint32_t(height));
    ihdr.insert(ihdr.end(), {8, 2, 0, 0, 0});  // 8-bit RGB
    chunk(f, "IHDR", ihdr);
    // Raw scanlines (filter 0) in stored deflate blocks.
    std::vector<uint8_t> raw;
    raw.reserve(size_t(height) * (size_t(width) * 3 + 1));
    for (int y = 0; y < height; ++y) {
        raw.push_back(0);
        raw.insert(raw.end(), rgb + size_t(y) * size_t(width) * 3, rgb + size_t(y + 1) * size_t(width) * 3);
    }
    std::vector<uint8_t> z{0x78, 0x01};
    for (size_t pos = 0; pos < raw.size() || pos == 0;) {
        const size_t len = std::min<size_t>(65535, raw.size() - pos);
        const bool last = pos + len >= raw.size();
        z.push_back(last ? 1 : 0);
        z.push_back(uint8_t(len & 0xff));
        z.push_back(uint8_t(len >> 8));
        z.push_back(uint8_t(~len & 0xff));
        z.push_back(uint8_t((~len >> 8) & 0xff));
        z.insert(z.end(), raw.begin() + ptrdiff_t(pos), raw.begin() + ptrdiff_t(pos + len));
        pos += len;
        if (last) break;
    }
    uint32_t a = 1, b = 0;
    for (uint8_t c : raw) {
        a = (a + c) % 65521;
        b = (b + a) % 65521;
    }
    put32(z, (b << 16) | a);
    chunk(f, "IDAT", z);
    chunk(f, "IEND", {});
    std::fclose(f);
}

}  // namespace lat
