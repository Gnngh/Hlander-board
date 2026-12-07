#include "latticer/distance_field.hpp"

#include <atomic>
#include <cmath>
#include <memory>

namespace lat {

void DistanceField::build(const Bvh& bvh, const DistanceFieldParams& params,
                          const ProgressFn& progress) {
    params_ = params;
    flags_.clear();
    data_.clear();
    coarse_.clear();
    const float h = params.voxel;
    const float W = h * kCells;  // brick size
    origin_ = params.domain.lo;
    const Vec3 size = params.domain.size();
    for (int a = 0; a < 3; ++a) dims_[a] = std::max(1, int(std::ceil(size[a] / W)));
    const size_t nb = size_t(dims_[0]) * dims_[1] * dims_[2];

    // 1. Mark bricks within `band` of any triangle.
    std::unique_ptr<std::atomic<uint8_t>[]> marks(new std::atomic<uint8_t>[nb]());
    const auto& tris = bvh.triangles();
    const TriMesh& mesh = bvh.mesh();
    const float halfDiag = W * 0.8660254f;
    const float reach = params.band + halfDiag;
    const size_t kTriBatch = 1024;
    parallelFor((tris.size() + kTriBatch - 1) / kTriBatch, params.threads, [&](size_t job, int) {
        const size_t end = std::min(tris.size(), (job + 1) * kTriBatch);
        for (size_t i = job * kTriBatch; i < end; ++i) {
            const auto& t = mesh.tris[tris[i]];
            const Vec3 a = mesh.verts[t[0]], b = mesh.verts[t[1]], c = mesh.verts[t[2]];
            Box3 tb;
            tb.expand(a); tb.expand(b); tb.expand(c);
            tb = tb.padded(params.band);
            int lo[3], hi[3];
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::max(0, int(std::floor((tb.lo[k] - origin_[k]) / W)));
                hi[k] = std::min(dims_[k] - 1, int(std::floor((tb.hi[k] - origin_[k]) / W)));
            }
            for (int z = lo[2]; z <= hi[2]; ++z)
                for (int y = lo[1]; y <= hi[1]; ++y)
                    for (int x = lo[0]; x <= hi[0]; ++x) {
                        size_t bi = brickIndex(x, y, z);
                        if (marks[bi].load(std::memory_order_relaxed)) continue;
                        Vec3 cen = origin_ + Vec3{(x + 0.5f) * W, (y + 0.5f) * W, (z + 0.5f) * W};
                        if (length2(closestPointOnTriangle(cen, a, b, c) - cen) <= reach * reach)
                            marks[bi].store(1, std::memory_order_relaxed);
                    }
        }
    });

    flags_.assign(nb, kOutside);
    std::vector<size_t> allocated;
    for (size_t i = 0; i < nb; ++i)
        if (marks[i].load()) {
            flags_[i] = int32_t(allocated.size());
            allocated.push_back(i);
        }
    data_.assign(allocated.size() * kNodes, params.band);

    // 2. Fill band bricks: unsigned distance from the BVH, sign from the winding number.
    //    Sign is propagated between neighbouring nodes when the segment between them cannot
    //    cross the surface (one end is farther than one voxel from it), so the winding number
    //    is only evaluated for a small fraction of nodes.
    const float band2 = params.band * params.band;
    std::atomic<size_t> done{0};
    parallelFor(allocated.size(), params.threads, [&](size_t slot, int) {
        const size_t bi = allocated[slot];
        const int bx = int(bi % dims_[0]), by = int((bi / dims_[0]) % dims_[1]),
                  bz = int(bi / (size_t(dims_[0]) * dims_[1]));
        float* out = &data_[slot * kNodes];
        float dist[kNodes];
        int8_t sign[kNodes];
        auto nodePos = [&](int i, int j, int k) {
            return origin_ + Vec3{float(bx * kCells + i) * h, float(by * kCells + j) * h,
                                  float(bz * kCells + k) * h};
        };
        for (int k = 0, n = 0; k < kSide; ++k)
            for (int j = 0; j < kSide; ++j)
                for (int i = 0; i < kSide; ++i, ++n) {
                    ClosestHit hit = bvh.closest(nodePos(i, j, k), band2);
                    dist[n] = hit.found() ? std::sqrt(hit.dist2) : params.band;
                    sign[n] = 0;
                }
        if (params.isSigned) {
            int queue[kNodes];
            const float thresh = h * 1.0001f;
            for (int seed = 0; seed < kNodes; ++seed) {
                if (sign[seed] != 0) continue;
                const int si = seed % kSide, sj = (seed / kSide) % kSide, sk = seed / (kSide * kSide);
                sign[seed] = bvh.windingNumber(nodePos(si, sj, sk)) > 0.5f ? -1 : 1;
                int head = 0, tail = 0;
                queue[tail++] = seed;
                while (head < tail) {
                    const int n = queue[head++];
                    const int i = n % kSide, j = (n / kSide) % kSide, k = n / (kSide * kSide);
                    const int nbrs[6][3] = {{i - 1, j, k}, {i + 1, j, k}, {i, j - 1, k},
                                            {i, j + 1, k}, {i, j, k - 1}, {i, j, k + 1}};
                    for (const auto& q : nbrs) {
                        if (q[0] < 0 || q[1] < 0 || q[2] < 0 || q[0] >= kSide || q[1] >= kSide ||
                            q[2] >= kSide)
                            continue;
                        const int m = (q[2] * kSide + q[1]) * kSide + q[0];
                        if (sign[m] != 0) continue;
                        if (dist[n] > thresh || dist[m] > thresh) {
                            sign[m] = sign[n];
                            queue[tail++] = m;
                        }
                    }
                }
            }
        }
        for (int n = 0; n < kNodes; ++n) out[n] = params.isSigned ? sign[n] * dist[n] : dist[n];
        size_t d = ++done;
        if (progress && (d % 256 == 0 || d == allocated.size()))
            progress("distance field", double(d) / double(allocated.size()));
    });

    // 3. Classify empty bricks: each connected region of empty bricks is entirely inside or
    //    entirely outside, so one winding-number query per region is enough.
    if (params.isSigned) {
        std::vector<uint8_t> visited(nb, 0);
        std::vector<size_t> stack;
        for (size_t start = 0; start < nb; ++start) {
            if (flags_[start] >= 0 || visited[start]) continue;
            const int sx = int(start % dims_[0]), sy = int((start / dims_[0]) % dims_[1]),
                      sz = int(start / (size_t(dims_[0]) * dims_[1]));
            const Vec3 c = origin_ + Vec3{(sx + 0.5f) * W, (sy + 0.5f) * W, (sz + 0.5f) * W};
            const int32_t flag = bvh.windingNumber(c) > 0.5f ? kInside : kOutside;
            stack.push_back(start);
            visited[start] = 1;
            while (!stack.empty()) {
                size_t cur = stack.back();
                stack.pop_back();
                flags_[cur] = flag;
                const int x = int(cur % dims_[0]), y = int((cur / dims_[0]) % dims_[1]),
                          z = int(cur / (size_t(dims_[0]) * dims_[1]));
                const int nbrs[6][3] = {{x - 1, y, z}, {x + 1, y, z}, {x, y - 1, z},
                                        {x, y + 1, z}, {x, y, z - 1}, {x, y, z + 1}};
                for (const auto& q : nbrs) {
                    if (q[0] < 0 || q[1] < 0 || q[2] < 0 || q[0] >= dims_[0] || q[1] >= dims_[1] ||
                        q[2] >= dims_[2])
                        continue;
                    size_t ni = brickIndex(q[0], q[1], q[2]);
                    if (flags_[ni] >= 0 || visited[ni]) continue;
                    visited[ni] = 1;
                    stack.push_back(ni);
                }
            }
        }
    }

    // 4. Optional coarse grid for long-range distances.
    if (params.coarseVoxel > 0) {
        coarseVoxel_ = params.coarseVoxel;
        coarseOrigin_ = params.domain.lo;
        for (int a = 0; a < 3; ++a) cdims_[a] = std::max(2, int(std::ceil(size[a] / coarseVoxel_)) + 1);
        coarse_.assign(size_t(cdims_[0]) * cdims_[1] * cdims_[2], 0.0f);
        std::atomic<int> slices{0};
        parallelFor(size_t(cdims_[2]), params.threads, [&](size_t k, int) {
            for (int j = 0; j < cdims_[1]; ++j)
                for (int i = 0; i < cdims_[0]; ++i) {
                    Vec3 p = coarseOrigin_ + Vec3{i * coarseVoxel_, j * coarseVoxel_, float(k) * coarseVoxel_};
                    ClosestHit hit = bvh.closest(p);
                    float d = hit.found() ? std::sqrt(hit.dist2) : 0.0f;
                    if (params.isSigned) {
                        bool inBand;
                        if (sampleFine(p, inBand) < 0) d = -d;
                    }
                    coarse_[(size_t(k) * cdims_[1] + j) * cdims_[0] + i] = d;
                }
            int s = ++slices;
            if (progress) progress("coarse distance grid", double(s) / cdims_[2]);
        });
    }
}

float DistanceField::sampleFine(const Vec3& p, bool& inBand) const {
    inBand = false;
    const float inv = 1.0f / params_.voxel;
    const Vec3 u = (p - origin_) * inv;
    if (!(u.x >= 0 && u.y >= 0 && u.z >= 0)) return params_.band;
    const int ix = int(u.x), iy = int(u.y), iz = int(u.z);
    const int bx = ix / kCells, by = iy / kCells, bz = iz / kCells;
    if (bx >= dims_[0] || by >= dims_[1] || bz >= dims_[2]) return params_.band;
    const int32_t flag = flags_[brickIndex(bx, by, bz)];
    if (flag == kOutside) return params_.band;
    if (flag == kInside) return -params_.band;
    inBand = true;
    const int lx = ix - bx * kCells, ly = iy - by * kCells, lz = iz - bz * kCells;
    const float fx = u.x - ix, fy = u.y - iy, fz = u.z - iz;
    const float* d = &data_[size_t(flag) * kNodes];
    auto at = [&](int i, int j, int k) { return d[((lz + k) * kSide + (ly + j)) * kSide + (lx + i)]; };
    const float c00 = at(0, 0, 0) + (at(1, 0, 0) - at(0, 0, 0)) * fx;
    const float c10 = at(0, 1, 0) + (at(1, 1, 0) - at(0, 1, 0)) * fx;
    const float c01 = at(0, 0, 1) + (at(1, 0, 1) - at(0, 0, 1)) * fx;
    const float c11 = at(0, 1, 1) + (at(1, 1, 1) - at(0, 1, 1)) * fx;
    const float c0 = c00 + (c10 - c00) * fy;
    const float c1 = c01 + (c11 - c01) * fy;
    return c0 + (c1 - c0) * fz;
}

float DistanceField::sampleCoarse(const Vec3& p) const {
    const float inv = 1.0f / coarseVoxel_;
    float u[3];
    int i0[3];
    float f[3];
    for (int a = 0; a < 3; ++a) {
        u[a] = clampf((p[a] - coarseOrigin_[a]) * inv, 0.0f, float(cdims_[a] - 1) - 1e-4f);
        i0[a] = int(u[a]);
        f[a] = u[a] - i0[a];
    }
    auto at = [&](int i, int j, int k) {
        return coarse_[(size_t(i0[2] + k) * cdims_[1] + (i0[1] + j)) * cdims_[0] + (i0[0] + i)];
    };
    const float c00 = at(0, 0, 0) + (at(1, 0, 0) - at(0, 0, 0)) * f[0];
    const float c10 = at(0, 1, 0) + (at(1, 1, 0) - at(0, 1, 0)) * f[0];
    const float c01 = at(0, 0, 1) + (at(1, 0, 1) - at(0, 0, 1)) * f[0];
    const float c11 = at(0, 1, 1) + (at(1, 1, 1) - at(0, 1, 1)) * f[0];
    const float c0 = c00 + (c10 - c00) * f[1];
    const float c1 = c01 + (c11 - c01) * f[1];
    return c0 + (c1 - c0) * f[2];
}

float DistanceField::sample(const Vec3& p) const {
    bool inBand;
    float v = sampleFine(p, inBand);
    if (!coarse_.empty() && std::fabs(v) >= params_.band * 0.999f) {
        // Beyond the band: continue smoothly with the coarse long-range distance.
        const float m = std::max(params_.band, std::fabs(sampleCoarse(p)));
        v = v < 0 ? -m : m;
    }
    return v;
}

bool DistanceField::boxOutside(const Box3& box) const {
    if (!params_.isSigned || flags_.empty()) return false;
    const float W = params_.voxel * kCells;
    int lo[3], hi[3];
    for (int a = 0; a < 3; ++a) {
        lo[a] = std::max(0, int(std::floor((box.lo[a] - origin_[a]) / W)));
        hi[a] = std::min(dims_[a] - 1, int(std::floor((box.hi[a] - origin_[a]) / W)));
        if (lo[a] > hi[a]) return true;  // box entirely outside the grid
    }
    for (int z = lo[2]; z <= hi[2]; ++z)
        for (int y = lo[1]; y <= hi[1]; ++y)
            for (int x = lo[0]; x <= hi[0]; ++x)
                if (flags_[brickIndex(x, y, z)] != kOutside) return false;
    return true;
}

}  // namespace lat
