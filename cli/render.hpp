#pragma once
// Software preview renderer for STL parts (`latticer render`): a z-buffer rasterizer with
// smooth normals, screen-space ambient occlusion and a shadow map, supersampled. Meant for
// checking fine lattices (struts and cavities read through occlusion and shadows), not for
// photorealism. CPU only, no dependencies; writes PNG.

#include <cstdint>
#include <string>
#include <vector>

#include "latticer/math.hpp"
#include "latticer/mesh.hpp"

namespace lat {

struct RenderClip {
    int axis = 2;          // 0 = x, 1 = y, 2 = z
    bool dropAbove = true; // drop triangles whose centroid is above (true) / below (false) value
    float value = 0;
};

struct RenderOptions {
    int size = 1200;         // output width = height (px)
    int supersample = 2;     // rendered at size * supersample, box-filtered down
    float azimuthDeg = 35;   // camera direction around +Z (0 = looking from +X)
    float elevationDeg = 25; // camera height above the XY plane
    float fovDeg = 0;        // 0 = orthographic, else perspective with this vertical field of view
    float zoom = 1;          // >1 = closer
    bool hasTarget = false;  // view centre (default: centre of the visible part)
    Vec3 target{0, 0, 0};
    std::vector<RenderClip> clips;
    float aoRadius = -1;     // ambient-occlusion radius (mm); <0 = auto, 0 = off
    bool shadows = true;
    bool overhang = false;   // tint faces that face the plate flatter than overhangDeg red
    Vec3 overhangUp{0, 0, 1};
    float overhangDeg = 45;
    int threads = 0;
};

struct RenderStats {
    size_t triangles = 0;          // after clipping
    size_t overhangTriangles = 0;
    float aoRadius = 0;
};

// Renders the soup (consumed: it is clipped in place). Returns size * size RGB8 pixels.
std::vector<uint8_t> renderSoup(TriangleSoup soup, const RenderOptions& opt, RenderStats* stats = nullptr);

// Minimal PNG writer (RGB8, stored deflate: large files, no dependencies).
void writePng(const std::string& path, const uint8_t* rgb, int width, int height);

}  // namespace lat
