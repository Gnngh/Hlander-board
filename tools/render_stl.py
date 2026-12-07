#!/usr/bin/env python3
"""Quick headless preview of a binary STL (point-splat z-buffer, numpy + Pillow).

usage: render_stl.py in.stl out.png [--az DEG] [--el DEG] [--size PX]
                     [--clip AXIS<VALUE | AXIS>VALUE]   e.g. --clip "z>18" removes z>18 (section view)
"""
import argparse
import numpy as np
from PIL import Image

ap = argparse.ArgumentParser()
ap.add_argument("stl"); ap.add_argument("png")
ap.add_argument("--az", type=float, default=35); ap.add_argument("--el", type=float, default=30)
ap.add_argument("--size", type=int, default=1100)
ap.add_argument("--clip", action="append", default=[])
a = ap.parse_args()

dt = np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("attr", "<u2")])
with open(a.stl, "rb") as f:
    f.seek(80); n = int(np.frombuffer(f.read(4), "<u4")[0])
    tris = np.frombuffer(f.read(n * 50), dtype=dt)["v"].astype(np.float32)

for c in a.clip:
    ax = "xyz".index(c[0]); val = float(c[2:])
    cen = tris[:, :, ax].mean(axis=1)
    tris = tris[cen <= val] if c[1] == ">" else tris[cen >= val]

nrm = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-12
cen = tris.mean(axis=1)

az, el = np.radians(a.az), np.radians(a.el)
# Camera basis (Z up world). View direction points from camera to target.
fwd = -np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
right = np.cross(fwd, [0, 0, 1]); right /= np.linalg.norm(right)
up = np.cross(right, fwd)
P = cen - cen.mean(axis=0)
x, y, depth = P @ right, P @ up, P @ fwd
W = a.size
span = max(x.max() - x.min(), y.max() - y.min()) * 1.08
px = ((x - (x.max() + x.min()) / 2) / span + 0.5) * (W - 1)
py = (0.5 - (y - (y.max() + y.min()) / 2) / span) * (W - 1)

light = -fwd * 0.55 + up * 0.6 + right * 0.35; light /= np.linalg.norm(light)
facing = nrm @ (-fwd)
shade = np.abs(nrm @ light) * 0.75 + 0.18
shade = np.where(facing < 0, shade * 0.55, shade)  # back faces (inside of cut) darker

img = np.full((W, W), 0.93, np.float32)
zb = np.full((W, W), np.inf, np.float32)
order = np.argsort(-depth)  # far first, near last: later writes win
for dx in (0, 1):
    for dy in (0, 1):
        ix = np.clip(px[order].astype(int) + dx, 0, W - 1)
        iy = np.clip(py[order].astype(int) + dy, 0, W - 1)
        d = depth[order]
        near = d < zb[iy, ix] + 1e-3
        img[iy[near], ix[near]] = shade[order][near]
        zb[iy[near], ix[near]] = np.minimum(zb[iy[near], ix[near]], d[near])
rgb = np.stack([img * 0.92, img * 0.95, img], axis=-1)
Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8)).save(a.png)
print(f"{a.png}: {len(tris)} triangles rendered")
