#!/usr/bin/env python3
# Writes seat.stl: a seat-like curved plate (test part for masking). Usage: python3 make_seat_plate.py
# Seat-like curved plate, 3 mm thick, finely triangulated (so it can be painted).
import numpy as np, struct
L, T = 120.0, 3.0
nu, nv = 120, 50
def width(x):  # wide at the back (x=0), narrow nose (x=L)
    t = x / L
    return 70 * (1 - t) ** 0.7 * (1 - 0.15 * t) + 26 * t
def surf(u, v, top):
    x = u * L
    y = v * width(x) / 2
    z = -0.012 * y * y + 0.0018 * (x - 70) ** 2 * (x > 70) + 6 * np.cos(np.pi * u) * 0.3
    return np.stack([x, y, z + (T if top else 0)], -1)
u = np.linspace(0, 1, nu + 1); v = np.linspace(-1, 1, nv + 1)
U, V = np.meshgrid(u, v, indexing="ij")
top, bot = surf(U, V, True), surf(U, V, False)
tris = []
def quad(a, b, c, d):  # CCW as seen from outside
    tris.append((a, b, c)); tris.append((a, c, d))
for i in range(nu):
    for j in range(nv):
        quad(top[i, j], top[i + 1, j], top[i + 1, j + 1], top[i, j + 1])
        quad(bot[i, j], bot[i, j + 1], bot[i + 1, j + 1], bot[i + 1, j])
# side walls
for i in range(nu):
    for j, s in ((0, -1), (nv, 1)):
        a, b = bot[i, j], bot[i + 1, j]; c, d = top[i + 1, j], top[i, j]
        quad(a, b, c, d) if s < 0 else quad(a, d, c, b)
for j in range(nv):
    for i, s in ((0, -1), (nu, 1)):
        a, b = bot[i, j], bot[i, j + 1]; c, d = top[i, j + 1], top[i, j]
        quad(a, d, c, b) if s < 0 else quad(a, b, c, d)
with open("seat.stl", "wb") as f:
    f.write(b"\0" * 80 + struct.pack("<I", len(tris)))
    for t in tris:
        f.write(struct.pack("<12fH", 0, 0, 0, *t[0], *t[1], *t[2], 0))
print(len(tris), "triangles")
