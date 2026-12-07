# Latticer (working name)

A simple-but-powerful lattice designer for **SLS (PA12)** and **metal LPBF (316L)**,
headed for Android tablets with S Pen. See [PLAN.md](PLAN.md) for the full plan.

**Status:** M1 done: the core engine + command-line tool (Linux). M2 (lattice library) in
progress: strut lattices, support-free mode with the overhang guard, and random
(Voronoi/Delaunay) lattices, support-free too, are in. The Android app comes in M3.

## Build and test

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/core/tests/latticer_tests
```

## Try it

```sh
B=./build/cli/latticer
$B gen bracket 60 -o bracket.stl

# 316L bracket: 1 mm skin, gyroid infill. The front face is "painted"
# (tap-fill at a point), kept solid 1.5 mm deep, and the walls tone from
# 1.0 mm at that face down to 0.45 mm over 15 mm.
$B run bracket.stl -o bracket_lattice.stl --preset 316L --cell 5 --wall 0.45 \
   --paint seed:30,0,18 --solid-pad 1.5 --grade paint:1.0:0.45:15

$B info bracket_lattice.stl          # watertight check, volume, size
$B render bracket_lattice.stl -o preview.png --clip "z>18"   # section preview
```

`latticer render` is a CPU preview renderer (z-buffer, smooth normals, ambient occlusion and
a shadow map, supersampled; a few seconds for millions of triangles), so fine struts and the
cavities between them read properly. `--fov 30 --zoom 3 --target X,Y,Z` gives perspective
close-ups, `--clip "x<0"` cuts a side away, `--overhang 0,0,1:45` tints overhangs red.

Support-free lattices for metal, for a chosen print direction:

```sh
$B lattices                                   # gallery + which are support-free at 45 deg
$B run part.stl -o out.stl --lattice bcc --cell 6 --wall 0.8 --support-free --build-dir 0,0,1
$B run part.stl -o out.stl --lattice gyroid --support-free      # TPMS: via the overhang guard
$B run part.stl -o out.stl --lattice octet --guard              # guard without the transform
$B render out.stl -o check.png --overhang 0,0,1:45   # overhangs in red
```

With an overhang limit set (316L: 45°), meshing runs in build-direction layers and every
run reports how much of the design has nothing within 45° below it, layer by layer. That
catches flat ceilings *and* mid-air starts (islands, node tips). The **overhang guard**
(`--guard`, on with `--support-free`) grows straight gussets at limit + 5° from each
unsupported point to the highest material in its cone below. It stays inside the part
and re-checks the result:

```
Support   layer check: 308.7 mm2 of the design has nothing within 45 deg below it
Guard     added 279.6 mm3 (2.22 g); still unsupported: 0.0 mm2 inside the part, 0.0 mm2 on its outer surface
```

Anything left "on its outer surface" is the part's own overhang: change the build direction.

![Normal BCC vs support-free BCC, overhangs in red](docs/renders/bcc_support_free.png)

![Skin ceiling seen from below, without and with the overhang guard](docs/renders/ceiling_guard.png)

Random lattices: Voronoi foam (`voronoi`), Voronoi cell walls (`voronoi-cells`) and
random struts (`delaunay`). Cell size can be toned from the paint or the skin
(`--cell-grade`), like wall thickness:

```sh
# Shoe sole: 3 mm cells at the painted sole, 7 mm cells 10 mm up; beams cut by the
# surface are joined by beams running along it (--close-beams), no dangling ends.
$B run sole.stl -o sole_foam.stl --preset PA12 --mode lattice --lattice voronoi --wall 1.0 \
   --paint normal:0,0,-1 --cell-grade paint:3:7:10 --close-beams

# Bike seat: a thin plate perforated by Voronoi cells, the painted pad solid, cells
# shrinking toward it.
$B run seat.stl -o seat_vc.stl --preset PA12 --mode lattice --lattice voronoi-cells \
   --wall 1.4 --paint sphere:35,0,4:22 --solid-pad 0.5 --cell-grade paint:4:10:25

# Support-free random struts for 316L: only steep pairs are kept, the guard does the rest.
$B run part.stl -o out.stl --lattice delaunay --cell 5 --support-free

# Support-free Voronoi foam: flat edges become pointed arches (both legs at 50 deg),
# nodes with nothing under them get a strut down to the beam below.
$B run part.stl -o out.stl --mode lattice --lattice voronoi --cell 5 --wall 0.8 --support-free

# Support-free Voronoi cells: gothic cells (vertical walls, pointed roofs), so a
# perforated wall gets tall holes with pointed tops that build without supports.
$B run wall.stl -o out.stl --mode lattice --lattice voronoi-cells --cell 7 --wall 1.0 --support-free
```

Seeds near the surface are mirrored across it, so the cells end exactly on the part's
faces and beams end *on* the surface. In walls thinner than a cell the seeds sit on the
mid-surface, so the holes go straight through (not in rods, which would leave only rings).
`--seed N` gives another random layout.

`--close-beams` traces the cell pattern on the part's surface itself: the mesh is refined
and a beam runs wherever the nearest seed changes (the restricted Voronoi diagram), so the
net follows curved panels, thin walls and rods exactly, and every edge the surface cuts
ends on a junction of it: no dangling ends, no gaps. Sharp edges of the part (faces meeting
at more than 30°, `--crease DEG`) get a border beam, so a net ending at a rim is closed
like lace. Toned from several painted spots, this gives an organic graded net over a whole
part:

```sh
# Voronoi lace over the whole part: 2.6 mm cells at two painted spots, 6 mm away from them.
$B run bracket.stl -o lace.stl --mode lattice --lattice voronoi --close-beams --cell 6 \
   --wall 0.9 --paint sphere:0,0,0:12 --paint sphere:60,30,20:12 \
   --cell-grade paint:2.6:6:18 --grade paint:0.6:0.9:18
$B render lace.stl -o lace.png --az 35 --el 28 --fov 28
```

![Graded Voronoi lace with borders along the sharp edges](docs/renders/voronoi_lace.png)

![Graded Voronoi sole: open, and with closing beams (below, above)](docs/renders/voronoi_sole.png)

![Perforated seat with solid pad, Voronoi plate, support-free Delaunay struts](docs/renders/voronoi_plate_delaunay.png)

Support-free Voronoi in 316L (overhangs below 45° in red; "unsupported" is the layer
check, before the guard):

![Voronoi foam: normal vs support-free (pointed arches + struts)](docs/renders/voronoi_support_free.png)

![Voronoi cells in a 3 mm wall: normal vs gothic cells, straight through the wall](docs/renders/voronoi_cells_gothic.png)

Run `latticer help` for all options: lattice types (`gyroid`, `diamond`, `schwarzp`,
`neovius`; `:sheet` or `:network`; strut lattices; `voronoi`, `voronoi-cells`,
`delaunay`), modes (`shell`, `lattice`, `solid`), toning, painting rules, resolution,
JSON report.

| Section of a toned gyroid bracket | Ball toned from a painted half | Seat-like plate: painted strip masked solid |
|---|---|---|
| ![](docs/renders/bracket_section.png) | ![](docs/renders/ball_toned.png) | ![](docs/renders/seat_masked.png) |
