# Lattice Designer for Android — Project Plan

> Working name: **Latticer** (placeholder, rename anytime)
> Status: M1 (core engine + CLI) done; M2 (lattice library + toning) in progress:
> strut lattices, overhang-safe mode and Voronoi/Delaunay lattices (support-free
> too: pointed arches, gothic cells) done

## 1. Vision

A personal Android app that turns STL/STEP parts into lightweight, good-looking
lattice parts for **metal LPBF (316L)** and **SLS (PA12)**.

**Simple by default, powerful underneath.** The user follows a short recipe
(import → region → lattice → tune → check → export). Under the hood an implicit
(signed-distance-field) engine makes every operation robust, so booleans never fail
and lattices never break the mesh.

### Goals
- Lightweighting and aesthetics (decorative / visible lattices).
- Instant visual feedback while tuning on a phone or tablet.
- Printability checks that matter for powder-bed processes: trapped powder,
  thin features and overhangs (metal).
- Handle parts from **10 mm** up to **300 × 300 × 200 mm**.
- Output **binary STL** for the user's own slicer (streamed to disk, any size).

### Non-goals (for now)
- FEA, load cases, stress-driven grading, topology optimization.
- Slicing and support generation (done in the user's own slicing software).
- Windows, Mac or Linux desktop app. The core builds on Linux only for
  development and testing.
- Play Store distribution (personal use, APK sideloaded).

## 2. Target hardware

| Device | SoC | GPU | API |
|---|---|---|---|
| Primary | Snapdragon 8 Elite | Adreno 830 | Vulkan 1.3 |
| Baseline | Snapdragon 8 Gen 2 | Adreno 740 | Vulkan 1.3 |

- **Form factor:** tablet first (large adaptive layout), phone supported
  (compact layout). The **S Pen is always available** and is a primary input.

- **ABI:** `arm64-v8a` only.
- **minSdk:** 33 (Android 13).
- **Vulkan 1.3** is required, and we optimise for Adreno only (no Mali or
  PowerVR workarounds). We can rely on 16-bit floats in shaders, subgroup
  operations and large storage buffers.
- **Thermals:** long exports throttle, so exports must be resumable/chunked and
  show progress. Run them as a foreground service so Android doesn't kill them.

## 3. User workflow (default "Recipe" mode)

```
1. Import       STL / STEP via Android file picker (or "Open with…")
2. Orient       build-direction arrow (which way is up on the printer) — set BEFORE generating
3. Region       Whole part | Shell + infill | Keep selected faces solid | Exposed lattice (no skin)
4. Lattice      visual gallery with live thumbnails
5. Tune         cell size · wall/strut thickness · shell thickness · grading · blend radius
6. Check        weight saved %, mass (316L / PA12), min feature, trapped powder, overhangs
7. Export       binary STL → save / share sheet
```

- **Build-direction arrow (gizmo):** a 3D arrow on the part shows "up" on the
  printer, with the build plate drawn under the part.
  - **Setting it:** drag the arrow with the S Pen (snaps to axes and to face
    normals), or long-press a face and pick *"this face on the plate"*.
  - **Live overhang overlay:** surfaces facing down flatter than the limit
    turn red, on the part and on the lattice preview, before anything is
    generated.
  - **Gallery reacts to it:** lattices that are support-free in the current
    direction get a ✔ badge and show their required stretch. A
    *"support-free only"* filter hides the rest.
  - **Optional *Auto-orient*:** suggests the direction with the least
    overhang area.
- **Process preset** (316L or PA12) is chosen once per project. It sets
  minimum thickness, cell size and escape-hole defaults, and which checks are
  active.
- **Live preview:** the GPU raymarches the implicit model directly, so sliders
  update in real time. A mesh is only generated on export.
- **Adaptive layout (Compose window size classes):**
  - *Tablet (expanded):* viewport centre, recipe panel docked on the right,
    stats and warnings strip at the bottom, paint tools in a floating palette.
  - *Phone (compact):* full-screen viewport, recipe in a bottom sheet,
    paint tools in a toolbar.
- **Touch UX:** finger = view (one-finger orbit, two-finger pan/zoom,
  double-tap to focus). Large sliders that also accept typed values. Undo/redo.
- **S Pen = paint** (see §3a). Pen and finger are told apart by tool type, so
  painting never moves the camera and palm rejection is automatic.
- **Projects** are saved as a small file: the recipe as JSON plus a reference
  to the source part, so a design can be re-edited later.
- **Advanced mode (later):** the same recipe shown as an editable node graph.

## 3a. S Pen surface painting

The user paints directly on the part with the S Pen to mark **surface regions**.
A painted region becomes a *source* that lattices can react to.

**Tools**
- **Brush:** paints triangles under the pen. Pressure sets brush radius;
  hovering shows a preview circle.
- **Eraser:** the pen's side button, or the eraser end on pens that have one.
- **Tap-fill:** tap a face to select the whole smooth face, growing across
  edges below an angle threshold. Ideal for STL faces from CAD.
- **Multiple named layers** (e.g. "Mount face", "Logo area"), each with a
  colour, so different regions can drive different effects.

**What a painted region can drive**

| Effect | Meaning |
|---|---|
| **Toning (density grading)** | Wall/strut thickness **and cell size** ramp with distance from the painted surface: dense and fine at the painted area, fading to open and light elsewhere. Example: paint the soles of a shoe and the Voronoi foam gets smaller, thicker cells there; paint half a ball and the lattice tones from dense to open across it |
| **Align pattern** | The lattice is oriented and phased to the painted surface: one axis follows its average normal and a cell boundary sits flush on it |
| **Solid pad** | Material within *N* mm of the painted surface stays solid (bolt faces, sealing faces, logo areas) |
| **Conformal radiate** *(later)* | Lattice layers follow the curved painted surface like onion skins (M6) |

In the core a painted region is just a set of triangle IDs. The engine turns
it into a distance field: a fine band near the surface plus a coarse grid for
long-range grading. The command-line tool emulates painting with selection
rules (normal cone, sphere, box, tap-fill from a seed point).

## 4. Process presets

| Parameter | 316L (LPBF) | PA12 (SLS) |
|---|---|---|
| Min wall (sheet lattice) | 0.40 mm | 0.80 mm |
| Min strut diameter | 0.50 mm | 1.00 mm |
| Min cell size (depowdering) | 2.5 mm | 3.5 mm |
| Default shell thickness | 1.0 mm | 1.5 mm |
| Escape hole min Ø | 1.5 mm | 4.0 mm |
| Overhang limit | 45° from plate | n/a (self-supporting) |
| Density for mass calc | 7.95 g/cm³ | 1.01 g/cm³ (printed) |
| Downskin thickness compensation | optional, +0.05 mm | off |

All values can be edited and saved as custom presets.

## 5. Lattice and feature catalogue

Goal: a **large** library, every entry available as a gallery thumbnail and
usable with every modifier (toning, painting, transforms, overhang guard).

**A. TPMS (sheet and network forms)**
- ✅ Gyroid, Schwarz-Diamond, Schwarz-Primitive (P), Neovius *(M1)*
- Lidinoid, Split-P, IWP (Schoen I-WP), FRD, Fischer-Koch S, double gyroid,
  Schwarz-D "skeletal", plus user-defined periodic formulas (Advanced)

**B. Strut (beam) lattices**
- Cubic, BCC, BCCz, FCC, FCCz, octet truss, Kelvin (truncated octahedron),
  diamond, rhombic dodecahedron, X-cross, pyramid/octahedron, re-entrant
  (auxetic), hexagonal prism, triangular prism
- Strut options: constant, tapered, or toned diameter; smooth node fillets

**C. Stochastic / organic**
- ✅ Voronoi foam: edges (struts, filleted nodes) or faces (cells) *(M2)*
- ✅ **Toned Voronoi:** seed density follows a field (painted region or skin
  depth). This is the shoe-sole look: small dense cells at the painted area,
  large open cells elsewhere *(M2)*
- ✅ Random struts (Delaunay), support-free capable *(M2)*
- ✅ Closing beams: the cell pattern traced on the surface *(M2)*
- ✅ **Support-free Voronoi** for a chosen build direction *(M2)*: the foam's
  flat edges become pointed arches and hanging nodes get struts; the cells grow
  pointed (gothic) roofs over vertical walls, so a perforated wall gets tall
  holes with pointed tops
- ✅ Voronoi lace over a whole part: graded from several painted spots, the
  pattern traced exactly on the surface, borders along sharp edges *(M2)*
- Voronoi toned along an axis or from a point; Voronoi on the surface only
  (skin perforation of a thick part)

**D. 2.5D / surface patterns**
- Honeycomb, triangle and square extrusions along an axis or a painted
  surface's normal
- Skin perforations ("windows"), scales and knurl textures from painted regions

**E. Conformal mapping (the cylinder example)**
- Cylindrical and spherical coordinate lattices: cells wrap around an axis or
  a point, so a tube gets complete cells around its circumference
- Painted-surface conformal: layers of cells follow a curved painted surface

### Modifiers (apply to any lattice)
- **Toning:** wall/strut thickness and cell size driven by a field: distance
  from a painted region, depth below the skin, along an axis, radial from a
  point. Shown as a simple ramp or curve editor.
  - Thickness toning: ✅ in M1
  - Cell-size toning for periodic lattices is done phase-correctly: blend
    between lattices at a few discrete sizes, or warp space with a
    smoothly-scaled coordinate map. Naive per-point frequency changes distort
    the pattern far from the origin.
  - Voronoi tones naturally through seed density.
- **Smooth blend:** filleted junction between the shell and the lattice. ✅
- **Keep-solid regions:** painted solid pads ✅, bolt holes and bosses.
- **Escape holes:** auto-suggested or placed manually.
- **Transform:** rotate ✅, shift ✅, scale or stretch the lattice independently
  of the part.
- **Two-lattice transition:** morph between two lattice types across the part.

### Overhang-safe mode (supportless 316L)

**Status:** done in the core: support-free transform, computed eligibility,
build-direction-aware lattices, overhang measurement, **layer-sweep support
analysis**, the **overhang guard** and support-free random lattices (Delaunay
struts, Voronoi foam with pointed arches, gothic Voronoi cells).
Remaining: the red overlay in the app.

Two gaps showed up when measuring real output, and both are now handled:
- **Ceilings:** in skin + infill mode, the skin's inner ceiling is flat and
  only touches beam tops (≈ the whole top face area is overhang).
- **Mid-air starts:** beams cut by the part boundary, node tips and island
  bottoms have nothing below them. A surface-angle check misses these, since
  they're local minima, not shallow surfaces.

**Layer-sweep support analysis.** Meshing runs in layers along the build
direction (the grid is aligned with the arrow, so every grid layer is a printer
layer). A solid point is *supported* if the layer below has material within the
overhang reach `h / tan(limit)`, tested at sub-voxel accuracy. This reports
shallow overhangs *and* islands, on the final geometry, as projected mm².

**Overhang guard** (on by default with *support-free*, `--guard` for any design).
Pass A sweeps bottom-up and gives every unsupported point a straight gusset to the
*highest material inside its downward cone* (slope = limit + 5°). "Landing points"
propagate up through the layers, so the cone finds a beam that is coming towards
the point a few layers down. Chasing the nearest beam per layer doesn't work: a
50° beam moves away exactly as fast as a 50° ramp can follow (the first version did
that and filled the whole cube). Pass B meshes design + gussets and re-checks every
layer. Gussets stay inside the part. Whatever is left is reported as *inside the
part* (should be ~0) or *on the part's outer surface*: that is the part's own
orientation, which the guard deliberately doesn't change.

Measured (316L, 45° limit, guard at 50°):

| Case | Unsupported before | Guard adds | Left after |
|---|---|---|---|
| 24 mm cube, skin + SF BCC 4 mm (ceiling) | 309 mm² | 280 mm³ (2.2 g, +6%) | 0 |
| 24 mm cube, skin + gyroid 5 mm, support-free | 513 mm² | 520 mm³ (4.1 g, +8%) | 0 |
| 24 mm cube, exposed SF BCC | 1.8 mm² | 9 mm³ | 0.1 mm² |
| 40 mm L bracket, skin + SF BCC, leg overhanging (−Y up) | 1053 mm² | 393 mm³ | 0 inside, 668 mm² outer surface (leg underside 672 mm²) |

Cost: about 2× field evaluation with the guard (two passes). Without the guard,
layered meshing is within ~20% of the chunked mesher, and the analysis comes for free.

Earlier normal-angle measurements, on an 18–24 mm cube (BCC, 6 mm cell, 0.8 mm beams):
- normal BCC (35° beams): 831 mm² overhang, 15% of the surface
- support-free BCC (stretched 1.69×, 50° beams): 36 mm², 0.9%, only tiny
  specks where beams meet under nodes
- support-free octet printed on its side (+X): 1.5% in its own direction,
  11× more if printed upright instead

A setting with a build direction and an angle limit (default **45°**). Any
surface facing downward at less than the limit from the plate is unprintable
without supports.

1. ✅ **Self-supporting lattice families.** A generic transform applies to
   any strut lattice:
   - Horizontal beams are removed.
   - The cell is stretched along the build direction until every beam is
     ≥ limit + 5° margin.
   - The result is kept only if it is still one connected 3D network.

   So eligibility is *computed*, not hand-labelled. At 45° the eligible ones
   are BCC, BCC-Z, diamond-strut and rhombic (1.69× stretch), and FCC, FCC-Z,
   octet and octahedron (1.19×). Not eligible: cubic (only pillars left) and
   Kelvin. Every new strut lattice added to the library is checked
   automatically. Random lattices have their own rules (below, Stochastic
   lattices): Delaunay keeps steep pairs, Voronoi foam turns flat edges into
   pointed arches, Voronoi cells grow pointed roofs.
2. ✅ **Overhang guard on any lattice** (above). This is what makes TPMS
   support-free: every TPMS surface has shallow down-facing patches somewhere,
   and the guard thickens them into ≥50° gussets. In the gallery TPMS shows as
   "support-free via guard".
3. ✅ **Verification.** Every export measures overhang area by surface angle and
   by layer support against the build direction (excluding plate contact), and
   the preview renderer paints violations red. Next: the same red overlay in the
   app's viewport (the layer check can feed it directly). The outer skin's own
   overhangs depend on part orientation, which the user sets with the
   build-direction gizmo.

## 5a. Reference looks → techniques

The user's reference images, and what the engine needs for each:

| Look | Technique | Milestone |
|---|---|---|
| **Bike seat**: painted area solid, rest perforated by Voronoi | *Mask* (paint → keep solid through the thickness) + Voronoi cell walls in the thin plate, cells shrinking toward the mask edge | ✅ M2 (solid pad + `voronoi-cells` + cell grading); solid rim M2 |
| **Shoe soles**: Voronoi foam, dense at the painted soles | Voronoi with **toned seed density** from the painted region | ✅ M2 |
| **Ball, perforated sheet** densifying toward one pole | TPMS sheet with cell-size + wall toning from a painted half | Wall ✅ M1, cell size M2 |
| **Ball, triangulated struts** (geodesic look) | *Surface mesh lattice*: remesh the surface into near-equal triangles, turn edges into beams (plus optional inner layers) | M2 |
| **Cone / cylinder** with full cells around and solid flanges | *Conformal* cylindrical lattice (cells wrap the axis) + masked flanges and bolt-hole rings | M2 |
| **Tray**: hex/Voronoi panels, solid rim and screw bosses | 2.5D honeycomb or Voronoi extrusion + masked rim + keep-solid rings around holes | M2 |
| **Dense strut block** | Unit-cell strut lattices (BCC, octet, …) | M2 |
| **"Closing open beams"** cube with a spherical cut | Beams clipped by the part are joined by new beams running *along the surface*, so there are no dangling strut ends | ✅ M2 for Voronoi; periodic struts M2 |

### Beam engine (M2 core)

Strut, Voronoi, surface-mesh and conformal lattices all come down to one thing:
a **graph of beams** (segments with radius at each end), turned into a
distance field.

**Status:** ✅ the engine and the Voronoi/Delaunay generators. Beams are exact
round cones (tapered, a radius per end), the two nearest beams are smooth-unioned
(node fillets), and a uniform grid with per-cell candidate lists answers queries
(exact near the beams, a lower bound farther away). The unit-cell lattices of
library B still use their analytic periodic field; moving them onto the engine
(for tapering and boundary closing) is next.

- **Generators:**
  - Unit-cell tiling for library B, optionally mapped through cylindrical or
    spherical coordinates.
  - 3D Voronoi from Poisson-disk seeds whose spacing follows a field
    (toning).
  - Surface remesh edges (geodesic ball).
- **Boundary closing:** beams are clipped at the part surface, and the clip
  points are connected along the surface (the Voronoi cell faces meet the
  surface along polylines). No dangling ends.
- **Field:** capsule/cone distance with a smooth union at the nodes (fillets),
  looked up through a BVH of beams. It plugs into the existing IR as a new op,
  so it combines with shells, masks, toning and the overhang guard.
- **Overhang filter:** beams flatter than the limit are removed or rerouted in
  overhang-safe mode.

### Stochastic lattices (M2) ✅

- **Seeds:** Poisson-disk sampling with a spatially varying spacing (the toning
  field), deterministic per `--seed`. Candidates that land outside the part don't
  use up the tries, so thin walls fill to the right density (a 3 mm plate gets
  101 seeds for a 100-cell target at 4 mm).
- **Cells:** each seed's cell is clipped by the bisector planes of its neighbours,
  in parallel, until no farther seed can cut it. Edges are identified by their seed
  triple and emitted once.
- **Mirrored seeds:** every seed within reach of the surface is mirrored across its
  nearest face and across the other faces it sits squarely over (box edges,
  corners, both sides of a thin wall). The cells then end exactly on the surface:
  in tests the interior cells tile a box to its exact volume, and every edge that
  reaches the surface meets an edge of the surface pattern. A seed, its mirror, a
  neighbour and the neighbour's mirror always lie on one circle, which makes every
  surface vertex degenerate; each mirror is pushed out by its own tiny amount
  (< 1 µm) to break the tie.
- **Closing beams** (`--close-beams`): the pattern is traced on the part's mesh
  itself (restricted Voronoi diagram): the mesh is refined to 0.3 × the smallest
  cell, each vertex labelled with its nearest seed, and a beam runs where labels
  change (equidistant points on mesh edges, three-seed junctions inside
  triangles), chained and simplified. The 3D diagram is then built *without*
  mirrors, so each edge the surface cuts runs on to a junction of the trace: no
  dangling ends on curved panels, no gaps in rods (a stiletto heel with mirrored
  seeds lost its middle and left stubs along a rim). Beams sit r under the
  surface. Sharp edges (faces meeting at > 30°, whole crease lines at least a
  cell long) get a border beam, so a net ending at a rim is closed like lace.
- **Seeds in rods:** growth stalls in features thinner than a cell, so a final
  pass on a fine jittered grid starts a seed wherever there is room; a seed thin
  in two directions (a rod) is not flattened onto a mid-surface (that lines
  seeds up on the axis and leaves only rings).
- **Thin walls:** a seed between two opposite faces closer than its cell size
  moves onto the mid-surface (crowded ones are thinned out), so the walls run
  square through the plate: mean wall tilt 0.016 vs. 0.158 without.
- **Voronoi cell walls** use a wall-distance field (distance to the nearest
  bisector plane, from per-grid-cell candidate lists), from the interior seeds.
- **Build frame:** seeds, mirrors and the diagram live in the build-direction
  frame with the height divided by the stretch ("Q space"), so the support-free
  variants follow the arrow (a cube built along +X gives the same foam, turned).
  Mirrors are reflections in Q space, so cells still end exactly on the surface.
- **Support-free Delaunay:** seeds are spread 1.5× taller in the build direction
  and only pairs at ≥ limit + 5° are kept; the guard covers the rest.
- **Support-free Voronoi foam:** cells 1.6× taller. Every edge flatter than
  limit + 5° becomes a **pointed arch**: two legs at exactly that angle meeting
  above it (closing beams whose arch would leave the part are dropped, so no
  flat bridges along a top face). Then, from the plate up, every node with no
  beam coming up into it gets a **support strut** down to the highest point of
  an already-built beam inside its downward cone, staying inside the part
  (or straight down to the plate). Nodes with nothing to stand on are left to
  the guard, and counted.
- **Support-free Voronoi cells (gothic cells):** the cells grow by a cone gauge
  instead of the Euclidean distance: t = max(h + k ρ, −h + ε ρ) (h along the
  build direction, ρ across, k = 2·tan(limit + 5°) + ε). Side by side, cells
  meet in vertical walls; a cell meets the one above it in a pointed roof at
  least limit + 5° steep. The wall field is (t_q − t_1) / |∇t_q − ∇t_1|, with
  each cone taken as the largest of four planes so the crease on a seed's axis is
  exact; tests check it against the definition over all seeds. Seeds on the
  mid-surface of a near-vertical thin wall measure ρ along the wall only, so the
  holes go straight through as prisms with gothic tops (slanted facets 5% of
  the hole sides, all marching-cubes bevels, vs. 23% with plain cones). Cells
  are 1.3× taller.

Measured:

| Case | Result |
|---|---|
| Sole block 60×24×12, PA12, cells 3 → 7 mm from the painted sole | 233 seeds; open 2.14 g, with closing beams 3.36 g; watertight |
| Full-size sole block 280×100×25, cells 4 → 8 mm, closing beams | 3,223 seeds, 38k beams in 0.2 s; 4.6 s total on 4 cores; 8.6 M triangles |
| Seat plate, `voronoi-cells`, painted pad solid, cells 4 → 10 mm | 198 seeds, 7.7 g of 18.9 g; watertight |
| 24 mm cube, exposed SF Delaunay, 316L | 0.6 mm² flagged by the layer check, guard leaves 0 inside |
| 24 mm cube, skin + SF Delaunay | ceiling 442 mm² → guard adds 4.4 g → 0 inside |
| 24 mm cube, exposed Voronoi foam, 316L, cell 5, beam 0.8 | normal: 310 mm² unsupported (layer check), 643 mm² below 45° |
| same, `--support-free` | 305 arches, 125 struts, 11 nodes left: 2.8 mm² unsupported, 36 mm² below 45°; guard adds 0.04 g → 0.1 mm² inside |
| 60×3×40 wall, `voronoi-cells` 7 mm, 316L | normal: 350 mm² unsupported; gothic cells: 2.5 mm², guard adds 0.01 g → 0 inside |
| 24 mm cube, `voronoi-cells` 6 mm (closed foam) | normal: 461 mm²; gothic cells: 6.3 mm² |

Cost: the gothic-cell wall field is ~3.5× slower per point than the Euclidean
one (more candidates and four planes per cone); a 316L shoe-holder lace meshes
in 6.8 s instead of 1.0 s on 4 cores. Tightening the candidate bound (it is
loose: 0.7× the radius still gives exact results) is the next speed-up.
On thin curved walls the foam variant leaves more nodes to the guard (struts
have little room inside a 3 mm wall); gothic cells suit perforated walls better.

### Masking (paint = keep solid)
- ✅ M1: `solid pad`. Material within *N* mm of the painted surface stays
  solid. Setting *N* ≥ the wall thickness masks straight through a thin part
  (seat demo).
- M2: *through-thickness mask* with crisp side walls. The paint label is
  projected across the thickness, and the volume is split by nearest-label,
  so the solid/lattice border runs perpendicular to the surface instead of
  rounding outward by *N*.
- M2: *rings around holes/bosses* (tray screw points) and a *solid rim* option.
- Painting granularity: big CAD triangles can't be half-painted, so the app
  subdivides the input locally to brush resolution before painting.

## 6. Architecture

```
┌────────── Android app (Kotlin + Jetpack Compose) ──────────┐
│ Recipe panel │ Vulkan viewport (SurfaceView) │ Stats/checks │
│ File picker / share sheet · Foreground export service       │
└──────────────────────────┬──────────────────────────────────┘
                           │ JNI (thin, coarse-grained API)
┌──────────────────────────┴──── core (C++20, no Android deps) ┐
│ io/      STL reader + streamed binary STL writer, STEP (OCCT)│
│ sdf/     mesh→SDF: BVH + generalized winding number sign,     │
│          narrow-band sparse brick grid (8³ bricks, fp16)      │
│ field/   field IR: nodes (TPMS, struts, booleans, blend,      │
│          offset, grading) → compact bytecode                  │
│ eval/    CPU evaluator (reference, tests) + Vulkan compute     │
│          evaluator (same bytecode, interpreter shader)        │
│ mesh/    chunked dual-contouring / surface nets, seam welding,│
│          per-chunk simplification (meshoptimizer)             │
│ check/   thickness map, trapped-powder flood fill, overhangs, │
│          volume/mass                                          │
│ render/  raymarch preview of the field + mesh preview          │
└───────────────────────────────────────────────────────────────┘
```

### Key design decisions

1. **The lattice is never voxelised.** It is evaluated analytically wherever
   it's needed. Only the *input part's* surface band is stored as a sparse grid.
   This keeps memory small even for 300 mm parts.
2. **One field description, two evaluators.** The recipe compiles to a small
   bytecode. The CPU interpreter is the reference used in tests. The GPU
   compute shader runs the same bytecode, so no shaders have to be compiled
   at runtime. We can switch to compiling SPIR-V per recipe later if profiling
   shows it's needed.
3. **Everything is streamed and chunked.** Meshing works one spatial chunk at a
   time (e.g. 64³ cells). Vertices are welded across chunk borders, and
   triangles are written straight to disk. Peak memory stays roughly constant
   regardless of part size.
4. **Resolution follows feature size.** By default the grid spacing is at most
   the minimum wall thickness ÷ 4, so thin walls can't disappear. The user sees
   the estimated triangle count and file size *before* exporting.
5. **The core is pure C++ with no Android dependencies.** It's built and
   unit-tested on Linux in CI; the CLI tool uses the same core.

### Libraries

| Purpose | Library | License |
|---|---|---|
| STEP import + tessellation | OpenCASCADE (OCCT) 7.8+ | LGPL 2.1 |
| Mesh simplification (M5) | meshoptimizer | MIT |
| Vulkan memory | VulkanMemoryAllocator | MIT |
| Shader build (build time only) | glslang / glslc | BSD/Apache |
| JSON (projects, M4) | nlohmann/json | MIT |

M1 core has **zero external dependencies** (own math, STL I/O, BVH, test harness).

## 7. Size and resolution reality check

| Case | Example | Grid spacing | Est. triangles | Est. STL size |
|---|---|---|---|---|
| Small | 10 mm part, 1.5 mm gyroid, 0.4 mm wall | 0.02–0.05 mm | 0.5–3 M | 25–150 MB |
| Medium | 100 mm bracket, 4 mm gyroid | 0.08 mm | 10–40 M | 0.5–2 GB |
| Large | 300×300×200 block, 6 mm gyroid | 0.1 mm | 300 M–1 B+ | 15–50 GB (simplify!) |

Mitigations for large parts:
- Adaptive simplification (flat areas get large triangles) cuts the count by
  roughly 3–10×.
- Warn the user before export, and suggest larger cells or a coarser
  resolution when the estimate is too large.
- Binary STL tops out at about 4.29 billion triangles. That's enough, but the
  file gets huge, so simplification matters most for large parts.

## 8. Repository layout

```
core/                 C++20 engine (portable, no dependencies)
  include/latticer/   math, mesh, stl, bvh, distance_field, field, mesher,
                      paint, recipe, pipeline
  src/
  shaders/            (M4) GLSL compute/frag → SPIR-V at build time
  tests/
cli/                  `latticer` command-line tool (Linux, for dev/testing)
android/              Gradle project: Kotlin/Compose app + JNI bridge
  app/src/main/cpp/   JNI glue, links core
samples/              test parts (STL/STEP) + reference recipes
tools/                render_stl.py (quick point-splat previews; `latticer render` is the real one)
docs/
.github/workflows/    CI: core tests on Linux, APK build artifact
PLAN.md
```

## 9. Milestones

### M1: Core engine and CLI (Linux) ✅
- STL import, mesh→SDF (sparse narrow band + coarse long-range grid;
  winding-number sign handles imperfect STLs).
- Field IR (bytecode) + CPU evaluator: gyroid, diamond, Schwarz-P, Neovius in
  sheet/network form. Distance estimate is Newton-refined, so walls are
  accurate to ~1%.
- Shell + infill, exposed lattice, smooth blend; chunked, watertight
  marching-cubes mesher (crack-free generated table), streamed binary STL.
- Painted regions: selection rules (normal cone, tap-fill seed, sphere brush,
  box) → distance field → thickness toning, lattice alignment, solid pad.
- Volume, mass, weight-saved stats; 316L/PA12 presets; printability warnings;
  JSON report; preview renderer (`tools/render_stl.py`, now `latticer render`:
  rasterizer with ambient occlusion and shadows).
- 21 unit/integration tests (watertightness, seams, volumes, grading, paint).
  45 by now, with support analysis, guard, beams, Voronoi, support-free
  Voronoi and the surface trace.

### M2: Lattice library and toning (core + CLI)
- Beam engine (§5a): ✅ beam graph → distance field with node fillets, tapered
  and toned diameters; ✅ boundary closing for Voronoi. Next: library B on the
  engine, closing open beams for periodic struts.
- Surface-mesh lattices (geodesic ball) and through-thickness masks, hole rings,
  solid rim.
- ✅ Voronoi foam (struts and cells) and Delaunay struts with **toned seed
  density**, mirrored-seed boundary conformity, closing beams, thin-plate
  perforation, support-free Delaunay, support-free Voronoi foam (pointed
  arches + struts) and gothic Voronoi cells, all in the build frame.
- **Cell-size toning** for TPMS and struts (phase-correct).
- More TPMS (library A), conformal cylindrical and spherical mapping (E).
- **Overhang-safe mode:** ✅ build direction, support-free transform and
  computed eligibility, 10 strut lattices, overhang measurement, layer-sweep
  support analysis, overhang guard (ceilings, TPMS, islands), support-free
  random lattices (Delaunay, Voronoi foam, Voronoi cells).
- Mesh simplification (meshoptimizer) on export: thin-walled lattices produce
  very large STLs (a 60 mm bracket ≈ 900 MB raw).

### M3: Android app v0.1
- Gradle/NDK project; core cross-compiled for arm64-v8a.
- Import through the file picker, adaptive layout (tablet and phone), recipe
  panel (Compose), lattice gallery, Vulkan viewport with a live raymarched
  preview.
- S Pen painting: brush, eraser, tap-fill, layers, wired to the core's
  painted-region effects.
- Export in a foreground service with progress, then save or share.
- APK built by CI and sideloaded.
- **Done when:** the pipeline runs on the 8 Gen 2 device with live preview
  above 30 fps on a medium part.

### M4: GPU evaluation and printability checks
- Vulkan compute evaluator, so export runs on the GPU (target ≥5× faster than
  CPU on device).
- Build-direction gizmo, overhang map in the viewport.
- Trapped-powder detection: flood-fill the empty space from outside and
  highlight closed pockets.
- Thickness heat map, and escape-hole suggestion/placement.

### M5: Inputs, projects, big parts
- STEP import via OCCT, including face selection.
- Project save/load, undo/redo, custom presets.
- Resumable export (a thermal-throttle or app-kill doesn't lose progress).

### M6: Advanced
- Two-lattice transitions, painted-surface conformal lattices, skin textures.
- Node-graph Advanced mode on top of the same field IR.

## 10. Development workflow

- Develop the core in the cloud dev environment and test it on Linux.
- CI (GitHub Actions) runs core unit tests, the CLI golden tests and the
  Android APK build, and uploads the APK as an artifact.
- The user downloads the APK and sideloads it onto the 8 Gen 2 or 8 Elite
  device for real-device testing and feedback.
- **Golden tests:** sample parts + recipes → check watertightness, volume
  within tolerance, and min thickness ≥ preset.

## 11. Risks

| Risk | Mitigation |
|---|---|
| OCCT Android build is heavy (size, build time) | Build static once in CI and cache; STEP lands in M4, not on the critical path |
| Huge meshes (GB-scale) | Streaming, simplification, size warnings, direct-slice option |
| Thermal throttling and Android killing long jobs | Foreground service, chunk checkpoints, progress UI |
| Bad input STLs (holes, flipped faces) | Generalized winding number for inside/outside; repair report |
| Thin walls lost at coarse resolution | Grid spacing tied to min feature; thickness check before export |
| Adreno driver quirks | Keep the CPU reference evaluator and compare GPU output against it in debug builds |

## 12. Open questions

- ~~Output format~~ → binary STL.
- ~~Phone or tablet~~ → tablet first, phone supported, S Pen always available.
- Cell-size toning approach for periodic lattices (blend vs. warp): prototype
  both in M2 and choose by look and accuracy.
