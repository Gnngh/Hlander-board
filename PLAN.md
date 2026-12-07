# Lattice Designer for Android — Project Plan

> Working name: **Latticer** (placeholder, rename anytime)
> Status: planning — no code yet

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
- Output STL / 3MF for the user's own slicer.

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
2. Orient       set build direction (Z-up on plate); drag/rotate gizmo
3. Region       Whole part | Shell + infill | Keep selected faces solid | Exposed lattice (no skin)
4. Lattice      visual gallery with live thumbnails
5. Tune         cell size · wall/strut thickness · shell thickness · grading · blend radius
6. Check        weight saved %, mass (316L / PA12), min feature, trapped powder, overhangs
7. Export       STL or 3MF → save / share sheet
```

- **Process preset** (316L or PA12) is chosen once per project. It sets
  minimum thickness, cell size and escape-hole defaults, and which checks are
  active.
- **Live preview:** the GPU raymarches the implicit model directly, so sliders
  update in real time. A mesh is only generated on export.
- **Touch UX:** one-finger orbit, two-finger pan/zoom, double-tap to focus.
  Large sliders that also accept typed values. Undo/redo.
- **Projects** are saved as a small file: the recipe as JSON plus a reference
  to the source part, so a design can be re-edited later.
- **Advanced mode (later):** the same recipe shown as an editable node graph.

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

**Priority 1 (MVP)**: sheet TPMS lattices. They are self-supporting enough
for metal, their channels are open so powder can escape, and they look great.
- Gyroid, Schwarz-Diamond, Schwarz-Primitive (P), Neovius, Lidinoid, Split-P
- Both forms: **sheet** (thin wall) and **network/skeletal** (solid on one side)

**Priority 2**: strut lattices that are safe to print in metal.
- BCC, vertex-centred octahedron, rotated cubic, Kelvin, "Diamond-strut"
- Horizontal struts are flagged in 316L mode. The "Auto-orient" option rotates
  the cell so no strut is flatter than the overhang limit.

**Priority 3**: decorative and organic options.
- Voronoi foam (seeded, with adjustable randomness)
- Surface "window" patterns: the shell is perforated by a lattice
- Hex/honeycomb extrusions along an axis

**Modifiers (apply to any lattice)**
- **Grading:** thickness or cell size varies by distance from the skin, along
  an axis, or radially around a point. Shown as a simple ramp editor.
- **Smooth blend:** filleted junction between the shell and the lattice.
- **Keep-solid regions:** selected faces, bolt holes or bosses offset into
  solid material.
- **Escape holes:** auto-suggested or placed manually.
- **Transform:** rotate, scale or stretch the lattice independently of the part.
- **Two-lattice transition:** morph between two lattice types across the part.

## 6. Architecture

```
┌────────── Android app (Kotlin + Jetpack Compose) ──────────┐
│ Recipe panel │ Vulkan viewport (SurfaceView) │ Stats/checks │
│ File picker / share sheet · Foreground export service       │
└──────────────────────────┬──────────────────────────────────┘
                           │ JNI (thin, coarse-grained API)
┌──────────────────────────┴──── core (C++20, no Android deps) ┐
│ io/      STL reader/writer, 3MF writer (streamed), STEP (OCCT)│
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
| Mesh simplification | meshoptimizer | MIT |
| 3MF zip container | miniz | MIT |
| Math | glm | MIT |
| Vulkan memory | VulkanMemoryAllocator | MIT |
| Shader build (build time only) | glslang / glslc | BSD/Apache |
| Tests | doctest | MIT |
| JSON (projects) | nlohmann/json | MIT |

## 7. Size and resolution reality check

| Case | Example | Grid spacing | Est. triangles | Est. 3MF size |
|---|---|---|---|---|
| Small | 10 mm part, 1.5 mm gyroid, 0.4 mm wall | 0.02–0.05 mm | 0.5–3 M | 10–60 MB |
| Medium | 100 mm bracket, 4 mm gyroid | 0.08 mm | 10–40 M | 0.2–0.8 GB |
| Large | 300×300×200 block, 6 mm gyroid | 0.1 mm | 300 M–1 B+ | 5–20 GB |

Mitigations for large parts:
- Adaptive simplification (flat areas get large triangles) cuts the count by
  roughly 3–10×.
- 3MF is compressed and much smaller than binary STL.
- Warn the user before export, and suggest larger cells or a coarser
  resolution when the estimate is too large.
- **Open question:** what input the user's slicer accepts. If it can take
  slices directly (CLI contours or a custom format), a direct-slice export would
  skip meshing entirely for huge parts. Planned for Milestone 5.

## 8. Repository layout

```
core/                 C++20 engine (portable)
  include/latticer/
  src/{io,sdf,field,eval,mesh,check,render}/
  shaders/            GLSL compute/frag → SPIR-V at build time
  tests/
cli/                  `latticer` command-line tool (Linux, for dev/testing)
android/              Gradle project: Kotlin/Compose app + JNI bridge
  app/src/main/cpp/   JNI glue, links core
samples/              test parts (STL/STEP) + reference recipes
docs/
.github/workflows/    CI: core tests on Linux, APK build artifact
PLAN.md
```

## 9. Milestones

### M1: Core engine and CLI (Linux)
- STL import, mesh→SDF (narrow band, winding-number sign handles imperfect STLs).
- Field IR: sheet/network gyroid + diamond, shell, intersect/union, smooth blend.
- CPU evaluator and chunked surface-nets mesher, writing streamed STL/3MF.
- Volume, mass and weight-saved stats; 316L/PA12 presets.
- CLI: `latticer part.stl --preset 316L --shell 1.0 --lattice gyroid:sheet --cell 5 --wall 0.45 -o out.3mf`
- **Done when:** test parts produce watertight, manifold output that opens in
  the user's slicer; unit tests pass in CI.

### M2: Android app v0.1
- Gradle/NDK project; core cross-compiled for arm64-v8a.
- Import through the file picker, recipe panel (Compose), Vulkan viewport with
  a live raymarched preview.
- Export in a foreground service with progress, then save or share.
- APK built by CI and sideloaded.
- **Done when:** the M1 pipeline runs on the 8 Gen 2 device with live preview
  above 30 fps on a medium part.

### M3: GPU evaluation and printability checks
- Vulkan compute evaluator, so export runs on the GPU (target ≥5× faster than
  CPU on device).
- Build-direction gizmo and overhang map (316L).
- Trapped-powder detection: flood-fill the empty space from outside and
  highlight closed pockets.
- Thickness heat map, and escape-hole suggestion/placement.
- **Done when:** a deliberately closed-cell design is flagged and fixed by the
  suggested holes.

### M4: More inputs and lattices
- STEP import via OCCT, including face selection for keep-solid regions.
- All Priority-1 TPMS types, grading ramp editor, lattice transforms.
- Priority-2 strut lattices with metal-safe auto-orientation.
- Project save/load, undo/redo, custom presets.

### M5: Big parts and polish
- Adaptive simplification, pre-export size/triangle estimate.
- Resumable export (a thermal-throttle or app-kill doesn't lose progress).
- Direct slice export, if the user's slicer supports it (see §7).

### M6: Decorative features and Advanced mode
- Voronoi, surface window patterns, two-lattice transitions.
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

1. Which file format does the user's slicer prefer: STL or 3MF? Would it accept
   direct slice/contour input for very large parts?
2. Phone or tablet for primary use? This affects UI layout density.
