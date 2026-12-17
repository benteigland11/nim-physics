# Open Research Questions

Prioritized queue mapped onto the hourly 3:1 loop (`slot = cycle mod 4`; slots 0–2 research, slot 3 build).

## Done: Cycle 1 (Slot 1) — Symplectic integrators & rotational kinematics

Answered in `002-integrators-and-rotational-dynamics.md`; Build Slice 2 spec ready.

## Done: Cycle 2 (Slot 2) — Collision & broadphase architecture

Answered in `003-collision-and-broadphase.md`; Build Slice 3 spec ready.

## Done: Cycle 3 (Slot 3) — Build Slice 1

Implemented Layer 0 math (`src/nim_physics/math/{scalar,vec3,mat3,quat,transform,aabb,inertia}.nim`), verified all §10 invariants across float32/float64 under `--mm:arc` and `--mm:orc`, and extracted `universal-quat3d-nim` and `universal-aabb3d-nim` to Cartograph. Recorded in `004-slice1-build-results.md`.

## Done: Cycle 4 (Slot 0) — Rigid body storage & memory layout

Answered in `005-rigid-body-storage-and-memory-layout.md` (generational 64-bit handles, Box2D-v3-style 3-tier hot/cold split, Nim 2.4.4 ARC empirical benchmark showing Hot/Cold AoS beats both Fat AoS and full SoA).

## Next: Cycles 5–6 (Slots 1–2) — Research & Architecture

Pick from Backlog items 6–7 below (constraint solver SI/PGS vs TGS vs XPBD, determinism), then execute **Build Slice 2** (integrators & rotational dynamics, `002-integrators-and-rotational-dynamics.md`) on Cycle 7 (Slot 3).

## Backlog (later cycles)

6. **Constraint solver:** Sequential Impulses / PGS with warm starting (Catto GDC 2009; Jolt) vs TGS vs XPBD (Macklin et al. 2016) for unified rigid/joint/soft bodies.
7. **Determinism:** ordering rules, platform/compiler floating-point flags, replay tests (Jolt requires identical API call order).
8. **Soft bodies / fields layer.**

## Discovered in Cycle 0

- Existing `Vec3.normalize` overflows/underflows for extreme magnitudes and hides degenerate zero input — address in Slice 1 (note 001 §2.1).
- `epsilon` lives in `std/fenv`, not `std/math`, in Nim 2.4.4.
- Quaternion component order differs between engines (Jolt/Bullet/glam/glTF vector-first vs MuJoCo scalar-first) — relevant for any future MJCF import.

## Discovered in Cycle 1

- Build order: Slice 2 (integrators, rotation dynamics) depends on Slice 1 `Quat`/`Mat3`; cycle 3 builds Slice 1, cycle 7 should build Slice 2 unless collision (note 003) is judged more urgent.
- Yoshida4 takes negative substeps: define how it may interact with force fields that have state (springs with damping, contacts) — likely forbid outside conservative fields.
- Does `gmImplicitEuler` with 2–3 Newton iterations materially reduce the |L| loss seen with 1 iteration (0.727 after 100 s)? Measure in Slice 2.
- Splitting mode with external torques and contacts: Strang half-kicks around the free flow — confirm order 2 and interaction with the velocity-level constraint solver.
- Buss 2000 higher-order rotation integrators: worth comparing against splitting for scientific mode later.

## Discovered in Cycle 2

- Build Slice 1 (Cycle 3) Cartograph extraction: `cartograph notes --language nim --domain universal` requires pure `func`, `std/` imports, no `echo`/`quit`/FFI/globals, and generic naming with zero widget-to-widget dependencies — design Slice 1 math modules cleanly so a self-contained widget (e.g. `universal-quat3d-nim` or `universal-aabb3d-nim`) extracts cleanly.
- Convex-hull EPA horizon robustness in `float32`: evaluate whether promoting internal EPA polytope arithmetic to `float64` (even in `float32` worlds) eliminates coplanar horizon failures at negligible cost.
- Speculative contacts vs continuous collision detection (CCD / conservative advancement): decide when planning the constraint solver (Cycles 4–6).

## Discovered in Cycle 3 (Build Slice 1)

- Nim generic early-binding collision: when module name matches a constructor proc name (e.g. module `vec3` and `func vec3*`), calling `vec3[T](...)` inside a generic proc resolves to the module symbol (`void`). Always rely on argument type inference (`vec3(T(1), ...)`) in generic code.
- In `M-A6` (AABB surface area under translation), shifting thin random boxes by `|shift| >> extent` causes subtraction cancellation in `(max+s)-(min+s)` (~9u error). Broadphase code should store/update fat AABBs cleanly and avoid unnecessary origin shifts.

## Discovered in Cycle 4

- Nim 2.4.4 ARC/GCC 14.2.0 empirical result: full SoA (`seq[T]` per component) was 0.52x–0.82x slower than Fat AoS on both streaming integration and random PGS sweeps due to 4x cache-line fanout on random access and `seq` pointer aliasing; Hot/Cold Split AoS (`BodyState[T]` <= 64 B in f32) won every test (1.10x–2.18x over Fat AoS).
- Future SIMD belongs in graph-colored wide constraint batches (gather/solve/scatter into `Vec3W`), not global SoA body storage (Box2D v3 model).
- Cartograph extraction candidate for Layer 3: `universal-gen-arena-nim` (generic generational handle arena + dense swap-remove sparse set).
