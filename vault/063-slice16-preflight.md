# 063 — Build Slice 16 Pre-Flight Specification: Unified 4-Paradigm Multi-Physics, Central Boundary Viscosity, Akinci Surface Tension/Adhesion & Zero-Alloc Solvers

- **Cycle:** 62 (Slot 2 — Build Slice 16 Pre-Flight Spec)
- **Date:** 2026-12-18
- **Verification Prototype:** `vault/prototypes/slice16_preflight_verify.nim`
- **Compiler / Runtime Verified:** Nim 2.4.4 (Linux amd64), `-d:release --threads:on -d:nimAllocStats --passC:"-ffp-contract=off"` across both `--mm:arc` and `--mm:orc`, and both `float32` and `float64`.

---

## 1. Scope & File-by-File Implementation Plan (Cycle 63 — Build Slice 16)

Build Slice 16 unifies all four 3D physics paradigms (Layer 3 Rigid Bodies, Layer 3 Featherstone Articulations, Layer 5 Soft Bodies, Layer 6 XPBD-PBF Fluids) into a single zero-allocation, bitwise-deterministic orchestrator while adding central hydrodynamic boundary viscosity, opt-in Akinci (2013) surface tension/adhesion, direct Rigid–Articulation 2-way narrowphase contact, zero-allocation Articulation RK4 & Rigid–Soft coupling, and a large-scale turbulent Morton Z-order benchmark.

| File | Action | Key Additions / Changes |
|---|---|---|
| `src/nim_physics/dynamics/articulation.nim` | **Modify** | Add `ArtRk4Scratch[T]`, `ensureRk4Scratch`, `stepArticulationRk4ZeroAlloc` (bitwise-exact vs `stepArticulationRk4`, `0.00 allocs/step`). |
| `src/nim_physics/soft/coupling.nim` | **Modify** | Add `SoftRigidScratch[T]` + `stepSoftWithWorldZeroAlloc` (eliminates 6 per-step seq allocations; `stepSoftWithWorld` stays backward-compatible). |
| `src/nim_physics/fluid/kernels.nim` | **Modify** | Add Akinci (2013) `evalCohesionC[T](r, h)` and `evalAdhesionA[T](r, h)`. |
| `src/nim_physics/fluid/multiphysics_world.nim` | **Create** | `MultiPhysicsConfig[T]`, `MultiPhysicsCoupler[T]`, `registerRigid`/`registerSoft`/`registerArt`, unified tagged dynamic-boundary SoA + additive Schur-complement $S_i$, central Monaghan–Cleary boundary viscosity, opt-in Akinci (2013) cohesion/curvature & adhesion, direct Rigid–Articulation narrowphase ($K_L$ + PGS), `stepMultiPhysics`, `stepMultiPhysicsParallel`, `multiPhysicsStateHash`. |
| `src/nim_physics.nim` | **Modify** | Import & re-export `./nim_physics/fluid/multiphysics_world`. |
| `tests/test_slice16_multiphysics_world.nim` | **Create** | Full verification suite for `RK4-Z1`, `HYD-1..4`, `MPW-1..8` across `float32` & `float64` (and `-d:nimAllocStats` zero-alloc assertions). |
| `benchmarks/bench_suite.nim` | **Modify** | Add `pbf_morton_mixed_16k` (and optional `--scene=pbf_morton_mixed_32k`) turbulent/shuffled Morton Z-order cache-locality benchmark (`morton=0` vs `morton=16`). |

---

## 2. Frozen Public API Specifications

### 2.1 `src/nim_physics/dynamics/articulation.nim`
```nim
type
  ArtRk4Scratch*[T: SomeFloat] = object
    q0*, dq0*: seq[T]
    k1q*, k1v*, k2q*, k2v*, k3q*, k3v*, k4q*, k4v*: seq[T]

proc ensureRk4Scratch*[T: SomeFloat](s: var ArtRk4Scratch[T]; nQ, nV: int)

proc stepArticulationRk4ZeroAlloc*[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
  dt: T;
  scratch: var ArtRk4Scratch[T];
)
```
- **Invariant:** Bitwise-identical to `stepArticulationRk4` (`maxDiff == 0.000e+00`), `0.00 allocs/step` on both ARC & ORC.

### 2.2 `src/nim_physics/soft/coupling.nim`
```nim
type
  SoftRigidScratch*[T: SomeFloat] = object
    candIds*: seq[int32]
    rigids*: seq[RigidSnap[T]]
    penAccum*: seq[T]
    penNormal*: seq[Vec3[T]]
    penMu*: seq[T]
    touchedRigid*: seq[int32]

proc stepSoftWithWorldZeroAlloc*[T: SomeFloat](
  sb: var SoftBody[T];
  w: var PhysicsWorld[T];
  dt: T;
  scratch: var SoftRigidScratch[T];
  gravity: Vec3[T] = defaultEarthGravity[T]();
  cfg: SoftSolverConfig[T] = defaultSoftSolverConfig[T]();
  restitution: T = T(0.1);
)
```
- `stepSoftWithWorld` delegates to `stepSoftWithWorldZeroAlloc` with a local scratch so existing callers remain 100% source- and behavior-compatible.

### 2.3 `src/nim_physics/fluid/kernels.nim`
```nim
func evalCohesionC*[T: SomeFloat](r, h: T): T {.inline.}
  ## Akinci, Akinci & Teschner (2013) Eq. (1) 3D spline cohesion kernel C(r, h).
  ## Returns 0 for r <= 0 or r >= h.

func evalAdhesionA*[T: SomeFloat](r, h: T): T {.inline.}
  ## Akinci, Akinci & Teschner (2013) Eq. (7) 3D fluid-solid adhesion kernel A(r, h).
  ## Non-zero on (h/2, h); returns 0 otherwise.
```

### 2.4 `src/nim_physics/fluid/multiphysics_world.nim`
```nim
const
  MpKindRigid* = 0'u8
  MpKindSoft*  = 1'u8
  MpKindArt*   = 2'u8

type
  MultiPhysicsConfig*[T: SomeFloat] = object
    boundaryViscosity*: T             ## Central Monaghan-Cleary fluid-solid viscosity nu_b >= 0 (default 0)
    surfaceTensionGamma*: T           ## Opt-in Akinci (2013) cohesion/curvature gamma >= 0 (default 0)
    useSurfaceCurvature*: bool        ## Include surface-normal curvature term when gamma > 0 (default true)
    adhesionBeta*: T                  ## Opt-in Akinci (2013) fluid-solid adhesion beta >= 0 (default 0)
    enableRigidSoftContact*: bool     ## Default true (via stepSoftWithWorldZeroAlloc)
    enableRigidArtContact*: bool      ## Default true (collideShapes + Featherstone K_L + PGS)
    rigidArtPgsIters*: int            ## Default 4
    rigidArtBaumgarte*: T             ## Default 0.2
    rigidArtSlop*: T                  ## Default 0.001
    useArtRk4*: bool                  ## Default true (via stepArticulationRk4ZeroAlloc)

  MultiPhysicsCoupler*[T: SomeFloat] = object
    cfg*: MultiPhysicsConfig[T]
    rigidBinds*: seq[FluidRigidBinding[T]]
    softBinds*: seq[SoftFluidBinding[T]]
    artBinds*: seq[ArtFluidBinding[T]]
    # ... internal pre-sized scratch (tagged db* SoA, views, K_diag/K_full, ArtRk4Scratch, SoftRigidScratch, raContacts)

proc defaultMultiPhysicsConfig*[T: SomeFloat](): MultiPhysicsConfig[T]
proc initMultiPhysicsCoupler*[T: SomeFloat](
  cfg: MultiPhysicsConfig[T] = defaultMultiPhysicsConfig[T]()
): MultiPhysicsCoupler[T]

proc registerRigid*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; w: PhysicsWorld[T]; f: PbfFluidSystem[T];
  h: BodyHandle; insetHalfSpacing: bool = true;
)
proc registerSoft*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; sb: SoftBody[T]; f: PbfFluidSystem[T];
  sampleKind: SoftSampleKind = sskTriCentroid; insetDistance: T = T(-1);
)
proc registerArt*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; art: Articulation[T]; f: PbfFluidSystem[T];
  insetHalfSpacing: bool = true; useCrossLinks: bool = true;
)

proc stepMultiPhysics*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; f: var PbfFluidSystem[T]; w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]]; arts: var openArray[Articulation[T]];
  gravity: Vec3[T]; dt: T;
)
proc stepMultiPhysicsParallel*[T: SomeFloat](
  c: var MultiPhysicsCoupler[T]; f: var PbfFluidSystem[T]; w: var PhysicsWorld[T];
  softs: var openArray[SoftBody[T]]; arts: var openArray[Articulation[T]];
  gravity: Vec3[T]; dt: T; pool: var ForkJoinPool;
)
proc multiPhysicsStateHash*[T: SomeFloat](
  f: PbfFluidSystem[T]; w: PhysicsWorld[T];
  softs: openArray[SoftBody[T]]; arts: openArray[Articulation[T]];
): uint64
```
- Reuses existing binding types `FluidRigidBinding[T]` (`fluid_coupling.nim`), `SoftFluidBinding[T]` and `ArtFluidBinding[T]` (`fluid_multiphysics.nim`), `sampleConvexShapeBoundary` & `computeAkinciPsi` (`boundary.nim`), `precomputeSpatialInvInertia` (`articulation.nim`), `collideShapes` (`analytic.nim`), and `ForkJoinPool` (`parallel/pool.nim`).

---

## 3. Four Live Codebase Traps Caught in Pre-Flight (`slice16_preflight_verify.nim`)

Running the full composed prototype across `float64`/`float32` and `ARC`/`ORC` caught four concrete integration traps before Cycle 63:

1. **Trap 16-A (PGS Restitution Unwind in Direct Rigid–Articulation Contact):**
   - *Symptom:* Computing restitution bias `-rest * vn` only on `iter == 0` caused iterations `1 ..< rigidArtPgsIters` (with `bias = 0`) to unwind the accumulated normal impulse back down to `vn = 0` (`e_meas = 0.000` instead of `0.750`).
   - *Fix:* Precompute and store `targetVn` per contact **before** the PGS loop (`targetVn = -rest * vn0` when `vn0 < -0.01`, else Baumgarte positional bias when `pen > slop`).
   - *Verified:* `rVx = +0.0106`, `artBaseVx = -1.4894` (`e_meas = 0.750000000000`, `|dP| = 8.882e-16` f64 / `0.000e+00` f32).
2. **Trap 16-B (`stepSoftWithWorld` 6 Per-Step Seq Allocations):**
   - *Symptom:* `src/nim_physics/soft/coupling.nim` allocates `candIds`, `rigids`, `penAccum`, `penNormal`, `penMu`, `touchedRigid` on every call (`32 allocs/step` at `substeps = 2`).
   - *Fix:* Add `SoftRigidScratch[T]` + `stepSoftWithWorldZeroAlloc` in `soft/coupling.nim` and embed one `SoftRigidScratch[T]` inside `MultiPhysicsCoupler[T]`.
3. **Trap 16-C (`reserveFluidScratch` Unconditional Re-Allocation):**
   - *Symptom:* Calling `f.reserveFluidScratch(...)` unconditionally on each `stepMultiPhysics` allocated **27 buffers/step** (`27.00 allocs/step`).
   - *Fix:* Guard with `if f.scratch.pred.len < nf: f.reserveFluidScratch(nf, f.staticBoundaryPos.len, 64)`. Dropped steady-state allocations straight to **`0.00 allocs/step`** (both serial and `T=4`, ARC & ORC).
4. **Trap 16-D (Nim ARC Seq Value-Copy & Live API Parameter Conventions):**
   - Never bind `let lp = c.rigidBinds[r].localPts`, `let sbBind = c.softBinds[s]`, `let lb = c.artBinds[a].links[lIdx]`, `let sim = w.arena.sims[dIdx]`, or `let link = arts[aIdx].links[lIdx]` in hot loops (copies `seq` fields under ARC); index directly or use a `template`.
   - Use `arts[aIdx].qWorld[lIdx]` directly for `transform(qWorld, xW.r) * link.colliderOffset` (parameter order is `transform(rotation, translation)`).
   - Pass `f.kernel.h` (not `h2`) and `counts, offsets, indices` to `queryFluidNeighbors` / `queryFluidNeighborsParallel`.
   - `ForkJoinPool.parallelFor(count, chunkSize=32, fn, ctx)` uses worker signature `proc(startIdx, endIdx: int; ctxPtr: pointer) {.gcsafe.}`.

---

## 4. Empirical Pre-Flight Baseline (`slice16_preflight_verify.nim`, ARC & ORC Identical)

| Gate | `float64` (ARC = ORC) | `float32` (ARC = ORC) | Frozen Slice 16 Pass Threshold |
|---|---|---|---|
| **`RK4-Z1`** Zero-Alloc Art RK4 | `maxDiff=0.000e+00`, `0.00 allocs/step` | `maxDiff=0.000e+00`, `0.00 allocs/step` | `maxDiff == 0`, `allocs/step == 0.00` |
| **`HYD-1`** Central Monaghan–Cleary Visc | `|dP|=5.62e-15`, `|dL|=4.45e-16`, passive | `|dP|<1e-4`, `|dL|<1e-4`, passive | `|dP|,|dL| < 1e-12` (f64) / `1e-4` (f32), `dKE <= 0`, passive at `nuB=50` |
| **`HYD-2`** Akinci 2013 Cohesion $C(r)$ | `maxR/meanR: 1.52 -> 1.24`, `|dP|=1.12e-13` | Sphericity contracts, `|dP|<1e-4` | `finalRatio < 0.85 * initRatio`, `|dP|,|dL| < 1e-11` (f64) / `1e-3` (f32) |
| **`HYD-3`** Akinci 2013 Adhesion $A(r)$ | `|dP|=3.48e-18`, `|dL|=5.42e-20` | `|dP|<1e-5`, `|dL|<1e-5` | Symmetric pull, `|dP|,|dL| < 1e-13` (f64) / `1e-4` (f32) |
| **`HYD-4`** Opt-In Zero-Cost Off Switch | Exact skip when `nuB=gamma=beta=0` | Exact skip when `nuB=gamma=beta=0` | Bitwise identical to pressure-only path |
| **`MPW-1`** 4-Paradigm Zero-G Conservation | `max|dP|=1.799e-12` (`rel=1.680e-13`) | `max|dP|=1.606e-03` (`rel=1.499e-04`) | `rel < 1e-10` (f64) / `5e-4` (f32) |
| **`MPW-2`** 4-Paradigm Gravity Tank | `finite=true`, `rigidY: 0.280 -> 0.361` | `finite=true`, `rigidY: 0.280 -> 0.361` | All finite, buoyant rise `rigidY1 > rigidY0` |
| **`MPW-3`** Direct Rigid–Art Contact | `|dP|=8.882e-16`, `e=0.750000000000` | `|dP|=0.000e+00`, `e=0.75000` | `|e-0.75| < 1e-11` (f64) / `1e-4` (f32), `|dP| < 1e-13` (f64); passive at `mu=0.3` |
| **`MPW-4`** Direct Rigid–Soft + Fluid | 3-way simultaneous impact | 3-way simultaneous impact | Finite state, non-zero 2-way impulse, `0.00 allocs/step` with `SoftRigidScratch` |
| **`MPW-5`** Parallel Determinism (`T=1,2,4,8`) | `2307D45B0C0C1BFC` (`exact=true`) | `8259706804DAD29C` (`exact=true`) | 100% bitwise exact across `serial, T=1,2,4,8` & ARC=ORC |
| **`MPW-6`** Steady-State Heap Allocations | `serial=0.00`, `par(T=4)=0.00` | `serial=0.00`, `par(T=4)=0.00` | `0.00 allocs/step` (`-d:nimAllocStats`) with ALL features active |
| **`MPW-7`** Static / Sleeping / Dead Handle | `staticVel=0.000e+00`, safe dead skip | `staticVel=0.000e+00`, safe dead skip | Static immovable, sleeping wakes on impulse, dead handle safe |
| **`MPW-8`** Turbulent Morton Benchmark | `pbf_morton_mixed_16k` (`morton=16 vs 0`) | `1.32x` at `T=8`, `0.00 allocs/step` | `0.00 allocs/step`, bitwise-exact `T=1..8`, `speedup > 1.05x` |

---

## 5. Cartograph Audit, Reuse & Upgrade Plan (Cycle 63)

Searched `.cartograph/library/` via `rg -l -i "multiphysics|viscosity|cohesion|adhesion|surface.tension|rk4|featherstone|fluid" --glob "widget.json"` and inspected existing `widget.json` + `src/` files:
- **Reused Directly (installed in `cg/`):**
  - `universal-pbf-fluid3d-nim` v1.1.0 (XPBD-PBF solver, Morton Z-order)
  - `universal-fluid-coupling3d-nim` v1.0.0 (barycentric Akinci deformable surface sampler & canonical reducer)
  - `universal-featherstone-aba-nim` v1.0.0 (Featherstone ABA, impulse propagation, spatial algebra)
  - `universal-fork-join-pool-nim` v1.2.0 (zero-syscall deterministic `ForkJoinPool`)
  - `universal-fp-state-hash-nim` v1.0.0 (canonical FNV-1a float state hasher)
  - `universal-bench-stats-nim` v1.0.0 (`parseAllocStatsText`, `measureAllocDelta`, non-parametric benchmark stats)
- **Upgrades to Validate & Check In During Cycle 63 (Build Slice 16):**
  1. **`universal-featherstone-aba-nim` v1.0.0 -> v1.1.0:** Add `ArtRk4Scratch[T]`, `ensureRk4Scratch`, and `stepArticulationRk4ZeroAlloc` + unit/zero-alloc tests, validate with `cartograph validate`, and check in via `cartograph checkin`.
  2. **`universal-fluid-coupling3d-nim` v1.0.0 -> v1.1.0:** Add pure generic Akinci (2012) central Monaghan–Cleary boundary viscosity impulse helper, Akinci (2013) `evalCohesionC` & `evalAdhesionA` kernels, and unit/conservation tests, validate with `cartograph validate`, and check in via `cartograph checkin`.
- No Cartograph production deployments, releases, or merges will be touched.

---

## 6. Citations
- **Macklin, Müller, Chentanez & Kim (2014)**, *"Unified Particle Physics for Real-Time Applications,"* ACM TOG (SIGGRAPH 2014), 33(4), Article 153.
- **Akinci, Ihmsen, Akinci, Solenthaler & Teschner (2012)**, *"Versatile Rigid-Fluid Coupling for Incompressible SPH,"* ACM TOG (SIGGRAPH 2012), 31(4), Article 62.
- **Akinci, Akinci & Teschner (2013)**, *"Versatile Surface Tension and Adhesion for SPH Fluids,"* ACM TOG (SIGGRAPH Asia 2013), 32(6), Article 182.
- **Cleary (1998)**, *"Modelling Confined Multi-Material Heat and Mass Flows Using SPH,"* Appl. Math. Modelling, 22(12), 981–993; **Monaghan (2005)**, Rep. Prog. Phys., 68(8), 1703–1759.
- **Featherstone (2008)**, *Rigid Body Dynamics Algorithms*, Springer.
