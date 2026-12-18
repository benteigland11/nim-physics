# 055 — Build Slice 14 Pre-Flight Spec: Layer 6 3D Particle Fluids (XPBD-PBF), Akinci Boundaries, Two-Way Rigid Coupling & Parallel CSR Determinism

**Cycle:** 54 (Slot 2 — Pre-Flight Specification for Build Slice 14)
**Date:** 2026-12-18
**Status:** Frozen spec ready for Cycle 55 (Slot 3 — Build Slice 14)
**Prior research:** `053-pbf-xpbd-kernels-boundaries-and-neighbor-search.md`, `054-pbf-hydrostatic-two-way-coupling-and-parallelism.md`
**Verification prototype:** `vault/prototypes/pbf_parallel_csr_and_coupling_preflight.nim`

---

## 1. Scope of Build Slice 14

Build Slice 14 introduces **Layer 6: 3D Particle Fluids** into `nim-physics`, parameterized generically over `T: SomeFloat` (`float32` & `float64`), 3D from day 1, with zero steady-state heap allocations and bitwise-exact `T = 1..8` multi-threaded determinism:

1. **`src/nim_physics/fluid/kernels.nim`** — Normalized 3D SPH/PBF kernels:
   - **Wendland C2** (default — zero $1/r$ gradient singularity, provably pairing-free, `4.44e-16` f64 integral error)
   - **Cubic Spline (M4)** (reference/comparison kernel)
   - **Poly6 + Spiky** (Macklin & Müller 2013 legacy pair, with explicit $r le arepsilon$ guard and tensile $s_{	ext{corr}}$ helper)
2. **`src/nim_physics/fluid/boundary.nim`** — Akinci (2012) boundary-particle mass $Psi_b = ho_0 / sum_l W_{bl}$ and deterministic 3D surface samplers:
   - Tank / open-box wall generator (2-layer static walls)
   - Rigid-shape surface samplers (`skSphere` Fibonacci sphere, `skBox` 6-face grid, `skCapsule` cylinder + spherical caps, `skConvexHull` triangle-grid sampler, `ckCompound` combined-$Psi_b$ multi-subshape sampler, `ckTriMesh` static triangle sampler) with Cycle 53's **inset-$0.5Delta x$ hydrodynamic-radius correction** (clamped for thin shapes).
3. **`src/nim_physics/fluid/pbf_solver.nim`** — Zero-allocation 3D XPBD-PBF solver:
   - Power-of-two bitmask `FluidHashGrid[T]` + **thread-safe 2-pass parallel CSR neighbor search** (stack-allocated `array[27, int32]` bucket deduplication, zero `seenStamp`).
   - Variational unilateral XPBD-PBF ($lambda_b = 0$, zero warm-start) in **Jacobi** ($omega = 0.50$, default, parallelizable) and opt-in **serial Gauss-Seidel** ($omega = 1.0$) modes.
   - XSPH viscosity + volume-scaled Macklin & Müller (2013) vorticity confinement ($arepsilon_{	ext{vort}} in [0.005, 0.05]$).
   - Bitwise-exact `step` and `stepParallel` (via `cg/universal_fork_join_pool_nim`) + canonical `fluidStateHash` (via `determinism.nim` `StateHasher`).
4. **`src/nim_physics/fluid/fluid_coupling.nim`** — Two-way Akinci + variational XPBD fluid–rigid coupling:
   - Generational `BodyHandle` bindings against `PhysicsWorld[T]` (`btStatic`, `btKinematic`, `btDynamic`).
   - Exact generalized inverse mass $S_i$ including dynamic rigid-body linear & angular terms, conserving total $mathbf{P}$ and $mathbf{L}$ to machine precision.
   - Deterministic canonical ascending-$i$ rigid impulse reduction across `T = 1..8` + sleeping-body wake-up + zero double-integration when composed with `PhysicsWorld.step`.
5. **Tests, Benchmark & Cartograph Extraction:**
   - `tests/test_slice14_pbf_fluid.nim` implementing `FLD-1 .. FLD-10` across `float32` and `float64`.
   - `benchmarks/bench_suite.nim` addition: `pbf_dam_break_1728` (`12×12×12 = 1728` fluid particles + static basin, `0.00 allocs/step`, exact `T = 1..8` hashes).
   - Cartograph extraction: `universal-pbf-fluid3d-nim` v1.0.0 validated and checked in.

---

## 2. Live Codebase Integration Audit — 10 Traps Caught Before Coding

Audited live `src/nim_physics/{nim_physics.nim, determinism.nim, collision/shapes.nim, dynamics/arena.nim, dynamics/world.nim, soft/coupling.nim, parallel/pool.nim, parallel/radix_sort.nim}`, `benchmarks/bench_suite.nim`, `nim_physics.nimble`, and `cg/universal_spatial_hash3d_nim/src/spatial_hash3d_lib.nim`.

| # | Trap Caught in Live Codebase | Root Cause | Mandatory Fix in Build Slice 14 |
| :-: | :--- | :--- | :--- |
| **1** | **`seenStamp` data race in `SpatialHash3D` & Cycle 53 prototype** | Both `cg/universal_spatial_hash3d_nim` and `proto2` deduplicate 27 neighbor cells via a shared mutable `seenStamp: seq[int32]` + `curStamp`. Parallelizing `queryNeighbors` over threads causes a race & non-deterministic CSR edges. | Use **stack-allocated `var buckets: array[27, int32]`** per query particle + power-of-two bitmask `and mask` in a **2-pass parallel CSR build** (parallel count -> serial prefix sum -> parallel fill). Empirically verified below: **`6.02×` at `T=8`** with **100% bitwise-identical CSR hash**. |
| **2** | **Non-deterministic parallel two-way rigid impulse reduction** | In `stepParallel`, multiple fluid threads simultaneously touch the same dynamic rigid body $B$. Atomic adds or thread-local unordered sums break `T=1..8` bitwise equality due to FP non-associativity. | During parallel `passA`, compute exact $S_i$ (including all dynamic bodies $B$ touched by fluid particle $i$) and write `dLam[i]` only. Then run a tiny **canonical ascending-$i$ reduction** over sparse surface particles with `dbOff[i] < dbOff[i+1]` to accumulate `dPosPbf[B]` & `dRotPbf[B]`. |
| **3** | **`BodyArena` swap-remove invalidates cached `denseIdx`** | `arena.nim:destroyBody` swaps the last dense element into the deleted slot. Caching raw `denseIdx: int32` across frames corrupts fluid–rigid bindings after any rigid body is destroyed. | Store generational `BodyHandle` in `FluidRigidBinding[T]`. Resolve live index each step via `w.arena.denseIndex(h)` (returns `-1` if dead/destroyed) and skip dead handles cleanly. |
| **4** | **`BodySim.invInertiaWorld` staleness & sleeping rigid bodies** | `arena.nim` caches `sim.invInertiaWorld` and `setSleeping` zeros `linVel`/`angVel`. Modifying `rot` without `updateWorldInertia()` or applying fluid impulses to sleeping bodies without waking them silently stalls buoyancy. | Call `w.wakeIslandOf(dIdx)` whenever a dynamic body receives a non-zero fluid impulse, and call `w.arena.sims[dIdx].updateWorldInertia()` whenever standalone coupled stepping rotates a body. |
| **5** | **Double-gravity & double-integration when composed with `PhysicsWorld.step`** | `world.nim:step` integrates gravity, velocity, and position for all dynamic bodies. If `stepFluidWithWorld` also directly overwrote `sim.pos`/`sim.rot` with gravity, rigid bodies would advance twice per frame. | `stepFluidWithWorld` predicts temporary rigid poses from current `(pos, rot, linVel, angVel)` (no extra gravity), accumulates **pure PBF constraint impulses** `dv = sum(dPosPbf / subDt)` and `domega = sum(dRotPbf / subDt)`, and writes ONLY velocity deltas into `w.arena.states[dIdx]` (plus wake). Provide `stepFluidCoupledStandalone` for pure fluid–rigid benchmarks/tests. |
| **6** | **`btKinematic` bodies must NOT be placed in the frozen static boundary grid** | `btKinematic` has `invMass == 0` like `btStatic`, so checking only `invMass == 0` would freeze kinematic paddles/pistons in the static grid. | Partition rigid bindings by `sim.kind == btStatic` (frozen static boundary grid, rebuilt only when static bindings change) vs `sim.kind in {btKinematic, btDynamic}` (moving boundary grid rebuilt each substep; `invMass == 0` for `btKinematic` gives one-way moving-wall pushing). |
| **7** | **`float32` epsilon blow-up & Spiky `r == 0` division** | Cycle 53 prototype hardcoded `1e-12` for `sumG + eps` and vorticity normalization. In `float32`, `sumG == 0` produces `dl ~ 1e12`. Also Spiky's $
abla W$ divides by $r$. | Default `relaxationEps = when T is float32: T(1e-6) else: T(1e-12)` and `normEps = when T is float32: T(1e-6) else: T(1e-12)`. Guard `evalGradW` in Spiky/Cubic for `r <= normEps`; Wendland C2 naturally has no $1/r$ division. |
| **8** | **Thin-shape inset-$0.5Delta x$ inversion & `ckCompound` double-counting** | Cycle 53 proved insetting rigid boundary shells by `0.5 * spacing` fixes buoyancy radius inflation, but a thin box with `halfExtent < 0.5 * spacing` would invert! Also computing $Psi_b$ per subshape on a `ckCompound` double-counts overlapping joints. | Clamp inset extents to `max(T(0.1) * spacing, ext - T(0.5) * spacing)`. For `ckCompound`, sample all subshapes into one combined local point array first, then run a single `computeAkinciPsi` pass over the union. |
| **9** | **`nimble bench_allocs` zero-allocation steady-state gate** | `benchmarks/bench_suite.nim --alloc-audit` measures `measureAllocDelta` per step. Any per-step `seq` creation (`@[]`, `newSeq`) inside `step`/`stepParallel` or CSR query fails the `0.00 allocs/step` standard. | Keep ALL transient buffers (`pred`, `dp`, `lam`, `dLam`, `rho`, `vort`, `vortMag`, `ffCounts`, `ffOff`, `ffIdx`, `sbCounts`, `sbOff`, `sbIdx`, `dbCounts`, `dbOff`, `dbIdx`, `rbScratch`) inside `PbfScratch[T]` on `PbfFluidSystem[T]` with `reserveFluidScratch`. |
| **10** | **Module & symbol collisions in `src/nim_physics.nim` umbrella export** | `src/nim_physics.nim` re-exports every module flatly. `soft/coupling.nim` already owns module name `coupling`; `soft/spatial_hash.nim` owns `SpatialHash3D`; `solver.nim` owns `SolverConfig`. | Name the new module `src/nim_physics/fluid/fluid_coupling.nim` (NOT `coupling.nim`), grid `FluidHashGrid[T]`, and config `PbfConfig[T]`. Export `kernels, boundary, pbf_solver, fluid_coupling` in `src/nim_physics.nim` with zero collisions. |

### Pre-Flight Empirical Verification of Trap #1 (2-Pass Parallel CSR Neighbor Search)

Compiled and benchmarked `vault/prototypes/pbf_parallel_csr_and_coupling_preflight.nim` (`nim c -r -d:release --mm:arc`, 1,728 particles in a `12×12×12` dam-break block, `h = 2.1 * 0.05 = 0.105 m`, `46,216` directed CSR neighbor edges, 40 timed rebuild+query iterations after 5 warmups):

| Threads `T` | ms / rebuild+query | Speedup | CSR Edges | FNV-1a Hash (`FpStateHasher`) | Bitwise Match |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `T = 1` | `1.880 ms` | `1.00×` | `46,216` | `0x4C112E3E0F3D453F` | baseline |
| `T = 2` | `1.076 ms` | `1.75×` | `46,216` | `0x4C112E3E0F3D453F` | **EXACT MATCH** |
| `T = 4` | `0.562 ms` | `3.34×` | `46,216` | `0x4C112E3E0F3D453F` | **EXACT MATCH** |
| `T = 8` | `0.312 ms` | `6.02×` | `46,216` | `0x4C112E3E0F3D453F` | **EXACT MATCH** |

---

## 3. Frozen Public API Specification

### 3.1 `src/nim_physics/fluid/kernels.nim`

```nim
type
  FluidKernelKind* = enum
    fkWendlandC2   ## Default: C2 smooth, zero 1/r singularity, provably pairing-free
    fkCubicSpline  ## Monaghan M4 cubic spline
    fkPoly6Spiky   ## Macklin & Muller (2013) Poly6 (W) + Spiky (gradW) pair

  FluidKernel*[T: SomeFloat] = object
    kind*: FluidKernelKind
    h*: T          ## Support radius H (typically 2.1 * particleSpacing)
    h2*: T
    invH*: T
    cW*: T
    cGradW*: T
    wZero*: T      ## Precomputed W(0, H)

func initFluidKernel*[T: SomeFloat](h: T; kind: FluidKernelKind = fkWendlandC2): FluidKernel[T]
func evalW*[T: SomeFloat](k: FluidKernel[T]; r: T): T {.inline.}
func evalGradW*[T: SomeFloat](k: FluidKernel[T]; rVec: Vec3[T]; r: T): Vec3[T] {.inline.}
func evalScorr*[T: SomeFloat](k: FluidKernel[T]; r: T; kTensile: T; dqFrac: T = T(0.2); nExp: int = 4): T {.inline.}
```

### 3.2 `src/nim_physics/fluid/boundary.nim`

```nim
func computeAkinciPsi*[T: SomeFloat](
  pts: openArray[Vec3[T]];
  kernel: FluidKernel[T];
  restDensity: T;
): seq[T]

func sampleTankBoundary*[T: SomeFloat](
  minCorner, maxCorner: Vec3[T];
  spacing: T;
  layers: int = 2;
  openTop: bool = true;
): seq[Vec3[T]]

func sampleSphereBoundary*[T: SomeFloat](
  radius, spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]]

func sampleBoxBoundary*[T: SomeFloat](
  halfExtents: Vec3[T];
  spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]]

func sampleCapsuleBoundary*[T: SomeFloat](
  halfHeight, radius, spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]]

func sampleConvexShapeBoundary*[T: SomeFloat](
  shape: ConvexShape[T];
  spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]]

func sampleCompoundBoundary*[T: SomeFloat](
  compound: CompoundShape[T];
  spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]]

func sampleTriMeshBoundary*[T: SomeFloat](
  mesh: StaticTriMesh[T];
  spacing: T;
): seq[Vec3[T]]
```

### 3.3 `src/nim_physics/fluid/pbf_solver.nim`

```nim
type
  PbfSolverMode* = enum
    psmJacobi        ## Default: variational XPBD Jacobi (omega = 0.50), bitwise-exact T=1..8
    psmGaussSeidel   ## Opt-in serial Gauss-Seidel (omega = 1.0)

  PbfConfig*[T: SomeFloat] = object
    restDensity*: T        ## Default: 1000.0 kg/m^3
    particleSpacing*: T    ## Default: 0.05 m
    supportScale*: T       ## Default: 2.1 (H = supportScale * particleSpacing)
    kernelKind*: FluidKernelKind  ## Default: fkWendlandC2
    solverMode*: PbfSolverMode    ## Default: psmJacobi
    substeps*: int         ## Default: 2
    iterations*: int       ## Default: 6
    jacobiOmega*: T        ## Default: 0.50
    compliance*: T         ## Default: 0.0 (incompressible XPBD-PBF)
    relaxationEps*: T      ## Default: 1e-6 (f32) / 1e-12 (f64)
    xsphViscosity*: T      ## Default: 0.02
    vorticityEps*: T       ## Default: 0.01 (0 disables vorticity confinement)
    gravity*: Vec3[T]      ## Default: (0, -9.81, 0)
    enableDomainClamp*: bool  ## Optional safety AABB clamp (default: false)
    domainMin*, domainMax*: Vec3[T]

  FluidHashGrid*[T: SomeFloat] = object
    invH*: T
    tableSize*: int
    mask*: uint32
    cellStarts*: seq[int32]
    entries*: seq[int32]
    cellIdx*: seq[int32]

  PbfScratch*[T: SomeFloat] = object
    pred*, dp*, vort*: seq[Vec3[T]]
    lam*, dLam*, rho*, vortMag*: seq[T]
    ffCounts*, ffOff*, ffIdx*: seq[int32]
    sbCounts*, sbOff*, sbIdx*: seq[int32]
    dbCounts*, dbOff*, dbIdx*: seq[int32]

  PbfFluidSystem*[T: SomeFloat] = object
    cfg*: PbfConfig[T]
    kernel*: FluidKernel[T]
    particleMass*: T
    invParticleMass*: T
    pos*, vel*: seq[Vec3[T]]
    staticBoundaryPos*: seq[Vec3[T]]
    staticBoundaryPsi*: seq[T]
    fluidGrid*: FluidHashGrid[T]
    staticGrid*: FluidHashGrid[T]
    staticGridDirty*: bool
    scratch*: PbfScratch[T]

func defaultPbfConfig*[T: SomeFloat](particleSpacing: T = T(0.05)): PbfConfig[T]
proc initFluidHashGrid*[T: SomeFloat](h: T; expectedPts: int = 256): FluidHashGrid[T]
proc rebuildFluidGrid*[T: SomeFloat](g: var FluidHashGrid[T]; pts: openArray[Vec3[T]])
proc queryFluidNeighbors*[T: SomeFloat](
  g: FluidHashGrid[T]; qPts, sPts: openArray[Vec3[T]]; h: T; excludeSelf: bool;
  counts, offsets, indices: var seq[int32];
)
proc queryFluidNeighborsParallel*[T: SomeFloat](
  g: FluidHashGrid[T]; qPts, sPts: openArray[Vec3[T]]; h: T; excludeSelf: bool;
  counts, offsets, indices: var seq[int32]; pool: var ForkJoinPool;
)

proc initPbfFluid*[T: SomeFloat](cfg: PbfConfig[T] = defaultPbfConfig[T](); particleCap: int = 1024): PbfFluidSystem[T]
proc reserveFluidScratch*[T: SomeFloat](f: var PbfFluidSystem[T]; maxFluid, maxStaticB, maxDynB: int)
proc addFluidParticle*[T: SomeFloat](f: var PbfFluidSystem[T]; pos: Vec3[T]; vel: Vec3[T] = zeroVec3[T]())
proc addFluidBox*[T: SomeFloat](f: var PbfFluidSystem[T]; minCorner: Vec3[T]; nx, ny, nz: int; vel: Vec3[T] = zeroVec3[T]())
proc setStaticBoundaries*[T: SomeFloat](f: var PbfFluidSystem[T]; pts: openArray[Vec3[T]])
proc appendStaticBoundaries*[T: SomeFloat](f: var PbfFluidSystem[T]; pts: openArray[Vec3[T]])
proc step*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T)
proc stepParallel*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T; pool: var ForkJoinPool)
func fluidPressureAt*[T: SomeFloat](f: PbfFluidSystem[T]; i: int; subDt: T): T {.inline.}
func fluidStateHash*[T: SomeFloat](f: PbfFluidSystem[T]): uint64
```

### 3.4 `src/nim_physics/fluid/fluid_coupling.nim`

```nim
type
  FluidRigidBinding*[T: SomeFloat] = object
    handle*: BodyHandle
    localPts*: seq[Vec3[T]]
    psi*: seq[T]
    insetHalfSpacing*: bool

  CoupledRigidScratch*[T: SomeFloat] = object
    denseIdx*: seq[int32]
    isDynamic*: seq[bool]
    pos*, predPos*, prevPos*: seq[Vec3[T]]
    rot*, predRot*, prevRot*: seq[Quat[T]]
    vel*, omega*: seq[Vec3[T]]
    invMass*: seq[T]
    invInertiaWorld*: seq[Mat3[T]]
    dPosPbf*, dRotPbf*: seq[Vec3[T]]
    dvAccum*, dOmegaAccum*: seq[Vec3[T]]
    worldPts*: seq[Vec3[T]]
    worldPsi*: seq[T]
    worldBodyIdx*: seq[int32]
    dynGrid*: FluidHashGrid[T]

  FluidRigidCoupler*[T: SomeFloat] = object
    bindings*: seq[FluidRigidBinding[T]]
    scratch*: CoupledRigidScratch[T]

proc initFluidRigidCoupler*[T: SomeFloat](): FluidRigidCoupler[T]
proc registerRigidBody*[T: SomeFloat](
  c: var FluidRigidCoupler[T];
  w: PhysicsWorld[T];
  h: BodyHandle;
  fluid: PbfFluidSystem[T];
  insetHalfSpacing: bool = true;
)
proc unregisterRigidBody*[T: SomeFloat](c: var FluidRigidCoupler[T]; h: BodyHandle): bool

proc stepFluidWithWorld*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  c: var FluidRigidCoupler[T];
  w: var PhysicsWorld[T];
  dt: T;
)
proc stepFluidWithWorldParallel*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  c: var FluidRigidCoupler[T];
  w: var PhysicsWorld[T];
  dt: T;
  pool: var ForkJoinPool;
)
proc stepFluidCoupledStandalone*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  c: var FluidRigidCoupler[T];
  w: var PhysicsWorld[T];
  dt: T;
  applyRigidGravity: bool = true;
  rigidLinearDamping: T = T(0);
  rigidAngularDamping: T = T(0);
)
```

### 3.5 `src/nim_physics.nim` Export Additions

```nim
import ./nim_physics/fluid/[kernels, boundary, pbf_solver, fluid_coupling]
export kernels, boundary, pbf_solver, fluid_coupling
```

---

## 4. Numerical Invariant & Verification Plan (`FLD-1 .. FLD-10`)

All 10 invariants run for both `float32` and `float64` in `tests/test_slice14_pbf_fluid.nim` under `nimble test` (Debug, Release `--mm:arc`, Release `--mm:orc`):

| ID | Invariant / Benchmark | Quantitative Pass Gate |
| :-: | :--- | :--- |
| **FLD-1** | **3D Kernel Normalization & Analytic-vs-FD Gradient** | $int_{mathbb{R}^3} W,dV = 1 pm 10^{-5}$ (f64) / $10^{-4}$ (f32); $
abla W$ relative FD error $< 10^{-6}$ (f64) / $10^{-3}$ (f32); Wendland C2 $
abla W(mathbf{0}) = mathbf{0}$ with finite output; all 3 kernels. |
| **FLD-2** | **Akinci $Psi_b$ Partition of Unity & Zero Pairing Instability** | Interior lattice density $ho_i / ho_0 in [0.98, 1.02]$; after 120 settling steps in a tank, Wendland C2 maintains $d_{min} / Delta x > 0.50$ (no clumping) and free-surface height within $pm 5%$ of $H_0$. |
| **FLD-3** | **Hydrostatic Stevin's Law ($P(y) = ho_0 g (H - y)$)** | $10 	imes 8 	imes 10$ tank center column (layers 2..5, $> H$ from side walls): mean relative pressure error $< 12%$, vertical slope $dP/dy$ within $6%$ of $-ho_0 g$. |
| **FLD-4** | **3D Martin & Moyce (1952) Dam-Break Surge Front** | Water column $a 	imes 2a 	imes a$ released in static tank: dimensionless surge front $Z_{98}/a$ monotonically advances and matches Martin & Moyce within $pm 15%$ at $tsqrt{g/a} in [1.0, 2.5]$, zero particles escape walls. |
| **FLD-5** | **XSPH Viscosity & Vorticity Confinement Stability** | Non-zero $arepsilon_{	ext{vort}} = 0.01$ increases enstrophy vs $arepsilon_{	ext{vort}} = 0$ on a 3D dam break while keeping total mechanical energy strictly bounded (no blow-up, all positions/velocities finite). |
| **FLD-6** | **Zero-G Two-Way Fluid–Rigid Momentum & Angular Momentum Conservation** | 64-particle fluid slug impacting off-center dynamic rigid box for 60 steps (`gravity = 0`): $|Delta mathbf{P}| < 10^{-11}$ (f64) / $10^{-4}$ (f32) and $|Delta mathbf{L}| < 10^{-11}$ (f64) / $10^{-4}$ (f32). |
| **FLD-7** | **Archimedes Buoyancy Equilibrium ($ho_b / ho_0 in {0.50, 0.75, 1.50}$)** | Inset-$0.5Delta x$ Fibonacci-sphere rigid ball dropped into tank settles to submerged volume fraction within $pm 8%$ of analytical $50%$ / $75%$ / $100%$. |
| **FLD-8** | **`PhysicsWorld` Integration: Sleeping Wake-Up, `btKinematic` Paddle & `destroyBody` Safety** | Sleeping dynamic box wakes when hit by fluid; `btKinematic` moving box pushes fluid without moving itself; destroying a registered rigid body mid-sim causes zero crashes or NaNs; no double-gravity when calling `stepFluidWithWorld` + `w.step`. |
| **FLD-9** | **Bitwise Determinism Across `T = 1, 2, 4, 8` (Pure Fluid & Two-Way Coupled)** | `fluidStateHash` AND `worldStateHash` match bit-for-bit between serial `step` and `stepParallel` across `T = 1, 2, 4, 8` for both pure fluid and two-way fluid–rigid scenes. |
| **FLD-10** | **Steady-State Zero Heap Allocations** | `pbf_dam_break_1728` in `benchmarks/bench_suite.nim --alloc-audit --validate-hashes` achieves `0.00 allocs/step` and `ALL HASHES MATCH` across `f32` & `f64` and `T = 1, 2, 4, 8`. |

### Benchmark Addition (`benchmarks/bench_suite.nim`)
- **`pbf_dam_break_1728`**: `12×12×12 = 1728` fluid particles (`sp = 0.05 m`, `h = 0.105 m`, Wendland C2, Jacobi `substeps = 2`, `iterations = 6`, `vorticityEps = 0.01`) inside a 2-layer static Akinci basin (`24×16×12` spacing).
- Measures `T = 1` serial `step` and `T = 1, 2, 4, 8` `stepParallel` with `computeBenchStats`, `measureAllocDelta`, and `fluidStateHash` verification.

---

## 5. Cartograph Registry Audit, Reuse & Extraction Plan

- **Reused directly in Build Slice 14 (already installed in `cg/`):**
  - `cg/universal_fork_join_pool_nim` (via `src/nim_physics/parallel/pool.nim`) — parallel CSR neighbor count/fill + parallel Jacobi PBF / XSPH / vorticity passes.
  - `cg/universal_fp_state_hash_nim` — canonical FNV-1a float hashing in `universal-pbf-fluid3d-nim` standalone widget (and `determinism.nim` inside `nim-physics`).
  - `cg/universal_bench_stats_nim` — reproducible median/p95/CI stats in `benchmarks/bench_suite.nim`.
- **Evaluated & honestly NOT reused for PBF neighbor search:**
  - `cg/universal_spatial_hash3d_nim` — uses `tableSize = max(64, n*2)` (non-power-of-two `mod`), mutable `seenStamp` (not thread-safe for `parallelFor`), and does not expose cross-set CSR queries (fluid-vs-static-boundary, fluid-vs-dynamic-boundary). Documented transparently; Build Slice 14 implements thread-safe power-of-two CSR `FluidHashGrid[T]`.
- **Planned Extraction (Build Slice 14, Slot 3):**
  - Confirm no equivalent fluid/SPH/PBF widget exists in `.cartograph/library/` (verified empty as of Cycle 54).
  - Create, implement, validate (`cartograph validate`), and check in (`cartograph checkin`) **`universal-pbf-fluid3d-nim` v1.0.0** — self-contained generic `T: SomeFloat` 3D XPBD-PBF library (Wendland C2 / Cubic Spline / Poly6-Spiky kernels, thread-safe 2-pass CSR spatial hash, Akinci boundary samplers + $Psi_b$, Jacobi/GS variational XPBD-PBF solver, XSPH + vorticity confinement) with unit/invariant tests and example.
