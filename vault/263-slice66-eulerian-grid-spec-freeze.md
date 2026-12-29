# 263 — Slice 66 Spec Freeze: 3D Eulerian MAC-Grid Incompressible Flow & Smoke

**Cycle 262 (Slot 2 — Spec freeze for Build Slice 66, Even Creative Track).** Builds on Notes 261–262. The Cycle 263 build wake implements this spec as written.

## 0. Reference check (OQ-S66-3, closed for Re = 100)
I fetched the original Ghia, Ghia & Shin (1982) PDF (ftp.demec.ufpr.br mirror) and read the OCR text of Tables I and II. Every Re = 100 entry used in Note 262 matches the PySPH transcription: u at y = 0.9766…0.0547 (0.84123 … −0.03717) and v at x = 0.9688…0.0625 (−0.05906 … 0.09233). Table II's printed caption says "u-Velocity along Horizontal Line", but its values are the v-component. That is a known caption slip in the paper, and the transcription treats the column as v.

## 1. Files
- `src/nim_physics/fluid/eulerian_grid.nim`: the engine layer, exported from `src/nim_physics.nim`.
- `cg/universal_mac_grid_poisson3d_nim/`: a new Cartograph widget (§5), imported by the layer. No duplicate copy in `src/`.
- `tests/test_slice66_eulerian_grid.nim`: gates S66-1..10, f64 and f32.
- `examples/smoke_plume.nim`: a buoyant plume around a kinematic box. Prints KE, smoke mass, max |div| and ms/step.
- `benchmarks/`: add an `eulerian_smoke_32` scene to `bench_suite.nim` and to the `bench_allocs` list.
- `tests/expected_ok.tsv`: add a `test_slice66_eulerian_grid` line after the first green run.

## 2. Types and API (generic `T: SomeFloat`, flat SoA `seq[T]`)
```nim
type
  EulerianBoundary* = enum ebPeriodic, ebSolidWall, ebOpen      # open = Dirichlet p = 0
  EulerianAdvection* = enum eaSemiLagrangian, eaMacCormack       # MacCormack + Selle 2008 clamp
  EulerianViscosity* = enum evNone, evExplicit, evImplicit       # implicit = backward Euler, CG per component
  EulerianCellKind* = enum eckFluid = 0'u8, eckSolid = 1'u8, eckOpen = 2'u8
  EulerianConfig*[T] = object
    nx*, ny*, nz*: int
    h*: T
    origin*: Vec3[T]
    boundary*: array[6, EulerianBoundary]   # order -x,+x,-y,+y,-z,+z; periodic must be set on both faces of an axis
    wallVelocity*: array[6, Vec3[T]]        # tangential velocity of a solid-wall face (lid), ghost u_g = 2U - u
    nu*: T
    advection*: EulerianAdvection
    viscosity*: EulerianViscosity
    cgTol*: T                               # relative; default 1e-10 (f64) / 1e-5 (f32)
    cgMaxIter*: int                         # default 4 * max(nx, ny, nz) * 4
    buoyAlpha*, buoyBeta*, ambientTemp*: T  # Fedkiw 2001: f = (-alpha*rho + beta*(Temp - Tamb)) * (-g_hat)*|g|
    vorticityEps*: T                        # Fedkiw 2001 confinement, 0 = off
    cflMax*: T                              # substeps n = ceil(maxSpeed*dt/(cflMax*h)), default 1.0, cap 16
  EulerianStats*[T] = object
    substeps*, cgIters*, viscIters*: int
    maxDivergenceH*: T                      # max |div| * h after projection
    maxSpeed*: T
  EulerianFluid*[T] = object
    cfg*: EulerianConfig[T]
    u*, v*, w*: seq[T]       # face velocities, sizes (nx+1)*ny*nz etc. (periodic axis: the last face aliases the first, kept equal)
    p*: seq[T]               # cell pressure (warm start)
    density*, temperature*: seq[T]
    cellKind*: seq[uint8]
    solidVel*: seq[T]        # 3 per cell, velocity of the kinematic solid in that cell
    stats*: EulerianStats[T]
    # private scratch: u0/v0/w0, fwd/back buffers, rhs, r, z, pDir, Ap; allocated once in init and never per step
  EulerianHandle* = distinct int32

proc initEulerianFluid*[T](cfg: EulerianConfig[T]): EulerianFluid[T]     # validates cfg (raises ValueError on mismatched periodic faces, n < 2, h <= 0)
func defaultEulerianConfig*[T](nx, ny, nz: int; h: T): EulerianConfig[T] # all walls solid, nu 0, MacCormack, evImplicit
proc setVelocity*[T](f: var EulerianFluid[T]; fn: proc(p: Vec3[T]): Vec3[T])  # samples at each face centre, then projects once
proc addSmokeSphere*[T](f: var EulerianFluid[T]; c: Vec3[T]; r, density, temperature: T; vel = zeroVec3[T]())
proc setSolidBox*[T](f: var EulerianFluid[T]; lo, hi: Vec3[T]; vel = zeroVec3[T]())  # static or kinematic obstacle (standalone use)
proc stepEulerian*[T](f: var EulerianFluid[T]; dt: T; gravity: Vec3[T])
func sampleVelocity*[T](f: EulerianFluid[T]; p: Vec3[T]): Vec3[T]
func kineticEnergy*[T](f: EulerianFluid[T]): T        # 0.5 * sum u^2 h^3 over faces (fluid-adjacent)
func smokeMass*[T](f: EulerianFluid[T]): T
func enstrophy*[T](f: EulerianFluid[T]): T
func maxDivergenceH*[T](f: EulerianFluid[T]): T
proc hashEulerianFluid*[T](h: var FpStateHasher; f: EulerianFluid[T])   # cfg scalars, all face/cell arrays, cellKind, p
# world
proc addEulerianFluid*[T](w: var PhysicsWorld[T]; f: sink EulerianFluid[T]): EulerianHandle
template eulerian*[T](w: PhysicsWorld[T]; h: EulerianHandle): untyped
```

## 3. Step algorithm (each substep of `stepEulerian`, dt_s = dt / n)
1. Fill ghost/boundary faces: periodic copy, solid-wall normal = 0 with tangential ghost 2U − u, open = zero-gradient.
2. Advect u, v, w and the scalars. The backtrace is RK2 (midpoint) through the frozen face velocity with trilinear staggered sampling, and positions are clamped into the domain on non-periodic axes. MacCormack forward and backward passes use the **Selle clamp over the full 8-node trilinear stencil** of the backtraced point, falling back to the forward value. Scalars use the same scheme and are clamped to ≥ 0 after the step.
3. Forces: buoyancy on v (along −ĝ) from cell-averaged density/temperature interpolated to faces. Vorticity confinement uses ω at cell centres by central differences, N = ∇|ω| / (|∇|ω|| + 1e-20·h⁻¹), f = ε h (N × ω), averaged to faces.
4. Viscosity: evExplicit uses `u += ν dt ∇²u` (warn in stats when ν dt / h² > 1/6). evImplicit uses (I − ν dt ∇²) u* = u per component, solved by CG on the face grid with the same order-fixed reductions.
5. Kinematic solids: faces adjacent to an eckSolid cell get the normal component of that cell's `solidVel`.
6. Projection: rhs = −div(u*)/dt on fluid cells. Solid neighbours are Neumann (the coefficient is dropped from the diagonal), open neighbours are Dirichlet p = 0, and periodic wraps. Solve A p = rhs·h² with widget CG, warm-started from `p`. With no open cell, subtract the fluid-cell mean of the rhs (and of z in PCG) to stay in range(A). Then u −= dt·∇p on fluid faces.
7. Stats: cgIters, maxDivergenceH, maxSpeed.

Reductions (dot products) are summed in fixed cell order in a single thread. The world hook runs on the serial path, so `step` and `stepParallel` produce bit-identical hashes.

## 4. World hook
- `PhysicsWorld.eulerianFluids: seq[EulerianFluid[T]]` in `stepPostSolveSubsystemsSubstep` after granular, and in `hasActivePostSolveSubsystems` (forcing the serial path, as granular does). The world-state hash adds a count and `hashEulerianFluid` for each fluid.
- **Rigid bodies are one-way kinematic boundaries** in Slice 66. Each substep, for each dynamic or kinematic body with a convex shape whose bounding sphere overlaps the grid, mark cells whose centre has `convexShapeSdfWorld(...) < 0` (reuse the exported function from `soft/mls_mpm.nim`) as eckSolid, with `solidVel = v + ω × (x_c − x_body)`. Restore user-set static solids first: keep `userCellKind` separately and recompute per substep. Bodies feel no fluid force; two-way pressure-impulse coupling is OQ-S66-8.
- **Snapshot:** Slice 66 does **not** add an EGRD chunk. `activeOptionalSubsystems` must report `"eulerianFluids"` when any fluid exists. `saveWorldBytes` then returns `seUnsupportedActiveSubsystem`, and `saveCheckpoint(allowPartial = true)` sets `sfPartial`. Gate S66-9 asserts this, so the OQ-S65-7 lesson applies the other way too: the slice that later adds EGRD must flip S66-9.

## 5. Cartograph widget `universal-mac-grid-poisson3d-nim` v1.0.0
Confirmed again this wake: no grid/Poisson widget among the 52 universal widgets. Scope:
- `GridDims` (nx, ny, nz, periodic flags), cell-kind mask (fluid/solid/open).
- Matrix-free 7-point `applyPoisson(mask, dims, x, y)` with per-cell diagonal = count of non-solid neighbours (open counts toward the diagonal but contributes 0).
- `cgSolve(dims, mask, rhs, x (warm start), tol, maxIter, scratch) -> (iters, relResidual)`: order-fixed dots, mean removal when there is no open cell, zero allocations (caller-owned scratch object).
- `divergenceMac` and `subtractGradientMac` on staggered faces.
- Tests: a manufactured solution on a periodic grid (p = sin x sin y sin z, recovered to O(h²): error ratio ≥ 3.5 from n = 16 to 32); a Neumann box that leaves the true residual ≤ tol; a planted control where a wrong sign in the diagonal fails to converge; a warm start from the exact solution that converges in 0 iterations.
- Example: project a random field and print max |div|·h before and after.
- `cartograph create` → implement → `cartograph validate` → `cartograph checkin` → `cartograph install` into `cg/`. Never edit `.cartograph/library`. Not in the widget: MIC(0), rejected in Note 262.

## 6. Gates (`tests/test_slice66_eulerian_grid.nim`, every gate in f64 and f32)
| Gate | Scene | Pass criterion (f64 / f32) | Basis |
|---|---|---|---|
| S66-1 Projection | random field on periodic 16³; closed box 16³ with an interior solid box; box with one open face | max \|div\|·h ≤ 1e-9 / 1e-4 (non-solid cells) | Note 261: 1e-12 / 6e-7 |
| S66-2 Taylor–Green | 32×32×4 periodic, ν = 0.05, t = 1, CFL 0.25, evExplicit | KE-rate rel err ≤ 0.15 (MacCormack). Planted control: semi-Lag error > 2× MacCormack | Note 262: 0.107 |
| S66-3 Ghia Re = 100 | 32×32×1, z periodic, lid U = 1, ν = 0.01, evExplicit, t = 40 (hard cap; break when interior max \|Δu\|/dt < 1e-6) | u max err ≤ 0.012, v max err ≤ 0.008, u_min within 0.01 of −0.21090. f32: u ≤ 0.015, v ≤ 0.010 | Note 262: 0.0070 / 0.0036 |
| S66-3b Ghia implicit | same with evImplicit at dt = 0.5h | report u/v max error; gate ≤ 0.03 (implicit BE adds first-order viscous error; tighten after measuring) | new |
| S66-4 Hydrostatic rest | closed 16³ box, gravity, no smoke, 200 steps | max \|u\| ≤ 1e-10 / 1e-4 | projection removes a uniform body force exactly |
| S66-5 Scalar bounds | smoke sphere advected in a rotating field, 200 steps | min density ≥ 0, max ≤ initial max·(1+1e-12) (clamp). Report mass drift (no gate) | Selle clamp |
| S66-6 Buoyant plume | hot blob in a closed 24×48×24 box, 60 steps | smoke centroid height strictly increases after step 10. Planted control: ε = 0.3 gives enstrophy > ε = 0 at step 60 | Fedkiw 2001 |
| S66-7 Kinematic solid via `step()` | world with a kinematic box moving at V through a periodic channel whose fluid is initialised to V | after 50 steps max \|u − V\| ≤ 1e-9 / 1e-4 (Galilean). Solid-face no-penetration residual ≤ 1e-12. Second scene: box at V in fluid at rest gives nonzero wake KE and a finite, bounded divergence | end-to-end bar |
| S66-8 Adversarial sweep | n ∈ {8, 24, 40}, CFL ∈ {0.1, 1, 4}, ν ∈ {0, 1e-3, 0.1}, both advection modes, no forces | all values finite, div bound as S66-1, KE(t) ≤ KE(0)·(1 + 1e-6) (f32: 1e-3) at every step | dissipative scheme |
| S66-9 Determinism + snapshot | world with a fluid and rigid bodies, 30 steps | two runs equal hash; `step` == `stepParallel(T4)` hash; `saveWorldBytes` = seUnsupportedActiveSubsystem; allowPartial → sfPartial. Planted control: a 1-ULP change in one face changes the hash | §4 |
| S66-10 Zero allocations | 32³ smoke scene, 20 steps after warm-up | allocCount delta 0 (`-d:nimAllocStats` path the repo already uses in `bench_allocs`) | engine bar |

The default-suite budget is ≤ 120 s per file in release. If S66-3 exceeds it, keep 32² in the default suite and move only the f32 Ghia run behind `-d:slowTests`. Record any such move in the build note.

## 7. Build order (Cycle 263)
1. Widget (§5), validated and checked in, then installed into `cg/`.
2. `eulerian_grid.nim` standalone, then S66-1/2/4/5/8.
3. S66-3/3b Ghia.
4. World hook, kinematic solids, hash, snapshot refusal, then S66-6/7/9.
5. Allocation gate, example, bench scene.
6. Full parallel `nimble test`, then `nimble examples` (new example only, if time is short), then commit.

**Fallback if the wake runs short:** drop S66-6 vorticity confinement (keep buoyancy) and S66-3b. Never drop S66-1, S66-3, S66-7 or S66-9.

## 8. Cartograph record
- Searched: all `.cartograph/library/universal/*` widget.json files (52) for grid, Poisson, multigrid, PCG, advection, stencil, Euler and smoke. Departments: woodworking, modeling, modeling-sendcutsend-dfm-python (none applicable).
- Reuse: `universal-fp-state-hash-nim` (hash), and `convexShapeSdfWorld` from `soft/mls_mpm.nim`. That function is engine code, not a widget; a future extraction candidate is OQ-S66-9.
- Extract: `universal-mac-grid-poisson3d-nim` v1.0.0 (new).

## 9. New open questions
- **OQ-S66-8:** two-way rigid coupling through integrated face pressure impulses (Batty 2007 variational fractions).
- **OQ-S66-9:** extract convex-shape SDF evaluation into a widget, since MPM, the Eulerian grid and possibly DEM all need it.
- **OQ-S66-10:** EGRD snapshot chunk (flip S66-9 when it lands).
