# Note 320 — Build Slice 80 SPEC FREEZE: unresolved CFD-DEM, grains ↔ MAC-grid fluid (Cycle 318, Slot 2, Even Creative Track)

Inputs: Note 318 (research), Note 319 (probes). Goal: DEM grains (`granular/dem.nim`) and Eulerian MAC fluids (`fluid/eulerian_grid.nim`) inside one `PhysicsWorld` exchange momentum through void fraction, reproducing settling, packed-bed pressure drop and fluidization within the gates below, end to end through `w.step` / `w.stepParallel`.

## Where it hooks in (read this wake)
- `stepPostSolveSubsystemsSubstep` (world.nim:7132) runs `stepGranularSubstep` then `stepEulerianSubstep` every substep; `step` and `stepParallel` share it, and granular systems run serially. World fields: `granularSystems`, `eulerianFluids` (world.nim:224–225); `addEulerianFluid` at world.nim:6836.
- `projectVelocity` / `projectMac` in eulerian_grid.nim call the mac-grid-poisson3d widget; `cgSolveOp` (widget) solves (A + E)x with A = unit-weight −h²∇² and a user `applyExtra` operator E.

## Module layout
- **`src/nim_physics/fluid/cfd_dem.nim`** (new, generic `T: SomeFloat`): re-exports the closures from the new widget `cg/universal_cfd_dem_closures_nim`, plus
  - `CfdDemClosure* = enum cdGidaspow, cdDiFelice, cdSchillerNaumann` (default **cdGidaspow**; Schiller–Naumann = isolated-grain, no ε correction).
  - `CfdDemConfig*[T]`: `closure`, `epsMin` (default 0.35), `fluidViscosity` μ (Pa·s; must equal ρ_f·nu of the fluid, checked at coupling time), `pressureForce` (bool, default true: model A −V_p∇p on grains), `enabled`.
  - `FaceEpsOp*[T]` implementing `applyExtra`: y_c += Σ_nonsolid n (ε_f − 1)(x_c − x_n). Symmetric; A + E SPD for ε_f > 0.
  - `depositVoidFraction`, `sampleFluidVel`, `spreadImpulse` — trilinear on cell centres for ε and per MAC component on face lattices; spread uses the identical weights (transpose).
- **`src/nim_physics/dynamics/world_cfd_dem.nim`** (included by world.nim, like world_thermal.nim). Public API:
  - `proc coupleGranularFluid*[T](w: var PhysicsWorld[T]; gh: GranularHandle; fh: EulerianHandle; cfg = initCfdDemConfig[T]()): CfdDemHandle`
  - `proc voidFraction*[T](w; ch: CfdDemHandle): lent seq[T]`, `proc cfdDemStats*[T](w; ch): CfdDemStats[T]` (momentum exchanged, drag work, max ε change, ∇·(εu) residual, cg iters).
  - A world with no coupling takes the old code path: same hashes, 0 extra allocations.
- **Snapshot:** coupling config + per-coupling ε of the previous substep in a new `CFDM` section (ε_prev is needed for ∂ε/∂t). Old snapshots without the section load unchanged.

## Algorithm per world substep h (only when a coupling exists)
1. ε_prev ← ε; deposit ε from grain volumes (transpose trilinear), clamp to [epsMin, 1]. Face ε_f = mean of the two cells (solid neighbour: the fluid cell's value).
2. For each grain (fixed grain order = index order, deterministic): sample u_f at the grain; slip w = u_f − v_p; β from the closure, frozen at this slip (P1: exact at steady state). Effective fluid mass m_f = Σ_stencil w_c ρ_f ε_c h³ divided by the max grain count of the stencil cells (Jacobi count scaling, `perBodyCount`; resolves OQ-S80-7 conservatively — must keep the slip ratio in (0, 1), gate S80-4).
3. Impulse from **`evalPorousRigidDarcyImpulse`** (universal-fluid-coupling3d-nim v1.22.0) with alphaD = β/m_f, betaF = 0, rArm = 0, invInertiaIso = 0: both phases implicit, impFluid + impSolid = 0 exactly. Grain velocity += impSolid/m_p; impFluid spread to faces as Δu_f = w_f·impFluid/(ρ_f ε_f h³).
4. Model-A pressure force: grain impulse −h V_p ∇p sampled from the last projection's pressure (zero on the first substep); its reaction is already in the fluid's ε∇p. Buoyancy from hydrostatics follows when the fluid has `applyGravity`.
5. Existing granular DEM substep (unchanged).
6. Fluid substep with the **face-ε weighted projection**: rhs = ∇·(ε_f u*) + (ε − ε_prev)/h per cell; operator A + FaceEpsOp; correction u_f −= h ∇p/ρ_f (same face weights). Velocity advection and viscosity unchanged (interstitial velocity).
- Fluid momentum is defined as Σ_faces ρ_f ε_f h³ u_f; the ledger gate uses this definition.

## Gates S80-1..11 (float32 and float64 unless marked)
| Gate | Requirement |
|---|---|
| S80-1 closures | Unit values for SN C_D, Di Felice χ and force, Gidaspow β both branches, Wen–Yu U_mf, Richardson–Zaki n, vs hand-computed constants (rel ≤ 1e−12 f64, 1e−5 f32). Report the Gidaspow jump at ε = 0.8. |
| S80-2 settling, end to end | One grain in a quiescent closed tank via `w.step`: terminal velocity within 3 % of the Schiller–Naumann value for Re_t ∈ {0.01, 1, 100}, Δt ∈ {1/60, 1/240, 1/1000}; at Re_t = 0.01 also within 3 % of Stokes. |
| S80-3 momentum ledger | Gravity off, closed periodic box, 200+ grains with random velocities: Δ(fluid + grain momentum) per step ≤ 1e−12 relative (f64), ≤ 1e−5 (f32). Planted control (f64): one spread weight × 1.001 must fail the gate. |
| S80-4 dissipation | Same box: total KE (fluid ε-weighted + grains) never increases from the exchange; slip ratio per grain stays in (0, 1). Density ratio sweep {1.05, 2.5, 2000} incl. sand/air at ε ≈ 0.4. |
| S80-5 packed bed | 3D column (periodic x,z), settled bed, inflow U ∈ {0.25, 0.5, 0.9}·U_mf(Ergun): ΔP within 10 % of Ergun at the measured bed ε. |
| S80-6 fluidization | U ∈ {1.3, 2}·U_mf: ΔP = W_buoyant/A within 5 %. U_mf from the ΔP(U) knee within 10 % of Ergun at measured ε; Wen–Yu printed, not gated. |
| S80-7 hindered settling | Periodic suspension, ε ∈ {0.6, 0.7, 0.8, 0.9}: mean settling velocity within 15 % of Richardson–Zaki (n from Re_t). |
| S80-8 continuity | max |∇·(ε_f u) + (ε − ε_prev)/h|·h/U_ref ≤ 10·cgTol each substep. |
| S80-9 determinism | step = stepParallel at 1/4/8 workers (bit-identical f64 and f32 hashes); snapshot save/restore mid-run gives the same hash; worlds without coupling keep every stored reference unchanged; 0 steady-state allocations (`nimble bench_allocs` scene added). |
| S80-10 adversarial | ρ_p/ρ_f {1.05, 2.5, 2000} × d {0.1, 0.5, 5} mm × cell/d {1.5, 3, 8} × Δt {1/60, 1/240, 1/2000}: all finite, ε ∈ [epsMin, 1], no grain in quiescent fluid above 1.1·v_t (SN). |
| S80-11 deliverables | `examples/fluidized_bed.nim` (runs in `nimble examples`), bench scene `cfd_dem_bed` in `benchmarks/bench_suite.nim`, README feature line, `nimble verify_pkg` green, full suite via `publish.sh run-locked -- nimble test` green. |
Keep tests cheap: columns about 4×40×4 cells and ≤ 600 grains; split f32/f64 into separate files like Slice 68 so the parallel runner balances them.

## Cartograph
- Reuse: `universal-fluid-coupling3d-nim` (`evalPorousRigidDarcyImpulse`), `universal-mac-grid-poisson3d-nim` (`cgSolveOp`), `universal-hertz-mindlin-contact-nim` and `universal-spatial-hash3d-nim` via DEM (unchanged).
- Extract: **`universal-cfd-dem-closures-nim`** (pure Nim, no foreign pragmas): closures (SN, Di Felice, Gidaspow, Ergun ΔP, Wen–Yu U_mf, Richardson–Zaki n), trilinear weights + transpose spread on a regular lattice, FaceEpsOp-style weighted-Laplacian extra (generic over a lattice accessor). `cartograph create` → tests + example → `cartograph validate` → `cartograph checkin` (no publish, no override of warnings), install to `cg/`, import from `src/nim_physics/fluid/cfd_dem.nim`.

## Build order (cycle 319)
1. Re-run the Cartograph search; create and validate the closures widget first (S80-1 lives in its tests too).
2. cfd_dem.nim + FaceEpsOp; unit-test the weighted projection on a 1D column (P3 numbers reproduced: ΔP 0.976 × Ergun).
3. world_cfd_dem.nim + hook in `stepPostSolveSubsystemsSubstep` (granular → exchange → fluid, only if couplings exist).
4. Gates S80-2..10, example, bench, snapshot section.
5. Full suite via run-locked; if a gate fails on physics, record it honestly and do not loosen it. If the slice can't finish in one wake, commit WIP on a branch and leave `cycle` at 319 (as Slice 79 did).

## Open questions carried
OQ-S80-3 (ε smoothing), OQ-S80-4 (grains vs rigid-body solid cells — out of scope: grains inside solid cells are clamped to epsMin and get no drag; documented), OQ-S80-5 (added mass, Basset, lift — deferred), OQ-S80-8 (bed-edge ε averaging).
