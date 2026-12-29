# Note 271: Slice 68 Spec Freeze, Two-Way Rigid-Body ↔ Eulerian MAC-Grid Coupling

**Cycle 270 (Slot 2: Slice 68 Spec Freeze, Even Creative Physics Track).** Builds on Note 269 (research) and Note 270 (probe). The build is Cycle 271.

## 0. Decisions
- **D1: Matrix-free coupled CG.** Each coupled body adds the term `(ρ_f/h)·Jᵀ M⁻¹ J` to the existing Poisson operator. The Jacobian is never assembled, so no O(n⁴) fill (Robinson-Mosher et al. 2008).
- **D2: Hydrostatic splitting** (Note 270). The solve carries only dynamic pressure. A coupled body receives explicit buoyancy `−ρ_f·V_vox·g`, where V_vox is the volume of the solid cells rasterized for that body this substep. Fluid gravity (`applyGravity`) is skipped while any two-way body is registered. With uniform density in a closed or periodic grid, gravity only adds a hydrostatic field, so the velocity result is unchanged. Boussinesq smoke forces (`buoyAlpha`, `buoyBeta`) still act on the fluid.
- **D3: Closed and periodic grids only** (closes OQ-S68-5 for Slice 68). Enabling two-way coupling on a grid with any `ebOpen` side or `eckOpen` user cell raises `ValueError`. A grid that becomes open later is rejected at step time with an `npApi`-style `NumericalError`, not a silent fallback.
- **D4: Binary voxel faces.** The probe gives C_a within 10 % of 0.5 at D/h ≥ 8. Face fractions remain open as OQ-S68-1/6.
- **D5: Coupling state lives on the fluid, not the rigid arena** (closes OQ-S68-4). The registration list and per-body telemetry belong to `EulerianFluid`. They are included in `hashEulerianFluid` and covered by the Slice 67 checks. EGRD snapshots stay refused (Slice 66), so arena snapshot bytes are unaffected.
- **D6: Step placement** (closes OQ-S68-3). The fluid runs in the existing post-solve world substep (`stepEulerianSubstep`), after rigid integration and contacts. The fluid treats body velocity implicitly; contacts on the next substep resolve penetration (staggered, as for MPM and DEM). Eulerian worlds already take the serial path (`canRunIslandParallel` is false), so `stepParallel` gives the same result by construction.
- **D7: Waking.** A coupled sleeping body is woken whenever its fluid impulse exceeds the sleep threshold (`|Δv| > sleepLinThreshold·h`). In practice, every step where it touches moving fluid.

## 1. Files
- `cg/universal_mac_grid_poisson3d_nim` **v1.1.0** (minor): add `cgSolveOp*[T, Op](g, mask, rhs, x, tol, maxIter, s, op: var Op)`, where `Op` provides `proc applyExtra(op: var Op; x: openArray[T]; y: var openArray[T])` and adds to y. Dispatch is static generic: no closures, no allocations. `cgSolve` must stay bit-identical; implement it as `cgSolveOp` with a no-op `Op`, or leave it untouched. New widget tests: no-op equals `cgSolve` bitwise, an SPD rank-1 extra term matches a dense reference, and 0 allocations. Validate, then `cartograph checkin --bump minor --no-publish`.
- **New widget `universal-rigid-face-coupling-nim` v1.0.0** (extraction):
  - Types: `CouplingFace[T] = object cell: int32; axis: int8; sign: int8; r: array[3,T]` (face centre minus COM) and `BodyCoupling[T]`, which holds `faces: seq[CouplingFace[T]]`, `invMass: T`, `invInertiaWorld: array[9,T]`, and `area: T`.
  - Procs: `gatherWrench(bc, p): array[6,T]` (J p), `scatterJT(bc, U, scale, y)`, `applyLowRank(bc, p, scale, y)`, and `closedSurfaceResidual(bc)` (|J·1|).
  - Pure, generic over `T: SomeFloat`, no engine imports. Tests and an example (the sphere of Note 270) included. Run `cartograph create --language nim --domain universal rigid-face-coupling`, validate, and check in with `--no-publish`. First confirm again that no equivalent exists in `.cartograph/library` (none as of Cycle 270).
- `src/nim_physics/fluid/eulerian_grid.nim`: config field, registration storage, coupled projection, telemetry and hashing.
- `src/nim_physics/dynamics/world.nim`: registration API, rasterization per body id, impulse application, buoyancy, waking.
- `src/nim_physics/dynamics/world_numerical.nim`: post-step checks on the new telemetry (§5).
- Tests:
  - `tests/test_slice68_two_way_coupling.nim` (f64), with a `.nims` like the Slice 67 files.
  - `tests/test_slice68_two_way_coupling32.nim` (f32).
  - `tests/test_slice68_two_way_sweep.nim` (adversarial sweep, both precisions).
  - Each file must finish in ≤ 120 s in the parallel runner (OQ-S66-12 lesson). Keep grids ≤ 32³, except one 48³ case.
  - Update `tests/expected_ok.tsv`.
- `examples/eulerian_buoyancy_tank.nim`: three spheres (ρ_s/ρ_f = 0.5, 1, 4) in a 32³ tank. Prints their heights over time; the heavy sphere settles on the floor and the light one reaches the lid.
- `benchmarks/`: add scene `eulerian_two_way_32` (32³, 3 coupled spheres) to `bench_suite.nim`.

## 2. Public API
```nim
# EulerianConfig[T]
fluidDensity*: T        # ρ_f in kg/m³; default 1000. Used only by two-way coupling.

proc setEulerianTwoWay*[T](w: var PhysicsWorld[T]; fh: EulerianHandle; body: BodyHandle; enabled = true)
  # ValueError: open grid (D3), non-dynamic body, sensor, invalid handle, or fluidDensity not finite and > 0.
proc eulerianTwoWayBodies*[T](w: PhysicsWorld[T]; fh: EulerianHandle): seq[BodyHandle]   # for tests and tools
proc eulerianFluidWrench*[T](w: PhysicsWorld[T]; fh: EulerianHandle; body: BodyHandle): tuple[force, torque: Vec3[T]]
  # Last substep's pressure force and torque plus buoyancy on the body (N, N·m). Zero if not coupled.

# EulerianFluid[T], low-level and test-facing
proc projectVelocityCoupled*[T](f: var EulerianFluid[T]; dt: T; bodies: var openArray[BodyCoupling[T]];
                                 vel: var openArray[array[6, T]])   # updates fluid faces and body velocities
```
- Bodies not registered keep today's one-way kinematic behaviour, bit-identically.
- `couplesRigidBodies = false` disables both one-way and two-way coupling. Registering two-way bodies on such a fluid raises `ValueError`.

## 3. Algorithm per world substep (two-way fluid)
1. `resetCellsFromUser`. Rasterize every one-way body as now. Rasterize each two-way body with `markEulerianSolid`, also recording the body index per solid cell in a per-fluid `solidOwner: seq[int32]` (−1 otherwise). If two bodies claim a cell, the first registered wins, deterministically.
2. For each two-way body b, build `BodyCoupling`:
   - faces between a fluid cell and a solid cell owned by b (periodic wrap respected);
   - `r` = face centre minus body COM, using the minimum image across periodic axes;
   - `invMass` and world `invInertia` taken from the arena;
   - `V_vox` = number of owned cells × h³.
   - Scratch storage is reused, so 0 allocations in steady state after warm-up.
3. **Buoyancy (D2):** `v_b += h_sub·(−ρ_f·V_vox·g)·invMass` before the fluid substeps.
4. Fluid substeps (`nSub` CFL loop, unchanged), each:
   - advect, apply forces with fluid gravity skipped per D2, apply viscosity;
   - set coupled faces to the rigid velocity `(v_b + ω_b × r)·n` from the current body velocity;
   - right-hand side `−h²·div(u*)/dt_s` over fluid cells;
   - `cgSolveOp` with an `Op` that runs `applyLowRank(bc, p, ρ_f/h, y)` for every body;
   - subtract the gradient on fluid–fluid faces;
   - `U_b += dt_s·ρ_f·M_b⁻¹·(J_b p)`, where p is kinematic pressure and `P = ρ_f p`;
   - set coupled faces to the updated rigid velocity.

   The cells stay fixed during the CFL substeps, and only velocities change.
5. Write the new `(v, ω)` back to the arena. Store the wrench telemetry `Σ_s ρ_f J p / nSub` plus buoyancy, and wake the body per D7.

**Scaling identity** (derived in Note 270 and the widget convention): `L p + (ρ_f/h)·Jᵀ M⁻¹ J p = −h²·div/dt`, with J columns `h²·[d; r × d]`.

## 4. Gates
| Gate | Setup | Pass |
|---|---|---|
| **S68-1 Neutral buoyancy** | ρ_s = ρ_f sphere (R = 4h) centred in a closed 32³ tank, gravity on, 120 world steps at 1/60 s. | Step 1: |v| = 0 exactly (zero right-hand side). After 120 steps: |v| ≤ 1e-12 m/s (f64) and ≤ 1e-5 (f32); |Δx| ≤ 1e-10·h (f64). |
| **S68-2 Probe parity and added mass** | `projectVelocityCoupled` from rest with the Note 270 geometry (N=32, R=4; N=64, R=8; N=64, R=4), ρ_s ∈ {0.01, 0.1, 0.5, 0.9, 1.1, 2, 8, 100}. | Reproduces Note 270's C_a to ≤ 1e-6 relative (0.5629, 0.5475, 0.5454). C_a is identical across density ratios to ≤ 1e-9 relative (f64). C_a ∈ [0.50, 0.60] for D/h ≥ 8, and does not increase with D/h at N/D = 4. f32 matches f64 to ≤ 1e-4. |
| **S68-3 Momentum** | Fully periodic 32³, zero gravity, fluid at rest, sphere at v₀ = (0.3, 0.1, −0.2) m/s, with and without ω₀. | Single coupled projection: total momentum `ρ_f·h³·Σ_fluid faces u + m·v` changes by ≤ 1e-9 relative (f64), ≤ 1e-4 (f32). Over 60 steps, record the drift and require ≤ 5 %; advection is not conservative. |
| **S68-4 Energy** | Periodic box, zero gravity, inviscid, sphere launched. | Fluid plus body kinetic energy never rises step-to-step by more than 1e-9 relative (f64). The record lists the per-step ratio. |
| **S68-5 Stability** | Closed 32³ tank with ρ_s/ρ_f ∈ {0.001, 0.01, 100, 1000}, dt ∈ {1/240, 1/60, 1/15} s; 120 steps. | No NaN or Inf, no `NumericalError`, and speeds ≤ the terminal-velocity bound `|g|·t`. CG never hits `cgMaxIter`. Light bodies rise and heavy bodies sink in 100 % of cases. |
| **S68-6 Symmetry** | Sphere sinking along the vertical centreline of a closed tank. | |ω| ≤ 1e-10 rad/s and lateral drift ≤ 1e-9·h over 120 steps (f64). |
| **S68-7 End-to-end world** | Spheres and a box (ρ = 0.5, 2, 4) plus one one-way kinematic paddle in a 32³ tank; 240 steps through `step` and `stepParallel`. | Heavy bodies end resting on the floor (contact active, penetration ≤ the Slice 43 bound), light bodies reach the top wall, `step` and `stepParallel` hashes are equal, two repeat runs are bitwise identical, and `eulerianFluidWrench` is finite. A sleeping heavy body hit by a jet wakes. |
| **S68-8 Compatibility** | All Slice 66 Eulerian scenes and the 20 finite scenes of Slice 67 with no two-way registration. | Hashes are bit-identical to the Slice 67 commit `6f8acc5`. The poisson widget's no-op path is bitwise equal. |
| **S68-9 Validation and errors** | Open grid (D3); NaN body velocity on a coupled body; `fluidDensity` 0, −1 and NaN. | `ValueError` on registration; pre-step `npPreStep` on the NaN; the Slice 67 rollback flow works with coupled bodies. |
| **S68-10 Allocations and performance** | 32³ with 3 bodies, after 10 warm-up steps; release timing in bench. | 0 allocations per step. Record ms/step and CG iterations versus the same scene one-way (no limit, record only). |

**Adversarial sweep** (`test_slice68_two_way_sweep.nim`):
- density ratio {0.01, 0.5, 2, 100} × sphere radius {3h, 6h} × grid h {0.02, 0.05} m × precision {f32, f64};
- one rotated box per density ratio;
- one body touching a wall, which yields an open face list on one side; the closed-surface identity must then hold only for faces present.

Required: 0 crashes, the correct rise or sink direction, finite telemetry, and serial = parallel.

## 5. Numerical validation (Slice 67)
- Pre-step: `cfg.fluidDensity` is checked in `chk(nsEulerian, i, f, cfg)`.
- Post-step: wrench telemetry, `solidOwner` (integers, skipped) and coupled body velocities. Coupled body velocities are already covered by the body checks.
- A NaN from the coupled solve must latch `npPostStep nsEulerian`, with the field name given.

## 6. Cartograph
- **Reuse:** `universal-mac-grid-poisson3d-nim` (bump to v1.1.0 for the operator hook), `universal-finite-check-nim` (validation), the existing `cg/` state-hash widget.
- **Extract:** `universal-rigid-face-coupling-nim` v1.0.0. Engine code must import it from `cg/`, with no duplicate copy in `src/`. Keep Gate 4 in `test_slice39_packaging_and_dedup.nim` green.
- No publish, deploy, release or merge.

## 7. Build checklist for Cycle 271
1. Make sure `.cartograph` is linked, and search the library for coupling or low-rank widgets.
2. Do the widget v1.1.0 hook and its tests, then validate.
3. Extract the new widget and its tests, then validate.
4. Add the config field, registration storage and hashing.
5. Implement the coupled projection (§3) and the world hook.
6. Add the numerical-validation coverage.
7. Write the tests (S68-1..10 and the sweep), the example and the bench scene.
8. Run `nimble test --only:slice68`, then the full parallel `nimble test`, then `nimble verify_pkg` and the examples.
9. Record everything in Note 272, then bump the cycle and builds counters and commit.

If time runs short, priority is S68-2, S68-1, S68-3, S68-7, S68-8 first. Never commit a red suite.

## 8. Open questions after freeze
- OQ-S68-1/6: face fractions (C_a accuracy).
- OQ-S68-5: open boundaries and free surface. Deferred, since D3 restricts coupling to closed and periodic grids.
- OQ-S68-7: should the coupled body be sub-cycled with the fluid CFL substeps for positions too? Today only velocities change inside the CFL loop.
- OQ-S68-8: is two-way coupling for MPM, DEM or granular compatible with this face-coupling widget?
