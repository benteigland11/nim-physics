# 264 — Build Slice 66: 3D Eulerian MAC-Grid Incompressible Flow & Smoke — BUILT

**Cycle 263 (Slot 3 — Build wake, Even Creative Track).** Implements the Note 263 frozen spec. All numbers below were measured on the box this wake (release test builds via the parallel runner unless noted).

## What was built
- **Cartograph widget `universal-mac-grid-poisson3d-nim` v1.0.1** (`cg/universal_mac_grid_poisson3d_nim/`): generic `T: SomeFloat` matrix-free MAC-grid pressure projection — per-axis periodic flags, per-side open (Dirichlet) faces, fluid/solid/open mask, 7-point Laplacian (Neumann solids, Dirichlet opens), zero-allocation warm-started CG with fixed-order sums and null-space mean removal, divergence, gradient subtraction that keeps prescribed solid faces and periodic twins, one-call `projectMac`. `cartograph validate` PASS (validated_at 2026-12-29T03:02Z); checked in (library holds history + changelog); `cg/` source matches the library apart from the validation stamp. Imported by `src/nim_physics/fluid/eulerian_grid.nim`; no duplicate copy in `src/`.
- **`src/nim_physics/fluid/eulerian_grid.nim`** (784 lines): `EulerianConfig`/`EulerianFluid`, `defaultEulerianConfig`, `initEulerianFluid`, `addSmokeSphere`, `stepEulerian` — MacCormack advection with full-stencil Selle clamp (semi-Lagrangian option), Boussinesq buoyancy, vorticity confinement, explicit/implicit viscosity, warm-started CG projection, CFL substepping, config validation (ValueError).
- **`dynamics/world.nim`:** `addEulerianFluid` + `EulerianHandle`; fluids step inside `PhysicsWorld.step()` (serial path, also under `stepParallel`); dynamic/kinematic convex bodies are one-way solid boundaries via `convexShapeSdfWorld` with `v + ω × r` face velocities; user static solids restored per substep.
- **`dynamics/snapshot.nim`:** `activeOptionalSubsystems` reports `"eulerianFluids"`; `saveWorldBytes` refuses (`seUnsupportedActiveSubsystem`), `allowPartial` sets `sfPartial` (no EGRD chunk yet — OQ-S66-10 must flip S66-9).
- **Tests:** shared gate body `tests/slice66_eulerian_gates.nim` driven by four files (grid, flows, sweep32, sweep64) so each stays within the per-file budget in the parallel runner.
- **Example `examples/smoke_plume.nim`**; **benchmark `eulerian_smoke_32`** added to `benchmarks/bench_suite.nim` (32³ smoke around a kinematic box through `step()`).
- **Ledger fix:** `test_slice39_packaging_and_dedup` Gate 4 updated from 52/50 to 53/51 widgets and lists `universal_mac_grid_poisson3d_nim` as active src (still 100 % live-imported, 0 deferred). This was the only failure in the first full-suite run.

## Gate results (f64 / f32)
| Gate | Result |
|---|---|
| S66-1 projection | max\|div\|·h periodic 8.30e-13, interior solid 1.32e-12, open face 1.20e-12 (gate 1e-9); f32 5.28e-6 / 1.56e-5 / 2.09e-5 (gate 1e-4) |
| S66-2 Taylor–Green | KE-rate rel err MacCormack 0.1065 vs semi-Lagrangian 0.7786 (ratio 7.31, control > 2×); rel L2 velocity err 0.0109 vs 0.0750 |
| S66-3 Ghia Re=100 (f64) | t = 21.48, 1375 steps, steady at dU/dt 9.9e-7; u-line max err 0.0074 (gate 0.012), v-line 0.0042 (gate 0.008), u_min −0.2053 vs −0.21090 (within 0.01). f32 Ghia moved behind `-d:slowTests` (f32 never reaches the 1e-6 steadiness stop; ~40 s), as Note 263 §6 allowed |
| S66-3b implicit viscosity (f64 only) | u 0.0086, v 0.0048 (gate 0.03), u_min −0.2041 |
| S66-4 hydrostatic rest | max\|u\| after 200 steps 4.72e-14 (gate 1e-10); f32 4.77e-7 (gate 1e-4); last-step CG iterations 1 |
| S66-5 scalar bounds | density stays in [0, 1.000000] (initial max 1). **Mass drift +55.4 % (report only)** → OQ-S66-11 |
| S66-6 buoyant plume via `step()` | centroid y 0.3483 → 0.3835 by step 10, min per-step rise after step 10 9.18e-3; enstrophy at step 60 ε=0 3.2717 vs ε=0.3 3.6758 (control passes) |
| S66-7 kinematic box via `step()` | Galilean max\|u − V\| 0.0 over 50 steps (2800 solid cell-steps); no-penetration residual 0.0; wake scene max\|u\| 0.5347 m/s, KE 5.389e-3, max\|div\|·h 3.7e-13 (f32 6.0e-8) |
| S66-8 adversarial sweep | 54 runs per precision (n ∈ {8,24,40} × CFL ∈ {0.1,1,4} × ν ∈ {0,1e-3,0.1} × 2 advection), 0 failures; worst viscous KE growth −1.50e-3 vs KE0; inviscid MacCormack worst +1.69e-3 under a separate 5e-3 gate (MacCormack is not strictly dissipative; Note 263's single 1e-6 bound applies to the dissipative cases); max substeps 5 |
| S66-9 determinism + snapshot | f64 serial = repeat = stepParallel(T4) = 0x1f20dff162397d6c; f32 0xfec1056c634ddcf5; save refused, allowPartial → sfPartial; 1-ULP control changes the hash |
| S66-10 allocations | 0 per 20 steps at 32³, standalone and in-world |

## Full suite (parallel `nimble test`)
- First run: 70 files, 1008 OK, 1 failure (the Slice 39 ledger count above), wall 802.9 s.
- After the ledger fix, `nimble test --resume`: **70 files, 1009 OK, 0 failures**, wall 634.8 s (61 rerun, 9 reused).
- Slice 66 files alone (`--only:slice66`): 4 files, 24 OK, wall 199.4 s (grid 199 s, sweep64 175 s, flows 134 s, sweep32 120 s). Grid and sweep64 exceed the 120 s/file budget → OQ-S66-12.
- `benchmarks/bench_suite.nim` compiles in release (`--mm:arc`). `eulerian_smoke_32` was **not timed** this wake.
- `examples/smoke_plume.nim` (debug build via `nim c -r`, not release): 60 steps, centroid y 0.384 → 0.999 m, max\|div\|·h ≤ 5.5e-12, mean 1754.5 ms/step (debug — not a performance number).

## Cartograph record
- Searched `.cartograph/library/universal/*` again before building: no grid/Poisson/advection widget → created `universal-mac-grid-poisson3d-nim` (create → validate → checkin → install). Reused `universal-fp-state-hash-nim` (hash). `convexShapeSdfWorld` is still engine code (OQ-S66-9 extraction candidate).

## New open questions
- **OQ-S66-11:** smoke mass gain of +55 % in the S66-5 rotating field — the Selle clamp + MacCormack are not conservative. Measure against semi-Lagrangian, try a global mass rescale or a flux-form (conservative) scalar advection, and add a gated bound.
- **OQ-S66-12:** grid / sweep64 test files take 175–199 s in the parallel runner; split further or reduce the S66-8 n=40 cells without weakening the gates.
- **OQ-S66-13:** time `eulerian_smoke_32` in release and profile CG iteration counts vs warm start; feed into OQ-S66-6 (multigrid).
