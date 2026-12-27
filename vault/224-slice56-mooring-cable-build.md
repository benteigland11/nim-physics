# Note 224 — Cycle 223 (Slot 3, Build Slice 56): 3D Dynamic Mooring Lines & Subsea Cable Dynamics

**Date:** 2026-12-27
**Cycle:** 223 (Slot 3 — Even Creative Physics Exploration Track)
**Build Slice:** 56 (builds_completed: 55 -> 56)
**Prior Notes:** Note 221 (research), Note 222 (elastic catenary verification), Note 223 (spec freeze)

---

## 1. What Was Built

Implemented Build Slice 56 per the Note 223 frozen spec:

1. **NEW Cartograph widget `universal-mooring-cable3d-nim` v1.0.0** (`cg/universal_mooring_cable3d_nim/`, 572 LOC lib + 130 LOC widget tests + example). Generic `T: SomeFloat`, zero dependencies: tension-only XPBD segment constraints with axial damping, anisotropic normal/axial added mass, Morison normal/axial drag + fluid inertia, buoyancy with partial submergence, positional seabed contact with split axial/transverse Coulomb friction, clump weights and inline buoys, line-local node coordinates (float32 precision), analytic elastic catenary initialisation (free-hanging and seabed touchdown). `cartograph validate` passed (validated_at 2026-12-27T03:49:54Z, nim 2.4.4) and the widget is checked in (present in `.cartograph/library/universal/universal-mooring-cable3d-nim`). Registry/library search before build found no existing mooring/cable widget; the existing `universal-marine-hydro3d-nim` (Slice 54) is reused for wave kinematics.
2. **`src/nim_physics/fields/mooring.nim`** (75 LOC) — thin adapter live-importing the widget (zero shadow duplication): `MooringSystem[T]`, `MooringEndDesc[T]` (fixed / body-attached / free ends), vec conversions.
3. **`src/nim_physics/dynamics/world.nim`** (+~228 LOC -> 6,872 LOC) — mooring substep in `stepPostSolveSubsystemsSubstep` after rods; counted in `hasActivePostSolveSubsystems` (island-parallel stays off when active); wave sampling at `marineSystem.time - h` when marine is active; public setters (`setMooringEnvironment`, `setMooringCurrent`, line add/query); hashed in `worldStateHash`.
4. **`src/nim_physics/dynamics/snapshot.nim`** — snapshot guard returns `seUnsupportedActiveSubsystem` when moorings are active.
5. **`src/nim_physics.nim`** — exports the mooring adapter.
6. **`tests/test_slice56_mooring_cables.nim`** (1,056 LOC) — gates S56-1..S56-15 + adversarial sweep S56-A, float64 and float32, all end-to-end through `PhysicsWorld[T].step()` / `stepParallel()`.
7. **`examples/mooring_cable.nim`** — 4-line catenary spread-moored buoy in waves + current.
8. **`benchmarks/bench_suite.nim`** — new `runMooringWorldBench` row (4 lines x 32 segments + marine buoy, JONSWAP sea + current). Not timed this wake (no benchmark numbers recorded).
9. **`tests/test_slice39_packaging_and_dedup.nim`** — Gate 4 ledger updated to 48/48 cg widgets live-imported (47 src + 1 bench).

## 2. Measured Verification (`nimble test`, full suite, this wake)

- **Full suite:** 57 test files, 844 `[OK]`, 0 `[FAILED]`, `EXIT=0`, elapsed 2,815 s.
- **S56-1 catenary shape (f64):** rms/sag N=8/32/128 = 0.42122% / 0.02679% / 0.00171%, convergence order 1.987. (f32: 0.42575% / 0.03950% / 0.07364% — f32 floor at N=128.)
- **S56-2 seabed touchdown (X=350 m, N=40):** f64 rms/depth 0.0258%, top-tension rel err 0.1181%, max penetration 0; f32 0.0420% / 0.7093% / 0.
- **S56-3..9:** tension-only slack, stretch/submerged weight/partial submergence/buoyant line, steady current drag, wave-driven Wheeler-zone dynamics, axial-vs-transverse seabed friction, moored marine buoy two-way coupling, snap loads — all pass f64 and f32.
- **S56-10 determinism:** S == T1 == T4 == T8 across canonical / coloredScalar / coloredSimd solve orders; f64 hash FB037CFB23FC6856, f32 hash E1272A507B2A7B7D; zero steady-state allocations.
- **S56-11:** static shape substep-invariant for substeps 1..16. **S56-12:** snapshot guard verified.
- **S56-13 added-mass periods (f64):** none T_trans 4.7388 s vs 4.7578 s theory (0.40%), T_ax 0.4216 vs 0.4209 (0.17%); isotropic 6.8852 vs 6.9129 (0.40%), 0.6122 vs 0.6116 (0.10%); anisotropic 6.8852 vs 6.9129 (0.40%), 0.5256 vs 0.5250 (0.12%).
- **S56-14 clump/buoy (f64):** inline buoy y=23.780 m, kink 117.55 deg, vertical balance err 0.2599%; clump y=-34.404 m, kink 31.10 deg, err 0.0021% (f32: 0.9311% / 0.6510%).
- **S56-15:** free-line horizontal momentum conserved.
- **S56-A adversarial sweep:** EA x N x substeps = 48 cases, depth x current x mu = 60, mass ratio x dt = 9, wave steepness = 4; each S == T1 == T4 == T8 — passes f64 and f32.
- **Example:** `examples/mooring_cable.nim` (-d:release) runs 3 s; line tensions 8.4–14.3 kN; final hash 0x24912D13E08B39B7.

## 3. Cartograph Ledger
- Searched: `.cartograph/library/` for mooring / cable / catenary / rope / morison — none. Reused: `universal-marine-hydro3d-nim` (waves). Extracted: `universal-mooring-cable3d-nim` v1.0.0 (validated + checked in). Gate 4: 48/48 live-imported.

## 4. New Open Questions
- Snapshot/restore for mooring state (currently guarded with `seUnsupportedActiveSubsystem`).
- Island-parallel path with moorings active (currently disabled when any post-solve subsystem is active).
- f32 catenary accuracy floor at high N (S56-1 N=128 error rises to 0.074%) — consider compensated summation or per-line double-precision accumulators.
- Benchmark timing for the new mooring row not yet recorded.

## 5. Next
- **Cycle 224 (Slot 0)** begins Build Slice 57 research — **odd = Hardening, Usability, Performance & External Validation track** (pull from the Hardening & Usability Backlog).
