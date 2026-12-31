# 321 — Build Slice 80 attempt 1 (Cycle 319, Slot 3, Even Creative Track): NOT landed

Date: 2026-12-31 (wake fired 03:44 ET; earlier interrupted wakes 01:50–03:32 ET wrote most of the code).
Status: work committed on branch `slice80-wip` (commit 7c8a28f), **not merged to main**. `cycle` stays 319 and `builds_completed` stays 79, so the next wake is again a build wake that resumes this branch.

## What exists on slice80-wip
- `src/nim_physics/fluid/cfd_dem.nim` (742 lines), `src/nim_physics/dynamics/world_cfd_dem.nim` (278 lines), `dynamics/snapshot_cfd_dem.nim`; hooks in world.nim, snapshot.nim, eulerian_grid.nim, granular/dem.nim; public API `coupleGranularFluid`, `voidFraction`, `cfdDemStats` (Note 320).
- Widget **universal-cfd-dem-closures-nim 1.0.0** (validated 2026-12-31T06:51Z, checked in to the library, installed in `cg/` and imported by `fluid/cfd_dem.nim`).
- Local patch to the installed copy `cg/universal_spatial_hash3d_nim` (reusable merge-sort scratch, no per-query allocation) and the same pattern in `granular/dem.nim` contact ordering. The cg/ patch is NOT yet a new widget version: bump + validate + checkin before merge (Cartograph rule: no silent divergence from the library).
- Tests: `tests/slice80_cfd_dem_gates.nim` + 12 `test_slice80_*` files (f32 and f64). Ledger tests updated (Slice 39 widget count 61→62 / 60 active; Slice 69 tracked .nims 85→97).
- `examples/fluidized_bed.nim` (576 grains, 2×40×2 column, inflow at 2·U_mf). Measured run: settled mean grain height 35.384 mm, interior ε 0.4678, Ergun U_mf 10.2701 mm/s, after 0.3 s mean height 40.469 mm (×1.144), continuity residual 1.746e−12 1/s.
- Bench scene `cfd_dem_bed` in `benchmarks/bench_suite.nim` (288 grains, 8×16×8, warm-up 60): f32 6.32 ms/step, f64 7.83 ms/step, **0.00 allocs/step**, hash re-validated.
- README feature line.

## Gate results (measured this wake, logs build/test_runs/current)
| Gate | f64 | f32 |
|---|---|---|
| S80-1 closures | max rel 1.187e−15; Gidaspow jump at ε=0.8 −3.880 % | 3.236e−7 |
| S80-2 settling | worst rel 9.51e−3 (limit 3 %) | 9.39e−3 |
| S80-3/4 momentum + dissipation | full-step momentum ≤ 8.6e−17, exchange 0, dKE < 0, slip ∈ [0.857, 0.992]; planted control 1.12e−8 fails as intended | momentum ≤ 4.0e−8 |
| S80-5 packed Ergun | ratio 1.036 / 1.011 / 0.978 at U/U_mf 0.25 / 0.5 / 0.9 | same to 4 digits |
| S80-6 fluidized | ΔP vs W/A rel 1.09e−2 (1.3 U_mf), 4.12e−2 (2 U_mf); knee U_mf rel 7.31e−2 vs Ergun | 7.34e−2 |
| S80-7 hindered (RZ, limit 15 %) | 9.34e−2 / 8.09e−2 / 2.97e−2 / 1.83e−2 at ε 0.6/0.7/0.8/0.9 | 9.65e−2 … |
| S80-8 continuity | closed 1.31e−11, periodic 2.84e−11 (limit 1e−9) | 1.00e−6 / 3.79e−6 (limit 1e−4) |
| S80-9 determinism | 1/4/8 workers bit-identical; snapshot continuation identical; **0 allocations** over 60 steady steps coupled and uncoupled | same |
| **S80-10 adversarial** | **FAIL: 10/81 cases overspeed** (no non-finite, no bad ε) | **FAIL, same 10 cases** |

Full suite (before S80-10 was wired in): `publish.sh run-locked -- nimble test` → 135 files, [OK] 1240, failures 0 (wall 497.3 s, --resume after ledger fixes).

### Fixes made this wake
- S80-9 allocation gate measured only 10 steps right after a 10-step warm-up, inside the packing transient where DEM contact arrays still grow capacity (probe: per-step allocations 0 7 0 … 1 1 … 1 up to step ~35, then 0 for 60/150/300-step warm-ups, both precisions). Gate now warms up 60 steps and requires **0** allocations over a 60-step window (longer window, same zero requirement).
- S80-10's gate proc existed but was never called by any test file; it is now run from `test_slice80_settling*.nim`. That is how the failure surfaced.

## S80-10 failure detail (f64; f32 matches to 5 digits)
Criterion (Note 320): no grain in quiescent fluid above 1.1·v_t (Schiller–Naumann). Two grains near a shared face, 3×4×3 closed tank, 4 steps.
| ρp/ρf | d | cell/d | Δt | max v/v_t |
|---|---|---|---|---|
| 1.05 | 0.1 mm | 1.5 | 1/240 | 1.423 |
| 1.05 | 0.1 mm | 1.5 | 1/60 | 1.554 |
| 1.05 | 0.1 mm | 3 | 1/240 | 1.219 |
| 1.05 | 0.1 mm | 3 | 1/60 | 1.386 |
| 2.5 | 0.1 mm | 1.5 | 1/240 | 1.562 |
| 2.5 | 0.1 mm | 1.5 | 1/60 | 1.807 |
| 2.5 | 0.1 mm | 3 | 1/240 | 1.248 |
| 2.5 | 0.1 mm | 3 | 1/60 | 1.503 |
| 2.5 | 0.5 mm | 1.5 | 1/60 | 1.180 |
| 2000 | 0.1 mm | 1.5 | 1/60 | 1.153 |

Pattern: only small grains (particle response time τp = ρp d²/18μ ≈ 0.6–1.4 ms in water) at Δt ≫ τp and coarse-ish cells; **never at Δt = 1/2000** and never at cell/d = 8.

Hunches for the next build wake (unverified, must be probed):
1. **Δt ≫ τp overshoot.** β is frozen at the start-of-step slip and gravity/buoyancy/pressure enter explicitly, so one big step can carry a grain past v_t before drag catches up. Check v/v_t per step (is it a first-step spike that decays?) and compare against the exact exponential relaxation v_t(1 − e^{−Δt/τp}).
2. **Entrainment.** At cell/d ≤ 3 the two grains load one cell to solid fraction ~0.3, so they drag their cell's fluid down; absolute |v| then exceeds single-grain v_t even though the slip is right. Measure slip |u_f − v_p|/v_t alongside |v_p|/v_t. If slip ≤ 1.1 and the excess is collective fluid motion, the gate's "quiescent fluid" premise does not hold for this scene, and that question goes to the spec, not to a loosened number.
Fix order: measure (1) vs (2) first; implement an exact-exponential (analytic) drag velocity update if (1); do not change the 1.1 limit.

## Cartograph (this wake)
- Searched `.cartograph/library/` for drag / closure / void-fraction / porous widgets: universal-cfd-dem-closures-nim (ours, 1.0.0) and universal-fluid-coupling3d-nim (pairwise-implicit impulse) are the reuse; nothing new needed for the allocation fix.
- Pending: version bump of universal-spatial-hash3d-nim with the scratch merge sort (patched copy in cg/), validate + checkin before Slice 80 merges.

## New open questions
- **OQ-S80-10:** S80-10 overspeed at Δt ≫ τp: overshoot vs entrainment (see hunches).
- **OQ-S80-11:** promote the cg/ spatial-hash patch to universal-spatial-hash3d-nim 1.x+1 (validate, checkin) or revert it.
