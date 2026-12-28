# Note 254 — Slice 64 probe: tangential history, α↔e inversion, neighbor-search cost

*Cycle 253 (Slot 1 — Build Slice 64 probe, Even Creative Track). 2026-12-28.*
*Prototype:* `vault/prototypes/cycle253_dem_tangential_proto.nim` (f64, `-d:release`). All numbers below were measured this wake.

## 1. Normal damping inversion α(e), which closes the Antypov dependency
- Bisection over α ∈ [0, 5] (60 iterations) on the damped Hertz ODE is enough. Because the Tsuji law is speed-independent, a single solve at v₀ = 1 m/s serves every speed and material.
- Round-trip error was ≤ 6.7e-16 for e ∈ {0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99}. Re-simulating steel at 7.3 m/s with the α found for glass gives the same e to 6 decimals.
- Table: e → α = 0.1→2.779043, 0.3→1.111737, 0.5→0.570788, 0.7→0.273279, 0.9→0.076621, 0.95→0.036892, 0.99→0.007168.
- **Decision:** the build computes α(e) by bisection once per material pair when the material is set, at about 60 × 4000 RK steps. The Antypov & Elliott analytic form is no longer needed, so OQ-S64 drops it.

## 2. Oblique sphere–wall impact (Hertz + Tsuji + Mindlin, μ = 0.3)
Normalised tangential impact ψ = v_t / (μ(1+e)v_n), with initial ω = 0. For a solid sphere (I = 2/5 mR²), rigid-body Coulomb mechanics says sliding lasts the whole contact iff ψ ≥ 7/2. In that case v_t' = v_t − μ(1+e)v_n and ω'R = (5/2)μ(1+e)v_n. This is exact and independent of tangential stiffness, so it is an analytic gate.
- **Sliding regime (ψ = 3.5…20), glass e = 0.95 and steel e = 0.9:** both tangential variants match the rigid result.
  - Displacement-history ("mindlin") variant: |rel err| in v_t' ≤ 4.8e-5 and in ω'R ≤ 1.7e-4.
  - Incremental-force ("mindlin/force") variant: ≤ 7.6e-5 and ≤ 2.7e-4.
  - The worst case is at ψ = 3.5 (the stick–slip boundary), and the error falls with ψ, to ~1e-6 at ψ = 20.
  - The contact-point tangential COR is +0.0000…+0.0003 at ψ = 3.5, which confirms the 7/2 threshold numerically.
  - e_n is reproduced exactly (0.95000 / 0.90000) under oblique loading.
- **Micro-slip regime (ψ = 0.5…3):** the contact-point tangential COR goes negative (glass: ψ=1 → −0.086 / −0.035; ψ=2 → −0.329 / −0.364; ψ=3 → −0.162 / −0.167, listed disp / incr). That is the tangential-compliance reversal Maw, Barber & Fawcett describe.
  - **The two history variants differ by up to 0.22 in e_t at ψ = 0.5** (glass: +0.775 vs +0.558).
  - This is the model sensitivity that Thornton, Cummins & Cleary (2011/2013) benchmark. Gate S64-3 cannot pick a variant without the published reference curves, which have not been retrieved yet.
- **Decision:** S64-3a (sliding regime, analytic) is frozen with tolerance ≤ 5e-4 relative at 6000 steps per contact. S64-3b (micro-slip) stays a *report-only* curve, written next to the benchmark once the reference data is in hand (OQ-S64-5). The default model is the displacement-history Mindlin spring with Coulomb-cap rescale (`xi = -f/kt`), matching LAMMPS `mindlin`.

## 3. Neighbor search cost with `universal-spatial-hash3d-nim` v1.1.0
Random loose packing (solid fraction 0.3), cell = 2r_max, best of 7 runs, rebuild + queryPairs + exact overlap filter:

| Grains | r_max/r_min | Candidates | Touching | Cand/touch | Time | Per grain |
|---|---|---|---|---|---|---|
| 1,000 | 1 | 1,099 | 1,099 | 1.0 | 661 µs | 0.66 µs |
| 1,000 | 3 | 2,896 | 1,014 | 2.9 | 889 µs | 0.89 µs |
| 10,000 | 1 | 11,435 | 11,435 | 1.0 | 7.56 ms | 0.76 µs |
| 10,000 | 3 | 30,216 | 10,261 | 2.9 | 10.27 ms | 1.03 µs |

- **Consequence:** DEM needs about 20 substeps per contact time, so rebuilding the pair list every substep would cost 7.6 ms × substeps at 10k grains. That is too slow.
- **Decision:** use a **Verlet neighbor list with a skin.** Query at 2r_max + skin, and rebuild only when the maximum displacement since the last rebuild exceeds skin/2. This is standard DEM/MD practice, as in the LAMMPS `neighbor` skin. Per-substep work drops to the pair-force loop.
- At 1:3 polydispersity, 2.9 candidates per real contact is acceptable, so a multi-level grid is not needed for Slice 64 (OQ-S64-2 deferred).
- **Cartograph usability finding:** `from …spatial_hash3d_lib import nil` fails to compile at `queryPairs` instantiation. The widget's internal `sort` needs `<` for `SpatialHashPair` to be visible at the call site. src/soft/spatial_hash.nim works around this by re-exporting `<` (lines 21–22). This is logged as OQ-S64-6 (widget fix: `mixin`/`bind` or an explicit cmp proc in `queryPairs`). The widget is not edited here, because library files are never edited in place.

## 4. Updated draft gates
- S64-2: α round-trip ≤ 1e-12 (measured 6.7e-16). The e spread over 4 decades of speed is ≤ 1e-4.
- S64-3a: sliding regime ψ ∈ {3.5, 4, 6, 10, 20}, v_t' and ω'R within 5e-4 relative of the rigid Coulomb result, through `world.step` with a static plane, in f64. f32 tolerance to be measured in Slot 2.
- S64-3b: micro-slip e_t(ψ) curve report only, until the reference data lands.
- New S64-9: Verlet-list correctness. The contact set with skin equals a brute-force O(n²) contact set at every substep over a 2 s pour (0 missed contacts), and the rebuild count is reported.

## 5. Slot 2 (Cycle 254) checklist
- Janssen column probe (moved from Slot 1): measure the saturation length λ vs μ_wall and fit-gate thresholds.
- Freeze the API: `initGranularSystem`, `addGrain`, `setGranularMaterial`, `addGranularWall`, `w.attachGranular`, the dt advisor, and contact readback.
- Freeze the world.step hook, two-way rigid coupling, the skin value and rebuild rule, and the f32 tolerances. Fix the snapshot gate as `seUnsupportedActiveSubsystem` while the system is active.
- Plan extraction of `universal-hertz-mindlin-contact-nim`: a pure contact law with α(e), t_c and a dt advisor. Gate it with S64-1..3a as widget tests.

## Open questions
- **OQ-S64-5:** retrieve the Thornton/Chung–Ooi micro-slip reference curves and choose between displacement and incremental history (they differ by up to 0.22 in e_t at ψ = 0.5).
- **OQ-S64-6:** the spatial-hash3d widget's `queryPairs` fails under `import nil` (`<` is not bound). Propose a widget patch through cg-widget.
- OQ-S64-2 deferred: 1:3 polydispersity costs 2.9 candidates per contact, which is fine for now.
