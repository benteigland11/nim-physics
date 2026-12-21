# Build Slice 28 Results — Participating-Media Fluid Radiation & Deformable Mesh Radiative Patches

**Cycle:** 111 (Slot 3 — Build Wake)  
**Date:** 2026-12-21  
**Pre-flight spec:** `vault/111-slice28-preflight.md`  
**Research foundation:** `vault/109-participating-media-fluid-radiation.md`, `vault/110-deformable-mesh-radiative-patches.md`

---

## 1. Summary of What Was Built

1. **Participating-Media Radiative Transport (`src/nim_physics/fluid/rheology.nim`, `src/nim_physics/fluid/view_factors.nim`, `src/nim_physics/fluid/pbf_solver.nim`, `src/nim_physics/fluid/multiphysics_world.nim`):**
   - Added `ParticipatingMediaKind` (`pmkNone`, `pmkOpticallyThin`, `pmkP1Diffusion`, `pmkZoneHottel`), `ParticipatingMediaConfig[T]`, `absorptanceSafe` (12-term Horner guard eliminating catastrophic `float32` cancellation down to $\tau = 10^{-8}$), `p1Extinction`, and `evalP1RadiationFlux`.
   - Extended `FluidViewFactorEngine[T]` with 3D Amanatides–Woo DDA ray marching through heterogeneous fluid extinction grids (stack-resident 64-zone buffer, zero heap allocations), telescoping Beer–Lambert attenuation $\overline{s_i s_j}$ and $\overline{s_i g_z}$, and Hottel–Gebhart participating-media exchange solver (`solveParticipatingExchange`).
   - Coupled participating fluid–wall and P1 fluid–fluid radiative diffusion directly into the monolithic SPD thermal PCG (`applyCoupledThermalImplicitPcg`, `thermBuildRhsDiagWorker`, `thermSpmvWorker`, `thermConservFluxWorker`), including multi-scale `float32` PCG convergence stability at $C_g / C_w = 10^{-4}$ and Picard gating when P1/participating radiation is active.
   - Preserved bit-identical vacuum fast path (`pmkNone`, no `rpkTriangle` patches) matching Slice 27 hashes exactly.

2. **Deformable Mesh Radiative Patches (`src/nim_physics/fluid/view_factors.nim`, `src/nim_physics/fluid/multiphysics_world.nim`):**
   - Added `rpkTriangle` patch kind with Woop–Benthin–Wald (2013) watertight ray–triangle intersection, `Halton4D + Heitz` and `RobertsR4 + Turk` 4D QMC sampling, and active-patch masking ($A_i > A_{\min}$) in Sinkhorn–Knopp and Hottel–Gebhart solvers so collapsed/zero-area triangles never produce NaNs or singular Cholesky factors.
   - Wired live `SoftBody` triangle vertex, normal, centroid, and area synchronization in `syncRadiativeEnclosurePoses` with dirty-checking over triangle vertices, areas, and fluid media fields, plus zero-allocation BVH refit.

3. **Regression Caught & Fixed During Full-Suite Verification:**
   - Running the full 29-suite regression caught an indentation bug in `thermSpmvWorker` (`src/nim_physics/fluid/pbf_solver.nim`): the newly inserted `if ctx.hasP1:` block sat at 4 spaces between `if tpI.enabled:` and `if ctx.hasStaticTherm and ctx.hasSbTemp:` (6 spaces), accidentally nesting static thermal walls under `ctx.hasP1`. That caused `test_slice22.nim` (`MPT-1 f32`) and `test_slice23.nim` (`HTW-2`) to fail when `hasP1 == false`.
   - Moving `if ctx.hasP1:` after the `if ctx.hasStaticTherm and ctx.hasSbTemp:` block (keeping static thermal walls inside `if tpI.enabled:`, matching `thermBuildRhsDiagWorker` and `thermConservFluxWorker`) restored 29/29 passing suites with 0 failures.

---

## 2. Verification & Measured Invariants

### 2.1 Slice 28 Gate Results (`tests/test_slice28.nim`, Release ARC + `-d:nimAllocStats`)

| Gate | Description | `float64` Measured | `float32` Measured | Status |
| :--- | :--- | :--- | :--- | :--- |
| **PMR-1** | Parallel gray plates, 20-zone P1 vs analytical $\Psi_{\text{P1}}$ & asymmetric optically-thin $T_g$ | `maxRelErrP1=2.273e-10`, `Psi(10)=0.111111`, `rowClose=0.000e+00`, `T_g=955.536578 K` (exact `955.539092`, `relAsym=2.632e-06`) | `maxRelErrP1=1.556e-08`, `Psi(10)=0.111111`, `rowClose=2.980e-08`, `T_g=955.536574 K`, `relAsym=2.636e-06` | **PASS** |
| **PMR-2** | `absorptanceSafe` cancellation guard ($\tau \in [10^{-8}, 10^{-2}]$) | $\tau=10^{-8}$: `safe=0.000e+00` vs `naive=1.077e-09` | $\tau=10^{-8}$: `safe=1.077e-09` vs `naive=1.000e+00` (100% cancellation cured) | **PASS** |
| **PMR-3** | 3D QMC BVH + heterogeneous DDA telescoping, reciprocity, closure, concentric spheres | `k=0.1/1.0/5.0`: `tele<=1.110e-16`, `recip=0.00e+00`, `close=0.00e+00`; spheres `ratio=4.00000`; baffle+DDA `tele=4.441e-16`, `close=2.22e-16` | `k=0.1/1.0/5.0`: `tele<=1.110e-16`, `recip=0.00e+00`, `close<=3.15e-08`; spheres `ratio=4.00000`; baffle+DDA `tele=3.331e-16`, `close=1.49e-08` | **PASS** |
| **DMR-1** | Woop–Benthin–Wald watertightness & 12-tri cube QMC RMS | `leaks=0/10000`; `Halton4D RMS=1.0641e-03`, `RobertsR4 RMS=1.3795e-03` | `leaks=0/10000`; `Halton4D RMS=1.0641e-03`, `RobertsR4 RMS=1.3820e-03` | **PASS** |
| **DMR-2** | Degenerate zero-area triangle masking (vacuum & participating) | `NaNs=0`, `recip=0.0e+00`, `inactiveW=0.0e+00` | `NaNs=0`, `recip=0.0e+00`, `inactiveW=0.0e+00` | **PASS** |
| **DMR-3** | Concave V-groove hohlraum $\varepsilon_{\text{eff}}$ & double-sided reflective cloth baffle | $\varepsilon_{\text{eff}}$: `0.30000 -> 0.65670` (`monotone=true`); cloth `W01`: `0.0 -> 0.11243 -> 0.17343` | $\varepsilon_{\text{eff}}$: `0.30000 -> 0.65703` (`monotone=true`); cloth `W01`: `0.0 -> 0.11243 -> 0.17343` | **PASS** |
| **PMR-4** | Monolithic SPD PCG multi-scale ($C_g/C_w = 10^{-4}$, 100 steps) First & Second Law | `relFL=2.119e-16`, `minSGen=8.5562e+01 J/K` | `relFL=8.758e-07`, `minSGen=1.3038e+02 J/K` | **PASS** |
| **DMR-4** | Live `SoftBody` thermal expansion (48 tris) + participating fluid DDA enclosure | `A: 1.5000->1.6829`, `Wws: 0.3274->0.3556`, `Wgs: 0.7968->0.9056`, `relFL=3.892e-16`, `minSGen=2.2444e+02` | `A: 1.5000->1.6829`, `Wws: 0.3273->0.3556`, `Wgs: 0.7968->0.9056`, `relFL=6.185e-08`, `minSGen=2.2445e+02` | **PASS** |
| **PMR-5/6, DMR-5, ALLOC-1, DET-1** | Steady-state allocations & bitwise determinism (`S == T1 == T4 == T8`) | `allocs=(0, 0)`; PMR `0xffe6c7dc1b1b16ae`; DMR `0xa61868a752e93bd5` | `allocs=(0, 0)`; PMR `0xda3ebe9de7b78f69`; DMR `0x44579ae91844134f` | **PASS** |
| **REG-1** | Vacuum path (`pmkNone`, no `rpkTriangle`) bit-identical to Slice 27 | `0xb966d13904228950` (exact match) | `0x807fdb2236e1f633` (exact match) | **PASS** |

### 2.2 Full Suite & Allocation Benchmarks
- **Full `tests/test_*.nim` suite:** **29 / 29 PASS, 0 FAIL** (539 `[OK]` assertions across all 29 suites, including `test_slice28.nim` in Debug, Release ARC + `-d:nimAllocStats`, and Release ORC).
- **`nimble bench_allocs`:** Exit code `0` (`0.00 allocs/step` across all benchmarks).

---

## 3. Cartograph Reuse & Widget Upgrades

Searched `.cartograph/departments/` and `.cartograph/library/universal/` before implementing; no duplicate participating-media or watertight triangle view-factor widgets existed. Upgraded, validated, and checked in all 4 planned widgets locally (no production deployment, release, or merge touched):

| Widget | Version Bump | Summary of Upgrade | Validation & Check-In |
| :--- | :--- | :--- | :--- |
| `universal-rheology3d-nim` | `1.8.0 -> 1.9.0` | Added `ParticipatingMediaKind`, `ParticipatingMediaConfig`, `absorptanceSafe`, `p1Extinction`, `evalP1RadiationFlux`, `MinActiveRadiativePatchArea` | **Valid** & checked in (advisory warnings overridden for physical constants `StefanBoltzmannSigma` & `MinActiveRadiativePatchArea`) |
| `universal-view-factor3d-nim` | `1.0.0 -> 1.1.0` | Added `rpkTriangle`, Woop–Benthin–Wald watertight ray–triangle intersection, `RobertsR4` sampling, 3D DDA participating-media marching, degenerate triangle masking, and Hottel–Gebhart participating exchange | **Valid** & checked in (0 warnings) |
| `universal-pbf-fluid3d-nim` | `1.10.0 -> 1.11.0` | Added P1 radiative diffusion & participating-media fluid thermal helper kernels | **Valid** & checked in (0 warnings) |
| `universal-fluid-coupling3d-nim` | `1.10.0 -> 1.11.0` | Added deformable mesh radiative patch sync & participating-media coupling helpers | **Valid** & checked in (advisory warning overridden for pre-existing `FcStefanBoltzmannSigma`) |

---

## 4. Newly Discovered Open Questions (Next Research Cycle: Cycles 112–115)

1. **Conjugate Boiling / Evaporation Mass Transfer & Buoyancy-Driven Vapor Plumes:** Couple nucleate/film boiling latent heat sinks (Rohsenow / Nukiyama-style wall heat flux curves), phase-change interface mass transfer (Stefan condition), and vapor-fraction buoyancy with heated rigid/soft walls and radiative enclosures.
2. **Spectral / Multi-Band (Non-Gray) Participating Radiation (WSGGM / Box Model):** Extend gray Hottel–Gebhart & P1 radiative transport to $K$-band Weighted-Sum-of-Gray-Gases (WSGGM) for $\text{H}_2\text{O}/\text{CO}_2$ combustion and high-temperature steam enclosures while preserving zero-allocation BVH/DDA passes.
3. **Anisotropic Scattering ($g \neq 0$, Delta-Eddington) & Specular-Diffuse Surface Reflection in Dynamic BVH Enclosures:** Extend diffuse-gray radiosity to handle mirror/polished metallic baffles ($\rho_s > 0$) and forward-scattering aerosol/droplet clouds ($\sigma_s, g$) deterministically.
