# Build Slice 29 Results — Conjugate Boiling, Vapor-Plume Buoyancy, Subcooled Condensation & Optical Coupling

**Cycle:** 115 (Slot 3 — Build Wake)  
**Date:** 2026-12-21  
**Pre-flight spec:** `vault/115-slice29-preflight.md`  
**Research foundation:** `vault/113-conjugate-boiling-and-nukiyama-pcg.md`, `vault/114-vapor-plume-condensation-and-optical-coupling.md`

---

## 1. Summary of What Was Built

1. **3-Phase Conservative Enthalpy & $C^0$ Nukiyama Boiling Curve (`src/nim_physics/fluid/rheology.nim`):**
   - Extended `ThermalPhaseDef[T]` with boiling/vapor fields (`latentHeatVap`, `tBoilLo`, `tBoilHi`, `specificHeatVapor`, `conductivityVapor`, `rhoVapor`, `surfaceTension`, `rohsenowCsf`, `rohsenowN`, `zuberK`, `berensonK`, `wallEmissivity`, `vaporBuoyancyKind`, `vaporSlipRatio`, `vaporBubbleDiam`, `vaporDragKind`, `condensationKind`, `condensationScale`, `vaporAbsorptionKappa`, `vaporScatterSigma`) while preserving full backward compatibility when `latentHeatVap <= 0`.
   - Added `hasBoilingPhase`, `evalEnthalpyState3Phase`, `enthalpyFromTemp3Phase`, `evalNukiyamaLandmarks` (Zuber CHF + Berenson Leidenfrost), `evalNukiyamaWallBoiling` ($C^0$-continuous Rohsenow nucleate, log-linear transition, Berenson film + radiative floor, and **Positive Majorant** tangent $G_{\text{maj}} = A \max(h_{\text{sec}}, |\partial q''/\partial T_w|)$), `voidFractionFromMassFrac`, `evalVaporBuoyancyAccel` (`vbkMixtureBoussinesq` / `vbkVirtualMass`), `evalVaporSlipDragRate` (Harmathy / Schiller–Naumann composite), `evalRanzMarshallCondensationG`, `evalVaporOpticalProps`, and `evalFluxLimitedP1Weight` (Levermore–Pomraning blackbody-bounded symmetric P1 conductance).

2. **PBF Fluid Boiling, Plume Buoyancy, Stiff Drag & Condensation (`src/nim_physics/fluid/pbf_solver.nim`):**
   - Added lazy zero-overhead `vaporFrac: seq[T]` (remains `len == 0` when `hasBoilingPhase == false`), wired into Morton Z-order permutation and particle add/init paths.
   - Upgraded `applyThermalImplicitPcg` to use **incremental conservative `dH`** updates during 3-phase Picard iterations (preventing plateau collapse on narrow vaporization bands), symmetric Ranz–Marshall bulk condensation edges inside the monolithic SPD thermal PCG, and flux-limited blackbody-bounded P1 radiative conductance.
   - Wired void-fraction buoyancy and unconditionally stable semi-implicit pairwise momentum-conserving drift-flux drag across all integration paths (serial, parallel, and coupled).

3. **Conjugate Wall Boiling & Vapor-Optical Voxel Coupling (`src/nim_physics/fluid/multiphysics_world.nim`, `src/nim_physics/fluid/view_factors.nim`):**
   - Coupled $C^0$ Nukiyama conjugate wall boiling with Positive Majorant SPD linearization and incremental `dH` Picard updates into `applyCoupledThermalImplicitPcg` across heated rigid/soft/static walls.
   - Added zero-allocation `rasterizeFluidVaporToVoxelGrid` with `kappaDirtyEps` change gating and `markVoxelMediaDirty` on `DynamicRadiativeEnclosure[T]` so heterogeneous vapor plumes attenuate radiative enclosures without per-step redundant BVH/DDA rebuilds.

4. **Test Suite (`tests/test_slice29.nim`):**
   - Added 9 comprehensive verification gates (`BOIL-1`, `BOIL-2`, `PLUME-1`, `PLUME-2`, `COND-1`, `OPT-1`, `REG-1`, `ALLOC-1`, `DET-1`) tested in both `float64` and `float32`.

---

## 2. Verification & Measured Invariants

### 2.1 Slice 29 Gate Results (`tests/test_slice29.nim`, Release ARC/ORC + `-d:nimAllocStats` + AVX2)

| Gate | Description | `float64` Measured | `float32` Measured | Status |
| :--- | :--- | :--- | :--- | :--- |
| **BOIL-1** | 3-phase enthalpy, 1D Neumann–Stefan front & $C^0$ Nukiyama landmarks | `StefanErr=0.057%`, `CHF=1.1078 MW/m^2 @ 19.90K`, `Leid=19.016 kW/m^2 @ 85.94K`, `C0 jumps=1.11e-11 / 2.35e-11` | `StefanErr=0.057%`, `CHF=1.1078 MW/m^2 @ 19.90K`, `Leid=19.016 kW/m^2 @ 85.94K`, `C0 jumps=7.90e-07 / 2.16e-06` | **PASS** |
| **BOIL-2** | Coupled solid-wall quench across `Film -> Transition -> CHF -> Nucleate` | `regimes=3/3`, `Tw_end=377.02K`, `maxFv=0.00092`, `maxRelFL=5.345e-16` | `regimes=3/3`, `Tw_end=377.02K`, `maxFv=0.00092`, `maxRelFL=1.688e-08` | **PASS** |
| **PLUME-1 & PLUME-2** | Void-fraction buoyancy, Harmathy/SN stiff drag & pairwise momentum conservation | `maxBuoy=1.9963g`, `vHarm=0.239708 m/s`, `stiffEqErr=1.81e-16`, `pairMomErr=0.00e+00` | `maxBuoy=1.9963g`, `vHarm=0.239708 m/s`, `stiffEqErr=5.43e-08`, `pairMomErr=0.00e+00` | **PASS** |
| **COND-1** | Symmetric Ranz–Marshall subcooled bulk condensation in SPD PCG | `fv: 0.02 -> 0.000000` (monotone), `T=(362.69, 361.18)` vs `Teq=361.93`, `maxRelFL=0.000e+00` | `fv: 0.02 -> 0.000000` (monotone), `T=(362.69, 361.18)` vs `Teq=361.93`, `maxRelFL=0.000e+00` | **PASS** |
| **OPT-1** | Vapor-fraction voxel rasterization, `kappaDirtyEps` gating & flux-limited P1 | `wLim/Aface=1.0000 (<=1.0)`, `voxRefreshes=10/40`, `hits=30/40 (75.0%)` | `wLim/Aface=1.0000 (<=1.0)`, `voxRefreshes=10/40`, `hits=30/40 (75.0%)` | **PASS** |
| **REG-1** | Slice 28 regression & 0-byte `vaporFrac` overhead when disabled | `vaporFrac.len=0`, `hash=0xC71C7486920C1CD1` | `vaporFrac.len=0`, `hash=0x308AB982D92D752A` | **PASS** |
| **ALLOC-1** | Steady-state zero heap allocations (`-d:nimAllocStats`, ARC & ORC) | `S=(0, 0)`, `T4=(0, 0)` | `S=(0, 0)`, `T4=(0, 0)` | **PASS** |
| **DET-1** | Bitwise determinism (`S == T1 == T4 == T8 == DBG == ARC == ORC == AVX2`) | `0x0D6EE7A2D841A3B3` | `0x804F1F5613DC4C9E` | **PASS** |

### 2.2 Full Regression Suite (`nimble test`)

- **Result:** **30/30 test suites passed (566 `[OK]` tests, 0 failures, exit code 0)** across all Layers 0–6 including `tests/test_slice29.nim`.

---

## 3. Cartograph Widget Audit, Reuse & Extraction

- Audited `.cartograph/departments/` (no physics department) and `.cartograph/library/universal/` before implementing; confirmed zero duplicate boiling, 3-phase enthalpy, Nukiyama curve, drift-flux buoyancy, Ranz–Marshall condensation, or vapor-optical widgets.
- Upgraded, validated (`cartograph validate`), and checked in (`cartograph checkin`) 3 reusable widgets:

| Widget ID | Version | Summary of Additions | Validation Status |
| :--- | :--- | :--- | :--- |
| `universal-rheology3d-nim` | `1.9.0 -> 1.10.0` | 3-phase conservative enthalpy, $C^0$ Nukiyama pool boiling + Positive Majorant, slip-ratio void fraction, vapor buoyancy, Harmathy/SN drag, Ranz–Marshall condensation conductance, vapor-optical $\kappa_a(\alpha_v)$ & flux-limited P1 weight | **Valid** & checked in (advisory warnings only for pre-existing physical constants) |
| `universal-pbf-fluid3d-nim` | `1.11.0 -> 1.12.0` | Lazy `vaporFrac`, incremental `dH` 3-phase Picard update, void-fraction buoyancy & semi-implicit drag, symmetric Ranz–Marshall condensation & flux-limited P1 helpers | **Valid** & checked in (0 warnings) |
| `universal-fluid-coupling3d-nim` | `1.11.0 -> 1.12.0` | Conjugate Nukiyama wall boiling Positive Majorant SPD coupling & `kappaDirtyEps`-gated vapor-to-voxel optical rasterization helpers | **Valid** & checked in (advisory warning only for pre-existing `FcStefanBoltzmannSigma`) |

---

## 4. Newly Discovered Open Questions (Next Research Cycle: Cycles 116–119)

1. **Spectral / Multi-Band (Non-Gray) Participating Radiation (WSGGM / Box Model):** Extend gray Hottel–Gebhart & flux-limited P1 radiative transport to $K$-band Weighted-Sum-of-Gray-Gases (WSGGM) for $\text{H}_2\text{O}/\text{CO}_2$ combustion and high-temperature steam enclosures while preserving zero-allocation BVH/DDA passes.
2. **Anisotropic Scattering ($g \neq 0$, Delta-Eddington) & Specular–Diffuse Surface Reflection in Dynamic BVH Enclosures:** Extend diffuse-gray radiosity to handle mirror/polished metallic baffles ($\rho_s > 0$) and forward-scattering aerosol/droplet clouds ($\sigma_s, g$) deterministically.
3. **Two-Fluid Eulerian–Lagrangian / Multi-Species Gas–Vapor Mixture & Mass-Transfer Cavitation:** Extend single-component `vaporFrac` boiling to dissolved non-condensable gases (suppressing condensation via partial-pressure lowering) and pressure-driven Rayleigh–Plesset cavitation around fast-moving rigid/articulated hydrofoils.
