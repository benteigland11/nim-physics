# 110 — Deformable Mesh Radiative Patch Tracking & Thermal Expansion Area Coupling

**Cycle:** 109 (Slot 1 — Build Slice 28 Research Part B)  
**Date:** 2026-12-20  
**Prototype:** `vault/prototypes/cycle109_deformable_radiative_patches_proto.nim`  
**Related Notes:** `105-dynamic-bvh-view-factors.md`, `106-thermoelastic-expansion-and-gough-joule-snh.md`, `107-slice27-preflight.md`, `108-slice27-build-results.md`, `109-participating-media-fluid-radiation.md`

---

## 1. Motivation & Problem Statement

In Build Slice 27 (`src/nim_physics/fluid/view_factors.nim`, `multiphysics_world.nim:769-801`), `RadiativePatch[T]` supports only rigid parametric primitives (`rpkQuad`, `rpkDisc`, `rpkSphere`), and `syncRadiativeEnclosurePoses` maps `MpKindSoft` bodies by computing a vertex centroid with `identityQuat[T]()` and a **frozen patch area**. This breaks down for three core soft-body and cloth multiphysics regimes:

1. **Active Thermal Expansion Area Coupling ($A(T) = A_0 \theta(T)^2$):** Under Slice 27's multiplicative thermoelastic expansion $\mathbf{F}_{\text{th}}(T) = \theta(T)\mathbf{I} = e^{\alpha_L(T - T_{\text{ref}})}\mathbf{I}$, a soft body's surface area scales as $\theta(T)^2$. Freezing the radiative area under-predicts Stefan–Boltzmann radiative exchange by $(1 - \theta^{-2})$ (e.g. **77.7%** initial flux error at $\theta^2 = 4.48$, causing a **119.01 K** mid-transient temperature error in Exp 4).
2. **Bending, Folding & Self-Shadowing Cavities:** Folding cloth shields, inflating bladders, and thermal bimorphs rotate surface normals, stretch/shear triangles, and form concave self-reflecting cavities (hohlraum emissivity enhancement $\varepsilon_{\text{eff}} > \varepsilon$) that rigid centroid proxies cannot represent.
3. **Collapsed / Degenerate Mesh Elements:** Under severe compression or element inversion, a triangle's area $A_i = \frac{1}{2}|\mathbf{e}_1 \times \mathbf{e}_2|$ can drop to $0$. Passing $A_i = 0$ into Sinkhorn–Knopp or Gebhart–Oppenheim Cholesky ($\mathbf{M} = \operatorname{diag}(\mathbf{A}) - \mathbf{R}^{1/2}\mathbf{S}\mathbf{R}^{1/2}$) makes $\mathbf{M}$ singular and crashes Cholesky.

---

## 2. Formulation & Numerical Design

### 2.1 `rpkTriangle` Patch Primitive & Zero-Allocation Soft-Body Binding
Extend `RadiativePatchKind` with `rpkTriangle` storing world-space vertices `v0, v1, v2: Vec3[T]`, cached previous-refresh vertices `lastV0, lastV1, lastV2: Vec3[T]`, cached `lastArea: T`, unit normal `nrm: Vec3[T]`, active flag `active: bool`, and mesh vertex indices `vertIdx: array[3, int32]`:
- **Direct Soft-Body Sync:** `syncRadiativeEnclosurePoses` updates `v0..v2` in $O(1)$ per patch directly from `softs[own].origin + softs[own].localPos[vertIdx[k]]` with **zero heap allocations** (supporting both `sb.tris` for cloth and `c.softBinds[own].triVerts` for tetrahedral soft bodies).
- **Double-Sided Thin Cloth Shields:** Thin reflective cloth ($\varepsilon \ll 1$) uses paired opposing single-sided `rpkTriangle` patches `(v0, v1, v2)` and `(v0, v2, v1)` sharing the same `thermalOwn` DOF — preserving Slice 27's strict zero-phantom-transmission guarantee without splitting bulk thermal inertia.
- **Vertex + Area Dirty Thresholding:** A triangle patch marks the enclosure dirty if:
  $$\max_{k \in \{0,1,2\}} \|\mathbf{v}_k - \mathbf{v}_k^{\text{last}}\| > \text{posEps} \quad \text{or} \quad |A - A^{\text{last}}| > \text{areaEps} \cdot \max(A, A^{\text{last}})$$
  `lastV0..2` and `lastArea` are updated **only** when a refresh executes, preventing silent drift accumulation across small steps.

### 2.2 Watertight Ray–Triangle Intersection (Woop–Benthin–Wald 2013)
Standard Möller–Trumbore (1997) suffers from floating-point crack leakage along shared edges of triangulated meshes when barycentric coordinates $(u, v)$ round slightly negative. We adopt **Woop, Benthin & Wald (2013)** watertight shear-space intersection:
- Select dominant ray axis $k_z = \arg\max(|d_x|, |d_y|, |d_z|)$, cyclic $(k_x, k_y)$, swapping $(k_x, k_y)$ if $d_{k_z} < 0$ to preserve right-handedness.
- Shear shifted triangle vertices $(\mathbf{v}_k - \mathbf{o})$ into ray space and evaluate edge functions $(U, V, W)$ in `float64` (for both `T = float32` and `T = float64`, eliminating `f32` edge-function cancellation).
- Front-face culling: for CCW triangles with outward normal $\mathbf{n} = \frac{\mathbf{e}_1 \times \mathbf{e}_2}{|\mathbf{e}_1 \times \mathbf{e}_2|}$, a ray hits the front face ($\mathbf{d}\cdot\mathbf{n} < 0$) iff $U \ge 0,\; V \ge 0,\; W \ge 0$ and $\det = U + V + W > 0$.

### 2.3 4D QMC Triangle Area Sampling: Heitz (2019) vs Turk (1990)
Empirical testing on the 12-triangle unit cube revealed a **sampler-specific interaction**:
- **`qskHalton4D` + Heitz (2019) low-distortion map** achieves the lowest overall view-factor RMS (**`1.0641e-03`** vs `1.1402e-03` with Turk $\sqrt{u_0}$), because Halton's dyadic/triadic elementary intervals align cleanly with Heitz's diagonal mirror fold.
- **`qskRobertsR4` + Turk (1990) $\sqrt{u_0}$ map** achieves **`1.3795e-03`** (f64) / **`1.3820e-03`** (f32), beating `qskRobertsR4` + Heitz (**`1.9544e-03`**), because Heitz's piecewise fold along $b_2 - b_1 = 0$ perturbs Roberts' linear Kronecker lattice.
- **Architectural Rule:** Default to Heitz (2019) under `qskHalton4D` and Turk (1990) under `qskRobertsR4` / `qskPrng`.

### 2.4 Degenerate / Zero-Area Patch Masking in Sinkhorn–Knopp & Gebhart–Oppenheim
When $A_i \le A_{\min}$ (default $10^{-12}\text{ m}^2$):
1. Mark `p.active = false`, set `p.area = 0`, skip `p` in both ray emission and BVH leaf intersection.
2. In Sinkhorn–Knopp, zero inactive rows/columns of $\mathbf{S}$ and hold $d_i = 1.0$.
3. In Gebhart–Oppenheim Cholesky, pin $M_{ii} = 1.0$ and $M_{ij} = M_{ji} = 0.0$ for inactive $i$, and zero $W_{ij}, W_{ji}, w_{\text{amb}, i}$.
This keeps $\mathbf{M}$ strictly SPD with zero `NaN`s and zero interference with active patches.

### 2.5 Thermoelastic–Radiative First-Law Conservation under Deforming Areas
Because $\mathbf{W}(\mathbf{q}^n)$ is symmetric ($W_{ij} = W_{ji} \ge 0$) at every frozen-geometry substep $n \to n+1$ regardless of how patch areas $A_i(\mathbf{q}^n)$ changed from step $n-1$, internal radiative exchanges cancel identically ($\sum_{i,j} \sigma W_{ij}(T_j^4 - T_i^4) = 0$) inside the monolithic SPD thermal PCG, preserving First-Law energy conservation to machine precision (~$10^{-16}$) and Second-Law entropy generation ($\Delta S_{\text{gen}} \ge 0$).

---

## 3. Empirical Prototype Verification

Verified via `vault/prototypes/cycle109_deformable_radiative_patches_proto.nim` across `float64` & `float32`, `--mm:arc` & `--mm:orc`, `SSE2` & `-march=native` (`AVX2`) with `-ffp-contract=off`, and `-d:nimAllocStats`:

| Experiment | Metric | `float64` | `float32` | Notes |
|---|---|---|---|---|
| **Exp 1: Cube12 QMC** | `Halton4D + Heitz` RMS ($N=4096$) | `1.0641e-03` | `1.0641e-03` | Best overall; `3.36–3.65 Mrays/s` |
| **Exp 1: Cube12 QMC** | `RobertsR4 + Turk` RMS ($N=4096$) | `1.3795e-03` | `1.3820e-03` | Beats `RobertsR4 + Heitz` (`1.9544e-03`) |
| **Exp 1: Watertightness** | 10,000 edge-aimed rays on Ico80 | Möller: **`608` leaks**<br>Woop: **`0` leaks** | Möller: **`741` leaks**<br>Woop: **`0` leaks** | **100% crack elimination** at ~3–6% cost |
| **Exp 1: Ico80 Closed** | 81,920 QMC rays, rowSum | `0` leaks, `[1.0, 1.0]` | `0` leaks, `[1.0, 1.0]` | `1.30–1.38 Mrays/s` |
| **Exp 2: Zero-Area Trap** | Collapsed + $10^{-14}\text{ m}^2$ tris | Naive: **FAIL**<br>Masked: **PASS** (`0` NaN) | Naive: **FAIL**<br>Masked: **PASS** (`0` NaN) | `maxRecip = 0.0`, `inactiveW = 0.0` |
| **Exp 3: V-Groove Cavity** | $\varepsilon_{\text{eff}}$ ($\varepsilon=0.30$, $180^\circ \to 30^\circ$) | `0.30000 -> 0.65546` | `0.30000 -> 0.65533` | Matches/exceeds Sparrow–Lin `0.62348` |
| **Exp 3: Cloth Baffle** | $W_{01}$ ($\varepsilon=0.10$, fold $0^\circ / 45^\circ / 85^\circ$) | `0.000e+00 / 0.1123 / 0.1735` | `0.000e+00 / 0.1123 / 0.1735` | Strict zero phantom transmission at $0^\circ$ |
| **Exp 4: Area ODE** | $T(4\text{ s})$ vs RK4 (`420.80 K`) | Frozen err: **`119.01 K`**<br>Live err: **`20.41 K`** | Frozen err: **`119.01 K`**<br>Live err: **`20.41 K`** | **$5.8\times$** reduction; `maxFL = 7.276e-17` |
| **Exp 5: Coupled Enclosure** | 30 steps ($A: 2.16 \to 6.13\text{ m}^2$) | `maxRelFL = 2.464e-16`<br>13 refresh / 17 hits | `maxRelFL = 4.928e-16`<br>13 refresh / 17 hits | `(0, 0)` steady-state allocs (ARC & ORC) |
| **Bitwise Determinism** | `ARC SSE2 == ORC SSE2 == ARC AVX2` | `0x487ab809d3c4ee79` | `0x17e25e81a05449dd` | 100% bit-identical across all builds |

---

## 4. Cartograph Audit & Build Slice 28 Plan

Searched `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/universal/` (`rg` over `widget.json`):
- No existing deformable triangle-patch radiative view-factor or Woop–Benthin–Wald watertight ray–triangle widget exists.
- **Build Slice 28 Cartograph Upgrade Plan (combined Part A Note 109 + Part B Note 110):**
  - `universal-view-factor3d-nim` (**v1.0.0 -> v1.1.0**): add `rpkTriangle` patches, Woop–Benthin–Wald watertight ray–triangle intersection, sampler-matched Heitz/Turk triangle mapping, active-patch zero-area masking, plus Note 109's `absorptanceSafe`, Beer–Lambert BVH attenuation, 3D DDA voxel grid, and symmetrized Hottel–Gebhart Cholesky.
  - `universal-rheology3d-nim` (**v1.8.0 -> v1.9.0**): active-patch-safe Sinkhorn–Knopp & Gebhart–Oppenheim Cholesky + Note 109's `absorptanceSafe` & P1/Rosseland participating-media kernels.
  - `universal-pbf-fluid3d-nim` (**v1.10.0 -> v1.11.0**) & `universal-fluid-coupling3d-nim` (**v1.10.0 -> v1.11.0**): participating-media P1 diffusion + deformable `rpkTriangle` soft-body sync in `syncRadiativeEnclosurePoses`.

---

## 5. Proposed Slice 28 Part B Verification Gates (`DMR-1..DMR-5`)

- **`DMR-1` (Watertightness & QMC Accuracy):** 10,000 shared-edge rays on closed triangulated mesh yield **0 leaks** under Woop–Benthin–Wald (`f64` & `f32`); 12-triangle unit cube RMS $\le 1.5\times 10^{-3}$ at $N=4096$.
- **`DMR-2` (Zero-Area Degenerate Patch Safety):** Collapsing $\ge 1$ triangle to $A = 0$ keeps Sinkhorn–Knopp & Gebhart–Oppenheim Cholesky SPD with `0` `NaN`s, `maxRecip == 0.0`, and `inactiveW == 0.0`.
- **`DMR-3` (Concave Hohlraum & Double-Sided Cloth Baffle):** V-groove $\varepsilon_{\text{eff}}$ increases monotonically with closing angle ($0.30 \to >0.60$ at $30^\circ$); double-sided reflective cloth baffle achieves strict `W01 == 0.0` when closed.
- **`DMR-4` (Active Thermal Expansion Area Coupling):** Expanding SNH soft-body cube inside hot 6-wall enclosure increases $A_{\text{soft}} \propto \theta(T)^2$ and $W_{01}$ monotonically with `relFirstLaw <= 1e-14` (`f64`) / `1e-6` (`f32`).
- **`DMR-5` (Zero Steady-State Allocs & Bitwise Determinism):** `(allocCount: 0, deallocCount: 0)` across mixed cache-hit & refresh frames (ARC & ORC) and identical `S == T1 == T4 == T8 == ARC == ORC == AVX2` FNV-1a hashes.

---

## 6. References

1. S. Woop, C. Benthin, and I. Wald, "Watertight Ray/Triangle Intersection," *Journal of Computer Graphics Techniques (JCGT)*, **2**(1), 65–82, 2013.
2. E. Heitz, "A Low-Distortion Map Between Triangle and Square," *HAL-02073696 / EGSR*, 2019.
3. G. Turk, "Generating Random Points in Triangles," in *Graphics Gems*, Academic Press, 24–28, 1990.
4. E. M. Sparrow and S. H. Lin, "Absorption of Thermal Radiation in a V-Groove Cavity," *Int. J. Heat Mass Transfer* **5**(11), 1111–1115, 1962.
5. J. R. Howell, M. P. Mengüç, and R. Siegel, *Thermal Radiation Heat Transfer*, 7th ed., CRC Press, 2020 (Ch. 5–6: Enclosure & Cavity Exchange).
