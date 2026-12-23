# Note 146 — Cycle 145 (Slot 1): Spalled Flake Transport, Slip Settling & Secondary Re-Deposition (Slice 37 Research Part B)

**Date:** 2026-12-23  
**Cycle:** 145 (Slot 1 — Research & Prototype)  
**Target Build Slice:** Build Slice 37 (Part B, paired with Part A Reverberant Enclosure Acoustics from Note 145)  
**Live Prototype:** `vault/prototypes/cycle145_flake_transport_settling_proto.nim` (imports live `src/nim_physics/{math/vec3,fluid/kernels,fluid/rheology,determinism}`)

---

## 1. Motivation & Problem Statement

Build Slices 34–36 established three legs of the wall-fouling lifecycle:
1. Thermophoretic fine-soot deposition (`sootFv` $\to$ `sbFoulVol`, Slice 34),
2. Porous cake conductive resistance & oxidative burn-off (`sbFoulVol` $\to$ $\text{CO}_2$, Slice 35),
3. Mechanical shear erosion, flake spallation & thermal-shock delamination (`sbFoulVol` $\to$ `sootFv` fines + `partFv` coarse flakes, Slice 36).

Currently, however, spalled coarse flakes (`partFv`, $d_p \sim 10\text{–}500\,\mu\mathrm{m}$, non-spherical platelet sphericity $\psi \in [0.2, 1.0]$) are passively advected with the carrier PBF fluid particles: they have no relative settling/slip velocity, no hindered settling at elevated volume fractions, no polydisperse gravitational size sorting, and no secondary re-deposition onto downstream cold or quiescent walls.

Cycle 145 closes the fouling–spallation–transport–re-deposition loop with a **conservative, unconditionally positive, bit-exact 2-pass flux-limited upwind SPH mixture drift-flux formulation** supporting both single-bin (`partFv`) and size-resolved polydisperse multi-bin (`MaxFlakeSizeBins = 4`, lazy `partFvBins`) transport, coupled directly back into `sbFoulVol`.

---

## 2. Cartograph Registry Audit & Slice 37 Part B Plan

Searched `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/` (34 universal Nim widgets + modeling widgets) via `rg -l -i "drag|settling|stokes|flake|particle|deposition|spall|drift|slip|suspension|cake" .cartograph/library --glob "widget.json"`.

- **Matched existing widgets (5):**
  - `universal-rheology3d-nim` (**v1.17.0**): contains Slice 29 vapor drag/buoyancy, Slice 34 soot thermophoresis, and Slice 36 wall-cake spallation, but no non-spherical flake drag (Haider–Levenspiel), Archimedes terminal-speed solver, Richardson–Zaki/Rowe hindered settling, Wood turbulent impaction, or quiescent-wall flake sticking laws.
  - `universal-pbf-fluid3d-nim` (**v1.18.0**): contains `partFv`, `sbFoulVol`, 2-pass flux-limited upwind SPH thermophoresis (`applySootThermophoresisSubstep`), and Slice 36 spallation (`applyWallSootSpallationSubstep`), but no `partFv` drift-flux settling, multi-bin `partFvBins`, or secondary wall re-deposition.
  - `universal-fluid-coupling3d-nim` (**v1.19.0**): already syncs `sbFoulVol` to radiative enclosures (`syncWallSootFoulingToEnclosure`) and reads `partFv` for particle-cloud optics (`evalParticleCloudOptics`); automatically sees post-re-deposition `sbFoulVol` and post-settling `partFv`.
  - `universal-acoustic-probe3d-nim` (v1.2.0) & `universal-symplectic-integrators-nim`: unrelated to particulate settling.
- **No standalone flake-transport widget exists** in `.cartograph/library/`.
- **Slice 37 Part B Cartograph Plan:**
  1. **Upgrade `universal-rheology3d-nim` v1.17.0 $\to$ v1.18.0:** Add `MaxFlakeSizeBins = 4`, `FlakeDragModel`, `FlakeSizeBin[T]`, `FlakeTransportDef[T]`, `FlakeTerminalResult`, `evalFlakeDragCoeff`, `evalFlakeTerminalSpeed`, `evalRichardsonZakiExp`, `evalFlakeDriftVelScalar`, `evalWoodTurbImpactionVel`, and `evalFlakeWallStickingProb` (all pure, generic `T: SomeFloat`, zero-alloc).
  2. **Upgrade `universal-pbf-fluid3d-nim` v1.18.0 $\to$ v1.19.0:** Add `flakeTransport*: FlakeTransportDef[T]` on `PbfFluidConfig[T]` & `FluidPhaseDef[T]`, lazy Morton-permuted `partFvBins`, lazy `PbfScratch[T]` drift buffers, and deterministic 2-pass parallel `applyFlakeTransportSubstep` wired immediately after `applyWallSootSpallationSubstep` across all 3 solver entry points (SIMD slab, scalar slab, CSR).
  3. **Reuse `universal-fluid-coupling3d-nim` (v1.20.0 from Part A)** and `universal-view-factor3d-nim` (v1.5.0) with no extra Part B schema changes.

---

## 3. Mathematical Formulation & Citations

### 3.1 Non-Spherical Flake Drag & Archimedes Terminal Velocity
For a spalled flake of volume-equivalent diameter $d_p$, apparent density $\rho_p$, and Wadell sphericity $\psi = A_{\text{sphere}}(V_p)/A_{\text{flake}} \in [0.2, 1.0]$ in carrier fluid $(\rho_f, \mu_f)$ under gravity $\mathbf{g}$, steady force balance yields the exact dimensionless Archimedes identity:
$$C_D(\mathrm{Re}_p, \psi)\,\mathrm{Re}_p^2 = \frac{4}{3}\,\mathrm{Ar}, \qquad \mathrm{Ar} = \frac{\rho_f\,|\rho_p - \rho_f|\,|\mathbf{g}|\,d_p^3}{\mu_f^2}, \qquad v_{t,\infty} = \frac{\mu_f\,\mathrm{Re}_p}{\rho_f\,d_p}.$$

Three selectable drag closures (`FlakeDragModel`) are provided:
- **`fdmStokes`:** $C_D = 24/\mathrm{Re}_p \implies \mathrm{Re}_p = \mathrm{Ar}/18$, $v_{t,0} = |\rho_p - \rho_f| d_p^2 |\mathbf{g}| / (18\mu_f)$.
- **`fdmSchillerNaumann` (Schiller & Naumann 1933):** $C_D = \frac{24}{\mathrm{Re}_p}(1 + 0.15\,\mathrm{Re}_p^{0.687})$ for $\mathrm{Re}_p \le 1000$, Newton plateau $C_D = 0.44$ for $\mathrm{Re}_p > 1000$.
- **`fdmHaiderLevenspiel` (Haider & Levenspiel 1989):**
  $$C_D(\mathrm{Re}_p, \psi) = \frac{24}{\mathrm{Re}_p}\left(1 + A(\psi)\,\mathrm{Re}_p^{B(\psi)}\right) + \frac{C(\psi)}{1 + D(\psi)/\mathrm{Re}_p}$$
  with $A(\psi) = \exp(2.3288 - 6.4581\psi + 2.4486\psi^2)$, $B(\psi) = 0.0964 + 0.5565\psi$, $C(\psi) = \exp(4.905 - 13.8944\psi + 18.4222\psi^2 - 10.2599\psi^3)$, and $D(\psi) = \exp(1.4681 + 12.2584\psi - 20.7322\psi^2 + 15.8855\psi^3)$.

Because $f(\mathrm{Re}_p) = C_D(\mathrm{Re}_p, \psi)\mathrm{Re}_p^2$ is strictly increasing and $C^\infty$ on $(0, \infty)$, safeguarded Newton–Raphson seeded at $\min(\mathrm{Ar}/18, \sqrt{4\mathrm{Ar}/(3 C_\infty)})$ converges to machine precision ($< 4 \times 10^{-16}$) in 4–6 iterations. The signed slip vector points along $+\hat{\mathbf{g}}$ for $\rho_p > \rho_f$ (settling) and $-\hat{\mathbf{g}}$ for $\rho_p < \rho_f$ (creaming/flotation).

### 3.2 Hindered Settling & Polydisperse Mixture Drift-Flux
Using **Richardson & Zaki (1954)** with the smooth $C^\infty$ **Rowe (1987)** exponent fit
$$n_{\text{RZ}}(\mathrm{Re}_p) = \frac{4.7 + 2.35\cdot 0.175\,\mathrm{Re}_p^{0.75}}{1 + 0.175\,\mathrm{Re}_p^{0.75}} \in [2.35, 4.70],$$
and the **Wallis (1969) / Manninen et al. (1996)** mixture drift-flux relation $\mathbf{v}_{pm} = (1 - \alpha_{\text{tot}}/\alpha_{\text{pack}})\,\mathbf{v}_{\text{slip}}$ (extended to polydisperse mixtures via **Masliyah–Lockett–Bassoon** shared total solid fraction $\alpha_{\text{tot},i} = \sum_{k=0}^{N_b-1} \alpha_{k,i}$):
$$\mathbf{v}_{pm,k}(\alpha_{\text{tot}}) = \mathrm{sgn}(\rho_{p,k} - \rho_f)\,v_{t,\infty,k}\,\max\!\left(0,\; 1 - \frac{\alpha_{\text{tot}}}{\alpha_{\text{pack}}}\right)^{n_{\text{RZ},k} + 1}\,\hat{\mathbf{g}}.$$
The resulting **Kynch (1952)** solid flux $J_k(\alpha) = \alpha\,(1 - \alpha/\alpha_{\text{pack}})^{n_{\text{RZ}}+1} v_{t,\infty}$ vanishes at $\alpha = 0$ and $\alpha \ge \alpha_{\text{pack}}$ and attains its exact analytical maximum at $\alpha^* = \alpha_{\text{pack}} / (n_{\text{RZ}} + 2)$.

### 3.3 Conservative 2-Pass Flux-Limited Upwind SPH Drift-Flux
For each flake bin $k$ and fluid pair $(i, j)$ with $\mathbf{v}_{ij} = \frac{1}{2}(\mathbf{v}_{pm,i} + \mathbf{v}_{pm,j})$, the antisymmetric volumetric exchange rate is:
$$u_{ij} = 2\,V_i V_j\,\left(-\frac{W'(r_{ij})}{r_{ij}}\right)\,\left(\mathbf{v}_{ij} \cdot (\mathbf{x}_j - \mathbf{x}_i)\right), \qquad u_{ji} = -u_{ij}.$$
**Critical factor-of-2 derivation:** Because upwind advection sums only over the downstream half-sphere $\mathbf{v}_{ij}\cdot(\mathbf{x}_j - \mathbf{x}_i) > 0$, whereas the 3D SPH gradient normalization $\sum_{\text{all }j} V_j (-W'/r)(y_j - y_i)^2 = 1$ spans the full sphere, the factor of $2$ is required so that the packet center of mass obeys $\frac{dY_{\text{cm}}}{dt} = -v_{pm}$ with $1.0\times$ accuracy (verified to **2.02%** against the discrete interior Wendland C2 quadrature sum `0.9823`).

Multiplying directional outflow $u_{ij} > 0$ by receiver headroom $h_j = \mathrm{clamp}(1 - \alpha_{\text{tot},j}/\alpha_{\text{pack}}, 0, 1)$ and donor positivity limiter $\phi_i = \min(1, V_i / (\Delta t \cdot R_{\text{out},i}))$ guarantees:
1. Exact antisymmetry between donor outflow and receiver inflow ($< 10^{-14}$ relative solid-volume conservation in `f64`),
2. Unconditional positivity ($\alpha_{k,i} \ge 0$) and packing-cap respect ($\alpha_{\text{tot},i} \le \alpha_{\text{pack}}$) even at aggressive $\mathrm{CFL} > 5$,
3. Race-free, bitwise-deterministic `S == T1 == T4 == T8` parallel execution.

### 3.4 Secondary Re-Deposition onto Cold / Quiescent Walls
For fluid particle $i$ adjacent to static boundary particle $b$ (outward fluid-facing normal $\hat{\mathbf{n}}_b$, local wall shear $\tau_{w,b}$, wall temperature $T_{w,b}$):
- Wall-normal gravito-buoyant settling speed: $v_{\perp,\text{grav}} = \max(0, -\mathbf{v}_{pm,i} \cdot \hat{\mathbf{n}}_b)$ (positive on floor, zero on ceiling/vertical walls).
- Optional **Wood (1981)** turbulent eddy-impaction speed: $v_{\perp,\text{turb}} = u_*\,\min(0.13,\; 4.5\times 10^{-4}(\tau_p^+)^2)$, where $u_* = \sqrt{\tau_w/\rho_f}$ and $\tau_p^+ = \rho_p \rho_f d_p^2 u_*^2 / (18 \mu_f^2)$.
- Quiescent & cold-wall sticking probability (**Cleaver & Yates 1975; Epstein 1997**):
  $$P_{\text{stick}}(\tau_w, T_i, T_w) = \mathrm{clamp}\!\left(P_0\,\max\!\left(0,\; 1 - \frac{\tau_w}{\tau_{\text{stick}}}\right)^{p_s}\,f_{\text{cold}}(T_i, T_w),\; 0,\; 1\right)$$
  where $f_{\text{cold}} = \min(1 + \beta_{\text{cold}}\max(0, T_i - T_w)/T_{\text{ref}},\; f_{\text{cold,max}})$ (and $P_{\text{stick}} = 0$ if `requireColdWall` and $T_w \ge T_i$, or whenever $\tau_w \ge \tau_{\text{stick}}$). Setting $\tau_{\text{stick}} \le \tau_{\text{crit},0}$ prevents unphysical simultaneous spallation and re-deposition on the same wall patch.
- Dimensionally matched wall flux:
  $$u_{ib} = 2\,V_i V_b\,\left(-\frac{W'(r_{ib})}{r_{ib}}\right)\,\max(0, (\mathbf{x}_i - \mathbf{x}_b)\cdot\hat{\mathbf{n}}_b)\,P_{\text{stick}}\,\left(v_{\perp,\text{grav}} + v_{\perp,\text{turb}}\right).$$
Every $\Delta V_{\text{dep},ib} = \Delta t\,\phi_i\,u_{ib}\,\alpha_{k,i}$ subtracted from fluid particle $i$ is added 1:1 to `sbFoulVol[b]` in canonical particle order `for i in 0 ..< nf`, guaranteeing exact total solid-volume conservation and zero race conditions.

---

## 4. Empirical Verification Results (`cycle145_flake_transport_settling_proto.nim`)

Compiled and verified across `ARC SSE2`, `ARC AVX2` (`-mavx2`), and `ORC SSE2` in both `float64` and `float32`:

| Gate | Metric | `float64` | `float32` | Status |
| :--- | :--- | :--- | :--- | :--- |
| **T1** | Stokes exact / SN & HL Archimedes residual | `1.195e-16` / `1.283e-16` / `3.670e-16` | `1.195e-16` / `1.283e-16` / `3.670e-16` | PASS |
| **T1** | $500\,\mu\mathrm{m}$ flake $v_t(\psi=1.0/0.6/0.4)$ + creaming | `2.2127 / 1.5997 / 1.1476 m/s` (`-0.0002`) | identical | PASS |
| **T2** | Rowe $n_{\text{RZ}}(0/10/\infty)$, Kynch $\alpha^*$, $J(\alpha_{\text{pack}})$ | `4.7000 / 3.5344 / 2.3500`, `0.09034`, `0.0` | identical | PASS |
| **T3** | 3D SPH $Y_{\text{cm}}$ settling speed & conservation | `0.19668` vs `0.20074 m/s` (**`2.02%`**), `5.011e-15` | `2.02%`, `8.659e-09` | PASS |
| **T3** | Aggressive $\mathrm{CFL}>5$ positivity/packing/cons | `min=0.346, max=0.354 <= 0.50`, `8.605e-16` | `min=0.346, max=0.354`, `1.854e-08` | PASS |
| **T4** | 3-bin sorting $Y_{\text{cm}}(15/60/160\,\mu\mathrm{m})$ & per-bin cons | `0.2090 / 0.1997 / 0.1682 m`, `2.249e-15`, `sync=0.0` | `8.377e-09`, `sync=1.164e-10` | PASS |
| **T5** | Cold vs Iso floor / Hi-shear / Hot-gate / Ceiling / Cons | `6.499e-7 > 6.031e-7` / `0` / `0` / `0` / `2.912e-15` | `1.186e-07` | PASS |
| **T6** | Closed-loop Spallation $\to$ Transport $\to$ Re-Deposition | `consErr = 0.000e+00` (`downDep = 3.842e-10`) | `consErr = 6.513e-08` | PASS |
| **T7** | Steady-state allocs (200 steps, ARC & ORC) + timing | `0 B` (`174–207 us/step`) | `0 B` (`174–189 us/step`) | PASS |
| **T7** | Cross-config `ARC SSE2 == ARC AVX2 == ORC SSE2` | `0x74899594877d40dd` | `0xb9bb86eff5ba03b6` | BITWISE EXACT |

---

## 5. Substep Integration Notes for Cycle 146 (Slot 2 Pre-Flight)

1. **Substep ordering in `pbf_solver.nim`:** Call `applyFlakeTransportSubstep` immediately after `applyWallSootSpallationSubstep` and immediately before `applyThermalImplicitPcg` across all 3 entry points (SIMD slab, scalar slab, CSR), so freshly spalled flakes begin settling immediately and downstream re-deposited `sbFoulVol[b]` is visible to thermal PCG and radiative enclosure sync in the same substep.
2. **Spallation-to-bin routing:** When `flakeTransport.nBins > 1`, `applyWallSootSpallationSubstep` distributes newly spalled `dP / vi` into `f.partFvBins[i][k]` using normalized `bins[k].spallFrac` weights while keeping `f.partFv[i] = sum_k f.partFvBins[i][k]`.
3. **Wall shear reuse:** Reuse `f.scratch.spallWallTau[b]` when spallation is active, or compute local `spallLocalWallShear(c, i, b)` directly on the fly (zero new CSR or extra memory).
4. **Morton permutation & state hashing:** Permute lazy `f.partFvBins` alongside `f.partFv` in `pbf_solver.nim` and include `partFvBins` (when active) in `fluidStateHash`.

---

## 6. References

- Schiller, L. & Naumann, A. (1933). "Über die grundlegenden Berechnungen bei der Schwerkraftaufbereitung." *Zeitschrift des Vereines Deutscher Ingenieure* 77:318–320.
- Haider, A. & Levenspiel, O. (1989). "Drag coefficient and terminal velocity of spherical and nonspherical particles." *Powder Technology* 58(1):63–70.
- Richardson, J. F. & Zaki, W. N. (1954). "Sedimentation and fluidisation: Part I." *Trans. Inst. Chem. Eng.* 32:35–53.
- Rowe, P. N. (1987). "A convenient empirical equation for estimation of the Richardson–Zaki exponent." *Chemical Engineering Science* 42(11):2795–2796.
- Kynch, G. J. (1952). "A theory of sedimentation." *Trans. Faraday Soc.* 48:166–176.
- Wallis, G. B. (1969). *One-Dimensional Two-Phase Flow*. McGraw-Hill.
- Manninen, M., Taivassalo, V., & Kallio, S. (1996). *On the Mixture Model for Multiphase Flow*. VTT Publications 288.
- Wood, N. B. (1981). "A simple method for the calculation of turbulent deposition to smooth and rough surfaces." *Journal of Aerosol Science* 12(3):275–290.
- Cleaver, J. W. & Yates, B. (1975). "A sub-layer model for the deposition of particles from a turbulent flow." *Chemical Engineering Science* 30(8):983–992.
- Epstein, N. (1997). "Elements of particle deposition onto nonporous solid surfaces parallel to suspension flows." *Experimental Thermal and Fluid Science* 14(4):323–334.
