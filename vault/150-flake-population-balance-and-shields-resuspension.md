# Note 150 — Cycle 149 (Slot 1): Flake Population Balance (Smoluchowski Coagulation / Shear Breakup) & Shields Bed-Load Resuspension

**Date:** 2026-12-23  
**Cycle / Slot:** Cycle 149 (Slot 1 — Build Slice 38 Part B Research)  
**Prototype:** `vault/prototypes/cycle149_pbe_shields_proto.nim`  
**Cartograph Search:** Checked `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/universal/` (`rg -l -i "smoluch|coagul|floc|breakup|shields|resuspens|bed.?load|sediment|population.?balance|flake|rheolog" --glob "widget.json"`). Only `universal-rheology3d-nim` (`v1.18.0`) matched; zero pre-existing Smoluchowski PBE, fixed-pivot Patankar solver, or Shields bed-load resuspension widgets exist.

---

## 1. Motivation & Physical Scope

Build Slice 37 (`148-slice37-build-results.md`) delivered 4-bin polydisperse non-spherical flake drift-flux settling (`partFvBins[i][0..3]`) and quiescent/turbulent wall re-deposition into `sbFoulVol[b]`, but left two major multiphase physics loops open:

1. **Inter-bin size evolution (Population Balance Equation, PBE):** Real spalled flakes, soot aggregates, and sediment flocs continuously coagulate under Brownian motion, laminar/turbulent shear, and differential settling, while simultaneously breaking up when hydrodynamic shear exceeds aggregate cohesive strength. Without inter-bin transfer, the 4-bin size distribution stays frozen at its spallation source fractions.
2. **Hydrodynamic bed-load resuspension & bed armoring:** Settled particulate beds on floors and inclined walls re-entrain when local bed shear stress $\tau_w$ exceeds the size-dependent critical Shields shear stress $\tau_{c,k}$ (augmented by cohesion for fine flakes and corrected for bed slope), producing size-selective winnowing and coarse-grain bed armoring while conserving total solid volume between fluid `partFvBins` and boundary `sbFoulVol` / `sbBedVolBins`.

---

## 2. Polydisperse Population Balance Formulation (4-Bin Fixed-Pivot + MPRK22)

### 2.1 Fractal Effective Collision Diameter & Solid Volume Conservation
For bin $k \in \{0, \dots, M-1\}$ ($M \le 4$, ordered $d_0 < d_1 < \dots < d_{M-1}$), solid volume is strictly $v_k = \frac{\pi}{6} d_k^3$ and number concentration is $N_k = \alpha_k / v_k$ ($\text{m}^{-3}$). To capture porous soot/clay flocs (Kranenburg 1994; Winterwerp 1998) without breaking solid volume conservation, we define the effective collision diameter via fractal dimension $D_f \in [1.5, 3.0]$ (default $3.0$ = compact):
$$d_{\text{eff},k} = d_0 \left(\frac{d_k}{d_0}\right)^{3/D_f}$$

### 2.2 Smoluchowski Coagulation Kernels $\beta_{ij}$ [$\text{m}^3/\text{s}$]
With attachment efficiency $\alpha_c \in [0, 1]$ (DLVO inverse Fuchs stability ratio):
$$\beta_{ij} = \alpha_c \left( \beta_{ij}^{\text{Br}} + \beta_{ij}^{\text{sh}} + \beta_{ij}^{\text{ds}} \right)$$
- **Perikinetic (Brownian, Smoluchowski 1917):**
  $$\beta_{ij}^{\text{Br}} = \frac{2 k_B T}{3 \mu_f} \frac{(d_{\text{eff},i} + d_{\text{eff},j})^2}{d_{\text{eff},i} d_{\text{eff},j}}$$
- **Orthokinetic (Shear, Smoluchowski 1917 / Saffman & Turner 1956):**
  $$\beta_{ij}^{\text{sh}} = c_{\text{sh}} G (d_{\text{eff},i} + d_{\text{eff},j})^3, \quad c_{\text{sh}} = \begin{cases} 1/6 & \text{laminar (Smoluchowski)} \\ \sqrt{\pi / 120} \approx 0.1618 & \text{isotropic turbulence (Saffman--Turner)} \end{cases}$$
- **Differential Settling (Camp & Stein 1943; Friedlander 2000):**
  $$\beta_{ij}^{\text{ds}} = \frac{\pi}{4} (d_{\text{eff},i} + d_{\text{eff},j})^2 \left|v_{t,i} - v_{t,j}\right|$$

### 2.3 Shear / Turbulent Breakup $S_k$ [$\text{s}^{-1}$] & Daughter Modes
Primary bin $k=0$ cannot fragment ($S_0 = 0$). For $k \ge 1$:
- **Power-law thresholded breakup (Spicer & Pratsinis 1996; Winterwerp 1998):**
  $$S_k = k_b G^q \left(\frac{d_{\text{eff},k}}{d_{\text{eff},0}}\right)^p \max\!\left(0,\, 1 - \frac{G_{\text{crit}}}{G}\right)$$
- **Exponential barrier breakup (Kusters 1991; Babler et al. 2012):**
  $$S_k = k_b G \exp\!\left(-\frac{G_{\text{crit}}}{G}\right) \left(\frac{d_{\text{eff},k}}{d_{\text{eff},0}}\right)^p$$
- **Daughter distributions:** Symmetric binary ($v_d = v_k/2$, 2 daughters) or surface erosion ($v_0$ + remnant $v_k - v_0$).

### 2.4 Kumar–Ramkrishna (1996) Fixed-Pivot Volume-Flux Decomposition & Unconditionally Positive MPRK22
On a coarse arbitrary 4-bin grid, newborn volume $v = v_i + v_j \in [v_k, v_{k+1}]$ is split by Kumar–Ramkrishna number weights $\eta_k = (v_{k+1}-v)/(v_{k+1}-v_k)$, $\eta_{k+1} = (v-v_k)/(v_{k+1}-v_k)$, giving exact volume fractions $\phi_k = \eta_k v_k / v$, $\phi_{k+1} = \eta_{k+1} v_{k+1} / v$ ($\phi_k + \phi_{k+1} = 1$). Top-bin overflow ($v > v_{M-1}$) assigns $\phi_{M-1} = 1$, which makes $(M-1, M-1)$ self-coagulation a zero net flux while conserving total solid volume $\sum_k \alpha_k$ identically.

**Key Numerical Design (Zero $0/0$ Patankar M-Matrix):**
Decomposing each coagulation pair $(i, j)$ into donor-proportional volume transition rates $r_{mi} = \phi_m (1 - \frac{1}{2}\delta_{ij}) \beta_{ij} (\alpha_j / v_j) \ge 0$ and breakup rates $r_{mj} = \phi_{m\leftarrow j} S_j \ge 0$ eliminates all divisions by $\alpha_i$ or $\alpha_j$ (smooth at $\alpha_k = 0$) and produces the $M \times M$ ($M \le 4$) linear system:
$$\left(I + \Delta t\, L(\boldsymbol{\alpha})\right) \boldsymbol{\alpha}^{n+1} = \boldsymbol{\alpha}^n, \quad L_{mj} = -r_{mj} \le 0\ (m\ne j), \quad L_{jj} = \sum_{m\ne j} r_{mj}$$
Because $I + \Delta t L$ is a strict M-matrix with **unit column sums** ($\mathbf{1}^T (I + \Delta t L) = \mathbf{1}^T$), both **MPE** (1st-order) and **MPRK22** (Kopecz & Meister 2018, 2nd-order) are:
- **Unconditionally positive** ($\alpha_k^{n+1} \ge 0$) for arbitrarily stiff $\Delta t > 0$,
- **Unconditionally volume-conserving** ($\sum_k \alpha_k^{n+1} = \sum_k \alpha_k^n$ to machine precision),
- **Stack-only $4\times 4$ Gaussian elimination** (0 B heap allocations, ~300 ns/step).

---

## 3. Shields Critical Shear Stress & Bed-Load Resuspension

### 3.1 Explicit Critical Shields Curve & Cohesive / Slope Corrections
With dimensionless grain diameter $D_* = d_k \left[(s_k - 1) g / \nu_f^2\right]^{1/3}$ ($s_k = \rho_{p,k}/\rho_f$):
- **Soulsby & Whitehouse (1997) explicit critical Shields parameter:**
  $$\theta_{c,\text{SW}}(D_*) = \frac{0.30}{1 + 1.2 D_*} + 0.055\left(1 - e^{-0.020 D_*}\right)$$
- **Cohesive yield-stress augmentation** (fine soot/clay beds, Partheniades 1965 / Lick et al. 2004) & **Soulsby (1997) bed-slope factor** ($\cos\beta = -\hat{\mathbf{n}}_b \cdot \hat{\mathbf{g}}$, repose angle $\phi_r \approx 32^\circ$):
  $$\tau_{c,k} = \left[ \theta_{c,\text{SW}}(D_{*,k}) (\rho_{p,k} - \rho_f) g d_k + \tau_{\text{coh}} \left(\frac{d_{\text{ref}}}{d_k}\right)^{\beta_{\text{coh}}} \right] \max\!\left(0,\, \frac{\sin(\phi_r - \beta)}{\sin\phi_r}\right)$$
  (Vertical walls and overhangs with $\cos\beta \le 0$ have $\tau_{c,k} = 0$, as gravity cannot support a loose bed.)

### 3.2 Pickup Flux & Conservative Bed-to-Fluid Coupling
Let $f_{\text{bed},b,k} = V_{\text{bed},b,k} / \sum_m V_{\text{bed},b,m}$ be the active-layer bin exposure on boundary particle $b$ (patch area $A_b = (\psi_b/\rho_0)^{2/3}$) and $T_k = \max(0, \tau_w / \tau_{c,k} - 1)$:
- **Partheniades (1965) / Ariathurai–Arulanandan (1978):** $E_k = (M_e / \rho_{p,k})\, f_{\text{bed},b,k}\, T_k^{n_e}$ [$\text{m}^3_{\text{solid}}/(\text{m}^2\cdot\text{s})$]
- **van Rijn (1984) pickup function:** $E_k = 0.00033\, f_{\text{bed},b,k} \sqrt{(s_k - 1) g d_k}\, D_{*,k}^{0.3}\, T_k^{1.5}$
- **Meyer–Peter & Müller (1948) bed-load diagnostic:** $\Phi_b = 8 \max(0, \theta - \theta_c)^{3/2}$

**PBF Integration Architecture (Zero Breaking Changes to Slice 37):**
- Keep `sbFoulVol[b]` as total wall solid volume (preserving thermal resistance `evalCakeThicknessFromSolidVol`).
- Add lazy `sbBedVolBins: seq[array[MaxFlakeSizeBins, T]]` (allocated only when `bedResuspension.enabled` is true; Morton-sorted and hashed deterministically). Flake re-deposition increments both `sbFoulVol[b]` and `sbBedVolBins[b][k]`.
- Shields resuspension computes $\Delta V_{\text{req},b,k} = \min(V_{\text{bed},b,k}, E_k A_b \Delta t)$, applies a 2-pass fluid packing-headroom limiter ($\alpha_{\text{tot},i}^{n+1} \le \alpha_{\text{pack}}$), decrements `sbBedVolBins[b][k]` and `sbFoulVol[b]` by the exact transferred volume, and injects $\Delta V_{\text{act},b,k} / V_i$ into neighboring fluid `partFvBins[i][k]` in canonical boundary order for bitwise `S == T1 == T4 == T8` determinism.

---

## 4. Live Prototype Verification (`vault/prototypes/cycle149_pbe_shields_proto.nim`)

Verified across `float64` & `float32` and all three compiler configurations (`-d:release --mm:arc` SSE2, `--mm:arc --passC:"-mavx2 -mfma"` AVX2, `--mm:orc` SSE2):

| Gate | Description | `float64` Measured | `float32` Measured |
|---|---|---|---|
| **PBE-1** | Constant-kernel Smoluchowski $N_{\text{tot}}(t)$ & temporal convergence order | MPE `err = 2.166e-04` (`ord = 0.99`); MPRK22 `err = 6.476e-08` (`ord = 2.06`) | MPE `err = 2.166e-04` (`ord = 0.99`); MPRK22 `err = 6.476e-08` (`ord = 2.06`) |
| **PBE-2** | Stiff positivity & conservation ($G=5000\text{ s}^{-1}$, $\Delta t=1\text{ s}$, 200 steps) | `minAlpha = 8.399e-06 > 0`, `maxVolErr = 4.630e-13` | `minAlpha = 8.399e-06 > 0`, `maxVolErr = 6.799e-13` |
| **PBE-3** | Unique coagulation–breakup equilibrium & shear downshift | `eqDiff = 2.906e-17`, $d_{32}(80\text{ s}^{-1})=84.50\,\mu\text{m} \to d_{32}(800\text{ s}^{-1})=42.25\,\mu\text{m}$ | `eqDiff = 2.602e-18`, $d_{32}: 84.50 \to 42.25\,\mu\text{m}$ |
| **SHIELDS-1** | Soulsby–Whitehouse $\theta_c(D_*)$, van Rijn $E_k$, MPM $\Phi_b$ | $\theta_c(0)=0.3000$, $\theta_c(12)=0.0312$, $\theta_c(\infty)=0.0550$, $\tau_c(200\,\mu\text{m})=0.1545\text{ Pa}$, `vrErr = 0`, `mpmErr = 0` | identical (`vrErr = 0`, `mpmErr = 0`) |
| **SHIELDS-2** | 3-bin winnowing ($25/80/250\,\mu\text{m}$), bed armoring & conservation | $\tau_c=[0.0693, 0.1161, 0.1678]\text{ Pa}$; P1 `0.00`; P2 fine `1.0000->0.8055 cm^3`, coarse armored `1.0000 cm^3`; `consErr = 2.823e-16` | identical (`consErr = 2.823e-16`) |
| **PERF / DET** | Steady-state speed, allocations, cross-config FNV-1a hash | `297–331 ns/step`, `0 B` allocs, `0x417CA8188A01BE22` (`ARC SSE2 == ARC AVX2 == ORC SSE2`) | `295–333 ns/step`, `0 B` allocs, `0xF31ED5F768DDBA12` (`ARC SSE2 == ARC AVX2 == ORC SSE2`) |

---

## 5. Planned Cartograph Integration for Build Slice 38

- **Upgrade `universal-rheology3d-nim` (`v1.18.0 -> v1.19.0`):** Add `CoagShearModel`, `BreakupModel`, `DaughterMode`, `ResuspensionModel`, `FlakePbeDef[T]`, `BedResuspensionDef[T]`, `evalEffectiveDiameter`, `evalCoagKernel`, `evalBreakupRate`, `buildPbeRateMatrix`, `solvePatankar4x4`, `stepFlakePbe`, `evalDimensionlessGrainDia`, `evalCriticalShieldsSoulsby`, `evalCriticalBedShear`, `evalBedResuspensionFlux`, and `evalMeyerPeterMullerPhi`.
- **Upgrade `universal-pbf-fluid3d-nim` (`v1.19.0 -> v1.20.0`):** Attach default-disabled `flakePbe: FlakePbeDef[T]` and `bedResuspension: BedResuspensionDef[T]` to `FlakeTransportDef[T]` / `PbfConfig[T]`, add lazy `sbBedVolBins` (Morton-sorted & hashed), run per-particle parallel MPRK22 PBE substep using local SPH shear rate `rheoGammaDot` & temperature, and run 2-pass packing-limited Shields bed resuspension with exact `sbFoulVol` coupling.
- **Standalone widget evaluation (Slot 2 preflight):** Decide whether PBE + Shields stays inside `universal-rheology3d-nim` v1.19.0 (matching how non-spherical flake drag & wall spallation live there) or extracts a dedicated `universal-flake-pbe3d-nim` v1.0.0.

---

## 6. References

1. Smoluchowski, M. v. (1917). "Versuch einer mathematischen Theorie der Koagulationskinetik kolloider Lösungen." *Z. Phys. Chem.*, **92**, 129–168.
2. Saffman, P. G., & Turner, J. S. (1956). "On the collision of drops in turbulent clouds." *J. Fluid Mech.*, **1**(1), 16–30.
3. Kumar, S., & Ramkrishna, D. (1996). "On the solution of population balance equations by discretization—I. A fixed pivot technique." *Chem. Eng. Sci.*, **51**(8), 1311–1332.
4. Burchard, H., Deleersnijder, E., & Meister, A. (2003). "A high-order conservative Patankar-type discretisation for stiff systems of production–destruction equations." *Appl. Numer. Math.*, **47**(1), 1–30.
5. Kopecz, S., & Meister, A. (2018). "On order conditions for modified Patankar–Runge–Kutta schemes." *Appl. Numer. Math.*, **123**, 159–179.
6. Winterwerp, J. C. (1998). "A simple model for turbulence induced flocculation of cohesive sediment." *J. Hydraul. Res.*, **36**(3), 309–326.
7. Spicer, P. T., & Pratsinis, S. E. (1996). "Coagulation and fragmentation: Universal steady-state particle-size distribution." *AIChE J.*, **42**(6), 1612–1620.
8. Shields, A. (1936). *Anwendung der Ähnlichkeitsmechanik und der Turbulenzforschung auf die Geschiebebewegung*. Mitt. Preuss. Versuchsanst. Wasserbau Schiffbau, Berlin, Heft 26.
9. Soulsby, R. L., & Whitehouse, R. J. S. (1997). "Threshold of sediment motion in coastal environments." *Proc. Pacific Coasts and Ports '97*, Christchurch, Vol. 1, 149–154.
10. van Rijn, L. C. (1984). "Sediment pick-up functions." *J. Hydraul. Eng.*, **110**(10), 1431–1456.
11. Partheniades, E. (1965). "Erosion and deposition of cohesive soils." *J. Hydraul. Div. ASCE*, **91**(1), 105–139.
12. Meyer-Peter, E., & Müller, R. (1948). "Formulas for bed-load transport." *Proc. 2nd Meeting IAHR*, Stockholm, 39–64.
