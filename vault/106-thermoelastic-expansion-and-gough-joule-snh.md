# 106 — Active Thermal Expansion $\mathbf{F}_{\text{th}}(T)$ & Gough–Joule / Kelvin Thermoelastic Coupling in XPBD SNH Soft Bodies

- **Cycle:** 105 (Slot 1 — Build Slice 27 Research Part B)
- **Date:** 2026-12-20
- **Status:** Research complete; live Nim prototype verified in `f64`/`f32`, `ARC`/`ORC`, and `-march=native` (`vault/prototypes/cycle105_thermoelastic_snh_proto.nim`).
- **Builds on:** Note 102 (`102-temperature-dependent-friction-and-thermal-softening.md`), Note 104 (`104-slice26-build-results.md`), Note 105 (`105-dynamic-bvh-view-factors.md`).

---

## 1. Focus Question

Build Slice 26 introduced temperature-dependent elastic softening $\phi(T)$ for Stable Neo-Hookean (SNH) XPBD soft bodies with discrete-enthalpy conservation ($K + C_V T + E_{\text{el}} = \text{const}$), but kept the rest shape fixed ($\mathbf{F}_{\text{th}} = \mathbf{I}$) and omitted adiabatic strain-induced heating/cooling. How should `nim-physics` add **finite-strain multiplicative thermal expansion $\mathbf{F} = \mathbf{F}_e \mathbf{F}_{\text{th}}(T)$** and **bidirectional Gough–Joule / Kelvin thermoelastic coupling** to XPBD SNH soft bodies inside the monolithic SPD thermal PCG while guaranteeing:
1. Exact stress-free finite thermal expansion ($\mathbf{F} = \theta(T)\mathbf{I}, V = \theta(T)^3 V_0$) with zero mutation of `TetRest`/`TetRestWide4` and bitwise-identical disabled path (`invThermalStretch == 1`),
2. Exact First-Law ($K + C_V T + U_{\text{comp}} + U_{\text{el}} = \text{const}$) and Second-Law ($\Delta S \to 0$ on adiabatic cycles) consistency capturing both **Lord Kelvin cooling of stretched metals** ($\alpha_L > 0$) and **Gough–Joule heating & heating-induced contraction of stretched elastomers** ($\phi'(T) > 0$),
3. $O(1)$ per-Picard-iteration thermal evaluation (zero tet loops inside PCG), `float32` cancellation immunity at small strains ($10^{-3}$), unconditional SPD stability even at exaggerated CTEs ($\eta_{\text{th}} > 1$), and 100% bitwise determinism across `f64`/`f32`/`ARC`/`ORC`/`AVX2`?

---

## 2. Cartograph Registry & Live Codebase Audit

Inspected `.cartograph/departments/` (`woodworking`) and all 31 widgets in `.cartograph/library/universal/` (read-only; no files edited in `.cartograph/library/`):

| Existing Widget / Module | Version | What Exists | Reuse / Gap for Build Slice 27 Part B |
|---|---|---|---|
| `universal-snh-xpbd-nim` (`src/nim_physics/soft/{constraints,xpbd_simd,soft_body}.nim`) | v1.1.0 | Coupled 2×2 Block SNH XPBD with `invStiffScale`, thresholded `f32`-safe scale-normalized 2×2 determinant, and `evalSoftBodyRefStrainEnergy`. | **Reuse & extend (v1.2.0):** add optional `invThermalStretch: T = T(1)` parameter to `solveStableNeoHookeanCoupled` & `solveTetChunkWide4` (zero struct layout change) plus `computeSnhStrainSummary` ($O(1)$ centered `float64` invariants). |
| `universal-rheology3d-nim` (`src/nim_physics/fluid/rheology.nim`) | v1.7.0 | `ThermalFrictionModel`, `ThermalSofteningModel` (`evalStiffnessScale`, `evalStiffnessDeriv`), `diffT4Factored`, gray-body radiation. | **Reuse & extend (v1.8.0):** add `ThermalExpansionKind` / `ThermalExpansionModel[T]`, `evalThermalStretch`, `evalThermalStretchRate`, `tsmEntropicRubber` ($\phi(T) = T/T_{\text{ref}}$), `evalStiffnessSecondDeriv`, and `evalSnhThermoO1`. |
| `universal-fluid-coupling3d-nim` (`src/nim_physics/fluid/multiphysics_world.nim`) | v1.9.0 | Monolithic SPD thermal PCG with radiative edges & Slice 26 discrete-enthalpy soft-body coupling. | **Reuse & extend (v1.10.0):** add optional `expansionModel`, `thermoMode` (`thmDiscreteEnthalpy` vs `thmHelmholtzThermoelastic`), and per-soft-body $O(1)$ `SnhStrainSummary` inside `applyCoupledThermalImplicitPcg`. |

No duplicate thermoelastic or Gough–Joule widget exists in `.cartograph/library/`.

---

## 3. Continuum Thermodynamics & XPBD Formulation

### 3.1 Multiplicative Decomposition & Zero-Mutation XPBD Hook (Lu & Pister 1975; Macklin & Müller 2021)
Decompose the deformation gradient as $\mathbf{F} = \mathbf{F}_e \mathbf{F}_{\text{th}}(T)$ with isotropic thermal stretch $\mathbf{F}_{\text{th}}(T) = \theta(T)\mathbf{I}$:
- **Exponential (default, strictly positive $\forall T$):** $\theta(T) = \operatorname{clamp}(\exp(\alpha_L (T - T_{\text{ref}})), \theta_{\min}, \theta_{\max})$, with exact rate $\alpha_{\text{eff}}(T) = \theta'/\theta = \alpha_L$ inside bounds.
- **Linear clamped:** $\theta(T) = \operatorname{clamp}(1 + \alpha_L (T - T_{\text{ref}}), \theta_{\min}, \theta_{\max})$, with $\alpha_{\text{eff}}(T) = \alpha_L / \theta(T)$.

Let $s = \theta(T)^{-1}$ (`invThermalStretch`). Then $\mathbf{F}_e = s \mathbf{D}_s \mathbf{D}_m^{-1} = \mathbf{D}_s (s \mathbf{D}_m^{-1})$. Scaling both `f` and `qT = transpose(tet.dmInv)` by `invThermalStretch` (only when `invThermalStretch != T(1)`) yields exact XPBD gradients $\nabla_{\mathbf{x}} C_D(\mathbf{F}_e)$ and $\nabla_{\mathbf{x}} C_H(\mathbf{F}_e)$ for $E_{\text{el}}(\mathbf{x}, T) = V_0 \phi(T) W_{\text{SNH}}(\mathbf{F}_e)$ with **zero mutation of `TetRest` / `TetRestWide4`** and **zero extra $s^3$ compliance factor**.

### 3.2 Unified Helmholtz Free Energy, Exact Virial, and Mayer Counterterm (Kelvin 1853; Joule 1859; Simo & Miehe 1992; Holzapfel 2000 §7)
Define the total Helmholtz free energy of a lumped-temperature soft body ($C_V > 0$, reference volume $V_{\text{tot}}$):
$$\Psi(\mathbf{x}, T) = C_V\big[(T - T_{\text{ref}}) - T\ln(T/T_{\text{ref}})\big] + \Psi_{\text{comp}}(T) + \phi(T)\,W_0\big(\theta(T)^{-1}\mathbf{F}(\mathbf{x})\big)$$
where $K_{\text{SNH}} = \lambda_0 - \frac{1}{3}\mu_0$ (Smith et al. 2018 §3.1 — **not** $\lambda_0 + \frac{2}{3}\mu_0$!) and the purely thermal **Mayer counterterm** is:
$$\Psi_{\text{comp}}(T) = -\frac{9}{2} K_{\text{SNH}} V_{\text{tot}} \alpha_L^2 (T - T_{\text{ref}})^2 \implies U_{\text{comp}}(T) = \frac{9}{2} K_{\text{SNH}} V_{\text{tot}} \alpha_L^2 (T^2 - T_{\text{ref}}^2), \quad \frac{dU_{\text{comp}}}{dT} = 9 K_{\text{SNH}} V_{\text{tot}} \alpha_L^2 T$$
Differentiating $E_{\text{el}}(\mathbf{x}, T) = \phi(T) W_0(\mathbf{F}_e)$ at fixed $\mathbf{x}$ yields both classic thermoelastic effects from a single exact expression:
$$\frac{\partial E_{\text{el}}}{\partial T}\Big|_{\mathbf{x}} = \underbrace{\phi'(T)\,W_0(\mathbf{F}_e)}_{\text{Gough–Joule (rubber, }\phi'>0\text{)}} - \underbrace{\phi(T)\,\alpha_{\text{eff}}(T)\,\mathcal{V}_0(\mathbf{F}_e)}_{\text{Kelvin effect (metals, }\alpha_L>0\text{)}}, \qquad \mathcal{V}_0(\mathbf{F}_e) = \sum_t V_{0,t}\Big[\mu_0\|\mathbf{F}_{e,t}\|_F^2 + 3\lambda_0 J_{e,t}(J_{e,t} - \gamma)\Big]$$
The exact elastic internal energy is $U_{\text{el}} = E_{\text{el}} - T \frac{\partial E_{\text{el}}}{\partial T}$, and the First-Law step balance inside the monolithic SPD thermal PCG is:
$$C_V(T^{n+1} - T^n) + \big[U_{\text{comp}}(T^{n+1}) - U_{\text{comp}}(T^n)\big] + \big[U_{\text{el}}(\mathbf{x}^{n+1}, T^{n+1}) - U_{\text{el}}(\mathbf{x}^n, T^n)\big] = \big[E_{\text{el}}(\mathbf{x}^{n+1}, T^n) - E_{\text{el}}(\mathbf{x}^n, T^n)\big] + \Delta Q$$
with SPD Picard diagonal $D_{kk} = \max\!\big(C_V + \frac{dU_{\text{comp}}}{dT} - T\frac{\partial^2 E_{\text{el}}}{\partial T^2},\, 0.5\,C_V\big)$.
- **Constant-strain ($\mathbf{F}=\mathbf{I}$) heat capacity:** $C_{\mathbf{F}=\mathbf{I}} = C_V + 9 K_{\text{SNH}} V_{\text{tot}} \alpha_L^2 T - 9 K_{\text{SNH}} V_{\text{tot}} \alpha_L^2 T \equiv C_V > 0$ **unconditionally**.
- **Stress-free ($\mathbf{F}=\theta\mathbf{I}$) heat capacity:** $C_P = C_V + 9 K_{\text{SNH}} V_{\text{tot}} \alpha_L^2 T > C_V$ (exact thermodynamic Mayer relation).

### 3.3 $O(1)$ Cancellation-Free Strain Summary (`SnhStrainSummary`)
Expanding $W_0(s\mathbf{F})$ and $\mathcal{V}_0(s\mathbf{F})$ around $\mathbf{F}=\mathbf{I}, s=1$ with $r = s - 1 = \operatorname{expm1}(-\alpha_L \Delta T)$, $u = s^3 - 1 = \operatorname{expm1}(-3\alpha_L \Delta T)$ and four `float64`-accumulated invariants computed once per step:
$$S_{dF} = \sum_t V_{0,t}(\|\mathbf{F}_t\|_F^2 - 3), \quad S_{dJ1} = \sum_t V_{0,t}(J_t - 1), \quad S_{dJ2} = \sum_t V_{0,t}(J_t - 1)^2, \quad V_{\text{tot}} = \sum_t V_{0,t}$$
gives exact $O(1)$ evaluation of $W_0$, $\mathcal{V}_0$, $\frac{\partial E_{\text{el}}}{\partial T}$, and $\frac{\partial^2 E_{\text{el}}}{\partial T^2}$ inside every Picard iteration in ~15 FLOPs with zero tet traversal:
$$W_0(s\mathbf{F}) = \frac{\mu_0}{2} s^2 S_{dF} + \frac{\lambda_0}{2} s^6 S_{dJ2} + (\lambda_0 u - \mu_0) s^3 S_{dJ1} + \frac{1}{2}\big[\lambda_0 u^2 - \mu_0 r^2(3 + 2r)\big] V_{\text{tot}}$$

---

## 4. Empirical Verification & Four Numerical Traps Caught (`cycle105_thermoelastic_snh_proto.nim`)

Compiled and run under Nim 2.4.4 (`-d:release --mm:arc`, `-d:release --mm:arc --passC:-march=native`, `-d:release --mm:orc`):

| Experiment / Trap | `float64` Result | `float32` Result | Takeaway |
|---|---|---|---|
| **EXP 1 — Free Thermal Expansion** ($300\to 800\text{ K}$ & $300\to 100\text{ K}$, $\alpha_L=2\times 10^{-4}$) | `V_hot=1.3498588` (`relErr=2.790e-08`), `V_cold=0.8869201` (`3.805e-07`) | `V_hot=1.3497633` (`7.077e-05`), `V_cold=0.8869467` (`2.959e-05`) | Exact $\theta^3 V_0$ heating & cooling via `invThermalStretch` |
| **EXP 2 — Trap 1: SNH Bulk Modulus** (Clamped Al, $\Delta T=1\text{ K}$) | `P_SNH=-2.919175e+06 Pa`; `-3 K_snh a dT` `relErr=1.130e-04`; naive `-3 K_std a dT` **WRONG by 62.21%** | Identical | SNH linear bulk modulus is $K_{\text{SNH}}=\lambda_0-\frac{1}{3}\mu_0$, not $\lambda_0+\frac{2}{3}\mu_0$ |
| **EXP 3 — Trap 2: `f32` $O(1)$ Cancellation** ($\varepsilon=10^{-3}, \Delta T=0.01\text{ K}$) | Centered `2.351e-11` vs naive `1.726e-10` | Centered **`1.960e-11`** vs naive **`8.558e-02`** | Centered `float64` `SnhStrainSummary` + `expm1` is **$4.37\times 10^9\times$ sharper** in `f32` |
| **EXP 4 — Lord Kelvin Effect** (Al 0.2% adiabatic stretch & release) | `dT=-0.373132 K` (ana `-0.372889 K`, `relErr=6.494e-04`), FirstLaw **`1.281e-15`**, return `-1.162e-05 K` | `dT=-0.373140 K` (`6.716e-04`), FirstLaw **`8.609e-16`** | Exact Kelvin cooling on stretch; Slice 26 DiscreteEnthalpy alone misses this ($\Delta T=0$) |
| **EXP 5a — Gough–Joule Heating** (Rubber 50% adiabatic stretch) | `dT=+0.111770 K` (heats up!), `U_el=0.000e+00`, FirstLaw **`8.878e-16`** | `dT=+0.111770 K`, FirstLaw **`3.782e-16`** | 100% of entropic stretch work converts to heat & returns on release |
| **EXP 5b — Gough–Joule Contraction** (Constant 20 kN, $300\to 450\text{ K}$) | `L=1.020097 -> 1.013316 m` (`dL=-6.781 mm`) | `L=1.020090 -> 1.013320 m` (`dL=-6.770 mm`) | Stretched entropic rubber **contracts** when heated |
| **EXP 6a — Trap 3: High-$\eta_{\text{th}}=2.5$ Negative $C_{\mathbf{F}}$** | Uncomp **`-1.500e+05 J/K` (UNSTABLE)** $\to$ Mayer-comp **`+1.000e+05 J/K` (exact $C_V$)** | Identical | Mayer counterterm restores unconditional thermodynamic concavity |
| **EXP 6b — Coupled 2-Body PCG** ($\eta_{\text{th}}=2.5$, Cond+Rad, 20 steps) | `T_A=495.1103 K`, `T_B=308.7497 K`, `maxPicard=4`, FirstLaw **`1.146e-16`** | Identical (`1.146e-16`) | Unconditionally SPD & machine-precision conservative with radiation |
| **Determinism** (`ARC SSE2 == ARC AVX2 == ORC SSE2`) | **`0x67E4041CAC9AC98C`** (100% bitwise) | **`0xDAA1F896E518107D`** (100% bitwise) | Bitwise exact across memory managers & SIMD targets |

*(Trap 4 noted for Slice 27 Pre-Flight: staggered forward-Euler $\Delta W$ evaluation at $T^n$ produces a tiny $O(1/N)$ cycle residual `-1.162e-05 K` / `3.87e-08` relative entropy drift over 40 steps — acceptable for interactive stepping, and vanishes as $N \to \infty$.)*

---

## 5. Proposed Build Slice 27 Part B API & Invariant Gates

1. **`src/nim_physics/fluid/rheology.nim` (`universal-rheology3d-nim` v1.8.0):**
   - `ThermalExpansionKind` (`texNone`, `texIsotropicExp`, `texIsotropicLinear`), `ThermalExpansionModel[T]`, `evalThermalStretch`, `evalThermalStretchRate`.
   - Extend `ThermalSofteningKind` with `tsmEntropicRubber` ($\phi(T) = \operatorname{clamp}(T / T_{\text{ref}}, \phi_{\min}, \phi_{\max})$) and add `evalStiffnessSecondDeriv`.
   - `SnhStrainSummary`, `SnhThermoEval`, `evalSnhThermoO1` (with `useMayerComp: bool = true`).
2. **`src/nim_physics/soft/{constraints,xpbd_simd,xpbd,soft_body}.nim` (`universal-snh-xpbd-nim` v1.2.0):**
   - Optional `invThermalStretch: T = T(1)` parameter on `solveStableNeoHookeanCoupled`, `solveTetChunkWide4`, and `stepSoftBody*` (zero struct mutation, bitwise-identical when `== T(1)`).
   - `computeSnhStrainSummary[T](sb: SoftBody[T]): SnhStrainSummary` (centered `float64`-accumulated).
3. **`src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.10.0):**
   - Add `ThermoelasticCouplingMode` (`thmDiscreteEnthalpy`, `thmHelmholtzThermoelastic`) + `expansionModel: ThermalExpansionModel[T]` on `SolidThermalState[T]`.
   - Pre-allocate `softStrainPrev`, `softStrainCurr`, `softThermoPrevUel`, `softThermoPrevEel`, `softThermoPrevUcomp` scratch (0 steady-state allocs).
   - Combine cleanly with Note 105 dynamic BVH view factors in Cycle 106 (Slot 2 Pre-Flight Freeze) for Build Slice 27 (Cycle 107).

### Planned Slice 27 Part B Invariant Gates
- `THEXP-1`: Free heating & cooling SNH cube volume matches $\theta(T)^3 V_0$ (`< 1e-6` f64, `< 2e-4` f32), scalar == SIMD.
- `THEXP-2`: Clamped-cube thermal stress matches nonlinear SNH PK1 and linearized $-3 K_{\text{SNH}} \alpha_L \Delta T$.
- `KELV-1`: Adiabatic Aluminum stretch cools ($\Delta T < 0$, within `< 1%` of Lord Kelvin analytical), First Law `< 1e-13` f64 / `< 1e-6` f32.
- `GJ-1`: Adiabatic entropic rubber stretch heats ($\Delta T > 0$, $U_{\text{el}} = 0$), constant-tension heating contracts ($\Delta L < 0$), First Law `< 1e-13` f64 / `< 1e-6` f32.
- `THEXP-3`: High-$\eta_{\text{th}} = 2.5$ Mayer-compensated coupled conduction+radiation monolithic PCG converges in $\le 6$ Picard iters with First Law `< 1e-14`.
- `REG-1 / ALLOC-1 / DET-1`: Disabled path (`texNone`, `thmDiscreteEnthalpy`) 100% bitwise identical to Slice 26, `(0, 0)` steady-state allocs, exact `ARC == ORC == AVX2` hashes.
