# Note 102 — Temperature-Dependent Friction mu(T) & Soft-Body Thermal Softening E(T) (Cycle 101, Slot 1)

**Date:** 2026-12-20
**Cycle / Slot:** Cycle 101 (Slot 1 — Build Slice 26 Research Part B)
**Prototype:** `vault/prototypes/cycle101_thermomechanical_feedback_proto.nim`
**Goal:** Close the two-way thermomechanical feedback loop from Build Slice 25 frictional heating (`098-frictional-heating-and-heat-partitioning.md`) by adding:
1. **Temperature-dependent Coulomb friction $\mu(T_{\text{int}})$** across all four solid–solid contact paths (Rigid–Rigid, Rigid–Soft, Rigid–Articulation, Soft–Articulation),
2. **Soft-body elastic modulus thermal softening $E(T) = E_0 \phi(T)$** for Stable Neo-Hookean XPBD tetrahedra and cloth constraints with **exact First-Law discrete enthalpy conservation** inside `applyCoupledThermalImplicitPcg`, and
3. **Optional passive Archard wear telemetry** with thermal hardness softening, preserving zero-overhead disabled paths, bitwise determinism, and `float32`/`float64` parity.

---

## 1. Problem Statement & Live Codebase Audit

Build Slice 25 established one-way mechanics-to-thermal coupling via Exact Signed Midpoint Telescoping ($Q_{\text{fric}} = -\frac{1}{2}\sum_k (\mathbf{v}_{t,k}^- + \mathbf{v}_{t,k}^+)\cdot\Delta\mathbf{j}_{t,k}$) and Blok/Charron heat partitioning into `SolidThermalState[T]`. However, mechanical parameters currently remain temperature-independent:

- **Contact friction storage & combining:**
  - Rigid–Rigid (`src/nim_physics/dynamics/solver.nim:115`, `solver_simd.nim:81`): `friction: sqrt(max(T(0), simA.friction * simB.friction))`
  - Rigid–Articulation (`src/nim_physics/fluid/multiphysics_world.nim:1283`): `sqrt(max(T(0), sim.friction * link.friction))`
  - Soft–Articulation (`src/nim_physics/fluid/multiphysics_world.nim:1554`): `sqrt(c.cfg.softArtFriction * link.friction)`
  - Rigid–Soft (`src/nim_physics/soft/coupling.nim:145`): scalar `friction` passed per soft-rigid contact pair.
- **Soft-body elasticity (`src/nim_physics/soft/{soft_body,constraints,xpbd,xpbd_simd}.nim`):**
  - `SoftBody[T]` stores scalar `snhMu`, `snhLambda`, `snhGamma`, while each `TetRest[T]` caches `alphaD = 1/(mu*vol)`, `alphaH = 1/(lamEff*vol)`, and `tetWide4` caches SIMD-packed `alphaD: Float4[T]`, `alphaH: Float4[T]`.
  - **Key structural insight:** For uniform Young's modulus scaling $E(T) = \phi(T) E_0$ at constant Poisson ratio $\nu$, both Lamé parameters scale identically ($\mu(T)=\phi\mu_0$, $\lambda_{\text{eff}}(T)=\phi\lambda_{\text{eff},0}$), leaving $\gamma = 1 + \mu/\lambda_{\text{eff}}$ **strictly invariant** and scaling compliances by $1/\phi(T)$: $\alpha_D(T) = \alpha_{D,0}/\phi(T)$, $\alpha_H(T) = \alpha_{H,0}/\phi(T)$. Passing an optional `invStiffScale = 1/phi(T)` (default `T(1)`) into `solveStableNeoHookeanCoupled` and `solveSnhWide4` avoids mutating `TetRest` or rebuilding `tetWide4`, preserving zero steady-state allocations.

---

## 2. Physics & Mathematical Formulation

### 2.1 Contact Interface Temperature $T_{\text{int}}$ & Pair Friction Combining

When two semi-infinite solids at bulk temperatures $(T_A, T_B)$ with thermal effusivities $e_i = \sqrt{k_i \rho_i c_{p,i}}$ make contact, the instantaneous interface temperature [Carslaw & Jaeger 1959; Blok 1937; Charron 1943] is the **effusivity-weighted mean** — using the exact same Blok/Charron partition weight $\beta_A = e_A / (e_A + e_B)$ already stored on `SolidThermalState[T]`:

$$T_{\text{int}} = \frac{e_A T_A + e_B T_B}{e_A + e_B}$$

with deterministic fallback to conductivity weighting $(k_A T_A + k_B T_B)/(k_A + k_B)$ when $e_A + e_B = 0$, and arithmetic mean $\frac{1}{2}(T_A + T_B)$ when both vanish. An optional capped Blok/Archard flash-temperature increment $\Delta T_{\text{flash}} = \min(q''_{\text{fric}}\sqrt{t_c}/(e_A+e_B), \Delta T_{\max})$ can be added when modeling high-Peclet ice/asperity flash melting without altering the baseline API.

Evaluating each body's friction law at the shared interface temperature $T_{\text{int}}$ and combining geometrically preserves exact backward compatibility with `nim-physics`'s existing rule:

$$\mu_{\text{eff}}(T_{\text{int}}) = \sqrt{\max\big(0,\; \mu_A(T_{\text{int}}) \cdot \mu_B(T_{\text{int}})\big)}.$$

When both bodies use `tfmNone`, `combineThermalFriction` short-circuits directly to `sqrt(max(T(0), mu0A * mu0B))` with bit-for-bit identity and zero extra FLOPs.

### 2.2 Constitutive $\mu(T)$ Models (Strict Positivity $\mu(T) \ge 0$ & Overflow-Free)

1. **`tfmSigmoidFade` (Unified $C^\infty$ Logistic — Brake Fade, Ice Melt, & Warm-Up Grip):**
   $$\mu(T) = \mu_{\text{high}} + \frac{\mu_0 - \mu_{\text{high}}}{1 + \exp\!\left(\operatorname{clamp}\left(\frac{T - T_{\text{trans}}}{\Delta T}, -40, 40\right)\right)}$$
   Evaluated via the overflow-safe branch ($e^{-x}/(1+e^{-x})$ for $x\ge 0$, $1/(1+e^x)$ for $x<0$). Supports:
   - **Negative feedback (brake fade):** $\mu_{\text{high}} < \mu_0$ (e.g., $0.45 \to 0.12$ at $T_{\text{fade}} = 650\text{ K}, \Delta T = 40\text{ K}$), self-limiting $\dot{Q} = \mu(T) N v_s$.
   - **Phase-change / ice lubrication:** $\mu_0 = 0.15 \to \mu_{\text{high}} = 0.015$ around $T_m = 273.15\text{ K}, \Delta T = 1.5\text{ K}$.
   - **Positive feedback (rubber warm-up grip):** $\mu_{\text{high}} > \mu_0$ (e.g., $0.35 \to 0.85$), bounded above by $\mu_{\text{high}}$ and still strictly passive ($Q_{\text{fric}} \ge 0$).
2. **`tfmArrhenius`:** $\mu(T) = \operatorname{clamp}\!\left(\mu_{\text{high}} + (\mu_0 - \mu_{\text{high}})\exp\!\left(\frac{E_a}{R}(T_{\text{safe}}^{-1} - T_{\text{ref}}^{-1})\right),\; 0,\; \mu_{\max}\right)$ with $T_{\text{safe}} = \max(T, 1\text{ K})$ and exponent clamped to $[-40, 40]$.
3. **`tfmJohnsonCook`:** $T^* = \operatorname{clamp}((T - T_{\text{ref}})/(T_{\text{melt}} - T_{\text{ref}}), 0, 1)$, $\mu(T) = \mu_{\text{high}} + (\mu_0 - \mu_{\text{high}})(1 - (T^*)^m)$ with $m > 0$ [Johnson & Cook 1983].

**Thermodynamic Passivity & Exact First-Law Theorem:** Because $\mu(T) \ge 0$ only sets the Coulomb cone radius $\|\mathbf{j}_t\| \le \mu(T) j_n$ while remaining fixed during the mechanical impulse projection, Slice 25's Exact Signed Midpoint Telescoping satisfies $\Delta E_{\text{mech}} + Q_{\text{fric}} = 0$ and $Q_{\text{fric}} \ge 0$ **to machine precision** for *both* explicit $\mu(T^n)$ and predictor–corrector midpoint $\mu(T^{n+1/2})$, regardless of whether $\mu'(T) < 0$ (negative feedback) or $\mu'(T) > 0$ (positive feedback).

### 2.3 Soft-Body Thermal Softening $E(T) = E_0 \phi(T)$ & Exact Thermoelastic Conservation

We support four strictly positive ($\phi(T) \ge \phi_{\min} > 0$) stiffness-scale laws:
- **`tsmGlassLogSigmoid`** (preferred for polymers across $T_g$, spanning 2–3 decades smoothly): $\phi(T) = \exp\!\left(\ln\phi_{\min} + (\ln\phi_{\max} - \ln\phi_{\min})\sigma(-(T-T_g)/\Delta T_g)\right)$ [Williams, Landel & Ferry 1955; Ferry 1980].
- **`tsmGlassLinSigmoid`**: linear-space logistic transition between $\phi_{\min}$ and $\phi_{\max}$.
- **`tsmJohnsonCook`**: $\phi(T) = \phi_{\min} + (\phi_{\max} - \phi_{\min})(1 - (T^*)^m)$.
- **`tsmLinearClamped`**: $\phi(T) = \operatorname{clamp}(1 - \alpha_E(T - T_{\text{ref}}), \phi_{\min}, \phi_{\max})$.

#### Solving the Thermoelastic Energy-Creation Trap

For a Stable Neo-Hookean tetrahedron in `nim-physics` (`lamEff = max(lamRaw, mu)`, $\gamma = 1 + \mu_0/\lambda_0$), the reference strain energy

$$W_0(\mathbf{F}) = \frac{V_0}{2}\Big(\mu_0 \|\mathbf{F}\|_F^2 + \lambda_0 (\det\mathbf{F} - \gamma)^2\Big) - \frac{V_0 \mu_0}{2}\left(3 + \frac{\mu_0}{\lambda_0}\right)$$

satisfies $W_0(\mathbf{I}) = 0$, $W_0(\mathbf{F}) \ge 0$ everywhere, and scales linearly with $\phi(T)$: $U_{\text{el}}(\mathbf{F}, T) = \phi(T) W_0(\mathbf{F})$.

- **Naive swap trap:** Replacing $E(T^n) \to E(T^{n+1})$ without coupling to the thermal energy budget changes elastic energy by $\Delta U_{\text{stiff}} = (\phi(T^{n+1}) - \phi(T^n)) W_0(\mathbf{F})$ with zero mechanical work. Cooling a stretched soft body **spontaneously creates mechanical energy** (a perpetual-motion First-Law violation).
- **Formulation A — Exact Discrete Enthalpy-Consistent Coupling (recommended for Slice 26 monolithic PCG):**
  Define total conserved energy $E_{\text{tot}} = E_{\text{kin}} + \phi(T) W_0(\mathbf{F}) + C_v T$. During the thermal solve at fixed $\mathbf{F}^n$, solve:
  $$C_i (T_i^{n+1} - T_i^n) + \big(\phi_i(T_i^{n+1}) - \phi_i(T_i^n)\big) W_{0,i}(\mathbf{F}^n) + \Delta t \sum_j G_{ij}(T_i^{n+1} - T_j^{n+1}) = \Delta Q_i.$$
  Inside `applyCoupledThermalImplicitPcg`'s outer nonlinear defect-correction loop (shared with Note 101 gray-body radiation!), using the **strictly positive SPD Jacobian majorant**
  $$c_{\text{eff},i} = \max\big(C_i + \phi'_i(T_i^{(k)}) W_{0,i},\; 0.5\, C_i\big) > 0$$
  guarantees the linear system stays a strictly SPD M-matrix on every outer iteration while converging to exact machine-precision conservation of $E_{\text{mech}} + E_{\text{therm}}$!
- **Formulation B — Full Continuum Helmholtz Free Energy [Holzapfel 2000; Truesdell & Noll 2004]:**
  $\Psi(\mathbf{F}, T) = \phi(T)W_0(\mathbf{F}) + C_v(T - T_0 - T\ln(T/T_0))$ yields $S = -\phi'(T)W_0 + C_v\ln(T/T_0)$ and $U_{\text{int}} = (\phi(T) - T\phi'(T))W_0 + C_v(T - T_0)$, adding reversible Gough–Joule thermoelastic heating $-T\phi'(T)\dot{W}_0$ during mechanical deformation so reversible cycles satisfy both First Law and Clausius Second Law ($\oint dS = 0$, $\eta \le 1 - T_C/T_H$). Formulation A is the ideal Slice 26 default because it avoids $T\phi''(T)$ inflection-point sensitivity in nonlinear sigmoids while conserving $E_{\text{kin}} + U_{\text{el}} + C_v T$ to machine precision on every step; Formulation B is documented and verified as a future thermoelastic extension.

### 2.4 Companion Archard Wear Telemetry (Scope Assessment)

Archard's wear law $V_{\text{wear}} = K \frac{F_n \Delta s}{H(T)}$ with thermally softened hardness $H(T) = H_0 \phi(T)$ [Archard 1953] can be accumulated purely passively from Slice 25's contact impulses ($\Delta s = Q_{\text{fric}}/(\mu F_n)$ or $v_{\text{slip}}\Delta t$). **Recommendation for Slice 26:** Include **opt-in passive Archard wear telemetry** (2 scalar accumulators `wearVolume`, `wearDepth` on `SolidThermalState[T]`, disabled when `wearCoeff <= 0`) — zero geometry mutation, 100% passive, zero allocations, deterministic — and **defer geometric contact-offset / mesh erosion** to a future slice to avoid penetration-energy artifacts.

---

## 3. Prototype Verification & Four Caught Traps

All tests were compiled and executed via `vault/prototypes/cycle101_thermomechanical_feedback_proto.nim` in **both** `float64` (`-d:release --mm:arc -d:useF64`) and `float32` (`-d:release --mm:arc`) on Nim 2.4.4.

### Caught Traps

1. **Trap 1 — Bulk Temperature vs Effusivity-Weighted $T_{\text{int}}$ (Steel-on-Ice):**
   For warm steel ($295\text{ K}, e=14000$) on cold ice ($268\text{ K}, e=2000$) with `iceMelt` ($\mu_0=0.15 \to 0.015$ at $T_m=273.15\text{ K}, \Delta T=1.5\text{ K}$):
   - Evaluating at bulk ice temperature $T_{\text{ice}} = 268\text{ K}$ gives $\mu = 0.145779$ (unmelted, **$9.7\times$ too high**).
   - Effusivity-weighted $T_{\text{int}} = 291.6250\text{ K}$ (vs arithmetic mean $281.5000\text{ K}$) correctly predicts lubricated melt friction $\mu(T_{\text{int}}) = 0.015001$.
2. **Trap 2 — Explicit $\mu(T^n)$ Temporal Lag & Sharp-Transition Overshoot:**
   On the adiabatic brake-fade sliding block ($m=10\text{ kg}, v_0=30\text{ m/s}, F_n=500\text{ N}, C_A=15\text{ J/K}, C_B=45\text{ J/K}, \mu: 0.50 \to 0.10$ at $360\text{ K}, \Delta T=15\text{ K}$) at $\Delta t = 1/60\text{ s}$:
   - Both Explicit $\mu(T^n)$ and Midpoint $\mu(T^{n+1/2})$ conserve First-Law energy to machine precision, **but** Midpoint cuts stopping-distance error vs the $\Delta t=10^{-4}\text{ s}$ `float64` reference by **$72.4\times$** (`f64`: `1.612e-01 m -> 2.225e-03 m`) and **$71.4\times$** (`f32`: `1.611e-01 m -> 2.255e-03 m`).
   - On a stiff sharp-melt transition ($\Delta T=2\text{ K}, \Delta t=0.25\text{ s}$), Midpoint reduces overshoot error from `15.48 m` to `10.88 m`.
3. **Trap 3 — Naive Soft-Body $E(T)$ Swap Creates $+42.04\text{ J}$ Out of Thin Air:**
   On a 30%-stretched SNH tetrahedron ($E_0=5\text{ MPa}, W_0=46.2963\text{ J}$) cycling $380\text{ K} \to 310\text{ K}$ across a $100\times$ glass transition ($\phi: 0.012441 \to 0.920508$):
   - **Naive $E(T)$ swap:** spontaneously creates **$+42.0401\text{ J}$** of net work per cycle with zero net heat input (100% First-Law violation).
   - **Exact Discrete Enthalpy Coupling (Formulation A):** restores `coolFirstLawErr = 4.164e-14` (`f64`) / `0.000e+00` (`f32`) and `cycleFirstLawErr = 3.070e-16` (`f64`) / `1.703e-06` (`f32`).
   - **Monolithic 2-Body SPD Defect-Correction Solve** (hot rigid $420\text{ K}$ conducting into strained soft tet $310\text{ K}$): converges in **4 iterations (`f64`) / 3 iterations (`f32`)** to `relDE = 1.264e-16` (`f64`) / `0.000e+00` (`f32`).
   - **Full Helmholtz $\Psi$ (Formulation B):** `helmFirstLawErr = 9.516e-15` (`f64`) / `2.042e-08` (`f32`), reversible cycle entropy balance `dS = -1.243e-14` (`f64`) / `-1.421e-14` (`f32`).
4. **Trap 4 — XPBD $2\times 2$ SNH `float32` Determinant Overflow under $1000\times$ Softening:**
   In `constraints.nim`, `a11 = sum + alphaD/(phi*h^2)`, `det = a11*a22 - a12*a12`. On a soft micro-tet ($E_0=100\text{ Pa}, L=0.5\text{ mm}, \Delta t=10^{-4}\text{ s}, \phi=10^{-3}$), `a11*a22` overflows `float32` (`> 3.4e38 -> Inf`, `unscaledOk = false`). Normalizing by `s = max(a11, a22)` before forming `detN = a11n*a22n - a12n*a12n` eliminates `f32` overflow completely (`scaledDetOk = true`) and remains unconditionally stable across 100 steps over $\phi \in [1.0, 0.001]$.

### Measured Prototype Results Summary

| Benchmark / Metric | `float64` | `float32` | Pass / Note |
| :--- | :---: | :---: | :--- |
| T1: All 5 $\mu(T)$ models finite & $\ge 0$ on $[1\text{ K}, 5000\text{ K}]$ | `true` | `true` | Fade & warm-grip monotone |
| T1: BrakeFade $\mu(300/650/900\text{ K})$ | `0.449948 / 0.285000 / 0.120636` | `0.449948 / 0.285000 / 0.120636` | Exact 6-digit parity |
| T1: Steel-on-Ice $T_{\text{int}}$ / $\mu(T_{\text{int}})$ vs $\mu(T_{\text{ice}})$ | `291.6250 K` / `0.015001` vs `0.145779` | `291.6250 K` / `0.015001` vs `0.145779` | $9.7\times$ ice-melt capture |
| T2: BrakeFade Explicit stopDist err / `maxRelDE` | `1.612e-01 m` / `8.893e-15` | `1.611e-01 m` / `1.328e-05` | Exact First Law |
| T2: BrakeFade Midpoint stopDist err / `maxRelDE` | `2.225e-03 m` / `1.019e-14` | `2.255e-03 m` / `1.337e-05` | **$72.4\times$ / $71.4\times$ sharper** |
| T2: Const $\mu=0.50$ vs BrakeFade vs WarmGrip stopDist | `18.000m` / `29.116m` / `15.755m` | `18.000m` / `29.116m` / `15.755m` | Negative & positive FB verified |
| T2: Cooled ($hA=15\text{ W/K}$) BrakeFade vs Const peak $T_{\text{int}}$ | `356.6303 K` vs `362.6357 K` | `356.6299 K` vs `362.6353 K` | Self-limiting fade (`4.53e-15` f64) |
| T3a: Naive $E(T)$ swap spontaneous energy creation | `+42.0401 J` | `+42.0401 J` | Trap reproduced |
| T3a: Enthalpy-Consistent `coolFirstLawErr` / `cycleFirstLawErr` | `4.164e-14` / `3.070e-16` | `0.000e+00` / `1.703e-06` | Exact First Law restored |
| T3a: Monolithic 2-Body SPD iters / `relDE` | `4` / `1.264e-16` | `3` / `0.000e+00` | SPD majorant converges fast |
| T3a: Full Helmholtz `helmFirstLawErr` / cycle `dS` | `9.516e-15` / `-1.243e-14` | `2.042e-08` / `-1.421e-14` | First & Second Law exact |
| T3b: Micro-tet `f32` overflow (`unscaledOk` -> `scaledDetOk`) | `true` -> `true` | **`false` -> `true`** | `f32` `Inf` cured |
| T3b: 100-step SNH stability over $\phi \in [1.0, 0.001]$ | `true` | `true` | $1000\times$ softening stable |
| T4: Passive Archard wear ratio $V(650\text{ K})/V(300\text{ K})$ | `1.8182x` | `1.8182x` | Passive & monotone |
| T4: Disabled-path bitwise identity (`tfmNone`, `tsmNone`) | `mu=true, phi=true` | `mu=true, phi=true` | Zero-overhead exact |

---

## 4. Proposed Nim API & Build Slice 26 Integration

1. **Pure math primitives in `src/nim_physics/fluid/rheology.nim` (zero-dependency, generic `T: SomeFloat`):**
   - `ThermalFrictionKind` (`tfmNone`, `tfmSigmoidFade`, `tfmArrhenius`, `tfmJohnsonCook`), `ThermalFrictionModel[T]`, `evalInterfaceTemp`, `evalThermalFriction`, `combineThermalFriction`.
   - `ThermalSofteningKind` (`tsmNone`, `tsmGlassLogSigmoid`, `tsmGlassLinSigmoid`, `tsmJohnsonCook`, `tsmLinearClamped`), `ThermalSofteningModel[T]`, `evalStiffnessScale`, `evalStiffnessDeriv`.
   - `evalArchardWearVolume[T](wearCoeff, normalForce, slipDist, hardness0, phiT: T): T`.
2. **XPBD SNH scale-normalized determinant & stiffness scale in `src/nim_physics/soft/{constraints,xpbd,xpbd_simd}.nim`:**
   - Add optional `invStiffScale: T = T(1)` parameter to `solveStableNeoHookeanCoupled` and `solveSnhWide4` (zero mutation of `TetRest` or `tetWide4`), and apply scale-normalized `s = max(a11, a22)` determinant to prevent `f32` overflow under $1000\times$ softening.
   - Add `evalSoftBodyRefStrainEnergy[T](sb: SoftBody[T]): T` computing $\sum_t W_{0,t}(\mathbf{F}_t)$ for the discrete enthalpy coupling.
3. **Coupler integration in `src/nim_physics/fluid/multiphysics_world.nim`:**
   - Extend `SolidThermalState[T]` with optional `frictionModel: ThermalFrictionModel[T]`, `softeningModel: ThermalSofteningModel[T]`, `wearCoeff: T`, `hardness0: T`, `wearVolume: T` (all defaulting to disabled / `0`).
   - Before each mechanical substep (when any thermal friction is active), update effective friction on Rigid–Rigid (via per-body temp override or pair callback), Rigid–Soft, Rigid–Articulation, and Soft–Articulation contacts using `combineThermalFriction`; pass `invPhi = 1/evalStiffnessScale(st.softeningModel, st.temp)` into `stepSoftBody`.
   - Inside `applyCoupledThermalImplicitPcg`'s outer nonlinear loop (shared with Note 101 gray-body radiation!), include the soft-body discrete enthalpy residual $(\phi(T_i^{(k)}) - \phi(T_i^n)) W_{0,i}$ with SPD diagonal majorant $c_{\text{eff},i} = \max(C_i + \phi'_i W_{0,i}, 0.5 C_i)$.

### Proposed Build Slice 26 Verification Gates (Part B)
- **`TF-1`:** All 3 `ThermalFrictionModel` laws finite, non-negative, monotone on $[1\text{ K}, 5000\text{ K}]$, plus effusivity-weighted $T_{\text{int}}$ steel-on-ice test.
- **`TF-2`:** Coupled adiabatic & cooled brake-fade + warm-grip sliding-block First-Law conservation ($|\Delta E|/E_0 \le 10^{-13}$ `f64` / $10^{-4}$ `f32`) across Rigid–Rigid, Rigid–Soft, Rigid–Art, Soft–Art.
- **`TS-1`:** Soft-body cyclic heating/cooling enthalpy conservation ($|\Delta E|/E_0 \le 10^{-13}$ `f64` / $10^{-4}$ `f32`) inside monolithic `applyCoupledThermalImplicitPcg`, proving elimination of the $+42\text{ J}$ naive energy-creation trap.
- **`TS-2`:** XPBD SNH $1000\times$ softening stability & `f32` micro-tet scale-normalized determinant finiteness.
- **`TW-1`:** Passive Archard wear telemetry monotonicity & zero-overhead disabled-path bitwise identity (`REG-1`, `ALLOC-1`, `DET-1`).

---

## 5. Cartograph Audit & Build Slice 26 Upgrade Plan

Audited all 46 `widget.json` manifests across `.cartograph/library/` and `.cartograph/departments/`:
- **No duplicate friction-fade, wear, or thermoelastic softening widgets exist.**
- **Existing Nim physics widgets audited for Slice 26 reuse & upgrade:**
  1. `universal-rheology3d-nim` (currently **v1.6.0**) $\to$ upgrade to **v1.7.0**: add Note 101 Gebhart–Oppenheim radiation helpers + Note 102 `ThermalFrictionModel`, `ThermalSofteningModel`, `evalInterfaceTemp`, `combineThermalFriction`, `evalStiffnessScale/Deriv`, and `evalArchardWearVolume`.
  2. `universal-fluid-coupling3d-nim` (currently **v1.8.0**) $\to$ upgrade to **v1.9.0**: add Note 101 monolithic radiative PCG exchange + Note 102 coupled soft-body enthalpy majorant helper.
  3. `universal-snh-xpbd-nim` (currently **v1.0.0**) $\to$ upgrade to **v1.1.0**: add optional `invStiffScale: T = T(1)` parameter, scale-normalized `f32`-safe $2\times 2$ determinant, and `evalSnhRefEnergy`.

---

## 6. References

- Archard, J. F. (1953). *Contact and Rubbing of Flat Surfaces*. Journal of Applied Physics, 24(8), 981–988.
- Blok, H. (1937). *Theoretical Study of Temperature Rise at Surfaces of Actual Contact under Oiliness Lubricating Conditions*. Proc. General Discussion on Lubrication and Lubricants, IMechE, 2, 222–235.
- Carslaw, H. S., & Jaeger, J. C. (1959). *Conduction of Heat in Solids* (2nd ed.). Oxford University Press.
- Charron, F. (1943). *Partage de la chaleur entre deux corps frottants*. Publications Scientifiques et Techniques du Ministère de l'Air, No. 182.
- Ferry, J. D. (1980). *Viscoelastic Properties of Polymers* (3rd ed.). Wiley.
- Holzapfel, G. A. (2000). *Nonlinear Solid Mechanics: A Continuum Approach for Engineering*. Wiley.
- Johnson, G. R., & Cook, W. H. (1983). *A Constitutive Model and Data for Metals Subjected to Large Strains, High Strain Rates and High Temperatures*. Proc. 7th Int. Symp. on Ballistics, 541–547.
- Macklin, M., & Müller, M. (2021). *A Constraint-based Formulation of Stable Neo-Hookean Materials*. ACM SIGGRAPH MIG 2021.
- Truesdell, C., & Noll, W. (2004). *The Non-Linear Field Theories of Mechanics* (3rd ed.). Springer.
- Williams, M. L., Landel, R. F., & Ferry, J. D. (1955). *The Temperature Dependence of Relaxation Mechanisms in Amorphous Polymers and Other Glass-forming Liquids*. J. Am. Chem. Soc., 77(14), 3701–3707.
