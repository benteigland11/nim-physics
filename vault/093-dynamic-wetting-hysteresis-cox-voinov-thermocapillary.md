# Cycle 92 (Slot 0) — Dynamic Contact-Angle Hysteresis, Cox–Voinov Capillary Speed Dependence & Thermocapillary Wetting in TL-CSS

**Cycle:** 92 (Slot 0 — Build Slice 24 Research)  
**Date:** 2026-12-20  
**Prototype:** `vault/prototypes/cycle92_dynamic_wetting_proto.nim` (verified in `float64` & `float32`, `-d:release --mm:arc --passC:-ffp-contract=off`)  
**Builds on:** Note 089 (`TL-CSS` wetting), Note 091/092 (Build Slice 23 `WettingModel[T]`, `evalTripleLineYoungForce`, `applyTripleLineWetting`, `applyCoupledTripleLineWallReaction`).

---

## 1. Motivation & Physical Scope

Build Slice 23 shipped static equilibrium Triple-Line Continuum Surface Stress (`TL-CSS`) wetting with constant `sigma0` and constant `contactAngleRad` ($	heta_{	ext{eq}}$). Three real-world capillary phenomena remain unmodeled:

1. **Contact-Angle Hysteresis ($	heta_{	ext{rec}} le 	heta_{	ext{eq}} le 	heta_{	ext{adv}}$):** Real solid surfaces pin contact lines against gravity or thermal gradients until the net driving force exceeds the **Furmidge–Dussan–Kawasaki retention force** (Furmidge 1962; Dussan V. 1979; Kawasaki 1960):
   $$F_{	ext{ret}} / L_z = sigma left(cos	heta_{	ext{rec}} - cos	heta_{	ext{adv}}ight)$$
   for a 2D/slab contact line of depth $L_z$ (and $F_{	ext{ret}} = k sigma w (cos	heta_{	ext{rec}} - cos	heta_{	ext{adv}})$ for a 3D footprint of width $w$).
2. **Dynamic Contact-Angle Speed Dependence (Cox–Voinov / Hoffman–Tanner):** Moving contact lines dissipate viscous energy in the microscopic wedge, bending the apparent dynamic contact angle $	heta_d$ as a function of the local wall-relative capillary number $	ext{Ca}_{	ext{cl}} = mu u_{	ext{cl}} / sigma$ (Voinov 1976; Tanner 1979; Cox 1986):
   $$	heta_d^3 = 	heta_s^3 + 9 , 	ext{Ca}_{	ext{cl}} , ln!left(rac{L}{L_m}ight), qquad u_{	ext{cl}} = (mathbf{v}_i - mathbf{v}_{w,i}) cdot hat{mathbf{t}}_{	ext{cl}}$$
   with smooth Landau–Levich–Derjaguin dewetting clamp $	heta_d in [	heta_{min}, 	heta_{max}]$ when $	heta_s^3 + 9Lambda	ext{Ca}_{	ext{cl}} le 	heta_{min}^3$ (Eggers 2004).
3. **Thermocapillary Wetting ($sigma(T)$ & $	heta_{	ext{eq}}(T)$):** On a heated solid plate with temperature gradient $G = dT/dx$ (Brochard 1989, *Langmuir* 5:432–438; Brzoska, Brochard-Wyart & Rondelez 1993, *Langmuir* 9:2220–2224; Subramanian et al. 2005), both surface tension $sigma(T) = max(sigma_{min}, sigma_0 + sigma_T(T - T_{	ext{ref}}))$ and equilibrium contact angle $	heta_{	ext{eq}}(T) = 	ext{clamp}(	heta_0 + 	heta_T(T - T_{	ext{ref}}), 	heta_{min}, 	heta_{max})$ vary across the droplet footprint. Combined with hysteresis, droplets stay pinned below the **Brzoska critical gradient/radius** and migrate toward the cooler end once
   $$2 R_{	ext{eff}} |G| left|sigma_T cos	heta_{	ext{eq}} - sigma_0 sin	heta_{	ext{eq}} , 	heta_Tight| > sigma_0 left(cos	heta_{	ext{rec}} - cos	heta_{	ext{adv}}ight).$$

Note that in Slice 23, multi-phase liquid–liquid–solid wetting already evaluates `evalInterfacialSigma(pair, ti)`, whereas free-surface wetting in `tlWettingWorker` still passes constant `wModel.sigma0` and `wModel.contactAngleRad`.

---

## 2. Key Numerical Discovery: Why Naive Geometric $	heta_{	ext{app}}$ Fails at $h = 2Delta x$

At a triple-line fluid particle, `surfGrad1Worker` computes the combined fluid+wall unity gradient $mathbf{g}_1 = sum_j V_j 
abla W_{ij} + sum_b V_b 
abla W_{ib}$ and wall outward normal $hat{mathbf{n}}_w = mathbf{g}_w / |mathbf{g}_w|$ where $mathbf{g}_w = -sum_b V_b 
abla W_{ib}$. By the Divergence Theorem on the fluid indicator $c_f$:
$$mathbf{g}_f = mathbf{g}_{	ext{wetted wall}} - mathbf{g}_{	ext{free surface}}, qquad mathbf{g}_w = mathbf{g}_{	ext{wetted wall}} + mathbf{g}_{	ext{dry wall}}$$
$$implies mathbf{g}_1 = mathbf{g}_f - mathbf{g}_w = -mathbf{g}_{	ext{free surface}} - mathbf{g}_{	ext{dry wall}}.$$

Because the dry wall fills the half-space $y le 0$ beneath any overhanging gas pocket, $mathbf{g}_{	ext{dry wall}}$ adds a downward ($-hat{mathbf{n}}_w$) bias to $mathbf{g}_1$, forcing $hat{mathbf{n}}_{	ext{out}} cdot hat{mathbf{n}}_w ge 0$ ($	heta_{	ext{app}} le 90^circ$) on the first fluid layer ($y = 0.5Delta x$, the only layer inside $h = 2Delta x$). Even after weighting wall particles by their fluid-coverage fraction $w_b$ (wetted-wall subtraction), coarse $h = 2Delta x$ voxelization clips hydrophobic wedges above $sim 102^circ$:

| Prescribed $	heta_{	ext{true}}$ | All-wall $mathbf{g}_1$ ($	heta_{	ext{app}}$, err) | Smooth wetted-wall $mathbf{g}_{1,	ext{wet}}$ | Binary wetted-wall |
| :---: | :---: | :---: | :---: |
| $30^circ$ | $29.99^circ$ ($-0.01^circ$) | $36.64^circ$ ($+6.64^circ$) | $35.42^circ$ ($+5.42^circ$) |
| $45^circ$ | $45.00^circ$ ($+0.00^circ$) | $54.77^circ$ ($+9.77^circ$) | $52.30^circ$ ($+7.30^circ$) |
| $60^circ$ | $45.00^circ$ ($-15.00^circ$) | $54.77^circ$ ($-5.23^circ$) | $52.30^circ$ ($-7.70^circ$) |
| $90^circ$ | $81.70^circ$ ($-8.30^circ$) | $93.64^circ$ ($+3.64^circ$) | $90.00^circ$ ($+0.00^circ$) |
| $120^circ$ | $90.00^circ$ ($-30.00^circ$) | $102.46^circ$ ($-17.54^circ$) | $98.30^circ$ ($-21.70^circ$) |
| $150^circ$ | $90.00^circ$ ($-60.00^circ$) | $102.46^circ$ ($-47.54^circ$) | $98.30^circ$ ($-51.70^circ$) |

Consequently, geometric clamping $cos	heta_{	ext{eff}} = 	ext{clamp}(hat{mathbf{n}}_{	ext{out}}cdothat{mathbf{n}}_w, cos	heta_{	ext{adv}}, cos	heta_{	ext{rec}})$ suffers **14.9%–25.9%** error at the Furmidge limit for $[50^circ, 110^circ]$ and fails completely for hydrophobic hysteresis windows like $[100^circ, 150^circ]$.

---

## 3. Unified Formulation: Velocity-Regularized Hysteresis + Secant-Damped Cox–Voinov + Thermocapillary TL-CSS

Following velocity-signed dynamic contact-angle models in SPH/VOF (Dupont & Legendre 2010; Afkhami et al. 2018; Wang et al. 2019, *Acta Mech. Sin.* 35:506–519), we formulate hysteresis and Cox–Voinov directly in terms of the **wall-relative advancing contact-line velocity**:
$$hat{mathbf{t}}_{	ext{cl}} = rac{mathbf{t}_{	ext{raw}}}{|mathbf{t}_{	ext{raw}}|}, qquad mathbf{t}_{	ext{raw}} = hat{mathbf{n}}_{	ext{out}} - (hat{mathbf{n}}_{	ext{out}}cdothat{mathbf{n}}_w)hat{mathbf{n}}_w, qquad u_{	ext{cl}} = (mathbf{v}_i - mathbf{v}_{w,i}) cdot hat{mathbf{t}}_{	ext{cl}}$$
where $mathbf{v}_{w,i} = (sum_b V_b W_{ib} mathbf{v}_b) / (sum_b V_b W_{ib})$ is the kernel-weighted local wall velocity ($mathbf{0}$ for static walls, dynamic body/vertex/link velocity for dynamic walls — ensuring exact **Galilean invariance**).

### 3.1 Thermocapillary Base Parameters ($sigma(T), 	heta_{	ext{eq}}(T), 	heta_{	ext{rec}}(T), 	heta_{	ext{adv}}(T)$)
Given local fluid particle temperature $T_i$ (when temperature is active):
$$sigma_i = max!ig(sigma_{min}, sigma_0 + sigma_T (T_i - T_{	ext{ref}})ig)$$
$$	heta_{	ext{eq},i} = 	ext{clamp}!ig(	heta_{	ext{eq},0} + 	heta_T (T_i - T_{	ext{ref}}), 	heta_{min}, 	heta_{max}ig)$$
$$	heta_{	ext{rec},i} = 	ext{clamp}!ig(min(	heta_{	ext{rec},0} + 	heta_T (T_i - T_{	ext{ref}}), 	heta_{	ext{eq},i}), 	heta_{min}, 	heta_{max}ig)$$
$$	heta_{	ext{adv},i} = 	ext{clamp}!ig(max(	heta_{	ext{adv},0} + 	heta_T (T_i - T_{	ext{ref}}), 	heta_{	ext{eq},i}), 	heta_{min}, 	heta_{max}ig)$$
(with $	heta_{min} = 0.05	ext{ rad}$, $	heta_{max} = pi - 0.05	ext{ rad}$). When $sigma_T = 0$ and $	heta_T = 0$, this reduces identically to Slice 23.

### 3.2 Asymmetric Velocity-Regularized Hysteresis
With regularization speed $u_{	ext{hys}} > 0$ (Coulomb stick-slip smoothing scale, e.g. $10^{-3}	ext{ m/s}$):
$$cos	heta_{	ext{hys}}(u_{	ext{cl}}) = egin{cases} cos	heta_{	ext{eq},i} + (cos	heta_{	ext{adv},i} - cos	heta_{	ext{eq},i}),	anh!left(dfrac{u_{	ext{cl}}}{u_{	ext{hys}}}ight), & u_{	ext{cl}} ge 0, \[8pt] cos	heta_{	ext{eq},i} + (cos	heta_{	ext{rec},i} - cos	heta_{	ext{eq},i}),	anh!left(dfrac{-u_{	ext{cl}}}{u_{	ext{hys}}}ight), & u_{	ext{cl}} < 0, end{cases}$$
$$	heta_{	ext{hys}} = arccos!ig(	ext{clamp}(cos	heta_{	ext{hys}}, -1, 1)ig).$$
Properties:
- Exact backward compatibility: $cos	heta_{	ext{hys}}(0) = cos	heta_{	ext{eq},i}$ and reduces to $cos	heta_{	ext{eq},i}$ when $	heta_{	ext{rec}} = 	heta_{	ext{adv}}$ or $u_{	ext{hys}} le 0$.
- Continuous ($C^0$) and strictly non-increasing in $u_{	ext{cl}}$ everywhere, so $(cos	heta_{	ext{hys}} - cos	heta_{	ext{eq},i}),u_{	ext{cl}} le 0$ (strictly dissipative).
- Recovers exact Furmidge retention across **all** contact angles $[10^circ, 170^circ]$ with zero lattice-angle clipping.

### 3.3 Cox–Voinov Capillary Speed Law & Unconditionally Passive Secant Damping
Composing Cox–Voinov directly on top of $	heta_{	ext{hys}}$:
$$	heta_d = operatorname{cbrt}!left(	ext{clamp}!left(	heta_{	ext{hys}}^3 + 9 Lambda rac{mu_i u_{	ext{cl}}}{sigma_i}, 	heta_{min}^3, 	heta_{max}^3ight)ight), qquad Delta c_{	ext{dyn}} = cos	heta_d - cos	heta_{	ext{eq},i}.$$
Because both hysteresis and Cox–Voinov oppose motion, $Delta c_{	ext{dyn}} cdot u_{	ext{cl}} le 0$ holds unconditionally.

**Explicit stability trap:** Linearizing around $u_{	ext{cl}} = 0$, the explicit velocity update $Delta u_{	ext{cl}} = A_i Delta c_{	ext{dyn}}$ with
$$A_i = rac{Delta t}{m_i} V_i sigma_i delta_{	ext{surf}} delta_w |mathbf{t}_{	ext{raw}}|$$
has dimensionless stiffness $gamma = A_i left(rac{|Delta c_{	ext{hys}}|}{u_{	ext{hys}}} + rac{3Lambdamu_isin	heta_{	ext{eq},i}}{sigma_i	heta_{	ext{eq},i}^2}ight)$. Explicit updates oscillate/explode for $gamma > 2$ (verified at $gamma = 50 implies u_{20} = -21.9	ext{ m/s}$, $gamma = 500 implies u_{20} = -223.5	ext{ m/s}$).

**Unconditionally passive secant damping:** Replace $Delta c_{	ext{dyn}}$ with the exact 1D backward-Euler secant factor:
$$s = egin{cases} |Delta c_{	ext{dyn}}| / |u_{	ext{cl}}|, & |u_{	ext{cl}}| > u_{	ext{small}}, \ dfrac{|cos	heta_{	ext{branch}} - cos	heta_{	ext{eq},i}|}{u_{	ext{hys}}} + dfrac{3Lambdamu_isin	heta_{	ext{eq},i}}{sigma_i	heta_{	ext{eq},i}^2}, & |u_{	ext{cl}}| le u_{	ext{small}}, end{cases} qquad Delta c_{	ext{dyn,imp}} = rac{Delta c_{	ext{dyn}}}{1 + A_i s}$$
clamped to $|Delta c_{	ext{dyn,imp}}| le |u_{	ext{cl}}| / A_i$, where $u_{	ext{small}} = 10^{-9}$ (`f64`) or $10^{-4}$ (`f32`). Then:
- For $A_i s ll 1$: reproduces exact hysteresis + Cox–Voinov to $O(A_i s)$.
- For arbitrary stiffness ($gamma 	o infty$, e.g. tiny $u_{	ext{hys}}$ or huge $mu_i Lambda$): $|Delta u_{	ext{cl,dyn}}| < |u_{	ext{cl}}|$, strictly dissipative, zero extra neighbor loops, zero iterations.
- Equal-and-opposite reaction impulses $-mathbf{F}_{	ext{TL},i}Delta t$ via `applyCoupledTripleLineWallReaction` remain unchanged and conserve linear & angular momentum to machine precision.

---

## 4. Empirical Verification Summary (`cycle92_dynamic_wetting_proto.nim`)

All experiments executed on Nim 2.4.4 (`-d:release --mm:arc --passC:-ffp-contract=off`) in both `float64` and `float32`:

| Experiment | Metric | `float64` | `float32` | Target |
| :--- | :--- | :---: | :---: | :---: |
| **Furmidge Hydrophilic** `[30°, 70°]` | Net $F_{	ext{TL},x}/L_z$ vs $sigma(cos	heta_{	ext{adv}}-cos	heta_{	ext{rec}})$ | `-0.037397` vs `-0.037728` (**0.877%**) | `-0.037397` vs `-0.037728` (**0.877%**) | $< 2%$ |
| **Furmidge Mixed** `[50°, 110°]` | Net $F_{	ext{TL},x}/L_z$ vs analytical | `-0.070284` vs `-0.070906` (**0.877%**) | `-0.070284` vs `-0.070906` (**0.877%**) | $< 2%$ |
| **Furmidge Hydrophobic** `[100°, 150°]` | Net $F_{	ext{TL},x}/L_z$ vs analytical | `-0.049414` vs `-0.049851` (**0.877%**) | `-0.049414` vs `-0.049851` (**0.877%**) | $< 2%$ |
| **Stick-Slip Inclined Plane** | $v(0.5	ext{s})$ at $F_g/F_{	ext{ret}} = {0.5, 0.9, 1.2, 2.0}$ | `+0.00048, +0.00095` (pinned) vs `+0.00139, +0.00292` (sliding) | Identical | Pinned $<1$, sliding $>1$ |
| **Cox–Voinov Cubic Law** | $max|	heta_d^3 - (	heta_s^3 + 9Lambda	ext{Ca})|$ & clamp | `0.000e+00`, clamp `0.0500` | `1.192e-07`, clamp `0.0500` | Exact |
| **Secant Passivity** ($gamma in [0.1, 500]$) | 20-step decay vs explicit explosion (`-223.5 m/s`) | `strictlyMono=true` ($le 2.45	imes 10^{-16}$) | Bounded ($le 8.3	imes 10^{-7}$, 1 ULP `f32`) | Unconditionally stable |
| **Thermocapillary $sigma(T)$ only** | Net $F_{	ext{TL},x}/L_z$ vs analytical | `-2.3789e-3` vs `-2.4000e-3` (**0.88%**) | `-2.3790e-3` vs `-2.4000e-3` (**0.88%**) | $< 2%$ |
| **Thermocapillary $	heta(T)$ only** | Net $F_{	ext{TL},x}/L_z$ vs analytical | `+9.2623e-3` vs `+9.3443e-3` (**0.88%**) | `+9.2623e-3` vs `+9.3443e-3` (**0.88%**) | $< 2%$ |
| **Thermocapillary Combined** | Net $F_{	ext{TL},x}/L_z$ vs analytical | `+6.8901e-3` vs `+6.9511e-3` (**0.88%**) | `+6.8901e-3` vs `+6.9511e-3` (**0.88%**) | $< 2%$ |
| **Brzoska Threshold** ($G_c approx 363	ext{ K/m}$) | $v(0.5	ext{s})$ at $G = 200$ vs $600	ext{ K/m}$ | `-0.00008` (pinned) vs `-0.00023` (migrates cold) | Identical | Depins above $G_c$ |
| **Galilean & Momentum** | $|F_{	ext{rest}} - F_{	ext{boosted}}|$, $|Deltamathbf{P}|$, $|Deltamathbf{L}|$ | `0.000e+00`, `0.000e+00`, `0.000e+00` | `0.000e+00`, `0.000e+00`, `0.000e+00` | Machine precision |

---

## 5. Preliminary Slice 24 API & Cartograph Audit

### 5.1 Additive Opt-In Extensions to `WettingModel[T]` (`rheology.nim`)
All new fields default to inactive (`0`), guaranteeing **100% backward compatibility** with Slice 23 (`REG-1`):
- `thetaRecRad*: T` (default `contactAngleRad`; hysteresis active iff `thetaAdvRad > thetaRecRad and hysteresisVelScale > 0`)
- `thetaAdvRad*: T` (default `contactAngleRad`)
- `hysteresisVelScale*: T` ($u_{	ext{hys}}$, default `0`)
- `coxVoinovLogRatio*: T` ($Lambda = ln(L/L_m)$, default `0`)
- `coxVoinovViscosity*: T` (fallback $mu$ if rheology/fluid viscosity not set, default `0`)
- `sigmaT*: T`, `tRef*: T`, `sigmaMin*: T` (thermocapillary surface tension $sigma(T)$, default `0`; can also inherit from `MarangoniDef[T]` when unset)
- `thetaT*: T` ($d	heta_{	ext{eq}}/dT$ in rad/K, default `0`)
- New pure kernel in `rheology.nim`: `evalDynamicWettingCosTheta[T]` + `evalWettingSigmaAndAngles[T]`.
- In `pbf_solver.nim`: `surfGrad1Worker` optionally accumulates kernel-weighted dynamic wall velocity `wallVelX/Y/Z` when dynamic walls are present and dynamic wetting is active (zero extra neighbor pass!), passing $u_{	ext{cl}} = (mathbf{v}_i - mathbf{v}_{w,i}) cdot hat{mathbf{t}}_{	ext{cl}}$ into `tlWettingWorker`.

### 5.2 Planned Slice 24 Verification Gates (Dynamic Wetting Portion)
- `DWET-1`: Furmidge hysteresis retention across hydrophilic, mixed, and hydrophobic windows ($< 2%$ error in `f64`/`f32`).
- `DWET-2`: Cox–Voinov cubic law accuracy, receding Landau–Levich clamp, and extreme-stiffness secant passivity ($gamma in [0.1, 500]$).
- `DWET-3`: Thermocapillary wetting ($sigma(T)$, $	heta_{	ext{eq}}(T)$, combined, and Brzoska critical pinning/depinning threshold).
- `DWET-4`: Dynamic wall Galilean invariance and exact linear/angular momentum conservation (`applyCoupledTripleLineWallReaction`).

### 5.3 Cartograph Registry Audit
Searched `.cartograph/library/` (`widget.json` across all domains) for `wetting|contact.angle|hysteresis|voinov|marangoni|capillary|thermocapillary`:
- No standalone wetting/hysteresis widget exists; the canonical homes are `universal-rheology3d-nim` (currently `v1.4.0`), `universal-pbf-fluid3d-nim` (currently `v1.8.0`), and `universal-fluid-coupling3d-nim` (currently `v1.6.0`).
- **Build Slice 24 Cartograph plan:** Upgrade existing widgets in place (`v1.4.0 -> v1.5.0`, `v1.8.0 -> v1.9.0`, `v1.6.0 -> v1.7.0`) rather than creating duplicates.

---

## 6. References
- Brochard, F. (1989). *Motions of droplets on solid surfaces induced by chemical or thermal gradients*. Langmuir, 5(2), 432–438.
- Brzoska, J. B., Brochard-Wyart, F., & Rondelez, F. (1993). *Motions of droplets on hydrophobic model surfaces induced by thermal gradients*. Langmuir, 9(8), 2220–2224.
- Cox, R. G. (1986). *The dynamics of the spreading of liquids on a solid surface. Part 1. Viscous flow*. J. Fluid Mech., 168, 169–194.
- Dupont, J.-B., & Legendre, D. (2010). *Numerical simulation of static and sliding drop with contact angle hysteresis*. J. Comput. Phys., 229(7), 2453–2478.
- Dussan V., E. B. (1979). *On the spreading of liquids on solid surfaces: Static and dynamic contact lines*. Annu. Rev. Fluid Mech., 11, 371–400.
- Eggers, J. (2004). *Hydrodynamic theory of forced dewetting*. Phys. Rev. Lett., 93(9), 094502.
- Furmidge, C. G. L. (1962). *Studies at phase interfaces. I. The sliding of liquid drops on solid surfaces and a theory for spray retention*. J. Colloid Sci., 17(4), 309–324.
- Tanner, L. H. (1979). *The spreading of silicone oil drops on horizontal surfaces*. J. Phys. D: Appl. Phys., 12(9), 1473–1484.
- Voinov, O. V. (1976). *Hydrodynamics of wetting*. Fluid Dynamics, 11(5), 714–721.
- Wang, Z.-B., Chen, R., Wang, H., Liao, Q., Zhu, X., & Li, S.-Z. (2019). *Modified smoothed particle hydrodynamics approach for modelling dynamic contact angle hysteresis*. Acta Mechanica Sinica, 35, 506–519.
