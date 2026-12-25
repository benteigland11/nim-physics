# 3D Wheeled Vehicle Dynamics, Combined-Slip Pacejka Tires & Bekker–Wong–Reece Terramechanics (Slice 50, Slot 0)

- **Cycle:** 196 (Slot 0 — Research Wake, Even Creative Physics Track -> Build Slice 50)
- **Date:** 2026-12-25
- **Target Build Slice:** Build Slice 50 (Even Creative Physics Exploration)
- **Planned Cartograph Widget:** NEW `universal-vehicle-tire3d-nim` v1.0.0 (live-imported via `src/nim_physics/dynamics/vehicle.nim`, advancing Gate 4 ledger from `43 total / 40 live (93.0%)` to `44 total / 41 live (93.2%)`)

---

## 1. Motivation & Domain Scope

Across 49 build slices, `nim-physics` has built rigid bodies (GJK/EPA, SAT, Static/Dynamic BVH, Heightfield, Featherstone ABA, Rotational CCD, TGS_Soft), soft bodies (XPBD SNH, cloth bending, thin-shell CCD, Lie-theoretic Cosserat rods, 3D MLS-MPM), multiphysics fluids/acoustics/thermal, 3D electromagnetics, 3D brittle Voronoi fracture, and 3D aerodynamics/BEMT flight dynamics — yet it still lacks a dedicated **3D wheeled vehicle, tire mechanics, and deformable-soil terramechanics** layer.

Every major general-purpose 3D physics engine (Jolt `VehicleConstraint`, PhysX `PxVehicle`, Bullet `btRaycastVehicle`, Project Chrono `Chrono::Vehicle` + Bekker/SCM) treats wheeled vehicle and tire–terrain interaction as a core subsystem. A generic `T: SomeFloat` 3D vehicle/tire/terramechanics layer serves all three audiences of `nim-physics`:
1. **Games:** Multi-axle cars, trucks, and off-road buggies with progressive suspension, asymmetric bump/rebound damping, anti-roll bars, Ackermann steering, open/LSD/Torsen differentials, and raycast/sweep wheel contact over `StaticBvh`, `Heightfield`, and rigid bodies.
2. **Engineering simulations:** Pacejka Magic Formula (MF 5.2/6.1) pure and combined-slip tire forces, load sensitivity, camber thrust, pneumatic trail & self-aligning moment $M_z$, transient relaxation-length carcass dynamics, and Segel/Milliken yaw-stability & understeer-gradient analysis.
3. **Scientific & planetary robotics:** Bekker–Wong–Reece off-road terramechanics with Janosi–Hanamoto shear displacement and Gauss–Legendre rim-stress integration for planetary rovers (Apollo LRV lunar regolith) and deformable terrain (dry sand, clay).

---

## 2. Authoritative Mathematical Formulations

### 2.1 Pacejka Magic Formula (MF 5.2 / 6.1) — Load Sensitivity, Combined Slip & Self-Aligning Moment
Following Pacejka (2012, *Tire and Vehicle Dynamics*, 3rd ed., Ch. 4), in a right-handed Y-up contact-patch frame ($\hat{\mathbf{e}}_x$ wheel forward, $\hat{\mathbf{e}}_y = \hat{\mathbf{n}}$ surface normal, $\hat{\mathbf{e}}_z = \hat{\mathbf{e}}_x \times \hat{\mathbf{e}}_y$ wheel right):
- Normalized load increment $df_z = \operatorname{clamp}((F_z - F_{z0}) / F_{z0}, -0.95, 3.0)$.
- Load-sensitive peak friction: $\mu_x(F_z) = \max(\mu_{\min}, p_{Dx1} + p_{Dx2}\,df_z)$, $\mu_y(F_z) = \max(\mu_{\min}, p_{Dy1} + p_{Dy2}\,df_z)$ with $p_{Dx2}, p_{Dy2} \le 0$; peak forces $D_x = \mu_x F_z$, $D_y = \mu_y F_z$.
- Nonlinear load-dependent slip & cornering stiffnesses:
  $$K_{x\kappa} = F_z (p_{Kx1} + p_{Kx2}\,df_z) e^{p_{Kx3}\,df_z}, \qquad K_{y\alpha} = p_{Ky1} F_{z0} \sin\!\left(2\arctan\frac{F_z}{p_{Ky2} F_{z0}}\right)$$
  with $B_x = K_{x\kappa} / (C_x D_x)$ and $B_y = K_{y\alpha} / (C_y D_y)$.
- Pure-slip Magic Formula (with camber thrust $K_{y\gamma} F_z \gamma$):
  $$F_{x0}(\kappa) = D_x \sin\!\Big(C_x \arctan\big(B_x \kappa - E_x(B_x \kappa - \arctan(B_x \kappa))\big)\Big)$$
  $$F_{y0}(\alpha, \gamma) = -D_y \sin\!\Big(C_y \arctan\big(B_y \alpha - E_y(B_y \alpha - \arctan(B_y \alpha))\big)\Big) + K_{y\gamma} F_z \gamma$$
- Combined-slip cosine weighting functions (Pacejka MF 5.2/6.1, Ch. 4.3.2):
  $$G_{x\alpha}(\kappa, \alpha) = \cos\!\big(C_{x\alpha}\arctan(B_{x\alpha}\alpha)\big), \quad B_{x\alpha} = r_{Bx1}\cos(\arctan(r_{Bx2}\kappa))$$
  $$G_{y\kappa}(\kappa, \alpha) = \cos\!\big(C_{y\kappa}\arctan(B_{y\kappa}\kappa)\big), \quad B_{y\kappa} = r_{By1}\cos(\arctan(r_{By2}(\alpha - r_{By3})))$$
  $$F_x = G_{x\alpha} F_{x0}, \qquad F_y = G_{y\kappa} F_{y0}$$
  Note: empirical MF 5.2 parameters can exceed the unit friction ellipse $\sqrt{(F_x/D_x)^2 + (F_y/D_y)^2}$ by ~4% at intermediate $(\kappa, \alpha)$; an opt-in `clampEllipse: bool` projects $(F_x/D_x, F_y/D_y)$ onto the unit ellipse when strict Coulomb cone bounds are required.
- Pneumatic trail & self-aligning moment $M_z$:
  $$t(\alpha) = D_t \cos\!\Big(C_t \arctan\big(B_t\alpha - E_t(B_t\alpha - \arctan(B_t\alpha))\big)\Big)\cos\alpha, \qquad M_z = -t(\alpha) F_y + D_r \cos(\arctan(B_r\alpha))$$

### 2.2 Singularity-Free Transient Relaxation-Length Dynamics (Pacejka 2012 Ch. 7; Bernard & Clover 1995)
Algebraic slip $\kappa = (\omega_w R_e - v_x)/|v_x|$ and $\alpha = \operatorname{atan2}(v_z, |v_x|)$ are singular as $v_x \to 0$. Tracking longitudinal and lateral carcass deflections $(u, v)$ with relaxation lengths $(\sigma_\kappa, \sigma_\alpha)$ removes the singularity completely:
$$\sigma_\kappa \dot{u} + |v_x| u = \sigma_\kappa (\omega_w R_e - v_x), \qquad \sigma_\alpha \dot{v} + |v_x| v = \sigma_\alpha v_z$$
$$\kappa' = \frac{u}{\sigma_\kappa}, \qquad \alpha' = \arctan\!\left(\frac{v}{\sigma_\alpha}\right)$$
Over substep $h$, the exact exponential integrator with $\phi_1(-a h) = (1 - e^{-ah})/a$ (using a 4th-order Taylor series for $a h < 10^{-5}$) is **unconditionally stable for any $h > 0$ and any $|v_x| \ge 0$**:
$$u_{n+1} = u_n e^{-a_x h} + v_{sx}\, h\, \phi_1(-a_x h), \quad a_x = \frac{|v_x|}{\sigma_\kappa}$$
At $v_x = 0$, the tire behaves as a smooth visco-elastic carcass spring with Pacejka's cosine-faded low-speed viscous damping ($w_{\text{damp}} = \frac{1}{2}(1 + \cos(\pi |v_x|/v_{\text{damp}}))$ for $|v_x| < v_{\text{damp}}$) that eliminates parking-grade oscillation.

### 2.3 Bekker–Wong–Reece Off-Road Terramechanics (Bekker 1969; Wong & Reece 1967; Janosi & Hanamoto 1961; Wong 2008)
For a rigid wheel of radius $R$ and width $b$ on deformable soil $(k_c, k_\phi, n, c, \phi, K, c_1, c_2, \kappa_{\text{exit}})$:
- **Closed-form Bekker small-sinkage limit** (Bekker 1969; Wong 2008, Eqs. 2.40 & 2.43):
  $$z_0 = \left(\frac{3 W}{(3 - n)(k_c + b k_\phi)\sqrt{2 R}}\right)^{\frac{2}{2n+1}}, \qquad R_c = \frac{b (k_c/b + k_\phi)}{n + 1} z_0^{n+1}$$
- **Full Wong–Reece (1967) rim stress integration** over entry angle $\theta_1 = \arccos(1 - z/R)$, exit angle $\theta_2 = -\kappa_{\text{exit}} \theta_1$, and maximum-stress angle $\theta_m = (c_1 + c_2 |s|)\theta_1$:
  - Normal stress $\sigma(\theta) = (k_c/b + k_\phi) R^n (\cos\theta_{\text{eff}} - \cos\theta_1)^n$ on front ($[\theta_m, \theta_1]$) and rear ($[\theta_2, \theta_m]$) arcs.
  - Janosi–Hanamoto (1961) + Ishigami et al. (2007) 2D shear displacement:
    $$j_x(\theta) = R\big[(\theta_1 - \theta) - (1 - s)(\sin\theta_1 - \sin\theta)\big], \qquad j_y(\theta) = R(1 - s)(\theta_1 - \theta)\tan\alpha$$
    $$\tau_{\max}(\theta) = (c + \sigma(\theta)\tan\phi)\left(1 - e^{-\|\mathbf{j}\|/K}\right)$$
  - 8-point Gauss–Legendre quadrature per arc (16 evaluations total, zero heap allocation) yields vertical load $W(z)$, drawbar pull $DP$, compaction resistance $R_c$, driving torque $T_w$, and lateral soil force $F_y$.
  - Equilibrium sinkage $z$ solving $W(z) = W_{\text{target}}$ uses bracketed central-difference Newton seeded at $z_0$ (converges in 2–4 iterations to $10^{-13}$ in `f64` and $10^{-6}$ in `f32`).

### 2.4 Ackermann Geometry, Differentials & Segel/Milliken Steady-State Cornering
- **Ackermann steering** (wheelbase $L$, track $t$, factor $\eta \in [0, 1]$): $\delta_{\text{in}} = \arctan(L\tan|\delta| / (L - \frac{1}{2}\eta t \tan|\delta|))$, $\delta_{\text{out}} = \arctan(L\tan|\delta| / (L + \frac{1}{2}\eta t \tan|\delta|))$; satisfies $\cot\delta_{\text{out}} - \cot\delta_{\text{in}} = t/L$ identically at $\eta = 1$.
- **Differentials** (Open, Viscous/Clutch LSD, Torsen torque-bias ratio): strictly conserve total axle torque $\tau_L + \tau_R = \tau_{\text{in}}$.
- **Segel (1956) / Milliken & Milliken (1995) linear bicycle benchmark**: steady-state yaw rate $r_{ss} = \frac{v_x \delta}{L (1 + K_{us} v_x^2 / (L g))}$ with understeer gradient $K_{us} = W_f / C_{\alpha f} - W_r / C_{\alpha r}$ across understeer ($K_{us} > 0$), neutral ($K_{us} = 0$), and oversteer ($K_{us} < 0$) regimes.

---

## 3. Cartograph Registry & Department Audit

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists — no vehicle/terramechanics department.
- **Library checked (`.cartograph/library/universal/`, 43 widgets):** `rg -i "tire|vehicle|wheel|pacejka|bekker|terramech|suspension|ackermann" .cartograph/library --glob "widget.json"` returned **zero matches**.
- **Plan for Build Slice 50:** Create, validate, and check in NEW portable widget **`universal-vehicle-tire3d-nim` v1.0.0** (generic `T: SomeFloat`, zero external deps, zero steady-state allocations) and live-import it from `src/nim_physics/dynamics/vehicle.nim` (advancing Gate 4 ledger from `43 total / 40 live (93.0%)` to `44 total / 41 live (93.2%)`). Reuse `universal-curve-validation-nim` in tests.

---

## 4. Live Slot 0 Prototype Verification (`vault/prototypes/cycle196_vehicle_tire_proto.nim`)

Compiled and executed on Nim 2.4.4 (`-d:release -d:nimAllocStats`, `--mm:arc` and `--mm:orc`, `float64` and `float32`):

| Check | `float64` Measured | `float32` Measured | Notes |
|---|---|---|---|
| Pacejka load sensitivity ($2\text{ kN} \to 6\text{ kN}$) | $\mu = 1.0802 > 0.9917$ | $\mu = 1.0802 > 0.9917$ | Negative $d\mu/dF_z$ confirmed |
| Combined-slip ellipse (unclamped / clamped) | `1.0406` / `1.000000` | `1.0406` / `1.000000` | Empirical MF5.2 overshoot documented; opt-in clamp exact |
| Pneumatic trail & $M_z$ at $\alpha = 3.4^\circ$ | `28.1 mm`, `85.66 Nm` | `28.1 mm`, `85.66 Nm` | Restoring aligning moment |
| Relaxation-length analytical step error | `6.939e-18 m` | `2.794e-09 m` | Exact exponential integrator |
| Parked tire on $15^\circ$ hill (2.0 s, $v_x(0)=0$) | $v_{x,\text{end}} = 9.15\times 10^{-3}\text{ m/s}$ | $v_{x,\text{end}} = 9.15\times 10^{-3}\text{ m/s}$ | Singularity-free, zero blowup |
| Apollo LRV Bekker limit ($W=280\text{ N}$) | $z$: `18.279` vs `18.197 mm` (`0.45%`), $R_c$: `31.605` vs `31.321 N` (`0.90%`), 3 iters | `0.45%` / `0.91%`, 2 iters | Exact small-sinkage agreement |
| Apollo LRV full Wong–Reece ($s=0.2$) | $DP = 72.48\text{ N}$, loadErr `4.45e-13`, 4 iters | $DP = 72.48\text{ N}$, loadErr `1.85e-06`, 3 iters | Fast quadratic convergence |
| Dry Sand Bekker limit ($W=2500\text{ N}$) | $z$: `69.621` vs `69.376 mm` (`0.35%`), $R_c$: `596.15` vs `591.76 N` (`0.74%`), 3 iters | `0.35%` / `0.74%`, 2 iters | Wong (2008) Table 2.3 |
| Dry Sand full Wong–Reece ($s=0.2$) | $DP = 293.38\text{ N}$, loadErr `1.33e-13`, 4 iters | $DP = 293.38\text{ N}$, loadErr `9.77e-08`, 3 iters | Monotonic $DP(s)$ |
| Ackermann $\cot\delta_{\text{out}} - \cot\delta_{\text{in}} - t/L$ | `4.441e-16` | `1.192e-07` | Machine precision |
| LSD & Torsen torque conservation | `0.000e+00` | `0.000e+00` | Exact |
| Segel/Milliken yaw rate (Under / Neutral / Over) | `1.83e-6` / `2.18e-5` / `3.91e-5` | `3.04e-6` / `1.78e-5` / `3.32e-5` | Matches analytical $r_{ss}$ |
| Steady-state heap allocs (10k evals, ARC & ORC) | `0 allocs / 0 deallocs` | `0 allocs / 0 deallocs` | Zero-GC hot path |

### Traps Caught in Slot 0
1. **Bekker $R_c$ exponent:** Substituting $z_0$ into $R_c = \frac{b k_{\text{eq}}}{n+1} z_0^{n+1}$ gives exponent $\frac{2(n+1)}{2n+1}$ on $W$, not $\frac{n+1}{n}$; computing $R_c$ directly from $z_0$ eliminated a 54× bug and brought $R_c$ within 0.74–0.90% of full Wong–Reece.
2. **Newton finite-difference step:** Forward-difference `dz = 1e-5 * z` stalled `f64` Newton to 16 iterations; switching to central-difference `relStep = 1e-6` (`f64`) / `1e-3` (`f32`) cut convergence to **2–4 iterations**.
3. **Oversteer critical speed:** At $v_x = 20\text{ m/s}$ ($0.85\,v_{\text{crit}}$) and $\delta = 0.03\text{ rad}$, $a_y \approx 1.79\,g$ leaves the linear $\arctan$ regime; testing the linear Segel/Milliken benchmark at $\delta = 0.005\text{ rad}$ yields $< 4\times 10^{-5}$ relative error across all three regimes.

---

## 5. Next Steps (Cycle 197, Slot 1)
1. Design & prototype full 3D `PhysicsWorld[T]` multi-axle vehicle coupling (`stepVehiclesSubstep(h)`):
   - Wheel suspension raycast / sphere-cast against `StaticBvh`, `Heightfield`, and rigid bodies (using live substep chassis pose `emLivePose`), asymmetric bump/rebound damping, progressive bump stops, and axle anti-roll bars.
   - Implicit/sub-stepped wheel-spin angular-velocity solver ($I_w \dot{\omega}_w = \tau_{\text{drive}} - \tau_{\text{brake}} - F_x R_e - \tau_{\text{rr}}$) that stays unconditionally stable under locked brakes and zero-speed hill holds.
   - End-to-end 3D `PhysicsWorld[T].step()` prototype verifying quarter-car harmonic suspension ($\omega_n, \zeta$), anti-roll bar roll stiffness $K_\phi$, 4-wheel 3D steady-state skidpad matching Segel/Milliken $r_{ss}$, and 4-wheel lunar rover slope climbing on a `Heightfield` using Bekker–Wong–Reece soil!
