# 3D Aerodynamics, Unsteady Lifting Surfaces, Rotor BEMT & 6-DoF Flight Dynamics (Slice 48, Slot 0)

- **Cycle:** 188 (Slot 0 — Research Wake, Even Creative Physics Track -> Build Slice 48)
- **Date:** 2026-12-25
- **Target Build Slice:** Build Slice 48 (Even Creative Physics Exploration)
- **Planned Cartograph Widget:** NEW `universal-aerodynamics3d-nim` v1.0.0 (live-imported via `src/nim_physics/fields/aerodynamics.nim`, advancing Gate 4 ledger from `42 total / 33 live` to `43 total / 34 live`)

---

## 1. Motivation & Domain Scope

`nim-physics` now covers rigid bodies (GJK/EPA, SAT, BVH, Heightfield, Featherstone ABA, Rotational CCD), soft bodies (XPBD SNH, cloth bending, thin-shell CCD, Lie-theoretic Cosserat rods, 3D MLS-MPM elastoplasticity), multiphysics fluids/acoustics/thermal, 3D electromagnetics, and 3D brittle Voronoi fracture — yet its aerodynamic capability is limited to scalar isotropic `dfLinearDrag` / `dfQuadraticDrag` in `src/nim_physics/fields/fields.nim`. It lacks **3D lifting surfaces, unsteady stall/indicial aerodynamics, blade-element rotor propulsion, atmosphere modeling, and bluff-body Reynolds/Magnus dynamics**.

A first-class, generic `T: SomeFloat` 3D aerodynamics & flight-dynamics layer serves all three engine audiences:
1. **Games & real-time simulation:** Fixed-wing aircraft, gliders, quadrotors/helicopters, rockets, birds, boomerangs, and spinning sports projectiles coupled directly inside `PhysicsWorld[T].step()` and `stepParallel()`, automatically exhibiting roll damping ($C_{l_p}$), dihedral stability ($C_{l_\beta}$), ground effect, spin/stall recovery, and Magnus curveballs.
2. **Engineering simulations:** Multi-strip blade-element lifting surfaces with flap/aileron/elevator/rudder control deflections, Prandtl tip-loss Blade-Element Momentum Theory (BEMT) propellers/rotors with hover Figure of Merit ($FM$) and yaw reaction torque, ISA 1976 altitude atmosphere ($0..20\,\text{km}$), and Cheeseman–Bennett ground-effect thrust boost.
3. **Scientific computing:** Exact exponential state-space R. T. Jones (1940) two-pole Wagner unsteady indicial lift lag, $C^0$-continuous $360^\circ$ Viterna–Corrigan (1982) post-stall airfoil polars, overflow-safe Morrison (2013) sphere drag across 13 orders of magnitude of Reynolds number ($\text{Re} \in [10^{-4}, 10^9]$), and analytical verification against Prandtl lifting-line induced drag, strip-theory $C_{l_p} = -C_{L,\alpha}/6$, and Lanchester (1908) phugoid oscillation period $T_p = \sqrt{2}\pi V_0 / g$.

---

## 2. Literature & Reference-Engine Survey

1. **Prandtl, L. (1918, 1921).** *Tragflügeltheorie* / *Applications of Modern Hydrodynamics to Aeronautics.* NACA Report 116.
   - Finite-wing lift-slope reduction $C_{L,\alpha,\text{3D}} = C_{L,\alpha,\text{2D}} / [1 + C_{L,\alpha,\text{2D}} / (\pi e \text{AR})]$, induced drag $C_{D,i} = C_L^2 / (\pi e \text{AR})$ (elliptical span efficiency $e = 1$), and rotor tip-loss factor $F = \frac{2}{\pi}\arccos(e^{-f})$ with $f = \frac{N_b}{2}\frac{R - r}{r \sin\phi}$.
2. **Jones, R. T. (1940).** *The Unsteady Lift of a Wing of Finite Aspect Ratio.* NACA Report 681 (see also NACA TN-666).
   - Two-pole exponential approximation to Wagner's indicial lift response for a sudden angle-of-attack step:
     $$\phi(s) = 1 - A_1 e^{-b_1 s} - A_2 e^{-b_2 s}, \qquad A_1 = 0.165,\; b_1 = 0.0455,\; A_2 = 0.335,\; b_2 = 0.300$$
     where $s = 2 V t / c$ is dimensionless distance traveled in semi-chords. Maps to a 2-state linear ODE with an **exact unconditionally-stable exponential update** requiring zero heap allocations and zero matrix inversions.
3. **Viterna, L. A., & Corrigan, R. D. (1982).** *Fixed Pitch Rotor Performance of Large Horizontal Axis Wind Turbines.* NASA CP-2230 (and Tangler et al. 2004b, NREL/CP-500-36834).
   - Exact $C^0$-continuous $360^\circ$ post-stall airfoil polar extrapolation parameterized by aspect ratio $\text{AR}$ ($C_{D,\max} = 1.11 + 0.018\,\text{AR}$ for $\text{AR} \le 50$), matching attached-flow $(C_{L,s}, C_{D,s})$ at stall angle $\alpha_s$ and flat-plate normal drag $(0, C_{D,\max})$ at $\alpha = 90^\circ$.
4. **Glauert, H. (1935)** (*Airplane Propellers*, in Durand *Aerodynamic Theory* Vol. IV) & **Leishman, J. G. (2006)** (*Principles of Helicopter Aerodynamics*, 2nd ed., Cambridge Univ. Press).
   - Blade-Element Momentum Theory (BEMT) combining radial momentum annuli with 2D blade-element lift/drag, Prandtl tip-loss factor $F$, hover Figure of Merit $FM = T v_i / P$ ($v_i = \sqrt{T/(2\rho A)}$), and Glauert high-thrust / vortex-ring-state correction for descending rotors.
5. **Cheeseman, I. C., & Bennett, W. E. (1955).** *The Effect of the Ground on a Helicopter Rotor in Forward Flight.* ARC R&M 3021.
   - Method-of-images hover ground-effect thrust ratio at constant power: $T_{\text{IGE}} / T_{\text{OGE}} = 1 / [1 - (R / (4z))^2]$ (giving exact $4/3$ at $z = R/2$).
6. **Wieselsberger, C. (1921).** *Wing Resistance Near the Ground.* NACA TM-77; and **McCormick, B. W. (1995)** (*Aerodynamics, Aeronautics, and Flight Mechanics*).
   - Wing-in-ground-effect induced-drag reduction factor $\sigma(h/b) = (16 h / b)^2 / [1 + (16 h / b)^2]$, smoothly reducing $C_{D,i}$ near the surface.
7. **Lanchester, F. W. (1908).** *Aerodonetics.* Constable & Co.
   - Classical longitudinal phugoid oscillation period $T_p = \sqrt{2}\pi V_0 / g$ for a trimmed glider exchanging kinetic and gravitational potential energy at near-constant angle of attack.
8. **Morrison, F. A. (2013).** *An Introduction to Fluid Mechanics* (Cambridge Univ. Press, Ch. 8) — smooth single-expression sphere drag correlation $C_D(\text{Re})$ valid from Stokes flow ($24/\text{Re}$) through the Newton plateau ($\approx 0.44$) and supercritical drag crisis ($\text{Re} \approx 3 \times 10^5$); paired with **Oesterlé, B., & Bui Dinh, T. (1998)** (*Exp. Fluids* 25, 16–22) / **Nathan, A. M. (2008)** (*Am. J. Phys.* 76, 119–124) Robins–Magnus lift $C_L(\text{Sr})$ as a function of spin ratio $\text{Sr} = r \|\boldsymbol{\omega}\| / V$.
9. **U.S. Standard Atmosphere, 1976** (NOAA-S/T 76-1562) & **Sutherland (1893)** dynamic viscosity law for air.

---

## 3. Exact Mathematical Formulation

### 3.1 ISA 1976 Standard Atmosphere ($h \in [-1, 20]\,\text{km}$)
- Troposphere ($h \le 11\,\text{km}$): $T(h) = T_0 - L h$, $P(h) = P_0 (T(h)/T_0)^{g_0 / (R_{\text{air}} L)}$ with $T_0 = 288.15\,\text{K}$, $P_0 = 101325\,\text{Pa}$, $L = 0.0065\,\text{K/m}$, $g_0 = 9.80665\,\text{m/s}^2$, $R_{\text{air}} = 287.05287\,\text{J/(kg}\cdot\text{K)}$.
- Lower stratosphere ($11 < h \le 20\,\text{km}$): isothermal $T = 216.65\,\text{K}$, $P(h) = P_{11}\exp[-g_0(h - 11000)/(R_{\text{air}} T_{11})]$.
- Density $\rho = P / (R_{\text{air}} T)$, speed of sound $a = \sqrt{\gamma R_{\text{air}} T}$ ($\gamma = 1.4$), Sutherland dynamic viscosity $\mu(T) = 1.458\times 10^{-6}\,T^{3/2}/(T + 110.4)$.

### 3.2 $C^0$-Continuous $360^\circ$ Airfoil Polar (Thin-Airfoil + Viterna–Corrigan 1982)
With finite-wing lift slope $C_{L,\alpha,\text{3D}} = C_{L,\alpha} / [1 + C_{L,\alpha}/(\pi e \text{AR})]$ and $C_{D,\max} = 1.11 + 0.018\min(\text{AR}, 50)$:
- **Attached** ($|\alpha| \le \alpha_s$): $C_L = C_{L,\alpha,\text{3D}}\sin\alpha$, $C_D = C_{D0} + \sigma_{\text{GE}} C_L^2 / (\pi e \text{AR})$.
- **Post-stall** ($\alpha_s < |\alpha| \le \pi/2$, Viterna–Corrigan 1982):
  $$C_L(|\alpha|) = \frac{C_{D,\max}}{2}\sin(2|\alpha|) + A\frac{\cos^2|\alpha|}{\sin|\alpha|}, \qquad C_D(|\alpha|) = C_{D,\max}\sin^2|\alpha| + B\cos|\alpha|$$
  $$A = (C_{L,s} - C_{D,\max}\sin\alpha_s\cos\alpha_s)\frac{\sin\alpha_s}{\cos^2\alpha_s}, \qquad B = \frac{C_{D,s} - C_{D,\max}\sin^2\alpha_s}{\cos\alpha_s}$$
- **Reversed flow** ($|\alpha| > \pi/2$): mirror $\alpha' = \pi - |\alpha|$ with reversed lift sign and symmetric drag.
- **Pitching moment about $c/4$:** $C_{m,c/4} = C_{m0} - 0.25\sin^2(|\alpha|)\,C_N(\alpha)$, smoothly migrating the center of pressure from $c/4$ in attached flow to $c/2$ at $\alpha = 90^\circ$.

### 3.3 Exact Exponential-Integrator R. T. Jones (1940) Wagner State-Space Lag
Define dimensionless semi-chord travel $\Delta s = 2 V \Delta t / c$. Reformulating the two lag states $y_k(s) = A_k w(s) - z_k(s)$ yields:
$$y_k'(s) + b_k y_k(s) = b_k A_k w(s), \qquad \alpha_{\text{eff}}(s) = (1 - A_1 - A_2)\,w(s) + y_1(s) + y_2(s)$$
For piecewise-constant $3/4$-chord downwash angle $w = \alpha_{3/4}$ over $\Delta s > 0$, the **exact exponential update**:
$$y_k(s + \Delta s) = e^{-b_k \Delta s} y_k(s) + A_k (1 - e^{-b_k \Delta s})\,\alpha_{3/4}$$
is unconditionally stable for arbitrary $\Delta s > 0$ and reproduces the exact step response $\phi(s) = 1 - 0.165 e^{-0.0455 s} - 0.335 e^{-0.300 s}$ to machine epsilon (`3.331e-16` in `float64`, `1.192e-7` in `float32`).

### 3.4 Multi-Strip 3D Lifting Surface & Rotor BEMT
- **3D Lifting Surface:** Subdivide span $b$ into $N_s$ strips (taper $c_r \to c_t$, sweep $\Lambda$, dihedral $\Gamma$, linear washout $\theta_{\text{tw}}$, control-surface flap deflection $\delta_f$ via Glauert effectiveness $\tau_f$). At each strip's local quarter-chord point $\mathbf{r}_i$, compute relative airflow $\mathbf{v}_{\text{rel},i} = \mathbf{v}_{\text{body}} + \boldsymbol{\omega} \times \mathbf{r}_i - \mathbf{v}_{\text{wind}}(\mathbf{x}_i)$, project onto local strip chord/normal axes, apply optional per-strip Wagner lag and Wieselsberger ground effect, and accumulate $\mathbf{F} = \sum_i \mathbf{F}_i$ and $\boldsymbol{\tau} = \sum_i (\mathbf{r}_i \times \mathbf{F}_i + \mathbf{M}_{c/4,i})$.
- **3D BEMT Rotor / Propeller:** $N_b$ blades over $[R_{\text{hub}}, R]$ discretized into $N_r$ annuli with Prandtl tip-loss factor $F$, damped quadratic / bounded-bisection inflow solver (guaranteed convergence, zero NaN), Cheeseman–Bennett ground-effect boost $T_{\text{IGE}}/T_{\text{OGE}} = 1/[1 - (R/4z)^2]$ (clamped at $z \ge 0.35 R$), emitting thrust $\mathbf{T}$, reaction torque $\mathbf{Q}$, and (in Slot 1) forward-flight H-force / Glauert windmill-brake smoothing.

### 3.5 Overflow-Safe Morrison (2013) Sphere Drag & Robins–Magnus Lift (**Live `float32` Trap Caught!**)
Naive evaluation of Morrison's third term $\frac{0.411\,u^{-7.94}}{1 + u^{-8.0}}$ ($u = \text{Re} / 2.63\times 10^5$) **overflowed `float32` to `Inf / Inf = -nan` at $\text{Re} = 0.1$** in our Slot 0 prototype because $(3.8\times 10^{-7})^{-8} \approx 2.3\times 10^{51} > \text{FLT\_MAX}$.
Multiplying numerator and denominator by $u^8$ for $u \le 1$ gives an algebraically identical, strictly overflow-free piecewise evaluation across all $\text{Re} \in (0, \infty)$:
$$t_3(u) = \begin{cases} \dfrac{0.411\,u^{0.06}}{1 + u^{8.0}}, & u \le 1 \\[6pt] \dfrac{0.411\,u^{-7.94}}{1 + u^{-8.0}}, & u > 1 \end{cases}$$
Paired with Robins–Magnus lift $\mathbf{F}_M = \frac{1}{2}\rho (\pi r^2) C_L(\text{Sr}) \|\mathbf{v}_{\text{rel}}\| (\hat{\boldsymbol{\omega}} \times \mathbf{v}_{\text{rel}})$ and viscous spin-decay torque.

---

## 4. Cartograph Registry & Department Audit

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists — no aerodynamics/physics department.
- **Library checked (`.cartograph/library/universal/`, 42 widgets; `modeling/`, 4 widgets):**
  - Existing physics widgets cover math (`aabb3d`, `quat3d`, `inertia3d`, `onb3d`, `simd4`, `morton3d`), collision (`gjk-epa3d`, `dynamic-bvh3d`, `static-bvh3d`, `heightfield3d`, `rotational-ccd3d`, `thin-shell-ccd`, `contact-manifold3d`), dynamics (`rigid-rotation`, `symplectic-integrators`, `featherstone-aba`, `swing-twist3d`, `gen-arena`, `union-find`, `graph-coloring`, `hypergraph-coloring`, `pair-events`, `fork-join-pool`, `radix-sort64`, `fp-state-hash`), soft/fracture (`snh-xpbd`, `cloth-bending`, `cosserat-rod3d`, `mls-mpm3d`, `convex-fracture3d`, `spatial-hash3d`), fluids/acoustics/thermal (`pbf-fluid3d`, `fluid-coupling3d`, `rheology3d`, `view-factor3d`, `acoustic-probe3d`, `reverb-enclosure3d`, `spectral-psd`, `vibro-panel3d`), electromagnetics (`electromagnetics3d`), and benchmarks/validation (`bench-stats`, `curve-validation`).
  - **Zero aerodynamics / lifting-surface / BEMT / flight-dynamics widgets exist.**
- **Plan for Build Slice 48:** Create, validate, and check in NEW portable widget **`universal-aerodynamics3d-nim` v1.0.0** (zero external deps, generic `T: SomeFloat`, zero-alloc kernels) and live-import it from `src/nim_physics/fields/aerodynamics.nim` (zero shadow duplication; Gate 4 ledger advances **42 total / 33 live -> 43 total / 34 live**).

---

## 5. Live Slot 0 Prototype Verification (`vault/prototypes/cycle188_aero_proto.nim`)

Compiled and run with `nim c -r -d:release` (Nim 2.4.4) across both `float64` and `float32`:

| Benchmark / Invariant | `float64` | `float32` | Analytical / Standard Reference |
|---|---|---|---|
| ISA 1976 sea-level $\rho$ ($0\,\text{m}$) | `1.225000` | `1.225000` | `1.225000 kg/m³` ($T=288.15\,\text{K}$, $a=340.294\,\text{m/s}$) |
| ISA 1976 tropopause $\rho$ ($11\,\text{km}$) | `0.363918` | `0.363918` | `0.363918 kg/m³` ($T=216.65\,\text{K}$, $a=295.069\,\text{m/s}$) |
| Viterna–Corrigan $C^0$ at $\alpha_s \pm 10^{-6}$ | `dCl=1.751e-6, dCd=1.177e-6` | `dCl=1.907e-6, dCd=1.214e-6` | Continuous across stall; at $90^\circ$: $C_L=0$, $C_D=1.2540$ |
| Jones (1940) Wagner step response $s \in [0, 20]$ | `maxErr = 3.331e-16` | `maxErr = 1.192e-07` | Exact machine-precision exponential integrator |
| Rectangular wing strip roll-damping $C_{l_p}$ ($N=32$) | `-1.046175` (`relErr=9.766e-4`) | `-1.046175` (`relErr=9.767e-4`) | Exact $-2\pi/6 = -1.047198$ |
| Overflow-safe Morrison (2013) $C_D(\text{Re})$ | `1e-4->240000.1`, `3e5->0.1734`, `1e9->0.2499` | Identical, **zero NaN** | Stokes $24/\text{Re}$ through drag crisis |
| BEMT hover rotor ($R=0.5\,\text{m}$, $N_b=2$, $200\,\text{rad/s}$) | `T=63.655 N, Q=2.2121 Nm, FM=0.8275` | Identical | $v_i=5.752\,\text{m/s}$; IGE($z=R/2$)=`1.3333` (exact $4/3$) |
| Lanchester (1908) trimmed glider phugoid period | `6.0429 s` (`relErr=3.715e-5`) | `6.0429 s` (`relErr=3.109e-5`) | Exact $\sqrt{2}\pi V_0/g = 6.0427\,\text{s}$ |

---

## 6. Slot 1 & Slot 2 Roadmap (-> Build Slice 48)

- **Cycle 189 (Slot 1 — Deep Coupling & Full-World Prototype):**
  1. Extend BEMT to general 3D axial + edgewise forward flight (Glauert high-thrust / vortex-ring-state smooth transition, H-force & rolling moment in forward flight, bounded-bisection inflow solver).
  2. Prototype `AeroSystem[T]` coupled end-to-end with `PhysicsWorld[T].step()` and `stepParallel()` (auditing all substep hook sites alongside `emSystems` / `mpmSystems`, wind-field sampling, zero-alloc scratch buffers under `-d:nimAllocStats` ARC & ORC, and deterministic `S == T1 == T4 == T8` state hashes).
  3. Verify 3 full 6-DoF rigid-body flight scenarios inside `PhysicsWorld[T].step()`: (a) trimmed fixed-wing glider Lanchester phugoid + roll-damping decay, (b) 4-rotor quadrotor hover + Cheeseman–Bennett ground-effect liftoff + yaw torque balance, (c) spinning baseball/golf-ball Robins–Magnus curved trajectory & Morrison terminal-velocity sweep across $\text{Re}$.
- **Cycle 190 (Slot 2 — Pre-Flight Spec Freeze):**
  1. Freeze `universal-aerodynamics3d-nim` v1.0.0 exact API, `src/nim_physics/fields/aerodynamics.nim` adapter, `world.nim` substep hooks, `examples/flight_dynamics.nim`, `benchmarks/bench_suite.nim`, and 10-gate `tests/test_slice48_aerodynamics.nim` (including adversarial sweeps over aspect ratio, stall/inverted flight, $\text{Re} \in [10^{-3}, 10^8]$, rotor RPM/descent, and multi-thread determinism).
