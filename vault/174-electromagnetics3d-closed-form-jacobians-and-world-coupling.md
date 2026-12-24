# 174 — Closed-Form 3D Reitz–Saslow Eddy Currents, Analytical Field Jacobians & PhysicsWorld Magneto-Mechanics (Cycle 173, Slot 1 — Build Slice 44 Research)

**Date:** 2026-12-24 (UTC) / 2026-12-24 (UTC-6)  
**Cycle:** 173 (Slot 1 — Build Slice 44, Even Creative Physics Exploration Track)  
**Target Build Slice:** Build Slice 44 (Cycle 175, Slot 3)  
**Live Prototype:** `vault/prototypes/cycle173_magnetomechanics_world_proto.nim`

---

## 1. Exact Closed-Form 3D Reitz–Saslow Receding-Image Force & Torque

In Cycle 172 (Note 173), evaluating the thin-sheet Maxwell receding-image integral via 16-point Gauss–Legendre quadrature with rational map $u = s/(1-s)$ degraded at $v/v_0 = 50$. Here we eliminate quadrature and finite differences entirely by deriving the **exact algebraic closed form** for an **arbitrary 3D magnetic dipole** $\mathbf{m}$ moving at **arbitrary 3D velocity** $\mathbf{v} = \mathbf{v}_\parallel + v_n \hat{\mathbf{n}}$ at height $z > 0$ above a thin conducting sheet with normal $\hat{\mathbf{n}}$ and diffusion speed $v_0 = 2/(\mu_0 \sigma h)$ (Maxwell 1872; Reitz 1970, *J. Appl. Phys.* 41(5), 2067–2071; Saslow 1992, *Am. J. Phys.* 60(8), 693–701).

### 1.1 Antiderivative Along the Receding-Image Ray
From the thin-sheet boundary condition $(\partial_t - v_0 \partial_n) \phi_{\text{ind}} = \partial_t \phi_{\text{mir}}$ on $z = 0$, the Duhamel characteristic integral along the receding-image ray $\mathbf{R}(\tau) = \mathbf{R}_0 + \mathbf{u}\tau$ ($\mathbf{R}_0 = 2z\hat{\mathbf{n}}$, $\mathbf{u} = \mathbf{v}_\parallel + (v_0 - v_n)\hat{\mathbf{n}}$, $\mathbf{w} = -\mathbf{v}_\parallel + v_n\hat{\mathbf{n}} = v_0\hat{\mathbf{n}} - \mathbf{u}$, mirror dipole $\mathbf{m}' = \mathbf{m} - 2(\mathbf{m}\cdot\hat{\mathbf{n}})\hat{\mathbf{n}}$) is:
$$\phi_{\text{ind}}(\mathbf{R}_0) = -\frac{1}{4\pi} \int_0^\infty (\mathbf{w}\cdot\nabla)(\mathbf{m}'\cdot\nabla)\!\left(\frac{1}{\|\mathbf{R}_0 + \mathbf{u}\tau\|}\right) d\tau.$$
Using the exact scalar antiderivative
$$G(\mathbf{R}, \mathbf{u}) = \frac{1}{u} \ln\big(u R + \mathbf{u}\cdot\mathbf{R}\big), \qquad \mathbf{u}\cdot\nabla G(\mathbf{R}, \mathbf{u}) \equiv \frac{1}{R},$$
every spatial derivative of order $\ge 1$ integrates in closed form: $\phi_{\text{ind}}(\mathbf{R}_0) = \frac{1}{4\pi} (\mathbf{w}\cdot\nabla)(\mathbf{m}'\cdot\nabla) G(\mathbf{R}_0, \mathbf{u})$.

### 1.2 Cancellation-Free Closed-Form Field, Torque & Force
In the sheet orthonormal frame $(\hat{\mathbf{e}}_1, \hat{\mathbf{e}}_2, \hat{\mathbf{n}})$ with $\hat{\mathbf{e}}_1 \parallel \mathbf{v}_\parallel$, $\mathbf{m} = (m_1, m_2, m_n)$, $Z = 2z$, $u_n = v_0 - v_n$ (clamping rapid upward escape $v_n \le 0.5 v_0$ so $u_n \ge 0.5 v_0 > 0$), $u = \sqrt{v_\parallel^2 + u_n^2}$, $s = v_\parallel/u$, $c = u_n/u > 0$, $r_0 = v_0/u$, $p = 1 + c > 1$, $C_B = \frac{\mu_0}{4\pi Z^3}$, $C_F = \frac{\mu_0}{4\pi Z^4}$, and cancellation-free near-$\mathbf{v}\to\mathbf{0}$ factors:
$$r_{0m1} \equiv r_0 - 1 = \frac{2 v_0 v_n - v_\parallel^2 - v_n^2}{u(v_0 + u)}, \qquad k_2 \equiv \frac{2 r_0}{1+c} - 1 = \frac{r_{0m1} + v_n/u}{1+c}, \qquad k_1 \equiv \frac{2 c r_0}{1+c} - 1 = \frac{2 c\, r_{0m1} - s^2/(1+c)}{1+c},$$
the exact induced magnetic field $\mathbf{B}_{\text{ind}}$, torque $\boldsymbol{\tau} = \mathbf{m} \times \mathbf{B}_{\text{ind}}$, and 3D force $\mathbf{F}_{\text{ind}}$ simplify to:
$$B_1 = C_B\!\left(m_1 k_1 + m_n \frac{2 r_0 s}{1+c}\right), \qquad B_2 = C_B\, m_2 k_2, \qquad B_n = 2 C_B\!\left(m_n r_{0m1} - m_1 \frac{r_0 s}{1+c}\right),$$
$$F_1 = -\frac{3 C_F r_0 s}{(1+c)^2}\Big[(2c+1)m_1^2 + m_2^2 + 2(1+c)m_n^2\Big], \qquad F_2 = -\frac{6 C_F r_0 s}{(1+c)^2} m_1 m_2,$$
$$F_n = -3 C_F\Big(m_1^2 k_1 + m_2^2 k_2 + 2 m_n^2 r_{0m1}\Big).$$
**Exact physical invariants satisfied identically:**
- $\mathbf{v} = \mathbf{0} \implies \mathbf{B}_{\text{ind}} = \mathbf{0},\, \mathbf{F}_{\text{ind}} = \mathbf{0},\, \boldsymbol{\tau}_{\text{ind}} = \mathbf{0}$ (zero cancellation).
- $v_0 \to 0$ (superconducting limit) $\implies \mathbf{B}_{\text{ind}} = C_B(-m_1, -m_2, -2m_n)$, $F_n = 3 C_F(m_1^2 + m_2^2 + 2m_n^2)$ (exact Meissner mirror dipole).
- Horizontal motion ($v_n = 0 \implies r_0 = c$): **exact** Reitz–Saslow drag-to-lift ratio $-F_1 / F_n = v_0 / v_\parallel$ for every 3D dipole orientation, non-zero lateral force $F_2 \propto -m_1 m_2$ for obliquely tilted dipoles, and strict passivity $\mathbf{F}\cdot\mathbf{v} \le 0$.
- Pure vertical fall ($v_\parallel = 0, |v_n| \ll v_0$): $F_n = -\frac{3\mu_0^2\sigma h (m_1^2 + m_2^2 + 2m_n^2)}{128\pi z^4} v_n$ (exact Saslow 1992 vertical braking).

---

## 2. Exact Analytical Magnetic Field Jacobians $\mathbf{J}_B = \nabla\mathbf{B}$

Using Nim-Physics' column-major `Mat3[T]` where column $j$ is $\partial \mathbf{B}/\partial r_j$, the exact Kelvin gradient force on any rigid-body dipole $\mathbf{m}$ in an external field is $\mathbf{F} = \mathbf{J}_B^T \mathbf{m} = (\mathbf{m}\cdot\mathbf{c}_0,\, \mathbf{m}\cdot\mathbf{c}_1,\, \mathbf{m}\cdot\mathbf{c}_2)$:

1. **Plummer-Softened Dipole ($s^2 = \|\mathbf{d}\|^2 + \epsilon^2$):**
   $$(\mathbf{J}_B)_{ij} = \frac{3\mu_0}{4\pi s^5}\Big[(\mathbf{m}_s\cdot\mathbf{d})\delta_{ij} + d_i (m_s)_j + (m_s)_i d_j - 5 s^{-2}(\mathbf{m}_s\cdot\mathbf{d}) d_i d_j\Big].$$
   Manifestly symmetric even for $\epsilon > 0$; reproduces exact Yung–Landecker–Villani (1998) dipole–dipole force.
2. **Regularized Hanson–Hirshman Filament Segment ($\mathbf{B} = f(\mathbf{r})(\hat{\mathbf{e}}\times\mathbf{R}_i)$, $f = 2 c_m I L S / (PQ)$):**
   $$\frac{\partial\mathbf{B}}{\partial r_j} = f\,(\hat{\mathbf{e}}\times\hat{\mathbf{u}}_j) + (\hat{\mathbf{e}}\times\mathbf{R}_i)\,\frac{\partial f}{\partial r_j}, \qquad \nabla f = f\!\left(\frac{\nabla S}{S} - \frac{2S\nabla S}{Q} - \frac{\nabla P}{P}\right).$$
   Note: an isolated open segment has $\nabla\cdot\mathbf{B} = 0$ and non-zero $\nabla\times\mathbf{B}$ at its open endpoints (Griffiths §5.3); any closed loop of segments cancels $\nabla\times\mathbf{B} \equiv \mathbf{0}$.
3. **Exact Off-Axis Circular Current Loop (Smythe / Simpson AGM + $O(\rho^2)$ On-Axis Laplace Taylor Branch):**
   - Off-axis ($\rho > \rho_{\text{thresh}}$, with $\rho_{\text{thresh}} = 10^{-5} a$ in `f64`, $2\times 10^{-3} a$ in `f32`): exact chain rule through $dK/dm = \frac{E-(1-m)K}{2m(1-m)}$ and $dE/dm = \frac{E-K}{2m}$ yields compact closed-form $\partial_z B_z$ and $\partial_\rho B_z = \partial_z B_\rho$ in $(K, E)$, with $\partial_\rho B_\rho = -\partial_z B_z - B_\rho/\rho$ satisfying $\nabla\cdot\mathbf{B} \equiv 0$ and $\nabla\times\mathbf{B} \equiv \mathbf{0}$ identically.
   - Near-axis ($\rho \le \rho_{\text{thresh}}$): exact $O(\rho^2)$ axisymmetric Laplace expansion $B_z = B_0(z) - \tfrac{1}{4}\rho^2 B_0''(z)$, $B_\rho/\rho = -\tfrac{1}{2}B_0'(z) + \tfrac{1}{16}\rho^2 B_0'''(z)$ eliminates all $0/0$ division and elliptic cancellation on the axis.

---

## 3. Live Prototype Verification & Integration Traps Caught

Compiled and run via `vault/prototypes/cycle173_magnetomechanics_world_proto.nim` directly against `src/nim_physics.nim` under both `--mm:arc` and `--mm:orc` in `float64` and `float32`:

| Check | `float64` (ARC == ORC) | `float32` (ARC == ORC) |
|---|---|---|
| Reitz–Saslow 3D closed form vs 256-pt GL ($v/v_0 \in [0.01, 500]$) | `maxRelF = 4.354e-11`, `maxRelT = 7.949e-11`, `FD/FL err = 3.553e-16` | `maxRelF = 1.706e-07`, `maxRelT = 9.807e-08`, `FD/FL err = 1.821e-07` |
| Reitz–Saslow combined 3D velocity ($\mathbf{v}_\parallel + v_n\hat{\mathbf{n}}$) | `relF = 9.089e-11`, `relT = 2.287e-12` | `relF = 1.314e-07`, `relT = 4.780e-08` |
| Analytical $\mathbf{J}_B$ vs FD & Maxwell (Dipole / Segment / LoopOff / LoopNear) | `jacErr <= 7.92e-11`, `divB <= 4.80e-16`, `kelvinErr <= 9.89e-11` | `jacErr <= 8.20e-05` (off-axis), `divB <= 1.20e-07` |
| Scene 3A: Two Neodymium spheres snapping onto GJK/EPA contact | `sep = 0.04904 m (2R=0.05)`, `vCOM = 0.000e+00`, **`allocDelta = 0 B`**, `hash = 0x867a376204a96503` | `sep = 0.04904 m`, `vCOM = 0.000e+00`, **`allocDelta = 0 B`**, `hash = 0x23d2fc7825defd87` |
| Scene 3B: Magnet maglev/braking over copper sheet ($v_0 = 13.72\text{ m/s}$) | `vxEnd = 2.838 m/s (<15.0)`, `y in [0.0198, 0.0447] m` | `vxEnd = 8.357 m/s (<15.0)`, `y in [0.0199, 0.0983] m` |
| Scene 3C: Anti-Helmholtz Kelvin accel + conducting sphere ($3.0\tau$) | `kelvinErr = 3.571e-11`, `perpErr = 5.553e-15`, `parErr = 5.075e-16`, `hash = 0x86d06d1b614e9d16` | `kelvinErr = 1.479e-07`, `perpErr = 1.180e-06`, `parErr = 2.044e-07`, `hash = 0x11ee074b53acfb41` |

### Integration Traps Caught in Slot 1
1. **Trap 1 — Substep Placement & Thin-Sheet Grazing Softening:** Applying $1/z^4$ thin-sheet eddy forces outside `w.step(dt)` at full `dt` caused a spurious upward bounce on grazing ground contact in `float32`. **Resolution:** Hook `stepEmSubstep(w, h)` **inside** `PhysicsWorld.step`'s substep loop (immediately after `integrateBodyForces`, before `solveContacts`/`solveJoints`) AND give `EmConductingSheet[T]` an optional physical `softening: T = T(0)` ($z_{\text{eff}} = \sqrt{z^2 + \epsilon_{\text{sheet}}^2}$) representing finite sheet/magnet height.
2. **Trap 2 — Conducting-Sphere Exponential-Euler Test Regime:** Copper in $0.5\text{ T}$ has $\tau \approx 4.9\text{ ms}$, so integrating $0.5\text{ s} \approx 101\tau$ underflows $e^{-101} \approx 10^{-44}$ below `float32` subnormals while stray coil fields ($10^{-8}\text{ T}$) dominate. Exponential-Euler itself remained 100% unconditionally stable; test suites must verify decay accuracy over $2\tau$–$5\tau$ and separately verify unconditional stability at stiff $\Delta t / \tau \ge 20$.
3. **Trap 3 — Open Segment Curl vs Closed Loop Curl:** Isolated straight Biot–Savart segments naturally have $\nabla\times\mathbf{B} \neq \mathbf{0}$ (missing endpoint continuity); curl-free tests must sum over closed polygons/loops.

---

## 4. Cartograph Architecture & Reuse Confirmation

- Confirmed via `.cartograph/library` scan: **zero** existing electromagnetic, elliptic-integral, dipole, or Boris-pusher widgets exist.
- **New Cartograph Widget (Build Slice 44):** `universal-electromagnetics3d-nim` v1.0.0 — pure-Nim, zero-dependency, generic `T: SomeFloat` module providing:
  - AGM `ellipticKE`,
  - `dipoleFieldAndJacobian`, `dipolePairInteract`,
  - `biotSavartSegmentAndJacobian`, `biotSavartCircularLoopAndJacobian`, `solenoidLoops`, `helmholtzPair`, `maxwellGradientPair`,
  - `eddyThinSheetClosedForm` (exact 3D Reitz–Saslow),
  - `eddySphereExpEuler` (exact Landau–Lifshitz §59),
  - `stepBoris`, `stepHigueraCary` (volume-preserving non-relativistic & relativistic charged-particle pushers).
- **Reused Cartograph Widgets:** `universal-fp-state-hash-nim` (conditional `worldStateHash` for `EmSystem[T]`), `universal-bench-stats-nim` (benchmark harness).
- **Zero Shadow Duplication:** `src/nim_physics/fields/electromagnetics.nim` will be a thin live-importing adapter over `cg/universal_electromagnetics3d_nim/src/electromagnetics3d_lib`, advancing the Gate 4 live-import ledger from `39/21` to `40/22`.

---

## 5. Next Slot Plan (Cycle 174, Slot 2 — Pre-Flight Spec Freeze)

1. Audit all 7 substep sites in `src/nim_physics/dynamics/world.nim` (4 serial `step` solveOrder branches + 3 `stepParallel` branches), the island-parallel guard, sleep waking on magnetic forces, `worldStateHash` conditional inclusion, and `src/nim_physics.nim` exports.
2. Freeze the exact public API of `universal-electromagnetics3d-nim` v1.0.0, `src/nim_physics/fields/electromagnetics.nim`, `PhysicsWorld[T].emSystem`, `examples/magneto_mechanics.nim`, and the 10-gate end-to-end + adversarial test suite `tests/test_slice44_electromagnetics3d.nim`.
3. Verify a combined live pre-flight prototype across `f64` & `f32`, `S == T1 == T4 == T8`, `ARC == ORC`, and `0 B` steady-state allocations so Build Slice 44 (Cycle 175) lands cleanly on the first pass.
