# 173 — 3D Electromagnetics & Magneto-Mechanical Rigid-Body Dynamics (Cycle 172, Slot 0 — Build Slice 44 Creative Physics Research)

**Date:** 2026-12-24 (UTC) / 2026-12-24 (UTC-6)  
**Cycle:** 172 (Slot 0 — Build Slice 44, Even Creative Physics Exploration Track)  
**Target Build Slice:** Build Slice 44 (Cycle 175, Slot 3)  
**Live Prototype:** `vault/prototypes/cycle172_electromagnetics3d_proto.nim`

---

## 1. Motivation & Engine Capability Gap

Through Build Slice 43, `nim-physics` covers six major 3D physics paradigms:
1. Rigid-body dynamics, constraints, rotational & small-body CCD, and 8-thread `ForkJoinPool` v1.3.0 (`dynamics/`, `collision/`),
2. Reduced-coordinate Featherstone ABA articulations (`articulation.nim`),
3. Lagrangian XPBD tetrahedral soft bodies & cloth (`soft/xpbd.nim`, `soft/thin_shell_ccd.nim`),
4. 1D Lie-theoretic XPBD Cosserat rods (`soft/cosserat_rod.nim`, Slice 40),
5. 3D MLS-MPM elastoplastic continuum mechanics (`soft/mls_mpm.nim`, Slice 42),
6. Eulerian–Lagrangian PBF fluids & multiphysics (`fluid/`).

However, **Layer 5 (`src/nim_physics/fields/fields.nim`)** currently models only gravitational, harmonic, drag, vortex, and planar buoyancy fields. There is **zero electromagnetic or magneto-mechanical physics** anywhere in `nim-physics` or in the Cartograph widget library.

For a general-purpose 3D physics engine serving games, engineering simulations, and scientific computing, **3D Electromagnetics & Magneto-Mechanical Dynamics** unlocks an entire new physical domain with exact analytical conservation laws and real-world engineering applications:
- **Magnetic rigid-body interactions:** Neodymium magnets snapping, aligning, repelling, and stacking inside `PhysicsWorld[T]` with full GJK/EPA + CCD contact and joint coupling.
- **Magnetostatic coil & filament fields:** Exact Biot–Savart straight current segments and off-axis circular loops / Helmholtz coils / solenoids (zero mesh discretization error).
- **Magnetic levitation & eddy-current braking:** Moving magnets braking and levitating over thin conducting sheets (copper/aluminum tracks) and conducting spheres braking rotationally in $\mathbf{B}$ fields.
- **Charged-particle & plasma dynamics:** Long-term structure-preserving Boris and relativistic Higuera–Cary pushers with exact $\mathbf{E} \times \mathbf{B}$ drift and magnetic-mirror confinement.

---

## 2. Literature Synthesis & Citations

1. **Boris, J. P. (1970).** *Relativistic plasma simulation — optimization of a hybrid computer.* Proceedings of the 4th Conference on Numerical Simulation of Plasmas, Naval Research Laboratory, Washington, D.C., pp. 3–67; and **Qin, H., Zhang, S., Xiao, J., Liu, J., Sun, Y., & Tang, W. M. (2013).** *Why is Boris algorithm so good?* Physics of Plasmas, 20(8), 084503. DOI: `10.1063/1.4818428`.
   - Proves the Boris pusher is phase-space volume-preserving with globally bounded energy error over $10^5$–$10^6+$ cyclotron periods (zero secular spiral unlike RK4) and preserves exact $\mathbf{E}\times\mathbf{B}$ drift velocity $\mathbf{v}_d = (\mathbf{E}\times\mathbf{B})/B^2$.
2. **Higuera, A. V., & Cary, J. R. (2017).** *Structure-preserving second-order integration of relativistic charged particle trajectories in electromagnetic fields.* Physics of Plasmas, 24(5), 052104. arXiv:`1701.05605`. DOI: `10.1063/1.4979989`.
   - Fixes the relativistic $\mathbf{E}\times\mathbf{B}$ drift error of standard relativistic Boris while preserving phase-space volume (unlike Vay 2008) via an exact quadratic solve for the midpoint Lorentz factor $\gamma_{\text{new}}$.
3. **Hanson, J. D., & Hirshman, S. P. (2002).** *Compact expressions for the Biot–Savart fields of a filamentary segment.* Physics of Plasmas, 9(10), 4410–4412. DOI: `10.1063/1.1507589`.
   - Provides the cancellation-free closed-form Biot–Savart formula for a finite straight current segment from $\mathbf{p}_1$ to $\mathbf{p}_2$, avoiding catastrophic loss of precision near the line extension.
4. **Smythe, W. R. (1968).** *Static and Dynamic Electricity* (3rd ed.), McGraw-Hill, §7.10; and **Simpson, J., Lane, J., Immer, C., & Youngquist, R. (2001).** *Simple Analytic Expressions for the Magnetic Field of a Circular Current Loop.* NASA Technical Memorandum NASA/TM-2001-210955.
   - Closed-form off-axis $(B_\rho, B_z)$ of a circular current loop via complete elliptic integrals $K(m)$ and $E(m)$, evaluated to full `float64` precision in 5–6 Gauss Arithmetic–Geometric Mean (AGM) iterations with zero dependencies.
5. **Yung, K. W., Landecker, P. B., & Villani, D. D. (1998).** *An Analytic Solution for the Force Between Two Magnetic Dipoles.* Magnetic and Electrical Separation (Physical Separation in Science and Engineering), 9(1), 39–52. DOI: `10.1155/1998/79537`.
   - Exact coordinate-free 3D magnetic dipole–dipole potential, force, and torque. Extending to Plummer core softening $s = \sqrt{\|\mathbf{r}\|^2 + \epsilon^2}$ preserves **exact** gradient consistency ($\mathbf{F} = -\nabla U$), **exact** Newton's 3rd law, and **exact** total angular momentum conservation ($\mathbf{r}\times\mathbf{F}_{i\to j} + \boldsymbol{\tau}_{i\to j} + \boldsymbol{\tau}_{j\to i} \equiv \mathbf{0}$).
6. **Reitz, J. R. (1970).** *Forces on Moving Magnets due to Eddy Currents.* Journal of Applied Physics, 41(5), 2067–2071. DOI: `10.1063/1.1659166`; and **Saslow, W. M. (1992).** *Maxwell's theory of eddy currents in thin conducting sheets, and applications to electromagnetic shielding and MAGLEV.* American Journal of Physics, 60(8), 693–701. DOI: `10.1119/1.17101`.
   - Maxwell's receding-image theory for a magnetic dipole moving above a thin conducting sheet ($v_0 = 2/(\mu_0 \sigma h)$): non-monotonic drag peaking at $v = v_0$, high-speed lift saturation to the superconducting mirror limit $F_{L,\infty} = \frac{3\mu_0 m^2}{32\pi z^4}$, exact drag-to-lift ratio $F_D / F_L = v_0 / v$, and quasi-steady vertical fall braking $F_z = -\frac{3\mu_0^2 \sigma h m^2}{64\pi z^4} v_z$.
7. **Landau, L. D., & Lifshitz, E. M. (1984).** *Electrodynamics of Continuous Media* (2nd ed.), Pergamon, §59.
   - Exact low-Rm rotational eddy-current braking torque on a conducting sphere of radius $R$ and conductivity $\sigma$ in uniform $\mathbf{B}$: $\boldsymbol{\tau}_{\text{eddy}} = -\frac{\pi}{15}\sigma R^5 [\mathbf{B}\times(\boldsymbol{\omega}\times\mathbf{B})] = -\frac{\pi}{15}\sigma R^5 B^2 \boldsymbol{\omega}_\perp$.

---

## 3. Core Mathematical Formulation

### 3.1 Complete Elliptic Integrals $K(m), E(m)$ via Gauss AGM
For parameter $m = k^2 \in [0, 1)$, initialize $a_0 = 1$, $b_0 = \sqrt{1-m}$, $S_0 = \tfrac{1}{2}m$, and iterate $a_{n+1} = \tfrac{1}{2}(a_n + b_n)$, $b_{n+1} = \sqrt{a_n b_n}$, $c_{n+1} = \tfrac{1}{2}(a_n - b_n)$, $S_{n+1} = S_n + 2^n c_{n+1}^2$ until $|c_{n+1}| \le 10^{-16} a_{n+1}$ (6 iterations in `float64`). Then $K(m) = \frac{\pi}{2 a_N}$ and $E(m) = K(m)(1 - S_N)$.

### 3.2 Regularized Hanson–Hirshman Filament & Exact Circular Current Loop
- **Filament segment** $(\mathbf{p}_1 \to \mathbf{p}_2, L = \|\mathbf{p}_2 - \mathbf{p}_1\|, \hat{\mathbf{e}} = (\mathbf{p}_2 - \mathbf{p}_1)/L, \mathbf{R}_i = \mathbf{r}-\mathbf{p}_1, \mathbf{R}_f = \mathbf{r}-\mathbf{p}_2)$ with optional wire core radius $a_c \ge 0$:
  $$\mathbf{B}(\mathbf{r}) = \frac{\mu_0 I}{4\pi} \frac{2 L (R_i + R_f)}{R_i R_f \left[(R_i + R_f)^2 - L^2 + 4 a_c^2\right]} (\hat{\mathbf{e}} \times \mathbf{R}_i)$$
- **Circular loop** (radius $a$, current $I$, cylindrical $(\rho, z)$): $\alpha^2 = a^2 + \rho^2 + z^2 - 2a\rho$, $\beta^2 = a^2 + \rho^2 + z^2 + 2a\rho$, $m = 4a\rho/\beta^2$:
  $$B_z = \frac{\mu_0 I}{2\pi \alpha^2 \beta}\left[(a^2 - \rho^2 - z^2)E(m) + \alpha^2 K(m)\right], \quad B_\rho = \frac{\mu_0 I}{2\pi \alpha^2 \beta}\frac{z}{\rho}\left[(a^2 + \rho^2 + z^2)E(m) - \alpha^2 K(m)\right]$$
  with exact divergence-free on-axis Taylor limit $B_z(0,z) = \frac{\mu_0 I a^2}{2(a^2+z^2)^{3/2}}$, $B_\rho/\rho = \frac{3\mu_0 I a^2 z}{4(a^2+z^2)^{5/2}}$ for $\rho \le 10^{-8} a$.

### 3.3 Conservation-Exact Softened 3D Magnetic Dipole–Dipole Interaction
With $\mathbf{r} = \mathbf{x}_j - \mathbf{x}_i$, $s = \sqrt{\|\mathbf{r}\|^2 + \epsilon^2}$, and $c_m = \frac{\mu_0}{4\pi}$:
$$U_{ij} = \frac{c_m}{s^5}\left[s^2(\mathbf{m}_i\cdot\mathbf{m}_j) - 3(\mathbf{m}_i\cdot\mathbf{r})(\mathbf{m}_j\cdot\mathbf{r})\right], \quad \mathbf{B}_i(\mathbf{x}_j) = \frac{c_m}{s^5}\left[3(\mathbf{m}_i\cdot\mathbf{r})\mathbf{r} - s^2\mathbf{m}_i\right]$$
$$\mathbf{F}_{i\to j} = -\nabla_{\mathbf{r}} U_{ij} = \frac{3 c_m}{s^5}\left[(\mathbf{m}_i\cdot\mathbf{m}_j)\mathbf{r} + (\mathbf{m}_j\cdot\mathbf{r})\mathbf{m}_i + (\mathbf{m}_i\cdot\mathbf{r})\mathbf{m}_j - \frac{5(\mathbf{m}_i\cdot\mathbf{r})(\mathbf{m}_j\cdot\mathbf{r})}{s^2}\mathbf{r}\right]$$
$$\boldsymbol{\tau}_{i\to j} = \mathbf{m}_j \times \mathbf{B}_i(\mathbf{x}_j), \qquad \boldsymbol{\tau}_{j\to i} = \mathbf{m}_i \times \mathbf{B}_j(\mathbf{x}_i)$$
**Exact Algebraic Invariants (valid for all $\epsilon \ge 0$):**
1. $\mathbf{F}_{i\to j} + \mathbf{F}_{j\to i} \equiv \mathbf{0}$ (Newton's 3rd law),
2. $\mathbf{r} \times \mathbf{F}_{i\to j} + \boldsymbol{\tau}_{i\to j} + \boldsymbol{\tau}_{j\to i} \equiv \mathbf{0}$ (total angular momentum conservation),
3. $U_{ij} = -\mathbf{m}_j \cdot \mathbf{B}_i(\mathbf{x}_j) = -\mathbf{m}_i \cdot \mathbf{B}_j(\mathbf{x}_i)$ (exact conservative potential).

### 3.4 Structure-Preserving Boris & Relativistic Higuera–Cary Pushers
- **Boris (1970):** Half electric kick $\mathbf{v}^- = \mathbf{v}^n + \frac{q\Delta t}{2m}\mathbf{E}$, exact Cayley magnetic rotation via $\mathbf{t} = \frac{q\Delta t}{2m}\mathbf{B}$, $\mathbf{s} = \frac{2\mathbf{t}}{1+\|\mathbf{t}\|^2}$, $\mathbf{v}' = \mathbf{v}^- + \mathbf{v}^- \times \mathbf{t}$, $\mathbf{v}^+ = \mathbf{v}^- + \mathbf{v}' \times \mathbf{s}$, second half electric kick $\mathbf{v}^{n+1} = \mathbf{v}^+ + \frac{q\Delta t}{2m}\mathbf{E}$.
- **Higuera–Cary (2017):** Operates on proper velocity $\mathbf{u} = \gamma\mathbf{v}$ with $\tau = \frac{q\Delta t}{2m}\mathbf{B}$, $u^* = (\mathbf{u}^-\cdot\boldsymbol{\tau})/c$, $\sigma = \gamma_-^2 - \|\boldsymbol{\tau}\|^2$, and exact midpoint Lorentz factor $\gamma_{\text{new}} = \sqrt{\frac{1}{2}(\sigma + \sqrt{\sigma^2 + 4(\|\boldsymbol{\tau}\|^2 + (u^*)^2)})}$.

### 3.5 Eddy-Current Braking: Maxwell Receding-Image Sheet & Conducting Sphere
- **Thin conducting sheet** (normal $\hat{\mathbf{n}}$, $v_0 = 2/(\mu_0 \sigma h)$): mirror image dipole $\mathbf{m}' = \mathbf{m} - 2(\mathbf{m}\cdot\hat{\mathbf{n}})\hat{\mathbf{n}}$ satisfies the exact PDE $(\mathbf{v}_\parallel\cdot\nabla + v_0\partial_z)\mathbf{B}_{\text{eddy}} = (\mathbf{v}_\parallel\cdot\nabla)\mathbf{B}_{\text{mirror}}$, giving $\mathbf{B}_{\text{eddy}}(\mathbf{x}) = \mathbf{B}_{\text{mirror}}(\mathbf{x}) + v_0 \int_0^\infty \partial_z \mathbf{B}_{\text{mirror}}(\mathbf{x} + \mathbf{v}_\parallel \tau + v_0\tau\hat{\mathbf{n}})\,d\tau$.
- **Conducting sphere** (radius $R$, conductivity $\sigma$, inertia $I$) in uniform $\mathbf{B}$: unconditionally stable exponential-Euler update $\boldsymbol{\omega}^{n+1} = \boldsymbol{\omega}_\parallel + \boldsymbol{\omega}_\perp \exp\left(-\frac{\pi \sigma R^5 B^2}{15 I}\Delta t\right)$.

---

## 4. Live Prototype Verification (`vault/prototypes/cycle172_electromagnetics3d_proto.nim`)

Compiled and executed with `nim c -r -d:release`:

| Benchmark / Invariant | `float64` Measured | `float32` Measured | Pass Status |
|---|---|---|---|
| [1] Circular Loop AGM vs 1024-seg Hanson–Hirshman Polygon | `relErr = 2.740e-06` ($O(1/N^2)$ chord floor) | `2.854e-06` | **PASS** |
| [1] Circular Loop On-Axis Analytical Exactness | `onAxisErr = 1.713e-16` | `9.195e-08` | **PASS** |
| [1] Maxwell Field Laws ($\nabla\cdot\mathbf{B}=0$, $\nabla\times\mathbf{B}=\mathbf{0}$) | `divB=1.036e-10`, `curlB=5.751e-11` | `1.637e-04`, `2.981e-04` | **PASS** |
| [2] Softened Dipole–Dipole ($\epsilon=0.05$) $\mathbf{F}=-\nabla U$ | `gradErr = 8.084e-11` | `6.718e-04` | **PASS** |
| [2] Dipole–Dipole Newton 3rd Law & Total Angular Momentum | `newton3 = 0.000e+00`, `angMom = 6.871e-17` | `0.000e+00`, `1.650e-08` | **PASS** |
| [3a] Boris 100,000-step Cyclotron Energy Drift | `maxRelDE = 3.055e-14` | `2.632e-05` | **PASS** |
| [3a] Boris Exact $\mathbf{E}\times\mathbf{B}$ Drift (1,000 steps) | `err = 0.000e+00` | `4.470e-08` | **PASS** |
| [3b] Higuera–Cary Relativistic $\mathbf{E}\times\mathbf{B}$ Drift ($v_d=0.5c$) | `relErr = 1.345e-15` | `1.772e-05` | **PASS** |
| [3c] 2-Loop Magnetic Mirror Trap ($R=5.67$, 40k steps) | `bounces=2`, `maxZ=0.128 m`, `maxRelE=2.309e-14` | `bounces=2`, `maxZ=0.128 m`, `1.144e-05` | **PASS** |
| [4] Thin-Sheet Eddy Lift & Drag ($v/v_0 = 0.2, 1.0$) vs Reitz (1970) | `FL/FLinf=0.019419 / 0.292893` (exact), `FD/FL=5.000000 / 1.000000` | `0.019443 / 0.292910`, `4.994 / 0.9999` | **PASS** |
| [5] Conducting-Sphere Exponential-Euler ($\tau=4.9\text{ ms}, \Delta t=10\text{ ms}$) | `errPerp=5.425e-89`, `errPar=0.000e+00` | `0.000e+00`, `0.000e+00` | **PASS** |

**Key Numerical Discovery from Prototype [4]:** At high speed ratio ($v/v_0 = 50.0$), the unscaled rational map $u = s/(1-s)$ under-resolves the narrow $u \sim 1/\sqrt{1+w^2}$ boundary layer (`FL/FLinf = 0.9897` vs exact `0.9800`). Because the receding-image integrand is a rational function of $u$ over $(1 + 2u + (1+w^2)u^2)^{n/2}$ with negative discriminant $\Delta = -4w^2 < 0$, **Slot 1 will derive the exact closed-form algebraic expression for arbitrary 3D dipole orientation $\mathbf{m}$ and arbitrary 3D velocity $(\mathbf{v}_\parallel, v_z)$** — giving $O(1)$ cost and machine-precision accuracy across $v/v_0 \in [0, 10^9]$ with zero quadrature!

---

## 5. Cartograph Registry & Reuse Audit

- **Departments checked:** `.cartograph/departments/` has no electromagnetics department.
- **Library search:** `rg -L -i "magnet|boris|biot|lorentz|eddy|dipole|elliptic" .cartograph/library --glob "widget.json"` confirmed **zero existing electromagnetic / magnetostatic / Boris widgets** across all domains.
- **Existing widgets to reuse in Build Slice 44:**
  - `universal-quat3d-nim` & `universal-rigid-rotation-nim` (body-frame dipole orientation $\mathbf{m} = \mathbf{R}\mathbf{m}_{\text{body}}$ and implicit gyroscopic/eddy angular update inside `PhysicsWorld`),
  - `universal-fp-state-hash-nim` (bit-exact deterministic state hashing for `emStateHash` / `worldStateHash`),
  - `universal-bench-stats-nim` (benchmarking throughput and zero-alloc verification).
- **Planned New Cartograph Widget (Build Slice 44):**
  - `universal-electromagnetics3d-nim` v1.0.0 — pure-Nim, zero-dependency, generic `T: SomeFloat` 3D magnetostatics (AGM elliptic $K/E$, Hanson–Hirshman segments, exact circular loops, solenoids/Helmholtz coils, exact field Jacobian $\nabla\mathbf{B}$), softened conservative dipole–dipole interaction, closed-form thin-sheet & conducting-sphere eddy-current braking, and volume-preserving Boris / relativistic Higuera–Cary charged-particle pushers.
  - Imported directly by thin adapter `src/nim_physics/fields/electromagnetics.nim` (zero shadow duplication) and integrated into `PhysicsWorld[T]` (`emSystem`: rigid-body magnetic dipoles, external coils/fields, conducting sheets, conducting-sphere eddy braking).

---

## 6. Next Slot Plan (Cycle 173, Slot 1)

1. Derive and verify the **exact closed-form Reitz–Saslow receding-image force & torque** for an **arbitrary 3D dipole $\mathbf{m} = (m_\parallel, m_\perp, m_n)$** moving at arbitrary $(\mathbf{v}_\parallel, v_n)$ (eliminating quadrature and curing the $v/v_0 = 50$ map error to $< 10^{-14}$).
2. Derive and verify the **exact analytical magnetic field Jacobian $\mathbf{J}_B = \nabla\mathbf{B}$** for Biot–Savart segments, circular loops, and dipoles, enabling exact Kelvin gradient forces $\mathbf{F} = \mathbf{J}_B^T \mathbf{m}$ on rigid-body dipoles inside arbitrary external coils.
3. Prototype full **`PhysicsWorld[T]` two-way magneto-mechanical coupling** (colliding neodymium dipoles snapping with GJK/EPA + Coulomb friction, magnet braking over a copper sheet, and conducting sphere spin-down) with **0 steady-state heap allocations** and bit-exact `ARC == ORC` hashes.
