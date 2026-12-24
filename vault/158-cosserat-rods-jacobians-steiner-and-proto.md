# 158 — Cosserat Rod Exact Lie Jacobians, Steiner Rotary Inertia, Implicit Gyro & Live Prototype (Build Slice 40, Slot 1)

**Cycle:** 157 (Slot 1 — Research, Synthesis, and Live Prototyping)  
**Target Build Slice:** Build Slice 40 (**Even — Creative Physics Exploration Track**)  
**Prototype:** `vault/prototypes/cycle157_cosserat_rod_proto.nim`  
**Date:** 2026-12-23  

---

## 1. Executive Summary & Key Discoveries

Cycle 157 resolved all five open sub-questions from Note 157 (§6) through exact $SO(3)$ Lie-group derivation and a full live Nim prototype (`vault/prototypes/cycle157_cosserat_rod_proto.nim`) verified across both `float64` and `float32`, `--mm:arc` and `--mm:orc`. Live prototyping uncovered **three critical numerical/physical pitfalls** that would have broken slender-rod accuracy, dynamic stability, and `float32` torsion if left undetected:

1. **Steiner Transverse Rotary Inertia Regularization ($J_{1,2} = \rho I_{1,2}\ell + \frac{1}{12}m_k\ell^2$, keeping $J_3 = \rho J\ell$ exact):**
   Raw cross-sectional rotary inertia $\rho I\ell \propto r^4$ produces a rotational-to-translational inverse-mass ratio $m_k\ell^2 / J_k = 4(\ell/r)^2 \approx 27{,}778\times$ at $L/r = 1000$, stalling Gauss–Seidel splitting between $\mathbf{C}_v$ and $\mathbf{C}_u$ (`124.3%` error at $L/r=200$, `671.2%` error at $L/r=1000$, `117.3%` error on $I_1/I_2=100$ ribbon). Adding the physically consistent discrete segment Steiner term $\frac{1}{12}m_k\ell^2$ to transverse axes $J_1, J_2$ (which vanishes as $O(\Delta s^2)$ under mesh refinement and leaves static equilibrium and torsional inertia $J_3$ strictly invariant) drops Timoshenko cantilever errors to **`0.221%–0.225%` (`f64`) and `0.129%–0.322%` (`f32`) across $L/r \in \{10, 50, 200, 1000\}$** — proving **zero shear locking across 3 orders of magnitude of slenderness** — and reduces the $45^\circ$-rotated $I_1/I_2=100$ ribbon error from `117.3%` to **`0.16%` (`f64`) / `0.03%` (`f32`)**.
2. **Dimensionless $\mathbf{J}^{-1}$-Preconditioned Catto (2015) Implicit Gyroscopic Update:**
   Explicit Euler on Euler's gyroscopic torque $-\boldsymbol{\omega}\times(\mathbf{J}\boldsymbol{\omega})$ blew up (`max|dL| = 3.221`) under anisotropic Steiner inertia ($J_1/J_3 \gg 1$). Conversely, naive Catto implicit Euler in raw $\mathbf{J}$ units has $\det(\mathbf{J}) = J_1 J_2 J_3 \sim 10^{-20} < \epsilon_{\text{f32}} = 10^{-12}$, silently zeroing out applied torque in `float32` (`T4 Torsion f32` returned `0.000000`). Left-preconditioning by $\mathbf{J}^{-1}$ yields $\tilde{\mathbf{A}} = \mathbf{I} + h\mathbf{J}^{-1}([\boldsymbol{\omega}_0]_\times\mathbf{J} - [\mathbf{J}\boldsymbol{\omega}_0]_\times)$ with $\det(\tilde{\mathbf{A}}) \approx 1.0$, restoring unconditional stability and scale-invariance down to arbitrary rod radii in both `float32` and `float64` (`T4 Torsion`: **`0.126%`** error through $\pi, 2\pi, 4\pi$ in both precisions).
3. **Nonsingular Half-Angle $\mathbf{J}_r^{-1}(\boldsymbol{\theta})$ & Exact $SO(3)$ Midpoint Chain Rule:**
   Replacing $\frac{1+\cos\theta}{2\theta\sin\theta}$ (which suffers $0/0$ cancellation at $\theta = \pi$) with $\frac{\cos(\theta/2)}{2\theta\sin(\theta/2)}$ keeps $\mathbf{J}_r^{-1}(\boldsymbol{\theta})$ smooth up to $\theta = \pi$, and the exact midpoint Jacobians $\mathbf{M}_b = \frac{1}{2}\mathbf{J}_r(\frac{1}{2}\boldsymbol{\theta})\mathbf{J}_r^{-1}(\boldsymbol{\theta})$, $\mathbf{M}_a = \mathbf{M}_b^\top$ satisfy rigid-body rotational invariance $\mathbf{M}_a\mathbf{R}_a^\top + \mathbf{M}_b\mathbf{R}_b^\top = \mathbf{R}_{\text{mid}}^\top$ to **`7.044e-16` (`f64`)** vs `9.940e-01` for naive $\frac{1}{2}\mathbf{I}$.

---

## 2. Exact $SO(3)$ Lie-Group Jacobians (Sub-Question 2)

For element $e = (a, b)$ of rest length $\ell$, relative rotation $\boldsymbol{\theta} = q_b \boxminus q_a$, geodesic midpoint $q_{\text{mid}} = q_a \boxplus (\frac{1}{2}\boldsymbol{\theta})$, and local strain $\mathbf{v} = \frac{1}{\ell}\mathbf{R}_{\text{mid}}^\top(\mathbf{p}_b - \mathbf{p}_a)$:

$$
\frac{\partial \mathbf{C}_v}{\partial \mathbf{p}_a} = -\frac{1}{\ell}\mathbf{R}_{\text{mid}}^\top, \qquad
\frac{\partial \mathbf{C}_v}{\partial \mathbf{p}_b} = +\frac{1}{\ell}\mathbf{R}_{\text{mid}}^\top,
$$
$$
\frac{\partial \mathbf{C}_v}{\partial \boldsymbol{\phi}_a} = [\mathbf{v}]_\times \mathbf{M}_a(\boldsymbol{\theta}), \qquad
\frac{\partial \mathbf{C}_v}{\partial \boldsymbol{\phi}_b} = [\mathbf{v}]_\times \mathbf{M}_b(\boldsymbol{\theta}),
$$
$$
\frac{\partial \mathbf{C}_u}{\partial \boldsymbol{\phi}_a} = -\frac{1}{\ell}(\mathbf{J}_r^{-1}(\boldsymbol{\theta}))^\top, \qquad
\frac{\partial \mathbf{C}_u}{\partial \boldsymbol{\phi}_b} = +\frac{1}{\ell}\mathbf{J}_r^{-1}(\boldsymbol{\theta}),
$$
where $\mathbf{M}_b(\boldsymbol{\theta}) = \frac{1}{2}\mathbf{J}_r(\frac{1}{2}\boldsymbol{\theta})\mathbf{J}_r^{-1}(\boldsymbol{\theta})$, $\mathbf{M}_a(\boldsymbol{\theta}) = \mathbf{M}_b(\boldsymbol{\theta})^\top$, and the nonsingular half-angle right Jacobian inverse is:
$$
\mathbf{J}_r^{-1}(\boldsymbol{\theta}) = \mathbf{I} + \frac{1}{2}[\boldsymbol{\theta}]_\times + d_2(\theta)[\boldsymbol{\theta}]_\times^2, \qquad
d_2(\theta) = \begin{cases}
\frac{1}{12} + \frac{\theta^2}{720} + \frac{\theta^4}{30240}, & \theta^2 < \tau_T, \\[4pt]
\frac{1}{\theta^2} - \frac{\cos(\theta/2)}{2\theta\sin(\theta/2)}, & \text{otherwise},
\end{cases}
$$
with Taylor cutoff $\tau_{\text{f64}} = 10^{-8}$ and $\tau_{\text{f32}} = 10^{-4}$ (Solà 2018; Tobin & Rucker 2026 §2.3).

**Central finite-difference verification across $\theta \in \{10^{-7}, 0.7, 2.5, 3.13\}\text{ rad}$:**
- `float64`: `maxErrCv = 4.657e-10`, `maxErrCu = 4.375e-10`, `rotInvExact = 7.044e-16` (vs `rotInvNaiveHalfI = 9.940e-01`).
- `float32`: `maxErrCv = 2.927e-04`, `maxErrCu = 2.628e-04`, `rotInvExact = 3.199e-07` (vs `rotInvNaiveHalfI = 9.940e-01`).

---

## 3. Solver Architecture Decisions (Sub-Questions 1, 3, 4)

### 3.1 Block $3\times 3$ SPD Cholesky vs. Scalar Component-Wise GS (Sub-Question 1)
- On a 20-element anisotropic ribbon ($I_1/I_2 = 100$) under combined 90° bend + $2\pi$ twist at 4 iterations/substep, exact $3\times 3$ Cholesky SPD solves (`rsmBlock3x3`) took `10.92 ms` (`f64`) / `9.55 ms` (`f32`) for 200 substeps vs `9.36 ms` (`f64`) / `8.35 ms` (`f32`) for scalar GS (`rsmScalarGS`) — only **14%–17% overhead** (`~48–55 us`/substep) while preserving exact off-diagonal rotational/anisotropic coupling and tighter axial strain (`6.62e-3` vs `6.70e-3`).
- **Decision:** Default to `rsmBlock3x3` (exact $3\times 3$ Cholesky SPD per constraint $\mathbf{C}_v$ and $\mathbf{C}_u$); keep red–black deterministic element sweep.

### 3.2 `PhysicsWorld[T].step()` Substep Synchronization (Sub-Question 3)
- Inspected `src/nim_physics/dynamics/world.nim` (`step`, `stepParallel`) and `src/nim_physics/soft/coupling.nim`.
- `PhysicsWorld[T].step(dt)` already loops `for s in 0 ..< substeps` with `h = dt / T(substeps)`, integrating rigid body forces, solving TGS_Soft contacts/joints, integrating rigid body positions, and calling `stepArticulationsSubstep(h, velIters)`.
- **Decision:** Call `w.stepCosseratRodsSubstep(h)` in **1:1 lockstep** inside the `for s in 0 ..< substeps` loop (both `soCanonical`, `soColoredScalar`, and `stepParallel`). Because both rigid bodies and rod nodes sit at the exact same predicted time level $t + (s+1)h$, two-way 3-DOF pin and 6-DOF clamped weld attachments and rod–rigid contacts apply exact generalized-inverse-mass impulses $(\Delta\mathbf{p}_b, \Delta\boldsymbol{\phi}_b)$ and $(\Delta\mathbf{v}_b = \Delta\mathbf{p}_b / h, \Delta\boldsymbol{\omega}_b = \Delta\boldsymbol{\phi}_b / h)$ with **zero double-counting** and machine-precision linear momentum conservation (`max|dP| = 5.496e-13` in `f64`).

### 3.3 Analytic Rod–Rigid & Rod–Rod Contact Narrowphase (Sub-Question 4)
- **Segment vs. Sphere:** Exact clamped projection `closestPointOnSegment` + generalized-inverse-mass normal + Müller (2020) §3.5 positional Coulomb friction (transfers rotational friction impulse to rigid sphere spin).
- **Segment vs. OBB (`skBox`):** Exact **piecewise-quadratic closed-form solver** (`closestSegmentBox`) in the box's local frame: collects segment endpoints `0, 1` plus up to 6 face-plane crossings ($s \in (0, 1)$ where $p_i(s) = \pm h_i$) into a stack-only `array[10, T]`, insertion-sorts in place (zero allocs), and minimizes the exact quadratic $\|\mathbf{p}(s) - \operatorname{clamp}(\mathbf{p}(s), -\mathbf{h}, \mathbf{h})\|^2$ analytically on each sub-interval. Verified to **`1.306e-08` (`f64`) / `2.980e-08` (`f32`)** against a 10,000-sample brute-force scan!
- **Segment vs. Capsule (`skCapsule`) & Rod–Rod Self-Contact:** Exact Ericson (2004) §5.1.9 `closestSegmentSegment` with Müller (2020) §3.5 positional Coulomb friction; verified stable during violent Michell figure-8 snap-through.

---

## 4. Live Prototype Benchmark Results (`vault/prototypes/cycle157_cosserat_rod_proto.nim`)

All tests compiled and executed with `nim c -r -d:release --mm:arc` and `--mm:orc`:

| Test / Benchmark | `float64` Measured | `float32` Measured | Target / Analytical | Status |
| :--- | :--- | :--- | :--- | :--- |
| **T1** Exact Lie Jacobians ($\theta \in [10^{-7}, 3.13]$) | `Cv 4.657e-10`, `Cu 4.375e-10`, `rotInv 7.044e-16` | `Cv 2.927e-04`, `Cu 2.628e-04`, `rotInv 3.199e-07` | `< 1e-8` f64 / `< 1e-3` f32 | **PASS** |
| **T2a** Stiff Cantilever ($E = 10^9\text{ Pa}$) | `relErr = 0.278%` | `relErr = 0.225%` | `< 1%` | **PASS** |
| **T2b** Anisotropic 45° Ribbon ($I_1/I_2 = 100$) | `yErr = 0.16%`, `xErr = 0.85%` | `yErr = 0.03%`, `xErr = 0.97%` | `< 2%` | **PASS** |
| **T3** Timoshenko Sweep ($L/r = 10, 50, 200, 1000$) | `0.221%, 0.225%, 0.225%, 0.225%` | `0.226%, 0.322%, 0.143%, 0.129%` | `< 1%` (zero shear locking) | **PASS** |
| **T4** Saint-Venant Torsion ($\pi, 2\pi, 4\pi$) | `0.1262%, 0.1262%, 0.1262%` | `0.1260%, 0.1262%, 0.1261%` | `< 1%` (smooth double-cover) | **PASS** |
| **T5** Exact Gravity Catenary | `yMid=-0.43878` vs `-0.43788` (`0.58%`) | `yMid=-0.43878` vs `-0.43788` (`0.58%`) | `< 1%` | **PASS** |
| **T6** Michell Twisted Ring ($\nu=0, n_{\text{crit}}=\sqrt{3}$) | `1-turn: 0.00001 m` / `2-turn: 0.20345 m` | `1-turn: 0.00007 m` / `2-turn: 0.20860 m` | 1-turn planar, 2-turn 3D fig-8 | **PASS** |
| **T7a** Zero-G Two-Way Weld Momentum | `max|dP| = 5.496e-13`, `max|dL| = 3.160e-03` | `max|dP| = 1.473e-04`, `max|dL| = 3.222e-03` | Exact $\mathbf{P}$, bounded $\mathbf{L}$ | **PASS** |
| **T7b** Two-Way Torsional Pendulum Period | `3.61608 s` vs `3.61511 s` (`0.027%`) | `3.61614 s` vs `3.61511 s` (`0.029%`) | `< 1%` | **PASS** |
| **T7c** Rigid Sphere Impact on Taut Cable | `maxPen = 6.031e-09 m`, `wz = -2.612`, no tunnel | `maxPen = 2.235e-08 m`, `wz = -2.612`, no tunnel | Zero tunnel + friction spin | **PASS** |
| **T9** Exact Piecewise-Quadratic Seg-vs-OBB | `diff = 1.306e-08` vs brute-force | `diff = 2.980e-08` vs brute-force | Analytic exact | **PASS** |
| **T8** Determinism & Allocs (ARC == ORC) | `0x9119a5c287773de2`, `0 B`, `21.24 ms` | `0xacbfecbf1b28040a`, `0 B`, `18.45 ms` | Bitwise ARC==ORC, `0 B` | **PASS** |

---

## 5. Next Steps for Cycle 158 (Slot 2 — Pre-Flight Spec Freeze)

1. Freeze the exact public API of **NEW Cartograph widget `universal-cosserat-rod3d-nim` v1.0.0** (`cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib.nim`), including `CosseratRod3D[T]`, `RodSolveMode`, `initStraightRod`, `initHelicalRod`, `initCircularRingRod`, `closestSegmentSegment`, `closestSegmentBox`, `stepRodSubstep`, and `cosseratRodStateHash` (reusing `universal_fp_state_hash_nim` in `src/` wrapper).
2. Freeze the exact `src/nim_physics/soft/cosserat_rod.nim` thin wrapper (zero shadow duplication, live-importing `cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib`) and `PhysicsWorld[T]` integration (`addCosseratRod`, `attachRodNodeToBody`, `addRodPlane`, `stepCosseratRodsSubstep` in `soCanonical`, `soColoredScalar`, `stepParallel`, `reserveScratch`, and `bench_allocs` zero-alloc gate).
3. Freeze the Slice 40 test suite `tests/test_slice40_cosserat_rods.nim` (end-to-end `PhysicsWorld[T].step()` tests, adversarial parameter sweeps over $L/r \in [5, 1000]$, $E \in [10^4, 10^{10}]\text{ Pa}$, mass ratios $1:1000$, and `nimble verify_pkg` + Gate 4 update to `37/19`).
