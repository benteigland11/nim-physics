# 045 — Reduced-Coordinate Articulations: 6D Spatial Algebra & Featherstone $O(n)$ ABA (Cycle 44, Slot 0)

**Date:** 2026-12-18  
**Cycle:** 44 (Slot 0 — Slice 12 Research Window)  
**Prototypes:** `vault/prototypes/aba_proto.nim`, `vault/prototypes/aba_diag.nim`, `vault/prototypes/aba_rk4_bench.nim`

---

## 1. Motivation & Scope

Maximal-coordinate iterative solvers (`TGS_Soft` in Layer 3) excel at arbitrary contact graphs and general-purpose rigid bodies, but struggle with **high-mass-ratio chains**, **stiff robotic arms**, and **zero-stretch ragdolls**, where Baumgarte/soft-constraint compliance introduces joint separation and high-frequency stiffness. Reduced-coordinate articulations eliminate internal joint constraint violation **by construction** ($0.00\times 10^0$ stretch) and solve forward dynamics in exact $O(n)$ time via **Featherstone's Articulated-Body Algorithm (ABA)** — the backbone of MuJoCo, Bullet `btMultiBody`, PhysX `PxArticulationReducedCoordinate`, Drake, and Pinocchio.

This note establishes:
1. Exact 6D Plücker spatial vector algebra conventions aligned with `nim-physics`'s column-vector `Mat3[T]` and Hamilton `Quat[T]`.
2. Fixed-base and floating-base $O(n)$ ABA + $O(n)$ RNEA cross-verification across revolute (1-DOF), prismatic (1-DOF), spherical (3-DOF quaternion, zero gimbal lock), and fixed (0-DOF) joints.
3. Three critical numerical/integration traps discovered and verified empirically in Nim 2.4.4 (`float32` and `float64`, Release ARC).
4. Cartograph library search results and widget reuse/extraction plan for Slice 12.

---

## 2. 6D Plücker Spatial Vector Algebra (Featherstone RBDA Ch. 2)

Following Featherstone (2008), *Rigid Body Dynamics Algorithms* (RBDA) §2.8–2.11:

- **Motion vector** $\hat{v} \in M^6$: $\hat{v} = [\omega;\; v]$, where $\omega$ is angular velocity and $v$ is linear velocity of the frame origin.
- **Force vector** $\hat{f} \in F^6$: $\hat{f} = [\tau;\; f]$, where $\tau$ is torque about the frame origin and $f$ is linear force.
- **Dual inner product (power):** $\hat{f} \cdot \hat{v} = \tau \cdot \omega + f \cdot v$.
- **Plücker coordinate transform** $ {}^B X_A = (E, r)$ from frame $A$ to frame $B$, where $E = {}^B R_A$ rotates vectors from $A$ to $B$ and $r = {}^A p_{B\text{ in }A}$ is $O_B - O_A$ expressed in $A$:
  - Motion transform: $ {}^B X_A \hat{v}_A = [E \omega_A;\; E(v_A - r \times \omega_A)]$.
  - Inverse motion transform: $ {}^A X_B \hat{v}_B = [E^T \omega_B;\; E^T v_B + r \times (E^T \omega_B)]$.
  - Force transform: $ {}^B X_A^* \hat{f}_A = [E(\tau_A - r \times f_A);\; E f_A]$.
  - Inverse force transform ($ {}^A X_B^* = ({}^B X_A)^T$): $[E^T \tau_B + r \times (E^T f_B);\; E^T f_B]$.
  - Composition $ {}^C X_A = {}^C X_B \, {}^B X_A$: $E_{CA} = E_{CB} E_{BA}$, $r_{CA} = r_{BA} + E_{BA}^T r_{CB}$.
- **Spatial cross products:**
  - $\hat{v}_1 \times \hat{v}_2 = [\omega_1 \times \omega_2;\; \omega_1 \times v_2 + v_1 \times \omega_2]$.
  - $\hat{v} \times^* \hat{f} = [\omega \times \tau + v \times f;\; \omega \times f]$.
- **Symmetric $3\times 3$ Block Spatial Inertia** $I_A = \begin{bmatrix} I_O & H \\ H^T & M \end{bmatrix}$:
  - Rigid body $(m, c, \bar{I}_C)$ in link frame: $I_O = \bar{I}_C + m [c]_\times [c]_\times^T$, $H = m [c]_\times$, $M = m I_3$.
  - Parent-frame congruence $ {}^A X_B^* I_B {}^B X_A$ in symmetric $3\times 3$ blocks (~60% fewer flops than dense $6\times 6$ matmul and manifestly symmetric):
    $$M_a = E^T M E,\quad H_a = E^T H E,\quad I_a = E^T I_O E$$
    $$H' = H_a + [r]_\times M_a,\quad I_O' = I_a + ([r]_\times H_a^T) + ([r]_\times H_a^T)^T - [r]_\times M_a [r]_\times.$$

---

## 3. Unified Fixed-Base & Floating-Base $O(n)$ ABA

### 3.1 Three-Pass Algorithm (Featherstone RBDA §7.3 & §9.4)
- **Pass 1 (root-to-leaf):** Compute $ {}^i X_{\lambda(i)} = X_J(q_i) \, X_{\text{tree}, i}$, $ {}^i X_W$, spatial velocity $v_i = {}^i X_{\lambda(i)} v_{\lambda(i)} + v_{Ji}$, bias acceleration $c_i = v_i \times v_{Ji}$, and initialize $I_i^A = I_i$, $p_i^A = v_i \times^* (I_i v_i) - f_i^{\text{ext}}$.
- **Pass 2 (leaf-to-root):** For each joint $i$:
  - **Fixed (0 DOF):** $I^a = I_i^A$, $p^a = p_i^A + I_i^A c_i$.
  - **Revolute / Prismatic (1 DOF, $S_i = [\text{axis}; 0]$ or $[0; \text{axis}]$):** $U_i = I_i^A S_i$, scalar $D_i = S_i^T U_i + I_{m,i}$ (with optional implicit damping/spring $+\Delta t d_i + \Delta t^2 k_i$), $u_i = \tau_{\text{eff},i} - S_i^T p_i^A$, rank-1 update $I^a = I_i^A - U_i U_i^T / D_i$.
  - **Spherical (3 DOF quaternion $q_i \in S^3$, $S_i = [I_3; 0]$):** $U_i$ is the first 3 columns of $I_i^A$, $D_i = I_{i,O}^A + (I_{m,i} + \Delta t d_i) I_3$ inverted via exact $3\times 3$ SPD Cholesky, rank-3 update $I^a = I_i^A - U_i D_i^{-1} U_i^T$. Zero gimbal lock.
  - Propagate to parent $\lambda(i)$ via `transformInertiaToParent` and `applyForceInv`.
- **Pass 3 (root-to-leaf):**
  - **Fixed-base gravity trick:** Set $a_{-1} = [0; -g]$; all links automatically inherit exact gravity.
  - **Floating-base unified gravity trick:** Solve $6\times 6$ SPD Cholesky $I_0^A a_0^{\text{eff}} = -p_0^A$ at root link 0, propagate $a_0^{\text{eff}}$ down the tree (preserving the uniform gravity shift across all children), and output true spatial acceleration $a_0^{\text{true}} = [a_{0,\text{ang}}^{\text{eff}};\; a_{0,\text{lin}}^{\text{eff}} + E_{0,W} g]$.

### 3.2 Implicit Joint PD Servos & Damping in $O(n)$
Adding rotor armature $I_{m,i}$, implicit viscous damping $d_i$, and implicit spring stiffness $k_i$ directly into $D_i$:
$$D_{\text{eff},i} = D_i + I_{m,i} + \Delta t \, d_i + \Delta t^2 \, k_i, \qquad \tau_{\text{eff},i} = \tau_i - d_i \dot{q}_i - k_i \big((q_i + \Delta t \dot{q}_i) - q_{\text{target},i}\big)$$
makes stiff joint servos ($k_p = 10^5, k_d = 10^3$ at $\Delta t = 1/60\,\text{s}$) unconditionally stable inside the exact $O(n)$ ABA pass without shrinking the timestep.

---

## 4. Three Critical Numerical & Integration Traps Caught by Prototyping

1. **Body-Frame Spatial Acceleration vs Classical Acceleration (Featherstone RBDA §2.11, eq. 2.49):**
   - For a floating base with body-frame linear velocity $v_0 = R_0^T \dot{p}_0$, the classical acceleration is $a_0^{\text{classical}} = \dot{v}_0 + \omega_0 \times v_0$, while Featherstone's spatial acceleration is $a_{0,\text{lin}} = a_0^{\text{classical}} - \omega_0 \times v_0 = \dot{v}_0$ directly!
   - **Trap:** Naively integrating `dv0 = baseAcc.lin - cross(w0, v0)` double-counts the Coriolis term and produces `|dP/dt| = 0.808` even on a single free-floating rigid body! Integrating `dv0 = baseAcc.lin` directly reduces single-step `|dP/dt|` by **2.2 million×** (to `3.64e-7` at `dt = 1e-6`, pure first-order Euler truncation error).
2. **Non-Separable Hamiltonian & Quaternion RK4 Order:**
   - Because $M(q)$ depends on $q$, 1st-order Symplectic Euler is not symplectic on reduced coordinates and drifts $O(\Delta t)$ in energy (`2.23e-2` on a 5 s double pendulum at 240 Hz) and momentum (`0.191` on a 2 s floating-base space arm).
   - Naive RK4 averaging `expQuat(wAvg * dt)` is only 2nd-order on $SO(3)$ (`maxPErr = 3.98e-4`). Integrating the 4-component quaternion ODE $\dot{q} = \frac{1}{2} q \otimes (0, \omega)$ inside RK4 with end-of-step normalization restores true **4th-order** accuracy, dropping floating-base momentum error by **3,700×** to `1.08e-7` (`f64`).
   - **Architecture decision:** Provide **Symplectic Euler** (1 ABA call/substep, `~2–3 µs`) for real-time contact-coupled game physics (`TGS_Soft` 4-substep loop) and **Quaternion-ODE RK4** (4 ABA calls/step) for scientific/robotics high-precision integration.
3. **Mass-Ratio Whip-Mode CFL Limit (Heavy-Tip vs Heavy-Base):**
   - In reduced coordinates, `ABA` itself is exact and stretch is `0.00e+00`, even at **10,000:1** mass ratio.
   - However, a 10-link chain of `0.1 kg` links holding a `1000 kg` tip bob under gravity has transverse link-whip natural frequency $\omega_{\max} \approx \sqrt{12 M_{\text{tip}} g / (m_{\text{link}} L)} \approx 1534\,\text{rad/s}$ (`244 Hz`). Explicit RK4 requires $\omega_{\max} \Delta t < 2\sqrt{2} \implies f > 542\,\text{Hz}$. Verified empirically: `480 Hz` diverges, while `720 Hz` holds **`maxRelE = 7.364e-11`** (`f64`) and **`6.684e-07`** (`f32`) over 3 seconds with zero damping! Meanwhile, `10,000:1` heavy-base (`1000 kg` root + `0.1 kg` links) is stable even with 1st-order SE at `60 Hz` (`maxRelE = 8.808e-03`).

---

## 5. Verified Prototype Numbers (Nim 2.4.4, `-d:release --mm:arc`)

| Test | Scenario | `float32` | `float64` |
| :--- | :--- | :---: | :---: |
| **T1a** | ABA vs RNEA exactness (fixed-base 5-link mixed tree) | `maxTauErr = 9.537e-07` | `maxTauErr = 1.554e-15` |
| **T1b** | ABA vs RNEA exactness (floating-base 5-link mixed tree) | `tau 4.768e-07` / `base 2.724e-06` | `tau 1.110e-15` / `base 4.829e-15` |
| **T2-SE** | Double pendulum 5 s @ 240 Hz (Symplectic Euler) | `maxRelE = 2.225e-02` | `maxRelE = 2.226e-02` |
| **T2-RK4** | Double pendulum 5 s @ 240 Hz (RK4) | `maxRelE = 1.759e-06` | `maxRelE = 7.298e-09` |
| **T3-Base** | 10-link `10,000:1` heavy-base 3 s @ 60 Hz (SE, 1 sub) | finite, `stretch = 0` | `maxRelE = 8.808e-03` |
| **T3-Tip** | 10-link `10,000:1` heavy-tip 3 s @ 720 Hz (RK4, 0 damp) | `maxRelE = 6.684e-07` | `maxRelE = 7.364e-11` |
| **T4-RK4** | Floating-base 3-link space arm 2 s w/ internal $\tau(t)$ | `P 2.407e-05` / `L 4.526e-05` | `P 1.080e-07` / `L 1.894e-07` |
| **T5** | Stiff implicit PD servo ($k_p = 10^5, k_d = 10^3$ @ 60 Hz) | `err0 1.473e-04` / `err1 2.348e-05` | `err0 1.473e-04` / `err1 2.351e-05` |
| **T6a** | Micro-bench: 6-DOF revolute arm | **1.94 µs / ABA** | **2.00 µs / ABA** |
| **T6b** | Micro-bench: 20-DOF floating ragdoll (7 links, 6 spherical) | **3.24 µs / ABA** | **3.31 µs / ABA** |
| **T6c** | Micro-bench: 50-DOF revolute chain | **17.31 µs / ABA** | **18.54 µs / ABA** |

---

## 6. Cartograph Search & Slice 12 Widget Plan

- **Library search performed:** `rg -L -i "featherstone|articulation|spatial|plucker|pendulum|robotics|cholesky|lu|matrix|solver|kinematic|multibody|joint" .cartograph/library --glob "widget.json"` — confirmed **no** existing spatial algebra, Featherstone ABA/RNEA, or articulation widget exists in `.cartograph/library/` in any language.
- **Departments checked:** `.cartograph/departments/` has no physics/robotics department.
- **Existing Nim widgets to reuse in Slice 12:**
  - `universal-inertia3d-nim` (v1.0.0) — link primitive/polyhedral/compound inertia & Steiner composition for `ArtLink` mass properties.
  - `universal-quat3d-nim` — quaternion normalization, `toMat3`, and rotation math.
  - `universal-swing-twist3d-nim` — swing-twist decomposition for spherical joint angular limits (to be researched in Cycle 45!).
- **Planned Cartograph extraction for Build Slice 12 (Cycle 47):**
  - `universal-featherstone-aba-nim` — self-contained generic `T: SomeFloat` 6D Plücker spatial vector algebra + $O(n)$ ABA & RNEA + implicit joint PD servos + RK4/SE integrators.

---

## 7. Next Focus (Cycle 45 — Slot 1)

1. **Articulation–Contact & Joint-Limit Coupling with `TGS_Soft`:** How to compute exact $O(n)$ impulse-response (`applySpatialImpulse` / operational-space inverse inertia $J M^{-1} J^T$ via Featherstone's impulse-propagation pass, Mirtich 1996 / Bullet `btMultiBody` / PhysX `PxArticulationReducedCoordinate`) so articulated links collide cleanly with static geometry, heightfields, trimeshes, compounds, and maximal-coordinate rigid bodies inside `PhysicsWorld`.
2. **Joint Limits & Friction in Reduced Coordinates:** 1-DOF revolute/prismatic limits and 3-DOF spherical swing-twist cone limits (reusing `universal-swing-twist3d-nim`) solved alongside contacts in the velocity-impulse loop.
3. **Zero-Allocation Steady-State Layout & Determinism:** Ensure `Articulation` scratch buffers and `PhysicsWorld` integration preserve `0.00 allocs/step` and bitwise-exact `T=1..8` hashes.

---

## References
- Featherstone, R. (2008). *Rigid Body Dynamics Algorithms*. Springer. Chapters 2, 5, 7, 9.
- Mirtich, B. (1996). *Impulse-based Dynamic Simulation of Rigid Body Systems*. Ph.D. Thesis, UC Berkeley (Ch. 4: Articulated-Body Impulse Propagation).
- Coumans, E. (2015). Bullet Physics `btMultiBody` Featherstone implementation & impulse-based contact coupling.
- NVIDIA PhysX 5 SDK Documentation: *Articulations* (`PxArticulationReducedCoordinate`, implicit joint drives & impulse propagation).
