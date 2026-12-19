# 077 — Monolithic Implicit Fluid–Dynamic-Solid Viscous Coupling & Dynamic-Boundary Granular Friction

**Cycle:** 76 (Slot 0 — Research, Synthesis & Empirical Prototyping)  
**Target:** Build Slice 20 (Layer 6 Multi-Physics Extensions)  
**Prototypes:** `vault/prototypes/slice20_implicit_visc_granular_proto.nim`, `vault/prototypes/slice20_verify_art_granular.nim`

---

## 1. Problem Statement & Motivation

Build Slice 19 (`076-slice19-build-results.md`) shipped Weiler et al. (2018) matrix-free 3×3 Block-Jacobi PCG viscoplasticity and Macklin et al. (2014) Jacobi granular friction, leaving two high-leverage multi-physics coupling gaps:

1. **High-Viscosity Fluid–Dynamic-Solid Stability ($\mu_{\text{eff}} \ge 10^3\,\text{Pa}\cdot\text{s}$):** Currently, Weiler PCG couples fluid particles only with static walls (`sbSlab`, $\mathbf{v}_b = \mathbf{0}$), while fluid–dynamic-solid viscous drag uses explicit central Monaghan–Cleary impulses (`multiphysics_world.nim` Step 8). For stiff Bingham mud, lava, or heavy grease ($\mu_{\text{eff}} \in [10^2, 10^4]\,\text{Pa}\cdot\text{s}$) interacting with lightweight dynamic rigid bodies, soft meshes, or Featherstone articulated paddles ($m_s \ll \Delta t \sum K_{ib}$), explicit drag either violates CFL stability or must be artificially clamped, destroying physical viscous locking.
2. **Dynamic-Boundary Granular Coulomb Friction:** Macklin (2014) granular friction currently resolves hard-sphere contact + Coulomb friction only against fluid–fluid (`ffSlab`) and static boundary (`sbSlab`) neighbors. Extending it to `dbSlab` with equal-and-opposite reaction impulses enables dry granular piles resting on accelerating trays, tilted rigid ramps, deformable scoops, and articulated excavator buckets.

---

## 2. Literature Synthesis

- **Weiler, Koschier, Brand, & Bender (2018)**, *"A Physically Consistent Implicit Viscosity Solver for SPH Fluids"*, Computer Graphics Forum 37(2):145–155 (`doi:10.1111/cgf.13349`): Formulates central-force SPH viscosity via the rank-1 SPD pairwise conductance $\mathbf{K}_{ij} = c_{ij} \mathbf{x}_{ij}\mathbf{x}_{ij}^T$ with $c_{ij} = 10\,\Delta t\,V_i V_j \mu_{ij} \frac{-W'(r_{ij})/r_{ij}}{r_{ij}^2 + \epsilon^2} \ge 0$, guaranteeing exact linear/angular momentum conservation and rigid-body rotation invariance.
- **Takahashi & Batty (2020)**, *"Monolith: A Monolithic Pressure-Viscosity-Contact Solver for Strong Two-Way Rigid-Rigid Rigid-Fluid Coupling"*, ACM Trans. Graph. (SIGGRAPH 2020) 39(4): Shows that one-way/explicitly-lagged solid velocities fail catastrophically at high viscosity-to-mass ratios, whereas solving fluid and solid velocities simultaneously in a single symmetric positive-definite (SPD) variational system yields unconditional stability for arbitrary $\mu_{\text{eff}}$ and mass ratios.
- **Akinci et al. (2012)**, *"Versatile Rigid-Fluid Coupling for Incompressible SPH"*, ACM Trans. Graph. 31(4):62: Defines boundary volume $V_b = \psi_b / \rho_{0,\text{ref}}$ for fluid–solid surface sampling.
- **Macklin, Müller, Chentanez, & Kim (2014)**, *"Unified Particle Physics for Real-Time Applications"*, ACM Trans. Graph. 33(4):153: Defines position-based hard-sphere contact with static/kinetic Coulomb friction ($\mu_s, \mu_k$) and $1/n_i$ Jacobi contact averaging (Eq. 11–13).

---

## 3. Formulation A: Monolithic SPD Coupled Implicit Viscous PCG

### 3.1 Why One-Way Semi-Implicit (Frozen $\mathbf{v}_b^n$) Fails

If dynamic boundary velocity $\mathbf{v}_b^n$ is frozen on the RHS of the fluid-only PCG and the resulting viscous impulse $\mathbf{J}_{i\to b} = \mathbf{K}_{ib}(\mathbf{v}_i^{n+1} - \mathbf{v}_b^n)$ is applied explicitly to the solid, the solid velocity update has spectral radius $\rho(\mathbf{I} - \mathbf{M}_s^{-1}\mathbf{G}^T\mathbf{L}_{dd}\mathbf{G}) \gg 1$ whenever $\mu_{\text{eff}} / m_s$ is large.

### 3.2 Variational Monolithic SPD System

Minimize the coupled backward-Euler quadratic energy over $\mathbf{x} = (\mathbf{v}_f, \mathbf{u}_r, \mathbf{v}_{\text{soft}}, \mathbf{u}_{\text{art}})$:
$$
\min_{\mathbf{x}} \; \frac{1}{2}\|\mathbf{v}_f - \mathbf{v}_f^*\|_{\mathbf{M}_f}^2 + \frac{1}{2}\|\mathbf{u}_s - \mathbf{u}_s^*\|_{\mathbf{M}_s}^2 + \frac{1}{2}\sum_{(i,j)} (\mathbf{v}_i - \mathbf{v}_j)^T \mathbf{K}_{ij} (\mathbf{v}_i - \mathbf{v}_j) + \frac{1}{2}\sum_{(i,b_{\text{stat}})} \mathbf{v}_i^T \mathbf{K}_{ib} \mathbf{v}_i + \frac{1}{2}\sum_{(i,b_{\text{dyn}})} (\mathbf{v}_i - \mathbf{G}_b \mathbf{u}_s)^T \mathbf{K}_{ib} (\mathbf{v}_i - \mathbf{G}_b \mathbf{u}_s)
$$
where $\mathbf{v}_b = \mathbf{G}_b \mathbf{u}_s$ is the exact linear kinematic map for each solid paradigm:
- **Rigid body $r$ ($\mathbf{u}_r = [\mathbf{v}_r; \boldsymbol{\omega}_r] \in \mathbb{R}^6$):** $\mathbf{v}_b = \mathbf{v}_r + \boldsymbol{\omega}_r \times \mathbf{r}_b$, adjoint $\mathbf{G}_b^T \mathbf{f} = [\mathbf{f}; \mathbf{r}_b \times \mathbf{f}]$, exact $6\times 6$ SPD diagonal block preconditioner $\mathbf{A}_{rr} = \operatorname{diag}(m_r \mathbf{I}_3, \mathbf{I}_{w,r}) + \sum_{i,b\in r} c_{ib} \mathbf{g}_{ib}\mathbf{g}_{ib}^T$ with $\mathbf{g}_{ib} = [\mathbf{x}_{ib}; \mathbf{r}_b \times \mathbf{x}_{ib}]$, solved via $6\times 6$ Cholesky (`solveSpd6`).
- **Soft body vertex $v$ ($\mathbf{v}_v \in \mathbb{R}^3$):** $\mathbf{v}_b = \sum_{k=0}^2 w_k \mathbf{v}_{v_k}$, adjoint distributes $w_k \mathbf{f}$ to vertex $v_k$, exact $3\times 3$ diagonal block $\mathbf{A}_{vv} = m_v \mathbf{I}_3 + \sum_{i,b\ni v} w_{b,v}^2 \mathbf{K}_{ib}$ inverted via `invertSymMat3`.
- **Featherstone articulation $a$ ($\mathbf{u}_a \in \mathbb{R}^{n_{\text{dof}}}$, $n_{\text{dof}} = 6\cdot\mathbb{I}_{\text{float}} + n_V$):**
  - Forward velocity kinematics $\mathbf{v}_\ell = \mathbf{J}_\ell \mathbf{u}_a$ in $O(L)$ via `art.xParent[l]`.
  - Exact symmetric mass-matrix product $\mathbf{M}_a \mathbf{u}_a = \sum_\ell \mathbf{J}_\ell^T (\mathbf{I}_\ell \mathbf{J}_\ell \mathbf{u}_a)$ in $O(L)$ with zero Coriolis/gravity, fused into the same backward wrench pass as the viscous boundary forces.
  - **Preconditioner insight:** Scalar 1×1 diagonal preconditioning leaves `|dP| = 7.07e-5` after 100 iters at $\mu = 10^4$, whereas a small dense $n_{\text{dof}}\times n_{\text{dof}}$ Cholesky on each articulation's diagonal block (typically $n_{\text{dof}} \le 24$) inverts the coupled tree inertia + viscous drag block exactly in $O(n_{\text{dof}}^3)$ once per substep.

**Guaranteed Physical Properties:**
- **Strictly SPD** for all $\mu_{\text{eff}} \ge 0$, $\Delta t > 0$, and arbitrary mass ratios (kinetic energy monotonically non-increasing).
- **Exact linear & angular momentum conservation** ($\mathbf{f}_{i\leftarrow b} = -\mathbf{f}_{b\leftarrow i} \parallel \mathbf{x}_i - \mathbf{x}_b$).
- **Exact rigid-body rotation nullspace** ($\mathbf{v}_i - \mathbf{v}_b = \boldsymbol{\omega} \times (\mathbf{x}_i - \mathbf{x}_b) \perp \mathbf{x}_{ib} \implies (\mathbf{v}_i - \mathbf{v}_b)\cdot\mathbf{x}_{ib} = 0$).

---

## 4. Formulation B: Dynamic-Boundary Macklin (2014) Granular Friction

For grain $i$ (predicted position $\mathbf{p}_i$, start-of-substep $\mathbf{x}_i^0$, inverse mass $w_i$) overlapping dynamic boundary particle $b$ ($r = \|\mathbf{p}_i - \mathbf{p}_b\| < d_{\text{grain}}$, $\hat{\mathbf{n}} = (\mathbf{p}_i - \mathbf{p}_b)/r$, penetration $p = d_{\text{grain}} - r$):

1. **Impulse-space Coulomb cone (handles unequal mass & rotational inertia):**
   - Compute solid generalized inverse mass $w_{s,n}$ along $\hat{\mathbf{n}}$ and $w_{s,t}$ along tangential slip direction $\hat{\mathbf{t}}$ (rigid $m_r^{-1} + (\mathbf{r}\times\hat{\mathbf{e}})^T \mathbf{I}_w^{-1}(\mathbf{r}\times\hat{\mathbf{e}})$, soft $\sum b_k^2 w_{v_k}$, articulation $\mathbf{w}_{\hat{\mathbf{e}}}^T \mathbf{K}_{\ell\ell} \mathbf{w}_{\hat{\mathbf{e}}}$).
   - Normal positional impulse: $\lambda_n = \frac{p}{w_i + w_{s,n}}$.
   - Relative tangential displacement: $\Delta\mathbf{x}_{\text{rel}} = (\mathbf{p}_i - \mathbf{x}_i^0) - \mathbf{v}_b \Delta t_{\text{sub}}$, $\Delta\mathbf{x}_t = \Delta\mathbf{x}_{\text{rel}} - (\Delta\mathbf{x}_{\text{rel}}\cdot\hat{\mathbf{n}})\hat{\mathbf{n}}$, $d_t = \|\Delta\mathbf{x}_t\|$.
   - Stick impulse $\lambda_{t,\text{stick}} = \frac{d_t}{w_i + w_{s,t}}$; if $\lambda_{t,\text{stick}} \le \mu_s \lambda_n$ then $\lambda_t = \lambda_{t,\text{stick}}$ else $\lambda_t = \min(\lambda_{t,\text{stick}}, \mu_k \lambda_n)$.
2. **Critical Trap Caught — $1/n_{\text{contacts}}$ Jacobi Averaging:**
   - Without normalizing by per-grain active contact count $n_i$, a grain touching 4–9 boundary particles on a sampled surface sums 4–9 normal projections and injects spurious bounce energy (`KE0=3.01 -> KE1=4.54`). Using Macklin (2014) Eq. 11 weight $w_{\text{Jac}} = 1/n_i$ makes contact strictly dissipative (`KE0=0.5105 -> KE1=0.2703`, $\Delta E_k < 0$).
3. **Equal-and-Opposite Solid Reaction:**
   - $\Delta\mathbf{p}_i \mathrel{+}= w_i \mathbf{J}_{\text{pos}}$, $\mathbf{J}_{\text{solid}} = -\mathbf{J}_{\text{pos}} / \Delta t_{\text{sub}}$.
   - Linear momentum conservation is exact to machine precision (`|dP| = 8.44e-17` f64).
   - Angular momentum exhibits a known $O(\Delta t)$ position-based shift residual (`~1.3e-3` at $\Delta t = 1/240\,\text{s}$) due to $\Delta\mathbf{p}_i$ moving the grain center during the substep; applying the solid torque at $\mathbf{p}_i$ minimizes this vs $\mathbf{p}_b$.

---

## 5. Empirical Verification Results (Nim 2.4.4, `-d:release --mm:arc -ffp-contract=off`, `float64`)

### 5.1 Experiment 1 — Semi-Implicit vs. Monolithic SPD Coupled PCG (Fluid + Lightweight Rigid Sphere)

| Regime | Method | Iters | $\text{KE}_0 \to \text{KE}_1$ (ratio) | $|\Delta \mathbf{P}|$ | $|\Delta \mathbf{L}|$ | $|v_R|$ (m/s) |
|---|---|---:|---|---:|---:|---:|
| $\mu=10$, $m_R=0.05$ | Semi-Implicit (frozen $v_b$) | — | `4.159e+0 -> 4.451e+0` (**1.070× BLOWUP**) | `3.06e-13` | `2.64e-14` | `4.666` |
| $\mu=10$, $m_R=0.05$ | **Monolithic SPD PCG** | 12 | `4.159e+0 -> 4.003e+0` (`0.9625×`) | `2.94e-12` | `5.63e-13` | `0.203` |
| $\mu=100$, $m_R=0.05$ | Semi-Implicit | — | `4.159e+0 -> 4.797e+1` (**11.53× BLOWUP**) | `7.08e-13` | `7.97e-14` | `42.10` |
| $\mu=100$, $m_R=0.05$ | **Monolithic SPD PCG** | 22 | `4.159e+0 -> 3.989e+0` (`0.9591×`) | `4.08e-11` | `3.07e-11` | `0.401` |
| $\mu=10^3$, $m_R=0.05$ | Semi-Implicit | — | `4.159e+0 -> 1.099e+3` (**264.3× BLOWUP**) | `2.04e-12` | `1.38e-13` | `209.4` |
| $\mu=10^3$, $m_R=0.05$ | **Monolithic SPD PCG** | 49 | `4.159e+0 -> 3.987e+0` (`0.9585×`) | `7.49e-09` | `8.66e-11` | `0.516` |
| $\mu=10^4$, $m_R=0.05$ | Semi-Implicit | — | `4.159e+0 -> 1.544e+4` (**3,713× BLOWUP**) | `6.13e-06` | `1.42e-07` | `784.1` |
| $\mu=10^4$, $m_R=0.05$ | **Monolithic SPD PCG** | 100 | `4.159e+0 -> 3.986e+0` (`0.9584×`) | `7.49e-09` | `3.71e-10` | `0.539` |
| $\mu=10^4$, $m_R=0.005$ (100:1 light) | Semi-Implicit | — | `4.061e+0 -> 1.551e+5` (**38,180× BLOWUP**) | `6.13e-06` | `1.42e-07` | `7860` |
| $\mu=10^4$, $m_R=0.005$ (100:1 light) | **Monolithic SPD PCG** | 100 | `4.061e+0 -> 4.044e+0` (`0.9957×`) | `7.19e-09` | `4.54e-10` | `0.547` (locks to stream `0.548`) |

- **Rigid-body rotation nullspace ($\mu = 10^4$):** `max|resF| = 1.60e-16`, `max|resR| = 5.12e-16`.

### 5.2 Experiment 2 — Articulation $O(L)$ $\mathbf{M}(\mathbf{q})\mathbf{u}$ Symmetry & Coupled PCG

- Floating 3-link tree (`nv = 8`): $\mathbf{u}^T\mathbf{M}\mathbf{w} = 0.7968322440427973$, $\mathbf{w}^T\mathbf{M}\mathbf{u} = 0.7968322440427972$, **`|symErr| = 1.11e-16`**, $\mathbf{u}^T\mathbf{M}\mathbf{u} = 1.0338 > 0$.
- Floating 2-link paddle ($m_0 = 0.05\,\text{kg}, m_1 = 0.02\,\text{kg}$) in $\mu = 10^4\,\text{Pa}\cdot\text{s}$ fluid: `KE: 1.6186 -> 1.4889` (`0.9199×`), `dq1: -3.00 -> +0.0148 rad/s`, unconditionally stable.

### 5.3 Experiment 3 — Dynamic-Boundary Granular Friction

- **Free-space shear impact (`1/nContacts` Jacobi averaging):** `|dP| = 8.44e-17`, `KE: 0.5105 -> 0.2703` ($\Delta E_k = -0.2402\,\text{J} < 0$).
- **Settled accelerating rigid tray ($\mu_s = 0.7, \mu_k = 0.55$, $\mu_s g = 6.867\,\text{m/s}^2$, $\mu_k g = 5.3955\,\text{m/s}^2$, $t = 1.0\,\text{s}$):**
  - $a = 3.0, 5.5, 6.5\,\text{m/s}^2 < \mu_s g$: `vGrain == vTray` (`slip = 0.0000 m/s`, exact static stick).
  - $a = 9.0\,\text{m/s}^2 > \mu_s g$: `vGrain = 5.396 m/s` vs analytical $\mu_k g \cdot 1\,\text{s} = 5.3955\,\text{m/s}$ (**`0.009%` error**).

---

## 6. Cartograph Audit & Planned Reuse / Extraction

- Audited `.cartograph/departments/` (only `woodworking`; no `physics` department) and `.cartograph/library/universal/` (`widget.json` search for `viscos|granular|coupling|implicit|pcg|rheology|boundary`).
- **Existing widgets to reuse & upgrade in Slice 20:**
  - `universal-fluid-coupling3d-nim` (`v1.2.0 -> v1.3.0`): Add monolithic SPD coupled fluid–dynamic-solid implicit viscosity PCG (`6×6` rigid Cholesky, `3×3` soft vertex, $O(L)$ articulation `M*u` + small dense $n_{\text{dof}}\times n_{\text{dof}}$ Cholesky) and dynamic-boundary Macklin (2014) granular friction with `1/nContacts` averaging.
  - `universal-pbf-fluid3d-nim` (`v1.4.0 -> v1.5.0`): Expose/share per-particle `rheoMuEff` & `rheoVol` cleanly for coupled monolithic PCG and thermal rheology (to be researched in Cycle 77).
  - `universal-rheology3d-nim` (`v1.0.0 -> v1.1.0`): Candidate for thermal/Arrhenius constitutive extensions in Cycle 77.

---

## 7. Next Step (Cycle 77 — Slot 1)

Research **Thermal / Phase-Change SPH Rheology**: Cleary & Monaghan (1999) harmonic-mean thermal conduction, explicit vs. implicit PCG SPH heat diffusion, Arrhenius / Vogel–Fulcher–Tammann & mushy-zone viscosity $\mu(T)$, and latent-heat enthalpy method for melting/freezing solids on top of `FluidRheologyDef[T]`.
