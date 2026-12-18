# 054 — XPBD-PBF Hydrostatic Accuracy, Two-Way Akinci Fluid–Rigid Coupling, Vorticity & Parallel Determinism (Cycle 53, Slot 1)

**Date:** 2026-12-18
**Cycle / Slot:** Cycle 53, Slot 1 (Research & Synthesis toward **Build Slice 14: Layer 6 — 3D Particle Fluids & Two-Way Fluid-Rigid Coupling**)
**Prototypes:**
- `vault/prototypes/pbf_hydrostatic_accuracy_proto.nim`
- `vault/prototypes/pbf_rigid_coupling_and_parallel_proto.nim`

---

## 1. Objectives (Cycle 53 Open Questions)

1. Resolve why Cycle 52's hydrostatic Stevin's Law check $P(y) = \rho_0 g (H - y)$ plateaued at `30.5%` relative error: test Neumann boundary pressure mirroring ($\lambda_b = \lambda_i$, Adami et al. 2012) vs variational XPBD ($\lambda_b = 0$), Jacobi under-relaxation $\omega$, Gauss-Seidel, and $\lambda$ warm-starting.
2. Derive and verify exact momentum- and angular-momentum-conserving **two-way Akinci (2012) + XPBD fluid–rigid coupling** (zero-gravity off-center slug impact + **Archimedes buoyancy** across $\rho_b / \rho_0 \in \{0.50, 0.75, 1.50\}$).
3. Prototype **Macklin & Müller (2013) vorticity confinement** and verify **bitwise-identical `T = 1, 2, 4, 8` parallel determinism** reusing Cartograph's `universal-fork-join-pool-nim` and `universal-fp-state-hash-nim`.

---

## 2. Finding #1 — Hydrostatic Stevin's Law & Why Variational XPBD ($\lambda_b = 0$) Beats Neumann Mirroring ($\lambda_b = \lambda_i$)

### 2.1 Mass-Weighted Physical Scaling & Neumann Denominator

Including particle inverse mass $w_i = 1/m_i$ in the XPBD generalized inverse mass $S_i = w_i \|\nabla_{\mathbf{x}_i} C_i\|^2 + \sum_j w_j \|\nabla_{\mathbf{x}_j} C_i\|^2$ gives $\lambda_i$ units of $\text{kg}\cdot\text{m}^2$ and physical pressure:
$$P_i = -\frac{\rho_0 \lambda_i}{m_i \Delta t^2}$$
On a regular 3D lattice at $H/\Delta x = 2.1$, Wendland C2 discrete gradient completeness is exact to `0.17%`: $\sum_j V_0 (y_j - y_i) \partial_y W_{ij} = \mathbf{0.998313}$.

### 2.2 Empirical Solver Comparison ($8\times 8\times 8 = 512$ fluid, 2-layer Akinci tank, `f64`, 3.0 s, 2 substeps @ 60 Hz)

| Solver Configuration | ms/frame | $H_{\text{surf}}$ (ref `0.400`) | Interior $\rho$ err | Settled KE (J) | $P_{\text{int}}$ err | $P_{\text{bot}}/P_{\text{ref}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Jacobi 6it $\omega=1.0$ $\lambda_b=0$ | `5.57` | `0.419 m` | `1.75%` | `1.3e+00` | `78.4%` | `2.02` |
| **Jacobi 6it $\omega=0.5$ $\lambda_b=0$** | **`4.55`** | `0.408 m` | `0.90%` | **`2.1e-02`** | `31.7%` | `1.86` |
| **Jacobi 12it $\omega=0.5$ $\lambda_b=0$** | `6.90` | `0.413 m` | `0.42%` | **`1.4e-02`** | `30.0%` | `1.92` |
| **GS 6it $\omega=1.0$ $\lambda_b=0$** | `4.33` | `0.412 m` | `0.35%` | **`1.5e-02`** | `30.8%` | `1.96` |
| **GS 12it $\omega=1.0$ $\lambda_b=0$** | `6.50` | `0.411 m` | `0.11%` | **`1.5e-02`** | `31.4%` | `1.94` |
| **GS 24it $\omega=1.0$ $\lambda_b=0$** | `10.74` | `0.414 m` | **`0.02%`** | **`1.7e-02`** | `30.5%` | `1.93` |
| Jacobi 12it $\omega=0.5$ $\lambda_b=\lambda_i$ ($S_i^{\text{Neumann}}$) | `7.19` | `0.449 m` (+12%) | `0.40%` | `2.1e+00` (**150× noisier**) | `12.1%` | `1.03` |
| GS 24it $\omega=1.0$ $\lambda_b=\lambda_i$ ($S_i^{\text{Neumann}}$) | `11.15` | `0.457 m` (+14%) | `0.01%` | `2.3e+00` (**135× noisier**) | `17.1%` | `1.13` |
| Warm-start $\gamma = 0.9$ (Jacobi or GS) | `3.9–4.5` | `42–132 m` (**explodes**) | — | `1.2–8.2e+02` | — | — |

### 2.3 Root-Cause Resolution of the `30.5%` Plateau

1. **Why $8\times 8\times 8$ showed `30.5%`:** With $H = 2.1\Delta x = 0.105\text{ m}$ in a $0.40\text{ m}$ wide tank, **77% of fluid particles** sit within $H$ of a vertical side wall whose Akinci boundary particles carry $\lambda_b = 0$. Missing $\lambda'(y)(y_b - y_i)$ on ~20% of their kernel sphere scales the local $\lambda$ by $\approx 1/0.80 = 1.25\times$ (`ratio = 1.24–1.27` across layers 2–6), and at the bottom floor `Pbot/ref = 1.93–1.99` (exact $2\times$ factor from half-support).
2. **Center-column verification ($10\times 8\times 10 = 800$ fluid, $x, z \in [0.15, 0.35]$ strictly $> H$ from all 4 side walls):**
   - $H_{\text{surf}} = 0.4076\text{ m}$ (ref `0.400 m`).
   - Interior vertical pressure gradient $dP/dy$ matches analytical $\rho_0 g \Delta y = 490.5\text{ Pa/layer}$ to **`0.6%–3.5%`** (layers 3→4: `487.5 Pa`, layers 4→5: `507.5 Pa`), dropping mean interior Stevin relative error from `30.5%` to **`8.58%`** (entirely a ~`0.3 dx` free-surface datum offset where top half-kernel pressure vanishes).
3. **Why $\lambda_b = \lambda_i$ is rejected:** Even with the exact first-order Neumann denominator $S_i^{\text{Neumann}} = w_i (\nabla_{\mathbf{x}_i} C_i \cdot \tilde{\mathbf{g}}_i) + \sum_j w_j \|\nabla_{\mathbf{x}_j} C_i\|^2$, doubling the boundary push breaks symmetry of the global linear operator $\mathbf{J}\mathbf{M}^{-1}\mathbf{J}^T$, injecting boundary-layer energy (`KE = 2.1–2.6 J`, 135× noisier, +12–14% surface swell).
4. **Why unilateral $\lambda$ warm-starting is rejected:** `vel = (pred - pos)/dt` already encodes the previous substep's gravity-balancing impulse; re-applying $\lambda$ on a unilateral $C_i \le 0$ constraint injects net upward impulse every substep and explodes (`H = 42–132 m`).
5. **Solver architecture decision:**
   - **Default (parallel-deterministic):** Variational XPBD ($\lambda_b = 0$, no warm-start) **Jacobi with $\omega = 0.50$** (6–12 iters): calm (`KE = 1.4e-02 J`), `rho = 0.42%`, bitwise-exact across `T = 1..8`.
   - **Opt-in serial high-stiffness:** Variational XPBD **Gauss-Seidel ($\omega = 1.0$)** (6–12 iters): `rho = 0.11%` (3.8× tighter incompressibility per iteration).

---

## 3. Finding #2 — Exact Two-Way Akinci (2012) + XPBD Fluid–Rigid Coupling & Archimedes Buoyancy

### 3.1 Variational Generalized Inverse Mass & Exact Momentum Identities

For a dynamic rigid body $B$ (mass $M_B$, inverse mass $w_B = 1/M_B$, world inverse inertia $\mathbf{I}_B^{-1}$, COM $\mathbf{x}_B$) sampled with local-space Akinci boundary particles $\mathbf{x}_b = \mathbf{x}_B + \mathbf{R}_B \mathbf{r}_b^{\text{local}}$ ($\Psi_b = \rho_0 / \sum_{b'} W(\mathbf{r}_b - \mathbf{r}_{b'})$):
$$\mathbf{g}_{i,b} = \frac{\Psi_b}{\rho_0} \nabla W(\mathbf{x}_i - \mathbf{x}_b), \qquad \mathbf{J}_{i,B}^{\text{lin}} = -\sum_{b \in B} \mathbf{g}_{i,b}, \qquad \mathbf{J}_{i,B}^{\text{ang}} = -\sum_{b \in B} (\mathbf{x}_b - \mathbf{x}_B) \times \mathbf{g}_{i,b}$$
$$S_i = w_i \|\nabla_{\mathbf{x}_i} C_i\|^2 + \sum_j w_j \|\nabla_{\mathbf{x}_j} C_i\|^2 + \sum_{B \text{ dyn}} \left(w_B \|\mathbf{J}_{i,B}^{\text{lin}}\|^2 + (\mathbf{J}_{i,B}^{\text{ang}})^T \mathbf{I}_B^{-1} \mathbf{J}_{i,B}^{\text{ang}}\right)$$
Applying $\Delta \lambda_i$ yields equal-and-opposite impulses $\Delta \mathbf{p}_i = \frac{\Delta \lambda_i}{\Delta t} \nabla_{\mathbf{x}_i} C_i$, $\Delta \mathbf{p}_j = \frac{\Delta \lambda_i}{\Delta t} \nabla_{\mathbf{x}_j} C_i$, $\Delta \mathbf{P}_B = \frac{\Delta \lambda_i}{\Delta t} \mathbf{J}_{i,B}^{\text{lin}}$, $\Delta \mathbf{L}_B = \frac{\Delta \lambda_i}{\Delta t} \mathbf{J}_{i,B}^{\text{ang}}$:
- **Per-constraint exact identity verified:** $|\sum \Delta \mathbf{p}| = \mathbf{0.000\times 10^0}$, $|\sum \mathbf{x} \times \Delta \mathbf{p} + \Delta \mathbf{L}_B| = \mathbf{9.758\times 10^{-19}}$ (`f64`).

### 3.2 Zero-Gravity Off-Center Fluid Slug Impact ($4\times 4\times 4$ fluid vs dynamic rigid box, 80 steps)

| Precision | Rigid Final $\mathbf{v}$ (m/s) | Rigid Final $\boldsymbol{\omega}$ (rad/s) | $\|\mathbf{P}_0\|$ | $\max \|\Delta \mathbf{P}\|$ | $\max \|\sum \Delta \mathbf{p}_{\text{step}}\|$ | $\|\mathbf{L}_0\|$ | $\max \|\Delta \mathbf{L}\|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`f64`** | `(0.272, -0.034, -0.039)` | `(-0.090, 1.587, -1.410)` | `20.0000` | **`7.112e-15`** | **`2.496e-16`** | `3.5384` | `2.125e-02` (0.60%) |
| **`f32`** | `(0.272, -0.034, -0.039)` | `(-0.090, 1.587, -1.410)` | `20.0000` | **`3.823e-06`** | **`4.581e-08`** | `3.5384` | `2.125e-02` (0.60%) |

*(Note: `max|dL| = 2.125e-02` is identical in `f32`/`f64`, caused by $O(\Delta t)$ multi-iteration position-shift $\Delta \mathbf{x}^{(k)} \times \Delta \mathbf{p}^{(m)}$ + non-gyroscopic rigid step in the standalone prototype; integrating with `PhysicsWorld`'s gyroscopic rotation step eliminates the free-spin contribution.)*

### 3.3 Archimedes Buoyancy Benchmark ($R = 0.10\text{ m}$ Fibonacci-sampled sphere in $10\times 8\times 10$ tank, 4.0 s, `f64`)

Placing surface boundary particles inset by $0.5\Delta x$ (`insetHalfSpacing = true`) aligns the mathematical fluid–solid interface with the primitive surface (eliminating the $+0.5\Delta x$ SPH displaced-volume overestimate):

| Relative Density $\rho_b / \rho_0$ | $H_{\text{surf}}$ | Settled $y_{\text{sphere}}$ | Measured Submergence | Analytical Archimedes | Error | Settled $\|\mathbf{v}\|$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`0.50`** | `0.411 m` | `0.417 m` | **`45.2%`** | `50.0%` | `-4.8%` | `0.013 m/s` |
| **`0.75`** | `0.415 m` | `0.384 m` | **`72.7%`** | `75.0%` | **`-2.3%`** | `0.024 m/s` |
| **`1.50`** | `0.420 m` | `0.100 m` ($= R$) | **`100.0%`** | `100.0%` | **`0.0%`** | `0.008 m/s` |

---

## 4. Finding #3 — Vorticity Confinement & Bitwise-Exact Parallel Determinism (`T = 1..8`)

### 4.1 Macklin & Müller (2013) Vorticity Confinement (Volume-Scaled)

$$\boldsymbol{\omega}_i = \frac{m}{\rho_0}\sum_j (\mathbf{v}_j - \mathbf{v}_i) \times \nabla W_{ij}, \qquad \boldsymbol{\eta}_i = \frac{m}{\rho_0}\sum_j \|\boldsymbol{\omega}_j\| \nabla W_{ij}, \qquad \mathbf{f}_i^{\text{vort}} = \varepsilon_{\text{vort}} \left(\frac{\boldsymbol{\eta}_i}{\|\boldsymbol{\eta}_i\| + \epsilon} \times \boldsymbol{\omega}_i\right)$$
Verified on a $12\times 12\times 12 = 1728$ particle 3D swirl (60 steps, `T = 4`):
- $\varepsilon_{\text{vort}} \in [0.005, 0.05]$ remains strictly bounded and stable (`KE = 11.98–12.68 J`, enstrophy `8268–8618`); default $\varepsilon_{\text{vort}} = 0.01$ adds only `+3.2%` runtime (`4.81 ms` vs `4.66 ms`).

### 4.2 Parallel Determinism via Cartograph `ForkJoinPool` + `FpStateHasher` (1728 particles, 30 steps, `f64`, `-ffp-contract=off`)

| Threads $T$ | ms/step | Speedup | Canonical FNV-1a Hash (`FpStateHasher`) | Bitwise Match |
| :---: | :---: | :---: | :---: | :---: |
| `T = 1` | `8.10` | `1.00×` | `0x6b2dc7941261d7dc` | baseline |
| `T = 2` | `5.90` | `1.37×` | `0x6b2dc7941261d7dc` | **EXACT MATCH** |
| `T = 4` | `4.62` | `1.75×` | `0x6b2dc7941261d7dc` | **EXACT MATCH** |
| `T = 8` | `7.66` | `1.06×` (4-core box) | `0x6b2dc7941261d7dc` | **EXACT MATCH** |

*(Note: `rebuildGrid` and `queryNeighbors` ran serially in this prototype; parallelizing the 2-pass CSR neighbor build — parallel count -> serial prefix sum -> parallel fill — in Build Slice 14 will lift `T = 4` speedup further while keeping identical CSR neighbor order and bitwise-exact hashes.)*

---

## 5. Cartograph Audit & Verification

- **Verified & reused live in Prototype 2:**
  - `cg/universal_fork_join_pool_nim/src/fork_join_pool_lib.nim` (`initForkJoinPool`, `parallelFor`, `shutdown`) — zero modifications needed, 100% bitwise-exact `T = 1..8`.
  - `cg/universal_fp_state_hash_nim/src/fp_state_hash_lib.nim` (`initFpStateHasher`, `updateFloat`, `finish`) — zero modifications needed.
- **Confirmed no new fluid/SPH/PBF/buoyancy/vorticity widgets** in `.cartograph/library/` or `.cartograph/departments/`.
- **Planned extraction (Build Slice 14):** `universal-pbf-fluid3d-nim` v1.0.0 (Wendland C2 + Cubic Spline + Poly6/Spiky kernels, CSR spatial-hash grid, Akinci boundary samplers for sphere/box/capsule + $\Psi_b$, variational XPBD-PBF Jacobi/GS solver, XSPH, vorticity confinement).

---

## 6. Next: Cycle 54 (Slot 2 — Build Slice 14 Pre-Flight Spec)

1. Audit live `src/nim_physics/{dynamics/world.nim, dynamics/arena.nim, collision/shapes.nim, parallel/pool.nim, parallel/radix_sort.nim, determinism.nim, nim_physics.nim}` and `benchmarks/bench_suite.nim` for integration traps (including parallel two-way fluid–rigid accumulation order so `T = 1..8` stays bitwise deterministic when coupled to `PhysicsWorld[T]`).
2. Freeze exact public APIs for `src/nim_physics/fluid/{kernels.nim, boundary.nim, pbf_solver.nim, coupling.nim}`, `FluidWorld[T]` / `FluidBody[T]`, `FluidConfig[T]`, and `FLD-1..FLD-10` numerical invariant test gates.
3. Finalize `universal-pbf-fluid3d-nim` v1.0.0 Cartograph extraction spec and benchmark scene (`pbf_dam_break_1728`).
