# 053 — 3D Position-Based Fluids (PBF / XPBD-PBF): Kernels, Akinci Boundary Particles & CSR Neighbor Search (Cycle 52, Slot 0)

**Date:** 2026-12-18
**Cycle / Slot:** Cycle 52, Slot 0 (Research & Synthesis toward **Build Slice 14: Layer 6 — 3D Particle Fluids & Two-Way Fluid-Rigid Coupling**)
**Prototypes:**
- `vault/prototypes/pbf_kernel_and_solver_proto.nim`
- `vault/prototypes/pbf_akinci_boundary_proto.nim`

---

## 1. Motivation & Architectural Scope

Through Build Slice 13, `nim-physics` covers 3D math/SIMD (Layer 0), symplectic integrators & determinism (Layer 1), broadphase/narrowphase/terrain/compound/rotational CCD (Layer 2), rigid bodies, coupled joints, and Featherstone $O(n)$ articulations (Layer 3), and XPBD cloth/tetrahedral soft bodies + force fields (Layer 5). A major missing pillar across games, engineering simulations, and scientific computing is **3D free-surface incompressible fluid simulation with two-way rigid-body coupling** (Layer 6).

This wake evaluates the mathematical and numerical foundation for **3D Position-Based Fluids (PBF / XPBD-PBF)** generic over `T: SomeFloat`:
1. **3D SPH kernel selection:** Macklin & Müller (2013) Poly6+Spiky (with and without $s_{\text{corr}}$) vs Monaghan (1992) Cubic Spline vs Dehnen & Aly (2012) **Wendland C2**.
2. **Constraint formulation:** Standard PBF relaxation $\epsilon$ vs **XPBD-PBF** compliance $\tilde{\alpha} = \alpha / \Delta t^2$ with Lagrange multiplier accumulation.
3. **Boundary treatment:** Hard wall clamping vs **Akinci et al. (2012)** boundary-particle volume $\Psi_{b_k} = \rho_0 / \sum_l W(\mathbf{x}_{b_k} - \mathbf{x}_{b_l})$.
4. **Neighbor search & cache locality:** Zero-allocation flat spatial-hash CSR vs Morton Z-order sorted CSR.
5. **Classical validation:** 3D Martin & Moyce (1952) dam-break surge front benchmark.

---

## 2. Literature Synthesis & Exact Equations

### 2.1 3D SPH Kernels on Support Radius $H$ ($q = r / H \in [0, 1]$)

- **Poly6 + Spiky** (Müller, Charypar & Gross 2003, *Particle-Based Fluid Simulation for Interactive Applications*, SCA 2003; Macklin & Müller 2013, *Position Based Fluids*, ACM TOG / SIGGRAPH 2013):
  $$W_{\text{poly6}}(r, H) = \frac{315}{64\pi H^9}(H^2 - r^2)^3, \qquad \nabla W_{\text{spiky}}(\mathbf{r}, H) = -\frac{45}{\pi H^6}(H - r)^2 \frac{\mathbf{r}}{r}$$
  Mixes two distinct kernels for $C_i$ and $\nabla C_i$ (breaking variational consistency), has a $1/r$ cusp at $r \to 0$, and suffers from tensile pairing instability without an artificial $s_{\text{corr}} = -k (W(r)/W(\Delta q))^n$ pressure hack.
- **Cubic Spline** (Monaghan 1992, *Smoothed Particle Hydrodynamics*, ARA&A 30:543–574; Bender et al. 2019, *SPlisHSPlasH*):
  $$W_3(q, H) = \frac{8}{\pi H^3} \begin{cases} 6(q^3 - q^2) + 1 & 0 \le q \le \tfrac{1}{2} \\ 2(1 - q)^3 & \tfrac{1}{2} < q \le 1 \end{cases}$$
  Variationally consistent, but its Fourier transform becomes negative at high wave numbers, triggering the **SPH pairing instability** when $H / \Delta x \gtrsim 2.0$.
- **Wendland C2** (Wendland 1995; Dehnen & Aly 2012, *Improving convergence in smoothed particle hydrodynamics simulations without pairing instability*, MNRAS 425(2):1068–1082):
  $$W_{C2}(q, H) = \frac{21}{2\pi H^3}(1 - q)^4(1 + 4q), \qquad \nabla W_{C2}(\mathbf{r}, H) = -\frac{210}{\pi H^5}(1 - q)^3 \mathbf{r}$$
  **Key structural advantages:**
  1. **Strictly non-negative 3D Fourier transform** (Dehnen & Aly 2012 Theorem 1) $\implies$ mathematically immune to the pairing/clumping instability without any artificial $s_{\text{corr}}$ hack.
  2. **Exact cancellation of $1/r$:** Because $dW_{C2}/dr \propto q(1-q)^3 = (r/H)(1-q)^3$, dividing by $r$ cancels $r$ identically — **zero singularity at $r = 0$**, no branch, no division in the inner loop!
  3. **Variationally consistent:** Both $C_i$ and $\nabla C_i$ use the exact same $C^2$ smooth kernel.

### 2.2 Unilateral Incompressibility Constraint & XPBD-PBF

Following Macklin & Müller (2013) and Macklin, Müller & Chentanez (2016, *XPBD*, MIG 2016):
$$C_i(\mathbf{p}) = \max\!\left(0,\; \frac{\rho_i}{\rho_0} - 1\right), \qquad \rho_i = \sum_{j \in \mathcal{F}_i} m_j W_{ij} + \sum_{b \in \mathcal{B}_i} \Psi_b W_{ib}$$
Clamping $C_i \ge 0$ makes the constraint **unilateral**, so free-surface particles with $\rho_i < \rho_0$ do not experience artificial inward suction.

In **XPBD-PBF** with per-substep compliance $\tilde{\alpha} = \alpha / \Delta t^2$, each Jacobi iteration computes:
$$\Delta\lambda_i = \text{clamp}_{\lambda_i + \Delta\lambda_i \le 0}\!\left(-\frac{C_i + \tilde{\alpha}\lambda_i}{\sum_k \|\nabla_{\mathbf{p}_k} C_i\|^2 + \tilde{\alpha}}\right), \qquad \lambda_i \leftarrow \lambda_i + \Delta\lambda_i$$
Static boundary particles have infinite mass ($w_b = 0$) and therefore contribute to $\nabla_{\mathbf{p}_i} C_i$ (the self-gradient) but **not** to $\sum_{b} \|\nabla_{\mathbf{p}_b} C_i\|^2$.

### 2.3 Akinci et al. (2012) Boundary Particle Mass $\Psi_b$

Akinci et al. (2012, *Versatile Rigid-Fluid Coupling for Incompressible SPH*, ACM TOG / SIGGRAPH 2012) define each boundary particle's effective rest mass from its own boundary neighborhood:
$$\Psi_{b_k} = \rho_0 V_{b_k} = \frac{\rho_0}{\sum_{b_l} W(\mathbf{x}_{b_k} - \mathbf{x}_{b_l})}$$
Because $\Psi_{b_k}$ is computed once per rigid shape in local space (invariant under rigid-body translation and rotation), uneven boundary sampling is automatically normalized without requiring uniform grids.

---

## 3. Empirical Results (Nim 2.4.4, `-d:release --mm:arc -ffp-contract=off`)

### 3.1 3D Kernel Normalization & Finite-Difference Gradient Verification

Simpson quadrature ($N = 2000$) for $\int_0^H 4\pi r^2 W(r)\,dr = 1$ and central finite differences at $q \in \{0.15, 0.45, 0.75\}$ ($H = 0.25$):

| Kernel | `f32` $\left|\int W\,dV - 1\right|$ | `f32` max rel $\nabla W$ err | `f64` $\left|\int W\,dV - 1\right|$ | `f64` max rel $\nabla W$ err |
| :--- | :---: | :---: | :---: | :---: |
| Poly6 / Spiky | `7.15e-07` | `1.38e-04` | `3.27e-13` | `2.28e-10` |
| Cubic Spline | `2.38e-07` | `9.13e-05` | `3.33e-15` | `8.01e-11` |
| **Wendland C2** | `1.19e-06` | `1.65e-04` | **`4.44e-16`** | `1.77e-10` |

### 3.2 Critical Finding #1: Wall-Clamp Volume Collapse vs Akinci (2012) Boundary Particles

**Without boundary particles** (hard AABB clamp only, $10\times 10\times 10 = 1000$ fluid particles, $H_{\text{ref}} = 0.500\text{ m}$, `f64`, 180 steps @ 60 Hz, 6 iters, $H = 2.1\Delta x$):

| Configuration | ms/step | Interior $\rho$ err (mean / max) | Settled KE (J) | $d_{\min}/\Delta x$ | Column Height $H$ (ref `0.500 m`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Poly6+Spiky PBF ($\epsilon=100$) | `3.96` | `1.16%` / `5.53%` | `4.15e-01` | `0.000` | `0.332 m` (**-33.6% collapse**) |
| Poly6+Spiky+$s_{\text{corr}}$ PBF | `4.20` | `4.68%` / `34.12%` | `1.58e-02` | `0.698` | `0.382 m` (**-23.6% collapse**) |
| CubicSpline PBF ($\epsilon=100$) | `4.75` | `1.33%` / `3.01%` | `3.49e-02` | `0.000` | `0.329 m` (**-34.2% collapse**) |
| WendlandC2 PBF ($\epsilon=100$) | **`3.68`** | `1.65%` / `3.05%` | `2.80e-02` | `0.000` | `0.360 m` (**-28.0% collapse**) |
| WendlandC2 XPBD-PBF ($\alpha=10^{-6}$) | `3.79` | `1.33%` / `3.81%` | `2.84e-02` | `0.000` | `0.365 m` (**-27.0% collapse**) |

**Root cause:** Without boundary particles, fluid particles within distance $H$ of any wall see a ~50% empty kernel sphere ($\rho_i \approx 0.5\rho_0$), so $C_i = 0$ and gravity crushes multiple particle layers directly onto the wall ($d_{\min}/\Delta x = 0.000$), losing 24–34% of the fluid volume.

**With Akinci (2012) 2-layer static boundary particles** ($8\times 8\times 8 = 512$ fluid particles, $H_{\text{ref}} = 0.400\text{ m}$, `f64`, 180 frames = 3.0 s @ 60 Hz, 6 iters):

| Configuration | Column Height $H$ (ref `0.400 m`) | Interior $\rho$ err (mean / max) | $d_{\min}/\Delta x$ (pairing metric) | Settled KE (J) | Hydrostatic $P(y)$ rel err |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Poly6+Spiky PBF (2 sub) | `0.406 m` | `0.61%` / `3.43%` | `0.310` | `4.30e-01` | `58.8%` |
| CubicSpline PBF (2 sub) | `0.396 m` | `0.55%` / `1.54%` | `0.096` (**paired!**) | `3.40e-02` | `34.1%` |
| **WendlandC2 PBF (2 sub)** | `0.409 m` | `0.64%` / `1.63%` | **`0.728`** | `1.49e-02` | `30.8%` |
| **WendlandC2 XPBD-PBF (2 sub)** | `0.411 m` | `0.51%` / `1.38%` | `0.621` | `1.45e-02` | `30.5%` |
| **WendlandC2 XPBD-PBF (4 sub)** | `0.411 m` | **`0.13%` / `0.37%`** | `0.620` | **`1.03e-02`** | `32.0%` |
| CubicSpline XPBD-PBF (2 sub) | `0.398 m` | `0.46%` / `1.51%` | `0.097` (**paired!**) | `1.80e-02` | `36.4%` |

### 3.3 Critical Finding #2: Wendland C2 Eliminates Pairing Instability & Beats Poly6/Cubic on Speed and Noise

1. **Zero pairing instability:** Cubic Spline collapsed to $d_{\min}/\Delta x = 0.096$ (classic SPH pairing instability) and Poly6+Spiky to $0.310$, whereas **Wendland C2 held $d_{\min}/\Delta x = 0.620\text{–}0.728$** without any artificial $s_{\text{corr}}$ hack (which degraded bulk density error to `34.12%`).
2. **29.7× quieter equilibrium:** Wendland C2 settled to `KE = 1.45e-02 J` (and `1.03e-02 J` at 4 substeps) vs `4.30e-01 J` for Poly6+Spiky.
3. **Fastest kernel:** `3.68 ms/step` vs `3.96 ms/step` (Poly6+Spiky) and `4.75 ms/step` (Cubic Spline, **29% slower** due to branching and $1/r$ division).
4. **Architectural decision:** **Wendland C2 is the default Layer 6 fluid kernel**, with Cubic Spline and Poly6+Spiky available as selectable `FluidKernelKind` options for comparison/testing.

### 3.4 3D Dam-Break Benchmark vs Martin & Moyce (1952)

$8\times 8\times 4$ column ($a = 0.40\text{ m}$, tank $1.60\text{ m}$, Wendland C2, $\Delta t = 1/120\text{ s}$, 4 iters):

| $t\sqrt{g/a}$ | Measured $Z_{98}/a$ | Measured $Z_{\max}/a$ | Martin & Moyce (1952) experimental range |
| :---: | :---: | :---: | :---: |
| `0.54` | `0.980` | `1.016` | ~`1.00–1.05` |
| `1.03` | `1.354` | `1.409` | ~`1.35–1.45` |
| `1.53` | `1.958` | `1.966` | ~`1.85–1.95` |
| `2.02` | `2.573` | `2.594` | ~`2.40–2.55` |
| `2.52` | `3.190` | `3.243` | ~`3.00–3.20` |
| `3.01` | `3.807` | `3.891` | ~`3.60–3.85` |

### 3.5 Spatial Hash CSR vs Morton Z-Order Sorted CSR ($N = 4096$, `f32`, scrambled order)

- **Scrambled Unsorted Spatial Hash CSR:** `15.43 ms/step`
- **Morton Z-order Re-Sort every 4 steps:** `14.50 ms/step` (**1.06× speedup** even with `std/algorithm.sort`; using `universal-radix-sort64-nim` will eliminate the sort overhead and keep `0.00 allocs/step`).

---

## 4. Cartograph Audit & Plan

Searched `.cartograph/library/` (`rg -l -i "fluid|sph|pbf|morton|neighbor|kernel|buoyancy|hydrostatic"`):
- **No fluid, PBF, SPH, or Morton-sort widget exists** in the Cartograph library.
- **Confirmed reusable widgets** (verified signatures in `src/`):
  - `universal-spatial-hash3d-nim` v1.0.0: has `SpatialHash3D[T]` + `rebuild` + `queryPairs`, but PBF needs a **CSR per-particle neighbor list** (`nbrOffsets`, `nbrIndices`) for both fluid–fluid and fluid–boundary queries (rather than materializing a massive `seq[SpatialHashPair]`). We can either extend `universal-spatial-hash3d-nim` (v1.1.0) with a zero-alloc `queryNeighborsCsr` API or keep the CSR grid self-contained inside our new fluid widget.
  - `universal-radix-sort64-nim` v1.0.0: exact fit for zero-alloc Morton Z-order particle sorting (`radixSortByKey`).
  - `universal-fork-join-pool-nim` v1.0.0: exact fit for deterministic parallel Pass A / Pass B / XSPH / neighbor-build dispatch.
  - `universal-fp-state-hash-nim` v1.0.0: exact fit for deterministic fluid state hashing.
- **Planned extraction (Build Slice 14):** `universal-pbf-fluid3d-nim` v1.0.0 — self-contained generic `T: SomeFloat` 3D Wendland-C2 XPBD-PBF fluid kernel + CSR spatial-hash neighbor search + Akinci boundary-mass computation + XSPH viscosity + vorticity confinement.

---

## 5. Open Questions for Cycle 53 (Slot 1)

1. **Hydrostatic Stevin's Law $P(y) = \rho_0 g (H - y)$ accuracy:** Why did `P_err` plateau at `30.5%` in Jacobi XPBD-PBF? Test Neumann boundary pressure mirroring ($\lambda_b = \lambda_i$, Adami et al. 2012) vs $\lambda_b = 0$ and Gauss-Seidel / SOR vs Jacobi convergence so hydrostatic pressure matches $\rho_0 g (H - y)$ to $< 5\%$.
2. **Two-Way Akinci (2012) Fluid–Rigid Coupling & Archimedes Buoyancy:** Derive and prototype the exact momentum- and angular-momentum-conserving two-way impulse between PBF fluid particles and `PhysicsWorld[T]` dynamic rigid bodies (sampled with local-space boundary particles on `skSphere`, `skBox`, `skCapsule`), verifying:
   - Zero-gravity slug impact conserves $\mathbf{P}_{\text{fluid}} + \mathbf{P}_{\text{rigid}}$ and $\mathbf{L}_{\text{fluid}} + \mathbf{L}_{\text{rigid}}$ to machine precision.
   - Archimedes buoyancy: floating bodies ($\rho_b = 0.5\rho_0$) settle at 50% submergence, heavier bodies ($\rho_b = 1.5\rho_0$) sink cleanly.
3. **Vorticity Confinement & Parallel Determinism:** Prototype Macklin & Müller (2013) vorticity confinement ($\boldsymbol{\omega}_i = \sum_j (\mathbf{v}_j - \mathbf{v}_i) \times \nabla W_{ij}$) and verify bitwise-identical `T = 1..8` parallel execution using `ForkJoinPool`.
