# 062 — Hydrodynamic Boundary Viscosity, Surface Tension/Adhesion, Direct Solid–Solid Unification & Large-Scale Morton Scaling

- **Cycle:** 61 (Slot 1 — Research, Synthesis & Vault Building)
- **Date:** 2026-12-18
- **Prototypes:**
  - `vault/prototypes/cycle61_hydro_solid_proto.nim` (Experiments 1–5 across Nim 2.4.4 Release `--mm:arc` & `--mm:orc`, `--threads:on -d:nimAllocStats --passC:"-ffp-contract=off"`)
  - `vault/prototypes/cycle61_verify_proto.nim` (Experiments 3b & 5b targeted verification)

---

## 1. Problem Statement & Scope

Cycle 60 (`061-unified-4paradigm-multiphysics-architecture.md`) proved and verified the unified 4-paradigm pressure coupler (`MultiPhysicsWorld[T]`) via a single tagged dynamic-boundary SoA buffer and additive Schur-complement $S_i$. Four concrete architectural questions remained before freezing the Build Slice 16 pre-flight spec (Cycle 62):

1. **Hydrodynamic Fluid–Solid Boundary Viscosity / Drag:** How should fluid–solid tangential shear drag be formulated across rigid, deformable soft, and Featherstone articulated bodies so that **both linear momentum $\mathbf{P}$ and angular momentum $\mathbf{L}$ are conserved to machine precision**, energy is strictly dissipative (passive), and large viscosity coefficients cannot overshoot?
2. **Surface Tension & Fluid–Solid Adhesion:** How do Akinci, Akinci & Teschner (2013) cohesion $C(r)$, curvature, and fluid–solid adhesion $A(r)$ behave inside XPBD-PBF with respect to droplet sphericity and $(\mathbf{P}, \mathbf{L})$ conservation?
3. **Direct Solid–Solid Contact & Zero-Alloc Articulation RK4:** How do direct Rigid–Articulation 2-way contact impulses (using precomputed Featherstone $K_L$) and Rigid–Soft contact (`soft/coupling.nim`) unify inside `MultiPhysicsWorld[T]`, and can `stepArticulationRk4` eliminate its steady-state heap allocations (`10–20 allocs/step -> 0.00 allocs/step`) while remaining bitwise-identical?
4. **Large-Scale Morton Z-Order Benchmark Methodology ($N = 8,000..32,768$):** What is the real cache-locality speedup of 3D Morton Z-order sorting at L2/L3-exceeding particle counts, and what benchmark protocol avoids lattice-order false negatives?

---

## 2. Literature Synthesis & Mathematical Foundations

### 2.1 Citations
- **Akinci, Ihmsen, Akinci, Solenthaler & Teschner (2012)**, *"Versatile Rigid-Fluid Coupling for Incompressible SPH,"* ACM TOG (SIGGRAPH 2012), 31(4), Article 62 — §4.2 Eq. (10)–(13) Monaghan-style radial boundary friction between fluid particles and Akinci $\psi_b$ boundary particles.
- **Cleary (1998)**, *"Modelling Confined Multi-Material Heat and Mass Flows Using SPH,"* Applied Mathematical Modelling, 22(12), 981–993 & **Monaghan (2005)**, *"Smoothed Particle Hydrodynamics,"* Rep. Prog. Phys., 68(8), 1703–1759 — proof that central radial SPH viscosity $\propto \frac{(\mathbf{v}_{ib}\cdot\mathbf{x}_{ib})\nabla W_{ib}}{r^2 + \epsilon h^2}$ integrates in 3D to $\frac{1}{5}\nabla^2 \mathbf{v} + \frac{2}{5}\nabla(\nabla\cdot\mathbf{v})$, yielding genuine Navier–Stokes tangential shear viscosity (with $2(d+2)=10$ geometric factor in 3D) while remaining strictly radial.
- **Akinci, Akinci & Teschner (2013)**, *"Versatile Surface Tension and Adhesion for SPH Fluids,"* ACM TOG (SIGGRAPH Asia 2013), 32(6), Article 182 — spline cohesion kernel $C(r)$ (Eq. 1), surface-normal curvature force (Eq. 4), and fluid–solid adhesion kernel $A(r)$ (Eq. 7).
- **Featherstone (2008)**, *Rigid Body Dynamics Algorithms*, Springer — operational-space inverse inertia $K_L$ for exact multi-body impulse-based contact resolution.

### 2.2 Angular-Momentum Conservation Theorem for Fluid–Solid Viscosity
Consider any pairwise impulse $+\mathbf{J}_{ib}$ applied to fluid particle $i$ at $\mathbf{x}_i$ and $-\mathbf{J}_{ib}$ applied to boundary sample $b$ at $\mathbf{x}_b$ (for soft bodies, distributed barycentrically as $-\beta_k \mathbf{J}_{ib}$ to triangle vertices $\mathbf{x}_{v_k}$ with $\sum_{k=0}^2 \beta_k \mathbf{x}_{v_k} = \mathbf{x}_b$). The total angular momentum change is:
$$\Delta \mathbf{L} = \mathbf{x}_i \times \mathbf{J}_{ib} + \mathbf{x}_b \times (-\mathbf{J}_{ib}) = (\mathbf{x}_i - \mathbf{x}_b) \times \mathbf{J}_{ib} = \mathbf{x}_{ib} \times \mathbf{J}_{ib}.$$

**Consequence:**
- Any **central** pairwise impulse ($\mathbf{J}_{ib} \parallel \mathbf{x}_{ib}$) satisfies $\Delta \mathbf{L} = \mathbf{0}$ **identically across all 4 paradigms** (including point-mass soft bodies, which have no rotational DOFs to absorb a non-central couple).
- Any **non-central** tangential drag ($\mathbf{J}_{ib} \propto -(\mathbf{v}_i - \mathbf{v}_b) W(r)$) conserves $\mathbf{P}$ but injects a spurious torque $\mathbf{x}_{ib} \times \mathbf{J}_{ib} \ne \mathbf{0}$.
- Using the **full symmetric Monaghan–Cleary central boundary viscosity** (retaining both approaching $\mathbf{v}_{ib}\cdot\mathbf{x}_{ib} < 0$ and receding $\mathbf{v}_{ib}\cdot\mathbf{x}_{ib} > 0$ terms):
  $$\mathbf{J}_{ib}^{\text{visc}} = \Delta t \, \nu_b \, m_i \psi_b \, \frac{2h}{\rho_i + \rho_0} \, \frac{\mathbf{v}_{ib} \cdot \mathbf{x}_{ib}}{\|\mathbf{x}_{ib}\|^2 + 0.01 h^2} \, \nabla W(\mathbf{x}_{ib}),$$
  where $\nabla W(\mathbf{x}_{ib}) = -\frac{|W'(r)|}{r}\mathbf{x}_{ib}$ gives $\mathbf{J}_{ib} \cdot \mathbf{v}_{ib} = -c\,(\mathbf{v}_{ib} \cdot \mathbf{x}_{ib})^2 \le 0$ **unconditionally** (strictly passive). Clamping $\|\mathbf{J}_{ib}\| \le |\mathbf{v}_{ib}\cdot\hat{\mathbf{e}}_{ib}| / (w_i + w_b^{\text{eff}})$ guarantees zero relative-velocity overshoot even at extreme $\nu_b$.

---

## 3. Empirical Results (Nim 2.4.4, Release ARC & ORC, `float64` / `float32`)

### 3.1 Experiment 1 — Boundary Viscosity Conservation & Tangential Shear (`float64`)
A 64-particle fluid slab moving tangentially at $\mathbf{v} = (1.5, 0, 0.2)\,\text{m/s}$ sheared past a dynamic rigid sphere (below), a deformable tet soft cube (beside), and a floating-base 2-link articulation (above) in zero gravity ($\nu_b = 2.0$, $\Delta t = 0.004\,\text{s}$):

| Formulation | $|\Delta \mathbf{P}|$ | $|\Delta \mathbf{L}|$ | $\Delta \text{KE}$ | Passive? | Rigid $v_x$ / $\omega_z$ | Soft $P_x$ | Art $P_x$ |
|---|---:|---:|---:|:---:|---|---:|---:|
| **Central (Akinci 2012 / Monaghan–Cleary)** | `5.617e-15` | **`4.453e-16`** | `-6.932e-01` | **Yes** | `+0.00109` / `-0.02020` | `+0.18323` | `+0.41699` |
| Non-Central (XSPH tangential drag) | `5.773e-15` | `1.671e-04` | `-2.435e-02` | Yes | `+0.00008` / `-0.00142` | `+0.00695` | `+0.00897` |

- **Key Finding:** Central Monaghan–Cleary viscosity achieves **12 orders of magnitude better angular momentum conservation** (`4.453e-16` vs `1.671e-04`) across all four paradigms simultaneously while generating strong tangential shear drag and rigid spin ($\omega_z = -0.02020\,\text{rad/s}$). Results are **bitwise-identical** between ARC and ORC.

### 3.2 Experiment 2 — Akinci (2013) Surface Tension & Fluid–Solid Adhesion (`float64`)
216-particle zero-gravity fluid cube ($6\times 6\times 6$, $\gamma = 0.8$, 80 steps, $\Delta t = 0.004\,\text{s}$) + zero-gravity fluid–rigid plate adhesion ($\beta = 1.0$):

| Mode | Initial $r_{\max}/\bar{r}$ | Final $r_{\max}/\bar{r}$ | $r_{\max}$ (m) | $|\Delta \mathbf{P}|$ | $|\Delta \mathbf{L}|$ |
|---|---:|---:|---|---:|---:|
| **Pure Cohesion $C(r)$** | `1.5199` | **`1.2433`** | `0.2165 -> 0.1718` | `1.121e-13` | **`3.334e-15`** |
| Cohesion + Curvature | `1.5199` | `1.2393` | `0.2165 -> 0.1704` | `3.104e-13` | `1.874e-13` |
| **Fluid–Rigid Adhesion $A(r)$** | — | — | plate $v_y = +0.005999$ | **`3.480e-18`** | **`5.424e-20`** |

- **Design Decision:** Expose `surfaceTensionGamma: T = T(0)` (opt-in, using Akinci 2013 $C(r)$ + optional `useSurfaceCurvature: bool = true`) and `adhesionBeta: T = T(0)` (opt-in, Akinci 2013 $A(r)$). Both are zero-cost when `0` and preserve Slice 14/15 golden hashes.

### 3.3 Experiment 3 & 3b — Direct Rigid–Articulation 2-Way Contact (`float64`)
Dynamic rigid sphere ($m = 2\,\text{kg}$, $\mathbf{v} = (-3.0, 0.5, 0)\,\text{m/s}$) striking link 1 of a floating-base 2-link revolute articulation at an off-center point ($y_{\text{contact}} = 0.03\,\text{m}$, target restitution $e = 0.75$):

| Friction $\mu$ | $|\Delta \mathbf{P}|$ | $|\Delta \mathbf{L}|$ | Target $e$ | Measured $e$ | Error | Passive? |
|---:|---:|---:|---:|---:|---:|:---:|
| `0.0` | `2.220e-16` | `0.000e+00` | `0.750000` | **`0.750000000000`** | **`0.000e+00`** | **Yes** |
| `0.3` | `2.220e-16` | `0.000e+00` | `0.750000` | `0.574484879131` | `1.755e-01`* | **Yes** |

*Trap Caught & Explained:* With off-center Coulomb friction ($\mu = 0.3$) applied sequentially after the normal impulse, the tangential impulse along $-Y$ couples back into the normal direction via the off-diagonal operational-space inertia block $K_{nt} = \mathbf{w}_n^\top K_L \mathbf{w}_t + (\mathbf{r}\times\mathbf{n})^\top \mathbf{I}_r^{-1} (\mathbf{r}\times\mathbf{t})$. When $\mu = 0$, the exact Featherstone $K_L$ denominator reproduces the analytical restitution to **0.000e+00 (16 digits)**. For resting/sliding multi-contact rigid–articulation scenes, running 2–4 sequential-impulse PGS iterations (clamping accumulated normal impulse $J_n \ge 0$ and Coulomb cone $|J_t| \le \mu J_n$) resolves $K_{nt}$ coupling cleanly.

### 3.4 Experiment 4 — Zero-Alloc `ArtRk4Scratch[T]` (`float64`, ARC & ORC)
Floating-base 3-link articulation (fixed root + revolute + spherical), 100 steps at $\Delta t = 1/240\,\text{s}$:
- `stepArticulationRk4`: **`10.00 allocs/step`** (2 seqs for `s0` + 4 stages $\times$ 2 seqs for `qDot, ddq`)
- `stepArticulationRk4ZeroAlloc(art, gravity, dt, scratch)`: **`0.00 allocs/step`** (ARC & ORC)
- Max state difference vs reference: **`0.000e+00` (`bitwiseExact = true`)**!

### 3.5 Experiment 5 & 5b — Large-Scale Morton Z-Order Cache-Locality Benchmark (`float32`, ARC)
- **Methodology Trap Caught (Exp 5 vs Exp 5b):** Benchmarking Morton Z-order on a freshly-constructed `addFluidBox` lattice after only 6–8 warmup frames produces a **false negative** (`168.53 ms` unordered vs `232.17 ms` at `morton=8` for $N=32,768$), because `addFluidBox` starts in already-sorted $(x,y,z)$ lattice order, so `morton=8` pays radix-sort + permute overhead twice in 12 frames for zero locality improvement.
- **True Turbulent / Mixed-Order Results (Exp 5b, deterministic Fisher-Yates shuffled initial state, `mortonSortInterval = 16`, `0.00 allocs/step` everywhere):**

| Particles $N$ | Mode | Serial Median (ms) | Morton Serial Speedup | `T=8` Median (ms) | Morton `T=8` Speedup | `T=8` Parallel Scaling |
|---:|---|---:|---:|---:|---:|---:|
| `8,000` | `morton=0` (mixed) | `68.53` | — | `8.44` | — | `8.12×` |
| `8,000` | `morton=16` (Z-order) | **`58.46`** | **`1.17×`** | **`8.13`** | `1.04×` | `7.19×` |
| `16,128` | `morton=0` (mixed) | `117.59` | — | `18.49` | — | `6.36×` |
| `16,128` | `morton=16` (Z-order) | **`96.48`** | **`1.22×`** | **`14.00`** | **`1.32×`** | `6.89×` |
| `32,768` | `morton=0` (mixed) | `223.09` | — | `46.51` | — | `4.80×` |
| `32,768` | `morton=16` (Z-order) | **`198.69`** | `1.12×` | **`28.79`** | **`1.62×`** | **`6.90×`** |

- **Key Finding:** At $N = 32,768$ with 8 threads, Morton Z-order (`interval = 16`) delivers a **`1.62×` wall-clock speedup** (`46.51 -> 28.79 ms`) and rescues multi-core scaling from `4.80×` back to **`6.90×`** by eliminating L3 cache-line thrashing across cores. Recommended default for large-scale turbulent fluids ($N \ge 16,000$): `mortonSortInterval = 16`.

---

## 4. Cartograph Audit (Cycle 61)

- **Departments checked (`.cartograph/departments/`):** Only `woodworking`; no physics/fluid department exists.
- **Library searched (`.cartograph/library/`):** `rg -l -i "viscosity|surface.tension|adhesion|cohesion|multiphysics|boundary.friction"` matched only `universal-pbf-fluid3d-nim` (which currently has XSPH fluid–fluid viscosity and vorticity confinement, but no Akinci 2012 central boundary viscosity or Akinci 2013 cohesion/adhesion kernels).
- **Planned Slice 16 Cartograph Reuse & Upgrades:**
  - **Reuse:** `universal-pbf-fluid3d-nim` v1.1.0, `universal-fluid-coupling3d-nim` v1.0.0, `universal-featherstone-aba-nim` v1.0.0, `universal-fork-join-pool-nim` v1.2.0, `universal-fp-state-hash-nim` v1.0.0, `universal-bench-stats-nim` v1.0.0.
  - **Upgrade / Extract in Slice 16 (Cycle 63):**
    1. Upgrade `universal-featherstone-aba-nim` to v1.1.0 with zero-alloc `ArtRk4Scratch[T]` + `stepArticulationRk4ZeroAlloc`.
    2. Upgrade `universal-fluid-coupling3d-nim` to v1.1.0 (or extract `universal-multiphysics-boundary3d-nim` v1.0.0) with Akinci 2012 Monaghan–Cleary central boundary viscosity, Akinci 2013 `evalCohesionC` / `evalAdhesionA`, and unified tagged dynamic-boundary reducer.

---

## 5. Next Steps (Cycle 62 — Slot 2: Build Slice 16 Pre-Flight Spec)
1. Freeze exact public APIs for:
   - `src/nim_physics/dynamics/articulation.nim`: `ArtRk4Scratch[T]` + `stepArticulationRk4ZeroAlloc`
   - `src/nim_physics/fluid/kernels.nim`: `evalCohesionC`, `evalAdhesionA`
   - `src/nim_physics/fluid/multiphysics_world.nim`: `MultiPhysicsWorld[T]`, unified 4-paradigm tagged boundary SoA + additive Schur-complement $S_i$, Akinci 2012 central boundary viscosity, Akinci 2013 surface tension & adhesion, direct Rigid–Soft + Rigid–Articulation 2-way contact, and `step` / `stepParallel`
   - `benchmarks/bench_suite.nim`: `pbf_morton_mixed_16k` / `32k` large-scale cache-locality benchmark (`morton=0` vs `morton=16`)
2. Freeze Build Slice 16 numerical verification gates (`MPW-1..8`, `HYD-1..4`, `RK4-Z1`) and run a pre-flight compilation/invariant verification prototype before Cycle 63 (Slot 3).
