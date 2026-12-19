# 069 — Multiphase / Variable-Density XPBD-PBF & Deterministic CFL Adaptive Substepping

**Cycle:** 68 (Slot 0 — Research & Synthesis for Build Slice 18)
**Date:** 2026-12-19
**Prototypes:**
- `vault/prototypes/cycle68_multiphase_cfl_proto.nim`
- `vault/prototypes/cycle68_multiphase_cfl_part2.nim`

---

## 1. Motivation & Problem Statement

Build Slice 17 delivered a 2.40–2.51× faster single-phase `PbfFluidSystem[T]` (`ContigSlab` + fused $r$-cancelled Wendland C2 `Simd4`) and 6/6 pairwise couplings in `MultiPhysicsCoupler[T]`. Two foundational fluid capabilities remain missing for general-purpose scientific and game physics:

1. **Multiphase / Variable-Density Fluids:** Simulating immiscible or miscible liquid phases with different rest densities ($\rho_{0,p}$), viscosities ($c_{\text{xsph},p}$), and inter-phase cohesion/surface-tension ($\gamma_{p,q}$) — e.g. oil-on-water buoyancy, Rayleigh–Taylor turnover, heavy/light liquid stratification up to 10:1–50:1 density ratios — while preserving exact linear momentum conservation, zero-allocation stepping, and `Simd4` throughput.
2. **Deterministic CFL Adaptive Substepping:** Fixed `substeps = 2` fails catastrophically on high-velocity impacts or jets ($v \Delta t_{\text{sub}} > H$ tunnels right through static walls), while conservatively cranking fixed `substeps` wastes CPU on calm frames. We need a **100% bitwise-deterministic** (`serial == T=1..8`) Courant–Friedrichs–Lewy (CFL) adaptive substepper that integrates cleanly with both standalone `PbfFluidSystem[T]` and `MultiPhysicsCoupler[T]`.

---

## 2. Literature Synthesis & Mathematical Formulation

### 2.1 Why Naive Mass-Summation PBF Fails at Density Interfaces

In single-phase PBF (Macklin & Müller 2013), density is estimated via mass summation $\rho_i = \sum_j m_j W_{ij}$. At a sharp interface between a light phase ($\rho_{0,A}, m_A = \rho_{0,A} V_0$) and a heavy phase ($\rho_{0,B} \gg \rho_{0,A}, m_B = \rho_{0,B} V_0$), a light particle $i$ at exact equilibrium spacing $\Delta x$ sums heavy neighbor masses $m_B$, yielding $\rho_i \gg \rho_{0,A}$ and a massive spurious repulsive constraint violation $C_i = \rho_i/\rho_{0,i} - 1 \gg 0$ (Solenthaler & Pajarola, *Density Contrast SPH Interfaces*, ACM SIGGRAPH/Eurographics SCA 2008; Hu & Adams, *An incompressible multi-phase SPH method*, J. Comput. Phys. 227(1):264–278, 2007).

### 2.2 Volume-Fraction (Number-Density) Variational XPBD-PBF

Following Hu & Adams (2007) and Solenthaler & Pajarola (2008), we replace mass-weighted density with the **dimensionless volume fraction** $\phi_i$ using per-particle rest volume $V_{0,j} = m_j / \rho_{0,j}$ (for uniform spacing $\Delta x$, $V_{0,j} = V_0 = \Delta x^3$) and phase-independent static boundary volume $V_b = \psi_b / \rho_{0,\text{ref}} = 1 / \sum_l W_{bl}$:

$$\phi_i(\mathbf{x}) = \sum_{j \in \mathcal{F}} V_{0,j} W(\|\mathbf{x}_i - \mathbf{x}_j\|, H) + \sum_{b \in \mathcal{B}} V_b W(\|\mathbf{x}_i - \mathbf{x}_b\|, H)$$

$$C_i(\mathbf{x}) = \max\bigl(0,\; \phi_i(\mathbf{x}) - 1\bigr)$$

Key properties:
- **Zero spurious interface discontinuity:** At uniform spacing $\Delta x$, $\phi_i$ depends only on geometry and $V_{0,j}$, not on $\rho_{0,j}$ — completely eliminating the Solenthaler–Pajarola density-contrast pressure spike even at 50:1 density ratios.
- **Exact reduction to single-phase PBF:** When all particles share $\rho_0$ and $V_0 = m/\rho_0$, $C_i = \rho_i/\rho_0 - 1$ is algebraically identical to existing Slice 14–17 PBF.
- **Phase-independent Akinci boundaries:** Static boundary volume $V_b = \psi_b / \rho_{0,\text{ref}}$ never needs per-phase recomputation.
- **Variational XPBD inverse-mass weighting ($w_k = 1/m_k$):**
  $$\nabla_{\mathbf{x}_i} C_i = \sum_{j \ne i} V_{0,j} \nabla_{\mathbf{x}_i} W_{ij} + \sum_b V_b \nabla_{\mathbf{x}_i} W_{ib}, \qquad \nabla_{\mathbf{x}_j} C_i = -V_{0,j} \nabla_{\mathbf{x}_i} W_{ij}$$
  $$S_i = w_i \|\nabla_{\mathbf{x}_i} C_i\|^2 + \sum_{j \ne i} w_j \|\nabla_{\mathbf{x}_j} C_i\|^2 + \tilde{\alpha}_i + \varepsilon, \qquad \Delta \lambda_i = \min(0, \lambda_i - (C_i + \tilde{\alpha}_i \lambda_i)/S_i) - \lambda_i$$
  $$\Delta \mathbf{x}_i = \omega\, w_i \left[ \Delta \lambda_i \sum_b V_b \nabla_{\mathbf{x}_i} W_{ib} + \sum_{j \ne i} (\Delta \lambda_i V_{0,j} + \Delta \lambda_j V_{0,i}) \nabla_{\mathbf{x}_i} W_{ij} \right]$$
  Since $\nabla_{\mathbf{x}_j} W_{ji} = -\nabla_{\mathbf{x}_i} W_{ij}$, the pairwise momentum exchange $\mathbf{J}_{i \leftarrow j} = m_i \Delta \mathbf{x}_{i \leftarrow j} = (\Delta \lambda_i V_{0,j} + \Delta \lambda_j V_{0,i}) \nabla_{\mathbf{x}_i} W_{ij} = -\mathbf{J}_{j \leftarrow i}$ is **strictly antisymmetric**, guaranteeing exact linear momentum conservation at arbitrary density ratios AND emergent Archimedes buoyancy ($a_{\text{net}} = (\rho_H/\rho_L - 1) g$).

### 2.3 Momentum-Conserving Multiphase XSPH & Inter-Phase Cohesion

Naive single-phase XSPH ($\Delta \mathbf{v}_i = c_i \sum_j V_{0,j} (\mathbf{v}_j - \mathbf{v}_i) W_{ij}$) violates linear momentum conservation whenever $m_i \ne m_j$ or $c_i \ne c_j$ (measured **54.2% momentum error** at 10:1 density ratio!). Using Cleary (1998) harmonic-mean pairwise viscosity $c_{ij} = \frac{2 c_i c_j}{c_i + c_j}$ and symmetric reduced-mass weighting:

$$\Delta \mathbf{v}_i = \sum_j c_{ij} \frac{2 m_j}{m_i + m_j} V_{ij} (\mathbf{v}_j - \mathbf{v}_i) W_{ij}, \qquad V_{ij} = \frac{V_{0,i} + V_{0,j}}{2}$$

gives $m_i \Delta \mathbf{v}_{i \leftarrow j} = -m_j \Delta \mathbf{v}_{j \leftarrow i}$ (exact linear momentum conservation), bounds the mass factor $\frac{2 m_j}{m_i + m_j} \in (0, 2)$ even at 1000:1 density ratio, and reduces identically to single-phase XSPH when $m_i = m_j, c_i = c_j$.

For immiscible phase separation and surface tension, pairwise central Akinci (2013) cohesion using our existing `evalCohesionC(r, h)` with symmetric phase matrix $\gamma_{p,q} = \gamma_{q,p}$ ($\gamma_{p,p} > \gamma_{p,q}$):
$$\mathbf{F}_{i \leftarrow j} = -\gamma_{p_i, p_j}\, m_i m_j\, C(r_{ij}, H)\, \hat{\mathbf{r}}_{ij}$$
is strictly central and antisymmetric, conserving linear momentum to machine epsilon.

### 2.4 Deterministic CFL Adaptive Substepping

Following Ihmsen et al. (*SPH Fluids in Computer Graphics*, Eurographics STAR 2014):
$$\Delta t_{\text{CFL}} = \lambda_{\text{CFL}} \frac{\Delta x}{\max\bigl(v_{\max},\; \sqrt{\Delta x\, \|\mathbf{g}\|},\; \varepsilon\bigr)}, \qquad \lambda_{\text{CFL}} \in [0.40, 0.50]$$

Because IEEE-754 `max` over non-NaN non-negative squared speeds $v_i^2 \ge 0$ is **strictly associative and commutative**, parallel reduction of `maxV2` across worker chunks is **100% bitwise-identical** across `serial == T=1, 2, 4, 8`.
- **Design A (Frame-Level Integer Substeps):** $n_{\text{sub}} = \text{clamp}(\lceil \Delta t_{\text{frame}} / \Delta t_{\text{CFL}} \rceil, n_{\min}, n_{\max})$, running $n_{\text{sub}}$ uniform substeps of $\Delta t_{\text{sub}} = \Delta t_{\text{frame}} / n_{\text{sub}}$. Zero frame-time drift and trivial lock-step synchronization with `MultiPhysicsCoupler[T]`.
- **Design B (Mid-Frame Dynamic `tRem` Stepping):** Recomputes $\Delta t_{\text{CFL}}$ before each substep within `tRem`. Reacts immediately to mid-frame impulses (e.g., sudden solid impact into quiescent fluid) with identical containment.

---

## 3. Empirical Verification (Nim 2.4.4, Release ARC, `-ffp-contract=off`)

### Experiment 1 — Zero-g & Hydrostatic Interface Equilibrium (2:1, 5:1, 10:1, 50:1)

6×8×6 3D fluid block (`dx = 0.05 m`, `H = 2.1*dx`, Wendland C2, 30 substeps at `dt = 1/120 s`, 6 Jacobi iters, $\omega = 0.50$):

| Density Ratio | Naive Mass PBF `max|v|` (f64) | VolFrac XPBD-PBF `max|v|` (f64) | Improvement |
| --- | --- | --- | --- |
| 1:1 (single-phase baseline) | `0.2080 m/s` | `0.2080 m/s` | 1.00× (free-surface lattice sum) |
| 2:1 | `0.6579 m/s` | `0.2232 m/s` | **2.95×** |
| 5:1 | `1.5702 m/s` | `0.2775 m/s` | **5.66×** |
| 10:1 | `2.3769 m/s` | `0.3200 m/s` | **7.43×** |
| 50:1 | `3.5116 m/s` | `0.3721 m/s` | **9.44×** |

- `float32` matches `float64` to 4+ significant digits across all ratios, and Jacobi $\omega = 0.50$ remains unconditionally stable even at **50:1** density contrast because $S_i$ self-normalizes by $w_j = 1/m_j$.
- **Hydrostatic 2:1 tank (1.0 s under $g = -9.81\text{ m/s}^2$):** settles cleanly with `KE = 0.107 J`, `maxC = 5.07e-3`, `yCOM_H = 0.0715 m < yCOM_L = 0.2147 m`.

### Experiment 2 — 10:1 Off-Center Droplet Collision Momentum Conservation

Two 3×3×3 droplets ($\rho_L = 500, c_L = 0.01$ vs $\rho_H = 5000, c_H = 0.08$, 10:1 ratio) colliding off-center in zero-g for 60 substeps:

| Mode | `|dP|` (f64) | Relative `|dP|/|P0|` (f64) | `|dL|` (f64) | `|dP|` (f32) |
| --- | --- | --- | --- | --- |
| VolFrac PBF only | `1.601e-14` | `3.00e-15` | `6.003e-03` | — |
| VolFrac + Cohesion/Immisc | `3.290e-14` | `6.17e-15` | `1.389e-02` | — |
| VolFrac + MomXSPH | `3.115e-14` | `5.84e-15` | `1.883e-03` | — |
| **VolFrac + MomXSPH + Cohesion** | **`3.251e-14`** | **`6.09e-15`** | `1.252e-02` | **`8.875e-06`** |
| VolFrac + Naive XSPH | `2.892e+00` | **`54.19%`** | `1.914e-01` | `2.892e+00` |

**Key PBD/XPBD Insight:** Linear momentum $\mathbf{P}$ is conserved to exact machine epsilon (`~3e-14` f64, `~9e-6` f32 — **9×10¹³×** better than naive XSPH). Angular momentum $\mathbf{L}$ exhibits bounded $O(\Delta t)$ lever-arm drift (`~2e-3..1.3e-2`) even for pure central VolFrac PBF because position shifts $\mathbf{x}_i^{(k+1)} = \mathbf{x}_i^{(k)} + \Delta \mathbf{x}_i$ alter $\mathbf{x}_i \times m_i \mathbf{v}_i^n$ by $\Delta \mathbf{x}_i \times m_i \mathbf{v}_i^n$ across PBF iterations (standard PBD property).

### Experiment 3 — Rayleigh–Taylor Turnover & Oil-in-Water Buoyancy

- **Rayleigh–Taylor 2:1 (heavy on top of light, 1.5 s):**
  - `f64`: $t=0$ (`yH = 0.3000 > yL = 0.1000 m`) $\rightarrow$ $t=1.5\text{ s}$ (`yH = 0.0997 < yL = 0.2071 m`, `inverted = true`).
  - `f32`: `yH = 0.0980 < yL = 0.2092 m`, `inverted = true`.
- **Submerged Oil Blob (500 kg/m³) in Water (1000 kg/m³), 1.25 s:**
  - `f64`: $t=0$ (`yOil = 0.1000 < yWat = 0.2029 m`) $\rightarrow$ $t=1.25\text{ s}$ (`yOil = 0.2685 > yWat = 0.1472 m`, `rose = true`).
  - `f32`: `yOil = 0.2756 > yWat = 0.1468 m`, `rose = true`.

### Experiment 4 — Deterministic CFL Adaptive Substepping (15 m/s Wall-Impact Jet)

3×3×3 fluid slug fired at `+15.0 m/s` toward static wall (`dx = 0.05 m`, `dtFrame = 1/60 s`, `cflFactor = 0.45`, `minSub = 1, maxSub = 16`, 10 frames):

| Policy | Escaped Particles (f64 / f32) | Total Substeps (10 frames) | Bitwise `T=1 == T=4 == T=8` |
| --- | --- | --- | --- |
| Fixed `substeps = 2` | **27 / 27 (100% tunneled!)** | 20 | — |
| **Design A (Frame-Level Integer)** | **0 / 27** | 102 | **EXACT** (`c50e9b736933a8fe` f64, `6bc229a0b95efadb` f32) |
| **Design B (Mid-Frame `tRem`)** | **0 / 27** | 101 | Deterministic |

### Experiment 5 — Multiphase `Simd4` Pass A + Pass B Throughput (`N = 16,384`, 6 Iters)

Uniform-spacing multiphase `Simd4` only adds one 4-wide gather `set4(invM[j0..j3])` in Pass A (zero extra gathers in Pass B):

| Precision & ISA | `T = 1` (6× Pass A+B) | `T = 8` (6× Pass A+B) | Scaling | Bitwise Hash (`T=1 == T=8`, `SSE2 == AVX2`) |
| --- | --- | --- | --- | --- |
| `float32` (SSE2) | `15.001 ms` | **`2.913 ms`** | **5.15×** | **EXACT** (`bcfa610dfca49c11`) |
| `float64` (portable4) | `33.303 ms` | `6.283 ms` | 5.30× | **EXACT** (`7d4836e3f263eaed`) |
| `float64` (`-d:useAvx2`) | `16.324 ms` | **`2.269 ms`** | **7.19×** | **EXACT** (`7d4836e3f263eaed`) |

---

## 4. Cartograph Registry Audit & Widget Plan

- **Linked & Searched:** Confirmed `.cartograph/departments` and `.cartograph/library` symlinks; searched all `widget.json` files for `fluid|pbf|sph|multiphase|cfl|viscosity|timestep|adaptive`.
- **Existing Widgets Found:**
  - `universal-pbf-fluid3d-nim` (`v1.2.0`): single-phase XPBD-PBF + `ContigSlab` + portable 4-wide Wendland C2. **Upgrade candidate (`v1.3.0`)** for Slice 18: add optional multiphase `FluidPhaseDef[T]` + volume-fraction XPBD-PBF + momentum-conserving multiphase XSPH + deterministic CFL adaptive substepping (with zero overhead when single-phase).
  - `universal-fluid-coupling3d-nim` (`v1.1.0`): Akinci deformable surface sampler & momentum-conserving reaction reducer. Reused as-is; compatible with multiphase fluid via per-particle `invMass[i]`.
  - `universal-simd4-nim`, `universal-morton3d-nim`, `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`: all reused directly.
- **No existing multiphase or CFL-adaptive Nim widget** exists in `.cartograph/library/`.

---

## 5. Next Steps (Cycle 69 — Slot 1 Research)

1. Research **Candidate 1** (`ContigSlab + Simd4` extension inside `MultiPhysicsCoupler[T]` for coupled fluid–solid Pass A/B) and how **Multiphase PBF + Deterministic CFL** compose with `MultiPhysicsCoupler[T]` (e.g., submerged rigid/soft/articulated bodies crossing an oil–water density interface, and unified CFL substepping across all 4 paradigms!).
2. Benchmark `0.00 allocs/step` under `-d:nimAllocStats` for multiphase `Morton` sorting (permuting `phaseId`, `mass`, `invMass` alongside `pos`, `vel`, `particleIds`) and verify Design A vs Design B CFL under mid-frame rigid-body impact into quiescent fluid.
