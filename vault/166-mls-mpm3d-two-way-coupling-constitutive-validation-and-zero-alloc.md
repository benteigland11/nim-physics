# 166 — 3D MLS-MPM Two-Way Rigid Coupling, Constitutive Validation & Zero-Allocation Hygiene (Cycle 165, Slot 1 — Build Slice 42 Research)

**Date:** 2026-12-24 (UTC) / 2026-12-24 (UTC-6)  
**Cycle:** 165 (Slot 1 — Build Slice 42, Even Creative Physics Exploration Track)  
**Target Build Slice:** Build Slice 42 (Cycle 167, Slot 3)  
**Live Prototype:** `vault/prototypes/cycle165_mls_mpm3d_coupling_and_materials_proto.nim`

---

## 1. Two-Way Rigid-Body ↔ MLS-MPM Coupling Formulation

Building on Hu et al. (2018) and Stomakhin et al. (2013), we couple active Eulerian grid nodes $\mathbf{x}_i$ ($m_i > 0$, post-gravity velocity $\mathbf{v}_i^* = \mathbf{p}_i / m_i + \Delta t\,\mathbf{g}$) two-way with `PhysicsWorld[T]` rigid bodies ($b \in \{\text{dynamic}, \text{kinematic}, \text{static}\}$) using **exact local-frame SDFs** for `skSphere`, rotated `skBox`, and Y-axis rotated `skCapsule` (matching `src/nim_physics/collision/shapes.nim`) plus **sequential Gauss-Seidel Coulomb-friction impulse exchange**.

### 1.1 Exact Momentum-Conserving Grid-Node Impulse Exchange
For an active grid node $i$ penetrating rigid body $b$ ($\phi_b(\mathbf{x}_i) \le 0$, outward unit normal $\mathbf{n}$):
- Lever arm $\mathbf{r} = \mathbf{x}_i - \mathbf{x}_b$, rigid surface velocity $\mathbf{v}_{b,i} = \mathbf{v}_b + \boldsymbol{\omega}_b \times \mathbf{r}$, relative velocity $\mathbf{v}_{\text{rel}} = \mathbf{v}_i^* - \mathbf{v}_{b,i}$, closing speed $v_n = \mathbf{v}_{\text{rel}} \cdot \mathbf{n}$.
- If $v_n < 0$:
  $$w_n = \frac{1}{m_i} + m_b^{-1} + \mathbf{n} \cdot \bigl((\mathbf{I}_b^{-1}(\mathbf{r}\times\mathbf{n})) \times \mathbf{r}\bigr), \qquad j_n = -\frac{(1+e)v_n}{w_n} \ge 0$$
  For tangential slip $\mathbf{v}_t = \mathbf{v}_{\text{rel}} - v_n\mathbf{n}$ with $\mathbf{t} = \mathbf{v}_t / \|\mathbf{v}_t\|$:
  $$w_t = \frac{1}{m_i} + m_b^{-1} + \mathbf{t} \cdot \bigl((\mathbf{I}_b^{-1}(\mathbf{r}\times\mathbf{t})) \times \mathbf{r}\bigr), \qquad j_t = \min\!\left(\frac{\|\mathbf{v}_t\|}{w_t},\; \mu_f j_n\right)$$
  Total impulse $\mathbf{J} = j_n\mathbf{n} - j_t\mathbf{t}$ applied symmetrically:
  $$\mathbf{v}_i \leftarrow \mathbf{v}_i^* + \frac{\mathbf{J}}{m_i}, \qquad \mathbf{v}_b \leftarrow \mathbf{v}_b - m_b^{-1}\mathbf{J}, \qquad \boldsymbol{\omega}_b \leftarrow \boldsymbol{\omega}_b - \mathbf{I}_b^{-1}(\mathbf{r}\times\mathbf{J}).$$
- **Exact Conservation Proof (per node):**
  - Linear momentum: $\Delta\mathbf{P}_{\text{MPM}} + \Delta\mathbf{P}_b = +\mathbf{J} - \mathbf{J} = \mathbf{0}$.
  - Angular momentum about origin: $\mathbf{x}_i \times \mathbf{J} + \mathbf{x}_b \times (-\mathbf{J}) + \mathbf{I}_b(-\mathbf{I}_b^{-1}(\mathbf{r}\times\mathbf{J})) = (\mathbf{x}_b + \mathbf{r})\times\mathbf{J} - \mathbf{x}_b\times\mathbf{J} - \mathbf{r}\times\mathbf{J} = \mathbf{0}$.
- **Multi-Node Stability via Sequential Gauss-Seidel (2 sweeps):** Updating $(\mathbf{v}_b, \boldsymbol{\omega}_b)$ immediately after each contacting active node prevents Jacobi overshoot when a light rigid body ($m_b / m_{\text{MPM}} = 0.1$) contacts dozens of grid nodes simultaneously, while remaining strictly momentum-conserving at every single impulse.

---

## 2. Three Critical Implementation Discoveries Caught by Live Prototyping

1. **Anisotropic Gyroscopic Angular Momentum Trap:** In the first prototype pass, updating rigid body orientation with naive quaternion kinematics ($\dot{\boldsymbol{\omega}} = \mathbf{0}$) conserved $|\Delta\mathbf{L}| = 1.23\times 10^{-14}$ for isotropic `rkSphere`, but leaked $|\Delta\mathbf{L}| = 3.77\times 10^{-2}$ on rotated `rkBox` and $2.71\times 10^{-2}$ on rotated `rkCapsule` because $\mathbf{I}_W = \mathbf{R}\mathbf{I}_{\text{loc}}\mathbf{R}^T$ rotates without updating $\boldsymbol{\omega}$ for Euler's gyroscopic term. Switching to angular-momentum-conserving gyroscopic integration ($\mathbf{L}_b = \mathbf{I}_W\boldsymbol{\omega}$, Lie-group rotation update, $\boldsymbol{\omega} \leftarrow \mathbf{I}_{W,\text{new}}^{-1}\mathbf{L}_b$ — which `PhysicsWorld[T]` already handles via `rotation_dynamics.nim`) cut $|\Delta\mathbf{L}|$ by **12–13 orders of magnitude** to `2.271e-14` (`rkBox`) and `3.063e-15` (`rkCapsule`).
2. **Nim Closure-Allocation Trap in `signedSvd3`:** Under `-d:nimAllocStats`, the first pass showed `6,400` heap allocations over 100 steps (64 particles $\times$ 100 steps = **1 allocation per SVD call**). Root cause: nested `proc swapCols` and `proc applyLeftGivens` inside `signedSvd3` captured local matrices (`B`, `V`, `U`, `colNorm2`), causing Nim's ARC/ORC backend to heap-allocate a closure environment on every call. Converting both nested procs to `template` dropped steady-state allocations to **`(allocCount: 0, deallocCount: 0)`** under both `--mm:arc` and `--mm:orc` in `float64` and `float32`.
3. **End-of-Step Yield Surface Invariant (1 SVD/Step Design):** Projecting $\mathbf{F}$ inside P2G leaves $\mathbf{F}_p^{\text{trial}} = (\mathbf{I} + \Delta t\,\mathbf{C}_p^{n+1})\mathbf{F}_p^n$ unprojected at the end of `step()` (causing `maxYieldExcess = 2.242e-03` on Von Mises when inspected post-step). In Build Slice 42, `MlsMpmSystem[T]` will store a pre-allocated zero-alloc `particleTau: seq[M3[T]]` buffer and run **one** fused `project + computeTau` pass at the end of G2P (plus lazy initialization on step 0 / particle addition), guaranteeing **1 SVD per particle per step** AND exact yield-surface compliance of `p.F` immediately after every `step()`.

---

## 3. Empirical Verification Results (`cycle165_mls_mpm3d_coupling_and_materials_proto.nim`)

Compiled and run with Nim 2.4.4 (`nim c -r -d:release -d:nimAllocStats`) under `--mm:arc` and `--mm:orc` in both `float64` and `float32`:

### 3.1 Two-Way Rigid-Body ↔ MLS-MPM Coupling (Zero-G, 150 steps, $\mu_f = 0.4$)
| Shape / Regime | `float64` $|\Delta\mathbf{P}|$, $|\Delta\mathbf{L}|$ | `float32` $|\Delta\mathbf{P}|$, $|\Delta\mathbf{L}|$ | Kinematics & Energy |
| :--- | :--- | :--- | :--- |
| **Dynamic Sphere** (`rkSphere`) | `1.808e-14`, `2.029e-14` | `2.094e-05`, `3.300e-05` | `|dv|=2.041`, `|w|=4.835`, `KE1/KE0=0.337` |
| **Rotated Box** (`rkBox`, $0.6\text{ rad}$) | `1.957e-14`, `2.271e-14` | `1.956e-05`, `1.928e-05` | `|dv|=1.928`, `|w|=6.009`, `KE1/KE0=0.263` |
| **Rotated Capsule** (`rkCapsule`, $0.7\text{ rad}$) | `9.808e-15`, `3.063e-15` | `1.577e-05`, `1.688e-05` | `|dv|=1.652`, `|w|=10.462`, `KE1/KE0=0.301` |
| **Mass Ratio `0.1`** (light rigid) | `2.310e-14`, `2.712e-14` | `2.003e-05`, `2.496e-05` | `KE1/KE0=0.866`, `vx_b=+2.426` |
| **Mass Ratio `0.5`** | `2.489e-14`, `3.352e-14` | `1.624e-05`, `1.987e-05` | `KE1/KE0=0.567`, `vx_b=+1.526` |
| **Mass Ratio `1.0`** | `1.294e-14`, `1.638e-14` | `1.294e-05`, `1.212e-05` | `KE1/KE0=0.400`, `vx_b=+0.831` |
| **Mass Ratio `10.0`** | `6.571e-14`, `1.166e-13` | `6.316e-05`, `1.000e-04` | `KE1/KE0=0.522`, `vx_b=-0.664` |
| **Mass Ratio `100.0`** (heavy rigid) | `4.553e-13`, `5.089e-13` | `3.663e-04`, `1.100e-03` | `KE1/KE0=0.919`, `vx_b=-0.964` |
| **Gravity Drop & Bed Support** ($2\text{ kg}$ sphere on $0.20\text{ m}$ cushion, $0.30\text{ s}$) | `minY=0.3811 m`, `finalY=0.3895 m`, `finalVy=-0.023 m/s` | `minY=0.3811 m`, `finalY=0.3895 m`, `finalVy=-0.023 m/s` | Zero tunneling; smooth elastic indentation (`1.89 cm`) & settle |

### 3.2 Constitutive Model Validation (Snow, Von Mises, 3D Drucker–Prager Granular Collapse)
- **Snow vs Elastic Ball Wall Impact ($v_0 = -6.0\text{ m/s}$, $N=739$ particles, Stomakhin 2013):**
  - *Elastic:* rebounds at `meanVx = +5.133 m/s`, `Jp = 1.0000`, recovers sphere (`widthX/widthY = 0.998`).
  - *Snow:* splats with weak rebound `meanVx = +0.932 m/s`, plastic compression `minJp = 0.5628` / `meanJp = 0.7977` (exponential hardening up to $\approx 79\times$ at the impact face), permanent flattening (`widthX/widthY = 0.682`). Identical in `f64` and `f32`.
- **Von Mises $J_2$ Ductile Plasticity ($\sigma_y = 2.5\text{ kPa}$, $0.10\text{ m}$ cube):**
  - Low impact (`vDrop = 0.4 m/s`): nearly elastic recovery (`heightY = 0.0963 m`, `meanDetF = 0.9887`).
  - High impact (`vDrop = 4.0 m/s`): permanent ductile flattening to **`heightY = 0.0491 m`** ($51\%$ plastic compression) while preserving volume (`meanDetF = 1.0023`).
- **3D Drucker–Prager Granular Column Collapse ($R_0 = 0.20\text{ m}, H_0 = 0.24\text{ m}, a = 1.20, N = 1970$, $t = 0.45\text{ s}$, $\mu_{\text{floor}} = 0.65$; Lajeunesse et al. 2005 / Klár et al. 2016):**

| Friction Angle $\phi_f$ | `f64` $R_{95}$ (m) | `f64` $(R_{95}-R_0)/R_0$ | `f64` $H_{95}$ (m) | `f64` $\theta_{\text{eff}} = \arctan(H_{95}/R_{95})$ | `f32` $\theta_{\text{eff}}$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$20.0^\circ$** | `0.3244` | `0.622` | `0.1091` | `18.59°` | `18.58°` |
| **$30.0^\circ$** | `0.2877` | `0.439` | `0.1363` | `25.35°` | `25.34°` |
| **$40.0^\circ$** | `0.2506` | `0.253` | `0.1632` | `33.08°` | `33.08°` |

Strictly monotonic decrease in normalized runout (`0.622 -> 0.439 -> 0.253`) and strictly monotonic increase in pile apex height (`0.1091 -> 0.1363 -> 0.1632 m`) and effective slope (`18.59° -> 25.35° -> 33.08°`), with 4-digit `f64`/`f32` agreement and physical flat-top deposit slopes tracking just below $\phi_f$ as reported by Lajeunesse et al. (2005) for $a \approx 1.2$.

### 3.3 Zero-Allocation Steady-State Verification (`-d:nimAllocStats`)
- **`--mm:arc` (`f64` & `f32`, 100 steady-state steps across all 4 materials + rigid coupling):** `(allocCount: 0, deallocCount: 0)`.
- **`--mm:orc` (`f64` & `f32`, 100 steady-state steps across all 4 materials + rigid coupling):** `(allocCount: 0, deallocCount: 0)`.

---

## 4. Cartograph & `PhysicsWorld[T]` Integration Plan

- **Cartograph Widget Extraction (`universal-mls-mpm3d-nim` v1.0.0):**
  - Zero external dependencies, generic `T: SomeFloat`, self-contained `MpmVec3[T]`, `MpmMat3[T]`, `MpmQuat[T]`, `signedSvd3` (zero-alloc template helpers), `MpmMaterial[T]` (4 constitutive models), `MpmGrid[T]` (active-node timestamp grid), `MpmSystem[T]` (fused P2G/G2P, pre-allocated `particleTau`, CFL substep calculation, canonical grid-node rigid-body impulse callback/descriptor).
  - Installed into `cg/universal_mls_mpm3d_nim/` and **live-imported** by thin adapter `src/nim_physics/soft/mls_mpm.nim` (zero shadow duplication; advances Gate 4 ledger to **39 total / 21 live**).
  - Reuses `universal-fp-state-hash-nim` (via `determinism.nim`) for `hashMpmSystem`.
- **`PhysicsWorld[T]` Lockstep Integration:**
  - Add `mpmSystems*: seq[MlsMpmSystem[T]]` + `addMlsMpmSystem*` on `PhysicsWorld[T]` (mirroring `cosseratRods*`).
  - Inside `step()` and `stepParallel()`, step each `MlsMpmSystem[T]` in canonical sequential order (deterministic CFL substepping `nSub = ceil(dt / dtCfl)`) exchanging two-way impulses with active `BodyArena` rigid bodies (`ckConvex` sphere/box/capsule + `ckHeightField` / static bounds) so `step() == stepParallel()` is **bit-exact** by construction.

---

## 5. Checklist for Slot 2 (Cycle 166 — Pre-Flight Spec Freeze)

1. Audit exact `PhysicsWorld[T].step()` & `stepParallel()` substep hooks (`deltaPos`/`deltaRotVec` sync, wake-on-impulse for sleeping rigid bodies, `ckCompound` child support, and `ckHeightField` grid-node SDF coupling).
2. Prototype the 1-SVD-per-step post-G2P `particleTau` buffer directly against `src/nim_physics/dynamics/world.nim` and verify `maxYieldExcess == 0`, `step() == stepParallel()` bit-exact hashes, `--mm:arc == --mm:orc`, and `0` steady-state allocations.
3. Freeze the exact `universal-mls-mpm3d-nim` v1.0.0 API, `src/nim_physics/soft/mls_mpm.nim` wrapper API, `examples/mls_mpm_granular_coupling.nim`, and the 10-gate Build Slice 42 test plan (`tests/test_slice42_mls_mpm3d.nim`).
