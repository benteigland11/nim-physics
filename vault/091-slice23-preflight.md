# 091 — Build Slice 23 Pre-Flight Spec Freeze: Triple-Line Wetting (TL-CSS), Heterogeneous Thermal Walls & Deformable/Articulated Porous Drag

**Cycle:** 90 (Slot 2 — Pre-Flight Spec Freeze)  
**Target Build:** Cycle 91 (Slot 3 — Build Slice 23)  
**Sources:** `vault/089-wetting-contact-angle-triple-line-css.md`, `vault/090-heterogeneous-thermal-walls-and-deformable-porous-drag.md`, live audit of `src/nim_physics/fluid/{kernels,rheology,pbf_solver}.nim` & `src/nim_physics/world/multiphysics_world.nim`, and end-to-end pre-flight prototype `vault/prototypes/cycle90_slice23_preflight_proto.nim`.

---

## 1. Live Codebase Audit & Integration Traps Caught

Auditing the live Build Slice 22 codebase and executing the combined pre-flight prototype directly against `nim_physics` caught **12 concrete integration traps** before Cycle 91 coding starts:

1. **CRITICAL — 4× Calibration Correction on $\Xi_{w,\text{TL}}$ (`0.212020 -> 0.848080`):**
   - `vault/prototypes/cycle88_wetting_contact_angle_proto.nim` line 62 had a factor-of-2 typo in Wendland C2 `cGradW` (`-210 / (2 * PI * h^5)` instead of live `src/nim_physics/fluid/kernels.nim` line 46's exact `-210 / (PI * h^5)`).
   - Because `TL-CSS` uses the product $\delta_{\text{surf}} \cdot \mathbf{t}_{\text{raw}} \propto |\nabla 1_i| \cdot |\mathbf{g}_{w,i}|$, both gradients were $0.5\times$ in Cycle 88, making $\Xi_{w,\text{TL}} = 0.212020$ **4× too small** on live `kernels.nim`.
   - Correcting to **$\Xi_{w,\text{TL}} = 0.848080$** ($= 4 \times 0.212020$) immediately restored **`maxRelErr = 0.877%`** across $30^\circ..150^\circ$ for both single-phase and multi-phase (1:1 & 5:1) on live `PbfFluidSystem`.
   - Independently verified Note 090's wall-flux constants against live `kernels.nim`: **$\Xi_{w,\text{flux}} = 0.491153$** (directed) and **$\Xi_{w,\text{flux,iso}} = 0.592824$** (isotropic) match live `kernels.nim` at $h = 2.0\,\Delta x$ to all 6 decimal places ($0.499157$ / $0.619379$ at $h = 2.1\,\Delta x$, $1.6\%$ delta).

2. **`sortStaticBoundariesMortonInternal` (`pbf_solver.nim` L1454–1488) Drops Per-Static-Boundary Thermal Arrays:**
   - Currently permutes only `staticBoundaryPos` and `staticBoundaryPsi`, omitting `staticBoundaryTemp` and all new per-static-boundary arrays.
   - **Fix:** Whenever `n > 0`, lockstep-permute `staticBoundaryTemp`, `staticBoundaryConductivityPerParticle`, `staticBoundaryRobinH`, `staticBoundaryImposedFlux`, and `staticBoundaryNormal` whenever `arr.len == n`, using pre-allocated scratch buffers so steady-state allocs stay `(0, 0)`.

3. **`applyCoupledThermalImplicitPcg` (`multiphysics_world.nim` L2937–3210) Completely Omits Static Thermal Walls:**
   - When `enableSolidThermalCoupling and dbCount > 0`, `stepMultiPhysicsWorld` routes thermal conduction through `applyCoupledThermalImplicitPcg`, which currently reads only fluid–fluid and fluid–dynamic-boundary neighbors, ignoring `sbSlab` / `sbOff` static boundaries.
   - **Fix:** Unify heterogeneous static thermal walls ($k_b$, $h_{\text{rob},b}$, $q''_{\text{imp},b}$, $\mathbf{n}_b$, pairwise harmonic series Robin–Cleary $G_{ib}^{\text{eff}}$) inside `applyCoupledThermalImplicitPcg` across RHS/diagonal assembly, SpMV, and latent-heat Picard enthalpy update.

4. **`applyThermalImplicitPcg` (`pbf_solver.nim` L3900–4171) Legacy Scalar Gate & Latent-Heat Picard Conservation:**
   - `hasStaticTherm` is currently gated on scalar `staticBoundaryConductivity > 0` and `ki > 0`.
   - **Fix:** Gate `hasStaticTherm` on `(staticBoundaryConductivity > 0 or hasAnyPerParticleCond or hasAnyRobin or hasAnyImposedFlux)`; allow imposed flux $q''_{\text{imp},b}$ even when $k_b = 0$ (adiabatic wall with Neumann heater) as long as fluid thermal is enabled; include $G_{ib}^{\text{eff}}$ and $q''_{\text{imp},b}$ inside `thermConservFluxWorker` so latent-heat Picard conserves total enthalpy to machine precision.

5. **Four Distinct Call Sites for `computeSurfaceUnityGrad` + `applyTripleLineWetting`:**
   - `stepSubstepSlab` has **two** branches (`pbf_solver.nim` L4605 and L4771), plus `stepSubstepCsr`, plus `stepMultiPhysicsWorld` (`multiphysics_world.nim` L4125).
   - **Fix:** Trigger `computeSurfaceUnityGrad(f, ..., computeWallGrad = useWet)` whenever `hasActiveWetting(f)` is true (even if `marangoni.kind == mkNone` and free-surface thermal BCs are off), ensure `cssVol` is populated before `applyTripleLineWetting`, and write velocity updates to both `f.vel` and `f.scratch.velX/Y/Z` in Slab mode so subsequent Slab passes stay coherent.

6. **Opposite Outward Normal Signs for Free-Surface vs Liquid–Liquid Wetting:**
   - Free surface: $\mathbf{n}_{\text{out}} = -\nabla 1_i / |\nabla 1_i|$ (points fluid $\to$ void), $\delta_{\text{surf}} = 2 |\nabla 1_i| / \Xi_1$.
   - Liquid–liquid interface ($\alpha$ vs foreign $\beta$): $\mathbf{n}_{\alpha\beta} = +\mathbf{g}_{i,\text{for}} / |\mathbf{g}_{i,\text{for}}|$ (points $\alpha \to \beta$), two-sided $\delta_{\alpha\beta} = |\mathbf{g}_{i,\text{for}}| / \Xi_1$ (no factor of 2).
   - Wall gradient: $\mathbf{g}_{w,i} = -\sum_{b \in S \cup D} V_b \nabla_i W_{ib}$ (points fluid $\to$ wall; inward wall normal is $-\mathbf{g}_w / |\mathbf{g}_w|$).

7. **Supplementary Contact Angle Matrix Storage:**
   - `setInterfacialWetting(p, q, thetaPq)` must store `thetaPq` at `[p * P + q]` and `PI - thetaPq` at `[q * P + p]` (so $\cos\theta_{qp} = -\cos\theta_{pq}$, ensuring both sides of an $\alpha/\beta$ interface pull the triple line in the same physical direction along the wall).

8. **Dynamic Wall Reaction Lever Arm & Canonical Reduction:**
   - `applyCoupledTripleLineWallReaction` reads `f.scratch.tlForceX/Y/Z` and `f.scratch.wallWSum` in canonical ascending particle index `i` order; dynamic boundary reaction impulse is $\Delta\mathbf{p}_{b \leftarrow i} = -(V_b W_{ib} / W_{\text{sum},i})\,\mathbf{F}_{\text{TL},i}\,\Delta t$, applied with torque lever arm at `x_i` (not `x_b`, matching fluid–solid Marangoni) so both linear and angular momentum conserve to machine precision.

9. **Articulation Pending `artLinkImp` Pre-Flush Before Porous Drag:**
   - When `useMonolithicVisc == false`, `c.artLinkImp[a][l]` can hold unflushed PBF/Marangoni/wetting impulses before `applyPorousSolidDarcyDrag`.
   - **Fix:** Flush pending `c.artLinkImp[a]` into `arts[a]` via `applyImpulseFullTree` (and zero `artLinkImp[a]`) before reading `linkPointVelocityWorld(arts[a].xWorld[l], arts[a].v[l], xi)` in porous drag.

10. **Soft-Body Pinned Vertices (`invMass[v] == 0`) & Deduplication Scratch:**
    - Pinned vertices have `invMass[v] == 0` and must contribute `0` to `wSoft` and receive zero velocity update (fluid still experiences full one-way porous drag against the stationary porous medium).
    - Pre-allocate all coupler porous scratch (`porousSoftBestB`, `porousSoftBestR2`, `porousSoftVertCount`, `porousArtCount`, `porousArtLinkStamp`, `porousArtLinkImp`) inside `ensureCouplerScratch` so steady-state allocations remain `(0, 0)`.

11. **Multi-Physics CFL Must Include Wetting Surface Tension:**
    - `collectMultiPhysicsCflBounds` (`pbf_solver.nim` L1295) must include `wetting.sigma0` (single-phase & per-phase) and `interfacialTensionMatrix` in `sigmaMax` so Brackbill–Morris capillary CFL covers isothermal wetting even when Marangoni is disabled.

12. **Zero-Allocation Slab vs CSR Parity:**
    - Both Slab (`sbSlab` + `dbSlab`) and CSR (`sbOff` + `dbOff`) neighbor paths must produce identical `wgx/wgy/wgz`, `wallWSum`, and `G_eff` to machine precision.

---

## 2. Pre-Flight Prototype Verification (`vault/prototypes/cycle90_slice23_preflight_proto.nim`)

Compiled and executed across all 4 release configurations (`f64`/`f32` × `--mm:arc`/`--mm:orc`, `-d:release -d:nimAllocStats --threads:on --passC:"-ffp-contract=off"`) directly against live `nim_physics` (`kernels.nim`, `pbf_solver.nim`, `soft_body.nim`, `articulation.nim`, `parallel.nim`):

| Test | Metric | `f64` (ARC & ORC) | `f32` (ARC & ORC) | Status |
| :--- | :--- | :--- | :--- | :--- |
| **T1: WET Slab==CSR & Jurin ($30^\circ..150^\circ$)** | `maxRelErr` / `maxSlabCsrDiff` | `0.877%` / `4.337e-19` | `0.877%` / `0.000e+00` | PASS |
| **T2: Multiphase TL-CSS (1:1 & 5:1)** | `err` (1:1 / 5:1) & `|sum F|` | `0.877%` / `0.877%`, `bal=2.60e-18` | `0.877%` / `0.877%`, `bal=2.79e-09` | PASS |
| **T3: Coupled Fluid+Solid+HetWall** | Adiabatic `|dE|/E` / Heated `dE` | `6.559e-16` / `417.04 J` (`TfMean=300.049 K`) | `1.320e-08` / `417.01 J` (`TfMean=300.049 K`) | PASS |
| **T4: SoftBody Porous (Jac / GS / Pin)** | `|dP|` & `maxdE` | Jac `8.33e-17` (`-8.03e-07`), GS `2.44e-16` (`-1.41e-04`), Pin `-2.16e-03` | Jac `2.53e-07` (`-9.54e-07`), GS `2.46e-07` (`-1.41e-04`), Pin `-2.16e-03` | PASS |
| **T5: Articulation Porous (Jac_PerArt / GS)** | `|dP|`, `|dL|`, `maxdE` | Jac `2.22e-16`, `1.11e-16`, `-6.05e-05`; GS `3.67e-15`, `2.22e-16`, `-1.89e-04` | Jac `2.04e-06`, `5.96e-08`, `-5.91e-05`; GS `2.89e-06`, `5.74e-10`, `-1.90e-04` | PASS |
| **T6: Determinism & Zero-Alloc** | `S==T1==T4==T8` & `allocs` | `0xe620c89064be3856` (`true`), `(0, 0)` | `0x8a100893d4c46ac0` (`true`), `(0, 0)` | PASS |

---

## 3. Frozen Build Slice 23 Public API Spec

### 3.1 `src/nim_physics/fluid/rheology.nim`
- **Constants:**
  - `XiWallTripleLineWendlandC2* = 0.848080` (calibrated on live `kernels.nim` at $h = 2\Delta x$)
  - `XiWallFluxDirectedWendlandC2* = 0.491153`
  - `XiWallFluxIsotropicWendlandC2* = 0.592824`
- **Types:**
  - `WettingModel*[T: SomeFloat]`: `enabled: bool`, `sigma0: T`, `contactAngleRad: T`, `xiWallTl: T` (default `T(0.848080)`), `xi1: T` (default `T(1.0017)`), `gradEps: T` (default `T(1e-6)`).
- **Pure Kernels (`{.inline.}`, generic `T: SomeFloat`):**
  - `initWettingModel*[T: SomeFloat](sigma0, contactAngleRad: T; xiWallTl = T(0.848080); xi1 = T(1.0017); gradEps = T(1e-6)): WettingModel[T]`
  - `evalTripleLineYoungForce*[T: SomeFloat](vol, sigma, cosTheta, deltaSurf, xiWallTl: T; nOut, gWall: Vec3[T]): Vec3[T]`
  - `evalRobinWallConductance*[T: SomeFloat](kFluid, kWall, hRobin, areaEff, gBase: T): T`
  - `evalWallImposedFluxPower*[T: SomeFloat](qFluxWall, areaEff: T): T`

### 3.2 `src/nim_physics/fluid/pbf_solver.nim`
- **New `PbfFluidSystem[T]` Fields:**
  - Wetting: `wetting*: WettingModel[T]`, `interfacialWettingAngles*: seq[T]` ($P \times P$ flat matrix, default `PI/2`), `hasInterfacialWetting*: bool`.
  - Heterogeneous static thermal walls (all optional, len `0` or `staticBoundaryPos.len`):
    - `staticBoundaryConductivityPerParticle*: seq[T]`
    - `staticBoundaryRobinH*: seq[T]`
    - `staticBoundaryImposedFlux*: seq[T]`
    - `staticBoundaryNormal*: seq[Vec3[T]]`
    - `xiWallFlux*: T` (default `T(0.491153)`), `xiWallFluxIso*: T` (default `T(0.592824)`).
- **New Scratch Fields (`PbfScratch[T]`):**
  - `wallGradX/Y/Z*: seq[T]`, `wallWSum*: seq[T]`, `tlForceX/Y/Z*: seq[T]`, plus static-boundary Morton permutation scratch for the 5 optional per-static-boundary thermal arrays.
- **Public Setters & Helpers:**
  - `setWetting*[T: SomeFloat](f: var PbfFluidSystem[T]; w: WettingModel[T])`
  - `setPhaseWetting*[T: SomeFloat](f: var PbfFluidSystem[T]; phaseIdx: int; w: WettingModel[T])`
  - `setInterfacialWetting*[T: SomeFloat](f: var PbfFluidSystem[T]; p, q: int; contactAngleRad: T)` (stores `theta` at `[p*P+q]` and `PI - theta` at `[q*P+p]`)
  - `setStaticBoundaryThermalProps*[T: SomeFloat](f: var PbfFluidSystem[T]; bIdx: int; temp, kWall, hRobin, qFlux: T; normal: Vec3[T] = zeroVec3[T]())`
  - `hasActiveWetting*[T: SomeFloat](f: PbfFluidSystem[T]): bool`
  - `applyTripleLineWetting*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T; pool: ptr ForkJoinPool = nil)`
- **Modified Internals:**
  - `sortStaticBoundariesMortonInternal`: lockstep-permute all 5 optional static-boundary thermal arrays.
  - `computeSurfaceUnityGrad`: add `computeWallGrad: bool = false` flag to accumulate `wallGradX/Y/Z` and `wallWSum` over `S U D` in both Slab and CSR paths.
  - `applyThermalImplicitPcg`: support per-particle $k_b$, Robin $h_b$ via `evalRobinWallConductance`, imposed flux $q''_b$ via `evalWallImposedFluxPower`, and include both in `thermConservFluxWorker`.
  - `collectMultiPhysicsCflBounds`: include wetting $\sigma_0$ in capillary CFL.

### 3.3 `src/nim_physics/world/multiphysics_world.nim`
- **Coupled Wetting Wall Reaction:**
  - `applyCoupledTripleLineWallReaction*[T: SomeFloat](c: var FluidSolidCoupler[T]; f: PbfFluidSystem[T]; bodies: var seq[RigidBody[T]]; softs: var seq[SoftBody[T]]; arts: var seq[Articulation[T]]; dt: T)` (equal-and-opposite dynamic boundary reaction impulses with lever arm at `x_i`).
- **Unified Static Thermal Walls in `applyCoupledThermalImplicitPcg`:**
  - Include `sbSlab` / `sbOff` heterogeneous static thermal walls ($k_b$, $h_b$, $q''_b$, $\mathbf{n}_b$) in matrix build, SpMV, and latent-heat Picard update.
- **Porous Darcy–Forchheimer Drag for Soft Bodies & Articulations:**
  - Extend `PorousMediumParams[T]` support to `SoftBody[T]` (nearest-sample `(i, s)` deduplication, pinned-vertex `invMass == 0` handling, GS & per-vertex-$N_v$ Jacobi) and `Articulation[T]` (pre-flush pending `artLinkImp`, per-articulation-$N_a$ Jacobi with single $O(n_L)$ ABA flush + optional exact ABA GS).
  - Pre-allocate all porous soft/articulation scratch inside `ensureCouplerScratch`.
- **Re-exports:** Re-export all new Slice 23 symbols from `src/nim_physics.nim`.

---

## 4. Frozen Invariant Test Gates (`tests/test_slice23.nim`)

Every gate must pass in `f64` and `f32`, ARC and ORC, Debug and Release:
- **`WET-1`:** Jurin capillary lift accuracy across $\theta \in \{30^\circ, 60^\circ, 90^\circ, 120^\circ, 150^\circ\}$ (`maxRelErr <= 2.0%`, `0.0%` at $90^\circ$) + Slab vs CSR parity (`<= 1e-14` f64 / `<= 1e-5` f32).
- **`WET-2`:** Dynamic PBF sessile droplet spreading/beading monotonicity ($r(30^\circ) > r(90^\circ) > r(150^\circ)$).
- **`WET-3`:** Multi-phase liquid–liquid–solid TL-CSS density-ratio invariance (1:1 vs 5:1, `err <= 2.0%`, `|sum F|` at machine precision).
- **`WET-4`:** Floating dynamic wall equal-and-opposite linear & angular momentum conservation (`|dP|, |dL| <= 1e-13` f64 / `<= 1e-5` f32).
- **`HTW-1`:** Heterogeneous composite wall ($k_b$ hot/cold/adiabatic $k_b = 0$) conservation & zero-leak through adiabatic boundary.
- **`HTW-2`:** Pairwise series Robin–Cleary conductance accuracy across $\text{Bi} \in [0.1, 10^4]$ + calibrated imposed wall flux $q''_{\text{imp}}$ energy balance.
- **`HTW-3`:** Unified `applyCoupledThermalImplicitPcg` with fluid + dynamic solid + heterogeneous static walls (adiabatic `|dE|/E <= 1e-14` f64 / `<= 1e-6` f32, heated steady power match, Morton-sort invariance).
- **`DPD-1`:** Two-way porous SoftBody drag (Jacobi per-vertex-$N_v$ & GS: `|dP| <= 1e-14` f64 / `<= 1e-5` f32, strict $\Delta E \le 0$ even for light tets, pinned vertex stays stationary).
- **`DPD-2`:** Two-way porous Articulation drag (per-articulation-$N_a$ Jacobi & GS: `|dP|, |dL| <= 1e-13` f64 / `<= 1e-5` f32, strict $\Delta E \le 0$, pre-flushed `artLinkImp` consistency).
- **`REG-1`:** Backward compatibility — all existing 23 `nimble test` suites pass unchanged when Slice 23 opt-ins are off.
- **`DET-1`:** Bitwise-exact `S == T1 == T4 == T8` state hash + `(0, 0)` steady-state allocations (ARC & ORC).

---

## 5. Frozen Cartograph Upgrade Plan & Cycle 91 Build Order

No new duplicate widgets are needed; upgrade and check in the 3 existing universal widgets after `nimble test` is 100% green:
1. `universal-rheology3d-nim` (**v1.3.0 -> v1.4.0**): add `WettingModel`, `XiWallTripleLineWendlandC2`, `XiWallFluxDirectedWendlandC2`, `XiWallFluxIsotropicWendlandC2`, `evalTripleLineYoungForce`, `evalRobinWallConductance`, `evalWallImposedFluxPower`.
2. `universal-pbf-fluid3d-nim` (**v1.7.0 -> v1.8.0**): add TL-CSS wetting (single-phase & multi-phase), heterogeneous static thermal walls, and lockstep static-boundary Morton sorting.
3. `universal-fluid-coupling3d-nim` (**v1.5.0 -> v1.6.0**): add `applyCoupledTripleLineWallReaction`, unified static thermal walls in `applyCoupledThermalImplicitPcg`, and porous Darcy–Forchheimer drag for `SoftBody[T]` and `Articulation[T]`.

**Cycle 91 Execution Order:**
1. Implement `rheology.nim` kernels + constants.
2. Implement `pbf_solver.nim` wetting, heterogeneous static thermal walls, Morton sort fix, and capillary CFL update.
3. Implement `multiphysics_world.nim` coupled wetting reaction, unified coupled static thermal walls, and soft/articulation porous drag + `src/nim_physics.nim` re-exports.
4. Write `tests/test_slice23.nim` covering all 11 gates; run full `nimble test` across `f64`/`f32`, ARC/ORC, Debug/Release.
5. Upgrade, validate (`cartograph validate`), and check in (`cartograph checkin`) the 3 Cartograph widgets.
6. Record results in `vault/092-slice23-build-results.md`, update vault metadata, increment `cycle` and `builds_completed`, and commit locally.
