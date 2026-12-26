# Note 214 — Build Slice 54 Research (Cycle 213, Slot 1): Marine Hydrodynamics World Coupling, Compact CSR Hulls, 6×6 Implicit Added Mass & Live Integration Traps

- **Cycle:** 213 (Slot 1 — Research, Synthesis & Vault Building; Even Creative Physics Exploration Track -> Build Slice 54)
- **Date:** 2026-12-26
- **Target Build Slice:** Build Slice 54 (Even Creative Physics Exploration)
- **Planned Cartograph Widget:** NEW `universal-marine-hydro3d-nim` v1.0.0 (live-imported via thin `src/nim_physics/fields/marine.nim` or `src/nim_physics/fluid/marine.nim` adapter; Gate 4 ledger **46/46 -> 47/47 live, 0 deferred**)
- **Live Prototype:** `vault/prototypes/cycle213_marine_world_proto.nim` (imports live `nim_physics`, verified across `f64`/`f32` × `--mm:arc`/`--mm:orc` + `-d:nimAllocStats`)

---

## 1. Live Codebase Audit (`world.nim`, `arena.nim`, `shapes.nim`, `snapshot.nim`)

Audited the live `src/nim_physics/` architecture against Note 213's 9 Slot 1 open questions:

- **Substep hook sites in `src/nim_physics/dynamics/world.nim`:** Confirmed all **7 substep sites** (lines 5940, 5978, 6019, 6059, 6312 `substepTeamWorker` barrier, 6669, 6725), plus the **island-parallel guard** at line 6647 (`not w.marineSystem.isActive()`), plus **conditional `worldStateHash`** at line 6791 (`if w.marineSystem.isActive(): hashMarineSystem(h, w.marineSystem)`).
- **`integrateBodyForces` (lines 1522–1542):** Runs *before* all optional subsystem substeps, adding `(w.cfg.gravity * gravityScale + force * invMass) * h` to `linVel` and `(invInertiaWorld * torque) * h` to `angVel` for awake dynamic bodies, and returning early for sleeping bodies.
- **Substep-accurate live pose:** `emLivePose(idx)` (line 4118) adds `deltaPos` and applies `quatFromRotationVector(deltaRotVec)`; `emLiveInvInertiaWorld(idx, rotCur)` (line 4128) recomputes rotated inverse inertia when `deltaRotVec != 0`.
- **Snapshot guard (`src/nim_physics/dynamics/snapshot.nim`, lines 310–333):** Every optional subsystem is registered in `activeOptionalSubsystems` and `hasActiveOptionalSubsystem` (returning `seUnsupportedActiveSubsystem` unless `allowPartial = true`). `marineSystem` must be added to both predicates in Slice 54 (with an optional `MRNE` chunk deferred as a clean follow-up).

---

## 2. Three Live Integration Traps Caught & Resolved

### Trap #1 — Added-Mass + Bare-Gravity Mismatch (Neutrally Buoyant Sphere Sinks at `-g/3`)
Because `integrateBodyForces(w, i, h)` runs before `stepMarineSubstep(h)`, it already integrates gravity and external forces with bare mass `m` (`dv_bare = g * h`). If `stepMarineSubstep` naively adds `F_hydro / (m + A) * h`, then for a neutrally buoyant sphere (`rho_b = rho_w`, `F_b = mg`, `A = 0.5m`), `dv_g + dv_b = -g h + (mg / 1.5m) h = -(1/3) g h != 0` — the sphere sinks at `-3.2700 m/s^2`!

**Fix (verified live in `[P7]`):** When a dynamic marine body has non-zero added mass `A_eff` and was awake during `integrateBodyForces`, undo the exact bare increment `dv_bare` / `dw_bare` and solve the **body-frame 6×6 symmetric positive-definite system** via **Cholesky ($L L^T$)**:
$$(M_b + A_{\text{eff}})\,\Delta\nu_b = \bigl(\tau_{\text{hydro},b} + \tau_{\text{grav},b} + \tau_{\text{ext},b} - C_A(\nu_b)\nu_b\bigr)\,h$$
Since $M_b \succ 0$ and $A_{\text{eff}} \succeq 0$, $M_b + A_{\text{eff}}$ is strictly SPD: Cholesky needs zero pivoting, zero heap allocations, and is **unconditionally stable** even for ultra-light corks ($A/m = 50$).

### Trap #2 — Calm-Water Floating Body Never Sleeps Under `|F_hydro| > 0` Wake Check
A floating box at calm-water equilibrium has `F_hydro = +m g != 0` and `F_grav = -m g != 0`, so `F_net = F_hydro + F_grav = 0`. Checking `lengthSq(F_hydro) > 0` (the orbital/aero pattern) immediately wakes a sleeping calm-water hull on every single substep.

**Fix (verified live in `[P8]`):** For a sleeping marine body, test the **net** wrench `F_net = F_hydro + m * g * gravityScale + F_ext` and `tau_net = tau_hydro + tau_ext` against `mass * wakeTol`. In calm equilibrium, the body stays asleep (`calmSleepStayed = true`); as soon as a wave arrives, `F_net != 0` wakes the island immediately (`wokeOnWave = true`).

### Trap #3 — Multi-Substep Pose Drift (`sims[idx].pos` vs `emLivePose(idx)`)
When `cfg.substeps > 1`, `w.arena.sims[idx].pos` and `rot` are frozen until the end of the step while `states[idx].deltaPos` and `deltaRotVec` accumulate per substep. Evaluating waterplane intersection or wave kinematics at `sims[idx].pos` freezes buoyancy across substeps. `stepMarineSubstep` must use `emLivePose(idx)` and `emLiveInvInertiaWorld(idx, rotCur)`.

---

## 3. Architectural Upgrades Resolved for Slice 54

1. **Compact CSR `HullMesh[T]` (32.9× Memory Reduction):** Replaced Cycle 212's `array[720, array[64, int]]` (~380 KB) with flat CSR storage (`MaxHullVerts = 256`, `MaxHullFaces = 512`, `MaxFaceIndices = 2048`, `uint16` vertex/offset indices, `uint8` face lengths). Measured `sizeof(HullMesh[float64]) = 11,784 B` (`8,712 B` in `float32`) — fits comfortably in L1 data cache while supporting detailed hulls and remaining 100% zero-alloc.
2. **Exact Analytic Spherical Cap (`mhAnalyticSphere`):** Eliminates Cycle 212 C2's coarse icosphere volume/cap discretization error via closed-form cap volume $V = \frac{\pi h^2}{3}(3R-h)$, centroid offset $-\frac{3(2R-h)^2}{4(3R-h)}\mathbf{n}$, and waterplane $A_{wp}=\pi r_{wp}^2, I_{wp}=\frac{\pi}{4}r_{wp}^4$. Compounds/catamarans compose multiple `MarineHullPart` entries (box, convex hull, or analytic sphere) per body.
3. **Dunavant 7-Point (Degree-5) Triangle Quadrature for Froude–Krylov:** Replaces 16×16 grid quadrature (256 evals/face, `rel = 1.065e-6`) with symmetric 7-point Dunavant quadrature per fan triangle — **36× fewer evaluations** and **5,950× higher accuracy** (`rel = 1.790e-10` in `f64`, `4.345e-07` in `f32`).
4. **3D Multi-Directional Airy Sea + Finite-Depth Analytic $\dot{\mathbf{u}}$ + Wheeler Stretching:** Added `cos^2s` directional spreading synthesis (`64` components: `8` frequencies × `8` directions) and exact finite-depth/deep-water local wave acceleration $\dot{\mathbf{u}}$ for arbitrary horizontal wave vectors.
5. **Kirchhoff Added-Mass Coriolis–Centripetal (Fossen 2011 Eq. 6.43):** Implemented $-C_A(\nu_b)\nu_b = [p_{A1}\times\omega_b,\; p_{A1}\times v_b + p_{A2}\times\omega_b]^T$, which is identically workless ($\nu_b^T C_A \nu_b = 0$) and yields the exact Munk destabilizing yaw moment $\frac{1}{2}(a_z - a_x)U^2\sin(2\beta)$ on elongated hulls.
6. **Complex-Pole Prony Cummins Radiation (Exact ZOH) + Passivity Verification:** Extended Prony state-space from real exponentials to complex-conjugate poles $p_m = -\alpha_m + i\beta_m$ (capturing oscillatory ship-heave retardation kernels $K(t) = \sum e^{-\alpha_m t}(c_m\cos\beta_m t + s_m\sin\beta_m t)$) with unconditional ZOH stability and `checkPronyPassivity` verifying $B(\omega) = \mathrm{Re}\,\hat{K}(i\omega) \ge 0$.
7. **Scope Boundary (Diffraction & Slamming):** Include long-wave added-mass diffraction $F_{\text{diff,LW}} = A_{\text{eff}}\dot{\mathbf{u}}_{\text{wave}}$ (optional flag, matches Morison $C_m = 1 + C_a$ in the long-wave limit); defer full BEM diffraction RAOs, Wagner slamming, and Savitsky planing to future slices.

---

## 4. Live Prototype Verification (`vault/prototypes/cycle213_marine_world_proto.nim`)

Compiled and run with Nim 2.4.4 (`-d:release -d:nimAllocStats`) under both `--mm:arc` and `--mm:orc`:

| Probe | Verification | `float64` (ARC == ORC) | `float32` (ARC == ORC) |
| :--- | :--- | :--- | :--- |
| Footprint | `sizeof(HullMesh[T])` (vs 380 KB Cycle 212) | `11,784 B` (32.9× smaller) | `8,712 B` |
| P1 | CSR `HullMesh` convex clip split identity (`volRel` / `cenErr`) | `2.220e-16` / `3.522e-16` | `0.000e+00` / `1.733e-07` |
| P2 | Analytic spherical cap (20 drafts `maxVolRel` / hemi `cbErr`) | `1.851e-15` / `5.551e-17` | `0.000e+00` / `2.980e-08` |
| P3 | Dunavant 7-pt Froude–Krylov vs analytic submerged box | `rel = 1.790e-10` | `rel = 4.345e-07` |
| P4 | 64-comp directional sea `HsRel` / oblique finite-depth `du/dt` | `3.553e-16` / `1.831e-10` | `1.907e-07` / `7.743e-05` |
| P5 | Kirchhoff Munk yaw moment err / workless power | `0.000e+00` / `-9.095e-13` | `1.175e-07` / `0.000e+00` |
| P6 | Complex-pole Prony ZOH vs exact conv (600 steps) + passivity | `rel = 7.461e-15`, `passive=true`, `badCaught=true`, `W=354.4915` | `rel = 8.926e-06`, `passive=true`, `badCaught=true`, `W=354.4911` |
| P7 | Trap #1: neutral naive vs fixed / half-rho / cork ($A/m=50$) | `-3.2700` vs `0.000e+00` / `4.905000` / `19.042941` | `-3.2700` vs `-6.217e-07` / `4.904999` / `19.042940` |
| P8 | Trap #2: calm equilibrium sleep / wave arrival wake | `stayed=true`, `woke=true` (`vy=0.3270`) | `stayed=true`, `woke=true` (`vy=0.3270`) |
| P9 | Steady-state 100 steps allocations (`-d:nimAllocStats`) | `(0, 0)` | `(0, 0)` |
| Hash | Bitwise FNV-1a determinism hash (`ARC == ORC`) | `0x8EBA1D63BFB34F71` | `0x74D3A598196E1C38` |

---

## 5. Cartograph Audit & Plan for Slot 2 (Cycle 214 Pre-Flight Spec Freeze)

- **Cartograph Registry:** Confirmed zero marine/hydrostatic/wave/Prony widgets in `.cartograph/library/` and no marine department in `.cartograph/departments/`.
- **Planned NEW Widget:** `universal-marine-hydro3d-nim` **v1.0.0** (zero external dependencies, pure Nim generic `T: SomeFloat`, compact CSR `HullMesh[T]`, analytic spherical cap, multi-directional Airy waves + PM/JONSWAP + Wheeler stretching, Dunavant 7-pt Froude–Krylov, 6×6 Cholesky + Kirchhoff added-mass Coriolis, complex-pole Prony ZOH + passivity checker, Morison drag/inertia).
- **Thin Engine Adapter:** `src/nim_physics/fields/marine.nim` (matching `orbital.nim` / `aerodynamics.nim` layout) with compile-time `sizeof/offsetOf` `MarVec3[T]`/`Vec3[T]` layout guards, `MarineSystem[T]`, `stepMarineSubstep(h)`, and `hashMarineSystem`.
- **Slot 2 (Cycle 214) Pre-Flight Spec Freeze Checklist:**
  1. Freeze exact `universal-marine-hydro3d-nim` v1.0.0 public API & `MarVec3`/`Vec3` layout guards.
  2. Freeze `MarineSystem[T]` compound-part registration, `hullFromConvexShape`, all 7 `world.nim` substep hooks, `snapshot.nim` predicate registration, and `nim_physics.nim` re-exports.
  3. Freeze 9-gate `tests/test_slice54_marine_hydro.nim` (`S54-1..S54-9`, including end-to-end `world.step()`, multi-speed/multi-mass-ratio adversarial sweep, `S==T1==T4==T8` determinism, `ARC==ORC`, `0.00` allocs), `examples/marine_hydro.nim`, and `benchmarks/bench_suite.nim` `marine_world`.
