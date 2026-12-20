# Note 088 — Build Slice 22 Results (Cycle 87)

**Date:** 2026-12-20  
**Cycle:** 87 (Slot 3 — Build Slice 22)  
**Spec Freeze:** `vault/087-slice22-preflight.md` (informed by `085-multiphase-thermal-and-interfacial-marangoni.md` & `086-mushy-darcy-brinkman-and-multiphysics-cfl.md`)  
**Compiler / Runtime:** Nim 2.4.4, nimble v0.28.1, cartograph 0.9.0

---

## 1. Summary of Implemented Changes

Implemented the frozen Build Slice 22 vertical slice generically over `T: SomeFloat` (`float32` and `float64`) in 3D from day 1, addressing all 18 integration traps documented in Note 087:

1. **`src/nim_physics/fluid/rheology.nim`**
   - Added `InterfacialTensionPairDef[T]`, `DarcyKind` (`dpkNone`, `dpkMushyCarmanKozeny`, `dpkConstantPorous`), `DarcyPorousDef[T]`, and `MultiPhysicsCflDef[T]` with default constructors.
   - Added `evalInterfacialSigma`, `accumInterfacialCssTensor` (two-sided liquid–liquid $\delta_i = |\nabla c_\beta|/\Xi_1$ with no factor 2, preventing $2\times$ over-tension at internal interfaces while keeping free-surface $\delta_i = 2|\nabla 1_i|/\Xi_1$), `evalCarmanKozenyAlpha` (using physical phase rest density `rho0Rest`), `evalConstantPorousCoeffs`, exact Citardauq `solveImplicitDarcyForchheimer`, and opt-in `computeMultiPhysicsCflSubsteps` (bit-identical legacy path when all 3 flags are `false`).

2. **`src/nim_physics/fluid/pbf_solver.nim`**
   - Added `darcy*: DarcyPorousDef[T]` on `FluidPhaseDef[T]` and `PbfConfig[T]`, `multiPhysicsCfl*: MultiPhysicsCflDef[T]` on `PbfConfig[T]`, `interfacialTensionMatrix*: seq[InterfacialTensionPairDef[T]]` on `PbfFluidSystem[T]`, and `cssVol*`, `darcyAlpha*` on `PbfScratch[T]`.
   - Added `setPhaseInterfacialTension`, `hasActiveInterfacialTension`, `hasActiveDarcy`, `hasActiveImplicitVelocitySolve`, `ensureDarcyScratch`, `updateDarcyAlpha`, and `collectMultiPhysicsCflBounds`.
   - Upgraded `marangoniBuildTensorWorker` to build free-surface $\Pi_{\text{fs}}$ plus per-foreign-phase ascending-$\beta$ interfacial $\Pi_{\text{int}}$ into `marPi[i]` (excluding dynamic boundaries so free-surface + liquid–liquid coexist cleanly).
   - Upgraded `marangoniFluidForceWorker` to Hu–Adams volume-weighted $\mathbf{F}_i = \sum_j (V_i^2 \Pi_i + V_j^2 \Pi_j) \nabla W_{ij}$ with $V_i = m_i / \max(\rho_i, 0.25\,\rho_{0,i})$ for density-ratio invariance and exact pairwise momentum conservation.
   - Integrated monolithic Darcy diagonal $+m_i\,\Delta t\,\alpha_{D,i}$ into `applyRheologyImplicitPcg`, `rheoDiagWorker`, and `rheoSpmvWorker`, plus a Darcy-only Citardauq fast path when viscosity is inactive (Trap 14).
   - Wired all 3 substep paths (`stepSubstepSlab` single-phase & multiphase, `stepSubstepCsr`) and both Design A (`computeCflSubsteps`) and Design B (`pcmMidFrame`) multi-physics CFL.

3. **`src/nim_physics/fluid/multiphysics_world.nim`**
   - Added `porousUseJacobi*: bool` on `MultiPhysicsConfig[T]`, `porousRigid*: seq[DarcyPorousDef[T]]` + `porousCount` / `porousTouchStamp` on `MultiPhysicsCoupler[T]`, `setRigidPorousDarcy`, and `hasActivePorousRigid`.
   - Upgraded `applyCoupledMarangoniSolidReaction` to volume-weighted $V_i V_b \Pi_i \nabla W_{ib}\,\Delta t$ ($V_b = \psi_b / \rho_{0,\text{ref}}$) using the summed `marPi[i]`.
   - Integrated monolithic Darcy diagonal $+m_i\,\Delta t\,\alpha_{D,i}$ into `applyMonolithicViscousPcg` (guard, `updateDarcyAlpha`, fluid $3\times 3$ diagonal, and SpMV).
   - Added `applyPorousRigidDarcyDrag` supporting both Gauss–Seidel and per-body count-scaled Jacobi ($w_{\text{eff}} = 1/m_i + N_B w_B$) with exact linear/angular momentum conservation and monotonic kinetic energy dissipation, plus end-of-substep flush hygiene in `stepMultiPhysicsImpl`.
   - Wired Design A+ multi-physics CFL into `stepMultiPhysicsImpl`.

4. **`tests/test_slice22.nim`**
   - Added comprehensive 20-test suite covering all Slice 22 invariant gates (`MPT-1..2`, `IM-1..3`, `DB-1..3`, `CFL-1`, `DET-1`) in both `float64` and `float32`, serial and parallel (`T=1, 4, 8`), plus steady-state allocation verification (`-d:nimAllocStats`).

---

## 2. Verification & Exact Measured Invariant Gate Results

### 2.1 `tests/test_slice22.nim` across Precision, Memory Managers & Build Modes

Verified all **20/20** tests pass under:
- **Release ARC**: `nim c -r -d:release --threads:on --mm:arc --passC:"-ffp-contract=off" -d:nimAllocStats --path:src tests/test_slice22.nim`
- **Release ORC**: `nim c -r -d:release --threads:on --mm:orc --passC:"-ffp-contract=off" -d:nimAllocStats --path:src tests/test_slice22.nim`
- **Debug ARC**: `nim c -r --threads:on --mm:arc --path:src tests/test_slice22.nim`

All determinism hashes are **bitwise identical across ARC, ORC, Debug, and Release**, and across `serial == T1 == T4 == T8`.

| Gate | Metric | `float64` Measured | `float32` Measured | Target / Pass |
|---|---|---|---|---|
| **MPT-1** | 2-phase $k_1/k_2=10$ slab steady $L_2$ rel err | `1.3662e-05` | `4.2859e-04` | `< 2e-2` (PASS) |
| **MPT-1** | Interface temp $T_{\text{if}}$ (exact `390.9091 K`) | `390.9084 K` (2476 iters) | `390.9221 K` (1924 iters) | `< 1 K` (PASS) |
| **MPT-2** | Mixed-phase latent enthalpy `|dH|/H` | `8.615e-16` | `4.119e-08` | `< 1e-13 / 1e-5` (PASS) |
| **MPT-2** | Max Picard iters & hash (`S==T1==T4==T8`) | `2`, `0xb0748dc7aa54a005` | `2`, `0x1c038231b4fea4b5` | Exact parity (PASS) |
| **IM-1** | Immersed droplet radial force ($\rho_2/\rho_1 = 1, 10$, exact `-0.226195 N`) | `-2.17494e-01` (`3.85%` err, identical at 1 & 10) | `-2.17494e-01` (`3.85%` err, identical at 1 & 10) | `< 15%`, ratio-invariant (PASS) |
| **IM-1** | Immersed `|sum F|` / free droplet `relDiff(1 vs 10)` | `4.67e-17` / `1.17e-16` | `7.07e-09` / `3.77e-09` | Machine eps (PASS) |
| **IM-2** | Tangential Marangoni force (exact `-2.71434e-02 N`) | `-2.54480e-02` (`6.25%` err) | `-2.54480e-02` (`6.25%` err) | `< 15%`, cold-pole traction (PASS) |
| **IM-3** | Free-surface area (exact `0.2500`) / LL area (exact `0.2036`) | `0.2496` (`0.17%`) / `0.2079` (`2.12%`) | `0.2496` (`0.17%`) / `0.2079` (`2.12%`) | No 2× factor (PASS) |
| **IM-3** | 3-phase triple-junction `|sum F*dt|` | `7.017e-20` | `3.372e-11` | Exact conservation (PASS) |
| **DB-1** | Brinkman Poiseuille err: `Da=0.01` mono vs split | `0.067%` vs `33.618%` | `0.067%` vs `33.618%` | `< 1%` mono (PASS) |
| **DB-1** | Brinkman Poiseuille err: `Da=0.001` mono vs split | `0.310%` vs `42.577%` | `0.310%` vs `42.577%` | `< 1%` mono (PASS) |
| **DB-2** | Gallium `fl=0` arrest `|v1|` / Citardauq residual | `3.8067e-04 m/s` / `0.000e+00` | `3.8067e-04 m/s` / `9.537e-08` | `< 1e-3 m/s`, finite at `A_mush=1e8` (PASS) |
| **DB-3** | Porous rigid GS (`m_f=5 M_B, dt*alpha=100`, 20 steps) | `|dP|=9.421e-16`, `|dL|=1.670e-16`, `max_dE=-3.464e-05` | `|dP|=5.331e-07`, `|dL|=4.219e-08`, `max_dE=-3.457e-05` | Exact P/L, `dE < 0` (PASS) |
| **DB-3** | Porous rigid Jacobi (per-body `N_B`, 20 steps) | `|dP|=1.256e-15`, `|dL|=5.791e-17`, `max_dE=-1.324e-04` | `|dP|=3.576e-07`, `|dL|=4.227e-08`, `max_dE=-1.321e-04` | Exact P/L, `dE < 0` (PASS) |
| **CFL-1** | 5-regime `nSub` / legacy / Design A, B, A+ | `@[3, 2, 4, 2, 1]`, leg=`2`, cap=`4/4/4` | `@[3, 2, 4, 2, 1]`, leg=`2`, cap=`4/4/4` | Exact `f64==f32` parity (PASS) |
| **DET-1** | Live combined PBF solver hash (`S==T1==T4==T8`, ARC==ORC==Debug) | `0x4a9c682c69f9f361`, `|dH|/H=2.297e-16` | `0x36cf2bade9d0c33a`, `|dH|/H=2.562e-08` | Bitwise exact (PASS) |
| **DET-1** | Steady-state heap allocations (`-d:nimAllocStats`, serial & T4) | `(0, 0)` | `(0, 0)` | Zero allocs (PASS) |

### 2.2 Full Regression Suite (`REG-1`)
- `nimble test`: **23/23** test suites (`test_smoke` through `test_slice22`) PASS with 0 failures.

---

## 3. Cartograph Widget Audit, Reuse, Upgrades & Checkins

- **Searched:** `.cartograph/library/` and `.cartograph/departments/` before coding; no files inside `.cartograph/library/` were edited.
- **Reused unchanged:** `universal-fork-join-pool-nim` (v1.2.0), `universal-fp-state-hash-nim` (v1.0.0), `universal-simd4-nim` (v1.0.0). No new widget needed.
- **Upgraded, validated (`cartograph validate`), and checked in (`cartograph checkin`) in `cg/`:**
  1. `universal-rheology3d-nim`: **v1.2.0 → v1.3.0** — added `InterfacialTensionPairDef`, `DarcyKind`, `DarcyPorousDef`, `MultiPhysicsCflDef`, `evalInterfacialSigma`, `accumInterfacialCssTensor`, `evalCarmanKozenyAlpha`, `evalConstantPorousCoeffs`, `solveImplicitDarcyForchheimer`, `computeMultiPhysicsCflSubsteps` + f32/f64 tests & example. (Checkin overrode pre-existing CODATA `StefanBoltzmannSigma` constant warning.)
  2. `universal-pbf-fluid3d-nim`: **v1.6.0 → v1.7.0** — added `PbfInterfacialPairDef`, `PbfDarcyKind`, `PbfDarcyDef`, `PbfMultiPhysicsCflDef`, `applyPbfInterfacialCss` (Hu–Adams volume-weighted), `applyPbfDarcyArrest`, `computePbfMultiPhysicsCflSubsteps` + f32/f64 invariant tests.
  3. `universal-fluid-coupling3d-nim`: **v1.4.0 → v1.5.0** — added `evalCoupledMarangoniVolumeImpulse`, `addMonolithicDarcyDiagonal`, `evalPorousRigidDarcyImpulse` (GS + per-body count-scaled Jacobi) + f32/f64 tests & example.
- No Cartograph production deployments, releases, or merges were touched.

---

## 4. Follow-Up Open Questions

1. **Per-wall static boundary thermal conductivity:** `staticBoundaryConductivity` remains a single scalar; per-wall/per-particle conductivity arrays for heterogeneous furnace/crucible walls remain open for a future slice.
2. **Dynamic-boundary wetting angle / triple-line contact angle:** Slice 22 preserves equal-and-opposite fluid–solid CSS wall reactions via volume weighting; explicit Young–Laplace equilibrium contact-angle normal rotation at fluid–fluid–solid triple lines is a clean future extension.
3. **Porous soft-body / deformable Darcy drag:** `applyPorousRigidDarcyDrag` covers rigid bodies (`btDynamic`/`btKinematic`); extending porous filtration drag to deformable meshes/articulations can follow the same per-body/per-node count-scaled Jacobi pattern.
