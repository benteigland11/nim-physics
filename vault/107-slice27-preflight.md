# 107 — Build Slice 27 Pre-Flight Spec Freeze: Dynamic BVH Radiative View Factors & Thermoelastic SNH Coupling

- **Cycle:** 106 (Slot 2 — Pre-Flight Spec Freeze & Combined Live Prototype)
- **Date:** 2026-12-20
- **Status:** Frozen and verified via live combined prototype `vault/prototypes/cycle106_slice27_preflight_proto.nim` across `float64`/`float32`, `--mm:arc`, `--mm:orc`, and `-march=native -ffp-contract=off`. Ready for Build Slice 27 (Cycle 107, Slot 3).
- **Synthesizes:** Note 105 (`105-dynamic-bvh-view-factors.md`) and Note 106 (`106-thermoelastic-expansion-and-gough-joule-snh.md`).

---

## 1. Cartograph Audit & Widget Plan

Searched `.cartograph/library/` (including `widget.json` files) and `.cartograph/departments/` (only `woodworking` department exists; no physics department).

| Widget ID | Current | Role in Build Slice 27 |
|---|---|---|
| `universal-dynamic-bvh3d-nim` | v1.1.0 | **Reuse** for dynamic radiative patch BVH (`initDynamicBvh`, `insert`, `update`, `nodeBounds`/`nodeLeft`/`nodeRight`/`nodeIsLeaf`/`nodeUserId`). Note: `broadphase.nim` uses `update(...)`, not `moveProxy(...)`. |
| `universal-onb3d-nim` | v1.0.0 | **Reuse** Duff et al. (2017) branchless ONB for cosine-weighted hemisphere ray sampling. |
| `universal-fork-join-pool-nim` | v1.0.0 | **Reuse** for deterministic parallel-over-patches view-factor ray tracing (`S == T1 == T4 == T8`, each patch `i` writes exclusively to row `i` of `rawF`). |
| `universal-rheology3d-nim` | v1.7.0 | **Extend -> v1.8.0:** add `RadiativeEnclosureScratch`, `projectSymmetricViewFactorsZeroAlloc`, `buildGrayBodyExchangeMatrixZeroAlloc`, `ThermalExpansionKind`/`ThermalExpansionModel[T]`, `evalThermalStretch`, `evalThermalStretchRate`, `tsmEntropicRubber`, `evalStiffnessDeriv2`, `SnhStrainSummary`, `SnhThermoEval`, `evalSnhThermoO1`. |
| `universal-snh-xpbd-nim` | v1.1.0 | **Extend -> v1.2.0:** add zero-mutation `invThermalStretch: T = T(1)` to `solveStableNeoHookeanCoupled` (scalar) and `solveTetChunkWide4` (Wide-4 SIMD) + `computeSnhStrainSummary[T]`. |
| `universal-fluid-coupling3d-nim` | v1.9.0 | **Extend -> v1.10.0:** integrate split-face-safe radiative edge/ambient aggregation, `applyDynamicRadiativeEnclosure`, `ThermoelasticCouplingMode`, `SolidThermalState[T]` expansion/thermo fields, `syncSoftThermoStrainPrev`, and incremental-difference Helmholtz residual in `applyCoupledThermalImplicitPcg`. |
| `universal-view-factor3d-nim` | *(new)* | **Extract -> v1.0.0:** confirmed no duplicate exists in `.cartograph/library/`. Pure-Nim, zero-dependency 4D QMC (Halton4D / Roberts $R_4$) + fixed-stack zero-alloc BVH radiative view-factor engine over `float32`/`float64` (quad, disc, sphere, inward sphere, split-face radiosity patches). |

---

## 2. Live Codebase Audit: 10 Integration Traps Caught & Solved

Audited live `collision/queries.nim`, `collision/broadphase.nim`, `fluid/rheology.nim`, `soft/{constraints,xpbd_simd,xpbd,soft_body,coupling}.nim`, and `fluid/multiphysics_world.nim`:

1. **`queries.nim` L93 & L146 per-ray `seq` heap allocation:** `raycast` and `sweepAabb` currently allocate `var stack: seq[...] = @[...]` on every call. **Fix:** replace with stack-resident `array[64, tuple[idx: int32, dist: T]]` (with `seq` fallback only if depth > 64).
2. **Nim `{.closure.}` environment heap allocation in BVH `raycast` callback (caught by `-d:nimAllocStats`!):** Passing a capturing closure `proc(uid, curMax): T` to `raycast` caused `(allocCount: 30, deallocCount: 30)` across 30 steps. **Fix:** add `raycastNoAlloc` taking `cb: proc(userId: int32; curMaxFrac: T; ctx: pointer): T {.nimcall.}` + `ctx: pointer`, dropping steady-state allocations to exact **`(allocCount: 0, deallocCount: 0)`** across both cached frames and live BVH refresh frames.
3. **`queries.raycastSphere` L184 `t = 0` self-hit inside hollow shells:** Rays starting inside or on the inward surface of a concave outer sphere returned `t = 0`. **Fix:** add `raycastSphereSurface` with `inwardFacing: bool = false` using the exit root $t_+ = (-b + \sqrt{\Delta})/a$ when `inwardFacing = true`.
4. **`rheology.nim` L1279-L1370 Sinkhorn-Knopp & Gebhart-Oppenheim internal allocations:** `projectSymmetricViewFactors` (3 `seq`s) and `buildGrayBodyExchangeMatrix` (~8 `seq`s) allocate on every call. **Fix:** add `RadiativeEnclosureScratch` and `projectSymmetricViewFactorsZeroAlloc` / `buildGrayBodyExchangeMatrixZeroAlloc`; existing procs stay backward-compatible.
5. **`multiphysics_world.nim` L601-L625 `setRadiativeEnclosure` split-face clobbering & duplicate edges:** When a reflective baffle ($\varepsilon = 0.10$) or 6-sided rigid box uses split-face radiosity patches sharing one bulk thermal DOF `(kind, own, sub)`, L605 currently overwrites `radAmbientExchange = wAmb[i]` instead of accumulating `+= wAmb[i]`, and L614 emits self-loops (`sameSolid`) and duplicate solid-pair edges. **Fix:** zero `radAmbientExchange` on participating solids first, accumulate `+= wAmb[i]`, skip same-solid pairs, and aggregate multi-patch pairs into one canonical ascending-pair `SolidRadiativeEdge` per solid pair.
6. **`multiphysics_world.nim` L536-L574 & L3554 softening-only gating misses `tsmNone + texIsotropicExp`:** Aluminum (`KELV-1`) has active thermal expansion with constant modulus (`softeningModel.kind == tsmNone`). Gating on `hasAnyThermalSoftening()` alone would skip strain summaries, `hasSolidNonlinear`, and dry-mode PCG! **Fix:** add `hasAnyThermalExpansion*(c)` and `hasAnySoftThermoelastic*(c)` and gate all three paths on `hasAnySoftThermoelastic()`.
7. **Missing `tsmEntropicRubber` & `evalStiffnessDeriv2` in `rheology.nim`:** Helmholtz thermoelasticity requires $\phi''(T)$ for $C_{\mathbf{F}} = C_V - T \partial^2 E_{\text{el}}/\partial T^2$, and Gough-Joule rubber (`GJ-1`) requires $\phi(T) = \operatorname{clamp}(T/T_{\text{ref}}, \phi_{\min}, \phi_{\max})$. **Fix:** add `tsmEntropicRubber` to `ThermalSofteningKind` and exact analytical `evalStiffnessDeriv2` for all variants.
8. **Float32 `C_v * T` catastrophic cancellation in Helmholtz residual:** Computing `res = cv * tStar + uEl - (cv * t0 + uPrev + dW)` in `float32` loses 4-5 digits when $C_v T \gg \Delta U_{\text{el}}$. **Fix:** assemble the residual in **incremental-difference form** in `float64` inside `evalSnhThermoO1` before casting to `T`:
   $$b_k = -C_k (T_k^* - T_k^0) - \big[(U_{\text{el}}(\mathcal{S}^{n+1}, T_k^*) - U_{\text{el}}(\mathcal{S}^n, T_k^0)) + (U_{\text{comp}}(T_k^*) - U_{\text{comp}}(T_k^0)) - (E_{\text{el}}(\mathcal{S}^{n+1}, T_k^0) - E_{\text{el}}(\mathcal{S}^n, T_k^0))\big]$$
   Verified `relFirstLaw = 3.173e-16` (`f64`) and `1.386e-07` (`f32`).
9. **First-step `softStrainPrev` initialization trap:** Uninitialized `softStrainPrev` on step 0 would inject a spurious $-T^0 S_{\text{el}}(\mathcal{S}^1, T^0)$ jump. **Fix:** track `softStrainPrevValid: seq[bool]` on `MultiPhysicsCoupler[T]`, auto-seed `softStrainPrev[s] = softStrainCurr[s]` on first touch if invalid, update `softStrainPrev[s] = softStrainCurr[s]` after thermal commit, and expose `syncSoftThermoStrainPrev*(c, softs)` for prescribed-deformation adiabatic tests (`KELV-1`, `GJ-1`).
10. **Plumbing `invThermalStretch: T = T(1)` through all 4 soft-body execution paths:** Must plumb cleanly through `solveStableNeoHookeanCoupled` (scalar), `solveTetChunkWide4` (Wide-4 SIMD), `stepSoftBody` / `stepSoftBodyParallel`, `stepSoftWithWorldZeroAlloc` / `stepSoftWithWorld`, and `stepMultiphysicsWorld` (L5266-L5295), with an exact `if invThermalStretch == T(1)` fast-path preserving 100% bitwise identity with Slice 26.

---

## 3. Frozen Module API Specification (Build Slice 27)

### 3.1 `src/nim_physics/collision/queries.nim`
- Upgrade `raycast` and `sweepAabb` to fixed `array[64]` stack traversal (zero alloc for all normal trees).
- Add `raycastNoAlloc*[T: SomeFloat](tree: DynamicBvh[T]; origin, dir: Vec3[T]; maxFraction: T; cb: proc(userId: int32; curMaxFrac: T; ctx: pointer): T {.nimcall.}; ctx: pointer)`.
- Add `raycastSphereSurface*[T: SomeFloat](origin, dir, center: Vec3[T]; radius: T; maxFraction: T = T(1); inwardFacing: bool = false): RayHit[T]`.

### 3.2 `src/nim_physics/fluid/rheology.nim` (`universal-rheology3d-nim` v1.8.0)
- `RadiativeEnclosureScratch*`, `ensureEnclosureScratch*`, `projectSymmetricViewFactorsZeroAlloc*`, `buildGrayBodyExchangeMatrixZeroAlloc*`.
- `ThermalSofteningKind*`: add `tsmEntropicRubber`; add `evalStiffnessDeriv2*[T: SomeFloat](m: ThermalSofteningModel[T]; temp: T): T`.
- `ThermalExpansionKind* = enum texNone, texIsotropicExp, texIsotropicLinear`.
- `ThermalExpansionModel*[T: SomeFloat]` + `defaultThermalExpansionModel*`, `initIsoExpExpansion*`, `initIsoLinearExpansion*`, `evalThermalStretch*`, `evalThermalStretchRate*`.
- `SnhStrainSummary*`, `SnhThermoEval*`, `evalSnhThermoO1*`.

### 3.3 `src/nim_physics/fluid/view_factors.nim` (new module; extracted as `universal-view-factor3d-nim` v1.0.0)
- `QmcSamplerKind* = enum qskPrng, qskHalton4D, qskRobertsR4`.
- `RadiativePatchKind* = enum rpkQuad, rpkDisc, rpkSphere`.
- `RadiativePatch*[T: SomeFloat]` (`kind`, `thermalKind: uint8`, `thermalOwn, thermalSub: int32`, `localXform, worldXform, lastXform: Transform[T]`, `hx, hy, radius, area, emissivity: T`, `inwardFacing: bool`, `proxy: ProxyId`).
- `DynamicRadiativeEnclosure*[T: SomeFloat]` (patches, `DynamicBvh[T]`, `sampler`, `raysPerPatch`, `closedEnclosure`, `posEps, rotEps`, pre-allocated `rawF, symS, wMat, wAmb, areasBuf, epsBuf`, `RadiativeEnclosureScratch`, `refreshCount`, `cacheHitCount`).
- `initDynamicRadiativeEnclosure*`, `refreshDynamicRadiativeEnclosure*` (serial & parallel-over-patches via `ForkJoinPool`), `viewFactorMatrix*`, `exchangeMatrix*`, `ambientExchange*`.

### 3.4 `src/nim_physics/soft/{constraints,xpbd_simd,xpbd,soft_body,coupling}.nim` (`universal-snh-xpbd-nim` v1.2.0)
- Add `invThermalStretch: T = T(1)` to `solveStableNeoHookeanCoupled`, `solveTetChunkWide4`, `solveConstraintsOnce`, `solveConstraintsColoredParallel`, `stepSoftBody`, `stepSoftBodyParallel`, `stepSoftWithWorldZeroAlloc`, `stepSoftWithWorld`.
- Add `computeSnhStrainSummary*[T: SomeFloat](sb: SoftBody[T]): SnhStrainSummary` in `soft_body.nim`.

### 3.5 `src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.10.0)
- `ThermoelasticCouplingMode* = enum thmDiscreteEnthalpy, thmHelmholtzThermoelastic`.
- On `SolidThermalState[T]`: add `expansionModel*: ThermalExpansionModel[T]`, `thermoMode*: ThermoelasticCouplingMode`, `useMayerComp*: bool` (default `true`).
- On `MultiPhysicsCoupler[T]`: pre-allocated `softStrainPrev`, `softStrainCurr`, `softStrainPrevValid`, `softMu0`, `softLam0`, plus `radPairScratch` for zero-alloc multi-patch aggregation.
- Procs: `hasAnyThermalExpansion*`, `hasAnySoftThermoelastic*`, `syncSoftThermoStrainPrev*`, `updateSoftThermoSummaries*`, `syncRadiativeEnclosurePoses*`, `applyDynamicRadiativeEnclosure*`.
- `applyCoupledThermalImplicitPcg`: supports both `thmDiscreteEnthalpy` (Slice 26 bit-identical) and `thmHelmholtzThermoelastic` (incremental-difference residual + Mayer-compensated Jacobian + post-commit `softStrainPrev = softStrainCurr`).

---

## 4. Combined Pre-Flight Prototype Verification (`cycle106_slice27_preflight_proto.nim`)

Scenario (`COUP-27`): 900 K rigid heater plate -> sliding opaque reflective baffle ($\varepsilon = 0.10$, split-face radiosity sharing 1 thermal DOF, slides $x=0 \to 1.5$ m) -> 300 K thermoelastic SNH soft cube ($\alpha_L = 5\times 10^{-4}\text{ K}^{-1}$, `thmHelmholtzThermoelastic`, Mayer-compensated), 30 coupled steps (10 live BVH refreshes + 20 cached frames):

| Build Config | Precision | $W_{02}$ (closed) | $W_{02}$ (open) | $V_{\text{soft}}$ (m^3) | `relFirstLaw` | Steady Allocs | Determinism Hash |
|---|---|---|---|---|---|---|---|
| Release ARC SSE2 (`-ffp-contract=off`) | `float64` | `0.000e+00` | `0.161457` | `1.016927` | `3.173e-16` | **`(0, 0)`** | `0xf2b0dc1bdea0cdd4` |
| Release ORC SSE2 (`-ffp-contract=off`) | `float64` | `0.000e+00` | `0.161457` | `1.016927` | `3.173e-16` | **`(0, 0)`** | `0xf2b0dc1bdea0cdd4` |
| Release ARC AVX2 (`-march=native -ffp-contract=off`) | `float64` | `0.000e+00` | `0.161457` | `1.016927` | `3.173e-16` | n/a | `0xf2b0dc1bdea0cdd4` |
| Release ARC SSE2 (`-ffp-contract=off`) | `float32` | `0.000e+00` | `0.161457` | `1.016924` | `1.386e-07` | **`(0, 0)`** | `0x8a3636e86c95332f` |
| Release ORC SSE2 (`-ffp-contract=off`) | `float32` | `0.000e+00` | `0.161457` | `1.016924` | `1.386e-07` | **`(0, 0)`** | `0x8a3636e86c95332f` |
| Release ARC AVX2 (`-march=native -ffp-contract=off`) | `float32` | `0.000e+00` | `0.161457` | `1.016924` | `1.386e-07` | n/a | `0x8a3636e86c95332f` |

Split-face `radAmbientExchange` accumulation error: `0.000e+00`.

---

## 5. Frozen Build Slice 27 Numerical Invariant Gates (`tests/test_slice27.nim`)

| Gate | Description | `float64` Pass | `float32` Pass |
|---|---|---|---|
| `DVF-1` | Howell C-11, C-14, Concentric Spheres ($R_1/R_2=0.5$), 6-Face Cube (`qskHalton4D` & `qskRobertsR4`, $N=1024$): RMS $< 3\times 10^{-3}$, reciprocity $\le 10^{-13}$ / $10^{-6}$, flat diagonal $= 0$. | Exact | Exact |
| `DVF-2` | Moving reflective baffle ($\varepsilon = 0.10$, split-face sharing bulk DOF) 0% -> 100% occlusion: monotonic $F_{12}$ drop, strict `W12 == 0.0` at 100%, `ambAccumErr <= 1e-14` / `1e-6`. | Strict 0 | Strict 0 |
| `DVF-3` | Coupled dynamic-shutter transient inside live `MultiPhysicsCoupler` thermal PCG: First-Law $\le 10^{-12}$ / $10^{-5}$, Second-Law monotonicity, exact pose-dirty cache hit count. | $\le 10^{-12}$ | $\le 10^{-5}$ |
| `THEXP-1` | Free heating & cooling SNH cube volume matches $\theta(T)^3 V_0$ (`< 1e-5` f64, `< 2e-4` f32), scalar == Wide-4 SIMD (`useSimdSnh = true`). | $< 10^{-5}$ | $< 2\times 10^{-4}$ |
| `THEXP-2` | Clamped-cube thermal stress matches nonlinear SNH PK1 and linearized $-3 K_{\text{SNH}} \alpha_L \Delta T$ ($K_{\text{SNH}} = \lambda_0 - \frac{1}{3}\mu_0$). | $< 10^{-3}$ | $< 2\times 10^{-3}$ |
| `KELV-1` | Adiabatic Aluminum stretch cools ($\Delta T < 0$, within $< 1\%$ of Lord Kelvin analytical), First-Law $\le 10^{-13}$ / $10^{-6}$. | $\le 10^{-13}$ | $\le 10^{-6}$ |
| `GJ-1` | Adiabatic entropic rubber (`tsmEntropicRubber`) stretch heats ($\Delta T > 0$, $U_{\text{el}} = 0$), constant-tension heating contracts ($\Delta L < 0$), First-Law $\le 10^{-13}$ / $10^{-6}$. | $\le 10^{-13}$ | $\le 10^{-6}$ |
| `THEXP-3` | High-$\eta_{\text{th}} = 2.5$ Mayer-compensated coupled conduction + radiation inside monolithic thermal PCG converges in $\le 10$ Picard iters, First-Law $\le 10^{-13}$ / $10^{-5}$. | $\le 10^{-13}$ | $\le 10^{-5}$ |
| `COUP-27` | Simultaneous dynamic BVH baffle + active $\mathbf{F}_{\text{th}}(T)$ soft cube expansion + Helmholtz monolithic thermal PCG: First-Law $\le 10^{-12}$ / $10^{-5}$, $V_{\text{soft}} > 1.01 V_0$. | $\le 10^{-12}$ | $\le 10^{-5}$ |
| `REG-1 / ALLOC-1 / DET-1` | Disabled path 100% bitwise identical to Slice 26; `(0, 0)` steady-state allocs (cached + refresh frames, ARC & ORC); bitwise-exact `S == T1 == T4 == T8 == ARC == ORC == AVX2`. | `(0,0)` & exact | `(0,0)` & exact |
