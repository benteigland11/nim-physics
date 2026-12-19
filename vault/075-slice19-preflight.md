# 075 — Build Slice 19 Pre-Flight Specification: Viscoplastic/Granular Rheology, Persistent Soft–Articulation Warm-Starting & Unified Coupled Multiphase XSPH/Cohesion

- **Cycle:** 74 (Slot 2 — Pre-Flight Spec Freeze for Build Slice 19)
- **Date:** 2026-12-19
- **Upstream Research:** `073-viscoplastic-granular-pbf-and-non-newtonian-rheology.md` (Cycle 72), `074-sa-warmstart-and-coupled-multiphase-xsph.md` (Cycle 73)
- **Pre-Flight Prototype:** `vault/prototypes/cycle74_slice19_preflight.nim` (verified in Nim 2.4.4 Release across `float64` & `float32`, SSE2 ARC `-d:nimAllocStats`, AVX2 ARC, and SSE2 ORC `-d:nimAllocStats`)

---

## 1. Executive Summary

Build Slice 19 (Cycle 75, Slot 3) lands three orthogonal, empirically verified capabilities across Layer 6 (`src/nim_physics/fluid/`) and three Cartograph widgets while maintaining **100% backward compatibility** with all 19 existing `nimble test` suites (350/350 tests):

1. **Unified Non-Newtonian Viscoplasticity & Granular Friction (`rheology.nim` + `pbf_solver.nim`):**
   - Pure-math constitutive rheology module `src/nim_physics/fluid/rheology.nim` (Newtonian, Ostwald–de Waele Power-Law, Papanastasiou Bingham, Herschel–Bulkley, Drucker–Prager / Jop et al. 2006 $\mu(I)$, symmetric $3\times 3$ block inversion, and Macklin 2014 pairwise Coulomb granular friction).
   - Matrix-free **Weiler et al. (2018)** $3\times 3$ Block-Jacobi PCG over **both** `ContigSlab + Simd4` (Wendland C2 fast path) **and** CSR fallback (all kernels), with deterministic 64-element chunk dot reductions and `0.00 allocs/step` under ARC & ORC.
   - Position-based **Macklin et al. (2014)** Jacobi pairwise granular contact + static/kinetic Coulomb friction for dry cohesionless sand alongside continuum Drucker–Prager for wet cohesive slurries/mud.
2. **Persistent Soft–Articulation Contact Warm-Starting (`multiphysics_world.nim`):**
   - Zero-alloc $O(C_{\text{prev}} + C_{\text{curr}})$ double-buffered sorted two-pointer merge (`SaWarmEntry[T]`) over canonical 64-bit `(aIdx, lIdx, sIdx, vIdx)` keys with Duff (2017) ONB tangent reprojection.
   - XPBD resting-contact bounce guard (`rest > T(0) and vn0 < -restThresh`) + Hertz-capped Baumgarte (`softArtMaxBiasRate = T(24.0)`) + `dtRatio = clamp(subDt / saPrevSubDt, 0.25, 2.0)` eliminating 4× CFL jump velocity spikes.
3. **Unified Multiphase Cleary XSPH, Vorticity Confinement & Akinci Cohesion inside `MultiPhysicsCoupler[T]` (`multiphysics_world.nim`):**
   - Opt-in `enableFluidXsphCohesion: bool = false` pass running immediately after Step 6 on fresh `ffSlab` / CSR neighbor graphs, reusing existing `PbfScratch[T]` SoA buffers (0 new fields), conserving $\mathbf{P}$ to machine epsilon at 10:1 density ratios in both Slab and CSR, serial and `ForkJoinPool` parallel.

---

## 2. Live Codebase Audit — 8 Integration Traps Caught & Resolved

Auditing `src/nim_physics/fluid/{pbf_solver,multiphysics_world,kernels}.nim`, `src/nim_physics.nim`, and `tests/test_slice{17,18}_*.nim` caught eight concrete integration traps before Cycle 75:

1. **Trap 1 — Multiphase Pressure Formula for Drucker–Prager:**
   `fluidPressureAt` computes `-cfg.restDensity * lam[i] / (particleMass * subDt^2)`. Because multiphase volume-fraction XPBD-PBF uses uniform rest volume $V_0 = \Delta x^3$ across all phases, `p_i = -lam[i] / (vol0 * subDt^2)` is universally exact for both single-phase and multiphase without touching phase densities.
2. **Trap 2 — Zero-Alloc Lazy Rheology Scratch Reservation:**
   Adding PCG buffers (`gdot, muEff, vol, diagInv, vx..vz, bx..bz, rx..rz, zx..zz, px..pz, apx..apz, chunkSums`) directly to `PbfScratch[T]` could waste memory on XSPH-only fluids or trigger steady-state allocations if `cfg.rheology` is mutated after `initPbfFluid`. **Fix:** Provide `ensureRheologyScratch(f, nf)` called from `reserveFluidScratch` whenever any rheology is active, from `addFluidPhase` if `def.rheology.kind != rkNone`, and as a size-checked guard at the top of `solveRheologyPcg`. Steady-state stepping guarantees `(allocCount: 0, deallocCount: 0)` in ARC & ORC.
3. **Trap 3 — Non-Wendland C2 & CSR Fallback Parity for Rheology:**
   `useSlab` is only active for `fkWendlandC2` + `psmJacobi`. If a caller disables `useSlabSimd` or picks `fkCubicSpline` / `fkPoly6Spiky`, rheology must still execute identically via the CSR fallback using `evalGradW`. Verified in `cycle74_slice19_preflight.nim`: Slab+Simd4 vs CSR agrees to **`4.443e-16 m/s`** (`f64`) / **`2.385e-07 m/s`** (`f32`).
4. **Trap 4 — Macklin (2014) Granular Friction Must Run Before `f.pos[i] = pred[i]`:**
   Tangential Coulomb slip clamps relative substep displacement `(pred_i - pos_i) - (pred_j - pos_j)`. Running it after `f.pos[i]` is overwritten would zero out tangential friction! It must run inside `stepSubstepSlab` / `stepSubstepCsr` immediately after PBF pressure iterations and **before** committing `vel = (pred - pos) * invSubDt; pos = pred`.
5. **Trap 5 — Stale `f.scratch.velX/Y/Z` inside `stepMultiPhysicsImpl`:**
   Live `multiphysics_world.nim` lines 1656–1660 (Step 6a) commit `f.vel[i]` and `f.pos[i]` from `predX/Y/Z` **without** packing `f.scratch.velX/Y/Z`, and Step 6b (CSR) doesn't pack `predX/Y/Z` or `velX/Y/Z`. Both `applyUnifiedFluidXsphCohesion` and coupled rheology PCG **must** pack `predX/Y/Z` and `velX/Y/Z` from `f.pos` / `f.vel` before dispatching SoA workers.
6. **Trap 6 — Double-Counting Cohesion in `MultiPhysicsCoupler[T]`:**
   Step 7 applies uniform single-phase `surfaceTensionGamma` while `applyUnifiedFluidXsphCohesion` applies per-phase `f.cohesionMatrix`. Keeping `enableFluidXsphCohesion = false` by default preserves 100% bitwise compatibility with Slice 16–18 tests; when enabled on a multiphase fluid with `cohesionMatrix`, users leave `surfaceTensionGamma = 0` (or use `surfaceTensionGamma > 0` solely for explicit curvature).
7. **Trap 7 — Early-Return Cache Leak in `resolveSoftArtContacts`:**
   Just like `resolveRigidArtContacts` swaps `raWarmPrev`/`raWarmCurr` before returning when `raContacts.len == 0`, `resolveSoftArtContacts` **must** clear `saWarmCurr`, zero `saWarmHits`, swap `saWarmPrev`/`saWarmCurr`, and update `saPrevSubDt = subDt` on **every** early return (`ns == 0 or na == 0` and `saContacts.len == 0`) so stale impulses cannot fire after separation.
8. **Trap 8 — Precision-Aware Vorticity Epsilon & `isBounce` Gate:**
   - `vortNormEps = when T is float32: T(1e-4) else: T(1e-7)` prevents `float32` cancellation-noise unit-vector flips on symmetric grids.
   - `isBounce = rest > T(0) and vn0 < -restThresh` prevents XPBD elastic pullback from wiping out resting soft–articulation warm hits (`0% -> 100%` hit rate) while preserving exact restitution `e = 0.750000` on real impacts.

---

## 3. Verified Pre-Flight Combined Prototype Results (`vault/prototypes/cycle74_slice19_preflight.nim`)

Compiled with Nim 2.4.4 Release (`-d:release --threads:on --passC:"-ffp-contract=off"`) across **SSE2 ARC** (`-d:nimAllocStats`), **AVX2 ARC**, and **SSE2 ORC** (`-d:nimAllocStats`), running **3:1 multiphase Bingham mud + Newtonian oil + Cleary XSPH + Akinci inter-phase cohesion** simultaneously:

| Check | `float64` | `float32` | Verdict |
|---|---|---|---|
| **Slab+Simd4 vs CSR Parity** (`N=128`, 3:1 Bingham + Newtonian + XSPH + Cohesion) | `it=40/40`, **`max|dv| = 4.443e-16`** | `it=15/15`, **`max|dv| = 2.385e-07`** | Machine-epsilon parity |
| **Zero-G Combined Momentum Conservation** (`Slab` & `CSR`) | **`|dP| = 2.751e-11`** (both) | **`|dP| = 2.419e-05`** (both) | Exact momentum conservation |
| **Thread Determinism** (`Serial == T1 == T4 == T8`) | **`true`** | **`true`** | Bitwise exact |
| **Cross-ISA & GC Determinism** (`SSE2 ARC == AVX2 ARC == SSE2 ORC`) | **`558673DE2A1965CD`** | **`AB58DC07F8B47A81`** | Bitwise exact across all 3 builds |
| **Steady-State Heap Allocations** (`Serial` & `T=4`, ARC & ORC) | **`(0, 0)`** | **`(0, 0)`** | Zero allocations |

*(Upstream Cycle 72 `073` & Cycle 73 `074` empirical numbers — 98.3% Bingham channel block, `0.000e+00` rigid-rotation invariance, `12.7° -> 31.8° -> 36.5°` dry sand repose, `13.5–23.0×` lower 2-link arm error, `4.00×` CFL jump spike reduction, `2.31–2.49×` coupled oil–water KE damping — remain unchanged and verified.)*

---

## 4. Exact Frozen Module API Specifications for Build Slice 19

### 4.1 New Module: `src/nim_physics/fluid/rheology.nim` (re-exported by `src/nim_physics.nim`)

```nim
type
  FluidRheologyKind* = enum
    rkNone             ## Default: XSPH-only fast path (0 overhead)
    rkNewtonian        ## Constant dynamic viscosity mu0
    rkPowerLaw         ## Ostwald-de Waele: K * max(gdot, 1e-4)^(n - 1)
    rkBingham          ## Papanastasiou Bingham: muP + tauY * pap(m, gdot)
    rkHerschelBulkley  ## Papanastasiou HB: K * gdot^(n-1) + tauY * pap(m, gdot)
    rkDruckerPrager    ## Granular: tauY(p) = c_g + mu(I)*max(p,0), muEff = muP + tauY*pap(m, gdot)

  FluidRheologyDef*[T: SomeFloat] = object
    kind*: FluidRheologyKind
    viscosity*: T       ## Newtonian mu0 or Bingham/DP plastic viscosity muP (Pa*s)
    consistencyK*: T    ## Power-law / HB consistency K (Pa*s^n)
    flowIndexN*: T      ## Flow index n (1.0 = Bingham, <1 shear-thinning, >1 shear-thickening)
    yieldStress*: T     ## Static yield stress tauY0 or granular cohesion c_g (Pa)
    frictionMuS*: T     ## Drucker-Prager static friction tan(phi)
    frictionMu2*: T     ## Optional Jop et al. (2006) mu(I) upper friction (<= muS disables)
    inertialI0*: T      ## Reference inertial number I0 (default 0.279)
    regM*: T            ## Papanastasiou regularization m (s), default 100.0
    muMin*: T           ## Lower viscosity clamp (Pa*s), default 0.0
    muMax*: T           ## Upper viscosity clamp (Pa*s), default 1e4
    boundarySlip*: T    ## 1.0 = full no-slip static wall viscosity, 0.0 = free-slip wall

  GranularFrictionDef*[T: SomeFloat] = object
    enabled*: bool      ## Default: false (0 overhead when disabled)
    muStatic*: T        ## Static Coulomb friction coefficient (e.g. tan(phi))
    muKinetic*: T       ## Kinetic Coulomb friction coefficient (<= muStatic)
    grainDiameter*: T   ## Effective hard-sphere contact diameter (0 => cfg.particleSpacing)
    iterations*: int    ## Jacobi position-based granular iterations per substep (default: 2)
    omega*: T           ## Jacobi under-relaxation factor (default: 0.5)

  SymMat3*[T: SomeFloat] = object
    xx*, xy*, xz*, yy*, yz*, zz*: T

func defaultRheology*[T: SomeFloat](): FluidRheologyDef[T]
func defaultGranularFriction*[T: SomeFloat](): GranularFrictionDef[T]
func papFactor*[T: SomeFloat](m, gdot: T): T {.inline.}
func evalEffectiveViscosity*[T: SomeFloat](
  r: FluidRheologyDef[T]; gdot, pressure, restDensity, particleSpacing: T
): T {.inline.}
func evalStrainRateInvariant*[T: SomeFloat](
  l00, l01, l02, l10, l11, l12, l20, l21, l22: T
): T {.inline.}
func invertSymMat3*[T: SomeFloat](a: SymMat3[T]): SymMat3[T] {.inline.}
func mulSymMat3Vec3*[T: SomeFloat](a: SymMat3[T]; x, y, z: T): tuple[x, y, z: T] {.inline.}
func evalMacklinGranularPair*[T: SomeFloat](
  dx, dy, dz, relDispX, relDispY, relDispZ: T;
  dGrain, wI, wJ, muStatic, muKinetic: T
): tuple[hasContact: bool; dpIx, dpIy, dpIz: T] {.inline.}
```

### 4.2 `src/nim_physics/fluid/pbf_solver.nim` Additions (100% Backward-Compatible Defaults)

```nim
# FluidPhaseDef[T] addition (default rkNone preserves existing constructors):
  FluidPhaseDef*[T: SomeFloat] = object
    restDensity*: T
    xsphViscosity*: T
    vorticityEps*: T
    rheology*: FluidRheologyDef[T]  # default: defaultRheology[T]() (kind = rkNone)

# PbfConfig[T] additions:
    rheology*: FluidRheologyDef[T]            ## Default: defaultRheology[T]() (rkNone)
    rheologyMaxIters*: int                    ## Default: 40
    rheologyTol*: T                           ## Default: 1e-5 (f32) / 1e-9 (f64)
    granular*: GranularFrictionDef[T]         ## Default: defaultGranularFriction[T]() (disabled)

# PbfScratch[T] additions (lazily reserved via ensureRheologyScratch):
    rheoGdot*, rheoMuEff*, rheoVol*: seq[T]
    rheoDiagInv*: seq[SymMat3[T]]
    pcgVx*, pcgVy*, pcgVz*: seq[T]
    pcgBx*, pcgBy*, pcgBz*: seq[T]
    pcgRx*, pcgRy*, pcgRz*: seq[T]
    pcgZx*, pcgZy*, pcgZz*: seq[T]
    pcgPx*, pcgPy*, pcgPz*: seq[T]
    pcgApx*, pcgApy*, pcgApz*: seq[T]
    pcgChunkSums*: seq[T]

# PbfFluidSystem[T] telemetry addition:
    lastRheologyIters*: int                   ## PCG iterations executed in most recent substep

# Exported helpers:
proc hasActiveRheology*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.}
proc ensureRheologyScratch*[T: SomeFloat](f: var PbfFluidSystem[T]; n: int)
proc applyRheologyImplicitPcg*[T: SomeFloat](
  f: var PbfFluidSystem[T]; subDt: T; useSlab: bool; pool: ptr ForkJoinPool
): int
```

### 4.3 `src/nim_physics/fluid/multiphysics_world.nim` Additions (100% Backward-Compatible Defaults)

```nim
# Persistent Soft-Articulation Warm-Start Cache entry:
  SaWarmEntry*[T: SomeFloat] = object
    key*: uint64        ## Canonical (aIdx<<48)|(lIdx<<36)|(sIdx<<24)|(vIdx&0xFFFFFF)
    normal*: Vec3[T]
    jn*, jt1*, jt2*: T

# MultiPhysicsConfig[T] additions:
    enableSoftArtWarmStart*: bool        ## Default: true
    softArtWarmStartScale*: T            ## Default: 0.95
    softArtRestitutionThresh*: T         ## Default: 0.25
    softArtMaxBiasRate*: T               ## Default: 24.0 Hz (Hertz-capped Baumgarte; 0 = uncapped)
    softArtUseDtRatio*: bool             ## Default: true (scales warm impulses by clamp(subDt/prevSubDt, 0.25, 2.0))
    enableFluidXsphCohesion*: bool       ## Default: false (opt-in unified Cleary XSPH + Vort + Akinci cohesion)

# MultiPhysicsCoupler[T] additions:
    saWarmPrev*, saWarmCurr*: seq[SaWarmEntry[T]]
    saPrevSubDt*: T
    saWarmHits*: int

# Exported helper:
proc applyUnifiedFluidXsphCohesion*[T: SomeFloat](
  f: var PbfFluidSystem[T]; subDt: T; useSlab: bool; pool: ptr ForkJoinPool
)
```

*(Inside `stepMultiPhysicsImpl`: after Step 6 commits `f.pos`/`f.vel`, if `hasActiveRheology(f)`, run `applyRheologyImplicitPcg(f, subDt, useSlab, pool)`; then if `c.cfg.enableFluidXsphCohesion`, run `applyUnifiedFluidXsphCohesion(f, subDt, useSlab, pool)`; then continue to Step 7 & Step 8.)*

---

## 5. Numerical Invariant Test Plan (`tests/test_slice19_rheology_warmstart_xsph.nim`)

All tests run in **both `float64` and `float32`** (plus ARC/ORC zero-alloc and `Serial == T1 == T4 == T8` determinism):

| ID | Pillar | Invariant / Pass Gate |
|---|---|---|
| **RHEO-1** | Rheology | **10:1 Multiphase Bingham + Newtonian Momentum Conservation:** `|dP| < 1e-9` (f64) / `< 5e-4` (f32), `|dL| < 1e-9` (f64) / `< 5e-4` (f32), `KE_final < KE_init`. |
| **RHEO-2** | Rheology | **Rigid-Body Rotation Invariance:** Spinning Bingham droplet ($\omega = 3$ rad/s) achieves `max|dv| < 1e-13` (f64) / `< 1e-6` (f32). |
| **RHEO-3** | Rheology | **Analytical 3D Channel (Poiseuille) & Bingham Yield Blocking:** Newtonian flows cleanly; Bingham with $\tau_y > \tau_w$ blocks **>= 95%** of peak Newtonian velocity; Power-Law shear-thinning ($n=0.5$) flows faster than shear-thickening ($n=1.5$) at identical $K$. |
| **RHEO-4** | Rheology | **Granular Column Collapse (Dry vs Cohesive):** Water spreads flat ($\theta < 5^\circ$); cohesive Drucker–Prager wet sand holds slope ($\theta > 18^\circ$); Macklin (2014) dry sand increases repose angle monotonically with $\mu$ ($\theta_{\mu=0.58} > \theta_{\mu=0.36} > \theta_{\mu=0} + 10^\circ$). |
| **RHEO-5** | Rheology | **Slab+Simd4 vs CSR Fallback Parity:** Combined 3:1 Bingham+Newtonian+XSPH+Cohesion `max|dv| < 1e-13` (f64) / `< 1e-5` (f32). |
| **RHEO-6** | Rheology | **Parallel Determinism & Zero-Alloc:** `Serial == T1 == T4 == T8` bitwise-exact hash & `0` steady-state heap allocations. |
| **SA-WS-1** | Warm-Start | **2-Link Articulated Arm Convergence:** Warm-started `iters=2` matches cold `iters=16` joint angle `q0` within `5e-4 rad` (at least **5×** lower error than cold `iters=2`) with **>= 95%** warm hit rate. |
| **SA-WS-2** | Warm-Start | **20° Inclined Articulated Ramp Static Friction:** Warm-started `iters=1` cuts slide error vs `iters=16` by **>= 5×** over cold `iters=1`. |
| **SA-WS-3** | Warm-Start | **Zero-G Conservation & Poisoned Bounce Guard:** Active warm-start preserves `|dP| < 1e-12, |dL| < 1e-12` (f64) / `< 1e-5` (f32); poisoned `jn=500` on `vn0=-2.0, rest=0.75` is skipped (`saWarmHits == 0`) with exact `vOut = 1.500 m/s`. |
| **SA-WS-4** | Warm-Start | **Variable-`subDt` CFL Jump Spike Elimination:** 4× `subDt` drop with `softArtMaxBiasRate = 24.0` + `dtRatio` cuts `postJumpMaxVy` by **>= 2.5×** vs uncapped Baumgarte, with `0` steady-state allocations. |
| **MP-XSPH-1** | Coupled XSPH | **10:1 Multiphase Zero-G Conservation (Slab & CSR):** `|dP| < 1e-11` (f64) / `< 1e-4` (f32) in both Slab and CSR. |
| **MP-XSPH-2** | Coupled XSPH | **Oil–Water + Submerged Rigid + Soft KE Damping & Separation:** Unified Cleary XSPH + `cohesionMatrix` damps fluid KE by **>= 1.8×** over baseline while preserving buoyant phase separation. |
| **MP-XSPH-3** | Combined | **All-3-Pillars Combined 4-Paradigm Determinism & Zero-Alloc:** Multiphase Bingham+Oil + Rigid + Soft + 2-Link Art + `SaWarmCache` + `enableFluidXsphCohesion` + All-Paradigm CFL: `Serial == T1 == T4 == T8` bitwise-exact & `0` steady-state allocations. |

---

## 6. Cartograph Registry Audit & Build Slice 19 Deliverables

Searched `.cartograph/library/` (`rg -i "rheolog|visco|bingham|granular|drucker|papanastasiou|warm|cohesion|xsph"` across all `widget.json`):
- **Existing widgets reused:** `universal-pbf-fluid3d-nim` (`v1.3.0`), `universal-fluid-coupling3d-nim` (`v1.1.0`), `universal-featherstone-aba-nim` (`v1.1.0`), `universal-snh-xpbd-nim`, `universal-simd4-nim`, `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`, `universal-morton3d-nim`, `universal-onb3d-nim`.
- **No existing rheology/granular or Soft–Articulation warm-start widget exists.**
- **Build Slice 19 Cartograph Actions (Cycle 75):**
  1. **Create, validate & check in `universal-rheology3d-nim` `v1.0.0`** (`cartograph create rheology3d --domain universal --language nim`) containing `FluidRheologyKind`, `FluidRheologyDef[T]`, `GranularFrictionDef[T]`, `SymMat3[T]`, `papFactor`, `evalEffectiveViscosity`, `evalStrainRateInvariant`, `invertSymMat3`, `evalMacklinGranularPair`, thorough unit/invariant tests, and offline example.
  2. **Upgrade, validate & check in `universal-pbf-fluid3d-nim` `v1.3.0 -> v1.4.0`** with Weiler (2018) Block-Jacobi PCG viscoplasticity (Slab+Simd4 & CSR) and Macklin (2014) Jacobi granular friction.
  3. **Upgrade, validate & check in `universal-fluid-coupling3d-nim` `v1.1.0 -> v1.2.0`** with `SaWarmEntry[T]` / canonical two-pointer merge + Hertz-capped Baumgarte helper and unified multiphase Cleary XSPH / Akinci cohesion kernel.
