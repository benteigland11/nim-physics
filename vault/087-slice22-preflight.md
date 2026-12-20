# 087 — Build Slice 22 Pre-Flight Spec Freeze: Multi-Phase Thermal & Interfacial CSS Marangoni + Mushy-Zone Darcy–Brinkman & Multi-Physics CFL

**Cycle:** 86 (Slot 2 — Build Slice 22 Pre-Flight Spec Freeze)
**Date:** 2026-12-19
**Target Build:** Cycle 87 (Slot 3 — Build Slice 22)
**Prototype:** `vault/prototypes/cycle86_slice22_preflight_proto.nim`
**Prior Research:** `085-multiphase-thermal-and-interfacial-marangoni.md` (Cycle 84), `086-mushy-darcy-brinkman-and-multiphysics-cfl.md` (Cycle 85)
**Structure reference:** `083-slice21-preflight.md` (Cycle 82)

---

## 1. Live Codebase Audit: 18 Integration Traps Caught Before Coding

Audited live `src/nim_physics/fluid/rheology.nim` (513 lines), `pbf_solver.nim` (4,924 lines), `multiphysics_world.nim` (4,338 lines), and `src/nim_physics.nim` (36 lines) against Notes 085 + 086. Line numbers refer to the current `main` (commit `71d0380`).

### A. Interfacial CSS & free-surface coexistence (Note 085)

1. **Trap 1 (CRITICAL — live Slice 21 CSS is blind to liquid–liquid interfaces).** `surfGrad1Worker` (`pbf_solver.nim:3186`) sums $V_j\nabla W_{ij}$ over **all** fluid neighbours. On a fully immersed 14³ droplet (cube, $\rho_1/\rho_0 \in \{1, 10\}$) the live `computeSurfaceUnityGrad` + `applyMarangoniCss` gives **droplet `sum|F_live| = 0.0000e+00 N`** and `max|grad1|` inside the droplet `5.86e-14` (`f64`) / `4.12e-05` (`f32`); the only live force (`sum|F_live| = 3.3263e-01 N`) sits on the outer cube faces, which are free surfaces because the live grid is non-periodic. The Hu–Adams interfacial tensor on the same geometry produces radial Laplace sum `-2.00183e-01 N`.
2. **Trap 2 (CRITICAL — mass-weighted CSS divergence in `marangoniFluidForceWorker`, `pbf_solver.nim:3398`).** Live formula $a_i = \sum_j m_j (\Pi_i/\rho_i^2 + \Pi_j/\rho_j^2)\nabla W$. Reproduced on the immersed droplet: at $\rho_1/\rho_0 = 1$ mass-weighted = volume-weighted (`-2.00183e-01 N`, `11.50%` Laplace error); at $\rho_1/\rho_0 = 10$ mass-weighted gives `-3.72344e-01 N` (**`64.61%`** error) while Hu–Adams volume-weighted stays `-2.00183e-01 N` (`11.50%`). Same on a **free (vacuum) two-phase droplet** (lower hemisphere = light phase, uniform $|\Delta\sigma| = 0.05$): mass-weighted radial `1.97336e-01` vs volume-weighted `1.34905e-01` (ratio 1: both `1.34905e-01`). The fix must be applied to the free-surface path too, and it is identical for single-phase.
3. **Trap 3 (CRITICAL — fluid–solid CSS reaction is mass-scaled and reads the free-surface tensor).** `applyCoupledMarangoniSolidReaction` (`multiphysics_world.nim:3355`) uses `facBase = m_i * dt / rho_i^2` and `f.scratch.marPi[i]`. If the fluid–fluid force switches to $V_i^2\Pi_i$ but the wall reaction keeps $m_i/\rho_i^2 \cdot \psi_b$, multiphase wall impulses become inconsistent. Freeze: wall pair impulse $= V_i^2 \Pi_i \nabla W_{ib}\,dt$ with $V_i = m_i/\rho_i$ (identical to today for single-phase), and the reaction must use the **sum** $\Pi_i^{\text{fs}} + \Pi_i^{\text{int}}$ once interfacial tension exists. Canonical ascending-`i` reduction stays.
4. **Trap 4 (factor 2 must not leak into the interfacial delta; free-surface delta must use the TOTAL unity gradient).** Measured on a droplet half-submerged at a free surface (pool + 3-layer bottom wall, periodic $x,z$): free-surface area $\sum V\cdot 2|\nabla 1_{\text{all}}| = 0.66275$ vs exact `0.67142` (`1.29%` err); liquid–liquid area $\sum V|\mathbf{g}_{\text{foreign}}| = 0.06518$ vs exact `0.06283` (`3.73%`); with the wrong factor 2 it is `0.13036` (2×). Because $\nabla 1_{\text{all}} \approx 0$ at a liquid–liquid interface, the free-surface term vanishes there automatically, so the two tensors simply **add**: $\Pi_i = \Pi_i^{\text{fs}}(\nabla 1_i^{\text{all}}, \delta = 2|\nabla 1|/\Xi_1) + \sum_{\beta\ne\alpha}\Pi_i^{(\alpha\beta)}(\delta = |\mathbf{g}^{(\alpha\beta)}|/\Xi_1)$. Measured droplet $F_y$: free-surface-only `-1.1290e-02 N`, combined `-1.1290e-02 N` (symmetric half-submerged droplet, so net $F_y$ is not discriminating); combined `|sum F|` `2.183e-17 N` (`f64`) / `3.466e-09 N` (`f32`).
5. **Trap 5 (triple junctions need PER-FOREIGN-PHASE colour gradients).** Note 085 defines $\mathbf{g}_i^{(\alpha\beta)}$ per foreign phase $\beta$. Accumulating one "all foreign" gradient (as prototype T2 did for the area check only) merges different interface normals at a 3-phase junction and loses the asymmetric $(\sigma_{01},\sigma_{12},\sigma_{20})$ weighting. Freeze: per-pair gradients, phases looped in fixed ascending order; **accumulate directly into `marPi[i]` per foreign phase** (zero extra memory).
6. **Trap 6 (`hasActiveMarangoni()` requires `sigmaT != 0`, `pbf_solver.nim:808`).** Constant interfacial tension ($\sigma_{0,\alpha\beta} > 0$, $\sigma_T = 0$) would be skipped, and Laplace pressure would never appear. Freeze a separate `hasActiveInterfacialTension()` that is true when any off-diagonal pair has `sigma0 != 0 or sigmaT != 0`, and gate surface-gradient/tensor build on `hasActiveMarangoni() or hasActiveInterfacialTension() or hasActiveThermalSurfaceBc()`.
7. **Trap 7 (volume definition).** Hu–Adams needs the SPH volume. Using rest-density volumes made the free-droplet mass- and volume-weighted results differ even at ratio 1 (`1.42593e-01` vs `1.34905e-01`); with $V_i = m_i/\rho_i^{\text{SPH}}$ they agree exactly (`1.34905e-01`). Freeze: $V_i = m_i / \rho_i$ with $\rho_i = \max(\text{scratch.rho}[i], 0.25\rho_{0,i})$, equal to $V_0/\phi_i$ in multiphase mode (`scratch.rho = phi * rho0`). `prepareFluidNeighbors` seeds `scratch.rho = rho0` when unset, so direct operator-level calls must run a density pass first (tests should call `step` once or fill `rho`).
8. **Trap 8 (slab vs CSR position source).** `marangoniFluidForceWorker` reads `predX/Y/Z` when `useSlab`, else `posVec`. Interfacial workers must follow the same convention in all substep paths: `stepSubstepSlab` (`:4353`), the multiphase slab branch (`:4517`), `stepSubstepCsr` (`:4735`), and `multiphysics_world.nim` (`:3947`). Positions are committed before this stage, so `pred == pos`, but the slab path still reads `predX`.

### B. Multi-phase thermal (Note 085)

9. **Trap 9 (`FluidPhaseDef[T]` object construction zeroes nested thermal defaults).** A phase created as `FluidPhaseDef[T](restDensity: ...)` has `thermal.specificHeat = 0`; `initThermalState` then stored enthalpy `≈ 2.7e-10` for `T = 270 K` (observed while building T7). Not a solver bug, but tests/examples must start from `defaultThermalPhase[T]()`. Document in the API comment.
10. **Trap 10 (disabled phase is a perfect insulator).** `thermBuildRhsDiagWorker` (`:3604`) sets `ki = 0` when `tpI.enabled == false`, and `clearyConductance` returns 0 if either `k <= 0` (`rheology.nim:273`). Live probe: phase 1 with `thermal.enabled = false` (stored `k = 1`) stayed at `400.000 K` while phase 0 stayed at `300.000 K` after 20 steps. Freeze: per-phase opt-in stays, but document that a phase must set `thermal.enabled = true` to exchange heat; MPT gates enable all phases.
11. **Trap 11 (single scalar `staticBoundaryConductivity`).** Wall conductance uses one scalar for all walls (`sbCond`), so a composite slab with different wall materials on each side cannot be represented; the prototype used `sbCond = 1e6` to approximate Dirichlet on both ends. Live multi-phase slab (10:1 k, 5:1 ρ, 8:1 cp, 60 × dt = 1e6 s): L2 rel err `1.1551e-05` (`f64`, 3074 PCG iters) / `6.2490e-04` (`f32`, 2245 iters), max|dT| `0.003 K` / `0.195 K`, profile crossing `391.3 K` next to the exact interface `390.9091 K`. Per-side wall conductivity is **out of scope** for Slice 22 (recorded in OPEN_QUESTIONS).
12. **Trap 12 (steady state needs huge dt; transient checks can look "wrong").** With dt = 2 s × 400 steps the slab was still near 350 K (diffusivity `k/(rho cp)` ~ 2.5e-7 m²/s). MPT-1 must drive to steady state with large implicit dt.
13. **Trap 13 (`liquidFrac = 1` for phases without latent heat).** `evalEnthalpyState` returns `liquidFrac = 1` whenever `latentHeat <= 0`. Live mixed-latent test: phase 1 (L = 0, 340 K) reports `liquidFrac = 1.000` while phase 0 mushy range is `[0.500, 0.778]`. Carman–Kozeny must therefore be **opt-in per phase** (`dpkMushyCarmanKozeny` requires that phase's `latentHeat > 0`). Freeze: also allow `dpkConstantPorous` (Darcy–Forchheimer with fixed K) independent of $f_l$.

### C. Darcy–Brinkman & two-way porous drag (Note 086)

14. **Trap 14 (CRITICAL — Darcy skipped when no rheology is active).** `applyRheologyImplicitPcg` returns early on `not f.hasActiveRheology()` (`pbf_solver.nim:2689`), and `applyMonolithicViscousPcg` likewise (`multiphysics_world.nim:2170`); `hasActiveRheology` only checks `rheology.kind`/`thermalVisc.kind` (`:848`). A mushy Darcy-only fluid would get **no** arrest through the viscosity solve. Freeze: `hasActiveImplicitVelocitySolve() = hasActiveRheology() or hasActiveDarcy()`; when only Darcy is active the PCG matrix is diagonal $m_i(1 + \Delta t\,\alpha_{D,i})$ and the solve reduces to the Citardauq update (one code path). `reserveFluidScratch` (`:995`) must also reserve Darcy scratch when Darcy is active.
15. **Trap 15 (density used in $\alpha_D = A_{\text{mush}}/\rho$).** Multiphase `scratch.rho[i] = phi_i * rho_{0,alpha}`; using it instead of the phase rest density scales $\alpha_D$ by $1/\phi$. Prototype: gallium $f_l = 0.5$: correct $\alpha_D = 5.2102\times10^2$; with $\rho = 0.5\rho_0$ it would be `1.0420e+03` (2×). Freeze: use `phases[phaseId[i]].restDensity` (or `cfg.restDensity`), never `scratch.rho`.
16. **Trap 16 (operator splitting error reproduced).** 1D Brinkman channel, ν = 1, dt = 0.05: Da = 0.01 (dt·α = 5): split `33.618%` vs monolithic `0.067%`; Da = 0.001 (dt·α = 50): split `42.577%` vs monolithic `0.310%`. Freeze monolithic `+ m_i dt alpha_D,i` on the diagonal of both `rheoDiagWorker` (`pbf_solver.nim:2494`, diagonal starts at `a00 = mi`) and the monolithic fluid–solid viscosity diagonal (`multiphysics_world.nim:2254`, `a00 = mi`). The Darcy diagonal is isotropic, so it adds equally to `a00, a11, a22` only.
17. **Trap 17 (two-way porous drag: per-body count, static vs dynamic frame, ordering).** Count-scaled Jacobi must use **N_B = number of fluid particles coupled to body B**, not total `dbCount`. Prototype with two bodies (48 and 16 particles): both choices conserve momentum, but total-count scaling changes the damping of the smaller body (E1/E0 `0.8449` vs `0.8431` per-body at m_f = 5 M_B). Mushy-zone drag is against a **static frame** (v_s = 0) and must not push any body; porous-rigid drag is two-way and applies only to particles coupled to a porous **dynamic** body. Apply porous rigid drag **after** the implicit viscosity solve and **before** XSPH, accumulating solid impulses into `rLinImp/rAngImp` in canonical ascending-`i` order.
18. **Trap 18 (parallel determinism, output aliasing, and three CFL implementations).** During prototyping, a worker that read neighbour velocities `vx[j]` while writing `vx[i]` produced thread-count-dependent hashes (T4/T8 differed from serial). Freeze: every Slice 22 worker writes only to its own `i` and reads inputs from buffers not written in the same pass (separate output arrays, as `marDvX/Y/Z` already does). Also `pcmMidFrame` (Design B, `pbf_solver.nim:4805`) and the multiphysics Design A+ (`multiphysics_world.nim:3472`) are separate CFL implementations; the capillary/Marangoni/buoyancy terms must be added to **all three** (`computeCflSubsteps`, Design B loop, Design A+), otherwise opt-in modes silently keep advective-only stepping.

Additional minor findings: `fluidStateHash` (`:4865`) hashes `temp`/`enthalpy` only when `hasActiveThermal()`; interfacial/Darcy-only runs still hash pos/vel, which is adequate. `cflMaxSubsteps` default 16 can clamp capillary-driven `nSub` (T7 stiff case needed 11, under 16, but a stiffer interface will clamp — the gate must check the cap). Morton sort permutes `phaseId`, masses and thermal arrays; Slice 22 introduces no new persistent per-particle arrays (all new buffers are scratch).

---

## 2. Combined Pre-Flight Prototype Verification (real runs)

Compiled with Nim 2.4.4 `-d:release --threads:on --passC:"-ffp-contract=off"`, `--mm:arc` and `--mm:orc` (outputs identical), with and without `-d:nimAllocStats` (outputs identical). Executables were written to `/tmp/c86` only.

| Test | `float64` | `float32` |
|---|---|---|
| T1 live Slice 21 CSS on immersed droplet: droplet `sum|F|` | `0.0000e+00 N` | `0.0000e+00 N` |
| T1 interfacial Hu–Adams radial (ratio 1 / 10), err vs `-2.26195e-01` | `-2.00183e-01` (11.50%) both | `-2.00184e-01` (11.50%) both |
| T1 mass-weighted on same tensor, ratio 10 | `-3.72344e-01` (64.61%) | `-3.72344e-01` (64.61%) |
| T1 `|sum F|` interfacial Hu–Adams | `4.927e-17 N` | `2.453e-08 N` |
| T1 free two-phase droplet radial: mass-weighted / volume-weighted (ratio 10) | `1.97336e-01` / `1.34905e-01` | same |
| T2 free-surface area `2|grad1|` vs exact `0.67142` | `0.66275` (1.29%) | `0.66276` (1.29%) |
| T2 liquid–liquid area `|g_foreign|` vs exact `0.06283` (wrong ×2: `0.13036`) | `0.06518` (3.73%) | `0.06518` (3.73%) |
| T3a live multi-phase slab L2 rel err / max dT | `1.1551e-05` / `0.003 K` | `6.2490e-04` / `0.195 K` |
| T3b isolated mixed latent `|dH|/H`, maxPicard | `1.576e-15`, 2 | `2.084e-08`, 2 |
| T3c disabled phase 1 mean T (phase 0 `300.000`) | `400.000 K` (insulated) | `400.000 K` |
| T4a Brinkman split / monolithic L2, Da=0.01 | `33.618%` / `0.067%` | same |
| T4a Brinkman split / monolithic L2, Da=0.001 | `42.577%` / `0.310%` | same |
| T4b gallium fl=0 arrest `|v1|` (dt=0.01) | `4.1801e-04 m/s` | `4.1801e-04 m/s` |
| T4b A_mush=1e8, fl=0: `|v1|`, finite | `1.000e-07`, true | `1.000e-07`, true |
| T5 m_f=0.5 M_B GS `|dP|`, `|dL|`, max dE/step | `1.526e-15`, `2.010e-17`, `3.331e-16` | `6.223e-07`, `7.680e-09` |
| T5 m_f=0.5 M_B Jacobi per-body N_B `|dP|`, `|dL|` | `4.578e-16`, `4.201e-17` | `2.666e-07`, `1.348e-08` |
| T5 m_f=5 M_B GS `|dP|`, `|dL|`; E1/E0 | `4.871e-16`, `3.162e-17`; `0.8426` | `7.349e-07`, `1.491e-08` |
| T5 m_f=5 M_B Jacobi per-body `|dP|`, `|dL|`; E1/E0 | `4.191e-16`, `1.684e-17`; `0.8431` | `5.623e-07`, `1.497e-08` |
| T5 m_f=5 M_B Jacobi total-count E1/E0 | `0.8449` | — |
| T6 nSub (cap 64) for 5 cases | `[3, 2, 4, 2, 1]` | `[3, 2, 4, 2, 1]` identical |
| T6 stiff capillary (ρ=100, σ=0.5): adv-only → multi-physics nSub | `2 → 4` | `2 → 4` |
| T7 combined σ0=0.05: hash, ser==T1==T4==T8 | `0x6934098de43a78fd`, true | `0x76afe4d9b4e7db61`, true |
| T7 combined σ0=0.05: maxV, nSubMax, finite, `|dH|/H` | `6.2939e-01`, 2, true, `9.706e-16` | `8.0218e-01`, 2, true, `1.526e-08` |
| T7 stiff σ0=2000 + capillary CFL: hash, identical, nSubMax, substeps | `0xbaf3235e3e406e34`, true, 11, 330 | `0x660956c3c73dfa08`, true, 11, 330 |
| T7 stiff σ0=2000: maxV, min pair distance, `|dH|/H` | `4.2017e+00`, `0.0024`, `1.092e-15` | `2.5428e+00`, `0.0072`, `3.914e-08` |
| T7 allocs over frames 6–30 (all T7 runs, ser & T4) | `(allocCount: 0, deallocCount: 0)` | same |

T7 scope (stated honestly): T7 runs on the **live** `PbfFluidSystem` (live hash grid, ContigSlab neighbour search, `ForkJoinPool`, `fluidStateHash`) with prototype Slice 22 operators layered on top: explicit conservative multi-phase harmonic conduction, interfacial Hu–Adams CSS with σ(T), Boussinesq buoyancy, explicit viscosity, Carman–Kozeny arrest, a short-range repulsion surrogate for PBF pressure, and box-wall clamps. It is **not** the full PBF pressure solve, so it verifies stability/determinism/conservation plumbing, not PBF accuracy. The stiff σ0 = 2000 case compresses pairs to min distance `0.0024` (f64) — finite and deterministic, but it shows the surrogate repulsion is not a pressure solve; the Cycle 87 gate must run inside the real PBF solver. An earlier version of T7 had a race (in-place velocity writes) that broke T4/T8 equality; after switching to separate output buffers all hashes matched (Trap 18). Also, constructing `FluidPhaseDef` without `defaultThermalPhase` initially zeroed cp (Trap 9).

---

## 3. Frozen Build Slice 22 Module API Spec

### 3.1 `src/nim_physics/fluid/rheology.nim`
```nim
type
  InterfacialTensionPairDef*[T: SomeFloat] = object
    sigma0*: T           ## Reference interfacial tension sigma_{0,ab} (N/m), default 0 (pair inactive)
    sigmaT*: T           ## d(sigma_ab)/dT (N/(m*K)), default 0
    tRef*: T             ## Reference temperature (K), default 293.15

  DarcyKind* = enum
    dpkNone                    ## Default: zero overhead
    dpkMushyCarmanKozeny       ## alpha_D = A_mush/rho0 * (1-fl)^2 / (fl^3 + epsMush); requires phase latentHeat > 0
    dpkConstantPorous          ## alpha_D = mu/(rho0*K), beta_F = C_F/sqrt(K)

  DarcyPorousDef*[T: SomeFloat] = object
    kind*: DarcyKind
    mushyCoeff*: T       ## A_mush (kg/(m^3*s)), default 1.6e6
    mushyEps*: T         ## eps_mush, default 1e-3
    permeability*: T     ## K (m^2), dpkConstantPorous
    forchheimer*: T      ## C_F, default 0

  MultiPhysicsCflDef*[T: SomeFloat] = object
    enableCapillary*: bool   ## default false
    enableMarangoni*: bool   ## default false
    enableBuoyancy*: bool    ## default false
    cCap*: T                 ## default 0.25

func defaultInterfacialTensionPair*[T](): InterfacialTensionPairDef[T]
func defaultDarcyPorous*[T](): DarcyPorousDef[T]
func defaultMultiPhysicsCfl*[T](): MultiPhysicsCflDef[T]
func evalInterfacialSigma*[T](p: InterfacialTensionPairDef[T]; temp: T): T          ## max(0, sigma0 + sigmaT*(T - tRef))
func accumInterfacialCssTensor*[T](pi: var SymMat3[T]; pair: InterfacialTensionPairDef[T]; g: Vec3[T]; temp, h, xi1, gMin: T)
  ## adds sigma_ab(T) * |g|/xi1 * (I - n x n); two-sided, NO factor 2
func evalCarmanKozenyAlpha*[T](d: DarcyPorousDef[T]; liquidFrac, rho0Rest: T): T    ## rho0Rest = phase rest density, never scratch.rho
func solveImplicitDarcyForchheimer*[T](u: Vec3[T]; dt, alphaD, betaF, sWeight: T): Vec3[T]  ## Citardauq; sWeight = m_i*w_eff (1 for static frame)
func computeMultiPhysicsCflSubsteps*[T](dt, dx, h, vMax, gMag, betaMax, dTMax, rhoMin, sigmaMax, sigmaTMax: T;
                                        cfl, cCap: T; minSub, maxSub: int; mp: MultiPhysicsCflDef[T]): int
```

### 3.2 `src/nim_physics/fluid/pbf_solver.nim`
- `PbfConfig[T]` and `FluidPhaseDef[T]`: add `darcy*: DarcyPorousDef[T]`. `PbfConfig[T]`: add `multiPhysicsCfl*: MultiPhysicsCflDef[T]`. `PbfFluidSystem[T]`: add `interfacialTensionMatrix*: seq[InterfacialTensionPairDef[T]]` (P×P symmetric, diagonal ignored), resized in `addFluidPhase` exactly like `cohesionMatrix`; setter `setPhaseInterfacialTension*(f, p, q, def)`.
- New predicates: `hasActiveInterfacialTension*`, `hasActiveDarcy*`, `hasActiveImplicitVelocitySolve*`.
- `PbfScratch[T]` new lazily reserved arrays: `darcyAlpha`, `cssVol` (V_i = m_i/rho_i); reuse `marPi` (summed tensor) and `marDvX/Y/Z`. Reserve in `reserveFluidScratch` and `addFluidPhase` when the matching feature is enabled.
- Tensor build: build `Pi_fs`; then for each foreign phase β in ascending order accumulate `Pi_int`. Force: Hu–Adams `F_i = sum_j (V_i^2 Pi_i + V_j^2 Pi_j) gradW_ij`, `dv = dt F_i / m_i`. Keep the name `applyMarangoniCss` (now also interfacial).
- Darcy: compute `darcyAlpha[i]` once per substep after thermal commit (uses updated `liquidFrac`); add `m_i * subDt * darcyAlpha[i]` to `a00, a11, a22` in `rheoDiagWorker`; RHS unchanged for static frame. Darcy-only runs go through the same PCG with zero viscosity.
- Substep order (after commit, all paths): (1) `computeSurfaceUnityGrad` if Marangoni/interfacial/surface-BC active → (2) thermal PCG → (3) `darcyAlpha` update → (4) CSS (free-surface + interfacial) → (5) implicit viscosity PCG with Darcy diagonal → (6) XSPH/vorticity/cohesion.
- CFL: `computeCflSubsteps` and the Design B loop take capillary/Marangoni/buoyancy limits when `multiPhysicsCfl` flags are set; flags default false ⇒ bit-identical legacy nSub.

### 3.3 `src/nim_physics/fluid/multiphysics_world.nim`
- Design A+ CFL adds the same multi-physics limits (dynamic-solid speed terms unchanged).
- `applyCoupledMarangoniSolidReaction`: volume-weighted wall impulse using the summed tensor (Trap 3).
- `applyMonolithicViscousPcg`: add `m_i subDt alpha_D,i` to fluid diagonal blocks; Darcy relative to static frame; guard becomes `hasActiveImplicitVelocitySolve()`.
- New `applyPorousRigidDarcyDrag` (two-way): per (fluid i, porous dynamic body B) Citardauq with `w_eff` (GS) or `m_i^-1 + N_B (m_B^-1 + ...)` (Jacobi), N_B counted per body into pre-reserved `porousCount: seq[int32]`; impulses accumulated to `rLinImp/rAngImp`; placed after viscosity, before XSPH. Porous parameters per rigid binding: `porousRigid*: seq[DarcyPorousDef[T]]` on the coupler indexed by rigid bind.
- Dynamic-boundary samples are **excluded** from interfacial colour gradients (solid is not a fluid phase) but remain in the free-surface `grad1` masking as today.

### 3.4 `src/nim_physics.nim`
No change required: `rheology`, `pbf_solver`, `multiphysics_world` are already exported, so new public symbols are visible at top level.

---

## 4. Frozen Build Slice 22 Invariant Gates (`tests/test_slice22.nim`, Cycle 87)

All gates run in `float64` and `float32`, ARC and ORC, Debug and Release (`-ffp-contract=off`).

- **MPT-1 (Multi-phase composite slab, live solver):** 10:1 k, 5:1 ρ, 8:1 cp, steady state with large implicit dt; L2 rel err `<= 1e-3` (`f64`) / `<= 2e-3` (`f32`) (pre-flight measured `1.1551e-05` / `6.2490e-04`); interface temperature within `0.5 K` of `390.9091 K`.
- **MPT-2 (Mixed latent-heat enthalpy conservation):** isolated phase-0 mushy (L = 5e4) + phase-1 (L = 0): `|dH|/H <= 1e-12` (`f64`) / `<= 1e-6` (`f32`) (measured `1.576e-15` / `2.084e-08`); `ser == T1 == T4 == T8` hashes.
- **IM-1 (Density-ratio-invariant interfacial CSS):** immersed droplet ρ ratio 1 and 10 give identical radial Laplace sums (`11.50%` err at 14³, tolerance `<= 13%`); `|sum F| <= 1e-14 N` (`f64`) / `<= 1e-7 N` (`f32`). Free two-phase droplet: volume-weighted radial equals the ratio-1 value (`1.34905e-01`) within `1e-6` relative.
- **IM-2 (Interfacial Marangoni traction & YGB direction):** linear T(x), σ_T < 0: tangential integral within `20%` of `(8/3)πR² σ_T G` (Note 085 measured `13.70%`), cold-pole direction, hot-pole migration.
- **IM-3 (Coexistence + triple junction):** free-surface area error `<= 3%` with factor 2 (measured `1.29%`), liquid–liquid area error `<= 6%` without factor 2 (measured `3.73%`); immersed droplet live free-surface-only force on droplet `== 0`; 3-phase junction `|sum F| <= 1e-14 N` (`f64`) / `<= 1e-7 N` (`f32`); `0.00 allocs/step`.
- **DB-1 (Monolithic Darcy–Brinkman):** channel Da = 0.01 and 0.001: monolithic L2 err `<= 1%`, split `>= 30%` (measured `0.067/0.310%` vs `33.618/42.577%`).
- **DB-2 (Carman–Kozeny arrest & Citardauq exactness):** fl = 0, A = 1.6e6: `|v| < 1e-3 m/s` after 1 step (measured `4.18e-04`); finite at A = 1e8 in `f32`; Darcy-only (no rheology) fluid **must** be arrested (Trap 14); Citardauq residual `<= 1e-12` (`f64`) / `<= 1e-5` (`f32`); α_D uses phase rest density (Trap 15).
- **DB-3 (Two-way porous rigid conservation):** `|dP|, |dL| <= 1e-12` (`f64`) / `<= 1e-5` (`f32`) (measured `<= 1.526e-15`, `<= 7.349e-07`), `max dE/step <= 1e-12`, GS and per-body-count Jacobi, m_f = 5 M_B, dt·α_D = 100.
- **CFL-1 (Multi-physics CFL):** stiff capillary raises nSub (measured `2 → 4`); `nSub` identical `f64`/`f32` (measured `[3,2,4,2,1]`); Darcy does not inflate nSub; all flags off ⇒ legacy nSub bit-identical; Design A/B and Design A+ all covered.
- **REG-1 (Regression):** full existing suite (`nimble test`, Slices 1–21) passes unchanged.
- **DET-1 (Determinism & zero alloc):** combined multi-phase mushy + interfacial + buoyancy + CFL scene inside the real PBF solver: `serial == T1 == T4 == T8` `fluidStateHash` identical, `(allocCount: 0, deallocCount: 0)` after warmup, ARC == ORC.

---

## 5. Cartograph Audit & Frozen Slice 22 Reuse / Upgrade Plan

- `.cartograph/departments -> /home/box/.local/share/cartograph/Departments` (only `woodworking`, no physics department) and `.cartograph/library -> .../Widget_Library` are linked.
- Searched library `widget.json` files for `darcy|kozeny|porous|mushy|brinkman|cfl|capillary|marangoni|enthalpy|interfacial|surface tension`: only the three widgets below match. Current versions (from `widget.json` `meta.version` / `changelog.json`):
  - `universal-rheology3d-nim` **v1.2.0** — src `rheology3d_lib.nim` (486 lines), tests `test_rheology3d.nim` (146 lines, suites through "v1.2.0 thermal buoyancy, CSS Marangoni & surface thermal BCs").
  - `universal-pbf-fluid3d-nim` **v1.6.0** — src `pbf_fluid3d_lib.nim` (3,309 lines), tests `test_pbf_fluid3d.nim` (313 lines, includes v1.3.0 multiphase/CFL, v1.5.0 thermal PCG, v1.6.0 thermal expansion/CSS/surface BC).
  - `universal-fluid-coupling3d-nim` **v1.4.0** — src `fluid_coupling3d_lib.nim` (662 lines), tests `test_fluid_coupling3d.nim` (97 lines, includes v1.4.0 dynamic-boundary grad1 masking & CSS Marangoni reaction).
  - Reused unchanged: `universal-fork-join-pool-nim` (v1.2.0), `universal-fp-state-hash-nim` (v1.0.0), `universal-simd4-nim` (v1.0.0). No new widget needed.
- **Frozen upgrades (Cycle 87, after `nimble test` passes; validate + checkin only; no production deployment/release/merge changes; never edit `.cartograph/library/` directly):**
  1. `universal-rheology3d-nim` `v1.2.0 -> v1.3.0`: add `InterfacialTensionPairDef`, `DarcyKind/DarcyPorousDef`, `MultiPhysicsCflDef`, defaults, `evalInterfacialSigma`, `accumInterfacialCssTensor`, `evalCarmanKozenyAlpha`, `solveImplicitDarcyForchheimer`, `computeMultiPhysicsCflSubsteps` + unit tests (Citardauq residual, nSub parity) + example.
  2. `universal-pbf-fluid3d-nim` `v1.6.0 -> v1.7.0`: add interfacial pair table, Hu–Adams volume-weighted CSS (free-surface + interfacial), `darcyAlpha` scratch, monolithic Darcy diagonal in implicit viscosity, Darcy-only path, opt-in multi-physics CFL in Design A/B + invariant tests.
  3. `universal-fluid-coupling3d-nim` `v1.4.0 -> v1.5.0`: volume-weighted fluid–solid CSS wall impulse helper, monolithic Darcy diagonal helper for coupled viscous PCG, two-way porous rigid drag impulse (GS + per-body count-scaled Jacobi) + unit tests.

---

## 6. Cycle 87 Build Order

1. `rheology.nim` pure types/evaluators. 2. `pbf_solver.nim`: interfacial CSS + Hu–Adams switch, Darcy (alpha, diagonal, gating), CFL. 3. `multiphysics_world.nim`: wall reaction, monolithic diagonal, porous rigid drag, Design A+. 4. `tests/test_slice22.nim` gates above. 5. Regression `nimble test`. 6. Cartograph validate/checkin. 7. Note `088-slice22-build-results.md`.
