# Note 255 — Slice 64 spec freeze: 3D granular DEM (`granular/dem.nim`)

*Cycle 254 (Slot 2 — Build Slice 64 pre-flight spec freeze, Even Creative Track). 2026-12-28.* Builds on Notes 253 (models, sources) and 254 (probe measurements).

## 0. Scope decision for this wake
The Janssen column probe, carried over from Slot 1, is **not run here**. A meaningful column needs the full DEM loop (walls, history, neighbor list), which is the build itself. Janssen therefore becomes a build-time **fit-form gate** with thresholds fixed below *before* the run, so nothing gets tuned after the fact. This is recorded so the build does not mistake it for a measured result.

## 1. Files
- NEW `src/nim_physics/granular/dem.nim`: `GranularSystem[T]`, materials, neighbor list, contact history, substep kernel, rigid coupling helpers.
- NEW widget `cg/universal_hertz_mindlin_contact_nim/` (extracted in the build, imported by dem.nim): pure contact law plus the α(e) solver, t_c and the dt advisor.
- `dynamics/world.nim`: `granularSystems*: seq[GranularSystem[T]]` (same pattern as `mpmSystems`), the hook, and a hash term.
- `dynamics/snapshot.nim`: an active granular system counts in `hasActiveOptionalSubsystem` (snapshot.nim:475), so saving returns `seUnsupportedActiveSubsystem` unless allowPartial. No GRAN chunk this slice (OQ-S64-4).
- NEW `tests/test_slice64_granular_dem.nim`, `examples/granular_hopper.nim`, bench entry `granular_pour`, and the `src/nim_physics.nim` re-export.

## 2. Public API (frozen)
```nim
type
  GranularMaterial*[T] = object
    youngs*, poisson*, density*: T
    restitution*: T          # e in (0,1]; alpha solved by bisection (Note 254 §1)
    friction*: T             # mu_s (Coulomb, tangential)
    rollingFriction*: T      # mu_r (type-C cap M = mu_r * Rr * Fn)
    twistingFriction*: T     # 0 disables twisting
  GranularConfig*[T] = object
    stiffnessScale*: T       # multiplies E (and so G); default 1; never applied silently
    stepsPerContact*: int    # default 20 (DEM h = t_c(vRef)/stepsPerContact)
    vRef*: T                 # reference impact speed for the dt advisor; default 1 m/s
    skin*: T                 # Verlet skin; default 0.3 * rMax
    gravity*: Vec3[T]        # default: inherit world gravity
    collideWithBodies*: bool # default true (two-way)
  GranularHandle* = distinct int32

proc initGranularConfig*[T](): GranularConfig[T]
proc addGranularSystem*[T](w: var PhysicsWorld[T]; cfg: GranularConfig[T]): GranularHandle
proc addGranularMaterial*[T](w: var PhysicsWorld[T]; g: GranularHandle; m: GranularMaterial[T]): int  # material id
proc addGrain*[T](w: var PhysicsWorld[T]; g: GranularHandle; pos: Vec3[T]; radius: T;
                  material = 0; vel = vec3(0,0,0); omega = vec3(0,0,0)): int32
proc grainCount*, grainPosition*, grainVelocity*, grainOmega*, grainRadius*
proc granularContactCount*[T](w: PhysicsWorld[T]; g: GranularHandle): int
proc granularKineticEnergy*[T](w: PhysicsWorld[T]; g: GranularHandle): T  # translational + rotational
proc granularMomentum*[T](w: PhysicsWorld[T]; g: GranularHandle): Vec3[T]
proc granularTimestep*[T](w: PhysicsWorld[T]; g: GranularHandle): tuple[hDem, tContact: T; substepsPerWorldSubstep: int]
proc granularStats*[T](w: PhysicsWorld[T]; g: GranularHandle): GranularStats  # neighbor rebuilds, max overlap ratio, pairs
```
Errors: adding a grain with radius ≤ 0 or non-finite input raises `ValueError`, and so does a restitution outside (0,1]. This is the S63-3 lesson: validate non-finite inputs at the API boundary.

## 3. Physics kernel (frozen)
- Pair parameters: E*, G*, R*, m*, and α from the material pair. Mixed materials combine E* and G* with the standard series formula, and e as the geometric mean.
- **Normal force:** F_n = k_h δ^{3/2} + α √(m* k_h) δ^{1/4} v_n (Tsuji), clamped ≥ 0. k_h = (4/3)E*√R*.
- **Tangential force:** a 3-D displacement spring ξ.
  1. Each DEM step, project ξ onto the current tangent plane and rescale it to its old length (LIGGGHTS rotation).
  2. Add ξ += u_t h, where u_t is the tangential relative velocity at the contact point including ω × r.
  3. F_t = −k_t ξ with k_t = 8G*√(R*δ).
  4. If |F_t| > μ F_n, set F_t = μ F_n F_t/|F_t| and ξ = −F_t/k_t.
  This is the displacement variant chosen in Note 254 §2.
- **Rolling, type C:** a rolling spring θ_r accumulates relative rolling rotation, M_r = −k_r θ_r, capped at μ_r R_r F_n, with R_r = R*. The k_r constant is taken **from the Ai et al. 2011 paper at build time**. If the paper's expression cannot be confirmed, k_r is exposed as a config value with a documented default, and the vault records which one was used. The value is not to be guessed in code.
- **Twisting:** spring-capped like LAMMPS `twisting marshall`, with constants copied from the LAMMPS docs at build time (same rule). Disabled when `twistingFriction = 0`.
- **Integrator:** symplectic Euler per DEM step (Note 254 measured it). Forces are evaluated, then v and ω are updated, then x. Grain rotation is tracked only as ω, with no orientation state for spheres. OQ-S64-1 (Verlet variant) is deferred.
- **Neighbor list:** `universal-spatial-hash3d-nim` is queried at radius 2r_max + skin. The list is rebuilt when the maximum displacement since the last rebuild exceeds skin/2. Candidate pairs come back sorted canonically (a < b) from the widget. The plain `import` is required (OQ-S64-6).
- **Contact history:** flat sorted arrays keyed by (a, b), with wall/body contacts keyed (a, −1 − bodyIdx). Each DEM step, a sorted merge keeps entries for touching pairs and zeroes new ones. There is no Table, so iteration is deterministic.

## 4. World integration (frozen)
- **Hook:** `stepPostSolveSubsystemsSubstep` (world.nim:6429) gains `if w.granularSystems.len > 0: w.stepGranularSubstep(h)` after MPM. `hasActivePostSolveSubsystems` adds `granularSystems.len > 0`, so `canRunIslandParallel` falls back to the serial path. That makes serial and stepParallel identical by construction. Gate S64-8 checks it.
- **Substeps:** nSub = ceil(h / hDem), and the DEM steps by h/nSub, where hDem = t_c(vRef, stiffest pair, smallest grain) / stepsPerContact. It is recomputed only when materials or radii change.
- **Rigid coupling:** grain vs. every collidable body shape uses the existing `testVertexVsShape(pos, radius, shape, xf)` (soft/coupling.nim:24) for normal and penetration. The same Hertz–Mindlin law applies with R₂ = ∞ (wall curvature ignored, documented) and the body material's (E, ν).
  - Static and kinematic bodies are walls.
  - For dynamic bodies, the reaction force and torque on the body are **summed over the DEM substeps** while the body pose stays frozen. At the end of the world substep the total impulse is applied to the body. This is explicit staggered coupling, like MPM↔rigid.
  - Consequence (gate S64-8b): Σ grain momentum change + body impulse = gravity impulse, to rounding.
  - Stability note: a grain heavier than about 0.1 × the body mass may jitter under explicit coupling. This is logged as OQ-S64-7, and the sweep reports it rather than hiding it.
- **Hash:** `worldStateHash` folds grain pos, vel, ω and history ξ when granularSystems.len > 0. The hash of a rigid-only world is unchanged.
- **Sleeping:** grains never sleep in this slice. A body touching grains is woken each substep it has a grain contact.

## 5. Gates S64-1..9 (frozen; f64 and f32 unless noted)
| Gate | What | Pass criterion |
|---|---|---|
| S64-1 | Hertz t_c via `world.step` (single grain dropped on a static plane at a set approach speed; glass/steel/rubber × 0.01/0.1/1/10 m/s) | f64 ≤ 5e-4 rel., f32 ≤ 2e-3 rel. vs closed form |
| S64-2 | α(e) round trip, e∈{0.1..0.99}; COR spread over 4 speed decades | ≤ 1e-12 (f64) / spread ≤ 1e-4 (f64), ≤ 1e-3 (f32) |
| S64-3a | Oblique sliding regime ψ∈{3.5,4,6,10,20} via world.step on a static plane | v_t', ω'R ≤ 5e-4 rel. (f64), ≤ 3e-3 (f32) |
| S64-3b | Micro-slip e_t(ψ) curve ψ∈{0.5,1,2,3} | report only (OQ-S64-5) |
| S64-4 | Frictionless undamped granular gas (e=1, μ=0) in periodic-free space, 500 grains, 2 s | linear momentum drift ≤ 1e-10·|p|+1e-12 (f64); KE drift ≤ 1e-3 rel. (f64) |
| S64-5 | Rolling: sphere launched rolling on plane with μ_r>0 | stops; final ω·R and v ≤ 1e-6 m/s; no creep > 1e-6 m over a further 10 s; with μ_r=0 it keeps rolling (v loss ≤ 1e-3 rel. over 2 s) |
| S64-6a | Janssen: square column W = 10d, μ_wall = 0.5, ~6 fill heights up to H = 6W, stiffnessScale allowed | fit p(H) = p∞(1−e^{−H/λ}) with R² ≥ 0.98, **and** base load at max H ≤ 0.8 × total grain weight |
| S64-6b | Repose: same pour with μ_r ∈ {0, 0.05, 0.1} | angle strictly increasing with μ_r (trend only) |
| S64-7 | Adversarial sweep: radius ratio 1:1–1:4, E 1e6–1e10 Pa (stiffnessScale where needed), impact 0.01–30 m/s, grains 0/1/10k | no NaN/Inf, max overlap/radius ≤ 5 %, 0 missed contacts at 30 m/s |
| S64-8 | Hopper discharging around a dynamic box, 600 world steps | hash equal serial vs stepParallel T4; (b) momentum balance residual ≤ 1e-9 rel. (f64); snapshot save → `seUnsupportedActiveSubsystem`, allowPartial → `sfPartial` |
| S64-9 | Verlet list vs brute-force O(n²) contacts over a 2 s pour (2k grains) | 0 missed contacts every DEM step; rebuild count reported |

Runtime budget: the whole test file must finish in ≤ 240 s per precision in the parallel runner (the current longest file is 486 s). Use `stiffnessScale` for the bulk gates and record the value used.

## 6. Cartograph plan
- **Reuse:** `universal-spatial-hash3d-nim` v1.1.0 (broadphase). Existing `soft/coupling.testVertexVsShape` (engine code, not a widget).
- **Extract:** `universal-hertz-mindlin-contact-nim` v1.0.0. It holds pure funcs: `effectivePair`, `hertzNormal`, `tsujiAlphaForRestitution`, `contactDuration`, `demTimestep`, `mindlinTangentialStep`, `rollingTypeCStep`. Its tests are widget-level copies of S64-1/2/3a, and an example is included. The order is `cartograph create`, then `validate`, then `checkin` only on PASS. dem.nim imports it from `cg/` with no duplicate copy.
- Searched again: there is still no DEM, contact-law or granular widget in `.cartograph/library/`.
- **Not done this slice:** patching spatial-hash3d's `import nil` issue (OQ-S64-6). That needs a widget version bump through cg-widget, and it is a hardening-track item.

## 7. Build checklist (Cycle 255)
1. Create the widget and implement and test the pure law (S64-1/2/3a at kernel level).
2. Write dem.nim: system, materials, neighbor list, history merge, substep, rigid coupling.
3. Add the world.nim hook, the hash term and the snapshot active check, and add the re-export.
4. Write test_slice64 gates S64-1..9, plus the example and the bench entry.
5. Run the full parallel `nimble test` (with the expected_ok.tsv update) and `nimble verify_pkg`. Then commit, recording the numbers in Note 256.

## Open questions added
- **OQ-S64-7:** explicit staggered grain↔body coupling stability at high grain/body mass ratio. Consider an implicit or sub-cycled body update.
