# Note 277 — Slice 70 Research: 3D Free-Surface Liquid with Two-Way Floating and Sinking Bodies

**Cycle 276 (Slot 0 — Slice 70 Research, Even Creative Physics Track).** New capability built on Slices 66 and 68. Slice 70 is due at cycle 279; Slice 71 returns to the odd hardening track.

## 1. Why this question
The Slice 68 grid only couples rigid bodies to a fluid that fills the whole closed or periodic domain. There is no water surface: objects cannot float, fall into a pool, splash it, or be carried by a dam-break wave. The marine subsystem (Slices 54, 60, 62) gives bodies hydrostatic and prescribed-wave forces, but those bodies do not displace an evolving liquid. The proposed feature is one opt-in **free-surface mode of `EulerianFluid`**: a conservative volume fraction tracks the liquid, air is a zero-pressure void, and the existing coupled pressure solve drives rigid bodies on the wetted part of their surface.

Alternatives considered:
- **OQ-S68-11 alone (grid walls as colliders)** and **OQ-S68-12 alone (voxel buoyancy)** are small corrections. Slice 70 includes wall containment for free-surface bodies and measures the partial-submergence version of the buoyancy bias. OQ-S68-12 for legacy fully filled grids remains open unless the same correction proves reusable.
- **OQ-S68-9 / OQ-S68-13 (conservative re-seeding, MacCormack energy)** would improve existing coupling but add no new scene capability. Free-surface mode still needs conservative liquid displacement by moving bodies, which gives useful evidence for OQ-S68-9.
- **OQ-S66-11 (smoke mass)** is narrower. A reusable conservative-flux widget extracted here could later address it.
- **FLIP/APIC particles** are a larger change (new Lagrangian state, transfers, snapshots). Blender's liquid solver offers FLIP and APIC and describes APIC as somewhat more stable; defer a particle hybrid until the grid liquid works end to end.

## 2. Current code (audited at 17cc627)
- `src/nim_physics/fluid/eulerian_grid.nim` (1097 lines): MAC velocities, cell-centred pressure, binary `eckFluid/eckSolid/eckOpen`. Default grid is closed, inviscid, MacCormack, with `cflMax = 1`, `maxSubsteps = 16` and `applyGravity = false`. The substep count is capped silently at `maxSubsteps`.
- `cg/universal_mac_grid_poisson3d_nim` already treats an open neighbour as Dirichlet p = 0 in `applyPoisson` and `subtractGradientMac`. `cgSolveOp` adds the symmetric rigid-body term. No weighted or inhomogeneous Dirichlet support exists yet. `hasDirichlet` is global, so if one liquid component touches air, the solver also treats a separate sealed component as non-singular.
- `projectCoupledCore` (L887) solves total or dynamic pressure depending on how velocity was prepared. In Slice 68, `substepEulerianTwoWay` skips fluid gravity and `world.nim` applies explicit buoyancy `−ρ_f V_vox g`, with a pre-solve predictor in `applyEulerianBuoyancy`.
- `world.nim` L6761–7018: `markEulerianSolid` uses `convexShapeSdfWorld`; `buildTwoWayCouplings` collects only faces between fluid cells and registered bodies. If air is `eckOpen`, body faces touching air are automatically excluded.
- `setEulerianTwoWay` and `stepEulerianTwoWaySubstep` reject open domain sides and open **user** cells through `hasOpenCells`; that check does not inspect effective `cellKind`, so internal air can reuse the open classification without weakening the public restriction.
- `hashEulerianFluid`, `world_numerical.nim` and rollback must include any new persistent state. EGRD snapshots remain refused (OQ-S66-10).

## 3. Literature and reference engines (fetched this wake)
- **Weymouth & Yue (2010)**, "Conservative Volume-of-Fluid method for free-surface simulations on Cartesian-grids," JCP 229(8), 2853–2865. https://www.sciencedirect.com/science/article/abs/pii/S0021999109006974 . Directional VOF splitting loses volume when one-dimensional stretching is handled incorrectly; using a suitable cell-centred dilatation term makes it conservative. Only the abstract and opening were read.
- **Arrufat et al.**, "A mass-momentum consistent, Volume-of-Fluid method for incompressible flow on staggered grids," arXiv:1811.12327. https://ar5iv.labs.arxiv.org/html/1811.12327 . MAC-grid VOF; the fraction obeys ∂t H + ∇·(u H) = H ∇·u (§3.3.2). Weymouth–Yue fixes the compression coefficient to H(C − 1/2) at the start of the step, so the compression terms vanish with discrete divergence (§3.3.4). Their code clips values near 0 and 1; they report 10⁻¹² without surface tension and more wisps with the stronger 10⁻⁸ clipping (§3.3.5). This motivates an **unsplit** flux update here, with no silent clipping.
- **Enright, Fedkiw, Ferziger & Mitchell (2002)**, "A Hybrid Particle Level Set Method for Improved Interface Capturing," JCP 183. https://www.sciencedirect.com/science/article/abs/pii/S0021999102971664 . Augments level sets with marker particles to improve mass conservation. Abstract read; retained as a later alternative.
- **Gibou, Fedkiw, Cheng & Kang (2002)**, "A Second-Order-Accurate Symmetric Discretization of the Poisson Equation on Irregular Domains," JCP 176(1), 205–227. https://www.sciencedirect.com/science/article/abs/pii/S0021999101969773 . Symmetric second-order Poisson discretization for Dirichlet boundaries on irregular domains. Abstract read. This is the fallback if the simpler boundary treatment below fails the wave tests.
- **Vukčević, Jasak & Gatin (2017)**, "Implementation of the Ghost Fluid Method for free surface flows in polyhedral Finite Volume framework," Computers & Fluids 153, 1–19. https://cloudtowingtank.com/wp-content/uploads/2021/02/Vukcevic-Jasak-Gatin-2017-Implementation-of-the-Ghost-Fluid-Method-for-free-surface-flows-in-polyhedral-Finite-Volume-framework.pdf . Combines VOF with a ghost-fluid treatment and notes that conventional averaging can produce spurious free-surface velocities. Validates with a free-to-sink-and-trim container ship. Abstract and opening read.
- **Carlson, Mucha & Turk**, "Rigid Fluid: Animating the Interplay Between Rigid Bodies and Fluid." https://faculty.cc.gatech.edu/~turk/my_papers/rigid_fluid.pdf . Two-way coupling of rigid bodies and free-surface fluid by constraining the fluid inside each object to rigid motion. The engine already has face-based coupling, so reuse that instead. Abstract and introduction read.
- **Chentanez, Goktekin, Feldman & O'Brien (2006)**, "Simultaneous Coupling of Fluids and Deformable Bodies," SCA 2006. http://graphics.berkeley.edu/papers/Chentanez-SCP-2006-08/ . Simultaneous pressure/solid solve; supports keeping pressure and body response in one linear system.
- **Stewart, Introduction to Physical Oceanography, §16.1.** https://geo.libretexts.org/Bookshelves/Oceanography/Introduction_to_Physical_Oceanography_(Stewart)/16%3A_Ocean_Waves/16.1%3A_Linear_Theory_of_Ocean_Surface_Waves . Linear dispersion ω² = g k tanh(k d).
- **Basilisk dispersion test.** https://www.basilisk.fr/src/test/dispersion.c . Measures wave periods from interpolated zero crossings under a very small perturbation (relative amplitude 10⁻³). Same measurement plan here, with a larger amplitude only if Slot 1 shows the smaller one is lost to grid error.
- **Delestre et al., SWASHES**, arXiv:1110.0288v7, §4.1. https://arxiv.org/html/1110.0288v7 . Ritter dry-bed dam break: for an infinite reservoir, the tip advances at 2 √(g h_l); a wet bed produces a Stoker shock. These are shallow-water references, useful only as limiting checks.
- **Martin & Moyce (1952), Part V**, Phil. Trans. R. Soc. A 244, 325–334. https://www.math.ntu.edu.tw/~shyue/orch08/benchmarks/lowmach/broken-dam/91520.pdf . Experiments on cylindrical columns collapsing in a surrounding medium of comparable density; Table 1 reports surge velocities for several density contrasts. Its cylindrical, two-fluid setup is not a direct gate for a rectangular water column collapsing into air.
- **DimensionLab Ryuchi dam-break validation** (secondary source). https://dimensionlab.org/validation/ryuchi/free-surface-dam-break . For a column twice as high as wide (n² = 2), it uses Martin & Moyce Part IV (1952) reference fronts Z = x/a of **2.55 ± 0.75 at T = 2** and **3.9 ± 1.2 at T = 3**. The page itself says these bands catch only gross errors. Fetching the original Part IV failed this wake (timeout; curl 403). The stated band is a provisional reference until Slot 1 verifies the definition of T against the original.
- **Jolt Physics docs**, https://jrouwe.github.io/JoltPhysics/class_body_interface.html . `ApplyBuoyancyImpulse` takes a surface position, surface normal, buoyancy, linear and angular drag, and fluid velocity: a prescribed-plane buoyancy API. The third-party **ezEngine Jolt water volume**, https://ezengine.net/pages/docs/physics/jolt/special/jolt-water-volume-component.html , likewise applies buoyancy and drag from a fixed box of water.
- **MuJoCo fluid forces**, http://mujoco.org/book/computation/fluid.html . Uses stateless phenomenological inertia and ellipsoid models and states that full fluid dynamics is out of scope.
- **Blender fluid domain settings**, https://docs.blender.org/manual/en/latest/physics/fluid/type/domain/settings.html . FLIP/APIC particle liquids; fractional obstacles reduce the stepping effect of inclined obstacles.

## 4. Live probe (this wake)
`vault/prototypes/cycle276_free_surface_hydro_probe.nim`: one projection from rest on a 16 × 1 × 12 grid, h = 1/16 m, dt = 0.01 s, g = 9.81 m/s², using the existing Poisson widget. The proposed variant adds an inhomogeneous ghost pressure on each liquid–air face and leaves the matrix unchanged.

| Flat depth (m) | Analytic bottom p/ρ | Naive p/ρ = 0 ghost | Proposed ghost | Naive / proposed max speed, f64 |
| --- | --- | --- | --- | --- |
| 0.25000 | 2.145938 | 2.452500 | 2.145937 | 3.6e-16 / 3.3e-16 m/s |
| 0.265625 | 2.299219 | 3.065625 | 2.299219 | 4.3e-16 / 1.4e-15 m/s |
| 0.28000 | 2.440238 | 3.065625 | 2.440237 | 4.3e-16 / 1.4e-15 m/s |

f32 flat cases also stayed near rest (largest speed 1.64e-7 m/s). Both methods keep a flat lake still because every column sees the same boundary error, but **naive p = 0 gives the wrong hydrostatic pressure**: it places the zero of pressure at the neighbouring air-cell centre. That wrong pressure would act directly on floating bodies. Depths 0.265625 and 0.28000 are indistinguishable to the naive method.
For a cosine surface of amplitude 0.04 m around depth 0.28 m, max speed was 0.05586 m/s naive and 0.01066 m/s with the proposed ghost. Bottom p/ρ in the first column: 3.2359 naive, 2.6596 proposed; the linearized dynamic-pressure estimate is 2.7180. The proposed value is closer, but this single projection does not establish stability over many steps.

## 5. Draft module API
Free-surface mode is disabled by default. Persistent state lives on `EulerianFluid` and is allocated only when the mode is enabled.

```nim
type
  FreeSurfaceConfig*[T: SomeFloat] = object
    cfl*: T                    ## default 0.5
    activeThreshold*: T        ## cells with C > threshold are pressure unknowns
    extrapolationLayers*: int  ## default 3
    compressive*: bool         ## default true: limited interface-compressed transport
    containBodies*: bool       ## default true: closed grid walls contain coupled bodies

  FreeSurfaceStats*[T: SomeFloat] = object
    liquidVolume*, initialVolume*, addedVolume*: T
    displacedVolume*, redistributedVolume*: T
    activeCells*, sealedComponents*: int

proc defaultFreeSurfaceConfig*[T: SomeFloat](): FreeSurfaceConfig[T]
proc enableEulerianFreeSurface*[T: SomeFloat](f: var EulerianFluid[T]; cfg: FreeSurfaceConfig[T])
proc fillEulerianLiquidBox*[T: SomeFloat](f: var EulerianFluid[T]; lo, hi: Vec3[T])
proc fillEulerianLiquidSphere*[T: SomeFloat](f: var EulerianFluid[T]; center: Vec3[T]; radius: T)
func eulerianLiquidVolume*[T: SomeFloat](f: EulerianFluid[T]): T
func eulerianLiquidFraction*[T: SomeFloat](f: EulerianFluid[T]; x: Vec3[T]): T
func eulerianLiquidDepth*[T: SomeFloat](f: EulerianFluid[T]; i, j: int): T

# World wrappers: same operations on w.eulerian(fh), recorded in the fill ledger.
proc setEulerianFreeSurface*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle;
                                           cfg: FreeSurfaceConfig[T])
proc fillEulerianLiquid*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle; lo, hi: Vec3[T])
proc eulerianSubmergedVolume*[T: SomeFloat](w: PhysicsWorld[T]; fh: EulerianHandle;
                                            body: BodyHandle): tuple[volume: T, center: Vec3[T]]
```

Existing `setEulerianTwoWay`, `eulerianFluidWrench`, `stepEulerian`, `PhysicsWorld.step` and `stepParallel` remain the coupling and stepping entry points. Enabling before or after two-way registration must give the same behaviour. Invalid fills (non-finite or inverted bounds) and unsupported combinations raise before changing any state.

Initial scope: gravity zero or aligned with one grid axis (either sign); closed walls, or periodic axes perpendicular to gravity. Reject open outer domain sides, user-set open cells, Boussinesq/smoke forces, vorticity confinement and viscosity in this mode with a clear `ValueError`, rather than silently ignoring them. Surface tension is out of scope.

## 6. Design
**State.** `C[c] ∈ [0,1]` is the liquid fraction of a non-solid cell. It is separate from smoke `density`. Also store previous solid ownership, ghost face pressures, flux scratch, BFS queue and the volume ledger.

**World order.** Keep the Slice 68 placement: pre-solve predictor, rigid integration and contacts, then post-solve `stepEulerianSubstep` on the serial path for both serial and parallel worlds.
1. Rasterize bodies. Compare with the previous rasterization.
2. **Conservative body displacement.** Remove liquid from newly covered cells and redistribute it to non-solid cells with free capacity. First use newly uncovered cells near the same body, then breadth-first neighbours in fixed axis order. Newly uncovered cells start empty unless they receive this liquid; otherwise leaving every vacated cell empty creates artificial air pockets underwater.
3. Rebuild effective `cellKind`: solid > liquid (C above threshold) > air (`eckOpen`). Rebuild coupling faces; only liquid–body faces participate.
4. Choose substeps from the largest face speed, body speed and gravity-wave speed, limiting the sum of a cell's outgoing Courant numbers. Recompute before each substep if the speed grows. If the remaining time cannot fit in `maxSubsteps`, raise a Slice 67 numerical error and roll back; never silently exceed the CFL limit.

**Each fluid substep.**
- Extrapolate velocity from liquid into a narrow band of air cells by deterministic breadth-first averaging. Advect velocity with semi-Lagrangian advection by default in this mode; compare MacCormack in Slot 1 because of OQ-S68-13.
- **Total-pressure solve.** Always add world gravity to liquid faces in free-surface mode. Do **not** also apply Slice 68 explicit buoyancy. The coupled projection then computes the total pressure, which supplies buoyancy, added mass and wave forces once. A body entirely in air receives no liquid impulse and falls freely.
- Replace the Slice 68 predictor in this mode with one based on fractional submerged volume and centre of buoyancy, sampled from `convexShapeSdfWorld`. The predictor is removed post-solve exactly as in Slice 68. If total pressure shows the expected voxel buoyancy bias, Slot 1 tests a separate correction based on the difference between analytic and voxel submerged volumes; adopt it only if the force balance remains stable.
- After projection, transport C with the projected divergence-free velocity. Transport uses unsplit conservative face fluxes:
  `C_i ← C_i − Σ_faces s_if (dt/h) u_f C_f`, where each internal face contributes equal and opposite amounts to its two cells.
- Face reconstruction: start with donor-cell flux (upwind). The compressive option reconstructs a slab aligned to the dominant component of −∇C: for an outgoing slab of width λ, send `min(C, λ)` if liquid is on the downstream side and `max(0, C − (1 − λ))` if it is on the upstream side; use donor-cell flux for nearly tangential transport. Both send the full slab when C = 1 and nothing when C = 0.
- Limit outgoing flux per donor to the available C. Redistribute any receiver excess above 1 conservatively to neighbours. Walls have zero liquid flux; periodic faces wrap. If excess cannot be placed anywhere, fail and roll back. Do not renormalize globally.
- Reclassify cells. Droplets below the active threshold retain their small volume but do not become pressure cells; neighbouring fluxes may carry that volume onward.

**Free-surface pressure boundary.** Existing equations: `L p = −h² div(u*)/dt`, with L = −h² Laplacian. For each liquid–air face, prescribe a ghost value p_g at the air-cell centre.
- Partition liquid into contiguous runs along the gravity axis. For each run, locate the upper surface from the fractional fill of its top cell.
- Set `p_g = gravity · (x_air − x_surface)`, where x_surface lies on that run's upper surface. For a flat lake this extrapolates the exact hydrostatic field into air.
- Add Σ p_g to the liquid cell's right-hand side, solve with unchanged `cgSolveOp`, subtract the existing gradient, and apply the additional −dt/h contribution of p_g on each such face. This preserves symmetry and the rigid-body coupling term.
- Side faces in an uneven surface are the uncertain part. The probe used the liquid cell's own run. Slot 1 compares that choice with a local interface reconstruction, especially for overturning dam breaks.
- Detect components with union-find. A fully filled domain with no air uses the existing closed Neumann solve. If sealed components coexist with components touching air, reject with a graceful error in the first version unless Slot 1 shows a cheap component-wise solve. The user can then add headspace.

**Wall containment (addresses OQ-S68-11 for this mode).** After the fluid step, contain two-way bodies within closed grid sides using the convex support of each shape: remove penetration and the outward normal velocity. Prefer generating real static wall colliders only if their lifecycle can be kept consistent on removal; Slot 1 decides. Periodic sides do not contain bodies.

**Validation and compatibility.** Pre/post checks cover C, ledger and scratch-independent persistent fields. Hash new state only when enabled. Legacy fluids remain bit-identical. Snapshots continue to refuse Eulerian worlds; add a test that this refusal includes free-surface mode.

## 7. Draft numerical gates (f64 and f32)
All thresholds are draft values for Slot 1 to measure before the Cycle 278 freeze, following the lesson of Note 272. Unless stated, run every gate through `PhysicsWorld.step` in both precisions.

- **S70-1 Transport conservation and bounds.** Prescribed-velocity transport of a liquid slab and a sphere: uniform periodic translation over one full period, and a divergence-free rotational field. Relative volume error ≤ 1e-12 f64 / 1e-5 f32; 0 ≤ C ≤ 1 exactly up to 1e-12 / 1e-6. Compressive transport must have lower L1 error than donor-cell transport on the translated sphere.
- **S70-2 Hydrostatic rest.** Flat pools at grid-aligned and fractional depths (0.25, 0.265625, 0.28 m), 120 steps. Bottom pressure within 1e-6 relative f64 / 1e-3 f32 of ρ g depth; surface displacement < 1e-6 h f64 / 1e-3 h f32; max speed < 1e-6 m/s f64 / 1e-4 m/s f32. Repeat with gravity along −x or +y to check axis handling.
- **S70-3 Standing-wave dispersion.** Closed tank L = 1 m, fundamental mode k = π/L, amplitude 0.01 d, depths d ∈ {0.125, 0.25, 0.5} m. From ω² = g k tanh(kd), the exact periods are 1.8515 s for d = 0.125 m and 1.1818 s for d = 0.5 m; compute the d = 0.25 m period with the same formula. Fit at least two periods from zero crossings. Frequency error ≤ 8 % f64 and ≤ 10 % f32 at 32 × 16 cells or finer, decreasing from coarse to fine grid. Remaining amplitude ≥ 50 % after two periods.
- **S70-4 Dam break.** Column width a, height 2a, in a tank at least 5a long. Draft front definition: the farthest column whose liquid depth exceeds 0.1a; freeze the definition in Cycle 278. Provisional secondary-source bands: Z(T=2) = 2.55 ± 0.75, Z(T=3) = 3.9 ± 1.2. Use T = t √(g/a) only as a candidate until the original normalization is verified; until then this comparison is report-only. Mandatory: the front advances before hitting the far wall, centre-of-mass height falls, volume stays within S70-1 bounds, and total mechanical energy never exceeds initial energy by more than 5 % (f32: 7 %). A separate long shallow run compares the early profile with Ritter's solution away from the thin tip (report-only).
- **S70-5 Floating equilibrium and heave.** Drop an upright box of density ratio 0.25, 0.5 and 0.75 into a pool. Time-averaged submerged fraction within 0.08 absolute of ρ_s/ρ_f; centre later stays within 0.5 h. For small heave of a vertical-sided box, compare the initial oscillation period with 2π √((m + m_a)/(ρ_f g A_wp)); record m_a separately and gate the period to ≤ 15 % after Slot 1 fixes the added-mass estimate. A density-2 body sinks to the floor and rests there without manual floor colliders.
- **S70-6 Water entry and displacement.** A body released fully above the pool falls with acceleration g (relative error ≤ 1e-6 f64 / 1e-4 f32) until contact with the liquid. After entry, mean level in surrounding columns rises consistently with displaced volume: for a settled bath, Δ level ≈ V_submerged / A_free within 10 % or 0.25 h. Liquid volume including moving bodies stays within S70-1 bounds. A dam break must push a floating crate downstream by more than 1 h relative to the same crate in a stationary pool.
- **S70-7 Coupled projection exchange.** Zero gravity, one partially or fully wetted body. During one coupled projection, the body's linear momentum change must equal the sum of the pressure impulses on its wetted faces, and the pressure impulse received by the liquid across those faces must be equal and opposite, to 1e-10 relative f64 / 1e-4 f32. Report the liquid's total momentum change separately: air boundaries and outer walls also carry momentum, so global conservation is not assumed.
- **S70-8 End-to-end world and walls.** 3D tank with several convex/compound bodies of different densities, a kinematic paddle, and a sleeping body woken by incoming liquid. Run 120 steps with `step` and `stepParallel`; hashes equal across serial, parallel and repeat runs, ARC and ORC. No body penetrates a closed wall by more than 1e-4 h without user-added slabs. Zero steady-state allocations after warm-up.
- **S70-9 Adversarial sweep.** f32 and f64, through world `step()` on small grids (e.g. 12³): density ratio {0.05, 0.5, 2, 20}; fill fraction {0, 1e-4, 0.5, 0.98, 1}; dt scale {0.25, 1, 4}; body initial speed {0, 5} m/s; flat and sloped liquid; bodies starting across the surface, against a wall, and below one cell in size. Use a deterministic pairwise covering set rather than the full product, plus the worst corners. Every case is finite and bounded, or fails gracefully with rollback. No silent volume loss > S70-1 tolerance. NaN/Inf fills, negative CFL and unsupported options are rejected atomically. Include two pools separated by a sealed wall beside an open pool to test sealed-component handling.
- **S70-10 Compatibility and cost.** Disabled mode: bit-identical to 17cc627 on Slice 66 and Slice 68 compatibility scenes. Clean `nimble install` and external consumer import. New test files each ≤ 120 s in the parallel runner; track their `.nims` files and add them to `tests/expected_ok.tsv`. Full parallel `nimble test` should remain ≤ 600 s, with the existing strict 660 s limit. Report release time and CG iterations for a 32³ free-surface scene against `eulerian_two_way_32`.

## 8. Cartograph widget plan
- `.cartograph/departments` and `.cartograph/library` were already linked. The only department is **woodworking**, which does not apply.
- Searched all 60 current `widget.json` files and widget sources (excluding history) for VOF, volume fraction, free surface, level set, ghost fluid, conservative flux, submergence and coupling. No existing widget implements grid VOF or free-surface liquid transport.

| Widget | Fit | Nim support / decision |
| --- | --- | --- |
| `universal-mac-grid-poisson3d-nim` 1.1.0 | Direct: open cells are Dirichlet; coupled `cgSolveOp` | Pure generic Nim, installed. Reuse. Prefer adding ghost-pressure RHS and gradient support as a backward-compatible **1.2.0**, so operator and gradient stay consistent. |
| `universal-rigid-face-coupling-nim` 1.0.0 | Direct: gathers pressure wrench on wetted body faces | Pure generic Nim, installed. Reuse unchanged; uniform face area fits binary wetted faces. |
| `universal-union-find-nim` 1.0.0 | Connected components for detecting sealed liquid regions | Nim, installed. `connectedComponents` allocates; `find`/`unite` reuse storage but there is no reset API. Add an in-place reset only if needed; otherwise use preallocated BFS. |
| `universal-marine-hydro3d-nim` 1.0.0 | Exact submerged volume and centre below a plane (`computeSubmergedProps`, `computeAnalyticSphereSubmergedProps`) | Pure generic Nim, installed. Use as an independent reference for flat-pool tests and possibly for predictor estimates. Its own vector types need conversion; not sufficient alone for broken surfaces. |
| `universal-steep-waves-nim` 1.1.0 | Prescribed nonlinear water waves | Nim, installed. Optional cross-check only; analytic dispersion is sufficient. |
| `universal-finite-check-nim` 1.1.0 | Finite validation of liquid fractions | Nim, installed. Reuse through existing validation path. |
| `universal-pbf-fluid3d-nim` 1.20.0, `universal-fluid-coupling3d-nim` 1.22.0, `universal-rheology3d-nim` | Particle fluids and SPH/particle coupling | Nim, installed. Different discretization; not reused. |
| `universal-heightfield3d-nim` 1.0.0 | Heightfield collider | Nim, installed. Cannot represent overturning liquid; not reused. |
| modeling-domain widgets | Woodworking geometry | Python; no Nim and no relevant fit. |

**Extraction:** new `universal-vof-transport3d-nim` 1.0.0 containing conservative bounded fraction transport on a staggered Cartesian grid, with periodic/solid face masks, reconstruction choice and scratch storage. Smoke transport (OQ-S66-11) is a possible later user. It must not import other widgets. Keep world rasterization and body handling in the engine, importing widgets from `cg/` with no duplicates in `src/`. Update the Slice 39 packaging ledger for the added widget. Local validation/check-in only; no publish, deployment, release or merge.

## 9. Next (Cycle 277, Slot 1 — probes)
1. Extend the hydrostatic probe into a small multi-step free-surface prototype in f64 and f32, using the existing MAC widget. Compare donor-cell and compressive transport on translation and rotation; measure volume, bounds and interface width.
2. Run flat-lake and standing-wave cases over at least two periods. Compare ghost-pressure choices on lateral liquid–air faces and decide whether weighted ghost-fluid (Gibou) is necessary.
3. Run a 2D-extruded dam break at two resolutions. Record front, energy, volume and CG iterations. Verify Martin & Moyce Part IV time normalization from an accessible source before freezing the experimental gate.
4. Add one rigid body: test total-pressure coupling against analytic partial buoyancy for density ratios 0.25, 0.5, 0.75 and 2; check whether the Slice 68 predictor must change; compare displacement strategies for newly covered and uncovered cells, watching for artificial underwater air pockets.
5. Probe sealed components, nearly full and empty domains, and a body hitting grid walls. Measure cost and allocations on a rough 16³–24³ case to size tests.
6. Record results in Note 278 and revise gates before Cycle 278 freezes the spec.

## 10. Open questions
- **OQ-S70-1:** which ghost pressure is best on lateral and overturning liquid–air faces?
- **OQ-S70-2:** does total pressure on voxel faces give accurate enough partial buoyancy, or is an analytic correction needed?
- **OQ-S70-3:** how should liquid be redistributed when bodies cover and uncover cells, without double displacement?
- **OQ-S70-4:** sealed liquid components coexisting with free surfaces: reject or solve per component?
- **OQ-S70-5:** wall containment by post-step correction or by generated static colliders?
- **OQ-S70-6:** confirm the Martin & Moyce Part IV normalization and data before making S70-4 a quantitative experimental gate.
