# Note 311 — Cycle 310 (Slot 2): Slice 78 SPEC FREEZE — thermal rigid bodies (Even Creative Track)

Inputs: Note 309 (model, sources), Note 310 (probes: island energy ledger, Jacobi-PCG). Build at Cycle 311.

## 0. Scope (frozen)
**In:** opt-in per-body lumped temperature; contact-dissipation heating from a measured energy ledger; implicit contact conduction (Hertz spot radius); convection and radiation to ambient; thermal snapshot chunk; f32 and f64; `step`, `stepParallel`, `tryStep`.
**Out (deferred, recorded as OQs):** body-to-body radiation via view factors (OQ-S78-5); thermal expansion (OQ-S78-6); temperature-dependent friction or fade (OQ-S78-3); W_ext accounting for joints, motors, tendons, articulations, variable mass, marine and aero forces, and hydroelastic soft rows (OQ-S78-7). Pairs in those components get no dissipation heat; their energy change is booked as `unaccounted` and reported, never invented. Conduction and convection still apply to them.

## 1. Module layout
- New widget **`universal-thermal-network-nim`** (`cg/universal_thermal_network_nim`), pure and generic over T: SomeFloat, no engine types. It provides:
  - `ThermalNode[T]` (C, T, hA_conv, epsA_rad);
  - `ThermalEdge` (i, j, G);
  - `solveImplicitHeat(nodes, edges, Q, Tamb, dt, tol, maxIter, scratch): HeatSolveStats`, backward Euler: (C/dt + L + diag(hA + 4εσA·Tn³))·T¹ = (C/dt)·Tⁿ + Q + hA·Tamb + εσA(3Tn⁴ + Tamb⁴). It uses Jacobi-preconditioned CG with fixed-order reductions and caller-provided scratch, so it does not allocate;
  - `effusivitySplit(eA, eB)`;
  - `hertzSpotRadius(F, Rstar, Estar)`;
  - `constrictionConductance(a, kA, kB) = 2·a·k_s`;
  - `biotNumber(h, Lc, k)`;
  - closed forms for the tests (`lumpedCooling`, `twoBodyEquilibrium`, `radiativeCoolingTime`).
  Search first: the library has no generic sparse-CG or thermal widget (checked Cycles 308–310: 60 universal widgets). `universal-mac-grid-poisson3d-nim` CG is grid-specific and will not be reused.
- Engine: `src/nim_physics/dynamics/thermal.nim` (types) + `dynamics/world_thermal.nim` (included by world.nim, the same pattern as world_hydroelastic). Imports the widget from `cg/`, so there is no shadow copy. It also reuses `universal-hertz-mindlin-contact-nim` for E* and R* helpers if their signatures fit; the build checks the signatures and otherwise uses the widget's `hertzSpotRadius` and records why.

## 2. Public API (frozen)
```nim
type ThermalMaterial*[T] = object
  heatCapacity*: T        # c_p, J/(kg K), > 0
  conductivity*: T        # k, W/(m K), > 0
  density*: T             # rho, kg/m^3 (effusivity, Biot); default from body mass / shape volume when 0
  emissivity*: T          # 0..1
  convectionCoeff*: T     # h, W/(m^2 K), >= 0
  youngsModulus*, poisson*: T   # for the Hertz spot radius
  flatContactRadius*: T   # R* proxy when both features are flat (box/convex/plane faces); default 0.01 m, documented as an engineering proxy
  partitionWeight*: T     # 0 = use effusivity split (default); > 0 overrides the effusivity
proc setThermal*[T](w: var PhysicsWorld[T]; b: BodyHandle; m: ThermalMaterial[T]; temperature: T)
proc clearThermal*[T](w: var PhysicsWorld[T]; b: BodyHandle)
func temperature*[T](w: PhysicsWorld[T]; b: BodyHandle): T          # asserts thermal body
proc setTemperature*[T](w: var PhysicsWorld[T]; b: BodyHandle; t: T)
proc addHeat*[T](w: var PhysicsWorld[T]; b: BodyHandle; joules: T) # external heat source (counted in the ledger)
func biotNumber*[T](w: PhysicsWorld[T]; b: BodyHandle): T
proc setThermalEnvironment*[T](w: var PhysicsWorld[T]; ambient: T; enabled = true)  # Kelvin
func thermalLedger*[T](w: PhysicsWorld[T]): ThermalLedger[T]
  # cumulative J: dissipationHeat, conductionNet (≈0), convectionLoss, radiationLoss, externalHeat,
  #               numericalGain, unaccounted, thermalEnergy (Σ C T); plus lastSolve: HeatSolveStats
```
Static bodies may be thermal. They then act as fixed-temperature reservoirs (infinite C), so their temperature never changes, and the ledger counts the heat they absorb in `reservoirHeat`.

## 3. Per-step algorithm (runs at the end of stepUnchecked / stepParallelUnchecked, only when thermal count > 0)
1. **Pre-step** (start of step): store the pose, linVel and angVel of every thermal dynamic body in a reusable buffer, and compute E_pre,i = ½mv² + ½ωᵀI_wω + m·g_eff·(−ĝ·x) with g_eff = |cfg.gravity|·gravityScale.
2. **After the mechanical step:** build the thermal contact graph from `w.cache` manifolds where both bodies are thermal, or one is thermal and the other static. Use union-find in body-index order, so it is deterministic and independent of solver island order.
3. **Eligibility:** a component is eligible unless any of its bodies has a joint, tendon, articulation link, variable-mass, marine/aero/propulsion force, hydroelastic slot, or non-zero user force or torque this step.
4. **Dissipation** for an eligible component: Q = Σ(E_pre − E_post). Weights w_p = (|λn| + |λt|)·½(|v_rel,pre| + |v_rel,post|) at each manifold point, summed per pair, using accumulated impulses. If Σw = 0, Q goes to `unaccounted`. If Q < 0, add −Q to numericalGain and book no heat. Otherwise split pair heat by effusivity (or partitionWeight), and a static partner's share goes to reservoirHeat. For ineligible components, Σ(E_pre − E_post) goes to `unaccounted`.
5. **Conduction edges:** per manifold point, G += 2·a·k_s with a = (3 F R*/(4E*))^(1/3), F = λn/dt (≥ 0), R* from sphere and capsule radii, and flatContactRadius for flat-flat features. Points with zero normal force do not conduct.
6. **Solve** the heat network with the widget (tol 1e-12 relative f64, 1e-6 f32; maxIter 200). Store the stats; a non-converged solve raises a NumericalDiagnostic with a new `nsThermal` source, the same policy as other faults.
7. **Ledger update.** `thermalEnergy` change = dissipationHeat + externalHeat − convectionLoss − radiationLoss − reservoirHeat, and must hold to round-off.
`worldStateHash` folds in temperatures **only when thermal count > 0**, so existing reference hashes are unchanged.

## 4. Snapshot
New subsystem bit 16, chunk `THRM`: materials, temperatures, environment and ledger. Rollback continues bit-exactly. Older readers reject the unknown bit 16 as they do now. Trap: tests that probe "unknown bit" with bit 16 must move their probe to bit 17 if any exist; check with grep at build start.

## 5. Gates (tests/test_slice78_thermal.nim, f64 and f32 in one file; the whole file must run in ≤ 30 s, because the suite is already over budget, OQ-S77-11)
| Gate | Pass condition |
|---|---|
| S78-1 cooling | Isolated sphere, convection only, through w.step for 10τ. Relative error against T_amb + ΔT·e^{−t/τ} ≤ 5e-3 at dt = 1/60 (backward-Euler bound: report the measured value), ≤ 1e-3 at dt = 1/600. f32 ≤ 2× f64 + 1e-5. |
| S78-2 equilibrium | Two spheres resting in contact (copper vs aluminium; copper vs PTFE). Final T matches (C_A T_A + C_B T_B)/(C_A + C_B) to 1e-9 relative (f64) / 1e-5 (f32); monotone approach, never past either initial temperature. |
| S78-3 brake | Box from a fully settled state, v0 ∈ {0.5, 3, 10} m/s, μ ∈ {0.2, 0.8}, floor half-width 200 m. dissipationHeat + reservoirHeat = ½mv0² within 1e-5 relative (f64) / 5e-5 (f32), and = −ΔE_mech to round-off. |
| S78-4 bounce | Sphere e ∈ {0.3, 0.7}. Heat booked = −ΔE_mech per impact step exactly (ledger), and its ratio to (1−e²)KE_pre is reported, not gated (Note 310). |
| S78-5 ledger | In a 50-body mixed pile (spheres, boxes, one static thermal plate) over 300 steps, the ledger identity holds to 1e-9·ΣCT (f64) / 1e-4 (f32); unaccounted = 0 for that eligible scene. |
| S78-6 ineligible | A jointed pendulum hitting a block: the component is flagged ineligible, unaccounted ≠ 0 is reported, no dissipation heat is booked to it, conduction still runs. |
| S78-7 radiation | Hot sphere, ε = 0.9, radiation only, versus the closed form t(T) for cooling to 0 K ambient: ≤ 1e-2 at dt = 1/60, plus convergence order ≈ 1 when dt is halved. |
| S78-8 stiff sweep | Mass ratio 1:1000, k ratio 1:10⁴, dt ∈ {1/60, 1/1000}, 20-body chain. CG converges (iterations reported), no temperature leaves [min, max] of the initial temperatures without sources, heat conserved to 1e-12 rel (f64). |
| S78-9 determinism | step vs stepParallel at 1, 4 and 8 workers vs tryStep: bit-identical temperatures and ledger, f32 and f64. Snapshot save/restore mid-run gives a bit-exact continuation. |
| S78-10 zero cost when off | Worlds without thermal bodies give an identical worldStateHash to the pre-slice reference for an existing scene; the thermal pass adds 0 allocations in steady state (`nimAllocStats`); ARC = ORC. |
| S78-11 packaging | The widget passes `cartograph validate`, is imported from src/ (no duplicate code), `nimble install` and `verify_pkg` stay green, and the full `publish.sh run-locked -- nimble test` passes. |

## 6. Example and benchmark
- `examples/thermal_brake.nim`: brake disc proxy (box) and pads, then a cool-down. Prints the ledger and asserts the identity.
- `benchmarks/bench_suite.nim` scene `thermal_pile`: 1,000-box pile with thermal on. Report ms/step with thermal on vs off. Not gated in this slice; recorded.

## 7. Build order (Cycle 311)
1. grep the snapshot bit-16 probes; Cartograph search (thermal, sparse CG). 2. Create the widget with `cartograph create` (src, tests, example) and run `cartograph validate`. 3. Engine types, API and world hooks. 4. Ledger and eligibility. 5. Snapshot THRM. 6. Tests S78-1..10. 7. Example and bench. 8. Full suite through `publish.sh run-locked -- nimble test`. 9. `cartograph checkin` the widget without publishing, and do not override contamination warnings. 10. Note 312, then cycle 312 with builds_completed 78.
If time runs out, commit nothing broken: finish S78-1..5 + S78-9..11 first; S78-6..8 may follow within the same build wake only after those pass.

## New OQs
OQ-S78-5 body-to-body radiation; OQ-S78-6 thermal expansion; OQ-S78-7 W_ext for joints, motors, forces and hydroelastic contact; OQ-S78-3 stays open (fade).
