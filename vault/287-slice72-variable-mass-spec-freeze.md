# Note 287 — Slice 72 Spec Freeze: Variable-Mass Rigid Bodies (Engines, Tanks, Jet Damping, Slosh)

**Cycle 286 (Slot 2 — Build Slice 72 Spec Freeze, Even Creative Physics Track). SPEC FROZEN.** Builds on Notes 285 and 286. The build runs at Cycle 287 with the parallel `nimble test`.

## 0. Live-code facts this spec relies on (read this cycle)

- `stepPreSolveFieldsSubstep` (world.nim ~6747) runs EM, aero, vehicles, orbital, marine and Eulerian buoyancy every substep, gated by `hasActivePreSolveFields`.
- `stepOrbitalSubstep` already gives world bodies a **point-thrust Tsiolkovsky thruster**:
  - It sets `invMass` from `tsiolkovskySubstep`.
  - It optionally scales `invInertiaBody` uniformly.
  - It adds `dvThrust` exactly.
  - It has no torque, jet damping, CoM shift, tanks or slosh.
  - **Slice 72 generalises this and leaves it untouched.** The orbital thruster stays bit-identical.
- `createCompoundBody` re-centres children into the principal CoM frame and installs a diagonal `invInertiaBody`. `ContactPoint` stores `localA`/`localB`, the anchors a CoM shift must translate.
- Snapshot v2 subsystem bits 0–12 are taken (ROD1 … GRAN). **New bit 13 → `VMAS`.**
- `world_free_surface.nim` / `world_numerical.nim` set the include pattern for world extensions.

## 1. Modules and API (frozen)

- `src/nim_physics/dynamics/variable_mass.nim`: types plus thin wrappers over the widgets. No world import.
- `src/nim_physics/dynamics/world_variable_mass.nim`: `include`d from world.nim next to world_free_surface.
- Register `w.variableMassSystem.isActive()` in both `hasActivePreSolveFields` and `stepPreSolveFieldsSubstep`, after marine and before Eulerian buoyancy.

```nim
type
  VmError* = enum vmOk, vmNotCompound, vmNotDynamic, vmBadParam, vmMisalignedTank, vmBadHandle
  VariableMassHandle* = distinct int32
  VmTankDesc*[T] = object
    centerBody*: Vec3[T]   ## tank centre, body COM frame at attach
    axis*: int             ## principal axis index 0/1/2 (tank +axis = "up" in the tank)
    axisSign*: T           ## +1 or -1
    radius*, height*: T    ## cylinder
    density*: T            ## liquid density
    propMass*: T           ## initial liquid mass (<= capacity = density*pi*r^2*height)
    slosh*: bool           ## first-mode Dodge/Bauer pendulum
    kinViscosity*: T       ## for Mikishev damping (default 1e-6)
  VmEngineDesc*[T] = object
    tank*: int             ## feeding tank
    nozzleBody*: Vec3[T]   ## nozzle exit, body COM frame at attach
    axisBody*: Vec3[T]     ## nominal thrust direction (unit)
    mdotMax*, exhaustVel*: T
    gimbalMax*, gimbalRateMax*: T   ## rad, rad/s (two-axis, about axes ⟂ axisBody)
  VmAttach* = object
    handle*: VariableMassHandle
    err*: VmError

proc addVariableMass*[T](w: var PhysicsWorld[T]; body: BodyHandle; dryMass: T; dryCom: Vec3[T];
    dryPrincipalInertia: Vec3[T]; tanks: openArray[VmTankDesc[T]]; engines: openArray[VmEngineDesc[T]]): VmAttach
proc removeVariableMass*[T](w: var PhysicsWorld[T]; h: VariableMassHandle): VmError
proc setEngineThrottle*[T](w: var PhysicsWorld[T]; h: VariableMassHandle; engine: int; throttle: T): VmError  ## clamped [0,1]
proc setEngineGimbal*[T](w: var PhysicsWorld[T]; h: VariableMassHandle; engine: int; pitch, yaw: T): VmError ## command; rate/angle limited
proc propellantMass*[T](w: PhysicsWorld[T]; h: VariableMassHandle; tank: int): T
proc vehicleMass*[T](w: PhysicsWorld[T]; h: VariableMassHandle): T            ## dry + liquid (incl. slosh bobs)
proc comShiftBody*[T](w: PhysicsWorld[T]; h: VariableMassHandle): Vec3[T]    ## cumulative CoM shift since attach
proc exhaustLedger*[T](w: PhysicsWorld[T]; h: VariableMassHandle): tuple[mass: T; linMom, angMomOrigin: Vec3[T]]
proc vehicleMomentum*[T](w: PhysicsWorld[T]; h: VariableMassHandle): tuple[linMom, angMomOrigin: Vec3[T]] ## body + slosh bobs
proc sloshInfo*[T](w: PhysicsWorld[T]; h: VariableMassHandle; tank: int): tuple[active: bool; m1, L1, H1, freqHz, gamma: T; bobRelBody: Vec3[T]]
```

Attach validation:
- The body must be dynamic (`vmNotDynamic`) and backed by a compound (`vmNotCompound`).
- All masses, sizes and rates must be finite and positive; propMass must not exceed capacity (`vmBadParam`).
- The tank axis must be an index in 0..2 (`vmMisalignedTank`), and dryCom plus tank centres must keep the composite principal axes aligned with the body axes. The check: the off-diagonal products of the composite inertia must be ≤ 1e-9·trace (f64), else `vmMisalignedTank`.
- On success, the body's mass and inertia are replaced by the composite. Existing contacts and joints persist.

## 2. Substep algorithm (frozen order, per vehicle, inside `stepPreSolveFieldsSubstep`)

1. **Gimbal:** move toward the command at ≤ gimbalRateMax·h, then clamp to ±gimbalMax per axis. Thrust direction d = R_body·R_gimbal·axisBody.
2. **Burn (per engine, in engine order):** ṁ = throttle·mdotMax. Call `tsiolkovskySubstep(mOtherFixed, tankProp, ṁ, v_e, h)` from the orbital-nbody 1.0.1 widget. Here "dry" is the vehicle mass minus this tank's liquid, so newMass is formed directly. This clamps at burnout.
   - Linear: linVel += d·Δv.
   - Effective ledger exhaust velocity w_eff = m1·Δv/Δm, so that m0v0 = m1v1 + Δm(v0 + ω×r_e − w_eff·d) holds exactly to round-off (it tends to v_e as h → 0).
   - Angular: the thrust torque impulse r_e × (m1·Δv·d) about the current CoM, plus **jet damping** −Δm·r_e×(ω×r_e). Apply it as ΔH and convert to Δω with the post-burn world inverse inertia.
   - The ledger gains Δm, Δm·(v_cm + ω×r_e − w_eff·d), and the matching origin angular momentum (r_cm + r_e) × that momentum.
3. **Mass properties:** liquid column in each tank: height h_l = prop/(ρπr²), sitting at the tank bottom along −axisSign·axis, as a solid cylinder about its own CoM. Use the slosh rigid part only when slosh is on (m_liq − m1 in the column; m1 is a separate bob). Compose dry + columns with `combineMassProperties` (inertia3d). Take the new diagonal from the composite **in body axes**; there is no re-diagonalisation in v1 (aligned layout guaranteed at attach).
4. **CoM re-reference:** Δc = newCom − 0 (body COM frame).
   - pos += R·Δc and linVel += ω×(R·Δc).
   - Every compound child localXf.pos, localAabb, BVH node and localBounds −= Δc.
   - Cached contact localA (or localB, on that body's side) −= Δc. Joint anchors on the body −= Δc.
   - Tank centres, nozzle positions and slosh hinges stored in the body frame −= Δc. Accumulate comShiftBody. Refresh the body's broadphase AABB.
   - The angular velocity is unchanged. Angular momentum about the old point is re-expressed about the new CoM through the ledger/vehicle totals (the S72-2 check is about the world origin).
5. **Slosh (per tank with slosh on):**
   - Apparent gravity g_app = g·gravityScale − a_body, where a_body = (v_cm − v_cm,prevSubstep)/h (lagged one substep and documented). Only the non-thrust, non-contact part enters through the measured acceleration.
   - If |g_app| < 0.05 m/s², the bob is frozen rigidly at its rest point (OQ-S72-4).
   - Otherwise compute m1, L1, H1 from **Dodge 2000 Table 3.2** using the current depth (ξ1 = 1.841, d = 2r), and γ from **Mikishev Eq. 2.6a** with the ½ exponent (Note 286).
   - The bob is a point mass with its own world position and velocity. Integrate it with symplectic Euler under g. Project it onto the sphere |x_bob − x_hinge| = L1 (hinge on the tank axis at H1 above the liquid CoM, in the g_app frame).
   - Apply the projection impulse equal and opposite to the body at the hinge. Damping impulse: −2γω1·m1·(relative tangential velocity)·h, also applied equal and opposite.
   - When L1 or m1 changes with depth, the bob is re-seated at the same angle with momentum conserved by an equal-and-opposite correction.

## 3. Tests (each file ≤ 60 s worker time in the suite; Slice 71 S71-8 lesson)

Files, each with a `.nims` setting `--opt:speed`:
- `tests/test_slice72_variable_mass.nim` (f64)
- `tests/test_slice72_variable_mass32.nim` (f32)
- `tests/test_slice72_variable_mass_world.nim` (lander, snapshot, determinism)

All gates run through `step` / `stepParallel` / `tryStep`.

| Gate | Requirement (f64 / f32) |
| --- | --- |
| S72-1 Tsiolkovsky | Free-space axial burn: Δv = v_e ln(m0/m1) rel ≤ 1e-12 / 1e-5. Sweep m0/m_dry ∈ {1.1, 2.5, 10, 50}, dt ∈ {1/30, 1/240}, ṁ in 3 decades; burnout inside one substep clamps exactly to dry mass. |
| S72-2 momentum ledger | Gimballed, off-axis nozzle, tanks off-centre, no gravity: body + bobs + ledger linear and origin angular momentum conserved rel ≤ 1e-11 / 1e-4 over 2,000 substeps. |
| S72-3 CoM migration | The CoM follows the analytic column formula ≤ 1e-12 m / 1e-5 m. World positions of every compound child vertex are unchanged by each shift ≤ 1e-12 m / 1e-5 m. |
| S72-4 jet damping | Two symmetric tanks (fixed CoM), axial nozzle, transverse spin only, no gravity. ω(t) matches ω0(I/I0)^((le²−kp²)/kp²) rel ≤ 2e-3 at dt = 1/240 with the default substeps. Halving dt cuts the error by a factor of 1.7–2.3 (first order). Cases le²/kp² ∈ {4, 1, 0.25} cover damping, constant ω (rel ≤ 1e-10) and growth. Stop before burnout. |
| S72-5 hover | 1 g. Feed-forward throttle = m·g/(ṁmax·v_e) recomputed each substep from the current mass. Altitude drift ≤ 1e-3 m / 1e-2 m over 10 s while the mass falls ≥ 30 %. |
| S72-6 TVC | Gimbal step: the angle follows the rate limit exactly (≤ 1e-12 rad / 1e-5 rad) and saturates at gimbalMax. The measured angular impulse equals r_e × (m1Δv d) + jet damping per substep, rel ≤ 1e-10 / 1e-4. |
| S72-7 slosh frequency | Heavy vehicle (dry mass/liquid ≥ 1e6) resting on ground, 1 g, initial bob angle 0.05 rad. Zero-crossing frequency over 20 cycles within 1 % (f64) / 2 % (f32) of f11 = (1/2π)√(g·1.841/r·tanh(1.841h/r)). Sweep h/r ∈ {0.25, 0.5, 1, 2}, r ∈ {0.5, 2} m. The Note 286 table values reproduce from `sloshInfo` rel ≤ 1e-12 / 1e-5. |
| S72-8 slosh coupling | (a) The hinge reaction amplitude is within 2 % of m1·g·θ0 in the S72-7 setup. (b) Zero-g vehicle under axial thrust, lateral kick: body + bob + ledger momentum conserved rel ≤ 1e-11 / 1e-4. (c) Model CoM identity m0H0 + m1(H1 − L1) = 0 at rest ≤ 1e-12 / 1e-5. (d) Measured amplitude decay matches γ within 20 % (glycerin-like ν = 1e-3 so it is measurable). |
| S72-9 lander end-to-end | Compound lander (body + 4 legs, two tanks), engine burn → cutoff → touchdown on ground. No penetration beyond the solver's existing contact gate; rest |v| < 1e-3 m/s within 3 s of touchdown; warm-start contacts survive CoM shifts (no contact-count drop on shift substeps). `saveSnapshot` / `restoreSnapshot` with VMAS bit 13 round-trips bit-exactly mid-burn. Worlds without the component write unchanged bytes. |
| S72-10 determinism and compatibility | S == T1 == T4 == T8 state hashes. A world with no variable-mass component is bit-identical to the pre-slice code (Slice 71 golden trace `tests/slice71_reference.tsv` unchanged; orbital thruster tests unchanged). ARC == ORC checked outside the suite. |
| S72-A adversarial | Combined sweep: mass ratio up to 50, ṁ·h > remaining propellant, gimbalRateMax ∈ {0, 1e3} rad/s, h/r ∈ {0.02, 4}, dt ∈ {1/30, 1/240}, both precisions. No NaN, all invariants above hold, and `tryStep` never reports a numerical failure. |

Also: attach-error tests for every `VmError`; T69-0 tracked-config count update (+3 .nims); add the rows to `tests/expected_ok.tsv`.

## 4. Example, benchmark, packaging

- `examples/rocket_hop.nim`: lift-off, hover with TVC, cutoff, landing on legs. It prints the mass, CoM shift and slosh angle. Add it to `nimble examples`.
- `benchmarks/bench_suite.nim` scene `variable_mass_landers_8`.
- `nimble verify_pkg` consumer: attach a component and run 10 steps (all 3 modes).
- The full parallel `nimble test` must stay within the Slice 71 budgets (W ≤ 600 s, F ≤ 660 s strict).

## 5. Cartograph (frozen plan)

- **Reuse from `cg/`:** `tsiolkovskySubstep` (universal-orbital-nbody3d-nim 1.0.1); `combineMassProperties` (universal-inertia3d-nim); `universal-fp-state-hash-nim` (S72-10); `universal-binary-codec-nim` (VMAS chunk).
- **Extract, validate and check in `--no-publish`:**
  - `universal-slosh-emm-nim` 1.0.0: `dodgeCylinderMode(r, h, n)` returns m/m_liq, L, H, ω²/g; `mikishevDamping(r, h, ν, g)`; `sloshBobStep` (projection and damping impulses).
  - `universal-variable-mass3d-nim` 1.0.0: `tankColumnMassProps`, `jetDampingImpulse`, `exhaustLedgerStep`, `gimbalStep`.
  - Both must be pure generic Nim with no engine imports, have tests and an example, and be imported by `variable_mass.nim`. No duplicate copies in `src/`.
- No production deployment, release or merge.

## 6. Fallbacks

- If CoM re-referencing breaks contact warm starts or the S72-10 bit-identity, keep the CoM fixed in v1: tanks must be symmetric about the CoM, and attach returns `vmBadParam` otherwise. Record S72-3 as partial and open OQ-S72-3b.
- If slosh coupling destabilises light vehicles, which the S72-A sweep will reveal, clamp the coupling to bob/vehicle mass ratio ≤ 0.5. Document the clamp and keep S72-7/8 on heavy and moderate vehicles.
- Any unmet gate is recorded honestly as an OQ. Do not loosen tolerances after the fact.
