# Note 285 — Slice 72 Research: Variable-Mass Rigid Bodies (Rockets, Propellant Tanks, Thrust Vectoring and Slosh)

**Cycle 284 (Slot 0 — Build Slice 72 Research, Even Creative Physics Track).** Build is planned for Cycle 287.

## 1. Question and why this one

The engine's rigid world (`dynamics/world.nim`) treats a body's mass as fixed. `setBodyMassProperties` can overwrite mass and inertia, but nothing models mass flow. The only variable-mass physics today is the point-mass Tsiolkovsky thruster in `fields/orbital.nim`, which has no attitude, inertia or contact. Recent creative slices were fluid-heavy (66, 68, 70). This slice opens a different general capability: **rigid bodies that lose or move mass through the real `step()`**.
- Rockets and landers with gimbaled engines and thrust vector control (TVC).
- Propellant tanks whose centre of mass (CoM) and inertia change during a burn.
- Jet damping.
- An equivalent-mechanical slosh mode coupled to the vehicle.

All of these work with contacts, joints, snapshots and `stepParallel` (for example a lander touching down on legs, or a hop test on a pad).

**Question:** what is the smallest correct, deterministic model of variable-mass rigid bodies inside the existing world? It must conserve momentum (body plus exhaust ledger), match closed-form references, and keep the fixed-mass path bit-identical.

## 2. Sources (verified this cycle)

- F. O. Eke, *Dynamics of Variable Mass Systems*, NASA CR-208246, final report on grant NAG-2-4003, UC Davis, 1998 (ntrs.nasa.gov 19980210404). It derives translational and rotational equations for general variable-mass systems and concludes that **the jet-damping moment and the moment from inertia variation dominate attitude dynamics** (discussion of its eq. 18). Fetched and read this cycle.
- F. O. Eke and T. C. Mao, "On the Dynamics of Variable Mass Systems", 2002 (journal version; listed in search results, not fetched).
- T. Irvine, *An Introduction to Fluid Slosh*, Rev. A, Vibrationdata, 2013. Upright cylindrical tank: f_ij = (1/2π)·sqrt((g ξ_ij / R)·tanh(ξ_ij h / R)), where ξ_ij are roots of J_i'(ξ) = 0 and ξ_11 = 1.84118. Its worked example (g = 386 in/s², d = 48 in, h = 36 in) gives 0.8626 Hz. **I reproduced 0.8626 Hz independently this cycle.**
- H. N. Abramson (ed.), *The Dynamic Behavior of Liquids in Moving Containers*, NASA SP-106, 1966; and F. T. Dodge, *The New "Dynamic Behavior of Liquids in Moving Containers"*, Southwest Research Institute, 2000. These are the standard references for equivalent mechanical (pendulum or spring-mass) slosh models. Both are located (vibrationdata.com hosts the SwRI update) but **not yet read**. The pendulum mass fraction m1/mL, hinge height and damping must be copied from Dodge 2000 in Slot 1 before they are frozen.
- Jolt Physics `MotionProperties` exposes runtime mass and inertia overrides. A Jolt discussion covers shifting the CoM at runtime; this is a design reference only, not a validation reference.

## 3. Physics model (draft)

**Variable-mass body** (opt-in `VariableMassComponent[T]` per body handle):
- Dry mass properties plus N tanks. Each tank holds propellant mass, a local fill-dependent CoM (cylindrical tank: liquid column of height h(m) at tank bottom along the local acceleration axis, frozen to the tank axis in v1), and the inertia of that column.
- Composite properties are recomputed each substep with **`combineMassProperties` from `universal-inertia3d-nim`** (Steiner composition plus principal axes).
- The body's reference point stays the composite CoM. When the CoM moves by Δc, the body position shifts by R·Δc and the linear velocity gets ω × (R·Δc). The material points then do not move. Test: hull vertices are unchanged across a CoM shift.

**Engines:**
- Each engine has a mount point, nominal axis, gimbal angles with rate and angle limits (TVC), mass flow ṁ, exhaust velocity v_e and throttle.
- Thrust F = ṁ v_e along the gimbaled axis, applied at the nozzle exit.
- Mass decrement uses the exact substep from **`tsiolkovskySubstep` (`universal-orbital-nbody3d-nim` 1.0.1)**. Its newMass = dry + remaining propellant formulation avoids float32 drift.

**Rotation:**
- Integrate H = I ω and include the variable-mass terms identified by Eke 1998: inertia variation (İ ω) and the jet-damping moment from mass leaving at the nozzle with the body's rotational velocity.
- The exact signs and the closed-form planar transverse decay are to be derived in Slot 1 from Eke CR-208246 and checked against a hand-integrated reference. Nothing is frozen without that derivation.

**Exhaust ledger:** every substep accumulates the momentum and angular momentum carried away by expelled mass, so body plus ledger is conserved in the absence of external forces (closes the S72 conservation gates).

**Slosh mode (one per tank):**
- A spherical pendulum of length L1 = g_eff/ω1², where ω1² = (g_eff ξ_11 / R)·tanh(ξ_11 h/R) and g_eff is the magnitude of the local non-gravitational specific force (thrust/mass, or support reaction).
- Pendulum mass is m1 = (fraction from Dodge 2000) × liquid mass. The rest is rigid with the tank.
- Linear viscous damping ζ per Dodge 2000. The pendulum is coupled through the existing joint solver or as an internal constraint force.
- When g_eff falls near zero (coast), the mode switches off (pendulum frozen to the tank). This is flagged as a known low-g limitation (OQ-S72-4).

Precomputed reference numbers (g = 9.81 m/s², ξ_11 = 1.84118):

| R (m) | h (m) | f_11 (Hz) | L1 (m) |
| --- | --- | --- | --- |
| 0.5 | 1.0 | 0.9560 | 0.2719 |
| 0.5 | 0.25 | 0.8152 | 0.3740 |
| 1.0 | 0.5 | 0.5764 | 0.7479 |
| 2.0 | 4.0 | 0.4780 | 1.0876 |

Example Δv: m0 = 1000 kg, dry mass 400 kg, v_e = 3000 m/s gives Δv = 3000·ln 2.5 = 2748.872 m/s.

## 4. Draft gates (S72-1..10; all through world `step` / `stepParallel`, f32 and f64)

1. **Tsiolkovsky:** free-space burn at fixed throttle; Δv matches v_e·ln(m0/m1) (f64 rel ≤ 1e-12, f32 ≤ 1e-5). Sweep m0/m_dry ∈ {1.1, 2.5, 10, 50}, dt ∈ {1/30, 1/240}, ṁ in 3 decades.
2. **Momentum ledger:** body plus exhaust linear and angular momentum conserved (f64 ≤ 1e-11 relative) with gimbal sweeps and off-axis CoM.
3. **CoM migration:** tank drain moves the composite CoM along the tank axis exactly as the analytic column formula predicts. Material points do not move when the CoM shifts (vertex drift ≤ 1e-12 m).
4. **Jet damping:** transverse spin decay matches the Slot 1 closed form (tolerance frozen at Slot 2). Includes the case where the nozzle is closer to the CoM than the gyration radius (sign check).
5. **Gravity turn / hover:** vertical hover under throttle control in 1 g holds altitude while mass drops, and throttle tracks m(t)·g/(ṁ_max·v_e) analytically.
6. **TVC:** gimbal step response; the torque equals r × F about the composite CoM at each substep; gimbal rate and angle limits are respected.
7. **Slosh frequency:** lateral impulse on a tank in 1 g gives free oscillation at f_11 from the table (≤ 1 % after 20 cycles, f64). Sweep h/R ∈ {0.25, 0.5, 1, 2} and R ∈ {0.5, 2} m.
8. **Slosh coupling:** the lateral force on the vehicle matches m1 ω1² × displacement amplitude. Total momentum stays conserved with slosh on.
9. **Contacts:** a lander touches down on 4 legs with draining tanks; no penetration growth; it settles at rest; snapshot save and restore round-trips bit-exactly.
10. **Determinism and compatibility:** S == T1 == T4 == T8 hashes. The fixed-mass world is bit-identical when no component is attached. ARC == ORC.

Adversarial sweep: mass ratio up to 50, ṁ up to burnout in a single substep (clamp), extreme gimbal rates, and a nearly empty tank (h → 0, so L1 → R/ξ_11 at the shallow limit; check that tanh stays finite).

## 5. Cartograph search (Cycle 284)

Searched `.cartograph/library/universal` (61 widgets) for mass flow, rocket, thrust, slosh, variable mass and tank. Departments: woodworking only.
- **Reuse:** `universal-orbital-nbody3d-nim` 1.0.1 `tsiolkovskySubstep` (exact burn substep); `universal-inertia3d-nim` `combineMassProperties` (Steiner composite plus principal axes); `universal-symplectic-integrators-nim` and `universal-rigid-rotation-nim` (rotation update, to check in Slot 1); `universal-fp-state-hash-nim` (determinism hashes); `universal-binary-codec-nim` (snapshot section).
- **No slosh or variable-mass rigid-body widget exists.** Candidate extraction at build: `universal-variable-mass3d-nim` (pure composite and tank kernels, jet-damping moment, exhaust ledger) and possibly `universal-slosh-emm-nim` (equivalent mechanical model frequencies and parameters).

## 6. Next wakes

- **Cycle 285 (Slot 1):** read Dodge 2000 and SP-106 for the cylindrical pendulum parameters (m1/mL, hinge height, damping). Derive and prototype the jet-damping closed form from Eke 1998. Prototype CoM-shift kinematics and the momentum ledger against live `world.nim`.
- **Cycle 286 (Slot 2):** freeze the API, tolerances and widget plan.
- **Cycle 287 (Slot 3):** build, using the parallel `nimble test`.
