# Note 221 — Cycle 220 (Slot 0, Build Slice 56 Research): 3D Dynamic Mooring Lines & Subsea Cable Dynamics — Tension-Only Lumped-Mass Cables, Morison Hydrodynamics, Seabed Contact/Friction & Two-Way Floating-Body Coupling

- **Cycle:** 220 (Slot 0 — Research, Synthesis & Vault Building; Even Creative Physics Exploration Track -> Build Slice 56)
- **Date:** 2026-12-26
- **Target Build Slice:** Build Slice 56 (even = Creative Physics Exploration), built at Cycle 223
- **Prior Notes:** Note 216 (Slice 54 marine build; lists "catenary mooring lines / cable dynamics" as a future marine enhancement), Note 220 (Slice 55 build; world.nim now has 3 unified substep kernels)
- **Planned Cartograph Widget:** NEW `universal-mooring-cable3d-nim` v1.0.0 (live-imported through a thin `src/nim_physics/fields/mooring.nim` adapter), moving the Gate 4 ledger from **47/47 live** to **48/48 live**
- **Live Prototype:** none in this slot. The live catenary/Morison/snap-load prototype is queued for Slot 1 (Cycle 221).

---

## 1. Question & Topic Selection Rationale

**Question for Slice 56:** Can `nim-physics` simulate dynamic mooring lines and subsea cables (chains, wire, synthetic rope) in 3D, with axial elasticity, tension-only slack/snap behaviour, submerged weight, Morison drag/added mass driven by the existing Slice 54 wave field, seabed contact with friction, and two-way coupling to floating `PhysicsWorld[T]` rigid bodies, all stepped end-to-end through `PhysicsWorld[T].step()` / `stepParallel()` and validated against analytical catenary solutions and adversarial parameter sweeps?

**Why this topic:**
- Slice 56 is **even**, so it belongs to the Creative Physics Exploration track.
- Slice 54 shipped marine hydrodynamics (nonlinear hydrostatics, Airy/JONSWAP waves, Froude–Krylov, 6×6 added mass, Prony radiation, Morison drag on hulls). Note 216 §4 and `vault/OPEN_QUESTIONS.md` list the **Future Marine Backlog**: nonlinear Stokes/Gerstner steep waves, **catenary mooring lines / cable dynamics**, and propeller/rudder maneuvering. Mooring is the backlog item that ties together the most existing engine pieces: Slice 54 waves and water properties, Slice 40 Cosserat rods (as a comparison baseline and for bending-stiff umbilicals), rigid-body attachments, and heightfields (bathymetry later).
- **Not a duplicate:** the engine has no mooring or cable model. The only buoyancy for bodies is the Slice 54 hull model. Slice 40 Cosserat rods are dry, and their stretch-shear constraint is **bilateral**. Reading `solveRodElement` in `cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib.nim` (lines 633–670) shows `cv = vLocal - (0,0,1)`, which is penalised in both tension and compression. A mooring chain or slack rope carries **no compression**, so a rod used as a mooring line would push when slack instead of going slack. Rods also carry orientation DOFs and bend/twist stiffness that chains do not have. MoorDyn's v1 formulation likewise "neglects bending and torsional stiffnesses" (Hall & Goupee 2015 abstract). So a tension-only lumped-mass cable is a genuinely new capability. Cosserat rods stay the right tool for bending-stiff cables and umbilicals, and a later slice could add hydrodynamic loading to them.
- **Other backlog candidates considered:** nonlinear Gerstner/Stokes waves (a narrower extension of the Slice 54 wave kinematics) and propeller/rudder maneuvering (needs thrust/torque open-water curves and hull maneuvering derivatives; a good later slice once moorings exist, since moored and manoeuvring vessels share the marine body path).
- **End-to-end requirement:** mooring lines attach to marine floating bodies (buoys, barges, platforms) and to fixed anchors, so every test runs through the real `PhysicsWorld[T].step()` with the marine pre-solve field active.

---

## 2. Findings from Literature & Reference Codes

Sources below were fetched or located in this cycle. Abstracts were read where the full text was paywalled.

1. **Hall, M. & Goupee, A. (2015). "Validation of a lumped-mass mooring line model with DeepCwind semisubmersible model test data." *Ocean Engineering* 104, 590–603.** (Abstract read via Tethys Engineering.) Introduces a lumped-mass mooring line model with "axial elasticity, hydrodynamic loading via Morison's equation, and bottom contact", neglecting bending and torsional stiffness "for the sake of computation speed". With prescribed fairlead motions, predicted fatigue and extreme loads matched 1:50-scale DeepCwind tests "to within 10%", and "snap load conditions are predicted consistently". A quasi-static mooring model "significantly underpredicts the mooring loads, especially for fatigue". This supports a **dynamic** model over a quasi-static catenary lookup.
2. **MoorDyn 2.3.1 documentation, "Model Structure"** (https://moordyn.readthedocs.io/en/latest/structure.html). A line has N equal segments and N+1 nodes, indexed from the anchor. Per-line-type parameters include diameter `d`, linear density `rho`, `E`, bending `EI`, internal damping `c` (or a negative value meaning a fraction of critical damping), normal/axial added-mass coefficients `Can`/`Cat`, normal drag `Cdn` (frontal area) and axial drag `Cdt` (surface area), and cross-section `A`. Hydrodynamic loads are applied **at nodes**, with the node tangent taken as the average of the adjacent segment tangents, which "ensures damping of transverse cable vibrations having a wavelength of twice the cable segment length". MoorDyn uses z-up; nim-physics marine uses **y-up** (`MarineEnv.waterY`), so the adapter must map axes.
3. **MoorDyn 2.3.1 documentation, "Features and References"** (https://moordyn.readthedocs.io/en/latest/references.html). v2 adds 6-DOF objects, non-linear tension, wave kinematics, bending stiffness, bathymetry and seabed friction. It cites Hall (2017, EWTEC) on seabed friction and multi-floater systems, Devries & Hall (2018) on seabed friction formulations, and Housner et al. (2022) on bathymetry and friction.
4. **MoorDyn 2.3.1 documentation, "Troubleshooting — Model Stability and Segment Damping"** (https://moordyn.readthedocs.io/en/latest/troubleshooting.html). For the highest axial mode (adjacent nodes out of phase), with w = mass per length: $m = w L/N$, $k = 4EA\,N/L$, and $\omega_n = 2\frac{N}{L}\sqrt{EA/w}$. The internal damping for a segment damping ratio $\zeta$ is $BA = \zeta \frac{L}{N}\sqrt{EA\,w}$, and $\zeta \to 1$ is recommended to damp discretisation resonances. Explicit stability needs $\Delta t < 2\pi/\omega_n$. **Design consequence:** an explicit lumped-mass integrator gets stiffer and needs smaller steps as N grows or EA grows. An **XPBD tension constraint** is unconditionally stable for stiff constraints, which suits the engine's existing substep architecture.
5. **MoorDyn 2.3.1 documentation, "Initialization"** (https://moordyn.readthedocs.io/en/latest/initialization.html). A catenary solver always runs first. If it fails, the line starts as a straight line and is relaxed by upscaled-drag dynamics or a stationary solver. **Design consequence:** provide an analytical catenary initial profile so lines do not start with a transient.
6. **MIT OpenCourseWare 2.019 "Design of Ocean Systems", Lecture 13 "Mooring Dynamics (II)"** (Spring 2011, static catenary analysis). For a line with submerged weight per length $w$, horizontal tension $T_H$, and the touchdown point as origin:
   - shape: $z = \frac{T_H}{w}\left[\cosh\left(\frac{w x}{T_H}\right) - 1\right]$; tension $T = T_H + w z$; arc length $s = \frac{T_H}{w}\sinh\left(\frac{w x}{T_H}\right)$.
   - For a gravity anchor with water depth $h$ and fairlead tension $T_{max}$: $T_H = T_{max} - w h$, suspended length $l_{min} = h\sqrt{\frac{2T_{max}}{wh} - 1}$, vertical fairlead force $T_z = w l_{min}$, horizontal scope $x = \frac{T_H}{w}\sinh^{-1}\left(\frac{w l_{min}}{T_H}\right)$.
   - Load–excursion relation with laid length $l_s$ on the seabed: $X = l - h\sqrt{1 + 2\frac{T_H}{wh}} + \frac{T_H}{w}\cosh^{-1}\left(1 + \frac{wh}{T_H}\right)$.
   - With elasticity (AE): $x = \frac{T_H}{w}\sinh^{-1}\left(\frac{w l_{min}}{T_H}\right) + \frac{T_H l_{min}}{AE}$.
   - The lecture includes worked numbers (e.g. $T_{max} = 1510$ kN, $w = 828$ N/m, $h = 25$ m gives $l_{min} = 300.93$ m, $T_H = 1489$ kN, $T_z = 249$ kN, $x = 300$ m). These make ready-made regression targets. **Caveat:** the PDF text extraction scrambled some symbols, so Slot 1 must re-derive each formula before freezing tolerances.
7. **Davidson, J. & Ringwood, J. V. (2017). "Mathematical Modelling of Mooring Systems for Wave Energy Converters—A Review." *Energies* 10(5), 666.** (Fetched.) The lumped-mass method models a line as "concentrated masses connected by massless springs". Snap loads "are caused when a mooring line becomes slack and is then suddenly re-tensioned, and are essentially discontinuous shock waves". Capturing them needs "adequate spatial and temporal resolution". Physical effects a mooring model must represent include coupling to the floater, buoyancy and weight of the cable and attached buoys/clump weights, sea-floor interaction, snap loads, and mechanical impedance.
8. **Paduano, B. et al. (2020). "Experimental Validation and Comparison of Numerical Models for the Mooring System of a Floating Wave Energy Converter." *J. Mar. Sci. Eng.* 8(8), 565.** (Abstract read.) Compares a quasi-static model with dynamic lumped-mass MoorDyn and OrcaFlex on a 1:32-scale floating OWC with three lines, each with a riser and clump weight. Validation by imposed fairlead displacements showed "good agreement". It notes that small scale "may induce numerical instabilities" and that high-frequency tension content appeared, "likely due to internal resonance". This supports testing clump weights/buoys and watching for segment resonance.
9. **Housner, S. et al. (2022). "Seabed bathymetry and friction modeling in MoorDyn." *J. Phys.: Conf. Ser.* 2362, 012018.** (Abstract via Crossref.) Seabed friction is "primarily represented as a Coulombic friction force, or the product of a kinetic friction coefficient and the seabed contact normal force", with separate transverse and axial coefficients, verified against OrcaFlex.
10. **Hsu, W.-T., Thiagarajan, K. P., Hall, M., MacNicoll, M. & Akers, R. (2014). "Snap Loads on Mooring Lines of a Floating Offshore Wind Turbine Structure." OMAE2014-23587.** (Abstract via Crossref.) A light platform in shallow water with light-to-moderate pretension has "a higher probability of slack line events and hence snap loads during re-engagement", which reduce fatigue life and can occur outside extreme conditions.
11. **Morison slender-body loading:** "3. Loads on Slender Bodies", *Ocean Hydrodynamics for Engineers* (RWU Pressbooks, https://rwu.pressbooks.pub/oceanhydro/chapter/loads-on-slender-bodies/). Morison's equation (Morison, O'Brien, Johnson & Schaaf 1950) has a quadratic drag term $\tfrac12\rho C_d A |U| U$ and an inertia term $\rho C_m V \dot U$. For a moving body the relative-velocity form is used. Listed limits: no vortex-shedding lift, and no fluid memory.
12. **Macklin, M., Müller, M. & Chentanez, N. (2016). "XPBD: Position-Based Simulation of Compliant Constrained Dynamics." MIG '16.** (PDF fetched.) XPBD removes PBD's iteration-count and time-step dependence of stiffness through compliance $\alpha = 1/k$, and gives constraint force estimates $\lambda/h^2$. **Design consequence:** a tension-only XPBD segment constraint with $\alpha = l_0/(EA)$ gives physical axial stiffness independent of substep count, and the fairlead force comes straight from $\lambda$.

**Synthesis:**
- Use a lumped-mass discretisation (nodes = point masses, segments = massless springs), as in MoorDyn and the WEC literature.
- Make segments **tension-only** XPBD distance constraints with compliance $l_0/(EA)$ and optional rate damping, so slack lines carry zero compression and snap re-tensioning is captured.
- Apply **submerged weight** per node: $(m_{node} - \rho V_{node}) g$, with partial submergence by node depth relative to the local wave surface.
- Apply **Morison** normal and tangential drag on relative velocity $u_{fluid} - v_{node}$, using `evalWaveKinematics` from `universal-marine-hydro3d-nim`, plus normal/tangential added mass. Added mass can be lumped into the nodal mass as an anisotropic tensor, as MoorDyn does with its 3×3 node mass matrix `M`.
- **Seabed:** unilateral contact against a flat seabed at $y = waterY - depth$ (bathymetry via heightfield later), with Coulomb friction split into axial and transverse parts.
- **Coupling:** fairlead nodes attach to rigid bodies with the same two-way XPBD attachment pattern as Cosserat rod pins. Anchors are fixed nodes.

---

## 3. Cartograph Library & Department Audit

- **Link status:** `.cartograph/departments -> /home/box/.local/share/cartograph/Departments` and `.cartograph/library -> /home/box/.local/share/cartograph/Widget_Library` are present, so `cartograph link` was not needed.
- **Departments:** only `woodworking` (furniture/shop tooling, including `modeling-*` widgets written in **Python/OpenSCAD, not Nim**). No physics, marine or cable department.
- **Library:** `.cartograph/library/universal/` holds **47** widgets, all Nim and generic over float32/float64. Nothing in `.cartograph/library/` was edited.

| Search term(s) | Hits | Fit |
| :--- | :--- | :--- |
| moor, catenary, cable, winch, seabed | **0** | No mooring/cable widget exists. |
| rope | aerodynamics3d, convex-fracture3d, inertia3d | False positives: substrings of "properties"/"tropExp". |
| chain | featherstone-aba, woodworking docs | Articulated chains of rigid bodies, not cables. |
| anchor | view-factor3d | Unrelated word match. |
| cosserat | **universal-cosserat-rod3d-nim v1.2.0** | Closest structural relative (see below). |
| morison, drag | **universal-marine-hydro3d-nim v1.0.0**, aero, pbf, rheology, fluid-coupling, orbital | Marine widget has `evalMorisonWrench` and wave kinematics. |
| buoyan | marine-hydro3d, pbf, rheology | Marine water density/level. |
| heightfield, terrain | **universal-heightfield3d-nim v1.0.0**, tire, manifold | Future bathymetry. |
| gerstner, propeller, rudder, maneuver | 0 | Other backlog items; no widgets. |
| stokes | rheology3d | Non-Newtonian fluid, unrelated. |

**Candidate widgets:**
- `universal-cosserat-rod3d-nim` v1.2.0 (Nim): Lie-group XPBD rod with stretch/shear/bend/twist, plane contact with friction (`solveRodPlanes`), self-contact, and segment-segment/segment-box narrowphase. The engine wrapper `src/nim_physics/soft/cosserat_rod.nim` adds `attachPin`/`attachWeld` rigid attachments, and `world.nim` `stepCosseratRodsSubstep` does two-way coupling. **Fit:** reuse the attachment and plane-friction patterns, and use it as a dry-catenary comparison baseline. **Not directly reusable** for moorings because stretch-shear is bilateral (resists compression) and it carries orientation DOFs and bending.
- `universal-marine-hydro3d-nim` v1.0.0 (Nim): `MarineEnv` (`waterY`, `rho`, `g`, `depth`, up to `MaxWaveComps` Airy components), `evalWaveSurface`, `wheelerZ`, `evalWaveKinematics` (velocity, acceleration, dynamic pressure), `evalMorisonWrench`. **Fit:** direct reuse for fluid kinematics at cable nodes and for water density and seabed depth (`waterY - depth`).
- `universal-heightfield3d-nim` v1.0.0 (Nim): bathymetry for sloping seabeds in a later extension. Not needed for v1.
- `universal-curve-validation-nim` v1.0.0 (Nim): `ReferenceCurve`, `validateAgainstCurve`, `estimateConvergenceOrder`. **Fit:** test-side comparison of simulated line shapes and tensions against analytical catenary curves and convergence-order checks in N.
- `universal-fp-state-hash-nim`, `universal-binary-codec-nim`: determinism hashing and later snapshot support.

**Conclusion:** no existing mooring/cable widget. Plan a **NEW `universal-mooring-cable3d-nim` v1.0.0** that depends only on the Nim stdlib and takes fluid kinematics through a small callback or precomputed per-node arrays, so it stays standalone. The engine adapter supplies kinematics from the marine widget. Gate 4 goes **47/47 -> 48/48 live**.

---

## 4. Candidate Design

### 4.1 Model
- **Line:** N segments, N+1 nodes. Node mass $m_k = w_{air} l_k / g$ lumped from adjacent half-segments. Optional clump weights or inline buoys as extra nodal mass/volume.
- **Segment constraint (tension-only XPBD):** $C_e = |x_b - x_a| - l_e \ge 0$ active only when stretched. Compliance $\tilde\alpha = l_e/(EA\,h^2)$. Slack segments ($|x_b-x_a| \le l_e$) reset $\lambda_e = 0$. Optional internal damping $BA$ as a dashpot on segment strain rate.
- **Submerged weight:** $F_k = -(m_k - \rho V_k\, s_k) g\,\hat y$, with submerged fraction $s_k \in [0,1]$ from node depth vs local $\eta(x,z,t)$.
- **Hydrodynamics:** node tangent $\hat q_k$ averaged from adjacent segments. Relative velocity $v_r = u - v_k$ split into normal and tangential parts. Drag $F_D = -\tfrac12\rho\, d\, l_k\,(C_{dn}|v_{r,n}|v_{r,n} + C_{dt}\pi |v_{r,t}| v_{r,t})$ (coefficient conventions to be frozen in Slot 2 against MoorDyn's frontal/surface-area definitions). Inertia/Froude–Krylov term $\rho V (1 + C_a)\dot u$ and added mass $-\rho V C_a \dot v$ in normal and axial directions.
- **Seabed:** node contact when $y_k - r < y_{bed}$, positional projection, Coulomb friction with $\mu_{axial}$ and $\mu_{transverse}$ (Housner et al. 2022).
- **Ends:** anchor node fixed (or pinned to a body). Fairlead node attached to a rigid body at a local anchor, two-way, solved in the same style as rod pin attachments.
- **Initialisation:** analytical catenary profile between anchor and fairlead (with laid seabed portion), following MoorDyn's catenary-first initialisation.

### 4.2 World integration (to audit in Slot 1)
- After Slice 55, `world.nim` has 3 unified kernels that call `stepPreSolveFieldsSubstep` (EM, aero, vehicle, orbital, **marine**) and `stepPostSolveSubsystemsSubstep` (articulations, **Cosserat rods**, MLS-MPM).
- Proposal: step mooring lines in the **post-solve** subsystem helper, next to Cosserat rods, so fairlead attachments see the post-contact body pose, as rods do. Marine wave time is advanced in the pre-solve marine step. Slot 1 must check whether cable nodes should sample wave time $t$ or $t+h$, and keep the choice consistent across all 3 kernels.
- `canRunIslandParallel` / `hasActivePostSolveSubsystems` must treat active mooring lines like rods, so coupled lines force the deterministic path.
- `snapshot.nim` `activeOptionalSubsystems`/`hasActiveOptionalSubsystem` must list `mooringSystem` and return `seUnsupportedActiveSubsystem`, as for marine and rods.
- `worldStateHash` must hash mooring state when active.

### 4.3 Draft API (`universal-mooring-cable3d-nim` v1.0.0, generic `T: SomeFloat`)

```nim
type
  MoorVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  MoorLineType*[T: SomeFloat] = object
    diameter*: T          # hydrodynamic & contact diameter
    massPerLen*: T        # dry mass per unit length (kg/m)
    volumePerLen*: T      # displaced volume per unit length (m^2)
    ea*: T                # axial stiffness (N)
    dampingBA*: T         # internal damping; < 0 => -zeta segment damping ratio
    cdNormal*, cdAxial*: T
    caNormal*, caAxial*: T
    seabedMuAxial*, seabedMuTransverse*: T

  MoorEndKind* = enum meFixed, meBody

  MoorEnd*[T: SomeFloat] = object
    kind*: MoorEndKind
    bodyIndex*: int32         # engine maps BodyHandle -> index
    localAnchor*: MoorVec3[T]
    fixedPos*: MoorVec3[T]

  MoorLine*[T: SomeFloat] = object
    lineType*: MoorLineType[T]
    nSegments*: int
    unstretchedLength*: T
    pos*, prevPos*, vel*: seq[MoorVec3[T]]
    invMass*: seq[T]
    lambda*: seq[T]           # per segment, tension = lambda / h^2 * l
    endA*, endB*: MoorEnd[T]
    lambdaEndA*, lambdaEndB*: MoorVec3[T]

  MoorEnv*[T: SomeFloat] = object
    waterY*, rho*, g*, seabedY*: T
    current*: MoorVec3[T]

  FluidKinFn*[T: SomeFloat] = proc (p: MoorVec3[T]; t: T): tuple[u, duDt: MoorVec3[T], eta: T] {.noSideEffect.}

proc initCatenaryLine*[T: SomeFloat](lt: MoorLineType[T]; nSegments: int; length: T;
  anchor, fairlead: MoorVec3[T]; env: MoorEnv[T]): MoorLine[T]
proc solveElasticCatenary*[T: SomeFloat](w, h, horizSpan, length, ea: T): tuple[th, tz, suspended: T, ok: bool]
proc applyMoorForces*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; fluid: FluidKinFn[T]; t, h: T)
proc solveMoorSegments*[T: SomeFloat](line: var MoorLine[T]; h: T)
proc solveMoorSeabed*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T])
proc fairleadTension*[T: SomeFloat](line: MoorLine[T]; h: T): T
proc stepMoorLineSubstep*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T];
  fluid: FluidKinFn[T]; t, h: T; iters: int)
```

Engine adapter `src/nim_physics/fields/mooring.nim`:
```nim
type MooringSystem*[T: SomeFloat] = object
  lines*: seq[MoorLine[T]]
  bodies*: seq[BodyHandle]
  active*: bool

proc addMooringLine*[T: SomeFloat](w: var PhysicsWorld[T]; lt: MoorLineType[T]; nSegments: int;
  length: T; anchor: MooringAnchor[T]; fairleadBody: BodyHandle; localFairlead: Vec3[T]): int32
proc mooringFairleadTension*[T: SomeFloat](w: PhysicsWorld[T]; lineIdx: int32): T
proc mooringNodePositions*[T: SomeFloat](w: PhysicsWorld[T]; lineIdx: int32): seq[Vec3[T]]
```
Storage is allocated at `addMooringLine` time, with zero steady-state allocations per step. The seq-based widget storage must be checked for ARC/ORC allocation behaviour in Slot 1. Fixed-capacity arrays may be needed, as with the Slice 54 `HullMesh`.

---

## 5. End-to-End & Adversarial Numerical Test Plan (draft `tests/test_slice56_mooring_cables.nim`, `T: SomeFloat`, f64 & f32)

All gates run through `PhysicsWorld[T].step()` (and `stepParallel()` where noted) with a marine body or a kinematic driver body.

- **S56-1 Analytical catenary shape & tension (suspended, no seabed contact):** line pinned at both ends, slack, still water, no current. After settling, compare node positions with $z = (T_H/w)(\cosh(wx/T_H) - 1)$ and end tensions with the elastic catenary. Target: shape RMS error < 1% of sag (Slice 40 dry catenary reached 0.58%), using `universal-curve-validation-nim`. Check convergence order in N ∈ {8, 16, 32, 64}.
- **S56-2 Catenary with seabed touchdown & load–excursion:** anchor on seabed, fairlead at depth h. Verify suspended length, $T_z = w l_{min}$, $T_H = T - wh$, and the $X(T_H)$ curve. Include the MIT OCW worked example as a scaled regression after re-deriving it in Slot 1.
- **S56-3 Tension-only slack:** line longer than the end distance, hanging vertically or piled. Segment tensions must be ≥ 0 within tolerance, with no compressive push on the ends. Compare with a Cosserat rod of the same EA to document the difference.
- **S56-4 Submerged weight & buoyancy:** vertical hanging line, fully and partially submerged. Static top tension = submerged weight. A buoyant rope (ρ_line < ρ_water) floats upward.
- **S56-5 Steady current drag:** line in uniform current. Check terminal deflection direction and a drag-dominated equilibrium against a fine-resolution reference computed in the test. Morison normal/tangential split checked on a straight line at 0°, 45°, 90° to the flow.
- **S56-6 Wave-driven dynamics:** regular Airy wave, cable node kinematics vs `evalWaveKinematics`. Line response stays bounded, and the Wheeler-stretched kinematics above SWL stay finite.
- **S56-7 Seabed contact & friction:** dropped line rests on the seabed with penetration ≤ tolerance. A horizontal pull below $\mu N$ does not move laid nodes, and above it they slide. Axial vs transverse $\mu$.
- **S56-8 Two-way moored floating body:** marine buoy/barge with 1–4 spread lines. Equilibrium offset under a steady horizontal force matches the catenary restoring curve. Surge decay returns to equilibrium. Line forces change body motion and body motion changes tensions.
- **S56-9 Snap loads:** prescribed vertical or horizontal fairlead oscillation that drives slack→taut transitions (kinematic driver body). Tension stays ≥ 0, peaks are finite, and peak tension grows monotonically with excitation amplitude and with EA over a sweep. No NaN/Inf.
- **S56-10 Determinism & memory:** `S == T1 == T4 == T8` bit-exact for `step`/`stepParallel`, all solve orders, f64 & f32, `ARC == ORC`, `allocCount = 0` in steady state with `-d:nimAllocStats`.
- **S56-11 Adversarial parameter sweeps:** EA from 1e3 to 1e10 N, N ∈ {2..128}, substeps ∈ {1, 2, 4, 8, 16}, mass ratios line/body 1:1000..10:1, depth from shallow to deep, wave amplitude up to steepness limits, current 0–3 m/s, seabed μ ∈ {0, 0.1, 1}, dt ∈ {1/30, 1/60, 1/240}. Invariants: finite state, no seabed penetration beyond tolerance, non-negative tension, bounded stretch (< e.g. 10% unless EA is tiny), determinism.
- **S56-12 Snapshot guard & packaging:** saving a world with active mooring lines returns `seUnsupportedActiveSubsystem`. `nimble verify_pkg` passes in local, git-URL and develop modes with an external consumer stepping a moored buoy. Gate 4 ledger 48/48 live.

---

## 6. Questions for Slot 1 (Cycle 221) and Slot 2 (Cycle 222)

1. Re-derive the MIT OCW catenary formulas (PDF extraction scrambled symbols) and pick regression numbers.
2. Live prototype: tension-only XPBD segment solve, catenary initialisation, submerged weight, Morison node loads. Measure catenary error vs N in f64 & f32, ARC & ORC, and allocations.
3. Audit the post-solve insertion point in the 3 unified kernels, wave-time sampling, and the island-parallel guard.
4. Decide drag coefficient conventions (frontal vs surface area) against MoorDyn's definitions.
5. Added mass: lumped anisotropic nodal mass vs force form. Check stability for light synthetic ropes.
6. Decide whether clump weights/inline buoys are in v1 scope.
7. Freeze the `S56-*` tolerances and the widget API in Slot 2.
