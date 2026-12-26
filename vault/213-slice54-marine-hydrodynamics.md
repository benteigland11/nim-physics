# Note 213 — Build Slice 54 Research (Cycle 212, Slot 0): 3D Marine Hydrodynamics — Nonlinear Hydrostatics, Waves, Froude–Krylov, Added Mass & Radiation Memory

- **Cycle:** 212 (Slot 0 — Research, Synthesis & Vault Building; Even Creative Physics Exploration Track -> Build Slice 54)
- **Date:** 2026-12-26
- **Target Build Slice:** Build Slice 54 (Even Creative Physics Exploration)
- **Planned Cartograph Widget:** NEW `universal-marine-hydro3d-nim` v1.0.0 (live-imported via a thin `src/nim_physics/fluid/marine.nim` wrapper), advancing the Gate 4 ledger from **46/46 live (100.0%)** to **47/47 live (100.0%)**
- **Live Prototype:** `vault/prototypes/cycle212_marine_hydro_proto.nim` (started by an interrupted earlier run at 07:21 CT; inspected, fixed and re-verified in this cycle)

---

## 1. Topic Selection Rationale

Slice 54 is an **even** slice, so under the approved 3:1 loop balance it belongs to the **Creative Physics Exploration** track. After 53 slices, `nim-physics` covers rigid bodies, soft bodies, PBF/MLS-MPM fluids, acoustics, thermal/radiative multiphysics, electromagnetics, brittle fracture, aerodynamics/BEMT, vehicles/terramechanics, orbital mechanics and deterministic snapshots. Free-surface **marine** physics is still missing:

- The only buoyancy in `src/` is `buoyancyPlaneField` (`src/nim_physics/fields/fields.nim`, `dfBuoyancyPlane`), a particle-style approximation: it uses a linear submerged fraction `clamp((r - h)/(2r), 0, 1)` across `[-r, +r]` of a bounding `bodyRadius`, applies the force at the body centre, and has no centre-of-buoyancy offset, no waterplane/metacentric restoring torque, no waves and no added mass.
- PBF/MLS-MPM can represent water, but a resolved free surface around a ship-scale hull is far too expensive for real-time or engineering use. Potential-flow marine hydrodynamics gives buoyancy, waves and radiation at rigid-body cost.

**Selected: 3D Marine Hydrodynamics** with these pillars:
1. **Nonlinear hydrostatics** by exact convex-polyhedron clipping against the (locally planar) free surface: submerged volume, centre of buoyancy, waterplane area, centroid and second moments, hence metacentric height $GM = KB + BM - KG$ and the righting-arm curve $GZ(\phi)$.
2. **Linear (Airy) waves**, finite and infinite depth, solved by Newton dispersion; multi-component and multi-directional superposition; Pierson–Moskowitz and JONSWAP spectra scaled to $H_s$; Wheeler stretching for kinematics above the still-water line.
3. **Froude–Krylov** excitation: integrate the undisturbed incident-wave dynamic pressure over the wetted hull.
4. **Added mass** (constant infinite-frequency tensor, with the analytic sphere value as the reference) and **Cummins radiation memory**, realized as a **Prony / state-space** approximation so the convolution needs no history buffer.
5. **Morison / viscous drag** (quadratic drag plus inertia), with slamming and planing (Wagner / Savitsky-type) left as optional Slot 1/2 extensions.

This serves games (boats, floating debris, buoyancy puzzles with correct capsize behaviour), engineering (seakeeping checks, moored-body response, pile wave loads) and scientific computing (Cummins-equation time-domain simulation driven by BEM coefficients from WAMIT/Capytaine).

---

## 2. Literature & Reference-Engine Analysis

1. **Newman, J. N. (1977). *Marine Hydrodynamics*. MIT Press.** Linear wave theory and the dispersion relation $\omega^2 = gk\tanh(kh)$; hydrostatic restoring coefficients from waterplane moments ($C_{33} = \rho g A_{wp}$, $C_{44} = \rho g \nabla\, GM_T$); added mass and damping; the Froude–Krylov force as the integral of the incident-wave pressure.
2. **Faltinsen, O. M. (1990). *Sea Loads on Ships and Offshore Structures*. Cambridge University Press.** Morison's equation, slamming (Wagner), wave spectra (PM, JONSWAP), and radiation/diffraction decomposition.
3. **Cummins, W. E. (1962). "The Impulse Response Function and Ship Motions." DTMB Report 1661.** Time-domain equation with memory:
   $$(M + A_\infty)\ddot{x} + \int_0^t K(t-\tau)\dot{x}(\tau)\,d\tau + Cx = F_{exc}(t)$$
   where $K(t) = \frac{2}{\pi}\int_0^\infty B(\omega)\cos(\omega t)\,d\omega$ is the retardation function.
4. **Ogilvie, T. F. (1964). "Recent Progress Toward the Understanding and Prediction of Ship Motions." 5th Symposium on Naval Hydrodynamics.** Relates the frequency-domain added mass/damping to the Cummins impulse-response formulation (Kramers–Kronig-type relations).
5. **Pérez, T. & Fossen, T. I. (2008). "Time- vs. Frequency-domain Identification of Parametric Radiation Force Models for Marine Structures at Zero Speed." *Modeling, Identification and Control* 29(1), 1–19.** And **Pérez, T. & Fossen, T. I. (2009). "A Matlab Toolbox for Parametric Identification of Radiation-Force Models of Ships and Offshore Structures." *Modeling, Identification and Control* 30(1).** Frequency-domain identification of radiation forces and replacement of the convolution by a stable linear state-space model (MSS toolbox FDI). This is the basis for our Prony/state-space memory.
6. **Morison, J. R., O'Brien, M. P., Johnson, J. W. & Schaaf, S. A. (1950). "The Force Exerted by Surface Waves on Piles." *Petroleum Transactions, AIME* 189, 149–154.** $F = \tfrac12\rho C_d D |u|u + \rho C_m \tfrac{\pi D^2}{4}\dot u$.
7. **Wheeler, J. D. (1970). "Method for Calculating Forces Produced by Irregular Waves." *Journal of Petroleum Technology* 22(3), 359–367.** Stretching $z^* = D\frac{D+z}{D+\eta} - D$ maps the instantaneous surface to $z=0$.
8. **Pierson, W. J. & Moskowitz, L. (1964)** fully developed sea spectrum; **Hasselmann et al. (1973)** JONSWAP peak-enhancement spectrum; **Tessendorf, J. (2001). "Simulating Ocean Water." SIGGRAPH course notes** for FFT/Gerstner ocean surfaces in games.
9. **BEM reference codes:** **WAMIT** (commercial 3D panel code) and **Capytaine** (Ancellin, M. & Dias, F. (2019). "Capytaine: a Python-based linear potential flow solver." *JOSS* 4(36), 1341), which produce the $A(\omega)$, $B(\omega)$ and excitation coefficients that a Prony fit would turn into state-space radiation models.
10. **Real-time engine buoyancy approaches:**
    - **Kerner, J. (2015). "Water Interaction Model for Boats in Video Games."** (*Gamasutra*/Game Developer): subdivided hull triangles, hydrostatic pressure at triangle centroids, plus drag and lift.
    - **Box2D** buoyancy sample / **LiquidFun** `b2BuoyancyController`: clip the polygon against the water surface and apply $\rho g A_{sub}$ at the submerged centroid (2D analogue of our exact clipping).
    - **Jolt Physics** `BodyInterface::ApplyBuoyancyImpulse`: buoyancy from the submerged volume ratio of the body's shape, applied at the centre of buoyancy, with linear and angular fluid drag.
    - Design lesson: games want cheap, stable, orientation-correct buoyancy (exact submerged volume + centroid). Engineering use additionally needs waves, added mass and radiation memory. Slice 54 should offer both tiers.

---

## 3. Cartograph Library & Department Audit

- **Link status:** `.cartograph/departments -> /home/box/.local/share/cartograph/Departments` and `.cartograph/library -> /home/box/.local/share/cartograph/Widget_Library` are present, so no `cartograph link` was needed.
- **Departments:** `.cartograph/departments/` contains only `woodworking` (furniture/shop tools). **No marine, fluid or physics department matches.**
- **Library:** `.cartograph/library/universal/` holds **46** widgets, and `cg/` holds the same **46** installed widgets. Nothing inside `.cartograph/library/` was edited.

| Search term | Hits (widget.json / sources) | Relevance to Slice 54 |
| :--- | :--- | :--- |
| buoyancy | `universal-pbf-fluid3d-nim` v1.20.0, `universal-rheology3d-nim` v1.20.0 | **Thermal** (Boussinesq) buoyancy of fluid particles only (`PbfBuoyancyDef`, `ThermalBuoyancyDef`). Not rigid-body Archimedes buoyancy. |
| hydrostatic, hydrodynamic, marine, airy, gerstner, jonswap, froude, cummins, prony, state-space, morison, slam, planing, ocean, hull, spectrum, memory, convolution | **0** | No existing marine widget. |
| wave | `universal-acoustic-probe3d-nim` | Acoustic waveforms, unrelated. |
| added mass, radiation | `universal-vibro-panel3d-nim`, `universal-view-factor3d-nim`, rheology | Vibro-acoustic modal added mass / radiation efficiency, unrelated physics. |
| drag | pbf, rheology, fluid-coupling, aerodynamics, orbital | Particle/aero/atmospheric drag; Morison quadratic form is trivial to write locally. |
| polyhedron, clip, half-space, plane | **`universal-convex-fracture3d-nim` v1.0.0**, `universal-inertia3d-nim` v1.1.0, `universal-contact-manifold3d-nim` v1.1.0, `universal-onb3d-nim` | **Closest reusable pieces** (see below). |
| water | view-factor, static-bvh, heightfield, rheology | Incidental word matches only. |
| fluid | pbf, fluid-coupling, reverb, vibro-panel | Resolved-fluid solvers, not potential-flow marine. |
| spectral | `universal-spectral-psd-nim` v1.0.0 | Welch PSD/FFT for acoustics. Could analyse simulated wave elevation later; does not synthesise spectra. |

**Candidate widget inspection:**
- `universal-convex-fracture3d-nim` v1.0.0 `clipHalfSpace[T: SomeFloat](p: CfConvexPolyhedron[T]; nRaw: CfVec3[T]; dRaw: T): CfConvexPolyhedron[T]` clips to `dot(n,x) <= d`, stays watertight with Euler $\chi = 2$ on vertex/edge/coplanar cuts, and has scale-aware tolerances. `polyMassProperties[T](p; density): CfMassProps[T]` gives exact Kallay volume/CoM/inertia. **But** `CfConvexPolyhedron` stores `seq` vertices/faces, and the clip allocates `newSeq`, `initTable` edge maps and cap loops. It is a good **reference/validation oracle**, but it cannot sit on the zero-steady-state-allocation hot path. Slice 54 needs a fixed-capacity version (as in the prototype).
- `universal-inertia3d-nim` v1.1.0 provides generic `Vec3`/`Mat3`/`Quat` math (`rotateVec`, `quatFromAxisAngle`, `inertiaWorld`). Reuse it for body-frame transforms and the 6×6 added-mass tensor algebra.
- `universal-quat3d-nim` v1.0.0, `universal-fp-state-hash-nim` v1.0.0 (FNV-1a with `-0.0 -> +0.0`) and `universal-binary-codec-nim` v1.0.0 (Slice 53 snapshots, so marine state such as Prony states and wave time must be serialisable later) are reusable support widgets.
- `universal-heightfield3d-nim` v1.0.0 could later supply bathymetry for finite-depth waves. Not needed for v1.

**Conclusion:** there is **no existing marine-hydrodynamics widget**. Plan: a **NEW `universal-marine-hydro3d-nim` v1.0.0**, which moves Gate 4 from **46/46 to 47/47 live**.

---

## 4. Live Prototype: Inspection, Fixes & Verification

The untracked prototype from the interrupted run (33,595 bytes) compiled and ran, but inspection found two problems, and a third showed up while running:

1. **C16 Morison inertia reference had the wrong sign.** At $x=0$, $u = u_a\cos(\omega t)$, so $\dot u = -\omega u_a\sin(\omega t)$. The reference used $+\omega u_a\sin(\omega t)$, giving `inertia=4.709e+02` (f64) / `4.712e+02` (f32). **Fixed** the sign.
2. **C16 used a central finite difference with `eps=1e-4` for `du/dt`.** After the sign fix, f64 matched (`2.522e-07`), but f32 was still off by `3.775e-01` because of roundoff. **Fixed** by using the analytic local acceleration $\dot u = \omega^2 a e^{kz}\sin(kx - \omega t)$ in the inertia force. The finite-difference value is now reported only as a diagnostic.
3. **Performance:** a full run took several minutes. Profiling (`/proc` RIP sampling) showed time spent in `memset`/`memcpy`. Each clip zero-initialised a `MaxV x MaxV` (400×400) edge table and copied ~380 KB fixed-capacity `Poly`/`ClipResult` objects, and the C5 roll/GZ loops run ~3×10⁶ clips. **Refined** with `.noinit.` on the clip result/locals, a compact touched-edge cache (linear scan over crossed edges only), and an out-parameter `clipSubmerged(..., result: var ClipResult[T])` so `submergedProps` no longer zero-fills a `ClipResult`. All non-C16 outputs and both hashes stayed **bitwise identical** to the original prototype.

### Live results (Nim 2.4.4, `-d:release`, final prototype)

| Build | Precision | Hash | C11 steady-state allocs (2000 clips) |
| :--- | :--- | :--- | :--- |
| `--mm:arc` | f64 / f32 | `0x0C5711125BB9A3B6` / `0x1864A9F7F068C333` | `(allocCount: 0, deallocCount: 0)` / `(allocCount: 0, deallocCount: 0)` |
| `--mm:orc` | f64 / f32 | `0x0C5711125BB9A3B6` / `0x1864A9F7F068C333` | `(allocCount: 0, deallocCount: 0)` / `(allocCount: 0, deallocCount: 0)` |
| `--mm:arc -d:nimAllocStats` | f64 / f32 | same hashes | `(0, 0)` / `(0, 0)` |
| `--mm:orc -d:nimAllocStats` | f64 / f32 | same hashes | `(0, 0)` / `(0, 0)` |

ARC and ORC outputs are byte-identical (`diff` clean).

| Check | Invariant | float64 | float32 |
| :--- | :--- | :--- | :--- |
| C1a | Axis-aligned box clip, 21 offsets: volume / centroid / waterplane area error | `2.961e-16` / `4.441e-16` / `0.000e+00` | `1.589e-07` / `2.980e-07` / `0.000e+00` |
| C1b | Rotated box split identity (988 cases): volume / mixed-centroid / waterplane mismatch | `7.401e-16` / `3.622e-16` / `4.102e-16` | `3.179e-07` / `1.437e-07` / `2.076e-07` |
| C1c | Box cut by tilted plane through centre = half volume | `7.401e-17` | `0.000e+00` |
| C2 | Icosphere sub=1 / sub=2 poly split identity volume error (clip self-consistency) | `1.578e-15` / `1.317e-15` | `7.168e-07` / `5.891e-07` |
| C2 | Icosphere cap vs **analytic sphere** cap (tessellation deficit, not a clip error; see note) | `7.047e-01` / `2.258e-01` | same |
| C3 | Surface pressure integral vs Archimedes $\rho g V$ / centroid torque | `8.746e-16` / `3.865e-15` | `6.223e-07` / `1.420e-06` |
| C4a | Floating box (4×2×1, ρ=500) settles to draft 0.5 | err `6.537e-12` | err `0.000e+00` |
| C4b | Heave period vs $2\pi/\sqrt{\rho g LB/m}$ | `1.418503` vs `1.418503`, rel `1.419e-07` | `1.418751`, rel `1.744e-04` |
| C5a | $BM = I_{wp}/\nabla = B^2/(12T)$ | `0.666667` (ref `0.666667`), $GM$ `0.416667` | same |
| C5b | $GZ(\phi)$, $\phi \le 0.14$: err vs $GM\sin\phi$ / vs wall-sided $GM + \tfrac12 BM\tan^2\phi$ | `9.237e-04` / `4.163e-17` | `9.237e-04` / `2.235e-08` |
| C5c | Roll period vs $2\pi\sqrt{I_{xx}/(mg\,GM)}$ | `2.004875` vs `2.006067`, rel `5.941e-04` | `2.005283`, rel `3.907e-04` |
| C6 | Airy dispersion Newton, 4 depths × 8 ω: max residual / max iters | `3.399e-16` / 5 | `1.656e-07` / 4 |
| C7 | Deep-water dynamic pressure decay; surface velocity | `0.000e+00`; `0.600000` = ref | same |
| C8 | Froude–Krylov on submerged box, 16×16 quadrature vs analytic face integrals | maxAbs `2.808e-04`, rel `1.065e-06` | maxAbs `5.463e-03`, rel `2.072e-05` |
| C9 | Sphere added mass = ½ displaced mass | `261.799388` kg, `0.500000` | `261.799408` kg, `0.500000` |
| C10 | 3-term Prony state-space vs exact piecewise-constant convolution (N=4000) | rel `3.166e-15`; work `13.008241` | rel `2.266e-06`; work `13.008286` |
| C12 | Submerged sphere rise with implicit added mass | `4.905000` (err `4.530e-14`), ratio `0.500000` | `4.905030` (err `3.004e-05`), ratio `0.500000` |
| C13 | Floating sphere heave period, no added mass / with added mass | rel `4.995e-05` / `4.998e-05` | rel `4.635e-04` / `4.485e-04` |
| C14 | $4\sqrt{m_0}$ vs $H_s$: PM / JONSWAP(γ=3.3) | rel `7.060e-04` / `5.018e-04` | rel `9.021e-04`–`9.498e-04` / `1.413e-04`–`2.764e-04` |
| C15 | Wheeler stretching endpoints and monotonicity | `0` / `0` / `true` | `0` / `0` / `true` |
| C16 | Morison pile drag / inertia (analytic $\dot u$); central-FD diagnostic | `2.842e-14` / `2.842e-14`; FD `6.423e-10` | `1.526e-05` / `3.052e-05`; FD `2.164e-05` |

**Notes on weak spots (for Slot 1):**
- **C2:** the icosphere is a coarse stand-in for a sphere. Its own volume is `3.658712` / `4.047005` vs `4.188790`, and the cap error is dominated by the missing spherical segments near the bottom, where the relative error blows up for small caps. The clip itself is exact on the polyhedron (split identity ~1e-15). Slice 54 tests should compare against the polyhedron, or use a finer hull within capacity.
- **C5c:** the roll-period error (~6e-4) comes from the finite 0.05 rad amplitude (nonlinear GZ) plus semi-implicit Euler. It is acceptable, but a smaller-amplitude check would tighten it.
- **C8:** quadrature error, not a model error. Production code should use analytic or high-order triangle quadrature for the exponential pressure.
- **C13:** the floating-sphere added mass uses the fully submerged sphere value $\tfrac12\rho V$ as an approximation. The check confirms consistency with that model, not a validated free-surface added mass.
- **C10:** the Prony kernel here is a synthetic 3-exponential retardation function. Fitting Prony terms to BEM $B(\omega)$ data is still open.
- **Multi-directional waves:** `WaveComp` carries a direction vector, but the checks use a single direction. Multi-directional superposition and Gerstner waves are left for Slot 1.
- **Fixed capacities:** `MaxV=400`, `MaxF=720`, `MaxFV=64`. Each `Poly[T]` is ~380 KB (f64), so per-body scratch must be shared, not stored per body.

---

## 5. Preliminary API Sketch (`universal-marine-hydro3d-nim` v1.0.0, generic `T: SomeFloat`)

```nim
type
  MarineEnv*[T] = object            # still-water plane, rho, g, depth, wave components
    waterY*, rho*, g*, depth*: T
    waves*: array[MaxWaveComponents, WaveComponent[T]]
    nWaves*: int
  WaveComponent*[T] = object
    amplitude*, omega*, k*, phase*: T
    dir*: Vec3[T]                   # horizontal unit direction
  HullMesh*[T] = object             # fixed-capacity convex polyhedron (local frame)
    nv*, nf*: int
    v*: array[MaxHullVerts, Vec3[T]]
    f*: array[MaxHullFaces, HullFace]
  SubmergedProps*[T] = object
    volume*: T
    centreOfBuoyancy*: Vec3[T]
    wpArea*: T
    wpCentroid*: Vec3[T]
    wpIxx*, wpIzz*, wpIxz*: T
  RadiationState*[T] = object       # Prony states per radiation channel
    z*: array[6 * MaxPronyTerms, T]
  MarineScratch*[T] = object        # shared, caller-owned; keeps hot path zero-alloc
    clipped*: ClipResult[T]

func dispersionK*[T](omega, depth, g: T): T
func waveElevation*[T](env: MarineEnv[T]; x, z, t: T): T
func wavePressureDynamic*[T](env: MarineEnv[T]; p: Vec3[T]; t: T): T
func clipBelowSurface*[T](hull: HullMesh[T]; n: Vec3[T]; d: T; res: var ClipResult[T])
func submergedProps*[T](hullWorld: HullMesh[T]; n: Vec3[T]; d: T; s: var MarineScratch[T]): SubmergedProps[T]
func hydrostaticLoad*[T](props: SubmergedProps[T]; env: MarineEnv[T]; refp: Vec3[T]): Wrench[T]
func froudeKrylovLoad*[T](hullWorld: HullMesh[T]; env: MarineEnv[T]; t: T; s: var MarineScratch[T]): Wrench[T]
func radiationStep*[T](rs: var RadiationState[T]; prony: PronyModel[T]; vel: array[6, T]; dt: T): array[6, T]
func morisonForce*[T](rho, cd, cm, diameter, length: T; uRel, duDt: Vec3[T]): Vec3[T]
func spectrumPM*[T](f, hs, fp: T): T
func spectrumJonswap*[T](f, hs, fp, gamma: T): T
```

**Zero-allocation hot-path strategy:** fixed-capacity arrays only; caller-owned `MarineScratch[T]` reused across bodies; `.noinit.` on large scratch objects with explicit initialisation of counters; compact touched-edge cache instead of a dense edge table; Prony state-space memory (O(N_p) per step, no history buffer); deterministic accumulation order for bitwise reproducibility.

**Coupling into `src/nim_physics/`:**
- Shapes: `ConvexShape` (`skBox`, `skConvexHull` with `hullTris`, `skSphere`/`skCapsule` via tessellation or analytic caps) in `collision/shapes.nim` must be converted to `HullMesh` once at registration.
- World: add a `MarineSystem[T]` and `stepMarineSubstep(h)`, following `stepOrbitalSubstep` / `stepVehiclesSubstep`, hooked into all 7 `world.nim` substep sites plus the `substepTeamWorker` barrier and the island-parallel guard. Include marine state (Prony states, wave clock) in the conditional `worldStateHash` and in Slice 53 snapshots (new optional chunk).
- Added mass couples velocity updates: the 6×6 effective mass $(M + A_\infty)$ needs either an implicit per-body solve or injection into the solver.
- Keep the existing `buoyancyPlaneField` for particles; the marine layer is for rigid bodies.

---

## 6. Questions for Slot 1 (Cycle 213) and Slot 2 (Cycle 214)

1. **Waterplane normal:** use the still-water plane, or the local wave tangent plane per body (nonlinear FK on the instantaneous surface)? How should partially wetted faces above z=0 be handled (Wheeler vs clamping)?
2. **Non-convex hulls / compounds:** clip each convex piece of a `ckCompound`, or require convex decomposition? What about `skSphere`/`skCapsule` analytic submerged caps?
3. **Capacity:** choose `MaxHullVerts`/`MaxHullFaces` so that realistic hulls fit while scratch stays small. Consider a compact indexed representation to cut the ~380 KB `Poly`.
4. **Added mass:** implicit coupling with the 6×6 $A_\infty$ tensor vs diagonal approximation. Check stability for light bodies ($A_\infty \gg m$).
5. **Prony fitting:** include an offline Prony/vector-fitting helper, or accept user-supplied poles/residues? Passivity check (radiation damping must dissipate energy).
6. **Snapshot/rollback:** define the marine chunk for `snapshot.nim` (wave time, Prony states, per-body hull registry).
7. **Diffraction:** include diffraction forces (Haskind relation) or only Froude–Krylov in v1?
8. **Slamming/planing:** include Wagner slamming or Savitsky planing in Slice 54, or defer?
9. **Determinism:** verify `S==T1==T4==T8` with marine forces, and sleeping/waking of floating bodies (a floating body is never at rest in waves).
