# 366 — DF-1 research: verified F-16 reference data, atmosphere gates, and flight-layer integration

**Cycle 356 (Slot 0), Jan 1, 2027.** Research only; no engine code changed.
**Focused question:** Which public F-16 data set should DF-1 implement, which external trim and mode values can validate it, and how should a 6-DOF aircraft advance inside the engine?

Labels: **[V]** checked against the cited source this cycle. **[C]** computed this cycle by an independent scratch implementation; not a published value. **[P]** proposed design choice or tolerance. **[U]** unverified or not found. Proposed test tolerances are [P] and can be frozen in cycle 358.

## 1. Summary

1. DF-1 should implement the reduced Stevens–Lewis F-16 model as distributed by Caltech [S3], cross-checked entry by entry against NASA's DAVE-ML file [S4]. Use NASA TP-1538 for mass, inertia, geometry, and limits [S1].
2. **Correction to note 365:** TP-1538 itself tabulates F-16 data over **−20° ≤ α ≤ 90°**, β within ±30°. Only the reduced Stevens–Lewis model is limited to −10°…45°. This gives DF-2 a published F-16 source for most of a Cobra; those pages still need digitization and checking.
3. The Stevens & Lewis book itself was not read, so its numerical trim and mode values remain **[U]**. Two openly available studies provide published values that the scratch model reproduces closely (section 5).
4. The bare F-16 at x_cg = 0.35 c̄ (NASA nominal, Caltech default) is longitudinally unstable in this model. Use **x_cg = 0.30 c̄** for open-loop validation; test 0.35 and 0.38 as instability cases and with a stabilizing controller.
5. **OQ-DF-1 resolved:** each aircraft is one dynamic rigid body in `PhysicsWorld[T]`, driven by a typed flight subsystem every substep. `FlightWorld` is only a thin facade. Bodies store diagonal principal inertia, so the F-16 product of inertia requires a principal-axis frame (section 7).

## 2. Sources and provenance

Downloaded research copies are in `/workspace/df1-cycle356/` (outside the repo, not committed). NTRS timed out for both curl and the web fetcher, so NASA documents were read from Internet Archive copies. The SIAM supplement by Ying Huo returned HTTP 403 and was not used.

| ID | Source | Provenance / license |
|---|---|---|
| S1 | L. T. Nguyen, M. E. Ogburn, W. P. Gilbert, K. S. Kibler, P. W. Brown, P. L. Deal, *Simulator Study of Stall/Post-Stall Characteristics of a Fighter Airplane with Relaxed Longitudinal Static Stability*, NASA TP-1538, Dec 1979 | NTRS 19800005879. Read via https://archive.org/details/NASA_NTRS_Archive_19800005879 (233 PDF pages). SHA-256 `aae0ece64474291368c0b4c816d3ab327c6100329e6eb030c2f4545d0913feb3`. Tables I and III (first page) and VI read visually. |
| S2 | B. L. Stevens, F. L. Lewis, *Aircraft Control and Simulation*, Wiley, 1992 (later editions with Johnson) | Numerical values **not verified** from the book; known through [S3], [S4], [S5]. |
| S3 | Caltech / Richard Murray F-16 Fortran model, https://www.cds.caltech.edu/~murray/projects/afosr95-vehicles/models/f16/ (`f16_deq.f`, `f16_massprop.m`) | Page cites NASA TP-1538; last modified 1995-12-30. `f16_deq.f` is byte-identical to the copy saved for note 365. SHA-256 `06f744f56d132d01230677ea5418be1e9156f80fb69e8cca5ab87aca19b0bbed`; mass file `0bb1e6b0e10562c9a2442b29c228d39bb20bee68e59d3deba011147314fa112c`. No license stated on the page or in these files. |
| S4 | Bruce Jackson (NASA Langley), DAVE-ML *F-16 Subsonic Aerodynamics Model (a la Garza)*, Mod K, 2011-01-28, https://daveml.org/examples/F16_aero.dml ; description https://daveml.org/examples/F16_aero.html | Based on Morelli's adaptation of [S2]. Includes 17 check cases. SHA-256 `6da3fad6192ebf2bd16170c379890df5db03e67a00e9bbdd1b58646803491e73`. Embedded comments carry "Copyright (C) 2000 Eugene A. Morelli"; no explicit license found. |
| S5 | F. R. Garza, E. A. Morelli, *A Collection of Nonlinear Aircraft Simulations in MATLAB*, NASA/TM-2003-212145, Jan 2003 | NTRS 20030013626, read from https://archive.org/details/NASA_NTRS_Archive_20030013626. SHA-256 `df7eb1a40f18c5d025de7759c4c227a36c283b8522f89dd9bed5c7d6b6aaedc9`. F-16 description on printed pp. 29–33. |
| S6 | U.S. Standard Atmosphere, 1976, NOAA/NASA/USAF, Oct 1976, NOAA-S/T 76-1562 | NTRS 19770009539, text from https://archive.org/details/NASA_NTRS_Archive_19770009539; text SHA-256 `c7b12d7f8825ba388a0d466738652c7ff43c52154994c94b94171a45c2c9a48f`. Cross-checks: https://lweb.cfa.harvard.edu/~kchance/EPS238-2014/refdata/us76.dat , https://www.pdas.com/bigtables.html , https://atmos.nmsu.edu/planetary_datasets/earthtemppres.txt . |
| S7 | Concordia University MECH 6091 presentation, *Autopilot Design for an F16 Fighter Aircraft*, 2011, https://users.encs.concordia.ca/~ymzhang/courses/MECH480-6091/CourseProjects&Labs/MECH6091/F2011/MECH6091_Presentation_Group2.pdf | Secondary student presentation; its trim and short-period values match closely. SHA-256 `e4a0a34a965a11989620e451c67aba89cc4b00ca1ee97db3e4a970317bb87cbe`. |
| S8 | A. Farré Gabernet, *Controllers for Systems with Bounded Actuators: Modeling and control of an F-16 aircraft*, MS thesis, UC Irvine, https://bpb-us-e2.wpmucdn.com/sites.uci.edu/dist/2/1678/files/2014/11/MSthesis_AFarre07.pdf | SHA-256 `78ae0242f38b9bdfe668b2ea3692f4cb20f5a7f3b5d66446338ee22ad0a14d1e`. |
| S9 | JSBSim-Team/jsbsim `aircraft/f16/f16.xml` at `ed547936f71d65247e2018179ce3425e2089e472` | File header license GPL. SHA-256 `5f2aed9a946f6464b7670995007c164a0646fe2a05aa4fecb7f83d87dedf8064`; identical to the copy saved for note 365. |
| S10 | Ports: MrMikeWolf/F16Dynamics `87f145b613a095775c1c31d9a8b4fa2a46aa3765` (MIT); isrlab/F16-Model-Matlab `d019742f2fe7f5f25c521bc7e846519b28b759b3` (MIT); EthanJamesLew/f16-flight-dynamics `b7dfdf4e256ca1a91804dcd04f1ef3f37361c3bb` (GPL-3.0) | Licenses as reported by the GitHub repository API. |

nim-physics is MIT-licensed. Write our own Nim equations and embed numerical data with provenance; do not copy GPL code or JSBSim XML. [S3] and [S4] state no explicit license; record the redistribution decision at spec freeze (OQ-DF-15).

## 3. F-16 parameters and coefficient data

### 3.1 Mass, inertia, geometry [V: S1 Table I, printed p. 43]

| Quantity | Published US units | Published SI | Exact conversion for implementation [C] |
|---|---|---|---|
| Weight | 20,500 lb | 91,188 N | mass 9,298.644 kg = 20,500 × 0.45359237 |
| Ix | 9,496 slug·ft² | 12,875 kg·m² | 12,874.85 kg·m² |
| Iy | 55,814 slug·ft² | 75,674 kg·m² | 75,673.62 kg·m² |
| Iz | 63,100 slug·ft² | 85,552 kg·m² | 85,552.11 kg·m² |
| Ixz | 982 slug·ft² | 1,331 kg·m² | 1,331.41 kg·m² |
| Wing span b | 30 ft | 9.144 m | 9.144 m |
| Wing area S | 300 ft² | 27.87 m² | 27.870912 m² |
| Mean chord c̄ | 11.32 ft | 3.45 m | 3.450336 m |
| Reference CG | 0.35 c̄ | 0.35 c̄ | 0.35 |
| Surface limits | symmetric tail ±25°, differential tail ±5.375° per surface, ailerons ±21.5°, rudder ±30°, leading-edge flap 25°, speed brake 60° | | |

- Inertia tensor: [[Ix, 0, −Ixz], [0, Iy, 0], [−Ixz, 0, Iz]]. The matrix form `I ω̇ = M − ω × (I ω + H_engine)` matched the [S3] rotational expressions (with constants from `f16_massprop.m`) to 7×10⁻¹⁶ on 10 random states [C].
- Engine angular momentum is fixed at 216.9 kg·m²/s (160 slug·ft²/s) along body x [S1 p. 40; S3; S5 p. 31].
- [S5] Table 1 and Caltech `f16_massprop.m` agree on 20,500 lb and the same inertias. Caltech defaults: CG 0.35 c̄, g = 32.174 ft/s².
- **Differences between ports:** F16Dynamics uses 20,490.446 lb and g = 32.17. isrlab uses 636.94 slugs, g = 9.806, constant ρ = 1.293, CG 0.30, and puts **+982** in the off-diagonal inertia entries, opposite to the sign implied by [S3]. JSBSim [S9] models an F-16A Block-32 with empty weight 17,400 lb plus pilot and fuel. Do not mix these values.
- Actuators: TP-1538 Appendix A (p. 35) describes 0.0495 s first-order lags for the roll-control surfaces, rate limits of 60°/s for differential tail and 80°/s for ailerons, and rudder command faded to zero between α = 20° and 30°. Farré [S8] Table 2.2 uses elevator ±25°, 60°/s, 0.0495 s. Any remaining actuator constants must be declared [P].

### 3.2 Original NASA data [V: S1 Appendix B, Tables III and VI]

- Low-speed static and forced-oscillation wind-tunnel data from NASA Ames and Langley. Static data cover **−20° ≤ α ≤ 90° and −30° ≤ β ≤ 30°**; dynamic data are at zero sideslip over the same α range (printed p. 37).
- Table III (PDF pp. 51–97) contains the six force and moment coefficients, horizontal-tail settings, leading-edge-flap configurations, aileron and rudder increments, and damping derivatives. Readable headings include CX at δh = −25° and Cm at δh = −10°, 0°, 10°, 25°. Farré counts 50 lookup tables [S8 p. 15]. Rotated pages were not individually cataloged.
- First Table III page: α from −20° to 60° in 5° steps, then 70°, 80°, 90°; β = ±30, ±25, ±20, ±15, ±10, ±8, ±6, ±4, ±2, and 0°. The grid is nonuniform.
- OCR of the scan is poor. Do not ingest the full set from OCR without verification. No full high-α coefficient table was transcribed this cycle.
- Table VI (printed p. 93): idle, military, and maximum thrust at Mach 0.2, 0.4, 0.6, 0.8, 1.0 and altitudes 0–50,000 ft every 10,000 ft; some high-altitude cells are blank. Idle thrust is negative at higher Mach.
- Most TP-1538 runs used CG 0.35 c̄; locations as far aft as 0.39 c̄ were also studied (p. 8). The airframe had slightly negative static longitudinal stability, compensated by its control system.

### 3.3 Reduced Stevens–Lewis model [V: S3, S4, S5]

Every aerodynamic table uses α = **−10, −5, 0, …, 45°** (12 points).

| Table | Second axis | Size |
|---|---|---|
| CX(α, δe), Cm(α, δe) | elevator −24, −12, 0, 12, 24° | 12 × 5 each |
| CZ(α) | none | 12 |
| Cl(α, β), Cn(α, β) | \|β\| = 0, 5, …, 30°; antisymmetric in β | 12 × 7 each |
| DLDA, DLDR, DNDA, DNDR (aileron and rudder increments) | β = −30, −20, …, 30° | 12 × 7 each |
| Damping CXq, CYr, CYp, CZq, Clr, Clp, Cmq, Cnr, Cnp | none; per radian | 9 × 12 |
| Engine idle, military, maximum thrust | altitude 0, 10,000, …, 50,000 ft × Mach 0, 0.2, …, 1.0 | 3 × 6 × 6 |

[S5] describes this as a simplification of the original database that drops second-order dependencies. Garza describes the data as out of ground effect, gear retracted, no external stores.

Body axes: x forward, y right, z down. Angles in the following formulas are degrees; rates are rad/s. The DF-1 public API uses SI and radians.

```
CX = CX(α, δe) + (q c̄ / 2V) CXq
CY = −0.02 β + 0.021 (δa/20) + 0.086 (δr/30) + (b/2V)(CYr r + CYp p)
CZ = CZ(α) [1 − (β/57.3)²] − 0.19 (δe/25) + (q c̄ / 2V) CZq
Cl = Cl(α, β) + DLDA δa/20 + DLDR δr/30 + (b/2V)(Clr r + Clp p)
Cm = Cm(α, δe) + (q c̄ / 2V) Cmq + CZ (0.35 − x_cg)
Cn = Cn(α, β) + DNDA δa/20 + DNDR δr/30 + (b/2V)(Cnr r + Cnp p) − CY (0.35 − x_cg) c̄/b
F = q̄ S (CX, CY, CZ) + (thrust, 0, 0)
M = q̄ S (b Cl, c̄ Cm, b Cn)
```

Signs [S4]: positive elevator is trailing edge down; positive aileron rolls the left wing down; positive rudder is trailing edge left; positive sideslip is wind in the right ear.

Boundary details:
- The elevator **table** ends at ±24°, while the command limit is ±25°. [S3] linearly extrapolates CX and Cm over 24–25°. [S4] declares no extrapolation. Default mode should clamp to the table and flag; a legacy mode may extrapolate only that 1° band [P].
- [S3] clamps the α indices but computes interpolation weights from the unclamped value, so it extrapolates outside the α range. Its engine lookup has no lower clamp. DF-1 must reject non-finite inputs, clamp finite inputs, and emit envelope flags.
- [S3] divides β by 57.3 in the CZ term; [S5] and [S4] use 180/π. Use π by default to match DAVE-ML tolerances [P].

Engine [V: S3, S5 pp. 31–33]: throttle θ in 0…1. Commanded power in percent = 64.94 θ for θ ≤ 0.77, else 217.38 θ − 117.38. The branches differ slightly at 0.77 (first gives 50.0038); throttle 1 gives 100. When the command is ≥ 50 and actual power is ≥ 50, the rate is 5 s⁻¹ toward the command. When the command is ≥ 50 and actual power < 50, the intermediate target is 60 with the below-military rate. When the command is < 50 and actual power ≥ 50, the intermediate target is 40 at 5 s⁻¹. Below military in both, target the command with rate 1 s⁻¹ for ΔP ≤ 25, 0.1 s⁻¹ for ΔP ≥ 50, else 1.9 − 0.036 ΔP. Thrust interpolates idle→military over power 0–50 and military→maximum over 50–100.

The reduced engine differs numerically from NASA Table VI, so keep each engine and aerodynamic data set paired. Sea-level engine gate values [V: S3], lbf:

| Mach | Idle | Military | Maximum |
|---|---:|---:|---:|
| 0 | 1060 | 12680 | 20000 |
| 0.2 | 635 | 12680 | 21420 |
| 0.4 | 60 | 12610 | 22700 |
| 0.6 | −1020 | 12640 | 24240 |
| 0.8 | −2700 | 12390 | 26070 |
| 1.0 | −3600 | 11680 | 28886 |

### 3.4 Cross-comparison of transcriptions

- All 18 DAVE-ML tables [S4] agree exactly, entry by entry, with Caltech [S3]. [S3]+[S4] is therefore the recommended machine-readable baseline.
- F16Dynamics `scripts/aerodata_f16.py` differs from [S3] in **24 entries**: four damping values (CYp at 0°: −1.88 vs −0.188; CYp at 45°: −2.27 vs −0.227; Cmq at −5°: −0.540 vs −5.40; Cnp at 5°: .102 vs −.012), 18 entries of basic Cl, one DLDR, and one DNDA. Its interpolation helpers build axes with `range(-10,45,5)` and `range(-24,24,12)`, omitting the upper endpoints. Do not use this port as the data source.
- The isrlab HDF5 tables and the GPL C++ tables were not compared entry by entry.
- JSBSim [S9] reorganizes the model into lift, drag, and side force and adds Mach corrections, flaps, speed brake, ground effect, and flight controls. Use it only as a separate behavioral cross-check.

## 4. Atmosphere

Existing `evalIsa1976[T](altitudeM)` treats its input as **geopotential** altitude: lapse 0.0065 K/m up to 11,000 m, isothermal 216.65 K above, clamped to [−1000, 20000] m. It performs no geopotential conversion. The flight wrapper must reject non-finite altitude before calling it.

The standard relates geometric altitude Z and geopotential H by H = r0 Z / (r0 + Z), with r0 = 6,356,766 m [V: S6]. World positions are geometric.

**Geopotential gates**, for the existing widget directly [V: S6 Table I; sound speed from NMSU]:

| H (m) | T (K) | p (Pa) | ρ (kg/m³) | sound speed (m/s) |
|---:|---:|---:|---:|---:|
| 0 | 288.150 | 101325 | 1.2250 | 340.2941 |
| 1,000 | 281.650 | 89874 | 1.1116 | 336.434 |
| 5,000 | 255.650 | 54019 | 0.73612 | 320.5295 |
| 11,000 | 216.650 | 22632 | 0.36392 | 295.0696 |

**Geometric gates**, for the flight wrapper [V: S6 geometric table; Harvard; sound speed from PDAS]:

| Z (m) | T (K) | p (Pa) | ρ (kg/m³) | sound speed (m/s) |
|---:|---:|---:|---:|---|
| 0 | 288.150 | 101325 | 1.2250 | 340.29 |
| 1,000 | 281.651 | 89876 | 1.1117 | not in PDAS 5 km steps |
| 5,000 | 255.676 | 54048 | 0.73643 | 320.55 |
| 11,000 | 216.774 | 22699 | 0.36480 | not in PDAS 5 km steps |

Two pressure entries are garbled in the NASA OCR text (H = 1,000 m and Z = 5,000 m). The listed values are resolved using NMSU (89874.5705 Pa) and Harvard and PDAS (540.48 mb; 5.4048E+04 Pa).

Running the current widget this cycle (f64): direct H = 11,000 m gives 216.65 K, 22632.04 Pa, 0.363918 kg/m³; converting Z = 11,000 m gives 216.774 K, 22699.94 Pa, 0.364801 kg/m³. f32 agreed with f64 within 1e-5 relative. Between 5 and 11 km the two altitude conventions differ by about 0.05–0.3% in pressure.

Decision [P]: the flight wrapper converts geometric world altitude to geopotential before calling `evalIsa1976`, with an option for geopotential input. Leave the existing widget unchanged for other subsystems.

The reduced F-16 model [S3] uses ρ = 0.002377 (1 − 0.703×10⁻⁵ h)^4.14 slug/ft³ and T = 519 (1 − 0.703×10⁻⁵ h) °R, with T = 390 °R for h ≥ 35,000 ft. Its density differs from ISA by about +0.005%, +0.05%, +0.17%, −0.01% at 0, 1, 5, 11 km [C]. Provide this only as a legacy validation option; default is ISA 1976.

## 5. Trim points and dynamic modes

No numerical trim or eigenvalue was verified directly from the Stevens & Lewis book [U]. Use the published studies below as external gates and the computed values as clearly labeled regression data.

Scratch model [C]: `/workspace/df1-cycle356/ref.py`, a Python transcription of [S3] with NASA weight and inertia. It reproduces all **17** DAVE-ML static check cases within their published absolute tolerance of 1×10⁻⁶. No Fortran compiler was available, so the original Fortran was not executed.

### 5.1 Published external values

| Case | Published | Scratch [C], legacy atmosphere, x_cg = 0.30 |
|---|---|---|
| Concordia [S7] pp. 5–6: 600 ft/s, 15,000 ft | α = θ = 0.046492 rad; short period −0.90832 ± 1.4472i (ζ 0.5325, ωn 1.70863 rad/s); phugoid listed as −0.0043859 ± 0.072077i (ζ 0.0607, ωn 0.0722 rad/s) | α = 0.046526 rad; short period **−0.90813 ± 1.44711i**. Elevator −2.029°, throttle 0.2245, thrust 2164.7 lbf. |
| Farré [S8] eqs. 2.42–2.43: 160 ft/s, 3,420 ft | α = 35.01°, δe = −11.31°, power 44.62, throttle 0.6871 | α = 35.014°, δe = −11.311°, power 44.618, throttle 0.6871 |
| Farré [S8] eqs. 2.49–2.50: 200 ft/s, 3,000 ft | α = 22.46°, δe = −6.97°, thrust 6125.9 lbf | α = 22.462°, δe = −6.970°, thrust 6125.85 lbf |

Concordia does not state the CG on that slide; 0.30 is inferred from the match.
**Concordia phugoid caveat:** the printed phugoid is inconsistent with the A matrix printed on the same slide (visually checked). Eigenvalues recomputed from that printed matrix give phugoid −0.005199 ± 0.064979i plus a small real root +0.001094, while its short period still matches [C]. Use Concordia as an external gate for trim α and **short period only**, not for its printed phugoid.

A University of Cincinnati thesis (Bhatia, 2016, OhioLINK ucin1479809412341377, Table 1) lists sea-level values at 502.38 ft/s including −0.013251, 0.0368, and 2102. These are close to the computed x_cg = 0.35 case below (δe = −0.01324 rad, α = 0.03694 rad, thrust 2100.5 lbf), but the row labels were not visually checked, so this is supporting evidence only.

### 5.2 Computed regression references [C]

Legacy atmosphere, g = 32.174 ft/s², 20,500 lb. Four-state longitudinal linearization [V, α, θ, q], altitude and engine power frozen.

| Condition | x_cg | α (deg) | δe (deg) | throttle | thrust (lbf) | short period λ (1/s) | phugoid λ (1/s) |
|---|---:|---:|---:|---:|---:|---|---|
| 502 ft/s, 0 ft | 0.30 | 2.2571 | −1.9309 | 0.14852 | 2266.4 | −1.2036 ± 1.4920i (ζ .628, ω 1.917) | −0.008726 ± 0.07398i (ζ .117, ω .0745) |
| 502 ft/s, 0 ft | 0.35 | 2.1165 | −0.7586 | 0.13856 | 2100.5 | −1.9115, +0.0976 | coupled, −0.1506 ± 0.1154i |
| 502 ft/s, 0 ft | 0.38 | 2.0321 | −0.0554 | 0.13256 | 2000.6 | −2.5535, +0.6563 | −0.01641 ± 0.11599i |
| 500 ft/s, 10,000 ft | 0.30 | 3.5997 | −2.2525 | 0.18217 | 2081.9 | −0.8910 ± 1.2971i (ζ .566, ω 1.574) | −0.005854 ± 0.07784i (ζ .075, ω .0781) |
| 600 ft/s, 15,000 ft | 0.30 | 2.6657 | −2.0287 | 0.22448 | 2164.7 | −0.9081 ± 1.4471i (ζ .532, ω 1.708) | −0.005719 ± 0.06615i (ζ .086, ω .0664) |

Lateral [C], 600 ft/s, 15,000 ft, x_cg 0.30, states [β, φ, p, r]: roll −2.6724, spiral −0.01053, Dutch roll −0.3456 ± 3.1057i.

Re-trimming 600 ft/s, 15,000 ft with ISA gives α = 2.6723° and short period −0.9067 ± 1.4460i.
Including altitude adds a slow altitude root and shifts the phugoid, so always record which states were linearized. Multilinear tables are only C0; choose finite-difference steps that stay within a cell or report one-sided derivatives. Farré notes a strong slope change near α ≈ 21° [S8 p. 22].

Garza & Morelli [S5 pp. 13–14] define a climbing-turn trim example: 500 ft/s, 10,000 ft, γ = 20°, turn rate 3°/s, x_cg 0.30. They give no numerical solution; use it as a residual-based test.

### 5.3 Steady level turns [C], x_cg 0.30

Bank angle = acos(1/n). Left turns mirror right turns.

| n | V (ft/s) | h (ft) | bank (deg) | α (deg) | δe (deg) | throttle | turn rate (deg/s) | radius (m) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 600 | 10000 | 60.00 | 5.232 | −3.190 | 0.363 | 5.32 | 1969 |
| 3 | 700 | 5000 | 70.53 | 4.750 | −3.208 | 0.464 | 7.45 | 1641 |
| 4 | 800 | 3000 | 75.52 | 4.467 | −3.191 | 0.574 | 8.92 | 1565 |
| 6 | 850 | 3000 | 80.41 | 6.385 | −4.088 | 0.7946 (corrected, note 367) | 12.83 | 1157 |
| 9 | 900 | 0 | 83.62 | 8.056 | −5.064 | **0.9243, feasible (corrected, note 367)** | 18.32 | 858 |

**Correction (note 367):** the cycle-356 scratch engine used an incorrect above-military interpolation. With the published formula, both 6 g and 9 g above are thrust-feasible in this reduced model; aerodynamic values are unchanged. The trim solver must still return an explicit infeasible status, tested with 4 g at 700 ft/s, 30,000 ft. 18.3°/s is of the same order as the approximate F-16 chart cited in note 365.

## 6. Cartograph candidates

`.cartograph/departments` and `.cartograph/library` were already linked. Searched the 71 current `widget.json` files under `.cartograph/library/` and the repo copies in `cg/` (`src/cg -> ../cg`). Import from `cg/.../src/...`; do not duplicate.

| Widget | Checked signatures / tests | Fit for DF-1 |
|---|---|---|
| universal-aerodynamics3d-nim | `src/aerodynamics3d_lib.nim`: `evalIsa1976[T](altitudeM: T): IsaState[T]`, `sutherlandViscosity[T](tempK: T): T`, `evalAirfoil360`, `finiteWingLiftSlope`. Tests check sea level and 11,000 m. | **Use** for atmosphere; 360° polar for DF-2. The repo copy has two extra quadratic-drag helpers plus a constant compared with the library; ISA code is identical. |
| universal-curve-validation-nim | `initReferenceCurve[T](pts: openArray[DataPoint[T]])`, `evalCurve[T](curve, x)`, `validateAgainstCurve[T](samples, curve, minRelTol, maxRelTol, relDenomFloor)`, `estimateConvergenceOrder[T](stepSizes, errors)`; tests cover these. | **Use** for speed/altitude traces and timestep convergence. Relative bands need care for channels crossing zero. |
| universal-inertia3d-nim | `symEigen3x3[T](a: Mat3[T], maxSweeps = 16): SymEigen3[T]` (descending eigenvalues, right-handed eigenvectors), `inertiaWorld`, `inertiaWorldInv`. f32/f64 test checks reconstruction, orthogonality, det +1. | **Use** to diagonalize inertia at load time. Reorder eigenvectors deterministically to align with body axes. |
| universal-rigid-rotation-nim | `eulerRhsBody`, `gyroImplicitEulerBody`, `freeRigidSplitStep`, `integrateWorldOmega`, `stepRigidRotation`. | Already used by the world. Do not add gyroscopic terms twice. |
| universal-quat3d-nim | `nlerp`, `slerp`, rotation and exponential maps. | Frame conversion and export. |
| universal-fp-state-hash-nim | `initFpStateHasher(seed)`, `updateFloat[T]`, `updateFloats[T]`, `updateUint64`, `finish`; tests check signed-zero normalization in f32/f64. | Hash engine, actuator, controller, fuel, and energy state. |
| universal-finite-check-nim | `isFiniteBits[T]`, `allFinite3`, `allFinite4`, `allFinite`. | Validate tables, commands, and state. |
| universal-symplectic-integrators-nim | `stepRK4`, `stepRK4Ctx`, symplectic Euler, Verlet, Yoshida. | Offline reference only; uses its own 3-D acceleration state. |
| universal-variable-mass3d-nim | engine adapter `dynamics/variable_mass.nim`: `vmGimbalStep(angle, command, rateMax, angleMax, h)`, `vmThrustMoment`, `vmLedgerStep`. | Actuator rate limits, optional fuel burn, DF-2 thrust vectoring. |
| universal-gen-arena-nim | generational handles `isAlive`, `denseIndex`. | Already underlies `BodyHandle`; reuse it. |
| universal-cfd-dem-closures-nim | `trilinearWeights[T](l: RegularLattice; coord: array[3, T]): LatticeStencil[T]`. | **Poor fit**: regular CFD lattice, not nonuniform coefficient tables. |

No dedicated generic multidimensional interpolation widget was found. Write `flight/aero_tables.nim` as a small generic multilinear kernel and propose it for later extraction. This cycle changes nothing in Cartograph.

## 7. OQ-DF-1: integration decision

Evidence from `src/nim_physics/dynamics/`:
- Public `step[T](w: var PhysicsWorld[T], dt: T)` (world.nim 8254) and `stepParallel` (8259) run guarded substep loops. Each substep applies gravity and accumulated forces in `integrateBodyForces`, then `stepPreSolveFieldsSubstep` (7008), then contacts and `integrateBodyPosition`. Serial and parallel paths share this pre-solve hook (7512, 7837).
- There is **no general per-substep force callback**. Subsystems are typed hooks (aero, vehicles, tracked, orbital, marine, variable mass, and others).
- `applyForce` and `applyTorque` add to body accumulators. `stepAeroSubstep` (4962) instead applies direct velocity impulses each substep to avoid substep scaling. During substeps, live position and rotation include `deltaPos` and `deltaRotVec` (`emLivePose`, 4681).
- `BodySim.invInertiaBody` is a **diagonal** `Vec3[T]`. `setBodyMassProperties` installs mass and principal inertia. `createCompoundBody` (world.nim 616) already places compound bodies in a principal-axis frame. Linear and angular velocities are world-frame.
- Defaults: gravity (0, −9.81, 0), 4 substeps, `gmImplicitEuler`, sleeping disabled (solver.nim 67). Default bodies have zero damping.
- Hashing, snapshots, and numerical rollback handle each subsystem separately (for example world_numerical.nim 353 for aero).

**Decision:** aircraft are dynamic rigid bodies inside `PhysicsWorld[T]`. Add `flightSystem: FlightSystem[T]` to the world and call `stepFlightSubstep` from `stepPreSolveFieldsSubstep`, which covers serial and parallel stepping. A separate simulation world would duplicate contacts, CCD, terrain, raycasts, hashing, and rollback. `flight/flight_world.nim` may be a convenience facade, but it always advances through `world.step` and stores no second authoritative pose or velocity.

Requirements:
1. Diagonalize inertia at creation. F-16 principal inertias are 9478.02, 55814, 63117.98 slug·ft²; principal axes tilt only 1.049° about y [C]. Store the fixed rotation between aerodynamic axes and the principal-axis physics body, and align the collider with the aerodynamic axes (for example through compound children). Export the aerodynamic orientation.
2. Apply flight forces and torques as impulses from the live pose; never add gravity twice. Keep aircraft awake if sleeping is enabled. Set damping explicitly to zero.
3. The world already integrates gyroscopic motion; require a gyro mode other than `gmNone`. Add only the engine momentum torque −ω × H_engine.
4. Configure flight worlds Y up with g = 9.80665. Use g = 32.174 × 0.3048 m/s² only for legacy reference validation. Record gravity in the take header.
5. Frames [P]: world +X north, +Y up, +Z east, so NED (N, E, D) → world (N, −D, E). Map aerospace body coordinates (x forward, y right, z down) to engine-local coordinates (forward, up, right) = (x, −z, y). Both mappings are proper rotations, and an aircraft flying level toward north has identity orientation. Record this mapping in the format spec.
6. Include flight state in hashing, snapshots, numerical rollback, and body destruction. If snapshot support slips past DF-1, saving a world with aircraft must fail explicitly rather than drop flight state. Dogfight Blocking needs exact continuation.
7. Reject attaching both strip-theory `AeroSystem` surfaces and a flight model to the same body by default, preventing double aerodynamics.
8. Enable CCD for aircraft terrain contact.

## 8. Draft DF-1 module API refinement

Generic `T: SomeFloat`. Public units are SI, radians, and seconds. Legacy units remain only in conversion and validation fixtures.

```nim
# flight/atmosphere.nim
type
  AtmosphereMode* = enum amIsa1976Geometric, amIsa1976Geopotential, amLegacyF16
  FlightAir*[T] = object
    isa*: IsaState[T]
    mach*, dynamicPressure*: T
    flags*: FlightFlags

func flightAir*[T](cfg: AtmosphereConfig[T]; altitudeM, airspeed: T): FlightAir[T]

# flight/aero_tables.nim
type
  BoundaryPolicy* = enum bpClampFlag, bpStrict, bpLegacyF16

func initTable1*[T](x, values: openArray[T]): Table1[T]
func initTable2*[T](x, y, values: openArray[T]): Table2[T]   # row-major, y fastest
func initTable3*[T](x, y, z, values: openArray[T]): Table3[T]
func lookup*[T](table: Table2[T]; x, y: T; policy: BoundaryPolicy): TableValue[T]

# flight/aircraft_data.nim
type
  DataProvenance* = object
    source*, revision*, sha256*: string
    license*, attribution*: string # note 367
    kind*: ProvenanceKind          # published, reduced, derived, proposed
  AircraftSet*[T] = object
    name*: string
    mass*, wingArea*, span*, chord*, xcg*, xcgRef*: T
    inertiaBody*: Mat3[T]
    engineMomentum*: T
    limits*: ControlLimits[T]
    tables*: AeroTables[T]
    engine*: EngineTables[T]
    provenance*: seq[DataProvenance]
  FlightCommand*[T] = object
    throttle*: T                   # 0..1
    elevator*, aileron*, rudder*: T # direct surface commands, rad

proc loadAircraftSet*[T](name: string): AircraftSet[T]
func aeroCoefficients*[T](s: AircraftSet[T]; input: AeroInput[T]): AeroCoefficients[T]
func aircraftWrench*[T](s: AircraftSet[T]; input: AeroInput[T]; power: T): FlightWrench[T]

# dynamics/world_flight.nim, included by world.nim; facade in flight/flight_world.nim
proc addAircraft*[T](w: var PhysicsWorld[T]; s: AircraftSet[T]; init: AircraftInit[T]): AircraftId
proc setControls*[T](w: var PhysicsWorld[T]; id: AircraftId; cmd: FlightCommand[T])
proc setFlightSchedule*[T](w: var PhysicsWorld[T]; id: AircraftId; schedule: FlightSchedule[T])
func aircraftState*[T](w: PhysicsWorld[T]; id: AircraftId): AircraftState[T]
proc removeAircraft*[T](w: var PhysicsWorld[T]; id: AircraftId)
proc setAutopilot*[T](w: var PhysicsWorld[T]; id: AircraftId; cmd: AutopilotCommand[T]) # note 367
func flightEnergyLedger*[T](w: PhysicsWorld[T]; id: AircraftId): FlightEnergyLedger # note 367

# flight/trim.nim -- offline, never called implicitly during a step
proc trimLevel*[T](s: AircraftSet[T]; airspeed, altitude: T; atm: AtmosphereConfig[T]): TrimResult[T]
proc trimTurn*[T](s: AircraftSet[T]; airspeed, altitude, loadFactor: T; direction: TurnDirection;
                  atm: AtmosphereConfig[T]): TrimResult[T]
func initFromTrim*[T](s: AircraftSet[T]; tr: TrimResult[T]; position: Vec3[T]; heading: T): AircraftInit[T]
```

- Table construction validates finite values, strictly increasing axes, and lengths. Exact grid points return the stored value cast to T. Support nonuniform axes for the full TP-1538 grid in DF-2.
- `AircraftId` wraps the generational `BodyHandle` and a flight slot; stale handles are errors.
- `FlightSystem[T]` shares immutable aircraft sets by index. Per aircraft: engine power, surface deflections, controller state, fuel, schedule cursor, flags, and energy ledger.
- `AircraftState[T]` reports world position, aerodynamic orientation (xyzw on export), world velocity, body rates (p, q, r), true airspeed, α, β, Mach, altitude, load factors, surfaces, power, thrust, and flags. Load factor uses non-gravitational force: `n_z = −F_z / (m g)` at the CG.
- `TrimResult` status is `ok`, `infeasible`, or `noConvergence`, with residuals. Use fixed iteration limits and deterministic initial guesses.
- Schedules follow simulation time; controller updates run at a fixed 60 Hz independent of outer step rate [P]. DF-1 needs a minimal controller for pitch/α, bank, altitude, and speed. An optional direct mode bypasses actuators for open-loop gates.
- Low speed: α = atan2(w, u). Below 5 m/s [P], fade damping terms and flag low speed; at exactly zero airspeed aerodynamic force is zero and angles are defined.
- Fuel: constant mass by default. Optional prescribed fuel-burn rate [P] updates mass and inertia through `setBodyMassProperties`. No published fuel-flow data were found.
- Early export: write minimal `flight_take.json` with schema version, pinned commit, coordinate frame, units, origin, and event-stream stub, per the note 365 addendum.

## 9. Draft end-to-end test plan

Run integration tests in **f32 and f64**. Store fixtures in f64 and cast to T.

### 9.1 Unit and external gates

| Gate | Test | Proposed acceptance |
|---|---|---|
| G1 atmosphere | section 4 tables; direct widget and geometric wrapper; continuity across tropopause | relative ≤ 2e-4 f64, ≤ 3e-4 f32 (table rounding dominates); temperature ≤ 0.002 K |
| G2 table nodes | every node of every aero and engine table | exact equality to stored value cast to T |
| G3 interpolation | midpoints and quarter points; β → −β symmetry | agrees with analytic multilinear interpolation within 1e-12 f64 / 2e-6 f32; CY, Cl, Cn reverse sign |
| G4 NASA check cases | all 17 DAVE-ML [S4] static shots | absolute coefficient error ≤ 1e-6 f64 (published tolerance), ≤ 2e-5 f32 |
| G5 level trim | Concordia and both Farré cases, legacy atmosphere | α within 0.02°, elevator within 0.05°, throttle within 0.005; normalized residuals ≤ 1e-4 f64, ≤ 1e-3 f32 |
| G6 modes | linearize DF-1; Concordia short period and section 5.2 regression | Concordia short-period frequency and damping within 1%; regression values within 1% f64, 3% f32. CG 0.35 and 0.38 show a positive real root. |
| G7 turns | section 5.3 turns at 2, 3, 4, 6 g, left and right; 9 g; 4 g at 700 ft/s, 30,000 ft | residuals as G5; bank within 0.05°; turn rate = g sqrt(n²−1)/V within 1%; mirrored; 6 g and 9 g use corrected throttles (0.7946, 0.9243); 4 g at 700 ft/s and 30,000 ft returns infeasible |
| G8 world integration | start from trim, run through `w.step` | x_cg 0.30, 10 s: altitude drift ≤ 1 m and speed drift ≤ 0.2 m/s f64; ≤ 3 m and ≤ 0.5 m/s f32. Perturbed 120 s run reproduces short-period and phugoid frequencies within 3% f64 / 5% f32. |
| G9 determinism | rerun; serial vs parallel | bit-identical hashes including flight state |
| G10–G15 | note 367 section 11: principal frame, energy, persistence, actual parallel kernels, engine, controller | see note 367 |

Sample DAVE-ML fixtures, V = 300 ft/s. Input: α°, β°, p, q, r (rad/s), elevator°, aileron°, rudder°, x_cg. Output: CX, CY, CZ, Cl, Cm, Cn.
- Nominal: 5, 0, 0, 0, 0, 0, 0, 0, 0.25 → −0.004, 0, −0.416, 0, −0.0466, 0.
- Positive elevator: 5, 0, 0, 0, 0, 12.92, 0, 0, 0.25 → −0.0286033333, 0, −0.514192, 0, −0.1834792, 0.
- Skewed: 16.2, −3.24, 0.56, −0.76, −0.94, 4.567, 7.654, −2.991, 0.123 → 0.0479499453, 0.02735386, −0.7293485255, −0.0269178401, −0.1063858579, 0.0111836548.
- Two DAVE cases command aileron ±24.1°, beyond the ±21.5° physical limit; evaluate those with the pure coefficient function.

### 9.2 Adversarial sweep

Use pairwise covering plus seeded deterministic random combinations, in f32 and f64, 5–10 s per case through `w.step`.
- True airspeed: 0, 0.001, 1, 5, 50, 100, 153, 250, 330, 400 m/s. Above Mach 1 expect envelope flags.
- Altitude: −1001, −1000, 0, 150, 1000, 5000, 10999, 11000, 11001, 15240, 15241, 20000, 20001 m.
- Mass: 0.7, 0.85, 1.0, 1.15, 1.3 × reference, inertia scaled proportionally [P]; CG 0.25, 0.30, 0.35, 0.38, 0.39.
- Outer step rates: 24, 30, 48, 60, 120, 240 Hz; substeps 1, 2, 4, 8.
- Flow and attitude: every α and β breakpoint and adjacent floating-point values; α = ±90°, 180°; vertical climb and dive; inverted flight.
- Commands: neutral, full deflection, beyond limits, throttle −0.1 and 1.1, rapid alternating commands.
- Invalid inputs: NaN and ±Inf in commands, initial state, altitude, and tables; zero or negative mass; invalid inertia; non-monotonic axes; stale handles; dt ≤ 0.

Expected: finite cases stay finite, set correct flags, and never extrapolate silently by default. Invalid inputs are rejected or raise the world's numerical error; default stepping latches the fault, and only the opt-in rollback steps restore the previous state (note 367). Quaternion norm error ≤ 1e-6 f32 / 1e-12 f64. On a stable 10 s perturbation, error against a fine reference decreases approximately first order; report the order with `estimateConvergenceOrder`. No steady-state allocations after warm-up.

### 9.3 Realistic proof-of-viability scene: F-16, 180 s

Start airborne at 300 m above a flat plane. DF-1 has no landing gear, so there is no ground roll. Constant mass, x_cg = 0.30, ISA. A second aircraft at 1.15× mass flies a mirrored profile, exercising multiple bodies. Run through real `PhysicsWorld.step` in f32 and f64, default 60 Hz × 4 substeps. Baseline is calm air; run a separate variant with a steady 5 m/s crosswind.

| Time (s) | Phase | Command |
|---|---|---|
| 0–20 | level acceleration | start trimmed near 85 m/s; military throttle toward 160 m/s; hold 300 m |
| 20–50 | climb | climb to 1,000 m and level off |
| 50–70 | level turn, 2 g | right, coordinated |
| 70–90 | recovery | wings level; accelerate toward 220–240 m/s |
| 90–110 | level turn, 3 g | left |
| 110–130 | level turn, 4 g | right |
| 130–140 | recovery | wings level |
| 140–170 | descent | low throttle, descend toward 400 m, keep Mach ≤ 0.9 |
| 170–180 | final level flight | capture 400 m |

Timings and targets are [P]. Must show:
1. **Traces:** save speed, altitude, α, β, bank, throttle, and load factor at 10 Hz with phase markers. Speed gains ≥ 50 m/s during acceleration; 1,000 ± 30 m at the end of climb; during the last 10 s of each turn, mean load factor within ±0.3 g of target, \|β\| ≤ 2°, altitude within ±40 m; final altitude 400 ± 40 m. Always above 150 m, α within −5°…20°, Mach ≤ 0.95.
2. **Energy closure:** for constant mass, E = ½ m \|v\|² + ½ ω·Iω + m g y. Accumulate thrust work ∫F_T·v dt, aerodynamic work ∫F_A·v dt, rotational work ∫M·ω dt, and contact work separately. Report \|ΔE − ΣW\| divided by the sum of absolute work increments: ≤ 0.5% f64 and ≤ 1.5% f32 [P], decreasing under substep refinement. Also record discrete impulse work to distinguish bookkeeping error from integration error, and report the absolute residual in joules (note 367). In wind, use ground-frame velocities throughout.
3. **Validity:** no NaN/Inf, no damping or sleeping, no envelope-clamp flags in the baseline, no ground contact.
4. **Determinism:** bit-identical reruns at the same precision and build, including engine, actuator, controller, and energy state; serial and parallel agree. Compare f32 with f64 by tolerance: speed RMS ≤ 2 m/s, altitude RMS ≤ 10 m [P], using a local origin.
5. **Rate variants:** 30 Hz and 120 Hz achieve the same phase outcomes.
6. **Export:** the take contains the frame header and reproduces the final pose.

## 10. Next steps

- Cycle 357 (done, note 367): probed principal-axis body and collider alignment, flight impulse ordering, and energy error in a patched copy. Finding an existing digitized full TP-1538 data set for DF-2 remains open.
- Cycle 358: freeze data provenance, boundary policy, tolerances, and the viability scene.
- Cycle 359: build DF-1.
