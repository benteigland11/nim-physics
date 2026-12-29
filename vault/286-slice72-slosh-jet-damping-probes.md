# Note 286 — Slice 72 Probes: Slosh Model Parameters, Jet-Damping Closed Form, CoM Re-Referencing

**Cycle 285 (Slot 1 — Build Slice 72 Probes, Even Creative Physics Track).** Follows Note 285. Answers OQ-S72-1, OQ-S72-2 and OQ-S72-3. Probe source and logs: `/workspace/slice72-work/` (Dodge text extract) and this note.

## 1. Slosh equivalent mechanical model (resolves OQ-S72-2)

Source: F. T. Dodge, *The New "Dynamic Behavior of Liquids in Moving Containers"*, SwRI, 2000. Text extracted from the vibrationdata.com PDF with `pdftotext` this cycle.
- **Table 3.2, "Model Parameters for a Cylindrical Tank"**, credited to Bauer 1964. Here d is the diameter and h the liquid depth; m_liq = (π/4)ρd²h; ξ1 = 1.841, ξ2 = 5.329, ξ3 = 8.531, and ξn ≈ ξn−1 + π.
  - Slosh mass: m_n = m_liq · d·tanh(2ξ_n h/d) / (ξ_n(ξ_n² − 1)h)
  - Pendulum length: L_n = d / (2ξ_n tanh(2ξ_n h/d))
  - Hinge location (above the liquid CoM): H_n = h/2 − (d/(2ξ_n))·[tanh(ξ_n h/d) − 1/sinh(2ξ_n h/d)]
  - Rigid mass: m_0 = m_liq − Σ m_n. Its location H_0 is set by the moment balance m_0 H_0 + Σ m_n (H_n − L_n) = 0, so the model CoM equals the liquid CoM.
  - Rigid inertia I_0 comes from the Figure 3.3 ratio (graph only). **v1 uses the frozen-liquid inertia for the rigid part and records this as a documented approximation (OQ-S72-5).**
  - The layout of the hinge expression in the PDF was ambiguous. Its sign convention is checked by the CoM balance identity in gate S72-8, not assumed.
- **Damping**, Mikishev & Dorozhkin 1961 (Dodge Eq. 2.6a):
  - γ = 0.79·√Re₁·[1 + 0.318/sinh(1.84 h/R)·(1 + (1 − h/R)/cosh(1.84 h/R))], with Re₁ = ν/√(g R³).
  - For h > 2R this reduces to γ = 0.79·√Re₁. The extracted PDF text lost the ½ exponent. I restored it because 2π·0.79 = 4.96, which matches the classic log-decrement coefficient 4.98·ν^½R^−¾g^−¼.
  - This is valid only while the wall slosh amplitude stays ≤ 0.1R (Dodge §2).
  - Water, R = 0.5 m, deep tank: γ = 7.51e-4. In-engine damping is therefore tiny, which makes frequency gates easy to measure.
- Independent cross-check: L_1 from Table 3.2 reproduces g/ω₁² from the Irvine (2013) formula to 4 decimals (0.2719 / 0.3740 / 0.7480 / 1.0877 m in the Note 285 table). The same tanh law, written with d instead of R, confirms the transcription.

First-mode parameters for the build tests (ξ1 = 1.841):

| R (m) | h (m) | m1/m_liq | L1 (m) | H1 (m) |
| --- | --- | --- | --- | --- |
| 0.5 | 1.0 | 0.2271 | 0.2719 | 0.2554 |
| 0.5 | 0.25 | 0.6603 | 0.3740 | 0.2653 |
| 1.0 | 0.5 | 0.6603 | 0.7480 | 0.5306 |
| 2.0 | 4.0 | 0.2271 | 1.0877 | 1.0217 |
| 0.5 | 0.05 | 0.8277 | 1.4919 | 1.4670 |

A nearly empty tank gives a large slosh fraction with the bob near the liquid layer (H1 − L1 ≈ −h/2), as expected. v1 includes the first mode only and treats higher modes as optional (m2/m_liq is about 0.0118 at h/R = 2).

## 2. Jet damping (resolves OQ-S72-1)

**Derivation (control volume about the instantaneous CoM).** Model the body plus its contents as a control volume, neglect internal relative flow except at the exit, and let mass leave at the nozzle exit r_e (relative to the CoM) at rate ṁ > 0 with relative velocity u. Then:

d(Iω)/dt = M_ext − ṁ·r_e × (ω × r_e) − ṁ·r_e × u

This is the Thomson/Eke structure. Eke CR-208246 identifies the inertia-variation term (İω) and the jet-damping term (ṁ·r_e × (ω × r_e)) as dominant. An axial nozzle with axial u gives r_e × u = 0. A transverse spin ω_t with axial r_e = −l_e·axis gives r_e × (ω × r_e) = l_e² ω_t, so:

I ω̇_t = −(İ + ṁ l_e²) ω_t

**Closed form for gate S72-4.** Take propellant drained symmetrically about a fixed CoM with transverse gyration radius k_p (that is, İ = −ṁ k_p²) and constant ṁ, so I(t) = I0 − ṁ k_p² t. Then:
- ω_t(t) = ω0 · (I(t)/I0)^((l_e² − k_p²)/k_p²)
- H(t) = I ω = H0 · (I/I0)^(l_e²/k_p²)
- The k_p → 0 limit is ω0·exp(−ṁ l_e² t / I0).
- The spin damps when l_e > k_p and grows when l_e < k_p. The l_e = k_p case keeps ω constant: the sign check.

Checked against RK4 with 20,000 steps (this cycle):

| k_p² | l_e² | closed form | RK4 | rel err |
| --- | --- | --- | --- | --- |
| 0.5 | 4 | 6.4115417656e-2 | 6.4115417656e-2 | 8.9e-15 |
| 1 | 1 | 2.0e-1 (constant) | 2.0e-1 | 0 |
| 1e-9 (→ exp limit) | 2 | 4.4932896412e-2 | 4.4932896423e-2 | 2.4e-10 (limit approximation) |

A fourth case (k_p² = 4, I going negative before t = 30 s) was invalid: burnout. The build must clamp at burnout (I ≥ I_dry) and stop mass flow. The gate's sweep must stay before burnout or test the clamp explicitly.

**Ledger.** Each substep, the angular momentum leaving is ΔL_ex = ṁΔt·[r_e × (ω × r_e + u)] (world frame, about the CoM, plus the CoM-transport term for the linear part). Gate S72-2 checks I_new ω_new + Σ ΔL_ex = I_0 ω_0 to integration accuracy.

## 3. CoM re-referencing against live `world.nim` (resolves OQ-S72-3)

Live code reading (`dynamics/arena.nim`, `collision/compound.nim`):
- `BodySim.pos` **is** the CoM and the shape origin.
- Inertia is stored as a diagonal principal `invInertiaBody: Vec3`, so the body frame must be principal.
- Compound children carry `localXf` already re-centred into the parent principal-axis CoM frame, with `localAabb`, BVH `nodes` and `localBounds` in that frame.

**Design (frozen at Slot 2 unless a blocker appears):**
- The variable-mass component attaches only to **compound** bodies; a single convex shape has no offset slot. Attaching it to a non-compound body returns an error, documented.
- On a CoM shift Δc (body frame):
  - pos += R·Δc
  - linVel += ω × (R·Δc)
  - every child localXf.pos −= Δc; every localAabb, BVH node and localBounds is translated by −Δc. This is a pure translation, so BVH topology stays valid.
  - Contact-cache local anchors are translated by −Δc. A test must confirm warm starts survive.
- v1 requires tank axes aligned with the body's principal axes, so inertia stays diagonal. A misaligned tank is rejected. Principal-axis re-diagonalisation is deferred (OQ-S72-6).
- Material-point invariant: world positions of all child vertices are unchanged across a shift (gate S72-3, ≤ 1e-12 m f64, ≤ 1e-5 m f32).
- Snapshot: the component state (propellant masses, slosh pendulum states, ledger, gimbal angles) needs a new NPHY section. Reuse `universal-binary-codec-nim`.

## 4. Cartograph (Cycle 285)

- Re-checked: `tsiolkovskySubstep` (orbital-nbody 1.0.1) returns `(dvMag, newPropRem, newMass)` with burnout clamping, so it fits the per-engine mass decrement directly. `combineMassProperties` (inertia3d) composes parts with Steiner plus symmetric eigen, so it fits dry mass plus tank columns plus slosh rigid mass. No slosh or variable-mass widget exists.
- Planned extraction: `universal-slosh-emm-nim` (Table 3.2 parameters, Mikishev damping, pendulum step); `universal-variable-mass3d-nim` (jet-damping moment, exhaust ledger, tank column mass properties, burnout clamp).

## 5. New open questions

- **OQ-S72-5:** rigid-mass inertia I_0 from Dodge Fig. 3.3 is graphical only. v1 uses frozen-liquid inertia; quantify the error later.
- **OQ-S72-6:** principal-axis re-diagonalisation for asymmetric tank layouts, which interacts with contact caches and the diagonal inertia storage.
