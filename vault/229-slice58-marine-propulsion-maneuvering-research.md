# Note 229 — Cycle 228 (Slot 0, Build Slice 58 Research): 3D Ship Propulsion & Maneuvering — Four-Quadrant Propellers, Slipstream Rudders & Hull Cross-Flow Drag on Marine Bodies

- **Cycle:** 228 (Slot 0 — Research, Synthesis & Vault Building; Even Creative Physics Exploration Track -> Build Slice 58)
- **Date:** 2026-12-27
- **Target Build Slice:** Build Slice 58 (even = Creative Physics Exploration), built at Cycle 231 (Slot 3)
- **Prior Notes:** Note 216 (Slice 54 marine build; lists "propeller/rudder maneuvering models" as a future marine enhancement), Note 221 (Slice 56 research; deferred propeller/rudder maneuvering until moorings exist), Note 224 (Slice 56 build), Note 228 (Slice 57 build; NPHY v2 snapshots now cover rods, marine and mooring)
- **Planned Cartograph Widget:** NEW `universal-marine-propulsion3d-nim` v1.0.0 (live-imported through a thin `src/nim_physics/fields/propulsion.nim` adapter), moving the Gate 4 ledger from **48/48 live** to **49/49 live**
- **Live Prototype:** none in this slot. A standalone prototype of the four-quadrant propeller, slipstream rudder and cross-flow strip integration is queued for Slot 1 (Cycle 229). This slot did run a small Python check of the published B4-70 Fourier coefficients (Section 2.2).

---

## 1. Question & Topic Selection Rationale

**Question for Slice 58:** Can `nim-physics` propel and steer 3D floating rigid bodies with marine propellers and rudders (four-quadrant thrust and torque, including bollard, reverse and crash-stop regimes; propeller slipstream acting on the rudder; hull cross-flow drag and yaw damping for turning), coupled to the Slice 54 marine hydrodynamics (added mass, waves, Morison drag) and Slice 56 moorings, stepped end-to-end through `PhysicsWorld[T].step()` / `stepParallel()`, and validated against published propeller data, analytical straight-line/turning relations, IMO manoeuvrability criteria and adversarial parameter sweeps?

**Why this topic:**
- Slice 58 is **even**, so it belongs to the Creative Physics Exploration track.
- `vault/OPEN_QUESTIONS.md` "Remaining Marine Backlog (Even Creative Track)" lists: nonlinear Stokes/Gerstner steep waves; **propeller/rudder maneuvering models**; sloping bathymetry and bending-stiff umbilicals.
- Note 221 §1 explicitly deferred propeller/rudder maneuvering as "a good later slice once moorings exist, since moored and manoeuvring vessels share the marine body path". Moorings shipped in Slice 56 and their state is now snapshot-covered (Slice 57), so that precondition is met.
- **Not a duplicate:** the engine has no thrust-producing marine actuator. Slice 54 marine bodies are passive (hydrostatics, waves, radiation, drag). Slice 48 aerodynamics has rotor thrust, but in air and without water inflow/wake-fraction physics. Slice 50 vehicles drive wheels on terrain.
- **Other backlog candidates considered:** Gerstner/Stokes steep waves (a narrower extension of the Slice 54 wave kinematics), sloping bathymetry (needs heightfield coupling; smaller), bending-stiff umbilicals (extends rods/moorings). Propulsion/maneuvering adds a genuinely new control capability and reuses the most existing systems (marine bodies, added mass, waves, moorings, snapshots).
- **End-to-end requirement:** propellers and rudders are attached to marine rigid bodies, so every test runs through the real `PhysicsWorld[T].step()` with the marine pre-solve field active.

---

## 2. Findings from Literature & Reference Codes

Sources were fetched and read in this cycle unless marked otherwise.

### 2.1 Open-water propeller coefficients and hull interaction
1. **Wageningen B-series open-water charts volume** (definitions after Oosterveld & van Oossanen 1975), https://zenodo.org/records/8352831/files/Wageningen%20B-series%20open%20water%20propeller%20performance%20charts,%20and%20propeller%20performance%20behind%20ship.pdf . Defines $J_0 = V_0/(nD)$, $k_{t0} = T_0/(\rho n^2 D^4)$, $k_{q0} = Q_0/(\rho n^2 D^5)$, $\eta_0 = J_0 k_{t0}/(2\pi k_{q0})$. Behind a hull the effective advance is reduced by the wake fraction: $J_0 = (1-w)J$. Regression limits are given per blade number (e.g. $z=4$: $0.40 \le A_E/A_0 \le 1.00$). The polynomial coefficient tables themselves are not in this volume; the engine should therefore use user-supplied $K_T(J), K_Q(J)$ curves or the four-quadrant data below rather than hard-coding unverified polynomial coefficients.
2. **Oosterveld, M. W. C. & van Oossanen, P. (1975). "Further computer-analyzed data of the Wageningen B-screw series."** *Int. Shipbuilding Progress* 22(251). DOI 10.3233/ISP-1975-2225102 (metadata only; full text not consulted).

### 2.2 Four-quadrant propeller model (bollard, reverse, crash-stop)
3. **Smøgeli, Ø. N. (2006). PhD thesis, NTNU**, https://assor.folk.ntnu.no/PhD%20Thesis/Smogeli_PhD_Thesis.pdf . §2.1.2: the advance angle at $0.7R$ is $\beta = \arctan\big(V_a/(0.7\pi n D)\big) = \arctan(J_a/(0.7\pi))$, with quadrants 1: $V_a\ge0, n\ge0$; 2: $V_a\ge0, n<0$; 3: $V_a<0, n<0$; 4: $V_a<0, n\ge0$. Coefficients $C_T = T_a/[\tfrac12\rho(V_a^2+(0.7\omega R)^2)\tfrac{\pi}{4}D^2]$, $C_Q = Q_a/[\tfrac12\rho(V_a^2+(0.7\omega R)^2)\tfrac{\pi}{4}D^3]$ are 20th-order Fourier series in $\beta$ (van Lammeren et al. 1969). Conversion: $K_T = C_T\,\tfrac{\pi}{8}(J_a^2 + 0.7^2\pi^2)$, same for $K_Q$. §2.1.3 gives a simplified three-term version that "gives very coarse approximations". Appendix A, Table A.3 reproduces the **Wageningen B4-70 Fourier coefficients** $k=0..20$; Table A.1 gives the example propeller: $D=4$ m, $K_{T0}=0.445$, $K_{Q0}=0.0666$, reverse $K_{T0r}=0.347$, $K_{Q0r}=0.0628$, bollard pull $T_{bp}=490$ kN, $Q_{bp}=295$ kNm at $n_{bp}=2.05$ rps, $\rho=1025$. §2.1.7: $V_a = U(1-w_h)$.
   - **Check run this cycle (Python, float64):** evaluating Table A.3 and converting with (2.37)/(2.38) gives $K_T(0)=0.4451$, $K_Q(0)=0.06660$; reverse bollard $K_T=-0.3471$, $K_Q=-0.06280$; and $K_{T0}\rho n^2 D^4 = 490.7$ kN, $K_{Q0}\rho n^2 D^5 = 293.8$ kNm, all matching Table A.1. Open-water values: $J=0.2$: 0.3849 / 0.05954; $0.4$: 0.3002 / 0.04834; $0.6$: 0.2186 / 0.03695; $0.8$: 0.1244 / 0.02448; $1.0$: 0.0146 / 0.00924.
   - **Implementation note:** $\beta$ must use a two-argument arctangent $\operatorname{atan2}(V_a,\,0.7\pi n D)$ so that the sign of $n$ selects the quadrant; $T_a = C_T(\beta)\,\tfrac12\rho\,(V_a^2+(0.7\omega R)^2)\tfrac{\pi}{4}D^2$ stays finite through $n=0$ and $V_a=0$ because the dynamic pressure uses $V_{0.7}^2$.

### 2.3 MMG maneuvering model: propeller, rudder and slipstream
4. **Yoshimura, Y. (2005). "Mathematical Model for Manoeuvring Ship Motion (MMG Model)."** Workshop on Mathematical Models for Operations involving Ship-Ship Interaction, Tokyo, https://researchmap.jp/ship_yoshimura/misc/24740416/attachment_file.pdf . MMG splits $X_S = X_H + X_R + X_P$ (same for $Y, N$). Propeller: $X_P = (1-t)\rho K_T D_P^4 n^2$, $K_T = a_0 + a_1 J + a_2 J^2$. Rudder: $X_R = -(1-t_R)F_N\sin\delta$, $Y_R = -(1+a_H)F_N\cos\delta$, $N_R = -(x_R + a_H x_H)F_N\cos\delta$, with $F_N = \tfrac{\rho}{2}A_R f_\alpha U_R^2 \sin\alpha_R$ and Fujii's slope $f_\alpha = 6.13\Lambda/(2.25+\Lambda)$. Slipstream inflow $u_R = \varepsilon(1-w)u\sqrt{\eta\left(1+\kappa\left(\sqrt{1+8K_T/(\pi J^2)}-1\right)\right)^2 + (1-\eta)}$, lateral $v_R = \gamma_R(v + r l_R)$, $U_R^2 = u_R^2+v_R^2$, $\alpha_R = \delta - \tan^{-1}(-v_R/u_R)$. Example model-ship coefficients (Table 2): $a_0=0.3560, a_1=-0.2930, a_2=-0.1675$, $1-w=0.61$, $1-t=0.73$, $\varepsilon=1.137$, $\kappa=0.551$, $\eta=0.914$, $1-t_R=0.709$, $a_H=0.28$, $x_H/L=-0.377$, $\gamma_R=0.467$, rudder aspect ratio $\Lambda=1.801$.
   - **Trap:** $8K_T/(\pi J^2)$ is singular at $J=0$ (bollard) and the square root is undefined for $K_T<0$ (reverse). It must be rewritten in $n, V_a$ (e.g. momentum-theory induced velocity $\tfrac12\big(-V_a + \sqrt{V_a^2 + 8T/(\rho\pi D^2)}\big)$ for $T>0$) so it is finite at bollard and defined in reverse. Slot 1 to derive and test.
5. **Yasukawa, H. & Yoshimura, Y. (2015). "Introduction of MMG standard method for ship maneuvering predictions."** *J. Mar. Sci. Technol.* 20, https://link.springer.com/article/10.1007/s00773-014-0293-y (abstract only; the PDF link returned HTML).
6. **Sutulo, S. "Basics of Ship Manoeuvrability" (lecture notes, rev. 2013)**, https://fenix.tecnico.ulisboa.pt/downloadFile/1970943312391368/DMN_SS_manoeuvring_2013.pdf . Eq. (2.209)–(2.210): $C_{RN} = C_{RN}^{\alpha*}\sin\alpha_R$ with $C_{RN}^{\alpha*} = 6.13k_R/(k_R+2.25)$; notes Fujii's formula "is known to overestimate considerably the lift slope of small aspect ratio wings" but matches the nonlinear form at 15–20°. Computed here: $\Lambda = 1.801 \Rightarrow f_\alpha = 2.7253$ per rad. Cross-flow strip load (2.109): $\gamma_{HCF}(x) = -\rho\,C_D(x)\,T(x)\,(v + xr)|v+xr|$.

### 2.4 Hull maneuvering forces without captive-model tests
7. **Yoshimura, Y. (MARSIM 2009)**, https://eprints.lib.hokudai.ac.jp/repo/huscap/all/42969/MARSIM09(Yoshimura)auther.pdf . Original cross-flow drag: segment force $\Delta Y_H = -\tfrac{\rho}{2}C_D\,d\,\Delta x\,(v+rx)|v+rx|$, $\Delta N_H = \Delta Y_H\,x$. Proposed prediction $C_D = -0.0591(L/d) + 1.848$ (eq. 19), decreasing with $L/d$. Linear derivatives still come from databases (Kijima-type formulas), so for a general-purpose engine the strip cross-flow integral over the actual submerged hull is the practical choice, with optional linear lift terms.

### 2.5 Shaft dynamics
8. **Johansen et al., SYSID 2006 submission**, http://folk.ntnu.no/torarnj/SYSID2006_submission_v4.pdf (search excerpt only): $J_m\dot\omega = Q_m - Q_p - Q_f(\omega)$. Optional in v1: commanded shaft speed with a first-order lag, or full shaft inertia.

### 2.6 Benchmarks and acceptance criteria
9. **IMO Resolution MSC.137(76), Standards for Ship Manoeuvrability**, https://wwwcdn.imo.org/localresources/en/KnowledgeCentre/IndexofIMOResolutions/MSCResolutions/MSC.137%2876%29.pdf . Turning circle: advance $\le 4.5L$, tactical diameter $\le 5L$. Initial turning: with 10° rudder, heading change of 10° within $2.5L$ travelled. 10°/10° zig-zag first overshoot $\le 10°$ if $L/V<10$ s, $\le 20°$ if $L/V\ge 30$ s, else $(5 + \tfrac12 L/V)$ degrees.
10. **KVLCC2 benchmark data (SIMMAN / ITTC round-robin)**, https://www.researchgate.net/publication/295702735 (search excerpt only): reported $AD/L_{PP} \approx 2.97$–$3.07$, $TD/L_{PP}\approx 3.09$–$3.28$, $D_{stc}/L_{PP}\approx 2.46$–$2.50$. Order-of-magnitude reference only; KVLCC2 needs hull derivatives we will not reproduce exactly.

### 2.7 Reference engines
11. **Gazebo Sim Thruster system**, https://gazebosim.org/api/sim/10/classgz_1_1sim_1_1systems_1_1Thruster.html and source https://github.com/gazebosim/gz-sim/blob/gz-sim10/src/systems/thruster/Thruster.cc . Default thrust is $T = K_T\,\rho\,|n|n\,D^4$ (Fossen, *Guidance and Control of Ocean Vehicles*, p. 246) with constant $K_T$; PR #1652 adds a velocity-dependent $K_T$. No rudder or four-quadrant model. This is the baseline our model improves on.

---

## 3. Cartograph Library & Department Audit

- `.cartograph/library` and `.cartograph/departments` symlinks are present (no relink needed). Library: 48 `universal/*-nim` widgets plus `modeling` (Python) widgets. Departments: only `woodworking` (4 Python/OpenSCAD modeling widgets).
- Full-text search of library and department widgets:

| keyword | hits | relevance |
|---|---|---|
| propeller, rudder, maneuver, slipstream, advance ratio, fourier | 0 | no propulsion/maneuvering widget exists |
| marine | `universal-marine-hydro3d-nim` v1.0.0 (Nim) | host environment: `MarineEnv` (rho, waterY, depth, waves), `evalWaveKinematics` for inflow at propeller/rudder |
| moor | `universal-mooring-cable3d-nim` v1.0.0 (Nim) | moored-vessel scenarios (propeller against mooring) |
| thrust | `universal-aerodynamics3d-nim` v1.0.0, `universal-vehicle-tire3d-nim` v1.0.0 (Nim) | rotor thrust in air; tire forces. Not water propellers |
| lift, polar, stall | `universal-aerodynamics3d-nim` v1.0.0 (Nim) | `evalAirfoil360` (Viterna–Corrigan 360° polar) and `finiteWingLiftSlope` could serve a rudder at large incidence; candidate reuse, to check in Slot 1 |
| curve validation | `universal-curve-validation-nim` v1.0.0 (Nim) | test-side comparison against reference $K_T/K_Q$ curves |

**Conclusion:** no existing propulsion/rudder widget. Plan **NEW `universal-marine-propulsion3d-nim` v1.0.0**, stdlib-only, taking fluid velocity at the propeller/rudder as inputs so it stays standalone. Possible reuse of `evalAirfoil360` for post-stall rudder loads is a Slot 1 question. Gate 4 target **48/48 -> 49/49 live**. Nothing in `.cartograph/` was modified.

---

## 4. Preliminary Slice 58 Scope (to refine in Slots 1–2)

### 4.1 Model
- **Propeller:** attached to a marine body at a local position with a shaft axis. Four-quadrant $C_T(\beta), C_Q(\beta)$ from a Fourier table (default: B4-70 Table A.3) or a user table; optional 1-quadrant $K_T = a_0 + a_1J + a_2J^2$. Wake fraction $w_P$ on inflow, thrust deduction $t$ on delivered surge force. Inflow = body velocity at the propeller minus wave/current velocity from `evalWaveKinematics`. Simple submergence factor for partial emergence (ventilation model out of scope).
- **Shaft:** commanded rps with optional first-order lag; optional shaft inertia dynamics later.
- **Rudder:** behind the propeller; normal force from Fujii slope with $\sin\alpha_R$, slipstream $u_R$ from momentum theory (singularity-free form), lateral inflow with $\gamma_R$ straightening, hull interaction $a_H, x_H, t_R$; rudder angle command with rate limit. Large-angle/stall handling via $\sin$ form or 360° polar (decide in Slot 1).
- **Hull maneuvering forces:** strip cross-flow drag integral along the hull length using local draft, plus optional linear sway/yaw lift derivatives; surge resistance can reuse marine Morison drag.
- **Reaction torque:** propeller torque $Q_P$ reacts on the hull about the shaft axis (roll heel).

### 4.2 World integration (audit in Slot 1)
- Live code read this slot: `integrateBodyForces` runs first in each substep (`world.nim` ~L6284), then `stepPreSolveFieldsSubstep` (L6107–6111: EM, aero, vehicles, orbital, marine). Aero applies **velocity impulses directly** ("never via force accumulator, avoiding substep scaling").
- **Coupling trap (candidate):** `stepMarineSubstep` reads `fExt = arena.sims[idx].force` (L5304). With added mass it undoes gravity + external force from the velocity (L5326–5330) and re-solves $(M+A)\Delta\nu = (F_{hydro}+F_{grav}+F_{ext})h$ (L5408–5436). So a propeller/rudder wrench placed in the force accumulator **before** `integrateBodyForces` is applied once and correctly shares the added-mass solve. A velocity impulse applied like aero would bypass the added-mass scaling and be over-applied by roughly $(M+A)/M$. Conversely, writing into the accumulator every substep must not accumulate across substeps (forces persist until cleared at the end of the step, L2988). Slot 1 must verify this with a live probe.
- Register in `hasActivePreSolveFields`; include in `worldStateHash`; snapshot: the new subsystem is not covered by NPHY v2, so it must join `activeOptionalSubsystems` (guard `seUnsupportedActiveSubsystem`) or get a v2 chunk — decide in Slot 2.

### 4.3 Draft API
`PropellerSpec[T]` (D, position, axis, wakeFraction, thrustDeduction, coefficient table), `RudderSpec[T]` (area, aspect ratio, position, interaction coefficients), `HullCrossFlow[T]` (strips, CD), `evalPropeller4Q`, `evalRudderWrench`, `evalCrossFlowStrip`, `slipstreamVelocity`.

---

## 5. End-to-End & Adversarial Test Ideas (draft; refine in Slots 1–2)

**End-to-end `step()` tests (`tests/test_slice58_marine_propulsion.nim`, f64 & f32, serial and `stepParallel`):**
- **S58-1** Four-quadrant B4-70 curve: widget-level $K_T, K_Q$ at $J = 0, 0.2, \dots, 1.0$ and reverse bollard match §2.2 (0.4451, 0.0666, −0.3471, −0.0628).
- **S58-2** Bollard pull through `step()`: hull held by a fixed joint in calm water at $n = 2.05$ rps, $D=4$ m; propeller thrust telemetry $\approx 490.7$ kN (before thrust deduction).
- **S58-3** Straight-line self-propulsion: speed converges to where $(1-t)T = R(u)$; compare with the resistance model.
- **S58-4** 35° turning circle: advance, transfer, tactical diameter recorded; turn direction matches rudder sign; port/starboard mirror symmetry.
- **S58-5** 10°/10° zig-zag: overshoot angles finite and sign-correct.
- **S58-6** Crash stop: reverse shaft speed from ahead motion passes through quadrants 1 -> 4 -> 3 without discontinuity; vessel stops.
- **S58-7** Propeller against mooring (Slice 56): moored vessel under thrust loads the line; snapshot behaviour with propulsion active as specified.
- **S58-8** Determinism $S = T1 = T4 = T8$, ARC == ORC, zero steady-state allocations.

**Adversarial sweep S58-A:** shaft speed across zero and sign changes, $V_a$ sign changes, $J \to 0$ and large $|J|$, rudder angle $\pm 35°$ to $\pm 90°$, rudder rate limits, wake fraction $w \in [0, 0.5)$, thrust deduction extremes, partial propeller emergence, substep counts 1/2/4/8, dt extremes, f32 vs f64, added mass on/off, waves on; check no NaN, bounded energy growth, continuity across quadrant boundaries.

---

## 6. Questions for Slot 1 (Cycle 229) and Slot 2 (Cycle 230)
1. Singularity-free slipstream formula valid at bollard and in reverse.
2. Live probe of the force-accumulator vs impulse coupling with marine added mass (candidate trap in §4.2).
3. Cross-flow strip discretisation from the marine hull geometry; are linear lift terms needed for realistic turning?
4. Rudder post-stall: $\sin$ form vs reusing `evalAirfoil360`.
5. Snapshot policy for the new subsystem.
6. Standalone prototype in f64/f32 x ARC/ORC.
