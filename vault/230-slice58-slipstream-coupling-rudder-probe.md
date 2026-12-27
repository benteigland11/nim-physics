# Note 230 — Cycle 229 (Slot 1, Build Slice 58 Research Part B): Singularity-Free Four-Quadrant Rudder Slipstream, Live Added-Mass Coupling Probe & Rudder Large-Angle Model Check

- **Cycle:** 229 (Slot 1 — Research, Synthesis & Vault Building; Even Creative Physics Exploration Track -> Build Slice 58)
- **Date:** 2026-12-27
- **Slot check:** `vault/CYCLE_STATE.json` read `cycle = 229`; 229 mod 4 = 1 -> Slot 1 (research/synthesis). No build this cycle.
- **Prior note:** Note 229 (Cycle 228, Slot 0) selected Slice 58 and flagged open items (a) MMG slipstream singularity, (b) force-accumulator vs impulse coupling, (c) `evalAirfoil360` for rudder large angles.
- **Prototypes (vault/prototypes, not in src):**
  - `cycle229_slipstream_4q_check.py` (+ `_output.txt`, `cycle229_slipstream_blend_output.txt`) — Python float64/float32 check of the slipstream formulation with B4-70 four-quadrant thrust.
  - `cycle229_propulsion_coupling_probe.nim` (+ `_output.txt`) — live `PhysicsWorld[T]` probe, f64/f32, `step()` and `stepParallel()`.
  - `cycle229_rudder_airfoil_probe.nim` (+ `_output.txt`) — `evalAirfoil360` vs Fujii rudder normal force.
- Nothing pushed; no messages sent; `.cartograph/` not modified.

---

## 1. (a) Singularity-free slipstream inflow valid at bollard and in reverse

### 1.1 Source read this cycle
12. **Delefortrie, G., Van Hoydonck, W. & Eloot, K. "Forces and Torque acting on a Rudder while Manoeuvring."** *Journal of Marine Science and Technology*, DOI 10.1007/s00773-021-00840-y; author PDF https://www.vliz.be/imisdocs/publications/72/372072.pdf (read in full for §4 and Appendix 1). Key points:
   - §1: MMG-type momentum-theory rudder inflow prediction "limited to flow predictions when the ship is sailing ahead and the propeller turns ahead" (quadrant 1).
   - §4.1: instead of $K_T$ and $J$, the paper uses $C_T$ and the loading angle $\varepsilon = \arctan\big((1-w_T)u / (0.7\pi n D_P)\big)$ "to avoid infinite values while crossing quadrants"; (9.3): $8K_T/(\pi J^2) = C_T/\sin^2\varepsilon$.
   - Appendix 1 gives separate momentum-theory expressions per quadrant. Q1 (9.1): $u_{RP} = u_{R0} + K_m u_p(\sqrt{1+8K_T/(\pi J^2)} - 1)$. Q2 (9.12): $u_{RP} = u_{R0} - (1-K_m)u_p(\sqrt{1+|8K_T/(\pi J^2)|}-1)$. Q4 (9.32): $u_{RP} = u_{R0} + K_m\big(\sqrt{u_P^2|1+8K_T/(\pi J^2)|} + u_P\big)$. Q3 (9.26): $u_{RP} = u_{R0} - (1-K_m)\big(\sqrt{u_p^2|1+8K_T/(\pi J^2)|} + u_P\big)$.
   - Bollard limits: ahead (4.15) $u_R = 0.7\pi n D_P K_m\sqrt{\eta C_T}$; astern (4.16) $u_R = 0.7\pi n D_P (1-K_m)\sqrt{\eta|C_T|}$. With $n<0$ the astern expression is negative.
   - §4.4.2: momentum theory is invalid in the vortex-ring region (citing Häusler et al. 2015 and Johnson 1980); the paper notes the measured rudder inflow there is larger than momentum theory predicts and treats $K_m$ as possibly dependent on $\varepsilon^*$ in Q4.
   - The rudder is a NACA 0018, aspect ratio 1.80 (Table 1), and open-water rudder characteristics were measured over the full inflow-angle range (§2, Fig. 4).

13. **Open-source MMG implementations (code read this cycle):**
   - ShipMMG `mmg_3dof.py`, https://github.com/ShipMMG/shipmmg/blob/main/shipmmg/mmg_3dof.py : special-cases `J == 0.0` with `u_R = sqrt(eta * (kappa * eps * 8 * k_0 * nps**2 * D_p**4 / pi)**2)`. This is a bollard-only guard; it does not address $n = 0$ or reverse.
   - pymaneuvering `dynamics.py`, https://github.com/nikpau/pymaneuvering/blob/main/src/pymaneuvering/mmg/dynamics.py : sets `u_R = 0.0` when `J == 0.0`, which removes the slipstream at bollard rather than using its limit.

14. **Lu, S. et al. (2025). "Numerical study on the rudder inflow behind the hull and the propeller in four quadrants."** 7th MASHCON, Bruges, https://www.vliz.be/imisdocs/publications/ocrd/62/414262.pdf . CFD on KCS: in Q3 the propeller jet evolves towards the hull and the rudder sees astern inflow; Q2/Q4 vortex structures are more chaotic than Q1/Q3. Cites Delefortrie et al. (2022 in its reference text) for four-quadrant momentum-theory rudder inflow expressions. Qualitative support only; no coefficients extracted.

### 1.2 Derivation (unified form)
Let $V_a = (1-w_P)u$ be the signed propeller inflow, $u_{R0} = (1-w_R)u$ the signed hull-wake inflow at the rudder (equal to $V_a$ when $w_R = w_P$), $T$ the signed propeller thrust from the four-quadrant model, and
$$q = \frac{8T}{\rho\pi D^2}.$$
Since $8K_T/(\pi J^2) = q/V_a^2$, the MMG radicand becomes $V_a^2 + q$, which is finite at $V_a = 0$.

- **Ahead-turning shaft ($n \ge 0$), rudder downstream of the jet.** $s_A = \sqrt{V_a^2 + q} - |V_a|$ and $u_{RP} = u_{R0} + K_m\, s_A$. For $V_a > 0$ this is exactly $V_a\,[1 + K_m(\sqrt{1+8K_T/(\pi J^2)}-1)]$, the MMG/Q1 expression. For $V_a < 0$ (Q4) it is $u_{R0} + K_m(\sqrt{V_a^2+q} + V_a)$, matching Delefortrie (9.32) when $q \ge 0$. It also stays defined for windmilling ($T<0$, $n>0$) as long as $V_a^2+q \ge 0$.
- **Astern-turning shaft ($n < 0$), rudder upstream of the reversed jet.** $s_R = \sqrt{V_a^2 + |q|} - |V_a|$ and $u_{RP} = u_{R0} - (1-K_m)\, s_R$. This reproduces Delefortrie Q2 (9.12) and Q3 (9.26).
- **Slipstream/outside combination.** $P = \eta\,u_{RP}|u_{RP}| + (1-\eta)\,u_{R0}|u_{R0}|$, $u_R = \varepsilon\,\operatorname{sign}(P)\sqrt{|P|}$. When both parts are positive this is the MMG root-mean-square combination; the signed squares keep the direction when the flow reverses. $\varepsilon$ is kept as the MMG scale factor (Yoshimura 2005 Table 2: $\varepsilon = 1.137$); set $\varepsilon = 1$ if separate $w_R$ is used.
- **Bollard limits.** $V_a = 0$: ahead $u_R = \varepsilon K_m\sqrt{\eta q} = \varepsilon\,0.7\pi n D\,K_m\sqrt{\eta C_T}$; astern $u_R = -\varepsilon(1-K_m)\sqrt{\eta|q|}$, equal to $\varepsilon\,0.7\pi n D\,(1-K_m)\sqrt{\eta|C_T|}$ with $n<0$. Both match Delefortrie (4.15)/(4.16) up to the $\varepsilon$ factor.

**Continuity issue found and fixed.** Branching on $\operatorname{sign}(n)$ is discontinuous at $n = 0$ whenever the locked propeller still produces force. With B4-70, $C_T(\beta = 90^\circ) = -0.77011$ and $C_T(-90^\circ) = 0.70806$. Measured jumps across $n = 0$ with the unblended branch: $-0.34178$ m/s at $u = 4$ m/s, $+0.77662$ m/s at $u = -4$ m/s, $-0.08542$ m/s at $u = 1$ m/s. Branching on $\operatorname{sign}(T)$ instead is continuous at $n=0$ but departs from the MMG/Delefortrie Q1 expression when the ahead-turning propeller windmills ($T<0$): at $u = 20$ m/s, $n = 2.05$ rps ($J = 1.488$, $K_T = -0.3231$) it gives 12.9003 vs MMG 12.4309 m/s.

**Chosen formulation:** blend the two branch values of $u_{RP}$ with a smoothstep in $\cos\beta = 0.7\pi n D\,/\sqrt{V_a^2 + (0.7\pi n D)^2}$:
$$t = \operatorname{clamp}\!\left(\frac{\cos\beta + b}{2b}, 0, 1\right),\quad \sigma = t^2(3-2t),\quad u_{RP} = \sigma\,u_{RP}^{A} + (1-\sigma)\,u_{RP}^{R},\quad b = 0.1.$$
The blend acts only for $|\cos\beta| < 0.1$, i.e. $|\beta| > 84.26^\circ$ (near a stopped shaft). This bandwidth is an engineering choice made this cycle, not a published coefficient. Outside that band the result is exactly the $n$-branch above.

### 1.3 Numerical verification (B4-70, $D = 4$ m, $\rho = 1025$, $n = 2.05$ rps, $1-w = 0.61$, $\varepsilon = 1.137$, $K_m = \kappa = 0.551$, $\eta = 0.914$)
- B4-70 re-check: $K_T(0) = 0.4451$, $K_Q(0) = 0.06660$; reverse bollard $|K_T| = 0.3471$, $|K_Q| = 0.06280$; bollard pull $490.8$ kN, $293.8$ kNm (note 229 had 490.7 kN; same within rounding).
- **Q1 agreement:** for $u = 0.1 \dots 8$ m/s the blended unified $u_R$ matches the original MMG expression to max relative difference $3.3\times10^{-16}$; over $u \in (0, 20]$ m/s, $4.8\times10^{-16}$.
- **Bollard:** ahead $u_R = 5.22866$ m/s, equal to the Delefortrie (4.15)-type limit with $\varepsilon$; reverse $u_R = -3.76254$ m/s, equal to the (4.16)-type limit. As $u \to 0$: MMG gives 5.25268 ($u = 0.1$), 5.22890 ($10^{-3}$), 5.22866 ($10^{-6}$) while $8K_T/(\pi J^2)$ grows to $2.0\times10^{14}$; the unified form at $u = 0$ gives 5.22866. f32 agrees with f64 to the printed 5 decimals at $u = 0, 10^{-6}, 10^{-3}, 1$.
- **Sweeps (blended):** all finite. $u \in [-8, 8]$, $n = +2.05$: max step $0.06015$ m/s per $0.001$ m/s of $u$; $n = -2.05$: max step $0.05328$. $n \in [-3, 3]$: max step $0.02156$ m/s per $10^{-4}$ rps at $u = 4$; $0.02669$ at $u = -4$. Original MMG expression was non-finite at the $u = 0$ sample for $n = +2.05$ and at all 16001 samples for $n = -2.05$.
- **Across $n = 0$ (blend):** max step for $\Delta n = 10^{-5}$ rps within $n \in [-0.2, 0.2]$ is $0.000120$ ($u = 4$) and $0.000214$ ($u = -4$). At $n = 0$, $u = 4$: $u_R = 2.22897$ m/s vs hull-wake inflow $(1-w)u = 2.44$ m/s (locked-propeller drag slows the inflow).
- **Radicand:** $V_a^2 + q < 0$ occurred at 0 of 9821 grid points ($u \in [-8, 8]$, $n \in [0, 3]$). The implementation still guards it by clamping the radicand to 0.
- Sample values, blended, $n = +2.05$: $u = -8$: $u_R = -2.4804$; $u = -2$: $3.1697$; $u = 0$: $5.2287$; $u = 8$: $7.2670$. $n = -2.05$: $u = -8$: $-6.5113$; $u = 0$: $-3.7625$; $u = 8$: $3.5136$.

**Decision for Slice 58:** use the blended unified formulation. Limitations to record: momentum theory is not valid in the vortex-ring region (Delefortrie §4.4.2); the blend bandwidth $b = 0.1$ is not calibrated against measurements; the signed-square combination outside Q1 is a continuous extension, not the piecewise Delefortrie combination (9.18)/(9.34).

---

## 2. (b) Live coupling probe: force accumulator vs velocity impulse

Probe `vault/prototypes/cycle229_propulsion_coupling_probe.nim`. Code path confirmed by reading `world.nim`: each substep runs `integrateBodyForces` (serial L6284, team L6562, island L6631) and then `stepPreSolveFieldsSubstep` (L6285), whose last call is `stepMarineSubstep`. `stepMarineSubstep` reads `fExt = arena.sims[idx].force` (L5304); with added mass it removes the integrated external force from the velocity (L5326–5330) and solves $(M + A)\,\Delta\nu = (F_{hydro} + F_{grav} + F_{ext})h$. The accumulator is cleared only at the end of the step (`finishStepPostSolve`, L2988). Aero applies velocity impulses directly (L4598–4606).

**Scene 1:** neutrally buoyant submerged sphere, $r = 0.5$ m, $m = 536.689$ kg, $A_{surge} = 268.344$ kg, calm water, no drag or damping, $F = 1000$ N along $+x$ for 1 s, $\Delta t = 1/60$. "force" = `applyForce(F)` once before each step (accumulator); "impulse" = `applyImpulse(F·dt)` once before each step.

| precision | added mass | substeps | force Δv (m/s) | impulse Δv (m/s) | impulse/force |
|---|---|---|---|---|---|
| f64 | off | 1, 2, 4, 8 | 1.863277 | 1.863277 | 1.00000 |
| f64 | on | 1, 2, 4, 8 | 1.242185 | 1.863277 | 1.50000 |
| f32 | off | 4 | 1.863276 | 1.863277 | 1.00000 |
| f32 | on | 4 | 1.242187 | 1.863277 | 1.50000 |
| f32 | on | 8 | 1.242193 | 1.863277 | 1.49999 |

Expected: $F/m = 1.863277$, $F/(m+A) = 1.242185$, $(m+A)/m = 1.5$. `step()` and `stepParallel()` (4 threads) gave identical printed values in every row. Applying `applyForce(F)` twice per step doubled the result (3.726555 without added mass, 2.484370 with), confirming the accumulator persists and sums within a step.

**Scene 2:** floating box barge 6 × 1.2 × 3 m, $m = 9000$ kg, diagonal added mass (1800, 6500, 3200, 4200, 6000, 11000), no Morison drag, no damping, calm water; surge force 20 kN and yaw torque 5 kNm for 1 s.

| precision | added mass | surge force | surge impulse | ratio | yaw torque | yaw angular impulse | ratio |
|---|---|---|---|---|---|---|---|
| f64 | off | 2.222222 | 2.222222 | 1.00000 | 0.148148 | 0.148148 | 1.00000 |
| f64 | on | 2.055835 | 2.222222 | 1.08093 | 0.138205 | 0.148148 | 1.07194 |
| f32 | on | 2.055835 | 2.222222 | 1.08093 | 0.138205 | 0.148148 | 1.07194 |

Substeps 1 and 4 and `stepParallel()` matched. The barge ratios are smaller than the sphere's because added mass is scaled by submerged fraction: measured submerged volume 8.627 m³ of 21.6 m³ total. Without added mass, yaw rate 0.148148 rad/s corresponds to $I_{yy} = 33750$ kg·m².

**Conclusion (b): confirmed.** Loads that enter the force accumulator are scaled by the marine added-mass solve; aero-style velocity impulses bypass it and are over-applied by the measured ratios (1.5 for the submerged sphere; 1.08093 surge and 1.07194 yaw for the partially submerged barge).

**Design consequence (new trap, from code order):** the pre-solve field stage runs *after* `integrateBodyForces`. A propulsion hook placed there cannot simply add to the accumulator for the current substep: without added mass, marine does not re-apply `fExt` for awake bodies, so the load would be delayed by one substep and the last substep's load would be dropped when the accumulator is cleared. Required design: evaluate and add the propulsion wrench **before** `integrateBodyForces` in each substep (a new pre-integration hook in the serial kernel and the team kernel; the island-parallel kernel is not used while marine is active, `canRunIslandParallel`), then **subtract the same wrench after** `stepMarineSubstep` in that substep so it neither persists into the next substep nor adds to user `applyForce` loads. Alternative: integrate propulsion inside `stepMarineSubstep` for marine bodies, adding it to velocity through $(M+A)^{-1}$ when added mass is active and through $M^{-1}$ otherwise. Slot 2 should pick one and freeze it. Not yet probed live: a per-substep hook (requires engine edits), sleeping bodies with propulsion, and non-marine bodies.

---

## 3. (c) `evalAirfoil360` for rudder large-angle behaviour

Probe `vault/prototypes/cycle229_rudder_airfoil_probe.nim`. Normal-force coefficient $C_N = C_L\cos\alpha + C_D\sin\alpha$ from `evalAirfoil360` (symmetric section, $C_{l\alpha} = 2\pi$, $e = 1$, $c_{d0} = 0.02$, $\Lambda = 1.801$) compared with MMG/Fujii $C_N = f_\alpha\sin\alpha$, $f_\alpha = 6.13\Lambda/(2.25+\Lambda) = 2.7253$.

- Attached-flow slope from `finiteWingLiftSlope`: 2.9771 /rad, ratio 1.0924 to Fujii. $C_N$ ratio to Fujii is about 1.10 for $\alpha = 5^\circ$–$20^\circ$ (stall setting 20°).
- Post-stall the Viterna branch drops: stall 20°, $\alpha = 35^\circ$: $C_N = 0.9317$ vs Fujii 1.5632 (ratio 0.5961). At $\alpha = 90^\circ$: $C_N = 1.1424$ vs 2.7253 (ratio 0.4192). $C_N(90^\circ) = c_{d,max} = 1.11 + 0.018\min(\Lambda, 50)$.
- `finiteWingLiftSlope` clamps aspect ratio to $\ge 1$: AR 0.5 and AR 1.0 both give 2.0944, so low-aspect-ratio rudders would be mis-sloped.
- Largest $|\Delta C_N|$ per 0.05° over $[-180^\circ, 180^\circ]$: 0.00262 (continuous at this resolution). f32 matches f64 to the printed digits.

**Decision (c):** do **not** reuse `evalAirfoil360` for the rudder in v1. Use the MMG/Fujii form $F_N = \tfrac12\rho A_R f_\alpha U_R^2 \sin\alpha_R$ with $\alpha_R = \delta - \operatorname{atan2}(v_R, u_R)$, which is bounded and continuous for all inflow directions including reversed $u_R$. Caveat: no measured rudder normal-force data at large angles were read this cycle, so which model is closer to real rudders at 60°–90° is not established; the choice is for MMG consistency and continuity. Delefortrie et al. use measured open-water rudder characteristics over the full angle range, which is a possible later option.

---

## 4. Cartograph audit (read-only)
- `.cartograph/library` and `.cartograph/departments` present; no relink needed. 48 `universal/*-nim` widgets; departments: `woodworking` only.
- Case-insensitive search of library and departments for propeller, rudder, slipstream, Wageningen, manoeuv/maneuver: **0 hits**. `universal-marine-propulsion3d-nim` does not exist yet.
- Relevant existing widgets: `universal-marine-hydro3d-nim` v1.0.0 (host; `sphereAddedMass`, wave kinematics), `universal-mooring-cable3d-nim` v1.0.0 (S58-7), `universal-aerodynamics3d-nim` v1.0.0 (`evalAirfoil360`, rejected for rudder in §3), `universal-curve-validation-nim` (test-side curve checks).
- Plan unchanged: NEW `universal-marine-propulsion3d-nim` v1.0.0, Gate 4 48/48 -> 49/49. Nothing extracted or modified.

---

## 5. Refined Slice 58 API sketch (for Slot 2 freeze)
```nim
type
  PropellerCoeffs4Q*[T] = object      ## Fourier table: CT(beta) = sum(AT cos + BT sin), CQ likewise
    aT*, bT*, aQ*, bQ*: array[21, T]
  PropellerSpec*[T] = object
    body*: BodyHandle
    localPos*: Vec3[T]; axis*: Vec3[T]  ## shaft axis, forward positive
    diameter*, wakeFraction*, thrustDeduction*: T
    coeffs*: PropellerCoeffs4Q[T]      ## default: B4-70 Table A.3
    commandedRps*, shaftLag*: T
  RudderSpec*[T] = object
    propellerIdx*: int                 ## -1 = no propeller
    localPos*: Vec3[T]
    area*, span*, aspectRatio*: T
    eps*, kappa*, eta*, gammaR*, tR*, aH*, xH*: T
    blendCosBeta*: T                   ## default 0.1
    maxAngle*, maxRate*: T
  HullCrossFlow*[T] = object
    strips*: seq[CrossFlowStrip[T]]    ## x, length, local draft
    cd*: T
  PropulsionSystem*[T] = object
    propellers*: seq[PropellerState[T]]
    rudders*: seq[RudderState[T]]
    hulls*: seq[HullCrossFlow[T]]

func evalPropeller4Q*[T](c: PropellerCoeffs4Q[T]; va, n, d, rho: T): tuple[thrust, torque, beta, ct: T]
func rudderSlipstreamUR*[T](va, uR0, n, thrust, d, rho, km, eta, eps, blendCosBeta: T): T
func evalRudderNormalForce*[T](rho, area, aspectRatio, uR, vR, delta: T): tuple[fn, alphaR: T]
func evalCrossFlowStrip*[T](rho, cd, draft, dx, vLocal: T): T
```
World API sketch: `attachPropeller`, `attachRudder`, `setPropellerRps`, `setRudderAngle`, telemetry `propellerThrust`, `rudderNormalForce`.

**Coupling rule:** propulsion wrench added before `integrateBodyForces` and removed after `stepMarineSubstep` (or integrated inside marine), per §2.

---

## 6. Refined end-to-end tests (all through `PhysicsWorld[T].step()`, f64 & f32, serial and `stepParallel`)
- **S58-1** B4-70 curve: $K_T, K_Q$ at $J = 0..1.0$ and reverse bollard: 0.4451, 0.06660, 0.3471, 0.06280 (magnitudes).
- **S58-2** Bollard pull, hull held by fixed joint, $n = 2.05$ rps: thrust telemetry $\approx 490.8$ kN before thrust deduction. Also check the held-body reaction reflects added mass consistently (steady state).
- **S58-3** Straight-line self-propulsion converges to $(1-t)T = R(u)$.
- **S58-4** 35° turning circle: advance, transfer, tactical diameter; direction and port/starboard mirror.
- **S58-5** 10°/10° zig-zag: finite, sign-correct overshoot.
- **S58-6** Crash stop: quadrants 1 -> 4 -> 3 without discontinuity in thrust; vessel stops. Add: rudder $u_R$ finite at $u = 0$ and continuous through $n = 0$; compare bollard $u_R$ with 5.22866 m/s (ahead) and $-3.76254$ m/s (reverse) for the §1.3 parameters.
- **S58-7** Propeller against mooring.
- **S58-8** Determinism $S = T1 = T4 = T8$, ARC == ORC, zero steady-state allocations.
- **S58-9 (new)** Added-mass coupling: repeat the §2 sphere and barge probes with a propeller surrogate constant thrust; velocity change must match the accumulator path (1.242185 m/s sphere with added mass), not the impulse path (1.863277 m/s). Also verify a user `applyForce` on the same body is unchanged by propulsion add/remove, and substep counts 1/2/4/8 agree.

**Adversarial sweep S58-A:** shaft speed through zero and sign changes (check $u_R$ step across $n = 0$ stays small), $V_a$ sign changes, $J \to 0$, large $|J|$ including windmilling $T < 0$ with $n > 0$, $V_a^2 + q$ near zero, rudder $\pm 35^\circ$ to $\pm 90^\circ$ and reversed inflow $u_R < 0$, rudder rate limits, $w \in [0, 0.5)$, thrust deduction extremes, partial emergence, substeps 1/2/4/8, dt extremes, f32 vs f64, added mass on/off, waves on, sleeping body with thrust applied; no NaN, bounded energy growth, continuity across quadrant boundaries.

---

## 7. Remaining for Slot 2 (Cycle 230)
1. Freeze coupling mechanism (pre-integration hook + removal vs inside marine) and probe it with a temporary engine edit if needed.
2. Cross-flow strip discretisation from marine hull geometry; need for linear lift terms.
3. Snapshot policy for the propulsion subsystem.
4. Standalone Nim prototype of propeller + rudder + strips in f64/f32 × ARC/ORC (not done this slot).
5. Freeze API and gates S58-1..9 + S58-A.
