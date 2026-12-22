# 129 — Cavitation Erosion Pit-Damage Accumulation & Far-Field Monopole Acoustic Probes

**Cycle:** 128 (Slot 0 — Build Slice 33 Research Part A)  
**Date:** 2026-12-21  
**Prototype:** `vault/prototypes/cycle128_cavitation_erosion_acoustics.nim` (compiled & verified under `nim 2.4.4` `-d:release` across `ARC SSE2`, `ARC AVX2 -ffp-contract=off`, and `ORC SSE2`, `float64` & `float32`)

---

## 1. Motivation & Live-Engine Audit

Build Slice 31 (`124-slice31-build-results.md`) added adaptive-`float64` RK4 Rayleigh–Plesset / Keller–Miksis bubble dynamics (`stepBubbleAdaptiveRk4`), logistic Schnerr–Sauer mass transfer, and momentum-conserving hydrofoil collapse impulses (`applyCavitationCollapseImpulses`). Auditing the live Slice 31 implementation reveals three concrete gaps that prevent quantitative cavitation erosion prediction and underwater acoustic telemetry:

1. **Static/kinematic wall blind spot (`multiphysics_world.nim:6601`):** `applyCavitationCollapseImpulses` skips any rigid boundary with `c.rViews[own].isDyn == false`. Stationary pump volutes, Venturi throats, and turbine casings are the primary sites of real-world cavitation erosion; erosion accumulation must include static and kinematic rigid bodies alongside dynamic rigid bodies, soft bodies, and articulated links (without imparting velocity impulses to static walls).
2. **Macro-$Delta t$ aliasing of acoustic energy and peak shock pressure:** Slice 31 stores only the positive-only telescoping collapse impulse `cavAcImpulse` $= sum max(0, ho_l Delta(R^2 dot{R}))$ and available potential energy `cavEAvail`. Reconstructing acoustic power or peak shock pressure from macro-substep averages underestimates radiated energy by $> 10^3	imes$ when the microsecond rebound spike is narrower than the fluid substep $Delta t$.
3. **No far-field acoustic propagation or surface fatigue/incubation state:** There is no retarded-time hydrophone probe (ISO 18405 SPL/SEL) and no material incubation/erosion accumulator analogous to Slice 26's Archard wear telemetry.

---

## 2. Literature Synthesis & Citations

1. **Brennen, C. E. (1995)**, *Cavitation and Bubble Dynamics*, Oxford University Press, Ch. 3.8 ("Cavitation Noise") & **Keller, J. B. & Miksis, M. (1980)**, *J. Acoust. Soc. Am.* 68(2), 628–633:
   - Far-field linear monopole acoustic pressure at distance $r = |mathbf{x}_p - mathbf{x}_b|$ from a pulsating spherical bubble:
     $$p_a(mathbf{x}_p, t) = rac{ho_l}{4pi r} rac{d^2 V_b}{dt^2}!left(t - rac{r}{c_l}ight) = rac{s!left(t - r/c_light)}{r}, quad s(t) equiv ho_l rac{d}{dt}!left(R^2 dot{R}ight) = ho_l!left(2 R dot{R}^2 + R^2 ddot{R}ight) ;; [	ext{Pa}cdot	ext{m}]$$
   - Instantaneous radiated monopole acoustic power (integrated over $4pi r^2$, independent of $r$):
     $$P_{	ext{ac}}(t) = rac{4pi r^2}{ho_l c_l} p_a(r, t)^2 = rac{4pi}{ho_l c_l} s(t)^2 ;; [	ext{W}]$$
2. **ISO 18405:2017**, *Underwater acoustics — Terminology*:
   - Reference underwater sound pressure $p_0 = 1,mu	ext{Pa} = 10^{-6},	ext{Pa}$ (air: $20,mu	ext{Pa}$).
   - Sound Pressure Level $L_p = 20 log_{10}(p_{	ext{rms}} / p_0)$ [dB re $1,mu	ext{Pa}$] and Sound Exposure Level $L_E = 10 log_{10}(E_{	ext{sel}} / (p_0^2 cdot 1,	ext{s}))$ [dB re $1,mu	ext{Pa}^2cdot	ext{s}$], where $E_{	ext{sel}} = int p_a^2,dt$.
3. **Fortes-Patella, R., Challier, G., Reboud, J.-L., & Archer, A. (2001)**, *J. Fluids Eng.* 123(4) & **Fortes-Patella, R., Archer, A., & Flageul, C. (2012)**, *IOP Conf. Ser.: Earth Environ. Sci.* 15, 022013 (*Energy Cascade Model*):
   - Links vapor collapse potential energy $E_{	ext{pot}} = Delta p , Delta V_b 	o$ radiated shockwave energy $E_{	ext{wave}} 	o$ surface-focused impact energy $E_{	ext{focused}} 	o$ plastic indentation work $E_{	ext{mat}}$.
4. **Schenke, S. & van Terwisga, T. J. C. (2019)**, *Int. J. Multiphase Flow* 111, 200–218 ("An energy conservative method to predict the erosive aggressiveness of collapsing cavitating structures and cavitating flows from numerical simulations") & **Schenke, S., Melissaris, T., & van Terwisga, T. J. C. (2019)**, *Phys. Fluids* 31, 052102:
   - Projects collapse wave energy onto solid boundary faces via solid-angle weighting $Omega / (4pi)$, preserving energy conservation across surface discretizations.
5. **Philipp, A. & Lauterborn, W. (1998)**, *J. Fluid Mech.* 361, 75–116 ("Cavitation erosion by single laser-produced bubbles"):
   - Demonstrates standoff-distance regimes in terms of $gamma = d / R_{max}$: intense microjet + toroidal shockwave pitting for $gamma lesssim 1.6	ext{–}2.0$, decaying rapidly for $gamma > 2.2	ext{–}3.0$.
6. **Franc, J.-P. & Michel, J.-M. (2004)**, *Fundamentals of Cavitation* (Kluwer Academic Publishers), Ch. 10–11 & **Franc, J.-P. (2009)**, *J. Fluids Eng.* 131(2), 021303 ("Incubation Time and Cavitation Erosion Rate of Work-Hardening Materials"):
   - Establishes threshold impact pressure $p_{	ext{th}}$ (elastic immunity below yield/fatigue stress), two-stage **incubation period** (work-hardening cumulative plastic fatigue $D in [0, 1]$ with zero mass loss), followed by steady-state volume removal governed by material ultimate resilience / specific erosion resistance $U_{	ext{eros}}$ [J/m³].

---

## 3. Mathematical Formulation & Numerical Traps Caught Live

### 3.1 Substep-Resolved Monopole Source Inside `stepBubbleAdaptiveRk4`

Because `stepBubbleAdaptiveRk4` already evaluates $(R_k, dot{R}_k, a_k)$ at all four RK4 stages on every adaptive substep $h$, we compute four exact substep-resolved quantities at **zero extra ODE evaluations**:

1. **Exact telescoping signed acoustic impulse** (for waveform pressure superposition):
   $$I_{	ext{signed}} = ho_l left(R_{	ext{end}}^2 dot{R}_{	ext{end}} - R_{	ext{start}}^2 dot{R}_{	ext{start}}ight) ;; [	ext{Pa}cdot	ext{m}cdot	ext{s}]$$
2. **RK4-quadrature radiated monopole acoustic energy:**
   $$E_{	ext{ac,raw}} = rac{4pi}{ho_l c_l} sum_{	ext{sub}} rac{h}{6}left(s_1^2 + 2 s_2^2 + 2 s_3^2 + s_4^2ight), quad E_{	ext{ac}} = min!left(E_{	ext{ac,raw}},, E_{	ext{avail}}ight) ;; [	ext{J}]$$
   where $E_{	ext{avail}} = rac{4pi}{3}max(0, p_infty - p_v)max(0, R_{max}^3 - R_{min}^3)$ over the macro-step.
3. **Macro-$Delta t$-independent peak positive source strength & local peak timestamp:**
   $$S_{	ext{peak}} = max_{	ext{sub}} max(0, s_1, s_2, s_3, s_4) ;; [	ext{Pa}cdot	ext{m}], qquad 	au_{	ext{peak}} in [0, Delta t]$$

**Live Traps Caught in Experiments 1–3:**

- **Trap 1 — Unbounded High-Mach & Incompressible Energy Overshoot (Exp 1):**
  - `bmkRayleighPlesset` (incompressible, zero radiation damping in the ODE) radiates **$381.08	imes$** more acoustic energy than $E_{	ext{avail}}$ at $p_{g0} = 10,	ext{Pa}$!
  - Even `bmkKellerMiksis` (first-order Mach expansion, clamped at $|M| le 0.85$) stays physically bounded at moderate cushioning ($E_{	ext{ac,raw}}/E_{	ext{avail}} = 0.3126$ at $p_{g0} = 2000,	ext{Pa}$ and $0.6918$ at $500,	ext{Pa}$), but overshoots to $1.2140$ ($100,	ext{Pa}$) and $1.7374$ ($10,	ext{Pa}$) under extreme low-gas collapse.
  - **Cure:** Always cap $E_{	ext{ac}} = min(E_{	ext{ac,raw}}, E_{	ext{avail}})$ (strict First-Law bound) and recommend `bmkKellerMiksis` whenever acoustic telemetry or erosion is enabled.
- **Trap 2 — Macro-$Delta t$ Aliasing of Naive Averages (Exp 2):**
  - Across an $8	imes$ timestep sweep ($Delta t in [2.5cdot 10^{-5}, 2.0cdot 10^{-4}],	ext{s}$ at $p_{g0} = 500,	ext{Pa}$):
    - Substep-resolved $E_{	ext{ac}} = 2.868179	imes 10^{-4},	ext{J}$ is **identical to 7 significant digits** across all four $Delta t$ values.
    - Substep-resolved $S_{	ext{peak}} = 1.66413	imes 10^4,	ext{Pa}cdot	ext{m}$ varies by only **$0.008%$**.
    - Naive macro-$Delta t$ averaging underestimates $E_{	ext{ac}}$ by **$1,130.6	imes$** ($-30.5,	ext{dB}$) and $S_{	ext{peak}}$ by **$1,361.8	imes$** ($-62.7,	ext{dB}$) at $Delta t = 2cdot 10^{-4},	ext{s}$!
- **Trap 3 — Positive-Only Impulse Causes Spurious Acoustic DC Ramp (Exp 3):**
  - Over 100 steps ($1,	ext{ms}$) of lossless Rayleigh–Plesset oscillation, $|sum I_{	ext{signed}}| - |Q_{	ext{end}}| = 8.67	imes 10^{-19}$ (exact telescoping, zero DC drift), whereas summing positive-only `acImpulsePos` creates a **$6.8	imes$** spurious DC ramp. Thus far-field waveform probes **must** use $I_{	ext{signed}}$, while Slice 31's `acImpulsePos` stays untouched for backward compatibility.

### 3.2 Far-Field Retarded-Time Monopole Acoustic Probes

Each probe at $mathbf{x}_p$ maintains a pre-allocated power-of-2 ring buffer (zero steady-state heap allocations) with bin width $Delta t_{	ext{probe}}$ and near-field floor $r_{min} > 0$:
- Retardation delay $	au = r / c_l$ ($r = max(|mathbf{x}_p - mathbf{x}_i|, r_{min})$, or $	au = 0$ if $c_l le 0$), arrival time $t_{	ext{arr}} = t_n + 	au_{	ext{peak}, i} + 	au$.
- **Linear hat-kernel deposition** onto adjacent bins $k_0 = lfloor t_{	ext{arr}} / Delta t_{	ext{probe}} floor$ and $k_0 + 1$ with weights $(1 - alpha, alpha)$:
  - Waveform channel: $Delta p = I_{	ext{signed}, i} / (r Delta t_{	ext{probe}})$ [Pa] (exact impulse conservation & coherent linear superposition).
  - Broadband Sound Exposure channel: $Delta E_{	ext{sel}} = rac{ho_l c_l}{4pi r^2} E_{	ext{ac}, i}$ [$	ext{Pa}^2cdot	ext{s}$] (incoherent substep-resolved energy).
  - Peak overpressure channel: $p_{	ext{peak}} = max(p_{	ext{peak}}, S_{	ext{peak}, i} / r)$ [Pa].
- **Trap 4 — Ring-Buffer Wrap-Around & Window-Tail Truncation (Exp 4):**
  - Explicitly guard `off = k - curBin`: if `off < 0 or off >= ringLen`, increment `droppedHorizon` instead of silently wrapping into the present/past.
  - Live Exp 4 measurements ($r = 1,	ext{m} 	o 2,	ext{m}$, $c_l = 1482,	ext{m/s}$, $Delta t = 50,mu	ext{s}$):
    - Time-of-flight delay: measured `0.7000 ms` vs exact `0.6748 ms` (error `0.0252 ms <= dt`).
    - Peak overpressure $1/r$ ratio: `16642.61 / 8321.31 = 2.000000` (exact).
    - Distance-doubling broadband SPL: `160.645 -> 154.609 dB` (`-6.0360 dB`; exact `-6.0206 dB` when observation window exceeds $t_{	ext{collapse}} + r_2/c_l$).
    - Two identical co-located bubbles: waveform SPL gain `+6.0206 dB` (exact coherent $20log_{10} 2$), broadband SEL gain `+3.0103 dB` (exact incoherent $10log_{10} 2$).

### 3.3 Schenke-Conservative Cavitation Erosion & Franc 2-Stage Incubation

1. **Conservative Clamped Solid-Angle Projection (all solid types, including static/kinematic rigids):**
   For each nearby boundary sample $b$ (effective area $A_b = psi_b^{2/3}$, distance $r_{ib} = max(|mathbf{x}_b - mathbf{x}_i|, r_{	ext{floor}})$):
   $$f_b = rac{A_b}{4pi r_{ib}^2}, qquad F_{	ext{tot}} = sum_b f_b, qquad phi_b = rac{f_b}{max(1, F_{	ext{tot}})}, qquad E_{	ext{focused}, ib} = phi_b , E_{	ext{ac}, i}$$
   - Guarantees $sum_b phi_b le 1$ (strict First-Law conservation in enclosed cavities) while preserving exact $1/r^2$ geometric attenuation on open flat walls and resolution independence under surface refinement.
   - Live Exp 5 measurements: $4	imes$ flat-wall refinement (`dx = 10 -> 5 -> 2.5 mm`) holds $F_{	ext{tot}}$ within **`0.18%`** (`0.544910 -> 0.544123 -> 0.543925`); closed 6-face cube (`F_tot = 1.223824`) clamps cleanly to `sum(phi) = 1.000000000000000`.
2. **Standoff-Dependent Impact Pressure & Elastic Threshold:**
   $$p_{	ext{imp}, ib} = rac{S_{	ext{peak}, i}}{r_{ib}} left(1 + eta_{	ext{jet}} exp!left(-rac{(r_{ib}/R_{max, i})^2}{gamma_{	ext{jet}}^2}ight)ight), qquad chi_{ib} = egin{cases} 0 & p_{	ext{imp}, ib} le p_{	ext{th}} \ (1 - p_{	ext{th}} / p_{	ext{imp}, ib})^2 & p_{	ext{imp}, ib} > p_{	ext{th}} end{cases}$$
3. **Exact Substep-Invariant Franc 2-Stage Incubation + Erosion Volume:**
   With $Delta E_{	ext{mat}} = eta_{	ext{mat}} chi_{ib} E_{	ext{focused}, ib}$, split crossing of $D = 1$ analytically:
   $$E_{	ext{toInc}} = max(0, (1 - D_{	ext{old}}) E_{	ext{inc}}), quad D_{	ext{new}} = min!left(1, D_{	ext{old}} + rac{Delta E_{	ext{mat}}}{E_{	ext{inc}}}ight), quad Delta V_{	ext{eroded}} = rac{max(0, Delta E_{	ext{mat}} - E_{	ext{toInc}})}{U_{	ext{eros}}}$$
   - Preserves the **exact work-conservation invariant** $E_{	ext{mat,total}} equiv D cdot E_{	ext{inc}} + U_{	ext{eros}} cdot V_{	ext{eroded}}$.
   - Live Exp 5 measurements: 1-step vs 10-step splitting matches to `relDiff = 0.000e+00`; work conservation residual is `0.000e+00` (1-step) and `2.177e-16` (10-step); below-threshold elastic impact yields `pitCount = 0, D = 0, V = 0`.

---

## 4. Determinism & Allocation Verification (Exp 6)

Compiled and executed across `ARC SSE2`, `ARC AVX2 -ffp-contract=off`, and `ORC SSE2`:
- **`float64`:** `hash = 0x44fbdf9d9767f6f9` (bitwise identical across all 3 builds), `dMem = 0 B`.
- **`float32`:** `hash = 0xadbda390f0467066` (bitwise identical across all 3 builds), `dMem = 0 B`.

---

## 5. Cartograph Widget Audit & Build Slice 33 Plan

- **Searched:** `.cartograph/departments/` (only `woodworking` exists) and `.cartograph/library/` (`widget.json` scan for `cavitat|erosion|acoustic|monopole|fatigue|wear|hydrofoil|archard`). No standalone acoustics or cavitation-erosion widget exists yet; existing cavitation bubble dynamics live in `universal-rheology3d-nim` (v1.13.0) and fluid–solid coupling/Archard wear helpers live in `universal-fluid-coupling3d-nim` (v1.15.0).
- **Planned Reuse & Extraction for Build Slice 33:**
  1. Upgrade `universal-rheology3d-nim` (v1.13.0 -> v1.14.0): extend `BubbleStepResult[T]` / `stepBubbleAdaptiveRk4` with `acImpulseSigned`, `eAcousticRaw`, `eAcousticCapped`, `sPeakPos`, `tPeakRel`, `rMax`, plus `CavitationErosionDef[T]`, `CavitationErosionState[T]`, `accumulateCavitationErosion`.
  2. Extract new atomic widget `universal-acoustic-probe3d-nim` (v1.0.0): generic `T: SomeFloat` 3D retarded-time monopole acoustic probe with linear hat-kernel ring buffer, horizon-overflow guard, ISO 18405 SPL/SEL, zero steady-state allocations.
  3. Upgrade `universal-fluid-coupling3d-nim` (v1.15.0 -> v1.16.0): Schenke-conservative solid-angle projection weights supporting both dynamic and static/kinematic boundaries.
- **Proposed Slice 33 Part A Test Gates:**
  - `CAV-AC-1`: Keller–Miksis vs Rayleigh–Plesset First-Law energy bound ($E_{	ext{ac,capped}} le E_{	ext{avail}}$) & $8	imes$ $Delta t$-invariance of $E_{	ext{ac}}$ and $S_{	ext{peak}}$ ($< 10^{-3}$).
  - `CAV-AC-2`: Signed monopole telescoping zero-DC-drift ($< 10^{-14}$ f64 / $< 10^{-5}$ f32).
  - `ACO-1`: Retarded-time probe ToF delay ($Delta t_{	ext{ToF}} = Delta r / c_l$), exact $1/r$ peak ratio, $-6.0206,	ext{dB}$ distance doubling, coherent $+6.0206,	ext{dB}$ vs incoherent $+3.0103,	ext{dB}$ two-bubble gain, and horizon-overflow guard.
  - `EROS-1`: Schenke solid-angle conservation ($sum phi_b le 1$ in closed cavity, $< 1%$ resolution invariance on flat wall) and static rigid wall erosion parity with dynamic walls.
  - `EROS-2`: Franc 2-stage incubation exact work conservation ($E_{	ext{mat}} = D E_{	ext{inc}} + U_{	ext{eros}} V_{	ext{eroded}}$), substep-split invariance, and elastic immunity below $p_{	ext{th}}$.
