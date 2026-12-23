# Note 149: Acoustic–Structural Vibro-Acoustics & Fluid-Loaded Wall Radiation

**Cycle:** 148 (Slot 0 — Research, Synthesis & Vault Building)  
**Target Build Slice:** Build Slice 38 (Cycle 151, Slot 3)  
**Live Prototype:** `vault/prototypes/cycle148_vibro_acoustics_proto.nim`  

---

## 1. Problem Statement & Motivation

Build Slice 37 (`reverb_enclosure.nim` / `universal-reverb-enclosure3d-nim` v1.0.0) added multi-bounce specular image-source reflections, locally-reacting real wall impedance, Eyring–Norris $RT_{60}$, and an impulse-invariant `DiffuseReverbTank`. However, walls remain **static rigid or purely resistive boundaries**:

1. Enclosure walls cannot **elastically vibrate** in response to internal cavitation bubble-cloud monopoles or reverberant cavity pressures.
2. Heavy fluid loading (e.g., water $\rho_f = 1000\text{ kg/m}^3$ against a $6\text{ mm}$ steel wall) induces large **added fluid inertia** ($m_a = \rho_f / \sqrt{k_b^2 - k_0^2}$), dropping fundamental wet natural frequencies by $> 50\%$ — ignoring this misplaces structural resonances by more than an octave.
3. Vibrating walls radiate **structure-borne sound** back into the internal fluid and outward into the external ambient medium via frequency-dependent **modal radiation efficiency** $\sigma_{mn}(f)$ and **radiation damping** $\zeta_{\text{rad},mn}$, and exhibit **transmission loss** $TL(f)$ governed by mass law ($f < f_c$), the Cremer coincidence dip ($f \approx f_c$), and stiffness-controlled transmission ($f > f_c$).

This note formulates a **pure-Nim, generic `T: SomeFloat`, zero-allocation, bitwise-deterministic modal vibro-acoustic wall model** that couples two-way with `reverb_enclosure.nim`, `acoustic_probes.nim`, and `multiphysics_world.nim` with machine-precision discrete energy conservation.

---

## 2. Cartograph Registry & Department Audit

- **Departments (`.cartograph/departments/`):** Only `woodworking` exists; no physics/acoustics department is present.
- **Widgets (`.cartograph/library/`):** Searched all 35 `universal-*-nim` widgets and `widget.json` manifests for `acoustic|reverb|modal|vibro|plate|shell|radiation|structural|soft|coupling|damping`.
  - **Existing widgets to reuse/extend:**
    - `universal-reverb-enclosure3d-nim` (v1.0.0) — reuse `ShoeboxEnclosure`, `AcousticWallPatch`, `DiffuseReverbTank`; upgrade to v1.1.0 for effective vibro-acoustic wall absorption/transmission hooks.
    - `universal-acoustic-probe3d-nim` (v1.3.0) — reuse `AcousticProbe3D` and `depositDiffuseEnergyBin`; upgrade to v1.4.0 for far-field baffled-panel modal acceleration radiation deposition.
    - `universal-fluid-coupling3d-nim` (v1.20.0) — upgrade to v1.21.0 to wire `ElasticWallPanel[T]` instances onto enclosure faces/patches inside `MultiphysicsWorld[T]`.
  - **Gap confirmed (no existing widget):** No widget implements Kirchhoff–Love / Warburton elastic plate modal dynamics, heavy fluid-loading added mass, Wallace (1972) Rayleigh-integral radiation efficiency, Cremer/Fahy coincidence transmission loss, or SEA cavity–panel coupling.
  - **Planned NEW Cartograph widget (Cycle 151):** `universal-vibro-panel3d-nim` (v1.0.0) — zero-dependency, generic `T: SomeFloat`, fixed-cap (`MaxWallModes = 36`), `0 B` steady-state allocations, bitwise deterministic across ARC/ORC and SSE2/AVX2.

---

## 3. Physical & Mathematical Formulation

### 3.1 Kirchhoff–Love Plate Eigenmodes & Critical Frequency
For a rectangular elastic wall panel of dimensions $a \times b$, thickness $h$, density $\rho_s$, Young's modulus $E$, Poisson's ratio $\nu$, and structural loss factor $\eta_s$:

$$D = \frac{E h^3}{12(1 - \nu^2)}, \qquad m_s = \rho_s h, \qquad S = ab$$

Simply-supported (SS) eigenfunctions $\phi_{mn}(u,v) = \sin(m\pi u/a)\sin(n\pi v/b)$ have modal wavenumbers $k_{x,m} = m\pi/a$, $k_{y,n} = n\pi/b$, $k_{b,mn} = \sqrt{k_{x,m}^2 + k_{y,n}^2}$, solid modal mass $M_{s,mn} = m_s S / 4$, modal stiffness $K_{mn} = (S/4) D k_{b,mn}^4$, and in-vacuo eigenfrequency:

$$\omega_{0,mn} = \sqrt{\frac{D}{m_s}}\, k_{b,mn}^2, \qquad f_{0,mn} = \frac{\omega_{0,mn}}{2\pi}$$

Clamped (CCCC) walls are supported via Warburton (1954) / Blevins (1979) effective mode indices $G_x(1) = 1.506$, $G_x(m \ge 2) = m + \tfrac{1}{2}$.

The **coincidence (critical) frequency** where free flexural wavenumber $k_b(\omega)$ equals fluid acoustic wavenumber $k_0 = \omega / c_f$ is (Cremer 1942; Fahy & Gardonio 2007):

$$f_c = \frac{c_f^2}{2\pi}\sqrt{\frac{m_s}{D}} = \frac{c_f^2}{2\pi h}\sqrt{\frac{12\rho_s(1-\nu^2)}{E}}$$

For a $6\text{ mm}$ steel plate ($E = 200\text{ GPa}$, $\rho_s = 7850\text{ kg/m}^3$, $\nu = 0.30$): $f_{c,\text{air}} = 2043.09\text{ Hz}$ (audio band) vs. $f_{c,\text{water}} = 38038.51\text{ Hz}$ (ultrasonic cavitation band).

### 3.2 Heavy Fluid Loading & Modal Added Mass (Junger & Feit 1986; Fahy & Gardonio 2007)
For each wetted side $s \in \{\text{int}, \text{ext}\}$ with fluid density $\rho_{f,s}$ and sound speed $c_{f,s}$, the subsonic ($k_{0,s} < k_{b,mn}$) reactive fluid added mass per unit area is:

$$m_{a,s}(\omega, k_{b,mn}) = \frac{\rho_{f,s}}{\sqrt{k_{b,mn}^2 - (\omega/c_{f,s})^2}}$$

regularized near coincidence ($k_{0,s} \approx k_{b,mn}$) by the finite-panel wavenumber bandwidth $\Delta k = \pi / \sqrt{S}$ and smoothly rolled off to $0$ in the supersonic regime ($k_{0,s} > k_{b,mn}$). The wet eigenfrequency satisfies the self-consistent fixed-point equation:

$$\omega_{w,mn}^2 \left(m_s + m_{a,\text{int}}(\omega_{w,mn}, k_{b,mn}) + m_{a,\text{ext}}(\omega_{w,mn}, k_{b,mn})\right) = D k_{b,mn}^4$$

initialized from the exact incompressible wet solution $\omega_{w,mn}^{(0)} = \omega_{0,mn} / \sqrt{1 + \beta_{mn}}$ where $\beta_{mn} = (\rho_{f,\text{int}} + \rho_{f,\text{ext}})/(m_s k_{b,mn})$ and refined by damped fixed-point iteration to $10^{-12}$ relative tolerance.

### 3.3 Exact Modal Radiation Efficiency $\sigma_{mn}(k_0)$ & Radiation Damping (Wallace 1972; Leppington et al. 1982)
For a baffled simply-supported panel, Wallace (1972, Eq. 9) gives the exact 2D hemispherical Rayleigh integral:

$$\sigma_{mn}(k_0) = \frac{64 k_0^2 a b}{\pi^6 m^2 n^2} \int_0^{\pi/2}\!\int_0^{\pi/2} \left[\frac{\operatorname{trig}_m(\alpha/2)}{(\alpha / (m\pi))^2 - 1}\right]^2 \left[\frac{\operatorname{trig}_n(\beta/2)}{(\beta / (n\pi))^2 - 1}\right]^2 \sin\theta\, d\theta\, d\phi$$

with $\alpha = k_0 a \sin\theta\cos\phi$, $\beta = k_0 b \sin\theta\sin\phi$, $\operatorname{trig}_m = \cos$ for odd $m$ and $\sin$ for even $m$, and exact removable-singularity limit $(m\pi/4)^2$ at $\alpha = m\pi$. Because each panel has at most `MaxWallModes = 36` modes, evaluating this exact integral via $16\times 16$ Gauss–Legendre quadrature **once at panel initialization** is fast ($< 1\text{ ms}$ total), zero-allocation, and exact across monopole ($m,n$ odd), dipole (odd–even), quadrupole (even–even), coincidence peak ($\sigma > 1$), and supersonic ($\sigma \to 1$) regimes without ad-hoc blending errors.

Modal radiation resistance and radiation damping ratio on side $s$ are:

$$R_{\text{rad},mn}^{(s)} = \frac{1}{4}\rho_{f,s} c_{f,s} S\, \sigma_{mn}^{(s)}(k_{0,s}), \qquad \zeta_{\text{rad},mn}^{(s)} = \frac{R_{\text{rad},mn}^{(s)}}{2 M_{\text{eff},mn} \omega_{w,mn}}$$

### 3.4 Modal Time Integration & Exact Discrete Energy Conservation
Each mode evolves under:

$$M_{\text{eff},mn} \ddot{q}_{mn} + \left(C_{s,mn} + R_{\text{rad},mn}^{(\text{int})} + R_{\text{rad},mn}^{(\text{ext})}\right)\dot{q}_{mn} + K_{mn} q_{mn} = F_{mn}(t)$$

We benchmarked two unconditionally stable $O(1)$-per-mode integrators:
1. **Average-Acceleration Newmark-$\beta$ ($\gamma = 1/2, \beta = 1/4$, Trapezoidal Rule):** Unconditionally stable for all $\omega\Delta t > 0$, zero numerical dissipation, and satisfies the **exact discrete energy ledger** with $\bar{v}_{mn} = \frac{1}{2}(\dot{q}_{n} + \dot{q}_{n+1})$:
   $$\Delta E_{\text{mech},mn} + \underbrace{C_{s,mn}\bar{v}_{mn}^2 \Delta t}_{\Delta E_{\text{struct}}} + \underbrace{R_{\text{rad},mn}^{(\text{int})}\bar{v}_{mn}^2 \Delta t}_{\Delta E_{\text{rad,int}}} + \underbrace{R_{\text{rad},mn}^{(\text{ext})}\bar{v}_{mn}^2 \Delta t}_{\Delta E_{\text{rad,ext}}} = \bar{F}_{mn}\bar{v}_{mn}\Delta t$$
   to machine precision ($4.53\times 10^{-13}$ in `f64`, $1.12\times 10^{-6}$ in `f32`). Every Joule extracted by $R_{\text{rad}}^{(s)}$ is transferred directly into the internal `DiffuseReverbTank` or external acoustic receiver.
2. **Exact $2\times 2$ ZOH Exponential Propagator:** Precomputes the exact damped-oscillator matrix exponential for fixed $\Delta t$, eliminating Newmark frequency warping ($\tilde{\omega} = \frac{2}{\Delta t}\arctan(\omega\Delta t/2)$) on stiff high-frequency modes ($\omega\Delta t \ge 1.0$: error drops from $4.34\times 10^{-4}$ to $9.10\times 10^{-11}$ in `f64`).

### 3.5 Cremer / Fahy Oblique Transmission Loss & SEA Cavity–Panel Coupling
- **Oblique-incidence infinite-plate impedance (Cremer 1942):**
  $$Z_{\text{plate}}(\omega, \theta) = i\omega m_s\left[1 - \left(\frac{f}{f_c}\right)^2 \sin^4\theta\,(1 + i\eta_s)\right], \qquad \tau(\omega, \theta) = \left|1 + \frac{Z_{\text{plate}}(\omega, \theta)\cos\theta}{2\rho_f c_f}\right|^{-2}$$
- **Field-incidence ($\theta \in [0, 78^\circ]$) diffuse transmission coefficient** $\tau_{\text{field}}(\omega)$ uses **coincidence-angle-split Gauss–Legendre quadrature** around $\theta_c = \arcsin(\sqrt{f_c / f})$ (see Trap 1 below).
- **SEA Reciprocity (Lyon & DeJong 1995; Fahy & Gardonio 2007):** With plate modal density $n_p = \frac{S}{4\pi}\sqrt{m_s/D}$ and cavity modal density $n_c = \frac{\omega^2 V}{2\pi^2 c_f^3}$, the cavity-to-panel coupling loss factor satisfies $n_c \eta_{c\to p} = n_p \eta_{p\to c}$ identically.
- **Far-field baffled radiation pressure to `AcousticProbe3D`:**
  $$p_{\text{rad}}(\mathbf{x}_r, t) = \frac{\rho_f}{2\pi r}\sum_{m,n\text{ odd}} \frac{4ab}{\pi^2 m n}\, \ddot{q}_{mn}\!\left(t - \frac{r}{c_f}\right)$$

---

## 4. Live Nim Prototype Verification (`cycle148_vibro_acoustics_proto.nim`)

Compiled & executed across `--mm:arc --passC:-msse2`, `--mm:arc --passC:-mavx2`, and `--mm:orc --passC:-msse2` with `-d:release --passC:-ffp-contract=off` on both `float64` and `float32`:

| Gate | Benchmark / Invariant | `float64` Measured | `float32` Measured | Target / Theory |
| :--- | :--- | :--- | :--- | :--- |
| **V-1** | Steel $6\text{ mm}$ $1\times 1\text{ m}$ $(1,1)$ water/air wet shift | $f_0 = 28.7919\text{ Hz} \to f_w = 11.9707\text{ Hz}$ (ratio $0.4158$, `relDiff=2.763e-05`) | `11.9707 Hz` (`relDiff=2.766e-05`) | $f_{\text{incomp}} = 11.9711\text{ Hz}$ ($-58.42\%$ shift) |
| **V-1b** | Critical coincidence frequencies | $f_{c,\text{air}} = 2043.09\text{ Hz}$, $f_{c,\text{water}} = 38038.51\text{ Hz}$ | identical | exact analytical |
| **V-2a** | Wallace low-$k$ ($k_0 a = 0.1$) monopole $(1,1)$ | `1.045354e-03` vs `1.045684e-03` (`relErr=3.157e-04`) | `relErr=3.157e-04` | $< 10^{-3}$ |
| **V-2b** | Wallace low-$k$ dipole $(1,2)$ & quadrupole $(2,2)$ | dipole `relErr=2.907e-04`, quad `relErr=2.800e-04` | identical | $< 10^{-3}$ |
| **V-2c** | Wallace coincidence peak & supersonic limit $(1,1)$ | $\sigma(k_b) = 1.1291 > 1$, $\sigma(5 k_b) = 1.0202 \to 1$ | identical | finite peak $>1$, $\to 1$ |
| **V-3a** | Newmark Trapezoidal 2000-step energy balance (16 modes) | `relConsErr = 4.525e-13` ($E_{\text{rad,int}}/E_{\text{rad,ext}} = 191\times$) | `relConsErr = 1.115e-06` | $< 10^{-11}$ (f64) / $< 10^{-5}$ (f32) |
| **V-3b** | Stiff mode $\omega\Delta t = 1.0$ (20 steps): Newmark vs ExactExp | Newmark `4.342e-04`, ExactExp `9.097e-11` | Newmark `4.342e-04`, ExactExp `3.385e-10` | ExactExp $< 10^{-9}$ |
| **V-4a** | Cremer Mass Law slope ($250 \to 500\text{ Hz}$) | normal `6.020 dB/oct`, field `5.795 dB/oct` | identical | `6.021 dB/oct` |
| **V-4b** | Coincidence dip ($1.05 f_c = 2145\text{ Hz}$, $\eta = 0.01 \to 0.10$) | `26.82 dB -> 37.85 dB` (`+11.03 dB` recovery) | identical | $\sim +10\text{ dB}$ per $10\times \eta$ |
| **V-4c** | Above-coincidence slope ($8 \to 16\text{ kHz}$, split GL) | `9.64 dB/oct` | identical | $\sim 9\text{ dB/oct}$ |
| **V-5** | SEA cavity–panel reciprocity @ $1\text{ kHz}$ | `recipErr = 0.000e+00` | `0.000e+00` | exact ($0$) |
| **V-6** | Throughput, steady-state allocs, bitwise determinism | `0.085–0.091 us/step`, `0 B`, hash `0xE2F2142E0877D259` | `0.110–0.115 us/step`, `0 B`, hash `0x220EB196556F3407` | `ARC SSE2 == ARC AVX2 == ORC SSE2` |

---

## 5. Key Numerical Traps Caught & Design Decisions

1. **Trap 1 (Uniform Quadrature Aliasing of the Coincidence Peak in $TL(f)$):** Caught live on the first prototype run! Above $f_c$, the coincidence angle $\theta_c = \arcsin(\sqrt{f_c/f})$ has narrow resonance angular width $\Delta\theta \sim 0.5\,\eta_s \tan\theta_c$ ($\approx 0.3^\circ$ at $\eta_s = 0.01, f = 8\text{ kHz}$). Uniform 16-point Gauss–Legendre on $[0, 78^\circ]$ ($\sim 5^\circ$ spacing) aliased the peak and produced a spurious `-7.34 dB/oct` above-coincidence slope. **Fix:** Split $[0, \theta_{\lim}]$ at knots $\theta_c \pm \Delta\theta, \theta_c \pm 6\Delta\theta$ and apply 16-point Gauss–Legendre per sub-interval; this immediately recovered the true Cremer `9.64 dB/oct` stiffness-controlled slope and sharpened the coincidence dip to `26.82 dB`.
2. **Trap 2 (High-Frequency Quadrature Sub-Paneling in Wallace Integral):** When $k_0 \max(a,b) > 5$, the integrand $\operatorname{trig}^2(\alpha/2)$ oscillates rapidly across $\theta \in [0, \pi/2]$. Subdividing $\theta$ into $n_{\text{sub}} = 2$ ($k_0 L > 5$) or $3$ ($k_0 L > 12$) sub-intervals maintains $< 10^{-4}$ accuracy through the coincidence peak and supersonic asymptote while remaining $< 0.2\text{ ms}$ at init.
3. **Trap 3 (Energy Ledger vs. Phase Accuracy Trade-off):** Default two-way energy-conserving coupling uses **Newmark-$\beta$ Trapezoidal** ($\gamma=1/2, \beta=1/4$) when $\omega_w \Delta t < 0.5$ (exact discrete energy conservation to $4.5\times 10^{-13}$), with optional **Exact ZOH Exponential** mode for stiff high-frequency modes ($\omega_w \Delta t \ge 0.5$) where phase fidelity dominates.
4. **Trap 4 (Water Radiation Damping Dominates Structural Damping):** In our $6\text{ mm}$ steel water-tank benchmark, internal water radiation extracted `0.927 J` vs. `0.470 J` structural damping ($1.97\times$ larger) and `0.00486 J` external air radiation ($191\times$ larger). Any vibro-acoustic tank solver that omits fluid radiation damping severely overpredicts resonant structural vibration amplitude.

---

## 6. Proposed Build Slice 38 Module & Integration Plan (Vibro-Acoustics Portion)

- **NEW Cartograph Widget `universal-vibro-panel3d-nim` (v1.0.0)** -> re-exported via `src/nim_physics/fluid/vibro_panel.nim`:
  - Types: `WallBcKind`, `ElasticWallSpec[T]`, `WallMode[T]`, `ElasticWallPanel[T]`, `VibroTransmissionSummary`
  - Core procs: `initElasticWallPanel`, `evalWallaceRadiationEfficiency`, `evalWallaceLowFreqAsymptote`, `evalModalFluidAddedMassPerArea`, `solveWetEigenfreq`, `projectUniformPressure`, `projectPointImpulse`, `precomputeExactExpCoeffs`, `stepPanelNewmarkTrapezoidal`, `stepPanelExactExp`, `panelMechanicalEnergy`, `evalPanelFarFieldAccel`, `evalCremerTransmissionLossDb`, `evalSeaCouplingLossFactors`.
- **Upgrades for Slice 38:**
  - `reverb_enclosure.nim` (`universal-reverb-enclosure3d-nim` v1.1.0): optional elastic-wall vibro-acoustic absorption $\alpha_{\text{vibro}}(f)$ contribution to `EnclosureReverbMetrics`.
  - `acoustic_probes.nim` (`universal-acoustic-probe3d-nim` v1.4.0): `depositPanelRadiationEvent` for baffled-wall modal far-field radiation.
  - `multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.21.0): attach `elasticWalls: seq[ElasticWallPanel[T]]` to fluid enclosure faces, project bubble-cloud monopole & diffuse pressures into modal forces, step panels, inject internal `stepRadInt` into `DiffuseReverbTank`, and radiate external `stepRadExt` / far-field pressure to external `AcousticProbe3D`s.

---

## 7. References

1. Wallace, C. E. (1972). "Radiation Resistance of a Rectangular Panel." *J. Acoust. Soc. Am.*, **51**(3B), 946–952.
2. Leppington, F. G., Broadbent, E. G., & Heron, K. H. (1982). "The acoustic radiation efficiency of rectangular panels." *Proc. R. Soc. Lond. A*, **382**(1783), 245–271.
3. Fahy, F. & Gardonio, P. (2007). *Sound and Structural Vibration: Radiation, Transmission and Response*, 2nd ed. Academic Press.
4. Junger, M. C. & Feit, D. (1986). *Sound, Structures, and Their Interaction*, 2nd ed. MIT Press.
5. Maidanik, G. (1962). "Response of Ribbed Panels to Reverberant Acoustic Fields." *J. Acoust. Soc. Am.*, **34**(6), 809–826.
6. Cremer, L., Heckl, M., & Petersson, B. A. T. (2005). *Structure-Borne Sound: Structural Vibrations and Sound Radiation at Audio Frequencies*, 3rd ed. Springer.
7. Lyon, R. H. & DeJong, R. G. (1995). *Theory and Application of Statistical Energy Analysis*, 2nd ed. Butterworth–Heinemann.
8. Newmark, N. M. (1959). "A Method of Computation for Structural Dynamics." *J. Eng. Mech. Div. ASCE*, **85**(EM3), 67–94.
9. Warburton, G. B. (1954). "The Vibration of Rectangular Plates." *Proc. Inst. Mech. Eng.*, **168**(1), 371–384.
