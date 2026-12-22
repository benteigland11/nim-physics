# Note 145 — Cycle 144 (Slot 0): Reverberant Enclosure Acoustics & Multi-Bounce Specular–Diffuse Reflections (Slice 37 Research Part A)

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 144 (Slot 0 — Research, Synthesis & Vault Building)  
**Target Build Slice:** Build Slice 37 (Part A)  
**Live Prototype:** `vault/prototypes/cycle144_reverberant_enclosure_acoustics_proto.nim` (imports live `src/nim_physics/{math/vec3,fluid/acoustic_probes,fluid/spectral_psd,fluid/rheology,determinism}`)

---

## 1. Motivation & Problem Statement

In Build Slices 33–36 (Notes 132, 138–144), `AcousticProbe3D[T]`, `AcousticBandVoxelCache[T]`, and `spectral_psd.nim` established free-field retarded-time monopole deposition, Commander–Prosperetti bubble-cloud dispersion/attenuation, and ISO 18405 Welch PSD analysis. However, real cavitation tanks, pipes, pressure vessels, and rooms are **bounded enclosures**, where direct-only free-field propagation misses three dominant physical effects:

1. **Coherent Early Reflections & Phase Inversion (Lloyd's Mirror):**
   - Rigid steel/concrete walls ($Z_w \gg Z_0$) reflect acoustic pressure in phase ($R_p \to +1$, producing $+6.0206\text{ dB}$ pressure doubling near a wall).
   - Liquid–gas free surfaces (e.g., water–air interface, $Z_{\text{air}} = 413 \ll Z_{\text{water}} = 1.48\times 10^6\text{ Pa}\cdot\text{s/m}$) act as pressure-release boundaries ($R_p \approx -0.9997$), inverting the signed monopole impulse and creating **Lloyd's mirror comb-filter notches** in the hydrophone Welch PSD.
2. **Truncated Image-Source Decay Cliff vs. Late Diffuse Reverberation:**
   - Pure finite-order Image-Source Method (ISM) truncated at order $K$ abruptly drops to zero after $K$ bounces. In our live $4\times 5\times 3\text{ m}$ room benchmark ($\bar{\alpha}=0.20$, analytical Eyring $T_{60}=0.4609\text{ s}$), pure ISM at $K=8$ (**833 images**) severely underestimates ISO 3382-1 Schroeder $T_{20}$ at **$0.1536\text{ s}$** (**66.66% error**).
   - Coupling low-order specular ISM ($K=3$, **63 images**) with an exact energy-conserving **late diffuse reverberation tank** cures the truncation cliff completely: Schroeder $T_{20} = 0.4607\text{ s}$ (**0.04% error**, $R^2 = 0.999999$).
3. **Bubble-Cloud Medium Attenuation Coupling to Enclosure $RT_{60}$:**
   - Inside a bubbly water tank, the volume energy attenuation coefficient $m_b = 2\bar{\alpha}_{\text{cloud},b}$ from `AcousticBandVoxelCache[T]` enters the Eyring–Sabine decay denominator $S\bar{\alpha}_{\text{eff},b} + 4 m_b V$. Near Minnaert resonance $f_0$, $m_b$ collapses tank $RT_{60}$ by orders of magnitude while off-resonant bands remain reverberant.

---

## 2. Cartograph Registry Audit & Slice 37 Part A Plan

Checked `.cartograph/departments/` (only `woodworking` department present) and audited all **39 widgets** in `.cartograph/library/` (34 `universal/*-nim` + 5 `modeling/*`):

- **Existing Reverberation / Image-Source / Room-Acoustics / Schroeder $RT_{60}$ Widgets:** **None.**
- **Audited Core Widgets & Planned Slice 37 Part A Disposition:**
  1. **NEW standalone widget to extract:** `universal-reverb-enclosure3d-nim` (v1.0.0) — pure-Nim, zero-dependency, generic `T: SomeFloat` (`float32` & `float64`) 3D reverberant enclosure acoustics engine:
     - Locally reacting wall boundary models (`awbAbsorption` with signed phase $+1/-1$ and `awbImpedance` with exact $R_p(\theta) = \frac{Z_w\cos\theta - Z_0}{Z_w\cos\theta + Z_0}$ + cancellation-free analytical Paris 1928 random-incidence absorption),
     - Allen & Berkley (1979) shoebox ISM with exact $L_1$-ball enumeration,
     - Borish (1984) planar-patch visibility & occluder/baffle segment intersection (`AcousticWallPatch[T]`, geometry-compatible with `RadiativePatch[T]`),
     - Multi-band Sabine, Eyring–Norris, room constant $R_{\text{room}}$, critical distance $r_c$, fluid-general Schroeder frequency $f_S$, and mixing time $t_{\text{mix}}$,
     - Impulse-invariant 1-pole `DiffuseReverbTank` with exact zero-double-counting energy conservation,
     - ISO 3382-1 Schroeder (1965) backward-integrated EDC estimator (`EDT`, `T20`, `T30`, `C80`, `D50`, `R2`).
  2. **Upgrade `universal-acoustic-probe3d-nim` (v1.2.0 -> v1.3.0):** Add signed-amplitude reflected multi-band deposition helper and zero-alloc per-band diffuse reverb tank drain hook into `advanceProbeWindow`, preserving 100% v1.0.0–v1.2.0 struct/API compatibility.
  3. **Upgrade `universal-fluid-coupling3d-nim` (v1.19.0 -> v1.20.0):** Wire optional `AcousticEnclosure3D[T]` into `MultiPhysicsCoupler[T]` + `depositCavitationAcousticProbes`, coupling `AcousticBandVoxelCache[T]` volume-averaged $m_b = 2\bar{\alpha}_{\text{cloud},b}$ and piecewise-linear DDA segments for early specular bounces.
  4. **Reuse unchanged:** `universal-spectral-psd-nim` (v1.0.0), `universal-view-factor3d-nim` (v1.5.0).

---

## 3. Mathematical Formulation & Citations

### 3.1 Locally Reacting Impedance & Specular–Diffuse Splitting
For a planar boundary with normal specific acoustic impedance $Z_w(\omega)$ in a fluid of characteristic impedance $Z_0(\omega) = \rho c(\omega)$ at incidence angle $\theta$ ($u = \cos\theta \in [0, 1]$):
$$R_p(\theta, \omega) = \frac{Z_w(\omega)\cos\theta - Z_0(\omega)}{Z_w(\omega)\cos\theta + Z_0(\omega)}$$
The exact Paris (1928) random-incidence statistical absorption coefficient $\alpha_{\text{stat}} = \int_0^1 (1 - |R_p(u)|^2)\,2u\,du$ with $r = Z_w / Z_0$ evaluates in closed form without quadrature:
$$\alpha_{\text{stat}}(r) = \frac{8}{r^2}\left[(r+1) - \frac{1}{r+1} - 2\ln(r+1)\right], \qquad \alpha_{\text{stat}}(r \ll 1) \approx 8r\left(\tfrac{1}{3} - \tfrac{1}{2}r + \tfrac{3}{5}r^2 - \tfrac{2}{3}r^3\right)$$
which smoothly vanishes in both lossless limits: rigid wall ($r \to \infty$) and pressure-release free surface ($r \to 0$), and peaks at $\alpha_{\text{stat}}(1) = 8(1.5 - 2\ln 2) \approx 0.909645$.

Following Vorländer (1989) and Savioja & Svensson (2015), a surface scattering coefficient $s(\omega) \in [0, 1]$ splits reflected energy $(1 - \alpha)$ into coherent specular amplitude $R_{\text{spec}} = \operatorname{sgn}(R_p)\sqrt{(1 - \alpha)(1 - s)}$ (for early ISM paths) and diffuse scattered energy $(1 - \alpha) s$ (transferred to the late reverberant field).

### 3.2 Hybrid Allen–Berkley (1979) / Borish (1984) Early ISM + Eyring–Norris (1930) Late Diffuse Tank
- **Shoebox ISM (Allen & Berkley 1979):** Enumerating the 3D $L_1$-ball $|n_x| + |n_y| + |n_z| \le K$ yields exactly
  $$N(K) = \frac{4K^3 + 8K}{3} + 2K^2 + 1$$
  image sources (including direct path $K=0$: $N(2)=25$, $N(3)=63$, $N(8)=833$), with exact 1D mirror coordinates and per-face bounce counts $(n_{\min}, n_{\max})$.
- **Arbitrary Polyhedra & Baffles (Borish 1984):** For general planar `AcousticWallPatch[T]` surfaces (with optional `occluderOnly` baffles), candidate image sources are validated by segment-quad intersection at the reflection point plus visibility/occlusion tests along both $S \to P_{\text{refl}}$ and $P_{\text{refl}} \to R$.
- **Per-Band Reverberation Metrics (Eyring 1930; Kuttruff):** With volume $V$, total area $S$, mean free path $\bar{\ell} = 4V/S$, area-weighted mean absorption $\bar{\alpha}_b$, Eyring effective absorption $\bar{\alpha}_{\text{eff},b} = -\ln(1 - \bar{\alpha}_b)$, and volume energy attenuation $m_b = 2\bar{\alpha}_{\text{cloud},b}$:
  $$T_{60,\text{Eyr}}(b) = \frac{24\ln(10)\,V}{c_b\bigl(S\bar{\alpha}_{\text{eff},b} + 4 m_b V\bigr)}, \qquad \gamma_b = \frac{6\ln(10)}{T_{60,\text{Eyr}}(b)}, \qquad R_{\text{room},b} = \frac{S\bar{\alpha}_{\text{eff},b} + 4 m_b V}{1 - \bar{\alpha}_b}$$
  $$r_{c,b} = \sqrt{\frac{R_{\text{room},b}}{16\pi}}, \qquad f_{S,b} = \sqrt{\frac{c_b^3\, T_{60,\text{Eyr}}(b)}{4\ln(10)\, V}}, \qquad t_{\text{mix},b} = \frac{\sqrt{V}}{c_b}$$
  Note the **fluid-general Schroeder frequency** $f_S$ derived from modal overlap $M(f_S) = \frac{4\pi V f_S^2}{c^3} \cdot \frac{3\ln 10}{\pi T_{60}} = 3$: it yields $\approx 2093\sqrt{T_{60}/V}$ in air ($c=343\text{ m/s}$) and $\approx 18799\sqrt{T_{60}/V}$ in water ($c=1482\text{ m/s}$) without hardcoding air-only constants.
- **Zero-Double-Counting Diffuse Energy Balance & Impulse-Invariant 1-Pole Tank:**
  Total reverberant ISO 18405 SEL from a monopole emitting band energy $E_b = w_b E_{\text{ac}}$ is $\text{SEL}_{\text{rev},b} = \frac{4 Z_b}{R_{\text{room},b}} E_b$. Subtracting the specular reflection SEL already explicitly deposited by ISM orders $1 \dots K$,
  $$\text{SEL}_{\text{diff},b} = \max\bigl(0,\; \text{SEL}_{\text{rev},b} - \text{SEL}_{\text{spec},1..K,b}\bigr)$$
  is injected in $O(1)$ time into a per-band 1-pole leaky energy tank with decay factor $\lambda_b = e^{-\gamma_b \Delta t_{\text{bin}}}$. Each bin drains $(1 - \lambda_b) E_{\text{tank},b}$ and scales $E_{\text{tank},b} \leftarrow \lambda_b E_{\text{tank},b}$, guaranteeing $\sum_{k=0}^\infty (1 - \lambda_b)\lambda_b^k = 1$ identically regardless of $\Delta t_{\text{bin}}$ or $T_{60}$.
- **ISO 3382-1 Schroeder (1965) Backward Integration:** From any probe's `eSel` impulse response, backward cumulative sum $\text{EDC}[i] = \sum_{k=i}^{N-1} e_{\text{SEL}}[k]$ yields exact least-squares linear fits for `EDT` ($0$ to $-10\text{ dB}$), `T20` ($-5$ to $-25\text{ dB}$), `T30` ($-5$ to $-35\text{ dB}$), plus `C80` and `D50`.

---

## 4. Empirical Verification Results (`cycle144_reverberant_enclosure_acoustics_proto.nim`)

Compiled and executed with Nim 2.4.4 (`-d:release --passC:-ffp-contract=off`) across `float64` & `float32`, `--mm:arc` (SSE2 & AVX2) and `--mm:orc` (SSE2):

| Experiment | Metric | `float64` | `float32` | Analytical / Target |
|---|---|---|---|---|
| **EXP-1 Lloyd's Mirror** (water–air $z=0$, $400\text{ kHz}$) | $R_p(\theta)$ | `-0.999665` | `-0.999665` | `-0.999665` |
| | Signed impulse sum err | `1.110e-16` | `5.213e-09` | machine $\epsilon$ |
| | Comb Peak/Notch ($3705/7410\text{ Hz}$) | `19.07 dB` | `19.07 dB` | `19.07 dB` (`18.23 dB` at $100\text{ kHz}$ due to hat $\text{sinc}^2$) |
| **EXP-2 Shoebox ISM** ($4\times 5\times 3\text{ m}$, $\alpha=0.20$) | $K=8$ $L_1$-ball image count | `833` | `833` | `833` exact |
| | Analytical $T_{60,\text{Sab}}$ / $T_{60,\text{Eyr}}$ | `0.5142 s` / `0.4609 s` | `0.5142 s` / `0.4609 s` | Eyring $< $ Sabine |
| | Truncated pure ISM ($K=8$) $T_{20}$ | `0.1536 s` (`66.66%` err) | `0.1536 s` | Demonstrates truncation cliff |
| | **Hybrid ($K=3$ + Diffuse Tank) $T_{20}$ / $T_{30}$** | `0.4607 s` / `0.4608 s` | `0.4607 s` / `0.4608 s` | `0.4609 s` (**0.04% err**, $R^2=0.999999$) |
| | Rigid-wall pressure doubling ($z_s=0.1\text{ mm}$) | `+6.0197 dB` | `+6.0197 dB` | `+6.0206 dB` (for $r_2/r_1=1.0002$) |
| | Fluid-general Schroeder $f_S$ | `183.4 Hz` | `183.4 Hz` | `183.4 Hz` |
| **EXP-3 Conservation & Limits** | Total rev SEL across $s\in\{0, 0.25, 0.5, 0.8, 1\}$ | `64.1015` (all $s$) | `64.1015` (all $s$) | `64.1015` exact invariant |
| | 1-pole tank 5000-bin conservation err | `2.991e-15` | `3.104e-15` | $< 10^{-14}$ |
| | Hallradius $r_c = 0.7222\text{ m}$ ($\text{SEL}_{\text{dir}}=\text{SEL}_{\text{rev}}$) | `2.217e-16` | `0.000e+00` | exact identity |
| | Anechoic limit ($\alpha=1.0$) spec / diff SEL | `0.0` / `0.0` | `0.0` / `0.0` | `0.0` bit-exact |
| **EXP-4 Bubble-Cloud Water Tank** ($2^3\text{ m}^3$, $\alpha=0.05$) | $T_{60}$ at $1\text{ kHz}$ (clean $\to$ cloud) | `0.2423 s` $\to$ `0.0207 s` | `0.2423 s` $\to$ `0.0207 s` | $11.7\times$ reduction |
| | $T_{60}$ at $16.3\text{ kHz}$ ($f_0$ resonance) | `0.2423 s` $\to$ `0.000029 s` | `0.2423 s` $\to$ `0.000029 s` | **8,415× collapse** |
| | $T_{60}$ at $50\text{ kHz}$ | `0.2423 s` $\to$ `0.0001 s` | `0.2423 s` $\to$ `0.0001 s` | strong damping |
| **EXP-5 Borish Baffle Occlusion** | Baffled path / Unbaffled path | `hit=true, blocked=true` / `false` | `hit=true, blocked=true` / `false` | zero ghost echoes |
| **EXP-6 Perf, Allocs & Determinism** | Throughput ($K=2$, 25 imgs $\times$ 6 bands) | `9.87 us/ev` | `9.94 us/ev` | real-time |
| | Steady-state `dOccupiedMem` (ARC & ORC) | `0 B` | `0 B` | `(0, 0)` allocs |
| | Bitwise hash (`ARC SSE2 == ARC AVX2 == ORC SSE2`) | `0x480659054d6eebe1` | `0x5a9f7cb6e169bd0e` | **100% bitwise identical** |

---

## 5. Key Integration Design Notes for Build Slice 37

1. **Hat-Kernel Aliasing Guard for Lloyd's Mirror:** At low sample rates ($f \Delta t_{\text{bin}} > 0.05$), linear hat-kernel deposition applies a $\text{sinc}^2(\pi f \Delta t_{\text{bin}})$ roll-off that softens sharp comb-filter notches (observed `18.23 dB` vs `19.07 dB` at $100\text{ kHz}$, converging to `19.07 dB` exact at $400\text{ kHz}$). Slice 37 tests should sample at $f_s \ge 20 f_{\text{notch}}$ when verifying spectral comb depth.
2. **Unfolded vs. Piecewise-Linear Multi-Segment Bubble-Cloud DDA:** In a heterogeneous `AcousticBandVoxelCache[T]`, early specular paths of order $k \ge 1$ fold back inside the enclosure at wall bounce points $P_1, \dots, P_k$. Each leg $P_j \to P_{j+1}$ must be ray-marched through `ddaAcousticPathMultiBand` inside the real enclosure bounds (not through the unfolded virtual image coordinates outside the voxel grid!). When `useCloudForI == false`, the fast $O(1)$ unfolded-distance path is used with zero DDA overhead.
3. **Baffle / Corner Endpoint Tolerance:** In Borish visibility checks, when a reflection point $P_{\text{refl}}$ lies on or near an occluder plane, the segment parameter $t$ approaches $0$ or $1$; using `t > 1e-7 and t < 1.0 - 1e-7` for non-incident occluders prevents self-occlusion while avoiding false pass-throughs when baffles are offset from the reflection crease.

---

## 6. References

1. Allen, J. B. & Berkley, D. A. (1979). "Image method for efficiently simulating small-room acoustics." *J. Acoust. Soc. Am.*, **65**(4), 943–950.
2. Borish, J. (1984). "Extension of the image model to arbitrary polyhedra." *J. Acoust. Soc. Am.*, **75**(6), 1827–1836.
3. Eyring, C. F. (1930). "Reverberation Time in 'Dead' Rooms." *J. Acoust. Soc. Am.*, **1**(2A), 217–241.
4. Schroeder, M. R. (1965). "New Method of Measuring Reverberation Time." *J. Acoust. Soc. Am.*, **37**(3), 409–412.
5. Vorländer, M. (1989). "Simulation of the transient and steady-state sound propagation in rooms using a new combined ray-tracing/image-source algorithm." *J. Acoust. Soc. Am.*, **86**(1), 172–178.
6. Savioja, L. & Svensson, U. P. (2015). "Overview of geometrical room acoustic modeling techniques." *J. Acoust. Soc. Am.*, **138**(2), 708–730.
7. ISO 3382-1:2009 — *Acoustics — Measurement of room acoustic parameters — Part 1: Performance spaces*.
8. ISO 18405:2017 — *Underwater acoustics — Terminology*.
