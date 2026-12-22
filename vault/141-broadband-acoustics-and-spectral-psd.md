# Note 141 — Cycle 140 (Slot 0): Multi-Frequency Broadband Acoustic Attenuation & Spectral Hydrophone PSD (Slice 36 Research Part A)

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 140 (Slot 0 — Research, Synthesis & Vault Building)  
**Target Build Slice:** Build Slice 36 (Part A)  
**Live Prototype:** `vault/prototypes/cycle140_broadband_acoustics_psd_proto.nim` (imports live `src/nim_physics/fluid/{rheology,acoustic_probes}`, `math/vec3`, `determinism`)

---

## 1. Motivation & Problem Statement

In Build Slice 35 (Notes 138–140), `AcousticVoxelGrid[T]` and `ddaAcousticPath` coupled bubble-cloud dispersion and attenuation (Commander & Prosperetti 1989; Prosperetti 1977) into `AcousticProbe3D[T]` via `depositAttenuatedMonopoleEvent`. However, two structural limitations remained:

1. **Single-Carrier `fCenterHz` Distortion on Broadband Cavitation:** Cavitation collapse emits broadband acoustic shocks spanning decades of frequency (from sub-kHz to $>100\text{ kHz}$). Evaluating Commander–Prosperetti dispersion at a single carrier frequency `fCenterHz` fails catastrophically whenever a bubble screen's Minnaert resonance $f_0$ lies in-band:
   - Setting `fCenterHz` near $f_0$ applies the stop-band attenuation (up to thousands of $\text{dB/m}$) to the *entire* broadband energy, under-predicting received SEL by **hundreds of dB** (measured **`-234.69 dB`** error in our 5 cm screen test).
   - Setting `fCenterHz` well below $f_0$ misses the resonant bubble-screen notch completely, over-predicting received SEL by **`+7.70 dB`** on the same screen.
2. **Per-Ray Transcendental Recomputation & Missing Spectral Hydrophone PSD:** Slice 35's `ddaAcousticPath` invokes `evalBubbleCloudDispersion` inside the voxel loop for every `(particle, probe)` ray. Extending naively to $N_b$ bands with $N_b$ separate traversals would multiply cost by $N_b$. Furthermore, `AcousticProbe3D[T]` reports only broadband scalar metrics (`pRms`, `pPeakMax`, `selDb`, `splDb`) without a zero-allocation ISO 18405 spectral PSD / decidecade band analyzer.

---

## 2. Cartograph Registry Audit & Slice 36 Plan

Searched `.cartograph/departments/` (only `woodworking` department present) and audited all **38 widgets** in `.cartograph/library/` (`33 universal/*-nim` + `5 modeling/*`):

- **Existing FFT / DSP / Spectral / Filter-Bank Widgets:** **None.** Zero standalone FFT, Welch PSD, windowing, or IEC 61260-1 / ISO 18405 band-integration widgets exist in `.cartograph/library/`.
- **Audited Core Widgets:**
  - `universal-acoustic-probe3d-nim` (**v1.1.0**, `src/acoustic_probe3d_lib.nim`): Clean zero-dependency ring-buffered hydrophone (`AcousticProbe3D[T]`, `depositMonopoleEvent`, `depositAttenuatedMonopoleEvent`, `computeProbeMetrics`).
  - `universal-rheology3d-nim` (**v1.16.0**): Already provides 3-regime overflow-/cancellation-free `evalProsperettiPhi` and Kahan passivity-preserving `evalBubbleCloudDispersion(cfg, alphaV, r0, omega)` for arbitrary $\omega \ge 0$.
  - `universal-fluid-coupling3d-nim` (**v1.18.0**): Holds `AcousticVoxelGrid[T]`, `rasterizeBubbleCloudToAcousticGrid`, and 3D Amanatides–Woo `ddaAcousticPath`.
  - `universal-pbf-fluid3d-nim` (**v1.17.0**): Holds lazy Morton-permuted cavitation telemetry SoA (`cavAcImpulseSigned`, `cavEAcoustic`, `cavSPeak`, `cavTPeakRel`).

### Planned Slice 36 Cartograph Actions (Part A)
1. **Extract NEW Widget — `universal-spectral-psd-nim` (v1.0.0):** Pure-Nim, zero-dependency, generic (`T: SomeFloat`) DSP/spectral analysis widget providing preallocated radix-2 DIT Cooley–Tukey FFT (`cosTbl`, `sinTbl`, `bitRev`), periodic Hann/Rectangular windowing with exact ENBW scaling, ISO 18405 one-sided PSD/ESD with exact Parseval conservation, 50%-overlap Welch segment averaging, and IEC 61260-1 / ISO 18405 base-10 octave & decidecade band integration (`0 B` steady-state allocs, bitwise-deterministic). Reusable across acoustics, structural vibration, and turbulence spectra.
2. **Upgrade `universal-acoustic-probe3d-nim` (v1.1.0 -> v1.2.0):** Add `MaxAcousticBands = 24`, `AcousticBandKind`, `AcousticBandBank[T]`, `MultiBandPathResult`, `MultiBandProbeExt` (`eSelBand`, `pPeakBand`), `buildCavitationSourceWeights`, and `depositMultiBandMonopoleEvent` while preserving 100% v1.0.0/v1.1.0 struct layout and API compatibility.
3. **Upgrade `universal-fluid-coupling3d-nim` (v1.18.0 -> v1.19.0):** Add flat-SoA band-voxel cache (`cArrBand`, `alphaBand`, `zBand`, `cellActive`), `precomputeAcousticGridBands`, and single-pass multi-band 3D Amanatides–Woo `ddaAcousticPathMultiBand`.
4. **Reuse Unchanged:** `universal-rheology3d-nim` (**v1.16.0**) and `universal-pbf-fluid3d-nim` (**v1.17.0**) for Part A (Part B wall-cake spallation in Cycle 141 may upgrade `rheology3d`/`pbf-fluid3d`).

---

## 3. Mathematical & Standards Formulation

### 3.1 IEC 61260-1:2014 & ISO 18405:2017 Band Bank
Following **ISO 18405:2017** (underwater acoustics) and **IEC 61260-1:2014** (base-10 exact ratio $G = 10^{3/10}$, reference $f_r = 1000\text{ Hz}$), for band index $m \in \mathbb{Z}$:
- **Decidecade (1/3-octave, 10 bands/decade):**
  $$f_c(m) = f_r \cdot 10^{m/10}, \qquad f_{\text{lo}}(m) = f_c(m)\cdot 10^{-1/20}, \qquad f_{\text{hi}}(m) = f_c(m)\cdot 10^{+1/20}$$
- **Octave ($G = 10^{3/10}$):**
  $$f_c(m) = f_r \cdot 10^{3m/10}, \qquad f_{\text{lo}}(m) = f_c(m)\cdot 10^{-3/20}, \qquad f_{\text{hi}}(m) = f_c(m)\cdot 10^{+3/20}$$

Adjacent bands tile contiguously without gaps or overlap ($f_{\text{hi}}(m) = f_{\text{lo}}(m+1)$). Setting `MaxAcousticBands = 24` covers up to 2.4 decades of decidecade bands (e.g., $400\text{ Hz}$–$79.4\text{ kHz}$) or 7.2 decades of octave bands in stack-allocated fixed arrays (`array[MaxAcousticBands, float64]`) with **zero** heap allocations in the hot path.

### 3.2 Multi-Band Commander–Prosperetti Dispersion & Causality
For each occupied voxel (`alphaV[cid] > 0`) and band $b \in \{0,\dots,N_b-1\}$ with $\omega_b = 2\pi f_{c,b}$, `evalBubbleCloudDispersion(cfg, alphaV, r0, omega_b)` (Commander & Prosperetti 1989, JASA 85(2):732–746; Prosperetti 1977, JASA 61:17–27) evaluates $(c_{\text{ph},b}, \alpha_b, Z_b)$.

**Anomalous Dispersion & Causality Pitfall:** Inside the Minnaert stop-band ($\omega_0 \lesssim \omega \lesssim \omega_{\text{cut}}$), $\text{Re}(k_m^2) < 0$ produces anomalous dispersion where $c_{\text{ph},b} > c_L$ and the finite-difference group velocity $c_g = (d k_r / d\omega)^{-1}$ becomes **negative or superluminal** (verified in Prototype Test 1: $c_{\text{ph}} > c_L$ in **6 of 16 bands** and $c_g < 0$ in **4 of 16 bands** at $R_0 = 200\,\mu\text{m}, \alpha_v = 10^{-3}$). By Brillouin/Sommerfeld causality, wavefront energy cannot outrun the pure-liquid sound speed $c_L$. Therefore:
- Causal arrival speed is clamped strictly:
  $$c_{\text{arr},b} = \min\big(\max(c_{\text{ph},b}, 1.0),\, c_L\big) \implies \tau_{\text{arr},b} = \int \frac{ds}{c_{\text{arr},b}} \ge \frac{r}{c_L}$$
- Exact $\alpha_b \ge 0$ and $Z_b = \rho_m c_{\text{ph},b}$ are preserved for optical depth $\tau_{\text{opt},b} = \int \alpha_b\,ds$ and probe impedance.

### 3.3 Flat-SoA Band-Voxel Cache & Single-Pass 3D Amanatides–Woo DDA
1. **Per-step precomputation (`precomputeAcousticGridBands`):** Executed once per step after `rasterizeBubbleCloudToAcousticGrid`. Loops only over occupied voxels (`cellActive[cid] = 1` when `alphaV[cid] > 0`) and fills flat SoA arrays `cArrBand`, `alphaBand`, `zBand` indexed at `cid * nBands + b` (contiguous in `b` for L1 cache locality). Pure-liquid voxels (`cellActive[cid] = 0`) are skipped completely.
2. **Single-pass traversal (`ddaAcousticPathMultiBand`):** Performs **one** 3D ray-AABB clip and **one** Amanatides–Woo voxel march. Pure-liquid voxels accumulate `tauLiquid += ds / cL` as a single scalar (no inner band loop). Bubbly voxels execute a tight contiguous `for b in 0 ..< nBands` loop accumulating `tauArr[b]` and `optDepth[b]` in `float64`. At ray exit, `tauLiquid` is added to all bands and `ampTrans[b] = exp(-clamp(optDepth[b], 0.0, 700.0))` prevents `float32`/`float64` subnormal drift across SSE2/AVX2 FTZ/DAZ modes.

### 3.4 Broadband Cavitation Deposition (`depositMultiBandMonopoleEvent`)
Given normalized source band energy weights $w_b \ge 0, \sum_{b=0}^{N_b-1} w_b = 1$ (e.g., Rayleigh–Plesset / Blake collapse spectrum $S(f) \propto \frac{(f/f_c)^2}{(1 + (f/f_c)^2)^2}\Delta f_b$):
- **Band-resolved SEL:**
  $$\Delta \text{SEL}_b = \frac{Z_{\text{probe},b}}{4\pi r^2}\,T_b^2\,(w_b E_{\text{ac}}), \qquad T_b = \exp(-\tau_{\text{opt},b})$$
  accumulated into `ext.eSelBand[b]` and hat-kernel-deposited into `pr.eSel`. In pure liquid ($T_b = 1, Z_b = \rho_L c_L$), $\sum_b \Delta\text{SEL}_b = \Delta\text{SEL}_{\text{clean}}$ identically (reducing to Slice 33 `depositMonopoleEvent`).
- **Dispersive waveform deposition:** Deposits band-weighted retarded impulses `(wb * tr * acImpulseSigned) / (r * dtBin)` at $t_{\text{arr},b} = t_{\text{emit}} + \tau_{\text{arr},b}$ into `pr.pWave` (preserving zero-DC monopole telescoping).

### 3.5 Zero-Alloc Radix-2 FFT, ISO 18405 One-Sided PSD/ESD & Welch Averaging
For $N = 2^p$ uniform samples $p[0..N-1]$ at $f_s = 1/\Delta t_{\text{bin}}$ ($\Delta f = f_s / N$) with periodic window $w[n]$ ($S_1 = \sum w[n]$, $S_2 = \sum w[n]^2$, $\text{ENBW}_{\text{bins}} = N S_2 / S_1^2$; for periodic Hann, $S_1 = N/2$, $S_2 = 3N/8$, $\text{ENBW}_{\text{bins}} = 1.5$):
$$G_{pp}[k] = \frac{c_k}{f_s S_2}\,|X[k]|^2 \;\;[\text{Pa}^2/\text{Hz}], \qquad E_{pp}[k] = T_{\text{win}}\,G_{pp}[k] \;\;[\text{Pa}^2\cdot\text{s}/\text{Hz}]$$
with $c_k = 1$ for $k \in \{0, N/2\}$ and $c_k = 2$ for $1 \le k \le N/2 - 1$.

- **Exact Parseval Identity:** $\sum_{k=0}^{N/2} G_{pp}[k]\,\Delta f = \frac{1}{S_2}\sum_{n=0}^{N-1}(w[n]p[n])^2$.
- **Exact Band-Sum Conservation:** Assigning each FFT bin $f_k = k\,\Delta f$ to contiguous half-open intervals $[f_{\text{lo}}(b), f_{\text{hi}}(b))$ guarantees $\sum_b \overline{p^2}_b + \overline{p^2}_{\text{out}} = \sum_{k=0}^{N/2} G_{pp}[k]\,\Delta f$ to `0.000e+00` relative error.
- **Dynamic-Range Floor Pitfall:** When a deep Minnaert notch exceeds $\sim 240\text{ dB}$ ($T_b \sim 7\times 10^{-13}$), time-domain FFT roundoff noise in `float64` ($\sim 10^{-15}\sqrt{N}$) produces $\sim 0.29\text{ dB}$ deviation on the waveform PSD floor at `-243 dB`, whereas direct band-SEL accumulation `eSelBand[b]` remains exact to `0.000e+00 dB` down to `optDepth = 700` (`-6080 dB`).

---

## 4. Live Prototype Verification Results

Compiled and executed `vault/prototypes/cycle140_broadband_acoustics_psd_proto.nim` (Nim 2.4.4, `-d:release -d:nimAllocStats --passC:"-ffp-contract=off"`) across `float64` & `float32` and all 3 memory/SIMD targets (`ARC SSE2`, `ARC AVX2 (-mavx2 -mfma)`, `ORC SSE2`):

| Verification Gate | `float64` Measured | `float32` Measured | Status |
| :--- | :--- | :--- | :---: |
| **T1 Dispersion (3 Regimes)** | $f_0 = 13773.39\text{ Hz}$, $c_{\text{Wood}}=308.911\text{ m/s}$, $c(100\text{ Hz})=309.265\text{ m/s}$ (`relErr=1.147e-03`), peak stop-band $b=9$ ($15.85\text{ kHz}$): $\alpha=792.58\text{ Np/m}$ (`6884.3 dB/m`), $c_{\text{ph}}>c_L$ in 6 bands, $c_g<0$ in 4 bands, $c(316\text{ kHz})=1513.577\text{ m/s}$ (`relErr=2.131e-02`) | identical | PASS |
| **T2 Slab DDA Accuracy** | `maxTauRelErr=2.303e-16`, `maxOdRelErr=3.151e-16`, `maxTrAbsErr=1.110e-16`, strict causality PASS | `maxTauRelErr=1.132e-08`, `maxOdRelErr=1.490e-08`, `maxTrAbsErr=5.439e-09`, strict causality PASS | PASS |
| **T2 Single-Pass Speedup** | 2000 rays $\times$ 16 bands: `0.60 ms` vs `22.48 ms` (**`37.72×`** ARC SSE2; `26.01×` ARC AVX2; `38.29×` ORC SSE2) | `0.68 ms` vs `28.18 ms` (**`41.20×`** ARC SSE2; `36.63×` ARC AVX2; `30.42×` ORC SSE2) | PASS |
| **T3 Bubble-Screen Notch** | Clean SEL cons. `1.545e-16`; 5 cm screen loss: `b0(2.0 kHz) = -0.58 dB`, `b9(15.8 kHz) = -242.97 dB` (`analyticErr = 0.000e+00 dB`), `b15(63.1 kHz) = -2.89 dB` | identical (`analyticErr = 0.000e+00 dB`) | PASS |
| **T3 Single-Carrier Pitfall** | MultiBand SEL `140.39 dB` vs SingleCarrier@15.8 kHz `-94.30 dB` (**`-234.69 dB` err**) & SingleCarrier@2.0 kHz `148.09 dB` (**`+7.70 dB` err**) | identical | PASS |
| **T4 Parseval & ISO 18405 PSD** | Parseval: `Rect=6.125e-16`, `Hann=1.225e-15`, `BandSum=0.000e+00`; Tone1 `peakPSD err=2.602e-15`, `SPL1 err=2.842e-14 dB`, `SPL2 err=0.000e+00 dB`; Welch (3 seg) `err=9.801e-16`; FFT notch@b9 `-243.26 dB` (`0.289 dB` at `-243 dB` f64 floor) | Parseval & Tone calibration identical; FFT notch@b9 `-242.99 dB` (`err=2.248e-02 dB`) | PASS |
| **T5 Steady-State Allocs** | 500 full-pipeline iters: **`0 B`**, **`(allocCount: 0, deallocCount: 0)`** (ARC & ORC) | **`0 B`**, **`(allocCount: 0, deallocCount: 0)`** (ARC & ORC) | PASS |
| **T5 Cross-Config Determinism** | **`0xdbbf494451361d09`** (`ARC SSE2 == ARC AVX2 == ORC SSE2`) | **`0xb7ce0723197ad88d`** (`ARC SSE2 == ARC AVX2 == ORC SSE2`) | PASS |

---

## 5. Primary References

1. Commander, K. W., & Prosperetti, A. (1989). *Linear pressure waves in bubbly liquids: Comparison between theory and experiments*. J. Acoust. Soc. Am., 85(2), 732–746.
2. Prosperetti, A. (1977). *Thermal effects and damping mechanisms in the forced radial oscillations of gas bubbles in liquids*. J. Acoust. Soc. Am., 61(1), 17–27.
3. IEC 61260-1:2014 / ANSI S1.11-2014. *Electroacoustics — Octave-band and fractional-octave-band filters — Part 1: Specifications*.
4. ISO 18405:2017. *Underwater acoustics — Terminology* (Decidecade bands, PSD, ESD, SPL, SEL).
5. Welch, P. D. (1967). *The use of fast Fourier transform for the estimation of power spectra: A method based on time averaging over short, modified periodograms*. IEEE Trans. Audio Electroacoust., 15(2), 70–73.
6. Heinzel, G., Rüdiger, A., & Schilling, R. (2002). *Spectrum and spectral density estimation by the Discrete Fourier transform (DFT), including a comprehensive list of window functions and some new flat-top windows*. Max-Planck-Institut für Gravitationsphysik (AEI).
7. Amanatides, J., & Woo, A. (1987). *A fast voxel traversal algorithm for ray tracing*. Eurographics '87, 3–10.
8. Blake, W. K. (1986). *Mechanics of Flow-Induced Sound and Vibration*; Franc, J.-P., & Michel, J.-M. (2004). *Fundamentals of Cavitation*. Kluwer Academic.
