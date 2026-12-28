# 237 — Slice 60 research A: nonlinear steep waves (Stokes 5th order + Gerstner) (Cycle 236, Slot 0, Even Creative Track)

## Selection
Build Slice 60 is an **even (creative physics)** slice. From the Remaining Marine Backlog (OPEN_QUESTIONS, after Slice 58) I picked **nonlinear steep regular waves**. Every marine feature from Slices 54/56/58 (Morison loads, Froude–Krylov, mooring drag, ship maneuvering in waves) currently sees only linear Airy kinematics plus Wheeler stretching. Steep waves change crest heights and crest kinematics, and they add a mean mass transport (Stokes drift). Those are the loads that matter for mooring snap and green-water design cases.

## Current engine surface (read this wake)
- `cg/universal_marine_hydro3d_nim` has `addAiryWave`, `solveDispersionNewton`, `evalWaveSurface` (Σ a cos θ, slope, normal) and `evalWaveKinematics` (linear velocity/acceleration/pDyn with `useWheeler` stretching via `wheelerZ`). `fields/marine.nim` re-exports these.
- **Cartograph audit:** `.cartograph/library` and `~/.local/share/cartograph/Widget_Library/universal` have no wave, Stokes or ocean widget. The only marine widgets are `universal-marine-hydro3d-nim` and `universal-marine-propulsion3d-nim`. So this is a NEW widget candidate: **`universal-steep-waves-nim`**. It must be pure kernels (no world types) so other projects can reuse it.

## Physics and sources
1. **Fenton (1985) fifth-order Stokes theory**, J. Waterway, Port, Coastal & Ocean Eng. 111(2) 216–234. PDF fetched from johndfenton.com this wake.
   - The expansion parameter is the steepness itself, ε = kH/2, with dimensionless depth kd.
   - Velocity potential φ = −ūx + C₀(g/k³)^½ Σᵢ εⁱ Σⱼ Aᵢⱼ cosh(jky) sin(jkx) (his Eq. 12).
   - Mean horizontal speed ū(k/g)^½ = C₀ + ε²C₂ + ε⁴C₄ (Eq. 13).
   - Surface kη = kd + Σ Σ Bᵢⱼ εⁱ cos(jkx) (Eq. 11 / Table 1).
   - Finding k takes **one** nonlinear equation once H, T, d and the **current definition** are given: Stokes' 1st (Eulerian mean current ū₁ = 0) or 2nd (mass-transport velocity ū₂ = 0). Fenton stresses that leaving the current unspecified is wrong already at first order. The abstract states accuracy for **wavelengths shorter than about ten times the depth** (λ < 10d, i.e. kd ≳ 0.63).
   - His Table 1 coefficients (A, B, C, D, E as functions of S = sech 2kd) came through badly in the OCR'd PDF. **Do not transcribe from the OCR.** Slot 1 must get them from a clean source and check them numerically.
2. **Fenton (1988) Fourier / stream-function method**, Computers & Geosciences (ScienceDirect pii 0098300488900660). A fully nonlinear numerical reference that is valid up to near-breaking and in shallow water. It is a later-slice option and the external truth for the 5th-order gates.
3. **raschii** (github.com/TormodLandet/raschii): a Python implementation of Stokes 2nd–5th order (Fenton 1985) and Fenton stream-function waves. It is the planned **independent cross-check fixture generator**. Its license was not verified this wake (GitHub API returned 403), so do that before using it. Use it only to generate numbers; never copy code into the repo without checking the license.
4. **Gerstner (trochoidal) wave** (Gerstner 1802; the classical deep-water exact solution). Particle (a, b), b ≤ 0:
   x = a − (e^{kb}/k) sin(ka − ωt), y = b + (e^{kb}/k) cos(ka − ωt), with ω² = gk **exactly**.
   - The pressure is constant on every b-line (the free surface is b = b₀). The flow is rotational, with vorticity ∝ e^{2kb}/(1 − e^{2kb}), and has **zero** mean Lagrangian drift. That is the opposite of Stokes waves, which makes the pair a strong discriminating test.
   - Constantin's rigorous treatment (J. Phys. A, 2001) is **remembered, not verified this wake**; slot 1 must confirm the citation before it goes in the spec.
   - Use: game-friendly sharp crests with exact closed orbits, deep water only.
5. **Stretching vs fully nonlinear crest kinematics:** a recent comparison paper (ResearchGate 386449221, "Comparison of stretching models with a fully nonlinear wave theory in the computation of the kinematics of wave crests") was found and not yet read. Slot 1 should use it to decide whether Stokes-5 kinematics are evaluated directly up to η (Fenton's series is analytic there), which is the current plan, with Wheeler kept only for linear spectra.

## Draft design (for the Slot 2 spec freeze)
- `MarineEnv` gains a `waveModel` kind: `wmLinear` (default, unchanged hashes), `wmStokes5` and `wmGerstner`.
  - Exactly **one** nonlinear regular wave per environment. Linear components may still be superposed, flagged as a "linear-on-nonlinear approximation" and excluded from the exact gates.
  - API: `setStokes5Wave(env, H, T, dir, currentKind = sc1Eulerian, uCurrent = 0)` and `setGerstnerWave(env, H, T, dir)`. Both reject H/λ above the Michell limit (~0.142 deep) and Stokes-5 with λ > 10d (fall back or raise a ValueError — to decide).
- **Gerstner η(x, t):** a Newton solve for a in x = a − r sin(ka − ωt). This is monotone while kr < 1 (crest cusps at kr = 1), so clamp at kr ≤ 0.95 with a bracketed fallback.
- **Kinematics:** Stokes-5 gives u, v, ∂u/∂t and the dynamic pressure from Bernoulli. Gerstner kinematics use the Eulerian velocity at a field point by inverting (x, y) → (a, b) with 2-D Newton below the surface. Both feed the existing `WaveKinematics` record, so Morison, Froude–Krylov, mooring and propulsion get nonlinear waves for free.
- **Snapshot:** the wave model kind and parameters must be serialized. Either extend the MARN chunk under a version flag or add a new `WAVE` chunk; decide in slot 2. Old snapshots must load as `wmLinear`.

## Numerical test plan (draft gates S60-*)
1. **Stokes-5 → Airy:** as ε → 0, η, u and the dispersion converge to Airy with an error slope of about 2 in log ε.
2. **Field equations:** the finite-difference Laplacian of φ is about 0 (rel ≤ 1e-8 in f64), and v = 0 at y = −d.
3. **Free-surface boundary residuals** (Fenton's own test idea): the kinematic and Bernoulli residuals on η fall with an observed order ≈ 6 as ε halves, for kd ∈ {0.8, 1.5, 3, 10}.
4. **Deep-water dispersion:** ω²/(gk) − 1 matches the textbook 3rd-order ε² term within O(ε⁴).
5. **Crest asymmetry:** crest elevation > H/2 > |trough|, and crest − trough = H to 1e-10.
6. **Gerstner exactness:** ω² = gk; orbits are closed circles of radius e^{kb}/k (drift ≤ 1e-12 over 100 periods); the Jacobian 1 − e^{2kb} is constant in time; the surface pressure residual is ≤ 1e-10.
7. **External fixture:** η, u and the crest/trough values vs raschii (license permitting) or the Fenton-1988 table, within 1e-6 relative.
8. **End-to-end step()** (required by the loop rules):
   - A small neutrally-buoyant marker body has positive mean drift in a Stokes-5 wave, close to the Stokes-drift estimate U_s ≈ ωka² e^{2kz}, and about 0 mean drift in a Gerstner wave.
   - Serial and stepParallel T1/T4/T8 hashes are identical; f32/f64; snapshot round-trip is bitwise.
9. **Adversarial sweep:** ε from 0.01 up to 0.95 × the limit, kd ∈ [0.5, 30], H = 0, T → large, direction vectors not normalized. No NaN/Inf, out-of-range input is rejected cleanly, and `nimble test` (now the parallel runner) stays green.

## Slot 1 to-do
- Get clean Table 1 coefficients (Fenton 1985/1990 or a verified reimplementation) and prototype `vault/prototypes/cycle237_stokes5.nim`. Measure gates 1–5 numerically.
- Verify the raschii license and generate fixtures if allowed.
- Verify the Constantin 2001 citation.
- Read the stretching-comparison paper.

## Side note: Slice 59 serial baseline
The clean `-j:1` run (`build/s59_exp/serial_clean.out`, started 21:32:44 EST) had finished 10/60 files at 21:40 EST and is still running. Record its total when it ends.
