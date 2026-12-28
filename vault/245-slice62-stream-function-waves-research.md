# 245 — Slice 62 Research: Fourier Stream-Function Waves for All Depths (Rienecker–Fenton / Fenton 1988)

**Cycle 244 · Slot 0 · Even Creative Physics Track (Build Slice 62, Cycles 244–247)**

## 1. Why this question
Slice 61 (odd, hardening) shipped in Cycle 243, so Slice 62 is a creative slice. The most concrete creative open question is **OQ-S60-1**: the Slice 60 Fenton Stokes-5 kernel is only valid for `L <= 10 d` (`kd >= 0.628`), so the engine has no steep-wave model for shallow water, long swell running up a beach, or near-breaking waves. Mooring, marine and vehicle-on-shore scenes all need waves in that regime.

The standard fix in coastal engineering is the **Fourier stream-function method**. It solves the full nonlinear steady-wave problem numerically. The only approximation is truncating a Fourier series at N terms, so one solver covers deep to shallow water and heights up to close to the highest wave.

## 2. Sources (read or verified this wake)
- **Fenton, J. D. (1988).** The numerical solution of steady water wave problems. *Computers & Geosciences* 14(3):357–368. Read in full from johndfenton.com/Papers/Fenton88-The-numerical-solution-of-steady-water-wave-problems.pdf. This is the method spec used below.
- **Rienecker, M. M. & Fenton, J. D. (1981).** A Fourier approximation method for steady water waves. *J. Fluid Mech.* 104:119–137. This is the original Newton formulation. Cited through Fenton 1988 and the Cambridge Core abstract; the full text was not read this wake.
- **Cokelet, E. D. (1977).** Steep gravity waves in water of arbitrary uniform depth. *Phil. Trans. R. Soc. A* 286:183–230. Table A0 entry 6 is the deep-water reference case that Fenton 1988 reproduces in its Table 3.
- **Le Méhauté, Divoky & Lin (1968).** Shallow water waves: a comparison of theories and experiments. *Proc. 11th Coastal Eng. Conf.* 1:86–107. Fenton 1988 Table 2(b) uses their Fig. 9 wave (H/d = 0.548, H/(g τ²) = 7.369e-4, closed tank so c_S = 0; Fenton reports L ≈ 31 d with N = 10, M = 4 height steps).
- **raschii 2.0.0** (T. Landet), on PyPI. The license classifier is **Apache Software License (OSI approved)**, checked through the PyPI JSON API this wake, which settles the open license question from Note 237. It includes `FentonWave`, a stream-function implementation, so it can serve as an **independent fixture generator**.

## 3. The method (Fenton 1988, nondimensionalized by k, g)
Work in a frame moving with the wave, with x = 0 under the crest, y up and the origin at the mean water level. Then

`ψ(x,y) = -ū (d+y) + sqrt(g/k³) Σ_{j=1..N} B_j · sinh(jk(d+y))/cosh(jkd) · cos(jkx)`

satisfies Laplace's equation and the bed condition exactly.

**Unknowns (2N+10):** z1 = kd, z2 = kH, z3 = τ√(gk), z4 = c√(k/g), z5 = c_E√(k/g), z6 = c_S√(k/g), z7 = ū√(k/g), z8 = q√(k³/g), z9 = rk/g with r = R − gd, z10..z10+N = kη_m at the nodes kx_m = mπ/N (m = 0..N, crest to trough), and z_{N+11}..z_{2N+10} = B_1..B_N.

**Equations (2N+10):**
- f1: `kH − (H/d)·kd = 0`. In deep water this is the dummy `kd + 1 = 0`.
- f2: `kH − 2π(H/L) = 0` when the length is given, or `kH − (H/gτ²)(τ√(gk))² = 0` when the period is given.
- f3: `c√(k/g)·τ√(gk) − 2π = 0`.
- f4: `c_E + ū − c = 0`.
- f5: `c_S + ū − c − q/kd = 0`. Deep water drops the q/kd term.
- f6: the chosen current (c_E or c_S) equals its specified value.
- f7: mean level, `kη_0 + kη_N + 2 Σ_{m=1..N-1} kη_m = 0`. This is a trapezoidal sum, exact for the N-term Fourier interpolant.
- f8: `kη_0 − kη_N − kH = 0`.
- f_{m+9}, m = 0..N (kinematic condition, the surface is the streamline ψ = −Q): `−q − kη_m ū + Σ_j B_j · sinh(j(kd+kη_m))/cosh(jkd) · cos(jmπ/N) = 0`.
- f_{N+10+m}, m = 0..N (dynamic condition, Bernoulli): `½[(−ū + Σ j B_j cosh(j(kd+kη_m))/cosh(jkd) cos(jmπ/N))² + (Σ j B_j sinh(j(kd+kη_m))/cosh(jkd) sin(jmπ/N))²] + kη_m − rk/g = 0`.

**Solver.** Newton's method with a forward-difference Jacobian, step δ_j = z_j/100 if z_j > 1e-4, otherwise 1e-5. One linear solve of size (2N+10)² per iteration. Convergence test: Σ|Δz| < 1e-3 on intermediate height steps and 1e-6 on the last step.

**Starting guess.** Linear theory (Fenton 1988 Table 1), with kd from **Eckart (1952)** `α = 4π²d/(gτ²)`, `kd ≈ α·coth(α)^½` (within 5%), refined by one Newton step to within 0.05%.

**Height stepping.** Fenton 1988 found that for high or long waves linear theory is too poor a start and Newton fails. The fix is M height steps H/M, 2H/M, ..., H, each started from a linear extrapolation of the previous two solutions. Deep water needed M = 1; the H/d = 0.548, L/d ≈ 31 case needed M = 4. Five iterations per step gave six-figure accuracy. Close to the highest wave Newton oscillates without diverging.

**Post-processing (Fenton 1988 "point" subroutine).** In the physical frame X = x + ct:
- `U√(k/g) = c√(k/g) − ū√(k/g) + Σ j B_j cosh(jk(d+y))/cosh(jkd) cos(jk(X−ct))`
- `V√(k/g) = Σ j B_j sinh(jk(d+y))/cosh(jkd) sin(jk(X−ct))`
- `p/(ρg/k) = rk/g − kY − ½[(U−c)² + V²](k/g)`
- The elevation η comes from the cosine interpolant through the kη_m: `Y_j = (2/N) Σ''_m kη_m cos(jmπ/N)` (end terms halved), `kη = Σ'_j Y_j cos(jk(X−ct))`.
- Integral quantities (Cokelet 1977 formulas): I, T, V, ⟨u_b²⟩, S_xx and F. The mean square of the bed velocity, ⟨u_b²⟩, should be about 0 in deep water, so it works as a built-in accuracy residual.

**Overflow (Fenton 1988 p. 362).** cosh(jkd) overflows for N = 10 once L < d/2, so the paper switches to a "deep" option with `[exp(jkη)]`. **For us:** use the overflow-safe ratio `sinh(j(kd+kη))/cosh(jkd) = e^{jkη}·(1 − e^{−2j(kd+kη)})/(1 + e^{−2jkd})`, and the matching cosh ratio. This is the same idea as Slice 60's scaled `as_ij` weights. f32 and f64 then never overflow at any kd, so a separate deep branch is not needed for safety. Keep `deep` only as the infinite-depth limit, for which kd is not defined.

## 4. Fixture probe this wake (`vault/prototypes/cycle244_raschii_fenton_probe.py`, raschii 2.0.0 in a throwaway venv at `/tmp/rv_probe`)
Measured output:

| Case | Quantity | raschii FentonWave | Fenton 1988 Table 3 |
|---|---|---|---|
| deep (d = 50 L), H/L = 0.09762055, N = 10 and 20 | kH | 0.613368 | 0.613368 |
| | c√(k/g) | 1.048132 | 1.048133 |
| | τ√(gk) | 5.994648 | 5.994646 |
| | kη crest / trough | 0.3611 / −0.2523 | .3611 / −.2523 |

Shallow sweep (H/d = 0.548, length given), raschii only. Its current convention is not yet confirmed (Slot 1):

| L/d | N | c/√(gd) | crest − d | trough − d |
|---|---|---|---|---|
| 10 | 20 / 30 | 1.029704 / 1.029704 | 0.40902 | −0.13898 |
| 20 | 20 / 30 | 1.120587 / 1.120588 | 0.46645 | −0.08155 |
| 31 | 20 / 30 | 1.157768 / 1.157757 | 0.49289 | −0.05511 |

Conclusions:
1. Fenton 1988 Table 3 (and through it Cokelet 1977) is an **external fixture** that raschii reproduces to 6 figures. The build can therefore assert against **both** the published table (paper precision, about 1e-6) and raschii (machine precision, after matching conventions).
2. The long-wave case needs N ≈ 20–30. At L/d = 31, N = 20 vs 30 already differ by 1e-5 in c. The gates must state N, and the shallow gates should use N ≥ 24.

## 5. Proposed module and API (draft; frozen in Slot 2)
Host: **extend the existing Cartograph widget `universal-steep-waves-nim` to v1.1.0** rather than create a sibling. The model belongs with Stokes-5 and Gerstner, shares `steepValidity` and the Newton dispersion helpers, and marine.nim already imports it. A version bump keeps one import. (Slot 1 decides whether `cartograph` supports an in-place version bump for a checked-in widget, or whether this has to be `universal-stream-function-waves-nim`.)

```nim
type
  SfDepth* = enum sfFinite, sfDeep
  SfSpec* = enum sfLength, sfPeriod
  SfCurrent* = enum sfEulerian, sfStokes      # c_E or c_S specified
  StreamFnWave*[T: SomeFloat] = object
    n*: int                         # Fourier terms N
    depthKind*: SfDepth
    H*, d*, L*, T*, k*, c*, cE*, cS*, ubar*, q*, R*, g*: T
    eta*: seq[T]                    # kη_m, m = 0..N (crest -> trough)
    B*: seq[T]                      # B_1..B_N
    Y*: seq[T]                      # cosine coefficients of kη (derived)
    iterations*: int; residual*: T  # max |f_i| at convergence
  SfStatus* = enum sfOk, sfNoConvergence, sfBeyondBreaking, sfBadInput

func solveStreamFunction*[T](H, d, lengthOrPeriod: T; spec: SfSpec;
    current: SfCurrent = sfEulerian; currentValue: T = 0; n = 20;
    heightSteps = 0 #[0 = auto]#; g: T = 9.80665): (StreamFnWave[T], SfStatus)
func sfEta*[T](w; x, t: T): T
func sfEtaSlope*[T](w; x, t: T): T
func sfVel*[T](w; x, z, t: T): tuple[u, v: T]
func sfAccel*[T](w; x, z, t: T): tuple[ax, ay: T]    # analytic local + convective
func sfPressureDyn*[T](w; x, z, t, rho: T): T
func sfIntegrals*[T](w): tuple[I, KE, PE, ub2, Sxx, F: T]
```

- **Internal precision.** Always solve in float64, even for `StreamFnWave[float32]`, then cast the converged solution. A dense (2N+10)² numerical Jacobian in f32 with δ = z/100 is not reliable. Evaluation runs in T, so f32 users keep fast evaluation.
- **Linear solver.** Dense LU with partial pivoting, n ≤ 2·64+10. The Cartograph search (§7) found **no** dense LU widget, only a private 4×4 Gaussian elimination inside rheology3d, so this is an **extraction candidate `universal-dense-lu-nim`** (generic, with tests against Hilbert or random well-conditioned systems and singular detection).
- **Auto height steps:** `M = max(1, ceil(4·(H/H_max(kd))·(1 + 1/kd)))`, a heuristic to tune in Slot 1, with retry on nonconvergence by doubling M up to 64. This follows the paper's advice to add more height steps.
- **Breaking guard.** Use the Williams/Miche-type `H/L <= 0.142·tanh(kd)` from the existing `steepValidity` as a soft bound. Beyond it, return `sfBeyondBreaking` unless `allowOutOfRange`. At about 0.9·limit, accept `residual < 1e-8` but report it.

**Engine integration.** Add `swStreamFunction` to `SteepWaveKind` and `setStreamFunctionWave(sys, H, T or L, depth, dir, n=20, ...)` to `MarineSystem`. Route it through the same `evalSeaSurface`/`evalSeaKinematics` switch, so FK panels, Morison, mooring sampling and `world.step()` use it with no other call-site change. `swNone` keeps the bit-identical fast path.

**Snapshot.** Extend the `WAVE` chunk payload by kind. The open question for Slot 2 is whether to serialize the solved `B_j`/`η_m` vectors (bit-exact, about 16(N+1) bytes in f64) or re-solve on load. Re-solving is deterministic for the same binary but couples snapshot parity to the solver's float path. Lean towards **serialize the solution** plus a format byte, reject `n > SnapshotLimits.maxSfTerms` (64), and keep legacy Stokes-5/Gerstner WAVE payloads loading unchanged.

## 6. Draft gate plan (S62-x, refined in Slot 1–2)
- **S62-1 External, published:** the Fenton 1988 Table 3 / Cokelet A0#6 deep case (H/L = 0.09762055) gives kH, τ√(gk), c√(k/g), q√(k³/g) = 0.043984, rk/g = 0.549291, kη_0..kη_10 (4 dp), B_1..B_5 and the integrals I, T, V, S_xx, F, each within table precision (half a unit in the last printed digit, f64).
- **S62-2 External, independent code:** raschii FentonWave, with conventions matched, at about 8 cases over `kd ∈ {0.2, 0.3, 0.63, 1.5, 3, 10}` and `H/H_max ∈ {0.2, 0.5, 0.8}`. c, crest/trough, u and p at 5 depths: relative error ≤ 1e-8 in f64 and ≤ 1e-4 in f32 for the same N.
- **S62-3 Limits:** (a) as H → 0, c → linear dispersion with error O(H²) (observed order ≥ 1.9). (b) For kd ∈ [0.8, 3] and ε ≤ 0.05, it agrees with the Slice 60 Stokes-5 to O(ε⁶)-scale (relative η, u error ≤ 1e-6). (c) Le Méhauté Fig. 9 case, period given with c_S = 0: L/d ≈ 31, where Fenton reports "31 times as long". Gate it loosely at ±1 and record the actual value.
- **S62-4 Residuals off the nodes:** kinematic and dynamic BC residuals at 512 points between the nodes are ≤ 10·|B_N|-scale. Laplace FD order ≥ 1.8. w = 0 on the bed (exact). Mean η ≈ 0 to 1e-12.
- **S62-5 Spectral convergence:** |B_j| decays, and the c error vs N roughly halves in log per +4 terms for moderate waves. Report the observed rate.
- **S62-6 End-to-end `world.step()`:** a shallow-water floating box (kd ≈ 0.4, H/d = 0.4) heaves and surges finite and periodic over 20 T. FK wrench vs Stokes-5 at kd = 1.5, ε = 0.01 (≤ 2%). Morison tracer drift matches the stream-function mass-transport velocity c_S as computed (within 30%), and serial equals `stepParallel` at T1/T4/T8. Run it in f32 and f64.
- **S62-7 Snapshot:** a WAVE chunk with `swStreamFunction` continues bit-identically for 200 steps. Legacy WAVE (Stokes-5/Gerstner) and v1 files still load.
- **S62-8 Adversarial sweep:** kd ∈ [0.1, 30], H/H_max ∈ [0.001, 0.95], N ∈ {6, 12, 24, 48}, both period and length input, c_E and c_S currents including a ±0.5√(gH) current, H = 0, and degenerate directions. Zero NaN/Inf. Nonconvergence returns `sfNoConvergence` and never a silent half-solution.
- **Benchmark:** solve time per wave (N = 12/24/48) and evaluation throughput (ms per 1e6) next to Stokes-5 and Gerstner in `steep_waves_eval`.
- **Example:** `examples/shoaling_stream_function.nim`, the same period at kd = 3, 1, 0.4 and 0.25, printing crest/trough asymmetry and c (and whether it converged).

## 7. Cartograph search (this wake)
Searched all 56 `.cartograph/library/**/widget.json` for `fourier|stream function|LU decomposition|gaussian elimination|linear solve|newton|spectral`. Hits:
- `universal-steep-waves-nim`: the **host** (Stokes-5/Gerstner, Newton dispersion, `steepValidity`). It becomes v1.1 with the stream-function solver, or a sibling if a bump isn't supported.
- `universal-marine-hydro3d-nim`: consumer only (Airy, FK panels).
- `universal-spectral-psd-nim`: has spectral/Welch code. The N ≤ 64 cosine transform for Y_j is a direct O(N²) sum, so reusing it would add a dependency for no gain. Not reused.
- `universal-vehicle-tire3d-nim`, `universal-view-factor3d-nim` and `universal-marine-propulsion3d-nim`: keyword hits only (Newton in other contexts).
- **No dense linear solver widget exists.** `cg/universal_rheology3d_nim` has a private nBins ≤ 4 Gaussian elimination. Candidate extraction: **`universal-dense-lu-nim`**.
- `.cartograph/departments/` holds only `woodworking`, so no matching department.

## 8. Side result: Slice 59 serial vs parallel ratio recorded
The clean serial baseline that Note 236 left running finished: `build/s59_exp/serial_clean.out` ends with `run_tests: wall 4693.9 s, files 60, [OK] 887, failures 0` (exit 0, start 2026-12-27 21:32:44 EST, end 22:50:58 EST). The first ~30 s overlapped `verify_pkg`. The Slice 59 parallel default ran the **same 60 files / 887 [OK]** in 473.4 s, so it is **9.9× faster** (4693.9 / 473.4). This closes follow-up (a) in OPEN_QUESTIONS item 0.

## 9. Next (Cycle 245, Slot 1)
- Prototype `vault/prototypes/cycle245_streamfn.nim`: f64 Newton + dense LU + height stepping. Reproduce S62-1 (Table 3) and three raschii cases, and pin down raschii's current/frame convention.
- Measure iterations, M needed and solve time at N = 12/24/48. Tune auto-M.
- Check whether `cartograph` allows a v1.1.0 update of `universal-steep-waves-nim`, and sketch `universal-dense-lu-nim`.
