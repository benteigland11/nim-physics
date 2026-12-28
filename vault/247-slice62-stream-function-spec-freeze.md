# 247 — Slice 62 Spec Freeze: Fourier Stream-Function Waves (Spurious Multi-Crest Branch Found)

**Cycle 246 · Slot 2 · Even Creative Physics Track (Build Slice 62, build wake = Cycle 247)**

Inputs: Note 245 (method), Note 246 (prototype). Probes this wake: `vault/prototypes/cycle246_probe.nim`, `cycle246_branch_diag.nim` and `cycle246_raschii_ld50.py`. They reuse the solver part of `cycle245_streamfn.nim`, cut at `when isMainModule` into a temporary `cycle245_lib.nim` that is not committed. Every number below comes from these runs.

## 1. The L/d = 50 discrepancy: two solution branches
H/d = 0.3, L/d = 50, c_E = 0.

| Run | c (m/s, d = 1, g = 9.81) | u_q | w_q | B_N |
|---|---|---|---|---|
| prototype N = 32, M = 4 | 3.233980474642 | −0.143536602 | −0.059121917 | 1.8e-8 |
| raschii N = 32 | 3.233980487386 | −0.143538180 | −0.059120913 | — |
| raschii N = 48 | 3.234089625893 | −0.153412614 | −0.052761164 | — |
| raschii N = 64 | 3.234089628897 | −0.153412622 | −0.052761174 | — |
| prototype N = 32, M = 8 | 3.446829405414 | −0.079107724 | 0.000066282 | −8.7e-9 |
| prototype N = 48, M = 8 | 3.446829110234 | −0.079107703 | 0.000065440 | 1.7e-11 |
| prototype N = 64, M = 8 | 3.446829110909 | −0.079107703 | 0.000065442 | −3.8e-14 |

Diagnosis from `cycle246_branch_diag`:
- **Low branch** (prototype M = 4, and raschii at N = 32/48/64): c/√(gd) = 1.0325. B_1..B_6 = 5.3e-4, −4.8e-4, **1.35e-2**, 3.7e-4, −2.9e-4, 3.7e-3, so B_3 dominates. The surface is **not monotone** from crest to trough: η/d samples are 0.2272 −0.0204 −0.0701 −0.0719 −0.0488 **0.1713** 0.0343 −0.0659 −0.0728. That is a **spurious multi-crest solution**, essentially a third-harmonic wave aliased into the L = 50 d period.
- **High branch** (M = 8): c/√(gd) = 1.100488, trough −0.02637 d, B_j decaying monotonically (1.7e-2, 7.9e-3, 4.5e-3, ...). It is single-crested with a flat cnoidal-like trough. It is N-converged: N = 48 vs 64 agree to 2e-10 in c, and η is monotone at N = 48.

**Conclusion.** The physical wave is the high branch. raschii 2.0.0's default output for this case is the spurious branch, so raschii is not a valid fixture for very long waves. The fix for the solver is a **single-crest guard** (§3).

## 2. Auto-M sweep (48 cases, length given, c_E = 0)
L/d ∈ {1.5, 3, 6, 10, 20, 31, 50, 63} × H/H_lim ∈ {0.1, 0.3, 0.5, 0.7, 0.8, 0.9}, with H_lim = min(0.142·tanh(kd)·L, 0.78 d). N = 16 for L/d ≤ 3, 24 for L/d ≤ 20, 32 above. Starting M₀ = clamp(⌈(H/d)(L/d)/4⌉, 1, 16), doubling to 64 on failure.
- **47/48 converged** to max |f| ≤ 1e-10.
- **1 failure:** L/d = 10, H/d = 0.702 (0.9·H_lim). It did not converge even at M = 64 (186 iterations). This is near the highest wave, where Fenton 1988 p. 362 reports the same oscillation.
- Retries were needed at kd = 4.19 and 2.09 with frac 0.9 (M 1→2), kd = 1.05 with frac 0.8 (→2) and frac 0.9 (→16), and kd = 0.126 with frac ≥ 0.5 (M₀ doubled once).
- **Truncation:** |B_N/B_1| reached 1.6e-4 at L/d = 50 with frac 0.1 (N = 32), and 1.1e-3–7.8e-3 at L/d = 63 with frac ≥ 0.7 (N = 32). **N = 32 is too small above L/d ≈ 40**, which is consistent with §1, where N = 48 was needed.
- The sweep did not apply the single-crest check, so some long-wave "successes" may be on the spurious branch. The build must re-run it with the guard on.

## 3. Frozen API (`cg/universal_steep_waves_nim` → **v1.1.0**, `checkin --bump minor --no-publish`)
**Cartograph rule (checked this wake with `cartograph notes --language nim --domain universal`):** "Widgets cannot depend on other widgets — they must be fully self-contained." So the dense LU is a **private** proc inside `steep_waves_lib.nim`. **No `universal-dense-lu-nim` this slice:** it would have no consumer, and `src/` must not keep a second copy. The rheology3d widget's private 4×4 elimination stays as it is (allowed by the rule above). Recorded honestly as an in-widget helper, not as reuse.

```nim
type
  SfInput* = enum sfiLength, sfiPeriod
  SfCurrentKind* = enum sfcEulerian, sfcStokes
  SfStatus* = enum sfOk, sfNoConvergence, sfMultiCrest, sfBadInput
  StreamFnWave*[T: SomeFloat] = object
    n*: int
    height*, depth*, wavelength*, period*, k*, c*: T   # dimensional, depth > 0 (finite only in v1.1)
    uEulerian*, uStokes*, ubar*, q*, bernoulliR*, g*: T # dimensional
    keta*: seq[T]        # k*eta_m, m = 0..n, crest -> trough (solution)
    b*: seq[T]           # B_1..B_n (dimensionless, Fenton 1988)
    y*: seq[T]           # cosine coefficients Y_0..Y_n of k*eta (derived; rebuilt on load)
    iterations*, heightSteps*: int
    residual*, truncationRatio*: T   # max|f_i|; |B_n/B_1|

func solveStreamFunction*[T: SomeFloat](height, depth, lengthOrPeriod: T; input: SfInput;
    currentKind = sfcEulerian; uCurrent: T = T(0); n = 0 #[0 = auto]#; heightSteps = 0 #[0 = auto]#;
    g: T = T(9.81); tol = 1e-12; maxIter = 60): tuple[wave: StreamFnWave[T], status: SfStatus]
func streamFnFromSolution*[T](...all solution fields...): StreamFnWave[T]   # snapshot rebuild, recomputes y
func sfEta*[T](w: StreamFnWave[T]; x, t: T): T          # elevation above the bed (same convention as stokesEta)
func sfEtaSlope*[T](w; x, t: T): T
func sfVel*[T](w; x, z, t: T): tuple[u, v: T]           # z above the bed, earth frame, includes uEulerian
func sfAccel*[T](w; x, z, t: T): tuple[ax, ay: T]       # local Eulerian du/dt = -c du/dx (same as stokesAccel)
func sfPressureDyn*[T](w; x, z, t, rho: T): T           # p - rho*g*(depth - z), from Fenton 1988 "point" Bernoulli
func sfIntegrals*[T](w): tuple[impulse, kinetic, potential, bedVelSq, sxx, power: T]   # Cokelet 1977 via Fenton 1988
```

**Solver rules (all frozen):**
1. Always solve in **float64** and cast to T at the end.
2. Unknowns, equations and the Eckart+1-Newton period start are exactly as in Note 245 §3. Finite depth only. Deep water is covered by the overflow-safe ratios (`e^{jkη}(1−e^{−2j(kd+kη)})/(1+e^{−2jkd})`), valid at any kd up to 30.
3. Forward-difference Jacobian with **δ = 1e-7·max(|z|, 1e-3)**. Dense LU with partial pivoting. Precompute cos/sin(jmπ/N) tables, and build e^{jkη} by recurrence (Note 246 §4 optimizations 1–2).
4. **Auto N:** `n = clamp(roundUpTo8(16 + 0.8·max(0, L/d − 3)), 16, 64)`. For period input, L is estimated from Eckart. Examples: L/d = 10 → 24, 31 → 40, 50 → 56, 63 → 64. Then `truncationRatio = |B_n/B_1|` is reported, never asserted inside the solver.
5. **Auto M:** `M₀ = clamp(⌈(H/d)(L/d)/4⌉, 1, 16)`. On a Newton failure *or* a multi-crest result, retry with 2M, up to 64.
6. **Single-crest guard:** after convergence, require kη_m to be non-increasing from crest to trough within 1e-9·kH, and |B_1| = max_j |B_j|. If either fails after the retries, return `sfMultiCrest` with the last iterate. Never return a multi-crest solution as `sfOk`.
7. **Status:** `sfBadInput` for non-finite input, H < 0, d ≤ 0, L or T ≤ 0, or n outside 4..64. H = 0 returns `sfOk` with the linear wave (B = 0, c from linear dispersion).

**Engine (`fields/marine.nim`):** add `swStreamFunction` (ord 3) to `SteepWaveKind` and a `streamFn*: StreamFnWave[T]` field to `SteepWave[T]`. New proc `setStreamFunctionWave*(sys, height, period; dirX, dirZ, phase, depth = -1, currentKind, uCurrent, n = 0, allowOutOfRange = false)` raises `ValueError` on any non-`sfOk` status. Unless `allowOutOfRange` is set, it also raises above 0.85·H_lim (`steepValidity` Miche bound, plus H ≤ 0.78 d). Add `of swStreamFunction:` branches in `evalSeaSurface` and `evalSeaKinematics` that mirror the Stokes-5 branch exactly (s = dirX·x + dirZ·z + phase/k, `zBed`, air cutoff `epsAir`). `swNone`, Stokes-5 and Gerstner paths stay byte-identical.

**Snapshot (`WAVE`, mask bit 4, rank 13, unchanged):** kind 3 writes the existing 14 fixed fields in the same order: dir, phase, H, T, L, k, c, depth, g, yBar slot = ubar, curKind (0/1 = sfcEulerian/sfcStokes), uCurrent. It then **appends** `u32 n`, the floats q, R and uStokes, n+1 kη values, and n B values. The decoder reads the append only when kind = 3, rejects n outside 4..`SnapshotLimits.maxStreamFnTerms` (new, default 64) with `seLimitExceeded` (or the existing over-limit error name), rejects non-finite values with `seInconsistentState`, and rebuilds via `streamFnFromSolution` with no re-solve, so the result is bit-exact. Legacy kind 0/1/2 payloads parse unchanged. Restoring kind 3 into an older build is out of scope (fail-loud on the unknown enum is the existing behaviour).

## 4. Frozen gates (`tests/test_slice62_stream_function_waves.nim`; f64 unless noted, f32 where stated)
- **S62-1 Fenton 1988 Table 3** (deep, Cokelet A0#6): finite d = 50 L with H/L = 0.09762055, N = 10. kH, τ√(gk), c√(k/g), q√(k³/g), R (6 dp, |err| ≤ 5e-7). kη_0..10 to 4 dp (≤ 5e-5). B_1..B_6 to 6 dp (≤ 5e-7). Integrals I, T, V, S_xx, F against Table 3 (relative ≤ 5e-4, the printed precision). ⟨u_b²⟩ ≤ 1e-8 in absolute value. Also f32 output: c within 1e-6 relative.
- **S62-2 raschii** (c_E = 0; only the 7 cases with L/d ≤ 31 from Note 246 §3, where raschii is single-crested): c, crest, trough, u_mid, u_q and w_q within **2e-7 relative or 2e-9 absolute**. Fixture values are copied from Note 246 into the test as constants with an attribution comment (raschii 2.0.0, Apache-2.0).
- **S62-3 Limits:** (a) H → 0 (ε = 0.02, 0.01, 0.005 at kd ∈ {0.5, 1.5, 4}): c → linear with observed order ≥ 1.9. (b) Agreement with Slice 60 Stokes-5 at kd ∈ {1.0, 1.5, 3.0} and ε = 0.02: η, u and c relative ≤ 1e-6. (c) Le Méhauté Fig. 9 (period input, c_S = 0): N = 10, M = 4 gives |L/d − 31| < 0.5 (measured 31.2020). N = 24 vs 32 differ ≤ 1e-4 in L/d (measured 31.1568 vs 31.1569).
- **S62-4 Branch guard:** L/d = 50, H/d = 0.3 with auto N and M gives c/√(gd) = 1.100488 ± 1e-5, a monotone η and `sfOk`. Forcing n = 32 and heightSteps = 4 with no retries (a test-only flag `allowRetry = false`) returns `sfMultiCrest` and **must not** report `sfOk`.
- **S62-5 Residuals between nodes:** at 512 points, the kinematic and dynamic BC residuals are ≤ 1e-6 for N-converged cases (`truncationRatio` < 1e-8). The FD Laplacian of ψ has order ≥ 1.8. Bed w = 0 exactly. The mean of η over a period equals d to 1e-12.
- **S62-6 End-to-end `world.step()`** (f32 and f64): (a) a shallow floating box (d = 4 m, T = 9 s, H = 1.2 m, about L/d ≈ 14) runs 20 T with finite, periodic heave and surge, and heave amplitude within 25% of the free-surface amplitude ratio at the box (a sanity band; the measured value is recorded). (b) At kd = 1.5 and ε = 0.01, the FK wrench is within 2% of Stokes-5. (c) A neutrally buoyant Morison tracer at mid-depth drifts within 30% of the theory Stokes drift (u_S from c_S − c_E). (d) Serial equals `stepParallel` T1/T4/T8, hash-identical.
- **S62-7 Snapshot:** a kind-3 WAVE save → restore → 200 steps is bit-identical to the uninterrupted run (f32 and f64). n = 65 and NaN are rejected. Legacy kind 1 and 2 payloads and v1 files still load. `tests/test_slice57_snapshot_subsystems.nim` is unchanged.
- **S62-8 Adversarial sweep:** the 48 cases from §2, plus N ∈ {8, 16, 48}, period input, a c_E = ±0.3√(gH) current, c_S = 0, H = 0, T = 1e4 s and kd = 30. Zero NaN/Inf. Every result is `sfOk` with a monotone η, or an explicit `sfNoConvergence`/`sfMultiCrest`. At least 46/48 of the §2 cases are `sfOk`. Allowed non-`sfOk`: frac = 0.9 cases only.
- **Benchmark** (`benchmarks/bench_suite.nim`, `steep_waves_eval`): add stream-function solve time (N = 16/32/56) and evaluation throughput per 1e6 points, f32 and f64.
- **Example:** `examples/shoaling_stream_function.nim`, with T = 8 s at d = 50, 10, 4 and 2 m and H = 1 m. It prints L/d, c, crest/trough asymmetry and status, and exits 0 (`nimble examples` picks it up).
- **Ledger/expected:** add a `tests/expected_ok.tsv` row for the new file. Update the slice39 Gate 4 ledger only if a new src/ import is added (none expected, since marine.nim already imports steep_waves_lib).
- **Gates to run:** `nimble test` (parallel), `nimble examples`, `nimble verify_pkg`, and `cartograph validate cg/universal_steep_waves_nim` before `checkin --bump minor --no-publish`.

## 5. Risks for the build wake
- The solver is O(N⁴)-ish. N = 56 auto at L/d = 50 is about 200–660 ms per solve (Note 246 and §1: N = 48 took 203 ms, N = 64 took 663 ms), which is fine for setup but not for tests that solve hundreds of times. Keep the S62-8 sweep at N ≤ 32 except for the L/d ≥ 40 rows.
- The widget tests are separate from the engine tests. The widget test must stay quick (only S62-1, S62-3a and S62-4).
