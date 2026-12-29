# 262 — Slice 66 Probe Wake: BFECC vs MacCormack, MIC(0) Preconditioner, Ghia Re = 100 Cavity

**Cycle 261 (Slot 1 — Research wake, Build Slice 66, Even Creative Track).** These three probes follow up OQ-S66-1/2/3 from Note 261. All numbers were measured on the box this wake (release builds, f64 unless noted).

## 1. BFECC vs MacCormack and the time-error question (OQ-S66-1)
Probe: `vault/prototypes/cycle261_bfecc_probe.nim`. Use `-d:bfecc` and `-d:cflStr=…`. Setup: 3D periodic Taylor–Green, ν = 0.05, t = 1, exact KE rate 0.2. The table shows the relative error of the KE decay rate.

| advection | CFL | n = 16 | n = 32 | n = 64 |
|---|---|---|---|---|
| MacCormack | 0.5 | 0.397 | 0.214 | 0.110 |
| MacCormack | 0.25 | 0.193 | 0.107 | 0.0553 |
| BFECC (Kim et al. 2005) | 0.5 | 0.439 | 0.220 | 0.111 |
| BFECC | 0.25 | 0.218 | 0.110 | 0.0558 |

**Finding.** The error is proportional to dt. It halves when CFL halves at fixed n, and halves when n doubles at fixed CFL (dt = CFL·h). BFECC matches MacCormack to within about 10 % and costs one more advection pass. So the residual error is **first order in time and not from the advection stencil**. This is consistent with the first-order Chorin/Stam operator splitting: advect, viscosity, then project, with explicit viscosity applied to a non-projected field. **Decision for the build:** use MacCormack (cheaper than BFECC) with the Selle clamp. Make the TG gate CFL-aware. At CFL 0.25 and n = 64 the rel. error is 0.055, which supports a gate of ≤ 0.08 there. Record a second-order time scheme (for example a BDF2 or Crank–Nicolson viscous step, or a pressure-increment projection) as a later option (OQ-S66-5). It is not in scope for Slice 66.

## 2. CG vs MIC(0)-PCG on the closed-box Poisson (OQ-S66-2)
Probe: `vault/prototypes/cycle261_mic0_probe.nim`. Setup: all-Neumann n³ box, random mean-free RHS, relative tolerance 1e-8 (f64) / 1e-5 (f32). MIC(0) follows the construction in Bridson's *Fluid Simulation for Computer Graphics* (τ = 0.97, σ = 0.25). **Caveat:** this probe uses the interior-cell value 2 for the off-diagonal products in the τ term and does not zero them at the boundary, so it is a slight approximation of the textbook boundary handling.

| case | CG iters / ms | MIC(0)-PCG iters / ms | true rel residual |
|---|---|---|---|
| f64 32³ | 185 / 76 | 111 / 84 | ≈ 9e-9 |
| f64 64³ | 361 / 1,100 | 223 / 1,395 | ≈ 9e-9 |
| f64 128³ | 709 / 22,531 | 425 / 27,527 | ≈ 1e-8 |
| f32 64³ | 261 / 939 | 164 / 1,111 | ≈ 1e-5 |

**Finding.** MIC(0) cuts iterations by only about 1.65×, and iterations still double when n doubles. It is **slower in wall time** in this serial, allocating probe, because the two triangular sweeps are sequential and cost more than the iterations they save. Iterations scaling as O(n) means the cost per solve grows as O(n⁴) in 3D. **Decision:** the Slice 66 build ships matrix-free CG with an order-fixed reduction (deterministic and parallel-friendly), warm-started from the previous pressure, at a capped resolution (≤ 64³ in tests). A geometric multigrid V-cycle preconditioner (McAdams, Sifakis & Teran 2010) is the scaling path (OQ-S66-6). MIC(0) is not adopted. The warm-start benefit should be measured in the build test, since the cavity probe below already warm-starts.

## 3. Quasi-2D lid-driven cavity vs Ghia, Ghia & Shin 1982, Re = 100 (OQ-S66-3)
Probe: `vault/prototypes/cycle261_ghia_cavity_probe.nim`. This is a 2D MAC slice of the planned 3D layer (w ≡ 0, equivalent to periodic z). Setup: U = 1, L = 1, ν = 0.01, no-slip ghost cells, moving-lid ghost u_g = 2U − u, RK2-backtrace advection, explicit viscosity, Neumann CG projection warm-started from the last pressure, dt = min(0.5h, 0.2h²/ν), run to t = 40 (40 lid-transit times). Reference: the Ghia Table I/II values transcribed in PySPH `ghia_cavity_data.py` (15 u points on x = 0.5 and 15 v points on y = 0.5, endpoints excluded).

| grid | advection | u-line RMS / max err | v-line RMS / max err | u_min (y) | max \|div\|·h | max CG it | wall |
|---|---|---|---|---|---|---|---|
| 32² | semi-Lag | 0.0099 / 0.0232 | 0.0081 / 0.0222 | −0.1948 (0.484) | 9.9e-12 | 138 | 1.7 s |
| 32² | MacCormack | 0.0032 / 0.0070 | 0.0022 / 0.0036 | −0.2057 (0.453) | 7.9e-12 | 138 | 2.3 s |
| 64² | semi-Lag | 0.0053 / 0.0131 | 0.0033 / 0.0084 | −0.2033 (0.461) | 8.3e-12 | 276 | 31 s |
| 64² | MacCormack | 0.0019 / 0.0038 | 0.0037 / 0.0064 | −0.2117 (0.461) | 6.4e-12 | 276 | 40 s |

Ghia: u_min = −0.21090 at y = 0.4531.

**Findings.**
- MacCormack at 32² is already within 0.007 of every Ghia u point, and semi-Lagrangian is about 3× worse (planted-control ordering confirmed).
- At 64² the u error drops to 0.0038 max. The v-line RMS is slightly worse than at 32² (0.0037 vs 0.0022), so v convergence is not monotone here. Possible causes are the frozen-field backtrace near the lid corners or the v-line sampling on the staggered grid. Investigate before freezing the v tolerance (OQ-S66-7).
- **Probe defect, disclosed:** the "dU/dt" steadiness metric printed 13–48 because it includes the ghost rows, which are rewritten every step. It is *not* a valid convergence measure, so steadiness is inferred only from t = 40 ≫ the usual 10–20 transit times. The build test must measure steadiness on interior faces only.
- **Scaling:** 64² takes 31–40 s for 8,192 steps, because the step is bounded by the viscous limit 0.2h²/ν and the probe copies `seq`s each step. Use a viscous-implicit (backward Euler CG) diffusion step in the build so dt follows only the CFL limit. That cuts 64² from 8,192 steps to 2,560. Gate candidate: run 32² MacCormack in the default suite with u max error ≤ 0.012 and v max error ≤ 0.008 (about 1.7–2.2× the measured margin); make 64² an opt-in long test.

## Updated draft gates (refines Note 261)
- S66-2 TG: MacCormack, n = 64, CFL 0.25, rel. err ≤ 0.08. Planted control: semi-Lag error > 2× MacCormack.
- S66-3 Ghia Re = 100, 32², MacCormack: u max err ≤ 0.012, v max err ≤ 0.008, u_min within 0.01 of −0.21090. Steadiness measured on interior faces.
- S66-x Poisson: CG true residual ≤ 1e-8 (f64) / 1e-5 (f32); warm start must not increase iterations; reductions order-fixed so serial == parallel hash.

## Cartograph
- Re-checked: still no grid/Poisson/advection widget among the 52 universal widgets. The planned `universal-mac-grid-poisson3d-nim` scope narrows to a matrix-free 7-point Laplacian with Neumann/Dirichlet/periodic masks, CG with order-fixed reductions and warm start, and div/grad on staggered faces. MIC(0) is left out for the reason above.
