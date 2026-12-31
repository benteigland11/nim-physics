# Note 319 — Cycle 317 (Slot 1): Slice 80 probes, Even Creative Track — unresolved CFD-DEM

Probe: `vault/prototypes/cycle317_slice80_cfd_dem_probe.nim` (standalone, `nim c -d:release --path:. `), imports `cg/universal_fluid_coupling3d_nim`. All numbers below are from its run on this box (output copied at the end).

## P1 — single grain, frozen-coefficient semi-implicit Schiller–Naumann drag (OQ-S80-2 input)
Glass (2500 kg/m³) in water (μ = 1e−3 Pa·s), d = 0.05 / 0.2 / 1 mm (τ_p = 0.35 / 5.6 / 139 ms), Δt from 1/60 to 1/5000 s.
- Steady state equals the Schiller–Naumann terminal velocity to ≤ 2.2e−12 relative at every Δt (it is the fixed point of the update).
- Transient overshoot appears only when Δt ≫ τ_p: 0.96 % (d 0.05 mm, Δt 1/60) and 7.0 % (d 0.2 mm, Δt 1/60), because β is frozen at the old slip while Re changes. Zero otherwise.
- Explicit drag diverges whenever Δt > ~2τ_p (d 0.05 mm at Δt ≥ 1/1000, d 0.2 mm at 1/60). Semi-implicit is required.
- Stokes vs Schiller–Naumann at Re_t = 0.099: 0.002044 vs 0.001983 m/s (3 % apart), so the Stokes gate must sit at Re ≲ 0.01 or compare against Schiller–Naumann.

## P2 — two-way exchange
**P2a, deposit = transpose of sampling.** 200 grains, 6³ cells, random fluid velocities and masses: total momentum residual 2.6e−17 (f64) and 2.1e−9 (f32) relative. Planted control (one weight × 1.001): 3.4e−13, four orders above the f64 floor, so a gate at ≤ 1e−14 (f64) catches it. For f32 the same control is below the noise; the planted-control gate should run in f64 only, or use a larger perturbation.
**P2b, who is implicit.** One grain against the fluid mass it samples, linear drag, one step:
- Grain-only implicit (fluid velocity frozen, then gets the opposite impulse) **reverses and amplifies the slip and creates energy** as soon as m_p/m_f is not small: sand/water at ε 0.4 (m_p/m_f ≈ 3.75) already gives slip ratio −1.38 and ΔKE > 0 at Δt β/m_p = 1; sand/air (m_p/m_f ≈ 260–3300) gives slip ratios down to −3267 and ΔKE up to +5.3e6 (units of the initial fluid KE).
- Pairwise exact implicit (`evalPorousRigidDarcyImpulse` from universal-fluid-coupling3d-nim v1.22.0, the Citardauq root of the linear + quadratic drag law with both masses implicit) keeps the slip ratio in (0, 1), always dissipates, and conserves momentum to ≤ 1.1e−16.
- **Decision for spec:** use the widget's pairwise-implicit impulse (reuse, no new code), with effective fluid mass = the trilinear-weighted fluid mass the grain samples, and the widget's `perBodyCount` count-scaling when several grains share cells (Jacobi). Its quadratic term is exactly Ergun/Forchheimer-shaped, so Gidaspow's Ergun branch maps onto (α_D, β_F) directly; Wen–Yu/Di Felice are linearised per step (β frozen), which P1 shows is accurate at steady state.
- Answer to OQ-S80-2: drag must be implicit in both phases; whether it is held per fluid step or applied per DEM substep stays open for cost, but per-step "grain-only" is ruled out.

## P3 — projection form and closure (OQ-S80-1)
1D column, 40 cells of 1 cm, packed bed ε = 0.45 over 16 cells (L = 0.16 m), glass beads d = 0.5 mm in water, fixed grains, superficial inflow U, open top. The bed pressure drop uses the model-A relation −ε dp/dz = f (first run omitted the 1/ε and under-read by a factor ε; corrected). W/A = 1294.9 Pa.
| projection | closure | ΔP / Ergun at 0.25–1 U_mf(WY) | U_mf (model) vs Ergun |
|---|---|---|---|
| constant coefficient (∇·u = 0) | Di Felice | 0.386–0.388 | +159.5 % |
| face-ε weighted (∇·(εu) = 0) | Di Felice | 0.840–0.848 | +19.6 % |
| constant coefficient | Gidaspow | 0.444–0.449 | +122.2 % |
| face-ε weighted | Gidaspow | 0.976 | +2.4 % |
- Face-ε projection holds max|∇·(εu)|/U at 2.0e−15. The constant-coefficient form gets the interstitial velocity wrong by 1/ε in the bed, and no closure fixes that. **Decision: face-ε weighted Poisson.**
- It needs no widget change: `cgSolveOp` solves (A + E)x with A the unit-weight Poisson; E x = Σ_faces (ε_f − 1)(x_c − x_n) over non-solid neighbours is symmetric, and A + E is SPD for ε_f > 0. Implement E as an `applyExtra` operator in `src/`.
- Di Felice reads 15 % low against Ergun in a packed bed (the analytic low-Re ratio 17.28 ε^−0.7 / (150(1−ε)) gives 0.83 here, matching). **Decision: default closure Gidaspow (Ergun for ε < 0.8, Wen–Yu above); Di Felice optional.** The remaining 2.4 % is from bed-edge faces where ε is averaged.
- Wen–Yu's U_mf (2.19 mm/s) is 82 % below the model's 4.0 mm/s at ε = 0.45. That is expected: the Wen–Yu constants imply a looser ε_mf, so the U_mf gate should compare against Ergun at the bed's measured ε (target ≤ 10 %), and report Wen–Yu only for information (this changes the target written in Note 318).

## OQ-S80-6 — determinism of grains
`stepGranularSubstep` is called from `stepPostSolveSubsystemsSubstep` (world.nim:7132/7139), which `step` and `stepParallel` share; granular systems run serially in both. Serial = parallel holds for grains by construction; the coupled fluid side must keep the existing Eulerian determinism gates. The 1/4/8-worker gate is still worth running end to end.

## Cartograph
- Reuse confirmed: `universal-fluid-coupling3d-nim` `evalPorousRigidDarcyImpulse` (pairwise implicit drag, momentum-exact), `universal-mac-grid-poisson3d-nim` `cgSolveOp` (face-ε operator via applyExtra).
- Extraction candidate unchanged: `universal-cfd-dem-closures-nim` (Schiller–Naumann, Di Felice, Gidaspow/Ergun/Wen–Yu β, Richardson–Zaki n, Wen–Yu U_mf, transposed trilinear deposit/sample, face-ε extra operator).

## New open questions
- **OQ-S80-7:** effective fluid mass for the pairwise impulse when a grain spans 8 cells and cells hold several grains: per-grain sampled mass with perBodyCount scaling vs a per-cell Jacobi pass. Probe momentum + monotonic slip on a dense random packing.
- **OQ-S80-8:** bed-edge ε averaging (2.4 % ΔP error): does ε smoothing (OQ-S80-3) reduce it or move it?
- **OQ-S80-9:** model A needs −V_p ∇p on each grain from the face-ε pressure; check the fluidized-bed force balance closes with it (ΔP = W/A within 5 %).

## Sources
As Note 318, plus D. Gidaspow, *Multiphase Flow and Fluidization: Continuum and Kinetic Theory Descriptions*, Academic Press, 1994 (Ergun/Wen–Yu blended drag).

## Probe output
```
## P1 settling (glass rhoP=2500 in water rhoF=1000 mu=1e-3)
  d=0.05mm tau=0.347ms Re_t=0.0991 vStokes=0.002044 vSN=0.001983 dt=0.01667: semi-impl v=0.00198296 err=0.00e+00% overshoot=9.62e-01% explicit=DIVERGED
  d=0.05mm tau=0.347ms Re_t=0.0991 vStokes=0.002044 vSN=0.001983 dt=0.00417: semi-impl v=0.00198296 err=0.00e+00% overshoot=0.00e+00% explicit=DIVERGED
  d=0.05mm tau=0.347ms Re_t=0.0991 vStokes=0.002044 vSN=0.001983 dt=0.00100: semi-impl v=0.00198296 err=-2.19e-14% overshoot=-2.19e-14% explicit=DIVERGED
  d=0.05mm tau=0.347ms Re_t=0.0991 vStokes=0.002044 vSN=0.001983 dt=0.00020: semi-impl v=0.00198296 err=-4.37e-14% overshoot=-4.37e-14% explicit=ok
  d=0.20mm tau=5.556ms Re_t=4.58 vStokes=0.03270 vSN=0.02292 dt=0.01667: semi-impl v=0.0229168 err=-1.51e-14% overshoot=7.02e+00% explicit=DIVERGED
  d=0.20mm tau=5.556ms Re_t=4.58 vStokes=0.03270 vSN=0.02292 dt=0.00417: semi-impl v=0.0229168 err=-3.03e-14% overshoot=-3.03e-14% explicit=ok
  d=0.20mm tau=5.556ms Re_t=4.58 vStokes=0.03270 vSN=0.02292 dt=0.00100: semi-impl v=0.0229168 err=-7.57e-14% overshoot=-7.57e-14% explicit=ok
  d=0.20mm tau=5.556ms Re_t=4.58 vStokes=0.03270 vSN=0.02292 dt=0.00020: semi-impl v=0.0229168 err=-1.97e-13% overshoot=-1.97e-13% explicit=ok
  d=1.00mm tau=138.889ms Re_t=146. vStokes=0.8175 vSN=0.1459 dt=0.01667: semi-impl v=0.145946 err=0.00e+00% overshoot=0.00e+00% explicit=ok
  d=1.00mm tau=138.889ms Re_t=146. vStokes=0.8175 vSN=0.1459 dt=0.00417: semi-impl v=0.145946 err=-3.80e-14% overshoot=-3.80e-14% explicit=ok
  d=1.00mm tau=138.889ms Re_t=146. vStokes=0.8175 vSN=0.1459 dt=0.00100: semi-impl v=0.145946 err=-3.04e-13% overshoot=-3.04e-13% explicit=ok
  d=1.00mm tau=138.889ms Re_t=146. vStokes=0.8175 vSN=0.1459 dt=0.00020: semi-impl v=0.145946 err=-2.19e-12% overshoot=-2.19e-12% explicit=ok
## P2a exchange momentum residual (relative): f64=2.5609340350659606e-17 f32=2.1024752385795024e-9 planted(f64, one weight x1.001)=3.431541852676131e-13
## P2b one grain vs its cell fluid parcel (linear drag), 1 step: grain-only implicit vs pairwise exact (widget)
  sand/water eps.4   dt*beta/mp=   0.1: grain-only rel=+0.5682 dKE=-0.267 | pairwise rel=+0.6780 dKE=-0.213 momErr=0.0e+00
  sand/water eps.4   dt*beta/mp=   1.0: grain-only rel=-1.375 dKE=+0.352 | pairwise rel=+0.1739 dKE=-0.383 momErr=0.0e+00
  sand/water eps.4   dt*beta/mp=  10.0: grain-only rel=-3.318 dKE=+3.95 | pairwise rel=+0.02062 dKE=-0.395 momErr=0.0e+00
  sand/water eps.4   dt*beta/mp= 100.0: grain-only rel=-3.703 dKE=+5.02 | pairwise rel=+0.002101 dKE=-0.395 momErr=0.0e+00
  sand/water eps.9   dt*beta/mp=   0.1: grain-only rel=+0.8827 dKE=-0.0248 | pairwise rel=+0.8857 dKE=-0.0242 momErr=0.0e+00
  sand/water eps.9   dt*beta/mp=   1.0: grain-only rel=+0.3550 dKE=-0.0982 | pairwise rel=+0.4367 dKE=-0.0910 momErr=0.0e+00
  sand/water eps.9   dt*beta/mp=  10.0: grain-only rel=-0.1727 dKE=-0.109 | pairwise rel=+0.07194 dKE=-0.112 momErr=0.0e+00
  sand/water eps.9   dt*beta/mp= 100.0: grain-only rel=-0.2772 dKE=-0.104 | pairwise rel=+0.007692 dKE=-0.112 momErr=0.0e+00
  sand/air eps.4     dt*beta/mp=   0.1: grain-only rel=-299.1 dKE=+4.47e+04 | pairwise rel=+0.003020 dKE=-0.500 momErr=0.0e+00
  sand/air eps.4     dt*beta/mp=   1.0: grain-only rel=-1650. dKE=+1.36e+06 | pairwise rel=+0.0003028 dKE=-0.500 momErr=0.0e+00
  sand/air eps.4     dt*beta/mp=  10.0: grain-only rel=-3000. dKE=+4.50e+06 | pairwise rel=+3.029e-05 dKE=-0.500 momErr=0.0e+00
  sand/air eps.4     dt*beta/mp= 100.0: grain-only rel=-3267. dKE=+5.34e+06 | pairwise rel=+3.029e-06 dKE=-0.500 momErr=1.1e-16
  sand/air eps.9     dt*beta/mp=   0.1: grain-only rel=-22.73 dKE=+257. | pairwise rel=+0.03690 dKE=-0.497 momErr=0.0e+00
  sand/air eps.9     dt*beta/mp=   1.0: grain-only rel=-129.5 dKE=+8.35e+03 | pairwise rel=+0.003817 dKE=-0.498 momErr=0.0e+00
  sand/air eps.9     dt*beta/mp=  10.0: grain-only rel=-236.3 dKE=+2.78e+04 | pairwise rel=+0.0003830 dKE=-0.498 momErr=0.0e+00
  sand/air eps.9     dt*beta/mp= 100.0: grain-only rel=-257.4 dKE=+3.30e+04 | pairwise rel=+3.831e-05 dKE=-0.498 momErr=0.0e+00
## P3 1D column: glass beads d=0.5mm rhoP=2500 in water, bed eps=0.45, L=0.16m
  W/A=1294.9 Pa  U_mf Wen-Yu=2.191 mm/s  U_mf Ergun(eps=.45)=3.902 mm/s
  const   U=0.25Umf: dP=68.01 Ergun=175.60 ratio=0.387 max|div(eps u)|/U=0.00e+00
  const   U=0.50Umf: dP=137.17 Ergun=353.22 ratio=0.388 max|div(eps u)|/U=0.00e+00
  const   U=1.00Umf: dP=275.70 Ergun=714.55 ratio=0.386 max|div(eps u)|/U=0.00e+00
  const   U_mf(model)=10.126 mm/s  vs Wen-Yu +362.1%  vs Ergun +159.5%
  face-eps U=0.25Umf: dP=148.92 Ergun=175.60 ratio=0.848 max|div(eps u)|/U=1.98e-15
  face-eps U=0.50Umf: dP=299.18 Ergun=353.22 ratio=0.847 max|div(eps u)|/U=1.98e-15
  face-eps U=1.00Umf: dP=600.36 Ergun=714.55 ratio=0.840 max|div(eps u)|/U=1.98e-15
  face-eps U_mf(model)=4.666 mm/s  vs Wen-Yu +113.0%  vs Ergun +19.6%
## P3b same column, Gidaspow (Ergun below eps 0.8) closure
## P3 1D column: glass beads d=0.5mm rhoP=2500 in water, bed eps=0.45, L=0.16m
  W/A=1294.9 Pa  U_mf Wen-Yu=2.191 mm/s  U_mf Ergun(eps=.45)=3.902 mm/s
  const   U=0.25Umf: dP=78.77 Ergun=175.60 ratio=0.449 max|div(eps u)|/U=0.00e+00
  const   U=0.50Umf: dP=157.94 Ergun=353.22 ratio=0.447 max|div(eps u)|/U=0.00e+00
  const   U=1.00Umf: dP=317.53 Ergun=714.55 ratio=0.444 max|div(eps u)|/U=0.00e+00
  const   U_mf(model)=8.671 mm/s  vs Wen-Yu +295.7%  vs Ergun +122.2%
  face-eps U=0.25Umf: dP=171.41 Ergun=175.60 ratio=0.976 max|div(eps u)|/U=1.98e-15
  face-eps U=0.50Umf: dP=344.77 Ergun=353.22 ratio=0.976 max|div(eps u)|/U=1.98e-15
  face-eps U=1.00Umf: dP=697.30 Ergun=714.55 ratio=0.976 max|div(eps u)|/U=1.98e-15
  face-eps U_mf(model)=3.996 mm/s  vs Wen-Yu +82.4%  vs Ergun +2.4%
```
