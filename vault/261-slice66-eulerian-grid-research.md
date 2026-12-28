# 261 — Slice 66 Research (Even Creative Track): 3D Eulerian MAC-Grid Incompressible Flow & Smoke

**Cycle 260 (Slot 0 — Research wake, Build Slice 66, Even Creative Physics).**

## Why this slice
The engine has Lagrangian fluids (PBF/SPH, MLS-MPM, DEM) but **no Eulerian grid fluid**. A staggered MAC-grid incompressible solver gives smoke, fire plumes, wind fields around rigid bodies and a channel to the strongest published validation data (lid-driven cavity, Taylor–Green). It is also a natural place for a reusable Poisson/pressure-projection widget, which the Cartograph library does not have.

## Candidate design (to refine in cycles 261–262)
- **Grid:** staggered MAC (Harlow & Welch 1965): u, v and w on faces, pressure and scalars (density, temperature) at cell centres. Generic `T: SomeFloat`, flat SoA `seq[T]`, periodic / solid-wall / open boundaries per face.
- **Splitting (Stam 1999, "Stable Fluids", SIGGRAPH):** advect → external forces (buoyancy, vorticity confinement) → viscosity → pressure projection.
- **Advection:** RK2-backtrace semi-Lagrangian (Stam 1999), with BFECC (Kim, Liu, Llamas & Rossignac 2005) or MacCormack with extrema clamp (Selle, Fedkiw, Kim, Liu & Rossignac 2008, *J. Sci. Comput.* 35, doi:10.1007/s10915-007-9166-4).
- **Smoke forces:** buoyancy `f = −α ρ_s ĝ + β (T − T_amb) ĝ` and vorticity confinement `ε h (N × ω)` (Fedkiw, Stam & Jensen 2001, "Visual Simulation of Smoke", SIGGRAPH).
- **Pressure:** SPD 7-point Poisson. Prototype uses plain CG. The build plan is MIC(0)-PCG first (Bridson, *Fluid Simulation for Computer Graphics*) and the multigrid-preconditioned CG of McAdams, Sifakis & Teran 2010 (SCA) as a later upgrade.
- **Solid coupling:** cut-cell / variational face fractions (Batty, Bertails & Bridson 2007, "A fast variational framework for accurate solid-fluid coupling", SIGGRAPH). Rigid bodies first move in as kinematic boundaries, then two-way via pressure-impulse integration over the body surface. Two-way coupling is a stretch goal.

## Live probe (`vault/prototypes/cycle260_mac_grid_probe.nim`, release build, measured this wake)
3D periodic Taylor–Green, u = sin x cos y, v = −cos x sin y, w = 0, on an n × n × 4 grid with a 2π domain. The exact kinetic-energy decay rate is 4ν. Run to t = 1. The time step is CFL 0.5 unless noted (dt = 0.5 h, |u|max = 1). Unpreconditioned CG uses relative tolerance 1e-10 (f64).

| T | n | advection | ν | KE rate | exact | rel err | max\|div\|·h | CG it |
|---|---|---|---|---|---|---|---|---|
| f64 | 16 | semi-Lag | 0.05 | 0.49283 | 0.2 | 1.46 | 4.0e-12 | 14 |
| f64 | 32 | semi-Lag | 0.05 | 0.35187 | 0.2 | 0.759 | 3.4e-12 | 36 |
| f64 | 64 | semi-Lag | 0.05 | 0.27745 | 0.2 | 0.387 | 1.7e-12 | 75 |
| f64 | 16 | MacCormack | 0.05 | 0.27929 | 0.2 | 0.397 | 5.4e-12 | 13 |
| f64 | 32 | MacCormack | 0.05 | 0.24288 | 0.2 | 0.214 | 4.8e-12 | 36 |
| f64 | 64 | MacCormack | 0.05 | 0.22208 | 0.2 | 0.110 | 1.4e-12 | 71 |
| f64 | 64 | semi-Lag | 0.01 | 0.11975 | 0.04 | 1.99 | 1.8e-12 | 76 |
| f64 | 64 | MacCormack | 0.01 | 0.06338 | 0.04 | 0.585 | 1.2e-12 | 72 |
| f32 | 32 | MacCormack | 0.05 | 0.24288 | 0.2 | 0.214 | 6.0e-7 | 22 |
| f64 | 32, **CFL 0.125** | semi-Lag | 0.05 | 0.35759 | 0.2 | 0.788 | 1.3e-12 | 37 |
| f64 | 32, **CFL 0.125** | MacCormack | 0.05 | 0.21044 | 0.2 | 0.052 | 1.4e-12 | 36 |

**Findings**
1. Projection works: the post-projection divergence is at round-off (≈1e-12·/h in f64, ≈6e-7 in f32). The CG iteration count roughly doubles with n, as expected for an unpreconditioned 7-point Laplacian (κ ∝ n²). A preconditioner is needed before 128³.
2. Semi-Lagrangian numerical dissipation dominates. The excess decay rate halves with each h halving (first order). It gets *worse* when dt is reduced at fixed h (0.352 → 0.358), which matches the classic interpolation-diffusion ∝ h²/dt picture.
3. MacCormack cuts the excess rate by about 3.6× at CFL 0.5. At CFL 0.5 the error is **time-step dominated**: at n = 32, going from CFL 0.5 to 0.125 cuts the rel. error from 0.214 to 0.052. The 6-neighbour extrema clamp never triggered on TG: the no-clamp variant (`-d:noClamp`, recorded as `cycle260_mac_grid_probe.nim.noclamp_variant.txt`) gave identical numbers. The clamp therefore does not explain the first-order h-trend at fixed CFL. **Hypothesis to verify next wake:** the time error comes from operator splitting (advecting with a velocity that is divergence-free only at step start) and the first-order RK2 backtrace with a frozen field. Test it with BFECC and with Selle's clamp on the full trilinear stencil.
4. Wall time at 64²×4 is ~5 s for 13 steps in the naive prototype, driven by `seq` copies per component and modulo indexing. The build must use precomputed strides with a ghost layer, and no per-step allocation (keep the 0.00 allocs/step bar).

## External validation targets (with data)
- **Taylor–Green decay (analytic, G. I. Taylor):** KE ∝ exp(−4νt) for this 2D-in-3D mode.
- **Lid-driven cavity, Ghia, Ghia & Shin 1982, *J. Comput. Phys.* 48:387–411, Tables I and II.** Run quasi-2D: 3D grid with periodic z. Re = 100 u-centreline values: y = 0.9766 → 0.84123, 0.8516 → 0.23151, 0.6172 → −0.13641, 0.4531 → −0.21090 (minimum), 0.1016 → −0.06434. v-centreline: x = 0.2344 → 0.17527, 0.8047 → −0.24533. Values were copied from the PySPH `ghia_cavity_data.py` transcription of the tables (github.com/pypr/pysph), and the original PDF should be spot-checked before freezing tolerances. The 3D cubic cavity (Albensoeder & Kuhlmann 2005) is a stretch target; its tables have not been retrieved yet.
- **Smoke plume:** qualitative only (Fedkiw 2001). Use a conservation gate on the passive scalar instead: total smoke mass drift with a conservative or "mass-fixing" correction, to be reported.

## Draft gates (S66-1..)
1. Projection: max |div| after projection ≤ 1e-9/h (f64) and ≤ 1e-4/h (f32), across boundary types.
2. TG decay rate rel. error at n = 64 and CFL 0.25 ≤ (measure in cycle 261, target ≤ 0.1). Convergence order ≥ 1 in h at fixed CFL (planted control: semi-Lag must be worse than MacCormack/BFECC).
3. Ghia Re = 100 centreline RMS error at 64² ≤ (to measure), on the quasi-2D cavity driven through `step()`.
4. Hydrostatic rest: a closed box with gravity keeps |u| ≤ 1e-10 (f64) after 500 steps (pressure balances gravity exactly).
5. Kinematic rigid boundary: a moving box drives the flow and the no-penetration residual on solid faces stays at round-off.
6. Adversarial sweep: n ∈ {8, 32, 64}, CFL ∈ {0.1, 1, 4} (semi-Lag must stay stable at CFL > 1), ν ∈ {0, 1e-3, 0.1}, f32/f64.
7. Determinism: serial == parallel hash (row-parallel advection is embarrassingly parallel; CG reductions must be order-fixed).
8. Snapshot: a new `EGRD` chunk, or explicit refusal as `seUnsupportedActiveSubsystem` with a test (see OQ-S65-7).
9. Zero allocations per step in the hot loop.

## Cartograph audit
- Searched all 52 `.cartograph/library/universal/*` widgets for grid, Poisson, multigrid, PCG, sparse, advection, stencil, Euler and smoke. The only fluid widgets are `universal-pbf-fluid3d-nim` (Lagrangian PBF) and `universal-fluid-coupling3d-nim`. The latter has a dense SPD Cholesky and assembly helpers for a monolithic thermal PCG, but no matrix-free grid Poisson. **No reusable MAC-grid or Poisson widget exists.**
- **Planned extraction:** `universal-mac-grid-poisson3d-nim` v1.0.0 with a matrix-free 7-point Laplacian, MIC(0)-PCG, divergence and gradient on a staggered grid, and periodic/Neumann/Dirichlet masks. Later: `universal-grid-advection3d-nim` (semi-Lagrangian, MacCormack, BFECC).
- **Likely reuse:** `universal-fp-state-hash-nim` (hash), the existing engine thread pool, `universal-binary-codec-nim` (if the snapshot chunk lands).

## Next (cycles 261–262)
- 261: BFECC versus MacCormack and the splitting hypothesis. MIC(0) preconditioner iteration counts at 32³/64³/128³. Ghia Re = 100 quasi-2D probe with numbers.
- 262: freeze the API (`EulerianFluid[T]`, `addEulerianFluid`, world hook, rigid kinematic boundary), widget scope, tolerances and the gate list.
