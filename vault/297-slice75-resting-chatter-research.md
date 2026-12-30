# Note 297 — Slice 75 research: OQ-S73-5 resting-cube chatter, and OQ-S74-15 closed (Cycle 296, Slot 0, Odd Hardening Track)

## 1. OQ-S74-15 closed: the parallel tendon benchmark regression was machine contention
I reran the existing Slice 74 bench binary (`/tmp/s74/bench.bin --scene=tendon_world --alloc-audit --validate-hashes`; `-d:nimAllocStats`, `--opt:speed`) three times on a quiet box (load average 0.95). All three runs exited 0, recorded 0.00 allocs/step, and serial and 4-thread hashes matched.

| Run | f32 T=1 med | f32 T=4 med | f64 T=1 med | f64 T=4 med (ms) |
|---|---:|---:|---:|---:|
| 1 | 1.5558 | 1.1742 | 2.0220 | 1.2386 |
| 2 | 1.6986 | 1.1041 | 1.6297 | 1.1530 |
| 3 | 1.4754 | 0.9366 | 1.5182 | 1.1303 |

On a quiet box, 4 threads beat serial in every run (f64 1.13–1.24 ms vs 1.52–2.02 ms). Note 296's f64 T=4 median of 14.69 ms was measured at 01:23 local, while the full test suite was starting, so it was contention. The Slice 74 pre-alloc-fix run (`/tmp/s74/bench.log`, 01:10) agrees: 1.08 ms f64 at T=4. **OQ-S74-15 is resolved with no code change.** Process lesson: never run benchmarks beside `run-locked` tests. Build wakes should benchmark before or after the suite, not during it.

## 2. OQ-S73-5: what the resting cube is actually doing
**Fixture:** S73-2 (`tests/slice73_wall_gates.nim`): a 0.25 m cube with density ratio 2.0 resting on the floor of a 20×12×24 tank (frozen) and a 32×32×24 tank (wide), h = 1/32, dt = 1/60, substeps = 1.

**Substep order** (`runSerialSubsteps`, world.nim): integrate forces → `fsPredict` (linear buoyancy predictor) → contact/joint velocity solve → integrate positions → relax → `stepPostSolveSubsystemsSubstep` → `stepFreeSurfaceWorld` → `fsWorldCore`. `fsWorldCore` removes the linear predictor, runs the coupled fluid solve, and writes the body's new 6-DOF velocity directly to the state.

**Probe A** (`prototypes/cycle296/probe_s73_5_kick.nim`, -d:release) splits each settled step's ω into the pre-fluid value (`preVel`, after the rigid solve) and the post-fluid value. It reproduces the Note 292 numbers exactly.

| Case | max \|ω\| pre-fluid | max \|ω\| post | max kick | mean kick (rad/s) |
|---|---:|---:|---:|---:|
| f64 frozen | 0.4072 | 0.5659 | 0.2844 | 0.1630 |
| f64 wide | 0.4695 | 0.5621 | 0.1838 | 0.0691 |
| f32 frozen | 0.4325 | 0.6699 | 0.5029 | 0.4539 |
| f32 wide | 0.3612 | 0.5309 | 0.3760 | 0.2177 |

**Probe B** (`prototypes/cycle296/probe_s73_5_predictor.nim`) decomposes ω, adds a finite-difference rotation rate from consecutive orientations, and emulates H-C (below).

| Case | upZ min | max \|ω_xy\| | max \|ω_z\| | FD rotation rate (rad/s) |
|---|---:|---:|---:|---:|
| f64 frozen, baseline | 0.9999669 | 0.5548 | 0.1509 | 0.3878 |
| f64 wide, baseline | 0.9999255 | 0.5502 | 0.2190 | 0.4660 |
| f32 frozen, baseline | 0.9892723 | 0.6426 | 0.2404 | 0.4266 |
| f32 wide, baseline | 0.9999786 | 0.5296 | 0.1067 | 0.3466 |
| f64 frozen, H-C | 0.9999564 | 0.4215 | 0.1196 | 0.4133 |
| f64 wide, H-C | 0.9999631 | 0.3812 | 0.1293 | 0.3898 |
| f32 frozen, H-C | 0.9999807 | 0.3490 | 0.1121 | 0.3315 |
| f32 wide, H-C | 0.9999635 | 0.3738 | 0.1510 | 0.3683 |

**Finding:** in f64 the cube does not tip (upZ ≥ 0.99992), but it **chatters**. Orientation really changes by about 0.4 rad/s × dt ≈ 0.37° per step while the tilt stays under about 0.7°, and part of the motion is yaw (|ω_z| up to 0.22 rad/s). Each step the fluid adds a 6-DOF velocity kick after the rigid solve, which lifts an edge and spins the cube slightly. The next contact solve and gravity bring it back, and the next fluid kick repeats the cycle.

This is unphysical. The cube's buoyant weight is (2 − 1)·1000·0.25³·9.81 ≈ 153 N, so the restoring moment before an edge lifts is about 153 × 0.125 ≈ 19 N·m. Floor friction (μ = 0.5) can supply up to about 77 N of shear. A kick of about 0.16 rad/s per step on I = m s²/6 ≈ 0.326 kg·m² corresponds to roughly 3 N·m. That torque is far below the tipping threshold, so if the contacts saw it, it would produce no motion at all.

**H-C (6-DOF predictor, emulated):** add the previous step's measured angular kick to ω before the step, so the contact solve sees it, and subtract it afterwards, extending `fsPredict`'s existing linear pattern to angular. Result: it fixes the f32 frozen tip (0.98927 → 0.99998, so the frozen 0.999 gate is now met in the emulation). It only reduces the chatter by about 25 %, because the kick changes sign from step to step: it is noise, not a steady torque.

## 3. Hypotheses for Cycle 297 (Slot 1 probes)
- **H-D (spurious discretization torque, measure first):** freeze the grid-aligned cube in hydrostatic water (kinematic or static) and read `eulerianFluidWrench` and `eulerianFluidCorrectionWrench` each step. A nonzero torque on a symmetric, aligned, motionless body means the staircase pressure integration, the voxel buoyancy correction, or residual sloshing from the initial drop produces it. Run a second case with a cube placed at rest with no drop, to separate sloshing from discretization.
- **H-A (contact-aware ordering):** after the fluid hook, run a velocity-only contact pass (normal + friction, no bias, no position update) on wet bodies with active contacts. This is the Guendelman–Bridson–Fedkiw (2003) structure, where contact processing follows the velocity update. Robinson-Mosher et al. (2008) also interleave rigid-body collision and contact with the coupled fluid solve. Cost: one extra contact iteration over wet islands per substep. Serial and parallel paths must stay bitwise identical.
- **H-C + H-A combined:** the predictor keeps the f32 tilt fix, and the post-fluid pass removes the per-step jitter.
- **Stability guard:** any lagged or predicted fluid force is a sequential staggered scheme and risks artificial added-mass instability for light bodies (Förster, Wall & Ramm 2007). Re-check ρ = 0.15 and 0.5 (Gilbert capsizing) and the S73-4 wall sweep with ratio 0.5. `fsPredict` already damps the linear predictor with the 1/(1 + 0.5q) added-mass factor, and H-C must use the same factor.

## 4. Draft gates for Slice 75 (finalized in Cycle 298)
- G1: S73-2 frozen and wide tanks: last 30 steps |ω| ≤ 1e-2 (f64) / 3e-2 (f32) **and** FD rotation rate below the same bound. upZ ≥ 0.9999 / 0.999. Promote the f32 KNOWN-UNMET line to an assert.
- G2: no regression in S73-3 Gilbert ρ = 0.5 capsizes / 0.85 stable, S73-4 wall sweep, S70-5, S68 two-way suites. Serial/team/island hashes stay equal.
- G3: adversarial sweep: cube and sphere × ratio {1.2, 2, 5, 10} × tank {frozen, wide} × h {1/16, 1/32}. Settled chatter ≤ the G1 bound and no tipping.
- G4: H-D measurement recorded with an analytic expectation (zero torque for an aligned, motionless cube in still water) and a tolerance.

## 5. Cartograph
- Searched `.cartograph/library/universal` (widget.json keywords buoyancy, two-way, pressure torque, contact projection) and `.cartograph/departments` (woodworking, modeling, modeling-sendcutsend-dfm-python and universal; no physics department).
- Candidates already installed in `cg/`: `universal-fluid-coupling3d-nim` and `universal-rigid-face-coupling-nim` (face-velocity and 6-DOF coupling math; check whether the coupled solve lives there and whether H-C belongs in a widget bump), `universal-contact-manifold3d-nim` (manifold data for an H-A post-fluid pass), and `universal-vof-transport3d-nim` 1.1.0 (no change expected).
- No existing widget provides a velocity-only contact projection pass. If H-A lands, decide in Cycle 298 whether it is engine-internal (it depends on the solver's contact scratch) or extractable.

## Citations
- Guendelman, E., Bridson, R., Fedkiw, R. (2003). Nonconvex rigid bodies with stacking. *ACM Transactions on Graphics* 22(3) (SIGGRAPH 2003). doi:10.1145/882262.882358
- Robinson-Mosher, A., Shinar, T., Gretarsson, J., Su, J., Fedkiw, R. (2008). Two-way coupling of fluids to rigid and deformable solids and shells. *ACM Transactions on Graphics* 27(3) (SIGGRAPH 2008).
- Batty, C., Bertails, F., Bridson, R. (2007). A fast variational framework for accurate solid-fluid coupling. *ACM Transactions on Graphics* 26(3) (SIGGRAPH 2007). doi:10.1145/1276377.1276502
- Förster, C., Wall, W. A., Ramm, E. (2007). Artificial added mass instabilities in sequential staggered coupling of nonlinear structures and incompressible viscous flows. *Computer Methods in Applied Mechanics and Engineering* (ScienceDirect).
- Gilbert, E. N. (1991). How things float. *American Mathematical Monthly* 98(3) (cube stability criterion, already used in Slice 73).
