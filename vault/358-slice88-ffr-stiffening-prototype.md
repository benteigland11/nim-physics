# 358 — Slice 88 prototype: geometric stiffening in a planar FFR beam (Cycle 349, Slot 1)

**Track:** Even creative (Slice 88: reduced flexible bodies). **Status:** research prototype. Nothing goes into `src/` yet.
**Probe:** `vault/prototypes/ffr_spinup_probe.nim`. Run it with `nim c -d:release`; it takes about 10 s.

## 1. Source read this wake (OQ-S88-1)
- **Cuadrado & Lugrís, "Implementation and efficiency of several geometric stiffening approaches", 12th IFToMM World Congress, Besançon, 2007** (lim.ii.udc.es/docs/proceedings/2007_06_IFToMM_Implementation.pdf). Read directly.
  - Benchmark, following Kane, Ryan & Banerjee 1987: planar beam pinned at one end. L = 10 m, A = 4.0e-4 m², I = 2.0e-7 m⁴, ρ = 3000 kg/m³, E = 7.0e10 Pa, no gravity.
  - Prescribed spin: θ(t) = (ωs/Ts)[t²/2 + (Ts/2π)²(cos(2πt/Ts) − 1)] for t < Ts, then θ = ωs(t − Ts/2). Ts = 15 s, ωs = 6 rad/s. Tip deflection is measured in the local frame over 20 s.
  - Their Fig. 3 plots tip deflection on a 0 to −0.5 m axis against an ANCF reference (15 elements). I cannot read exact curve values from the PDF text, so **I use no digitized numbers from it.**
  - Qualitative claims: the linear FFR tip deflection "increases indefinitely". The first nonlinear formulation (axial–transverse coupling ∫EA u′v′²/2) needs at least two axial modes. The foreshortening formulation moves stiffening into the inertia and constraint terms.
- **Holzinger, Zwölfer, Trainotti & Gerstmayr, "The floating frame of reference formulation for rotordynamics applications: limitations and practical solutions", Multibody Syst. Dyn. 68:223–247 (2026), doi:10.1007/s11044-025-10126-5** (open access). Read directly.
  - Conventional FFRF (their Eq. 14) does not capture centrifugal stiffening.
  - Fix: K_aug(ω) = K + ω² K_g (Eq. 23). K_g is a constant centrifugal-stiffening matrix built at a reference speed ω0. They found the top of the speed range of interest a better ω0 than 1 rad/s.
  - Validated against fully nonlinear FE on rotors, including a three-bladed rotor.
- Also cited in those papers but **not read:** Wallrapp & Schwertassek 1991 (IJNME 32:1833), Mayo, García-Vallejo & Domínguez 2004 (MSD 11:321), Sharf, and Kane 1987. Do not use their numbers yet.

## 2. Decision for OQ-S88-1
Use a **prestress geometric stiffness scaled by ω²**, in the Holzinger K + ω²K_g form. For the beam, the axial force comes analytically from the inertial axial stress: N(x) = ρA(L² − x²)/2 per unit θ̇².
- Project G into the modal basis once: g = Φᵀ G Φ.
- Reduced equation in the floating frame, with the base rotation prescribed:
  **Φᵀ M Φ q̈ + [k + θ̇²(g − m)] q = θ̈ fθ**, where fθ = Φᵀ∫(−ρA x)N dx.
  - The −θ̇² m term is centrifugal softening.
- Why this and not quadratic modal coupling: it is linear in q, needs no axial modes, and adds one dense nm×nm matrix per body.
- Limitation to record: K_g assumes the prestress comes from spin about the frame's own axis. General 3-D frame motion needs K_g built from the actual inertial load: a sum of ω_i ω_j K_g^{ij} terms plus linear-acceleration terms. This is now **OQ-S88-7**.

## 3. Prototype results (f64, measured this wake)
**FE check.** 10 Hermite Euler–Bernoulli elements, clamped. Generalized eigenproblem solved by Cholesky plus cyclic Jacobi.

| Mode | ω FE (rad/s) | ω analytic (rad/s) |
|---|---|---|
| 1 | 3.797734 | 3.797731 |
| 2 | 23.800759 | 23.799971 |
| 3 | 66.657575 | 66.640608 |

The analytic values use the βL roots 1.875104, 4.694091 and 7.854757.

**Independent reference.** A geometrically exact planar discrete elastica chain in the inertial frame:
- 100 segments with axial springs EA/le and joint-angle bending springs EI/le.
- Clamp: nodes 0 and 1 follow θ(t).
- Symplectic Euler, dt = 4e-6 s.
- It shares no code or assumptions with the FFR path (no modes, no K_g).

**Spin-up, 20 s.** Newmark average acceleration, dt = 1e-3 s, sampled every 0.5 s.

| Model | Result |
|---|---|
| Linear FFR (10 el, 3 modes) | Diverges: −1.11 m at 7.0 s, −72 m at 10 s, ≈ −1e20 m at 19.5 s. θ̇ passes ω1 = 3.80 rad/s. **This is the negative control.** |
| Stiffened FFR (10 el, 3 modes) | Peak −0.5719 m at 7.0 s, residual vibration ±3.6e-3 m after Ts |
| Stiffened FFR (20 el, 6 modes) | Peak −0.5718 m at 7.0 s. Max difference from 3 modes ≈ 1.2e-4 m, so the result is converged in modes. |
| Chain reference | Peak −0.5693 m at 7.0 s |

- Max |stiffened FFR (20/6) − chain| at the 0.5 s samples is **3.75e-3 m, at t = 10 s**. That is 0.66% of the peak.
- Part of that residual is the chain's first segment being rigid at the clamp. That is untested; refine with 200 or more segments before freezing a gate.
- The peak sits inside the 0 to −0.5…−0.6 m range of Cuadrado & Lugrís Fig. 3, which is qualitative agreement only.

## 4. Proposed Slice 88 gates (to freeze in slot 2)
1. **FE eigen.** First 3 cantilever ω within 0.05% of analytic at 10 elements (3rd mode: 0.026% measured), tightening with refinement. Check in both f32 and f64.
2. **Spin-up.** Through `step()` with a motorized revolute base, over 20 s:
   - stiffened tip deflection within 1.5% of peak of the chain reference, at 1.0% once the reference is refined;
   - bounded after Ts;
   - linear mode must exceed 1 m. The negative control must fail.
3. **Energy.** After Ts, with a free base spinning (no motor), the compensated ledger (kinetic + elastic + prestress potential) drifts less than 1e-6 relative over 60 s.
4. **Determinism.** Serial, parallel and restored runs give bit-identical hashes. Zero step allocations after reserve.

## 5. Cartograph
The probe confirms three extraction candidates:
- `universal-sym-eigen-nim`: Cholesky + Jacobi generalized eigen solve. It is about 60 lines here.
- `universal-beam-fe3d-nim`: Hermite K/M/G element matrices. The 3-D version adds axial and torsion terms plus a second bending plane.
- `universal-flex-modal3d-nim`: modal projection plus ω² stiffening.

Still no existing library match. Dense Cholesky already exists in `multiphysics_world.nim` and the fluid-coupling widget; reuse it rather than duplicate it.

## 6. Next (cycle 350, slot 2)
Freeze the 3-D spec:
- Frame choice (OQ-S88-2): tangent frame for a clamped joint attachment, which matches the prototype.
- Integration scheme (OQ-S88-3): Newmark/HHT on modal coordinates, coupled to the frame acceleration inside the substep.
- Pick the viability scene (OQ-S88-6). A wind-turbine blade spin-up maps directly onto this verified benchmark.
