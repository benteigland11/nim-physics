# 3D Orbital Mechanics, N-Body Gravitation & Spacecraft Astrodynamics (Slice 52, Slot 0)

- **Cycle:** 204 (Slot 0 — Research Wake, Even Creative Physics Track -> Build Slice 52)
- **Date:** 2026-12-25
- **Target Build Slice:** Build Slice 52 (Even Creative Physics Exploration)
- **Planned Cartograph Widget:** NEW `universal-orbital-nbody3d-nim` v1.0.0 (live-imported via `src/nim_physics/fields/orbital.nim`, advancing Gate 4 ledger from `44/44 live (100.0%)` to `45/45 live (100.0%)`)

---

## 1. Motivation & Domain Scope

Across 51 build slices, `nim-physics` has achieved 100% live Cartograph widget coverage (`44/44`) across rigid bodies, soft bodies, multiphysics fluids/acoustics/thermal, electromagnetics, brittle Voronoi fracture, aerodynamics/BEMT flight dynamics, and 3D vehicle/terramechanics — yet its gravitational modeling is still limited to a single static point-mass `cfPointGravity` in `fields/fields.nim`.

A dedicated generic `T: SomeFloat` **3D Orbital Mechanics, N-Body Gravitation & Spacecraft Astrodynamics** layer serves all three pillars of `nim-physics`:
1. **Games:** Spaceflight sims, orbital rendezvous, patched-conic transfers, variable-mass rocket burns, and real-time gravity-gradient attitude stabilization.
2. **Engineering simulations:** Oblate-planet $J_2/J_3/J_4$ secular nodal regression & apsidal precession (Sun-synchronous LEO, Molniya critical-inclination orbits), Izzo (2015) Lambert targeting, Clohessy–Wiltshire (Hill) LVLH proximity rendezvous, co-rotating exponential atmospheric drag, and rigid-body spacecraft gravity-gradient torque coupled directly to `PhysicsWorld[T].step()`.
3. **Scientific computing:** Singularity-free universal-variable Kepler propagation ($0 \le e \le 1.5+$), Wisdom–Holman symplectic Jacobi integration (`WHFast` incremental Gauss form), 3-body Figure-8 choreography, and $O(N \log N)$ 3D Barnes–Hut octree gravitation with traceless quadrupole moments for Plummer N-body clusters.

---

## 2. Authoritative Mathematical Formulations

### 2.1 Singularity-Free Universal-Variable Kepler Propagator (Bate, Mueller & White 1971; Conway 1986; Vallado 2013; Rein & Tamayo 2015)
For an initial state $(\mathbf{r}_0, \mathbf{v}_0)$ under gravitational parameter $\mu = G M$, reciprocal semimajor axis $\alpha = \frac{2}{r_0} - \frac{v_0^2}{\mu}$ ($\alpha > 0$ elliptic, $\alpha = 0$ parabolic, $\alpha < 0$ hyperbolic), and $r_{v0} = (\mathbf{r}_0 \cdot \mathbf{v}_0)/\sqrt{\mu}$:
- **Stumpff functions $c_2(z), c_3(z)$:** For $|z| \le 10^{-3}$, a 7-term Horner series eliminates $0/0$ cancellation across parabolic transitions; for $z > 10^{-3}$, trigonometric $(1 - \cos\sqrt{z})/z$ and $(\sqrt{z} - \sin\sqrt{z})/z^{3/2}$; for $z < -10^{-3}$, hyperbolic $(\cosh\sqrt{-z} - 1)/(-z)$ and $(\sinh\sqrt{-z} - \sqrt{-z})/((-z)^{3/2})$.
- **Period reduction:** For elliptic orbits ($\alpha > 10^{-12}$), reducing $\Delta t \leftarrow \Delta t - \operatorname{round}(\Delta t / T) T$ with $T = 2\pi / (\sqrt{\mu}\,\alpha^{3/2})$ prevents large-$\chi$ precision loss over thousands of orbits.
- **Universal Kepler equation** solved by **Laguerre–Conway ($n = 5$)** 3rd-order root finding (Conway 1986; Prussing & Conway 2013):
  $$F(\chi) = r_{v0}\chi^2 c_2(z) + (1 - \alpha r_0)\chi^3 c_3(z) + r_0\chi - \sqrt{\mu}\,\Delta t = 0, \qquad z = \alpha\chi^2$$
  $$\Delta\chi = \frac{n F}{F' + \operatorname{sgn}(F')\sqrt{\max\!\big(0, (n-1)^2 (F')^2 - n(n-1) F F''\big)}}$$
  Converges in 2–3 iterations even at $e = 0.99$, exact parabolic $e = 1.0$, and hyperbolic $e = 1.5$.
- **Rein & Tamayo (2015, `WHFast` §2.3) incremental Gauss $(f-1, \dot{g}-1)$ update:**
  $$(f - 1) = -\frac{\chi^2}{r_0} c_2(z), \quad g = \Delta t - \frac{\chi^3}{\sqrt{\mu}} c_3(z), \quad \dot{f} = \frac{\sqrt{\mu}}{r r_0}\chi(z c_3(z) - 1), \quad (\dot{g} - 1) = -\frac{\chi^2}{r} c_2(z)$$
  $$\mathbf{r} = \mathbf{r}_0 + \big((f-1)\mathbf{r}_0 + g\mathbf{v}_0\big), \qquad \mathbf{v} = \mathbf{v}_0 + \big(\dot{f}\mathbf{r}_0 + (\dot{g}-1)\mathbf{v}_0\big)$$
  Eliminates catastrophic $1 - \text{tiny}$ cancellation during small substeps (critical in `float32`, where it cuts 100-year Wisdom–Holman drift by $2.5\times$) while preserving the symplectic Wronskian $f\dot{g} - g\dot{f} = 1$ to machine epsilon.

### 2.2 Wisdom–Holman Symplectic Map in Jacobi Coordinates (Wisdom & Holman 1991; Rein & Tamayo 2015)
For hierarchical N-body systems (central mass $m_0$ + bodies $1..N-1$), define cumulative masses $\eta_i = \sum_{j=0}^i m_j$, inner COM $\mathbf{R}_{i-1}$, and Jacobi coordinates $\mathbf{r}_i' = \mathbf{x}_i - \mathbf{R}_{i-1}$, $\mathbf{v}_i' = \mathbf{v}_i - \mathbf{V}_{i-1}$. Splitting $H = H_{\text{Kep}} + H_{\text{int}}$ with $\tilde{\mu}_i = G\eta_i$ yields an exact 2-body limit ($H_{\text{int}} \equiv 0$ for $N=2$) and Drift–Kick–Drift (DKD) step:
1. **Drift ($h/2$):** Advance $\mathbf{r}_0' \mathrel{+}= \frac{h}{2}\mathbf{v}_0'$ and propagate each $(\mathbf{r}_i', \mathbf{v}_i')$ analytically with `keplerPropagate` under $\tilde{\mu}_i = G\eta_i$.
2. **Kick ($h$):** Transform Jacobi $\to$ Cartesian, evaluate exact Cartesian accelerations $\mathbf{a}_i^{\text{cart}}$, and kick $\mathbf{v}_i' \mathrel{+}= h\big(\mathbf{a}_i^{\text{cart}} - \mathbf{A}_{i-1}^{\text{cart}} + \frac{G\eta_i}{|\mathbf{r}_i'|^3}\mathbf{r}_i'\big)$.
3. **Drift ($h/2$):** Second exact half-Kepler drift and transform back to Cartesian.

For general non-hierarchical N-body systems (3-body Figure-8 choreography, binary stars, Plummer globular clusters), pair with Velocity Verlet and Yoshida4 symplectic integrators.

### 2.3 3D Barnes–Hut Octree with Traceless Quadrupole Moments (Barnes & Hut 1986; Hernquist 1987; Springel 2005)
Flat arena-allocated `seq[OctNode[T]]` (reused via `setLen(0)`, zero steady-state allocations) storing node center, half-size, mass $M$, center of mass $\mathbf{r}_{\text{com}}$, and symmetric traceless quadrupole tensor $Q_{ij} = \sum_k m_k (3\Delta r_{k,i}\Delta r_{k,j} - |\Delta\mathbf{r}_k|^2\delta_{ij})$ assembled bottom-up via the parallel-axis theorem.
- Opening criterion (MAC): $(2\,\text{halfSize})^2 < \theta^2 |\mathbf{d}|^2$ where $\mathbf{d} = \mathbf{p} - \mathbf{r}_{\text{com}}$, with Plummer softening $r^2 = |\mathbf{d}|^2 + \epsilon^2$.
- Multipole acceleration from $\Phi(\mathbf{p}) = -\frac{G M}{r} - \frac{G}{2 r^5}\mathbf{d}^T \mathbf{Q}\mathbf{d}$:
  $$\mathbf{a}(\mathbf{p}) = -\nabla\Phi = -\frac{G M}{r^3}\mathbf{d} + \frac{G}{r^5}\mathbf{Q}\mathbf{d} - \frac{5 G}{2 r^7}(\mathbf{d}^T \mathbf{Q}\mathbf{d})\mathbf{d}$$
  At $\theta = 0.5$ on a 500-body Plummer cluster, quadrupole moments cut RMS force error by **$4.2\times$** (`5.174e-03 -> 1.234e-03`) over monopole-only Barnes–Hut.

### 2.4 Zonal Harmonics ($J_2, J_3, J_4$), Gravity-Gradient Torque & Variable-Mass Tsiolkovsky Thrusters
- **Zonal harmonics around arbitrary unit pole $\hat{\mathbf{p}}$** (Vallado 2013, Ch. 8.6; works in both Y-up and Z-up frames):
  $$U(\mathbf{r}) = -\frac{\mu}{r}\left[1 - \sum_{n=2}^{4} J_n\left(\frac{R_e}{r}\right)^n P_n(s)\right], \qquad s = \frac{\mathbf{r}\cdot\hat{\mathbf{p}}}{r}$$
  $$\mathbf{a}(\mathbf{r}) = -\nabla U = \frac{\mu}{r^3}\left[\left(-1 + \sum_{n=2}^4 J_n\left(\frac{R_e}{r}\right)^n\big((n+1)P_n(s) + s P_n'(s)\big)\right)\mathbf{r} - \left(\sum_{n=2}^4 J_n\left(\frac{R_e}{r}\right)^n r P_n'(s)\right)\hat{\mathbf{p}}\right]$$
  Analytical secular rates (Brouwer 1959): $\dot{\Omega} = -\frac{3}{2} J_2 (R_e/p)^2 n \cos i$, $\dot{\omega} = \frac{3}{4} J_2 (R_e/p)^2 n (5\cos^2 i - 1)$.
- **Gravity-gradient rigid-body torque** (Hughes 1986, Ch. 9):
  $$\boldsymbol{\tau}_{gg} = \frac{3\mu}{r^5}\,\mathbf{r} \times (\mathbf{I}_{\text{world}}\,\mathbf{r})$$
  Couples directly to `PhysicsWorld[T]` rigid body world inertia tensor. For a nadir-aligned principal inertia tensor $I_1 < I_2 < I_3$ in circular orbit of mean motion $n$, small pitch libration oscillates at exact frequency $\omega_{\text{pitch}} = n\sqrt{3(I_2 - I_1)/I_3}$.
- **Variable-mass Tsiolkovsky finite-burn thruster:** Exact substep impulse $\Delta v = v_e \ln(m_0 / (m_0 - \Delta m))$ with $v_e = I_{sp} g_0$, $\Delta m = \min(m_{\text{prop}}, u F_{\max}\Delta t / v_e)$ reproduces Tsiolkovsky's rocket equation to machine epsilon regardless of substep size.
- **Co-rotating exponential atmospheric drag:** $\rho(h) = \rho_0 e^{-(h-h_0)/H}$, $\mathbf{v}_{\text{rel}} = \mathbf{v} - \boldsymbol{\omega}_p \times \mathbf{r}$, $\mathbf{a}_{\text{drag}} = -\frac{1}{2}\rho(h)\frac{C_D A}{m}|\mathbf{v}_{\text{rel}}|\mathbf{v}_{\text{rel}}$.

### 2.5 Orbital Transfer & Rendezvous Solvers (Izzo 2015 Lambert + Clohessy–Wiltshire 1960)
- **Izzo (2015) Householder-3 Lambert solver** (*Celest. Mech. Dyn. Astr.* 121:1–15): Parameterizes single-rev elliptic/parabolic/hyperbolic transfers via $x \in (-1, \infty)$ with Battin 14-term hypergeometric series near $x = 1$ and 3rd-order Householder updates — converges in 1–2 iterations for 3D LEO $\to$ GEO transfers.
- **Clohessy–Wiltshire (1960) LVLH relative motion:** Exact $6\times 6$ analytical state-transition matrix $\Phi_{CW}(t; n)$ and closed-form 2-impulse rendezvous solver $\Delta\mathbf{v}_0 = -\Phi_{rv}^{-1}\Phi_{rr}\Delta\mathbf{r}_0$.

---

## 3. Cartograph Registry & Department Audit

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists — no astrodynamics/orbital department.
- **Library checked (`.cartograph/library/universal/`, 44 widgets):** `rg -i "orbit|kepler|nbody|n-body|barnes|octree|gravity|lambert|astro|spacecraft|symplectic" .cartograph/library --glob "widget.json"` matched only `universal-symplectic-integrators-nim` (single-particle Verlet/Yoshida4/RK4) and unrelated mentions in vehicle/ABA/view-factor widgets. **Zero orbital/Kepler/N-body/Barnes–Hut/Lambert widgets exist.**
- **Plan for Build Slice 52:** Author, validate, and check in NEW portable widget **`universal-orbital-nbody3d-nim` v1.0.0** (generic `T: SomeFloat`, zero external deps, zero steady-state allocations) and live-import it from `src/nim_physics/fields/orbital.nim` (advancing Gate 4 ledger from `44/44 live (100.0%)` to `45/45 live (100.0%)`).

---

## 4. Live Slot 0 Prototype Verification (`vault/prototypes/cycle204_orbital_nbody_proto.nim` & `cycle204_orbital_extended_proto.nim`)

Compiled and executed on Nim 2.4.4 (`-d:release -d:nimAllocStats`, `--mm:arc` and `--mm:orc`, `float64` and `float32` — ARC and ORC bit-identical across all checks):

| Check | `float64` Measured | `float32` Measured | Notes |
|---|---|---|---|
| Universal Kepler sweep ($e \in [0, 1.5]$ incl. $0.99, 1.0$) | `maxDE=7.714e-16`, `maxDH=4.174e-16`, `maxDEcc=3.548e-15`, `maxW=6.661e-16` (3 iters @ $e=0.99$) | `maxDE=2.968e-06`, `maxDH=8.873e-07`, `maxDEcc=6.977e-06`, `maxW=9.537e-07` (2 iters) | Singularity-free elliptic/parabolic/hyperbolic |
| Sun–Jupiter–Saturn 100 yr ($h=0.05$ yr) | WH `1.892e-08` (`dL=3.607e-16`) vs Verlet `8.323e-07` (**44.0x**) | WH `9.842e-06` (naive `f`) -> improved by incremental `(f-1, gdot-1)` | Exact Jacobi DKD |
| Sun–Jupiter–Comet ($e=0.9$, 10 yr, incremental Gauss) | WH `1.091e-12` vs Verlet `3.515e-06` (**3,221,343x**), `(0, 0)` allocs | WH `3.858e-06` vs Verlet `3.987e-06` (**1.0x**), `(0, 0)` allocs | Rein–Tamayo `(f-1, gdot-1)` fixes `f32` cancellation |
| 3-Body Figure-8 Choreography (1 period, 2000 steps) | `returnErr=1.272e-05`, `|dE/E0|=9.618e-11` | `returnErr=1.342e-05`, `|dE/E0|=1.667e-06` | Chenciner & Montgomery (2000) |
| Barnes–Hut 3D Octree ($N=500$ Plummer, $\theta=0.5$) | Mono RMS `5.174e-03`, Quad RMS `1.234e-03` (**4.2x gain**) | Mono RMS `5.174e-03`, Quad RMS `1.234e-03` (**4.2x gain**) | Parallel-axis traceless quadrupole verified |
| Zonal $J_2/J_3/J_4$ gradient FD & Sun-sync LEO | `gradFD=7.381e-10`, `dOmega=0.0678` vs `0.0676 deg/orb` (`3.656e-03`), `|dE/E0|=4.653e-14` | `gradFD=2.427e-04`, `dOmega=0.0678 deg/orb` (`3.601e-03`), `|dE/E0|=1.050e-05` | Conservative gradient + Brouwer $J_2$ regression |
| Izzo (2015) Lambert (3D inclined LEO $\to$ GEO) | **2 iters**, `posRelErr=1.816e-14`, `velRelErr=2.369e-14` | **1 iter**, `posRelErr=4.324e-05`, `velRelErr=4.008e-05` | Round-trip verified via Kepler propagator |
| Gravity-gradient pitch libration ($\theta_0=0.02$ rad) | `omegaMeas=1.524381e-03` vs `1.524533e-03` (`relErr=9.990e-05`) | `relErr=9.942e-05` | Exact $O(\theta_0^2/4)$ nonlinear pendulum shift |
| CW LVLH 2-impulse rendezvous (541 m $\to$ 0, 20 min) | Nonlinear Kepler miss `0.0283 m` (`0.0052%`) | Nonlinear Kepler miss `1.1180 m` (`0.2067%`) | Validated against full nonlinear 2-body dynamics |
| Tsiolkovsky finite burn ($m_0=4000\to 1000$ kg) | `v=4350.369151 m/s` (`relErr=5.017e-15`) | `relErr=1.369e-05` | Exact substep $\ln(m_0/(m_0-\Delta m))$ impulse |

---

## 5. Key Findings & Next Step (Cycle 205, Slot 1)

1. **Incremental Gauss $(f-1, \dot{g}-1)$ is mandatory for `float32` Wisdom–Holman:** Naive $f = 1 - \chi^2 c_2 / r_0$ loses ~4–5 bits per small substep in `float32`; Rein & Tamayo's incremental form cuts drift by $2.5\times$ and keeps steady-state allocations strictly `(0, 0)`.
2. **Next (Cycle 205, Slot 1):** Prototype and live-verify **end-to-end `PhysicsWorld[T].step()` rigid-body spacecraft coupling** (zonal $J_2$ gravity + gravity-gradient torque on a rotating rigid satellite with `Quat[T]` world inertia tensor + variable-mass finite-burn thruster updating `BodyCold.invMass` + co-rotating atmospheric drag + orbital elements $\leftrightarrow$ Cartesian conversion), plus test Barnes–Hut $O(N \log N)$ scaling & $\theta$ sweep up to $N = 2000$ and Lagrange $L_4$ Trojan stability!

---

## References
- Barnes, J. & Hut, P. (1986). *A hierarchical $O(N \log N)$ force-calculation algorithm.* Nature 324, 446–449.
- Bate, R. R., Mueller, D. D., & White, J. E. (1971). *Fundamentals of Astrodynamics.* Dover.
- Brouwer, D. (1959). *Solution of the problem of artificial satellite theory without drag.* Astronomical Journal 64, 378–397.
- Chenciner, A. & Montgomery, R. (2000). *A remarkable periodic solution of the three-body problem in the case of equal masses.* Annals of Mathematics 152(3), 881–901.
- Clohessy, W. H. & Wiltshire, R. S. (1960). *Terminal guidance system for satellite rendezvous.* J. Aerospace Sciences 27(9), 653–658.
- Conway, B. A. (1986). *An improved algorithm due to Laguerre for the solution of Kepler's equation.* Celestial Mechanics 39, 199–211.
- Hernquist, L. (1987). *Performance characteristics of tree codes.* ApJS 64, 715–734.
- Hughes, P. C. (1986). *Spacecraft Attitude Dynamics.* Wiley (Dover ed. 2004).
- Izzo, D. (2015). *Revisiting Lambert's problem.* Celestial Mechanics and Dynamical Astronomy 121(1), 1–15.
- Rein, H. & Tamayo, D. (2015). *WHFast: a fast and unbiased implementation of a symplectic Wisdom–Holman integrator for long-term gravitational simulations.* MNRAS 452(1), 376–388.
- Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications*, 4th ed. Microcosm Press.
- Wisdom, J. & Holman, M. (1991). *Symplectic maps for the N-body problem.* Astronomical Journal 102, 1528–1538.
