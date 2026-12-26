# Note 222 — Cycle 221 (Slot 1, Build Slice 56 Research): Static Elastic Catenary Re-derivation & Verification, XPBD Tension-Only Prototype, Morison/Seabed/Fairlead Design Deepening

- **Cycle:** 221 (Slot 1 — Research, live prototype & coupling audit; upcoming Build Slice 56, EVEN = Creative Physics track, built at Cycle 223)
- **Date:** 2026-12-26
- **Prior note:** Note 221 (Cycle 220, Slot 0) — topic selection, draft API, draft gates `S56-1..S56-12`
- **Scratch / committed evidence:** `vault/prototypes/cycle221_catenary_closed_form_check.py`, `vault/prototypes/cycle221_catenary_worked_example.py`, `vault/prototypes/cycle221_mooring_xpbd_proto.nim`, `vault/prototypes/cycle221_mooring_seabed_damping_proto.nim` (includes the first prototype), and captured output `vault/prototypes/cycle221_mooring_proto_output.txt`. All ran outside `src/`; nothing under `src/`, `tests/` or `.cartograph/` changed.

---

## 1. Sources actually fetched this cycle

1. **MAP++ 1.15 documentation, "Theory"** — http://map-plus-plus.readthedocs.io/en/latest/theory.html (fetched). Gives the elastic free-hanging profile $x(s), z(s)$ in terms of horizontal tension $H$ and anchor vertical force $V_a$, the end-to-end forms for $l$ and $h$, the seabed-touchdown profile with laid length $L_B$ and seabed friction coefficient $C_B$, and the tension $T_e(s)$.
2. **OrcaFlex documentation, "Line theory: Analytic catenary"** — https://www.orcina.com/webhelp/OrcaFlex/Content/html/Linetheory,Analyticcatenary.htm (fetched). Suspended-line equations in end-tangent form, laid-down section with slope and axial friction, and the statement that the analytic model assumes friction acting toward the anchor (no history).
3. **MIT OpenCourseWare 2.019, Lecture 13 "Mooring Dynamics (II)"**, Spring 2011 — https://www.ocw.mit.edu/courses/2-019-design-of-ocean-systems-spring-2011/0d0caa7a8c2fb697e4507b2be378a925_MIT2_019S11_MD2.pdf (downloaded and rendered to PNG; the formulas were read from the page images, which avoids last cycle's scrambled text extraction).
4. **MoorDyn 2.3.1 documentation**: "Input Files" (https://moordyn.readthedocs.io/en/latest/inputs.html), "Troubleshooting" (https://moordyn.readthedocs.io/en/latest/troubleshooting.html), "Features and References" (https://moordyn.readthedocs.io/en/latest/references.html) (fetched).
5. **Macklin, Müller & Chentanez (2016), "XPBD: Position-Based Simulation of Compliant Constrained Dynamics"**, author PDF http://mmacklin.com/xpbd.pdf (downloaded; damping section Eqs. 19–26 read).

**Not obtained:** Jonkman's 2007 NREL thesis (NREL and OSTI downloads failed from the box: TLS "broken pipe" / unexpected EOF with curl and Python; the `httpFetch` tool returned only a truncated PDF). Irvine's *Cable Structures* was not fetched. Neither is cited below. MAP++ documents the same quasi-static catenary formulation used by NREL's mooring tools, and its equations are clean.

---

## 2. Static elastic catenary — closed forms

Notation: $s$ = **unstretched** arc length from the lower end; $w$ = submerged weight per unit unstretched length; $EA$ = axial stiffness; $H$ = horizontal tension (constant along a freely suspended line with no horizontal distributed load); $V(s) = V_a + w s$ = vertical tension; $T(s) = \sqrt{H^2 + V(s)^2}$.

### 2.1 Derivation (independent of the sources)
Local equilibrium gives $\tan\theta = V(s)/H$ and $T = H/\cos\theta$. With linear elasticity the stretched element is $\mathrm{d}s\,(1 + T/EA)$, so
$$\frac{\mathrm{d}x}{\mathrm{d}s} = \cos\theta\left(1 + \frac{T}{EA}\right) = \frac{H}{T} + \frac{H}{EA}, \qquad \frac{\mathrm{d}z}{\mathrm{d}s} = \sin\theta\left(1 + \frac{T}{EA}\right) = \frac{V}{T} + \frac{V}{EA}.$$
Integrating with $T = \sqrt{H^2 + (V_a + ws)^2}$ gives the MAP++ free-hanging equations:
$$x(s) = \frac{H}{w}\left[\sinh^{-1}\!\frac{V_a + ws}{H} - \sinh^{-1}\!\frac{V_a}{H}\right] + \frac{Hs}{EA}$$
$$z(s) = \frac{H}{w}\left[\sqrt{1 + \left(\frac{V_a + ws}{H}\right)^2} - \sqrt{1 + \left(\frac{V_a}{H}\right)^2}\right] + \frac{1}{EA}\left(V_a s + \frac{w s^2}{2}\right)$$
The elastic horizontal increment is $Hs/EA$ because $\cos\theta\,T = H$ is constant. End forces: $V_a = V - wL$ and $H_a = H$.

OrcaFlex writes the same relations with end tangents $t_b = V_a/H$ and $t_t = t_b + w l/H$:
$$x_t - x_b = l\left\{\frac{1}{t_t - t_b}\ln\frac{t_t + \sqrt{1+t_t^2}}{t_b + \sqrt{1+t_b^2}} + \frac{H}{EA}\right\},\quad z_t - z_b = l\left\{\frac{\sqrt{1+t_t^2} - \sqrt{1+t_b^2}}{t_t - t_b} + \frac{H}{EA}\frac{t_b + t_t}{2}\right\}.$$

### 2.2 Seabed touchdown (gravity anchor, flat frictionless seabed)
At the touchdown point the line leaves the seabed horizontally, so $V_a = 0$ and $s$ is measured from touchdown:
$$x(s) = \frac{H}{w}\sinh^{-1}\!\frac{ws}{H} + \frac{Hs}{EA}, \qquad z(s) = \frac{H}{w}\left[\sqrt{1 + \left(\frac{ws}{H}\right)^2} - 1\right] + \frac{w s^2}{2EA}.$$
This is MAP++'s bottom case with $C_B = 0$. With laid unstretched length $L_B$, MAP++ gives for the anchor-to-fairlead span $l$ and fairlead height $h$:
$$l = L_B + \frac{H}{w}\ln\!\left[\frac{V}{H} + \sqrt{1 + \left(\frac{V}{H}\right)^2}\right] + \frac{HL}{EA}, \qquad h = \frac{H}{w}\left[\sqrt{1 + \left(\frac{V}{H}\right)^2} - 1\right] + \frac{V^2}{2EA\,w}, \qquad V = w(L - L_B).$$
(The $\ln$ form equals $\sinh^{-1}$.) MAP++ tension: on the laid part $T_e = \max[H + C_B w (s - L_B), 0]$; on the suspended part $T_e = \sqrt{H^2 + [w(s - L_B)]^2}$.

**Relations between horizontal and fairlead tension.**
- Vertical fairlead force: $T_z = w\,l_s$ with $l_s = L - L_B$ the suspended unstretched length (vertical equilibrium; elasticity does not change it).
- Fairlead tension: $T_f = \sqrt{H^2 + T_z^2}$, hence $l_s = \sqrt{T_f^2 - H^2}/w$.
- Inelastic: $T_f = H + w h$, i.e. $H = T_f - wh$.
- **Elastic** (MIT Lecture 13, derived here): from $z(l_s) = h$ and $w l_s = \sqrt{T_f^2 - H^2}$,
$$h = \frac{T_f - H}{w} + \frac{T_f^2 - H^2}{2\,EA\,w} \;\Longrightarrow\; H = EA\sqrt{\left(\frac{T_f}{EA} + 1\right)^2 - \frac{2wh}{EA}} - EA.$$
- Inelastic suspended length for a gravity anchor: $l_{min} = h\sqrt{2T_{max}/(wh) - 1} = h\sqrt{1 + 2H/(wh)}$; horizontal scope $x = (H/w)\sinh^{-1}(w l_{min}/H)$; elastic scope $x = (H/w)\sinh^{-1}(w l_{min}/H) + H l_{min}/EA$.

**Load–excursion (anchor-to-fairlead horizontal distance $X$), frictionless seabed.**
- Inelastic (MIT): $X = L - h\sqrt{1 + 2H/(wh)} + (H/w)\cosh^{-1}(1 + wh/H)$.
- Elastic (derived): $X = (L - l_s)\left(1 + \frac{H}{EA}\right) + \frac{H}{w}\sinh^{-1}\frac{w l_s}{H} + \frac{H l_s}{EA}$, with $l_s$ from $z(l_s) = h$.
- Inelastic restoring coefficient, derived by differentiating $X(H)$:
$$C_{11} = \frac{\mathrm{d}H}{\mathrm{d}X} = \frac{w}{\cosh^{-1}\!\left(1 + \frac{wh}{H}\right) - 2\left(1 + \frac{2H}{wh}\right)^{-1/2}}.$$
  The MIT slide's typeset $C_{11}$ has an ambiguous exponent layout; the expression above is the one that matches finite differences (§3).

**Coordinate note on MIT p.2.** The slide writes $z + h = (T_H/\omega)[\cosh(\omega x/T_H) - 1]$ and $T = T_H + \omega h + (\omega + \rho g A) z$, with $z$ measured from the waterline (positive up, seabed at $z = -h$) and $\omega$ the in-air weight per length. Height above the seabed is $z + h$, which is the form Note 221 quoted as $z$. Use "height above seabed" and submerged weight $w$ consistently in Slice 56.

---

## 3. Numerical verification (computed, not copied)

Script: `vault/prototypes/cycle221_catenary_closed_form_check.py`.

**3.1 Closed form vs direct ODE integration.** RK4 integration (200,000 steps) of $\mathrm{d}x/\mathrm{d}s = H/T + H/EA$, $\mathrm{d}z/\mathrm{d}s = V/T + V/EA$:

| H (N) | Va (N) | w (N/m) | EA (N) | L (m) | closed-form (x, z) | max abs diff vs RK4 |
|---|---|---|---|---|---|---|
| 1.4893e6 | 0 | 828 | 1e9 | 300.9 | (299.990665, 25.037406) | 4.1e-11 |
| 2.0e5 | -3.0e4 | 828 | 5e7 | 400 | (327.090323, 193.496293) | 1.9e-10 |
| 5.0e4 | 2.0e4 | 500 | 1e7 | 150 | (101.546305, 107.868309) | 7.5e-11 |
| 1.0e3 | 0 | 100 | 1e30 | 50 | (23.124383, 40.990195) | 1.3e-11 |

OrcaFlex tangent form vs MAP++ form on the same four cases: max difference 1.1e-13.

**3.2 MIT elastic relations.** For each $(T_f, EA)$, $H$ from the MIT elastic formula was compared with an independent bisection on the height equation using $l_s = \sqrt{T_f^2 - H^2}/w$:

| T_f (N) | EA (N) | h (m) | H (MIT) | H (bisection) | l_s (MIT) | z(l_s) | x scope (MIT) = closed form |
|---|---|---|---|---|---|---|---|
| 1.510e6 | 1e9 | 25 | 1,489,330.997 | 1,489,330.997 | 300.70568 | 25.000000 | 299.77014 |
| 1.510e6 | 1e8 | 25 | 1,489,605.872 | 1,489,605.872 | 298.71314 | 25.000000 | 301.80699 |
| 1.510e6 | 1e12 | 25 | 1,489,300.031 | 1,489,300.031 | 300.92930 | 25.000000 | 299.54323 |
| 3.0e5 | 2e7 | 60 | 270,421.801 | 270,421.801 | 259.78491 | 60.000000 | 254.22176 |

**3.3 MIT worked examples, recomputed.**
- $T_{max} = 1510$ kN, $w = 828$ N/m, $h = 25$ m: $l_{min} = 300.9295$ m, $H = 1{,}489{,}300$ N, $T_z = 249{,}169.6$ N, **$x = 299.5430$ m**. The slide prints $l_{min} = 300.93$, $T_H = 1489$ kN, $T_z = 249$ kN, $x = 300$ m; its $x$ uses the rounded $l_{min} = 301$ (which gives 299.612 m) and is rounded to 300 m. **Use 299.543 m as the regression value.**
- $x = 270$ m, $w = 828$ N/m, $h = 25$ m: solving $h = (H/w)[\cosh(wx/H) - 1]$ gives **$H = 1{,}210{,}658$ N**, $T = 1{,}231{,}358$ N, $l_{min} = 271.537$ m, $T_z = 224{,}833$ N. The slide prints $T_H = 1200$ kN, $T = 1221$ kN, $l_{min} = 271$ m, $T_z = 224$ kN; at $H = 1200$ kN the height would be 25.223 m, not 25 m. **Use the recomputed values.**

**3.4 Seabed case.** $w = 828$ N/m, $h = 25$ m, $L = 600$ m, $EA = 10^{30}$ (inelastic limit): MAP++ anchor-to-fairlead $l$ equals MIT inelastic $X$ exactly: H = 5e4 → 592.841911 m; H = 2e5 → 596.265845 m; H = 1.4893e6 → 598.613484 m. With $EA = 10^9$: elastic $X$ = 592.87254, 596.38701, 599.51017 m, and MAP++ $l$ equals the derived elastic $X$ in each case; $h$ recovered = 25.000000 m; $V = w l_s$.

**3.5 Restoring coefficient.** Derived $C_{11}$ vs central finite difference of inelastic $X(H)$: H = 5e4 → 15,649.268 vs 15,649.268 N/m; H = 2e5 → 110,416.560 vs 110,416.558 N/m; H = 1.4893e6 → 2,157,209.8 vs 2,157,207.2 N/m.

---

## 4. Worked numeric example (computed in `cycle221_catenary_worked_example.py`)

Chain-like line on a flat seabed: fairlead height above seabed $h = 100$ m, unstretched length $L = 400$ m, submerged weight $w = 1500$ N/m, $EA = 10^9$ N, frictionless seabed. For each anchor-to-fairlead distance $X$, $H$ is found by bisection on the elastic $X(H)$.

| X (m) | H elastic (N) | suspended l_s (m) | laid L_B (m) | T_z = w l_s (N) | fairlead T (N) | suspended scope x (m) | H inelastic (N) |
|---|---|---|---|---|---|---|---|
| 310 | 4,671.56 | 103.059 | 296.941 | 154,589.0 | 154,659.6 | 13.058 | 4,677.96 |
| 330 | 27,679.27 | 116.996 | 283.004 | 175,494.5 | 177,663.9 | 46.988 | 27,714.85 |
| 350 | 90,355.99 | 148.466 | 251.534 | 222,699.1 | 240,331.2 | 98.443 | 90,603.26 |
| 370 | 322,585.54 | 230.188 | 169.812 | 345,281.5 | 472,525.9 | 200.133 | 326,163.58 |

Lift-off (whole line suspended, $l_s = L$): $H = 1{,}126{,}531.73$ N at $X = 383.6108$ m. Beyond that the touchdown formulas do not apply (at X = 385 and 395 m the touchdown solve returns negative laid length, which flags lift-off).

Profile at $X = 350$ m ($H = 90{,}355.989$ N, touchdown at $x = 251.5567$ m, fairlead angle $67.916^\circ$ from horizontal):

| s from anchor (m) | x (m) | height above seabed (m) | T(s) (N) |
|---|---|---|---|
| 0 | 0.000 | 0.0000 | 90,355.99 |
| 100 | 100.009 | 0.0000 | 90,355.99 |
| 200 | 200.018 | 0.0000 | 90,355.99 |
| 300 | 295.910 | 17.0787 | 115,971.38 |
| 400 | 350.000 | 100.0000 | 240,331.19 |

Elastic restoring stiffness $\mathrm{d}H/\mathrm{d}X$ at X = 350 m: 5,211.057 N/m (inelastic formula at the same H: 5,222.860 N/m).

Second reference case (suspended, both ends fixed, used by the Nim prototype): ends $(-60, 0, 0)$ and $(60, 15, 0)$, $L = 150$ m, $w = 500$ N/m, $EA = 10^8$ N. Damped Newton with backtracking gives $H = 25{,}639.968538$ N, $V_a = -32{,}952.022789$ N (check $x(L) = 120.000000000$, $z(L) = 15.000000000$). End tensions $T_A = 41{,}752.171$ N, $T_B = 49{,}248.760$ N; lowest point at $s = 65.9040$ m, $(x, y) = (-5.14517, -32.23526)$. Plain Newton without line search diverged from the naive initial guess, so the widget solver should use backtracking or a bracketed method.

---

## 5. Live prototype: tension-only XPBD line (standalone Nim, f64, ARC and ORC)

`vault/prototypes/cycle221_mooring_xpbd_proto.nim` and `cycle221_mooring_seabed_damping_proto.nim`. Lumped nodes, red-black Gauss–Seidel, symplectic Euler prediction, XPBD distance constraints. ARC and ORC outputs are identical for both programs.

**Sign convention found by the prototype.** With the standard XPBD update $\Delta\lambda = (-C - \tilde\alpha\lambda)/(\sum w + \tilde\alpha)$, a stretched segment ($C > 0$) produces $\Delta\lambda < 0$. **Tension is $-\lambda/h^2$**, and the tension-only clamp is $\lambda \leftarrow \min(0, \lambda + \Delta\lambda)$. The first run clamped $\lambda \ge 0$ and every segment went slack (zero tension). The widget API should store a non-negative tension multiplier to avoid this trap.

**5.1 Suspended catenary, settled with velocity damping 0.01 per substep, 4 substeps per 1/60 s, iterations = 4N:**

| N | RMS node error (m) | max error (m) | RMS / sag (47.235 m) | last-segment tension (N) | analytic T at last-segment midpoint (N) | rel. diff |
|---|---|---|---|---|---|---|
| 8 | 0.19560 | 0.32593 | 0.42% | 45,238.80 | 45,312.396 | -1.62e-3 |
| 16 | 0.04994 | 0.08208 | 0.106% | 47,245.49 | 47,263.449 | -3.80e-4 |
| 32 | 0.01266 | 0.02052 | 0.0268% | 48,247.62 | 48,252.085 | -9.25e-5 |
| 64 | 0.00319 | 0.00516 | 0.0068% | 48,748.31 | 48,749.448 | -2.34e-5 |
| 128 | 0.00081 | 0.00131 | 0.0017% | 48,998.55 | 48,998.864 | -6.4e-6 |

Observed spatial order ≈ 1.97–1.99 (error ratio ≈ 4 per doubling of N). Without damping the line keeps swinging (max node speed 1–6 m/s after 120 s) and errors are 1–4 m, so static gates must settle the line (drag or damping) and check a velocity threshold.

**5.2 Substep invariance of the static shape** (N = 32, 64 iterations, dt = 1/60 s): RMS error 0.01434, 0.01267, 0.01266, 0.01265, 0.01265 m for 1, 2, 4, 8, 16 substeps. The XPBD compliance gives a substep-independent static stiffness.

**5.3 Vertical hanging line** (top fixed, bottom free, L = 50 m, w = 500 N/m, EA = 1e6 N, N = 20): stretched length 50.625000 m vs $L + wL^2/(2EA) = 50.625000$ m (relative error of the stretch -1.6e-13 at 1 substep, 1.6e-11 at 4). Top-segment tension 24,375.000 N = $wL - w l_0/2$: the top segment carries everything except the fixed top node's half-segment mass. End-segment tensions therefore sit at segment midpoints; compare them with $T(s)$ at the midpoint, and get the fairlead force from the attachment multiplier.

**5.4 Seabed touchdown** (anchor $(0,-20)$, L = 100 m, w = 500 N/m, EA = 1e8 N, node radius 0, projection to $y \ge -20$):

| span (m) | N | mu | RMS error vs analytic (m) | max error (m) | max penetration (m) | last-seg tension sim (N) | analytic fairlead T (N) |
|---|---|---|---|---|---|---|---|
| 90 | 20 | 0 | 0.03161 | 0.08644 | 0 | 14,725.652 | 16,026.014 |
| 90 | 40 | 0 | 0.00749 | 0.02034 | 0 | 15,416.500 | 16,026.014 |
| 90 | 80 | 0 | 0.00169 | 0.00481 | 0 | 15,733.224 | 16,026.014 |
| 90 | 40 | 0.5 | 0.00754 | 0.02049 | 0 | 15,416.311 | 16,026.014 |
| 95 | 40 | 0 | 0.00259 | 0.00470 | 0 | 41,675.214 | 42,098.746 |
| 95 | 80 | 0 | 0.00073 | 0.00203 | 0 | 41,899.977 | 42,098.746 |

Analytic for span 90: H = 6,027.117 N, l_s = 29.6990 m, L_B = 70.3010 m. Span 95: H = 32,102.455 N, l_s = 54.4697 m, L_B = 45.5303 m. Dropping the line from straight onto the seabed with mu = 0.5 gave nearly the same shape as mu = 0, because laid nodes hardly slide after landing. **Friction gates need a horizontal pull after touchdown**, not just settling.

**5.5 Slack / compression.** A horizontal 20 m line with ends moved to 10 m apart sagged to lowest y = -7.994 m with zero compressive multipliers (count 0). The instantaneous end move produced a transient peak segment tension of 4.65e6 N (a snap from an inconsistent initial state), which shows initialisation must use the catenary/slack profile rather than teleporting ends.

**5.6 Segment damping.** XPBD damping with $\beta = BA/l_0 = \zeta\sqrt{EA\,m'}$ ($m'$ = mass per length) left the released line swinging: late speed (50–60 s) 5–10 m/s for $\zeta$ = 0, 0.1, 1.0, EA 1e8 and 1e10, 1 or 4 substeps. All runs stayed finite, including EA = 1e10 with one substep of 1/60 s. Axial damping does not damp transverse swing; hydrodynamic drag does that. Segment damping targets axial discretisation resonance.

---

## 6. Design deepening

### 6.1 Tension-only XPBD segment with damping
- Constraint $C_e = |x_b - x_a| - l_e$, compliance $\alpha_e = l_e/EA$, $\tilde\alpha = \alpha_e/h^2$.
- Damping (XPBD paper Eqs. 22–26): $\tilde\beta = h^2\beta$, $\gamma = \tilde\alpha\tilde\beta/h = \alpha_e\beta/h$,
$$\Delta\lambda = \frac{-C - \tilde\alpha\lambda - \gamma\,\nabla C\cdot(x - x^n)}{(1+\gamma)\,(w_a + w_b) + \tilde\alpha},$$
then clamp the accumulated $\lambda \le 0$ (tension-only). $\beta$ is a damping stiffness: segment dashpot coefficient $\beta_e = BA/l_e$, and for a target segment damping ratio $BA = \zeta\,l_e\sqrt{EA\,m'}$ (MoorDyn troubleshooting), so $\beta_e = \zeta\sqrt{EA\,m'}$.
- Stability: the constraint solve is implicit, so stiff EA does not impose the explicit limit $\Delta t < 2\pi/\omega_n$ with $\omega_n = 2(N/L)\sqrt{EA/m'}$ (MoorDyn). The prototype stayed finite at EA = 1e10 and h = 1/60 s. Accuracy still depends on iterations: Gauss–Seidel propagates tension about one segment per sweep, so budget iterations proportional to N (the prototype used 4N) or add a per-line iteration floor.
- Static results are substep-invariant (§5.2). Report tension as the substep average of $-\lambda/h^2$ if output is sampled per step.

### 6.2 Morison drag and added mass per node, against the real marine API
Checked in `cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib.nim` (md5 identical to `.cartograph/library/universal/universal-marine-hydro3d-nim/src/marine_hydro3d_lib.nim`):
- `func evalWaveKinematics*[T: SomeFloat](env: MarineEnv[T]; p: MarVec3[T]; t: T; useWheeler: bool = true): WaveKinematics[T]` returns `eta`, `vel`, `accel`, `pDyn`, `normal`. **Direct reuse** for fluid velocity and acceleration at each cable node.
- `func evalWaveSurface*[T: SomeFloat](env: MarineEnv[T]; x, z, t: T)` returns `eta` for partial-submergence tests.
- `func wheelerZ*[T: SomeFloat](y, waterY, eta, depth: T): T`.
- `func initMarineEnv*[T: SomeFloat](waterY = 0; rho = 1025; g = 9.81; depth = 1e6): MarineEnv[T]`; seabed plane $y = waterY - depth$.
- `func evalMorisonWrench*[T: SomeFloat](mor: MorisonParams[T]; rho: T; vRelBody, wRelBody: MarVec3[T]; subFrac: T = 1): MarineWrench[T]` is an **isotropic hull drag** (linear + quadratic, plus angular damping) with no normal/tangential split and no inertia term. **It is not reusable for cable segments**; the cable widget implements its own slender-body Morison load. Only the kinematics and environment are reused.

Per node $k$ with attributed length $l_k$ and unit tangent $\hat q_k$ (average of adjacent segments):
- $v_r = u - v_k$, $v_{r,q} = (v_r\cdot\hat q)\hat q$, $v_{r,n} = v_r - v_{r,q}$.
- Drag: $F_D = \tfrac12\rho\, d\, l_k\, C_{dn}\,|v_{r,n}|\,v_{r,n} + \tfrac12\rho\, \pi d\, l_k\, C_{dt}\,|v_{r,q}|\,v_{r,q}$. MoorDyn inputs define $C_{dn}$ on frontal area $d\,l$ and $C_{dt}$ on surface area $\pi d l$, which fixes the convention left open in Note 221.
- Inertia: Froude–Krylov/inertia $\rho V_k(\dot u + C_a\,\dot u_n)$ and added mass $-\rho V_k C_a \dot v_n$ (normal), with $V_k = (\pi d^2/4) l_k$. Recommended: lump normal added mass into an anisotropic nodal mass $M_k = m_k I + \rho V_k C_{an}(I - \hat q\hat q^T) + \rho V_k C_{at}\,\hat q\hat q^T$ and apply $\rho V_k(1 + C_a)$ fluid-inertia forces explicitly. For light synthetic lines $\rho V_k$ can exceed $m_k$, so the added mass must be in the mass used by the constraint solve. Anisotropic inverse mass makes the distance constraint use $n^T M^{-1} n$; v1 may use the isotropic approximation $m_k + \rho V_k C_{an}$ if the prototype shows acceptable error. Decide in Slot 2.
- Partial submergence: scale by submerged fraction from node depth vs local $\eta$.

### 6.3 Seabed contact and friction
- Unilateral projection of nodes to $y \ge y_{bed} + r$ (prototype: zero penetration in all seabed runs).
- Friction: positional Coulomb on the tangential displacement within the substep, $|\Delta x_t| \le \mu\,\Delta y_n$, as in the prototype. Split the tangential displacement into axial (along node tangent projected on the seabed) and transverse parts with $\mu_{axial}$ and $\mu_{transverse}$ (MoorDyn v2 seabed friction is Coulomb with separate coefficients, per Note 221's Housner et al. citation).
- Static friction makes the laid-line state history dependent; OrcaFlex notes its analytic catenary assumes friction toward the anchor and has no history. So analytic seabed references apply to the frictionless case or to a monotone pull; friction gates should compare against inequalities (no motion below $\mu N$) rather than a unique profile.

### 6.4 Fairlead coupling to rigid bodies (actual `world.nim` integration points)
- `stepPreSolveFieldsSubstep` (world.nim L5884) runs marine at L5889; `stepMarineSubstep` (L5002) reads `t = w.marineSystem.time` (L5010) and advances `w.marineSystem.time += h` at L5226.
- `stepPostSolveSubsystemsSubstep` (L5894–5899) runs articulations, `stepCosseratRodsSubstep` and MLS-MPM. It is called from `runSerialSubsteps` at L6094 and after `substepTeamWorker` at L6601, after position integration and relaxation. **Insert mooring stepping here.**
- **Wave-time sampling:** at post-solve time, `marineSystem.time` has already advanced by $h$, while hulls sampled the substep-start time. Cable nodes should sample `marineSystem.time - h` when the marine system is active, identically in all 3 kernels.
- Attachment template: `solveRodAttachmentWorld` (L3753–3796) uses `liveBodyPoseForRod` (pos + deltaPos, rotation from deltaRotVec), builds $K = (w_{node} + w_{body})I - [r]_\times I_b^{-1}[r]_\times$, adds compliance$/h^2$ on the diagonal, solves the 3×3 SPD system, and applies the body correction through `applyBodyPosCorrectionForRod` (L3739), which updates deltaPos, linVel, deltaRotVec, angVel and wakes sleeping islands. A cable fairlead is a pin (no orientation), so only the positional part is needed. The fairlead force is the accumulated attachment multiplier divided by $h^2$.
- `hasActivePostSolveSubsystems` (L5891) and `canRunIslandParallel` (L5901) must include active mooring lines.
- `snapshot.nim` optional-subsystem guards (cosserat at L313/L325, marine at L320/L332) and `worldStateHash` (rods L6629, marine L6642) need matching mooring entries.

### 6.5 Refined gate tolerances (proposals for the Slot 2 freeze)
- **S56-1 suspended catenary:** RMS node error ≤ 0.5% of sag at N = 8, ≤ 0.05% at N = 32, ≤ 0.005% at N = 128 (prototype: 0.42%, 0.0268%, 0.0017%); convergence order ≥ 1.8 via `estimateConvergenceOrder`. Segment tension vs analytic midpoint tension within 0.2% at N = 8 and 0.02% at N = 32. Settled when max node speed < 1e-8 m/s.
- **S56-2 seabed touchdown:** RMS error ≤ 0.1% of depth at N = 40 (prototype span 90: 0.00749 m / 20 m = 0.037%); penetration = 0 within 1e-9 m (f64). Compare $T_z = w l_s$, $T_f = \sqrt{H^2 + T_z^2}$ within 1% at N = 40. Use the §4 table (X = 310..370 m) and the recomputed MIT values (x = 299.543 m; H = 1,210,658 N), not the slide's rounded numbers.
- **S56-3 tension-only:** accumulated segment multipliers never on the compressive side; tolerance 0.
- **S56-4 vertical stretch:** stretched length vs $L + wL^2/(2EA)$ within 1e-9 relative (f64); top segment tension = $wL - wl_0/2$.
- **S56-8 moored body offset:** equilibrium $H(X)$ from the elastic load–excursion curve within 1%; restoring slope within 2%.
- **S56-11 substeps:** static shape difference across substeps {1, 2, 4, 8, 16} ≤ 0.01% of sag (prototype N = 32: 0.01434 → 0.01265 m).

---

## 7. Cartograph re-check

- Links present: `.cartograph/library` → Widget_Library, `.cartograph/departments` → Departments. Nothing edited.
- Library: 47 widgets under `universal/`. Departments: only `woodworking` (Python/OpenSCAD modelling widgets). Search for moor/catenary across library and departments: 0 hits.
- Root finding: no general Newton/bisection/root-solver widget. `solveDispersionNewton` (marine, L576) and `bisectGlauert` (aerodynamics, L155, private) are problem-specific. The catenary $(H, V_a)$ solve and the touchdown $H(X)$ inversion should be implemented inside the new widget (damped Newton with backtracking, or bisection for the monotone touchdown case).
- `universal-curve-validation-nim` v1.0.0: `initReferenceCurve`, `evalCurve`, `validateAgainstCurve`, `estimateConvergenceOrder`. **Fit:** test-side checks of node shapes and load–excursion curves against the §4 tables, and convergence order in N.
- `universal-marine-hydro3d-nim` v1.0.0: wave kinematics and environment reused; `evalMorisonWrench` not suitable for cables (§6.2).
- `universal-cosserat-rod3d-nim` v1.2.0: attachment and plane-friction patterns; `solveRodPlanes` uses positional Coulomb friction with combined $\mu$.
- `universal-heightfield3d-nim` v1.0.0: later bathymetry.
- Conclusion unchanged: NEW `universal-mooring-cable3d-nim` v1.0.0, Gate 4 47/47 → 48/48 live.

---

## 8. Open items for Slot 2 (Cycle 222)
1. Added mass: anisotropic lumped nodal mass vs isotropic approximation; measure error for light synthetic lines.
2. Iteration budget vs N and EA; consider ordering or substep count.
3. Axial/transverse friction split under a horizontal pull.
4. Clump weights / inline buoys in v1?
5. Freeze API (store non-negative tension), tolerances in §6.5, and wave-time rule.
