# 3D PhysicsWorld Multi-Axle Vehicle Coupling, Zero-Alloc Raycast & Coupled Implicit Wheel-Spin Solver (Slice 50, Slot 1)

- **Cycle:** 197 (Slot 1 — Research & World-Coupling Prototype Wake, Even Creative Physics Track -> Build Slice 50)
- **Date:** 2026-12-25
- **Target Build Slice:** Build Slice 50 (Even Creative Physics Exploration)
- **Prototype Verified:** `vault/prototypes/cycle197_vehicle_world_proto.nim` (imports real `nim_physics` `PhysicsWorld[T]`; verified in `float64` & `float32` under `--mm:arc` and `--mm:orc` with `-d:release -d:nimAllocStats`)

---

## 1. World-Coupling Architecture (`stepVehiclesSubstep(h)`)

To couple multi-axle 3D vehicles cleanly into `PhysicsWorld[T]`'s `TGS_Soft` substep loop alongside `stepEmSubstep` and `stepAeroSubstep` while preserving **zero steady-state heap allocations**, **bitwise determinism**, and **Newton's 3rd Law**:

### 1.1 Zero-Allocation Live-Pose Wheel Raycast (`wheelRaycastNoAlloc`)
- `PhysicsWorld.raycast` captures a closure environment and therefore heap-allocates on every call.
- Instead, `wheelRaycastNoAlloc` calls `queries.raycastNoAlloc(w.bvh, origin, dir, maxFraction, wheelRayCb[T], addr ctx)` with a stack-resident `WheelRayCtx[T]` and `{.nimcall, gcsafe.}` callback.
- Supports all 4 world collider types (`ckConvex`, `ckTriMesh`, `ckHeightField`, `ckCompound`).
- Static colliders use `transform(sim.rot, sim.pos)`; dynamic bodies use `emLivePose(idx)` so vehicles driving over moving rigid bodies (bridges, ramps, platforms) track live substep poses.

### 1.2 Multi-Axle Suspension, Asymmetric Damping, Bump Stops & Anti-Roll Bars
- **Pass 1 (Raycast & Compression):** Cast from world hardpoint $\mathbf{p}_{\text{hp}} = \mathbf{p}_c + \mathbf{R}_c \mathbf{r}_{\text{hp}}$ along downward suspension axis $\mathbf{d}_w = \mathbf{R}_c \hat{\mathbf{d}}_{\text{susp}}$ with length $L_0 + R_w$. Compression $x = \max(0, L_0 - (d - R_w))$. Compression velocity $\dot{x} = (\mathbf{v}_{\text{hp}} - \mathbf{v}_{\text{ground}}) \cdot \mathbf{d}_w$ (zeroed on first touchdown frame to prevent landing damper spikes). Asymmetric bump/rebound damping + linear progressive bump stop for $L < L_{\min}$.
- **Pass 2 (Axle Coupling):**
  - Anti-roll bar force $\Delta F_{\text{arb}} = k_{\text{arb}}(x_L - x_R)$ adds $+\Delta F_{\text{arb}}$ to left wheel and $-\Delta F_{\text{arb}}$ to right wheel (clamped unilateral $\ge 0$). Zero effect on symmetric heave ($x_L = x_R$), adds exact roll stiffness $K_{\phi,\text{arb}} = k_{\text{arb}} t^2$ per axle.
  - Ackermann steering (`evalAckermann`) and Open / Viscous LSD / Torsen differentials (`evalDifferential`) write per-wheel drive/brake torques into stack-resident arrays (zero heap allocation).
- **Pass 3 (Tire/Soil Forces, Wheel Spin & Newton-III Reactions):**
  - Slope-projected normal load $F_z = F_{\text{susp}} \max(0, (-\mathbf{d}_w)\cdot\hat{\mathbf{n}})$.
  - Ground-body soil registry: if the hit body is registered with `SoilParams[T]`, evaluate `evalBekkerWongReece`; otherwise evaluate Pacejka MF 5.2/6.1 + transient relaxation-length carcass.
  - Apply net linear and angular impulses directly to the chassis via `emLiveInvInertiaWorld` (never via force accumulator, avoiding substep scaling).
  - If the hit ground body is `btDynamic`, apply the exact equal-and-opposite impulse $(-\mathbf{F}_{\text{wheel}} h, (\mathbf{r}_{\text{gnd}} \times (-\mathbf{F}_{\text{wheel}}) - M_z \hat{\mathbf{n}}) h)$ to preserve system linear and angular momentum.

### 1.3 Unconditionally Stable Coupled Implicit Wheel-Spin & Carcass Damping
- Naive explicit Euler for $I_w \dot{\omega}_w = \tau_{\text{drive}} - \tau_{\text{brake}} - F_x R_e - \tau_{\text{rr}}$ is unstable for realistic tires ($\lambda = K_{x\kappa} R_e^2 / (I_w |v_x|) > 350\text{ s}^{-1}$).
- Coupling the exact exponential relaxation-length update $u_{n+1}(\omega_{n+1}) = u_{\text{free}} + \alpha_u R_e \omega_{n+1}$ ($\alpha_u = h\phi_1(-a_x h)$) with the linearized local tangent stiffness $\frac{\partial F_x}{\partial \omega} = \frac{k_{\text{tan}}}{\sigma_\kappa}\alpha_u R_e + c_{\text{low},x} w_{\text{damp}} R_e \ge 0$ yields the unconditionally stable 1-step implicit update:
  $$\omega^* = \omega_n + \frac{h(\tau_{\text{drive}} - F_x(\omega_n) R_e - \tau_{\text{rr}})}{I_w + h R_e \frac{\partial F_x}{\partial \omega}}$$
  followed by exact Coulomb brake impulse clamping ($\Delta\omega_{\text{brake}} = h \tau_{\text{brake}} / I_w$) that prevents zero-speed chatter or sign reversal.
- **Load-scaled low-speed carcass damping (Pacejka 2012, Ch. 7):** To prevent parked/stopped cars from ringing on their elastic rubber carcasses ($\sim 1.76\text{ MN/m}$ total stiffness for 4 passenger tires), per-wheel low-speed damping scales with load and stiffness ($c_{\text{crit}} = 1.2\sqrt{(F_z/g)(K/\sigma)}$) and uses an implicit velocity-damping factor $(1 + c_{\text{eff}} h / m_{\text{eff}})^{-1}$ that is scale-invariant and unconditionally stable even at $dt = 1/60\text{ s}$.

---

## 2. Live End-to-End Prototype Verification (`vault/prototypes/cycle197_vehicle_world_proto.nim`)

Compiled and executed on Nim 2.4.4 (`-d:release -d:nimAllocStats`, `--mm:arc` and `--mm:orc`, `float64` and `float32`):

| End-to-End `PhysicsWorld[T]` Test | `float64` Measured | `float32` Measured | Notes |
|---|---|---|---|
| **T1** Quarter-Car / 4-Wheel Heave Oscillator | `sagErr = 9.322e-6 m`, `maxTrackErr = 1.687e-3 m` | `sagErr = 9.298e-6 m`, `maxTrackErr = 1.687e-3 m` | Matches analytical $\omega_d, \zeta, x_{\text{eq}}$ |
| **T2** Anti-Roll Bar Pure Roll Stiffness | `roll0 err = 1.14e-3`, **`rollARB err = 1.50e-5`** (15 ppm), `heaveDiff = 1.47e-3 m` | `roll0 err = 1.14e-3`, `rollARB err = 1.53e-5`, `heaveDiff = 1.47e-3 m` | Captures exact $-m g h_{\text{CG}}\phi$ 3D roll destabilization |
| **T3** 3D 4-Wheel Skidpad (Under / Neutral / Over) | `2.39%` / `2.82%` / `3.76%` vs point-contact Segel | `2.39%` / `2.82%` / `3.76%` | ~2.6% restoring shift matches physical pneumatic trail $t \approx 35\text{ mm}$ |
| **T4a** Adversarial Locked-Brake Sweep ($I_w \in \{0.3,1.2,4.0\} \times dt \in \{1/60,1/240\}$) | **PASS** (0 NaN, full stop) | **PASS** (0 NaN, full stop) | Reproduces locked-wheel $\mu_{\text{slide}} < \mu_{\text{peak}}$ stopping distance |
| **T4b** 15° Ramp Hill Hold (Handbrake, 2.0 s) | `vEnd = 9.537e-5 m/s`, `disp = 1.836e-2 m` | `vEnd = 9.480e-5 m/s`, `disp = 1.836e-2 m` | Zero jitter, rock-solid hold |
| **T5** Apollo LRV 10° Sloped `HeightField` (Lunar Regolith) | `pos = (2.260, 1.352) m`, `vx = 1.019 m/s`, `avgSink = 20.60 mm` | `pos = (2.260, 1.352) m`, `vx = 1.019 m/s`, `avgSink = 20.60 mm` | Real `HeightField` + Bekker–Wong–Reece |
| **T6** Newton-III Dynamic Bridge Plank + Allocs | `vVeh = 0.8806`, `vPlank = -0.4403`, `|dP| = 2.344e-13`, **`0 / 0 allocs`** | `|dP| = 3.052e-4`, **`0 / 0 allocs`** | Exact 1:2 recoil ratio; ARC & ORC both 0 allocs |

---

## 3. Integration Traps Caught & Resolved in Slot 1

1. **SAE Z-Down -> Y-Up Sign Flip on Self-Aligning Moment $M_z$ & Symmetric Residual Torque $M_{zr}$:**
   - In Y-up right-handed coordinates ($\hat{\mathbf{e}}_x$ forward, $\hat{\mathbf{e}}_y = \hat{\mathbf{n}}$ up, $\hat{\mathbf{e}}_z = \hat{\mathbf{e}}_x \times \hat{\mathbf{e}}_y$ right), the contact-patch center of pressure behind the wheel center at $-t\hat{\mathbf{e}}_x$ produces restoring moment $(-t\hat{\mathbf{e}}_x) \times (F_y\hat{\mathbf{e}}_z) = +t F_y\hat{\mathbf{e}}_y$ (opposite sign to SAE Z-down $-t F_y$).
   - Symmetric-tire residual torque $M_{zr}$ must be proportional to camber $\gamma$ (Pacejka 2012, Eq. 4.E47): $M_{zr} = q_{Dr1} F_z R_0 \gamma \cos(\arctan(q_{Br1}\alpha))$, guaranteeing $M_z(0, 0) = 0$ identically (preventing `+37.7 N·m` phantom left-turn torque on straight-ahead rolling).
2. **Low-Speed Carcass-Chassis Ringing at $dt = 1/60\text{ s}$:** Fixed `cLow = 400 N·s/m` gave $\zeta = 0.0156$ against the $1.76\text{ MN/m}$ locked tire carcass stiffness, leaving `0.075 m/s` ringing on a stopped vehicle at 60 Hz. Load-scaled Pacejka Ch. 7 damping with implicit denominator $(1 + c_{\text{eff}} h / m_{\text{eff}})^{-1}$ eliminated ringing completely (`vEnd = 9.5e-5 m/s`).
3. **Closure Allocation in `PhysicsWorld.raycast`:** Switching to `queries.raycastNoAlloc` + stack `WheelRayCtx[T]` + `{.nimcall, gcsafe.}` callback achieved exact `(allocCount: 0, deallocCount: 0)` under both ARC and ORC.
4. **3D CG-Height Roll Destabilization:** Confirmed that 3D rigid-body vehicles naturally include Milliken's $-m g h_{\text{CG}}\phi$ term in effective roll stiffness ($K_{\phi,\text{eff}} = K_{\phi,\text{spring}} + K_{\phi,\text{arb}} - m g h_{\text{CG}}$), matching analytical steady-state roll to `15 ppm`.

---

## 4. Cartograph Plan & Next Steps (Cycle 198, Slot 2 — Pre-Flight Spec Freeze)

- **Cartograph Widget (`universal-vehicle-tire3d-nim` v1.0.0):** Package pure math kernels (Pacejka MF5.2/6.1 with corrected Y-up $M_z$ & camber $M_{zr}$, load-scaled relaxation-length + implicit wheel-spin step, Bekker–Wong–Reece 8-pt Gauss–Legendre + bracketed Newton, Ackermann geometry, Open/LSD/Torsen differentials) with zero external deps, generic `T: SomeFloat`, unit tests, and runnable example.
- **Slot 2 Pre-Flight Spec Freeze Tasks:**
  1. Audit all 7 substep call sites in `src/nim_physics/dynamics/world.nim` (including `substepTeamWorker` barrier & island-parallel guard for `S == T1 == T4 == T8` determinism) and sleep-wake policy for parked vehicles.
  2. Freeze exact `VehicleSystem[T]` public API, `worldStateHash` conditional inclusion, Gate 4 ledger update (`44 total / 41 live = 93.2%`), `examples/vehicle_demo.nim`, `benchmarks/bench_suite.nim` vehicle scene, and 8-gate `tests/test_slice50_vehicle_dynamics.nim` plan.
