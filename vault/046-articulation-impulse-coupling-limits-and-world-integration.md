# 046 — Articulation Impulse Coupling, Reduced-Coordinate Joint Limits & `TGS_Soft` World Integration

**Cycle:** 45 (Slot 1 — Research & Prototype Verification)
**Date:** 2026-12-18
**Prototypes:** `vault/prototypes/aba_impulse_coupling_proto.nim`, `vault/prototypes/aba_impulse_followup.nim`
**Toolchain:** Nim 2.4.4, `-d:release --mm:arc --passC:-ffp-contract=off`

---

## 1. Focused Question

How do we couple Cycle 44's reduced-coordinate Featherstone $O(n)$ ABA articulations (`Articulation[T]`) with `nim-physics`'s `TGS_Soft` contact solver (`PhysicsWorld`) so that articulated links:
1. Compute exact operational-space inverse inertia ($J M^{-1} J^T$) and propagate impulses across the tree in $O(d)$ / $O(n)$ with **zero steady-state heap allocations**;
2. Collide cleanly with static geometry, `StaticTriMesh`, `HeightField`, `CompoundShape`, maximal-coordinate rigid bodies in `BodyArena`, other articulations, and self-collision pairs;
3. Enforce **1-DOF revolute/prismatic limits** and **3-DOF spherical elliptical swing-twist limits** (reusing Cartograph's `universal-swing-twist3d-nim`) inside the same Gauss-Seidel impulse loop; and
4. Remain stable and physically consistent when combined with stiff implicit PD joint servos ($k_p \sim 4000\text{ N}\cdot\text{m/rad}$)?

---

## 2. Exact $O(d)$ / $O(n)$ Featherstone Impulse Propagation

Following Mirtich (1996, Ch. 4), Bullet `btMultiBody::calcAccelerationDeltasMultiDof`, and PhysX 5 `PxArticulationReducedCoordinate`, an impulse response $M(q)\,\Delta\dot{q} = J_k^T p_k$ is algebraically identical to ABA with $c_i = 0$, $a_g = 0$, zero Coriolis bias, and external spatial impulse $p_k$ (or joint-space impulse $\iota_k$). Because Pass 2 of `computeAba` already computed and cached `xUp[i]`, `IA[i]`, `U1[i]`, `D1[i]`, `U3[i]`, `D3inv[i]`, and the 6×6 floating-base Cholesky factor `cholBase = factorSpd6(IA[0])` for the substep, **zero re-factorization is needed** during the velocity-impulse loop:

1. **`querySpatialImpulseResponse(art, linkIdx, wrenchLink)` — $O(\text{depth}(k))$:**
   - **Upward pass ($k \to \text{root}$):** Initialize $Y_k = -p_k$ and walk only ancestors `cur = link.parent`, stamping visited nodes with a monotonic `uint32` `curStamp` (avoiding $O(n)$ zero-fills) and recording the ancestor chain in `impChain`.
     - 1-DOF (`ajkRevolute`/`ajkPrismatic`): $\mu_i = \iota_i - S_i^T Y_i$, $Y_{\text{parent}} \mathrel{+}= {}^{p}X_i^*(Y_i + U_i \mu_i / D_i)$.
     - 3-DOF (`ajkSpherical`): $\mu_{3,i} = \iota_{3,i} - Y_i.\text{ang}$, $Y_{\text{parent}} \mathrel{+}= {}^{p}X_i^*(Y_i + U_{3,i}(D_{3,i}^{-1}\mu_{3,i}))$.
   - **Downward pass ($\text{root} \to k$):** Walk `impChain` in reverse; if floating base, $\Delta v_0 = L_0^{-T} L_0^{-1} (-Y_0)$ via cached `cholBase`; propagate $\Delta v'_i = {}^{i}X_p \Delta v_p$, $\Delta\dot{q}_i = (\mu_i - U_i^T \Delta v'_i)/D_i$, $\Delta v_i = \Delta v'_i + S_i \Delta\dot{q}_i$. Return $\Delta v_k$.
   - Gives exact scalar normal inverse inertia $k_N = w_n^T \Delta v_k(w_n)$ and exact 2×2 tangent block $(k_{11}, k_{12}, k_{22})$ from just 3 $O(d)$ queries per contact point (2 for tangents since $k_{12} = w_{t_1}^T \Delta v_k(w_{t_2})$).
2. **`queryJointInvMass1(art, linkIdx)` & `queryJointInvMass3(art, linkIdx, jBody)` — $O(\text{depth}(k))$:**
   - Identical upward/downward pass seeded with `wrenchLink = 0` and unit joint impulse `jointImp1 = 1` (or `jointImp3 = jBody`). Returns exact $(M^{-1})_{ii}$ or $j_{\text{body}}^T (M^{-1})_{ii} j_{\text{body}}$ including full ancestor compliance.
3. **`applyImpulseFullTree(art, linkIdx, wrenchLink, jointImp1, jointImp3)` — $O(d)$ up + $O(n)$ down:**
   - Runs `propagateUpSingle` ($O(d)$), then sweeps `0 ..< n` downward using `onChain = (impStamp[i] == stamp)` so **all** sibling and descendant branches receive exact recoil impulses into `baseVel`, `dq`, and `v[i]`.
4. **`queryPairSpatialInvMass(art, linkA, wA, linkB, wB)` — $O(n)$ self-collision:**
   - Seeds $Y_A = -w_A, Y_B = +w_B$, sweeps upward $n-1 \to 0$ and downward $0 \to n-1$, returning $w_A^T \Delta v_A - w_B^T \Delta v_B = (J_A^T w_A - J_B^T w_B)^T M^{-1} (J_A^T w_A - J_B^T w_B)$ including exact cross-link coupling $\Phi_{AB}$.

### Empirical Verification vs Dense RNEA $M^{-1}$ (Test 1)
Tested on a 6-link branching 3D tree containing all 4 joint types (`ajkFixed`, `ajkRevolute`, `ajkPrismatic`, `ajkSpherical`) with non-zero armature, comparing against dense Cholesky inversion of the RNEA-assembled mass matrix $M$:

| Configuration | `maxJointErr` | `maxSpatialErr` | `maxFullDqErr` (all DOFs + sibling recoil) | `selfPairErr` (link 3 vs link 5) |
|---|---|---|---|---|
| `float64` fixed-base | `3.553e-15` | `1.776e-15` | `1.804e-15` | `0.000e+00` |
| `float64` floating-base | `3.553e-15` | `1.776e-15` | `1.776e-15` | `2.220e-15` |
| `float32` fixed-base | `3.815e-06` | `1.431e-06` | `1.431e-06` | `1.192e-07` |
| `float32` floating-base | `1.907e-06` | `1.431e-06` | `1.431e-06` | `1.431e-06` |

---

## 3. Spherical Swing-Twist Limits (Reusing `cg/universal_swing_twist3d_nim`)

In Cycle 44's `Articulation`, a spherical joint quaternion $q_i$ integrates on the right via $q_i \leftarrow \text{normalize}(q_i \cdot \exp(\omega_{\text{body}}\,h))$, where $\omega_{\text{body}} = \dot{q}_{v\text{Idx}..v\text{Idx}+2}$ is expressed in the **child link frame**.
Meanwhile, Cartograph's `universal-swing-twist3d-nim` (`cg/universal_swing_twist3d_nim/src/swing_twist3d_lib.nim`) decomposes $q_i = q_{\text{sw}} q_{\text{tw}}$ (twist about local $+X$) and returns analytical limit Jacobians `(axisLocal, scale)` in **frame A (parent joint frame)** satisfying $\dot{C} = (\text{scale} \cdot \text{axisLocal}_A) \cdot \omega_A$ with $\dot{q} = \tfrac{1}{2}(0, \omega_A) q$.
Since $\omega_A = R(q_i)\,\omega_{\text{body}}$, transforming the Jacobian into the child body frame is exact:
$$j_{\text{body}} = \text{scale} \cdot \text{rotate}(\text{conj}(q_i),\,\text{axisLocal}_A)$$
- For elliptical swing cone limits (`swingEllipseLimit`, where `violation > 0` means outside the cone), the legal unilateral constraint is $C = -\text{violation} \ge 0$, so $j_{\text{legal}} = -j_{\text{body}}$ and `sep0 = -sw.violation`.
- For axial twist limits (`twistLimitJacobian` + `swingTwistAngles`), lower limit uses $+j_{\text{body}}$ (`sep0 = twAng - twistMin`) and upper limit uses $-j_{\text{body}}$ (`sep0 = twistMax - twAng`).

### Empirical Central Finite-Difference Verification (Test 2, 50 random 3D orientations)
- `float64`: `swingJacMaxErr = 2.596e-09` ($n = 39$ active), `twistJacMaxErr = 1.435e-10` ($n = 50$).
- `float32`: `swingJacMaxErr = 7.089e-04` ($n = 39$), `twistJacMaxErr = 1.237e-04` ($n = 50$).

---

## 4. Coupled Dynamics & Stiff PD Contact Behavior

### 4.1 Elastic Impact & Momentum Conservation: Floating Articulation ↔ Free Rigid Body (Test 3)
A 3-link floating-base articulation (fixed torso + revolute + spherical) collides elastically ($e = 1.0, \mu = 0$) in zero gravity with a free maximal-coordinate rigid body $B$ using coupled effective inverse mass $k_N = w_A^T \Phi_{AA} w_A + m_B^{-1} + (r_B \times n)^T I_B^{-1} (r_B \times n)$:
- `float64`: `vnErr = 5.207e-16`, `dP = 5.777e-16`, `dL = 3.098e-16`, `dKE = 6.752e-16`.
- `float32`: `vnErr = 2.097e-07`, `dP = 1.194e-07`, `dL = 7.253e-08`, `dKE = 1.208e-07`.

### 4.2 7-Link Floating-Base Ragdoll Drop in `TGS_Soft` (Test 4)
Torso + 2 spherical-shoulder/revolute-elbow arms + spherical-hip/revolute-knee leg with 1-DOF elbow/knee limits, 3-DOF elliptical swing + twist shoulder/hip limits, 2×2 block Coulomb disk friction ($\mu = 0.6$), `substeps = 4, velIters = 4, dt = 1/60`, 180 frames (3.0 s):
- `float64`: `13.42 ms` total (`0.075 ms/frame`), `maxPen = 2.60 mm`, `maxLim1 = 1.62°`, `maxSwing = 4.60°`, `maxTwist = 0.40°`, **0.000 m joint stretch**.
- `float32`: `11.49 ms` total (`0.064 ms/frame`), `maxPen = 2.60 mm`, `maxLim1 = 1.62°`, `maxSwing = 4.60°`, `maxTwist = 0.40°`.

### 4.3 Critical Finding: Implicit $\tilde{M}^{-1}$ vs Bare $M^{-1}$ on Stiff PD-Driven Contacts (Test 5)
A 3-link fixed-base robot arm with stiff implicit PD servos ($k_p = 4000/3000/2000\text{ N}\cdot\text{m/rad}$, $k_d = 40/30/20$) drives its tip into a static floor at 60 Hz (`substeps = 4`):

| Mode | `maxPen` | Steady-State `endTipY` | Extra ABA Factorizations |
|---|---|---|---|
| Bare $M^{-1}$, 30 Hz soft | `407.82 mm` | `-407.82 mm` | +1 (wasteful) |
| **Implicit $\tilde{M}^{-1}$, 30 Hz soft** | `63.82 mm` | `-55.21 mm` | **0** |
| **Implicit $\tilde{M}^{-1}$, 60 Hz soft** | `21.25 mm` | `-14.65 mm` | **0** |
| **Implicit $\tilde{M}^{-1}$, hard Baumgarte ($\beta = 0.2$)** | `13.79 mm` | `-0.00 mm` | **0** |
| Bare $M^{-1}$, hard Baumgarte ($\beta = 0.2$) | `13.79 mm` | `-0.00 mm` | +1 |

**Architectural Decision:** Keep `computeAba`'s implicit-augmented factors $\tilde{D}_i = S_i^T I_i^A S_i + \text{armature}_i + h k_{d,i} + h^2 k_{p,i}$ active during the velocity-impulse pass! It costs **zero extra factorizations**, matches the coupled backward-Euler effective mass $\tilde{M} = M + h K_d + h^2 K_p$ (identical to PhysX 5 & MuJoCo implicit-in-velocity), reduces soft-contact sag by **6.4×** under stiff actuators, and degrades identically to bare $M^{-1}$ whenever $k_p = k_d = 0$ (passive ragdolls / elastic impacts). For robotics applications requiring zero steady-state contact sag under high-gain PD drives, setting `contactHertz = 0` (hard Baumgarte) drives steady-state sag to `0.00 mm`.

---

## 5. Micro-Benchmarks, Linear Scaling & Zero-Allocation Verification (Test 6)

Pre-allocating `impY`, `impMu1`, `impMu3`, `impDv`, `impChain`, `impStamp`, and `ddqScratch` inside `Articulation[T]` at `addLink` time yields **`0 B` heap delta over 1,000 full ABA + impulse steps** in both `f32` and `f64`:

| Operation | `float32` | `float64` | Complexity |
|---|---|---|---|
| `querySpatialImpulseResponse` (7-link ragdoll, $d=3$) | `167.6 ns` | `216.4 ns` | $O(d)$ |
| `queryJointInvMass1` (7-link ragdoll, $d=3$) | `162.9 ns` | `194.6 ns` | $O(d)$ |
| `applyImpulseFullTree` (7-link ragdoll, $n=7$) | `253.7 ns` | `307.9 ns` | $O(n)$ |
| Chain $n=6$: `queryLeaf` / `applyFull` | `298.8 / 314.8 ns` | `336.2 / 371.9 ns` | $O(n)$ |
| Chain $n=20$: `queryLeaf` / `applyFull` | `918.6 / 977.0 ns` | `980.1 / 1104.4 ns` | $O(n)$ |
| Chain $n=50$: `queryLeaf` / `applyFull` | `2227.2 / 5022.2 ns` | `2357.9 / 2702.3 ns` | $O(n)$ |

---

## 6. `PhysicsWorld` Integration Blueprint (For Cycle 46 Pre-Flight)

To integrate `Articulation[T]` cleanly into `PhysicsWorld[T]` without disturbing maximal-coordinate rigid-body throughput, `stepParallel` determinism, or `0.00 allocs/step`:
1. **Storage:** `articulations*: seq[Articulation[T]]` inside `PhysicsWorld[T]`, with generational `ArtHandle` (or index handle) and per-link optional `ConvexShape[T]` / `CompoundShape[T]` collider + `friction` / `restitution` + `collisionGroup` (skipping parent–child adjacent links by default).
2. **Broadphase & Narrowphase:** Reuse `evalNarrowPairMulti` (analytic / GJK+EPA / `StaticTriMesh` / `HeightField` / `CompoundShape`) against each articulated link's world transform `linkWorldTransform(art, linkIdx)` (derived from `xWorld[i]`), storing articulation contacts in a dedicated pre-allocated `artContacts: seq[ArtContact[T]]` buffer (avoiding bloating `SolverContact[T]` or breaking SIMD wide-4 rigid-body batches!).
3. **Substep Pipeline:**
   - Run `computeAba(art, gravity, baseAcc, dtImplicit = h)` and integrate unconstrained `baseVel` & `dq`.
   - Build `artContacts` (static, terrain, maximal rigid body, other articulation, self-collision) and `artLimits` (1-DOF + 3-DOF swing-twist via `cg/universal_swing_twist3d_nim`).
   - Run Gauss-Seidel iterations over `artLimits` and `artContacts` (when colliding with a maximal rigid body `ib`, apply `+j` to `arena.states[ib]` and `-j` to `art` via `applyImpulseFullTree`, coupling both solvers bi-directionally!).
   - Integrate `basePos`, `baseRot`, and `q`.
4. **Determinism & `hashWorld`:** Include articulation `basePos`, `baseRot`, `baseVel`, `q`, `dq` in `hashWorld` (using `universal-fp-state-hash-nim`).

---

## 7. Cartograph Audit & Plan

- **Reused in Cycle 45 prototype & Slice 12:**
  - `universal-swing-twist3d-nim` (`cg/universal_swing_twist3d_nim/src/swing_twist3d_lib.nim`) — verified to `2.60e-9` / `1.44e-10` against central finite differences for 3-DOF spherical joint limits!
  - `universal-inertia3d-nim`, `universal-quat3d-nim`, `universal-fp-state-hash-nim`, `universal-contact-manifold3d-nim`, `universal-onb3d-nim` — reused for link inertia, kinematics, hashing, and contact manifolds.
- **Planned extraction for Build Slice 12 (Cycle 47):**
  - `universal-featherstone-aba-nim` — self-contained generic `T: SomeFloat` 6D Plücker algebra + $O(n)$ ABA & RNEA + $O(d)/O(n)$ impulse propagation (`querySpatialImpulseResponse`, `queryJointInvMass1/3`, `applyImpulseFullTree`, `queryPairSpatialInvMass`) + implicit PD servos + SE/RK4 integrators.

---

## 8. Next Focus (Cycle 46 — Slot 2: Build Slice 12 Pre-Flight Spec)

1. Audit live `world.nim`, `arena.nim`, `determinism.nim`, and `benchmarks/bench_suite.nim` for exact `Articulation[T]` integration points and any latent traps (e.g., `world.raycast` / `sweepShape` on articulated links, `stepParallel` ordering, `reserveScratch`, `xWorld` vs `Transform[T]` convention).
2. Freeze exact public APIs for `src/nim_physics/dynamics/spatial.nim`, `src/nim_physics/dynamics/articulation.nim`, `PhysicsWorld` articulation methods, and `universal-featherstone-aba-nim`.
3. Freeze `ART-1..ART-10` numerical invariant gates for Cycle 47 (Build Slice 12).

---

## References
- Featherstone, R. (2008). *Rigid Body Dynamics Algorithms*. Springer. Chapters 2, 5, 7.
- Mirtich, B. (1996). *Impulse-based Dynamic Simulation of Rigid Body Systems*. Ph.D. Thesis, UC Berkeley (Ch. 4: Articulated-Body Impulse Propagation).
- Coumans, E. (2015). Bullet Physics `btMultiBody` Featherstone impulse-based contact coupling.
- NVIDIA PhysX 5 SDK Documentation: `PxArticulationReducedCoordinate` (implicit joint drives & impulse propagation).
