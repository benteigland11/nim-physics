# 014 — Raycast, Convex-Sweep (Linear-Cast CCD) & Core Joints in TGS_Soft

*Cycle 13 / Slot 1 research note (2026-12-17). Second research wake for Layer 3 (Build Slice 4 at Cycle 15). Completes the spatial query & CCD story on top of Layer 2's `DynamicBvh` / `ConvexShape` (Note 012) and designs the core bilateral/limited/motorized joint constraints (Distance, Ball-Socket, Hinge) inside `TGS_Soft` (Notes 006, 013).*

---

## 1. Research Questions

1. **Watertight BVH raycast & convex sweep:** How should `DynamicBvh[T]` execute raycasts and moving-AABB convex sweeps so they are IEEE-754 safe (zero `0 * Inf = NaN` misses on axis-aligned faces), watertight across shared edges, deterministic, and fast via closest-first traversal pruning?
2. **Linear-cast CCD (GJK-Raycast):** How does van den Bergen's (2004) GJK-Raycast behave in generic `float32`/`float64` Nim across polytopes vs smoothly curved shapes (spheres/capsules), what stopping tolerance balances iteration count and accuracy, and when should analytic ray/sweep fast-paths override it?
3. **Core joints in `TGS_Soft`:** How do Distance (1 DOF), Ball-Socket (3 DOF), and Hinge (5 DOF + angle limit + motor) joints formulate inside our 4-substep `TGS_Soft` solver? Specifically:
   - Does a coupled **3×3 block solve** outperform 3 sequential 1D scalar rows on high-mass-ratio chains?
   - How critical is **per-substep anchor recomputation** (`r_A, r_B`) vs per-frame frozen anchors on swinging pendulums?
   - Does a 5-DOF hinge (3×3 linear + 2×2 angular + limit + motor) stay drift-free under off-axis twist impulses and hit exact target motor velocity?

---

## 2. Reference Engine & Paper Synthesis

### 2.1 Watertight Ray–AABB Slab Test & Ordered BVH Traversal
*Sources: Kay & Kajiya (1986); Williams et al. (2005); Thiago Ize, "Robust BVH Ray Traversal", JCGT 2(2):12–27 (2013); Erin Catto, Box2D v3 (`b2DynamicTree_RayCast` / `b2DynamicTree_ShapeCast`); Jorrit Rouwe, Jolt Physics (`AABoxCast`).*

- **IEEE-754 NaN hazard:** In the naive slab test `t1 = (b.min.i - o.i) * (1 / d.i)`, when a ray is axis-aligned (`d.i == 0`) and lies exactly on a face (`o.i == b.min.i`), `0 * Inf = NaN`, which silently fails `tmax >= max(0, tmin)` and drops the hit. Explicitly branching `if d == T(0): if o < bmin or o > bmax: return false` eliminates the NaN completely with negligible cost.
- **Ize (2013) watertightness bound:** Rounding in `(bmax - o) * invD` can shrink `tmax` by up to `2 * gamma_3` where `gamma_3 = (3u)/(1 - 3u)` and `u = 0.5 * eps(T)` (`1 + 2 * gamma_3 ≈ 1 + 3.576e-7` in `f32`, `1 + 6.661e-16` in `f64`). Scaling `t2 *= 1 + 2 * gamma_3` guarantees that rays grazing shared edges/corners between adjacent AABBs cannot slip between slabs.
- **Ordered closest-first traversal:** Instead of blindly pushing `right` then `left`, test both children's AABBs against the current `maxFraction`, push the *farther* `tEnter` child first, and visit the *nearer* child first. Whenever a leaf callback returns a tighter `fraction < maxFraction`, tighten `maxFraction` immediately to prune distant subtrees.
- **Convex sweep via Minkowski AABB inflation:** Sweeping a query shape with initial AABB `Q0` (center `c0`, half-extents `eQ`) by displacement `disp` against a BVH is mathematically identical to casting a point ray `o = c0, d = disp` against every node AABB inflated by `eQ`: `[node.min - eQ, node.max + eQ]` (Jolt `AABoxCast`, Box2D v3 `b2DynamicTree_ShapeCast`). This reuses the exact same watertight slab test and closest-first pruning with zero extra tree state.
- **Determinism tie-breaking:** When two leaves return identical `fraction`, break ties by smaller `userId` so closest-hit results are 100% invariant to tree rotation history.

### 2.2 Linear-Cast CCD via GJK-Raycast (van den Bergen 2004)
*Sources: Gino van den Bergen, "Ray Casting against General Convex Objects with Application to Continuous Collision Detection" (2004); Erin Catto, Box2D v3 (`b2ShapeCast`); Jorrit Rouwe, Jolt Physics (`GJKClosestPoint::CastShape`, `LinearCast`); Brian Mirtich (1996) Conservative Advancement.*

- **Minkowski reduction:** A linear translation sweep of convex `A` (displacement `Δp_A`) against convex `B` (displacement `Δp_B`) hits at the smallest `λ ∈ [0, 1]` where `(A + λ Δp_A) ∩ (B + λ Δp_B) ≠ ∅`, which is equivalent to casting the ray `p(λ) = λ r` (`r = Δp_A - Δp_B`) against the static Minkowski difference `C = B ⊖ A`.
- **Monotonic separating-plane advance:** Starting from `λ = 0`, `x = 0`, maintain closest-point vector `v = x - c`. At each iteration, query `p = support_C(v)` and `w = x - p`.
  - If `dot(v, w) > 0`, the separating plane through `p` with normal `v` separates `x` from `C`. If `dot(v, r) >= 0`, the ray moves away/parallel and **misses**. Otherwise advance `λ ← λ - dot(v, w) / dot(v, r)` (reject if `λ > 1`), set `x = λ r`, record `n = v`, and reset the simplex.
  - Otherwise insert `y = x - p` into the simplex and compute the new closest point `v` to the origin.
- **Curved-surface secant creep & stopping criterion:** On polytopes (box–box, convex hulls), the support vertex locks onto the hit face in 4–6 iterations with machine-precision `λ`. On smoothly curved shapes (spheres, capsules), resetting the simplex on every `λ` advance produces linear tangent-plane secant steps that converge sub-linearly if the stopping threshold is `eps^2`. Both Box2D v3 and Jolt therefore:
  1. Use an explicit distance tolerance `distTol` (e.g., `1e-4 m` default, `1e-5 m` scientific) and exit early when `|v|^2 <= distTol^2` or `Δλ |r| <= distTol and (v·w)^2 <= distTol^2 |v|^2`.
  2. Dispatch **analytic O(1) raycast & sphere-sweep fast-paths** (ray–sphere, ray–OBB, ray–capsule, sphere–sphere sweep) before falling back to GJK-Raycast.
- **Local-origin shift:** Shifting both transforms by `tfA.translation` before running GJK-Raycast avoids cancellation at large world offsets (noting that in `float32` at `1e5 m`, world positions themselves already quantize to `ulp(1e5f) ≈ 7.8 mm`).
- **Rotational TOI (deferred):** Full angular Conservative Advancement (Mirtich 1996 / Box2D `b2TimeOfImpact`) adds `|ω_A| r_max_A + |ω_B| r_max_B` to the advancement bound. Linear-cast GJK-Raycast matches Jolt's default `LinearCast` CCD and covers 99% of fast-projectile anti-tunneling cleanly; rotational CA remains an optional future upgrade.

### 2.3 Core Joint Constraints in `TGS_Soft`
*Sources: Erin Catto, GDC 2009 ("Modeling and Solving Constraints"), GDC 2011 ("Soft Constraints"), GDC 2024 / Box2D v3 (`b2DistanceJoint`, `b2RevoluteJoint`, Soft Step); Jorrit Rouwe, Jolt Physics (`DistanceConstraint`, `PointConstraint`, `HingeConstraint`).*

Every joint constraint inside our 4-substep `TGS_Soft` loop shares the exact Ross Nordby mass-independent soft coefficients from Note 006:
```
omega        = 2 * pi * hertz
a1           = 2 * zeta + h_sub * omega
a2           = h_sub * omega * a1
a3           = 1 / (1 + a2)
biasRate     = omega / a1
massScale    = a2 * a3
impulseScale = a3
```
with **per-substep warm starting** (`λ_sub`, never `4 * λ_sub`) and **per-substep world anchor recomputation** (`r_A = rotate(q_A, localA)`, `r_B = rotate(q_B, localB)`):

1. **Distance Joint (1 DOF, bilateral rod or `[minLen, maxLen]` limits, optional spring):**
   - `d = (x_B + r_B) - (x_A + r_A)`, `dist = |d|`, `n = d / dist`, `C = dist - L`.
   - `k = invM_A + invM_B + (r_A × n)^T I_A^{-1} (r_A × n) + (r_B × n)^T I_B^{-1} (r_B × n)`.
   - `Δλ = (-(v_rel · n + biasRate * C) / k) * massScale - impulseScale * λ`.
   - Unclamped for rigid rod (`minLen == maxLen`); clamped `λ >= 0` at `minLen` and `λ <= 0` at `maxLen` for limits.
2. **Ball-Socket / Spherical Joint (3 linear DOFs — coupled 3×3 SPD block):**
   - `C_p = (x_B + r_B) - (x_A + r_A) ∈ R^3`.
   - Coupled 3×3 effective inverse mass:
     `K_p = (invM_A + invM_B) I_3 - [r_A]_× I_A^{-1} [r_A]_× - [r_B]_× I_B^{-1} [r_B]_×`
     (note `[r]_×^T = -[r]_×`, so `-[r]_× I^{-1} [r]_× = [r]_×^T I^{-1} [r]_×` is symmetric positive semi-definite).
   - Solve `ΔP = (K_p^{-1} * (-(v_rel + biasRate * C_p))) * massScale - P * impulseScale` in one 3×3 step via `Mat3.inverse(K_p)` (already in Layer 0 `math/mat3.nim`).
3. **Hinge / Revolute Joint (5 DOFs: 3×3 linear + 2×2 angular + optional angle limit & motor):**
   - **3 linear DOFs:** identical 3×3 block `K_p` as Ball-Socket.
   - **2 angular alignment DOFs:** world hinge axes `a_1 = rotate(q_A, axisA)`, `a_2 = rotate(q_B, axisB)`; orthonormal complement `(b_2, c_2) = onbDuff(a_2)`; Jacobian axes `u_1 = a_1 × b_2`, `u_2 = a_1 × c_2`; error `C_a = [-dot(a_1, b_2), -dot(a_1, c_2)]^T`; velocity `Ċ_a = [dot(ω_B - ω_A, u_1), dot(ω_B - ω_A, u_2)]^T`.
   - Coupled 2×2 SPD block `K_a = U^T (I_A^{-1} + I_B^{-1}) U` solved via closed-form 2×2 inverse.
   - **Exact signed hinge angle (no gimbal lock across `±π`):** `θ = atan2(dot(cross(refA, refB), a_1), dot(refA, refB))` where `refA, refB` are reference vectors perpendicular to the local hinge axes.
   - **Motor:** velocity target along `a_1` with effective mass `m_ax = 1 / (a_1^T (I_A^{-1} + I_B^{-1}) a_1)`, impulse clamped to `[-maxMotorTorque * h_sub, +maxMotorTorque * h_sub]`.
   - **Angle limit:** unilateral `TGS_Soft` row along `a_1` (`λ_lim >= 0` when `θ < lowerAngle`, `λ_lim <= 0` when `θ > upperAngle`, reset to `0` inside range).

---

## 3. Empirical Nim 2.4.4 ARC Verification

All benchmarks compiled and executed on Linux x86-64 with `nim c -r -d:release --mm:arc --passC:"-ffp-contract=off"` against `src/nim_physics/`.

### 3.1 Watertight Ray–AABB Slab Test & Ordered BVH Traversal

| Test | `float32` | `float64` |
|---|---|---|
| Face-aligned rays (`dir.i = 0`, `orig.i = min.i`) — Naive `1/dir` misses | **100 / 100** | **100 / 100** |
| Face-aligned rays — Safe watertight slab misses | **0 / 100** | **0 / 100** |
| 20,000 oblique rays on 4-box shared-edge seam — Ize-padded misses | **0 / 20,000** | **0 / 20,000** |
| BVH 1,000 boxes × 500 rays (287 hits) — Unordered stack | 57.0 nodes/ray (0.8 leaves) | 57.0 nodes/ray (0.8 leaves) |
| BVH 1,000 boxes × 500 rays (287 hits) — Ordered closest-first | **25.1 nodes/ray (0.6 leaves)** | **25.1 nodes/ray (0.6 leaves)** |
| Ordered closest-first node-visit speedup & mismatches vs brute force | **2.27×**, **0 mismatches** | **2.27×**, **0 mismatches** |
| Minkowski-inflated convex AABB sweep (ordered) & mismatches | **23.0 nodes/ray**, **0 mismatches** | **23.0 nodes/ray**, **0 mismatches** |

### 3.2 GJK-Raycast (van den Bergen 2004) Accuracy & Iteration Count

Sweeping sphere (`r = 0.5`) along `+X` by `10 m` against sphere (`r = 1.0`) across 20 lateral offsets `y ∈ [0, 1.33 m]`, plus box–box polytope, miss, and initial overlap:

| Configuration | `float32` max `|Δλ|` (avg iters) | `float64` max `|Δλ|` (avg iters) |
|---|---|---|
| Curved sphere–sphere, raw `eps^2` stopping | `5.066e-7` (34.1 iters) | `1.768e-8` (60.9 iters — near cap!) |
| Curved sphere–sphere, `distTol = 1e-3 m` | `4.676e-5` (**13.4 iters**) | `4.679e-5` (**13.4 iters**) |
| Curved sphere–sphere, `distTol = 1e-4 m` | `1.025e-5` (**21.3 iters**) | `1.029e-5` (**21.3 iters**) |
| Curved sphere–sphere, `distTol = 1e-5 m` | `2.950e-6` (28.3 iters) | `2.968e-6` (28.2 iters) |
| Curved sphere–sphere, `distTol = 1e-6 m` | `2.831e-6` (40.1 iters) | `6.740e-7` (39.9 iters) |
| Polytope box–box sweep (exact `λ = 0.25`) | **`0.000e+00` (6 iters)** | **`0.000e+00` (6 iters)** |
| Separating miss / initial overlap (`λ = 0`) | miss in **2 iters** / `λ = 0.0` | miss in **2 iters** / `λ = 0.0` |

**Takeaways:**
1. Polytopes converge to exact machine precision in **6 iterations**; misses exit in **2 iterations**.
2. Smoothly curved shapes benefit dramatically from **analytic sphere/capsule fast-paths** (O(1), exact) AND a configurable `distTol` (default `1e-4 m` for game mode, `1e-6 m` for scientific mode).

### 3.3 Core Joints in `TGS_Soft` (60 Hz, 4 Substeps, `ζ = 1.0`)

**Exp 1 — 10-Link Ball-Socket Heavy-on-Light Chain (5 s, 30 Hz soft):**

| Tip Mass Ratio | Precision | 3×3 Block max drift (time) | 3×1D Scalar max drift (time) | Winner |
|---|---|---|---|---|
| 10:1 | `float32` | `0.2026 m` (**2.29 ms**) | `0.2026 m` (3.20 ms) | **Block (1.40× faster)** |
| 10:1 | `float64` | `0.2026 m` (**2.24 ms**) | `0.2026 m` (3.04 ms) | **Block (1.36× faster)** |
| 50:1 | `float32` | **`0.2026 m` (2.32 ms)** | `0.3642 m` (3.25 ms) | **Block (1.80× tighter, 1.40× faster)** |
| 50:1 | `float64` | **`0.2026 m` (2.31 ms)** | `0.3642 m` (3.03 ms) | **Block (1.80× tighter, 1.31× faster)** |

**Exp 2 — Simple Pendulum (Distance Joint, `L = 2 m`, 10 s, 60 Hz, 4 substeps):**

| Mode | `float32` max drift | `float32` max `|ΔE/E|` | `float64` max drift | `float64` max `|ΔE/E|` |
|---|---|---|---|---|
| Frozen-frame `r`, 30 Hz | `4.545e-3 m` | **`6.876` (blow-up!)** | `4.545e-3 m` | **`6.876` (blow-up!)** |
| **Per-substep `r`, 30 Hz** | **`1.431e-3 m`** | **`9.543e-2`** | **`1.430e-3 m`** | **`9.538e-2`** |
| **Per-substep `r`, 60 Hz** | **`5.939e-4 m`** | **`8.410e-2`** | **`5.939e-4 m`** | **`8.409e-2`** |
| Per-substep `r`, 30 Hz + relax | `1.153e-3 m` | `9.543e-2` | `1.153e-3 m` | `9.540e-2` |
| Per-substep `r`, hard (0 Hz, vel-only) | `1.732e-1 m` | `3.540` | `1.732e-1 m` | `3.540` |

**Exp 3 — 5-DOF Hinge Joint (Free Swing + Off-Axis Twist + Angle Limit + Motor, 30 Hz soft):**

| Test Case | `float32` | `float64` |
|---|---|---|
| Free swing after violent off-axis impulse `ω = (3, -2, 0)` | `maxPosErr = 1.136e-3 m`, `maxAxisErr = 7.086e-5 rad` (`0.004°`) | `maxPosErr = 1.136e-3 m`, `maxAxisErr = 7.086e-5 rad` (`0.004°`) |
| Angle limit `[-π/3, +π/3]` (`-1.0472 rad`) under gravity | `minAng = -1.0685`, `restAng = -1.0480 rad` (zero bounce) | `minAng = -1.0685`, `restAng = -1.0480 rad` (zero bounce) |
| Motor (`targetVel = 4.0 rad/s`, `maxTorque = 20 N·m`) | **`finalWz = 4.000000 rad/s`** | **`finalWz = 4.000000 rad/s`** |

**Key Architectural Takeaways:**
1. **Per-substep anchor update is mandatory** for joints in `TGS_Soft`: freezing `r` across the 4 substeps caused a **688% energy blow-up** (`6.876`), whereas recomputing `r` per substep held drift to `0.59–1.43 mm` and bounded energy cleanly.
2. **3×3 block solve for Ball-Socket and Hinge linear DOFs** strictly dominates 3×1D scalar rows in both accuracy (**1.80× tighter** at 50:1 mass ratio) and runtime (**1.31–1.40× faster**).
3. **Hard 0 Hz velocity-only constraints** drift `17.3 cm` on a simple pendulum; `TGS_Soft` at `hertz = 30..60 Hz, ζ = 1.0` is the right default for rigid joints (with user-configurable `hertz` for soft springs/suspension).

---

## 4. Proposed API Additions for Build Slice 4

1. **`src/nim_physics/collision/queries.nim`** (extends Layer 2 `DynamicBvh` & `ConvexShape`):
   - `rayAabb*[T: SomeFloat](origin, dir: Vec3[T]; b: Aabb[T]; maxFraction: T = T(1)): tuple[hit: bool, fraction: T]` — IEEE-754 safe + Ize (2013) `1 + 2*gamma_3` watertight padding.
   - `raycast*[T: SomeFloat](tree: DynamicBvh[T]; origin, dir: Vec3[T]; maxFraction: T; callback: proc(userId: int32; curMaxFrac: T): T)` — ordered closest-first traversal with dynamic `maxFraction` pruning.
   - `sweepAabb*[T: SomeFloat](tree: DynamicBvh[T]; queryBounds: Aabb[T]; displacement: Vec3[T]; maxFraction: T; callback: ...)` — Minkowski-inflated closest-first sweep.
   - Analytic raycasts (`raycastSphere`, `raycastBox`, `raycastCapsule`) + `castShape*[T: SomeFloat](shapeA, tfA, dispA, shapeB, tfB, dispB, distTol)` (analytic sphere–sphere fast-path + local-origin GJK-Raycast fallback).
2. **`src/nim_physics/dynamics/joints.nim`** (Layer 3, integrated into `TGS_Soft`):
   - `JointKind* = enum jkDistance, jkBallSocket, jkHinge`
   - `JointDef*[T: SomeFloat]` & `JointState*[T: SomeFloat]` with per-substep warm-start impulses (`linearImpulse: Vec3[T]`, `angularImpulse: array[2, T]`, `limitImpulse: T`, `motorImpulse: T`), configurable `hertz` (default `30.0`) and `dampingRatio` (default `1.0`).
   - `prepareJoints` / `warmStartJoints` / `solveJoints` executing inside the same 4-substep `TGS_Soft` loop alongside contacts (participating in island union-find and graph coloring).

---

## 5. Cartograph Widget Assessment

Searched `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/` via `rg -l -i "ray|cast|sweep|ccd|joint|hinge|ball|socket|distance|constraint|solver|bvh|gjk|linear" --glob "widget.json"`.
- **Existing Nim widgets found:** `universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, `universal-rigid-rotation-nim` (plus our other 5 Layer 0–2 widgets in `cg/`). None currently implement watertight ray–AABB / ordered BVH raycast, GJK-Raycast linear sweep, or joint constraint solvers.
- **Reuse / Upgrade / Extraction plan for Build Slice 4 (Cycle 15):**
  1. **Upgrade or complement `universal-dynamic-bvh3d-nim`** (or extract `universal-ray-aabb-nim` / `universal-gjk-raycast3d-nim`) with the verified watertight Ize (2013) slab test and closest-first raycast/sweep traversal.
  2. **Extract `universal-soft-joints3d-nim`** (or fold Ross Nordby soft coefficients + 3×3/2×2 block joint primitives into a self-contained pure-Nim widget) once verified under `nimble test` in Cycle 15.

---

## 6. Numerical Invariant Plan (To Fold Into Cycle 14 Pre-Flight)

- **Q-1 (Watertight Ray–AABB):** 0/100 misses on axis-aligned face rays (`dir.i = 0, orig.i = min.i`) and 0/10,000 misses on shared-edge seams across `f32`/`f64`.
- **Q-2 (BVH Raycast & Sweep Exactness):** 100% agreement (0 mismatches) between ordered closest-first BVH raycast/sweep and O(N) brute force across 1,000 random AABBs.
- **Q-3 (GJK-Raycast Accuracy):** Sphere–sphere sweep matches analytical TOI within `2e-5` (`distTol = 1e-4`), box–box matches exact `0.25` within `1e-6`, misses return `hit = false`, initial overlap returns `hit = true, λ = 0`.
- **J-1 (Pendulum Drift & Energy):** Per-substep `TGS_Soft` distance pendulum (10 s, 60 Hz, 4 substeps, 30 Hz soft) holds `|L(t) - L0| < 2e-3 m` and `|ΔE/E| < 0.10` in both `f32`/`f64`.
- **J-2 (50:1 Ball-Socket Chain Stability):** 10-link 50:1 heavy-on-light chain stays finite with 3×3 block drift `< 0.25 m` over 5 s.
- **J-3 (5-DOF Hinge Accuracy):** Off-axis twist impulse arrested to `posErr < 2e-3 m`, `axisErr < 1e-3 rad`; angle limit settles within `5e-3 rad` with zero bounce; motor hits `|ω_z - targetVel| < 1e-5 rad/s`.
