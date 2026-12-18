# 049 — Rotational Swept CCD & Quadratic Axial-Projection Conservative Advancement (Q-APCA)

*Cycle 48 (Slot 0 — Research) · 2026-12-18 · Build Slice 13 Track*

---

## 1. Motivation & Current Engine Bottleneck

In `src/nim_physics/dynamics/world.nim` (`finishStepPostSolve`, lines 965–985), opt-in CCD (`ccdEnabled`) currently has four structural limitations:

1. **Pure linear-cast only:** It calls `w.sweepShape(..., disp, ...)` using van den Bergen (2004) GJK-Raycast, completely ignoring `deltaRotVec` (`dTheta`). When `lengthSq(disp) <= eps^2` (e.g., a fast-spinning slender rod, rotor blade, crank arm, or compound assembly rotating in place), CCD is **skipped entirely** and the body tunnels through thin walls, triangles, or other bodies.
2. **Unclamped angular motion:** Even when linear `disp` is non-zero, only `deltaPos` is scaled back to `hit.fraction - 1e-3`, while `deltaRotVec` is committed in full — allowing the body to rotate straight into the obstacle on the same step.
3. **Static-snapshot targets only:** `sweepShape` passes `dispB = zeroVec3[T]()` for every target body, missing bilateral high-speed impacts between two moving dynamic bodies.
4. **No rotational swept AABB:** Broadphase queries use `merge(aabb0, aabb0 + disp)`, which is non-conservative under rotation (e.g., a rod rotating by $\Delta\theta = \pi$ has identical start and end AABBs and misses obstacles swept along the perpendicular axis).

Build Slice 13 addresses this by adding **generic `T: SomeFloat` Rotational Swept CCD** via **Quadratic Taylor Axial-Projection Conservative Advancement (Q-APCA)** and **Exact Cylinder + Sagitta Rotational Swept AABBs** for convex primitives, compound assemblies, triangle meshes, heightfields, and dynamic–dynamic pairs.

---

## 2. Literature & Reference Engine Synthesis

| Source | Method | Key Mechanism | Known Limitation |
|---|---|---|---|
| **Mirtich (1996)**, *Impulse-Based Dynamic Simulation of Rigid Body Systems*, UC Berkeley PhD Thesis, Ch. 2 | Classic Conservative Advancement (CA) | $t \mathrel{+}= (d - d_{\text{target}}) / ((v_A - v_B)\cdot n + r_{\max,A}\|\omega_A\| + r_{\max,B}\|\omega_B\|)$ | Uses isotropic bounding-sphere radius $r_{\max}$ and ignores $\omega \parallel n$; stalls severely on slender spinning rods and grazing near-misses. |
| **Redon, Kheddar & Coquillart (2002)**, *Fast Continuous Collision Detection between Rigid Bodies*, Eurographics 2002 | Interval Arithmetic CCD | Evaluates separating-axis predicates over time intervals $[t_0, t_1]$ with subdivision | High per-pair overhead for arbitrary convex hulls; complex to vectorize/keep zero-alloc. |
| **Tang, Kim & Manocha (2009)**, *C2A: Controlled Conservative Advancement*, ICRA 2009 | Controlled CA | Tighter directional angular motion bounds + BVH culling | Designed primarily for polygonal hierarchies. |
| **Erin Catto (GDC 2013)**, *Continuous Collision* (Box2D `b2TimeOfImpact`) | Bilateral Advancement (BA) | Finds separating axis via GJK at $t_1$, then roots $s(t; n) = d_{\text{target}}$ via secant/bisection | Eliminates grazing Zeno stalls; in 3D, non-monotonic separation along a fixed axis under large $\Delta\theta$ requires conservative step bounds to guarantee zero false negatives. |
| **Bullet Physics** (`btContinuousConvexCollision`) | Bilateral CA | GJK closest-points + Mirtich isotropic angular bound | Same $r_{\max}\|\omega\|$ over-conservatism on slender rods and grazing misses. |
| **Rapier / Parry3D** (`cast_shapes_nonlinear`, `NonlinearRigidMotion`) | Nonlinear Conservative Advancement | Parameterizes helical motion around `local_center` (critical for compound children rotating around parent COM) | Same linear-bound slowdown near grazing passes. |

---

## 3. Mathematical Formulation & Conservativeness Proofs

### 3.1 Helical Rigid Motion (Including Off-COM Compound Children)

For a rigid body moving over normalized step time $t \in [0, 1]$ with COM position $c_0$, orientation $q_0$, linear displacement $\Delta p = v\,\Delta t_{\text{step}}$, and rotation vector $\Delta\theta = \omega\,\Delta t_{\text{step}}$, a shape (or compound child) with body-local transform `localXf` has world transform:

$$T(t) = \big(\text{normalize}(\exp(t\,\Delta\theta) \cdot q_0),\; c_0 + t\,\Delta p\big) \cdot \text{localXf}$$

Any point $p(t) \in A(t)$ has lever arm $r_A(t) = p(t) - (c_{A,0} + t\,\Delta p_A)$ rotating rigidly about the constant world axis $\hat{u}_A = \Delta\theta_A / \|\Delta\theta_A\|$. Crucially, in body-local coordinates the axis $\hat{u}_{A,\text{loc}} = q_{A,0}^{-1} \hat{u}_A$ is **time-invariant**.

### 3.2 Exact Axial Radius $r_{\text{axis}}$ & Axial-Projection CA (APCA)

Define the exact maximum perpendicular distance from the rotation axis through the body COM:

$$r_{\text{axis}}(S, \text{localXf}, q_0, \hat{u}) \triangleq \max_{x \in \text{localXf}(S)} \|x \times \hat{u}_{\text{loc}}\|$$

This is exact and $O(1)$ for spheres ($\|c \times \hat{u}_{\text{loc}}\| + r$), capsules ($\max(\|e_+ \times \hat{u}_{\text{loc}}\|, \|e_- \times \hat{u}_{\text{loc}}\|) + r$), and boxes (max over 8 corners), and exact $O(V)$ for convex hulls (max over vertices + `convexRadius`).

Let $n$ be the unit GJK separating normal from $A(t_0)$ to $B(t_0)$, so for all $a \in A, b \in B$:
$$f_{a,b}(t) \triangleq (p_B(t; b) - p_A(t; a)) \cdot n, \qquad f_{a,b}(t_0) \ge d(t_0) > 0.$$

Differentiating with respect to $t$:
$$-\dot{f}_{a,b}(t) = (\Delta p_A - \Delta p_B)\cdot n + (\Delta\theta_A \times r_A(t))\cdot n - (\Delta\theta_B \times r_B(t))\cdot n$$
$$= (\Delta p_A - \Delta p_B)\cdot n + r_{A,\perp}(t)\cdot(n \times \Delta\theta_A) + r_{B,\perp}(t)\cdot(\Delta\theta_B \times n)$$

Because $n \times \Delta\theta_A \perp \hat{u}_A$ and rotation about $\hat{u}_A$ preserves $\|r_{A,\perp}(t)\| = \|r_{A,\perp}(0)\| \le r_{\text{axis},A}$ for **all** $t \in \mathbb{R}$:

$$-\dot{f}_{a,b}(t) \le V_{\text{APCA}}(n) \triangleq (\Delta p_A - \Delta p_B)\cdot n + r_{\text{axis},A}\|n \times \Delta\theta_A\| + r_{\text{axis},B}\|n \times \Delta\theta_B\|$$

**Theorem 1 (Unconditional Conservativeness of APCA):**
1. $V_{\text{APCA}}(n) \le V_{\text{Mirtich}}(n)$ always, with strict improvement whenever $\hat{u} \not\perp n$ or the shape is non-spherical.
2. When $\Delta\theta \parallel n$ (in-plane spin), $\|n \times \Delta\theta\| = 0$ (zero angular penalty).
3. When a slender rod spins about its long axis, $r_{\text{axis}} = r_{\text{thin}} \ll r_{\max}$.
4. The step $\Delta t_{\text{APCA}} = (d(t_0) - \tfrac{1}{2} d_{\text{target}}) / V_{\text{APCA}}(n)$ is unconditionally conservative for **arbitrarily large** $\|\Delta\theta\|$ (even $\Delta\theta > 2\pi$).

### 3.3 Quadratic Taylor APCA (Q-APCA) — Eliminating Grazing Zeno Stalls

Classic CA and linear APCA still suffer Zeno-like tiny steps at grazing near-misses where a spinning tip sweeps tangentially past a surface ($\dot{p}_A(t_0)\cdot n \approx 0$ while $r_{\text{axis}}\|n \times \Delta\theta\|$ is large).

We bound the **second derivative** $\ddot{p}_A(t) = \Delta\theta_A \times (\Delta\theta_A \times r_A(t)) = -\|\Delta\theta_A\|^2 r_{A,\perp}(t)$:
$$|\ddot{p}_A(t)\cdot n| \le \|\Delta\theta_A\|^2\, r_{\text{axis},A}\|n \times \hat{u}_A\| = r_{\text{axis},A}\,\|\Delta\theta_A\|\,\|n \times \Delta\theta_A\|$$

At $t_0$, the **exact instantaneous** worst-case approach rate over all $a \in A, b \in B$ is computed in just **2 support calls** (no extra GJK):
$$V_0(t_0; n) = (\Delta p_A - \Delta p_B)\cdot n + \big(\text{supportWorld}(A(t_0), n\times\Delta\theta_A) - c_A(t_0)\big)\cdot(n\times\Delta\theta_A) + \big(\text{supportWorld}(B(t_0), \Delta\theta_B\times n) - c_B(t_0)\big)\cdot(\Delta\theta_B\times n)$$

With $A_{\max}(n) = r_{\text{axis},A}\|\Delta\theta_A\|\|n\times\Delta\theta_A\| + r_{\text{axis},B}\|\Delta\theta_B\|\|n\times\Delta\theta_B\|$, Taylor's theorem with integral remainder guarantees for all $a \in A, b \in B$ and all $\Delta t \ge 0$:

$$f_{a,b}(t_0 + \Delta t) \ge d(t_0) - V_0(t_0; n)\,\Delta t - \tfrac{1}{2} A_{\max}(n)\,\Delta t^2$$

**Theorem 2 (Unconditional Conservativeness & Grazing Acceleration of Q-APCA):**
Taking $\Delta t = \max(\Delta t_{\text{APCA}}, \Delta t_{\text{quad}})$, where $\Delta t_{\text{quad}}$ is the unique positive root of $\tfrac{1}{2}A_{\max}\Delta t^2 + V_0\Delta t - d_{\text{clear}} = 0$, is **100% unconditionally conservative** for arbitrary $\Delta\theta$, and accelerates grazing passes from $O(d / (r\omega))$ to $O(\sqrt{2d / (r\omega^2)})$.

### 3.4 Exact Cylinder + Sagitta Rotational Swept AABB (`sweptRotationalAabb`)

For broadphase culling of a rotating + translating body over $t \in [0, 1]$:
1. **Exact Cylinder-Swept AABB (valid for all $\theta \ge 0$, including $\theta > 2\pi$):** Project the swept cylinder of axis $\hat{u}$, axial extent $[z_{\min}, z_{\max}]$, and radius $r_{\text{axis}}$ onto each world axis $e_k$ using $\sqrt{1 - u_k^2}$, then sweep by $\Delta p$.
2. **Sagitta-Inflated Endpoint AABB (valid for $\theta \le \pi$):** Compute `merge(aabb(0), aabb(1))` and inflate axis $k$ by the circular-arc sagitta $r_{\text{axis}}(1 - \cos(\theta/2))\sqrt{1 - u_k^2}$. Because translation + chord is affine in $t$, its maximum is attained at $t \in \{0, 1\}$, making this bound exact for combined translation + rotation and $O(\theta^2)$ tight at typical timesteps.
3. **Intersection:** For $\theta \le \pi$, intersecting the two conservative supersets is strictly conservative and tighter than either alone.

---

## 4. Empirical Verification in Nim 2.4.4 (`--mm:arc -d:release`)

Prototypes: `vault/prototypes/rot_ccd_proto.nim` and `vault/prototypes/rot_ccd_qapca.nim`.

### 4.1 Swept Rotational AABB Conservativeness (2,000 Random Trials Each, $\theta \in [0, 3.5\pi]$)

| Precision | Trials | Containment Violations (41 samples/trial) | Avg Volume vs Swept Bounding Sphere |
|---|---:|---:|---:|
| `float32` | 2,000 | **0** | **0.650×** (35.0% tighter) |
| `float64` | 2,000 | **0** | **0.654×** (34.6% tighter) |

### 4.2 Scenario Benchmark: Mirtich CA vs Linear APCA vs Q-APCA (`targetDist = 1e-4`)

| Scenario | Ground-Truth TOI (`f64`) | Mirtich Iters | Linear APCA Iters | Q-APCA Iters (`f32` / `f64`) | Q-APCA Status & TOI Error (`f64`) |
|---|---:|---:|---:|---:|---|
| `1_pure_rot_rod` (40:1 rod, `disp=0`, $\pi/2$) | `0.50020` | 9 | 9 | **5 / 5** | `tsHit`, err `4.25e-05` |
| `2_long_axis_spin` (rod spinning about long axis) | `0.68965` | 87 | 8 | **8 / 8** | `tsHit`, err `3.95e-05` (**10.9×** fewer iters) |
| `3_inplane_spin` ($\omega \parallel n$) | `0.70000` | 109 | 2 | **2 / 2** | `tsHit`, err `2.50e-05` (**54.5×** fewer iters) |
| `4_dyn_dyn_tumble` (bilateral 3D tumbling boxes) | `0.65106` | 19 | 13 | **13 / 13** | `tsHit`, err `2.93e-05` |
| `5_compound_arm` (1.8 m off-COM child vs capsule) | `0.58755` | 9 | 9 | **8 / 9** | `tsHit`, err `1.62e-05` |
| `6_grazing_miss` (1.375 mm grazing clearance) | `miss` | 128 (timeout) | 128 (timeout) | **28 / 28** | **`tsSeparated`** (Zeno stall eliminated!) |
| `7_pi_spin_rod` (extreme $\Delta\theta = \pi$) | `0.25010` | 9 | 9 | **5 / 5** | `tsHit`, err `2.13e-05` |

**Throughput (`4_dyn_dyn_tumble`, Q-APCA, 10,000 queries, `--mm:arc -d:release`):**
- `float32`: **14.46 µs/query**
- `float64`: **15.96 µs/query**

**500-Trial Randomized 3D Bilateral Tumbling Stress Test (`f64`):**
- Avg iterations: Mirtich `20.0` → Linear APCA `15.3` → **Q-APCA `13.7`** (31.5% reduction over Mirtich).
- **0 false positives** across both `f32` and `f64`.

---

## 5. Critical Engine Bug Discovered in `gjk_epa.nim`

During the 500-trial stress test, we discovered a latent bug in `src/nim_physics/collision/gjk_epa.nim` line 191 (`pointOutsidePlane`):

```nim
let n = cross(b - a, c - a)
let signO = dot(-a, n)
let signD = dot(opp - a, n)
if abs(signD) <= eps[T]() * eps[T]():
  return 0
```

- `signD` is $6\times$ the signed tetrahedron volume ($\text{m}^3$), whose floating-point roundoff on a scale-$L$ box is $O(\epsilon L^3)$, **not** $O(\epsilon^2)$ (`4.93e-32` in `f64`).
- When GJK forms a nearly coplanar 4-vertex simplex on box faces, `abs(signD)` is pure roundoff ($\sim 10^{-17}$ in `f64`, $\sim 10^{-8}$ in `f32`) yet exceeds `eps[T]()^2`, so `pointOutsidePlane` fails to return `0` (degenerate) and `closestOnTetrahedron` can spuriously return `inside = true` when shapes are **12.86 cm apart**!
- Independently reproduced against analytic SAT (`collideShapes`): **3 / 20,200** false-positive `gjkClosestShapes` intersections in `f32` (and 4 / 250,000 in `f64`).
- **Fix for Build Slice 13:** Replace `abs(signD) <= eps[T]() * eps[T]()` with a scale-aware degeneracy check:
  `let nLenSq = lengthSq(n); let dLenSq = lengthSq(opp - a); if nLenSq <= eps[T]()^2 or signD * signD <= (eps[T]() * T(16))^2 * nLenSq * dLenSq: return 0`.
  (Also audit `cg/universal_gjk_epa3d_nim` for the same threshold.)

Also note a second `float32` pitfall observed in `rot_ccd_proto.nim`:
- Do **not** clamp `sep` using `dot(supportWorld(B, -n) - supportWorld(A, n), n)` on raw `f32` GJK normals against large faces (e.g. a 5 m tall wall): a $10^{-3}$ rad tilt in `n` shifts the support point to a 5 m corner and artificially drops `exactSep` by 5 mm, causing false hits on grazing misses. Relying on `gjk.distance` with tighter `relTol = 1e-4, absTol = 1e-5` (`f32`) / `1e-7, 1e-8` (`f64`) eliminated the false hit cleanly.

---

## 6. Cartograph Registry Audit & Reuse / Extraction Plan

Searched `.cartograph/departments/` (only `woodworking` exists; no physics department) and `.cartograph/library/` (`widget.json` grep for `ccd|sweep|toi|conservative|rotational`):
- `universal-thin-shell-ccd-nim` v1.0.0 — cloth/thin-shell VF/EE ACCD + Tight Inclusion (not rigid convex rotational TOI).
- `universal-quat3d-nim`, `universal-aabb3d-nim`, `universal-gjk-epa3d-nim` — existing Nim widgets to **reuse** (with `pointOutsidePlane` audited in `gjk_epa.nim`).
- **No rigid-body rotational Conservative Advancement / TOI widget exists in Cartograph.**
- **Extraction planned for Build Slice 13:** `universal-rotational-ccd3d-nim` v1.0.0 — self-contained generic `T: SomeFloat` `RigidMotion`, `computeAxisBounds`, `sweptRotationalAabb`, and Q-APCA `toiConservativeAdvancement`.

---

## 7. Next Research Steps (Slice 13 Queue)

- **Cycle 49 (Slot 1):** World-level rotational CCD pipeline — dynamic–dynamic bilateral TOI ordering, static/trimesh/heightfield/compound rotational sweeps, post-TOI clamping of **both** `deltaPos` and `deltaRotVec` + angular/linear impact velocity projection (preventing post-clamp tunneling and energy injection), and `0.00 allocs/step` scratch buffers.
- **Cycle 50 (Slot 2):** Build Slice 13 pre-flight API spec, `gjk_epa.nim` degeneracy fix verification, `CCD-1..CCD-10` numerical invariant test plan, and Cartograph widget spec.
