# 013 — Persistent Contact Cache, Tangent Warm-Start Re-Projection, Isotropic 2D Friction & TGS_Soft Restitution

*Cycle 12 / Slot 0 research note (2026-12-17). First research wake for Layer 3 (Rigid Body World & `TGS_Soft` Contact Solver, Build Slice 4 at Cycle 15). Bridges Layer 2's `ContactManifold[T]` (Note 012) with Note 005 (Hot/Cold AoS storage), Note 006 (`TGS_Soft`), and Note 009 (islands, sleeping, graph coloring).*

---

## 1. Research Question

When wiring Layer 2's `DynamicBvh` + `ContactManifold[T]` into a full 3D `TGS_Soft` rigid-body solver, four subtle implementation details make or break physical accuracy, resting stability, and bitwise determinism:
1. **Persistent contact-manifold cache & stale-pair eviction:** How should `BodyPair -> ContactManifold[T]` persist across frames with `featureId` impulse matching while guaranteeing 100% bitwise determinism and zero-allocation steady state?
2. **Tangent-basis discontinuity under warm starting:** Duff et al. (2017) branchless ONB has a sign flip at `n.z == 0`. How much impulse error does raw scalar `(tangentImpulse1, tangentImpulse2)` reuse inject when a contact normal rotates or crosses `n.z == 0`, and how does world-space tangent re-projection fix it?
3. **Isotropic 2D Coulomb friction:** How severe is independent 1D tangent box clamping vs coupled 2D Coulomb disk clamping (and exact 2×2 tangent block solves for anisotropic rotational inertia)?
4. **Restitution inside `TGS_Soft`:** Where in the 4-substep loop should restitution `e` be applied, and how should `restitutionThreshold` be calibrated so high-speed impacts hit exact `h1 / h0 = e^2` while resting stacks settle to `KE ~ 0`?

---

## 2. Reference Engine & Paper Synthesis

### 2.1 Persistent Contact Cache & Feature-ID Matching
*Sources: Erin Catto, Box2D v3 (`b2ContactSolver` / `b2Manifold`, 2024); Jorrit Rouwe, Jolt Physics (`ContactConstraintManager`, `Docs/Architecture.md`).*
- Both Box2D v3 and Jolt persist contact impulses across frames keyed by canonical body-pair IDs and per-point topological `featureId` (packed `(refFace, incFace, inEdge, outEdge)`, already produced by `src/nim_physics/collision/manifold.nim`).
- **Determinism hazard with hash tables:** Iterating an open-addressed `Table[PairKey, Entry]` directly depends on table capacity and probe/deletion history. Even if sorted afterward, hash-table rebuild + sort wastes memory bandwidth.
- **Canonical sorted-merge architecture:** Because `DynamicBvh.queryPairs` already emits canonical sorted pairs `(minId, maxId)`, double-buffering two dense sorted `seq[ContactCacheEntry[T]]` buffers (`cacheCur`, `cacheNext`) and advancing a two-pointer merge in $O(N + M)$:
  - Preserves matched pairs and transfers impulses by `featureId`.
  - Automatically evicts stale pairs in the same linear pass (no tombstones, no hash lookups, zero steady-state allocations).
  - Guarantees canonical pair iteration order independent of insertion history.

### 2.2 Branchless Orthonormal Basis & Tangent Impulse Re-Projection
*Sources: Tom Duff, James Burgess, Per Christensen, Christophe Hery, Andrew Kensler, Max Liani & Ryusuke Villemin, "Building an Orthonormal Basis, Revisited", Journal of Computer Graphics Techniques (JCGT) 6(1):1–8 (2017).*
- Duff's branchless ONB constructs `(t1, t2)` from unit normal `n` with zero trig and one branch/copysign on `n.z >= 0`:
  ```nim
  func duffOnb*[T: SomeFloat](n: Vec3[T]): tuple[t1, t2: Vec3[T]] {.inline.} =
    let sign = if n.z >= T(0): T(1) else: T(-1)
    let a = -T(1) / (sign + n.z)
    let b = n.x * n.y * a
    result.t1 = vec3(T(1) + sign * n.x * n.x * a, sign * b, -sign * n.x)
    result.t2 = vec3(b, sign + n.y * n.y * a, -n.y)
  ```
- **Equatorial sign-flip trap:** At `n.z == 0`, `sign` flips from `+1` to `-1`, rotating/inverting `(t1, t2)` in the tangent plane. Copying scalar `(tangentImpulse1, tangentImpulse2)` across frames reverses the warm-started friction impulse whenever a rolling/tumbling contact normal crosses `n.z = 0`.
- **Fix:** Store the previous frame's `normal` (or `t1, t2`) in the cached manifold entry. During `featureId` impulse transfer, reconstruct the world-space tangent impulse `J_t = t1Old * j1Old + t2Old * j2Old` and project onto the new basis:
  ```nim
  j1New = dot(J_t, t1New)
  j2New = dot(J_t, t2New)
  ```
  This is exact to machine precision under tangent-basis rotations/flips and naturally sheds only the out-of-plane component when `n` tilts.

### 2.3 Isotropic 2D Coulomb Disk Friction
*Sources: Erin Catto, GDC 2009/2014; Jorrit Rouwe, Jolt Physics `ContactConstraintManager`.*
- Clamping `t1` and `t2` independently to `[-mu * lambdaN, +mu * lambdaN]` forms a friction *square* of radius `sqrt(2) * mu * lambdaN` along the diagonals, producing up to **+41.4% excess friction** and curving sliding trajectories toward the tangent axes.
- Solving the coupled 2×2 tangent effective mass system `K * dLambdaT = -vT` (where `K12 = dot(t1, invM_eff * t2)` captures anisotropic rotational inertia coupling) and projecting the accumulated `(j1, j2)` onto the disk `hypot(j1, j2) <= mu * lambdaN` yields exact isotropic Coulomb friction at every azimuth angle.

### 2.4 Restitution inside `TGS_Soft`
*Sources: Erin Catto, "Solver2D" / Box2D v3.0 (`b2ContactSolver`, 2024); Jolt Physics `mMinVelocityForRestitution = 1.0f`.*
- Applying restitution as a velocity bias inside a soft-constraint substep (`massCoeff < 1`) damps the bounce impulse and destroys rebound energy.
- Box2D v3 captures pre-step impact velocity `vn0` before substep 0 and applies restitution **once** (with full rigid effective mass `massCoeff = 1, impulseCoeff = 0`) when `vn0 < -restitutionThreshold` (default `1.0 m/s`), either on the first impacting substep or in the post-position relaxation pass.

---

## 3. Empirical Verification in Nim 2.4.4 (`-d:release --mm:arc --passC:-ffp-contract=off`)

All four hypotheses were measured directly on this machine with Nim 2.4.4 + GCC 14.2.0 using `src/nim_physics/math/` and `src/nim_physics/determinism.nim`.

### 3.1 Experiment 1 — Duff ONB Equator Flip & World-Space Re-Projection (`float64`)

| Test case (`|J_old| = 4.081666 N·s`) | Raw scalar copy error | World-space re-projection error |
|---|---:|---:|
| Equator crossing (`n.z: +1e-5 -> -1e-5`, `dot(t1Old, t1New) = -0.9231`) | **`8.004806e+00 N·s`** (reversed!) | **`5.923077e-05 N·s`** |
| 5° normal rotation (vs exact projection onto new tangent plane) | `2.600171e-01 N·s` | **`6.280370e-16 N·s`** |

### 3.2 Experiment 2 — Isotropic 2D Coulomb Disk vs 1D Box Clamp
1 kg sliding block, `v0 = 5.0 m/s`, `mu = 0.4`, `g = 9.81 m/s^2`, `dt = 1/60 s`, 4 substeps (`h = 1/240 s`).
Analytical: `dist = 3.185525 m`, `stopTime = 1.274210 s`.

| Mode | Azimuth `0°` dist (err, path dev) | Azimuth `15°` dist (err, path dev) | Azimuth `30°` dist (err, path dev) | Azimuth `45°` dist (err, path dev) |
|---|---|---|---|---|
| `fmBox1D` (independent) | `3.1751 m` (-0.33%, 0.000°) | `2.9696 m` (**-6.78%, 10.931°**) | `2.5082 m` (**-21.26%, 11.613°**) | `2.2421 m` (**-29.62%**, 0.000°) |
| `fmDiskSeq` (2D disk) | `3.1751 m` (-0.33%, 0.000°) | `3.1751 m` (**-0.33%, 0.000°**) | `3.1751 m` (**-0.33%, 0.000°**) | `3.1751 m` (**-0.33%, 0.000°**) |
| `fmDiskBlock2x2` (2×2 + disk) | `3.1751 m` (-0.33%, 0.000°) | `3.1751 m` (**-0.33%, 0.000°**) | `3.1751 m` (**-0.33%, 0.000°**) | `3.1751 m` (**-0.33%, 0.000°**) |

*(The uniform -0.33% offset at all angles is the exact `O(h)` discrete-time half-step shift `v0*h/2` at `h = 1/240 s`.)*

### 3.3 Experiment 3 — `TGS_Soft` Restitution & Bounce Threshold (`h0 = 5.0 m`, `dt = 1/60 s`, 4 substeps)

| Mode (`threshold = 1.0 m/s`) | `e = 0.0` (`e^2 = 0.00`) | `e = 0.5` (`e^2 = 0.25`) | `e = 0.8` (`e^2 = 0.64`) | `e = 1.0` (`e^2 = 1.00`) |
|---|---:|---:|---:|---:|
| `rmEverySubstep` (soft bias) | `0.00000` | `0.11603` (**-0.134**) | `0.29648` (**-0.344**) | `0.46307` (**-0.537**) |
| `rmSubstep0Only` (rigid imp) | `0.00000` | **`0.24726` (-0.003)** | **`0.63108` (-0.009)** | **`0.98505` (-0.015)** |
| `rmRelaxPass` (Box2D v3) | `0.00000` | `0.24317` (-0.007) | `0.62454` (-0.015) | `0.97688` (-0.023) |

**Dropped 5-box stack (`e = 0.5`, 2 cm initial gaps, 10 s settle, `rmRelaxPass` + per-substep warm start):**
- `threshold = 1.00 m/s`: `maxPen = 0.002209 m`, `restKE = 1.193e-27 J`.
- Recommendation: Use **rigid-mass single-shot restitution** (`massCoeff = 1, impulseCoeff = 0`) applied once per step on the first impacting substep (or relaxation pass) when pre-step `vn0 < -restitutionThreshold` (default `1.0 m/s`).

### 3.4 Experiment 4 — Sorted-Merge Persistent Contact Cache vs `Table` + Re-Order
5,000 active contact pairs, 10% per-frame churn, averaged over 200 frames:
- **Double-buffered sorted-merge `seq`:** **`0.0645 ms/frame`** (64.5 µs)
- **`std/tables.Table` + canonical re-order:** `0.4329 ms/frame` (**6.71× slower**)
- **Determinism check:** Reversed input pair order sorted canonically produced identical FNV-1a 64-bit hash `0x671D430FBDF8FE7E` (0-bit difference).

---

## 4. Architectural Decisions for Build Slice 4

1. **Contact Cache (`src/nim_physics/dynamics/contact_cache.nim`):**
   - Double-buffered sorted `seq[CachedManifold[T]]` keyed by canonical `PairKey = (uint64(minBodyIdx) shl 32) or uint64(maxBodyIdx)`.
   - Stores `prevNormal: Vec3[T]` and `ContactManifold[T]` (which already carries `featureId`, `normalImpulse`, `tangentImpulse1`, `tangentImpulse2`).
   - On `featureId` match: transfer `normalImpulse` (scaled by `warmStartFraction`, default `1.0` per-substep) and **re-project** `J_t = t1Old * j1Old + t2Old * j2Old` onto `duffOnb(newNormal)`.
2. **Friction & Restitution (`src/nim_physics/dynamics/solver.nim`):**
   - Use **exact 2×2 block tangent solve + 2D Coulomb disk projection** (`hypot(j1, j2) <= mu * lambdaN`) per contact point.
   - Use **single-shot rigid-mass restitution** gated by `vn0 < -restitutionThreshold` (default `1.0 m/s`, configurable per world; `0.0` allowed in scientific tests).
   - Combine friction via geometric mean `mu = sqrt(muA * muB)` and restitution via `max(eA, eB)` (matching Box2D v3 / Jolt defaults, with future material-combine-mode hook).

---

## 5. Cartograph Search & Extraction Plan

- **Searched `.cartograph/departments/` and `.cartograph/library/`:**
  - Only department present is `woodworking` (no physics/simulation department).
  - Existing Nim widgets in `.cartograph/library/universal/` (8 total from Slices 1–3): `universal-quat3d-nim`, `universal-aabb3d-nim`, `universal-fp-state-hash-nim`, `universal-symplectic-integrators-nim`, `universal-rigid-rotation-nim`, `universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, `universal-contact-manifold3d-nim`.
  - No ONB, soft-constraint, contact-cache, generational-arena, union-find, or graph-coloring Nim widgets exist yet.
- **Reuse in Build Slice 4:** Layer 3 will reuse Layer 0–2 modules (which back the 8 checked-in Nim widgets).
- **New Cartograph extraction candidates for Build Slice 4 (Cycle 15):**
  - `universal-onb3d-nim` (Duff et al. 2017 branchless 3D ONB + world-space tangent-impulse re-projection)
  - `universal-gen-arena-nim` (64-bit generational handle arena + dense swap-remove storage)
  - `universal-union-find-nim` (path-halving, union-by-rank deterministic disjoint-set forest)
