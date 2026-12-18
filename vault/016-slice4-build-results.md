# 016 — Build Slice 4 Results: Layer 2 Queries/CCD & Layer 3 Rigid-Body Dynamics

**Cycle:** 15 (Slot 3 — Build Slice 4)  
**Date:** 2026-12-17  
**Spec followed:** `vault/015-dynamics-slice4-preflight.md`

---

## 1. What Was Built

### Layer 2 Extension (`src/nim_physics/collision/`)
- **`broadphase.nim`**: Added read-only BVH traversal accessors (`rootNode*`, `nodeBounds*`, `nodeLeft*`, `nodeRight*`, `nodeUserId*`, `nodeIsLeaf*`) so query traversal composes directly over `DynamicBvh[T]`.
- **`queries.nim`**:
  - `rayAabb*[T]`: IEEE-754 safe (`d == 0` explicit handling) + Ize (2013) `1 + 2*gamma_3` watertight slab test.
  - `raycast*[T]` and `sweepAabb*[T]` on `DynamicBvh[T]`: ordered closest-first traversal with dynamic `maxFraction` pruning.
  - `raycastSphere*`, `raycastBox*`, `raycastCapsule*`, `raycastShape*`: exact analytic raycasts + GJK-Raycast fallback for convex hulls.
  - `castShape*[T]`: analytic sphere–sphere fast-path (1 iteration) + local-origin van den Bergen (2004) GJK-Raycast linear-cast sweep.

### Layer 3 Rigid-Body Dynamics (`src/nim_physics/dynamics/`)
1. **`arena.nim`**: Generational 64-bit `BodyHandle(index, gen)` with FIFO slot recycling, O(1) swap-remove dense backing, and 3-tier Hot/Warm/Cold split (`BodyState[T]`, `BodySim[T]`, `BodyMeta`).
2. **`islands.nim`**: Path-halving + union-by-rank `UnionFind` and deterministic `buildIslands` assigning canonical island IDs sorted by minimum body index.
3. **`graph_color.nim`**: Greedy 64-bit bitmask undirected edge colorer `colorConstraints` with static-last priority range (`20 ..< 23`) and overflow bucket (`23`).
4. **`sleeping.nim`**: Jolt-style 3-point bounding-sphere `SleepTracker[T]` and `updateBodySleep`.
5. **`contact_cache.nim`**: Duff et al. (2017) branchless `duffOnb`, `reprojectTangentImpulse`, and double-buffered sorted-merge `ContactCache[T]` keyed by canonical `PairKey` and matched by `featureId`.
6. **`solver.nim`**: `TGS_Soft` contact solver (`computeSoftCoeffs`, `buildSolverContact`, `warmStartContacts`, `solveContacts`, `applyRestitution`) with units-exact `iCoeff * normalImpulse`, midpoint lever arms, exact 2×2 block + isotropic 2D Coulomb disk friction, speculative contacts, and post-substep single-shot restitution.
7. **`joints.nim`**: Core 3D soft joints (`jkDistance`, `jkBallSocket`, `jkHinge` with optional velocity motor & angular limits, `collideConnected = false` default) with per-substep anchor refresh and exact 3×3 block linear solve.
8. **`world.nim`**: High-level `PhysicsWorld[T]` tying together broadphase, narrowphase, contact cache, islands, graph coloring, sleeping, joints, gyroscopic rotation modes, `raycast`, `sweepShape`, opt-in Linear-Cast CCD, and `worldStateHash`.
9. **`src/nim_physics.nim`**: Re-exports `queries` and all Layer 3 `dynamics/*` modules.

---

## 2. Measured Numerical Invariant Results (`tests/test_dynamics.nim`)

Verified with Nim 2.4.4 across **4 build profiles**:
- `--mm:arc` (Debug)
- `--mm:orc` (Debug)
- `--mm:arc -d:release`
- `--mm:arc -d:release --passC:-march=native`

All 5 test suites (`test_smoke`, `test_math_invariants`, `test_integrators_and_rotation`, `test_collision`, `test_dynamics`) passed **100%** for both `float32` and `float64`.

| Invariant | Scenario | `float32` Measured | `float64` Measured | Tolerance | Status |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **DYN-1** | Generational arena (1,000 random ops, FIFO + swap-remove) | 0 errors | 0 errors | Exact | PASS |
| **DYN-2** | Canonical islands + GC-1/GC-2/GC-3 (100 bodies, 30 static) | 0 conflicts, 30/30 static-last | 0 conflicts, 30/30 static-last | Exact | PASS |
| **DYN-3** | 10-box 3D resting stack (5 s @ 60 Hz) | `maxYErr=2.802e-2`, `driftXZ=2.878e-2`, `KE=4.890e-5` | `maxYErr=2.821e-2`, `driftXZ=1.204e-2`, `KE=5.611e-4` | `<5e-2`, `<5e-2`, `<5e-3 / 1e-3` | PASS |
| **DYN-4** | 100:1 heavy-on-light 3D stack (3 s @ 60 Hz) | `light=7.969e-3`, `heavy=1.353e-2` | `light=4.676e-3`, `heavy=1.232e-2` | `<2e-2 / <3e-2` | PASS |
| **DYN-5** | Sphere bounce `h0=5 m` (`e=0, 0.5, 0.8, 1.0`) | `0.0000, 1.1988, 3.1698, 4.9909 m` | `0.0000, 1.1988, 3.1698, 4.9909 m` | `<1e-3, <0.08, <0.08, <0.02` | PASS |
| **DYN-6** | Isotropic 2D Coulomb disk (0°/22.5°/45°) | `spread=0.000255%`, `angErr=0.000020°` | `spread=0.000000%`, `angErr=0.000000°` | `<0.01%`, `<0.01°` | PASS |
| **DYN-7** | Free-space 3D off-center collision `|ΔP|` | `7.276e-7` | `1.807e-15` | `<1e-5 / <1e-13` | PASS |
| **DYN-8** | 5-box stack sleeping & immediate island wake | Slept step 31 (`0.52 s`) | Slept step 32 (`0.53 s`) | `<=90` steps + instant wake | PASS |
| **DYN-9** | `60 m/s` sphere vs `0.1 m` wall (speculative + CCD) | `finalX=0.6998 m` | `finalX=0.7000 m` | `|x-0.70|<0.01` | PASS |
| **DYN-10** | Bitwise determinism across ARC/ORC/Release/Native | `0xB1CA543EB10E0FB8` (exact 4/4) | `0x470A5AC2173517CB` (exact 4/4) | 0-bit diff | PASS |
| **Q-1..Q-3** | Watertight ray–AABB (10k seams), BVH (1k rays), GJK-Raycast TOI | 0 seam misses, 0 BVH mismatches, TOI `<2e-5` | 0 seam misses, 0 BVH mismatches, TOI `<2e-5` | Exact / `<2e-5` | PASS |
| **J-1** | Distance pendulum (`L0=2 m`, 3 s) | `maxLenErr=5.250e-4 m` | `maxLenErr=5.248e-4 m` | `<2e-3 m` | PASS |
| **J-2** | 50:1 Ball-Socket 10-link chain (2 s) | `tipDrift=5.956e-2 m` | `tipDrift=5.956e-2 m` | `<0.25 m` | PASS |
| **J-3** | 5-DOF Hinge + velocity motor (`4.0 rad/s`) | `pos=1.197e-4`, `axis=0.000`, `ω=0.000` | `pos=1.198e-4`, `axis=0.000`, `ω=0.000` | `<2e-3, <1e-3, <1e-5` | PASS |

---

## 3. Cartograph Search, Reuse & Extractions

- **Searched:** `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/` (8 prior Nim widgets from Slices 1–3; no generational arena, union-find, graph-coloring, or ONB widgets existed).
- **Reused:** Built directly on Layer 0–2 modules backing all 8 validated Cartograph Nim widgets.
- **Extracted, Validated (`cartograph validate`), & Checked In (`cartograph checkin`):**
  1. `universal-gen-arena-nim` v1.0.0 — generic 64-bit generational handle arena with FIFO slot recycling and O(1) swap-remove dense backing.
  2. `universal-union-find-nim` v1.0.0 — path-halving + union-by-rank disjoint-set forest with deterministic canonical component labeling.
  3. `universal-graph-coloring-nim` v1.0.0 — greedy 64-bit bitmask undirected edge graph colorer with priority range and overflow bucket.
  4. `universal-onb3d-nim` v1.0.0 — Duff et al. (2017) branchless singularity-free 3D orthonormal basis and tangent-plane re-projection (`float32`/`float64`).

---

## 4. Newly Discovered Open Questions

- **Speculative contact restitution timing:** When `speculativeMargin > 0` with dynamic `pairSpec = max(m, |vRel|*dt)`, a fast falling sphere creates a speculative contact on the frame before surface impact, so `vn0` is sampled before the final frame's gravity acceleration. Investigating a speculative-contact velocity prediction or gating `restitutionBias` by `sep0 <= 0` (or predicted impact velocity `sqrt(vn0^2 + 2*g*sep0)`) would give exact `e^2` bounce heights even with speculative contacts active.
- **Parallel island & graph-colored solver execution:** `PhysicsWorld` now computes deterministic canonical islands (`lastIslands`) and 24-color edge buckets (`lastColors`) every frame; wiring Nim `std/threadpool` / `malebolgia` or wide-4 SIMD over those color buckets is ready for Layer 4 scaling.
- **Next major vertical slice (Build Slice 5):** Layer 5 Soft Bodies (Small Steps XPBD cloth/tetrahedral FEM + Stable Neo-Hookean + two-way rigid–soft coupling + conservative/non-conservative force fields from Note 010) and/or `universal-ray-aabb-nim` + `universal-soft-joints3d-nim` Cartograph extractions.
