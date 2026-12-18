# 020 — Build Slice 5 Results: Layer 5 Soft Bodies (XPBD) & Force Fields

*Cycle 19 (Slot 3 — Build Wake) · Build #5*
*Environment: Nim 2.4.4, GCC 14.2.0, `--mm:arc`, `--mm:orc`, `-d:release`, `-ffp-contract=off`*

---

## 1. Summary of What Was Built

Implemented Layer 5 soft-body simulation (Small-Steps XPBD) and compile-time split 3D force fields, generic over `T: SomeFloat` (`float32` and `float64`) and re-exported from `src/nim_physics.nim`:

| Module | Key Exports |
|---|---|
| `src/nim_physics/soft/mesh.nim` | `TetMesh[T]`, `ClothMesh[T]`, `EdgeConstraint[T]`, `HingeConstraint[T]`, `LraConstraint[T]`, `boxTetMesh` (5-tet Kuhn default, 6-tet Freudenthal option), `clothGrid`, `validateTetMesh`, `computeIsometricQ`, `extractClothConstraints` |
| `src/nim_physics/soft/spatial_hash.nim` | `SpatialHash3D[T]`, `SpatialHashPair`, `initSpatialHash3D`, `rebuild`, `queryPairs` (flat prefix-sum buckets, timestamp dedup, zero `Table` allocations, canonically sorted `a < b` pairs) |
| `src/nim_physics/soft/constraints.nim` | `TetRest[T]`, `lameParams` (`nu >= 0.25` / `lambda_eff = max(lambda, mu)` guard), `solveDistance`, `solveSignedTetVolume`, `solveStableNeoHookeanCoupled` (Coupled 2×2 Block SNH), `signedDihedralAngleAndGrad`, `solveDihedralBend` (singularity-free signed-`atan2`), `solveIsometricBend`, `solveLra` |
| `src/nim_physics/soft/soft_body.nim` | `SoftBody[T]` (local-origin coordinates), `initTetSoftBody`, `initClothSoftBody`, `worldPos`, `setWorldPos`, `pinVertex`, `recenterOrigin`, `computeWorldAabb`, `totalVolume`, `hashSoftBody` |
| `src/nim_physics/soft/xpbd.nim` | `SoftPlane[T]`, `SoftSolverConfig[T]`, `solveConstraintsOnce`, `applyPositionalFriction` (Müller 2020 §3.5), `stepSoftBody` |
| `src/nim_physics/soft/coupling.nim` | `SoftVertexContact[T]`, `testVertexVsShape` (analytic `skSphere`/`skBox`/`skCapsule` + Layer 2 `gjkEpaConvexMargin` fallback for `skConvexHull`), `applyTwoWayVertexImpulse`, `stepSoftWithWorld` (BVH broadphase, canonical body sort, two-way impulse & rigid wake) |
| `src/nim_physics/fields/fields.nim` | `ConservativeField[T]`, `CompositeConservativeField[T]`, `evalAccel`, `evalPotential`, `stepParticleVerlet`, `stepParticleYoshida4` (compile-time restricted to conservative fields), `DissipativeField[T]`, `CompositeDissipativeField[T]`, `evalDissipativeForce`, `applyFieldToSoftBody`, `applyFieldToWorld` |
| `tests/test_soft_and_fields.nim` | Full unit + quantitative invariant suite `S-1..S-9` across `float32` and `float64` |

---

## 2. Verified Numerical Invariant Measurements (`tests/test_soft_and_fields.nim`)

All 6 test binaries in `nimble test` pass with 0 failures. `test_soft_and_fields.nim` was additionally verified under `--mm:arc -d:release` and `--mm:orc -d:release`:

| ID | Invariant | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|---|
| **S-1** | 10-seg hanging chain elongation (`S=10` / `S=20`) | `2.273e-03` / `5.683e-04` | `3.766e-03` / `4.027e-04` | PASS |
| **S-2** | Large-coordinate pendulum at `1e6 m` (`velDiff` / `edgeErr`) | `0.000e+00` / `1.110e-16` | `0.000e+00` / `0.000e+00` | PASS |
| **S-3** | Tet inversion recovery from `-2·V0` (`volRatio`, zero NaN) | `0.999918` | `0.999922` | PASS |
| **S-4** | Rest-state & rigid-motion invariance (SNH 1s / rotated cloth 1s) | `6.490e-20 m` / `0.000e+00 m` | `5.254e-11 m` / `0.000e+00 m` | PASS |
| **S-5** | Singularity-free dihedral bend (`maxFD` / `symErr` / `|L|`) | `2.437e-09` / `0.000e+00` / `0.000e+00` | `8.678e-05` / `0.000e+00` / `0.000e+00` | PASS |
| **S-6** | Two-way impulse (`|dP|` / `|dL|`) + 20° ramp (`mu=0.5` / `mu=0.2`) | `2.289e-16` / `6.661e-16`; `0.0024 m` / `1.3581 m` | `1.192e-07` / `2.384e-07`; `0.0024 m` / `1.3634 m` | PASS |
| **S-7** | Self-collision `SpatialHash3D` vs `O(N^2)` brute-force (289 verts) | `1654 / 1654` exact match | `1654 / 1654` exact match | PASS |
| **S-8** | Force fields (`Yoshida4` 100s `dE` / quad drag / buoyancy eq.) | `7.577e-10` / `5.404e-10` / `1.183e-10 m` | `3.345e-05` / `5.120e-07` / `6.909e-08 m` | PASS |
| **S-9** | Bitwise determinism (Debug ARC / Release ARC / Release ORC) | `0x16e814768ed8ef8e` (exact 3-way match) | `0x3d7e74578d8d4ec4` (exact 3-way match) | PASS |

Compile-time check verified via `when compiles(...)`: passing `DissipativeField[T]` to `stepParticleYoshida4` is rejected at compile time.

---

## 3. Cartograph Reuse & Widget Extractions

- **Departments checked:** `.cartograph/departments/` contains only `woodworking`; no physics department.
- **Reused existing widgets (via Layers 0–3):** `universal-dynamic-bvh3d-nim` (soft–rigid broadphase), `universal-gjk-epa3d-nim` (`skConvexHull` vertex narrowphase), `universal-fp-state-hash-nim` (`hashSoftBody` / S-9), `universal-symplectic-integrators-nim` (`stepParticleVerlet` / `stepParticleYoshida4`), `universal-quat3d-nim`, `universal-aabb3d-nim`.
- **Newly extracted, validated, and checked-in widgets (local `Widget_Library/universal/`):**
  1. `universal-spatial-hash3d-nim` v1.0.0 — deterministic zero-`Table` prefix-sum 3D spatial hash grid with timestamp deduplication.
  2. `universal-snh-xpbd-nim` v1.0.0 — Coupled 2×2 Block Stable Neo-Hookean XPBD tet solver + Kuhn 5-tet box mesh builder.
  3. `universal-cloth-bending-nim` v1.0.0 — singularity-free signed-`atan2` dihedral + Bergou rank-1 isometric cloth bending constraints.

---

## 4. Open Questions Discovered for Next Cycle (Build Slice 6 Window)

1. **Benchmarks & Profiling Suite (`benchmarks/`):** We now have complete Layers 0–5, so we need a reproducible headless benchmark suite (rigid pyramid stacking, large-N broadphase, soft-body Kuhn tet meshes, cloth + self-collision, force-field throughput) comparing `float32` vs `float64` and ARC vs ORC to guide SIMD/parallel optimization.
2. **Vertex-Disjoint Hypergraph Coloring & Multithreaded Stepping:** `universal-graph-coloring-nim` colors 2-endpoint edges (rigid contacts/joints), whereas soft-body tets (4 vertices) and cloth hinges (4 vertices) are 4-uniform hyperedges; parallelizing XPBD substeps or rigid islands safely without breaking bitwise determinism needs a dedicated design note.
3. **Continuous Collision Detection (CCD) for Fast Cloth / Thin Shells:** Vertex–shape narrowphase currently uses discrete per-substep penetration checks; high-velocity thin cloth against thin rigid walls can tunnel without swept vertex–triangle/vertex–shape CCD or continuous self-collision.
