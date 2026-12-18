# 017 — Layer 5 Mesh Topology, Stable Neo-Hookean Rest Stability & Inversion, XPBD Cloth Bending under Small Steps

*Cycle 16 / Slot 0 research synthesis (2026-12-17). Opens the Build Slice 5 research window (Cycles 16–18 → Cycle 19 build). Builds on Note 010 (Layer 5 overview) and the now-complete Layer 3 rigid-body world (Note 016).*

---

## 0. Topic choice & why

Build Slice 4 (Layer 2 queries/CCD + Layer 3 rigid-body dynamics) landed in Cycle 15 and is verified (Note 016). Two candidates were open for the next slice:

- **Parallel island dispatch / wide-4 SIMD TGS_Soft** — a *performance* scaling task on an already-correct solver. Note 009 showed naive `array[4, T]` auto-vectorization is slower than scalar in Nim 2.4.4, so it needs explicit intrinsics; it does not unblock any new capability.
- **Layer 5 Soft Bodies & Force Fields** — the next *capability* layer, sketched in Note 010 but with unresolved foundations: how tetrahedral/cloth meshes are built and validated, how rest-state data (`Dm⁻¹`, `V₀`, lumped masses, bend stencils) is precomputed, whether Stable Neo-Hookean is rest-stable and inversion-safe in `float32`, and which bending model to use.

**Decision:** Build Slice 5 = **Layer 5 Soft Bodies (tet meshes + cloth) with Small Steps XPBD**. Cycle 16 focuses on the *mesh/material foundation*: tetrahedral & cloth topology and rest precomputation, Stable Neo-Hookean (Smith et al. 2018; Macklin & Müller 2021) rest stability / inversion / volume behaviour in f32 vs f64, and dihedral vs isometric XPBD bending under Small Steps. Two-way rigid–soft coupling and force fields are designed in Cycles 17–18 (§5). Parallel dispatch stays a later optimization.

---

## 1. Cartograph registry & department audit

- **Links:** `.cartograph/departments -> /home/box/.local/share/cartograph/Departments` and `.cartograph/library -> /home/box/.local/share/cartograph/Widget_Library` present; `cartograph link` not needed.
- **Departments:** only `woodworking`; no physics/simulation department.
- **Library inventory (17 widgets):** `modeling/` (cutlist-nest, lumber-sizing, rounded-rect-clearance — Python; router-corner-jig — OpenSCAD), `modeling-sendcutsend-dfm-python` (Python), and `universal/` (12 Nim widgets): `universal-aabb3d-nim`, `universal-quat3d-nim`, `universal-fp-state-hash-nim`, `universal-symplectic-integrators-nim`, `universal-rigid-rotation-nim`, `universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, `universal-contact-manifold3d-nim`, `universal-gen-arena-nim`, `universal-union-find-nim`, `universal-graph-coloring-nim`, `universal-onb3d-nim`.
- **Keyword search** (`rg -L -i "xpbd|soft.?body|cloth|fem|tetra|mesh|spring|force.?field|particle|deform|verlet|neo.?hookean|dihedral|bending|topology"` over `.cartograph/library`) — incidental hits only:
  - `mesh`: SendCutSend DFM Python widget (sheet-metal CAD interchange) — not reusable.
  - `tetra`: `universal-gjk-epa3d-nim` EPA polytope tetrahedra — collision only.
  - `Verlet` / `force field`: `universal-symplectic-integrators-nim` — reusable for conservative field energy tests.
  - **No XPBD, soft-body, FEM/tet-mesh, cloth, bending, or force-field widget exists.**
- **Reuse candidates for Build Slice 5:**
  - Layer 0 math (`Vec3`, `Mat3` incl. `inverse`/`determinant`, `Quat`), backed by `universal-quat3d-nim` / `universal-aabb3d-nim`.
  - `universal-dynamic-bvh3d-nim` — per-soft-body triangle/tet BVH for soft–rigid and self-collision broadphase (Cycle 17/18).
  - `universal-fp-state-hash-nim` — soft-body determinism invariant.
  - `universal-graph-coloring-nim` — **partial fit**: colors *edges* (2 endpoints) of a body–constraint graph. Soft constraints are 2–4-vertex hyperedges needing vertex-disjoint coloring (prototype §3.6: cloth hinges → 18 colors, tets → 34 colors). Either add a hyperedge mode or extract a new widget.
  - `universal-symplectic-integrators-nim` — force-field energy tests.
- **Planned extractions during Build Slice 5** (library used read-only; no production deployment/release/merge changes):
  1. `universal-xpbd-constraints-nim` — generic `T: SomeFloat` Small-Steps XPBD kernels: distance, signed tet volume, Stable Neo-Hookean hydrostatic/deviatoric, signed dihedral bend, isometric bend.
  2. `universal-tet-mesh-topology-nim` — box tetrahedralization (5-tet Kuhn with parity alternation, 6-tet diagonal), orientation fixing, adjacency, rest precompute (`Dm⁻¹`, `V₀`, lumped masses), validation (χ, manifoldness).
  3. (stretch) `universal-cloth-mesh-topology-nim` — triangle grid, unique edges, interior-edge hinges with cotangent isometric stencils.

---

## 2. Literature & reference synthesis

### 2.1 Stable Neo-Hookean as two XPBD constraints
*Sources: Smith, de Goes & Kim (2018), "Stable Neo-Hookean Flesh Simulation", ACM Trans. Graph. 37(2); Macklin & Müller (2021), "A Constraint-based Formulation of Stable Neo-Hookean Materials", ACM MIG 2021, doi:10.1145/3487983.3488289, + supplemental (gradients).*

- Lamé parameters: `μ = E / (2(1+ν))`, `λ = Eν / ((1+ν)(1−2ν))`.
- `F = Ds · Dm⁻¹`, `Ds = [x₁−x₀, x₂−x₀, x₃−x₀]`.
- **Deviatoric:** `C_D = sqrt(tr(FᵀF)) = ‖F‖_F`, `α_D = 1/(μ V_tet)` (paper Eq. 12).
- **Hydrostatic:** `C_H = det(F) − γ`, `γ = 1 + μ/λ` (Smith et al. rest-stability fix; paper §3.3), `α_H = 1/(λ V_tet)` (paper Eq. 13).
- Gradients (supplemental Eqs. 5, 7): `[∇x₁, ∇x₂, ∇x₃] C_H = [f₂×f₃, f₃×f₁, f₁×f₂] Qᵀ`; `[∇x₁, ∇x₂, ∇x₃] C_D = (1/r_S)[f₁, f₂, f₃] Qᵀ`, `r_S = ‖F‖_F`, `Q = Dm⁻¹`; `∇x₀ = −(∇x₁+∇x₂+∇x₃)`. The deviatoric gradient is singular only at full collapse, which the hydrostatic term prevents.
- Each tet adds ¼ of `ρ V₀` to each of its 4 particles (paper §4).
- Both constraints are smooth through `det F = 0` and recover inverted elements without polar decomposition.
- **Validity limit:** `ν → 0` ⇒ `λ → 0` ⇒ `γ → ∞`, `α_H → ∞`. `ν = 0` must be rejected.

### 2.2 Small Steps
*Source: Macklin et al. (2019), "Small Steps in Physics Simulation", SCA 2019.* Substeps replace iterations; `h = Δt/S`, one Gauss–Seidel pass per substep. Matches Layer 3 `TGS_Soft` substepping.

### 2.3 Cloth bending
*Sources: Bergou, Wardetzky, Harmon, Zorin & Grinspun (2006), "A Quadratic Bending Model for Inextensible Surfaces", SGP 2006; Müller et al. (2007), "Position Based Dynamics", VRIPHYS 2007; InteractiveComputerGraphics/PositionBasedDynamics `XPBD.cpp::init_IsometricBendingConstraint` (reference stencil).*

- **Dihedral:** `C = θ − θ₀` on the hinge angle. Müller 2007 uses `θ = acos(n₁·n₂)` (unsigned, flat = π), gradients scaled by `1/sqrt(1−d²)`; the signed `atan2` form (Note 010 §4.4) avoids the unsigned ambiguity and the `acos` endpoint.
- **Isometric (Bergou 2006):** quadratic energy `½ xᵀQx`, `Q = coef K Kᵀ` from rest cotangents; rank-1, so XPBD uses `C = sqrt(|coef|)·‖Σ Kᵢxᵢ‖`. PBD labeling: "bending is simulated for the angle on (p2, p3) between the triangles (p0, p2, p3) and (p1, p3, p2)"; `x = [p2, p3, p0, p1]`, `e0 = x1−x0` (shared edge), `K = (c03+c04, c01+c02, −c01−c03, −c02−c04)`, `|coef| = 3/(2(A0+A1))`. (An initial prototype run swapped edge endpoints and wings, producing `cot` of parallel edges → `inf`; the labeling above fixed it.)

---

## 3. Empirical Nim 2.4.4 measurements

Prototype `vault/prototypes/cycle16_soft_mesh_proto.nim` (uses Layer 0 `Mat3`/`Vec3` from `src/`), built with `nim c -d:release --mm:arc --path:src` (Nim 2.4.4; root `config.nims` adds `-ffp-contract=off`), run in `float32` and `float64`; `--mm:orc` reproduced identical non-timing output. Full log: `vault/prototypes/cycle16_soft_mesh_proto_output.txt`.

### 3.1 (A) Box tetrahedralization topology

| kind | n | verts | tets | edges | faces | boundary faces | non-manifold faces | inverted | ΣV | minV/maxV | χ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6-tet | 4 | 125 | 384 | 604 | 864 | 192 | 0 | 0 | 1.000000 | 1.0000 | 1 |
| 5-tet | 4 | 125 | 320 | 540 | 736 | 192 | 0 | 0 | 1.000000 | 0.5000 | 1 |
| 6-tet | 6 | 343 | 1296 | 1854 | 2808 | 432 | 0 | 0 | 1.000000 | 1.0000 | 1 |
| 5-tet | 6 | 343 | 1080 | 1638 | 2376 | 432 | 0 | 0 | 1.000000 | 0.5000 | 1 |

Both builders give watertight, consistently oriented meshes (χ = 1, 0 inverted, ΣV = box volume). The 5-tet Kuhn split has two tet sizes (min/max 0.5); the 6-tet diagonal split is uniform but has 20% more tets. **Default = 5-tet Kuhn with parity alternation**, orientation fixed by swapping two vertices when `6V < 0`.

### 3.2 (B) Rest-state stability: `γ = 1` vs `γ = 1 + μ/λ`

Unloaded 5-tet cube (4³ vertices), `E = 1e5`, no gravity, 1 s, 10 substeps/frame:

| prec | ν | γ = 1: max disp / vol ratio | γ = 1+μ/λ: max disp / vol ratio |
|---|---|---|---|
| f64 | 0.30 | 1.145 m / **−0.0446 (collapsed & inverted)** | 4.731e-4 m / 0.999045 |
| f32 | 0.30 | 1.145 m / −0.0446 | 2.413e-3 m / 0.998979 |
| f64 | 0.45 | 3.376e-2 m / 0.884214 | 1.385e-4 m / 0.999891 |
| f32 | 0.45 | 3.404e-2 m / 0.884212 | 3.243e-3 m / 0.999887 |
| f64 | 0.49 | 6.139e-3 m / 0.979428 | 5.270e-5 m / 0.999983 |
| f32 | 0.49 | 8.327e-3 m / 0.979429 | 7.857e-3 m / 0.999984 |

(1) Without the Smith rest-stability shift an unloaded body shrinks; at ν = 0.3 it collapsed through inversion. `γ = 1 + μ/λ` is mandatory. (2) Even stable SNH leaves residual motion: 0.05–0.5 mm (f64), up to ~8 mm (f32), on a 1 m cube after 1 s. S-4 must be calibrated per precision, or improved (Cycle 17).

### 3.3 (C) Single-tet inversion recovery (unit right tet, 6V₀ = 1)

Dynamic XPBD (h = 1/600): final `6V/6V₀` (substeps to exceed 0.99):

| init 6V | SNH | signed volume | unsigned (Jolt-style) |
|---|---|---|---|
| 0.0 | 1.0379 (18) | 1.0000 (1) | 1.0000 (1) |
| −0.5 | 1.0073 (28) | 1.2995 (2) | 1.5942 (2) |
| −0.8 | 1.0160 (34) | 2.2643 (2) | 1.6535 (3) |
| −1.0 | 1.0315 (35) | 2.2648 (2) | **−1.0000, trapped (2000)** |
| −1.2 | 1.0450 (35) | 1.5905 (2) | **explodes (~1e200 f64, ~1e37 f32)** |
| −2.0 | 1.0279 (12) | 1.0564 (2) | **explodes** |

Projection-only recovery: SNH reaches ≥ 0.99 from every start in 127–542 iterations; signed volume in 1–2 but overshoots up to 2.03; unsigned fails for starts ≤ −1.0 (`−2.880e+231` at −1.2). f32 and f64 agree to printed digits for SNH and signed volume. Signed volume overshoots strongly (hard α = 0 projection, no shape term); SNH returns near 1.0.

### 3.4 (D) Volume behaviour of a dropped soft cube

1 m cube (5-tet, n = 4: 125 verts, 320 tets), `E = 1e5 Pa`, `ρ = 1000`, dropped from 0.5 m onto `y = 0`, measured at t = 3 s:

| prec | ν | S | vol/vol0 | height (m) | min det F | inverted |
|---|---|---|---|---|---|---|
| f64 | 0.30 | 5 | 0.967347 | 0.96588 | 0.9354 | 0 |
| f64 | 0.30 | 20 | 0.978451 | 0.97294 | 0.9527 | 0 |
| f32 | 0.30 | 20 | 0.978458 | 0.97254 | 0.9521 | 0 |
| f64 | 0.45 | 5 | 0.991648 | 0.95045 | 0.9791 | 0 |
| f64 | 0.45 | 20 | 0.994540 | 0.96159 | 0.9834 | 0 |
| f32 | 0.45 | 20 | 0.994542 | 0.96176 | 0.9831 | 0 |
| f64 | 0.45 | 40 | 0.996232 | 0.97762 | 0.9861 | 0 |
| f32 | 0.45 | 40 | 0.995726 | 0.97843 | 0.9834 | 0 |

- f32 tracks f64 within ~1e-5 in volume ratio for S ≤ 20; at S = 40, ν = 0.3: f32 0.969645 vs f64 0.975723.
- Mesh dependence (ν = 0.45, S = 20): 5-tet n = 2/3/4/6 → 0.995007 / 0.994995 / 0.994540 / 0.994303; 6-tet → 0.993342 / 0.993297 / 0.993954 / 0.993866.
- Poisson sweep (S = 20): ν = 0.3 → 0.978451, 0.4 → 0.988001, 0.45 → 0.994540, 0.49 → 0.998856, 0.495 → 0.999414. **ν = 0, 0.1, 0.2, 0.25 collapsed to zero volume.**
- **Caveat:** KE at t = 3 s was still 1–80 J and oscillating (drop KE at 0.5 s intervals, t = 0.5…6 s: `1.678e3, 9.429e1, 1.495e2, 1.565e2, 4.774, 4.155e1, 2.016, 1.244e1, 9.013e-1, 3.415, 3.257e-1, 9.273e-1`). The frictionless positional floor with velocity damping 1/s does not settle the cube, so these are snapshots of a moving state, not static equilibria.

### 3.5 (F) Low Poisson-ratio collapse diagnosis

Resting 1 m cube on plane under gravity (no drop), 5-tet n = 4, S = 20, 10 s, f64:

| case | vol/vol0 at 10 s | height | half-width |
|---|---|---|---|
| ν = 0.2, frictionless floor | **0.0000** (320 inverted) | 0.0000 | **0.0001** |
| ν = 0.24 | 0.9223 | 0.9363 | 0.4992 |
| ν = 0.27 | 0.9467 | 0.9442 | 0.5017 |
| ν = 0.30 | 0.9616 | 0.9500 | 0.5068 |
| ν = 0.2, S = 80 | 0.0000 | 0.0000 | 0.0004 |
| ν = 0.2, E = 1e6 | 0.9745 | 0.9885 | 0.4982 |
| ν = 0.2, floor friction 0.5 | 0.8533 | 0.9138 | 0.4958 |
| ν = 0.2, floor friction 1.0 | 0.8860 | 0.9212 | 0.5000 |
| ν = 0.2, free cube, no gravity/floor, compressed to 0.9 (2 s) | recovers 0.9183 → 1.0436 | — | — |

The collapse is **lateral** (half-width → 0.0001). It is not cured by more substeps, does not happen without contact, and is prevented by floor friction or 10× stiffness. Root cause open (Cycle 17).

### 3.6 (E) Cloth bending

Gradient checks, perturbed 7×7 grid (96 hinges):

| prec | rest max C_iso | max |ΣK| | dihedral grad vs FD (rel) | isometric grad vs FD (rel) |
|---|---|---|---|---|
| f64 | 2.308e-15 | 2.220e-16 | 2.426e-4 | 9.431e-11 |
| f32 | 1.239e-06 | 1.192e-07 | 2.971e9 (worst hinge) | 1.159e5 (worst hinge) |

Corner-pinned drape, 13×13 verts, 1 m, 0.2 kg, zero stretch compliance, 3 s, damping 0.5/s (f64):

| S | bend | sag (m) | edge ratio min/max | mean |Δθ| (rad) | sym err (m) | ms / 3 s |
|---|---|---|---|---|---|---|
| 4 | none | −0.14182 | 0.9192/1.1063 | 0.07122 | 8.399e-3 | 5.5 |
| 4 | dihedral | −0.13259 | 0.9274/1.0871 | 0.02458 | 8.870e-3 | 29.4 |
| 4 | isometric | −0.16169 | 0.9583/1.0909 | 0.02818 | 6.773e-3 | 12.9 |
| 10 | none | −0.09234 | 0.9660/1.0418 | 0.04713 | 5.200e-3 | 13.6 |
| 10 | dihedral | −0.05753 | 0.9859/1.0157 | 0.01066 | 3.970e-3 | 73.5 |
| 10 | isometric | −0.05925 | 0.9940/1.0128 | 0.01091 | 3.622e-3 | 32.2 |
| 20 | none | −0.04573 | 0.9912/1.0106 | 0.02264 | 1.710e-3 | 27.1 |
| 20 | dihedral | −0.02069 | 0.9982/1.0020 | 0.00384 | 1.572e-3 | 146.9 |
| 20 | isometric | −0.02179 | 0.9992/1.0017 | 0.00403 | 1.454e-3 | 63.8 |

f32 agrees with f64 to ~1e-5 except dihedral at S ≥ 10 (≈3 mm sag difference). `α = 1e-3` changed sag by < 0.2 mm in every row.

- Isometric bending is ~2.3× cheaper than dihedral (31.9 vs 73.5 ms at S = 10), stretches edges slightly less, and has lower symmetry error.
- Distance-only cloth sag depends strongly on S (−0.142 → −0.046 m from S = 4 → 20); bend models reduce but do not remove S-dependence.
- `acos` dihedral is ill-conditioned near flat: f32 hinges with angle ≈ 3.1412 gave huge FD discrepancies via `1/sqrt(1−d²)`. The f32 isometric FD check also showed large worst-case error (cause not isolated; f64 is 9e-11).
- Vertex-disjoint greedy coloring: cloth 12×12 (408 hinges) and 32×32 (3008 hinges) → **18 colors**; 5-tet n = 4 mesh (320 tets) → **34 colors** (largest color 18, smallest 2).

---

## 4. Design decisions for Build Slice 5

### 4.1 Modules
- `src/nim_physics/soft/mesh.nim` — `TetMesh[T]`, `ClothMesh[T]`; `boxTetMesh` (5-tet Kuhn default, 6-tet option), `clothGrid`; `validateTetMesh`; adjacency (unique edges, interior hinges).
- `src/nim_physics/soft/constraints.nim` — `solveDistance`, `solveSignedTetVolume`, `solveStableNeoHookean` (deviatoric then hydrostatic), `solveDihedralBend` (signed atan2), `solveIsometricBend`, `solveLra`.
- `src/nim_physics/soft/soft_body.nim` — `SoftBody[T]` in local-origin coordinates (Note 010 §3): `origin`, `localPos`, `prevLocalPos`, `vel`, `invMass`, rest arrays, color batches.
- `src/nim_physics/soft/xpbd.nim` — Small Steps loop (default 10 substeps games / 20 scientific), velocity update, damping, static-plane contact with friction.
- Two-way dynamic rigid–soft coupling and force fields: designed in Cycles 17–18; included in Slice 5 only if the core passes invariants.

### 4.2 Data layout (per tet, precomputed at build)
```
TetRest[T] = object
  v: array[4, int32]
  invRest: Mat3[T]    # Dm^-1, computed in float64 then narrowed to T
  restVol: T          # det(Dm)/6 > 0 (orientation fixed at build)
  alphaH, alphaD: T   # 1/(lambda*V0), 1/(mu*V0)
gamma: T              # 1 + mu/lambda, per material (nu > 0 required)
```
Iso-bend: `k: array[4, T]` (stencil order `[edge a, edge b, wing c, wing d]`), `scale = sqrt(3/(2(A0+A1)))`.

### 4.3 Decisions
1. **Stable Neo-Hookean with `γ = 1 + μ/λ`** is the volumetric model; reject `ν ≤ 0`; treat `ν < 0.24` on frictionless contacts as unsupported until §3.5 is understood.
2. **Signed volume** kept as cheap game alternative; never unsigned.
3. **Isometric bending default** for cloth; signed dihedral optional.
4. **Soft contact needs friction**.
5. **Vertex-disjoint coloring** for deterministic ordering now, parallelism later.
6. Rest inverses computed in `float64` regardless of `T` (as EPA promotion, Note 011).

### 4.4 Proposed invariant targets (calibrate in Cycle 18)
- **S-1 / S-2** from Note 010 unchanged.
- **S-3 inversion:** SNH and signed volume recover from `6V/6V₀ ∈ {−2, −1.2, −1, −0.8, 0}` to `> 0.99` (measured yes, both precisions).
- **S-4 rest stability:** unloaded stable-SNH cube max displacement after 1 s `< 1e-3 m` (f64) / `< 1e-2 m` (f32).
- **S-5 bend:** isometric rest `C < 1e-12` (f64) / `< 1e-5` (f32); drape symmetry error `< 1e-2 m`.
- **S-8 topology:** 0 inverted tets, ΣV = box volume (rel `1e-12`, f64), χ = 1, 0 non-manifold faces.
- **S-9 volume:** cube ν ≥ 0.3 keeps `vol/vol0 > 0.95`; ν = 0.45 `> 0.99`.
- **S-7 determinism:** identical digest across ARC/ORC/Release.

---

## 5. Newly discovered open questions (Cycles 17–18)

1. **Rest-state residual motion** (§3.2): source of 0.05–0.5 mm (f64) / up to 8 mm (f32) drift on an unloaded stable-SNH cube; test damping, forward/backward sweeps, inner iterations.
2. **Low-ν lateral collapse** (§3.5): root cause; minimum supported ν; whether soft-contact friction is mandatory.
3. **Settling:** soft–rigid contact with friction and damping so cubes reach static equilibrium; then static volume-under-load checks.
4. **f32 bending gradients:** signed `atan2` dihedral; isolate f32 isometric FD discrepancy.
5. **Cycle 17 (proposed):** two-way rigid–soft coupling & soft–rigid narrowphase contact generation against Layer 3 `TGS_Soft` (vertex–shape contacts, Müller 2020 generalized inverse mass, Jolt mass-term fix, impulse accumulation), soft self-collision broadphase via `DynamicBvh`.
6. **Cycle 18 (proposed):** force fields (Note 010 §6), final Build Slice 5 API & invariant calibration, Cartograph extraction plan.
7. Parallel island dispatch / SIMD (Cycle 15) remains deferred.

---

## 6. Repo verification
`nimble test` during this wake: exit code 0, 131 `[OK]` lines, 0 `FAILED` (`src/` and `tests/` untouched).

## 7. References
- Macklin, M., Müller, M., Chentanez, N. (2016). XPBD: Position-Based Simulation of Compliant Constrained Dynamics. MIG '16.
- Macklin, M. et al. (2019). Small Steps in Physics Simulation. SCA '19.
- Smith, B., de Goes, F., Kim, T. (2018). Stable Neo-Hookean Flesh Simulation. ACM Trans. Graph. 37(2).
- Macklin, M., Müller, M. (2021). A Constraint-based Formulation of Stable Neo-Hookean Materials. MIG '21. doi:10.1145/3487983.3488289 (+ supplemental, https://mmacklin.com/neohookean_supplemental.pdf).
- Bergou, M., Wardetzky, M., Harmon, D., Zorin, D., Grinspun, E. (2006). A Quadratic Bending Model for Inextensible Surfaces. SGP '06.
- Müller, M. et al. (2007). Position Based Dynamics. VRIPHYS '07.
- InteractiveComputerGraphics/PositionBasedDynamics, `PositionBasedDynamics/XPBD.cpp`, `init_IsometricBendingConstraint` (accessed 2026-12-17).
- Jolt Physics `SoftBodyMotionProperties::ApplyVolumeConstraints` (unsigned volume constraint; Note 010 §4.2).
