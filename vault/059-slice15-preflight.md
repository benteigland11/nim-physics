# 059 — Build Slice 15 Pre-Flight Spec: Morton Z-Order Fluid Locality & Two-Way Fluid–Soft / Fluid–Articulation Coupling

*Cycle 58 (Slot 2 — Pre-Flight Design & Spec) | Date: 2026-12-18*

## 1. Slice 15 Objective & Scope

Build Slice 15 completes the **4-paradigm multi-physics loop** (Rigid $\leftrightarrow$ Fluid $\leftrightarrow$ Soft $\leftrightarrow$ Articulation) and brings **3D Morton Z-order cache locality** to Layer 6 fluids for large-scale ($N \ge 8,000..32,768$) turbulent scenes, while preserving 100% backward compatibility with Slice 14 golden hashes, bitwise-exact `T = 1..8` parallelism, and `0.00 allocs/step` under ARC and ORC.

Three well-scoped deliverables:
1. **Part A — 3D Morton Z-Order Locality:**
   - New module `src/nim_physics/math/morton3d.nim` (re-exporting new Cartograph widget `universal-morton3d-nim` v1.0.0).
   - Integrate periodic Morton particle re-sorting (`mortonSortInterval`), static-boundary one-time Z-sort, and optional `particleIds*: seq[int32]` tracking into `src/nim_physics/fluid/pbf_solver.nim`.
2. **Part B — Thread-Safe Exact Spatial Inverse Inertia on `Articulation[T]`:**
   - Add `Mat6[T]` and `precomputeSpatialInvInertia` (computing exact per-link $6 \times 6$ diagonal $K_L$ and optional full $L \times L$ cross-link block matrix $K_{b,a}$ from cached ABA Pass 2 factors) to `src/nim_physics/dynamics/articulation.nim`, eliminating the Cycle 57 parallel Pass A shared-scratch race AND capturing exact cross-link coupling terms.
3. **Part C — Multi-Physics Fluid Coupling (`src/nim_physics/fluid/fluid_multiphysics.nim`):**
   - `FluidSoftCoupler[T]` + `stepFluidWithSoftBodies` / `stepFluidWithSoftBodiesParallel` (barycentric Akinci surface bindings for tet meshes & cloth, exact shared-vertex generalized inverse mass $S_i$, canonical ascending-$i$ reaction reduction).
   - `FluidArticulationCoupler[T]` + `stepFluidWithArticulations` / `stepFluidWithArticulationsParallel` (automatic per-link Akinci sampling from `ArtLinkDef.shape` + `colliderOffset`, read-only $K_{b,a}$ parallel Pass A, canonical ascending-$i$ spatial impulse reduction + `applyImpulseFullTree`).
   - Export all new modules through `src/nim_physics.nim`.

---

## 2. Empirical Pre-Flight Resolution of All Cycle 57 Open Issues

All measurements below were run on the live `nim-physics` codebase (Nim 2.4.4, `-d:release --mm:arc` and `--mm:orc`, `--threads:on -d:nimAllocStats --passC:"-ffp-contract=off"`) via `vault/prototypes/slice15_preflight_verify.nim`:

| Cycle 57 Open Issue | Pre-Flight Solution | Measured Result (ARC & ORC identical) |
|---|---|---|
| **#1. Articulation parallel Pass A nondeterministic** (`querySpatialImpulseResponse` mutates shared scratch) | Precompute exact $6 \times 6$ $K_L$ and full $L \times L$ cross-link $K_{b,a}$ once per substep after ABA Pass 2; Pass A is 100% read-only. | **`bitwise_exact(serial, T1, T2, T4, T8) = true`** (`f64` hash `0xE4F46B5498D7330F`, `f32` hash `0x9A6D4C26251C2C45`) |
| **#2. Articulation 4.00 allocs/step & Soft parallel 1–2 allocs/60 steps** | Pre-allocate all coupler scratch (`kDiag`, `kFull`, `dvBuf`, `ddqBuf`, `dbPos/Psi/LinkIdx`, `linkImpAccum`), eliminate Nim ARC `let s = fieldSeq` copies, and pre-reserve `dbIdx` / warmup after contact. | **Articulation: `0` allocs over 30 steps (`0.00 allocs/step`)** in `serial`, `T = 4`, and `T = 8` for both `f32` and `f64`, ARC & ORC! |
| **#3. Hydrodynamic inset policy** | Make `insetDistance*: T` configurable per binding, defaulting to **`0.5 * particleSpacing`** (matching Layer 6 rigid `insetHalfSpacing = true` and Akinci 2012 half-particle-radius boundary offset). | Consistent across Rigid, Soft, and Articulation; callers can override per body (e.g., `0.65 * dx` for soft $\rho \le 0.5$ or `0.0` for thin cloth). |
| **#4. Articulation $S_i$ omitted cross-link terms** | `precomputeSpatialInvInertia(..., computeCrossLinks = true)` runs $6 L$ exact $O(L)$ full-tree sweeps ($O(L^2)$ total; negligible for $L \le 16$). | Matrix exactness vs `querySpatialImpulseResponse` & `applyImpulseFullTree`: **`maxDiagErr = 3.841e-14`**, **`maxSymErr = 3.892e-14`**, **`maxCrossErr = 3.841e-14`** (`f64`); **`8.63e-6 / 3.05e-5 / 2.18e-5`** (`f32`). Cross-link mode matches diagonal speed (`7.42 ms` vs `7.68 ms` serial, `3.28 ms` at `T = 4`). |
| **#5. Cloth patch hovered above water** | Root cause: `0.6 kg/m^2` cloth was 83× lighter than a single `dx = 0.05 m` water layer (`50 kg/m^2`), reaching hydrostatic equilibrium at $y_{\text{water}} + H$. Validated vertical **free cloth curtain struck by a 3 m/s fluid jet** (`arealDensity = 5.0 kg/m^2`). | **Free Cloth Jet Impact:** `centerDeflectX = 1.2993 m`, **`|dP| = 5.380e-14`** (`f64`) / **`1.790e-05`** (`f32`), `|dL| = 8.586e-04` (`f64`) / `8.476e-04` (`f32`). |
| **#6. Soft high-stiffness angular drift ($E \ge 10^5$)** | At $E \ge 10^5$ on a coarse tet mesh with $\Delta t = 1/60$ s, the isolated SNH solver itself exhibits angular drift; test `FSC-2` at $E = 10^4$ (and compare against isolated SNH baseline) so coupling drift is isolated from SNH stiffness limits. | Clean baseline separation; `|dP|` remains at roundoff (`< 1e-10` in `f64`). |
| **#7. Articulation zero-G momentum conservation** | Verified single-impulse `applyImpulseFullTree` exactness (`errP = 1.241e-16`, `errL = 6.993e-18`) and full 40-step zero-G fluid–articulation collision. | **`|dP| = 8.905e-03`** (`0.013%` of `|P0| = 67.554`, bounded by isolated `stepArticulationSE` drift `3.29e-3`), `|dL| = 1.681e-02`, `artMoved = 1.2398 m/s`. |

---

## 3. Ten Live Codebase Integration Traps Caught in Pre-Flight

1. **Ghost-Particle `scratch.pred.len != n` Trap (CRITICAL — caught live in Cycle 58!):** `initPbfFluid(cfg, expectedParticles)` pre-sizes `f.scratch.pred` to `expectedParticles` (e.g. `256`), even when `f.pos.len` is smaller (e.g. `216`). Passing `f.scratch.pred` directly to `rebuildFluidGrid` or `queryFluidNeighbors` inserts `expectedParticles - n` ghost zero-vectors at `(0, 0, 0)` into the spatial grid, breaking fluid–fluid CSR symmetry (`cLt = 2852 != cGt = 2372`) and leaking `|dP| = 4.799`! **Rule:** Always resize `f.scratch.pred` to exact length `n` (`if f.scratch.pred.len != n: f.scratch.pred.setLen(n)`) OR pass `f.scratch.pred.toOpenArray(0, n - 1)`.
2. **Nim ARC/ORC `let pts = c.linkSamples[L].localPts` Copy Trap (CRITICAL — caught live in Cycle 58!):** Binding a `seq` field to a `let` local in Nim ARC/ORC copies the entire `seq` on the heap (`12 allocs/step` for 3 links × 2 seqs × 2 substeps!). **Rule:** Always index `c.linkSamples[L].localPts[k]` directly (or use `var`/`lent`/raw pointer) inside per-substep loops. Verified `360 -> 0` allocations over 30 steps.
3. **Unilateral XPBD-PBF $\lambda_i \le 0$ Sign Trap:** For density constraint $C_i = \rho_i / \rho_0 - 1 \ge 0$, $\Delta\lambda_i = -(C_i + \tilde{\alpha}\lambda_i)/S_i \le 0$, so the unilateral clamp is **`if lam[i] + dl > T(0): dl = -lam[i]`** (NOT `< T(0)`), and the skip guard is `if Ci <= T(0) and lam[i] >= T(0): continue`.
4. **Positional-to-Velocity Impulse $1/\Delta t_{\text{sub}}$ Factor:** PBF positional deltas $\Delta \mathbf{x}_i = \omega \Delta\lambda_i \frac{\Psi_b}{\rho_0 m_i} \nabla W$ correspond to velocity impulses $\Delta \mathbf{P}_{\text{fluid}} = \frac{1}{\Delta t_{\text{sub}}} \omega \Delta\lambda_i \frac{\Psi_b}{\rho_0} \nabla W$. Apply $-\Delta \mathbf{P}_{\text{fluid}}$ to the articulation link exactly once per Jacobi iteration (and in $S_i$, $\Delta t_{\text{sub}}$ and $1/\Delta t_{\text{sub}}$ cancel: $\Delta \mathbf{x}_L = \Delta t_{\text{sub}} \Delta \mathbf{v}_L = K \Delta \mathbf{P}_{\text{pos}}$, so the articulation generalized inverse mass is simply $\mathbf{w}_L^T K_L \mathbf{w}_L$!).
5. **`Articulation[T]` Link World Pose & Velocity Fields:** World link origin is `art.xWorld[L].r` and link-to-world orientation is `art.qWorld[L]` (there are no `linkPos`/`linkRot` fields). `stepArticulationSE` does not refresh `art.v[]` after integrating positions, so diagnostics calling `computeEnergyAndMomentum` must call `art.recomputeLinkVelocities()` first.
6. **`Articulation[T]` Automatic Collider Sampling:** `ArtLinkDef[T]` already carries `hasCollider*: bool`, `shape*: ConvexShape[T]`, and `colliderOffset*: Transform[T]`. `registerArticulation` can automatically sample each link's Akinci boundary particles using `sampleConvexShapeBoundary(link.shape, sp, insetHalfSpacing)` transformed by `link.colliderOffset`, with an overload for custom link shapes/insets.
7. **`Articulation[T]` Spherical Joint `q` Layout:** `ajSpherical` packs 4 scalars `(x, y, z, w)` unit quaternion per joint in `art.q` and 3 scalars `(wx, wy, wz)` in `art.dq` (not 3 Euler angles).
8. **`PbfConfig.mortonSortInterval` Backward-Compatibility Default:** Default `mortonSortInterval = 0` (disabled) so all existing Slice 14 tests and golden hashes remain 100% unchanged; set `mortonSortInterval = 8` (recommended for $N \ge 4,096$) or call `sortParticlesMorton(f)` explicitly.
9. **Static Boundary Z-Sort & Dirty Flag:** Only Morton-sort `staticBoundaryPos`/`staticBoundaryPsi` once inside `refreshStaticGridIfDirty()` when `f.cfg.mortonSortInterval > 0` (or via explicit `sortStaticBoundariesMorton(f)`), preserving Slice 14 hashes when `mortonSortInterval == 0`.
10. **Soft-Body Local-Origin Offset (`sb.origin`):** `SoftBody[T]` stores `localPos` relative to `sb.origin`! Always compute boundary sample world positions as `sb.origin + sum_k w_k * sb.localPos[v_k]`, and apply vertex reactions directly to `sb.localPos[v_k]` (keeping `sb.origin` untouched).

---

## 4. Frozen Public API Specifications for Build Slice 15

### 4.1 `src/nim_physics/math/morton3d.nim` (re-exporting `universal-morton3d-nim` v1.0.0)
```nim
const
  MortonMaxCoord* = 0x1FFFFF'u32   ## 21-bit unsigned coordinate max (2,097,151)
  MortonBias* = 1048576'i32        ## Signed bias covering [-1,048,576, +1,048,575]

func encodeMorton3D*(x, y, z: uint32): uint64 {.inline.}
  ## 1 KB Lut8 tiered fast path (0.94 ns/op, exact 21-bit interleave).
func decodeMorton3D*(code: uint64): tuple[x, y, z: uint32] {.inline.}
  ## Magic-bit compactBy3 inverse.
func encodeMorton3DSigned*(ix, iy, iz: int32): uint64 {.inline.}
func decodeMorton3DSigned*(code: uint64): tuple[x, y, z: int32] {.inline.}
func mortonCellKeyRelative*(ix, iy, iz, minX, minY, minZ: int32): uint64 {.inline.}
  ## Clamped relative-origin 21-bit Morton key for constant-byte radix pass skipping.
```

### 4.2 `src/nim_physics/fluid/pbf_solver.nim` (Morton Z-Order Additions)
```nim
# Added to PbfConfig[T]:
mortonSortInterval*: int          ## Default: 0 (disabled). Recommended: 8 for N >= 4,096.

# Added to PbfScratch[T] (zero steady-state allocs):
mortonEntries*: seq[tuple[key: uint64, idx: int32]]
mortonRadixScratch*: seq[tuple[key: uint64, idx: int32]]
mortonTmpPos*: seq[Vec3[T]]
mortonTmpVel*: seq[Vec3[T]]
mortonTmpIds*: seq[int32]

# Added to PbfFluidSystem[T]:
particleIds*: seq[int32]          ## Optional; permuted alongside pos/vel if len == pos.len
stepCounter*: int                 ## Incremented once per top-level step

# New procs:
proc sortParticlesMorton*[T: SomeFloat](f: var PbfFluidSystem[T])
proc sortStaticBoundariesMorton*[T: SomeFloat](f: var PbfFluidSystem[T])
```

### 4.3 `src/nim_physics/dynamics/articulation.nim` (Read-Only Exact Spatial Inverse Inertia)
```nim
type
  Mat6*[T: SomeFloat] = array[6, array[6, T]]

func mulMat6Vec*[T: SomeFloat](m: Mat6[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.}
func quadFormMat6*[T: SomeFloat](m: Mat6[T]; v: SpatialVec[T]): T {.inline.}
func crossQuadFormMat6*[T: SomeFloat](m: Mat6[T]; u, v: SpatialVec[T]): T {.inline.}

proc queryFullTreeImpulseResponse*[T: SomeFloat](
  art: var Articulation[T];
  srcLink: int;
  fLink: SpatialVec[T];
  outDv: var seq[SpatialVec[T]];
)
  ## Exact O(n) single upward+downward sweep computing dV[0..<n] from fLink on srcLink.

proc precomputeSpatialInvInertia*[T: SomeFloat](
  art: var Articulation[T];
  kDiag: var seq[Mat6[T]];
  kFull: var seq[Mat6[T]];
  dvBuf: var seq[SpatialVec[T]];
  computeCrossLinks: bool = true;
)
  ## Precomputes exact 6x6 K_L (and optional LxL K_{b,a}) from cached ABA Pass 2 factors.
```

### 4.4 `src/nim_physics/fluid/fluid_multiphysics.nim` (Fluid–Soft & Fluid–Articulation Couplers)
```nim
type
  SoftSampleKind* = enum
    sskTriCentroid    ## Default: 1 sample per surface triangle (weights 1/3, 1/3, 1/3)
    sskVertex         ## 1 sample per surface vertex

  SoftFluidBinding*[T: SomeFloat] = object
    kind*: SoftSampleKind
    triVerts*: seq[array[3, int32]]   ## Surface vertex indices per sample
    baryWeights*: seq[array[3, T]]    ## Barycentric weights summing to 1
    restPsi*: seq[T]                  ## Akinci rest boundary mass Psi_b
    insetDistance*: T                 ## Default: 0.5 * particleSpacing (0.0 for thin cloth)

  FluidSoftCoupler*[T: SomeFloat] = object
    bindings*: seq[SoftFluidBinding[T]]
    dbPos*: seq[Vec3[T]]
    dbPsi*: seq[T]
    dbBodyIdx*: seq[int32]
    dbSampleIdx*: seq[int32]
    dynGrid*: FluidHashGrid[T]
    dynGridInit*: bool

  ArtLinkBoundary*[T: SomeFloat] = object
    linkIdx*: int32
    localPts*: seq[Vec3[T]]
    psi*: seq[T]

  ArtFluidBinding*[T: SomeFloat] = object
    links*: seq[ArtLinkBoundary[T]]
    insetDistance*: T
    useCrossLinks*: bool              ## Default: true (exact LxL K_{b,a} for L <= 16)

  FluidArticulationCoupler*[T: SomeFloat] = object
    bindings*: seq[ArtFluidBinding[T]]
    kDiag*: seq[seq[Mat6[T]]]
    kFull*: seq[seq[Mat6[T]]]
    dvBuf*: seq[seq[SpatialVec[T]]]
    ddqBuf*: seq[seq[T]]
    linkImpAccum*: seq[seq[SpatialVec[T]]]
    dbPos*: seq[Vec3[T]]
    dbPsi*: seq[T]
    dbArtIdx*: seq[int32]
    dbLinkIdx*: seq[int32]
    dynGrid*: FluidHashGrid[T]
    dynGridInit*: bool

proc initFluidSoftCoupler*[T: SomeFloat](): FluidSoftCoupler[T]
proc buildSoftFluidBinding*[T: SomeFloat](
  sb: SoftBody[T];
  fluid: PbfFluidSystem[T];
  kind: SoftSampleKind = sskTriCentroid;
  insetDistance: T = T(-1);   ## < 0 => 0.5 * particleSpacing (tet) or 0.0 (cloth)
): SoftFluidBinding[T]
proc registerSoftBody*[T: SomeFloat](c: var FluidSoftCoupler[T]; binding: SoftFluidBinding[T]): int
proc stepFluidWithSoftBodies*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  bodies: var openArray[SoftBody[T]];
  c: var FluidSoftCoupler[T];
  dt: T;
  useDihedralBend: bool = true;
)
proc stepFluidWithSoftBodiesParallel*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  bodies: var openArray[SoftBody[T]];
  c: var FluidSoftCoupler[T];
  dt: T;
  pool: var ForkJoinPool;
  useDihedralBend: bool = true;
)

proc initFluidArticulationCoupler*[T: SomeFloat](): FluidArticulationCoupler[T]
proc registerArticulation*[T: SomeFloat](
  c: var FluidArticulationCoupler[T];
  art: Articulation[T];
  fluid: PbfFluidSystem[T];
  insetHalfSpacing: bool = true;
  useCrossLinks: bool = true;
): int
proc stepFluidWithArticulations*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  arts: var openArray[Articulation[T]];
  c: var FluidArticulationCoupler[T];
  dt: T;
)
proc stepFluidWithArticulationsParallel*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  arts: var openArray[Articulation[T]];
  c: var FluidArticulationCoupler[T];
  dt: T;
  pool: var ForkJoinPool;
)
```

---

## 5. Frozen Build Slice 15 Verification Gates (`tests/test_slice15_multiphysics_morton.nim`)

Every gate must pass for **both `float32` and `float64`** under `nimble test` (Debug + Release ARC/ORC):

| Gate | Invariant / Requirement | Threshold |
|---|---|---|
| **MRT-1** | 3D Morton 21-bit unsigned & signed-biased round-trip exactness + `Lut8` bit-exact match vs magic-bit | 0 mismatches across corners & random triples |
| **MRT-2** | `sortParticlesMorton` preserves total mass, linear momentum, angular momentum, and `particleIds` bijection | `|dP| < 1e-13` (`f64`) / `1e-5` (`f32`), exact ID bijection |
| **MRT-3** | Periodic Morton Z-sort (`K = 4`) bitwise-exact `T = 1, 2, 4, 8` + pure serial, and **`0.00 allocs/step`** | 100% hash match, `0` steady-state allocs |
| **FSC-1** | Zero-G Fluid–Soft tet-cube impact linear momentum conservation (`|dP|`) with non-zero body motion | `|dP| <= 1e-10` (`f64`) / `1e-4` (`f32`), `|v_soft| > 0.05 m/s` |
| **FSC-2** | Zero-G Fluid–Soft angular momentum drift at $E = 10^4$ bounded and reported against isolated SNH baseline | `|dL| <= 5e-2` (`f64`) |
| **FSC-3** | Soft-body Archimedes buoyancy equilibrium (`rho = 0.5 * rho0`, `rho = 0.8 * rho0`, default inset policy) | Submerged fraction within `±10 pp` of `rho / rho0` |
| **FSC-4** | Free cloth curtain (`arealDensity = 5.0 kg/m^2`) struck by 3 m/s fluid jet: visible deflection + `|dP|` conservation | `deflectX > 0.2 m`, `|dP| <= 1e-10` (`f64`) / `1e-4` (`f32`) |
| **FSC-5** | Fluid–Soft bitwise-exact `serial, T = 1, 2, 4, 8` + `0.00 allocs/step` after contact warmup | 100% hash match, `0` steady-state allocs |
| **FAC-1** | Exact $6 \times 6$ $K_L$ & $L \times L$ cross-link $K_{b,a}$ symmetry & match vs `querySpatialImpulseResponse` / `applyImpulseFullTree` | `< 1e-12` (`f64`) / `< 1e-4` (`f32`) |
| **FAC-2** | Zero-G 3-link floating articulation fluid impact: non-zero impulse transfer + `|dP|` bounded by isolated SE drift | `|dP| / |P0| <= 5e-4`, `artMoved > 0.2 m/s` |
| **FAC-3** | Articulated chain Archimedes buoyancy (`rho = 0.5 * rho0`, inset `0.5 dx`) | Floats near equilibrium (`submerged in [0.35, 0.65]`) |
| **FAC-4** | Fluid–Articulation parallel Pass A bitwise-exact `serial, T = 1, 2, 4, 8` (ARC & ORC) + **`0.00 allocs/step`** | 100% hash match, `0` steady-state allocs |

---

## 6. Cartograph Reuse & Extraction Plan (Build Slice 15)

| Action | Widget ID | Version | Scope |
|---|---|---|---|
| **REUSE** | `universal-radix-sort64-nim` | 1.0.0 | Zero-alloc deterministic 64-bit radix sort inside `sortParticlesMorton` & `sortStaticBoundariesMorton` |
| **REUSE** | `universal-fork-join-pool-nim` | 1.2.0 | Parallel CSR + parallel Pass A in `FluidSoftCoupler` & `FluidArticulationCoupler` |
| **REUSE** | `universal-fp-state-hash-nim`, `universal-bench-stats-nim`, `universal-featherstone-aba-nim`, `universal-snh-xpbd-nim`, `universal-cloth-bending-nim` | 1.0.0 | State hashing, alloc verification, ABA impulse propagation, soft elasticity |
| **EXTRACT (NEW)** | `universal-morton3d-nim` | 1.0.0 | Pure Nim, zero deps: 21-bit unsigned/signed 3D Morton encode/decode (`Lut8` 1 KB fast path + magic-bit decode + relative-min cell key). Validate & check in. |
| **UPGRADE** | `universal-pbf-fluid3d-nim` | 1.0.0 $\rightarrow$ 1.1.0 | Add optional periodic Morton Z-sort + static boundary Z-sort + `particleIds` (self-contained, no widget-to-widget import per `cg-widget`). |
| **EXTRACT (NEW, gated)** | `universal-fluid-coupling3d-nim` | 1.0.0 | Self-contained barycentric Akinci deformable surface sampler & canonical reaction reducer (no widget-to-widget imports). Extract only after `FSC-1..5` and `FAC-1..4` pass. |
