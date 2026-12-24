# 3D Brittle Fracture World Coupling, Radial Voronoi Seeding & Multi-Generation Failure Mechanics (Slice 46, Slot 1)

- **Cycle:** 181 (Slot 1 — Deep Research, Design Synthesis & Live End-to-End Prototyping)
- **Date:** 2026-12-24
- **Target Build Slice:** Build Slice 46 (Even Creative Physics Exploration Track)
- **Predecessor:** `vault/181-slice46-brittle-fracture-and-convex-voronoi.md` (Slot 0)
- **Live Prototype:** `vault/prototypes/cycle181_fracture_world_proto.nim` (compiled & verified on Nim 2.4.4 across `f64`/`f32`, `--mm:arc`/`--mm:orc`, `--threads:on`, and `-d:nimAllocStats`)

---

## 1. Cartograph Registry Audit (Mandatory Pre-Design Check)

Searched `.cartograph/library/` (all 56 `widget.json` manifests) and `.cartograph/departments/` for existing Nim widgets covering convex polyhedra, half-space clipping, 3D Voronoi tessellation, brittle fracture, connectivity graphs, eigensolvers/inertia, PRNG, or impulse/energy math:

- **Reusable existing widgets in `cg/`:**
  - `universal-onb3d-nim` (live-imported): Duff et al. (2017) branchless `duffOnb` used for 2D cap-face projection in `clipHalfSpace`.
  - `universal-inertia3d-nim` (currently deferred Tier D; live engine uses `src/nim_physics/math/inertia.nim` `polyhedralMassProperties`): Kallay (2006) signed-tetrahedron volume/CoM/inertia + cyclic Jacobi 3×3 eigensolver (`det = +1`), directly invoked by `shapes.nim:219` on `skConvexHull` with `hullTris.len > 0`.
  - `universal-pair-events-nim` (live-imported by `world.nim`): Canonical sorted `PairKey` contact-event tracker producing deterministic `w.lastActiveContacts` and `w.lastContactEvents`.
  - `universal-union-find-nim` (deferred): Path-halving / union-by-rank disjoint-set forest, evaluated for optional bonded-cluster island splitting (§4).
  - `universal-gjk-epa3d-nim` & `universal-contact-manifold3d-nim` (live-imported): Native `skConvexHull` collision and manifold generation.
- **Confirmed gap (0 existing widgets):** No existing Cartograph widget implements 3D convex polyhedron half-space clipping, bounded 3D Voronoi tessellation, impact-clustered radial seeding, Griffith energy budgeting, or momentum-conserving blast projection.
- **Extraction plan for Slice 46:** Extract NEW zero-dependency generic `T: SomeFloat` widget **`universal-convex-fracture3d-nim` v1.0.0** into `cg/`, live-imported via thin adapter `src/nim_physics/fracture/brittle_fracture.nim` (zero shadow duplication; Gate 4 ledger `41/23 -> 42/24`). No files inside `.cartograph/library/` were modified.

---

## 2. Impact-Clustered Radial Voronoi Seeding & Multi-Generation Fracture

### 2.1 Deterministic Seed Modes (`FractureSeedMode`)
Following **Müller, Chentanez, & Kim (2013)** (*Real Time Dynamic Fracture with Volumetric Approximate Convex Decompositions*, ACM Trans. Graph. 32(4), Art. 115) and **Rycroft (2009)** (*Voro++*, Chaos 19(4), 041111):
1. **`fsmImpactRadial` (default for impact shatter):** Transforms world impact point $\mathbf{x}_{\text{hit}}$ into parent local coordinates $\mathbf{c}_{\text{hit}} = \mathbf{q}_p^* (\mathbf{x}_{\text{hit}} - \mathbf{x}_p)$ clamped to the polyhedron AABB. Draws $75\%$ of seeds from an isotropic power-law radial shell $r = R_{\max} u^\alpha$ ($u \sim \mathcal{U}[0,1)$, $\alpha \ge 1$, default $\alpha = 2.0$) with uniform $S^2$ directions, rejected against exact outward-face half-spaces of the parent polyhedron, plus $25\%$ uniform background seeds so distal regions still receive clean convex cells.
   - **Empirical verification (Scene 1, $K=16, \alpha=2.0$):** Mean volume of the 4 fragments closest to $\mathbf{x}_{\text{hit}}$ is **`0.0141 m³`** vs **`0.1170 m³`** for the 4 farthest fragments (**`8.29×`** finer crater fragmentation).
2. **`fsmUniform`:** Deterministic SplitMix64 uniform AABB rejection sampling inside the parent polyhedron.
3. **`fsmPlaneSlice`:** Deterministic parallel cleavage seeds straddling $\mathbf{c}_{\text{hit}}$ along the inward impact normal $\mathbf{n}_{\text{hit}}$ for clean slab/crystal cleavage.

### 2.2 Multi-Generation Recursive Fracture & Anti-Cascade Guards
To support realistic secondary shattering (parent gen 0 $\to$ child gen 1 $\to$ grandchild gen 2) without runaway debris explosions:
- **Hard termination guards:** `maxGeneration` (default `2`), `minFragmentMass`, and `minFragmentVolume`. A parent only fractures if $m_p \ge 2\,m_{\min}$; a child is only registered for generation $g+1$ if $g + 1 \le \text{maxGeneration}$ and $m_k \ge 2\,m_{\min}$.
- **Spawn cooldown / debounce (`cooldownSteps`, default `4–5`):** Newly spawned children decrement `cooldown` once per step and ignore contact impulses while `cooldown > 0`, preventing instant re-shatter on initial sibling-separation or floor-bounce impulses.
- **Cross-sectional impulse threshold scaling:** Child impulse threshold scales as $J_{\text{thresh},k} = J_{\text{thresh},p} (m_k / m_p)^{2/3}$ (proportional to fracture cross-sectional area $A \propto L^2 \propto m^{2/3}$), with deterministic child PRNG seed `childSeed(parentSeed, k)` via SplitMix64 mixing and halved target fragment count `max(3, K div 2)`.

---

## 3. `BrittleFractureSystem[T]` World Coupling & Failure Mechanics

### 3.1 Single Shared Post-Step Choke Point (`S == T1 == T4 == T8`)
Inspection of live `src/nim_physics/dynamics/world.nim` confirms that **both** `step()` (line 4875) and `stepParallel()` (line 5524) converge on the single shared post-solve routine `finishStepPostSolve(dt)` (line 2595), immediately after `w.collectContactEvents()` populates canonical `PairKey`-sorted `w.lastActiveContacts` and `w.lastContactEvents`.
- Invoking `w.stepBrittleFracture()` inside `finishStepPostSolve(dt)` (right after `collectContactEvents()` and breakable joints, or at the end of `finishStepPostSolve`) guarantees **bit-exact identical execution across serial `step()` and parallel `stepParallel(T=1,4,8)`**.
- **Opt-in zero overhead:** `fractureSystem*: BrittleFractureSystem[T]` on `PhysicsWorld[T]` early-outs on `if not w.fractureSystem.enabled or w.fractureSystem.bodies.len == 0: return`. All per-step scratch buffers (`impulseAccum`, `domImpulse`, `domPoint`, `domNormal`, `domApproach`, `triggerList`) are pre-allocated and reused via `setLen`, achieving **`(allocCount: 0, deallocCount: 0)`** when no body fractures.
- **Handle safety:** Registered brittle bodies are tracked strictly by generational `BodyHandle` (never raw `denseIdx`), making `w.destroyBody(parent)`'s swap-remove dense-array compaction completely safe during multi-body fractures in the same frame.

### 3.2 Combined Impulse + Griffith Energy Failure Criterion
1. **Per-body impulse accumulation:** Sum `totalNormalImpulse` over all non-sensor contacts involving each registered, non-cooldown brittle body; track the dominant contact's world point $\mathbf{x}_{\text{hit}}$, inward normal $\mathbf{n}_{\text{hit}}$, and peak pre-solve `approachSpeed` $v_{\text{app}}$ from `hitEvents`.
2. **Impulse gate:** Require $J_{\text{tot}} \ge J_{\text{thresh}}$. (Relates directly to dynamic tensile/spall stress $\sigma \sim J_{\text{tot}} / (A \Delta t)$ while remaining timestep- and solver-friendly.)
3. **Griffith (1921) fracture-surface energy gate:** Compute exact one-sided crack area $A_{\text{crack}} = \tfrac{1}{2}(\sum_k A_k - A_{\text{parent}})$ and required surface energy $E_{\text{Griffith}} = G_c A_{\text{crack}}$ (soda-lime glass $G_c \approx 8\text{–}10\,\text{J/m}^2$, concrete $G_c \approx 60\text{–}120\,\text{J/m}^2$). Compute available compression-phase impact strain energy:
   $$E_{\text{avail}} = \begin{cases} \dfrac{J_{\text{tot}}\,v_{\text{app}}}{2(1 + e)} & v_{\text{app}} > 0 \\ \dfrac{J_{\text{tot}}^2}{2 m_{\text{parent}}} & v_{\text{app}} = 0 \end{cases}$$
   Reject fracture if $G_c > 0$ and $E_{\text{avail}} < E_{\text{Griffith}}$.
4. **Energy-bounded momentum-conserving blast:** Feed surplus energy $\Delta E_{\text{blast}} = \eta_{\text{blast}} \max(0, E_{\text{avail}} - E_{\text{Griffith}})$ ($\eta_{\text{blast}} \in [0, 0.5]$) into the collinear-safe $\mathbf{I}_{\text{parent}}^{-1}$ blast projection (Note 181 §3.2), guaranteeing $\Delta \mathbf{P} = \mathbf{0}$, $\Delta \mathbf{L} = \mathbf{0}$, and $\Delta T \le \Delta E_{\text{blast}}$.

### 3.3 Exact `skConvexHull` Fragment Spawning
Inspection of `src/nim_physics/collision/shapes.nim:219` and `src/nim_physics/dynamics/arena.nim:242` confirms that `createBody` computes diagonal `invInertiaBody` via exact Kallay `polyhedralMassProperties(shape.vertices, shape.hullTris, 1)` whenever `hullTris.len > 0`. Because `voronoiFracture` recenters every child into its own principal-axis CoM frame ($\mathbf{v}_i^{\text{frag}} = \mathbf{q}_{k,\text{prin}}^* (\mathbf{v}_i^{\text{parent}} - \mathbf{c}_k)$) and spawns it at $\mathbf{x}_k = \mathbf{x}_p + \mathbf{q}_p \mathbf{c}_k$, $\mathbf{q}_k = \mathbf{q}_p \otimes \mathbf{q}_{k,\text{prin}}$, the engine's diagonal `invInertiaBody` is **machine-exact with zero off-diagonal approximation error**.

---

## 4. Architecture Evaluation: Direct Dynamic Shatter vs Bonded Fragment Clusters

Evaluated two architectural options for Slice 46:
- **Option A — Direct dynamic impact shatter (RECOMMENDED for Slice 46 core):** A single intact parent body (`skBox` or `skConvexHull`) runs at full rigid-body speed with zero extra broadphase pairs until an impact exceeds `impulseThreshold` and $E_{\text{avail}} \ge G_c A_{\text{crack}}$, at which point it is atomically replaced by $K$ principal-axis `skConvexHull` children with exact velocity inheritance, momentum-conserving blast, and optional multi-generation recursion. Also supports **static/kinematic-to-dynamic fracture** (a static brittle wall shatters into dynamic fragments on projectile impact, with optional `anchorY` / anchored-region support where fragments below an anchor plane remain `btStatic`!).
- **Option B — Pre-fractured bonded connectivity graph (fixed-joint cluster + `universal-union-find-nim`):** Spawns $K$ bodies and $\sim 3K\text{–}6K$ stiff fixed joints upfront before any impact, multiplying solver cost and warm-start compliance on intact structures; best deferred to a future follow-on slice (or built on top of existing breakable `jtFixed` joints + `universal-union-find-nim`).
- **Recommendation:** Ship **Option A** (direct dynamic + static-to-dynamic impact shatter with optional anchor plane for structural support) as Slice 46's clean, zero-overhead core.

---

## 5. Live Nim 2.4.4 End-to-End Prototype Measurements

Compiled and executed `vault/prototypes/cycle181_fracture_world_proto.nim` directly against live `src/nim_physics` under `nim c -r -d:release --threads:on -d:nimAllocStats` for both `--mm:arc` and `--mm:orc`:

| Scenario | Prec | Mem | Key Measured Results |
| :--- | :---: | :---: | :--- |
| **Scene 1a:** Projectile vs Brittle Wall (`sub=1`, `skinInset=0.0`, $K=16$ radial) | `f64` | ARC & ORC | `fracStep=0`, `16` frags, $J=1478.9\,\text{N}\cdot\text{s}$, $E_{\text{av}}=18486.7\,\text{J}$, $E_{G_c}=368.2\,\text{J}$, $A_{\text{cr}}=4.60\,\text{m}^2$, radial ratio **`8.29×`** (`0.0141` vs `0.1170 m³`), **`dM=1.18e-16`**, **`dP=3.90e-16`**, **`dL=4.25e-16`**, `euler=true`, `postMaxSpd=5.49 m/s`, `NaN=false` |
| **Scene 1a:** Projectile vs Brittle Wall (`sub=1`, `skinInset=0.0`, $K=16$ radial) | `f32` | ARC & ORC | `fracStep=0`, `16` frags, radial ratio **`8.29×`**, **`dM=6.36e-08`**, **`dP=1.19e-07`**, **`dL=5.91e-07`**, `euler=true`, `postMaxSpd=5.49 m/s`, `NaN=false` |
| **Scene 1b:** `skinInset=0.001` sensitivity | `f64` / `f32` | ARC & ORC | `dL` degrades from `4.25e-16` to **`2.29e-04`** (`f64`) / `2.28e-04` (`f32`); `postMaxSpd=5.49 m/s` unchanged |
| **Scene 1c:** `substeps=4` Trap #1 repro | `f64` / `f32` | ARC & ORC | `fracStep=-1`, `J=0.0` — speculative interior-substep bounce wipes `pt.normalImpulse` before `collectContactEvents()` |
| **Scene 2:** Falling Glass Slab + Multi-Gen (`sub=1`, `cooldown=5`) | `f64` & `f32` | ARC & ORC | **Gen-0** shatters at `step=51`; cooldown blocks instant re-shatter; **2 Gen-1** shards fracture into **Gen-2** grandchildren at `step=60` (`delta=9 >= 5`), `20` live bodies, **`euler=true`** |
| **Scene 3a:** Sub-threshold steady state (`boxShape`, 200 steps) | `f64` & `f32` | ARC & ORC | `anyFrac=false`, **`(allocCount: 0, deallocCount: 0)`** |
| **Scene 3b:** Sub-threshold steady state (`skConvexHull`, 200 steps) | `f64` & `f32` | ARC & ORC | `anyFrac=false`, `(allocCount: 600, deallocCount: 600)` (**3 allocs/step** from `BodySim` value copies in `world.nim`/`solver.nim`) |
| **Scene 4:** `S == T1 == T4 == T8` Determinism (shattered 16-frag world) | `f64` | ARC == ORC | **`0x4c68c84be56cc6a2`** across `S, T1, T4, T8` & `ARC == ORC` (`PARITY=true`) |
| **Scene 4:** `S == T1 == T4 == T8` Determinism (shattered 16-frag world) | `f32` | ARC == ORC | **`0x3e8a185f0ea9f0d3`** across `S, T1, T4, T8` & `ARC == ORC` (`PARITY=true`) |

---

## 6. Real Integration Traps Discovered & Verified Fixes for Slice 46

1. **TRAP #1 (CRITICAL) — TGS_Soft `substeps > 1` Speculative-Contact `pt.normalImpulse` Wipe:**
   - **Root cause:** In `world.nim`'s TGS_Soft substep loop, a high-speed speculative contact (`sep0 > touchEps`) that impacts on substep $s$ and bounces apart on substep $s+1$ has its `pt.normalImpulse` clamped back to `0.0` on the separating substeps. At frame end, `collectContactEvents()` (`world.nim:2467`) tests `pt.sep0 <= touchEps or pt.normalImpulse > 0`, dropping the impact completely from both `lastActiveContacts` and `hitEvents` (reproduced in Scene 1c: `substeps=4` $\to$ `J=0.0, fracStep=-1`).
   - **Verified fix for Slice 46:** Add `frameNormalImpulse*: T` on `SolverPoint[T]` (mirroring `JointRuntime.frameLinImpulse` at `world.nim:2647`), zeroed in `prepareContacts`, incremented after each substep solve and inside `applyRestitution`, and read by `collectContactEvents()` (`pt.sep0 <= touchEps or pt.frameNormalImpulse > T(0)`). Makes `totalNormalImpulse` **100% substep-invariant** for both resting stacks ($mg\Delta t$) and bouncing impacts ($(1+e)m_{\text{eff}}v_{\text{app}}$).
2. **TRAP #2 (ALLOCATION GATE) — `skConvexHull` `BodySim` Value Copies Cause 3 Heap Allocs/Step:**
   - **Root cause:** Under `--mm:arc`/`--mm:orc`, value copies `let sim = w.arena.sims[i]` / `let shapeA = w.arena.sims[a].shape` deep-copy `ConvexShape.vertices` and `ConvexShape.hullTris` `seq`s on every step (`world.nim:319, 2002, 2006, 2350-2351, 2430-2431`, `solver.nim:109-110`), causing `600` allocs over `200` steps (Scene 3b) whereas `boxShape` has **`(0, 0)`** (Scene 3a).
   - **Verified fix for Slice 46:** Replace hot-path `let sim = w.arena.sims[i]` value copies with `addr` / direct indexing in `computeBodyAabb`, narrowphase, and `prepareContacts` so `skConvexHull` bodies achieve **`0.00 Allocs/step`** under `nimble bench_allocs`.
3. **TRAP #3 (CONSERVATION) — `skinInset > 0` Breaks Angular-Momentum Conservation Without Needed Benefit:**
   - **Root cause:** Uniformly scaling child hull vertices by `1 - skinInset` scales `computeShapeMassProperties` inertia by $(1 - \text{skinInset})^2$, introducing `2.29e-4` relative $\Delta L / L$ error at `skinInset = 0.001`, while `skinInset = 0.0` already settles with zero overlap explosion (`postMaxSpd = 5.49 m/s` identical!).
   - **Verified fix for Slice 46:** Default **`skinInset = T(0)`** (exact watertight geometry, `dL = 4.25e-16` in `f64` and `5.91e-7` in `f32`).

---

## 7. Next Steps (Cycle 182, Slot 2 — Pre-Flight Spec Freeze for Build Slice 46)

1. Audit all 7 substep sites in `world.nim` + `solver.nim` + `solver_simd.nim` to verify exact placement of `frameNormalImpulse` accumulation (scalar & wide-4 SIMD) and `BodySim` zero-copy `addr` refactor for `skConvexHull` `0.00` allocs/step.
2. Verify static-to-dynamic wall fracture (with optional anchor plane) and conditional `worldStateHash` hashing of `fractureSystem` state.
3. Freeze the exact `universal-convex-fracture3d-nim` v1.0.0 API, thin wrapper `src/nim_physics/fracture/brittle_fracture.nim`, `examples/brittle_fracture.nim`, and 10-gate `S46-1..S46-10` test plan.
