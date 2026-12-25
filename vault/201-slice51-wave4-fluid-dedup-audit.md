# Cycle 200 (Slot 0 — Build Slice 51 Research, Odd Hardening Track): Cartograph Shadow-Widget Deduplication Wave 4 Audit (Final Fluid Trio)

*Date:* 2026-12-25 (UTC-6) / 2026-12-25 UTC  
*Cycle:* 200 (Slot 0 of 4)  
*Track:* Odd Hardening, Usability, Performance & External Validation (Build Slice 51)  
*Predecessors:* Note 193 (Slice 49 Wave 3 Slot 0 audit), Note 196 (Slice 49 Wave 3 build), Note 200 (Slice 50 build)

---

## 1. Triage & Scope

**Current Gate 4 ledger** (`tests/test_slice39_packaging_and_dedup.nim:274–367`, suite name *"all 44 cg/ widgets accounted for; 40 active src/ + 1 bench = 41 live-imported (93.2%), 3 deferred"*):

- Gate 4 marks a widget **live** when any file under `src/nim_physics/` or `src/nim_physics.nim` contains the literal `cg/<widget>/src/` (lines 291–297). `universal_bench_stats_nim` counts as live through `benchmarks/` (lines 299–303).
- `ExpectedDeferred` (lines 356–361) is exactly `universal_fluid_coupling3d_nim`, `universal_pbf_fluid3d_nim`, `universal_rheology3d_nim`.
- None of the three is referenced anywhere outside `cg/` except that deferred list (`grep -rn` over `src/`, `tests/`, `benchmarks/`, `examples/`; only hits are `tests/test_slice39_packaging_and_dedup.nim:359–361`).
- **Trap (Note 193 R10) still applies:** a token import flips the ledger without removing shadow bodies. Slice 51 tests must statically assert that the delegated bodies are gone from `src/`.

Target after Wave 4: **44 total = 43 active `src/` + 1 bench = 44 live (100%), 0 deferred**.

**Headline finding:** the three widgets are not alike.
- `rheology3d` is a near-copy of `src/nim_physics/fluid/rheology.nim` (167/196 routines token-identical) and can be migrated by a **widget upgrade to v1.20.0 + type re-export**, with three measured semantic drifts to fix.
- `pbf_fluid3d` and `fluid_coupling3d` are **older, serial, engine-decoupled snapshots**. Their system types have diverged in layout from `src/`, so only leaf routines over layout-identical sub-structs (`FluidHashGrid`, `FluidSlabNeighbors`) or pure scalar/array helpers can be delegated honestly. Reaching 44/44 is feasible without token imports, but the `src/` LOC reduction for these two will be small (tens to a few hundred lines), unlike Wave 3's −2,234.

---

## 2. Method (all read-only; scripts and probes in `/tmp/c200/`)

- **LOC** = `wc -l`.
- **Routine extraction** = top-level `proc/func/template/iterator/converter` blocks (`/tmp/c200/cmp_routines.py`).
- **Token comparison** (`/tmp/c200/map2.py`): comments stripped, `func`→`proc`, `;` ignored, whitespace collapsed; widget-local prefixed identifiers renamed to `src/` names (`RheoVec3`→`Vec3`, `PbfVec3`→`Vec3`, `PbfWettingModel`→`WettingModel`, `initPbfWettingModel`→`initWettingModel`, `FcVec3`→`Vec3`, `ddaFcAcousticPath`→`ddaAcousticPath`, ...). A widget routine is matched to a `src/` routine whose name is equal or equal after removing a `Pbf`/`pbf`/`Fc`/`fc` prefix (leading or internal). "Token-identical" = equal token streams, so formatting and line wrapping count as identical.
- **Type comparison** (`/tmp/c200/cmp_types.py`, `fields.py`): type bodies token-compared after the same renames; field counts from declaration parsing.
- **Numeric probes:** Nim 2.4.4, `-d:release`, `--mm:arc` and `--mm:orc`, `f64` and `f32`, bitwise comparison of raw bits (so `+0`/`-0` and NaN payloads count).
- **Sync check:** for all three, every file in `cg/universal_*_nim/` except `.validation_stamp.json` is byte-identical (`cmp`) to `.cartograph/library/universal/universal-*-nim/`; `widget.json` versions match. Stamp files differ only in fingerprint/timestamp.
- **Cartograph search:** `.cartograph/library/universal/` holds 44 Nim widgets, including the three fluid widgets plus the already-live fluid-adjacent `acoustic-probe3d`, `view-factor3d`, `morton3d`, `reverb-enclosure3d`, `spectral-psd`, `vibro-panel3d`, `mls-mpm3d`. `.cartograph/departments/` contains only `woodworking` (OpenSCAD/Python jigs, cutlists), with no fluid/rheology/PBF content. `cartograph status`: 44 installed, 0 outdated, 0 modified.
- **Dependency check:** widget imports are `std/math` (rheology, pbf) and `std/[math, algorithm]` (coupling). `tech_stack.dependencies` is `[]` for all three. **Zero widget-to-widget imports.**

---

## 3. Summary Table

| Widget (`cg/` dir) | Version | `cg/` src LOC | `src/` counterpart | `src/` LOC | Widget routines | Token-identical (name or prefix-mapped) | Same/mapped name, different | No name counterpart | Tier |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| `universal_rheology3d_nim` | v1.19.0 | 5121 | `fluid/rheology.nim` | 5416 | 196 (187 exported) | **167** (3708 widget LOC; 3820 src LOC) | 27 (460 widget LOC) | 2 (`quatToColsF64`, `solveAnisoDarcyF64Core`) | **Upgrade v1.20.0 + type re-export** |
| `universal_pbf_fluid3d_nim` | v1.20.0 | 4717 | `fluid/pbf_solver.nim` | 9330 | 142 (112 exported) | **24** (328 widget LOC) | 60 | 58 | **Scope-bounded leaf delegation** (grid/slab leaves) |
| `universal_fluid_coupling3d_nim` | v1.21.0 | 2224 | `fluid/multiphysics_world.nim` (8884) + `fluid_coupling.nim` (795) + `fluid_multiphysics.nim` (1266) | 10945 | 84 (79 exported) | **7** (104 widget LOC), only 2 of them in `multiphysics_world.nim` | 14 | 63 | **Scope-bounded helper delegation** |

Raw line diffs (`diff`, lines removed/added) are dominated by formatting: rheology 572/867, pbf 3924/8537, coupling vs `multiphysics_world.nim` 1946/8606. Token comparison is the meaningful measure.

Exported routine counts: rheology 187 cg / 187 src; pbf 112 cg / 116 src; coupling 79 cg vs `multiphysics_world.nim` 80, `fluid_coupling.nim` 6, `fluid_multiphysics.nim` 10.

---

## 4. `universal-rheology3d-nim` v1.19.0 → `src/nim_physics/fluid/rheology.nim`

### 4.1 Imports, callers, API surface
- `rheology.nim:15–16` imports `std/math` and `../math/[vec3, quat, mat3]`. The widget (`rheology3d_lib.nim:15`) imports only `std/math` and defines its own `RheoVec3[T]` (line 509) and `RheoQuat[T]` (line 512).
- Direct importers: `src/nim_physics/soft/soft_body.nim:11`, `fluid/view_factors.nim:19`, `fluid/pbf_solver.nim:22`, `fluid/multiphysics_world.nim:29`, `src/nim_physics.nim:27` (re-exported at line 36), and tests `test_slice34`…`test_slice38`.
- Exported symbol sets: widget 268, src 266; widget-only exports are `RheoVec3` and `RheoQuat`; **no src-only exports**. The public API surface is otherwise the same set of names.

### 4.2 Types
- 81 widget types: 75 token-identical, 4 "different", 2 widget-only (`RheoVec3`, `RheoQuat`), 0 src-only.
- Of the 4 differences, 3 are only grouped-field spelling (`NukiyamaBoilingDef`, `VaporPlumeDef`, `VaporOpticalDef`: `rhoL*, rhoV*: T` vs one field per line).
- **Real type drift: `ParticipatingMediaDef[T]`.** Widget (lines 1869–1874) has 5 fields; src (lines 2102–2110) adds `scatteringSigma`, `asymmetryG`, `wsgg*: WsggModel[T]`. `sizeof` is **32 B (widget) vs 368 B (src)** for `f64` (probe `/tmp/c200/p_layout.nim`). `WsggModel` itself exists in the widget (line 2494).
- `Vec3[T]`/`RheoVec3[T]` are both 24 B (`f64`) / 12 B (`f32`); `Quat`/`RheoQuat` 32 B; `SymMat3` 48 B both.

### 4.3 Routine divergence (27 same-name differences + 2 widget-private)
| Routine | Widget line | Src line | Nature |
|---|---:|---:|---|
| `evalBoussinesqAccel` | 412 | 425 | signature: widget scalar `gx, gy, gz` + tuple return; src `Vec3` |
| `evalMarangoniStressTensor` | 439 | 453 | signature scalar vs `Vec3`; `sqrt(x*x+..)` vs `length` |
| `accumInterfacialCssTensor` | 567 | 607 | signature scalar vs `Vec3` |
| `evalTripleLineYoungForce` | 720 | 775 | signature scalar vs `Vec3` |
| `solveImplicitDarcyForchheimer` | 610 | 661 | signature scalar vs `Vec3` |
| `symMat3FromPrincipal` | 919 | 969 | **semantic drift** (see 4.4) |
| `quatToColsF64` | 904 | — | widget-private helper (f64 `1/sqrt(n2)` normalize) |
| `solveAnisoDarcyF64Core` ↔ `solveAnisoDarcyForchheimerF64Core` | 970 | 1032 | renamed; local-let spelling only |
| `solveAnisoDarcyForchheimerPrincipal` | 1046 | 1146 | **semantic drift**: src normalizes `qWorld` in f64 (`qLen2 <= 1e-24` → identity, else `normalize`), widget passes raw components |
| `solveAnisoDarcyForchheimerCoupled` | 1031 | 1120 | constructor spelling + core name |
| `buildGrayBodyExchangeMatrixZeroAlloc` | 1681 | 1589 | inactive-patch test `float64(areas[i]) <= Min...` vs `max(0.0, float64(areas[i])) <= Min...`; scratch ensured earlier in src |
| `hasParticipatingP1` | 1888 | 2126 | **semantic drift** (see 4.4) |
| `defaultParticipatingMedia` | 1883 | 2120 | src initializes the 3 extra fields |
| `evalNukiyamaFluxAndMajorant`, `evalRanzMarshallCondConductance`, `evalFluxLimitedP1Weight`, `evalLocalFluidPressure` | 2355, 2438, 2472, 3412 | 2638, 2745, 2789, 3706 | local-let / `lengthSq` spelling |
| `evalVaporBuoyancyAccel`, `evalSecondaryBjerknesTransientPair`, `evalSecondaryBjerknesHarmonicPair` | 2401, 4379, 4399 | 2704, 4674, 4694 | `RheoVec3[T](x: ...) vs `vec3(...)` constructor spelling |
| `defaultInterfacialTensionPair`, `defaultDarcyPorous`, `defaultMultiPhysicsCfl`, `defaultFrictionHeatModel`, `defaultThermalExpansionModel`, `initIsoExpExpansion`, `initIsoLinearExpansion`, `evalSnhThermoO1`, `cholSolve3x3F64` | various | various | trailing commas / grouped params / constructor spelling only |

### 4.4 Live numeric probes (`/tmp/c200/p_rheo.nim`, `/tmp/c200/p_rheo2.nim`; ARC == ORC)
Re-run of the Note 193 probe (seed 4242, 3000 samples): `symMat3FromPrincipal` differs in **1295/1500** non-unit and **889/1500** unit quaternions (`f64`), **1500/1500** both (`f32`); `hasParticipatingP1` differs in **1000/3000**. Root causes: widget builds rotation columns in f64 with `1/sqrt(n2)` normalization (`quatToColsF64`, lines 904–917); src treats `q2 <= T(1e-24)` as identity and uses `quat.normalize` (max-abs scaled, `cg/universal_quat3d_nim/src/quat3d_lib.nim:58–70`) + `toMat3`. Widget `hasParticipatingP1` requires `extinctionBeta > 0`; src accepts `extinctionBeta`, `absorptionKappa`, `scatteringSigma`, or `wsgg.nAbsBands > 0`.

New sweep (`p_rheo2.nim`, 4000 samples per precision, shared inputs, layout-guarded `cast` between nominal types):

| Kernel | `f64` diffs | `f32` diffs |
|---|---:|---:|
| `evalBoussinesqAccel` | 0/4000 | 0/4000 |
| `evalMarangoniStressTensor` | 0/4000 | 0/4000 |
| `accumInterfacialCssTensor` | 0/4000 | 0/4000 |
| `evalTripleLineYoungForce` | 0/4000 | 0/4000 |
| `solveImplicitDarcyForchheimer` | 0/4000 | 0/4000 |
| `evalVaporBuoyancyAccel` | 0/4000 | 0/4000 |
| `solveAnisoDarcyForchheimerCoupled` | 0/4000 | 0/4000 |
| `solveAnisoDarcyForchheimerPrincipal` | **2930/4000** | 0/4000 (f64 internals round back identically to f32 in this sweep) |
| `buildGrayBodyExchangeMatrixZeroAlloc` (200 enclosures, incl. zero and negative areas) | 0/200 | 0/200 |

So the five scalar-vs-`Vec3` signature drifts are **bit-exact** once arguments are passed component-wise; the real drift is confined to `symMat3FromPrincipal`, `solveAnisoDarcyForchheimerPrincipal`, and `hasParticipatingP1`.

Downstream users of the drift sites: `symMat3FromPrincipal` at `pbf_solver.nim:3449`; `solveAnisoDarcyForchheimerPrincipal` at `pbf_solver.nim:3481`, `multiphysics_world.nim:6135/6354/6545`; `hasParticipatingP1` at `pbf_solver.nim:913/915/4774`, `multiphysics_world.nim:1251`.

### 4.5 Type-identity and import traps (compile probes)
- `/tmp/c200/p_collide1.nim`: `import cg/.../rheology3d_lib as cgRh` alongside `rheology` → `Error: ambiguous call; both rheology.papFactor ... and rheology3d_lib.papFactor`. Confirms `from ... as cgRh import nil` is mandatory.
- `/tmp/c200/p_collide2.nim`: under `import nil`, passing src `SymMat3[float64]` to `cgRh.invertSymMat3` → `Error: type mismatch`. **Every shared rheology type is nominal-distinct** (`SymMat3`, `FluidRheologyDef`, `ParticipatingMediaDef`, ...), even when layouts match.
- `/tmp/c200/p_collide4.nim`: `cast[cgRh.SymMat3[float64]](s)` with `static: doAssert sizeof/offsetOf` guards works (`invertSymMat3` returns 0.5, 0.333, 0.25); a local alias `type SymAlias[T] = cgRh.SymMat3[T]` also works. Value `cast` is safe only for types without `seq`/`string`; types holding seqs must use pointer-cast views (Wave 3 lesson).

### 4.6 Migration strategy (proposed, to be frozen in Slot 2)
**Upgrade to v1.20.0** (minor, backward compatible for existing widget callers):
1. Append `scatteringSigma`, `asymmetryG`, `wsgg` to `ParticipatingMediaDef[T]` (appending keeps existing field offsets 0..; widget `sizeof` 32 → 368 for f64) and update `defaultParticipatingMedia`.
2. Align `symMat3FromPrincipal` to src semantics (identity for `q2 <= T(1e-24)`, scaled `normalize`, `toMat3` formula) — or add a src-parity overload; changing it changes results for external widget users, so document it.
3. Align `solveAnisoDarcyForchheimerPrincipal` quaternion normalization with src.
4. Align `hasParticipatingP1` with src's four-way condition.
5. Add `RheoVec3`/`Vec3`-style overloads for the five scalar-signature APIs **only if** src wrappers prove slower; the probes show component-wise wrappers are bit-exact.

**`src/nim_physics/fluid/rheology.nim`** becomes a re-export shim: `from cg/universal_rheology3d_nim/src/rheology3d_lib as cgRh import nil`, then `type SymMat3*[T] = cgRh.SymMat3[T]` (and the same for every identical public type), `RheoVec3`/`RheoQuat` mapped onto `Vec3`/`Quat` by component conversion in wrappers for the routines whose signatures use them, and `export` of widget routines. Because `rheology.nim` is re-exported by `nim_physics.nim:36`, public type names and signatures must stay source-compatible for tests and external consumers.

**Expected LOC:** 167 identical routines occupy **3820** src LOC; the type section is ~676 src LOC. Replacing bodies with aliases/re-exports should remove roughly **3,500–4,300** src lines, offset by the shim (imports, ~80 aliases, wrappers for ~10 signature-drift routines). This is an estimate from measured spans, not a build result.

---

## 5. `universal-pbf-fluid3d-nim` v1.20.0 → `src/nim_physics/fluid/pbf_solver.nim`

### 5.1 Structure
- `pbf_solver.nim:16–22` imports `std/math`, `../math/[vec3, morton3d, simd4]`, `../determinism`, `../parallel/[pool, radix_sort]`, `./kernels`, `./boundary`, `./rheology`. Those math/parallel/determinism modules are already live Cartograph wrappers: `morton3d.nim:4` → `universal_morton3d_nim`, `simd4.nim:15` → `universal_simd4_nim`, `radix_sort.nim:4` → `universal_radix_sort64_nim`, `determinism.nim:10` → `universal_fp_state_hash_nim`, `pool.nim:2` → `universal_fork_join_pool_nim`.
- The widget is self-contained and carries private copies: `PbfVec3` + vector ops (lines 168–200), kernel functions (203–315), SIMD4 helpers `pbfSplat4`…`pbfHsum4` (423–432), Morton LUT + radix sort `buildPbfMortonLut8`…`pbfRadixSortMorton` (1166–1240), rheology kernels (795–886), FNV hash `mixBytes`/`hashFloat` (2767–2780).
- **Parallelism:** widget has **0** lines mentioning `ForkJoinPool`/`parallel`; `pbf_solver.nim` has **105** such lines and **158** `poolPtr` references. src `step` (9186) and `stepParallel` (9191) both call `stepImpl` (9102), which dispatches `stepSubstepSlab` (8363) or `stepSubstepCsr` (8828). Widget `step` (2689) calls serial `stepOneSubstepSingle` (1667, 570 lines) / `stepOneSubstepMultiphase` (2237, 452 lines). Token similarity of widget `step` vs src `step` is **0.073**. No OpenMP anywhere.

### 5.2 Type layout divergence (probe `/tmp/c200/p_layout2.nim`, `p_layout3.nim`, f64)
| Type | Widget fields | Src fields | sizeof widget / src | Layout |
|---|---:|---:|---|---|
| `PbfFluidSystem[T]` | 22 | 65 | 2032 / 7128 B | `pos` offset 456 vs 3024; `scratch` 768 vs 3336; `stepCounter` 1920 vs 6280 — **incompatible** |
| `PbfConfig[T]` | 28 | 56 | 384 / 2952 B | incompatible |
| `PbfScratch[T]` | 61 | 173 | 1136 / 2928 B | `ffSlab` offset 448 vs 496 — **incompatible** |
| `FluidPhaseDef[T]` | 4 | 29 | — | incompatible |
| `FluidHashGrid[T]` | 7 | 7 | 120 / 120 B | **all offsets identical** (invH 0, tableSize 8, mask 16, cellStarts 24, entries 40, cellIdx 56, posX 72, posY 88, posZ 104) |
| `FluidSlabNeighbors` | 8 | 8 | 96 / 96 B | **all offsets identical** |
| `FluidKernel[T]` | — | — | 56 / 56 B (f64), 28 / 28 B (f32) | size-compatible |

Consequence: any widget routine taking `PbfFluidSystem`, `PbfConfig`, `PbfScratch`, or `FluidPhaseDef` cannot be bridged by cast. Only routines over `FluidHashGrid`/`FluidSlabNeighbors` (or pure scalars/openArrays) can be delegated, via pointer-cast views guarded by `static: doAssert sizeof/offsetOf`.

### 5.3 Routine mapping (142 widget routines)
- **24 token-identical** (328 widget LOC): `kernelNormEps`, `evalW`, `evalGradW`, `evalScorr`, `evalCohesionC` (in `kernels.nim`); `hashCellPow2` (pbf 322 ↔ src 353), `rebuildFluidGrid` (344 ↔ 375), `rebuildFluidGridSoa` (379 ↔ 415), `reserveSlab` (435 ↔ 466), `fluidNeighbors` (574 ↔ 698), `ensureRheologyScratch` (894 ↔ 1207), `backfillMultiphaseParticles` (1005 ↔ 1334), `setPhaseCohesion` (1050 ↔ 1487), `setStaticBoundaries` (1153 ↔ 1793), `sortStaticBoundariesMorton` (1333 ↔ 2058); plus rheology-copy routines `defaultRheology`, `defaultGranularFriction`, `papFactor`, `pbfEnthalpyFromTemp`, `initPbfWettingModel`, `evalPbfWettingSigmaAndAngles`, `defaultPbfVaporPlume`, `evalPbfVoidFraction`, `evalPbfHarmathyTerminalVel`.
- **Delegable candidates** (identical and operating only on layout-identical structs or scalars): `hashCellPow2`, `rebuildFluidGrid`, `rebuildFluidGridSoa`, `reserveSlab`. `fluidNeighbors` is an iterator over `PbfFluidSystem.scratch` → blocked by layout.
- **Identical but blocked by system layout:** `ensureRheologyScratch`, `backfillMultiphaseParticles`, `setPhaseCohesion`, `sortStaticBoundariesMorton`, `setStaticBoundaries`. `setStaticBoundaries` (widget 1153–1160) also calls the widget's `computeAkinciPsi`, whose body differs from `boundary.nim:28` (similarity 0.369; widget uses `FluidHashGrid.queryFluidNeighbors`, src uses its own counting-sort grid with stack 27-bucket dedup), so delegating it could change `staticBoundaryPsi`.
- **Different, structurally:** `queryFluidNeighborsSlab` (widget 444, 130 lines vs src 677 wrapper of 10 lines over `queryFluidNeighborsSlabImpl` + parallel overflow worker), `queryFluidNeighbors` (0.416), `applyRheologyImplicitPcg` (0.425), `applyMacklinGranularFriction` (0.459), `sortParticlesMorton` (0.72; src uses live radix-sort widget and permutes many more SoA arrays), `fluidStateHash` (0.271), `computeCflSubsteps` (0.799; src adds multi-physics CFL), `hasActiveRheology` (0.863; src also checks `thermalVisc`).
- `fluidStateHash`: widget (2781–2803) hashes only `pos`, `vel`, `phaseId` with a private FNV-1a. src (9206–9255) uses `determinism.initStateHasher` and conditionally adds `temp`, `enthalpy`, `vaporFrac`, `sootFv`, fuel/oxidizer, `partFv`, flake bins, two-step species, `sbFoulVol`, bed bins, Bjerknes means. **Must stay in src.**

### 5.4 Migration strategy
- **Scope-bounded leaf delegation.** `pbf_solver.nim` imports `from cg/universal_pbf_fluid3d_nim/src/pbf_fluid3d_lib as cgPbf import nil` and delegates `rebuildFluidGrid`, `rebuildFluidGridSoa`, `reserveSlab` (and `hashCellPow2` if callable) through pointer-cast views `cast[ptr cgPbf.FluidHashGrid[T]](addr g)[]` / `cast[ptr cgPbf.FluidSlabNeighbors](addr s)[]`, guarded by `static: doAssert` on `sizeof` and each `offsetOf`. Use pointer casts, never value casts (Wave 3 seq-copy allocation trap).
- Widget version: **v1.20.0 unchanged** if pointer-cast views compile and are bit-exact; otherwise **v1.21.0** adding generic `[G, S]` overloads of these leaves that accept any struct with the same field names (duck typing), avoiding casts.
- Do **not** move the parallel solver, scratch management, or `fluidStateHash` into the widget in this slice: it would require the widget to absorb `ForkJoinPool`, live morton/simd/radix/hash widgets (forbidden widget-to-widget imports mean copying them), and 43 extra system fields.
- **Expected LOC:** the delegable identical leaves span about **40 + 49 + 9 + 6 = 104** src lines; net reduction likely **~60–90** lines after wrappers and guards. Estimate only.
- Rheology-copy routines inside the pbf widget duplicate `rheology.nim`, which itself becomes a rheology-widget shim; they are not separately delegable from `pbf_solver.nim`.

---

## 6. `universal-fluid-coupling3d-nim` v1.21.0 → `multiphysics_world.nim` (+ `fluid_coupling.nim`, `fluid_multiphysics.nim`)

### 6.1 Structure
- `multiphysics_world.nim:22–29` imports engine math, `determinism`, collision, dynamics (`world`, `articulation`), soft bodies, `parallel/pool`, and all fluid modules. `fluid_coupling.nim` and `fluid_multiphysics.nim` import `./pbf_solver` and `../parallel/pool`.
- The widget (lines 12) is a helper collection over `FcVec3` with no engine types: `DeformableSurfaceBinding`, `buildDeformableSurfaceBinding` (222), `extractTetBoundaryTris` (160), `applyCanonicalBarycentricReactions` (349), dense Cholesky helpers (526, 548), solid thermal networks, radiative PCG, acoustic voxel DDA.
- Parallelism: widget 0 `ForkJoinPool`/`parallel` lines; `multiphysics_world.nim` 20, `fluid_coupling.nim` 8, `fluid_multiphysics.nim` 8.

### 6.2 Routine mapping (84 widget routines, compared against all fluid `src/` files)
- **7 token-identical** (104 widget LOC): `packSaWarmKey` (432 ↔ `multiphysics_world.nim:2515`, 7 src LOC), `computeMeanFcCloudBandAttenuation` (2160 ↔ `multiphysics_world.nim:7001`, 21 src LOC), and five in `rheology.nim`: `evalFcSolidContactConductance`, `evalFcFrictionHeatPartition`, `fcDiffT4Factored`, `evalFcThermalStretch`, `evalFcThermalStretchRate`.
- **14 mapped-name differences**, closest: `precomputeFcBoilingCurve` (0.998), `ddaFcAcousticPathMultiSegment` (0.957), `rasterizeFcBubbleCloudToAcousticGrid` (0.924), `ddaFcAcousticPathMultiBand` (0.912), `ddaFcAcousticPath` (0.901).
- **63 with no name counterpart**, including renamed near-copies: `extractTetBoundaryTris` ↔ `fluid_multiphysics.nim:106 extractTetSurfaceTris` (0.918), `triInsetOffset` ↔ `computeTriInsetOffset` (0.975), `factorDenseCholeskyFc` ↔ `multiphysics_world.nim:3275` (0.877), `solveDenseCholeskyFc` ↔ `:3291` (0.876), `fcSafeSigmoid` ↔ `rheology.safeSigmoidThermal` (0.989).
- Signature/API drift examples:
  - `rasterizeFcBubbleCloudToAcousticGrid` (widget 1910) takes `pos`, `vaporFrac`, `bubbleR0` openArrays; src (6655) takes `f: PbfFluidSystem[T]` and returns early when `f.vaporFrac.len != nf`.
  - `ddaFcAcousticPathMultiBand`: widget takes `cL, rhoL: float64`; src (6848) takes `cfg: BubbleCloudAcousticsDef[T]`.
  - `solveDenseCholeskyFc` (548) writes forward/back substitution into one `xOut`; src `solveDenseCholesky` (3291) uses separate `yBuf` and `outX` (called at 3912).
  - `factorDenseCholeskyFc` grows `lOut` if short; src `factorDenseCholesky` assumes sized buffers (called at 3702).
  - `extractTetBoundaryTris` takes `openArray[array[4, int32]]`; src takes `SoftBody[T]`.

### 6.3 Type drift
- 30 widget types: 2 identical, 3 different, 25 widget-only.
- `FcAcousticVoxelGrid` ↔ src `AcousticVoxelGrid` (`multiphysics_world.nim:213–218`): same fields, grouped spelling only.
- `FcAcousticBandVoxelCache` (widget 2037) **lacks `invDx`**, which src `AcousticBandVoxelCache` (`multiphysics_world.nim:197–203`) has and sets in `ensureAcousticBandVoxelCache` (6805).
- `FcSolidThermalEdge` (widget 836) has `nodeA, nodeB, normalForceN, conductance, frictionEnergyJ, sweepSpeedA, sweepSpeedB`; src `SolidThermalEdge` (`multiphysics_world.nim:98–110`) has `kindA/kindB`, owner/sub indices, `impulse`, `forceN`, `kA/kB/tA/tB`, `eA/eB`, `muEff`, `zProbe`. Incompatible.

### 6.4 Migration strategy
- **Scope-bounded helper delegation.** `multiphysics_world.nim` imports `from cg/universal_fluid_coupling3d_nim/src/fluid_coupling3d_lib as cgFc import nil` and delegates `packSaWarmKey` (pure integer key packing, directly callable) and `computeMeanCloudBandAttenuation`. The latter takes `cache: FcAcousticBandVoxelCache[T]` (widget 2160–2162), and that type's layout differs from src `AcousticBandVoxelCache`: probe `/tmp/c200/p_layout4.nim` measured `sizeof` **168 B src vs 144 B widget** (f64), with `cellActive` at offset 104 vs 80, `cArrBand` 120 vs 96, `alphaBand` 136 vs 112, `zBand` 152 vs 128, because src carries `invDx` after `bMax`. A pointer cast is therefore **unsafe**; delegation needs a widget upgrade (v1.22.0) adding a generic cache overload (duck-typed on `nx, ny, nz, nBands, cellActive, alphaBand`) or an array-based overload `(nx, ny, nz, nBands, cellActive, alphaBand, mAttenOut)`.
- Candidate extensions for Slot 1: `ddaFcAcousticPath`, `ddaFcAcousticPathMultiBand`, `ddaFcAcousticPathMultiSegment`, `rasterizeBubbleCloudToAcousticGrid`, if wrappers can adapt signatures without allocation and results are bit-exact.
- Do not alias `SolidThermalEdge` or the engine couplers (`MultiPhysicsCoupler`, `FluidRigidCoupler`, `FluidSoftCoupler`, `FluidArticulationCoupler`).
- Version: `packSaWarmKey` alone could reuse **v1.21.0**, but delegating `computeMeanCloudBandAttenuation` needs **v1.22.0** (generic or array-based overload) because of the `invDx` layout drift. With only `packSaWarmKey` delegated, the widget would be live by the ledger but the reuse would be a 7-line helper; prefer the v1.22.0 overload so both identical `multiphysics_world.nim` helpers are genuinely reused.
- **Expected LOC:** identical `multiphysics_world.nim` counterparts span **28** src lines; with acoustic helpers perhaps **~100–300**. Estimate only.
- `multiPhysicsStateHash` (`multiphysics_world.nim:8669`) combines `fluidStateHash`, `worldStateHash`, soft and articulation state; unaffected if only pure helpers move, but must be checked.

---

## 7. Cross-Cutting Constraints

- **Import hygiene:** `from cg/universal_<name>_nim/src/<lib> as cg<Alias> import nil` only (ambiguous-call reproduced for rheology). Watch operator visibility under `import nil` (Wave 3 `<` trap) if any delegated generic sorts.
- **Nominal types:** every shared type name is distinct between widget and src; bridges are type aliases (re-export) for rheology, or layout-guarded pointer-cast views for pbf grid/slab leaves.
- **Zero allocations:** value casts of seq-bearing structs allocate; wrappers must not build temporary `seq`s. Gate: `nimble bench_allocs` all `0.00`.
- **Determinism:** `fluidStateHash`, `multiPhysicsStateHash`, `worldStateHash` must stay bit-exact; parallel fluid scenes must keep `S == T1 == T4 == T8`. Baseline recorded in Note 196: `multiphysics_world_6way` hash `6B711DF2C3531030` (f32) / `7A2F648FC28F32A4` (f64). Benchmarks `pbf_dam_break_1728`, `pbf_dam_break_1728_par`, `multiphysics_world_6way` (`benchmarks/bench_suite.nim:1054, 1081, 1256`).
- **Generic `T: SomeFloat`:** all three widgets and src counterparts are generic over `float32`/`float64`; probes must cover both, ARC and ORC.
- **Packaging:** `nim_physics.nimble` `installDirs = @["nim_physics", "cg"]`, `src/cg -> ../cg` symlink; widget upgrades land in `cg/` and are installed with it. Gate `nimble verify_pkg` 3/3.
- **Slice 50 baseline (recorded, not re-run in this read-only slot):** 51/51 `nimble test` suites PASS (`752 [OK]`, `0 [FAILED]`), examples PASS, `bench_allocs` PASS, `verify_pkg` PASS (Note 200).

---

## 8. Risk / Trap List
1. **W4-R1** Gate 4 token-import inflation; tests must assert shadow bodies are removed.
2. **W4-R2** Rheology nominal type identity (`SymMat3` mismatch reproduced).
3. **W4-R3** Rheology semantic drift: `symMat3FromPrincipal`, `solveAnisoDarcyForchheimerPrincipal` (2930/4000 f64), `hasParticipatingP1`.
4. **W4-R4** `ParticipatingMediaDef` layout (32 vs 368 B); alias only after widget upgrade.
5. **W4-R5** `RheoVec3`/`PbfVec3`/`FcVec3` vs `Vec3` nominal mismatch at API boundaries.
6. **W4-R6** PBF `PbfFluidSystem`/`PbfScratch`/`PbfConfig` layout divergence blocks casts for system-level routines.
7. **W4-R7** PBF widget is serial; src is ForkJoinPool-parallel with `S == T1 == T4 == T8`.
8. **W4-R8** `fluidStateHash` coverage differs (widget hashes only pos/vel/phase).
9. **W4-R9** `setStaticBoundaries` calls a divergent `computeAkinciPsi`.
10. **W4-R10** Coupling `FcAcousticBandVoxelCache` lacks `invDx`; `FcSolidThermalEdge` incompatible.
11. **W4-R11** Ambiguous calls without `import nil` (reproduced).
12. **W4-R12** Small LOC reduction for pbf/coupling could tempt token imports; resist.

---

## 9. Slot 1 Plan (Cycle 201 — Live Prototypes, Alloc & Codegen)

1. **Rheology:** in `/tmp/c201/`, build widget v1.20.0 candidate (copy of library widget, not checked in) with the `ParticipatingMediaDef` fields and the three semantic alignments; build a shim `rheology.nim` prototype using type aliases + `from ... import nil`; compile all rheology importers (`pbf_solver`, `multiphysics_world`, `view_factors`, `soft_body`, `nim_physics.nim`) and fluid tests against it; rerun `p_rheo`/`p_rheo2` sweeps expecting 0 diffs; measure `-d:nimAllocStats` and `-d:release` timings of hot rheology kernels.
2. **PBF:** prototype pointer-cast view delegation of `rebuildFluidGrid`, `rebuildFluidGridSoa`, `reserveSlab`, `hashCellPow2`; compare grid outputs bit-exactly on random, degenerate, and far-origin (1e4 m) particle sets, f32/f64 × ARC/ORC; check `pbf_dam_break_1728` serial and parallel hashes and allocs; evaluate generic-overload alternative.
3. **Coupling:** prototype `packSaWarmKey` and `computeMeanCloudBandAttenuation` delegation; test acoustic DDA/rasterize wrappers for bit-exactness and zero allocation.
4. Record end-to-end `fluidStateHash`/`multiPhysicsStateHash` parity and write `vault/202-*`.

## 10. Slot 0 Hygiene
- No edits to `src/`, `cg/`, `tests/`, or `.cartograph/library/`. All probes and scripts are in `/tmp/c200/`.
