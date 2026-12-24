# 154 — Build Slice 39 Research Part B: Nimble Packaging Edge Probes & Tier A/B/C/D Deduplication Spec (Cycle 153, Slot 1)

**Date:** 2026-12-23
**Cycle:** 153 (Slot 1 — Research, synthesis, and vault building)
**Target Backlog Item:** #1 — Fix `nimble install` packaging & Cartograph shadow copies
**Predecessor:** Note 153 (Cycle 152, Slot 0)

All packaging experiments ran in `/tmp/np153/` clones/copies of `0efd7df`. The repo `src/`, `tests/`, and `nim_physics.nimble` were not modified. Toolchain: Nimble v0.28.1, Nim 2.4.4. Probe directories were removed before this commit.

---

## 1. Part A — Packaging probe results

### 1.1 Variants used

| Variant | Change vs `0efd7df` |
| :--- | :--- |
| `base` | Unmodified clone. |
| `v_cg` | All 18 `../../../cg/...` imports in `src/` rewritten to `cg/...`; `--path:"src"` and `--path:"."` appended to root `config.nims`; `before install` copies `cg/*/src/*.nim` into `src/cg/<widget>/src/`; `after install` does `if dirExists("src/cg"): rmDir("src/cg")`. Hooks append `BEFORE cwd=...` / `AFTER cwd=...` to the file named by env `NP_HOOK_LOG`. `NP_FAIL_BEFORE=1` makes the before hook `quit` with exit 1. |
| `v_npcg` | Same as `v_cg`, but stages into `src/nim_physics/cg/<widget>/src/` (imports still spelled `cg/...`). |
| `v_link` | Same import rewrite and `config.nims` paths as `v_cg`; **no install hooks**; tracked directory symlink `src/cg -> ../cg` (git mode `120000`); `installDirs = @["nim_physics", "cg"]` and `installFiles = @["nim_physics.nim"]`. |
| `v_wl` | `v_link` without the symlink (whitelist only). |
| `v_dl2` | `v_link` with the symlink but **without** `installDirs`/`installFiles`. |

NimScript note: this Nimble's script environment has no `os."/"` operator and no `lastPathPart`/`extractFilename`/`splitFile`/`splitPath`. Hooks used `"/"` concatenation and `w[w.rfind("/")+1 .. ^1]`.

External consumer: a separate package with `srcDir = "src"`, `bin = @["consumer"]`, `requires "nim_physics"`, source `import nim_physics` + `import nim_physics/math/morton3d`, printing `encodeMorton3D(1'u32, 2'u32, 3'u32)` (expected 53). Consumer `nimble.paths` was deleted before each consumer build so a stale path could not point at another probe's install. (An early git-URL consumer run falsely succeeded for exactly that reason and was discarded.)

### 1.2 Hook working directories and `after install` cleanup (Note 153 Probe 2c diagnosis)

Local `nimble install -y` run from inside the `v_cg` repo, clean `NIMBLE_DIR`, exit 0. Hook log:

```text
BEFORE cwd=/tmp/np153/probeA/v_cg
AFTER  cwd=/tmp/np153/probeA/nd_v_cg/pkgs2/nim_physics-0.1.0-daf6e6195909511a1523786b147eea34ffbe80a6
```

- `before install` ran in the **source repo** and created `src/cg/`.
- `after install` ran in the **installed package directory** under `pkgs2/`, whose layout is flattened (`cg/` at package root when staging succeeded; there is no `src/cg` there). So `rmDir("src/cg")` is a no-op, and the repo is left with untracked `?? src/cg/` (`git status --ignored`).
- Same pattern for `v_npcg`: BEFORE cwd = source repo, AFTER cwd = its `pkgs2` dir, repo left with `?? src/nim_physics/cg/`.
- Nimble source agrees: `install.nim` line 578 runs the root before-hook in `getCurrentDir()`; line 296 runs it in the buildtemp dir; `executeHook` dedups via `visitedHooks`, so for a local install from inside the repo the before hook runs once, in the repo. Line 354 runs the after hook in `pkgDestDir`.
- **Conclusion:** `after install` cannot clean the source tree. A hook-staging design needs either `/src/cg/` in `.gitignore` or no staging at all (see 1.6).

Installed layout after a successful local `v_cg` install: `cg/` (36 widget sources), `nim_physics/`, `nim_physics.nim`, `nim_physics.nimble`, `nimblemeta.json`.

### 1.3 Git-URL installs (`nimble install -y file:///tmp/...`) — hook execution was not stable

The git-URL source was a clone in which the variant was committed (`git add -A` + commit).

| Run | Source nimble mtime | `before install` | Installed `cg/*/src/*.nim` | Consumer `nimble build` |
| :--- | :--- | :--- | :--- | :--- |
| Earlier repeated runs of committed `v_cg` | 2026-12-23 18:19:44.000 | not executed (only `AFTER` logged; debug log shows no buildtemp) | 0 | FAIL `cannot open file: cg/universal_morton3d_nim/src/morton3d_lib` |
| Later clone of the same commit (`fail_git`, HEAD `36835fa`) | 2026-12-23 18:48:22 | executed, cwd = `/home/box/.nimble/buildtemp/nim_physics-0.1.0-...-Uzr8YRDV` | 36 | PASS, `consumer OK morton(1,2,3)=53` |
| Same original source after `touch nim_physics.nimble`, then after resetting mtime to 18:19:44 and to 2020-01-01 | varied | executed in buildtemp each time | 36 | not re-run |

The two source trees were byte-identical (`diff -rq` clean, same HEAD). The cause of the earlier skips was **not identified**; it is not explained by the nimble-file mtime alone, because restoring the old mtime afterwards still ran the hook. Treat `before install` staging as **not reliably observed** for git-URL installs in this session, even though it did work later. A local install of a tar-extracted `v_cg` copy also skipped the before hook twice, then ran it after the nimble file was touched; same unexplained pattern.

When the git-URL before hook did run, it ran in buildtemp (not the source), buildtemp was removed afterwards, and the source clone stayed clean.

### 1.4 Failed-install cleanup

- Local `v_cg`, `NP_FAIL_BEFORE=1`: exit 1, message `forced before-install failure` / `Exception raised during nimble script execution`. Hook log shows only `BEFORE cwd=<source repo>` (after hook did not run). `pkgs2/` empty. Source left with `?? src/cg/` (36 staged `.nim` files). No buildtemp leftover under `~/.nimble/buildtemp`.
- Git-URL `v_cg`, `NP_FAIL_BEFORE=1`: exit 1. Hook log shows `BEFORE cwd=/home/box/.nimble/buildtemp/...`. `pkgs2/` empty. Source clone clean.

So a failed local install with before-hook staging dirties the working tree; a failed git-URL install does not, because staging happens in buildtemp.

### 1.5 `nimble develop` (editable install)

Consumer ran `nimble develop -a:/tmp/np153/<variant> -y` (the space-separated `--add <path>` form failed with `Cannot install package "/tmp/np153/v_link@any version"`; the `-a:` form succeeded and wrote `nimble.develop` listing the path). Develop copies nothing into `NIMBLE_DIR` `pkgs2`. The consumer compile line is:

```text
nim c --noNimblePath ... --path:<consumer>/src --path:/tmp/np153/<variant>/src ...
```

| Library variant | `nimble build` | `nimble c -r src/consumer.nim` | plain `nim c` via generated `nimble.paths` |
| :--- | :--- | :--- | :--- |
| `base` (original `../../../cg/` imports) | exit 0, `consumer OK morton(1,2,3)=53` | exit 0 | exit 0 |
| `v_cg` (`cg/` imports, no `src/cg`) | exit 1, `morton3d.nim(4, 37) cannot open file: cg/universal_morton3d_nim/src/morton3d_lib` | exit 1, same error | exit 1, same error |
| `v_link` (`cg/` imports + `src/cg -> ../cg`) | exit 0, `consumer OK morton(1,2,3)=53` | exit 0 | exit 0 |

Develop adds only the dependency's `src/` to the search path and never runs install hooks, so Note 153's before-install staging does **not** help `nimble develop`. The tracked symlink `src/cg -> ../cg` does, with no duplicated files. The original relative imports also work under develop because the checkout keeps `cg/` three levels above `src/nim_physics/<sub>/`.

### 1.6 Symlinks and `installDirs`

| Probe | Result |
| :--- | :--- |
| File symlink `src/demo/fsl.nim -> ../../fsl_target.nim`, default install, git-URL | Installed as a regular file `demo/fsl.nim` (dereferenced, 26 bytes). **Not skipped.** This differs from Note 153 Probe 1, which reported symlinks silently skipped. |
| Directory symlink `src/cg -> ../cg`, default install (no `installDirs`), git-URL and local | `cg/` **not** installed (0 files under `*/cg/*`). Directory symlinks are skipped. |
| Directory symlink + `installDirs = @["nim_physics", "cg"]`, `installFiles = @["nim_physics.nim"]` (`v_link`), git-URL and local | Installed `cg/` as a real directory (0 symlinks inside), 36 `cg/*/src/*.nim`, byte-identical to repo widget source; also the widget `widget.json`, `config.nims`, `.nimble`, and `examples/example_usage.nim` (180 files under `cg/`). Source tree clean afterwards (`src/cg` symlink unchanged). No "Missing directory" prompt, with or without `-y`. |
| Whitelist without symlink (`v_wl`) | Also installed 36 widget sources, but printed `Prompt: Missing directory .../src/cg. Continue? -> [forced yes]`. Develop would still fail because `src/cg` does not exist in the checkout. |
| `installDirs = @["cg"]` alone | Whitelist mode dropped the library: installed package contained only `cg/`, `nim_physics.nimble`, `nimblemeta.json`. `nim_physics` and `nim_physics.nim` must be listed explicitly. |

Consumer of installed `v_link` (git-URL install and local install, clean `NIMBLE_DIR`): `nimble build` exit 0 and printed `consumer OK morton(1,2,3)=53`; `nimble c -r src/consumer.nim` exit 0; plain `nim c` exit 0 (plain `nim c` succeeds because `nimble build` wrote consumer `nimble.paths` pointing at the installed package).

`git archive` preserves the symlink (`src/cg -> ../cg`). Not tested: Windows checkouts with `core.symlinks=false`, where git writes the link target as a text file; that case is an open risk for the symlink design.

### 1.7 Namespace collisions

- Staging into `src/nim_physics/cg` (`v_npcg`) does **not** satisfy `import cg/...`. External consumer failed for local install on `nimble build`, `nimble c`, plain `nim c`, `--nimblePath`, and `--path:<PKG>`: `nim_physics/math/morton3d.nim(4, 37) Error: cannot open file: cg/universal_morton3d_nim/src/morton3d_lib`. Git-URL `v_npcg` consumer `nimble build` failed the same way. Top-level `cg/` (installed package root, or `src/cg` in a checkout) is the location that matches the `cg/...` spelling.
- The 36 widget `src/*.nim` basenames are all distinct. None matches a file in `/home/box/.local/nim/lib` or in `src/` (case-sensitive and case-insensitive checks). No directory named `cg` exists in the Nim stdlib. `import cg/universal_<w>_nim/src/<lib>` is therefore qualified by widget directory and does not collide with stdlib or `src/nim_physics/*`.
- Residual risk: another installed package that also ships a top-level `cg/` could collide if both package roots are on the search path. Not probed with a second package.

### 1.8 In-repo test runs of the variants

- `v_cg` `nimble test`: exit 0, 39 suites started, 594 `[OK]`, 0 `[FAILED]`.
- `v_link` `nimble test`: **still running when this note was written** (11 suites started, 209 `[OK]`, 0 `[FAILED]`, currently inside `tests/test_slice14_pbf_fluid.nim`). Not a completed result. `nim c src/nim_physics.nim` in `v_link` exited 0.

### 1.9 Recommended packaging for Slice 39 (revised from Note 153)

1. Rewrite the 18 `../../../cg/...` imports in `src/` to `cg/...`. Tests/benchmarks use `../cg/...` (10 lines) and keep working unchanged; rewriting them to `cg/` is optional and only works if `src/cg` is resolvable, because `nimble test` passes only `--path:src`.
2. Add `--path:"src"` and `--path:"."` in root `config.nims` (done in the probes by appending to `config.nims`, not a separate `nim.cfg`).
3. Commit tracked symlink `src/cg -> ../cg`.
4. In `nim_physics.nimble`: `installDirs = @["nim_physics", "cg"]` and `installFiles = @["nim_physics.nim"]`. No `before install` / `after install` hooks, so nothing is staged into the working tree and the unstable hook behavior in 1.3 does not matter.
5. Accept that the installed `cg/` also contains widget metadata/examples (180 files, 36 of them widget sources), or add a later filter. Not a correctness issue for imports.
6. Freeze this only after the Windows symlink caveat is decided and the `v_link` full test run finishes.

---

## 2. Part B — Tier A/B/C/D diff and deduplication spec

Method: declaration comparison (`proc`/`func`/type names and signatures), statement-level diffs after stripping comments and normalizing known renames, and token overlap. "Same" below means the normalized bodies matched or differed only by formatting, constructor spelling, or `func` vs `proc`. No differential execution or bitwise hash comparison of replacements was run in this slot.

Dependency check: every `cg/*/src/*.nim` imports only `std/` modules (or nothing). No widget imports another widget or `src/`. So importing a widget from `src/` cannot create a widget-to-widget cycle. Widget `Vec3[T]`/`Quat[T]`/`Mat3[T]` are nominal types distinct from `src/nim_physics/math/*`, so 3D APIs need the existing adapter pattern (`from cg/... as w import nil` plus inline `toW`/`fromW`, as in `soft/thin_shell_ccd.nim`). `openArray` parameters of widget vector types cannot be passed a `src` `openArray[Vec3[T]]` without a copy or an unsafe cast.

### 2.1 Tier 0 / 0b double-check

`src/` currently references 14 distinct widgets (18 import lines counted in `v_link`, 19 `cg/universal` mentions in `src/`): acoustic_probe3d, contact_manifold3d, fork_join_pool, hypergraph_coloring, morton3d, onb3d, radix_sort64, reverb_enclosure3d, simd4, spectral_psd, swing_twist3d, thin_shell_ccd, vibro_panel3d, view_factor3d. Slice 39 action: path rewrite only. `bench_stats` (Tier 0b) is referenced from `benchmarks/bench_harness.nim` and test suites, not from `src/`; no `src/` migration.

### 2.2 Per-widget table

| Tier | Widget | `src/` counterpart | Differences found | Slice 39 migration action |
| :--- | :--- | :--- | :--- | :--- |
| A | `universal_rheology3d_nim` | `fluid/rheology.nim` | 281 of 285 widget declarations match `src/` by name. Widget defines `RheoVec3`/`RheoQuat`; `src/` uses `Vec3`/`Quat`. Several widget APIs take scalar components (`gx, gy, gz`) where `src/` takes vectors (`evalBoussinesqAccel`, `evalMarangoniStressTensor`, `accumInterfacialCssTensor`, `solveImplicitDarcyForchheimer`, `evalTripleLineYoungForce`). `symMat3FromPrincipal`: widget builds quaternion columns in `float64` via private `quatToColsF64` then casts to `T`; `src/` treats a near-zero quaternion (`q2 <= 1e-24`) as identity and uses `normalize(q)` + `toMat3(qn)` in `T`. Not bitwise interchangeable. | **Upgrade the `cg/` widget first** (`cartograph validate` + `cartograph checkin`) so `symMat3FromPrincipal` and scalar-vs-vector signatures match `src/`; then `src/` imports it through component converters. Do not replace in Slice 39 before a bitwise suite-hash comparison. |
| A | `universal_fp_state_hash_nim` | `determinism.nim` | Same FNV-1a constants and `-0.0` normalization. Names: `FpStateHasher`/`initFpStateHasher(seed = FnvOffsetBasis64)`/`updateFloat`/`updateFloats` vs `StateHasher`/`initStateHasher()` (no seed parameter)/`update`. Field `state` vs `h`. `src/` adds `update` overloads for `Vec3[T]` and `Quat[T]`. No nominal vector type in the scalar API. | **Direct import + thin wrapper:** `determinism.nim` keeps `StateHasher` name and the Vec3/Quat overloads, delegates scalar hashing to the widget (or aliases the type if field privacy allows). Keep `initStateHasher()` behavior equal to default seed. |
| A | `universal_union_find_nim` | `dynamics/islands.nim` | `UnionFind` fields identical. Widget uses `func`, `src/` `proc`. Widget `initUnionFind` clamps `max(0, n)`; `src/` passes `n` to `newSeq` directly (negative `n` differs). `connectedComponents`/`ComponentResult` (`componentOf`, `componentCount`) correspond to `buildIslands`/`IslandResult` (`islandOf`, `islandCount`); widget clamps `max(0, nodeCount)`, `src/` checks `bodyCount <= 0`. `src/` adds zero-alloc `buildIslandsInto`. | **Direct import + thin re-export wrapper** for `UnionFind`, `find`, `unite`, with `buildIslands` kept as a named wrapper over `connectedComponents` only if negative-count behavior is shown unused or preserved. Keep `buildIslandsInto` in `src/`. |
| A | `universal_graph_coloring_nim` | `dynamics/graph_color.nim` | Algorithm matches with renames: `colorEdges`→`colorConstraints`, `EdgeColorResult`→`GraphColorResult`, `priorityColorStart`→`staticColorStart`, `nodeMask`→`bodyMask`, `isSingleEnded`→`isStaticPair`. Widget `func`, `src/` `proc`. `src/` adds zero-alloc `colorConstraintsInto`. | **Direct import + thin wrapper** mapping `colorConstraints` to widget `colorEdges`. Keep `colorConstraintsInto` in `src/` (not in widget). |
| A | `universal_gen_arena_nim` | `dynamics/arena.nim` | Same FIFO slot recycling, generation bump (skip 0), and swap-remove bookkeeping. Widget `GenArena[T]` (unconstrained `T`) stores one `items: seq[T]`. `src/` `BodyArena[T: SomeFloat]` is SoA (`states`, `sims`, `metas`) and adds body defs, mass properties, sleep flags. Widget `denseIndex` and `src/` `denseIndex` both return -1 when not alive. | **Upgrade widget first** to a payload-free slot table (slot/free-queue/dense-map only) so the SoA arena can delegate bookkeeping; otherwise the widget cannot own three parallel arrays. Until then `src/` keeps its arena. |
| A | `universal_spatial_hash3d_nim` | `soft/spatial_hash.nim` | Near mirror (statement diff is small). Widget `Point3[T]`, `point3`, `distSq`; `src/` imports `math/vec3` and uses `Vec3[T]`, `lengthSq(points[j] - pi)`. `func` vs `proc`. Assert text `"cellSize must be > 0"` vs `"SpatialHash3D cellSize must be > 0"`. `openArray[Point3[T]]` vs `openArray[Vec3[T]]`. | **Import primitive + adapter:** wrapper converts point arrays (copy) or proves layout-compatible conversion; keep `src/` names. Needs hash comparison because the distance expression is written differently (`distSq` vs `lengthSq(a - b)`). |
| B | `universal_aabb3d_nim` | `math/aabb.nim` | Widget defines its own `Vec3`/`Mat3`. `transformed`: widget `(a; rot: Mat3[T]; translation: Vec3[T])`, `src/` `(a; t: Transform[T])` and uses `toMat3(t.rotation)`. Other ops equivalent modulo constructor style. | **Adapter wrapper:** convert `Transform` to widget `Mat3` + translation, convert result AABB back. |
| B | `universal_quat3d_nim` | `math/quat.nim` | Mostly equivalent. `quatFromAxisAngle` uses the same scaled max-abs normalization (widget inline; `src/` via `tryNormalize`). Widget private `isFiniteVal` via `classify`; `src/` adds public `isFinite(q)`. `epsilon(T)` vs `eps[T]()`. | **Adapter wrapper** for value types; keep `src/` `isFinite(q)`. |
| B | `universal_inertia3d_nim` | `math/inertia.nim` | Widget carries private Vec3/Mat3/Quat/`Transform3D` math. Shared: `MassProperties`, `SymEigen3`, box/capsule/sphere/diagonal inertia, `combineMassProperties`, `inertiaWorld`, `symEigen3x3`, `polyhedralMassProperties`. `src/` adds `inertiaWorldInv` and `{.gcsafe.}` on shared funcs. `combineMassProperties` takes `Transform3D` in widget vs `Transform` in `src/`. | **Adapter wrapper**; keep `inertiaWorldInv` in `src/`. Check `gcsafe` callers still compile. |
| B | `universal_symplectic_integrators_nim` | `integrators.nim` | Widget `State3D` fields `pos`, `vel`, `AccelProc`; `src/` `ParticleState` fields `x`, `v`, `AccelFn`. Same four steppers (symplectic Euler, Verlet, Yoshida4, RK4), `dt` vs `h`. Field-name mismatch blocks a pure type alias. | **Adapter wrapper** copying `ParticleState` to/from widget `State3D` around each step, keeping `src/` names. |
| B | `universal_rigid_rotation_nim` | `rotation_dynamics.nim` | Mostly equivalent renames (`dt` vs `h`). `gyroImplicitEulerBody`: widget solves with private `solve3x3`, returning zero only when `det == 0`; `src/` uses `inverse(J)`, which returns zero when `abs(det) <= eps[T]()^2` or `det` is non-finite, and multiplies by the transposed adjugate inverse. Near-singular and non-finite cases can differ. | **Upgrade widget first** to the `src/` singular/non-finite rule, or import only the non-gyro routines and keep `gyroImplicitEulerBody` in `src/`. Do not swap blindly. |
| B | `universal_snh_xpbd_nim` | `soft/constraints.nim` | `solveSnhCoupled` vs `solveStableNeoHookeanCoupled`; `TetElement` vs `TetRest` have identical fields (`v`, `dmInv`, `restVol`, `alphaD`, `alphaH`). Widget `Mat3` fields `c0, c1, c2` vs `src/` `cols`/`col()`. Same thermal scaling, 2x2 solve, and thresholds; finiteness test `classify(...) in {fcNan, fcInf, fcNegInf}` vs `not isFinite(...)`. `src/` solver is `{.inline.}`. Widget also has Kuhn box mesh builder, `initTetElement`, `evalSnhRefEnergy`, `computeSnhStrainSummary`. | **Adapter wrapper** converting tet + position arrays (copy in/out) ; keep `src/` name. Bitwise check required because finiteness predicates can differ for edge values. |
| B | `universal_cloth_bending_nim` | `soft/constraints.nim` (+ `soft/mesh.nim`) | `BendHinge[T]` fields identical to `HingeConstraint[T]` (`p0..p3`, `restAngle`, `compliance`, `isoK`, `isoScale`, `isoValid`). Dihedral/isometric solvers differ by `func` vs `proc` and classify vs `isFinite`. `src/nim_physics/soft/mesh.nim` has its own `computeIsometricQ`. | **Adapter wrapper** for the two solvers; decide separately whether `mesh.nim` `computeIsometricQ` can call the widget. |
| B | `universal_gjk_epa3d_nim` | `collision/gjk_epa.nim` | Core declarations match (`gjkClosestPoints`, `epaPenetration`, simplex helpers). Differences are `eps(T)` vs `eps[T]()`, tuple returns vs `result.` field assignment, and private `barycentric64` vs `barycentricOnTriangle64`. `src/` adds `gjkEpaConvexMargin` and `gjkClosestShapes` over `ConvexShape`/`Transform`; `gjkClosestShapes` duplicates the GJK loop. Support callbacks use the nominal `Vec3`. | **Import primitive + keep engine wrappers:** adapter wraps support procs; `gjkEpaConvexMargin` stays in `src/` and calls the widget core; `gjkClosestShapes` can call widget `gjkClosestPoints` through the adapter instead of keeping its own loop. |
| B | `universal_heightfield3d_nim` | `collision/heightfield.nim` | Widget duplicates AABB, `HfRayHit` (=`TriRayHit`), Woop ray-triangle, edge activity. `src/` reuses `woopRayTriangle` and `isEdgeActiveAgainstNeighbor` from `static_bvh` and `Aabb`. `queryAabbCells` takes `Aabb3D` vs `Aabb`. `HeightField` fields identical except `bounds` type name. `src/` adds `toStaticTriMesh`. | **Adapter wrapper**; keep `toStaticTriMesh` in `src/`. |
| B | `universal_static_bvh3d_nim` | `collision/static_bvh.nim` | `StaticBvhNode` fields identical (`bmin`, `bmax`, `leftOrFirst`, `count`). Algorithm equivalent; `func` vs `proc` on builders. `Aabb3D` vs `Aabb` in `queryAabbInto`. `src/` has no extra public API beyond the widget's. | **Adapter wrapper** around build/query/raycast, converting mesh arrays if nominal types prevent sharing `StaticTriMesh`. |
| B | `universal_rotational_ccd3d_nim` | `collision/rotational_ccd.nim` | Widget embeds `Transform`, `Aabb`, `ShapeKind`, `ConvexShape`, `GjkSimplexVertex`, `GjkResult`. `src/` imports `shapes` and `gjk_epa`. `toiQApca` generic over `SA, SB` in both. Overlap-at-iteration behavior matched in inspection. `src/` uses `inverse(xf.rotation)` where the widget uses `conj`. | **Adapter wrapper** converting shapes/transforms; verify `inverse` vs `conj` only differs for non-unit quaternions before replacing. |
| C | `universal_dynamic_bvh3d_nim` | `collision/broadphase.nim` | Widget `DynamicBvh3D`, `OverlapPair`, node field `itemId`; `src/` `DynamicBvh`, `BodyPair`, node field `userId`. Tree fields otherwise identical. `BvhNode` is not exported in either. Widget `queryPairs` ends with `outPairs.sort()` using lexicographic `<` on `(a, b)`; `src/` uses `sortBodyPairsRadix` (key `a shl 32 or b`) and adds scratch overloads, `queryLeafRange`, and node accessors (`rootNode`, `nodeBounds`, `nodeUserId`, ...). `src/` also has `RaycastHit`. | **Upgrade widget first** to export node accessors (src accessors read private fields, so a type alias cannot implement them) — or keep `src/` broadphase and import the widget only if accessors are added. Pair sort order matches for non-negative ids, but radix vs `sort()` allocation differs. |
| C | `universal_featherstone_aba_nim` | `dynamics/articulation.nim` + `dynamics/spatial.nim` | Widget `AbaTree`/`AbaLinkDef` vs `src/` `Articulation`/`ArtLinkDef`. `src/` adds `ArtHandle`, `alive`, `ArtLimitConfig`, collider fields, impulse/limit/hash APIs. Spatial algebra in widget (`FVec3`/`FMat3`/`FQuat`, `abaEps`) vs `src/nim_physics/dynamics/spatial.nim` (`Vec3`/`Mat3`, `eps`): normalized comparison of the spatial-algebra section matched except formatting and `identityMat3` vs `identity3`. | **Import primitive + keep engine logic:** route `spatial.nim` algebra through widget spatial ops via `FVec3` converters, keep `Articulation` and its extra APIs in `src/`. Not a drop-in for `articulation.nim`. |
| D | `universal_pbf_fluid3d_nim` | `fluid/pbf_solver.nim` (+ `rheology.nim`) | Widget `PbfFluidSystem[T]` is an earlier subset: no `interfacialTensionMatrix`, thermal, wetting, species, cavitation, soot, or bin fields that `src/` has. Positions are `seq[PbfVec3[T]]`. Several `src/` APIs add `pool: ptr ForkJoinPool` (`applyRheologyImplicitPcg`, `applyMacklinGranularFriction`, `reserveFluidScratch` adds `maxDynB`). Per-proc normalized body comparison of 136 widget procs: 41 identical, 1 near (>=0.90), 35 different, 59 with no same-name `src/` proc (many are `Pbf`-prefixed names of `src/` routines). Token multiset overlap 0.91, sequence match 0.22. | **Do not replace `pbf_solver.nim`.** Import only individually matched primitives after a bitwise check; keep solver orchestration, parallelism, and later-slice state in `src/`. Full dedup needs a widget upgrade to the current solver API, which is larger than Slice 39. |
| D | `universal_fluid_coupling3d_nim` | `fluid/fluid_coupling.nim` + `fluid/multiphysics_world.nim` (+ `fluid_multiphysics.nim`) | Widget is a helper collection (barycentric Akinci deformable surface binding, reaction reduction, thermal/radiative/Darcy/acoustic helpers) with `Fc`-prefixed names and `FcVec3`. `buildDeformableSurfaceBinding` takes raw vertices/triangles; `src/` `fluid_multiphysics.buildSoftFluidBinding` takes `SoftBody[T]` and `PbfFluidSystem[T]`. Names such as `DeformableSurfaceBinding`, `computeSharedVertexInvMass`, `applyCanonicalBarycentricReactions` do not occur in `src/`. Token overlap vs `fluid_coupling.nim` 0.21. | **Import primitive + keep engine logic**, only for helpers whose bodies are shown equivalent by a later differential test. No wholesale replacement in Slice 39. |

### 2.3 Migration counts (21 shadow widgets)

- Direct import + thin wrapper: 3 — fp_state_hash, union_find, graph_coloring.
- Import primitive + adapter / keep higher-level `src/` logic: 13 — spatial_hash3d, aabb3d, quat3d, inertia3d, symplectic_integrators, snh_xpbd, cloth_bending, gjk_epa3d, heightfield3d, static_bvh3d, rotational_ccd3d, featherstone_aba, fluid_coupling3d.
- Upgrade the `cg/` widget first (`cartograph validate` + `cartograph checkin`) before `src/` can import it as the implementation: 4 — rheology3d, gen_arena, rigid_rotation, dynamic_bvh3d.
- pbf_fluid3d: no replacement in Slice 39; selective primitive import only after equivalence checks (counted in the "do not replace wholesale" group with fluid_coupling3d).

Counts are planning classifications from static diffs, not verified replacements.

### 2.4 Zero-duplication verification gate (for Slice 39 / later slices)

Add a script (not added in this research slot) that fails unless all hold:

1. Every directory `cg/universal_*_nim` is referenced by at least one `import`/`from` in `src/`, except `universal_bench_stats_nim`, which must be referenced from `tests/` or `benchmarks/`.
2. No `src/` file defines a type or routine whose body is the shadow implementation once the widget is imported: for each migrated widget, the corresponding `src/` module must contain the widget import and must not re-declare the migrated routine bodies. Until a tier is migrated, the gate reports it as outstanding rather than passing.
3. No checked-in duplicate of widget sources under `src/` (the `src/cg` symlink, if adopted, must be a symlink, mode `120000`, not a directory of copied files).
4. Existing suite hashes stay bitwise equal to the Slice 38 baseline (`0x91004a3081493497` f64 / `0xa39941b40da629c2` f32) after each widget migration, plus `nimble install` + external `import nim_physics` for local and git-URL installs and `nimble develop`.

---

## 3. Cartograph search / reuse audit (read-only)

- Searched `.cartograph/library/` and `.cartograph/departments/` (symlinks to the local Cartograph library). Library contains `universal/` (36 widgets), `modeling/` (cutlist-nest, lumber-sizing, rounded-rect-clearance, router-corner-jig; Python/OpenSCAD), and `modeling-sendcutsend-dfm-python`. Departments contains only `woodworking` (the same modeling widgets).
- No Nim packaging or tooling widget was found.
- All 36 library widgets have the same `widget.json` version as `cg/` and byte-identical `src/*.nim` (`cmp`: identical=36, different=0; versions same=36). No newer widget version is available to import instead of the vendored copy.
- Nothing in `.cartograph/library/` was edited. No Cartograph deployment, release, or merge was changed. No widget was validated or checked in.

---

## 4. Open items for Cycle 154 (Slot 2 — pre-flight spec freeze)

1. Finish the `v_link` `nimble test` run and record suite count, `[OK]`/`[FAILED]`, and suite hashes.
2. Decide the packaging design: tracked `src/cg -> ../cg` + `installDirs`/`installFiles` (works for local install, git-URL install, and `nimble develop`, leaves the tree clean) versus hook staging (leaves `src/cg` after local install; git-URL before-hook execution was inconsistent in this session).
3. Resolve the Windows `core.symlinks=false` behavior of the directory symlink before freezing.
4. Explain or re-test the git-URL `before install` skips if hooks remain in the design.
5. Optional: probe a second package that also installs top-level `cg/` for namespace collision.
6. Freeze which Tier A wrappers land in Slice 39 versus later hardening slices; require bitwise suite hashes before deleting any `src/` implementation.
7. Specify the zero-duplication gate script from section 2.4.
