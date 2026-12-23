# 153 — Build Slice 39 Research Part A: Nimble Packaging Architecture & Cartograph Shadow-Copy Audit (Cycle 152, Slot 0)

**Date:** 2026-12-23  
**Cycle:** 152 (Slot 0 — Hardening & Usability Track, Build Slice 39)  
**Target Backlog Item:** #1 — Fix `nimble install` packaging & Cartograph shadow copies

---

## 1. Problem Statement & Live Reproduction

Running `nimble install` into a clean `NIMBLE_DIR` and compiling an external consumer (`import nim_physics`) currently fails on Nimble v0.28.1 / Nim 2.x:

```text
/tmp/nimble_probe_152_.../nimble/pkgs2/nim_physics-0.1.0-.../nim_physics/math/morton3d.nim(4, 46)
Error: cannot open file: ../../../cg/universal_morton3d_nim/src/morton3d_lib
```

### Root Causes (2 Coupled Structural Bugs)
1. **`srcDir = "src"` omits `cg/`:** Nimble copies only files inside `src/` into `<nimbleDir>/pkgs2/nim_physics-0.1.0-<hash>/`. Because Cartograph installs widgets into repo-root `cg/`, none of the 36 widgets in `cg/` are packaged.
2. **Relative-depth mismatch after `src/` stripping:** Inside the repo, `src/nim_physics/<subpkg>/<file>.nim` is **3 levels** below repo root (`../../../cg/...`). After `nimble install`, `src/` is stripped so `<PKGPATH>/nim_physics/<subpkg>/<file>.nim` is only **2 levels** below `<PKGPATH>`. Any `../../../cg/...` import escapes `<PKGPATH>` into `<nimbleDir>/pkgs2/cg/` even if `cg/` were copied into `<PKGPATH>`.

---

## 2. Empirical Nimble v0.28.1 Packaging Probes (Live in `/tmp`)

We ran isolated `/tmp` packaging experiments on the box's Nimble v0.28.1 + Nim 2.x toolchain without modifying the repo:

| Probe | Mechanism Tested | Result | Finding / Trap Caught |
| :--- | :--- | :--- | :--- |
| **Probe 1** | Relative symlink `src/demo/_cg/mylib.nim -> ../../../../cg/w/src/mylib.nim` | **FAIL** | Nimble v0.28.1 **silently skips symlinks** during `nimble install` (neither the symlink nor target file is installed). Symlinks are also non-portable on Windows (`core.symlinks = false`). |
| **Probe 2a** | Directory named `_cg` (`import ./demo/_cg/mylib`) | **FAIL** | Nim rejects leading underscores in module/directory path components: `Error: invalid token: _ (\95)`. Must start with an ASCII letter (e.g. `cg`). |
| **Probe 2b** | `nim.cfg` (`--path:"src"`, `--path:"."`) + `import cg/<widget>/src/<lib>` + `before install:` staging only `cg/*/src/*.nim` into `src/cg/*/src/*.nim` | **PASS** | **All 3 flows passed:** (1) in-repo `nim c` with zero copies in `src/`, (2) local `nimble install` + external consumer `nimble c -r` (`external=142`), (3) remote git-URL `nimble install file:///tmp/repo` (simulating `nimble install https://github.com/benteigland11/nim-physics`) + external consumer `nimble c -r` (`external=142`). |
| **Probe 2c** | `after install:` cleanup (`rmDir("src/cg")`) | **NEEDS DIAGNOSIS** | `src/cg` remained in `$TMP/repo/src/` after local `nimble install`. Slot 1 must inspect `getCurrentDir()` inside `after install:` and verify clean worktree teardown (plus add `/src/cg/` to `.gitignore` as defense-in-depth). |

### Recommended Packaging Architecture (Candidate for Slot 1 Verification)
1. **Unified import path:** Replace all 18 `import ../../../cg/<w>/src/<lib>` lines in `src/` (and `../cg/...` in `tests/` & `benchmarks/`) with search-path-relative `import cg/<w>/src/<lib>`.
2. **Repo-root `nim.cfg`:** Add `--path:"src"` and `--path:"."` so in-repo `nim c`, `nimble test`, and `nimble bench` resolve `cg/...` directly from repo-root `cg/` with **zero duplicate files in git**.
3. **`nim_physics.nimble` `before install:` / `after install:`:** Stage **only** `cg/*/src/*.nim` (skipping `tests/`, `examples/`, `widget.json`, and any `build/` artifacts) into `src/cg/*/src/*.nim` before Nimble copies `src/`, and remove `src/cg` afterward. Add `/src/cg/` to `.gitignore`.
4. **Slot 1 Open Packaging Checks:**
   - Diagnose why `after install:` left `src/cg` in Probe 2c (`getCurrentDir()` vs `rmDir` behavior in Nimble v0.28.1).
   - Verify `nimble develop` (editable install) behavior when an external project points at `<repo>/src`.
   - Verify whether `src/nim_physics/cg` (namespaced under `nim_physics`) or `src/cg` is better to avoid cross-package `cg/` collisions if a consumer installs multiple Cartograph-built Nim packages.

---

## 3. Complete 36-Widget Cartograph Shadow-Copy Audit

Audited all **36** installed widgets in `cg/` against all **61** files in `src/`, plus `tests/` and `benchmarks/`:

- **14 widgets already imported by `src/`** (Tier 0 — only need `../../../cg/...` -> `cg/...` path migration):
  `universal_acoustic_probe3d_nim` (427L), `universal_contact_manifold3d_nim` (407L), `universal_fork_join_pool_nim` (406L), `universal_hypergraph_coloring_nim` (238L), `universal_morton3d_nim` (98L), `universal_onb3d_nim` (47L), `universal_radix_sort64_nim` (122L), `universal_reverb_enclosure3d_nim` (396L), `universal_simd4_nim` (220L), `universal_spectral_psd_nim` (287L), `universal_swing_twist3d_nim` (200L), `universal_thin_shell_ccd_nim` (475L), `universal_vibro_panel3d_nim` (494L), `universal_view_factor3d_nim` (1,309L).
- **1 widget used by `tests/` & `benchmarks/` only** (Tier 0b — not a shadow copy of `src/`):
  `universal_bench_stats_nim` (175L) — imported in `benchmarks/bench_harness.nim` and 6 test suites.
- **21 unimported shadow widgets in `cg/`** (totaling **17,857 lines** of parallel code alongside `src/`), classified into 4 refactoring tiers:

### Tier A — Direct Zero-Adapter / Near-Zero-Adapter Re-export (6 widgets, ~5,568 cg lines)
No nominal `Vec3[T]` conflict (pure scalar, index, or identical 3-float layout):
1. `universal_rheology3d_nim` (5,122L) vs `src/nim_physics/fluid/rheology.nim` (5,417L) — **highest-leverage single win (~5,100 shadow lines)**. Identical header & pure scalar/tuple math; Slot 1 will diff the ~295-line delta.
2. `universal_fp_state_hash_nim` (43L) vs `src/nim_physics/determinism.nim` (56L) — `StateHasher` can directly wrap/alias `FpStateHasher`.
3. `universal_union_find_nim` (70L) vs `src/nim_physics/dynamics/islands.nim` (132L) — `UnionFind`, `initUnionFind`, `find`, `unite` directly imported.
4. `universal_graph_coloring_nim` (74L) vs `src/nim_physics/dynamics/graph_color.nim` (150L) — `colorEdges` directly imported.
5. `universal_gen_arena_nim` (95L) vs `src/nim_physics/dynamics/arena.nim` (329L) — audit whether `BodyArena` (SoA) can delegate handle/slot generation bookkeeping to `GenHandle` / `GenArena`.
6. `universal_spatial_hash3d_nim` (164L) vs `src/nim_physics/soft/spatial_hash.nim` (164L) — exact 164L mirror; only `Point3[T]` vs `Vec3[T]` nominal name differs.

### Tier B — Pure-Math 3D Primitives with Nominal `Vec3[T]`/`Quat[T]` Duplication (11 widgets, ~3,816 cg lines)
Cartograph's portability rule forbids widgets from importing other widgets, so each 3D widget defines its own `Vec3[T]`/`Quat[T]`. Existing `src/` modules (`tri_narrowphase.nim`, `joints.nim`, `thin_shell_ccd.nim`, `simd4.nim`) already demonstrate the zero-cost pattern: `from cg/... as w import nil` + inline 3-float value converters (scalarized away under `-d:release`).
- `universal_aabb3d_nim` (102L -> `math/aabb.nim` 78L)
- `universal_quat3d_nim` (216L -> `math/quat.nim` 212L)
- `universal_inertia3d_nim` (411L -> `math/inertia.nim` 343L)
- `universal_symplectic_integrators_nim` (91L -> `integrators.nim` 82L)
- `universal_rigid_rotation_nim` (224L -> `rotation_dynamics.nim` 185L)
- `universal_snh_xpbd_nim` (283L -> `soft/constraints.nim` 285L)
- `universal_cloth_bending_nim` (181L -> `soft/constraints.nim` 285L)
- `universal_gjk_epa3d_nim` (607L -> `collision/gjk_epa.nim` 820L)
- `universal_heightfield3d_nim` (356L -> `collision/heightfield.nim` 348L)
- `universal_static_bvh3d_nim` (527L -> `collision/static_bvh.nim` 592L)
- `universal_rotational_ccd3d_nim` (718L -> `collision/rotational_ccd.nim` 624L)

### Tier C — Stateful Engine-Coupled Containers (2 widgets, ~1,529 cg lines)
- `universal_dynamic_bvh3d_nim` (452L -> `collision/broadphase.nim` 472L)
- `universal_featherstone_aba_nim` (1,077L -> `dynamics/articulation.nim` 1,453L)

### Tier D — Monolithic Fluid Solver Mirrors (2 widgets, ~6,943 cg lines)
- `universal_pbf_fluid3d_nim` (4,718L -> `fluid/pbf_solver.nim` 9,284L)
- `universal_fluid_coupling3d_nim` (2,225L -> `fluid/fluid_coupling.nim` 796L + `multiphysics_world.nim` 8,885L)

---

## 4. Cartograph Registry & Department Check
- `.cartograph/departments` and `.cartograph/library` are linked and verified (`ls -la .cartograph`).
- No department exists for `physics` yet; all 36 widgets live under `.cartograph/library/universal/`.
- No new widgets created in Cycle 152 (Slot 0 is audit & architecture).

---

## 5. Next Steps (Cycle 153, Slot 1)
1. Resolve the 3 open packaging questions (`after install` cleanup cwd, `nimble develop` editable installs, and `nim_physics/cg` vs `cg` namespacing).
2. Diff Tier A (`rheology.nim` vs `rheology3d_lib.nim`, `determinism.nim`, `islands.nim`, `graph_color.nim`, `arena.nim`, `spatial_hash.nim`) and Tier B/C/D widgets against `src/` to produce an exact, zero-regression, bitwise-hash-preserving deduplication plan for Slice 39.
