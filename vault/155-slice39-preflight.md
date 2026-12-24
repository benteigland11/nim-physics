# 155 — Build Slice 39 Pre-Flight Spec Freeze: Nimble Packaging & Cartograph Zero-Duplication Gate (Cycle 154, Slot 2)

**Date:** 2026-12-23
**Cycle:** 154 (Slot 2 — Pre-flight spec freeze for Build Slice 39)
**Target Backlog Item:** #1 — Fix `nimble install` packaging & Cartograph shadow copies
**Predecessors:** Note 153 (Cycle 152, Slot 0), Note 154 (Cycle 153, Slot 1)

All pre-flight verification probes ran in isolated clones under `/tmp/np154/` against HEAD `0ae30b2` (Nimble v0.28.1, Nim 2.4.4). Repo `src/`, `tests/`, `nim_physics.nimble`, and `.cartograph/library/` were not modified. `/tmp/np154/` was deleted before this commit.

---

## 1. Open Items Resolved from Note 154

| # | Open Item (Note 154 §4) | Probe / Verification | Result |
| :--- | :--- | :--- | :--- |
| 1 | Finish `v_link` full test suite | Ran all 39 `tests/test_*.nim` suites on `v_link` + the 3 Tier A wrappers (`-d:release --path:src`) + `nimble bench_allocs` | **PASS:** **39/39 suites PASS, 594 `[OK]`, 0 `[FAILED]`**. Slice 38 hashes bit-exact (`0x91004a3081493497` f64 / `0xa39941b40da629c2` f32; `allocs=(vib:0B,pbeS:0B,pbeT4:0B)`). `nimble bench_allocs` exit 0 (`--validate-hashes`, `0.00` steady-state allocs). |
| 2 | Decide packaging design | Compared `v_link` vs hook staging across local install, git-URL install, and `nimble develop` with real `PhysicsWorld[float64].step()` consumer | **FROZEN: `v_link`** (tracked `src/cg -> ../cg` symlink + `installDirs`/`installFiles` + `config.nims` paths, **no install hooks**). All 3 modes exit 0, print `WORLD_STEP_OK y=0.4997238997711995 morton=53`, and leave `git status` clean (`0` dirty files). |
| 3 | Windows `core.symlinks=false` caveat | **Probe W1:** Replaced `src/cg` symlink with 5-byte plain text file `../cg` (exact git behavior when `core.symlinks=false`) | **In-repo `nim c src/nim_physics.nim`: PASS (exit 0)** via `config.nims` `switch("path", ".")`. **`nimble install -y`: PASS (exit 0)** — Nimble prompts once (`Missing directory .../src/cg. Continue? -> [forced yes]`), falls back to package-root `cg/`, installs all 36 widget dirs (108 `.nim` files), and external consumer runs (`WORLD_STEP_OK`). Only caveat: `nimble develop` on Windows needs `git config core.symlinks true` or `--path:<repo>`. |
| 4 | Git-URL `before install` skips | Dropped install hooks completely | **Eliminated.** No `before install` or `after install` hooks in `nim_physics.nimble`. |
| 5 | Multi-package top-level `cg/` collision | **Probe N1:** Installed a second package `otherlib` shipping `cg/other_widget_nim/src/other_lib.nim` alongside `nim_physics`; built consumer requiring both | **PASS (exit 0):** `MULTI_CG_OK morton=53 other=777`. Distinct widget directory names under `cg/` coexist cleanly on Nim's search path. |
| 6 | Freeze Slice 39 Tier A/B scope | Live-prototyped and full-suite verified the 3 Tier A direct-import wrappers | **FROZEN:** 14 Tier 0 path rewrites (18 lines) + **3 Tier A direct-import wrappers** (`determinism.nim`, `islands.nim`, `graph_color.nim`) land in Slice 39. Remaining 18 shadow widgets stay explicitly tracked in the coverage ledger for follow-up hardening slices. |
| 7 | Specify zero-duplication & packaging gate | Designed 5-gate automated test suite + `nimble verify_pkg` task | **FROZEN** in §4 below. |

---

## 2. Frozen Packaging Specification (Build Slice 39)

1. **Unified `src/` widget imports:** Rewrite all 18 `../../../cg/universal_<w>_nim/src/<lib>` imports across `src/nim_physics/` to `cg/universal_<w>_nim/src/<lib>`. (Leave `tests/` and `benchmarks/` `../cg/...` imports unchanged or optionally normalize; they already work under both `--path:src` and `--path:.`.)
2. **Root `config.nims`:** Append:
   ```nim
   switch("path", "src")
   switch("path", ".")
   ```
3. **Tracked directory symlink:** Commit `src/cg -> ../cg` (git mode `120000`). Never commit copied `.nim` files inside `src/cg`.
4. **`nim_physics.nimble`:**
   - Add directly below `srcDir = "src"`:
     ```nim
     installDirs   = @["nim_physics", "cg"]
     installFiles  = @["nim_physics.nim"]
     ```
   - Add **no** `before install` / `after install` hooks.
   - Add task `verify_pkg` (runs clean temp `NIMBLE_DIR` local install, git-URL install, `nimble develop`, and external `import nim_physics` consumer with `PhysicsWorld[float64].step()`).
5. **Documentation note:** Record the Windows `nimble develop` symlink note (`git config core.symlinks true` or `--path:<repo>`) in `vault/ARCHITECTURE.md` (and `README.md` when Slice 41 updates README).

---

## 3. Frozen Tier A Deduplication Specification (Build Slice 39)

All 3 wrappers below were live-compiled and verified across all **39/39 test suites (594 `[OK]`, 0 `[FAILED]`)** and `nimble bench_allocs` (`0.00` steady-state allocs, Slice 38 hashes bit-exact):

| # | `src/` Module | Cartograph Widget Imported | Exact Wrapper Contract |
| :--- | :--- | :--- | :--- |
| 1 | `src/nim_physics/determinism.nim` | `cg/universal_fp_state_hash_nim/src/fp_state_hash_lib` | `export FnvOffsetBasis64, FnvPrime64, updateUint64, finish`; `type StateHasher* = FpStateHasher`; `initStateHasher*()` -> `initFpStateHasher()`; `update*[T: SomeFloat]` -> `updateFloat`; keep `Vec3[T]` and `Quat[T]` overloads. Delete shadowed `mixBytes` and scalar hashing body. |
| 2 | `src/nim_physics/dynamics/islands.nim` | `cg/universal_union_find_nim/src/union_find_lib` | `export UnionFind, initUnionFind, find, unite`; `buildIslands` delegates to `connectedComponents(bodyCount, edges)` and moves `componentOf`/`componentCount`/`members` into `IslandResult`. Keep zero-alloc `buildIslandsInto` in `src/`. Delete shadowed `UnionFind` type and `initUnionFind`/`find`/`unite`/`buildIslands` bodies. |
| 3 | `src/nim_physics/dynamics/graph_color.nim` | `cg/universal_graph_coloring_nim/src/graph_coloring_lib` | `type GraphColorResult* = EdgeColorResult`; `colorConstraints` delegates directly to `colorEdges(bodyCount, edges, numColors, staticColorStart)`. Keep zero-alloc `colorConstraintsInto` in `src/`. Delete shadowed `colorConstraints` body. |

**Active widget coverage after Slice 39:**
- **17 / 35** non-bench widgets live-imported by `src/` (14 Tier 0 + 3 Tier A).
- **1 / 1** benchmark widget (`universal_bench_stats_nim`) live-imported by `benchmarks/` & `tests/`.
- **18 / 36** total widgets live-imported; **18** deferred shadow widgets tracked in `vault/OPEN_QUESTIONS.md` and the Gate 4 ledger for follow-up hardening slices.

---

## 4. Frozen Verification & Adversarial Test Plan (Build Slice 39)

Add `tests/test_slice39_packaging_and_dedup.nim` (runs inside `nimble test`) + `nimble verify_pkg` task:

1. **Gate 1 — Import Path Hygiene:** Scan every `src/**/*.nim` file and assert `0` occurrences of `../cg/`.
2. **Gate 2 — Symlink & Zero Checked-In Copy Check:** Assert `src/cg` exists as a symlink (`pcLinkToDir`) targeting `../cg` (no copied widget source files under `src/cg`).
3. **Gate 3 — Tier A Zero-Duplication & Adversarial Sweeps:**
   - Static check: `determinism.nim`, `islands.nim`, and `graph_color.nim` each import their `cg/universal_*_nim/src/*_lib` module and do not re-declare shadowed bodies (`func mixBytes`, `UnionFind* = object`, `var bodyMask = newSeq[uint64]` inside `colorConstraints`).
   - Adversarial sweep on `StateHasher` (f32 & f64): `-0.0 == +0.0` bit-identity, subnormals, `Inf`/`-Inf`, repeated-sequence determinism, `Vec3`/`Quat` overload parity vs scalar calls.
   - Adversarial sweep on `UnionFind` & `buildIslands`: `bodyCount` in `[0, 1, 2, 16, 128, 512]`, random edge permutations (assert canonical island IDs are 100% order-independent), out-of-range/negative endpoints, star/chain/complete/disconnected graphs, parity with `buildIslandsInto`.
   - Adversarial sweep on `colorConstraints`: `numColors` in `[2, 4, 8, 24, 64]`, `staticColorStart` edge values, 100-edge star forcing overflow bucket, static-only / dynamic-static / mixed graphs, conflict-free invariant on all non-overflow colors, parity with `colorConstraintsInto`.
   - **End-to-end `PhysicsWorld[T].step()` test (f32 & f64):** Multi-body stack + static floor stepped 60 frames through `w.step(dt)`, exercising `buildIslandsInto`, `colorConstraintsInto`, and `StateHasher` across repeated runs (bitwise hash equality + bounded resting height).
4. **Gate 4 — Cartograph Widget Coverage Ledger:** Enumerate all 36 `cg/universal_*_nim` directories, assert all 17 active `src/` widgets + `universal_bench_stats_nim` are imported, and report the exact 18 deferred shadow widgets (fails immediately if any active widget regresses).
5. **Gate 5 — Clean `nimble install` + External `import nim_physics` End-to-End Check** (in `nimble verify_pkg` and optionally gated in `test_slice39_packaging_and_dedup.nim` via temp dir cleanup):
   - Clean temp `NIMBLE_DIR` for (a) local `nimble install -y`, (b) git-URL `nimble install -y file://<repo>`, and (c) `nimble develop -a:<repo> -y`.
   - Build & run external consumer calling `import nim_physics`, `initWorld[float64]()`, 60× `w.step(1.0/60.0)`, `encodeMorton3D`, `initStateHasher`, `buildIslands`, `colorConstraints`.
   - Assert `git status --porcelain` is unchanged (no staged leftovers) and remove all temp directories.
6. **Regression & Hash Gate:** Run `nimble test` (all 40 suites including `test_slice39_packaging_and_dedup.nim`), confirm Slice 38 bitwise hashes unchanged (`0x91004a3081493497` f64 / `0xa39941b40da629c2` f32), and confirm `nimble bench_allocs` stays at `0.00` steady-state allocations.

---

## 5. Cartograph Audit (Cycle 154)

- Checked `.cartograph/departments/` (`woodworking` only) and `.cartograph/library/` (36 `universal/` Nim widgets, all version- and byte-identical to `cg/`).
- No new widgets extracted or checked in during this Slot 2 research/spec wake; Slice 39 activates live reuse of 3 previously-shadowed Cartograph widgets (`universal_fp_state_hash_nim`, `universal_union_find_nim`, `universal_graph_coloring_nim`) in addition to fixing packaging for all 14 Tier 0 widgets.
- Nothing in `.cartograph/library/` was edited; no Cartograph deployment, release, or merge was touched.
