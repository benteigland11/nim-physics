# 156 — Build Slice 39 Results: Nimble Packaging & Cartograph Zero-Duplication Gate (Cycle 155, Slot 3)

**Date:** 2026-12-24 (UTC) / 2026-12-23 (UTC-6)
**Cycle:** 155 (Slot 3 — Build Slice 39, Odd Hardening / Usability Track)
**Frozen Spec:** Note 155 (`vault/155-slice39-preflight.md`)
**Backlog Item:** #1 — Fix `nimble install` packaging & Cartograph shadow copies (**COMPLETED** for `v_link` packaging + Tier A dedup + automated 5-gate ledger; 18 deferred shadow widgets tracked for follow-up hardening slices)

---

## 1. Deliverables Landed

1. **Frozen `v_link` Nimble Packaging Design:**
   - Rewrote all **18** relative `../../../cg/universal_<w>_nim/src/<lib>` imports across **16** files under `src/nim_physics/` to `cg/universal_<w>_nim/src/<lib>`.
   - Updated `config.nims` with `switch("path", "src")` and `switch("path", ".")`.
   - Created and tracked directory symlink `src/cg -> ../cg` (git mode `120000`, zero copied widget sources under `src/`).
   - Updated `nim_physics.nimble` with `installDirs = @["nim_physics", "cg"]`, `installFiles = @["nim_physics.nim"]`, and `task verify_pkg` (zero `before install` / `after install` hooks).
2. **Tier A Cartograph Zero-Duplication Wrappers (3 live-imported widgets):**
   - `src/nim_physics/determinism.nim` -> imports `cg/universal_fp_state_hash_nim/src/fp_state_hash_lib` (`StateHasher* = FpStateHasher`, `export FnvOffsetBasis64, FnvPrime64, updateUint64, finish`, `initStateHasher`, `update` overloads for scalars, `Vec3[T]`, and `Quat[T]`; removed shadowed `mixBytes` and scalar hashing body).
   - `src/nim_physics/dynamics/islands.nim` -> imports `cg/universal_union_find_nim/src/union_find_lib` (`export UnionFind, initUnionFind, find, unite`, `buildIslands` delegates to `connectedComponents`; kept zero-alloc `buildIslandsInto` in `src/`; removed shadowed `UnionFind` type and bodies).
   - `src/nim_physics/dynamics/graph_color.nim` -> imports `cg/universal_graph_coloring_nim/src/graph_coloring_lib` (`GraphColorResult* = EdgeColorResult`, `colorConstraints` delegates to `colorEdges`; kept zero-alloc `colorConstraintsInto` in `src/`; removed shadowed `colorConstraints` body).
3. **Automated 5-Gate Verification Suite & `nimble verify_pkg` Task:**
   - Added `tests/test_slice39_packaging_and_dedup.nim` covering Gates 1–4:
     - Gate 1: zero `../cg/` imports anywhere in `src/**/*.nim`.
     - Gate 2: `src/cg` is a directory symlink (`pcLinkToDir`) targeting `../cg`, plus `nim_physics.nimble` and `config.nims` manifest checks.
     - Gate 3: static zero-duplication checks + adversarial sweeps on `StateHasher` (f32/f64 signed zero, subnormals, Inf, Vec3/Quat parity), `UnionFind`/`buildIslands` (sizes 0..512, random edge permutations, out-of-range endpoints, complete/disconnected graphs, parity with `buildIslandsInto`), `colorConstraints` (`numColors` 2..64, `staticColorStart` edges, 100-edge star overflow, conflict-free invariant, parity with `colorConstraintsInto`), and end-to-end `PhysicsWorld[T].step()` (f32 & f64 multi-body stack + static floor, 60 frames, bitwise hash determinism).
     - Gate 4: Cartograph Widget Coverage Ledger asserting all 36 `cg/universal_*_nim` widgets are accounted for (**17 active `src/` + 1 benchmark = 18 live-imported, 18 deferred**).
   - Added `task verify_pkg` in `nim_physics.nimble` covering Gate 5 across clean temporary `NIMBLE_DIR`s for (a) local `nimble install -y`, (b) git-URL `nimble install -y file://<repo>`, and (c) editable `nimble develop -a:<repo> -y`, building and executing an external consumer calling `import nim_physics`, `initWorld[float64]()`, 60× `w.step(1.0/60.0)`, `encodeMorton3D`, `initStateHasher`, `buildIslands`, and `colorConstraints`, while asserting `git status --porcelain` is unchanged and cleaning up all temp dirs.

---

## 2. Verification Results (Measured)

- **`nimble test`:** **PASS (exit 0)** — **40/40 suites PASS, 604 `[OK]`, 0 `[FAILED]`** (`elapsed_ms: 1908458`).
  - `tests/test_slice39_packaging_and_dedup.nim`: 10/10 `[OK]`, 0 `[FAILED]`, ledger: `36 total = 17 active src/ + 1 bench + 18 deferred shadow widgets`.
  - Slice 38 bitwise hashes preserved **bit-exact**:
    - `f64`: `suiteHash=0x91004a3081493497`, `DET/REG S==T1==T4==T8=0x4393f9b96d576dbb`, `allocs=(vib:0B,pbeS:0B,pbeT4:0B)`
    - `f32`: `suiteHash=0xa39941b40da629c2`, `DET/REG S==T1==T4==T8=0xa33ac9757de88793`, `allocs=(vib:0B,pbeS:0B,pbeT4:0B)`
- **`nimble verify_pkg`:** **PASS (exit 0)** across all 3 install modes with bitwise-identical consumer output and clean `git status`:
  - `[local]`: `VERIFY_PKG_CONSUMER_OK y=0.4997238997740351 morton=53 hash=14436823861074763464 islands=2`
  - `[git-url]`: `VERIFY_PKG_CONSUMER_OK y=0.4997238997740351 morton=53 hash=14436823861074763464 islands=2`
  - `[develop]`: `VERIFY_PKG_CONSUMER_OK y=0.4997238997740351 morton=53 hash=14436823861074763464 islands=2`
- **`nimble bench_allocs`:** **PASS (exit 0)** with `--validate-hashes` — **146/146 benchmark rows at `0.00` steady-state Allocs/step** (0 regressions).

---

## 3. Cartograph Audit & Widget Ledger

- **Scope:** Pure packaging + live wiring of existing validated Cartograph widgets; no new widget extraction was required for Slice 39, nothing inside `.cartograph/library/` was edited, and no Cartograph deployment, release, or merge was touched.
- **Live-imported widgets (18 / 36):**
  - 14 Tier 0 `src/` widgets (rewritten to `cg/...`): `universal_acoustic_probe3d_nim`, `universal_contact_manifold3d_nim`, `universal_fork_join_pool_nim`, `universal_hypergraph_coloring_nim`, `universal_morton3d_nim`, `universal_onb3d_nim`, `universal_radix_sort64_nim`, `universal_reverb_enclosure3d_nim`, `universal_simd4_nim`, `universal_spectral_psd_nim`, `universal_swing_twist3d_nim`, `universal_thin_shell_ccd_nim`, `universal_vibro_panel3d_nim`, `universal_view_factor3d_nim`.
  - 3 Tier A `src/` widgets (newly live-wired in Slice 39): `universal_fp_state_hash_nim`, `universal_union_find_nim`, `universal_graph_coloring_nim`.
  - 1 benchmark widget (live-imported by `benchmarks/`): `universal_bench_stats_nim`.
- **Deferred shadow widgets (18 / 36, tracked for follow-up hardening slices):**
  `universal_aabb3d_nim`, `universal_cloth_bending_nim`, `universal_dynamic_bvh3d_nim`, `universal_featherstone_aba_nim`, `universal_fluid_coupling3d_nim`, `universal_gen_arena_nim`, `universal_gjk_epa3d_nim`, `universal_heightfield3d_nim`, `universal_inertia3d_nim`, `universal_pbf_fluid3d_nim`, `universal_quat3d_nim`, `universal_rheology3d_nim`, `universal_rigid_rotation_nim`, `universal_rotational_ccd3d_nim`, `universal_snh_xpbd_nim`, `universal_spatial_hash3d_nim`, `universal_static_bvh3d_nim`, `universal_symplectic_integrators_nim`.

---

## 4. Follow-Up & Next Cycle

- **Windows `nimble develop` note:** Recorded in `vault/ARCHITECTURE.md` (`git config core.symlinks true` or `--path:<repo>` if `core.symlinks=false` on Windows; local `nimble install -y` and in-repo `nim c` already pass).
- **Deferred shadow dedup:** 18 remaining shadow widgets remain enforced in Gate 4 and tracked in `vault/OPEN_QUESTIONS.md` for future odd hardening slices.
- **Next Cycle:** Cycle 156 (Slot 0) begins **Even Creative Physics Slice 40**.
