# Open Research Questions

## Hardening & Usability Backlog (Odd Build Slices: 39, 41, 43, 45, ...)

Alternates with Creative Physics Exploration on even build slices (40, 42, 44, ...). Every build slice must also pass end-to-end `step()` tests, adversarial parameter sweeps, and (once Item 1 lands) a clean `nimble install` + external `import nim_physics` gate.

1. **[DONE — Slice 39, Cycles 152–155; Follow-up: 18 deferred shadow widgets] Fix `nimble install` packaging & Cartograph shadow copies:** Make `nimble install` + external `import nim_physics` pass in a clean temp `NIMBLE_DIR` (local & git-URL), and eliminate shadow duplication so `src/` imports extracted `cg/` widgets instead of keeping parallel copies.
   - *Cycle 152 (Slot 0, Note 153) Done:* Reproduced failure, proved `before install` staging + `nim.cfg` on Nimble v0.28.1 (ruled out symlinks & `_cg`), and audited all 36 `cg/` widgets into Tiers 0/0b/A/B/C/D.
   - *Cycle 153 (Slot 1) Next:* Diagnose `after install` cleanup & `nimble develop` & namespace collision; diff Tier A/B/C/D shadow widgets against `src/` for exact deduplication spec.
   - *Cycle 153 (Slot 1, Note 154) Done:* `after install` runs in `pkgs2`, so it cannot remove staged `src/cg` (local failed installs also leave `src/cg`); git-URL `before install` execution was inconsistent for identical trees; `nimble develop` uses only dependency `src/` and skips hooks, and succeeds with a tracked `src/cg -> ../cg` symlink; directory symlink + `installDirs` + `installFiles` installs `cg/` for local and git-URL installs with a clean tree; `nim_physics/cg` staging fails `import cg/...`; no module-name collisions found. Tier A/B/C/D diffs recorded with per-widget migration actions.
   - *Cycle 154 (Slot 2, Note 155) Done:* Froze `v_link` packaging (18 `src/` import rewrites, `config.nims` paths, tracked `src/cg -> ../cg` symlink, `installDirs`/`installFiles`, no hooks); completed **39/39 suites PASS (594 `[OK]`, 0 `[FAILED]`)** + `nimble bench_allocs` (`0.00` allocs) + Slice 38 bit-exact hashes with 3 Tier A wrappers (`determinism.nim`, `islands.nim`, `graph_color.nim`); verified real `PhysicsWorld[float64].step()` external consumer across local install, git-URL install, and `nimble develop`; resolved Windows `core.symlinks=false` (Probe W1: in-repo compile + `nimble install -y` both PASS; `nimble develop` needs `core.symlinks=true` or `--path:<repo>`) and multi-package `cg/` coexistence (Probe N1: PASS); froze 5-gate test plan (`tests/test_slice39_packaging_and_dedup.nim` + `nimble verify_pkg`).
   - *Cycle 155 (Slot 3 — Build Slice 39, Note 156) Done:* Applied `v_link` packaging (18 `src/` import rewrites, `config.nims` paths, tracked `src/cg -> ../cg` symlink, `installDirs`/`installFiles` + `task verify_pkg`, no hooks), landed all 3 Tier A wrappers (`determinism.nim`, `islands.nim`, `graph_color.nim`), and added 5-gate `tests/test_slice39_packaging_and_dedup.nim`. Verified **40/40 `nimble test` suites PASS (604 `[OK]`, 0 `[FAILED]`)**, Slice 38 bit-exact hashes (`0x91004a3081493497` f64 / `0xa39941b40da629c2` f32), `nimble verify_pkg` PASS (local, git-URL, develop), and `nimble bench_allocs` PASS (`146/146` rows `0.00` allocs/step). Remaining **18 deferred shadow widgets** (`aabb3d`, `cloth_bending`, `dynamic_bvh3d`, `featherstone_aba`, `fluid_coupling3d`, `gen_arena`, `gjk_epa3d`, `heightfield3d`, `inertia3d`, `pbf_fluid3d`, `quat3d`, `rheology3d`, `rigid_rotation`, `rotational_ccd3d`, `snh_xpbd`, `spatial_hash3d`, `static_bvh3d`, `symplectic_integrators`) are enforced in Gate 4 and queued for follow-up odd hardening slices.
2. **[DONE — Slice 41, Cycles 160–163] Public API ergonomics, runnable `examples/`, and README quickstart:** Expose clean top-level constructors/getters by handle (without reaching into `w.arena.getSim(h)`), public contact lists/events, and overlap queries; add runnable `examples/` (falling boxes, stack, ragdoll, fluid dam break) and a concise README quickstart.
   - *Cycle 160 (Slot 0, Note 161) Done:* Audited `world.nim`/`arena.nim`/`queries.nim`/`contact_cache.nim`/`tests/` (`200+` direct `w.arena.*` accesses, 0 handle getters/setters, 0 contact event APIs, 0 overlap queries, missing `examples/`, stale `README.md`); synthesized Box2D v3 / Jolt / Rapier3D designs; identified 4 architectural traps (swap-remove-safe canonical handle-pair event diffing, speculative-contact filtering & sleeping-body `Persist` stability, BVH/inertia-coherent handle setters, and exact 4-collider-kind overlap queries); audited Cartograph (0 existing pair-event widgets -> planned `universal-pair-events-nim` extraction).
   - *Cycle 161 (Slot 1, Note 162) Done:* Synthesized Box2D v3 / Jolt / Rapier3D / MuJoCo / BepuPhysics v2; added backward-compatible `collisionLayer`/`collisionMask`/`isSensor` + `QueryFilter` design; ran ephemeral `/tmp` probes on Nim 2.4.4 (`--mm:arc` & `--mm:orc`, `f64` & `f32`) catching two critical traps (sleeping narrowphase skip emitting spurious `ContactEndEvent` -> solved with `keepSleepingFn` carry-forward, `0` sleep/wake chatter & clean `End` on `destroyBody` while asleep; `std/algorithm.sort` temp-seq alloc -> replaced with in-place hybrid insertion/heapsort, `0 B` steady-state delta over 200x64 pairs); confirmed `setBodyPos` immediate BVH coherence, swap-remove non-aliasing, and 4-collider narrowphase; finalized `universal-pair-events-nim` v1.0.0 Cartograph extraction plan (38 total / 20 live) and 5 runnable `examples/` (`falling_boxes`, `box_stack`, `ragdoll`, `fluid_dam_break`, `cosserat_rod`) + README quickstart.
   - *Cycle 162 (Slot 2, Note 163) Done:* Closed all 5 checklist items via Nim 2.4.4 `--mm:arc` & `--mm:orc` (`f64` & `f32`) probes: verified zero-copy `lent` accessors (`contactEvents`, `activeContacts`), froze `overlapPoint` `surfaceTol`-inflated broadphase query + `ckHeightField` solid-column `p00->p11` barycentric interpolation + `ckCompound` per-child `subShapeIdx` emission, froze pre-solve `SolverPoint.vn0` `approachSpeed` capture (`6.213 m/s` vs `6.264 m/s` analytical, `1` hit, `0` resting chatter) + canonical sensor isolation (`w.scratch.sensorContacts`, `step() == stepParallel()`), froze `universal-pair-events-nim` v1.0.0 API (38 total / 20 live-imported) & 10-gate test plan, and empirically measured exact invariant bounds for all 5 `examples/*.nim` scenes.
   - *Cycle 163 (Slot 3 — Build Slice 41, Note 164) Done:* Extracted, validated & checked in `universal-pair-events-nim` v1.0.0 (`38 total / 20 live` in Gate 4); landed handle-first `PhysicsWorld[T]` API, `collisionLayer`/`collisionMask`/`isSensor`, zero-copy `lent` `contactEvents`/`activeContacts`, exact 4-collider overlap queries (`overlapAabb`/`overlapPoint`/`overlapShape` + `*Into`), `tests/test_slice41_public_api_events_overlaps.nim` (`8/8 [OK]` in debug + release ARC/ORC), 5 runnable `examples/*.nim` + `nimble examples`, expanded `nimble verify_pkg` (3/3 modes PASS), and `README.md` quickstart; **42/42 test files PASS (`620 [OK]`, `0 [FAILED]`)**, `nimble bench_allocs` **146/146 `0.00` Allocs/step**.
   - *Original plan:* Extract & check in `universal-pair-events-nim` v1.0.0, implement handle API + contact events/sensors + 4-collider overlap queries + `tests/test_slice41_public_api_events_overlaps.nim` + 5 runnable `examples/*.nim` + `README.md` quickstart, and verify `nimble test`, `nimble examples`, `nimble bench_allocs`, and `nimble verify_pkg`.
3. **[DONE — Slice 43, Cycles 168–171] Fix small-body CCD tunneling & 8-thread scaling regression:** Fix small fast spheres (`r = 0.05 m` and `0.10 m` at `60 m/s` vs `0.1 m` static wall) tunneling with CCD enabled; fix `nimble bench` 8-thread vs 4-thread regression (1,000-box pile `14.0 ms` -> `35.8 ms`; soft cube `n12` `2.4 ms` -> `36.3 ms`); add multi-radius/multi-speed and thread-scaling regression tests.
   - *Cycle 168 (Slot 0, Note 169) Done:* Reproduced both bugs on live `main` and identified exact root causes: (1) Small-body CCD tunneling (**72/228 tunneled, 78/228 deep-pen in `f64`**) caused by phantom warm-start suction (`solver.nim:196` & `solver_simd.nim:196` skip applying `normalImpulse` when `sep0 > 0` without zeroing it -> negative `deltaN` pulls bodies through walls), `evalCcdPair` (`world.nim:1938`) rejecting `toi == 0` approaching hits within `targetDist = 1e-4`, and `collideWithSpeculative` `f32` dead-zone; (2) 8-thread collapse (uncontended `soft_snh_cube_n12` p99 `2.37 -> 13.23 ms`; 1-bg-thread contended `soft_snh_cube_n12` `2.51 -> 34.39 ms` and `1000_box_pile` `18.48 -> 40.88 ms`) caused by unyielding `cpuRelax()` spin loops (`10_000` / `2_000`, `SenseBarrier` ignoring `bmCond`) without `sched_yield()` backoff + 64 B cache-line false sharing on hot atomics. Audited Cartograph and planned `universal-fork-join-pool-nim` v1.3.0 upgrade.
   - *Cycle 169 (Slot 1, Note 170) Done:* Verified Box2D v3 `contact_solver.c` & Jolt `LinearCast` designs and proved all fixes in `/tmp` probes against live `src/`: (1) CCD fixes (zeroing `sep0 > 0` impulses in `warmStartOneContact`/`warmStartColorChunkWide4` + `totalNormalImpulse` restitution gate + `toiQApca` `iter==1` `vApca0` approaching gate + `collideWithSpeculative` `f32` `absTol=1e-5` + `runRotationalCcd` `isSensor`/`layersCollide`) eliminated all tunneling (**72 -> 0** `f64`, **0** `f32`) and all deep penetration (**150 -> 0** `f64`, **12 -> 0** `f32`, `worstPen = +0.000000 m` `f64` / `+0.000003 m` `f32`), passed 6 extended adversarial cases (`0` failures) & `test_slice13_rotational_ccd` (`10/10 [OK]`, bitwise `S==T1..T8`); (2) `universal-fork-join-pool-nim` v1.3.0 (64 B cache-line padding + 3-phase `spin(128) -> sched_yield(16) -> park` + `bmCond` propagation) + `substepTeamWorker` empty-tail barrier skip + `xpbd.nim` fused `parallelTeam` sped up `T=8` by **7.2–8.4×** (`pool_micro`), **6.8–7.7×** (`soft_snh_cube_n12`: `115.0 -> 14.94 ms` uncont / `129.3 -> 17.18 ms` 1-hog), and **1.8–1.9×** (`settled_1000_box_pile`: `36.65 -> 19.34 ms`), all `hash=OK` across `T=1..8`. Planned Cartograph upgrades: `universal-fork-join-pool-nim` v1.3.0 + `universal-rotational-ccd3d-nim` v1.1.0.
   - *Cycle 170 (Slot 2, Note 171) Done:* Pre-flight spec frozen — caught & resolved 3 CCD edge cases (`enableWarmStarting == false` substep impulse carryover via `resetContactImpulses`/`resetColorChunkWide4`; `tsOverlapping` + `sep = 0` grazing dead zone via `evalOverlappingCcdHit`; `f32` high-aspect-ratio GJK `1e-4` roundoff normal on overlapping shapes), achieving **0/1,920 tunneled** across all `f64`/`f32`/`warm`/`SolveOrder`/`sep` sweeps; ran `ForkJoinPool` v1.3.0 `spinIters × yieldIters` sweep freezing **`spinIters = 256, yieldIters = 16`** (`settled_1000_box_pile` `T4=6.72, T6=5.52, T8=5.07 ms` uncont / `T4=7.38, T6=5.87, T8=5.45 ms` 1-hog, `hashOK=true`, `0 B` allocs under `--mm:arc` & `--mm:orc`); verified `test_slice13_rotational_ccd` (20/20 `[OK]`) & `test_slice8_parallel_and_stack_epa` (14/14 `[OK]`) and froze `tests/test_slice43_ccd_and_scaling.nim` gates.
   - *Cycle 171 (Slot 3 — Build Slice 43, Note 172) Done:* Upgraded & checked in Cartograph `universal-fork-join-pool-nim` v1.3.0 and `universal-rotational-ccd3d-nim` v1.1.0; landed CCD speculative warm-start zeroing, shallow-overlap/grazing/`f32`-roundoff fixes, sensor/layer filtering, `pool.nim` OS-yield tuning (`spinIters=0, yieldIters=48`), and fused `xpbd.nim` `parallelTeam` tet solver; added `tests/test_slice43_ccd_and_scaling.nim`. Verified **44/44 `nimble test` PASS (`650 [OK]`, `0 [FAILED]`)**, **0/256 tunneled & 0/256 deep-pen** (`f32`/`f64`), `nimble bench` T=8 scaling recovery (`single_island_pile_simd` `35.8 -> 9.44 ms`, `soft_snh_cube_n12_par` `36.3 -> 1.92 ms`, bitwise hashes identical), **6/6 `nimble examples` PASS**, and `nimble verify_pkg` PASS (local, git-URL, develop).
4. **[DONE — Slice 45, Cycles 176–179] External validation & up-to-date `benchmarks/`:** Validate core rigid-body, joint, and fluid scenes against published experimental datasets or external reference engines (Jolt, Rapier, MuJoCo), and update `benchmarks/` to cover post-Slice-16 systems.
   - *Cycle 176 (Slot 0, Note 177) Done:* Surveyed Martin & Moyce (1952), DualSPHysics v5.4.0, SimBenchmark (ETH RSL), Horak & Trinkle (2019), and `scipy` `DOP853`. Live probes passed Bowling Ball (`0.071%/0.057%`), SimBenchmark Rolling (`0.145%/0.265%`, proving isotropic 2D Coulomb disk cone), and Featherstone ABA RK4 Double Pendulum (**9/9 digits identical to `scipy` DOP853**); flagged `1.699%` energy loss on SimBenchmark Elastic Bouncing for Slot 1 diagnosis; **discovered real PBF `t=0` lattice over-density (`1.0281×`) + multi-layer Akinci `Psi_b` (`1.14–1.55×`) velocity cannon** at laboratory scale (`a=0.05715 m`) and verified lattice-normalized mass + uniform-volume tank fix (**148× drop** in step-1 `maxSpd`, matching Martin & Moyce `Z(2.0)=2.535, Z(3.0)=3.992`). Audited 6 post-Slice-16 `bench_suite.nim` scenes and Cartograph candidate `universal-curve-validation-nim` v1.0.0.
   - *Cycle 177 (Slot 1, Note 178) Done:* Diagnosed SimBenchmark Elastic Bouncing (`-0.5*m*g^2*h^2` free-fall drift + speculative `vn0` capture -> `0.490%` at `dt=0.001 s`, no `solver.nim` hack needed); cross-validated maximal-coordinate `PhysicsWorld` hinge-joint double pendulum (`9.31e-6 rad` at `t=1.5s`) & heavy symmetric Lagrange top (`gmSplitting` `|dLz|=1.55e-11`, `|e3-ref|=4.27e-3` at `dt=1/1000`) against `scipy` `DOP853`; verified Martin & Moyce `n^2=1,2` PBF convergence (`nx=8,12,16`, `Z(3.0)=4.036`, `+3.5%` vs Exp `3.90`) + hydrostatic settling; prototyped all 6 post-Slice-16 `bench_suite.nim` scenes (`12/12` `f64`/`f32` runs `0.00` allocs/step + `DET_OK`).
   - *Cycle 178 (Slot 2, Note 179) Done:* Froze Build Slice 45 pre-flight spec: caught & queued restoration of Gate 4 truncation in `tests/test_slice39_packaging_and_dedup.nim` (`41` total = `22` active `src/` + `1` bench + `18` deferred); verified `universal-curve-validation-nim` v1.0.0 (`0` allocs under `ARC`/`ORC`, `f64`/`f32`, live-imported via `src/nim_physics/validation.nim`), 3 opt-in PBF lattice helpers (`lSum(2.1)` across all 3 `FluidKernelKind`s), 6 post-Slice-16 `bench_suite.nim` scenes, and 8-gate `S45-1..S45-8` test plan.
   - *Cycle 179 (Slot 3 — Build Slice 45, Note 180) Done:* Extracted, validated & checked in `universal-curve-validation-nim` v1.0.0 (`cg/universal_curve_validation_nim`, live-imported via `src/nim_physics/validation.nim` & re-exported from `src/nim_physics.nim`); restored Gate 4 in `tests/test_slice39_packaging_and_dedup.nim` (`41 total = 22 active src/ + 1 bench + 18 deferred`); added 3 opt-in PBF lattice helpers in `fluid/pbf_solver.nim`; added 6 post-Slice-16 scenes to `benchmarks/bench_suite.nim`; shipped `tests/test_slice45_external_validation.nim`. Verified **46/46 `nimble test` PASS (`684 [OK]`, `0 [FAILED]`)**, **7/7 `nimble examples` PASS**, **158/158 `nimble bench_allocs` `0.00` allocs/step**, and **`nimble verify_pkg` 3/3 PASS**. Next: **Cycle 180 (Slot 0 — Build Slice 46, Even Creative Physics Track)**.

## Active Queue: Build Slice 47 (Cycles 184–187 — Odd Hardening Track: Cartograph Shadow-Widget Deduplication Wave 2)

- **Done (Cycle 184, Slot 0 — Note 185):** Triaged post-Backlog Odd Hardening track and selected **Cartograph Shadow-Widget Deduplication Wave 2** covering 9 foundational widgets (`aabb3d`, `quat3d`, `inertia3d`, `symplectic_integrators`, `rigid_rotation`, `gen_arena`, `spatial_hash3d`, `snh_xpbd`, `cloth_bending`), cutting deferred shadow widgets **18 -> 9** and raising live Cartograph coverage **24/42 -> 33/42 (78.6%)**. Live Nim 2.4.4 (`--mm:arc`/`--mm:orc`, `f64`/`f32`) probes confirmed bit-exact parity for `aabb`, `quat`, `inertia`, and 4-vert stack bridges for `snh_xpbd` & `cloth_bending`; caught 2 real traps (unqualified `cg` `vec3` collision -> `from ... import nil`; 1-ULP `normalize` drift in `universal_rigid_rotation_nim` `freeRigidSplitStep`). Planned 4 unchanged reuses + 5 `v1.1.0` Cartograph upgrades.
- **Next (Cycle 185, Slot 1):** Prototype all 5 `v1.1.0` widget upgrades (`GenSlotTable`, generic `rebuild[T,V]`/`queryPairs[T,V]`, generic `aabbFromPoints[T,V]`, `inertia3d` + `inertiaWorldInv`, `rigid_rotation` `T(1)/n` + singular `solve3x3`), check raw `allocCount` on `symplectic_integrators` closure bridge, audit `BodyHandle`/`GenHandle` & `soft/mesh.nim`, and verify hot-path `-O3` codegen parity.

## Done: Cycle 183 (Slot 3) — Build Slice 46 (Even Creative Physics Track: 3D Brittle Fracture & Convex Voronoi Fragmentation)

- **Done (Cycle 180, Slot 0 — Note 181):** Selected **3D Brittle Fracture, Exact Convex Polyhedron Clipping & Bounded Voronoi Fragmentation** (Rycroft 2009 Voro++, Müller et al. 2013, Kallay 2006, Griffith 1921, Grady 1982, Duff 2017); derived canonical-edge half-space clipping + 2D monotone-chain cap assembly in Duff ONB, principal-axis recentering for exact `skConvexHull` inertia, and $\mathbf{I}_{\text{parent}}^{-1}$ momentum-conserving blast projection; verified live prototype across `f64`/`f32` (degenerate cuts + $K \in \{2, 8, 16, 32, 64\}$, 100% Euler $\chi=2$, `dV/dCoM/dI/dP/dL/dT <= 6.6e-16` `f64` / `4.5e-7` `f32`, `K=64` in `4.26 ms`); audited Cartograph and planned NEW `universal-convex-fracture3d-nim` v1.0.0 (Gate 4 `41/23 -> 42/24`).
- **Done (Cycle 181, Slot 1 — Note 182):** Prototyped & verified `BrittleFractureSystem[T]` end-to-end against `PhysicsWorld[T].step()` & `stepParallel()` (`8.29×` radial clustering, `dM/dP/dL <= 4.25e-16` `f64`, gen-0->1->2 falling glass slab with `cooldown=5`, bit-exact `S==T1==T4==T8` & `ARC==ORC`, `(0, 0)` steady-state allocs on `boxShape`); caught 3 live integration traps.
- **Done (Cycle 182, Slot 2 — Note 183):** Froze Build Slice 46 pre-flight spec: resolved Trap #1 with zero new solver fields (existing `totalNormalImpulse` + restitution `dLambda` + `max` in `collectContactEvents`), mapped all 4 `BodySim`/`ConvexShape` `unsafeAddr` zero-copy sites for `skConvexHull` `0.00` allocs/step, verified 6-DoF zero-momentum blast projection (`|dP|=3.89e-16, |dL|=6.57e-16` `f64`), anchored static-to-dynamic wall fracture, conditional `worldStateHash`, `universal-convex-fracture3d-nim` v1.0.0 API (Gate 4 `41/23 -> 42/24`), and 10-gate `S46-1..S46-10` test plan.
- **Done (Cycle 183, Slot 3 — Build Slice 46, Note 184):** Extracted, validated & checked in `universal-convex-fracture3d-nim` v1.0.0 (`42 total / 24 live` in Gate 4); landed `src/nim_physics/fracture/brittle_fracture.nim`, `PhysicsWorld[T]` fracture hook, zero-new-field `totalNormalImpulse` restitution fix, zero-closure `gjk_epa.nim` (`0.00` Allocs/step for `skConvexHull`), `examples/brittle_fracture.nim`, `brittle_fracture_world` benchmark, and 10/10 `tests/test_slice46_brittle_fracture.nim` gates under ARC & ORC.
- **Next (Cycle 184, Slot 0 — Build Slice 47, Odd Hardening Track):** Triage the next highest-leverage Odd Hardening item (e.g., deduplicating remaining 18 deferred Cartograph shadow widgets, accelerating slow debug test suites like `test_slice14`/`test_slice15`, or profiling 8-thread scaling across post-Slice-43 scenes). New Creative Physics follow-ups logged: fragment-to-fragment cohesive bond graphs (progressive crack propagation) and `skCompound` partial brittle fracture.

## Done: Cycle 175 (Slot 3) — Build Slice 44 (Even Creative Physics Track: 3D Electromagnetics & Magneto-Mechanical Dynamics)

- **Done (Cycle 172, Slot 0 — Note 173):** Selected **3D Electromagnetics & Magneto-Mechanical Dynamics** (Boris 1970, Higuera–Cary 2017, Hanson–Hirshman 2002 Biot–Savart, AGM elliptic circular loops, Plummer-softened exact Yung et al. 1998 dipole–dipole, Reitz 1970 / Saslow 1992 thin-sheet eddy currents, Landau–Lifshitz §59 conducting-sphere braking). Audited Cartograph (0 existing EM widgets; planned NEW `universal-electromagnetics3d-nim` v1.0.0). Verified live prototype `vault/prototypes/cycle172_electromagnetics3d_proto.nim` across `float64` & `float32`.
- **Done (Cycle 173, Slot 1 — Note 174):** Derived exact closed-form 3D Reitz–Saslow receding-image force/torque and analytical $\mathbf{J}_B = \nabla\mathbf{B}$ for dipoles, segments, and circular loops; verified end-to-end `PhysicsWorld[T]` coupling (`0 B` allocs, `ARC == ORC`).
- **Done (Cycle 174, Slot 2 — Note 175):** Froze Build Slice 44 pre-flight spec (audited all 7 `world.nim` substep sites + `substepTeamWorker` barrier, live substep pose/inertia, awake-vs-sleeping dipole waking, dynamic coil/sheet Newton-III reactions, conditional `worldStateHash`, Gate 4 `39/21 -> 40/22`; verified all 5 adversarial sweeps across `f64`/`f32` & `ARC == ORC` in `cycle174_slice44_preflight_proto.nim`).
- **Done (Cycle 175, Slot 3 — Build Slice 44, Note 176):** Extracted, validated & checked in `universal-electromagnetics3d-nim` v1.1.0 (`cg/universal_electromagnetics3d_nim`, live-imported by `src/nim_physics/fields/electromagnetics.nim`, Gate 4 ledger `40 total / 22 live`); integrated `emSystem*: EmSystem[T]` across all 7 `PhysicsWorld[T]` substep sites + `substepTeamWorker` barrier; shipped `examples/magneto_mechanics.nim` and 10-gate `tests/test_slice44_electromagnetics3d.nim`. Verified **45/45 `nimble test` PASS**, **7/7 `nimble examples` PASS**, **`nimble verify_pkg` 3/3 modes PASS**, **`nimble bench_allocs` `0.00` Allocs/step**, and `(allocCount: 0, deallocCount: 0)` under `-d:nimAllocStats` (`S==T1==T4==T8` hashes `0xb0c8d8eaa7a8b344` f64 / `0x515e12d4cf8882d2` f32). Next: **Cycle 176 (Slot 0 — Build Slice 45, Odd Hardening Track)** kicks off Hardening Backlog Item #4 (external validation & up-to-date `benchmarks/`).

## Done: Cycle 167 (Slot 3) — Build Slice 42 (3D MLS-MPM Elastoplastic Continuum Mechanics)

Implemented in `168-slice42-build-results.md` (`universal-mls-mpm3d-nim` v1.0.0, 43/43 test files, 640 `[OK]`).

### Archived Slice 42 Queue (Cycles 164–166 -> Build Slice 42: 3D MLS-MPM Elastoplastic Continuum Mechanics)

- **Done (Cycle 164, Slot 0 — Note 165):** Selected 3D MLS-MPM Elastoplasticity (Hu et al. 2018, Jiang et al. 2015, Stomakhin et al. 2013, Klár et al. 2016, Gast et al. 2016, Lajeunesse et al. 2005); derived fused quadratic B-spline P2G/G2P, $O(N_{\text{active}})$ timestamped grid, and 4 constitutive laws (Fixed-Corotated, Snow, Drucker–Prager, Von Mises); verified live prototype `cycle164_mls_mpm3d_proto.nim` across `f64`/`f32` (5,008 SVD cases `1.671e-15`, APIC momentum `|dL|=1.537e-13`, DP cone `2.220e-16`); planned NEW Cartograph widget `universal-mls-mpm3d-nim` v1.0.0 (Gate 4 ledger `39/21`).
- **Next (Cycle 165, Slot 1):** Prototype two-way rigid-body ↔ MLS-MPM grid-node SDF + Coulomb-friction impulse coupling (sphere, rotated OBB, capsule, plane/heightfield; combined linear & angular momentum conservation + mass-ratio sweep `0.1..100`), Snow & Von Mises yielding, and 3D Drucker–Prager granular column collapse across $\phi_f \in \{20^\circ, 30^\circ, 40^\circ\}$ (Lajeunesse 2005 / Klár 2016 scaling).
- **Queued (Cycle 166, Slot 2 -> Cycle 167, Slot 3):** Pre-flight spec freeze (`universal-mls-mpm3d-nim` API, `src/nim_physics/soft/mls_mpm.nim` wrapper, `PhysicsWorld[T]` integration, zero-alloc `--mm:arc`/`--mm:orc` probe, `examples/`, and `S42-1..S42-9` E2E + adversarial sweep test plan) followed by Build Slice 42 implementation. (Alternates with Odd Hardening Slice 43 = Backlog Item #3: small-body CCD tunneling & 8-thread scaling regression.)

## Done: Cycle 155 (Slot 3) — Build Slice 39 (Nimble Packaging `v_link` & Cartograph Tier A Zero-Duplication Gate)

Implemented and verified in `156-slice39-build-results.md` (`tests/test_slice39_packaging_and_dedup.nim`, **40/40 `nimble test` suites / 604 `[OK]`, 0 `[FAILED]`**, `nimble verify_pkg` PASS across local/git-URL/develop external `PhysicsWorld[float64].step()` consumer, `nimble bench_allocs` PASS with `146/146` rows at `0.00` steady-state Allocs/step, Slice 38 bitwise hashes preserved `0x91004a3081493497` f64 / `0xa39941b40da629c2` f32; Cartograph coverage raised to **18/36 live-imported** with 18 deferred shadow widgets tracked in Gate 4).

## Done: Cycle 159 (Slot 3) — Build Slice 40 (Even Creative Physics Track: 3D Lie-Theoretic XPBD Cosserat Rods)

- **Done (Cycle 156, Slot 0 — Note 157): 3D Lie-Theoretic XPBD Cosserat Rods Research & Cartograph Audit:** Selected 1D elastic Cosserat rods (collocated $SO(3)$ linear FEM XPBD with 1-point uniformly reduced Gauss quadrature, zero shear locking, two-way `PhysicsWorld[T].step()` 3-DOF/6-DOF rigid-body attachments, and rod–rigid / rod–rod frictional contact) for Build Slice 40; verified citations (Kugelstadt & Schömer 2016, Deul et al. 2018, Tobin & Rucker 2026 arXiv:2608.23606v1, Macklin et al. 2016, Müller et al. 2020, Bergou et al. 2008, Michell 1890 / Goriely 2006, Cowper 1966); audited Cartograph (0 existing rod widgets -> planned NEW `universal-cosserat-rod3d-nim` v1.0.0 live-imported via `cg/` with zero shadow duplication).
- **Done (Cycle 157, Slot 1 — Note 158): Exact Lie Jacobians, Steiner Transverse Rotary Inertia, Dimensionless Implicit Gyro & Live Prototype:** Verified all 9 benchmarks (`T1..T9`) in `vault/prototypes/cycle157_cosserat_rod_proto.nim` across `f64`/`f32` and `ARC`/`ORC` (`0 B` allocs, bitwise hashes `0x9119a5c287773de2` f64 / `0xacbfecbf1b28040a` f32): exact $SO(3)$ midpoint Jacobians (`maxErrCv=4.657e-10`, `rotInv=7.044e-16`), Steiner transverse rotary inertia ($J_{1,2} = \rho I_{1,2}\ell + \frac{1}{12}m_k\ell^2$) curing slender-rod Gauss–Seidel conditioning (`0.221%–0.225%` Timoshenko error across $L/r \in \{10,50,200,1000\}$; `0.16%` on $I_1/I_2=100$ ribbon), dimensionless $\mathbf{J}^{-1}$-preconditioned Catto implicit gyro (`T4 Torsion` `0.126%` through $4\pi$ in `f64`/`f32`), 1:1 `PhysicsWorld.step()` lockstep (`T7b` pendulum `0.027%`), exact piecewise-quadratic Seg-vs-OBB (`1.306e-08`), and Michell ring buckling (`1`-turn planar vs `2`-turn 3D figure-8).
- **Queued (Cycle 158, Slot 2 -> Cycle 159, Slot 3):** Pre-flight spec freeze + full Slice 40 implementation, E2E `step()` & adversarial sweeps, `universal-cosserat-rod3d-nim` v1.0.0 extraction & Gate 4 ledger update, and `nimble verify_pkg` green check. (Alternates with Odd Hardening Slice 41 = Backlog Item #2: public API ergonomics, runnable `examples/`, and README quickstart.)

## Done: Cycle 151 (Slot 3) — Build Slice 38 (Acoustic-Structural Vibro-Acoustics & Fluid-Loaded Wall Radiation, Flake Population Balance MPRK22 & Shields Bed-Load Resuspension)

Implemented and verified in `152-slice38-build-results.md` (`tests/test_slice38_vibro_pbe_shields.nim`, **39/39 `nimble test` suites / 594 `[OK]`, 0 `[FAILED]`**, end-to-end `step()`/`stepMultiPhysics()` gate `E2E-1` + adversarial sweeps `ADV-1`, `0 B` steady-state allocs in ARC & ORC, bitwise-exact `S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2` suite hashes `0x91004a3081493497` f64 / `0xa39941b40da629c2` f32; Cartograph NEW `universal-vibro-panel3d-nim` v1.0.0 + upgraded `universal-acoustic-probe3d-nim` v1.4.0, `universal-reverb-enclosure3d-nim` v1.1.0, `universal-rheology3d-nim` v1.19.0, `universal-pbf-fluid3d-nim` v1.20.0, `universal-fluid-coupling3d-nim` v1.21.0 validated & checked in).

## Next Queue (Cycles 152–154 -> Build Slice 39, Hardening & Usability Track)

Cycle 152 (Slot 0) kicks off **Build Slice 39** on the **Hardening & Usability track**: from Slice 39 onward, odd build slices target hardening/usability/performance/external validation and even build slices continue creative physics exploration, keeping end-to-end `step()` tests, adversarial sweeps, and green `nimble install`.

1. **Fix `nimble install` packaging & Cartograph shadow copies:** import extracted Cartograph widgets from `src/` instead of keeping duplicate copies.
2. **Public API ergonomics, runnable `examples/`, and README quickstart.**
3. **Fix small-body CCD tunneling & 8-thread scaling regression.**
4. **External validation (published datasets / Jolt / Rapier / MuJoCo) & up-to-date `benchmarks/`.**

## Done: Cycle 147 (Slot 3) — Build Slice 37 (Reverberant Enclosure Acoustics & Spalled Flake Transport, Slip Settling & Secondary Re-Deposition)

Implemented and verified in `148-slice37-build-results.md` (`tests/test_slice37_reverb_flake_transport.nim`, **38/38 `nimble test` suites / 598 `[OK]`, 0 `[FAILED]`**, `0 B` steady-state allocs in ARC & ORC, bitwise-exact `S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2` suite hashes `0x126a8a9fe554b592` f64 / `0x2be5a0bb5a79c7f6` f32; Cartograph NEW `universal-reverb-enclosure3d-nim` v1.0.0 + upgraded `universal-acoustic-probe3d-nim` v1.3.0, `universal-rheology3d-nim` v1.18.0, `universal-pbf-fluid3d-nim` v1.19.0, `universal-fluid-coupling3d-nim` v1.20.0 validated & checked in).

## Next Queue (Cycles 148–150 -> Build Slice 38)

1. **Done (Cycle 148, Slot 0 — Note 149): Acoustic–Structural Vibro-Acoustics & Fluid-Loaded Wall Radiation:** Researched, derived, and live-prototyped (`cycle148_vibro_acoustics_proto.nim`) Kirchhoff–Love/Warburton elastic wall modes, Junger–Feit/Fahy heavy fluid-loading added mass ($-58.42\%$ wet shift), Wallace (1972) exact 2D Rayleigh-integral $\sigma_{mn}(k_0)$, Newmark-$\beta$ trapezoidal exact discrete energy conservation (`4.525e-13` f64) vs Exact ZOH Exponential (`9.097e-11` at $\omega\Delta t=1$), coincidence-split Gauss–Legendre Cremer/Fahy Transmission Loss (`6.020 dB/oct` mass law, `9.64 dB/oct` above $f_c$), and SEA reciprocity (`0.000e+00`), `0 B` allocs, bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2`; planned NEW `universal-vibro-panel3d-nim` v1.0.0 + upgrades to `universal-reverb-enclosure3d-nim` v1.1.0, `universal-acoustic-probe3d-nim` v1.4.0, `universal-fluid-coupling3d-nim` v1.21.0.
2. **Done (Cycle 149, Slot 1 — Note 150): Flake Population Balance (Smoluchowski Coagulation / Shear Breakup) & Shields Bed-Load Resuspension:** Researched, derived, and live-prototyped (`cycle149_pbe_shields_proto.nim`) 4-bin fractal-diameter Smoluchowski coagulation (Brownian, Smoluchowski/Saffman–Turner shear, differential settling) + shear breakup via Kumar–Ramkrishna fixed-pivot zero-$0/0$ M-matrix MPRK22 (`err=6.476e-08`, `ord=2.06`, stiff `maxVolErr=4.630e-13`, unique equilibrium `eqDiff=2.906e-17`, $d_{32}: 84.50 \to 42.25\,\mu\text{m}$) and Soulsby–Whitehouse (1997) critical Shields $\theta_c(D_*)$ + cohesive/slope-corrected Partheniades & van Rijn bed-load resuspension with 3-bin winnowing, coarse armoring, and exact conservation (`consErr=2.823e-16`), `0 B` allocs, bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2`; planned Cartograph upgrades to `universal-rheology3d-nim` v1.19.0 & `universal-pbf-fluid3d-nim` v1.20.0. Ready for **Cycle 150 (Slot 2) Build Slice 38 Pre-Flight Spec Freeze**.
3. **Done (Cycle 150, Slot 2 — Note 151): Build Slice 38 Pre-Flight Spec Freeze & Live Combined Prototype:** Audited live `fluid/*.nim`, caught & resolved 7 integration traps, froze the 6-widget Cartograph plan (NEW `universal-vibro-panel3d-nim` v1.0.0 + upgrades to `reverb-enclosure3d` v1.1.0, `acoustic-probe3d` v1.4.0, `rheology3d` v1.19.0, `pbf-fluid3d` v1.20.0, `fluid-coupling3d` v1.21.0), and verified `vault/prototypes/cycle150_slice38_preflight.nim` across `f64` & `f32`, `S==T1==T4==T8`, `0 B` allocs (ARC & ORC), and `ARC SSE2 == ARC AVX2 == ORC SSE2` (suite hashes `0x7c8ff48a37582eb2` f64 / `0xaed730c841662254` f32). Ready for **Cycle 151 (Slot 3 — Build Slice 38)**.
4. **Full Suite Test-Runtime Optimization:** `nimble test` currently runs 38 suites in debug mode (~28 min wall time); design a parallel or release-mode test runner option without dropping any numerical invariant gate.

## Done: Cycle 143 (Slot 3) — Build Slice 36 (Multi-Frequency Broadband Acoustics, ISO 18405 Welch PSD & Dynamic Wall-Cake Spallation)

Implemented and verified in `144-slice36-build-results.md` (`tests/test_slice36_broadband_spallation.nim`, **37/37 `nimble test` suites / 592 `[OK]`, 0 `[FAILED]`**, `(0, 0)` steady-state allocs in ARC & ORC, bitwise-exact `S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2` hashes `0xef919809419e00ea` f64 / `0xea5fe3e58271b120` f32; Cartograph NEW `universal-spectral-psd-nim` v1.0.0 + upgraded `universal-acoustic-probe3d-nim` v1.2.0, `universal-rheology3d-nim` v1.17.0, `universal-pbf-fluid3d-nim` v1.18.0, `universal-fluid-coupling3d-nim` v1.19.0 validated & checked in).

## Next Queue (Cycles 144–146 -> Build Slice 37)

1. **Done (Cycle 144, Slot 0 — Note 145): Reverberant Enclosure Acoustics & Multi-Bounce Specular–Diffuse Acoustic Reflections:** Researched, derived, and live-prototyped (`cycle144_reverberant_enclosure_acoustics_proto.nim`) hybrid Allen–Berkley/Borish ISM + locally-reacting impedance/Lloyd's mirror + Eyring–Norris $RT_{60}$ + impulse-invariant 1-pole `DiffuseReverbTank` + ISO 3382-1 Schroeder EDC + `AcousticBandVoxelCache` coupling; planned NEW `universal-reverb-enclosure3d-nim` v1.0.0 + upgrades to `universal-acoustic-probe3d-nim` v1.3.0 & `universal-fluid-coupling3d-nim` v1.20.0.
2. **Done (Cycle 145, Slot 1 — Note 146): Spalled Flake Transport, Slip Settling & Secondary Re-Deposition:** Researched, derived, and live-prototyped (`cycle145_flake_transport_settling_proto.nim`) Archimedes Newton–Raphson Stokes/Schiller–Naumann/Haider–Levenspiel non-spherical flake drag, Rowe/Richardson–Zaki hindered settling + Wallis–Kynch mixture drift-flux, 2-pass flux-limited upwind SPH drift-flux (single-bin `partFv` & 4-bin polydisperse `partFvBins`), and Cleaver–Yates/Epstein/Wood quiescent cold-wall re-deposition into `sbFoulVol` (closed-loop spallation->transport->re-deposition `consErr=0.000e+00` f64, `0 B` allocs, bitwise `ARC SSE2==ARC AVX2==ORC SSE2`); planned upgrades to `universal-rheology3d-nim` v1.18.0 & `universal-pbf-fluid3d-nim` v1.19.0.
3. **Done (Cycle 146, Slot 2 — Note 147): Build Slice 37 Pre-Flight Spec Freeze & Live Combined Prototype:** Audited live `fluid/*.nim`, caught & resolved 10 integration traps, and verified `vault/prototypes/cycle146_slice37_preflight.nim` across `f64` & `f32`, `S==T1==T4==T8`, and `ARC SSE2 == ARC AVX2 == ORC SSE2` (hashes `0x94af474b94abcee7` f64 / `0xd9273d8f6b689265` f32). Ready for Cycle 147 (Slot 3 — Build Slice 37).
4. **Suite Runtime Hygiene:** Evaluate release-mode / fast-check options so full 37+ suite verification stays fast without dropping any numerical invariant gate.

## Done: Cycle 119 (Slot 3) — Build Slice 30 (WSGGM Non-Gray Radiation, Anisotropic Scattering & Specular–Diffuse Enclosures)

Implemented and verified in `120-slice30-build-results.md` (`tests/test_slice30.nim`, 31/31 `nimble test` suites passing, `(0, 0)` steady-state allocs, bitwise-exact `S==T1==T4==T8==ARC==ORC==SSE2==AVX2`, Cartograph widgets `universal-rheology3d-nim` v1.11.0, `universal-view-factor3d-nim` v1.2.0, `universal-fluid-coupling3d-nim` v1.13.0 checked in).

## Done: Cycle 123 (Slot 3) — Build Slice 31 (Multi-Species NCG Condensation Suppression & Pressure-Driven Cavitation)

Implemented and verified in `124-slice31-build-results.md` (`tests/test_slice31_ncg_cavitation.nim`, 32/32 `nimble test` suites / 576 `[OK]` passing, `(0, 0)` steady-state allocs, bitwise-exact `S==T1==T4==T8==ARC==ORC==SSE2==AVX2`, Cartograph widgets `universal-rheology3d-nim` v1.12.0, `universal-pbf-fluid3d-nim` v1.13.0, `universal-fluid-coupling3d-nim` v1.14.0 checked in).

## Done: Cycle 127 (Slot 3) — Build Slice 32 (Luminous Soot/Particle-Cloud Spectral Coupling & Rough-Specular Microfacet Radiative Enclosures)

Implemented and verified in `128-slice32-build-results.md` (`tests/test_slice32_soot_microfacet.nim`, 33/33 `nimble test` suites / 578 `[OK]` passing, `(0, 0)` steady-state allocs, bitwise-exact `S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2`, Cartograph widgets `universal-rheology3d-nim` v1.13.0, `universal-view-factor3d-nim` v1.3.0, `universal-pbf-fluid3d-nim` v1.14.0, `universal-fluid-coupling3d-nim` v1.15.0 checked in).

## Done: Cycle 131 (Slot 3) — Build Slice 33 (Cavitation Erosion, Far-Field Acoustic Probes & Anisotropic Fresnel Microfacets)

Implemented and verified in `132-slice33-build-results.md` (Cartograph widgets `universal-acoustic-probe3d-nim` v1.0.0 extracted; `universal-rheology3d-nim` v1.14.0, `universal-view-factor3d-nim` v1.4.0, `universal-pbf-fluid3d-nim` v1.15.0, `universal-fluid-coupling3d-nim` v1.16.0 checked in).

## Done: Cycle 135 (Slot 3) — Build Slice 34 (Multi-Step Combustion, Soot Thermophoresis & Spectral Fresnel Selective Coatings)

Implemented and verified in `136-slice34-build-results.md` (`tests/test_slice34_combustion_spectral.nim`, 35/35 test suites / 588 `[OK]`, `0 [FAILED]`, `(0, 0)` steady-state allocs, bitwise-exact `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2`; Cartograph widgets `universal-rheology3d-nim` v1.15.0, `universal-view-factor3d-nim` v1.5.0, `universal-pbf-fluid3d-nim` v1.16.0, `universal-fluid-coupling3d-nim` v1.17.0 validated & checked in).

## Archive: Cycles 132–135 (Build Slice 34 Research Notes)

- **Done: Cycle 132 (Slot 0) — Multi-Step Hydrocarbon–CO–CO₂ Combustion Kinetics & Talbot (1980) Soot Thermophoresis:** Answered in `133-multistep-combustion-and-soot-thermophoresis.md` and verified in `vault/prototypes/cycle132_multistep_comb_thermophoresis_proto.nim`.
- **Done: Cycle 133 (Slot 1) — Per-Band Spectral Complex Refractive Index $(\eta_b, k_b)$, Selective Coatings & Spectral Soot-Fouling Coupling:** Answered in `134-spectral-fresnel-selective-coatings.md` and verified in `vault/prototypes/cycle133_spectral_fresnel_selective_proto.nim`.
- **Done: Cycle 134 (Slot 2) — Build Slice 34 Pre-Flight Spec Freeze & Live Combined Prototype:** Frozen in `135-slice34-preflight.md` and verified live in `vault/prototypes/cycle134_slice34_preflight.nim` (caught 10 live-code integration traps, verified live Sinkhorn + unified Hottel Cholesky `maxWCE=5.262e-14` / `maxRec=0.0` / `maxIsoQ=0.0 W`, `(0, 0)` steady-state allocs ARC & ORC, bitwise `S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2` hashes `0x93b48600d25b57fc` f64 / `0x8282cefca995eeb0` f32; Cartograph plan: upgrade `rheology3d` v1.15.0, `view-factor3d` v1.5.0, `pbf-fluid3d` v1.16.0, `fluid-coupling3d` v1.17.0).

## Archive: Cycles 128–131 (Build Slice 33 Research Notes)

- **Done: Cycle 128 (Slot 0) — Cavitation Erosion Pit-Damage Accumulation & Far-Field Monopole Acoustic Probes:** Answered in `129-cavitation-erosion-and-acoustic-probes.md` and verified in `vault/prototypes/cycle128_cavitation_erosion_acoustics.nim` (substep-resolved Keller–Miksis $I_{\text{signed}}$/$E_{\text{ac}}$/$S_{\text{peak}}$ curing `1,130.6x` macro-$\Delta t$ aliasing & `381x` RP overshoot; retarded-time linear-hat ISO 18405 hydrophone probes with exact ToF, $1/r$ peak, $+6.0206$ dB coherent vs $+3.0103$ dB incoherent gain; Schenke-conservative solid-angle projection including static walls + exact work-conserving Franc 2-stage incubation; `0 B` steady-state allocs, bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2` hashes `0x44fbdf9d9767f6f9` / `0xadbda390f0467066`; Cartograph plan: upgrade `universal-rheology3d-nim` v1.14.0 & `universal-fluid-coupling3d-nim` v1.16.0, extract `universal-acoustic-probe3d-nim` v1.0.0).
- **Done: Cycle 129 (Slot 1) — Anisotropic Rough-Specular Microfacets ($\alpha_x \ne \alpha_y$) & Angle-Dependent Grazing Fresnel $F(\theta_i)$ Radiative Enclosures:** Answered in `130-anisotropic-fresnel-microfacet-enclosures.md` and verified in `vault/prototypes/cycle129_aniso_fresnel_microfacets.nim` (pole-safe anisotropic GGX/Beckmann Heitz micro-walk with 16:1 lobe stretching `32.90x`/`100.87x` & `0` cap hits, overflow-free dielectric/conductor/Schlick Fresnel matching Walsh/Stern to `7.91e-16` & `k=0` continuity `2.22e-16`, patch-anchored tangent frames curing `1.596e-01` Duff-ONB rotation error to `1.110e-16`, Kirchhoff emission `w0 = 1 - fWalk0` curing `24.08%` naive-Lambertian reciprocity loss & `28.62%` smooth-`c` Sinkhorn distortion on rough cavity-trapping surfaces, exact reuse of Weighted Sinkhorn–Knopp & SPD Hottel–Gebhart Cholesky with `maxWCE=5.218e-14`/`maxRec=0.0`/`maxIsoQ=0.0 W`, `0 B` steady-state allocs, bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2` hashes `0x291ebc7d676c7d02` / `0xb02441c6a1911bb7`; Cartograph plan: upgrade `universal-view-factor3d-nim` v1.3.0 -> v1.4.0).
- **Done: Cycle 130 (Slot 2) — Build Slice 33 Pre-Flight Spec Freeze & Live Combined Prototype:** Frozen in `131-slice33-preflight.md` and verified live in `vault/prototypes/cycle130_slice33_preflight.nim` (caught 11 live-code integration traps including multi-step `max(r0, rMax)` collapse reservoir cutting $8\times \Delta t$ `E_ac` error from `3.908e-02` to `8.202e-10`, participating WSGGM + soot + mixed Constant/Fresnel `cEff` post-pass normalization at `maxWce=4.041e-14` / `maxIsoQ=1.439e-09 W` / `rot37Diff=1.665e-16`, `0 B` steady-state allocs, bitwise `S==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2` hash `0x0ba95df7ea8eaa2b`; Cartograph plan: extract `universal-acoustic-probe3d-nim` v1.0.0 and upgrade `rheology3d` v1.14.0, `view-factor3d` v1.4.0, `pbf-fluid3d` v1.15.0, `fluid-coupling3d` v1.16.0).

## Done: Cycles 136–139 — Build Slice 35 (Fouled-Wall Thermal Resistance & Burn-Off + Bubble-Cloud Acoustics & Secondary Bjerknes)

- **Done: Cycle 136 (Slot 0) — Coupled Soot-Fouling Conductive Thermal Resistance & Hot-Wall Oxidative Burn-Off:** Answered in `137-soot-fouling-thermal-resistance-and-burnoff.md` and verified in `vault/prototypes/cycle136_soot_fouling_thermal_burnoff_proto.nim` (ORNL Lance et al. 2009 `0.041 W/(m·K)` + Maxwell–Eucken porous $k_{\text{eff}}(\phi_s, T)$, cancellation-free SPD series `evalFouledRobinWallConductance`, NSC 1962 / Stanmore 2001 + Arthur 1951 $\text{CO}/\text{CO}_2$ 2-pass parallel burn-off, `0 B` allocs, bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2`).
- **Done: Cycle 137 (Slot 1) — Bubble-Cloud Acoustic Attenuation & Multi-Bubble Secondary Bjerknes Coupling:** Answered in `138-bubble-cloud-acoustics-and-secondary-bjerknes.md` (unified Commander & Prosperetti 1989 + Wood's Law dispersion with 3-regime overflow-/cancellation-free Prosperetti 1977 $\Phi(\omega)$ & Kahan stop-band complex sqrt, 3D Amanatides–Woo DDA acoustic ray-marching into `AcousticProbe3D`, exact momentum-conserving transient/harmonic Secondary Bjerknes & $\beta_{\text{rad}}$-clamped radial pressure focusing; audited `universal-acoustic-probe3d-nim` v1.0.0 -> v1.1.0; verified `0 B` allocs & bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2`).
- **Done: Cycle 138 (Slot 2) — Build Slice 35 Pre-Flight Spec Freeze & Live Combined Prototype:** Frozen in `139-slice35-preflight.md` and verified in `vault/prototypes/cycle138_slice35_preflight.nim` directly against live `src/nim_physics` (`rheology`, `view_factors`, `acoustic_probes`, `parallel/pool`, `determinism`); caught & resolved 8 live-code integration traps, verified `0 B` steady-state allocs (ARC & ORC) and bitwise `S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2` hashes (`0xb37e8618616f7f46` f64 / `0xa831cba644e0e4a9` f32).
- **Done: Cycle 139 (Slot 3) — Build Slice 35 Implementation:** Implemented Part A (fouled-wall conductive thermal resistance + hot-wall oxidative burn-off + optical regeneration) & Part B (bubble-cloud acoustic dispersion/attenuation + 3D DDA + Secondary Bjerknes coupling) across `rheology.nim`, `acoustic_probes.nim`, `pbf_solver.nim`, `multiphysics_world.nim`, and all 4 upgraded Cartograph widgets (`universal-rheology3d-nim` v1.16.0, `universal-acoustic-probe3d-nim` v1.1.0, `universal-pbf-fluid3d-nim` v1.17.0, `universal-fluid-coupling3d-nim` v1.18.0); verified 36/36 `nimble test` suites (590 `[OK]`, 0 `[FAILED]`), `0 B` / `(0, 0)` steady-state allocs, and bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2` hashes (`0xfb38a29effffb2a5` f64 / `0x4d9c3a115323df51` f32). Recorded in `140-slice35-build-results.md`.

## In Progress: Cycles 140–143 — Build Slice 36 (Broadband Multi-Band Acoustics & Spectral PSD + Wall-Cake Spallation)

- **Done: Cycle 140 (Slot 0) — Multi-Frequency Broadband Acoustic Attenuation & Spectral Hydrophone PSD:** Answered in `141-broadband-acoustics-and-spectral-psd.md` and verified in `vault/prototypes/cycle140_broadband_acoustics_psd_proto.nim` (IEC 61260-1 / ISO 18405 base-10 decidecade/octave `AcousticBandBank[T]`, flat-SoA band-voxel cache with causal $c_{\text{arr},b} = \min(c_{\text{ph},b}, c_L)$ curing stop-band $c_g<0$/$c_{\text{ph}}>c_L$ anomalies, single-pass multi-band 3D DDA **37.72×–41.20×** faster than 16× single-band traversals with `2.303e-16` f64 / `1.132e-08` f32 accuracy, exact `-242.97 dB` Minnaert screen notch vs `-234.69 dB`/`+7.70 dB` single-carrier pitfall, zero-alloc radix-2 FFT + Welch Hann PSD + ISO 18405 band integration with `Rect=6.125e-16`/`Hann=1.225e-15`/`BandSum=0.000e+00` Parseval, `0 B` / `(0, 0)` steady-state allocs, bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2` hashes `0xdbbf494451361d09` f64 / `0xb7ce0723197ad88d` f32; Cartograph plan: extract NEW `universal-spectral-psd-nim` v1.0.0, upgrade `universal-acoustic-probe3d-nim` v1.2.0 & `universal-fluid-coupling3d-nim` v1.19.0).

- **Done: Cycle 141 (Slot 1) — Dynamic Wall-Cake Spallation, Mechanical Shear Erosion & Thermal-Shock Delamination:** Answered in `142-wall-cake-spallation-and-shear-erosion.md` and verified in `vault/prototypes/cycle141_wall_cake_spallation_proto.nim` (zero-new-CSR local wall-shear estimator with Couette `5.329e-16` f64 / `3.725e-08` f32 & grazing clamp; unified Partheniades 1965 / Kern–Seaton 1959 / combined flake spallation + Sluder/Lance mud-cracking + Loo–Bridgwater 1985 thermal-shock $\xi_{\text{th}} = G_{\text{th}}/G_c$ via exact affine exponential-Euler; deterministic 2-pass parallel `applyWallSootSpallationSubstep` with `fvCap` capacity-limited `sootFv`/`partFv` re-entrainment `volConsErr=3.309e-16` f64 / `1.178e-07` f32, full-inertial-mass entrainment drag `momConsErr=0.000e+00` f64 / `4.348e-09` f32, **13.19×** $G_{\text{eff}}$ & optical restoration, `0 B` / `(0, 0)` allocs, bitwise `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2` hashes `0xc1ea24690845f12f` f64 / `0x2358fd87e7091ebe` f32; Cartograph plan: upgrade `universal-rheology3d-nim` v1.17.0 & `universal-pbf-fluid3d-nim` v1.18.0).

- **Done: Cycle 142 (Slot 2) — Build Slice 36 Pre-Flight Spec Freeze & Live Combined Prototype:** Frozen in `143-slice36-preflight.md` and verified live in `vault/prototypes/cycle142_slice36_preflight.nim` directly against live `src/nim_physics` (`rheology`, `acoustic_probes`, `view_factors`, `parallel/pool`, `determinism`); caught & resolved **11 live-code integration traps** (3 `pbf_solver` substep paths + pre-thermal ordering, lazy clean-fluid `sootFv`/`partFv`, live `aPatch`/`pMass`/`rheoMuEff` parity, full-inertial-mass drag `momErr=1.176e-16`, optional isothermal `staticBoundaryTemp`, self-contained `AcousticProbe3D` v1.2.0 band fields, Blake 1986 broadband weights `wSumErr=1.110e-16`, zero-alloc `MultiPhysicsCoupler` broadband scratch, Cartograph widget isolation via `extractProbeWaveform`, live `BubbleDispersionResult` `alphaAtt`/`zProbe`, and solid-column `delta_s = V/A` optical restoration `0.2207 -> 0.5453` + `1.91x` thermal conductance); verified `(0, 0)` / `0 B` steady-state allocs (ARC & ORC) and bitwise `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2` hashes (`0xfa1579fb39086177` f64 / `0xb13dafd23b6adf2b` f32).

## Queued Next (Cycle 143 Slot 3 — Build Slice 36 Implementation)

- **Build Slice 36 Implementation:** Execute frozen spec from `143-slice36-preflight.md` across `src/nim_physics/fluid/{spectral_psd,acoustic_probes,rheology,pbf_solver,multiphysics_world}.nim` and `tests/test_slice36_broadband_spallation.nim`, extracting NEW `universal-spectral-psd-nim` v1.0.0 and upgrading `universal-acoustic-probe3d-nim` v1.2.0, `universal-rheology3d-nim` v1.17.0, `universal-pbf-fluid3d-nim` v1.18.0, and `universal-fluid-coupling3d-nim` v1.19.0; verify full `nimble test` (37/37 suites) + `(0, 0)` steady-state allocs + bitwise determinism.


Prioritized queue mapped onto the hourly 3:1 loop (`slot = cycle mod 4`; slots 0–2 research, slot 3 build).

## Done: Cycle 1 (Slot 1) — Symplectic integrators & rotational kinematics

Answered in `002-integrators-and-rotational-dynamics.md`; Build Slice 2 spec ready.

## Done: Cycle 2 (Slot 2) — Collision & broadphase architecture

Answered in `003-collision-and-broadphase.md`; Build Slice 3 spec ready.

## Done: Cycle 3 (Slot 3) — Build Slice 1

Implemented Layer 0 math (`src/nim_physics/math/{scalar,vec3,mat3,quat,transform,aabb,inertia}.nim`), verified all §10 invariants across float32/float64 under `--mm:arc` and `--mm:orc`, and extracted `universal-quat3d-nim` and `universal-aabb3d-nim` to Cartograph. Recorded in `004-slice1-build-results.md`.

## Done: Cycle 4 (Slot 0) — Rigid body storage & memory layout

Answered in `005-rigid-body-storage-and-memory-layout.md` (generational 64-bit handles, Box2D-v3-style 3-tier hot/cold split, Nim 2.4.4 ARC empirical benchmark showing Hot/Cold AoS beats both Fat AoS and full SoA).

## Done: Cycle 5 (Slot 1) — Constraint solver architecture & speculative contacts

Answered in `006-constraint-solver-architecture.md` (`TGS_Soft` / Soft Step with per-substep warm starting, Ross Nordby mass-independent soft constraints, `deltaPos` precision, isotropic 2D Coulomb disk friction, speculative contacts default + opt-in linear-cast CCD; empirically benchmarked in Nim 2.4.4 ARC against PGS+Baumgarte, PGS+NGS, and XPBD).

## Done: Cycle 6 (Slot 2) — Determinism & Build Slice 2 Pre-Flight

Answered in `007-determinism-and-slice2-preflight.md` (Box2D v3 / Jolt / Rapier determinism synthesis, empirical Nim 2.4.4 + GCC 14.2.0 FMA contraction test proving `-ffp-contract=off` yields bitwise identity across Debug/Release/Danger/`-march=native`, canonical FNV-1a float state hashing, and finalized Build Slice 2 pre-flight checklist).

## Done: Cycle 7 (Slot 3) — Build Slice 2

Implemented Layer 1 (`config.nims`, `src/nim_physics/{determinism,integrators,rotation_dynamics}.nim`, `tests/test_integrators_and_rotation.nim`), verified all I-1..I-5, R-1..R-7, D-1..D-3 invariants across f32/f64/ARC/ORC and bitwise Debug/Release/`-march=native` equality, and extracted `universal-fp-state-hash-nim`, `universal-symplectic-integrators-nim`, and `universal-rigid-rotation-nim` to Cartograph. Recorded in `008-slice2-build-results.md`.

## Done: Cycle 8 (Slot 0) — Islands, sleeping & graph-colored SIMD batches

Answered in `009-islands-sleeping-and-graph-coloring.md` (Union-Find vs Box2D v3 persistent islands, Jolt 3-point bounding-sphere per-island sleeping, Box2D v3 24-color bitmask graph coloring with static-last priority, and Nim 2.4.4 ARC empirical benchmarks showing naive `array[4, T]` auto-vec is slower than scalar-colored while proving `0.000e+00` bitwise equivalence).

## Done: Cycle 9 (Slot 1) — Soft bodies (XPBD), two-way rigid–soft coupling & force fields

Answered in `010-soft-bodies-xpbd-and-fields.md` (Small Steps XPBD vs multi-iteration, local-origin `deltaPos` precision at `1e6 m`, signed tet volume vs Jolt's unsigned inversion explosion, Stable Neo-Hookean, dihedral bending + LRA, Müller 2020 two-way rigid–soft coupling, conservative vs non-conservative force fields).

## Done: Cycle 10 (Slot 2) — Build Slice 3 Pre-Flight (Collision & Broadphase)

Answered in `011-collision-slice3-preflight.md` (Catto 2025 single-descent greedy SAH + local SAH rotations, empirical Nim 2.4.4 EPA `float64` polytope promotion & local-origin shift benchmark achieving 800/800 convergence, finalized `src/nim_physics/collision/` API & C-1..C-9 tolerances, Cartograph search & extraction plan).

## Done: Cycle 11 (Slot 3) — Build Slice 3

Implemented Layer 2 (`src/nim_physics/collision/{shapes,broadphase,manifold,gjk_epa,analytic}.nim`, `tests/test_collision.nim`), verified C-1..C-9 across f32/f64/ARC/ORC/Release/`-march=native`, and extracted `universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, and `universal-contact-manifold3d-nim` to Cartograph. Recorded in `012-slice3-build-results.md`.

## Done: Cycle 12 (Slot 0) — Contact Cache, Tangent Re-Projection, Isotropic Friction & TGS_Soft Restitution

Answered in `013-contact-cache-friction-and-restitution.md` (double-buffered sorted-merge contact cache 6.71× faster than Table+sort, Duff 2017 ONB equator-flip fix via world-space tangent impulse re-projection, 2×2 block + 2D Coulomb disk friction eliminating -29.6% / 11.6° box-clamp error, and single-shot rigid-mass restitution in `TGS_Soft`).

## Done: Cycle 13 (Slot 1) — Raycast, Convex-Sweep (Linear-Cast CCD) & Core Joints in TGS_Soft

Answered in `014-raycast-sweep-ccd-and-core-joints.md` (IEEE-754 safe + Ize 2013 watertight ray–AABB slab test, ordered closest-first BVH raycast & Minkowski-inflated sweep cutting node visits 2.27× with 0 mismatches, van den Bergen 2004 GJK-Raycast convergence profile & analytic fast-paths, and `TGS_Soft` Distance / 3×3 Ball-Socket / 5-DOF Hinge joints with per-substep anchor updates).

## Done: Cycle 14 (Slot 2) — Build Slice 4 Pre-Flight (Dynamics, Solver & Queries)

Answered in `015-dynamics-slice4-preflight.md` (end-to-end 3D `TGS_Soft` prototype against real Layer 0–2 modules; caught 4 critical integration traps including `iCoeff * normalImpulse` units, post-substep restitution placement, speculative warm-start gating, and dynamic speculative margin; finalized `collision/queries.nim` + `dynamics/*.nim` API spec, calibrated `DYN-1..DYN-10` / `Q-1..Q-3` / `J-1..J-3` tolerances, and Cartograph widget plan).

## Done: Cycle 15 (Slot 3) — Build Slice 4 Implementation
- **Cycle 15 (Slot 3):** Implement `collision/queries.nim` and `dynamics/{arena,islands,graph_color,sleeping,contact_cache,joints,solver,world}.nim`, verify `DYN-1..DYN-10`, `Q-1..Q-3`, `J-1..J-3` via `nimble test` across `float32`/`float64`/ARC/ORC/Release/`-march=native`, and extract 4 Cartograph widgets (`universal-gen-arena-nim`, `universal-union-find-nim`, `universal-graph-coloring-nim`, `universal-onb3d-nim`).

## Done: Cycle 16 (Slot 0) — Layer 5 mesh topology, Stable Neo-Hookean rest stability/inversion & XPBD cloth bending

Answered in `017-soft-mesh-topology-neohookean-bending.md`. Build Slice 5 chosen as Layer 5 Soft Bodies (parallel dispatch deferred as performance-only). Findings: `γ = 1 + μ/λ` mandatory (γ = 1 collapses unloaded ν = 0.3 cube through inversion); SNH & signed volume recover inverted tets from −2·6V₀ where unsigned fails; ν ≤ 0.25 resting cubes collapse laterally on frictionless floors (prevented by friction or 10× E); isometric bending ~2.3× cheaper than dihedral with comparable drape; `acos` dihedral ill-conditioned near flat in f32.

## Done: Cycle 17 (Slot 1) — Two-way rigid–soft coupling, Coupled 2×2 SNH stability & self-collision broadphase

Answered in `018-soft-rigid-coupling-snh-coupled-and-self-collision.md`. Coupled 2×2 Block SNH eliminates Cycle 16's rest-state drift to machine epsilon (`5.4e-17 m` f64, `5.1e-8 m` f32); exact continuum proof shows `Ψ(0) - Ψ(I) = (λ - μ)/2 < 0` for `ν < 0.25` (root cause of low-ν collapse); verified analytic soft-vertex vs `ConvexShape` narrowphase, Müller 2020 / Jolt two-way coupling (`|dP| = 0`, `|dL| = 7.97e-17` single impulse), interleaved positional Coulomb friction on 20° ramp, and Flat 3D Spatial Hash (2.28×–3.09× faster than `DynamicBvh` for uniform-radius self-collision).

## Done: Cycle 18 (Slot 2) — Force fields, singularity-free dihedral bending & Build Slice 5 Pre-Flight

Answered in `019-fields-dihedral-and-slice5-preflight.md`. Singularity-free signed-`atan2` dihedral bending cuts `float32` flat-angle FD error by $3.4 \times 10^{13}\times$ (`8.678e-05` vs `2.971e+09`, `symErr = 0`, `|L| = 0`); diagnosed Cycle 16's `f32` isometric FD error as step-size cancellation (`f32` vs `f64` analytical grad `2.598e-08`); verified compile-time split `ConservativeField[T]` (`Yoshida4` 100 s `max|dE/E0| = 5.492e-07`) and `DissipativeField[T]` (quad-drag `relErr = 6.448e-11`, buoyancy `absErr = 0.0`); froze Build Slice 5 API, `S-1..S-9` tolerances, and Cartograph extraction plan.

## Plan: Cycle 19 (Slot 3 — Build Slice 5 Implementation)
- **Cycle 19 (Slot 3):** Implement `src/nim_physics/soft/{mesh,spatial_hash,constraints,soft_body,xpbd,coupling}.nim` and `src/nim_physics/fields/fields.nim`, verify `S-1..S-9` via `nimble test` across `float32`/`float64`/ARC/ORC/Release/`-march=native`, and extract 3 Cartograph widgets (`universal-spatial-hash3d-nim`, `universal-snh-xpbd-nim`, `universal-cloth-bending-nim`).

## Discovered in Cycle 0

- Existing `Vec3.normalize` overflows/underflows for extreme magnitudes and hides degenerate zero input — address in Slice 1 (note 001 §2.1).
- `epsilon` lives in `std/fenv`, not `std/math`, in Nim 2.4.4.
- Quaternion component order differs between engines (Jolt/Bullet/glam/glTF vector-first vs MuJoCo scalar-first) — relevant for any future MJCF import.

## Discovered in Cycle 1

- Build order: Slice 2 (integrators, rotation dynamics) depends on Slice 1 `Quat`/`Mat3`; cycle 3 builds Slice 1, cycle 7 should build Slice 2 unless collision (note 003) is judged more urgent.
- ~~Yoshida4 takes negative substeps: define how it may interact with force fields that have state (springs with damping, contacts) — likely forbid outside conservative fields.~~ — resolved in Cycle 9 (note 010 §6): force fields split into conservative vs velocity-dependent/dissipative; `Yoshida4` restricted to conservative fields.
- Does `gmImplicitEuler` with 2–3 Newton iterations materially reduce the |L| loss seen with 1 iteration (0.727 after 100 s)? Measure in Slice 2.
- Splitting mode with external torques and contacts: Strang half-kicks around the free flow — confirm order 2 and interaction with the velocity-level constraint solver.
- Buss 2000 higher-order rotation integrators: worth comparing against splitting for scientific mode later.

## Discovered in Cycle 2

- Build Slice 1 (Cycle 3) Cartograph extraction: `cartograph notes --language nim --domain universal` requires pure `func`, `std/` imports, no `echo`/`quit`/FFI/globals, and generic naming with zero widget-to-widget dependencies — design Slice 1 math modules cleanly so a self-contained widget (e.g. `universal-quat3d-nim` or `universal-aabb3d-nim`) extracts cleanly.
- ~~Convex-hull EPA horizon robustness in `float32`: evaluate whether promoting internal EPA polytope arithmetic to `float64` (even in `float32` worlds) eliminates coplanar horizon failures at negligible cost.~~ — resolved in Cycle 10 (note 011 §3): `float64` polytope promotion gives 17.8× mean / 65.1× max error reduction on thin slabs for +7–16% runtime, paired with mandatory local-origin shifting (6,774× gain at `10,000 m`) and strict CCW horizon winding.
- ~~Speculative contacts vs continuous collision detection (CCD / conservative advancement)~~ — resolved in Cycle 5 (note 006 §4): speculative contacts native in `TGS_Soft` by default, opt-in linear-cast CCD for extreme speeds.

## Discovered in Cycle 3 (Build Slice 1)

- Nim generic early-binding collision: when module name matches a constructor proc name (e.g. module `vec3` and `func vec3*`), calling `vec3[T](...)` inside a generic proc resolves to the module symbol (`void`). Always rely on argument type inference (`vec3(T(1), ...)`) in generic code.
- In `M-A6` (AABB surface area under translation), shifting thin random boxes by `|shift| >> extent` causes subtraction cancellation in `(max+s)-(min+s)` (~9u error). Broadphase code should store/update fat AABBs cleanly and avoid unnecessary origin shifts.

## Discovered in Cycle 4

- Nim 2.4.4 ARC/GCC 14.2.0 empirical result: full SoA (`seq[T]` per component) was 0.52x–0.82x slower than Fat AoS on both streaming integration and random PGS sweeps due to 4x cache-line fanout on random access and `seq` pointer aliasing; Hot/Cold Split AoS (`BodyState[T]` <= 64 B in f32) won every test (1.10x–2.18x over Fat AoS).
- Future SIMD belongs in graph-colored wide constraint batches (gather/solve/scatter into `Vec3W`), not global SoA body storage (Box2D v3 model).
- Cartograph extraction candidate for Layer 3: `universal-gen-arena-nim` (generic generational handle arena + dense swap-remove sparse set).

## Discovered in Cycle 5

- Per-substep warm-starting trap in `TGS_Soft`: caching full-step accumulated impulse across 4 substeps and warm-starting substep 0 without scaling by `1/substeps` injects 4× excess impulse (`KE = 1.46e-2 J` jitter); warm-starting per-substep impulse drops resting `KE` to `5.94e-29 J` (`float64`).
- `PGS+Baumgarte` blew up on the 100:1 heavy-on-light stack (`KE = 1.06e+03 J`), whereas `TGS_Soft` (4 substeps, 60 Hz, $zeta=1.0$) held `maxPen = 6.97 mm` and `KE = 7.96e-15 J` with zero separate NGS position solver.
- Cartograph extraction candidates for Layer 4: `universal-onb3d-nim` (Duff et al. 2017 branchless ONB) and `universal-soft-constraint-nim`.

## Discovered in Cycle 6

- On Nim 2.4.4 + GCC 14.2.0 (x86-64), `-d:release --passC:"-march=native"` silently contracts `a*b + c` into FMA and diverges bitwise from Debug/Release; adding `--passC:"-ffp-contract=off"` restores 100% bitwise equality across Debug, `-d:release`, `-d:danger`, and `-march=native` for both `float32` and `float64`.
- Cross-platform bitwise determinism (Tier 2) will eventually need pure-Nim `sin`/`cos`/`atan2`/`acos` behind `math/scalar.nim` (`sqrt` is already IEEE-754 exact across platforms).

## Discovered in Cycle 8

- Nim 2.4.4 + GCC 14.2.0 does not profitably auto-vectorize naive `array[4, T]` gather-solve-scatter constraint kernels (0.73×–0.84× in f32, 0.22×–0.77× in f64 on baseline SSE2), independently reproducing Erin Catto's Box2D v3 finding; future SIMD batching must use explicit SSE2/AVX2/NEON intrinsics on full 3D 4-point contact manifolds.
- Dynamic–static constraints should be colored into reserved high-index priority colors (`20..22` out of `24`) so ground/wall contacts solve last in Gauss-Seidel order, reducing floor push-through.
- Cartograph extraction candidates for Layer 3: `universal-union-find-nim` and `universal-graph-coloring-nim`.

## Discovered in Cycle 9

- Jolt's `SoftBodyMotionProperties::ApplyVolumeConstraints` uses unsigned `abs(6V) - 6V0` without a gradient sign: empirical Nim 2.4.4 tests show it traps inverted tets at `-1.0 * 6V0` and explodes to `-2.64e+13` at `-1.2 * 6V0`. Signed `6V - 6V0` (and Stable Neo-Hookean) recovers cleanly to `+1.0000` from all collapsed/inverted states.
- Local-origin `deltaPos` vertex storage is mandatory for `float32` soft bodies at large world offsets (`1e6 m`: absolute coords lose 4 orders of magnitude in velocity accuracy, `3.983e-01 m/s` vs `3.120e-05 m/s`).
- Cartograph extraction candidates for Layer 5: `universal-xpbd-constraints-nim` and `universal-force-fields-nim`.

## Discovered in Cycle 10 (Build Slice 3 Pre-Flight)

- EPA `float64` polytope promotion alone does not protect `float32` shapes far from the origin (`10,000 m` still loses `4.79e-4 m` if support points are formed in world coords); local-origin shifting (`centerA = 0`) is mandatory and restores `7.07e-8 m` mean accuracy.
- Flipping new EPA horizon face normals via `if dot(n, v0) < 0` corrupts grazing-contact hulls (`maxErr = 1.82 m`); EPA must seed strictly from GJK's origin-containing simplex, orient initial tet faces outward from the interior centroid, and preserve CCW horizon winding `(u, v, w)`.
- Cartograph extraction targets for Build Slice 3 (Cycle 11): `universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, and stretch `universal-contact-manifold3d-nim`.

## Discovered in Cycle 11 (Build Slice 3)

- Layer 2 (`collision/`) is complete and bitwise-deterministic across ARC/ORC/Release/`-march=native`.
- Next major milestone for Cycles 12–15: **Build Slice 4 (Layer 3 Rigid Body World & TGS_Soft Constraint Solver)** — combine Hot/Cold Split AoS storage (Note 005), TGS_Soft mass-independent soft constraints + speculative contacts (Note 006), and islands/sleeping/graph-coloring (Note 009) with Layer 2's `DynamicBvh` and `ContactManifold`.
- Remaining open questions to research in Cycles 12–14 before Build Slice 4:
  - Raycast & convex-sweep (linear-cast CCD) queries on `DynamicBvh` + GJK conservative advancement.
  - Persistent contact-manifold warm-start cache (`BodyPair -> ContactManifold[T]` keyed by `featureId`, impulse transfer + stale contact eviction).
  - Exact Build Slice 4 module layout, TGS_Soft resting-stack / restitution / friction / mass-ratio invariant tolerances, and Cartograph widget plan (`universal-gen-arena-nim`, `universal-union-find-nim`, `universal-graph-coloring-nim`).

## Discovered in Cycle 12

- Duff et al. (2017) branchless ONB flips `t1`/`t2` across `n.z = 0` (`dot(t1Old, t1New) = -0.9231`): raw scalar tangent warm-starting injects an `8.00 N·s` reversal error on a `4.08 N·s` impulse; world-space tangent re-projection eliminates it (`6.28e-16 N·s` on 5° tilt).
- Independent 1D tangent box clamping causes `-29.62%` stopping-distance error at 45° and `11.61°` trajectory curvature at 30°; coupled 2D Coulomb disk clamping achieves `0.000°` path deviation across all azimuths.
- Soft-bias restitution inside `TGS_Soft` loses >50% of rebound height (`e = 1.0 -> h1/h0 = 0.463`); single-shot rigid-mass restitution gated by `vn0 < -1.0 m/s` hits `0.985` while resting stacks settle to `1.19e-27 J`.
- Double-buffered sorted-merge contact cache is 6.71× faster than `Table` + canonical re-order on 5,000 active pairs (`0.0645 ms/frame`) with guaranteed 0-bit determinism.

## Discovered in Cycle 13

- Naive `invDir = 1 / dir` ray–AABB slab tests miss 100/100 axis-aligned face rays (`dir.i == 0, orig.i == b.min.i`) due to `0 * Inf = NaN`; explicit `d == 0` handling + Ize (2013) `1 + 2*gamma_3` padding hits 100% with 0 misses across 20,000 shared-edge seam rays.
- van den Bergen (2004) GJK-Raycast converges in 6 iterations (0.000e+00 error) on box–box polytopes, but creeps to 34–61 iterations on smoothly curved sphere–sphere sweeps under `eps^2` stopping; analytic sphere/capsule fast-paths + `distTol = 1e-4 m` cut curved iterations to 13–21.
- Freezing joint anchors `r_A, r_B` across `TGS_Soft` substeps causes a 688% energy blow-up on a simple pendulum (`|ΔE/E| = 6.876`); recomputing `r_A, r_B` per substep cuts drift 3.2× and bounds energy error to `0.084–0.095`.
- Coupled 3×3 block solve for Ball-Socket/Hinge linear DOFs is both 1.80× tighter in drift (50:1 mass ratio) and 1.31–1.40× faster than 3 sequential 1D scalar rows.
- Cartograph extraction candidates for Cycle 15: `universal-ray-aabb-nim` / `universal-gjk-raycast3d-nim` and `universal-soft-joints3d-nim`.

## Discovered in Cycle 14

- Optional scientific-mode per-substep lever-arm refresh (`rA = midCur - (posA + deltaPosA)` inside `solveContacts`) to reduce free-space 3D off-center collision `|ΔL|` from `~4.8e-2` down to machine epsilon when exact angular momentum conservation during penetration is required.

## Discovered in Cycle 15 (Build Slice 4)

- Speculative-contact restitution pre-impact velocity: when `speculativeMargin > 0` with velocity-scaled `pairSpec`, `vn0` is sampled before the final frame's gravity acceleration; evaluate predicting impact speed or gating restitution on `sep0 <= 0` so `e^2` bounce height is exact even with speculative contacts active.
- Parallelism & SIMD over `lastIslands` / `lastColors`: `PhysicsWorld` computes canonical islands and 24-color edge buckets each frame; benchmark multi-threaded island dispatch and wide-4 SIMD contact solving.
- Layer 5 Soft Bodies & Fields (Build Slice 5): finalize pre-flight spec for Small Steps XPBD cloth/tetrahedral meshes, Stable Neo-Hookean, two-way rigid–soft coupling, and force fields (building on Note 010).

## Discovered in Cycle 16

- Stable Neo-Hookean without the Smith rest-stability shift (`γ = 1`) shrinks an unloaded cube and at ν = 0.3 collapses through inversion (vol ratio −0.0446); `γ = 1 + μ/λ` keeps vol ratio ≥ 0.99898.
- Even stable SNH leaves residual rest motion after 1 s: up to 4.7e-4 m (f64) and 7.9e-3 m (f32) on a 1 m unloaded cube.
- Resting soft cubes with ν ≤ 0.25 on a frictionless floor collapse laterally to ~zero volume (ν = 0.2 half-width 0.0001 m); floor friction 0.5 or E = 1e6 prevents it; not cured by S = 80.
- `acos`-based dihedral bend gradients are ill-conditioned near flat in f32 (angle ≈ 3.1412 hinges); prefer signed `atan2`.
- Vertex-disjoint greedy coloring: cloth hinges 18 colors (408 and 3008 hinges), 5-tet n=4 mesh 34 colors.
- No Cartograph soft-body/XPBD/mesh widgets exist; `universal-graph-coloring-nim` only colors 2-endpoint edges (partial fit).

## Discovered in Cycle 17

- Coupled 2×2 Block SNH (Macklin & Müller 2021 §3.2) cancels sequential GS operator-splitting error identically at rest ($F = I$), reducing 1 s unloaded cube drift from `1.25e-4 m` to `5.4e-17 m` (f64) and `2.29e-3 m` to `5.1e-8 m` (f32) with identical 17-substep inversion recovery.
- Exact continuum SNH energy at $F = 0$ satisfies $\Psi(0) - \Psi(I) = (\lambda - \mu)/2$; for $\nu < 0.25$, $F = 0$ is strictly lower in energy than $F = I$, explaining Cycle 16's lateral collapse. Build Slice 5 must enforce $\nu \in [0.25, 0.499]$ (or clamp $\lambda_{\text{eff}} \ge \mu$) for SNH.
- Velocity-only friction on soft bodies creeps on inclined ramps; Müller (2020) §3.5 positional Coulomb friction requires 2 interleaved passes of SNH + normal projection per substep so upper-layer weight propagates into bottom-vertex normal penetration (`slideDist = 2.5 mm` at `μ = 0.5` vs `1.72 m` at `μ = 0.2` on a 20° ramp).
- Flat prefix-sum 3D Spatial Hash with timestamp deduplication (zero `Table` allocs) is 2.28×–3.09× faster than `DynamicBvh` for uniform-radius vertex self-collision ($N = 256\text{–}4096$, 100% exact pair match) and is a prime Cartograph widget candidate (`universal-spatial-hash3d-nim`).

## Done: Cycle 19 (Slot 3) — Build Slice 5

Implemented Layer 5 soft bodies (`src/nim_physics/soft/{mesh,spatial_hash,constraints,soft_body,xpbd,coupling}.nim`) and compile-time split 3D force fields (`src/nim_physics/fields/fields.nim`), verified all S-1..S-9 invariants across `float32`/`float64` and Debug/Release ARC/ORC (exact bitwise determinism), and extracted 3 validated Cartograph widgets (`universal-spatial-hash3d-nim`, `universal-snh-xpbd-nim`, `universal-cloth-bending-nim`). Recorded in `020-slice5-build-results.md`.

## Done: Cycles 20–22 (Slots 0–2) — Benchmark Suite, Deterministic Parallelism & Build Slice 6 Pre-Flight

Answered in `021-benchmark-suite-and-alloc-audit.md`, `022-deterministic-parallelism-and-hypergraph-coloring.md`, and `023-slice6-preflight-bench-parallel-spec.md`. Build Slice 6 spec, zero-alloc refactoring plan, PAR-1..5 / ALLOC-1..3 / BENCH-1..2 verification plan, and 3 Cartograph widget specs are finalized for Cycle 23.

## Post-Slice-6 Queue (Cycles 24–26 -> Build Slice 7)

1. ~~**Swept Thin-Shell / Cloth CCD:**~~ **Researched in Cycle 24 (`025-swept-thin-shell-cloth-ccd.md`)** — Capped-gap Additive CCD + fixed-stack Tight Inclusion oracle + `DynamicBvh3D` swept broadphase + momentum-conserving XPBD projection finalized for Build Slice 7 (`universal-thin-shell-ccd-nim`).
2. ~~**Wide-4 SIMD Constraint Kernels & Intra-Island Parallelism:**~~ **Researched in Cycle 25 (`026-wide-simd-and-intra-island-parallelism.md`)** — Explicit SSE2/AVX2 Wide-4 AoSoA `TGS_Soft` (3.00× f32, 2.10× f64) & SNH (1.51× f32) + intra-island graph-colored `ForkJoinPool` dispatch (7.65×–7.70× at T=8 on 1 giant island, 100% bitwise exact, 0 allocs/step) finalized for Build Slice 7 (`universal-simd4-nim`).

### Completed in Cycle 31 (`032-slice8-build-results.md`)
- All `S8-1..S8-8` gates and all 9 `nimble test` suites pass across `float32`/`float64`, Debug/Release, ARC/ORC, and `-d:useAvx2`.
- Cartograph widgets: created `universal-radix-sort64-nim` v1.0.0; upgraded `universal-fork-join-pool-nim` v1.2.0, `universal-dynamic-bvh3d-nim` v1.1.0, and `universal-gjk-epa3d-nim` v1.1.0.

## Next Queue (Cycles 32–34 -> Build Slice 9)

1. **Triangle-Mesh & Heightfield Static Terrain Collision (Layer 2 Midphase):** Static BVH triangle-mesh and heightfield shapes with internal-edge ghost-collision avoidance (Ericson / Jolt active-edge flags) and GJK/EPA + analytic sphere/capsule/box narrowphase.
2. **Articulated Multibody / Reduced-Coordinate Joints or Extended Joint Suite:** Prismatic (slider), fixed/weld, cone-twist/swing-twist ragdoll limits, and breakable joints in `TGS_Soft`.
3. **Residual Allocation Polish & Parallel Cloth CCD Benchmark:** Eliminate the remaining `0.60 allocs/step` in `rigid_ragdolls_8x6` and add multi-threaded `cloth_swept_ccd_par` (32×32 / 48×48) to `benchmarks/bench_suite.nim`.

## Done: Cycle 32 (Slot 0) — Static Triangle-Mesh Midphase, Watertight Ray–Triangle & Active Edges

Answered in `033-trimesh-bvh-midphase-and-active-edges.md`:
- Flat binned-SAH static BVH (`32 B` f32 / `56 B` f64 nodes, `B=12`, `maxLeafTris=4`) is **2.23×–3.14× faster** on AABB overlap queries than `DynamicBvh3D` (`205–370 ns/q` on 2k–50k tris, `exact = true`) at `20–24 B/tri` (`f32`).
- Woop–Benthin–Wald (2013) ray–triangle achieves **`0 / 100,000`** shared-edge seam misses (vs `3,863` f32 / `7,212` f64 for Möller–Trumbore) and is **faster** (`23.9 ns/pair` vs `31.1 ns/pair` in `f64`).
- Layering Jolt `ActiveEdges::FixNormal` + Terdiman/Jolt face-priority feature voiding eliminates ghost-collision launches (`2.985 m/s → 0.667 m/s = |g|dt`) and trailing-edge forward kicks (`Δvx: +0.0164 → +0.0001 m/s`, 19,900× cleaner than raw) while preserving 90° convex ledges.

## Done: Cycle 33 (Slot 1) — HeightField `O(1)` Midphase, Convex–Triangle Narrowphase & Ragdoll Alloc Audit

Answered in `034-heightfield-convex-tri-and-ragdoll-alloc-audit.md`:
- `HeightField[T]` uses **14.1×–19.7× less memory** (`2.02 B/tri` f32, `4.03 B/tri` f64) than `StaticBvh`, is **3.18×–7.89× faster** on `O(1)` AABB overlap (100% exact), **2.22×–2.72× faster** on 2D Amanatides–Woo DDA + Woop (2013) raycasts (`0/500` mismatches, `0/2,523` seam misses), and achieves **`0/7,938` mismatches** on analytical `O(1)` active edges at `0 B/tri` storage.
- Analytic Capsule–Tri parallel segment clipping yields stable **2-point** flat contacts; Box–Tri SAT+Clip is **2.71×–2.94× faster** than GJK+EPA (`334–353 ns` vs `956–980 ns`) while emitting full clipped face contacts; 15° normal-clustered 4-point reduction collapses 64 raw contacts on a 32-tri flat floor into **1 manifold (4 pts)** while preserving **2 manifolds (`dot=0.0000`)** in a 90° V-trough, all at **0 heap allocs**.
- `rigid_ragdolls_8x6` `0.60 allocs/step` diagnosed as 12 one-time `WorldScratch`/`ContactCache` first-impact growths at frame 24 (`deallocs=0`), plus latent `seq[seq[int32]]` shrink hazard in `islands.nim:127` and `world.nim:1325`; fixed by pre-reserving scratch buffers and monotonic high-water-marking.

## Done: Cycle 34 (Slot 2) — Build Slice 9 Pre-Flight Spec

Answered in `035-slice9-preflight.md`:
- Frozen exact APIs for `static_bvh.nim`, `heightfield.nim`, `tri_narrowphase.nim`, `PhysicsWorld` static terrain bodies (`createStaticTriMeshBody`, `createHeightFieldBody`), `reserveScratch`, and `cloth_swept_ccd_par` benchmark.
- Caught 6 live codebase integration traps before coding: `BodySim` `ColliderKind` + `destroyBody` swap-remove AABB, 28-28-8 `PairKey(lo, hi, clusterId)` + lexicographic cluster sorting, stride-4 parallel narrowphase + 1-to-1 `colorEdges` invariant, `ia < ib` terrain normal sign convention, `universal-contact-manifold3d-nim` v1.0.0 missing `*Into` procs, and `rigid_ragdolls_8x6` `reserveScratch` fix.
- Frozen `S9-1..S9-8` numerical invariant gates and Cartograph plan (upgrade `universal-contact-manifold3d-nim` -> v1.1.0; reuse `universal-gjk-epa3d-nim` v1.1.0 & `universal-aabb3d-nim`; extract `universal-static-bvh3d-nim` & `universal-heightfield3d-nim`).

## Done: Cycle 35 (Slot 3) — Build Slice 9

Completed in `036-slice9-build-results.md`:
- Implemented `static_bvh.nim`, `heightfield.nim`, `tri_narrowphase.nim`, and multi-manifold `PhysicsWorld` terrain integration (`ColliderKind`, 28-28-8 `PairKey`, stride-4 parallel narrowphase, `reserveScratch`, and latent `world.raycast` fixes).
- Verified 200/200 `nimble test` (10 suites), 14/14 Release ARC/ORC, and 66/66 `nimble bench_allocs` rows at `0.00 allocs/step` (including `rigid_ragdolls_8x6`, `terrain_heightfield_16b`, and `cloth_swept_ccd_par_24x24` with 100% bitwise hash equality across `T=1..8`).
- Upgraded `universal-contact-manifold3d-nim` to v1.1.0 and extracted/checked in `universal-static-bvh3d-nim` v1.0.0 and `universal-heightfield3d-nim` v1.0.0.

## Next Queue (Cycles 36–38 -> Build Slice 10)

1. **Extended Joint Suite & Articulated Multibody:** Prismatic (slider), fixed/weld, cone-twist/swing-twist ragdoll limits, breakable joints, or Featherstone reduced-coordinate articulated chains in `TGS_Soft`.
2. **Soft-Body vs Terrain (`StaticTriMesh` / `HeightField`) Coupling:** Colliding cloth and tetrahedral soft bodies against static triangle meshes and heightfields at zero steady-state allocations.
3. **`cloth_swept_ccd_par` Multi-Core Scaling Profile:** Diagnose and eliminate the flat `T=1..4` / `T=8` slowdown in `cloth_swept_ccd_par_24x24` while preserving 100% bitwise determinism and `0.00 allocs/step`.

## Done: Cycle 36 (Slot 0) — Extended Joint Suite in `TGS_Soft`

Answered in `037-extended-joint-suite-prismatic-weld-swing-twist-motors-breakable.md`:
- Weld = 3×3 point-to-point block + 3×3 angular block with **world-space** error `rotVec(c_B·conj(q0)·conj(c_A))`; cantilever sag mass-independent (1/10/100 kg): max anchor sep `2.0063e-3 m`, max angular error `3.4645e-3 rad` at 30 Hz; free welded pair `|ΔL|/|L0| = 3.46e-5` (f32) / `3.44e-5` (f64).
- Prismatic = 2×2 perpendicular block + angular lock + axial limits/motor/servo; velocity motor `1.500000 m/s`; servo reaches target with no overshoot; lateral-kick transient perp drift `0.116 m` (30 Hz) settling to `3.9e-3 m`; limit overshoot `1.87 cm` with rebound.
- Swing-twist limits need per-substep warm starting of limit impulses: `6 m/s` kick cone overshoot `106.96° → 12.72°`. Decomposition exact (≤ `3.4e-7` f32 / `5.6e-16` f64) but twist ill-conditioned near 180° swing (perturbation amplification `1.71 rad` at 0.01°).
- Breakable joints: static `|λ_last|/h = mg` exactly and substep-independent; impact spikes only visible in per-substep peak `|λ|/h` (`489.810 N` vs end-of-frame `9.810 N` for `Δv = -2 m/s`).
- Open for Slot 1/2: anchor-separation transient when limits engage (`0.105 m`), prismatic limit rebound, break threshold semantics (force vs impulse), 180° singularity policy, gravity-loaded twist excess with f32/f64 divergence.

## Done: Cycle 37 (Slot 1) — Coupled Schur-Complement Joints, Exact Analytical Swing-Twist Jacobians & Speculative Limits

Answered in `038-coupled-joints-exact-swing-twist-jacobians-and-speculative-limits.md`:
- Diagnosed `0.105 m` swing-twist anchor separation and `0.116 m` prismatic lateral drift as uncoupled effective-mass softening (`m r²/I = 38.5–151` drops effective `30 Hz` frequency to `2.4–4.8 Hz`). Exact Schur-complement coupling cuts Weld cantilever sag **7.27×** (`2.761e-4 m`, `0.000000 rad`), Prismatic lateral drift **33.8×** (`3.429e-3 m`, late `6.13e-20 m`), and Swing-Twist `6 m/s` kick anchor separation **19.0×** (`5.546e-3 m`, matching unlimited ball-socket `5.5455e-3 m`; `swExc = 0.74°`).
- Diagnosed `scGrav 80°×20°` `37°` twist excess, `+24.1 J` energy explosion, and `f32`/`f64` divergence: naive `rotate(cA·sw, x̂)` twist axis is off by **`25.54°`** at 50° swing and radial/chord ellipse axes violate `J ∥ ∇C`. Exact analytical Jacobians (FD-verified to `2.27e-10` / `7.37e-09`, zero Newton ellipse solver) give zero energy gain (`maxE = -0.004 J`), `sep = 0.7239 mm`, `swExc = 1.85°`, `twExc = 0.62°`, and 4-digit `f32`/`f64` identity.
- Box2D-v3-style speculative prismatic limits + `useBias = false` relaxation eliminate overshoot and rebound completely (`maxX = 0.500000 m`, `minAfterHit = 0.500000 m`, `finalVx = 0.000000`).

## Active Even Build Slice: Slice 40 (Creative Physics Exploration — 3D Lie-Theoretic XPBD Cosserat Rods)

- **Cycle 156 (Slot 0, Note 157) Done:** Researched $SE(3)$ Cosserat rod XPBD formulation, Cartograph audit, and 5 analytical benchmarks.
- **Cycle 157 (Slot 1, Note 158) Done:** Derived & verified exact $SO(3)$ Lie Jacobians, Steiner transverse rotary inertia (zero shear locking $L/r \in [10, 1000]$), $\mathbf{J}^{-1}$-preconditioned Catto implicit gyro, and piecewise-quadratic segment-vs-OBB narrowphase in live prototype.
- **Cycle 158 (Slot 2, Note 159) Done:** Froze NEW Cartograph `universal-cosserat-rod3d-nim` v1.0.0 + thin `cosserat_rod.nim` wrapper + `PhysicsWorld[T]` lockstep API; caught & resolved 7 live integration traps (deferred `deltaPos`/`deltaRotVec`, `f32` attached-body self-contact fight, Y-axis `skCapsule`, Gate 4 `37/18/18` ledger); verified live pre-flight prototype against `src/nim_physics` (`0` allocs, bitwise `ARC==ORC`). **Ready for Cycle 159 (Slot 3 — Build Slice 40).**

## Active Even Build Slice: Slice 42 (Creative Physics Exploration — 3D MLS-MPM Elastoplasticity & Two-Way Rigid Coupling)

- **Cycle 164 (Slot 0, Note 165) Done:** Researched 3D MLS-MPM (Hu 2018), APIC (Jiang 2015), Snow (Stomakhin 2013), Drucker–Prager Sand (Klár 2016), Von Mises $J_2$, and Signed 3×3 SVD; verified 5,008 adversarial SVD cases, free-space APIC momentum conservation, and Drucker–Prager cone projection in `cycle164_mls_mpm3d_proto.nim`; audited Cartograph (planned NEW `universal-mls-mpm3d-nim` v1.0.0, Gate 4 ledger `39/21`).
- **Cycle 165 (Slot 1, Note 166) Done:** Derived & verified exact momentum-conserving two-way rigid-body ↔ MLS-MPM coupling (`skSphere`, rotated `skBox`, rotated `skCapsule`; mass-ratio sweep `0.1..100`; gravity drop bed support), Stomakhin Snow impact, Von Mises ductile yielding, and 3D Drucker–Prager granular column collapse ($\phi_f \in \{20^\circ, 30^\circ, 40^\circ\}$) in `cycle165_mls_mpm3d_coupling_and_materials_proto.nim`; caught & fixed anisotropic gyroscopic $\mathbf{L}$ conservation, `signedSvd3` nested-closure heap allocations (`0` allocs under `--mm:arc` & `--mm:orc`), and 1-SVD/step post-G2P `particleTau` yield invariant.
- **Cycle 166 (Slot 2, Note 167) Done:** Audited live `world.nim`/`arena.nim`/`compound.nim`/`heightfield.nim` and caught 7 integration traps (island-parallel guard `world.nim:4362`, 7 substep hooks, live `deltaPos`/`deltaRotVec` snapshot, `isSensor`/`collisionMask`, `ckCompound` union & world-transformed O(1) `ckHeightField` SDFs, deferred `wakeIslandOf`, conditional `worldStateHash`); verified live pre-flight prototype `cycle166_slice42_preflight.nim` directly against `src/nim_physics.nim` (1-SVD/step yield compliance `<=1.55e-15`, `|dP|=2.57e-15`, `maxStepMpmDL=8.20e-16`, sleep wake, heightfield ramp, bit-exact `S==T1==T4==T8` & `ARC==ORC`, `0` allocs); froze `universal-mls-mpm3d-nim` v1.0.0, `mls_mpm.nim`, `examples/mls_mpm_granular_coupling.nim`, and 10-gate test plan `S42-1..S42-10`. **Ready for Cycle 167 (Slot 3 — Build Slice 42).**
- **Cycle 167 (Slot 3, Note 168) Done — Build Slice 42 Complete:** Shipped `universal-mls-mpm3d-nim` v1.0.0 (Gate 4 ledger `39/21`), thin live-importing `src/nim_physics/soft/mls_mpm.nim`, `PhysicsWorld[T]` lockstep coupling (all 7 substep sites + island-parallel guard + conditional `worldStateHash`), `examples/mls_mpm_granular_coupling.nim`, and 10-gate `tests/test_slice42_mls_mpm3d.nim` (20/20 `[OK]`, bit-exact `S==T1==T4==T8` & `ARC==ORC`, `0` steady-state allocs); **43/43 `nimble test` (640 `[OK]`, 0 `[FAILED]`)**, **6/6 `nimble examples`**, **`nimble verify_pkg` PASS**.
- **Next Odd Slice (Cycle 168+, Build Slice 43 — Hardening & Usability Track):** Hardening Backlog Item #3 — small-body CCD tunneling & 8-thread scaling regression.
- **Future MPM Backlog (Even Creative Track):** Parallel deterministic tile-reduction P2G/G2P for $> 50\text{k}$ particles and `ckTriMesh` BVH-accelerated SDF coupling.

## Active Even Build Slice: Slice 44 (Creative Physics Exploration — 3D Electromagnetics & Magneto-Mechanical Rigid-Body Dynamics)

- **Cycle 172 (Slot 0, Note 173) Done:** Researched 3D magnetostatics (Hanson–Hirshman segments, Smythe/Simpson AGM circular loops), Plummer-softened dipole–dipole, Reitz–Saslow thin-sheet eddy currents, Landau–Lifshitz §59 conducting-sphere braking, and Boris / Higuera–Cary charged-particle pushers; verified all 5 kernels in `cycle172_electromagnetics3d_proto.nim`; audited Cartograph (planned NEW `universal-electromagnetics3d-nim` v1.0.0, advancing Gate 4 ledger `39/21 -> 40/22`).
- **Cycle 173 (Slot 1, Note 174) Done:** Derived exact cancellation-free closed-form 3D Reitz–Saslow receding-image force/torque for arbitrary $(\mathbf{m}, \mathbf{v}_\parallel, v_n)$ (`maxRelF=4.35e-11`, `FD/FL err=3.55e-16` across $v/v_0 \in [0.01, 500]$) and exact analytical $\mathbf{J}_B = \nabla\mathbf{B}$ for dipoles, segments, and circular loops (with $O(\rho^2)$ near-axis Taylor branch); verified end-to-end `PhysicsWorld[T]` coupling in `cycle173_magnetomechanics_world_proto.nim` (`0 B` steady-state allocs, bit-exact `ARC == ORC`); caught 3 integration traps (substep hook + sheet softening, stiff sphere test window, open-segment curl).
- **Cycle 174 (Slot 2, Note 175) Done:** Audited live `world.nim` / `mls_mpm.nim` / `test_slice39` and resolved 5 integration traps (live substep pose/inertia, all 7 substep sites + `substepTeamWorker` barrier + island-parallel guard, awake-vs-sleeping dipole waking, dynamic coil/sheet Newton-III reactions, conditional `worldStateHash` + Gate 4 `39/21 -> 40/22`); verified all 5 adversarial sweeps across `f64`/`f32` & `ARC == ORC` in `cycle174_slice44_preflight_proto.nim`; froze `universal-electromagnetics3d-nim` v1.0.0 API, `fields/electromagnetics.nim`, `examples/magneto_mechanics.nim`, and 10-gate `S44-1..S44-10` test plan.
- **Cycle 175 (Slot 3) Next:** Build Slice 44 implementation — extract & check in `universal-electromagnetics3d-nim` v1.0.0, integrate `EmSystem[T]` into `PhysicsWorld[T]`, ship `examples/magneto_mechanics.nim` & `tests/test_slice44_electromagnetics3d.nim`, and pass all verification gates (`nimble test`, `nimble examples`, `nimble verify_pkg`, `nimble bench_allocs`).

---

## Build Slice 46 — 3D Brittle Fracture & Convex Voronoi (Cycles 180–183, Even Creative Physics Track)
- **Cycle 180 (Slot 0, Note 181) Done:** Selected 3D Brittle Fracture & Bounded Voronoi Fragmentation; verified exact half-space clipping (canonical-edge cache + 2D Andrew's monotone chain in Duff ONB), Voro++ radius-early-out ($K=64$ in `4.26 ms`, 100% Euler $\chi=2$), Kallay principal-axis recentering, Griffith energy budget, and $\mathbf{I}_{\text{parent}}^{-1}$ blast projection (`<= 6.6e-16` `f64`); audited Cartograph $\to$ planned NEW `universal-convex-fracture3d-nim` v1.0.0.
- **Cycle 181 (Slot 1, Note 182) Done:** Audited live `world.nim`/`shapes.nim`/`arena.nim`/`solver.nim` and Cartograph registry; verified end-to-end `BrittleFractureSystem[T]` coupling in `vault/prototypes/cycle181_fracture_world_proto.nim` across `f64`/`f32` & `ARC == ORC` (`8.29×` radial clustering, `dM/dP/dL <= 4.25e-16` `f64`, gen-0$\to$gen-1$\to$gen-2 falling glass slab with `cooldown=5`, `S==T1==T4==T8` hashes `0x4c68c84be56cc6a2` `f64` / `0x3e8a185f0ea9f0d3` `f32`, `(0, 0)` steady-state allocs); **caught 3 live traps** for Slot 2 pre-flight freeze: (1) TGS_Soft `substeps>1` speculative-contact `pt.normalImpulse` wipe $\to$ add `SolverPoint.frameNormalImpulse`, (2) `skConvexHull` `BodySim` value-copy `3 allocs/step` in `world.nim`/`solver.nim` $\to$ `addr` zero-copy, (3) `skinInset=0.0` default for exact angular momentum.
- **Cycle 182 (Slot 2, Note 183) Done:** Pre-flight spec frozen — resolved Trap #1 via existing `totalNormalImpulse` + restitution `dLambda` + `collectContactEvents` `max` (zero new solver fields), mapped all 4 `BodySim`/`ConvexShape` `unsafeAddr` zero-copy sites, verified 6-DoF zero-momentum blast projection (`|dP|=3.89e-16, |dL|=6.57e-16` `f64`), anchored static-to-dynamic wall fracture, conditional `worldStateHash`, `universal-convex-fracture3d-nim` v1.0.0 API, and 10-gate `S46-1..S46-10` test plan.
- **Cycle 183 (Slot 3) Next:** Execute Build Slice 46 (`universal-convex-fracture3d-nim` v1.0.0, `src/nim_physics/fracture/brittle_fracture.nim`, `world.nim`/`solver.nim`/`solver_simd.nim`, `examples/brittle_fracture.nim`, `benchmarks/bench_suite.nim`, `tests/test_slice46_brittle_fracture.nim`) and pass all gates + `nimble verify_pkg`.
