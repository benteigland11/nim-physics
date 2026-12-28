# 260 — Build Slice 65: NPHY v2 Snapshot Wave 4 (MPMS + GRAN) — BUILT

**Cycle 259 (Slot 3 — Build wake, Odd Hardening Track).** Implements the Note 259 frozen spec and closes Hardening Backlog #6 wave 4. All numbers below were measured on the box this wake (release test builds via the parallel runner unless noted).

## What was built
- **Cartograph widget `universal-mls-mpm3d-nim` v1.0.0 → v1.1.0** (`cg/universal_mls_mpm3d_nim/`): `resetGridStamps` for restore/rollback, opt-in `snapCount` for `addParticleBox` (eps-tolerant axis count, OQ-S65-1; default unchanged → OQ-S65-5). Widget tests extended; `cartograph validate` PASS; checked in (library now holds 1.0.0 in history and 1.1.0 current; `cg/` copy is byte-identical to the library source).
- **`dynamics/snapshot.nim`:** `ssMpm` (bit 11 → MPMS, rank 20) and `ssGranular` (bit 12 → GRAN, rank 21); encoders and staged, no-mutation decoders; new limits (MPM systems/particles/grid nodes, grains, history, planes); typed errors; coverage reports `{ssMpm, ssGranular}` without `sfPartial`. Only an anonymous aero wind proc still forces `sfPartial`.
- **`soft/mls_mpm.nim`:** `hashMpmSystem` now covers `particleTau` and the grid step stamp (hash gap closed).
- **`granular/dem.nim` + `world.nim`:** OQ-S65-3 cheap fix (S65-10) — rigid-wall history keys are remapped when `destroyBody` swap-removes a dense index and shifted when `addGranularPlane` inserts a plane; keys stay sorted.
- **Test amendments (Note 259 §7):** computed `firstFreeMaskBit` in tests 53/57/61/63 instead of literal bits 11/12. **Missed trap found this wake:** `test_slice64` S64-8 asserted `saveWorldBytes == seUnsupportedActiveSubsystem` for a granular world; now that GRAN exists it asserts `seOk` + `loadWorldBytes` + equal `worldStateHash` (stronger, not weaker). A dead `tauEq = … or true` local in test_slice65 was removed (it was discarded and never checked; S65-4 checks tau by replay).
- **Example `examples/snapshot_rollback_granular.nim`:** MPM + DEM scene; checkpoint at step 25 (192,919 bytes, subsystems {ssMpm, ssGranular}); run 1 and run 2 both reach hash 0xEA5007B6BE4D90C8 at step 85 (bit-exact in-place rollback). Encode median **770.5 µs**, decode median **8,132.3 µs** (15 reps, 205,743 bytes, release build).

## Verification — `tests/test_slice65_snapshot_wave4.nim` (10 gates × f64/f32 = 20 OK)
| Gate | f64 result |
|---|---|
| S65-1 round trip | 4 MPM materials (78,499 B), GRAN 144 grains/65 history (24,413 B), mixed (99,367 B), empty systems: resave bytes equal + hash equal for all |
| S65-2 replay through step() | fresh and in-place, 4 materials: 0/60 mismatches |
| S65-3 divergent in-place rollback | 0/40 divergent steps, 4 materials |
| S65-4 plastic tau into fresh world | kinds 1–3: 0/30 mismatches |
| S65-5 hash gap planted controls | +1 ULP tau, stepStamp+1, tauDirty flip all change the hash |
| S65-6 GRAN cadence/stats/pairs | pairs 79 = 79; rebuild counter preserved; 0/60 stats mismatches |
| S65-7 adversarial sweep | up to 4,096 MPM particles (1,207,691 B) and mixed saves at steps 0/1/37: all round-trip, 0 mismatches (sweep 34.4 s f64) |
| S65-8 corruption fuzz | MPMS 1,789 truncations + 512 bit flips, GRAN 1,786 + 512: bad=0; 22 targeted corruptions each map to the expected typed error with target unchanged |
| S65-9 coverage/mask bits | saveCheckpoint seOk, sfPartial=false; MPMS bit without chunk → seBadChunkLayout; anon wind → seUnsupportedActiveSubsystem / allowPartial sfPartial=true |
| S65-10 topology history fix | destroy floor: hist 76 → 48, moved-body keys match brute force, sorted; addGranularPlane shifts 28 body keys correctly |
f32 mirrors f64 (all PASS; e.g. MPMS fuzz bad=0, GRAN fuzz bad=0).

## Full suite (parallel `nimble test`, `tools/run_tests.nim`)
- First run: 66 files, 983 OK, **1 failure** (test_slice64 S64-8 stale refusal assertion — see above). Wall 685.1 s.
- After the amendment: **66 files, 985 `[OK]`, 0 failures, wall 576.4 s** (real 9 m 38.6 s). `tests/expected_ok.tsv` gains `test_slice65_snapshot_wave4	20`.

## Cartograph record
- Searched `.cartograph/library/universal/*`; departments: woodworking, modeling, modeling-sendcutsend-dfm-python (no physics department).
- **Reused:** universal-binary-codec-nim, universal-fp-state-hash-nim, universal-gen-arena-nim, universal-spatial-hash3d-nim, universal-hertz-mindlin-contact-nim.
- **Upgraded + checked in:** universal-mls-mpm3d-nim v1.1.0 (imported from `cg/` by `soft/mls_mpm.nim`).
- **Not extracted:** MPMS/GRAN chunk codecs are engine-specific.

## Open questions carried forward
- OQ-S65-4 (MPM encode throughput / bulk float array put), OQ-S65-5 (flip snapCount default).
- **OQ-S65-6 (new):** decode is ~10.6× encode in the example (8.1 ms vs 0.77 ms); profile the staged decoder (likely refPos rebuild / neighbour-list rebuild / per-value validation) before the next snapshot slice.
- **OQ-S65-7 (new, process):** spec freezes should grep the whole test tree for `seUnsupportedActiveSubsystem` assertions on the subsystem being covered (the S64-8 trap was missed by Note 259 §7).
