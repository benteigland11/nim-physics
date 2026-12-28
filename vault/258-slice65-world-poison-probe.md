# Note 258 — Slice 65 Probe (Cycle 257, Slot 1 — Odd Hardening Track): World-level poison probe, wall-history keys, encode cost, MPM box-count defect

**Date:** 2026-12-28 · **Probe:** `vault/prototypes/slice65_world_poison_probe.nim` (Nim 2.4.4, `-d:release`, f64 + f32, single run, ~3 min)

## 1. World-level poison probe (end-to-end `PhysicsWorld.step()`)
**Scene:** static floor, 2 dynamic boxes (0.4 kg and 0.05 kg), one MPM cylinder (256 particles, h = 0.05, initial v = 0.6 m/s, 4 material kinds), and 144 polydisperse grains (E × 1e-4) on a DEM plane that touch the 0.05 kg box and the floor box. substeps = 2, dt = 1/120.

**Method:** run 25 steps, deep-copy the world, then **poison every field Note 257 classifies as scratch or derived** in the copy:
- MPM: snapPos, grid M/P/V set to NaN; snapWoke set to 1.
- GRAN: force, torque, snapPos, bodyImpLin and bodyImpAng set to NaN; bodyTouched set to 1; garbage nKey/nSpring/nRoll; dtDem set to NaN with dtDirty = true.
- Apply the planned decode recipe: zero nodeStamp, clear activeNodes, rebuild the Verlet list from refPos with stats preserved.

Then step both worlds 40 steps and compare `worldStateHash` every step, plus raw MPM and granular arrays at the end.
| Case | first hash diff | MPM bit-eq | GRAN bit-eq (pos/vel/ω/history) | stats eq |
|---|---|---|---|---|
| elastic / snow / sand / von Mises × f64 | none in 40 steps | yes | yes | yes |
| same × f32 | none in 40 steps | yes | yes | yes |
**Conclusion:** the Note 257 classification holds end-to-end with two-way rigid coupling in all 8/8 cases. No coupling scratch carries state across steps: snapWoke and bodyTouched are rewritten at the top of every coupled substep (world.nim:6294, 6440).

## 2. Wall-history keys for rigid bodies
In `stepGranularSubstep` the rigid-wall key is `planes.len + ib`, where **ib is the dense arena index**, stored as `contactKey(a, -1 - wallKey)`. In the probe, 97 of 224 history entries (f64) and 94 of 212 (f32) are grain↔body springs, so this path is exercised.
- **For snapshots this is safe:** NPHY v2 serializes the slot table including `denseIdx` and `denseToSlot` (snapshot.nim:638–644, 1605–1615), so a restored world has the same dense order. Gate S65-2 already covers it.
- **Latent bug outside snapshots (OQ-S65-3):** history keys shift if a body is destroyed (swap-remove changes dense indices) or if `addGranularPlane` is called mid-simulation (shifts planeOff). A stale Mindlin or rolling spring then attaches to the wrong wall. Fix options: key on the body's stable slot index (gen-arena slot) offset past a plane range reserved at `addGranularSystem`, or clear the history entries of affected walls when a body is destroyed or a plane is added. Slice 65 could carry the cheap fix (clear on topology change) if time allows. Otherwise queue it.
- Decode validation (S65-8): for a negative-half key, the wall index must be less than `planes.len + arena.len` of the restored world.

## 3. Encode and restore cost (median of 10 steps / 20 encodes; one machine, one run)
| Scene | step | payload | encode proxy* | restore proxy** |
|---|---|---|---|---|
| f64 MPM only, 256 particles | 1223 µs | 74,756 B (292 B/particle) | 144.3 µs (**11.8 %** of step) | 44 µs (3.6 %) |
| f64 GRAN only, 1024 grains | 88,861 µs | 156,096 B | 338.0 µs (0.38 %) | 922 µs (1.04 %) |
| f32 GRAN only, 1024 grains | 86,196 µs | 80,416 B | 99.6 µs (0.12 %) | 655 µs (0.76 %) |
| f64 MPM 256 + GRAN 400 | 31,825 µs | 131,076 B | 210.0 µs (0.66 %) | 286 µs (0.90 %) |
\* Proxy: per-scalar `putFloat` of every serialized field, using the `universal-binary-codec-nim` writer.
\** Proxy: deep copy plus the poison/rebuild recipe. It is not the real decoder.

**Reading:** GRAN is negligible. MPM encode reaches about 12 % of a small MPM step (≈ 0.52 GB/s), the same order as S63-6 (EMAG restore at 13.75 %). It is acceptable for v1 because the gates are correctness gates. Queued as **OQ-S65-4**: a bulk little-endian path (`putBytes` over a contiguous `seq[MpmParticle[T]]` when the host is LE and the layout is packed) behind a fuzz-equivalent test, or a codec widget `putFloatArray`. The 1024-grain DEM step (≈ 87–89 ms) echoes OQ-S64-11 (DEM performance) and is unrelated to snapshots.

## 4. OQ-S65-1 root cause: `addParticleBox` floors a near-integer ratio
In widget `universal-mls-mpm3d-nim` v1.0.0, `addParticleBox` uses `int(floor((max - min) / spacing))` per axis. For a 0.3 m box at 0.025 m spacing the exact count is 12:
- **f64:** 0.7 − 0.4 and 0.6 − 0.3 give 0.29999…, so the ratio is 11.999… → 11. Result: 11³ = 1331 (**one layer short on every axis**).
- **f32:** two axes round to 12 and one to 11. Result: 12·12·11 = 1584.
So the particle count, and with it the total mass, depends on precision and on the box origin. This is a widget defect. **Fix in the planned v1.1.0** (with `resetGridStamps`): `n = int(floor(ratio + k·eps(T)·max(1, ratio)))` with a small k (e.g. 64), or `round` when |ratio − round(ratio)| ≤ tolerance. Add a widget test: f32 and f64 counts are equal for boxes whose sides are an integer multiple of the spacing at several origins.
**Fleet impact:** existing engine tests that assert exact particle counts or masses from `addParticleBox`/`addMpmBox` may change. Slot 2 must grep the tests for such literals and decide whether the fix is opt-in (new proc or a flag) or changes the default. Gates must not rely on the old count.

## 5. Updates to the Slice 65 plan
- Classification confirmed; no new state fields.
- S65-8 gains the wall-key range check.
- Widget v1.1.0 scope: `resetGridStamps` + the `addParticleBox` count fix + a doc note that `projectAndComputeTau` is not idempotent.
- Slot 2 to-do: freeze byte layouts and limits (maxMpmParticles, maxGrains, maxHistory, grid cap); grep test literals affected by the count fix; decide on the OQ-S65-3 cheap fix; fix the S63 unknown-bit probe (OQ-S65-2).

## 6. Cartograph
No new search hits beyond Note 257 (library: binary-codec, fp-state-hash, gen-arena, spatial-hash3d, mls-mpm3d, hertz-mindlin). The probe used `universal-binary-codec-nim` v1.0.0 `BinWriter` directly. The codec has no array-put helper. That is a possible minor version bump (OQ-S65-4), and the codec widget would be extended rather than an engine-local helper added.
