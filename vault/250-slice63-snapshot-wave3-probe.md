# 250 — Slice 63 Probe: Snapshot Wave 3 Field Classification (ARTI / EMAG / AERO) + Wind Registry Prototype

**Cycle 249 · Slot 1 · Odd Hardening Track (Build Slice 63, Cycles 248–251)**

## 1. Method
- Probe file: `vault/prototypes/slice63_snapshot_field_probe.nim`, which follows the Note 242 pattern.
- Each case builds a scene, warms it up, copies the world by value (`var b = a`), perturbs or poisons one field class in `b`, steps both copies 120 × 1/60 s, and compares `worldStateHash`.
- "STATE" means the hashes diverge, so the field must be serialized. "DERIVED" means they stay equal, so the field is rebuilt.
- Each scene has a positive control. The suite runs in f64 and f32.
- Command: `nim c -r -d:release --hints:off --path:src vault/prototypes/slice63_snapshot_field_probe.nim`. Compile plus run took 19 s wall.

Scenes:
- **ARTI:** ground, 3 stacked boxes, a floating 7-link chain (alternating spherical/revolute with limits, box colliders), and a fixed-base 4-link arm (root PD stiffness 40, target 0.4, all `tau` = 0.5). Warm-up 60 steps, 4 substeps.
- **EMAG:** 2 rigid dipoles, a 50 A loop on a dynamic body, uniform B = (0, 0, 0.5) and E = (0.1, 0, 0), and 16 charged particles alternating Boris and Higuera–Cary. Warm-up 30 steps.
- **AERO:** a Wagner lifting surface (16 strips) on a plate moving at 20 m/s, a 2-blade rotor at 150 rad/s, a Magnus sphere, and a time- and position-dependent `gust` wind installed through `setWind`. Warm-up 30 steps.

## 2. Results (identical verdicts in f64 and f32; **surprises = 0** against the expectations below)

| Case | Verdict | Meaning |
|---|---|---|
| ARTI CONTROL arm q[0] += 0.01 | STATE | positive control |
| dq += 0.1, tau += 1, basePos.y += 1e-3, baseVel.lin.x += 0.1 | STATE ×4 | serialize |
| xParent / xWorld / qWorld = default | DERIVED | rebuilt before first read; T5 forwardKinematics is cheap insurance but not required for step parity |
| v / c / pA / a / fImp / dV = NaN | DERIVED | rebuild |
| **P1 fExt[1].lin.x = 0.5** | **STATE** | see §3.1 |
| IA / U1 / D1 / u1 / U3 / D3inv / u3 / cholBase = default | DERIVED | rebuild |
| impVisited / impPath / impMu1 / impMu3 / ddqBuf / rneaF poison | DERIVED | rebuild |
| **OQ-S63-1 impStamp = 7 (forces onChain false)** | DERIVED | see §3.2 |
| linkInertia = default, qTree = default | STATE ×2 | computed only in `addLink` from config, so decode must recompute them (rebuild through `addLink`/`finalizeArticulation`) |
| world scratch artContacts / artLimits / artDdq poison | DERIVED | confirms no art warm start |
| EMAG CONTROL particle pos.x += 1e-3 | STATE | positive control |
| particle vel, particle active, dipole momentLocal (config) | STATE ×3 | serialize |
| EM scratch = default | DERIVED | rebuild |
| AERO CONTROL rotor omega += 1 (config) | STATE | positive control |
| time += 1 (wind is time-indexed), wagY1/wagY2 += 1e-2 | STATE ×2 | serialize |
| **P2 lastVi / lastThrust / lastTorque = NaN** | DERIVED | not a warm start; overwritten every step |
| scratchDenseIdx / Force / Torque / Rot poison | DERIVED | rebuild |

Hash-at-t0 checks:
- Changing `lastVi` changes `worldStateHash` immediately (true in f64 and f32). The outputs are therefore **serialized for hash parity**, as with the MARN/VEHI hashed outputs.
- Changing `windCtx` does not change the hash (false), which is correct because ctx is user memory.

## 3. Findings
### 3.1 `fExt` is user-input state (corrects Note 249 P1)
`src/` never writes `Articulation.fExt` except to zero it in `addLink` (`articulation.nim:251`). But the Featherstone widget reads it on every ABA pass: `pA[i] = v×*(I v) − fExt[i]` (`cg/universal_featherstone_aba_nim/src/featherstone_aba_lib.nim:565`, RNEA at 674, SIMD path at 1141 and 1261). `fExt` is a public field, and a user-applied link wrench persists across steps. That matches MuJoCo's `mjSTATE_USER` inputs such as `xfrc_applied` (Note 249 citation), so **ARTI must serialize `fExt`**, n × 6 T per articulation.

Side finding (OQ-S63-3): the first probe draft poisoned `fExt` with NaN, and the run crashed with `IndexDefect: index -1 not in 0 .. 2` instead of failing gracefully. A NaN articulation wrench reaches a negative index somewhere in the art contact or broadphase path. The world should reject non-finite inputs or clamp the index. This is a hardening item for a later slice and is not in Slice 63 scope.

### 3.2 OQ-S63-1 dead stamp
Forcing `impStamp` = 7, so that `onChain` is false for every link, gives the **same** 120-step hash as the default (always true), in both precisions, in a scene with active ground contacts and limits. In this scene the `onChain` branch does not affect the numbers. Neither field needs serialization. Whether the branch is a missed optimization stays open for a later perf slice. Gate S63-6 should keep the stamp fields out of the payload.

### 3.3 Hash gap in `hashArticulation` (new gate, like the S61 orbital fix)
`hashArticulation` (`articulation.nim:1277–1290`) hashes only alive, floatingBase, basePos, baseRot, baseVel, q and dq. It skips `tau`, `fExt`, `handle`, and all link config (mass, inertia, limits, stiffness, targetPos, colliders). So two worlds whose arm torques differ hash equal at t0, even though they diverge after one step. Proposed gate S63-1b: extend the hash with tau, fExt, handle and per-link config. Slot 2 must grep `tests/` for stored articulation hash literals before the change, as the Slice 61 orbital fix did.

### 3.4 P3: no persistent art↔rigid link
`joints.nim` has no articulation references. Every art↔body coupling is through per-step `ArtContact`s rebuilt in `w.scratch`, so ARTI needs no cross-references besides contacts that are not saved. EM `body` handles and AERO `body` handles do need arena validation (`staticRefsSatisfied`).

## 4. Payload sizes (estimates from field counts and sizeof; Slot 2 will measure the real encoder)
- **ARTI** (2 articulations, 11 links, nQ = 25, nV = 20): ≈ 5,407 B f64 / 2,775 B f32. That is about 490 B per link in f64, with `fExt` adding 48 B per link.
- **EMAG:** sizeof dipole/loop/particle = 48/80/64 B f64 (28/44/32 B f32). The probe scene is about 1.2 KB f64.
- **AERO:** inline `AeroAttachment` = 408 B f64 / 248 B f32, plus Wagner seqs (32 T here). The scene is about 1.5 KB f64. `AirfoilPolar` and `RotorSpec` are fixed-size, with no seqs.

**Proposed `SnapshotLimits` additions:** `maxArticulations` 4096, `maxArtLinks` 1024 per articulation, `maxArtCoords` (nQ) 4096, `maxEmItemsPerKind` 65536, `maxEmParticles` 1 shl 20, `maxAeroAttachments` 65536, `maxWagnerStrips` 4096, `maxRotorGrid` (nRadial × nAzimuth) 1 shl 16 (so decode can't make `solveRotor` loop forever). Decode must also check that link `parent < idx`, that `jointKind` and `pusher` ordinals are in range, and that nQ and nV equal the sums over links.

## 5. Wind registry prototype
`vault/prototypes/slice63_wind_registry_proto.nim`, standalone, plain `{.nimcall.}` procs:
- fnv1a32 ids. Re-registering a name replaces its fn (lookup returns the new fn). A missing id returns nil, which maps to `seWindNotRegistered`.
- **Collision path verified with the known FNV-1a-32 pair "costarring" / "liquid"**: both hash to 1582148253, and the second registration returns `reCollision`. That pair is now a ready-made S63-4 test vector.
- Cross-registry lookup by id works as it would in a fresh process: `gust.b` resolves and `gust.a` is missing.
- `fnv1a32("")` = 2166136261, never 0, so id 0 can safely mean "anonymous". The registry still rejects id 0 defensively.

## 6. Cartograph
- No new widget searches were needed beyond Note 249. Reuse is unchanged: `universal-binary-codec-nim`, `universal-fp-state-hash-nim`, plus the subsystem widgets already in use.
- The registry prototype is about 40 LOC with a single user. Per Note 249 §6, keep it in `aerodynamics.nim` unless Slot 2 finds a second user. One possible second user: a user force-field callback. Slot 2 should grep for any other `{.nimcall.}` callback fields in `PhysicsWorld`.

## 7. Slot 2 plan (Cycle 250, spec freeze)
1. Freeze the ARTI payload: world `artGenCounter`, then per articulation handle, alive, floatingBase, links (full ArtLinkDef incl. shape codec), basePos/Rot/Vel, q, dq, tau and fExt. Rebuild order: `initArticulation`, then `addLink` per link (which recomputes linkInertia and qTree), then overwrite the state seqs, then `forwardKinematics`.
2. Freeze EMAG (`cfg`, uniforms, 6 item seqs) and AERO (attachments in full incl. Wagner seqs, rho mode, groundY, time, last* outputs, windId).
3. Wind API names, the error enum value, and allowPartial semantics. Grep for other callback fields (a possible second registry user).
4. Hash-gap fix list and a check for stored golden hashes. The slice53 S53-8 and slice57/61 fuzz amendments.
5. Final gates S63-1..8 with tolerances, the sweep matrix, and the bench and example names.
