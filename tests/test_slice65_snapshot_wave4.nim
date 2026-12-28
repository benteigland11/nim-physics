## Build Slice 65 Verification Suite (S65-1 .. S65-10)
## NPHY v2 snapshot coverage wave 4: MLS-MPM systems (MPMS, bit 11) and granular
## DEM systems (GRAN, bit 12), the MPM hash-gap fix (particleTau / tauDirty /
## stepStamp) and the granular wall-history topology fix (OQ-S65-3).
## Every gate runs in float64 and float32, end to end through PhysicsWorld[T].step().
##
## Planted controls (separate builds of this file, run by the build wake):
##   -d:nphyS65NoStampReset  decoder skips resetGridStamps  -> S65-3 must FAIL
##   -d:nphyS65SkipTau       decoder drops cached tau        -> S65-4 must FAIL

import std/[unittest, strformat, math, times, monotimes, algorithm]
import nim_physics
import cg/universal_binary_codec_nim/src/binary_codec_lib as cgCodec

const Dt64 = 1.0 / 120.0

# ---------------------------------------------------------------------------
# Byte helpers
# ---------------------------------------------------------------------------

proc rdU32(d: openArray[byte]; pos: int): uint32 =
  uint32(d[pos]) or (uint32(d[pos + 1]) shl 8) or (uint32(d[pos + 2]) shl 16) or (uint32(d[pos + 3]) shl 24)

proc wrU32(d: var seq[byte]; pos: int; v: uint32) =
  d[pos] = byte(v and 0xFF'u32)
  d[pos + 1] = byte((v shr 8) and 0xFF'u32)
  d[pos + 2] = byte((v shr 16) and 0xFF'u32)
  d[pos + 3] = byte((v shr 24) and 0xFF'u32)

proc wrU64(d: var seq[byte]; pos: int; v: uint64) =
  wrU32(d, pos, uint32(v and 0xFFFF_FFFF'u64))
  wrU32(d, pos + 4, uint32(v shr 32))

proc rdU64(d: openArray[byte]; pos: int): uint64 =
  uint64(rdU32(d, pos)) or (uint64(rdU32(d, pos + 4)) shl 32)

proc fixCrc(d: var seq[byte]) =
  var crc = cgCodec.crc32c(d.toOpenArray(0, 19))
  if d.len > 24:
    crc = cgCodec.crc32cUpdate(crc, d.toOpenArray(24, d.len - 1))
  wrU32(d, 20, crc)

const firstFreeMaskBit = ord(high(SnapshotSubsystem)) + 1

proc setMaskBit(d: var seq[byte]; bit: int) =
  d[16 + bit div 8] = d[16 + bit div 8] or byte(1 shl (bit mod 8))

type
  ChunkLoc = object
    tag: string
    envStart: int
    start: int
    len: int

proc chunksOf(d: openArray[byte]): seq[ChunkLoc] =
  result = @[]
  var pos = 24
  while pos + 8 <= d.len:
    var tag = ""
    for k in 0 ..< 4: tag.add(char(d[pos + k]))
    let l = int(rdU32(d, pos + 4))
    result.add(ChunkLoc(tag: tag, envStart: pos, start: pos + 8, len: l))
    pos += 8 + l

proc findChunk(d: openArray[byte]; tag: string): ChunkLoc =
  for c in chunksOf(d):
    if c.tag == tag: return c
  doAssert false, "chunk not found: " & tag

proc hasChunk(d: openArray[byte]; tag: string): bool =
  for c in chunksOf(d):
    if c.tag == tag: return true
  false

proc writeNaN[T: SomeFloat](d: var seq[byte]; pos: int) =
  for b in 0 ..< sizeof(T): d[pos + b] = 0xFF'u8
  if sizeof(T) == 4: d[pos + 3] = 0x7F'u8 else: d[pos + 7] = 0x7F'u8

# ---------------------------------------------------------------------------
# Payload field locators (first system of the chunk)
# ---------------------------------------------------------------------------

type
  MpmFields = object
    nx, matCount, kind0, nP, p0, matIdx0, tauCount, tau0, tauDirty, stepStamp: int
  GranFields = object
    stiffness, stepsPerContact, matCount, youngs0, planeCount, nG, g0, matIdx0: int
    histCount, hist0, stats0: int

proc mpmFields[T: SomeFloat](d: openArray[byte]): MpmFields =
  let c = findChunk(d, "MPMS")
  let F = sizeof(T)
  var p = c.start + 4
  result.nx = p
  p += 28 + 11 * F            # cfg: 7 x i32/u32 + 11 floats
  result.matCount = p
  let nMat = int(rdU32(d, p))
  p += 4
  result.kind0 = p
  p += nMat * (1 + 7 * F)
  result.nP = p
  let nP = int(rdU32(d, p))
  p += 4
  result.p0 = p
  result.matIdx0 = p + 27 * F
  p += nP * (27 * F + 4)
  result.tauCount = p
  let nT = int(rdU32(d, p))
  p += 4
  result.tau0 = p
  p += nT * 9 * F
  result.tauDirty = p
  result.stepStamp = p + 1

proc granFields[T: SomeFloat](d: openArray[byte]): GranFields =
  let c = findChunk(d, "GRAN")
  let F = sizeof(T)
  var p = c.start + 4
  result.stiffness = p
  result.stepsPerContact = p + F
  p += F + 4 + 5 * F + 2 + 4   # cfg
  result.matCount = p
  let nMat = int(rdU32(d, p))
  p += 4
  result.youngs0 = p
  p += nMat * 7 * F
  result.planeCount = p
  let nPl = int(rdU32(d, p))
  p += 4 + nPl * 7 * F
  result.nG = p
  let nG = int(rdU32(d, p))
  p += 4
  result.g0 = p
  result.matIdx0 = p + 15 * F
  p += nG * (15 * F + 4)
  result.histCount = p
  let nH = int(rdU32(d, p))
  p += 4
  result.hist0 = p
  p += nH * (8 + 6 * F)
  result.stats0 = p

# ---------------------------------------------------------------------------
# Scenes
# ---------------------------------------------------------------------------

proc mpmMaterial[T: SomeFloat](kind: int): MpmMaterial[T] =
  case kind
  of 0: mpmElastic[T](T(2e4), T(0.3))
  of 1: mpmSnow[T](T(1.4e5), T(0.2))
  of 2: mpmSand[T](T(5e4), T(0.3), T(28))
  else: mpmVonMises[T](T(2e5), T(0.3), T(800))

type SceneIds[T] = object
  floor, boxA, boxB: BodyHandle

proc buildScene[T: SomeFloat](kind: int; withMpm, withGran: bool; nGrainSide: int;
    ids: var SceneIds[T]; radiusRatio = T(1); stiff = T(1e-4); mpmBoxSide = T(0);
    nx = 24'i32, ny = 16'i32, nz = 24'i32): PhysicsWorld[T] =
  ## Note 258 scene: static floor, 2 dynamic boxes, one MPM cylinder (or box), polydisperse grains.
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0)); cfg.substeps = 2
  result = initWorld[T](cfg)
  ids.floor = result.createStaticBox(vec3(T(0.6), T(0.05), T(0.6)), vec3(T(0.6), T(-0.05), T(0.6)))
  ids.boxA = result.createBoxBody(vec3(T(0.06), T(0.06), T(0.06)), vec3(T(0.5), T(0.07), T(0.5)), mass = T(0.4))
  ids.boxB = result.createBoxBody(vec3(T(0.03), T(0.03), T(0.03)), vec3(T(0.9), T(0.04), T(0.9)), mass = T(0.05))
  if withMpm:
    var mpm = initMlsMpmSystem[T](nx = nx, ny = ny, nz = nz, h = T(0.05),
      origin = vec3(T(0), T(0), T(0)), gravity = vec3(T(0), T(-9.81), T(0)), maxSubsteps = 8'i32)
    let mi = mpm.addMpmMaterial(mpmMaterial[T](kind))
    if mpmBoxSide > T(0):
      discard mpm.addMpmBox(vec3(T(0.3), T(0.12), T(0.3)), vec3(T(0.3) + mpmBoxSide, T(0.12) + mpmBoxSide, T(0.3) + mpmBoxSide),
        vec3(T(0.3), T(0), T(0)), T(1600), T(0.025), mi, snapCount = true)
    else:
      discard mpm.addMpmCylinder(baseCenter = vec3(T(0.38), T(0.12), T(0.5)), radius = T(0.08), height = T(0.2),
        vel = vec3(T(0.6), T(0), T(0)), density = T(1600), spacing = T(0.025), matIdx = mi)
    discard result.addMlsMpmSystem(mpm)
  if withGran:
    var gc = initGranularConfig[T](); gc.stiffnessScale = stiff
    var g = initGranularSystem[T](gc)
    let glass = g.addGranularMaterial(initGranularMaterial(T(7e10), T(0.22), T(2500), T(0.6), T(0.4), T(0.05)))
    var k = 0
    let side = if nGrainSide > 0: nGrainSide else: 0
    let layers = if nGrainSide >= 10: 10 elif nGrainSide > 0: 4 else: 0
    for i in 0 ..< side:
      for j in 0 ..< side:
        for l in 0 ..< layers:
          let rr = if (i + j + l) mod 3 == 0: T(0.01) / radiusRatio else: T(0.01)
          discard g.addGrain(vec3(T(0.8) + T(0.025) * T(i), T(0.05) + T(0.025) * T(l), T(0.8) + T(0.025) * T(j)),
            rr, glass, vel = vec3(T(0.2) * T((k mod 3) - 1), T(0), T(0)))
          inc k
    if nGrainSide == -1:
      discard g.addGrain(vec3(T(0.9), T(0.05), T(0.9)), T(0.01), glass)
    discard g.addGranularPlane(vec3(T(0), T(0), T(0)), vec3(T(0), T(1), T(0)))
    discard result.addGranularSystem(g)

proc build[T: SomeFloat](kind: int; withMpm, withGran: bool; nGrainSide: int): PhysicsWorld[T] =
  var ids: SceneIds[T]
  buildScene[T](kind, withMpm, withGran, nGrainSide, ids)

proc buildTopo[T: SomeFloat](ids: var SceneIds[T]): PhysicsWorld[T] =
  ## Note 258 granular scene, but with the floor created last so the moved body
  ## (dense last) carries grain-wall history: dense 0 boxA, 1 boxB, 2 floor.
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0)); cfg.substeps = 2
  result = initWorld[T](cfg)
  ids.boxA = result.createBoxBody(vec3(T(0.06), T(0.06), T(0.06)), vec3(T(0.5), T(0.07), T(0.5)), mass = T(0.4))
  ids.boxB = result.createBoxBody(vec3(T(0.03), T(0.03), T(0.03)), vec3(T(0.9), T(0.04), T(0.9)), mass = T(0.05))
  ids.floor = result.createStaticBox(vec3(T(0.6), T(0.05), T(0.6)), vec3(T(0.6), T(-0.05), T(0.6)))
  var gc = initGranularConfig[T](); gc.stiffnessScale = T(1e-4)
  var g = initGranularSystem[T](gc)
  let glass = g.addGranularMaterial(initGranularMaterial(T(7e10), T(0.22), T(2500), T(0.6), T(0.4), T(0.05)))
  var k = 0
  for i in 0 ..< 6:
    for j in 0 ..< 6:
      for l in 0 ..< 4:
        discard g.addGrain(vec3(T(0.8) + T(0.025) * T(i), T(0.05) + T(0.025) * T(l), T(0.8) + T(0.025) * T(j)),
          T(0.01) - T(0.001) * T((i + j + l) mod 3), glass, vel = vec3(T(0.2) * T((k mod 3) - 1), T(0), T(0)))
        inc k
  discard g.addGranularPlane(vec3(T(0), T(0), T(0)), vec3(T(0), T(1), T(0)))
  discard result.addGranularSystem(g)

proc addEmptySystems[T: SomeFloat](w: var PhysicsWorld[T]) =
  var mpm = initMlsMpmSystem[T](nx = 8'i32, ny = 8'i32, nz = 8'i32, h = T(0.05),
    origin = vec3(T(0), T(0), T(0)), gravity = vec3(T(0), T(-9.81), T(0)))
  discard mpm.addMpmMaterial(mpmMaterial[T](0))
  discard w.addMlsMpmSystem(mpm)
  var g = initGranularSystem[T](initGranularConfig[T]())
  discard g.addGranularMaterial(initGranularMaterial(T(7e10), T(0.22), T(2500), T(0.6), T(0.4)))
  discard w.addGranularSystem(g)

proc gust[T: SomeFloat](p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  vec3(T(3) + T(2) * sin(T(0.7) * t + T(0.1) * p.x), T(0), T(0.5) * cos(t))

# ---------------------------------------------------------------------------
# Comparison helpers
# ---------------------------------------------------------------------------

proc replayHashes[T: SomeFloat](w: var PhysicsWorld[T]; n: int; dt: T): seq[uint64] =
  result = @[]
  for _ in 0 ..< n:
    w.step(dt)
    result.add(w.worldStateHash())

proc roundTrip[T: SomeFloat](w: PhysicsWorld[T]): tuple[ok: bool, msg: string] =
  let s = saveWorldBytes(w)
  if s.error != seOk: return (false, "save " & $s.error)
  let ld = loadWorldBytes[T](s.data)
  if ld.error != seOk: return (false, "load " & $ld.error)
  let s2 = saveWorldBytes(ld.world)
  let bytesEq = s2.error == seOk and s2.data == s.data
  let hashEq = ld.world.worldStateHash() == w.worldStateHash()
  (bytesEq and hashEq, &"bytes={s.data.len} resaveEq={bytesEq} hashEq={hashEq}")

proc historyKeys[T: SomeFloat](w: PhysicsWorld[T]): seq[int64] = w.granularSystems[0].hKey

proc wallIndexOf(key: int64): int64 =
  let b = (key and 0xFFFF_FFFF'i64) - 0x8000_0000'i64
  if b >= 0: -1'i64 else: -1'i64 - b

proc grainOf(key: int64): int64 = key shr 32

proc withWall(key: int64; wi: int64): int64 =
  (key and not 0xFFFF_FFFF'i64) or (uint64(-1'i64 - wi + 0x8000_0000'i64) and 0xFFFF_FFFF'u64).int64

proc sortedStrict(k: seq[int64]): bool =
  for i in 1 ..< k.len:
    if k[i] <= k[i - 1]: return false
  true

# ---------------------------------------------------------------------------
# Gates
# ---------------------------------------------------------------------------

var gateFailures = 0

proc runGates[T: SomeFloat](label: string) =
  suite "Slice 65 snapshot wave 4 " & label:
    let dt = T(Dt64)

    test "S65-1: round trip (4 MPM materials, GRAN, mixed, empty systems)":
      for kind in 0 .. 3:
        var w = build[T](kind, true, false, 0)
        for _ in 0 ..< 25: w.step(dt)
        let r = roundTrip(w)
        echo &"  [S65-1 {label}] MPM kind={kind} particles={w.mpmSystems[0].core.particles.len}: {r.msg}"
        check r.ok
      block:
        var w = build[T](2, false, true, 6)
        for _ in 0 ..< 25: w.step(dt)
        let r = roundTrip(w)
        echo &"  [S65-1 {label}] GRAN grains={w.granularSystems[0].pos.len} hist={w.granularSystems[0].hKey.len}: {r.msg}"
        check r.ok
        check hasChunk(saveWorldBytes(w).data, "GRAN")
      for kind in 0 .. 3:
        var w = build[T](kind, true, true, 6)
        for _ in 0 ..< 25: w.step(dt)
        let r = roundTrip(w)
        let d = saveWorldBytes(w).data
        echo "  [S65-1 " & label & "] mixed kind=" & $kind & ": " & r.msg & " MPMS=" & $hasChunk(d, "MPMS") & " GRAN=" & $hasChunk(d, "GRAN")
        check r.ok and hasChunk(d, "MPMS") and hasChunk(d, "GRAN")
      block:
        var w = build[T](0, false, false, 0)
        w.addEmptySystems()
        for _ in 0 ..< 3: w.step(dt)
        let r = roundTrip(w)
        let d = saveWorldBytes(w).data
        echo "  [S65-1 " & label & "] empty MPM + empty granular systems: " & r.msg & " MPMS=" & $hasChunk(d, "MPMS") & " GRAN=" & $hasChunk(d, "GRAN")
        check r.ok and hasChunk(d, "MPMS") and hasChunk(d, "GRAN")
        check ssMpm in coveredSubsystems(w) and ssGranular in coveredSubsystems(w)

    test "S65-2: end-to-end replay through step() (fresh world and in place)":
      for kind in 0 .. 3:
        var w = build[T](kind, true, true, 6)
        for _ in 0 ..< 25: w.step(dt)
        var cp = initWorldCheckpoint[T]()
        check saveCheckpoint(w, cp) == seOk
        let hSave = w.worldStateHash()
        let refs = replayHashes(w, 60, dt)
        # (a) fresh world
        var fresh = initWorld[T]()
        let ea = restoreCheckpoint(fresh, cp)
        let ha = fresh.worldStateHash()
        let ra = replayHashes(fresh, 60, dt)
        # (b) in place
        let eb = restoreCheckpoint(w, cp)
        let hb = w.worldStateHash()
        let rb = replayHashes(w, 60, dt)
        var mismA = 0
        var mismB = 0
        for i in 0 ..< 60:
          if ra[i] != refs[i]: inc mismA
          if rb[i] != refs[i]: inc mismB
        echo &"  [S65-2 {label}] kind={kind} fresh: {ea} hashEq={ha == hSave} mismatches={mismA}/60; in place: {eb} hashEq={hb == hSave} mismatches={mismB}/60"
        check ea == seOk and eb == seOk and ha == hSave and hb == hSave
        check mismA == 0 and mismB == 0

    test "S65-3: divergent in-place rollback":
      var divergedCases = 0
      var total = 0
      for kind in 0 .. 3:
        var ids: SceneIds[T]
        var w = buildScene[T](kind, true, true, 6, ids)
        for _ in 0 ..< 25: w.step(dt)
        var cp = initWorldCheckpoint[T]()
        check saveCheckpoint(w, cp) == seOk
        for _ in 0 ..< 20: w.step(dt)     # advance past the checkpoint
        # fresh-world reference with the perturbation
        var fresh = initWorld[T]()
        check restoreCheckpoint(fresh, cp) == seOk
        # in-place rollback of the advanced world
        check restoreCheckpoint(w, cp) == seOk
        for ww in [addr fresh, addr w]:
          for p in ww[].mpmSystems[0].core.particles.mitems:
            p.vel = MpmVec3[T](x: p.vel.x + T(0.8), y: p.vel.y - T(1.5), z: p.vel.z)
          ww[].applyImpulse(ids.boxA, vec3(T(0.05), T(0.1), T(-0.03)))
        let h0eq = fresh.worldStateHash() == w.worldStateHash()
        let rf = replayHashes(fresh, 40, dt)
        let rr = replayHashes(w, 40, dt)
        var mism = 0
        for i in 0 ..< 40:
          if rf[i] != rr[i]: inc mism
        inc total
        if mism > 0: inc divergedCases
        echo &"  [S65-3 {label}] kind={kind} postRestoreHashEq={h0eq} divergentSteps={mism}/40"
        when defined(nphyS65NoStampReset):
          discard
        else:
          check h0eq and mism == 0
      when defined(nphyS65NoStampReset):
        echo &"  [S65-3 {label}] PLANTED CONTROL nphyS65NoStampReset: diverged in {divergedCases}/{total} cases"
        check divergedCases > 0

    test "S65-4: plastic tau restored into a fresh world":
      var diverged = 0
      var total = 0
      for kind in 1 .. 3:
        var w = build[T](kind, true, true, 6)
        for _ in 0 ..< 25: w.step(dt)
        let s = saveWorldBytes(w)
        check s.error == seOk
        let refs = replayHashes(w, 30, dt)
        let ld = loadWorldBytes[T](s.data)
        check ld.error == seOk
        var lw = ld.world
        let rl = replayHashes(lw, 30, dt)
        var mism = 0
        for i in 0 ..< 30:
          if rl[i] != refs[i]: inc mism
        inc total
        if mism > 0: inc diverged
        echo &"  [S65-4 {label}] kind={kind} tauDirty={w.mpmSystems[0].core.tauDirty} tauLen={w.mpmSystems[0].core.particleTau.len} mismatches={mism}/30"
        when not defined(nphyS65SkipTau):
          check mism == 0
      when defined(nphyS65SkipTau):
        echo &"  [S65-4 {label}] PLANTED CONTROL nphyS65SkipTau: diverged in {diverged}/{total} cases"
        check diverged > 0

    test "S65-5: hash gap closed (particleTau, stepStamp)":
      var w = build[T](1, true, true, 6)
      for _ in 0 ..< 25: w.step(dt)
      let h0 = w.worldStateHash()
      var w1 = w
      let t0 = w1.mpmSystems[0].core.particleTau[0].c0.x
      when T is float32:
        w1.mpmSystems[0].core.particleTau[0].c0.x = cast[float32](cast[uint32](t0) + 1'u32)
      else:
        w1.mpmSystems[0].core.particleTau[0].c0.x = cast[float64](cast[uint64](t0) + 1'u64)
      let h1 = w1.worldStateHash()
      var w2 = w
      w2.mpmSystems[0].core.stepStamp = w2.mpmSystems[0].core.stepStamp + 1'u32
      let h2 = w2.worldStateHash()
      var w3 = w
      w3.mpmSystems[0].core.tauDirty = not w3.mpmSystems[0].core.tauDirty
      let h3 = w3.worldStateHash()
      echo &"  [S65-5 {label}] tau[0].c0.x +1ULP differs={h1 != h0}; stepStamp+1 differs={h2 != h0}; tauDirty flip differs={h3 != h0}"
      check h1 != h0 and h2 != h0 and h3 != h0
      check w.worldStateHash() == h0

    test "S65-6: GRAN cadence, stats and pair list":
      var w = build[T](2, true, true, 6)
      for _ in 0 ..< 25: w.step(dt)
      let s = saveWorldBytes(w)
      check s.error == seOk
      let pairsAtSave = w.granularSystems[0].pairs
      let rebuildsAtSave = w.granularSystems[0].stats.neighborRebuilds
      var refStats: seq[GranularStats[T]] = @[]
      for _ in 0 ..< 60:
        w.step(dt)
        refStats.add(w.granularSystems[0].stats)
      var lw = loadWorldBytes[T](s.data)
      check lw.error == seOk
      let rebuildsAfter = lw.world.granularSystems[0].stats.neighborRebuilds
      let pairsAfter = lw.world.granularSystems[0].pairs
      var statsMism = 0
      for i in 0 ..< 60:
        lw.world.step(dt)
        if lw.world.granularSystems[0].stats != refStats[i]: inc statsMism
      echo &"  [S65-6 {label}] pairs at save={pairsAtSave.len} after decode={pairsAfter.len} equal={pairsAfter == pairsAtSave}; neighborRebuilds save={rebuildsAtSave} decode={rebuildsAfter}; stats mismatches={statsMism}/60; rebuilds after 60={refStats[^1].neighborRebuilds}"
      check pairsAfter == pairsAtSave
      check rebuildsAfter == rebuildsAtSave
      check statsMism == 0

    test "S65-7: adversarial sweep":
      let t0 = getMonoTime()
      proc sweepCase[T](label, name: string; w0: PhysicsWorld[T]; dt: T; saveAt: int): bool =
        let tc = getMonoTime()
        var w = w0
        for _ in 0 ..< saveAt: w.step(dt)
        let s = saveWorldBytes(w)
        if s.error != seOk:
          echo &"  [S65-7 {label}] {name}: save {s.error}"
          return false
        let rt = roundTrip(w)
        let refs = replayHashes(w, 10, dt)
        var lw = loadWorldBytes[T](s.data)
        if lw.error != seOk:
          echo &"  [S65-7 {label}] {name}: load {lw.error}"
          return false
        let rl = replayHashes(lw.world, 10, dt)
        let ei = restoreWorldBytes(w, s.data)
        let ri = replayHashes(w, 10, dt)
        var mism = 0
        for i in 0 ..< 10:
          if rl[i] != refs[i] or ri[i] != refs[i]: inc mism
        let okc = rt.ok and mism == 0 and ei == seOk
        echo &"  [S65-7 {label}] {name} save@{saveAt}: bytes={s.data.len} roundTrip={rt.ok} mismatches={mism} ({float((getMonoTime() - tc).inMilliseconds) / 1000.0:.1f} s) -> " & (if okc: "PASS" else: "FAIL")
        okc
      for ng in [0, 1, 64, 1000]:
        for ratio in [T(1), T(3)]:
          for stiff in [T(1e-4), T(1e-2)]:
            if ng in [0, 1] and ratio == T(3): continue
            # Wall-time trim (Note 259 §8 allows it). Debug-build timings measured during the
            # Slice 65 build: 1000 grains at ratio 3 + stiff 1e-2 took 109.6 s alone, and the
            # other 1000-grain stiff/ratio corners 14-37 s each, so the file overran the
            # runner. The scale axis is pushed to 1000 grains once (soft, equal radii); the
            # ratio and stiffness extremes keep their full product at 64 grains.
            if ng == 1000 and (ratio != T(1) or stiff != T(1e-4)): continue
            let side = if ng == 0: 0 elif ng == 1: -1 elif ng == 64: 4 else: 10
            var ids: SceneIds[T]
            let w = buildScene[T](2, false, true, side, ids, radiusRatio = ratio, stiff = stiff)
            check sweepCase(label, &"grains={w.granularSystems[0].pos.len} ratio={ratio} stiff={stiff}", w, dt, 5)
      for np in [0, 1, 4096]:
        var ids: SceneIds[T]
        var w: PhysicsWorld[T]
        if np == 0:
          w = build[T](0, false, false, 0)
          w.addEmptySystems()
        elif np == 1:
          w = build[T](1, false, false, 0)
          var mpm = initMlsMpmSystem[T](nx = 24'i32, ny = 16'i32, nz = 24'i32, h = T(0.05),
            origin = vec3(T(0), T(0), T(0)), gravity = vec3(T(0), T(-9.81), T(0)))
          let mi = mpm.addMpmMaterial(mpmMaterial[T](1))
          mpm.addMpmParticle(vec3(T(0.4), T(0.3), T(0.5)), vec3(T(0.2), T(0), T(0)), T(0.025), T(1.5625e-5), mi)
          discard w.addMlsMpmSystem(mpm)
        else:
          w = buildScene[T](3, true, true, 4, ids, mpmBoxSide = T(0.4), nx = 32, ny = 24, nz = 32)
        check sweepCase(label, &"MPM particles={w.mpmSystems[0].core.particles.len}", w, dt, 3)
      for st in [0, 1, 37]:
        check sweepCase(label, "mixed", build[T](2, true, true, 6), dt, st)
      let secs = float((getMonoTime() - t0).inNanoseconds) / 1e9
      echo &"  [S65-7 {label}] sweep wall time {secs:.1f} s"
      check secs < 120.0

    test "S65-8: corruption fuzz (MPMS / GRAN)":
      var w = build[T](2, true, true, 6)
      for _ in 0 ..< 25: w.step(dt)
      let s = saveWorldBytes(w)
      check s.error == seOk
      var dst = initWorld[T]()
      dst.step(dt)
      let declared = {seOk, seTruncated, seBadMagic, seUnsupportedVersion, sePrecisionMismatch, seBadFlags,
        seChecksumMismatch, seBadChunkLayout, seDuplicateChunk, seMissingChunk, seChunkLengthMismatch,
        seInvalidEnum, seInvalidBool, seNonFiniteValue, seLimitExceeded, seInconsistentState,
        seTrailingBytes, seUnsupportedActiveSubsystem, seStaticGeometryRequired, seEmptyCheckpoint,
        seWindNotRegistered}
      for tag in ["MPMS", "GRAN"]:
        let c = findChunk(s.data, tag)
        var bad = 0
        # Wall-time bound (Slice 65 build): every byte of a ~100 KB checkpoint made the
        # truncation sweep quadratic (> 7 min per precision in a debug build). Cut points are
        # exhaustive within 192 bytes of each end (headers, counts, envelope, CRC) and at a
        # deterministic stride of ~512 interior positions in between.
        proc cutPoints(len: int): seq[int] =
          let stride = max(1, len div 512)
          for n in 0 ..< len:
            if n < 192 or n >= len - 192 or (n mod stride) == (stride div 3): result.add n
        let chunkCuts = cutPoints(c.len)
        let fileCuts = cutPoints(s.data.len)
        for n in chunkCuts:
          var d = s.data[0 ..< c.start + n] & s.data[c.start + c.len ..< s.data.len]
          wrU32(d, 8, uint32(d.len - 24))
          wrU32(d, c.envStart + 4, uint32(n))
          fixCrc(d)
          var t = dst
          let h = t.worldStateHash()
          let e = restoreWorldBytes(t, d)
          if e == seOk or e notin declared or t.worldStateHash() != h: inc bad
        for n in fileCuts:
          let e = restoreWorldBytes(dst, s.data.toOpenArray(0, n - 1))
          if e == seOk or e notin declared: inc bad
        var seed = 0x9E3779B9'u32
        var accepted = 0
        var rejected = 0
        var acceptedChanged = 0
        for k in 0 ..< 512:
          seed = seed xor (seed shl 13); seed = seed xor (seed shr 17); seed = seed xor (seed shl 5)
          let bit = int(seed mod uint32(c.len * 8))
          var d = s.data
          d[c.start + bit div 8] = d[c.start + bit div 8] xor byte(1 shl (bit mod 8))
          fixCrc(d)
          var t = dst
          let h = t.worldStateHash()
          let e = restoreWorldBytes(t, d)
          if e notin declared: inc bad
          if e == seOk:
            inc accepted
            # an accepted flip must be a faithful decode: re-saving reproduces the bytes
            if saveWorldBytes(t).data != d: inc acceptedChanged
          else:
            inc rejected
            if t.worldStateHash() != h: inc bad
        echo &"  [S65-8 {label}] {tag} fuzz: chunk bytes={c.len} truncations={chunkCuts.len + fileCuts.len} (of {c.len + s.data.len} cut points) bitflips=512 accepted={accepted} (resave differs {acceptedChanged}) rejected={rejected} bad={bad}"
        check bad == 0

      proc expectReject(name: string; d: seq[byte]) =
        var t = dst
        let h = t.worldStateHash()
        var dd = d
        fixCrc(dd)
        let e = restoreWorldBytes(t, dd)
        let unchanged = t.worldStateHash() == h
        echo &"  [S65-8 {label}] {name} -> {e}, target unchanged={unchanged}"
        check e != seOk and e in declared and unchanged

      let mf = mpmFields[T](s.data)
      let gf = granFields[T](s.data)
      block:
        var d = s.data; wrU32(d, mf.matIdx0, 7'u32); expectReject("MPM matIdx=7 (out of range)", d)
      block:
        var d = s.data; wrU32(d, mf.matIdx0, 0xFFFF_FFFF'u32); expectReject("MPM matIdx=-1", d)
      block:
        var d = s.data; d[mf.kind0] = 9'u8; expectReject("MPM material kind=9", d)
      block:
        var d = s.data; writeNaN[T](d, mf.p0); expectReject("MPM particle pos.x = NaN", d)
      block:
        var d = s.data; wrU32(d, mf.nx, 4096'u32); wrU32(d, mf.nx + 4, 4096'u32); wrU32(d, mf.nx + 8, 4096'u32)
        expectReject("MPM grid 4096^3 > maxMpmGridNodes", d)
      block:
        var d = s.data; wrU32(d, mf.nx, 0'u32); expectReject("MPM nx=0", d)
      block:
        let nP = rdU32(s.data, mf.nP)
        var d = s.data; wrU32(d, mf.tauCount, 1'u32)
        if nP != 1: expectReject("MPM tauCount=1 (nP=" & $nP & ")", d)
        var d2 = s.data; wrU32(d2, mf.tauCount, nP + 1); expectReject("MPM tauCount=nP+1", d2)
      block:
        var d = s.data; wrU32(d, mf.nP, uint32((1 shl 22) + 1)); expectReject("MPM particleCount > maxMpmParticles", d)
      block:
        var d = s.data; wrU32(d, findChunk(d, "MPMS").start, 257'u32); expectReject("MPM systemCount=257 > maxMpmSystems", d)
      block:
        var d = s.data; wrU32(d, gf.matIdx0, 3'u32); expectReject("GRAN matIdx=3 (out of range)", d)
      block:
        var d = s.data; writeNaN[T](d, gf.g0); expectReject("GRAN grain pos.x = NaN", d)
      block:
        var d = s.data; writeNaN[T](d, gf.youngs0); expectReject("GRAN material youngs = NaN", d)
      block:
        var d = s.data; wrU32(d, gf.stepsPerContact, 0'u32); expectReject("GRAN stepsPerContact=0", d)
      block:
        let nH = int(rdU32(s.data, gf.histCount))
        check nH >= 2
        let rec = 8 + 6 * sizeof(T)
        block:
          var d = s.data
          let k0 = rdU64(d, gf.hist0)
          let k1 = rdU64(d, gf.hist0 + rec)
          wrU64(d, gf.hist0, k1); wrU64(d, gf.hist0 + rec, k0)
          expectReject(&"GRAN history keys unsorted (nH={nH})", d)
        block:
          var d = s.data
          let k0 = rdU64(d, gf.hist0)
          wrU64(d, gf.hist0 + rec, k0)
          expectReject("GRAN duplicate history key", d)
        block:
          # find a wall key and push its wall index beyond planes + bodies
          var found = -1
          for i in 0 ..< nH:
            if wallIndexOf(cast[int64](rdU64(s.data, gf.hist0 + i * rec))) >= 0: found = i; break
          check found >= 0
          var d = s.data
          let key = cast[int64](rdU64(d, gf.hist0 + found * rec))
          wrU64(d, gf.hist0 + found * rec, cast[uint64](withWall(key, 1000)))
          expectReject("GRAN wall index 1000 >= planes + bodies", d)
        block:
          var found = -1
          for i in 0 ..< nH:
            if wallIndexOf(cast[int64](rdU64(s.data, gf.hist0 + i * rec))) < 0: found = i; break
          if found >= 0:
            var d = s.data
            let key = rdU64(d, gf.hist0 + found * rec)
            let a = key shr 32
            wrU64(d, gf.hist0 + found * rec, (a shl 32) or (a + 0x8000_0000'u64))  # b == a
            expectReject("GRAN grain-grain key with b == a", d)
        block:
          var d = s.data
          let key = rdU64(d, gf.hist0)
          wrU64(d, gf.hist0, (uint64(1 shl 23) shl 32) or (key and 0xFFFF_FFFF'u64))
          expectReject("GRAN history key grain a out of range", d)
      block:
        var d = s.data; wrU32(d, gf.nG, uint32((1 shl 22) + 1)); expectReject("GRAN grainCount > maxGrains", d)
      block:
        var d = s.data; wrU32(d, gf.histCount, uint32((1 shl 24) + 1)); expectReject("GRAN historyCount > maxGranularHistory", d)
      block:
        var d = s.data; wrU32(d, gf.planeCount, 4097'u32); expectReject("GRAN planeCount > maxGranularPlanes", d)

    test "S65-9: coverage and mask bits":
      var w = build[T](2, true, true, 6)
      for _ in 0 ..< 10: w.step(dt)
      var cp = initWorldCheckpoint[T]()
      let e = saveCheckpoint(w, cp)
      let bytes = checkpointBytes(cp)
      let partial = (bytes[7] and 2'u8) != 0'u8
      echo &"  [S65-9 {label}] saveCheckpoint={e} sfPartial={partial} subsystems={snapshotSubsystems(bytes)} active-uncovered={activeOptionalSubsystems(w)}"
      check e == seOk and not partial
      check ssMpm in snapshotSubsystems(bytes) and ssGranular in snapshotSubsystems(bytes)
      check activeOptionalSubsystems(w).len == 0
      let s = saveWorldBytes(w)
      var dst = initWorld[T]()
      var d = s.data; d.setMaskBit(firstFreeMaskBit); fixCrc(d)
      check restoreWorldBytes(dst, d) == seBadFlags
      var d31 = s.data; d31[19] = d31[19] or 0x80'u8; fixCrc(d31)
      check restoreWorldBytes(dst, d31) == seBadFlags
      # MPMS bit cleared while the chunk is present -> layout error
      block:
        var dm = s.data
        dm[16 + 11 div 8] = dm[16 + 11 div 8] and not byte(1 shl (11 mod 8))
        fixCrc(dm)
        let em = restoreWorldBytes(dst, dm)
        echo &"  [S65-9 {label}] MPMS bit cleared with chunk present -> {em}"
        check em == seBadChunkLayout
      # anonymous wind stays uncovered
      var wa = build[T](2, true, true, 6)
      wa.aeroSystem.setWind(gust[T])
      let ea = saveWorldBytes(wa)
      let eap = saveWorldBytes(wa, allowPartial = true)
      echo &"  [S65-9 {label}] anonymous wind: save={ea.error}, allowPartial={eap.error} sfPartial={(eap.data[7] and 2'u8) != 0}"
      check ea.error == seUnsupportedActiveSubsystem
      check eap.error == seOk and (eap.data[7] and 2'u8) != 0
      check hasChunk(eap.data, "MPMS") and hasChunk(eap.data, "GRAN")

    test "S65-10: topology-change history fix":
      # (a) destroy the floor the grains rest on
      block:
        var ids: SceneIds[T]
        var w = buildTopo[T](ids)
        for _ in 0 ..< 25: w.step(dt)
        let planeOff = int64(w.granularSystems[0].planes.len)
        let dIdx = int64(w.arena.denseIndex(ids.floor))
        let lastIdx = int64(w.arena.len - 1)
        let before = historyKeys(w)
        var bodyKeysB = 0
        var bodyKeysLast = 0
        for k in before:
          let wi = wallIndexOf(k)
          if wi == planeOff + dIdx: inc bodyKeysB
          if wi == planeOff + lastIdx: inc bodyKeysLast
        # brute-force reference
        var expect: seq[int64] = @[]
        for k in before:
          let wi = wallIndexOf(k)
          if wi == planeOff + dIdx: continue
          if dIdx != lastIdx and wi == planeOff + lastIdx: expect.add(withWall(k, planeOff + dIdx))
          else: expect.add(k)
        expect.sort()
        check w.destroyBody(ids.floor)
        let after = historyKeys(w)
        echo &"  [S65-10 {label}] destroy floor dense={dIdx} last={lastIdx}: hist {before.len} -> {after.len}, keys on floor={bodyKeysB}, on moved body={bodyKeysLast}, matches brute force={after == expect}, sorted={sortedStrict(after)}"
        check after == expect and sortedStrict(after)
        check bodyKeysB > 0
        let s = saveWorldBytes(w)
        check s.error == seOk
        let refs = replayHashes(w, 20, dt)
        check restoreWorldBytes(w, s.data) == seOk
        let rr = replayHashes(w, 20, dt)
        var mism = 0
        for i in 0 ..< 20:
          if rr[i] != refs[i]: inc mism
        check mism == 0
      # (b) destroy another body (boxA, dense 0) so the floor (dense last) moves into its slot
      block:
        var ids: SceneIds[T]
        var w = buildTopo[T](ids)
        for _ in 0 ..< 25: w.step(dt)
        let planeOff = int64(w.granularSystems[0].planes.len)
        let dIdx = int64(w.arena.denseIndex(ids.boxA))
        let lastIdx = int64(w.arena.len - 1)
        let before = historyKeys(w)
        var movedKeys = 0
        for k in before:
          if wallIndexOf(k) == planeOff + lastIdx: inc movedKeys
        var expect: seq[int64] = @[]
        for k in before:
          let wi = wallIndexOf(k)
          if wi == planeOff + dIdx: continue
          if dIdx != lastIdx and wi == planeOff + lastIdx: expect.add(withWall(k, planeOff + dIdx))
          else: expect.add(k)
        expect.sort()
        check w.destroyBody(ids.boxA)
        let after = historyKeys(w)
        echo &"  [S65-10 {label}] destroy boxA dense={dIdx} last={lastIdx}: hist {before.len} -> {after.len}, keys on moved body={movedKeys}, matches brute force={after == expect}, sorted={sortedStrict(after)}"
        check after == expect and sortedStrict(after)
        check movedKeys > 0
        # determinism: two continuations from the same post-change state
        var w2 = w
        let r1 = replayHashes(w, 30, dt)
        let r2 = replayHashes(w2, 30, dt)
        check r1 == r2
        let s = saveWorldBytes(w2)
        check s.error == seOk
      # (c) addGranularPlane mid-simulation shifts body keys by 1
      block:
        var ids: SceneIds[T]
        var w = buildTopo[T](ids)
        for _ in 0 ..< 25: w.step(dt)
        let oldPlanes = int64(w.granularSystems[0].planes.len)
        let before = historyKeys(w)
        var bodyKeys = 0
        var expect: seq[int64] = @[]
        for k in before:
          let wi = wallIndexOf(k)
          if wi >= oldPlanes:
            inc bodyKeys
            expect.add(withWall(k, wi + 1))
          else: expect.add(k)
        expect.sort()
        discard w.granularSystems[0].addGranularPlane(vec3(T(-5), T(0), T(0)), vec3(T(1), T(0), T(0)))
        let after = historyKeys(w)
        echo &"  [S65-10 {label}] addGranularPlane: hist {before.len} -> {after.len}, body keys shifted={bodyKeys}, matches brute force={after == expect}, sorted={sortedStrict(after)}"
        check after == expect and sortedStrict(after)
        check bodyKeys > 0
        var w2 = w
        let r1 = replayHashes(w, 30, dt)
        let r2 = replayHashes(w2, 30, dt)
        check r1 == r2
        let s = saveWorldBytes(w)
        check s.error == seOk
        let ld = loadWorldBytes[T](s.data)
        check ld.error == seOk and ld.world.worldStateHash() == w.worldStateHash()

runGates[float64]("f64")
runGates[float32]("f32")
