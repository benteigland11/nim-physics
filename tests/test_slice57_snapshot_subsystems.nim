## Build Slice 57 Verification Suite (S57-1 .. S57-6, S57-A)
## NPHY v2 snapshot coverage for cosseratRods (ROD1), marineSystem (MARN) and
## mooringSystem (MOOR). Runs every gate in float64 and float32, end to end
## through PhysicsWorld[T].step() / stepParallel().

import std/[unittest, strformat, times, monotimes]
when defined(nimAllocStats):
  import std/strutils
import nim_physics
import cg/universal_binary_codec_nim/src/binary_codec_lib as cgCodec

const Dt64 = 1.0 / 60.0

# Recorded BEFORE editing snapshot.nim (HEAD 4797ba0, Slice 56 build) for the
# rigid-only Slice 53 pyramid scene after 60 steps (see S57-3a).
const
  PyramidCrcF64 = 0x4C4C0294'u32
  PyramidFnvF64 = 0x2C13043257CE0BAF'u64
  PyramidLenF64 = 25057
  PyramidCrcF32 = 0x68511DC5'u32
  PyramidFnvF32 = 0xF10DBD28E97F9A33'u64
  PyramidLenF32 = 14605

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

proc rdU32(d: openArray[byte]; pos: int): uint32 =
  uint32(d[pos]) or (uint32(d[pos + 1]) shl 8) or (uint32(d[pos + 2]) shl 16) or (uint32(d[pos + 3]) shl 24)

proc wrU32(d: var seq[byte]; pos: int; v: uint32) =
  d[pos] = byte(v and 0xFF'u32)
  d[pos + 1] = byte((v shr 8) and 0xFF'u32)
  d[pos + 2] = byte((v shr 16) and 0xFF'u32)
  d[pos + 3] = byte((v shr 24) and 0xFF'u32)

proc fixCrc(d: var seq[byte]) =
  var crc = cgCodec.crc32c(d.toOpenArray(0, 19))
  if d.len > 24:
    crc = cgCodec.crc32cUpdate(crc, d.toOpenArray(24, d.len - 1))
  wrU32(d, 20, crc)

const firstFreeMaskBit = ord(high(SnapshotSubsystem)) + 1
  ## Slice 65: first subsystem-mask bit not naming a SnapshotSubsystem (computed,
  ## so later waves do not turn an "unknown bit" probe into a valid bit).

proc setMaskBit(d: var seq[byte]; bit: int) =
  d[16 + bit div 8] = d[16 + bit div 8] or byte(1 shl (bit mod 8))

proc fnv1a64(d: openArray[byte]): uint64 =
  result = 0xcbf29ce484222325'u64
  for b in d:
    result = (result xor uint64(b)) * 0x100000001b3'u64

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

proc stepper[T: SomeFloat](w: var PhysicsWorld[T]; dt: T; threads: int; pool: var ForkJoinPool) =
  if threads <= 0: w.step(dt)
  else: w.stepParallel(dt, pool)

# ---------------------------------------------------------------------------
# Scenes
# ---------------------------------------------------------------------------

proc buildPyramid[T: SomeFloat](): PhysicsWorld[T] =
  ## Scene (C): the rigid-only Slice 53 pyramid + pendulum.
  result = initWorld[T]()
  discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
  for row in 0 ..< 4:
    let n = 4 - row
    for i in 0 ..< n:
      let x = (T(i) - T(n - 1) / T(2)) * T(1.02)
      discard result.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)),
        vec3(x, T(0.5) + T(row) * T(1.01), T(0)), mass = T(1))
  let anchor = result.createStaticBox(vec3(T(0.2), T(0.2), T(0.2)), vec3(T(6), T(6), T(0)))
  let bob1 = result.createSphereBody(T(0.3), vec3(T(7), T(6), T(0)), mass = T(1))
  let bob2 = result.createSphereBody(T(0.3), vec3(T(7), T(5), T(0)), mass = T(1))
  discard result.addJoint(hingeJointDef(anchor, bob1, vec3(T(0), T(0), T(0)),
    vec3(T(-1), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1))))
  discard result.addJoint(distanceJointDef(bob1, bob2, zeroVec3[T](), zeroVec3[T](), T(1.0)))

proc buildOcean[T: SomeFloat](nSeg = 24; rodElems = 16; hs = T(1.0); waves = true): tuple[w: PhysicsWorld[T], buoy: BodyHandle] =
  ## Scene (A): JONSWAP sea, 8,000 kg buoy with a heave Prony term and added
  ## mass, 4 lines x nSeg segments with seabed contact, 0.6 m/s current, a
  ## rodElems-segment Cosserat rod welded to the buoy and a clamped rod.
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
  w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
  if waves and hs > T(0):
    addDirectionalJonswapSpectrum(w.marineSystem.env, hs = hs, tp = T(6.5), gamma = T(3.3),
      nFreq = 12, nDir = 4, meanDirRad = T(0.2), spreadS = T(2.0))
  let buoyShape = boxShape(vec3(T(2), T(0.8), T(2)))
  var bDef = defaultBodyDef[T](buoyShape, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(8000))
  bDef.linDamping = T(0.05); bDef.angDamping = T(0.08)
  let buoy = w.createBody(bDef)
  let mIdx = w.marineSystem.attachMarineBody(buoy, hullPartFromShape(buoyShape),
    addedMass = diagonalAddedMass[T](T(2000), T(6000), T(2000), T(3500), T(3500), T(3500)),
    hasAddedMass = true, useFroudeKrylov = true,
    morison = MorisonParams[T](cdLin: T(0.2), cdQuad: T(0.8), cdAng: T(0.4), areaRef: T(4), lengthRef: T(4)))
  discard w.marineSystem.addPronyTerm(mIdx, 1, PronyTerm[T](alpha: T(0.9), beta: T(1.6), c: T(1400), s: T(300)))
  w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(30), seabedEnabled = true, useMarineEnv = true)
  w.setMooringCurrent(vec3(T(0.6), T(0), T(0.15)))
  var lt = defaultMoorLineType[T]()
  lt.diameter = T(0.08); lt.massPerLen = T(35); lt.ea = T(4.0e7); lt.dampingBA = T(-0.05)
  lt.cdNormal = T(1.6); lt.cdAxial = T(0.05); lt.caNormal = T(1); lt.caAxial = T(0)
  lt.seabedMuAxial = T(0.2); lt.seabedMuTransverse = T(0.5)
  for d in [vec3(T(1), T(0), T(0)), vec3(T(-1), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(-1))]:
    discard w.addMooringLine(lt, nSeg, T(65),
      moorFixed(vec3(d.x * T(52), T(-29.96), d.z * T(52))), moorBody(buoy, vec3(d.x * T(1.6), T(-0.5), d.z * T(1.6))))
  # Rod welded to the buoy top, hanging sideways/up from the deck.
  let segLen = T(1) / T(16)
  var wr = initStraightRod[T](rodElems, segLen * T(rodElems), T(0.02), T(1200), T(5.0e6), T(0.35),
    dir = vec3(T(0.3), T(1), T(0.1)), origin = vec3(T(0), T(0.8), T(0)), iterations = 16, damping = T(1.0))
  wr.attachWeld(0'i32, buoy, vec3(T(0), T(0.8), T(0)))
  discard w.addCosseratRod(wr)
  var rod = initStraightRod[T](16, T(1), T(0.02), T(1200), T(5.0e6), T(0.35), iterations = 24, damping = T(1.5))
  rod.clampNode(0)
  discard w.addCosseratRod(rod)
  (w, buoy)

proc buildRods[T: SomeFloat](): PhysicsWorld[T] =
  ## Scene (B): rsmScalarGS closed ring rod with self-collision plus a ground plane.
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 4
  var w = initWorld[T](cfg = cfg)
  var ring = initCircularRingRod[T](24, T(0.5), T(0.02), T(1200), T(1.0e6), T(0.35),
    zPerturb = T(0.05), solveMode = rsmScalarGS, friction = T(0.6))
  ring.addRodPlane(vec3(T(0), T(1), T(0)), T(-0.2), T(0.9))
  for k in 0 ..< ring.core.nNodes:
    ring.core.pos[k].y += T(0.6)
    ring.core.vel[k].x += T(0.4)
  discard w.addCosseratRod(ring)
  var open = initStraightRod[T](12, T(1.2), T(0.015), T(1200), T(2.0e6), T(0.35),
    dir = vec3(T(1), T(0), T(0)), origin = vec3(T(-0.6), T(0.3), T(0.8)), solveMode = rsmScalarGS)
  open.addRodPlane(vec3(T(0), T(1), T(0)), T(-0.2), T(0.3))
  discard w.addCosseratRod(open)
  w

# ---------------------------------------------------------------------------
# Gates
# ---------------------------------------------------------------------------

proc runGates[T: SomeFloat](label: string) =
  let dt = T(Dt64)

  suite "Slice 57 snapshot subsystems (" & label & ")":

    test "S57-1: round-trip bit-exactness (scenes A, B; step and stepParallel T1/T4/T8; Tier 1 and 2)":
      # Wall-time control (Slice 57 build): continuation horizon H = 60 steps and
      # 20 extra steps before rollback (Note 227 planned 240 / 50; measured 205 s
      # per precision under -opt:speed). Define -d:s57Full for the 240-step horizon.
      const H = (when defined(s57Full): 240 else: 60)
      const Extra = (when defined(s57Full): 50 else: 20)
      var checked = 0
      for scene in ["A", "B"]:
        for snapStep in [60, 137]:
          for threads in [0, 1, 4, 8]:
            var pool = initForkJoinPool(max(1, threads))
            defer: pool.shutdown()
            var w = if scene == "A": buildOcean[T]().w else: buildRods[T]()
            for _ in 0 ..< snapStep: stepper(w, dt, threads, pool)
            let hSnap = w.worldStateHash()
            # reference continuation
            var refr = w
            for _ in 0 ..< H: stepper(refr, dt, threads, pool)
            let hRef = refr.worldStateHash()
            # Tier 2 bytes
            let s = saveWorldBytes(w)
            check s.error == seOk
            check s.data[4] == 2
            # fresh world
            var f = initWorld[T]()
            check restoreWorldBytes(f, s.data) == seOk
            check f.worldStateHash() == hSnap
            for _ in 0 ..< H: stepper(f, dt, threads, pool)
            check f.worldStateHash() == hRef
            # rollback in the same world after 50 extra steps
            var rb = w
            for _ in 0 ..< Extra: stepper(rb, dt, threads, pool)
            check restoreWorldBytes(rb, s.data) == seOk
            check rb.worldStateHash() == hSnap
            for _ in 0 ..< H: stepper(rb, dt, threads, pool)
            check rb.worldStateHash() == hRef
            # Tier 1 checkpoint
            var cp = initWorldCheckpoint[T]()
            check saveCheckpoint(w, cp) == seOk
            check checkpointBytes(cp) == s.data
            var f1 = initWorld[T]()
            check restoreCheckpoint(f1, cp) == seOk
            check f1.worldStateHash() == hSnap
            for _ in 0 ..< H: stepper(f1, dt, threads, pool)
            check f1.worldStateHash() == hRef
            var rb1 = w
            for _ in 0 ..< Extra: stepper(rb1, dt, threads, pool)
            check restoreCheckpoint(rb1, cp) == seOk
            check rb1.worldStateHash() == hSnap
            for _ in 0 ..< H: stepper(rb1, dt, threads, pool)
            check rb1.worldStateHash() == hRef
            inc checked
            echo &"  [S57-1 {label}] scene {scene} snap@{snapStep} " &
              (if threads == 0: "serial" else: &"stepParallel T{threads}") &
              &" bytes={s.data.len} mask={snapshotSubsystems(s.data)} hSnap={hSnap:016X} hRef@+{H}={hRef:016X} OK"
      echo &"  [S57-1 {label}] configurations checked: {checked}"

    test "S57-2: rollback loop and steady-state allocations":
      var w = buildOcean[T]().w
      for _ in 0 ..< 60: w.step(dt)
      var refr = w
      var cp = initWorldCheckpoint[T]()
      for c in 0 ..< 10:
        check saveCheckpoint(w, cp) == seOk
        for _ in 0 ..< 30: w.step(dt)
        check restoreCheckpoint(w, cp) == seOk
        for _ in 0 ..< 30: w.step(dt)
      for _ in 0 ..< 300: refr.step(dt)
      check w.worldStateHash() == refr.worldStateHash()
      echo &"  [S57-2 {label}] 10 rollback cycles final hash {w.worldStateHash():016X} == straight run {refr.worldStateHash():016X}: {w.worldStateHash() == refr.worldStateHash()}"
      var dst: seq[byte] = @[]
      # warm-up cycles for both cp.stage and global byte-restore stage (as S53-9)
      for _ in 0 ..< 2:
        check saveCheckpoint(w, cp) == seOk
        for _ in 0 ..< 30: w.step(dt)
        check restoreCheckpoint(w, cp) == seOk
        for _ in 0 ..< 30: w.step(dt)
        check saveWorldBytesInto(w, dst) == seOk
        check restoreWorldBytes(w, dst) == seOk
      when defined(nimAllocStats):
        let before = getAllocStats()
        for _ in 0 ..< 5:
          doAssert saveCheckpoint(w, cp) == seOk
          for _ in 0 ..< 30: w.step(dt)
          doAssert restoreCheckpoint(w, cp) == seOk
          for _ in 0 ..< 30: w.step(dt)
          doAssert saveWorldBytesInto(w, dst) == seOk
          doAssert restoreWorldBytes(w, dst) == seOk
        let after = getAllocStats()
        let diff = $(after - before)
        echo &"  [S57-2 {label}] 5 cycles (saveCheckpoint, restoreCheckpoint, saveWorldBytesInto, restoreWorldBytes, 60 steps): {diff}"
        check diff == "(allocCount: 0, deallocCount: 0)"
      else:
        echo &"  [S57-2 {label}] nimAllocStats not defined; allocation audit skipped in this build"

    test "S57-3: compatibility (v1 byte identity, versions, masks, layout, Trap T3, peek)":
      # (a) rigid-only pyramid bytes identical to the pre-Slice-57 build
      block:
        var w = buildPyramid[T]()
        for _ in 0 ..< 60: w.step(dt)
        let s = saveWorldBytes(w)
        check s.error == seOk
        check s.data[4] == 1
        let crc = cgCodec.crc32c(s.data)
        let fnv = fnv1a64(s.data)
        when T is float64:
          check crc == PyramidCrcF64 and fnv == PyramidFnvF64 and s.data.len == PyramidLenF64
        else:
          check crc == PyramidCrcF32 and fnv == PyramidFnvF32 and s.data.len == PyramidLenF32
        check snapshotSubsystems(s.data) == {}
        echo &"  [S57-3a {label}] pyramid bytes={s.data.len} crc32c=0x{crc:08X} fnv1a64=0x{fnv:016X} version={s.data[4]}"
        let good = s.data
        # (b) version 3
        block:
          var d = good; d[4] = 3; fixCrc(d)
          var dst = w
          check restoreWorldBytes(dst, d) == seUnsupportedVersion
          check validateWorldBytes(d) == seUnsupportedVersion
        # (c) v2 with mask 0 or an unknown mask bit (bit 3 ssPropulsion in S58, bit 4 ssSteepWave in S60)
        block:
          var d = good; d[4] = 2; fixCrc(d)
          var dst = w
          check restoreWorldBytes(dst, d) == seBadFlags
          # Slice 61: bits 5..7 are now ORBT/VEHI/FRAC, so the unknown-bit case
          # uses bit 8 (byte 17 = 1); bit 31 is checked as well.
          # Slice 63: bits 8..10 are now ARTI/EMAG/AERO, so the unknown-bit case
          # moves to bit 12 (byte 17 = 0x10), skipping bit 11 (wave 4 MPM).
          # Slice 65: bits 11..12 are now MPMS/GRAN, so use the computed first free bit.
          var d2 = good; d2[4] = 2; d2.setMaskBit(firstFreeMaskBit); fixCrc(d2)
          check restoreWorldBytes(dst, d2) == seBadFlags
          check validateWorldBytes(d2) == seBadFlags
          var d3 = good; d3[4] = 2; d3[19] = 0x80; fixCrc(d3)
          check restoreWorldBytes(dst, d3) == seBadFlags
          check validateWorldBytes(d3) == seBadFlags
      # (d) layout mismatches
      var (ow, _) = buildOcean[T]()
      for _ in 0 ..< 60: ow.step(dt)
      let os = saveWorldBytes(ow)
      check os.error == seOk
      let oh = ow.worldStateHash()
      block:
        # mask bit set without its chunk: clear MOOR bit (bit 2) but keep chunk
        var d = os.data; d[16] = d[16] and not 4'u8; fixCrc(d)
        var dst = ow
        let e = restoreWorldBytes(dst, d)
        check e == seBadChunkLayout
        check dst.worldStateHash() == oh
        echo &"  [S57-3d {label}] MOOR chunk without mask bit -> {e}"
      block:
        # chunk missing while bit set: drop the MOOR chunk (it is last)
        let mc = findChunk(os.data, "MOOR")
        var d = os.data[0 ..< mc.envStart]
        wrU32(d, 8, uint32(d.len - 24))
        wrU32(d, 12, rdU32(d, 12) - 1)
        fixCrc(d)
        var dst = ow
        let e = restoreWorldBytes(dst, d)
        check e == seBadChunkLayout
        check dst.worldStateHash() == oh
        echo &"  [S57-3d {label}] MOOR mask bit without chunk -> {e}"
      block:
        # v1 stream with a ROD1 chunk appended
        var pw = buildPyramid[T]()
        for _ in 0 ..< 60: pw.step(dt)
        let ps = saveWorldBytes(pw)
        let rc = findChunk(os.data, "ROD1")
        var d = ps.data
        for k in rc.envStart ..< rc.envStart + 8 + rc.len: d.add(os.data[k])
        wrU32(d, 8, uint32(d.len - 24))
        wrU32(d, 12, rdU32(d, 12) + 1)
        fixCrc(d)
        check d[4] == 1
        var dst = pw
        let e = restoreWorldBytes(dst, d)
        check e == seBadChunkLayout
        echo &"  [S57-3d {label}] v1 stream carrying ROD1 -> {e}"
      # (e) Trap T3: legacy v1 partial stream
      block:
        var pw = buildPyramid[T]()
        for _ in 0 ..< 60: pw.step(dt)
        let ps = saveWorldBytes(pw)
        var legacyPartial = ps.data
        legacyPartial[7] = legacyPartial[7] or 2'u8
        fixCrc(legacyPartial)
        var dst = ow  # has moorings, rods, marine
        check restoreWorldBytes(dst, legacyPartial) == seOk
        check dst.mooringSystem.lines.len == 4
        check dst.cosseratRods.len == 2
        check dst.marineSystem.bodies.len == 1
        echo &"  [S57-3e {label}] legacy v1 sfPartial restore keeps moorings={dst.mooringSystem.lines.len} rods={dst.cosseratRods.len} marine={dst.marineSystem.bodies.len}"
        var dst2 = ow
        check restoreWorldBytes(dst2, ps.data) == seOk
        check dst2.mooringSystem.lines.len == 0
        check dst2.cosseratRods.len == 0
        check dst2.marineSystem.bodies.len == 0
        check dst2.worldStateHash() == pw.worldStateHash()
        echo &"  [S57-3e {label}] v1 non-partial restore resets moorings={dst2.mooringSystem.lines.len} rods={dst2.cosseratRods.len} marine={dst2.marineSystem.bodies.len}"
        # v2 stream lacking a subsystem bit resets that subsystem
        var rodOnly = buildRods[T]()
        for _ in 0 ..< 30: rodOnly.step(dt)
        let rs = saveWorldBytes(rodOnly)
        check snapshotSubsystems(rs.data) == {ssCosseratRods}
        var dst3 = ow
        check restoreWorldBytes(dst3, rs.data) == seOk
        check dst3.mooringSystem.lines.len == 0 and dst3.marineSystem.bodies.len == 0
        check dst3.cosseratRods.len == 2
        check dst3.worldStateHash() == rodOnly.worldStateHash()
      # (f) snapshotSubsystems reports the mask
      block:
        check snapshotSubsystems(os.data) == {ssCosseratRods, ssMarine, ssMooring}
        var rw = buildRods[T]()
        let rs = saveWorldBytes(rw)
        check snapshotSubsystems(rs.data) == {ssCosseratRods}
        var mw = initWorld[T]()
        mw.marineSystem = initMarineSystem[T]()
        let sph = sphereShape(T(0.5))
        let b = mw.createBody(defaultBodyDef[T](sph, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(10)))
        discard mw.marineSystem.attachMarineBody(b, hullPartFromShape(sph))
        check snapshotSubsystems(saveWorldBytes(mw).data) == {ssMarine}
        check snapshotSubsystems(@[1'u8, 2, 3]) == {}
        echo &"  [S57-3f {label}] snapshotSubsystems ocean={snapshotSubsystems(os.data)} rods={snapshotSubsystems(rs.data)} marine={snapshotSubsystems(saveWorldBytes(mw).data)}"

    test "S57-4: adversarial corruption sweep (truncate / bit-flip in ROD1, MARN, MOOR)":
      var (w, _) = buildOcean[T]()
      for _ in 0 ..< 60: w.step(dt)
      let s = saveWorldBytes(w)
      let h0 = w.worldStateHash()
      for tag in ["ROD1", "MARN", "MOOR"]:
        let c = findChunk(s.data, tag)
        var truncErr = 0
        var truncOk = 0
        for off in c.envStart ..< c.envStart + 8 + c.len:
          var d = s.data[0 ..< off]
          var dst = w
          let e = restoreWorldBytes(dst, d)
          check e != seOk
          if e != seOk:
            inc truncErr
            check dst.worldStateHash() == h0
          else:
            inc truncOk
        var numericalReports = 0
        var flipErr = 0
        var flipOk = 0
        var stepped = 0
        var errKinds: seq[SnapshotError] = @[]
        # Every flip is restored; accepted flips are stepped 10x on a
        # deterministic stride (<= ~64 per chunk) to keep the gate under a
        # minute (exhaustive stepping measured ~57 ms/case, ~45 min total).
        let stepStride = max(1, (2 * (8 + c.len)) div 64)
        for off in c.envStart ..< c.envStart + 8 + c.len:
          for bit in [0, 7]:
            var d = s.data
            d[off] = d[off] xor byte(1 shl bit)
            fixCrc(d)
            var dst = w
            let e = restoreWorldBytes(dst, d)
            if e != seOk:
              inc flipErr
              check dst.worldStateHash() == h0
              if e notin errKinds: errKinds.add(e)
            else:
              inc flipOk
              if flipOk mod stepStride == 1 or stepStride == 1:
                inc stepped
                # Deliberately corrupted snapshots: default validation must report
                # any non-finite diagnostic consistently. Preserve the original
                # ten legacy steps on a separate copy.
                var checkedWorld = dst
                for _ in 0 ..< 10:
                  try:
                    checkedWorld.step(dt)
                  except NumericalError as err:
                    let diag = err.diagnostic
                    inc numericalReports
                    check not diag.isOk
                    check diag.subsystem != nsNone
                    check diag == checkedWorld.lastNumericalDiagnostic()
                    if checkedWorld.isNumericallyFaulted():
                      check checkedWorld.tryStep(dt) == diag
                    break
                dst.setNumericalPolicy(npLegacyOff)
                for _ in 0 ..< 10: dst.step(dt)
        echo &"  [S57-4 {label}] {tag}: default numerical reports={numericalReports}"
        echo &"  [S57-4 {label}] {tag}: chunk bytes={8 + c.len} truncations={truncErr + truncOk} (errors {truncErr}, accepted {truncOk}); bitflips={flipErr + flipOk} (errors {flipErr}, accepted {flipOk}, stepped 10x {stepped}) error kinds={errKinds}"

    test "S57-5: handle validation (stale generations)":
      var (w, buoy) = buildOcean[T]()
      for _ in 0 ..< 60: w.step(dt)
      let s = saveWorldBytes(w)
      let h0 = w.worldStateHash()
      # destroy the buoy after saving; restore into a world whose slot table differs
      var dw = w
      check dw.destroyBody(buoy)
      let s2 = saveWorldBytes(dw, allowPartial = true)
      discard s2
      check restoreWorldBytes(dw, s.data) == seOk
      check dw.worldStateHash() == h0
      echo &"  [S57-5 {label}] restore of pre-destroy snapshot into post-destroy world: hash equal {dw.worldStateHash() == h0}"
      proc findHandle(d: openArray[byte]; c: ChunkLoc; h: BodyHandle): seq[int] =
        result = @[]
        var pat = newSeq[byte](8)
        wrU32(pat, 0, h.index)
        wrU32(pat, 4, h.gen)
        for p in c.start .. c.start + c.len - 8:
          var m = true
          for k in 0 ..< 8:
            if d[p + k] != pat[k]: m = false
          if m: result.add(p)
      for (tag, h) in [("ROD1", buoy), ("MARN", buoy), ("MOOR", buoy)]:
        let c = findChunk(s.data, tag)
        let hits = findHandle(s.data, c, h)
        check hits.len >= 1
        var d = s.data
        for p in hits:
          wrU32(d, p + 4, h.gen + 7'u32)
        fixCrc(d)
        var dst = w
        let e = restoreWorldBytes(dst, d)
        check e == seInconsistentState
        check dst.worldStateHash() == h0
        echo &"  [S57-5 {label}] stale generation in {tag} ({hits.len} handle occurrence(s)) -> {e}, world untouched {dst.worldStateHash() == h0}"

    test "S57-6: honest coverage and partial snapshots":
      var (w, _) = buildOcean[T]()
      for _ in 0 ..< 30: w.step(dt)
      check coveredSubsystems(w) == {ssCosseratRods, ssMarine, ssMooring}
      check activeOptionalSubsystems(w).len == 0
      var pw = buildPyramid[T]()
      check coveredSubsystems(pw) == {}
      # Slice 65: MPM and granular are covered too; an anonymous aero wind is the
      # only remaining uncovered state (the AERO chunk is written without the wind).
      proc anonWind(p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
        vec3(T(1), T(0), T(0))
      w.aeroSystem.setWind(anonWind)
      check activeOptionalSubsystems(w) == @["aeroSystem(anonymous wind)"]
      check saveWorldBytes(w).error == seUnsupportedActiveSubsystem
      var cp = initWorldCheckpoint[T]()
      check saveCheckpoint(w, cp) == seUnsupportedActiveSubsystem
      let p = saveWorldBytes(w, allowPartial = true)
      check p.error == seOk
      check p.data[4] == 2
      check (p.data[7] and 2'u8) != 0
      check snapshotSubsystems(p.data) == {ssCosseratRods, ssMarine, ssMooring, ssAero}
      check hasChunk(p.data, "ROD1") and hasChunk(p.data, "MARN") and hasChunk(p.data, "MOOR")
      var lw = initWorld[T]()
      check restoreWorldBytes(lw, p.data) == seOk
      check lw.cosseratRods.len == 2 and lw.mooringSystem.lines.len == 4 and lw.marineSystem.bodies.len == 1
      echo &"  [S57-6 {label}] partial v2 bytes={p.data.len} mask={snapshotSubsystems(p.data)} sfPartial={(p.data[7] and 2'u8) != 0} activeOptional={activeOptionalSubsystems(w)}"

    test "S57-A: adversarial parameter sweep":
      # Wall-time control per Note 227 §6: N = 256 and 512-node rod cases run in
      # float64 only (reduced grid in float32: 3x2x3x3 = 54 cases). In unoptimized
      # debug builds, heavy (N=256 or rod=512) cases also restrict hs/snapStep so
      # nimble test finishes well under 120 s; -d:release runs the full f64 108-case grid.
      let t0 = getMonoTime()
      var cases = 0
      var worstImmediate = true
      const isF64 = T is float64
      # Full 3x2x3x3 = 54-case grid for N in {1,8,64} x rod in {2,32} in both f64 and f32.
      # Wall-time control per Note 227 §6: N=256 and 512-node rod cases run in f64 only
      # (and N=256 uses snapStep in [1, 17] in release / [1] in debug so total runtime
      # stays well under 120 s in both release and debug nimble test).
      # Wall-time control (amended in the Slice 57 build after the Note 227 grid
      # measured ~130 s in -d:release and >8 min in debug nimble test): the default
      # grid sweeps N in {1,8,64} x rod in {2,32} x hs in {0, 2.0} x snapStep in {1, 17}
      # (N=64 only at Hs=2 m) in both precisions, plus two float64 extremes
      # (N=128 calm sea, 512-node rod in Hs=2 m) at snapStep 1. Define -d:s57Full for
      # the original Note 227 grid (hs 0.5 and snapStep 240 included).
      let full = defined(s57Full)
      let segGrid = if isF64 and full: @[1, 8, 64, 256] else: @[1, 8, 64]
      let rodGrid = if isF64 and full: @[2, 32, 512] else: @[2, 32]
      var configs: seq[tuple[nSeg, rodElems: int, hsGrid: seq[T], snapSteps: seq[int]]] = @[]
      for nSeg in segGrid:
        for rodElems in rodGrid:
          let heavy = (nSeg == 256) or (rodElems == 512)
          if not heavy and nSeg == 64 and not full:
            configs.add((nSeg, rodElems, @[T(2.0)], @[1, 17]))
          elif not heavy:
            configs.add((nSeg, rodElems,
              (if full: @[T(0), T(0.5), T(2.0)] else: @[T(0), T(2.0)]),
              (if full: @[1, 17, 240] else: @[1, 17])))
          elif nSeg == 256 and rodElems == 512: configs.add((nSeg, rodElems, @[T(2.0)], @[1]))
          elif nSeg == 256: configs.add((nSeg, rodElems, @[T(0)], @[1, 17]))
          else: configs.add((nSeg, rodElems, @[T(2.0)], @[1, 17, 240]))
      if isF64 and not full:
        configs.add((128, 2, @[T(0)], @[1]))
        configs.add((1, 512, @[T(2.0)], @[1]))
      for cfgCase in configs:
          let (nSeg, rodElems, hsGrid, snapSteps) = cfgCase
          let maxStep = snapSteps[^1] + 60
          for hs in hsGrid:
            let tc = getMonoTime()
            var (w, _) = buildOcean[T](nSeg = nSeg, rodElems = rodElems, hs = hs, waves = hs > T(0))
            var snaps: seq[tuple[step: int, hSnap: uint64, data: seq[byte]]] = @[]
            var refHashes: seq[tuple[step: int, h: uint64]] = @[]
            for st in 1 .. maxStep:
              w.step(dt)
              if st in snapSteps:
                let hSnap = w.worldStateHash()
                let s = saveWorldBytes(w)
                check s.error == seOk
                snaps.add((st, hSnap, s.data))
              for ss in snapSteps:
                if st == ss + 60:
                  refHashes.add((ss, w.worldStateHash()))
            for i in 0 ..< snaps.len:
              var f = initWorld[T]()
              check restoreWorldBytes(f, snaps[i].data) == seOk
              let imm = f.worldStateHash() == snaps[i].hSnap
              check imm
              for _ in 0 ..< 60: f.step(dt)
              var want = 0'u64
              for rh in refHashes:
                if rh.step == snaps[i].step: want = rh.h
              let cont = f.worldStateHash() == want
              check cont
              if not (imm and cont): worstImmediate = false
              inc cases
            when defined(s57Timing):
              echo &"    [S57-A timing] nSeg={nSeg} rod={rodElems} hs={hs} snaps={snapSteps} {float64(inNanoseconds(getMonoTime() - tc)) * 1e-9:.2f} s"
      let el = float64(inNanoseconds(getMonoTime() - t0)) * 1e-9
      echo &"  [S57-A {label}] cases={cases}, all immediate+60-step hashes equal: {worstImmediate}, elapsed {el:.2f} s"

runGates[float64]("float64")
runGates[float32]("float32")
