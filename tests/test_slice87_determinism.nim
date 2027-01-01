## Build Slice 87 S87-7: determinism, TRKV v2 snapshots, v1 migration and
## corruption rejection through the real world stepping API.
import std/[math, unittest, os, json, strutils, strformat]
import nim_physics
import ../cg/universal_binary_codec_nim/src/binary_codec_lib as codec
import ../cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib
import ./slice87_common

func fixturePath87(name: string): string =
  currentSourcePath().parentDir / "fixtures" / name

proc readBytes87(path: string): seq[byte] =
  let s = readFile(path)
  result = newSeq[byte](s.len)
  for i, c in s: result[i] = byte(c)

func getU32At(d: openArray[byte]; p: int): uint32 =
  uint32(d[p]) or (uint32(d[p+1]) shl 8) or (uint32(d[p+2]) shl 16) or (uint32(d[p+3]) shl 24)

proc putU32At(d: var seq[byte]; p: int; v: uint32) =
  for k in 0 ..< 4: d[p+k] = byte((v shr (8*k)) and 255'u32)

func trkvStart(d: openArray[byte]): int =
  var p = 24
  while p + 8 <= d.len:
    if char(d[p]) == 'T' and char(d[p+1]) == 'R' and char(d[p+2]) == 'K' and char(d[p+3]) == 'V':
      return p
    p += 8 + int(getU32At(d, p + 4))
  -1

proc trkvPayload(d: seq[byte]): seq[byte] =
  let p = trkvStart(d)
  doAssert p >= 0
  d[(p + 8) ..< (p + 8 + int(getU32At(d, p + 4)))]

proc replaceTrkv(d: seq[byte]; payload: seq[byte]): seq[byte] =
  let p = trkvStart(d)
  doAssert p >= 0
  let endPos = p + 8 + int(getU32At(d, p + 4))
  result = d[0 ..< p + 8]
  result.add payload
  if endPos < d.len: result.add d[endPos ..< d.len]
  putU32At(result, p + 4, uint32(payload.len))
  putU32At(result, 8, uint32(result.len - 24))
  var crc = codec.crc32c(result.toOpenArray(0, 19))
  crc = codec.crc32cUpdate(crc, result.toOpenArray(24, result.len - 1))
  putU32At(result, 20, crc)

proc putFloatAt(d: var seq[byte]; p: int; value: float; bytes: int) =
  var bits: uint64
  if bytes == 4: bits = uint64(cast[uint32](float32(value)))
  else: bits = cast[uint64](float64(value))
  for k in 0 ..< bytes: d[p+k] = byte((bits shr (8*k)) and 255'u64)

type
  DetWorld[T: SomeFloat] = object
    w: PhysicsWorld[T]
    platform: BodyHandle

proc detWorld[T: SomeFloat](mixed = false): DetWorld[T] =
  result.w = baseWorld87[T]()
  # Static ground under the first two crawlers; the third rides a dynamic platform.
  discard result.w.addBox87(vec3(T(25), T(1), T(10)), vec3(T(10), T(-1), T(0)))
  var floor = defaultBodyDef[T](boxShape(vec3(T(20), T(1), T(20))), btStatic,
    pos = vec3(T(70), T(-3), T(0)))
  floor.friction = T(0)
  discard result.w.createBody(floor)
  result.platform = result.w.addBox87(vec3(T(10), T(1), T(10)), vec3(T(70), T(-1), T(0)),
                                      btDynamic, 100000)
  let g = geom87("G11")
  for x in [0.0, 20.0, 70.0]:
    discard result.w.addCrawlerAt87(g, vec3(T(x), crawlerRideHeight[T](), T(0)))
  if mixed:
    result.w.setTrackedSoilResponse(1'i32, tsrLegacyDiscrete)

proc detStep[T: SomeFloat](d: var DetWorld[T]; i: int) =
  if i == 120:
    for k in 0'i32 .. 2'i32: d.w.drive87(k, -0.1, 0.1)
  elif i == 600:
    for k in 0'i32 .. 2'i32: d.w.drive87(k, 0.1, -0.1)
  if i >= 960 and i < 1008:
    d.w.applyForce(d.w.trackedSystem.vehicles[1].chassis, vec3(T(0), T(3 * 11000 * 9.81), T(0)))

proc detWorldFrom[T: SomeFloat](mixed = false): PhysicsWorld[T] =
  detWorld[T](mixed).w

proc runDet[T: SomeFloat](workers = 0; mixed = false): seq[uint64] =
  var d = detWorld[T](mixed)
  let h = T(1) / T(120)
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  var lifted, landed = false
  for i in 0 ..< 1440:
    d.detStep(i)
    if workers > 0: d.w.stepParallel(h, pool)
    else: d.w.step(h)
    result.add d.w.worldStateHash()
    let second = unsafeAddr d.w.trackedSystem.vehicles[1]
    if i > 960 and i < 1200 and second[].states[0].normalLoad == T(0) and
       second[].states[1].normalLoad == T(0):
      lifted = true
    if i == 1439:
      landed = second[].states[0].normalLoad > T(0) and second[].states[1].normalLoad > T(0)
  if workers > 0: pool.shutdown()
  check lifted
  check landed

proc determinismSuite[T: SomeFloat]() =
  let h = T(1) / T(120)
  let suffix = when T is float32: "f32" else: "f64"
  suite "S87-7 determinism and snapshots " & $T:
    test "serial rerun and 1, 4 and 8 workers are bit-identical":
      let reference = runDet[T]()
      check runDet[T]() == reference
      for workers in [1, 4, 8]:
        let parallel = runDet[T](workers)
        check parallel.len == reference.len
        var firstDiff = -1
        for i in 0 ..< min(parallel.len, reference.len):
          if parallel[i] != reference[i]:
            firstDiff = i
            break
        echo &"S87-7 {$T} workers={workers}: first difference={firstDiff} final={parallel[^1]}"
        check firstDiff == -1

    for phase in 0 ..< 3:
      let ph = phase
      let names = ["continuous transport", "immediately after reversal", "airborne"]
      test "restore during " & names[ph]:
        var d = detWorld[T]()
        var restored = detWorld[T]()
        let restoreAt = [360, 601, 1020][ph]
        var identical = true
        for i in 0 ..< 1440:
          if i == restoreAt:
            let v = d.w.trackedSystem.vehicles[1]
            if ph == 0:
              check v.states[0].normalLoad > T(0)
              check abs(v.states[0].omega) > T(0)
            elif ph == 1:
              check v.controls.speedLeft > T(0)
              check v.states[0].omega > T(0)
            else:
              check v.states[0].normalLoad == T(0)
              check v.states[1].normalLoad == T(0)
            let saved = d.w.save87()
            check restored.w.restoreWorldBytes(saved) == seOk
            check restored.w.worldStateHash() == d.w.worldStateHash()
            check trkvPayload(restored.w.save87()) == trkvPayload(saved)
            check getU32At(trkvPayload(saved), 0) == 2
          d.detStep(i)
          d.w.step(h)
          if i >= restoreAt:
            restored.detStep(i)
            restored.w.step(h)
            if restored.w.worldStateHash() != d.w.worldStateHash(): identical = false
        check identical

    test "restore during sleep and continue through wake":
      var r = rig87[T](geom87("G11"), sleep = true)
      r.w.drive87(r.vi, 0, 0, 1)
      for i in 0 ..< 120 * 5: r.w.step(h)
      check r.w.arena.isSleeping(int(r.w.arena.denseIndex(r.veh87.chassis)))
      let saved = r.w.save87()
      var other = rig87[T](geom87("G11"), sleep = true)
      check other.w.restoreWorldBytes(saved) == seOk
      check other.w.arena.isSleeping(int(other.w.arena.denseIndex(other.veh87.chassis)))
      check trkvPayload(other.w.save87()) == trkvPayload(saved)
      var identical = true
      for i in 0 ..< 240:
        if i == 60:
          r.w.drive87(r.vi, -0.1, 0.1)
          other.w.drive87(other.vi, -0.1, 0.1)
        r.w.step(h)
        other.w.step(h)
        if r.w.worldStateHash() != other.w.worldStateHash(): identical = false
      check identical
      check not other.w.arena.isSleeping(int(other.w.arena.denseIndex(other.veh87.chassis)))

    test "mixed continuous and legacy vehicles":
      var d = detWorld[T](mixed = true)
      var restored = detWorld[T]()
      var identical = true
      for i in 0 ..< 720:
        if i == 360:
          let saved = d.w.save87()
          check restored.w.restoreWorldBytes(saved) == seOk
          check trkvPayload(restored.w.save87()) == trkvPayload(saved)
          check restored.w.trackedSoilResponse(0'i32) == tsrContinuousYaw
          check restored.w.trackedSoilResponse(1'i32) == tsrLegacyDiscrete
          check restored.w.trackedSoilResponse(2'i32) == tsrContinuousYaw
        d.detStep(i)
        d.w.step(h)
        if i >= 360:
          restored.detStep(i)
          restored.w.step(h)
          if restored.w.worldStateHash() != d.w.worldStateHash(): identical = false
      check identical

    test "TRKV v1 legacy fixture migration":
      let path = fixturePath87("slice87_trkv_v1_" & suffix & ".bin")
      let bytes = readBytes87(path)
      let expectedSha = when T is float32:
          "ca8b35d24072dd39041502190472cf6050b58a3729b39c42f19623ffeb3f870d"
        else:
          "808ca020fe46874ce5cabd750ebe34392fb9f634427bd7d7f8b2618c0b5812bd"
      check sha256Hex(readFile(path)) == expectedSha
      let h0 = when T is float32: 14617491075248615435'u64 else: 6970782868923073665'u64
      let h1 = when T is float32: 7390893468640345350'u64 else: 10456215240930022711'u64
      let hs = T(1) / T(240)
      var original = engineWorld[T](geom87("G11"), true, sandyLoamSoil[T]())
      original.setTrackedSoilResponse(0'i32, tsrLegacyDiscrete)
      for i in 0 ..< 240: original.step(hs)
      original.drive87(0'i32, -0.1, 0.1)
      for i in 0 ..< 720: original.step(hs)
      check original.worldStateHash() == h0
      var legacy = engineWorld[T](geom87("G11"), true, sandyLoamSoil[T]())
      check getU32At(trkvPayload(bytes), 0) == 1
      check legacy.restoreWorldBytes(bytes) == seOk
      check legacy.worldStateHash() == h0
      check legacy.trackedSoilResponse(0'i32) == tsrLegacyDiscrete
      let v2 = legacy.save87()
      check getU32At(trkvPayload(v2), 0) == 2
      var migrated = engineWorld[T](geom87("G11"), true, sandyLoamSoil[T]())
      check migrated.restoreWorldBytes(v2) == seOk
      check migrated.trackedSoilResponse(0'i32) == tsrLegacyDiscrete
      var identical = true
      for i in 0 ..< 240:
        original.step(hs)
        legacy.step(hs)
        migrated.step(hs)
        if original.worldStateHash() != legacy.worldStateHash() or
           original.worldStateHash() != migrated.worldStateHash():
          identical = false
      check identical
      check legacy.worldStateHash() == h1
      check migrated.worldStateHash() == h1
      expect ValueError:
        legacy.setTrackedSoilResponse(0'i32, tsrContinuousYaw)

    test "corrupt TRKV v2 snapshots are rejected atomically":
      var r = rig87[T](geom87("G11"))
      r.w.drive87(r.vi, -0.1, 0.1)
      for i in 0 ..< 120: r.w.step(h)
      let saved = r.w.save87()
      let hashBefore = r.w.worldStateHash()
      let payload = trkvPayload(saved)
      let per = 2 + 4 * sizeof(T) + 88
      let trailer = payload.len - per - 4
      check getU32At(payload, trailer) == 1
      let entry = trailer + 4

      # Rebuilding an unmodified chunk must preserve a loadable snapshot.
      var control = rig87[T](geom87("G11"))
      check control.w.restoreWorldBytes(replaceTrkv(saved, payload)) == seOk

      proc reject(r: var Rig87[T]; saved: seq[byte]; payload: seq[byte]; label: string) =
        let beforeHash = r.w.worldStateHash()
        let e = r.w.restoreWorldBytes(replaceTrkv(saved, payload))
        if e == seOk: echo "unexpectedly accepted: ", label
        check e != seOk
        check e != seChecksumMismatch
        if label.startsWith("version"):
          check e == seUnsupportedVersion
        check r.w.worldStateHash() == beforeHash
        check r.w.save87() == saved

      for version in [0'u32, 3'u32]:
        var p = payload
        putU32At(p, 0, version)
        reject(r, saved, p, "version " & $version)
      for cut in [1, per div 2, per, per + 2]:
        reject(r, saved, payload[0 ..< payload.len-cut], "truncated trailer")
      var trailing = payload
      trailing.add 0'u8
      reject(r, saved, trailing, "trailing byte")
      for count in [0'u32, 2'u32]:
        var p = payload
        putU32At(p, trailer, count)
        reject(r, saved, p, "wrong vehicle count")
      block:
        var p = payload
        p[entry] = 2
        reject(r, saved, p, "mode 2")
      for bit in 2 .. 7:
        var p = payload
        p[entry+1] = p[entry+1] or byte(1 shl bit)
        reject(r, saved, p, "invalid flag bits")
      for z in [-0.1, NaN, Inf, -Inf]:
        var p = payload
        putFloatAt(p, entry+2, z, sizeof(T))
        reject(r, saved, p, "invalid zeta")
      for f in 1 .. 3:
        for z in [NaN, Inf, -Inf]:
          var p = payload
          putFloatAt(p, entry+2+f*sizeof(T), z, sizeof(T))
          reject(r, saved, p, "nonfinite filter")
      for c in 0 ..< 11:
        for z in [NaN, Inf]:
          var p = payload
          putFloatAt(p, entry+2+4*sizeof(T)+c*8, z, 8)
          reject(r, saved, p, "nonfinite correction")
      check r.w.worldStateHash() == hashBefore

    test "non-tracked world matches baseline and writes no TRKV":
      var w = initWorld[T](defaultSolverConfig[T](), defaultSleepConfig[T]())
      discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(20), T(1), T(20))), btStatic,
        pos = vec3(T(0), T(-1), T(0))))
      for i in 0 ..< 3:
        discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.4), T(0.4), T(0.4))), btDynamic,
          pos = vec3(T(0.1) * T(i), T(0.5) + T(0.9) * T(i), T(0)), mass = T(10)))
      for i in 0 ..< 240: w.step(T(1) / T(240))
      let baseline = parseJson(readFile(fixturePath87("slice87_baseline.json")))
      let expected = parseBiggestUInt(baseline["nontracked_hash_" & suffix].getStr).uint64
      check w.worldStateHash() == expected
      let saved = w.save87()
      check ssTracked notin snapshotSubsystems(saved)
      check trkvStart(saved) < 0
      var restored = rig87[T](geom87("G11")).w
      check restored.restoreWorldBytes(saved) == seOk
      check restored.worldStateHash() == expected
      let again = restored.save87()
      check again == saved
      check ssTracked notin snapshotSubsystems(again)

determinismSuite[float64]()
determinismSuite[float32]()
