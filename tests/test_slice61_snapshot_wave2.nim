## Build Slice 61 Verification Suite (S61-1 .. S61-8)
## NPHY v2 snapshot coverage wave 2: orbitalSystem (ORBT, bit 5), vehicleSystem
## (VEHI, bit 6) and fractureSystem (FRAC, bit 7), plus the hashOrbitalSystem
## hash-gap fix. Every gate runs in float64 and float32, end to end through
## PhysicsWorld[T].step().

import std/[unittest, strformat, math, times, monotimes]
when defined(nimAllocStats):
  import std/strutils
import nim_physics
import cg/universal_binary_codec_nim/src/binary_codec_lib as cgCodec

const Dt64 = 1.0 / 60.0
const NParity = 120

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

proc chunkLen(d: openArray[byte]; tag: string): int =
  if hasChunk(d, tag): findChunk(d, tag).len else: 0

proc sameEvents[T: SomeFloat](a, b: PhysicsWorld[T]): bool =
  let ea = a.fractureEvents()
  let eb = b.fractureEvents()
  if ea.len != eb.len: return false
  for i in 0 ..< ea.len:
    if ea[i].parentHandle != eb[i].parentHandle: return false
    if ea[i].childHandles != eb[i].childHandles: return false
    if ea[i].impactPoint != eb[i].impactPoint or ea[i].impactNormal != eb[i].impactNormal: return false
    if ea[i].totalImpulse != eb[i].totalImpulse or ea[i].availableEnergy != eb[i].availableEnergy: return false
    if ea[i].griffithEnergy != eb[i].griffithEnergy or ea[i].crackArea != eb[i].crackArea: return false
    if ea[i].generation != eb[i].generation: return false
  true

# ---------------------------------------------------------------------------
# Scenes
# ---------------------------------------------------------------------------

proc noSleep[T: SomeFloat](): SleepConfig[T] =
  result = defaultSleepConfig[T]()
  result.timeBeforeSleep = T(1e9)

proc buildVehicle[T: SomeFloat](drop = T(0); twoCars = false; soil = false): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 2
  result = initWorld[T](cfg, noSleep[T]())
  let ground = result.createBody(defaultBodyDef[T](boxShape(vec3(T(200), T(1), T(200))), btStatic, pos = vec3(T(0), T(-1), T(0))))
  if soil:
    result.registerBodySoil(ground, drySandSoil[T]())
  let v0 = result.makeFourWheelVehicle(vec3(T(0), T(0.89) + drop, T(0)), mass = T(1500), arbK = T(12000))
  var c0 = result.vehicleSystem.vehicles[int(v0)].controls
  c0.throttle = T(0.6); c0.steerAngle = T(0.08)
  result.setVehicleControls(v0, c0)
  if twoCars:
    let v1 = result.makeFourWheelVehicle(vec3(T(-12), T(0.89), T(4)), mass = T(1500), arbK = T(8000), awd = true)
    var c1 = result.vehicleSystem.vehicles[int(v1)].controls
    c1.throttle = T(0.8); c1.steerAngle = T(-0.05)
    result.setVehicleControls(v1, c1)

proc buildOrbital[T: SomeFloat](mode: OrbitalNBodyMode = onbBarnesHut; burn = true;
                                drag = true; zonals = true): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 2
  result = initWorld[T](cfg, noSleep[T]())
  let mu = T(100000)
  result.orbitalSystem.addCentralBody(mu = mu, poleAxis = vec3(T(0), T(0), T(1)),
    omegaVec = vec3(T(0), T(0), T(0.01)), rEq = T(90),
    j2 = (if zonals: T(1e-3) else: T(0)), j3 = (if zonals: T(2e-4) else: T(0)),
    j4 = (if zonals: T(-1e-4) else: T(0)),
    atmoRefRadius = T(95), atmoRho0 = (if drag: T(1e-3) else: T(0)), atmoScaleHeight = T(10))
  for i in 0 ..< 3:
    let r = T(100) + T(i) * T(3)
    var bd = defaultBodyDef[T](sphereShape(T(0.5)), btDynamic, pos = vec3(r, T(0), T(i) * T(0.5)), mass = T(10) + T(i))
    bd.linVel = vec3(T(0), sqrt(mu / r), T(0))
    bd.linDamping = T(0); bd.angDamping = T(0)
    let h = result.createBody(bd)
    result.orbitalSystem.addNBodyMember(h)
    if i == 0:
      result.orbitalSystem.addSpacecraft(h, enableGravityGradient = true, dragAreaCd = T(2),
        thruster = OrbitalThruster[T](active: burn, dirLocal: vec3(T(0), T(1), T(0)), dryMass: T(6),
          propellantMass: T(4), mdot: T(2.0), exhaustVel: T(300), scaleInertiaWithMass: true))
  result.orbitalSystem.nbodyG = T(1)
  result.orbitalSystem.nbodyEps = T(0.1)
  result.orbitalSystem.nbodyMode = mode
  result.orbitalSystem.nbodyTheta = T(0.5)
  result.orbitalSystem.nbodyUseQuadrupole = true

proc buildFracture[T: SomeFloat](maxGen = 2; threshold = T(40); cooldown = 30): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[T](cfg = cfg, initialBodyCap = 64)
  let blockH = result.createBody(BodyDef[T](kind: btDynamic, pos: zeroVec3[T](), rot: identityQuat[T](),
    mass: T(100), shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))), friction: T(0.4), restitution: T(0.3), gravityScale: T(1)))
  var d = defaultBrittleBodyDesc[T](impulseThreshold = threshold, fragmentCount = 12, density = T(100))
  d.fractureToughnessGc = T(20); d.blastSpeed = T(1.5); d.maxGeneration = maxGen; d.skinInset = T(0)
  d.cooldownSteps = cooldown
  discard result.registerBrittleBody(blockH, d)
  discard result.createBody(BodyDef[T](kind: btDynamic, pos: vec3(T(-3.0), T(0.08), T(0.05)), rot: identityQuat[T](),
    linVel: vec3(T(20), T(0), T(0)), mass: T(10), shape: sphereShape(T(0.25)), friction: T(0.4), restitution: T(0.3), gravityScale: T(1)))

proc buildCascade[T: SomeFloat](): PhysicsWorld[T] =
  ## Falling glass slab (test_slice46 S46-7): gen 0 -> 1 -> 2 cascade.
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 2
  cfg.enableSleeping = false
  result = initWorld[T](cfg = cfg, initialBodyCap = 128)
  discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
  let slabH = result.createBody(BodyDef[T](kind: btDynamic, pos: vec3(T(0), T(3.0), T(0)),
    rot: normalize(quatFromAxisAngle(vec3(T(1), T(0), T(0.4)), T(0.35))), linVel: vec3(T(0), T(-6.0), T(0)),
    mass: T(12.8), shape: boxShape(vec3(T(0.8), T(0.1), T(0.8))), friction: T(0.3), restitution: T(0.15), gravityScale: T(1)))
  var gDesc = defaultBrittleBodyDesc[T](impulseThreshold = T(1.5), fragmentCount = 6, density = T(25.0))
  gDesc.maxGeneration = 2
  gDesc.cooldownSteps = 5
  gDesc.minFragmentMass = T(0.5)
  gDesc.blastSpeed = T(1.2)
  discard result.registerBrittleBody(slabH, gDesc)

proc buildAnchoredWall[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[T](cfg = cfg, initialBodyCap = 64)
  discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
  let wallH = result.createBody(BodyDef[T](kind: btStatic, pos: vec3(T(0), T(1.0), T(0)), rot: identityQuat[T](),
    shape: boxShape(vec3(T(0.2), T(1.0), T(1.0))), friction: T(0.6), restitution: T(0.1)))
  var wDesc = defaultBrittleBodyDesc[T](impulseThreshold = T(30.0), fragmentCount = 12, density = T(2400.0))
  wDesc.anchorPlaneNormal = vec3(T(0), T(1), T(0))
  wDesc.anchorPlaneDist = T(0.55)
  wDesc.staticBlastSpeed = T(2.5)
  wDesc.maxGeneration = 1
  discard result.registerBrittleBody(wallH, wDesc)
  discard result.createBody(BodyDef[T](kind: btDynamic, pos: vec3(T(-0.9), T(1.3), T(0)), rot: identityQuat[T](),
    linVel: vec3(T(18.0), T(0), T(0)), mass: T(15.0), shape: sphereShape(T(0.3)), friction: T(0.4),
    restitution: T(0.2), gravityScale: T(0)))

proc buildCombined[T: SomeFloat](): PhysicsWorld[T] =
  ## Vehicle on soil + brittle block + marine body with propulsion.
  result = buildVehicle[T](soil = true)
  let blockH = result.createBody(BodyDef[T](kind: btDynamic, pos: vec3(T(30), T(0.5), T(30)), rot: identityQuat[T](),
    mass: T(100), shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))), friction: T(0.4), restitution: T(0.3)))
  var d = defaultBrittleBodyDesc[T](impulseThreshold = T(40.0), fragmentCount = 8, density = T(100))
  d.maxGeneration = 1
  discard result.registerBrittleBody(blockH, d)
  result.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
  let hullShape = boxShape(vec3(T(3), T(0.8), T(1.2)))
  var bDef = defaultBodyDef[T](hullShape, btDynamic, pos = vec3(T(0), T(0), T(60)), mass = T(8000))
  let boat = result.createBody(bDef)
  discard result.marineSystem.attachMarineBody(boat, hullPartFromShape(hullShape),
    addedMass = diagonalAddedMass[T](T(2000), T(6000), T(2000), T(3500), T(3500), T(3500)),
    hasAddedMass = true, useFroudeKrylov = true)
  discard result.attachPropeller(boat, vec3(T(-3), T(-0.5), T(0)), vec3(T(1), T(0), T(0)),
    T(0.6), T(0.3), T(0.2), T(-3),
    PropellerCurve[T](kind: pcQuadraticKT, k0: T(0.2931), k1: T(-0.2753), k2: T(-0.1385)))

# ---------------------------------------------------------------------------
# Parity driver
# ---------------------------------------------------------------------------

proc parity[T: SomeFloat](label, scene: string; w0: PhysicsWorld[T]; k: int; dt: T): bool =
  ## Steps K, saves, steps N on the original, restores into (a) the same world
  ## and (b) a fresh loadWorldBytes world, steps N, compares hashes each step.
  var w = w0
  for _ in 0 ..< k: w.step(dt)
  let s = saveWorldBytes(w)
  if s.error != seOk:
    echo &"  [S61 {label}] {scene}: save failed {s.error}"
    return false
  let hSave = w.worldStateHash()
  var refHashes = newSeq[uint64](NParity)
  var refEvents: seq[seq[FractureEvent[T]]] = @[]
  for i in 0 ..< NParity:
    w.step(dt)
    refHashes[i] = w.worldStateHash()
    refEvents.add(@[])
    for e in w.fractureEvents(): refEvents[i].add(e)
  proc eventsMatch[T](x: PhysicsWorld[T]; i: int): bool =
    let ev = x.fractureEvents()
    if ev.len != refEvents[i].len: return false
    for j in 0 ..< ev.len:
      if ev[j].parentHandle != refEvents[i][j].parentHandle: return false
      if ev[j].childHandles != refEvents[i][j].childHandles: return false
      if ev[j].generation != refEvents[i][j].generation: return false
      if ev[j].totalImpulse != refEvents[i][j].totalImpulse: return false
    true
  # (a) restore into the same (advanced) world
  var mismA = 0
  var evMisA = 0
  let ea = restoreWorldBytes(w, s.data)
  let immA = w.worldStateHash() == hSave
  if not sameEvents(w, w): discard
  for i in 0 ..< NParity:
    w.step(dt)
    if w.worldStateHash() != refHashes[i]: inc mismA
    if not eventsMatch(w, i): inc evMisA
  # (b) fresh load
  var lr = loadWorldBytes[T](s.data)
  var mismB = 0
  var evMisB = 0
  let immB = lr.error == seOk and lr.world.worldStateHash() == hSave
  for i in 0 ..< NParity:
    lr.world.step(dt)
    if lr.world.worldStateHash() != refHashes[i]: inc mismB
    if not eventsMatch(lr.world, i): inc evMisB
  let okAll = ea == seOk and lr.error == seOk and immA and immB and mismA == 0 and mismB == 0 and evMisA == 0 and evMisB == 0
  echo &"  [S61 {label}] {scene}: K={k} bytes={s.data.len} mask={snapshotSubsystems(s.data)} " &
    &"ORBT={chunkLen(s.data, \"ORBT\")} VEHI={chunkLen(s.data, \"VEHI\")} FRAC={chunkLen(s.data, \"FRAC\")} " &
    &"restoreSame={ea} immHashSame={immA} freshLoad={lr.error} immHashFresh={immB} " &
    &"mismatchSame={mismA} mismatchFresh={mismB} eventMismatch={evMisA + evMisB} -> {(if okAll: \"PASS\" else: \"FAIL\")}"
  okAll

proc anyContact[T: SomeFloat](w: PhysicsWorld[T]): bool =
  for v in w.vehicleSystem.vehicles:
    for s in v.states:
      if s.inContact: return true
  false

proc maxSinkage[T: SomeFloat](w: PhysicsWorld[T]): T =
  for v in w.vehicleSystem.vehicles:
    for s in v.states:
      result = max(result, s.sinkage)

proc firstEventStep[T: SomeFloat](w0: PhysicsWorld[T]; dt: T; limit = 600): int =
  var w = w0
  for i in 0 ..< limit:
    w.step(dt)
    if w.fractureEvents().len > 0: return i
  -1

# ---------------------------------------------------------------------------
# Gates
# ---------------------------------------------------------------------------

proc runGates[T: SomeFloat](label: string) =
  let dt = T(Dt64)
  suite "Slice 61 snapshot wave 2 (" & label & ")":

    test "S61-1: save/restore parity through step() (vehicle, orbital, fracture)":
      check parity(label, "vehicle", buildVehicle[T](), 90, dt)
      check parity(label, "orbital", buildOrbital[T](), 90, dt)
      check parity(label, "fracture", buildFracture[T](), 30, dt)

    test "S61-2: adversarial sweep matrix":
      # VEHI
      block: # mid-air drop from 0.5 m
        var w = buildVehicle[T](drop = T(0.5))
        w.step(dt)
        check not anyContact(w)
        check parity(label, "VEHI mid-air (0.5 m drop)", buildVehicle[T](drop = T(0.5)), 1, dt)
      block: # touchdown edge
        var w = buildVehicle[T](drop = T(0.5))
        var k = 0
        while k < 300 and not anyContact(w):
          w.step(dt); inc k
        check anyContact(w)
        echo &"  [S61-2 {label}] VEHI touchdown at step {k}"
        check parity(label, "VEHI touchdown edge", buildVehicle[T](drop = T(0.5)), k, dt)
      block: # hard braking at 25 m/s with handbrake
        var w = buildVehicle[T]()
        for _ in 0 ..< 60: w.step(dt)
        let ch = w.vehicleSystem.vehicles[0].chassis
        discard w.setBodyLinVel(ch, vec3(T(25), T(0), T(0)))
        var c = w.vehicleSystem.vehicles[0].controls
        c.throttle = T(0); c.brake = T(1); c.handbrake = T(1)
        w.setVehicleControls(0, c)
        for _ in 0 ..< 10: w.step(dt)
        var cp = initWorldCheckpoint[T]()
        check saveCheckpoint(w, cp) == seOk
        # replay from this point
        let h0 = w.worldStateHash()
        var hs: seq[uint64] = @[]
        for _ in 0 ..< NParity:
          w.step(dt); hs.add(w.worldStateHash())
        check restoreCheckpoint(w, cp) == seOk
        check w.worldStateHash() == h0
        var mism = 0
        for i in 0 ..< NParity:
          w.step(dt)
          if w.worldStateHash() != hs[i]: inc mism
        var lr = loadWorldBytes[T](checkpointBytes(cp))
        check lr.error == seOk
        for i in 0 ..< NParity:
          lr.world.step(dt)
          if lr.world.worldStateHash() != hs[i]: inc mism
        echo &"  [S61-2 {label}] VEHI hard braking 25 m/s + handbrake: bytes={checkpointLen(cp)} mismatches={mism}"
        check mism == 0
      block: # soft soil
        var w = buildVehicle[T](soil = true)
        var k = 0
        while k < 600 and not (maxSinkage(w) > T(0)):
          w.step(dt); inc k
        for _ in 0 ..< 30:
          w.step(dt); inc k
        let sink = maxSinkage(w)
        echo &"  [S61-2 {label}] VEHI soft soil: step {k}, max sinkage={sink}"
        check sink > T(0)
        check parity(label, "VEHI soft soil", buildVehicle[T](soil = true), k, dt)
      block: # two cars
        check parity(label, "VEHI two cars", buildVehicle[T](twoCars = true), 80, dt)
      # ORBT
      block: # mid-burn at 100%, 50%, final burn step
        var w = buildOrbital[T]()
        let p0 = w.orbitalSystem.spacecraft[0].thruster.propellantMass
        check p0 == T(4)
        check parity(label, "ORBT mid-burn 100%", buildOrbital[T](), 0, dt)
        var kHalf = -1
        var kFinal = -1
        var kk = 0
        while kk < 20000:
          w.step(dt); inc kk
          let th = w.orbitalSystem.spacecraft[0].thruster
          if kHalf < 0 and th.propellantMass <= p0 * T(0.5): kHalf = kk
          if not th.active or th.propellantMass <= T(0):
            kFinal = kk
            break
        echo &"  [S61-2 {label}] ORBT burn: 50% propellant at step {kHalf}, final burn step {kFinal}, remaining={w.orbitalSystem.spacecraft[0].thruster.propellantMass}"
        check kHalf > 0 and kFinal > kHalf
        check parity(label, "ORBT mid-burn 50%", buildOrbital[T](), kHalf, dt)
        check parity(label, "ORBT final burn step", buildOrbital[T](), kFinal, dt)
      check parity(label, "ORBT J2-J4 on", buildOrbital[T](zonals = true), 45, dt)
      check parity(label, "ORBT direct", buildOrbital[T](mode = onbDirect), 70, dt)
      check parity(label, "ORBT Barnes-Hut", buildOrbital[T](mode = onbBarnesHut), 70, dt)
      check parity(label, "ORBT drag on", buildOrbital[T](drag = true), 50, dt)
      # FRAC
      block:
        let f0 = buildFracture[T]()
        let kImp = firstEventStep(f0, dt)
        echo &"  [S61-2 {label}] FRAC first fracture event at step index {kImp}"
        check kImp >= 0
        if kImp > 0:
          check parity(label, "FRAC before impact", buildFracture[T](), kImp - 1, dt)
        check parity(label, "FRAC impact step", buildFracture[T](), kImp + 1, dt)
        block: # cooldown
          var w = buildFracture[T]()
          for _ in 0 .. kImp: w.step(dt)
          var cool = 0
          for b in w.fractureSystem.bodies:
            cool = max(cool, b.cooldownRemaining)
          echo &"  [S61-2 {label}] FRAC cooldown after impact: max cooldownRemaining={cool}, entries={w.fractureSystem.bodies.len}"
          check cool > 0
          check parity(label, "FRAC during cooldown", buildFracture[T](), kImp + 2, dt)
      block: # generation-2 cascade
        let fc = buildCascade[T]()
        var w = fc
        var kGen2 = -1
        var totalEv = 0
        for i in 0 ..< 600:
          w.step(dt)
          for e in w.fractureEvents():
            inc totalEv
            if e.generation >= 2 and kGen2 < 0: kGen2 = i
          if kGen2 >= 0 and i > kGen2 + 3: break
        var maxGenSeen = 0
        for b in w.fractureSystem.bodies: maxGenSeen = max(maxGenSeen, b.generation)
        echo &"  [S61-2 {label}] FRAC gen-2 cascade: first gen>=2 event at step {kGen2}, max entry generation={maxGenSeen}, entries={w.fractureSystem.bodies.len}, totalEvents={w.fractureSystem.totalEvents}"
        check kGen2 >= 0
        check parity(label, "FRAC after gen-2 cascade", buildCascade[T](), kGen2 + 1, dt)
      block: # anchored static wall
        let fw = buildAnchoredWall[T]()
        let kImp = firstEventStep(fw, dt)
        echo &"  [S61-2 {label}] FRAC anchored wall fracture at step index {kImp}"
        check kImp >= 0
        check parity(label, "FRAC anchored wall (after fracture)", buildAnchoredWall[T](), kImp + 3, dt)
        check parity(label, "FRAC anchored wall (before fracture)", buildAnchoredWall[T](), max(0, kImp), dt)

    test "S61-3: combined vehicle + fracture + PROP/MARN scene":
      var w = buildCombined[T]()
      for _ in 0 ..< 60: w.step(dt)
      let s1 = saveWorldBytes(w)
      let s2 = saveWorldBytes(w)
      check s1.error == seOk
      let mask = snapshotSubsystems(s1.data)
      echo &"  [S61-3 {label}] combined mask={mask} bytes={s1.data.len} version={s1.data[4]}"
      check mask == {ssMarine, ssPropulsion, ssVehicle, ssFracture}
      check s1.data == s2.data
      var lr = loadWorldBytes[T](s1.data)
      check lr.error == seOk
      let s3 = saveWorldBytes(lr.world)
      check s3.error == seOk
      check s3.data == s1.data
      check lr.world.worldStateHash() == w.worldStateHash()
      check parity(label, "combined", buildCombined[T](), 60, dt)

    test "S61-4: fuzz and corruption":
      var dst = initWorld[T]()
      discard dst.createBody(defaultBodyDef[T](sphereShape(T(0.5)), btDynamic, pos = vec3(T(1), T(2), T(3))))
      for _ in 0 ..< 5: dst.step(dt)
      let hDst = dst.worldStateHash()
      template unchanged() =
        check dst.worldStateHash() == hDst
        check dst.vehicleSystem.vehicles.len == 0
        check dst.orbitalSystem.centrals.len == 0
        check not dst.fractureSystem.enabled

      # scenes with non-trivial content
      var vw = buildVehicle[T](soil = true, twoCars = true)
      for _ in 0 ..< 60: vw.step(dt)
      var ow = buildOrbital[T]()
      for _ in 0 ..< 30: ow.step(dt)
      var fw = buildFracture[T]()
      for _ in 0 ..< 30: fw.step(dt)
      check fw.fractureSystem.bodies.len >= 1
      let vs = saveWorldBytes(vw)
      let os = saveWorldBytes(ow)
      let fs = saveWorldBytes(fw)
      var cw = buildCombined[T]()
      cw.orbitalSystem.addCentralBody(mu = T(1))
      for _ in 0 ..< 30: cw.step(dt)
      let cs = saveWorldBytes(cw)
      check cs.error == seOk
      check snapshotSubsystems(cs.data) == {ssMarine, ssPropulsion, ssOrbital, ssVehicle, ssFracture}
      check vs.error == seOk and os.error == seOk and fs.error == seOk

      # whole-stream truncation prefixes
      var truncChecked = 0
      for data in [vs.data, os.data, fs.data]:
        for n in 0 ..< data.len:
          let e = restoreWorldBytes(dst, data.toOpenArray(0, n - 1))
          if e == seOk: check false
          inc truncChecked
        unchanged()
      # chunk-payload truncation prefixes (shorten the chunk, fix lengths + CRC)
      var chunkTrunc = 0
      for (data, tag) in [(os.data, "ORBT"), (vs.data, "VEHI"), (fs.data, "FRAC")]:
        let c = findChunk(data, tag)
        for cut in 1 .. c.len:
          var d = data[0 ..< c.start + c.len - cut] & data[c.start + c.len ..< data.len]
          wrU32(d, c.envStart + 4, uint32(c.len - cut))
          wrU32(d, 8, uint32(d.len - 24))
          fixCrc(d)
          let e = restoreWorldBytes(dst, d)
          if e == seOk:
            echo &"  [S61-4 {label}] {tag} payload cut {cut} accepted!"
            check false
          inc chunkTrunc
        unchanged()
      echo &"  [S61-4 {label}] truncation prefixes rejected: stream={truncChecked}, chunk-payload={chunkTrunc}"

      # locate VEHI axle / FRAC face fields by walking the payload
      proc rdU32p(d: openArray[byte]; p: int): int = int(rdU32(d, p))
      # FRAC layout: B + u64 + u64, u32 nB, then bodies
      block:
        let c = findChunk(fs.data, "FRAC")
        var p = c.start + 1 + 8 + 8
        let nB = rdU32p(fs.data, p); p += 4
        check nB > 0
        # first body: H(8) gen(4) cool(4) active(1) desc
        let genPos = p + 8
        p += 8 + 4 + 4 + 1
        let fragPos = p + 3 * sizeof(T)
        let seedModePos = fragPos + 4
        p += 3 * sizeof(T) + 4 + 1 + 2 * sizeof(T) + 3 * sizeof(T) + 2 * sizeof(T) + 4 + 2 * sizeof(T) + 4 + sizeof(T) + 8 + 3 * sizeof(T) + sizeof(T)
        let nVertPos = p
        let nVert = rdU32p(fs.data, p); p += 4
        p += nVert * 3 * sizeof(T)
        let nFacePos = p
        let nFace = rdU32p(fs.data, p); p += 4
        check nFace > 0
        let kPos = p
        let k0 = rdU32p(fs.data, p)
        let idxPos = p + 4
        check k0 >= 3
        echo &"  [S61-4 {label}] FRAC walk: nB={nB} nVert={nVert} nFace={nFace} firstFaceK={k0}"
        template expectReject(name: string; d: seq[byte]; want: SnapshotError) =
          let e = restoreWorldBytes(dst, d)
          echo "  [S61-4 ", label, "] ", name, " -> ", e
          check e == want
          unchanged()
        block:
          var d = fs.data; wrU32(d, idxPos, 0x7FFFFFFF'u32); fixCrc(d)
          expectReject("FRAC face index out of range", d, seInconsistentState)
        block:
          var d = fs.data; wrU32(d, idxPos, 0xFFFFFFFF'u32); fixCrc(d)
          expectReject("FRAC face index -1", d, seInconsistentState)
        block:
          var d = fs.data; wrU32(d, kPos, 2); fixCrc(d)
          expectReject("FRAC face k=2", d, seInconsistentState)
        block:
          var d = fs.data; wrU32(d, kPos, 1000); fixCrc(d)
          expectReject("FRAC face k=1000 (> maxFaceVerts)", d, seLimitExceeded)
        block:
          var d = fs.data; wrU32(d, nVertPos, 5000); fixCrc(d)
          expectReject("FRAC nVert over cap", d, seLimitExceeded)
        block:
          var d = fs.data; wrU32(d, nFacePos, 5000); fixCrc(d)
          expectReject("FRAC nFace over cap", d, seLimitExceeded)
        block:
          var d = fs.data; wrU32(d, c.start + 1 + 8 + 8, 2_000_000); fixCrc(d)
          expectReject("FRAC nB over cap", d, seLimitExceeded)
        block:
          var d = fs.data; wrU32(d, genPos, 0xFFFFFFFF'u32); fixCrc(d)
          expectReject("FRAC negative generation", d, seInconsistentState)
        block:
          var d = fs.data; wrU32(d, fragPos, 0xFFFFFFFF'u32); fixCrc(d)
          expectReject("FRAC negative fragmentCount", d, seInconsistentState)
        block:
          var d = fs.data; d[seedModePos] = 9; fixCrc(d)
          expectReject("FRAC bad seedMode enum", d, seInvalidEnum)
        block:
          var d = fs.data
          let nanPos = nVertPos + 4
          for b in 0 ..< sizeof(T): d[nanPos + b] = 0xFF'u8
          if sizeof(T) == 4: d[nanPos + 3] = 0x7F'u8 else: d[nanPos + 7] = 0x7F'u8
          fixCrc(d)
          expectReject("FRAC NaN vertex", d, seNonFiniteValue)
        block:
          var d = fs.data; d[c.start] = 2; fixCrc(d)
          expectReject("FRAC bad enabled bool", d, seInvalidBool)
        # mask bits
        block:
          # Slice 63: bits 8..10 are ARTI/EMAG/AERO; the unknown-bit case moves to bit 12.
          # Slice 65: bits 11..12 are now MPMS/GRAN, so use the computed first free bit.
          var d = fs.data; d.setMaskBit(firstFreeMaskBit); fixCrc(d)
          expectReject("mask bit " & $firstFreeMaskBit, d, seBadFlags)
        block:
          var d = fs.data; d[19] = d[19] or 0x80'u8; fixCrc(d)
          expectReject("mask bit 31", d, seBadFlags)
        block: # chunk without its bit (combined scene keeps other mask bits set)
          var d = cs.data; d[16] = d[16] and not 0x80'u8; fixCrc(d)
          let e = restoreWorldBytes(dst, d)
          echo &"  [S61-4 {label}] FRAC chunk without mask bit -> {e}"
          check e == seBadChunkLayout
          unchanged()
        block: # bit without its chunk
          var d = fs.data[0 ..< c.envStart] & fs.data[c.envStart + 8 + c.len ..< fs.data.len]
          wrU32(d, 8, uint32(d.len - 24))
          wrU32(d, 12, rdU32(d, 12) - 1)
          fixCrc(d)
          let e = restoreWorldBytes(dst, d)
          echo &"  [S61-4 {label}] FRAC mask bit without chunk -> {e}"
          check e == seBadChunkLayout
          unchanged()
        discard nFacePos

      block: # VEHI axle index
        let c = findChunk(vs.data, "VEHI")
        var p = c.start + sizeof(T)
        let nV = rdU32p(vs.data, p); p += 4
        check nV == 2
        p += 8 + 8 * sizeof(T)
        let nWPos = p
        let nW = rdU32p(vs.data, p); p += 4
        check nW == 4
        let wheelBytes = 6 * sizeof(T) + 10 * sizeof(T) + 36 * sizeof(T) + 1 + 1 + 8 + 6 * sizeof(T) + 13 * sizeof(T)
        let chassisPos = c.start + sizeof(T) + 4
        p += nW * wheelBytes
        let nA = rdU32p(vs.data, p); p += 4
        check nA == 2
        let axleLeftPos = p
        echo &"  [S61-4 {label}] VEHI walk: nV={nV} nW={nW} nA={nA}"
        template expectReject(name: string; d: seq[byte]; want: SnapshotError) =
          let e = restoreWorldBytes(dst, d)
          echo "  [S61-4 ", label, "] ", name, " -> ", e
          check e == want
          unchanged()
        block:
          var d = vs.data; wrU32(d, axleLeftPos, uint32(nW)); fixCrc(d)
          expectReject("VEHI axle leftWheel == nW", d, seInconsistentState)
        block:
          var d = vs.data; wrU32(d, axleLeftPos + 4, 0xFFFFFFFF'u32); fixCrc(d)
          expectReject("VEHI axle rightWheel == -1", d, seInconsistentState)
        block:
          var d = vs.data; wrU32(d, nWPos, 65); fixCrc(d)
          expectReject("VEHI nW over cap", d, seLimitExceeded)
        block:
          var d = vs.data; wrU32(d, c.start + sizeof(T), 70_000); fixCrc(d)
          expectReject("VEHI nV over cap", d, seLimitExceeded)
        block:
          var d = vs.data
          let np = chassisPos + 8
          for b in 0 ..< sizeof(T): d[np + b] = 0xFF'u8
          if sizeof(T) == 4: d[np + 3] = 0x7F'u8 else: d[np + 7] = 0x7F'u8
          fixCrc(d)
          expectReject("VEHI NaN wheelbase", d, seNonFiniteValue)
        block: # stale chassis generation
          var d = vs.data
          let g = rdU32(d, chassisPos + 4)
          wrU32(d, chassisPos + 4, g + 1000'u32)
          fixCrc(d)
          expectReject("VEHI stale chassis generation", d, seInconsistentState)
        block:
          var d = cs.data; d[16] = d[16] and not 0x40'u8; fixCrc(d)
          let e = restoreWorldBytes(dst, d)
          echo &"  [S61-4 {label}] VEHI chunk without mask bit -> {e}"
          check e == seBadChunkLayout
          unchanged()
        block:
          var d = vs.data[0 ..< c.envStart] & vs.data[c.envStart + 8 + c.len ..< vs.data.len]
          wrU32(d, 8, uint32(d.len - 24))
          wrU32(d, 12, rdU32(d, 12) - 1)
          fixCrc(d)
          let e = restoreWorldBytes(dst, d)
          echo &"  [S61-4 {label}] VEHI mask bit without chunk -> {e}"
          check e == seBadChunkLayout
          unchanged()

      block: # ORBT
        let c = findChunk(os.data, "ORBT")
        let modePos = c.start + 4 * sizeof(T)
        let ncPos = c.start + 4 * sizeof(T) + 1 + 1
        template expectReject(name: string; d: seq[byte]; want: SnapshotError) =
          let e = restoreWorldBytes(dst, d)
          echo "  [S61-4 ", label, "] ", name, " -> ", e
          check e == want
          unchanged()
        block:
          var d = os.data; d[modePos] = 7; fixCrc(d)
          expectReject("ORBT bad nbodyMode enum", d, seInvalidEnum)
        block:
          var d = os.data; wrU32(d, ncPos, 65); fixCrc(d)
          expectReject("ORBT nC over cap", d, seLimitExceeded)
        block:
          var d = os.data
          let np = ncPos + 4
          for b in 0 ..< sizeof(T): d[np + b] = 0xFF'u8
          if sizeof(T) == 4: d[np + 3] = 0x7F'u8 else: d[np + 7] = 0x7F'u8
          fixCrc(d)
          expectReject("ORBT NaN central pos", d, seNonFiniteValue)
        block: # dead spacecraft handle
          let nC = int(rdU32(os.data, ncPos))
          let centralBytes = 3 * sizeof(T) + 8 + 6 * sizeof(T) + 8 * sizeof(T)
          let nsPos = ncPos + 4 + nC * centralBytes
          let craftPos = nsPos + 4
          var d = os.data
          wrU32(d, craftPos + 4, rdU32(d, craftPos + 4) + 777'u32)
          fixCrc(d)
          expectReject("ORBT stale spacecraft generation", d, seInconsistentState)
        block:
          var d = cs.data; d[16] = d[16] and not 0x20'u8; fixCrc(d)
          let e = restoreWorldBytes(dst, d)
          echo &"  [S61-4 {label}] ORBT chunk without mask bit -> {e}"
          check e == seBadChunkLayout
          unchanged()
        block:
          var d = os.data[0 ..< c.envStart] & os.data[c.envStart + 8 + c.len ..< os.data.len]
          wrU32(d, 8, uint32(d.len - 24))
          wrU32(d, 12, rdU32(d, 12) - 1)
          fixCrc(d)
          let e = restoreWorldBytes(dst, d)
          echo &"  [S61-4 {label}] ORBT mask bit without chunk -> {e}"
          check e == seBadChunkLayout
          unchanged()
        # valid streams still load after all the rejections
        check restoreWorldBytes(dst, os.data) == seOk
        check dst.worldStateHash() == ow.worldStateHash()
        check restoreWorldBytes(dst, vs.data) == seOk
        check dst.worldStateHash() == vw.worldStateHash()
        check restoreWorldBytes(dst, fs.data) == seOk
        check dst.worldStateHash() == fw.worldStateHash()
        check sameEvents(dst, fw)

    test "S61-5: hashOrbitalSystem covers n-body membership and central config":
      var w = buildOrbital[T]()
      let h0 = w.worldStateHash()
      var ctl = w
      check ctl.worldStateHash() == h0
      var a = w
      let m1 = a.orbitalSystem.nbodyBodies[1]
      let m2 = a.orbitalSystem.nbodyBodies[2]
      check m1 != m2
      a.orbitalSystem.nbodyBodies[2] = m1
      let hReplace = a.worldStateHash()
      var b = w
      b.orbitalSystem.centrals[0].atmoRho0 = b.orbitalSystem.centrals[0].atmoRho0 * T(2)
      let hRho = b.worldStateHash()
      var c = w
      c.orbitalSystem.centrals[0].body = c.orbitalSystem.nbodyBodies[0]
      let hBody = c.worldStateHash()
      var d = w
      d.orbitalSystem.spacecraft[0].thruster.scaleInertiaWithMass = false
      let hScale = d.worldStateHash()
      var e = w
      e.orbitalSystem.centrals[0].atmoScaleHeight += T(1)
      let hSh = e.worldStateHash()
      echo &"  [S61-5 {label}] t0 hash=0x{h0:016X} unchanged=0x{ctl.worldStateHash():016X} replaceMember=0x{hReplace:016X} atmoRho0x2=0x{hRho:016X} centralBody=0x{hBody:016X} scaleInertia=0x{hScale:016X} scaleHeight=0x{hSh:016X}"
      check hReplace != h0
      check hRho != h0
      check hBody != h0
      check hScale != h0
      check hSh != h0

    test "S61-6: articulation, MPM, EM and aero scenes still fail loud":
      proc stillLoud(w: var PhysicsWorld[T]; name: string) =
        check name in activeOptionalSubsystems(w)
        check saveWorldBytes(w).error == seUnsupportedActiveSubsystem
        let p = saveWorldBytes(w, allowPartial = true)
        check p.error == seOk
        check (p.data[7] and 2'u8) != 0
        let subs = snapshotSubsystems(p.data)
        check ssVehicle in subs and ssFracture in subs
        check hasChunk(p.data, "VEHI") and hasChunk(p.data, "FRAC")
        var lw = initWorld[T]()
        let e = restoreWorldBytes(lw, p.data)
        check e == seOk
        check lw.vehicleSystem.vehicles.len == w.vehicleSystem.vehicles.len
        check lw.fractureSystem.bodies.len == w.fractureSystem.bodies.len
        echo &"  [S61-6 {label}] {name}: partial mask={subs} restore={e}"
      proc withCovered[T: SomeFloat](): PhysicsWorld[T] =
        result = buildVehicle[T]()
        let blockH = result.createBody(defaultBodyDef[T](boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic, pos = vec3(T(20), T(0.5), T(20))))
        discard result.registerBrittleBody(blockH, defaultBrittleBodyDesc[T]())
        for _ in 0 ..< 10: result.step(T(Dt64))
      # Slice 63: articulations, emSystem and aeroSystem are covered now; only MPM
      # and an anonymous wind remain uncovered (fail loud).
      block: # Slice 65: MPM is covered (MPMS), so it no longer fails loud
        var w = withCovered[T]()
        w.mpmSystems.add(default(typeof(w.mpmSystems[0])))
        check "mpmSystems" notin activeOptionalSubsystems(w)
        check saveWorldBytes(w).error == seOk
      block:
        proc anonWind(p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
          vec3(T(1), T(0), T(0))
        var w = withCovered[T]()
        w.aeroSystem.setWind(anonWind)
        stillLoud(w, "aeroSystem(anonymous wind)")
      block: # Slice 63: covered wave-3 subsystems save strictly next to VEHI/FRAC
        var w = withCovered[T]()
        w.articulations.add(default(typeof(w.articulations[0])))
        w.emSystem.uniformB = vec3(T(0), T(1), T(0))
        check "articulations" notin activeOptionalSubsystems(w)
        check "emSystem" notin activeOptionalSubsystems(w)
        let s = saveWorldBytes(w)
        check s.error == seOk
        check (s.data[7] and 2'u8) == 0
        let subs = snapshotSubsystems(s.data)
        check ssArticulations in subs and ssElectromagnetics in subs
        check hasChunk(s.data, "ARTI") and hasChunk(s.data, "EMAG")
        echo &"  [S61-6 {label}] covered articulations + emSystem: save={s.error} mask={subs}"
      block: # orbital alongside an anonymous wind, partial carries ORBT
        proc anonWind(p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
          vec3(T(1), T(0), T(0))
        var w = buildOrbital[T]()
        w.aeroSystem.setWind(anonWind)
        check saveWorldBytes(w).error == seUnsupportedActiveSubsystem
        let p = saveWorldBytes(w, allowPartial = true)
        check p.error == seOk
        check ssOrbital in snapshotSubsystems(p.data)
        check hasChunk(p.data, "ORBT")

    test "S61-7: back-compat (v1 identity, wave-1 bits 0..4 reset wave-2 subsystems)":
      block:
        var w = initWorld[T]()
        discard w.createStaticBox(vec3(T(40), T(0.5), T(40)), vec3(T(0), T(-0.5), T(0)))
        for i in 0 ..< 5:
          discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.4), T(0.4), T(0.4))), btDynamic,
            pos = vec3(T(0), T(0.4) + T(i) * T(0.81), T(0))))
        for _ in 0 ..< 60: w.step(dt)
        let s = saveWorldBytes(w)
        check s.error == seOk
        check s.data[4] == 1
        echo &"  [S61-7 {label}] rigid-only stack bytes={s.data.len} version={s.data[4]}"
      block:
        # wave-1 ocean-like: marine only
        var mw = initWorld[T]()
        mw.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
        let bs = boxShape(vec3(T(2), T(0.8), T(2)))
        let buoy = mw.createBody(defaultBodyDef[T](bs, btDynamic, pos = zeroVec3[T](), mass = T(8000)))
        discard mw.marineSystem.attachMarineBody(buoy, hullPartFromShape(bs), useFroudeKrylov = true)
        for _ in 0 ..< 60: mw.step(dt)
        let ms = saveWorldBytes(mw)
        check ms.error == seOk
        check ms.data[4] == 2
        check snapshotSubsystems(ms.data) == {ssMarine}
        check (ms.data[16] and 0xE0'u8) == 0
        # destination holding vehicle + orbital + fracture state
        var dst = buildCombined[T]()
        dst.orbitalSystem.addCentralBody(mu = T(1))
        for _ in 0 ..< 10: dst.step(dt)
        check dst.vehicleSystem.vehicles.len > 0 and dst.fractureSystem.enabled and dst.orbitalSystem.centrals.len > 0
        check restoreWorldBytes(dst, ms.data) == seOk
        check dst.vehicleSystem.vehicles.len == 0 and dst.vehicleSystem.soils.len == 0
        check dst.orbitalSystem.centrals.len == 0
        check not dst.fractureSystem.enabled and dst.fractureSystem.bodies.len == 0
        check dst.worldStateHash() == mw.worldStateHash()
        echo &"  [S61-7 {label}] wave-1 MARN stream loaded into a VEHI+ORBT+FRAC world: wave-2 subsystems reset, hash equal={dst.worldStateHash() == mw.worldStateHash()}"
        # v1 sfPartial leaves them untouched (Trap T3)
        var pw = initWorld[T]()
        # Slice 65: every optional subsystem with state is covered now (an anonymous
        # wind still writes AERO, i.e. v2), so no world produces a v1 sfPartial
        # stream any more. Legacy v1 sfPartial streams must still load with Trap T3
        # semantics, so craft one: a rigid-only v1 stream with the sfPartial flag set.
        discard pw.createBody(defaultBodyDef[T](sphereShape(T(0.5)), btDynamic, pos = vec3(T(0), T(3), T(0))))
        var ps = saveWorldBytes(pw)
        check ps.error == seOk
        check ps.data[4] == 1
        ps.data[7] = ps.data[7] or 2'u8
        fixCrc(ps.data)
        check ps.data[4] == 1 and (ps.data[7] and 2'u8) != 0
        var dst2 = buildVehicle[T]()
        check restoreWorldBytes(dst2, ps.data) == seOk
        check dst2.vehicleSystem.vehicles.len == 1
        echo &"  [S61-7 {label}] v1 sfPartial keeps vehicleSystem (vehicles={dst2.vehicleSystem.vehicles.len})"

    test "S61-8: allocation audit and save/restore cost":
      proc cost[T](scene, label: string; w0: PhysicsWorld[T]; k: int) =
        var w = w0
        for _ in 0 ..< k: w.step(dt)
        var cp = initWorldCheckpoint[T]()
        check saveCheckpoint(w, cp) == seOk
        let bytes = checkpointLen(cp)
        # timing: medians of repeated measurements
        const reps = 21
        var stepT, saveT, restT: seq[float64] = @[]
        for _ in 0 ..< 3: w.step(dt)
        for _ in 0 ..< reps:
          let t0 = getMonoTime()
          w.step(dt)
          let t1 = getMonoTime()
          stepT.add(float64(inNanoseconds(t1 - t0)) * 1e-3)
        for _ in 0 ..< 3:
          discard saveCheckpoint(w, cp)
          discard restoreCheckpoint(w, cp)
        for _ in 0 ..< reps:
          let t0 = getMonoTime()
          doAssert saveCheckpoint(w, cp) == seOk
          let t1 = getMonoTime()
          doAssert restoreCheckpoint(w, cp) == seOk
          let t2 = getMonoTime()
          saveT.add(float64(inNanoseconds(t1 - t0)) * 1e-3)
          restT.add(float64(inNanoseconds(t2 - t1)) * 1e-3)
        proc median(x: seq[float64]): float64 =
          var y = x
          for i in 1 ..< y.len:
            let v = y[i]
            var j = i - 1
            while j >= 0 and y[j] > v:
              y[j + 1] = y[j]
              dec j
            y[j + 1] = v
          y[y.len div 2]
        let ms = median(stepT)
        let mv = median(saveT)
        let mr = median(restT)
        echo &"  [S61-8 {label}] {scene}: bytes={bytes} step_median_us={ms:.2f} save_median_us={mv:.2f} ({mv / ms * 100:.2f}% of step) restore_median_us={mr:.2f} ({mr / ms * 100:.2f}% of step)"
        when defined(nimAllocStats):
          # Prime the checkpoint stage once: the first restore into a fresh stage
          # swaps in the stage's empty buffers, so transient arrays (e.g. contact
          # end events) lose their capacity. The second restore swaps them back.
          check restoreCheckpoint(w, cp) == seOk
          check restoreCheckpoint(w, cp) == seOk
          w.step(dt) # warm step after restore
          let before = getAllocStats()
          for _ in 0 ..< 30: w.step(dt)
          let after = getAllocStats()
          let diff = $(after - before)
          echo &"  [S61-8 {label}] {scene}: 30 steps after restore + warm step: {diff}"
          check diff == "(allocCount: 0, deallocCount: 0)"
        else:
          echo &"  [S61-8 {label}] {scene}: nimAllocStats not defined; allocation audit skipped in this build"
      cost("vehicle", label, buildVehicle[T](), 90)
      cost("orbital", label, buildOrbital[T](), 90)
      cost("fracture", label, buildFracture[T](), 90)

runGates[float64]("float64")
runGates[float32]("float32")
