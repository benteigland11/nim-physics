## Build Slice 63 Verification Suite (S63-1 .. S63-8)
## NPHY v2 snapshot coverage wave 3: articulations (ARTI, bit 8), electromagnetics
## (EMAG, bit 9) and aerodynamics (AERO, bit 10), the named wind registry
## (registerWind / setWindByName / clearWind, seWindNotRegistered) and the
## hash-gap fixes in hashArticulation, hashAeroSystem and hashEmSystem.
## Every gate runs in float64 and float32, end to end through PhysicsWorld[T].step().

import std/[unittest, strformat, math, times, monotimes]
when defined(nimAllocStats):
  import std/strutils
import nim_physics
import cg/universal_binary_codec_nim/src/binary_codec_lib as cgCodec

const Dt64 = 1.0 / 60.0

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

proc writeNaN[T: SomeFloat](d: var seq[byte]; pos: int) =
  for b in 0 ..< sizeof(T): d[pos + b] = 0xFF'u8
  if sizeof(T) == 4: d[pos + 3] = 0x7F'u8 else: d[pos + 7] = 0x7F'u8

# ---------------------------------------------------------------------------
# Scenes (Note 250 probe scenes)
# ---------------------------------------------------------------------------

func boxI[T: SomeFloat](m, hx, hy, hz: T): Mat3[T] =
  let c = m / T(3)
  diagonalInertia(c * (hy*hy + hz*hz), c * (hx*hx + hz*hz), c * (hx*hx + hy*hy))

proc buildChain[T: SomeFloat](floating: bool; base: Vec3[T]; nLinks: int; massRatio = T(1)): Articulation[T] =
  result = initArticulation[T](floatingBase = floating, basePos = base, baseRot = identityQuat[T]())
  var root = defaultArtLinkDef[T](-1'i32, (if floating: ajFixed else: ajRevolute), T(4), boxI(T(4), T(0.2), T(0.2), T(0.2)),
    axis = vec3(T(0), T(0), T(1)))
  root.hasCollider = true
  root.shape = boxShape(vec3(T(0.2), T(0.2), T(0.2)))
  if not floating:
    root.stiffness = T(40); root.damping = T(2); root.targetPos = T(0.4)
  var prev = result.addLink(root)
  for i in 1 ..< nLinks:
    let kind = if i mod 2 == 1: ajSpherical else: ajRevolute
    let m = if i mod 2 == 0: T(1.5) * massRatio else: T(1.5)
    var d = defaultArtLinkDef[T](prev, kind, m, boxI(m, T(0.08), T(0.2), T(0.08)),
      xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(-0.45), T(0))),
      axis = vec3(T(1), T(0), T(0)), com = vec3(T(0), T(-0.2), T(0)))
    d.damping = T(0.3); d.armature = T(0.01)
    if kind == ajSpherical:
      d.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(0.8), swingLimitZ: T(0.7),
        twistLower: T(-0.5), twistUpper: T(0.5), baumgarte: T(0.2))
    else:
      d.limit = ArtLimitConfig[T](enabled: true, lower: T(-0.6), upper: T(0.9), baumgarte: T(0.2))
    d.hasCollider = true
    d.shape = boxShape(vec3(T(0.08), T(0.2), T(0.08)))
    d.colliderOffset = transform(identityQuat[T](), vec3(T(0), T(-0.2), T(0)))
    d.friction = T(0.6)
    prev = result.addLink(d)

proc buildArt[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(30), T(0.5), T(30)), vec3(T(0), T(-0.5), T(0)), friction = T(0.5))
  for i in 0 ..< 3:
    var def = defaultBodyDef(boxShape(vec3(T(0.3), T(0.3), T(0.3))), btDynamic, vec3(T(0.2) * T(i), T(0.3) + T(0.61) * T(i), T(0)), mass = T(2))
    discard result.createBody(def)
  discard result.addArticulation(buildChain[T](true, vec3(T(0.1), T(3.2), T(0.05)), 7))
  var arm = buildChain[T](false, vec3(T(3), T(2.5), T(0)), 4)
  for k in 0 ..< arm.tau.len: arm.tau[k] = T(0.5)
  discard result.addArticulation(arm)

proc buildEm[T: SomeFloat](nParticles = 16): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  let dA = result.createBody(defaultBodyDef(sphereShape(T(0.3)), btDynamic, vec3(T(-1), T(0), T(0)), mass = T(1)))
  let dB = result.createBody(defaultBodyDef(sphereShape(T(0.3)), btDynamic, vec3(T(0.2), T(0.1), T(0)), mass = T(1)))
  discard result.addEmDipole(dA, vec3(T(0), T(2), T(0)))
  discard result.addEmDipole(dB, vec3(T(0.3), T(-2), T(0)))
  let lb = result.createBody(defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(0), T(2), T(0)), mass = T(2)))
  discard result.addEmCircularLoop(vec3(T(0), T(0), T(0)), vec3(T(0), T(1), T(0)), T(0.5), T(50), body = lb)
  discard result.addEmCircularLoop(vec3(T(0), T(-3), T(0)), vec3(T(0), T(1), T(0)), T(0.4), T(20))  # fixed coil
  result.emSystem.uniformB = vec3(T(0), T(0), T(0.5))
  result.emSystem.uniformE = vec3(T(0.1), T(0), T(0))
  for i in 0 ..< nParticles:
    let pk = if i mod 2 == 0: epBoris else: epHigueraCary
    discard result.addEmChargedParticle(vec3(T(5) + T(i) * T(0.1), T(0), T(0)), vec3(T(0), T(1) + T(i) * T(0.05), T(0.2)), T(2), pk)

proc gust[T: SomeFloat](p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  vec3(T(3) + T(2) * sin(T(0.7) * t + T(0.1) * p.x), T(0), T(0.5) * cos(t))

proc gustAlt[T: SomeFloat](p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  vec3(T(-2) + T(0.3) * cos(T(1.3) * t), T(0.2) * sin(t), T(0))

proc buildAero[T: SomeFloat](nTotal = 3; register = true): PhysicsWorld[T] =
  ## nTotal = total attachments (the base scene has 3: Wagner surface, rotor, sphere).
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.80665), T(0))
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  var pd = defaultBodyDef(boxShape(vec3(T(0.6), T(0.06), T(1.5))), btDynamic, vec3(T(0), T(500), T(0)), mass = T(10))
  pd.linVel = vec3(T(20), T(0), T(0))
  let plate = result.createBody(pd)
  let polar = AirfoilPolar[T](clAlpha: T(2.0 * PI), alphaZero: T(0), alphaStall: T(15.0 * PI / 180.0),
    cd0: T(0.01), cm0: T(0), aspectRatio: T(8), oswaldE: T(0.9))
  discard result.aeroSystem.addLiftingSurface(plate, span = T(3), chord = T(0.375), polar = polar, nStrips = 16,
    incidence = T(0.08), wagner = true, groundEffect = false)
  let rp = AirfoilPolar[T](clAlpha: T(2.0 * PI), alphaZero: T(0), alphaStall: T(14.0 * PI / 180.0),
    cd0: T(0.012), cm0: T(0), aspectRatio: T(1000), oswaldE: T(1))
  let rs = RotorSpec[T](numBlades: 2, radius: T(0.5), rHub: T(0.08), chord: T(0.05),
    theta0: T(10.0 * PI / 180.0), twist: T(0), polar: rp, nRadial: 8, nAzimuth: 16)
  let hb = result.createBody(defaultBodyDef(boxShape(vec3(T(0.2), T(0.1), T(0.2))), btDynamic, vec3(T(5), T(300), T(0)), mass = T(1.5)))
  if nTotal >= 2:
    discard result.aeroSystem.addRotor(hb, rs, omega = T(150))
  if nTotal >= 3:
    var sd = defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(-5), T(200), T(0)), mass = T(0.5))
    sd.linVel = vec3(T(8), T(0), T(0)); sd.angVel = vec3(T(0), T(0), T(30))
    let sb = result.createBody(sd)
    discard result.aeroSystem.addSphere(sb, radius = T(0.2), magnus = true)
  for i in 0 ..< nTotal - 3:
    var e = defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(-8) - T(i), T(150), T(2)), mass = T(0.5))
    e.linVel = vec3(T(6), T(0), T(0)); e.angVel = vec3(T(0), T(0), T(20))
    let b = result.createBody(e)
    discard result.aeroSystem.addSphere(b, radius = T(0.2), magnus = true)
  if register:
    discard result.registerWind("gust", gust[T])
    result.setWindByName("gust")
  else:
    result.aeroSystem.setWind(gust[T])

proc buildMixed[T: SomeFloat](): PhysicsWorld[T] =
  ## Ragdoll-like floating chain + dipoles + rotor with registered wind + Cosserat rod + vehicle.
  result = buildArt[T]()
  let dA = result.createBody(defaultBodyDef(sphereShape(T(0.3)), btDynamic, vec3(T(-6), T(4), T(3)), mass = T(1)))
  let dB = result.createBody(defaultBodyDef(sphereShape(T(0.3)), btDynamic, vec3(T(-5), T(4.2), T(3)), mass = T(1)))
  discard result.addEmDipole(dA, vec3(T(0), T(2), T(0)))
  discard result.addEmDipole(dB, vec3(T(0.3), T(-2), T(0)))
  result.emSystem.uniformB = vec3(T(0), T(0), T(0.2))
  let rp = AirfoilPolar[T](clAlpha: T(2.0 * PI), alphaZero: T(0), alphaStall: T(14.0 * PI / 180.0),
    cd0: T(0.012), cm0: T(0), aspectRatio: T(1000), oswaldE: T(1))
  let rs = RotorSpec[T](numBlades: 2, radius: T(0.5), rHub: T(0.08), chord: T(0.05),
    theta0: T(10.0 * PI / 180.0), twist: T(0), polar: rp, nRadial: 8, nAzimuth: 16)
  let hb = result.createBody(defaultBodyDef(boxShape(vec3(T(0.2), T(0.1), T(0.2))), btDynamic, vec3(T(8), T(20), T(3)), mass = T(1.5)))
  discard result.aeroSystem.addRotor(hb, rs, omega = T(150))
  discard result.registerWind("gust", gust[T])
  result.setWindByName("gust")
  var rod = initStraightRod[T](8, T(2), T(0.02), T(1200), T(5.0e6), T(0.35))
  rod.clampNode(0)
  discard result.addCosseratRod(rod)
  let v0 = result.makeFourWheelVehicle(vec3(T(12), T(0.89), T(-6)), mass = T(1500), arbK = T(12000))
  var c0 = result.vehicleSystem.vehicles[int(v0)].controls
  c0.throttle = T(0.4)
  result.setVehicleControls(v0, c0)

# ---------------------------------------------------------------------------
# Parity driver
# ---------------------------------------------------------------------------

proc rollbackParity[T: SomeFloat](gate, label, scene: string; w0: PhysicsWorld[T]; dt: T;
                                  registerTarget = false): bool =
  ## Save at step 120, run to 240, restore, rerun 121..240; hash equal at every step.
  ## Cross-world restore into a fresh initWorld with the same cfg.
  var w = w0
  for _ in 0 ..< 120: w.step(dt)
  let s = saveWorldBytes(w)
  if s.error != seOk:
    echo &"  [{gate} {label}] {scene}: save failed {s.error}"
    return false
  let hSave = w.worldStateHash()
  var refs = newSeq[uint64](120)
  for i in 0 ..< 120:
    w.step(dt)
    refs[i] = w.worldStateHash()
  let ea = restoreWorldBytes(w, s.data)
  let immA = w.worldStateHash() == hSave
  var mismA = 0
  for i in 0 ..< 120:
    w.step(dt)
    if w.worldStateHash() != refs[i]: inc mismA
  var fresh = initWorld[T](w0.cfg)
  if registerTarget:
    discard fresh.registerWind("gust", gust[T])
    var ctxVal = 7
    fresh.aeroSystem.windCtx = addr ctxVal
  let eb = restoreWorldBytes(fresh, s.data)
  let immB = eb == seOk and fresh.worldStateHash() == hSave
  var mismB = 0
  for i in 0 ..< 60:
    fresh.step(dt)
    if fresh.worldStateHash() != refs[i]: inc mismB
  let okAll = ea == seOk and eb == seOk and immA and immB and mismA == 0 and mismB == 0
  echo &"  [{gate} {label}] {scene}: bytes={s.data.len} mask={snapshotSubsystems(s.data)} " &
    &"ARTI={chunkLen(s.data, \"ARTI\")} EMAG={chunkLen(s.data, \"EMAG\")} AERO={chunkLen(s.data, \"AERO\")} " &
    &"restore={ea} immHash={immA} crossRestore={eb} crossImmHash={immB} mismatchSame={mismA} mismatchCross60={mismB} -> {(if okAll: \"PASS\" else: \"FAIL\")}"
  okAll

# ---------------------------------------------------------------------------
# ARTI layout walker (for targeted corruption)
# ---------------------------------------------------------------------------

type ArtLoc = object
  start: int       ## first byte of the articulation record
  nLinks: int
  linksStart: int
  linkStride: int  ## valid only for box colliders
  nQPos: int
  qPos: int
  nVPos: int

proc shapeBytes[T: SomeFloat](d: openArray[byte]; pos: int): int =
  ## Size of a ConvexShape record at pos.
  let kind = d[pos + sizeof(T)]
  case kind
  of 0: sizeof(T) + 1 + sizeof(T)
  of 1: sizeof(T) + 1 + 3 * sizeof(T)
  of 2: sizeof(T) + 1 + 2 * sizeof(T)
  else:
    let nv = int(rdU32(d, pos + sizeof(T) + 1))
    let ntPos = pos + sizeof(T) + 1 + 4 + nv * 3 * sizeof(T)
    let nt = int(rdU32(d, ntPos))
    sizeof(T) + 1 + 4 + nv * 3 * sizeof(T) + 4 + nt * 12

proc linkBytes[T: SomeFloat](d: openArray[byte]; pos: int): int =
  var p = pos + 4 + 1 + (3 + 12 + 1 + 3 + 9 + 4) * sizeof(T) + 1 + 7 * sizeof(T) + 1
  p += shapeBytes[T](d, p)
  p += 7 * sizeof(T) + 2 * sizeof(T) + 1
  p - pos

proc artLocs[T: SomeFloat](d: openArray[byte]): seq[ArtLoc] =
  result = @[]
  let c = findChunk(d, "ARTI")
  var p = c.start + 8
  let n = int(rdU32(d, c.start + 4))
  for _ in 0 ..< n:
    var a = ArtLoc(start: p)
    p += 8 + 1 + 1
    a.nLinks = int(rdU32(d, p))
    p += 4
    a.linksStart = p
    for li in 0 ..< a.nLinks:
      let lb = linkBytes[T](d, p)
      if li == 0: a.linkStride = lb
      p += lb
    p += 13 * sizeof(T)
    a.nQPos = p
    let nQ = int(rdU32(d, p))
    p += 4
    a.qPos = p
    p += nQ * sizeof(T)
    a.nVPos = p
    let nV = int(rdU32(d, p))
    p += 4 + nV * sizeof(T)
    let nTau = int(rdU32(d, p))
    p += 4 + nTau * sizeof(T)
    let nF = int(rdU32(d, p))
    p += 4 + nF * 6 * sizeof(T)
    result.add(a)

# ---------------------------------------------------------------------------
# Gates
# ---------------------------------------------------------------------------

proc runGates[T: SomeFloat](label: string) =
  let dt = T(Dt64)
  suite "Slice 63 snapshot wave 3 (" & label & ")":

    test "S63-1: ARTI rollback parity":
      check rollbackParity("S63-1", label, "articulations", buildArt[T](), dt)

    test "S63-1b: hash gap closed (tau, fExt, link stiffness)":
      var a = buildArt[T]()
      for _ in 0 ..< 10: a.step(dt)
      let h0 = a.worldStateHash()
      var b = a
      b.articulations[1].tau[0] += T(0.25)
      var c = a
      c.articulations[0].fExt[1].lin.x += T(0.5)
      var e = a
      e.articulations[1].links[0].stiffness += T(1)
      let dTau = b.worldStateHash() != h0
      let dF = c.worldStateHash() != h0
      let dK = e.worldStateHash() != h0
      echo &"  [S63-1b {label}] tau differs={dTau} fExt differs={dF} stiffness differs={dK}"
      check dTau and dF and dK
      # and the differences survive a round trip
      for x in [b, c, e]:
        let s = saveWorldBytes(x)
        check s.error == seOk
        var y = initWorld[T](a.cfg)
        check restoreWorldBytes(y, s.data) == seOk
        check y.worldStateHash() == x.worldStateHash()
        check y.worldStateHash() != h0

    test "S63-2: EMAG rollback parity":
      check rollbackParity("S63-2", label, "electromagnetics", buildEm[T](), dt)

    test "S63-3: AERO rollback parity with registered wind":
      check rollbackParity("S63-3", label, "aerodynamics", buildAero[T](), dt, registerTarget = true)

    test "S63-4: wind registry errors":
      var src = buildAero[T]()
      for _ in 0 ..< 30: src.step(dt)
      let s = saveWorldBytes(src)
      check s.error == seOk
      block: # unregistered id
        var dst = buildArt[T]()
        for _ in 0 ..< 5: dst.step(dt)
        let hDst = dst.worldStateHash()
        let img = saveWorldBytes(dst)
        check img.error == seOk
        let e = restoreWorldBytes(dst, s.data)
        let img2 = saveWorldBytes(dst)
        echo &"  [S63-4 {label}] unregistered wind -> {e}, hash unchanged={dst.worldStateHash() == hDst}, bytes unchanged={img2.data == img.data}"
        check e == seWindNotRegistered
        check dst.worldStateHash() == hDst
        check img2.data == img.data
        var cp = initWorldCheckpoint[T]()
        check saveCheckpoint(src, cp) == seOk
        check restoreCheckpoint(dst, cp) == seWindNotRegistered
        check dst.worldStateHash() == hDst
      block: # anonymous wind
        var aw = buildAero[T](register = false)
        for _ in 0 ..< 10: aw.step(dt)
        check activeOptionalSubsystems(aw) == @["aeroSystem(anonymous wind)"]
        check saveWorldBytes(aw).error == seUnsupportedActiveSubsystem
        let p = saveWorldBytes(aw, allowPartial = true)
        check p.error == seOk
        check (p.data[7] and 2'u8) != 0
        var lw = initWorld[T](aw.cfg)
        let e = restoreWorldBytes(lw, p.data)
        echo &"  [S63-4 {label}] anonymous wind: strict={saveWorldBytes(aw).error} partial sfPartial={(p.data[7] and 2'u8) != 0} restore={e} wind nil={lw.aeroSystem.wind.isNil}"
        check e == seOk
        check lw.aeroSystem.wind.isNil
        check lw.aeroSystem.attachments.len == aw.aeroSystem.attachments.len
      block: # FNV-1a-32 collision
        var w = initWorld[T]()
        check fnv1a32("costarring") == 1582148253'u32
        check fnv1a32("liquid") == 1582148253'u32
        discard w.registerWind("costarring", gust[T])
        var raised = false
        try:
          discard w.registerWind("liquid", gustAlt[T])
        except ValueError:
          raised = true
        check raised
        var emptyRaised = false
        try:
          discard w.registerWind("", gust[T])
        except ValueError:
          emptyRaised = true
        check emptyRaised
        var keyRaised = false
        try:
          w.setWindByName("nope")
        except KeyError:
          keyRaised = true
        check keyRaised
        echo &"  [S63-4 {label}] collision raises={raised} empty raises={emptyRaised} unknown name raises={keyRaised}"
      block: # re-registering the same name rebinds the active wind
        var w = initWorld[T]()
        discard w.registerWind("gust", gust[T])
        w.setWindByName("gust")
        check w.aeroSystem.wind == gust[T]
        discard w.registerWind("gust", gustAlt[T])
        let rebound = w.aeroSystem.wind == gustAlt[T]
        check rebound
        check w.aeroSystem.windId == fnv1a32("gust")
        w.clearWind()
        check w.aeroSystem.wind.isNil and w.aeroSystem.windId == 0'u32
        echo &"  [S63-4 {label}] re-register rebinds active wind={rebound}; clearWind ok"
      block: # target keeps its own ctx
        var lw = initWorld[T](src.cfg)
        discard lw.registerWind("gust", gust[T])
        var ctxVal = 42
        lw.aeroSystem.windCtx = addr ctxVal
        check restoreWorldBytes(lw, s.data) == seOk
        check lw.aeroSystem.windCtx == addr ctxVal
        check lw.aeroSystem.wind == gust[T]

    test "S63-5: adversarial sweep and decode fuzz":
      proc sweepCase[T](label, name: string; w0: PhysicsWorld[T]; dt: T): bool =
        var w = w0
        for _ in 0 ..< 20: w.step(dt)
        let s = saveWorldBytes(w)
        if s.error != seOk:
          echo &"  [S63-5 {label}] {name}: save {s.error}"
          return false
        var refs: seq[uint64] = @[]
        for _ in 0 ..< 30:
          w.step(dt)
          refs.add(w.worldStateHash())
        let e = restoreWorldBytes(w, s.data)
        var mism = 0
        for i in 0 ..< 30:
          w.step(dt)
          if w.worldStateHash() != refs[i]: inc mism
        let okc = e == seOk and mism == 0
        echo &"  [S63-5 {label}] {name}: bytes={s.data.len} restore={e} mismatches={mism} -> {(if okc: \"PASS\" else: \"FAIL\")}"
        okc
      for n in [1, 4, 16, 64]:
        for dts in [Dt64, 1.0 / 240.0]:
          var w = buildArt[T]()
          # Pre-existing engine defect (not snapshot): chains of >= 32 links whose
          # links carry box colliders raise IndexDefect in collideBoxBox during
          # step() (n=32, 48, 64 crash; n=16 does not). The 64-link sweep case
          # therefore uses collider-free links; recorded as OQ-S63-5.
          var ch = buildChain[T](true, vec3(T(6), T(8), T(2)), n)
          if n >= 32:
            for l in ch.links.mitems: l.hasCollider = false
          discard w.addArticulation(ch)
          check sweepCase(label, &"chain links={n} dt=1/{int(round(1.0 / dts))}" & (if n >= 32: " (no link colliders)" else: ""), w, T(dts))
      for ratio in [1.0, 100.0, 1e4]:
        var w = buildArt[T]()
        discard w.addArticulation(buildChain[T](true, vec3(T(6), T(8), T(2)), 8, massRatio = T(ratio)))
        check sweepCase(label, &"chain massRatio={ratio}", w, dt)
      for np in [0, 1, 1024]:
        check sweepCase(label, &"EM particles={np}", buildEm[T](np), dt)
      for na in [1, 8, 32]:
        check sweepCase(label, &"aero attachments={na}", buildAero[T](nTotal = na), dt)

      # fuzz
      var aw = buildArt[T]()
      for _ in 0 ..< 40: aw.step(dt)
      var ew = buildEm[T]()
      for _ in 0 ..< 30: ew.step(dt)
      var rw = buildAero[T]()
      for _ in 0 ..< 30: rw.step(dt)
      let sa = saveWorldBytes(aw)
      let se = saveWorldBytes(ew)
      let sr = saveWorldBytes(rw)
      check sa.error == seOk and se.error == seOk and sr.error == seOk
      var dst = initWorld[T]()
      discard dst.registerWind("gust", gust[T])
      discard dst.createBody(defaultBodyDef[T](sphereShape(T(0.5)), btDynamic, pos = vec3(T(1), T(2), T(3))))
      dst.step(dt)
      let declared = {seOk, seTruncated, seBadMagic, seUnsupportedVersion, sePrecisionMismatch, seBadFlags,
        seChecksumMismatch, seBadChunkLayout, seDuplicateChunk, seMissingChunk, seChunkLengthMismatch,
        seInvalidEnum, seInvalidBool, seNonFiniteValue, seLimitExceeded, seInconsistentState,
        seTrailingBytes, seUnsupportedActiveSubsystem, seStaticGeometryRequired, seEmptyCheckpoint,
        seWindNotRegistered}
      for (tag, data) in [("ARTI", sa.data), ("EMAG", se.data), ("AERO", sr.data)]:
        let c = findChunk(data, tag)
        # every truncation length of the chunk payload
        var bad = 0
        for n in 0 ..< c.len:
          var d = data[0 ..< c.start + n] & data[c.start + c.len ..< data.len]
          wrU32(d, 8, uint32(d.len - 24))
          wrU32(d, c.envStart + 4, uint32(n))
          fixCrc(d)
          let e = restoreWorldBytes(dst, d)
          if e == seOk or e notin declared: inc bad
        # whole-stream prefixes
        for n in 0 ..< data.len:
          let e = restoreWorldBytes(dst, data.toOpenArray(0, n - 1))
          if e == seOk or e notin declared: inc bad
        # 512 seeded single-bit flips inside the chunk
        var seed = 0x2545F491'u32
        var accepted = 0
        var rejected = 0
        for k in 0 ..< 512:
          seed = seed xor (seed shl 13); seed = seed xor (seed shr 17); seed = seed xor (seed shl 5)
          let bit = int(seed mod uint32(c.len * 8))
          var d = data
          d[c.start + bit div 8] = d[c.start + bit div 8] xor byte(1 shl (bit mod 8))
          fixCrc(d)
          var t = dst
          let e = restoreWorldBytes(t, d)
          if e notin declared: inc bad
          if e == seOk: inc accepted else: inc rejected
        echo &"  [S63-5 {label}] {tag} fuzz: chunk bytes={c.len} truncations={c.len + data.len} bitflips=512 accepted={accepted} rejected={rejected} bad={bad}"
        check bad == 0

      # targeted rejects
      proc expectReject(name: string; d: seq[byte]; want: SnapshotError) =
        var t = dst
        let h = t.worldStateHash()
        let e = restoreWorldBytes(t, d)
        echo &"  [S63-5 {label}] {name} -> {e} (want {want})"
        check e == want
        check t.worldStateHash() == h
      let locs = artLocs[T](sa.data)
      check locs.len == 2
      block: # parent >= idx on link 1 of articulation 0
        var d = sa.data
        let p = locs[0].linksStart + locs[0].linkStride
        wrU32(d, p, 5'u32); fixCrc(d)
        expectReject("ARTI parent >= idx", d, seInconsistentState)
      block: # nQ mismatch
        var d = sa.data
        # Changing the stored count would desynchronize the following counts, so
        # instead turn spherical link 1 into a revolute joint: the stream stays
        # well-formed but the stored nQ/nV no longer match the link sum.
        let kp = locs[0].linksStart + locs[0].linkStride + 4
        check d[kp] == uint8(ord(ajSpherical))
        d[kp] = uint8(ord(ajRevolute)); fixCrc(d)
        expectReject("ARTI nQ/nV mismatch (spherical -> revolute)", d, seInconsistentState)
      block: # gen >= artGenCounter
        var d = sa.data
        wrU32(d, locs[1].start + 4, rdU32(d, 0) * 0 + rdU32(sa.data, findChunk(sa.data, "ARTI").start)); fixCrc(d)
        expectReject("ARTI gen >= artGenCounter", d, seInconsistentState)
      block: # NaN q
        var d = sa.data
        writeNaN[T](d, locs[0].qPos); fixCrc(d)
        expectReject("ARTI NaN q", d, seNonFiniteValue)
      block: # bad jointKind
        var d = sa.data
        d[locs[0].linksStart + 4] = 9; fixCrc(d)
        expectReject("ARTI bad jointKind", d, seInvalidEnum)
      block: # bad pusher
        var d = se.data
        let c = findChunk(d, "EMAG")
        # header: cfg 4T + 2 bools, B 3T, E 3T; counts then records
        var p = c.start + 4 * sizeof(T) + 2 + 6 * sizeof(T)
        let nDip = int(rdU32(d, p)); p += 4 + nDip * (8 + 4 * sizeof(T) + 1)
        let nCond = int(rdU32(d, p)); p += 4 + nCond * (8 + 2 * sizeof(T) + 1)
        let nSheet = int(rdU32(d, p)); p += 4 + nSheet * (8 + 8 * sizeof(T) + 1)
        let nLoop = int(rdU32(d, p)); p += 4 + nLoop * (8 + 8 * sizeof(T) + 1)
        let nSeg = int(rdU32(d, p)); p += 4 + nSeg * (8 + 8 * sizeof(T) + 1)
        let nPart = int(rdU32(d, p)); p += 4
        check nPart == 16
        d[p + 7 * sizeof(T)] = 7; fixCrc(d)
        expectReject("EMAG bad pusher", d, seInvalidEnum)
      block: # over-limit nLinks
        var d = sa.data
        wrU32(d, locs[0].start + 10, 5000'u32); fixCrc(d)
        expectReject("ARTI over-limit nLinks", d, seLimitExceeded)
      # AERO targeted: locate first attachment
      let ca = findChunk(sr.data, "AERO")
      var ap = ca.start + 1 + 3 * sizeof(T) + 4 + 1 + 4   # rhoMode, rho, groundY, time, windId, anon, nAtt
      let att0 = ap
      block: # nRadial = 0 on the rotor (attachment 1)
        var d = sr.data
        # attachment record: kind u8, body 8, active u8, 5 T, nStrips u32, polar 7 T,
        # tail 4 T, wagner u8, groundEffect u8, nWag u32, 2*nWag T, numBlades i32, 5 T, rotor polar 7 T, nRadial i32
        var p = att0 + 1 + 8 + 1 + 5 * sizeof(T) + 4 + 7 * sizeof(T) + 4 * sizeof(T) + 2
        let nWag0 = int(rdU32(d, p))
        p += 4 + 2 * nWag0 * sizeof(T)
        p += 4 + 5 * sizeof(T) + 7 * sizeof(T)   # rotor scalars then polar, then nRadial
        let a1 = p
        discard a1
        # walk to attachment 1
        var q = att0
        # attachment 0 size
        var p0 = att0 + 1 + 8 + 1 + 5 * sizeof(T) + 4 + 7 * sizeof(T) + 4 * sizeof(T) + 2
        let nw0 = int(rdU32(d, p0))
        let att1 = p0 + 4 + 2 * nw0 * sizeof(T) + 4 + 5 * sizeof(T) + 7 * sizeof(T) + 2 * 4 + sizeof(T) + 6 * sizeof(T) + 3 * sizeof(T) + sizeof(T) + 1
        check d[att1] == 1  # akRotor
        var r1 = att1 + 1 + 8 + 1 + 5 * sizeof(T) + 4 + 7 * sizeof(T) + 4 * sizeof(T) + 2
        let nw1 = int(rdU32(d, r1))
        let nRadPos = r1 + 4 + 2 * nw1 * sizeof(T) + 4 + 5 * sizeof(T) + 7 * sizeof(T)
        check rdU32(d, nRadPos) == 8'u32
        wrU32(d, nRadPos, 0'u32); fixCrc(d)
        expectReject("AERO rotor nRadial = 0", d, seInconsistentState)
      block: # nWag != nStrips with wagner
        var d = sr.data
        var p = att0 + 1 + 8 + 1 + 5 * sizeof(T) + 4 + 7 * sizeof(T) + 4 * sizeof(T) + 2
        let nWag = rdU32(d, p)
        check nWag == 16'u32
        wrU32(d, p, 0'u32); fixCrc(d)
        let e = restoreWorldBytes(dst, d)
        echo &"  [S63-5 {label}] AERO nWag=0 with wagner -> {e}"
        check e != seOk
        check e in declared
      discard ap

    test "S63-6: mask, legacy and destroyed articulations":
      block: # rigid-only v1
        var w = initWorld[T]()
        discard w.createStaticBox(vec3(T(40), T(0.5), T(40)), vec3(T(0), T(-0.5), T(0)))
        for i in 0 ..< 5:
          discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.4), T(0.4), T(0.4))), btDynamic,
            pos = vec3(T(0), T(0.4) + T(i) * T(0.81), T(0))))
        for _ in 0 ..< 60: w.step(dt)
        let s = saveWorldBytes(w)
        check s.error == seOk
        check s.data[4] == 1
        check rdU32(s.data, 16) == 0'u32
        echo &"  [S63-6 {label}] rigid-only bytes={s.data.len} version={s.data[4]}"
      block: # wave-1/2 streams reset wave-3 subsystems
        var mw = buildMixed[T]()
        for _ in 0 ..< 20: mw.step(dt)
        check mw.articulations.len > 0
        var vw = initWorld[T]()
        var rod = initStraightRod[T](8, T(2), T(0.02), T(1200), T(5.0e6), T(0.35))
        rod.clampNode(0)
        discard vw.addCosseratRod(rod)
        for _ in 0 ..< 10: vw.step(dt)
        let vs = saveWorldBytes(vw)
        check vs.error == seOk and vs.data[4] == 2
        check restoreWorldBytes(mw, vs.data) == seOk
        check mw.articulations.len == 0
        check not mw.emSystem.isActive()
        check mw.aeroSystem.attachments.len == 0 and mw.aeroSystem.wind.isNil
        check mw.worldStateHash() == vw.worldStateHash()
        echo &"  [S63-6 {label}] ROD1 stream into wave-3 world: articulations={mw.articulations.len} emActive={mw.emSystem.isActive} hash equal={mw.worldStateHash() == vw.worldStateHash()}"
      block: # unknown bits
        var w = buildArt[T]()
        w.step(dt)
        let s = saveWorldBytes(w)
        var dst = initWorld[T]()
        # Slice 65: bit 12 is now GRAN, so the unknown-bit probe uses the first free bit.
        var d = s.data; d.setMaskBit(firstFreeMaskBit); fixCrc(d)
        check restoreWorldBytes(dst, d) == seBadFlags
        var d2 = s.data; d2[19] = d2[19] or 0x80'u8; fixCrc(d2)
        check restoreWorldBytes(dst, d2) == seBadFlags
        # Slice 65: bit 11 is MPMS; set without its chunk -> layout error
        var d3 = s.data; d3[17] = d3[17] or 0x08'u8; fixCrc(d3)
        let e3 = restoreWorldBytes(dst, d3)
        check e3 in {seBadChunkLayout, seMissingChunk}
        let c = findChunk(s.data, "ARTI")
        var d4 = s.data[0 ..< c.envStart] & s.data[c.envStart + 8 + c.len ..< s.data.len]
        wrU32(d4, 8, uint32(d4.len - 24))
        wrU32(d4, 12, rdU32(d4, 12) - 1)
        fixCrc(d4)
        let e4 = restoreWorldBytes(dst, d4)
        var mw2 = buildMixed[T]()
        mw2.step(dt)
        let ms2 = saveWorldBytes(mw2)
        var d5 = ms2.data; d5[17] = d5[17] and not 0x01'u8; fixCrc(d5)
        let e5 = restoreWorldBytes(dst, d5)
        echo &"  [S63-6 {label}] bit12/bit31/bit11 -> seBadFlags; ARTI bit without chunk -> {e4}; ARTI chunk without bit -> {e5}"
        check e4 in {seMissingChunk, seBadChunkLayout}
        check e5 in {seMissingChunk, seBadChunkLayout}
      block: # destroyed articulations
        var w = buildArt[T]()
        let extra = w.addArticulation(buildChain[T](true, vec3(T(-6), T(6), T(0)), 3))
        for _ in 0 ..< 20: w.step(dt)
        check w.destroyArticulation(extra)
        let s = saveWorldBytes(w)
        check s.error == seOk
        var lw = initWorld[T](w.cfg)
        check restoreWorldBytes(lw, s.data) == seOk
        check lw.worldStateHash() == w.worldStateHash()
        check lw.getArticulationIdx(extra) == -1
        check lw.articulations.len == w.articulations.len
        let h1 = lw.addArticulation(buildChain[T](true, vec3(T(-6), T(6), T(0)), 3))
        let h2 = w.addArticulation(buildChain[T](true, vec3(T(-6), T(6), T(0)), 3))
        echo &"  [S63-6 {label}] destroyed round trip: old handle idx={lw.getArticulationIdx(extra)} new gen restored={h1.gen} original={h2.gen}"
        check h1.gen == h2.gen
        check h1.index == h2.index

    test "S63-7: mixed scene rollback through step()":
      proc mixedRun(threads: int): bool =
        var w = buildMixed[T]()
        var pool = initForkJoinPool(max(1, threads))
        template stp(x: var PhysicsWorld[T]) =
          if threads == 0: x.step(dt) else: x.stepParallel(dt, pool)
        let h0 = w.worldStateHash()
        var refr = w
        var trace: seq[uint64] = @[]
        for _ in 0 ..< 600:
          stp(refr)
          trace.add(refr.worldStateHash())
        var cp = initWorldCheckpoint[T]()
        var mism = 0
        var rollbacks = 0
        var stepNo = 0
        for blk in 0 ..< 20:
          # run 30 steps, roll back to the block start, replay the same 30 steps
          doAssert saveCheckpoint(w, cp) == seOk
          for j in 0 ..< 30:
            stp(w)
            inc stepNo
            if w.worldStateHash() != trace[stepNo - 1]: inc mism
          discard restoreCheckpoint(w, cp)
          inc rollbacks
          stepNo -= 30
          if w.worldStateHash() != (if stepNo == 0: h0 else: trace[stepNo - 1]): inc mism
          for j in 0 ..< 30:
            stp(w)
            inc stepNo
            if w.worldStateHash() != trace[stepNo - 1]: inc mism
          doAssert saveCheckpoint(w, cp) == seOk
        let s = saveWorldBytes(w)
        let okm = mism == 0 and s.error == seOk
        echo &"  [S63-7 {label}] {(if threads == 0: \"serial\" else: \"stepParallel T\" & $threads)}: rollbacks={rollbacks} mismatches={mism} final mask={snapshotSubsystems(s.data)} bytes={s.data.len} -> {(if okm: \"PASS\" else: \"FAIL\")}"
        when compiles(shutdown(pool)):
          shutdown(pool)
        okm
      check mixedRun(0)
      check mixedRun(4)

    test "S63-8: allocation audit and save/restore cost":
      proc cost(scene: string; w0: PhysicsWorld[T]; k: int) =
        var w = w0
        for _ in 0 ..< k: w.step(dt)
        var cp = initWorldCheckpoint[T]()
        check saveCheckpoint(w, cp) == seOk
        let bytes = checkpointLen(cp)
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
        echo &"  [S63-8 {label}] {scene}: bytes={bytes} step_median_us={ms:.2f} save_median_us={mv:.2f} ({mv / ms * 100:.2f}% of step) restore_median_us={mr:.2f} ({mr / ms * 100:.2f}% of step)"
        when defined(nimAllocStats):
          var dst: seq[byte] = @[]
          for _ in 0 ..< 4:
            doAssert saveCheckpoint(w, cp) == seOk
            doAssert restoreCheckpoint(w, cp) == seOk
            doAssert saveWorldBytesInto(w, dst) == seOk
            doAssert restoreWorldBytes(w, dst) == seOk
          const n = 50
          let b0 = getAllocStats()
          for _ in 0 ..< n:
            doAssert saveCheckpoint(w, cp) == seOk
          let b1 = getAllocStats()
          for _ in 0 ..< n:
            doAssert restoreCheckpoint(w, cp) == seOk
          let b2 = getAllocStats()
          echo &"  [S63-8 {label}] {scene}: {n}x saveCheckpoint: {$(b1 - b0)}; {n}x restoreCheckpoint: {$(b2 - b1)}"
        else:
          echo &"  [S63-8 {label}] {scene}: nimAllocStats not defined; allocation audit skipped in this build"
      cost("articulations", buildArt[T](), 120)
      cost("electromagnetics", buildEm[T](), 30)
      cost("aerodynamics", buildAero[T](), 30)
      cost("mixed", buildMixed[T](), 60)

runGates[float64]("float64")
runGates[float32]("float32")
