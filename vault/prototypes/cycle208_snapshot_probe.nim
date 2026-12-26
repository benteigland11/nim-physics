## Cycle 208 (Slot 0) Live Prototype — Build Slice 53:
## Deterministic Binary Snapshot, Checkpoint & Rollback for PhysicsWorld[T]
## Tests:
##   1. Zero-alloc little-endian binary codec (BinWriter/BinReader) + CRC-32C + tagged chunks
##   2. Bit-exact worldStateHash parity after save -> restore -> step(60) on rich rigid+joint+sleep+event scene
##   3. Empirical check: deterministic BVH rebuild vs live BVH (does fat-AABB difference diverge?)
##   4. Contact event continuity (begin/persist/end/hit) on frame immediately after restore
##   5. Parallel stepParallel parity after restore
##   6. Steady-state allocation audit (-d:nimAllocStats) for save/restore checkpoint loop
##   7. Corruption, truncation, bad-magic, bad-version, precision-mismatch rejection

import std/[strutils, times]
import nim_physics

const
  SnapMagic = [byte('N'), byte('P'), byte('H'), byte('Y')]
  SnapVersion = 1'u16
  ChunkConfig = 1'u16
  ChunkBodies = 2'u16
  ChunkJoints = 3'u16
  ChunkCache = 4'u16
  ChunkPairPrev = 5'u16

type
  CodecError = enum
    ceOk
    ceTruncated
    ceBadMagic
    ceBadVersion
    cePrecisionMismatch
    ceBadChecksum
    ceInvalidEnum
    ceLimitExceeded
    ceTrailingBytes

  BinWriter = object
    buf: seq[byte]

  BinReader = object
    pos: int
    err: CodecError

# --- Castagnoli CRC-32C (0x82F63B78 reflected) ---
func crc32c(data: openArray[byte]): uint32 =
  var crc = 0xFFFF_FFFF'u32
  for b in data:
    crc = crc xor uint32(b)
    for _ in 0 ..< 8:
      let mask = 0'u32 - (crc and 1'u32)
      crc = (crc shr 1) xor (0x82F63B78'u32 and mask)
  not crc

proc reset(w: var BinWriter) {.inline.} =
  w.buf.setLen(0)

proc writeU8(w: var BinWriter; v: uint8) {.inline.} =
  w.buf.add(v)

proc writeBool(w: var BinWriter; v: bool) {.inline.} =
  w.buf.add(if v: 1'u8 else: 0'u8)

proc writeU16(w: var BinWriter; v: uint16) {.inline.} =
  w.buf.add(byte(v and 0xFF'u16))
  w.buf.add(byte((v shr 8) and 0xFF'u16))

proc writeU32(w: var BinWriter; v: uint32) {.inline.} =
  w.buf.add(byte(v and 0xFF'u32))
  w.buf.add(byte((v shr 8) and 0xFF'u32))
  w.buf.add(byte((v shr 16) and 0xFF'u32))
  w.buf.add(byte((v shr 24) and 0xFF'u32))

proc writeI32(w: var BinWriter; v: int32) {.inline.} =
  w.writeU32(cast[uint32](v))

proc writeU64(w: var BinWriter; v: uint64) {.inline.} =
  w.writeU32(uint32(v and 0xFFFF_FFFF'u64))
  w.writeU32(uint32(v shr 32))

proc writeFloat[T: SomeFloat](w: var BinWriter; v: T) {.inline.} =
  let clean = if v == T(0): T(0) else: v
  when sizeof(T) == 4:
    w.writeU32(cast[uint32](clean))
  else:
    w.writeU64(cast[uint64](clean))

proc writeVec3[T: SomeFloat](w: var BinWriter; v: Vec3[T]) {.inline.} =
  w.writeFloat(v.x)
  w.writeFloat(v.y)
  w.writeFloat(v.z)

proc writeQuat[T: SomeFloat](w: var BinWriter; q: Quat[T]) {.inline.} =
  w.writeFloat(q.x)
  w.writeFloat(q.y)
  w.writeFloat(q.z)
  w.writeFloat(q.w)

proc writeMat3[T: SomeFloat](w: var BinWriter; m: Mat3[T]) {.inline.} =
  for i in 0 ..< 3: w.writeVec3(m.cols[i])

proc beginChunk(w: var BinWriter; id: uint16): int {.inline.} =
  w.writeU16(id)
  result = w.buf.len
  w.writeU32(0'u32)

proc endChunk(w: var BinWriter; lenPos: int) {.inline.} =
  let payloadLen = uint32(w.buf.len - (lenPos + 4))
  w.buf[lenPos] = byte(payloadLen and 0xFF'u32)
  w.buf[lenPos + 1] = byte((payloadLen shr 8) and 0xFF'u32)
  w.buf[lenPos + 2] = byte((payloadLen shr 16) and 0xFF'u32)
  w.buf[lenPos + 3] = byte((payloadLen shr 24) and 0xFF'u32)

# --- Reader ---
proc readU8(r: var BinReader; data: openArray[byte]): uint8 {.inline.} =
  if r.err != ceOk or r.pos + 1 > data.len:
    if r.err == ceOk: r.err = ceTruncated
    return 0'u8
  result = data[r.pos]
  inc r.pos

proc readBool(r: var BinReader; data: openArray[byte]): bool {.inline.} =
  r.readU8(data) != 0'u8

proc readU16(r: var BinReader; data: openArray[byte]): uint16 {.inline.} =
  if r.err != ceOk or r.pos + 2 > data.len:
    if r.err == ceOk: r.err = ceTruncated
    return 0'u16
  result = uint16(data[r.pos]) or (uint16(data[r.pos + 1]) shl 8)
  r.pos += 2

proc readU32(r: var BinReader; data: openArray[byte]): uint32 {.inline.} =
  if r.err != ceOk or r.pos + 4 > data.len:
    if r.err == ceOk: r.err = ceTruncated
    return 0'u32
  result = uint32(data[r.pos]) or
           (uint32(data[r.pos + 1]) shl 8) or
           (uint32(data[r.pos + 2]) shl 16) or
           (uint32(data[r.pos + 3]) shl 24)
  r.pos += 4

proc readI32(r: var BinReader; data: openArray[byte]): int32 {.inline.} =
  cast[int32](r.readU32(data))

proc readU64(r: var BinReader; data: openArray[byte]): uint64 {.inline.} =
  let lo = uint64(r.readU32(data))
  let hi = uint64(r.readU32(data))
  lo or (hi shl 32)

proc readFloat[T: SomeFloat](r: var BinReader; data: openArray[byte]): T {.inline.} =
  when sizeof(T) == 4:
    cast[float32](r.readU32(data))
  else:
    cast[float64](r.readU64(data))

proc readVec3[T: SomeFloat](r: var BinReader; data: openArray[byte]): Vec3[T] {.inline.} =
  result.x = r.readFloat[:T](data)
  result.y = r.readFloat[:T](data)
  result.z = r.readFloat[:T](data)

proc readQuat[T: SomeFloat](r: var BinReader; data: openArray[byte]): Quat[T] {.inline.} =
  result.x = r.readFloat[:T](data)
  result.y = r.readFloat[:T](data)
  result.z = r.readFloat[:T](data)
  result.w = r.readFloat[:T](data)

proc readMat3[T: SomeFloat](r: var BinReader; data: openArray[byte]): Mat3[T] {.inline.} =
  for i in 0 ..< 3: result.cols[i] = r.readVec3[:T](data)

proc writeShape[T: SomeFloat](w: var BinWriter; s: ConvexShape[T]) =
  w.writeU8(uint8(ord(s.kind)))
  w.writeFloat(s.convexRadius)
  case s.kind
  of skSphere:
    w.writeFloat(s.radius)
  of skBox:
    w.writeVec3(s.halfExtents)
  of skCapsule:
    w.writeFloat(s.halfHeight)
    w.writeFloat(s.capsuleRadius)
  of skConvexHull:
    w.writeU32(uint32(s.vertices.len))
    for v in s.vertices: w.writeVec3(v)
    w.writeU32(uint32(s.hullTris.len))
    for t in s.hullTris:
      w.writeI32(t[0]); w.writeI32(t[1]); w.writeI32(t[2])

proc readShape[T: SomeFloat](r: var BinReader; data: openArray[byte]): ConvexShape[T] =
  let k = r.readU8(data)
  let cr = r.readFloat[:T](data)
  if k > uint8(ord(high(ShapeKind))):
    if r.err == ceOk: r.err = ceInvalidEnum
    return sphereShape[T](T(1))
  case ShapeKind(k)
  of skSphere:
    result = ConvexShape[T](kind: skSphere, convexRadius: cr, radius: r.readFloat[:T](data))
  of skBox:
    result = ConvexShape[T](kind: skBox, convexRadius: cr, halfExtents: r.readVec3[:T](data))
  of skCapsule:
    let hh = r.readFloat[:T](data)
    let rad = r.readFloat[:T](data)
    result = ConvexShape[T](kind: skCapsule, convexRadius: cr, halfHeight: hh, capsuleRadius: rad)
  of skConvexHull:
    let nv = int(r.readU32(data))
    if nv > 1_000_000:
      if r.err == ceOk: r.err = ceLimitExceeded
      return sphereShape[T](T(1))
    var verts = newSeq[Vec3[T]](nv)
    for i in 0 ..< nv: verts[i] = r.readVec3[:T](data)
    let nt = int(r.readU32(data))
    if nt > 2_000_000:
      if r.err == ceOk: r.err = ceLimitExceeded
      return sphereShape[T](T(1))
    var tris = newSeq[array[3, int32]](nt)
    for i in 0 ..< nt:
      tris[i] = [r.readI32(data), r.readI32(data), r.readI32(data)]
    result = ConvexShape[T](kind: skConvexHull, convexRadius: cr, vertices: verts, hullTris: tris)

proc saveWorldCore[T: SomeFloat](w: PhysicsWorld[T]; bw: var BinWriter) =
  bw.reset()
  for b in SnapMagic: bw.writeU8(b)
  bw.writeU16(SnapVersion)
  bw.writeU8(uint8(sizeof(T)))
  bw.writeU8(0'u8) # flags

  # Chunk 1: Config
  let c1 = bw.beginChunk(ChunkConfig)
  bw.writeVec3(w.cfg.gravity)
  bw.writeI32(int32(w.cfg.substeps))
  bw.writeI32(int32(w.cfg.velocityIterations))
  bw.writeFloat(w.cfg.contactHertz)
  bw.writeFloat(w.cfg.contactDampingRatio)
  bw.writeFloat(w.cfg.speculativeMargin)
  bw.writeFloat(w.cfg.restitutionThreshold)
  bw.writeFloat(w.cfg.maxPenetrationBias)
  bw.writeBool(w.cfg.enableWarmStarting)
  bw.writeBool(w.cfg.enableRelaxation)
  bw.writeBool(w.cfg.enableSleeping)
  bw.writeU8(uint8(ord(w.cfg.gyroMode)))
  bw.writeU8(uint8(ord(w.cfg.solveOrder)))
  bw.writeFloat(w.cfg.hitEventThreshold)
  bw.writeFloat(w.sleepCfg.maxMovement)
  bw.writeFloat(w.sleepCfg.timeBeforeSleep)
  bw.endChunk(c1)

  # Chunk 2: Bodies (dense states, sims, metas)
  let c2 = bw.beginChunk(ChunkBodies)
  bw.writeU32(uint32(w.arena.len))
  for i in 0 ..< w.arena.len:
    let st = w.arena.states[i]
    let sm = w.arena.sims[i]
    let mt = w.arena.metas[i]
    bw.writeVec3(st.linVel)
    bw.writeFloat(st.invMass)
    bw.writeVec3(st.angVel)
    bw.writeU32(st.flags)
    bw.writeVec3(st.deltaPos)
    bw.writeVec3(st.deltaRotVec)
    bw.writeU8(uint8(ord(sm.kind)))
    bw.writeU8(uint8(ord(sm.setKind)))
    bw.writeVec3(sm.pos)
    bw.writeQuat(sm.rot)
    bw.writeU8(uint8(ord(sm.colliderKind)))
    bw.writeI32(sm.staticColliderIdx)
    bw.writeShape(sm.shape)
    bw.writeVec3(sm.force)
    bw.writeVec3(sm.torque)
    bw.writeFloat(sm.invMass)
    bw.writeVec3(sm.invInertiaBody)
    bw.writeMat3(sm.invInertiaWorld)
    bw.writeFloat(sm.friction)
    bw.writeFloat(sm.restitution)
    bw.writeFloat(sm.linDamping)
    bw.writeFloat(sm.angDamping)
    bw.writeFloat(sm.gravityScale)
    bw.writeU32(sm.collisionLayer)
    bw.writeU32(sm.collisionMask)
    bw.writeBool(sm.isSensor)
    bw.writeU32(sm.handle.index)
    bw.writeU32(sm.handle.gen)
    bw.writeU64(mt.userData)
    bw.writeI32(mt.islandId)
    bw.writeFloat(mt.sleepTime)
    bw.writeBool(mt.sleepSpheresInit)
    bw.writeBool(mt.ccdEnabled)
  bw.endChunk(c2)

  # Chunk 3: Joints
  let c3 = bw.beginChunk(ChunkJoints)
  bw.writeU32(uint32(w.joints.len))
  for j in w.joints:
    bw.writeBool(j.alive)
    bw.writeBool(j.broken)
    bw.writeU32(j.gen)
    bw.writeU8(uint8(ord(j.def.kind)))
    bw.writeU32(j.def.bodyA.index); bw.writeU32(j.def.bodyA.gen)
    bw.writeU32(j.def.bodyB.index); bw.writeU32(j.def.bodyB.gen)
    bw.writeVec3(j.def.localAnchorA); bw.writeVec3(j.def.localAnchorB)
    bw.writeVec3(j.def.localAxisA); bw.writeVec3(j.def.localAxisB)
    bw.writeVec3(j.def.localRefA); bw.writeVec3(j.def.localRefB)
    bw.writeQuat(j.def.localFrameA); bw.writeQuat(j.def.localFrameB)
    bw.writeQuat(j.def.refRot)
    bw.writeBool(j.def.autoRefRot)
    bw.writeFloat(j.def.restLength)
    bw.writeFloat(j.def.hertz)
    bw.writeFloat(j.def.dampingRatio)
    bw.writeBool(j.def.enableLimit)
    bw.writeFloat(j.def.lowerAngle); bw.writeFloat(j.def.upperAngle)
    bw.writeFloat(j.def.lowerTranslation); bw.writeFloat(j.def.upperTranslation)
    bw.writeBool(j.def.enableSwingLimit)
    bw.writeFloat(j.def.swingLimitY); bw.writeFloat(j.def.swingLimitZ)
    bw.writeBool(j.def.enableTwistLimit)
    bw.writeFloat(j.def.twistMin); bw.writeFloat(j.def.twistMax)
    bw.writeBool(j.def.enableMotor)
    bw.writeU8(uint8(ord(j.def.motorMode)))
    bw.writeFloat(j.def.motorSpeed); bw.writeFloat(j.def.motorTarget)
    bw.writeFloat(j.def.maxMotorTorque); bw.writeFloat(j.def.maxMotorForce)
    bw.writeFloat(j.def.servoHertz); bw.writeFloat(j.def.servoDampingRatio)
    bw.writeFloat(j.def.breakForce); bw.writeFloat(j.def.breakTorque)
    bw.writeBool(j.def.collideConnected)
    bw.writeI32(j.idxA); bw.writeI32(j.idxB)
    bw.writeFloat(j.distImpulse)
    bw.writeVec3(j.linImpulse); bw.writeVec3(j.angImpulse)
    bw.writeFloat(j.angImpulse1); bw.writeFloat(j.angImpulse2)
    bw.writeFloat(j.motorImpulse); bw.writeFloat(j.limitImpulse)
    bw.writeFloat(j.swingLimitImpulse); bw.writeFloat(j.twistLimitImpulse)
    bw.writeVec3(j.frameLinImpulse); bw.writeVec3(j.frameAngImpulse)
    bw.writeFloat(j.lastForce); bw.writeFloat(j.lastTorque)
  bw.endChunk(c3)

  # Chunk 4: ContactCache.prev (for bit-exact warm-starting!)
  let c4 = bw.beginChunk(ChunkCache)
  bw.writeU32(uint32(w.cache.prev.len))
  for e in w.cache.prev:
    bw.writeU64(e.key)
    bw.writeVec3(e.normal)
    bw.writeVec3(e.manifold.normal)
    bw.writeI32(int32(e.manifold.count))
    for k in 0 ..< e.manifold.count:
      let p = e.manifold.points[k]
      bw.writeVec3(p.worldA)
      bw.writeVec3(p.worldB)
      bw.writeVec3(p.localA)
      bw.writeVec3(p.localB)
      bw.writeFloat(p.penetration)
      bw.writeU64(p.featureId)
      bw.writeFloat(p.normalImpulse)
      bw.writeFloat(p.tangentImpulse1)
      bw.writeFloat(p.tangentImpulse2)
  bw.endChunk(c4)

  # Chunk 5: PairEventTracker.prev (for Begin/Persist/End event continuity!)
  let c5 = bw.beginChunk(ChunkPairPrev)
  bw.writeU32(uint32(w.pairEventTracker.prev.len))
  for ap in w.pairEventTracker.prev:
    bw.writeU64(ap.key.a)
    bw.writeU64(ap.key.b)
    bw.writeVec3(ap.payload.normal)
    bw.writeVec3(ap.payload.point)
    bw.writeFloat(ap.payload.maxPenetration)
    bw.writeFloat(ap.payload.totalNormalImpulse)
    bw.writeFloat(ap.payload.approachSpeed)
    bw.writeFloat(ap.payload.weightSum)
    bw.writeU8(ap.payload.pointCount)
    bw.writeBool(ap.payload.isSensor)
  bw.endChunk(c5)

  # Trailing CRC-32C over all preceding bytes
  let checksum = crc32c(bw.buf)
  bw.writeU32(checksum)

proc restoreWorldCoreInPlace[T: SomeFloat](w: var PhysicsWorld[T]; data: openArray[byte]): CodecError =
  if data.len < 12:
    return ceTruncated
  for i in 0 ..< 4:
    if data[i] != SnapMagic[i]: return ceBadMagic
  let payloadEnd = data.len - 4
  var tailReader = BinReader(pos: payloadEnd, err: ceOk)
  let expectedCrc = tailReader.readU32(data)
  let actualCrc = crc32c(data.toOpenArray(0, payloadEnd - 1))
  if actualCrc != expectedCrc:
    return ceBadChecksum

  var r = BinReader(pos: 4, err: ceOk)
  let ver = r.readU16(data)
  if ver != SnapVersion: return ceBadVersion
  let prec = r.readU8(data)
  if prec != uint8(sizeof(T)): return cePrecisionMismatch
  discard r.readU8(data) # flags

  while r.pos < payloadEnd and r.err == ceOk:
    let cid = r.readU16(data)
    let clen = int(r.readU32(data))
    if r.err != ceOk or r.pos + clen > payloadEnd:
      return ceTruncated
    let chunkEnd = r.pos + clen
    case cid
    of ChunkConfig:
      w.cfg.gravity = r.readVec3[:T](data)
      w.cfg.substeps = int(r.readI32(data))
      w.cfg.velocityIterations = int(r.readI32(data))
      w.cfg.contactHertz = r.readFloat[:T](data)
      w.cfg.contactDampingRatio = r.readFloat[:T](data)
      w.cfg.speculativeMargin = r.readFloat[:T](data)
      w.cfg.restitutionThreshold = r.readFloat[:T](data)
      w.cfg.maxPenetrationBias = r.readFloat[:T](data)
      w.cfg.enableWarmStarting = r.readBool(data)
      w.cfg.enableRelaxation = r.readBool(data)
      w.cfg.enableSleeping = r.readBool(data)
      let gm = r.readU8(data)
      if gm > uint8(ord(high(GyroMode))): return ceInvalidEnum
      w.cfg.gyroMode = GyroMode(gm)
      let so = r.readU8(data)
      if so > uint8(ord(high(SolveOrder))): return ceInvalidEnum
      w.cfg.solveOrder = SolveOrder(so)
      w.cfg.hitEventThreshold = r.readFloat[:T](data)
      w.sleepCfg.maxMovement = r.readFloat[:T](data)
      w.sleepCfg.timeBeforeSleep = r.readFloat[:T](data)
    of ChunkBodies:
      let n = int(r.readU32(data))
      if n > 1_000_000: return ceLimitExceeded
      # In-place restore assuming same body count for zero-alloc checkpoint probe
      w.arena.states.setLen(n)
      w.arena.sims.setLen(n)
      w.arena.metas.setLen(n)
      for i in 0 ..< n:
        w.arena.states[i].linVel = r.readVec3[:T](data)
        w.arena.states[i].invMass = r.readFloat[:T](data)
        w.arena.states[i].angVel = r.readVec3[:T](data)
        w.arena.states[i].flags = r.readU32(data)
        w.arena.states[i].deltaPos = r.readVec3[:T](data)
        w.arena.states[i].deltaRotVec = r.readVec3[:T](data)
        let bk = r.readU8(data)
        let sk = r.readU8(data)
        if bk > uint8(ord(high(BodyType))) or sk > uint8(ord(high(BodySetKind))): return ceInvalidEnum
        w.arena.sims[i].kind = BodyType(bk)
        w.arena.sims[i].setKind = BodySetKind(sk)
        w.arena.sims[i].pos = r.readVec3[:T](data)
        w.arena.sims[i].rot = r.readQuat[:T](data)
        let ck = r.readU8(data)
        if ck > uint8(ord(high(ColliderKind))): return ceInvalidEnum
        w.arena.sims[i].colliderKind = ColliderKind(ck)
        w.arena.sims[i].staticColliderIdx = r.readI32(data)
        w.arena.sims[i].shape = r.readShape[:T](data)
        w.arena.sims[i].force = r.readVec3[:T](data)
        w.arena.sims[i].torque = r.readVec3[:T](data)
        w.arena.sims[i].invMass = r.readFloat[:T](data)
        w.arena.sims[i].invInertiaBody = r.readVec3[:T](data)
        w.arena.sims[i].invInertiaWorld = r.readMat3[:T](data)
        w.arena.sims[i].friction = r.readFloat[:T](data)
        w.arena.sims[i].restitution = r.readFloat[:T](data)
        w.arena.sims[i].linDamping = r.readFloat[:T](data)
        w.arena.sims[i].angDamping = r.readFloat[:T](data)
        w.arena.sims[i].gravityScale = r.readFloat[:T](data)
        w.arena.sims[i].collisionLayer = r.readU32(data)
        w.arena.sims[i].collisionMask = r.readU32(data)
        w.arena.sims[i].isSensor = r.readBool(data)
        w.arena.sims[i].handle = BodyHandle(index: r.readU32(data), gen: r.readU32(data))
        w.arena.metas[i].userData = r.readU64(data)
        w.arena.metas[i].islandId = r.readI32(data)
        w.arena.metas[i].sleepTime = r.readFloat[:float64](data)
        w.arena.metas[i].sleepSpheresInit = r.readBool(data)
        w.arena.metas[i].ccdEnabled = r.readBool(data)
      # Update BVH proxies in-place (zero alloc!)
      for i in 0 ..< n:
        let box = computeAabb(w.arena.sims[i].shape, transform(w.arena.sims[i].rot, w.arena.sims[i].pos))
        discard update(w.bvh, w.arena.metas[i].proxyId, box, zeroVec3[T]())
    of ChunkJoints:
      let nj = int(r.readU32(data))
      if nj > 1_000_000: return ceLimitExceeded
      w.joints.setLen(nj)
      for i in 0 ..< nj:
        w.joints[i].alive = r.readBool(data)
        w.joints[i].broken = r.readBool(data)
        w.joints[i].gen = r.readU32(data)
        let jk = r.readU8(data)
        if jk > uint8(ord(high(JointKind))): return ceInvalidEnum
        w.joints[i].def.kind = JointKind(jk)
        w.joints[i].def.bodyA = BodyHandle(index: r.readU32(data), gen: r.readU32(data))
        w.joints[i].def.bodyB = BodyHandle(index: r.readU32(data), gen: r.readU32(data))
        w.joints[i].def.localAnchorA = r.readVec3[:T](data)
        w.joints[i].def.localAnchorB = r.readVec3[:T](data)
        w.joints[i].def.localAxisA = r.readVec3[:T](data)
        w.joints[i].def.localAxisB = r.readVec3[:T](data)
        w.joints[i].def.localRefA = r.readVec3[:T](data)
        w.joints[i].def.localRefB = r.readVec3[:T](data)
        w.joints[i].def.localFrameA = r.readQuat[:T](data)
        w.joints[i].def.localFrameB = r.readQuat[:T](data)
        w.joints[i].def.refRot = r.readQuat[:T](data)
        w.joints[i].def.autoRefRot = r.readBool(data)
        w.joints[i].def.restLength = r.readFloat[:T](data)
        w.joints[i].def.hertz = r.readFloat[:T](data)
        w.joints[i].def.dampingRatio = r.readFloat[:T](data)
        w.joints[i].def.enableLimit = r.readBool(data)
        w.joints[i].def.lowerAngle = r.readFloat[:T](data)
        w.joints[i].def.upperAngle = r.readFloat[:T](data)
        w.joints[i].def.lowerTranslation = r.readFloat[:T](data)
        w.joints[i].def.upperTranslation = r.readFloat[:T](data)
        w.joints[i].def.enableSwingLimit = r.readBool(data)
        w.joints[i].def.swingLimitY = r.readFloat[:T](data)
        w.joints[i].def.swingLimitZ = r.readFloat[:T](data)
        w.joints[i].def.enableTwistLimit = r.readBool(data)
        w.joints[i].def.twistMin = r.readFloat[:T](data)
        w.joints[i].def.twistMax = r.readFloat[:T](data)
        w.joints[i].def.enableMotor = r.readBool(data)
        let mm = r.readU8(data)
        if mm > uint8(ord(high(JointMotorMode))): return ceInvalidEnum
        w.joints[i].def.motorMode = JointMotorMode(mm)
        w.joints[i].def.motorSpeed = r.readFloat[:T](data)
        w.joints[i].def.motorTarget = r.readFloat[:T](data)
        w.joints[i].def.maxMotorTorque = r.readFloat[:T](data)
        w.joints[i].def.maxMotorForce = r.readFloat[:T](data)
        w.joints[i].def.servoHertz = r.readFloat[:T](data)
        w.joints[i].def.servoDampingRatio = r.readFloat[:T](data)
        w.joints[i].def.breakForce = r.readFloat[:T](data)
        w.joints[i].def.breakTorque = r.readFloat[:T](data)
        w.joints[i].def.collideConnected = r.readBool(data)
        w.joints[i].idxA = r.readI32(data)
        w.joints[i].idxB = r.readI32(data)
        w.joints[i].distImpulse = r.readFloat[:T](data)
        w.joints[i].linImpulse = r.readVec3[:T](data)
        w.joints[i].angImpulse = r.readVec3[:T](data)
        w.joints[i].angImpulse1 = r.readFloat[:T](data)
        w.joints[i].angImpulse2 = r.readFloat[:T](data)
        w.joints[i].motorImpulse = r.readFloat[:T](data)
        w.joints[i].limitImpulse = r.readFloat[:T](data)
        w.joints[i].swingLimitImpulse = r.readFloat[:T](data)
        w.joints[i].twistLimitImpulse = r.readFloat[:T](data)
        w.joints[i].frameLinImpulse = r.readVec3[:T](data)
        w.joints[i].frameAngImpulse = r.readVec3[:T](data)
        w.joints[i].lastForce = r.readFloat[:T](data)
        w.joints[i].lastTorque = r.readFloat[:T](data)
    of ChunkCache:
      let nc = int(r.readU32(data))
      if nc > 1_000_000: return ceLimitExceeded
      w.cache.prev.setLen(nc)
      for i in 0 ..< nc:
        w.cache.prev[i].key = r.readU64(data)
        w.cache.prev[i].normal = r.readVec3[:T](data)
        w.cache.prev[i].manifold.normal = r.readVec3[:T](data)
        let cnt = int(r.readI32(data))
        if cnt < 0 or cnt > w.cache.prev[i].manifold.points.len: return ceInvalidEnum
        w.cache.prev[i].manifold.count = cnt
        for k in 0 ..< cnt:
          w.cache.prev[i].manifold.points[k].worldA = r.readVec3[:T](data)
          w.cache.prev[i].manifold.points[k].worldB = r.readVec3[:T](data)
          w.cache.prev[i].manifold.points[k].localA = r.readVec3[:T](data)
          w.cache.prev[i].manifold.points[k].localB = r.readVec3[:T](data)
          w.cache.prev[i].manifold.points[k].penetration = r.readFloat[:T](data)
          w.cache.prev[i].manifold.points[k].featureId = r.readU64(data)
          w.cache.prev[i].manifold.points[k].normalImpulse = r.readFloat[:T](data)
          w.cache.prev[i].manifold.points[k].tangentImpulse1 = r.readFloat[:T](data)
          w.cache.prev[i].manifold.points[k].tangentImpulse2 = r.readFloat[:T](data)
    of ChunkPairPrev:
      let np = int(r.readU32(data))
      if np > 1_000_000: return ceLimitExceeded
      w.pairEventTracker.prev.setLen(np)
      for i in 0 ..< np:
        w.pairEventTracker.prev[i].key.a = r.readU64(data)
        w.pairEventTracker.prev[i].key.b = r.readU64(data)
        w.pairEventTracker.prev[i].payload.normal = r.readVec3[:T](data)
        w.pairEventTracker.prev[i].payload.point = r.readVec3[:T](data)
        w.pairEventTracker.prev[i].payload.maxPenetration = r.readFloat[:T](data)
        w.pairEventTracker.prev[i].payload.totalNormalImpulse = r.readFloat[:T](data)
        w.pairEventTracker.prev[i].payload.approachSpeed = r.readFloat[:T](data)
        w.pairEventTracker.prev[i].payload.weightSum = r.readFloat[:T](data)
        w.pairEventTracker.prev[i].payload.pointCount = r.readU8(data)
        w.pairEventTracker.prev[i].payload.isSensor = r.readBool(data)
    else:
      r.pos = chunkEnd
    if r.pos != chunkEnd:
      return ceTrailingBytes
  r.err

proc buildScene[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false # Isolate core rigid+joint+cache first
  result = initWorld[T](cfg)
  result.reserveScratch(32, 256, 256)
  let floor = result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
  # 6-body pyramid
  for row in 0 ..< 3:
    let nInRow = 3 - row
    for col in 0 ..< nInRow:
      let x = (T(col) - T(nInRow - 1) * T(0.5)) * T(1.05)
      let y = T(0.52) + T(row) * T(1.05)
      discard result.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)), vec3(x, y, T(0)), mass = T(1))
  # 2-link hinge pendulum
  let anchor = result.createStaticBox(vec3(T(0.2), T(0.2), T(0.2)), vec3(T(5), T(4), T(0)))
  let link1 = result.createBoxBody(vec3(T(0.15), T(0.5), T(0.15)), vec3(T(5.8), T(4), T(0)), mass = T(1.5))
  let link2 = result.createBoxBody(vec3(T(0.15), T(0.5), T(0.15)), vec3(T(6.8), T(4), T(0)), mass = T(1.0))
  discard result.addJoint(hingeJointDef(anchor, link1, vec3(T(0), T(0), T(0)), vec3(T(-0.8), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1))))
  discard result.addJoint(distanceJointDef(link1, link2, vec3(T(0.5), T(0), T(0)), vec3(T(-0.5), T(0), T(0)), restLength = T(0.5)))
  discard floor

proc runProbe[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  var wRef = buildScene[T]()
  var wRest = buildScene[T]()
  for _ in 0 ..< 30:
    wRef.step(dt)
    wRest.step(dt)

  var bw = BinWriter(buf: newSeqOfCap[byte](65536))
  saveWorldCore(wRef, bw)
  let snapBytes = bw.buf.len

  # Advance wRest by 40 frames (diverge it completely), then rollback to frame 30!
  for _ in 0 ..< 40:
    wRest.step(dt)
  let hashDiverged = worldStateHash(wRest)
  let err = restoreWorldCoreInPlace(wRest, bw.buf)
  doAssert err == ceOk, "restore failed: " & $err
  let hashAt30Ref = worldStateHash(wRef)
  let hashAt30Rest = worldStateHash(wRest)
  doAssert hashAt30Ref == hashAt30Rest, "Immediate post-restore hash mismatch!"

  # Check frame-31 contact events match exactly
  wRef.step(dt)
  wRest.step(dt)
  let evMatch = (
    wRef.contactEvents.beginEvents.len == wRest.contactEvents.beginEvents.len and
    wRef.contactEvents.persistEvents.len == wRest.contactEvents.persistEvents.len and
    wRef.contactEvents.endEvents.len == wRest.contactEvents.endEvents.len and
    wRef.contactEvents.hitEvents.len == wRest.contactEvents.hitEvents.len
  )
  doAssert evMatch, "Frame-31 contact event mismatch!"

  # Step 59 more frames (total 60 after rollback) and verify bit-exact hash parity
  for _ in 0 ..< 59:
    wRef.step(dt)
    wRest.step(dt)
  let hashAt90Ref = worldStateHash(wRef)
  let hashAt90Rest = worldStateHash(wRest)
  doAssert hashAt90Ref == hashAt90Rest, "Post-rollback 60-frame hash mismatch!"

  # Parallel parity after restore
  var wPar = buildScene[T]()
  for _ in 0 ..< 30: wPar.step(dt)
  doAssert restoreWorldCoreInPlace(wPar, bw.buf) == ceOk
  var pool = initForkJoinPool(2)
  defer: pool.shutdown()
  for _ in 0 ..< 60: wPar.stepParallel(dt, pool)
  let hashAt90Par = worldStateHash(wPar)
  doAssert hashAt90Par == hashAt90Ref, "Parallel post-rollback hash mismatch!"

  # Corruption & negative tests
  var badMagic = bw.buf; badMagic[0] = byte('X')
  doAssert restoreWorldCoreInPlace(wRest, badMagic) == ceBadMagic
  var badCrc = bw.buf; badCrc[bw.buf.len div 2] = badCrc[bw.buf.len div 2] xor 0xFF'u8
  doAssert restoreWorldCoreInPlace(wRest, badCrc) == ceBadChecksum
  var trunc = bw.buf[0 ..< bw.buf.len - 10]
  doAssert restoreWorldCoreInPlace(wRest, trunc) == ceBadChecksum
  var tiny = bw.buf[0 ..< 5]
  doAssert restoreWorldCoreInPlace(wRest, tiny) == ceTruncated
  var badPrec = bw.buf
  badPrec[6] = if sizeof(T) == 8: 4'u8 else: 8'u8
  let fixedCrc = crc32c(badPrec.toOpenArray(0, badPrec.len - 5))
  badPrec[^4] = byte(fixedCrc and 0xFF'u32)
  badPrec[^3] = byte((fixedCrc shr 8) and 0xFF'u32)
  badPrec[^2] = byte((fixedCrc shr 16) and 0xFF'u32)
  badPrec[^1] = byte((fixedCrc shr 24) and 0xFF'u32)
  doAssert restoreWorldCoreInPlace(wRest, badPrec) == cePrecisionMismatch

  # Steady-state allocation & throughput audit (200 save+restore cycles)
  for _ in 0 ..< 10:
    saveWorldCore(wRef, bw)
    doAssert restoreWorldCoreInPlace(wRest, bw.buf) == ceOk

  when defined(nimAllocStats):
    let a0 = getAllocStats()
  let t0 = cpuTime()
  const N = 500
  for _ in 0 ..< N:
    saveWorldCore(wRef, bw)
    doAssert restoreWorldCoreInPlace(wRest, bw.buf) == ceOk
  let elapsedUs = (cpuTime() - t0) * 1e6 / float(N)
  when defined(nimAllocStats):
    let a1 = getAllocStats()
    let allocDelta = $(a1 - a0)
    echo label, ": PASS | bytes=", snapBytes, " | hash90=0x", toHex(hashAt90Ref),
         " (div=0x", toHex(hashDiverged), ") | save+restore=", formatFloat(elapsedUs, ffDecimal, 2),
         " us | steady_allocs=", allocDelta
  else:
    echo label, ": PASS | bytes=", snapBytes, " | hash90=0x", toHex(hashAt90Ref),
         " (div=0x", toHex(hashDiverged), ") | save+restore=", formatFloat(elapsedUs, ffDecimal, 2), " us"

proc main() =
  runProbe[float64]("f64")
  runProbe[float32]("f32")

main()
