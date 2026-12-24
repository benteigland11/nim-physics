## Generational 64-bit Handle Arena & Box2D-v3-Style 3-Tier Hot/Cold Body Storage
## parameterized over `T: SomeFloat`.
##
## Features:
## - 64-bit generational `BodyHandle(index, gen)` with FIFO slot recycling
## - O(1) swap-remove dense backing arrays keeping `states`, `sims`, and `metas` contiguous
## - 3-tier Hot/Warm/Cold split (`BodyState`, `BodySim`, `BodyMeta`)

import ../math/[vec3, mat3, quat, inertia]
import ../collision/[shapes, broadphase]

type
  BodyHandle* = object
    index*: uint32
    gen*: uint32

  BodyType* = enum
    btStatic
    btKinematic
    btDynamic

  BodySetKind* = enum
    bsStatic
    bsAwake
    bsSleeping

  ColliderKind* = enum
    ckConvex
    ckTriMesh
    ckHeightField
    ckCompound

  BodyState*[T: SomeFloat] = object
    ## Hot solver state accessed on every substep and velocity iteration.
    linVel*: Vec3[T]
    invMass*: T
    angVel*: Vec3[T]
    flags*: uint32
    deltaPos*: Vec3[T]
    deltaRotVec*: Vec3[T]

  BodySim*[T: SomeFloat] = object
    ## Warm simulation data accessed once per frame / per contact setup.
    kind*: BodyType
    setKind*: BodySetKind
    pos*: Vec3[T]
    rot*: Quat[T]
    colliderKind*: ColliderKind
    staticColliderIdx*: int32
    shape*: ConvexShape[T]
    force*: Vec3[T]
    torque*: Vec3[T]
    invMass*: T
    invInertiaBody*: Vec3[T]
    invInertiaWorld*: Mat3[T]
    friction*: T
    restitution*: T
    linDamping*: T
    angDamping*: T
    gravityScale*: T
    collisionLayer*: uint32
    collisionMask*: uint32
    isSensor*: bool
    handle*: BodyHandle

  BodyMeta* = object
    ## Cold metadata rarely touched inside the inner solver loop.
    userData*: uint64
    proxyId*: ProxyId
    islandId*: int32
    sleepTime*: float64
    sleepSpheresInit*: bool
    ccdEnabled*: bool

  BodyDef*[T: SomeFloat] = object
    kind*: BodyType
    pos*: Vec3[T]
    rot*: Quat[T]
    linVel*: Vec3[T]
    angVel*: Vec3[T]
    mass*: T
    shape*: ConvexShape[T]
    friction*: T
    restitution*: T
    linDamping*: T
    angDamping*: T
    gravityScale*: T
    userData*: uint64
    ccdEnabled*: bool
    collisionLayer*: uint32 = 0xFFFF_FFFF'u32
    collisionMask*: uint32 = 0xFFFF_FFFF'u32
    isSensor*: bool = false

  SlotEntry = object
    gen: uint32
    denseIdx: int32 ## -1 when free

  BodyArena*[T: SomeFloat] = object
    slots: seq[SlotEntry]
    freeQueue: seq[uint32]
    freeHead: int
    denseToSlot: seq[uint32]
    states*: seq[BodyState[T]]
    sims*: seq[BodySim[T]]
    metas*: seq[BodyMeta]

const
  InvalidBodyHandle* = BodyHandle(index: high(uint32), gen: 0'u32)
  BodyFlagDynamic* = 1'u32
  BodyFlagSleeping* = 2'u32
  BodyFlagKinematic* = 4'u32

func `==`*(a, b: BodyHandle): bool {.inline.} =
  a.index == b.index and a.gen == b.gen

func isValid*(h: BodyHandle): bool {.inline.} =
  h.index != high(uint32) and h.gen != 0'u32

func packBodyHandle*(h: BodyHandle): uint64 {.inline.} =
  ## Packs a generational BodyHandle into a unique 64-bit canonical key.
  (uint64(h.index) shl 32) or uint64(h.gen)

func unpackBodyHandle*(k: uint64): BodyHandle {.inline.} =
  ## Unpacks a 64-bit canonical key back into a generational BodyHandle.
  BodyHandle(index: uint32(k shr 32), gen: uint32(k and 0xFFFF_FFFF'u64))

func layersCollide*(layerA, maskA, layerB, maskB: uint32): bool {.inline.} =
  ## Symmetric 32-bit collision layer/mask filter predicate.
  ((layerA and maskB) != 0'u32) and ((layerB and maskA) != 0'u32)

func defaultBodyDef*[T: SomeFloat](
  shape: ConvexShape[T];
  kind: BodyType = btDynamic;
  pos: Vec3[T] = zeroVec3[T]();
  rot: Quat[T] = identityQuat[T]();
  mass: T = T(1);
): BodyDef[T] {.inline.} =
  BodyDef[T](
    kind: kind,
    pos: pos,
    rot: rot,
    linVel: zeroVec3[T](),
    angVel: zeroVec3[T](),
    mass: mass,
    shape: shape,
    friction: T(0.5),
    restitution: T(0.0),
    linDamping: T(0.0),
    angDamping: T(0.0),
    gravityScale: T(1.0),
    userData: 0'u64,
    ccdEnabled: false,
    collisionLayer: 0xFFFF_FFFF'u32,
    collisionMask: 0xFFFF_FFFF'u32,
    isSensor: false,
  )

func computeBodyInvInertia*[T: SomeFloat](shape: ConvexShape[T]; mass: T): Vec3[T] =
  if mass <= T(0):
    return zeroVec3[T]()
  let mp = primitiveMassProperties(shape, mass)
  let d = mp.principalInertia
  vec3(
    if d.x > T(0): T(1) / d.x else: T(0),
    if d.y > T(0): T(1) / d.y else: T(0),
    if d.z > T(0): T(1) / d.z else: T(0),
  )

func updateWorldInertia*[T: SomeFloat](sim: var BodySim[T]) {.inline.} =
  if sim.kind != btDynamic:
    sim.invInertiaWorld = zeroMat3[T]()
    return
  let rMat = toMat3(sim.rot)
  let d = sim.invInertiaBody
  sim.invInertiaWorld = inertiaWorldInv(diagonalInertia(d.x, d.y, d.z), rMat)

proc setBodyMassProperties*[T: SomeFloat](
  a: var BodyArena[T];
  denseIdx: int;
  mass: T;
  principalInertia: Vec3[T];
) {.inline.} =
  ## Installs explicit mass and principal-axis diagonal inertia on a body (e.g. compound body).
  if a.sims[denseIdx].kind != btDynamic or mass <= T(0):
    a.states[denseIdx].invMass = T(0)
    a.sims[denseIdx].invMass = T(0)
    a.sims[denseIdx].invInertiaBody = zeroVec3[T]()
    a.sims[denseIdx].invInertiaWorld = zeroMat3[T]()
    return
  let invM = T(1) / mass
  a.states[denseIdx].invMass = invM
  a.sims[denseIdx].invMass = invM
  a.sims[denseIdx].invInertiaBody = vec3(
    if principalInertia.x > T(0): T(1) / principalInertia.x else: T(0),
    if principalInertia.y > T(0): T(1) / principalInertia.y else: T(0),
    if principalInertia.z > T(0): T(1) / principalInertia.z else: T(0),
  )
  a.sims[denseIdx].updateWorldInertia()

proc initBodyArena*[T: SomeFloat](initialCap = 64): BodyArena[T] =
  BodyArena[T](
    slots: newSeqOfCap[SlotEntry](initialCap),
    freeQueue: newSeqOfCap[uint32](initialCap),
    freeHead: 0,
    denseToSlot: newSeqOfCap[uint32](initialCap),
    states: newSeqOfCap[BodyState[T]](initialCap),
    sims: newSeqOfCap[BodySim[T]](initialCap),
    metas: newSeqOfCap[BodyMeta](initialCap),
  )

func len*[T: SomeFloat](a: BodyArena[T]): int {.inline.} =
  a.states.len

func isAlive*[T: SomeFloat](a: BodyArena[T]; h: BodyHandle): bool {.inline.} =
  let idx = int(h.index)
  idx >= 0 and idx < a.slots.len and a.slots[idx].gen == h.gen and a.slots[idx].denseIdx >= 0

func denseIndex*[T: SomeFloat](a: BodyArena[T]; h: BodyHandle): int32 {.inline.} =
  if not a.isAlive(h): return -1'i32
  a.slots[int(h.index)].denseIdx

func handleAt*[T: SomeFloat](a: BodyArena[T]; denseIdx: int): BodyHandle {.inline.} =
  a.sims[denseIdx].handle

proc createBody*[T: SomeFloat](a: var BodyArena[T]; def: BodyDef[T]): BodyHandle =
  var slotIdx: uint32
  if a.freeHead < a.freeQueue.len:
    slotIdx = a.freeQueue[a.freeHead]
    inc a.freeHead
    if a.freeHead > 64 and a.freeHead * 2 >= a.freeQueue.len:
      a.freeQueue = a.freeQueue[a.freeHead .. ^1]
      a.freeHead = 0
  else:
    slotIdx = uint32(a.slots.len)
    a.slots.add(SlotEntry(gen: 1'u32, denseIdx: -1'i32))

  let dIdx = int32(a.states.len)
  a.slots[int(slotIdx)].denseIdx = dIdx
  let handle = BodyHandle(index: slotIdx, gen: a.slots[int(slotIdx)].gen)

  let invMass = if def.kind == btDynamic and def.mass > T(0): T(1) / def.mass else: T(0)
  let invIBody = if def.kind == btDynamic: computeBodyInvInertia(def.shape, def.mass) else: zeroVec3[T]()
  let flags =
    case def.kind
    of btDynamic: BodyFlagDynamic
    of btKinematic: BodyFlagKinematic
    of btStatic: 0'u32
  let setKind =
    case def.kind
    of btStatic: bsStatic
    of btKinematic, btDynamic: bsAwake

  a.denseToSlot.add(slotIdx)
  a.states.add(BodyState[T](
    linVel: def.linVel,
    invMass: invMass,
    angVel: def.angVel,
    flags: flags,
    deltaPos: zeroVec3[T](),
    deltaRotVec: zeroVec3[T](),
  ))
  var sim = BodySim[T](
    kind: def.kind,
    setKind: setKind,
    pos: def.pos,
    rot: normalize(def.rot),
    colliderKind: ckConvex,
    staticColliderIdx: -1'i32,
    shape: def.shape,
    force: zeroVec3[T](),
    torque: zeroVec3[T](),
    invMass: invMass,
    invInertiaBody: invIBody,
    invInertiaWorld: zeroMat3[T](),
    friction: def.friction,
    restitution: def.restitution,
    linDamping: def.linDamping,
    angDamping: def.angDamping,
    gravityScale: def.gravityScale,
    collisionLayer: def.collisionLayer,
    collisionMask: def.collisionMask,
    isSensor: def.isSensor,
    handle: handle,
  )
  sim.updateWorldInertia()
  a.sims.add(sim)
  a.metas.add(BodyMeta(
    userData: def.userData,
    proxyId: NullProxy,
    islandId: -1'i32,
    sleepTime: 0.0,
    sleepSpheresInit: false,
    ccdEnabled: def.ccdEnabled,
  ))
  handle

proc destroyBody*[T: SomeFloat](a: var BodyArena[T]; h: BodyHandle): bool =
  if not a.isAlive(h):
    return false
  let slotIdx = int(h.index)
  let dIdx = int(a.slots[slotIdx].denseIdx)
  let lastIdx = a.states.len - 1

  if dIdx != lastIdx:
    let movedSlot = a.denseToSlot[lastIdx]
    a.denseToSlot[dIdx] = movedSlot
    a.states[dIdx] = a.states[lastIdx]
    a.sims[dIdx] = a.sims[lastIdx]
    a.metas[dIdx] = a.metas[lastIdx]
    a.slots[int(movedSlot)].denseIdx = int32(dIdx)

  a.denseToSlot.setLen(lastIdx)
  a.states.setLen(lastIdx)
  a.sims.setLen(lastIdx)
  a.metas.setLen(lastIdx)

  a.slots[slotIdx].denseIdx = -1'i32
  inc a.slots[slotIdx].gen
  if a.slots[slotIdx].gen == 0'u32:
    a.slots[slotIdx].gen = 1'u32
  a.freeQueue.add(uint32(slotIdx))
  true

proc getState*[T: SomeFloat](a: var BodyArena[T]; h: BodyHandle): var BodyState[T] {.inline.} =
  a.states[int(a.slots[int(h.index)].denseIdx)]

proc getSim*[T: SomeFloat](a: var BodyArena[T]; h: BodyHandle): var BodySim[T] {.inline.} =
  a.sims[int(a.slots[int(h.index)].denseIdx)]

proc getMeta*[T: SomeFloat](a: var BodyArena[T]; h: BodyHandle): var BodyMeta {.inline.} =
  a.metas[int(a.slots[int(h.index)].denseIdx)]

proc setAwake*[T: SomeFloat](a: var BodyArena[T]; denseIdx: int) {.inline.} =
  if a.sims[denseIdx].kind == btStatic:
    return
  a.sims[denseIdx].setKind = bsAwake
  a.states[denseIdx].flags = a.states[denseIdx].flags and (not BodyFlagSleeping)
  a.metas[denseIdx].sleepTime = 0.0
  a.metas[denseIdx].sleepSpheresInit = false

proc setSleeping*[T: SomeFloat](a: var BodyArena[T]; denseIdx: int) {.inline.} =
  if a.sims[denseIdx].kind != btDynamic:
    return
  a.sims[denseIdx].setKind = bsSleeping
  a.states[denseIdx].flags = a.states[denseIdx].flags or BodyFlagSleeping
  a.states[denseIdx].linVel = zeroVec3[T]()
  a.states[denseIdx].angVel = zeroVec3[T]()
  a.sims[denseIdx].force = zeroVec3[T]()
  a.sims[denseIdx].torque = zeroVec3[T]()

func isSleeping*[T: SomeFloat](a: BodyArena[T]; denseIdx: int): bool {.inline.} =
  (a.states[denseIdx].flags and BodyFlagSleeping) != 0'u32
