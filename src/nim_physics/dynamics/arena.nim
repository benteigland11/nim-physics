## Generational 64-bit Handle Arena & Box2D-v3-Style 3-Tier Hot/Cold Body Storage
## parameterized over `T: SomeFloat`.
##
## Features:
## - 64-bit generational `BodyHandle(index, gen)` with FIFO slot recycling
## - O(1) swap-remove dense backing arrays keeping `states`, `sims`, and `metas` contiguous
## - 3-tier Hot/Warm/Cold split (`BodyState`, `BodySim`, `BodyMeta`)

import ../math/[vec3, mat3, quat, inertia]
import ../collision/[shapes, broadphase]
from cg/universal_gen_arena_nim/src/gen_arena_lib as cgArena import nil

type
  BodyHandle* = cgArena.GenHandle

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

  BodyArena*[T: SomeFloat] = object
    table*: cgArena.GenSlotTable
    states*: seq[BodyState[T]]
    sims*: seq[BodySim[T]]
    metas*: seq[BodyMeta]

const
  InvalidBodyHandle* = cgArena.InvalidGenHandle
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
    table: cgArena.initGenSlotTable(initialCap),
    states: newSeqOfCap[BodyState[T]](initialCap),
    sims: newSeqOfCap[BodySim[T]](initialCap),
    metas: newSeqOfCap[BodyMeta](initialCap),
  )

func len*[T: SomeFloat](a: BodyArena[T]): int {.inline.} =
  cgArena.len(a.table)

func isAlive*[T: SomeFloat](a: BodyArena[T]; h: BodyHandle): bool {.inline.} =
  cgArena.isAlive(a.table, h)

func denseIndex*[T: SomeFloat](a: BodyArena[T]; h: BodyHandle): int32 {.inline.} =
  cgArena.denseIndex(a.table, h)

func handleAt*[T: SomeFloat](a: BodyArena[T]; denseIdx: int): BodyHandle {.inline.} =
  cgArena.handleAt(a.table, denseIdx)

proc createBody*[T: SomeFloat](a: var BodyArena[T]; def: BodyDef[T]): BodyHandle =
  let (handle, _) = cgArena.allocSlot(a.table)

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
  let (ok, dIdx, lastIdx) = cgArena.freeSlot(a.table, h)
  if not ok:
    return false

  if dIdx != lastIdx:
    a.states[dIdx] = a.states[lastIdx]
    a.sims[dIdx] = a.sims[lastIdx]
    a.metas[dIdx] = a.metas[lastIdx]

  a.states.setLen(lastIdx)
  a.sims.setLen(lastIdx)
  a.metas.setLen(lastIdx)
  true

proc getState*[T: SomeFloat](a: var BodyArena[T]; h: BodyHandle): var BodyState[T] {.inline.} =
  a.states[int(cgArena.denseIndex(a.table, h))]

proc getSim*[T: SomeFloat](a: var BodyArena[T]; h: BodyHandle): var BodySim[T] {.inline.} =
  a.sims[int(cgArena.denseIndex(a.table, h))]

proc getMeta*[T: SomeFloat](a: var BodyArena[T]; h: BodyHandle): var BodyMeta {.inline.} =
  a.metas[int(cgArena.denseIndex(a.table, h))]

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
