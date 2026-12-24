## Layer 5: 3D Lie-Theoretic XPBD Cosserat Rods parameterized over `T: SomeFloat`.
##
## Thin engine wrapper over Cartograph widget `cg/universal_cosserat_rod3d_nim`
## (`universal-cosserat-rod3d-nim` v1.0.0) with zero shadow duplication.
##
## Provides:
## - `CosseratRod3D[T]` wrapping `CosseratRodCore[T]` + rigid-body pin/weld attachments
## - Ergonomic `Vec3[T]` / `Quat[T]` / `Mat3[T]` constructors and Lie-group overloads
## - Deterministic FNV-1a state hashing via `determinism.nim` (`universal_fp_state_hash_nim`)

import cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib as rod_lib
import ../math/[vec3, mat3, quat]
import ../determinism
import ../dynamics/arena

export rod_lib.RodVec3, rod_lib.RodMat3, rod_lib.RodQuat, rod_lib.RodSolveMode,
       rod_lib.RodPlane, rod_lib.CosseratRodCore,
       rod_lib.rodVec3, rod_lib.zeroRodVec3, rod_lib.rodQuat, rod_lib.identityRodQuat,
       rod_lib.rodMat3Cols, rod_lib.identityRodMat3,
       rod_lib.`+`, rod_lib.`-`, rod_lib.`*`,
       rod_lib.expMapQuat, rod_lib.logMapQuat, rod_lib.boxplus, rod_lib.boxminus,
       rod_lib.rightJacobian, rod_lib.rightJacobianInv, rod_lib.solveSpd3,
       rod_lib.solveImplicitGyroPrecond, rod_lib.closestSegmentSegment,
       rod_lib.closestSegmentBoxLocal, rod_lib.initStraightRodCore,
       rod_lib.initHelicalRodCore, rod_lib.initCircularRingRodCore,
       rod_lib.setNodeFixed, rod_lib.solveRodElement, rod_lib.solveRodPlanes,
       rod_lib.solveRodSelfContacts, rod_lib.predictRodNodes,
       rod_lib.updateRodVelocities, rod_lib.stepRodCoreSubstep

type
  RodAttachKind* = enum
    rakPin
    rakWeld

  RodAttachment*[T: SomeFloat] = object
    kind*: RodAttachKind
    nodeIdx*: int32
    body*: BodyHandle
    localAnchor*: Vec3[T]
    localRotOffset*: Quat[T] ## Target rod orientation relative to body: q_rod = q_body * localRotOffset
    compliance*: T
    collideAttached*: bool

  CosseratRod3D*[T: SomeFloat] = object
    core*: CosseratRodCore[T]
    attachments*: seq[RodAttachment[T]]

# --- Zero-cost conversions between engine math types and widget types ---

func toRodVec3*[T: SomeFloat](v: Vec3[T]): RodVec3[T] {.inline.} =
  RodVec3[T](x: v.x, y: v.y, z: v.z)

func fromRodVec3*[T: SomeFloat](v: RodVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toRodQuat*[T: SomeFloat](q: Quat[T]): RodQuat[T] {.inline.} =
  RodQuat[T](x: q.x, y: q.y, z: q.z, w: q.w)

func fromRodQuat*[T: SomeFloat](q: RodQuat[T]): Quat[T] {.inline.} =
  quat(q.x, q.y, q.z, q.w)

func toRodMat3*[T: SomeFloat](m: Mat3[T]): RodMat3[T] {.inline.} =
  rodMat3Cols(toRodVec3(col(m, 0)), toRodVec3(col(m, 1)), toRodVec3(col(m, 2)))

func fromRodMat3*[T: SomeFloat](m: RodMat3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(fromRodVec3(m.c0), fromRodVec3(m.c1), fromRodVec3(m.c2))

# --- Engine-type Lie group & narrowphase overloads delegating to widget ---

func expMapQuat*[T: SomeFloat](phi: Vec3[T]): Quat[T] {.inline.} =
  fromRodQuat(rod_lib.expMapQuat(toRodVec3(phi)))

func logMapQuat*[T: SomeFloat](q: Quat[T]): Vec3[T] {.inline.} =
  fromRodVec3(rod_lib.logMapQuat(toRodQuat(q)))

func boxplus*[T: SomeFloat](q: Quat[T]; phi: Vec3[T]): Quat[T] {.inline.} =
  fromRodQuat(rod_lib.boxplus(toRodQuat(q), toRodVec3(phi)))

func boxminus*[T: SomeFloat](q2, q1: Quat[T]): Vec3[T] {.inline.} =
  fromRodVec3(rod_lib.boxminus(toRodQuat(q2), toRodQuat(q1)))

func rightJacobian*[T: SomeFloat](theta: Vec3[T]): Mat3[T] {.inline.} =
  fromRodMat3(rod_lib.rightJacobian(toRodVec3(theta)))

func rightJacobianInv*[T: SomeFloat](theta: Vec3[T]): Mat3[T] {.inline.} =
  fromRodMat3(rod_lib.rightJacobianInv(toRodVec3(theta)))

func closestSegmentSegment*[T: SomeFloat](
  p1, q1, p2, q2: Vec3[T]
): tuple[s, t: T, c1, c2: Vec3[T]] {.inline.} =
  let res = rod_lib.closestSegmentSegment(
    toRodVec3(p1), toRodVec3(q1), toRodVec3(p2), toRodVec3(q2)
  )
  (res.s, res.t, fromRodVec3(res.c1), fromRodVec3(res.c2))

func closestSegmentBoxLocal*[T: SomeFloat](
  p0, p1, halfExtents: Vec3[T]
): tuple[s: T, segPt, boxPt: Vec3[T]] {.inline.} =
  let res = rod_lib.closestSegmentBoxLocal(
    toRodVec3(p0), toRodVec3(p1), toRodVec3(halfExtents)
  )
  (res.s, fromRodVec3(res.segPt), fromRodVec3(res.boxPt))

# --- Ergonomic Rod Constructors & Mutators ---

func initStraightRod*[T: SomeFloat](
  nElems: int; length, radius, density, youngsE, poissonNu: T;
  dir: Vec3[T] = default(Vec3[T]);
  origin: Vec3[T] = default(Vec3[T]);
  initRot: Quat[T] = default(Quat[T]);
  iterations: int = 8;
  solveMode: RodSolveMode = rsmBlock3x3;
  friction: T = T(0.4);
  damping: T = T(0);
  selfCollision: bool = false;
  i1Scale: T = T(1);
  i2Scale: T = T(1);
): CosseratRod3D[T] =
  result.core = initStraightRodCore[T](
    nElems, length, radius, density, youngsE, poissonNu,
    dir = toRodVec3(dir),
    origin = toRodVec3(origin),
    initRot = toRodQuat(initRot),
    iterations = iterations,
    solveMode = solveMode,
    friction = friction,
    damping = damping,
    selfCollision = selfCollision,
    i1Scale = i1Scale,
    i2Scale = i2Scale,
  )
  result.attachments = @[]

func initHelicalRod*[T: SomeFloat](
  nElems: int; helixRadius, pitch, turns, rodRadius, density, youngsE, poissonNu: T;
  origin: Vec3[T] = default(Vec3[T]);
  iterations: int = 8;
  solveMode: RodSolveMode = rsmBlock3x3;
  friction: T = T(0.4);
  damping: T = T(0);
  selfCollision: bool = false;
): CosseratRod3D[T] =
  result.core = initHelicalRodCore[T](
    nElems, helixRadius, pitch, turns, rodRadius, density, youngsE, poissonNu,
    origin = toRodVec3(origin),
    iterations = iterations,
    solveMode = solveMode,
    friction = friction,
    damping = damping,
    selfCollision = selfCollision,
  )
  result.attachments = @[]

func initCircularRingRod*[T: SomeFloat](
  nElems: int; ringRadius, rodRadius, density, youngsE, poissonNu: T;
  twistTurns: T = T(0);
  zPerturb: T = T(0);
  origin: Vec3[T] = default(Vec3[T]);
  iterations: int = 8;
  solveMode: RodSolveMode = rsmBlock3x3;
  friction: T = T(0.2);
  damping: T = T(0);
  selfCollision: bool = true;
): CosseratRod3D[T] =
  result.core = initCircularRingRodCore[T](
    nElems, ringRadius, rodRadius, density, youngsE, poissonNu,
    twistTurns = twistTurns,
    zPerturb = zPerturb,
    origin = toRodVec3(origin),
    iterations = iterations,
    solveMode = solveMode,
    friction = friction,
    damping = damping,
    selfCollision = selfCollision,
  )
  result.attachments = @[]

proc addRodPlane*[T: SomeFloat](
  rod: var CosseratRod3D[T]; normal: Vec3[T]; offset: T; friction: T = T(0.4)
) {.inline.} =
  rod.core.planes.add(RodPlane[T](
    normal: rod_lib.normalize(toRodVec3(normal)),
    offset: offset,
    friction: friction,
  ))

proc pinNode*[T: SomeFloat](rod: var CosseratRod3D[T]; nodeIdx: int) {.inline.} =
  ## Fixes node position while leaving cross-section orientation free to rotate.
  setNodeFixed(rod.core, nodeIdx, fixPos = true, fixRot = false)

proc clampNode*[T: SomeFloat](rod: var CosseratRod3D[T]; nodeIdx: int) {.inline.} =
  ## Fixes both node position and cross-section orientation (cantilever clamp).
  setNodeFixed(rod.core, nodeIdx, fixPos = true, fixRot = true)

proc attachPin*[T: SomeFloat](
  rod: var CosseratRod3D[T]; nodeIdx: int32; body: BodyHandle;
  localAnchor: Vec3[T] = default(Vec3[T]);
  compliance: T = T(0);
  collideAttached: bool = false;
) {.inline.} =
  rod.attachments.add(RodAttachment[T](
    kind: rakPin,
    nodeIdx: nodeIdx,
    body: body,
    localAnchor: localAnchor,
    localRotOffset: identityQuat[T](),
    compliance: compliance,
    collideAttached: collideAttached,
  ))

proc attachWeld*[T: SomeFloat](
  rod: var CosseratRod3D[T]; nodeIdx: int32; body: BodyHandle;
  localAnchor: Vec3[T] = default(Vec3[T]);
  localRotOffset: Quat[T] = default(Quat[T]);
  compliance: T = T(0);
  collideAttached: bool = false;
) {.inline.} =
  let hasRot = localRotOffset.w != T(0) or localRotOffset.x != T(0) or
               localRotOffset.y != T(0) or localRotOffset.z != T(0)
  let rotEff = if hasRot: normalize(localRotOffset) else: identityQuat[T]()
  rod.attachments.add(RodAttachment[T](
    kind: rakWeld,
    nodeIdx: nodeIdx,
    body: body,
    localAnchor: localAnchor,
    localRotOffset: rotEff,
    compliance: compliance,
    collideAttached: collideAttached,
  ))

func nodePos*[T: SomeFloat](rod: CosseratRod3D[T]; k: int): Vec3[T] {.inline.} =
  fromRodVec3(rod.core.pos[k])

func nodeRot*[T: SomeFloat](rod: CosseratRod3D[T]; k: int): Quat[T] {.inline.} =
  fromRodQuat(rod.core.rot[k])

func nodeVel*[T: SomeFloat](rod: CosseratRod3D[T]; k: int): Vec3[T] {.inline.} =
  fromRodVec3(rod.core.vel[k])

func nodeAngVel*[T: SomeFloat](rod: CosseratRod3D[T]; k: int): Vec3[T] {.inline.} =
  fromRodVec3(rod.core.angVel[k])

proc setNodeForce*[T: SomeFloat](rod: var CosseratRod3D[T]; k: int; force: Vec3[T]) {.inline.} =
  rod.core.extForce[k] = toRodVec3(force)

proc setNodeTorque*[T: SomeFloat](rod: var CosseratRod3D[T]; k: int; torque: Vec3[T]) {.inline.} =
  rod.core.extTorque[k] = toRodVec3(torque)

func hashCosseratRod*[T: SomeFloat](h: var StateHasher; rod: CosseratRod3D[T]) =
  h.updateUint64(uint64(rod.core.nNodes))
  h.updateUint64(uint64(rod.core.nElems))
  for k in 0 ..< rod.core.nNodes:
    h.update(fromRodVec3(rod.core.pos[k]))
    h.update(fromRodQuat(rod.core.rot[k]))
    h.update(fromRodVec3(rod.core.vel[k]))
    h.update(fromRodVec3(rod.core.angVel[k]))
