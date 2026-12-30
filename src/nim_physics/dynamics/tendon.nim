## Public types, constructors, validation and storage for 3D tendons,
## pulleys, winches and muscles (Slice 74). World procedures are in world_tendon.nim.

import std/math
import ../math/[vec3, quat]
import ./arena
import ./joints
import ../numerical_validation
from cg/universal_tendon3d_nim/src/tendon3d_lib as cgTendon import nil
from cg/universal_finite_check_nim/src/finite_check_lib as cgFinite import nil

type
  TendonHandle* = object
    index*, gen*: uint32

  TendonError* = object of ValueError

  TendonSite*[T: SomeFloat] = object
    body*: BodyHandle
    fixedToWorld*: bool
    local*: Vec3[T]

  TendonElementKind* = enum
    teSite, teSphere, teCylinder

  TendonElement*[T: SomeFloat] = object
    kind*: TendonElementKind
    site*: TendonSite[T]
    body*: BodyHandle
    obstacleFixed*: bool
    localCenter*, localAxis*: Vec3[T]
    radius*: T
    hasSide*: bool
    side*: TendonSite[T]

  TendonBranch*[T: SomeFloat] = object
    elements*: seq[TendonElement[T]]
    weight*: T

  TendonJointTerm*[T: SomeFloat] = object
    joint*: JointHandle
    coef*: T

  TendonLaw* = enum
    tlElastic, tlHard, tlBilateralElastic

  TendonDrive* = enum
    tdNone, tdWinch, tdMuscle

  TendonWinchMode* = enum
    twRate, twTarget

  TendonDef*[T: SomeFloat] = object
    branches*: seq[TendonBranch[T]]
    jointTerms*: seq[TendonJointTerm[T]]
    offset*: T
    law*: TendonLaw
    restLength*, stiffness*, damping*: T
    enableHardLimit*: bool
    maxLength*: T
    drive*: TendonDrive
    winchMaxForce*, winchMaxRate*, minRestLength*, maxRestLength*: T
    muscleMaxForce*, optimalLength*, tendonSlackLength*, maxShorteningVel*: T
    eccentricRatio*, activationTime*, deactivationTime*, initialActivation*: T
    breakForce*: T

  TendonWrapInfo*[T: SomeFloat] = object
    branch*, element*: int
    wrapped*, fallback*, oppositeSide*: bool
    arcAngle*: T

  TendonJacobianEntry*[T: SomeFloat] = object
    body*: BodyHandle
    linear*, angular*: Vec3[T]

  TendonInfo*[T: SomeFloat] = object
    valid*, geometryValid*: bool
    length*, lengthRate*, restLength*, maxLength*: T
    elasticTension*, hardTension*, muscleTension*, tension*, meanTension*: T
    elasticImpulse*, hardImpulse*, muscleImpulse*: T
    activation*, excitation*: T
    winchMode*: TendonWinchMode
    winchRate*, winchTarget*: T
    winchStalled*, slack*, broken*, sleeping*: bool
    elasticEnergy*, winchWork*, muscleWork*: T
    wraps*: seq[TendonWrapInfo[T]]
    routeSwitches*: uint32

  TendonBreakEvent*[T: SomeFloat] = object
    tendon*: TendonHandle
    substep*: int
    tension*: T

const
  InvalidTendonHandle* = TendonHandle(index: high(uint32), gen: 0'u32)
  MaxTendonSlots* = 65536
  MaxTendonElements* = 128

type
  TendonHingeHistory*[T: SomeFloat] = object
    previous*, unwrapped*: T

  TendonRecord*[T: SomeFloat] = object
    alive*: bool
    gen*: uint32
    def*: TendonDef[T]
    participants*: seq[BodyHandle]
    hinges*: seq[TendonHingeHistory[T]]
    wraps*: seq[cgTendon.WrapHistory[T]]
    impulses*: array[3, T]
    reportedImpulses*: array[3, T]
    previousH*: T
    hasPreviousH*: bool
    winchMode*: TendonWinchMode
    winchRate*, winchTarget*: T
    winchStalled*: bool
    activation*, excitation*: T
    broken*: bool
    winchWork*, muscleWork*: T
    tensions*: array[3, T]
    meanTension*: T
    frameImpulse*: T
    routeSwitches*: uint32
    sleeping*: bool
    pendingBreak*: bool
    breakEvent*: TendonBreakEvent[T]
    # Derived per-substep caches; never serialized.
    cacheValid*: bool
    skip*: bool
    prepared*: bool
    wrenches*: seq[cgTendon.Wrench[T]]
    response*: seq[Vec3[T]] ## Frozen inverse inertia applied to angular gradients.
    linearResponse*: seq[T]
    length*, inverseMass*, constraint*: T
    oldLimit*, newLimit*: T
    winchDelta*: T
    muscle*: cgTendon.MuscleLinearization[T]
    fault*: NumericalDiagnostic
    island*: int32

  TendonSystem*[T: SomeFloat] = object
    slots*: seq[TendonRecord[T]]
    liveCount*, intactCount*: int
    broken*: seq[TendonHandle]
    events*: seq[TendonBreakEvent[T]]
    nonDynamic*: seq[int32]
    eventCapacity*, brokenCapacity*, nonDynamicCapacity*: int
    edgeCapacity*, baseEdgeCapacity*: int
    currentH*: T

func `==`*(a, b: TendonHandle): bool = a.index == b.index and a.gen == b.gen

func tendonSite*[T: SomeFloat](body: BodyHandle; local: Vec3[T]): TendonSite[T] =
  TendonSite[T](body: body, fixedToWorld: false, local: local)

func tendonWorldSite*[T: SomeFloat](position: Vec3[T]): TendonSite[T] =
  TendonSite[T](body: InvalidBodyHandle, fixedToWorld: true, local: position)

func tendonPoint*[T: SomeFloat](site: TendonSite[T]): TendonElement[T] =
  TendonElement[T](kind: teSite, site: site)

func tendonSphere*[T: SomeFloat](body: BodyHandle; center: Vec3[T]; radius: T): TendonElement[T] =
  TendonElement[T](kind: teSphere, body: body, localCenter: center, radius: radius)

func tendonCylinder*[T: SomeFloat](body: BodyHandle; center, axis: Vec3[T]; radius: T): TendonElement[T] =
  TendonElement[T](kind: teCylinder, body: body, localCenter: center, localAxis: axis, radius: radius)

func tendonWorldSphere*[T: SomeFloat](center: Vec3[T]; radius: T): TendonElement[T] =
  TendonElement[T](kind: teSphere, body: InvalidBodyHandle, obstacleFixed: true, localCenter: center, radius: radius)

func tendonWorldCylinder*[T: SomeFloat](center, axis: Vec3[T]; radius: T): TendonElement[T] =
  TendonElement[T](kind: teCylinder, body: InvalidBodyHandle, obstacleFixed: true,
    localCenter: center, localAxis: axis, radius: radius)

func withTendonSide*[T: SomeFloat](obstacle: TendonElement[T]; side: TendonSite[T]): TendonElement[T] =
  result = obstacle
  result.hasSide = true
  result.side = side

func tendonBranch*[T: SomeFloat](elements: openArray[TendonElement[T]]; weight: T = T(1)): TendonBranch[T] =
  result.elements = @elements
  result.weight = weight

func tendonJointTerm*(joint: JointHandle; coef: float64): TendonJointTerm[float64] =
  TendonJointTerm[float64](joint: joint, coef: coef)

func defaultTendonDef*[T: SomeFloat](): TendonDef[T] =
  TendonDef[T](
    law: tlElastic, restLength: T(1), stiffness: T(100), damping: T(0),
    enableHardLimit: false, maxLength: T(1), drive: tdNone,
    winchMaxForce: T(0), winchMaxRate: T(1), minRestLength: T(0), maxRestLength: T(1000),
    muscleMaxForce: T(100), optimalLength: T(1), tendonSlackLength: T(0),
    maxShorteningVel: T(2), eccentricRatio: T(1.4), activationTime: T(0.01),
    deactivationTime: T(0.04), initialActivation: T(0), breakForce: T(0), offset: T(0))

func tendonArr*[T: SomeFloat](v: Vec3[T]): array[3, T] {.inline.} = [v.x, v.y, v.z]
func tendonVec*[T: SomeFloat](v: array[3, T]): Vec3[T] {.inline.} = vec3(v[0], v[1], v[2])

func tendonFinite*[T: SomeFloat](x: T): bool {.inline.} = cgFinite.isFiniteBits(x)
func tendonFinite*[T: SomeFloat](v: Vec3[T]): bool {.inline.} = cgFinite.allFinite3(v.x, v.y, v.z)
func tendonRange*[T: SomeFloat](x: T; lo, hi: float): bool {.inline.} =
  cgFinite.isFiniteBits(x) and x >= T(lo) and x <= T(hi)
func tendonBounded*[T: SomeFloat](x: T): bool {.inline.} = tendonRange(x, -1e6, 1e6)
func tendonBounded*[T: SomeFloat](v: Vec3[T]): bool {.inline.} =
  tendonBounded(v.x) and tendonBounded(v.y) and tendonBounded(v.z)

func copyTendonDef*[T: SomeFloat](d: TendonDef[T]): TendonDef[T] =
  result = d
  result.branches = newSeq[TendonBranch[T]](d.branches.len)
  for i in 0 ..< d.branches.len:
    result.branches[i].weight = d.branches[i].weight
    result.branches[i].elements = newSeq[TendonElement[T]](d.branches[i].elements.len)
    for j in 0 ..< d.branches[i].elements.len:
      result.branches[i].elements[j] = d.branches[i].elements[j]
  result.jointTerms = newSeq[TendonJointTerm[T]](d.jointTerms.len)
  for i in 0 ..< d.jointTerms.len:
    result.jointTerms[i] = d.jointTerms[i]

func normalizeTendonDef*[T: SomeFloat](d: var TendonDef[T]) =
  for b in 0 ..< d.branches.len:
    for i in 0 ..< d.branches[b].elements.len:
      template e: untyped = d.branches[b].elements[i]
      if e.kind == teSite:
        if e.site.fixedToWorld:
          e.site.body = InvalidBodyHandle
      else:
        if e.obstacleFixed:
          e.body = InvalidBodyHandle
        if e.kind == teCylinder:
          e.localAxis = normalize(e.localAxis)
        if e.hasSide and e.side.fixedToWorld:
          e.side.body = InvalidBodyHandle

func tendonRestValid*[T: SomeFloat](d: TendonDef[T]; value: T): bool =
  if not tendonBounded(value): return false
  if d.branches.len > 0 and value < T(0): return false
  if d.drive == tdWinch and (value < d.minRestLength or value > d.maxRestLength): return false
  true

func tendonDefinitionError*[T: SomeFloat](d: TendonDef[T]): string =
  ## Returns an empty string when the definition itself is valid.
  ## World references and endpoint geometry are checked separately.
  let spatial = d.branches.len > 0
  let fixed = d.jointTerms.len > 0
  if spatial == fixed:
    return "exactly one of branches and jointTerms must be nonempty"
  if d.law notin {tlElastic, tlHard, tlBilateralElastic}: return "invalid tendon law"
  if d.drive notin {tdNone, tdWinch, tdMuscle}: return "invalid tendon drive"

  let scalars = [d.offset, d.restLength, d.stiffness, d.damping, d.maxLength,
    d.winchMaxForce, d.winchMaxRate, d.minRestLength, d.maxRestLength,
    d.muscleMaxForce, d.optimalLength, d.tendonSlackLength, d.maxShorteningVel,
    d.eccentricRatio, d.activationTime, d.deactivationTime, d.initialActivation, d.breakForce]
  for x in scalars:
    if not tendonFinite(x): return "non-finite tendon parameter"

  if not tendonBounded(d.offset) or not tendonRestValid(d, d.restLength) or
      not tendonBounded(d.maxLength) or not tendonBounded(d.tendonSlackLength):
    return "tendon length or offset out of range"

  if spatial:
    if d.branches.len > 8: return "too many tendon branches"
    if d.offset != T(0): return "spatial tendon offset must be zero"
    var total = 0
    for b in 0 ..< d.branches.len:
      let n = d.branches[b].elements.len
      if n < 2 or n > 32: return "tendon branch must contain 2 to 32 elements"
      total += n
      if total > MaxTendonElements: return "too many tendon elements"
      if not tendonRange(d.branches[b].weight, 1e-4, 1e4): return "invalid tendon branch weight"
      for i in 0 ..< n:
        template e: untyped = d.branches[b].elements[i]
        case e.kind
        of teSite:
          if not tendonBounded(e.site.local): return "invalid tendon site coordinate"
        of teSphere, teCylinder:
          if i == 0 or i == n - 1: return "tendon branch must start and end with a site"
          if d.branches[b].elements[i - 1].kind != teSite:
            return "adjacent tendon obstacles are not supported"
          if not tendonBounded(e.localCenter): return "invalid tendon obstacle center"
          if not tendonRange(e.radius, 1e-4, 1e6): return "invalid tendon obstacle radius"
          if e.kind == teCylinder:
            if not tendonFinite(e.localAxis): return "invalid cylinder axis"
            # Use double precision to avoid overflow from arbitrary finite inputs.
            let ax = float64(e.localAxis.x)
            let ay = float64(e.localAxis.y)
            let az = float64(e.localAxis.z)
            let al = sqrt(ax * ax + ay * ay + az * az)
            let minAxis = float64(T(1e-6))
            if al < minAxis * (1.0 - 1e-7) or al > 1e6 * (1.0 + 1e-7):
              return "invalid cylinder axis length"
          if e.hasSide and not tendonBounded(e.side.local):
            return "invalid tendon side coordinate"
  else:
    if d.jointTerms.len > 16: return "too many tendon joint terms"
    var nonzero = false
    for i in 0 ..< d.jointTerms.len:
      let c = d.jointTerms[i].coef
      if not tendonRange(c, -1e4, 1e4): return "invalid tendon joint coefficient"
      if c != T(0): nonzero = true
      for j in 0 ..< i:
        if d.jointTerms[j].joint == d.jointTerms[i].joint:
          return "duplicate tendon joint"
    if not nonzero: return "fixed tendon needs a nonzero coefficient"

  case d.law
  of tlElastic, tlBilateralElastic:
    if not tendonRange(d.stiffness, 0, 1e9) or not tendonRange(d.damping, 0, 1e9):
      return "invalid tendon stiffness or damping"
    if d.law == tlBilateralElastic:
      if not fixed: return "bilateral elastic tendon must be fixed"
      if d.enableHardLimit: return "bilateral tendon cannot have a hard limit"
    if d.enableHardLimit and d.maxLength < d.restLength:
      return "tendon maximum length is below rest length"
  of tlHard:
    if d.stiffness != T(0) or d.damping != T(0) or d.enableHardLimit:
      return "hard tendon requires zero stiffness and damping and no optional limit"

  if d.drive == tdWinch:
    if not tendonRange(d.winchMaxForce, 0, 1e9) or not tendonRange(d.winchMaxRate, 1e-6, 1e4):
      return "invalid winch force or rate"
    if not tendonBounded(d.minRestLength) or not tendonBounded(d.maxRestLength) or
        d.minRestLength > d.restLength or d.restLength > d.maxRestLength:
      return "invalid winch bounds"
    if spatial and d.minRestLength < T(0): return "spatial winch minimum must be nonnegative"
  elif d.drive == tdMuscle:
    if not tendonRange(d.muscleMaxForce, 0, 1e9) or
        not tendonRange(d.optimalLength, 1e-4, 1e6) or
        not tendonRange(d.maxShorteningVel, 1e-4, 1e6) or
        not tendonRange(d.eccentricRatio, 1, 3) or
        not tendonRange(d.activationTime, 1e-4, 1e4) or
        not tendonRange(d.deactivationTime, 1e-4, 1e4) or
        not tendonRange(d.initialActivation, 0, 1):
      return "invalid muscle parameters"
  if not tendonRange(d.breakForce, 0, 1e9): return "invalid tendon break force"
  ""

func tendonReferencesBody*[T: SomeFloat](r: TendonRecord[T]; h: BodyHandle): bool =
  for p in r.participants:
    if p.index == h.index and p.gen == h.gen: return true
  false

func tendonReferencesJoint*[T: SomeFloat](r: TendonRecord[T]; h: JointHandle): bool =
  for j in r.def.jointTerms:
    if j.joint == h: return true
  false

proc shiftTendonAttachments*[T: SomeFloat](s: var TendonSystem[T]; body: BodyHandle; dc: Vec3[T]) =
  ## Re-reference local attachments after a center-of-mass change.
  for ti in 0 ..< s.slots.len:
    template r: untyped = s.slots[ti]
    if not r.alive: continue
    if not r.tendonReferencesBody(body): continue
    for b in 0 ..< r.def.branches.len:
      for i in 0 ..< r.def.branches[b].elements.len:
        template e: untyped = r.def.branches[b].elements[i]
        if e.kind == teSite:
          if not e.site.fixedToWorld and e.site.body == body:
            e.site.local = e.site.local - dc
        else:
          if not e.obstacleFixed and e.body == body:
            e.localCenter = e.localCenter - dc
          if e.hasSide and not e.side.fixedToWorld and e.side.body == body:
            e.side.local = e.side.local - dc
    r.cacheValid = false

proc allocateTendonCaches*[T: SomeFloat](r: var TendonRecord[T]; joints: openArray[JointState[T]]) =
  var total = 0
  for b in r.def.branches:
    total += b.elements.len
  let capacity = max(2 * r.def.jointTerms.len, total)
  r.participants = newSeqOfCap[BodyHandle](capacity)
  proc addParticipant(list: var seq[BodyHandle]; h: BodyHandle) =
    for p in list:
      if p.index == h.index and p.gen == h.gen: return
    list.add(h)
  for b in r.def.branches:
    for e in b.elements:
      if e.kind == teSite:
        if not e.site.fixedToWorld: addParticipant(r.participants, e.site.body)
      else:
        if not e.obstacleFixed: addParticipant(r.participants, e.body)
        if e.hasSide and not e.side.fixedToWorld: addParticipant(r.participants, e.side.body)
  for j in r.def.jointTerms:
    let ji = int(j.joint.index)
    if ji < joints.len:
      addParticipant(r.participants, joints[ji].def.bodyA)
      addParticipant(r.participants, joints[ji].def.bodyB)
  if r.hinges.len != r.def.jointTerms.len:
    r.hinges.setLen(r.def.jointTerms.len)
  if r.wraps.len != total:
    r.wraps.setLen(total)
  r.wrenches = newSeqOfCap[cgTendon.Wrench[T]](capacity)
  r.response = newSeqOfCap[Vec3[T]](capacity)
  r.response.setLen(capacity)
  r.linearResponse = newSeqOfCap[T](capacity)
  r.linearResponse.setLen(capacity)
  r.cacheValid = false
  r.island = -1

func wrapTendonAngle*[T: SomeFloat](x: T): T {.inline.} =
  ## Wrap an angle difference into (-pi, pi].
  result = x
  if result > T(PI):
    result -= T(2) * T(PI)
    while result > T(PI): result -= T(2) * T(PI)
  elif result <= -T(PI):
    result += T(2) * T(PI)
    while result <= -T(PI): result += T(2) * T(PI)

func tendonHingeAngle*[T: SomeFloat](j: JointDef[T]; qa, qb: Quat[T]): tuple[angle: T, axis: Vec3[T]] =
  let axis = normalize(rotate(qa, j.localAxisA))
  let refA = normalize(rotate(qa, j.localRefA))
  let refB = normalize(rotate(qb, j.localRefB))
  var angle = arctan2(dot(cross(refA, refB), axis), dot(refA, refB))
  if angle <= -T(PI): angle = T(PI)
  (angle, axis)

func tendonPrismaticAxis*[T: SomeFloat](j: JointDef[T]; qa: Quat[T]): Vec3[T] =
  normalize(rotate(qa * j.localFrameA, vec3(T(1), T(0), T(0))))

from cg/universal_onb3d_nim/src/onb3d_lib as tdOnb import nil

type
  TdBasis*[T: SomeFloat] = object
    rot*: Quat[T]

func defaultPlaneDirection*[T: SomeFloat](p: TdBasis[T]; e1: cgTendon.PathVec[T]): cgTendon.PathVec[T] =
  let local = rotate(conj(p.rot), vec3(e1[0], e1[1], e1[2]))
  let basis = tdOnb.duffOnb(tdOnb.onbVec3(local.x, local.y, local.z))
  let world = rotate(p.rot, vec3(basis.t1.x, basis.t1.y, basis.t1.z))
  [world.x, world.y, world.z]
