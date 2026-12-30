## Build Slice 76 (Note 303): hydroelastic (pressure-field) contact types and pure pair helpers.
## The world procedures (materials API, patch generation, soft rows) are in world_hydroelastic.nim.

import std/options
import ../math/[vec3, mat3, quat]
export options
import ../collision/[shapes, manifold]
import ./arena

type
  HydroSavedPose*[T: SomeFloat] = object
    pos*: Vec3[T]
    rot*: Quat[T]
    invInertiaWorld*: Mat3[T]

  HydroMaterial*[T: SomeFloat] = object
    ## Opt-in per body. modulus: hydroelastic modulus E (Pa, > 0). dissipation: Hunt-Crossley d (s/m,
    ## >= 0). friction: Coulomb mu. rigid: rigid hydroelastic geometry (no field). resolution: rings.
    modulus*: T
    dissipation*: T
    friction*: T
    rigid*: bool
    resolution*: int

  HydroSlot*[T: SomeFloat] = object
    handle*: BodyHandle
    active*: bool
    material*: HydroMaterial[T]

  HydroPairMode* = enum
    hpNone          ## No compliant body: plain rigid contact
    hpFallback      ## Hydroelastic body in an unsupported pair: rigid point contact (counted)
    hpSphereSphere  ## Compliant sphere vs compliant sphere
    hpSphereBox     ## Compliant sphere vs rigid box face (static plane or box)
    hpBoxBox        ## Compliant box vs rigid box face

  HydroRow*[T: SomeFloat] = object
    rA*, rB*: Vec3[T]
    sep0*: T          ## -phi = -p / g
    mSoft*: T         ## 1 / (J M^-1 J^T + gamma)
    gamma*, beta*: T  ## Catto 2011 soft-constraint coefficients for the substep h
    impulse*: T

  HydroPatchRows*[T: SomeFloat] = object
    bodyA*, bodyB*: int32  ## Dense indices; normal points A -> B (rigid/first -> compliant/second)
    normal*, t1*, t2*: Vec3[T]
    rowStart*, rowCount*: int32
    mu*: T
    rA*, rB*: Vec3[T]      ## Friction lever arms at the patch centroid
    k11*, k12*, k22*: T
    tImpulse1*, tImpulse2*: T
    normalSum*: T

  PatchInfo*[T: SomeFloat] = object
    ## Public per-step contact event of one pressure-field patch.
    bodyA*, bodyB*: BodyHandle
    normal*: Vec3[T]       ## A -> B
    force*: Vec3[T]        ## Total contact force on B (normal + friction), last substep impulse / h
    normalForce*: T
    centroid*: Vec3[T]
    area*: T
    maxPressure*: T
    depth*: T
    pointCount*: int32
    saturated*: bool

  HydroStats* = object
    patches*, rows*, fallbacks*, saturations*: int  ## Last step
    totalFallbacks*, totalSaturations*: int64

  HydroSystem*[T: SomeFloat] = object
    slots*: seq[HydroSlot[T]]  ## Indexed by BodyHandle.index (generation checked)
    count*: int                ## Active materials
    rows*: seq[HydroRow[T]]
    patches*: seq[HydroPatchRows[T]]
    infos*: seq[PatchInfo[T]]
    stats*: HydroStats
    savedPoses*: seq[HydroSavedPose[T]]
    savedPatches*: seq[HydroPatchRows[T]]

func hydroSlotOf*[T: SomeFloat](sys: HydroSystem[T]; sim: BodySim[T]): int {.inline.} =
  let idx = int(sim.handle.index)
  if idx < sys.slots.len and sys.slots[idx].active and sys.slots[idx].handle == sim.handle: idx else: -1

func isCompliantSlot[T: SomeFloat](sys: HydroSystem[T]; s: int): bool {.inline.} =
  s >= 0 and not sys.slots[s].material.rigid

func hydroPairMode*[T: SomeFloat](sys: HydroSystem[T]; arena: BodyArena[T]; ia, ib: int32): HydroPairMode =
  if sys.count == 0: return hpNone
  let sa = sys.hydroSlotOf(arena.sims[ia])
  let sb = sys.hydroSlotOf(arena.sims[ib])
  if sa < 0 and sb < 0: return hpNone
  if arena.sims[ia].isSensor or arena.sims[ib].isSensor: return hpNone
  let ca = sys.isCompliantSlot(sa)
  let cb = sys.isCompliantSlot(sb)
  if not ca and not cb: return hpNone
  if arena.sims[ia].colliderKind != ckConvex or arena.sims[ib].colliderKind != ckConvex: return hpFallback
  let ka = arena.sims[ia].shape.kind
  let kb = arena.sims[ib].shape.kind
  if ca and cb:
    return (if ka == skSphere and kb == skSphere: hpSphereSphere else: hpFallback)
  let kc = (if ca: ka else: kb)
  let kr = (if ca: kb else: ka)
  if kr != skBox: return hpFallback
  if kc == skSphere: hpSphereBox
  elif kc == skBox: hpBoxBox
  else: hpFallback

func fieldDepthOf[T: SomeFloat](shape: ConvexShape[T]): T {.inline.} =
  case shape.kind
  of skSphere: shape.radius
  of skBox: min(shape.halfExtents.x, min(shape.halfExtents.y, shape.halfExtents.z))
  else: T(0)

func hydroFieldDepth*[T: SomeFloat](sys: HydroSystem[T]; arena: BodyArena[T]; ia, ib: int32): T =
  ## Field depth for the saturation rule: compliant body's field depth (sphere r, box h_m); the sum for
  ## two compliant bodies.
  let sa = sys.hydroSlotOf(arena.sims[ia])
  let sb = sys.hydroSlotOf(arena.sims[ib])
  if sys.isCompliantSlot(sa): result += fieldDepthOf(arena.sims[ia].shape)
  if sys.isCompliantSlot(sb): result += fieldDepthOf(arena.sims[ib].shape)

func hydroFilterManifold*[T: SomeFloat](sys: HydroSystem[T]; arena: BodyArena[T]; ia, ib: int32;
                                        m: ContactManifold[T]; outM: var ContactManifold[T]): int =
  ## Rigid row kept for a supported hydroelastic pair (Note 304): one row at the deepest manifold point
  ## whose surface is shifted 0.5 x field depth into the overlap (OQ-S76-6 saturation backstop). It is a
  ## speculative row (sep0 > 0, zero impulse) until the predicted penetration reaches 0.5 x field depth, so
  ## the compliant rows carry the load (first touch via speculative compliant margin points, see
  ## world_hydroelastic.nim) and fast or soft impacts cannot tunnel past the field in one step.
  if m.count == 0: return 0
  var deepest = 0
  for i in 1 ..< m.count:
    if m.points[i].penetration > m.points[deepest].penetration: deepest = i
  outM = m
  outM.count = 1
  outM.points[0] = m.points[deepest]
  outM.points[0].penetration = m.points[deepest].penetration - T(0.5) * sys.hydroFieldDepth(arena, ia, ib)
  outM.points[0].normalImpulse = T(0)
  outM.points[0].tangentImpulse1 = T(0)
  outM.points[0].tangentImpulse2 = T(0)
  1
