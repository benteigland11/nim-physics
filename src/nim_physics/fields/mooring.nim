## Thin engine adapter for 3D dynamic mooring lines & subsea cable dynamics.
##
## Live-imports Cartograph widget universal-mooring-cable3d-nim (zero shadow
## duplication) and the marine widget for wave kinematics. Defines
## MooringSystem[T]; the world-coupled substep lives in dynamics/world.nim.

import cg/universal_mooring_cable3d_nim/src/mooring_cable3d_lib as moor_lib
import cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib as mar_lib
import ../math/vec3
import ../dynamics/arena
import ../determinism

export moor_lib

func toMoor*[T: SomeFloat](v: Vec3[T]): MoorVec3[T] {.inline.} =
  moorVec3(v.x, v.y, v.z)

func fromMoor*[T: SomeFloat](v: MoorVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

type
  MooringEndDesc*[T: SomeFloat] = object
    ## Public end descriptor: fixed world point, attached body anchor, or free.
    kind*: MoorEndKind
    pos*: Vec3[T]
    body*: BodyHandle
    localAnchor*: Vec3[T]

  MooringSystem*[T: SomeFloat] = object
    lines*: seq[MoorLine[T]]
    endBodies*: seq[(BodyHandle, BodyHandle)]
    env*: MoorEnv[T]
    time*: T
    useMarineEnv*: bool
    lastSampleTime*: T
    substepCount*: int

func moorFixed*[T: SomeFloat](pos: Vec3[T]): MooringEndDesc[T] {.inline.} =
  MooringEndDesc[T](kind: meFixed, pos: pos)

func moorBody*[T: SomeFloat](body: BodyHandle; localAnchor: Vec3[T] = zeroVec3[T]()): MooringEndDesc[T] {.inline.} =
  MooringEndDesc[T](kind: meBody, body: body, localAnchor: localAnchor)

func moorFree*[T: SomeFloat](pos: Vec3[T] = zeroVec3[T]()): MooringEndDesc[T] {.inline.} =
  MooringEndDesc[T](kind: meFree, pos: pos)

func initMooringSystem*[T: SomeFloat](waterY = T(0), rho = T(1025), g = T(9.81),
    depth = T(1e6), seabedEnabled = false): MooringSystem[T] =
  result.env = MoorEnv[T](waterY: waterY, rho: rho, g: g, seabedY: waterY - depth,
    seabedEnabled: seabedEnabled, current: moorZero[T]())
  result.useMarineEnv = true

func isActive*[T: SomeFloat](sys: MooringSystem[T]): bool {.inline.} =
  for ln in sys.lines:
    if ln.active: return true
  false

func hashMooringSystem*[T: SomeFloat](h: var StateHasher; sys: MooringSystem[T]) =
  ## Canonical FNV-1a state hash for an active mooring system.
  h.updateUint64(0x4D4F4F5235360000'u64)
  h.update(sys.time)
  h.update(sys.env.waterY)
  h.update(sys.env.rho)
  h.update(sys.env.seabedY)
  h.update(sys.env.current.x); h.update(sys.env.current.y); h.update(sys.env.current.z)
  h.updateUint64(uint64(sys.lines.len))
  for ln in sys.lines:
    h.updateUint64(uint64(ln.nSegments))
    for k in 0 .. ln.nSegments:
      h.update(ln.pos[k].x); h.update(ln.pos[k].y); h.update(ln.pos[k].z)
      h.update(ln.vel[k].x); h.update(ln.vel[k].y); h.update(ln.vel[k].z)
    for e in 0 ..< ln.nSegments:
      h.update(ln.tensionLambda[e])
    h.update(ln.endA.tension.x); h.update(ln.endA.tension.y); h.update(ln.endA.tension.z)
    h.update(ln.endB.tension.x); h.update(ln.endB.tension.y); h.update(ln.endB.tension.z)
