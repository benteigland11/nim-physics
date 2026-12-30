## Build Slice 76 (Notes 301-303): pressure-field (hydroelastic) contact geometry, generic over T.
##
## Thin engine adapter over the Cartograph widget `universal-pressure-field-contact3d-nim` (pure maths:
## linear sphere/box fields, exact face-cell partition, patch quadrature, sphere-pair bisection and closed
## forms). This module converts Vec3/Transform to the widget's arrays; the world integration is in
## dynamics/world_hydroelastic.nim.

import ../math/[vec3, quat, transform]
from cg/universal_pressure_field_contact3d_nim/src/pressure_field_contact3d_lib as pfc import nil

export pfc.PatchQuad, pfc.PressureFieldKind, pfc.PatchCapacity, pfc.PfVec

type
  Plane*[T: SomeFloat] = object
    ## Points x with dot(normal, x) = offset; normal points out of the rigid side.
    normal*: Vec3[T]
    offset*: T

const MaxClipVertices* = 16

func plane*[T: SomeFloat](normal: Vec3[T]; offset: T): Plane[T] {.inline.} =
  Plane[T](normal: normal, offset: offset)

func toPf*[T: SomeFloat](v: Vec3[T]): pfc.PfVec[T] {.inline.} = [v.x, v.y, v.z]
func fromPf*[T: SomeFloat](a: pfc.PfVec[T]): Vec3[T] {.inline.} = vec3(a[0], a[1], a[2])

func patchPoint*[T: SomeFloat](q: pfc.PatchQuad[T]; i: int): Vec3[T] {.inline.} = fromPf(q.points[i])
func patchNormal*[T: SomeFloat](q: pfc.PatchQuad[T]): Vec3[T] {.inline.} = fromPf(q.normal)
func patchCentroid*[T: SomeFloat](q: pfc.PatchQuad[T]): Vec3[T] {.inline.} = fromPf(q.centroid)
func patchPressureCenter*[T: SomeFloat](q: pfc.PatchQuad[T]): Vec3[T] {.inline.} = fromPf(q.pressureCenter)
func patchMoment*[T: SomeFloat](q: pfc.PatchQuad[T]): Vec3[T] {.inline.} = fromPf(q.moment)
func patchMomentAbout*[T: SomeFloat](q: pfc.PatchQuad[T]; point: Vec3[T]): Vec3[T] {.inline.} =
  fromPf(pfc.patchMomentAbout(q, toPf(point)))

func spherePressure*[T: SomeFloat](E, r: T; xLocal: Vec3[T]): T {.inline.} =
  ## E * max(0, 1 - |x| / r).
  pfc.spherePressure(E, r, toPf(xLocal))

func boxPressure*[T: SomeFloat](E: T; half: Vec3[T]; xLocal: Vec3[T]): T {.inline.} =
  ## E * max(0, dist_to_boundary) / min(half).
  pfc.boxPressure(E, toPf(half), toPf(xLocal))

func sphereHalfspaceForce*[T: SomeFloat](E, r, d: T): T {.inline.} = pfc.sphereHalfspaceForce(E, r, d)
func boxFaceDownForce*[T: SomeFloat](E: T; half: Vec3[T]; d: T): T {.inline.} = pfc.boxFaceDownForce(E, toPf(half), d)
func equalSpherePairForce*[T: SomeFloat](E, r, d: T): T {.inline.} = pfc.equalSpherePairForce(E, r, d)
func sphereSphereForceOracle*[T: SomeFloat](E1, r1, E2, r2, D: T; rings = 2000; iterations = 60): T {.inline.} =
  pfc.sphereSphereForceOracle(E1, r1, E2, r2, D, rings, iterations)

func rotColumns[T: SomeFloat](q: Quat[T]): array[3, pfc.PfVec[T]] {.inline.} =
  [toPf(rotate(q, vec3(T(1), T(0), T(0)))), toPf(rotate(q, vec3(T(0), T(1), T(0)))),
   toPf(rotate(q, vec3(T(0), T(0), T(1))))]

func boxPlaneDepth*[T: SomeFloat](half: Vec3[T]; pose: Transform[T]; pl: Plane[T]): T {.inline.} =
  pfc.boxPlaneDepth(toPf(half), rotColumns(pose.rotation), toPf(pose.translation), toPf(pl.normal), pl.offset)

func sphereVsPlanePatch*[T: SomeFloat](E, r: T; center: Vec3[T]; pl: Plane[T]; rings = 16; sectors = 8;
                                       clip: openArray[Vec3[T]] = []; margin = T(0)): pfc.PatchQuad[T] =
  ## margin > 0 adds speculative points (field extended by margin, p <= 0) for first touch.
  var cl: array[MaxClipVertices, pfc.PfVec[T]]
  let m = min(clip.len, MaxClipVertices)
  for i in 0 ..< m: cl[i] = toPf(clip[i])
  pfc.sphereVsPlanePatch(E, r, toPf(center), toPf(pl.normal), pl.offset, rings, sectors, cl.toOpenArray(0, m - 1),
                         margin = margin)

func boxVsPlanePatch*[T: SomeFloat](E: T; half: Vec3[T]; pose: Transform[T]; pl: Plane[T];
                                    clip: openArray[Vec3[T]] = []; margin = T(0)): pfc.PatchQuad[T] =
  var cl: array[MaxClipVertices, pfc.PfVec[T]]
  let m = min(clip.len, MaxClipVertices)
  for i in 0 ..< m: cl[i] = toPf(clip[i])
  pfc.boxVsPlanePatch(E, toPf(half), rotColumns(pose.rotation), toPf(pose.translation), toPf(pl.normal),
                      pl.offset, cl.toOpenArray(0, m - 1), margin = margin)

func sphereVsSpherePatch*[T: SomeFloat](E1, r1: T; c1: Vec3[T]; E2, r2: T; c2: Vec3[T]; rings = 16;
                                        sectors = 8; margin = T(0)): pfc.PatchQuad[T] =
  ## Bisection: 12 iterations in float32, 30 in float64 (Note 303).
  pfc.sphereVsSpherePatch(E1, r1, toPf(c1), E2, r2, toPf(c2), rings, sectors, margin = margin)
