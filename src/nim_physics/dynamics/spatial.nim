## 6D Plucker Spatial Vector Algebra for Reduced-Coordinate Articulations.
##
## Follows Featherstone (2008), *Rigid Body Dynamics Algorithms*, Chapters 2 & 7.
## Delegates all 24 exported spatial algebra routines to Cartograph widget
## `universal-featherstone-aba-nim` v1.2.0 via layout-guarded nominal casts.

import ../math/[vec3, mat3]
from cg/universal_featherstone_aba_nim/src/featherstone_aba_lib as cgAba import nil

type
  SpatialVec*[T: SomeFloat] = object
    ang*: Vec3[T]
    lin*: Vec3[T]

  SpatialTransform*[T: SomeFloat] = object
    E*: Mat3[T]   ## R_{BA}: rotates vectors from frame A to frame B
    r*: Vec3[T]   ## O_B - O_A expressed in frame A

  SpatialInertia*[T: SomeFloat] = object
    I*: Mat3[T]   ## Rotational inertia about link origin
    H*: Mat3[T]   ## m * [c]_x (general 3x3 coupling for articulated inertia)
    M*: Mat3[T]   ## m * I_3 (generalized symmetric 3x3 for articulated inertia)

  Cholesky6*[T: SomeFloat] = object
    L*: array[6, array[6, T]]

static:
  doAssert sizeof(SpatialVec[float32]) == sizeof(cgAba.SpatialVec[float32])
  doAssert sizeof(SpatialVec[float64]) == sizeof(cgAba.SpatialVec[float64])
  doAssert sizeof(SpatialTransform[float32]) == sizeof(cgAba.SpatialTransform[float32])
  doAssert sizeof(SpatialTransform[float64]) == sizeof(cgAba.SpatialTransform[float64])
  doAssert sizeof(SpatialInertia[float32]) == sizeof(cgAba.SpatialInertia[float32])
  doAssert sizeof(SpatialInertia[float64]) == sizeof(cgAba.SpatialInertia[float64])
  doAssert sizeof(Cholesky6[float32]) == sizeof(cgAba.Cholesky6[float32])
  doAssert sizeof(Cholesky6[float64]) == sizeof(cgAba.Cholesky6[float64])

func toCgV[T: SomeFloat](v: Vec3[T]): cgAba.FVec3[T] {.inline.} = cast[cgAba.FVec3[T]](v)
func fromCgV[T: SomeFloat](v: cgAba.FVec3[T]): Vec3[T] {.inline.} = cast[Vec3[T]](v)
func toCgM[T: SomeFloat](m: Mat3[T]): cgAba.FMat3[T] {.inline.} = cast[cgAba.FMat3[T]](m)
func fromCgM[T: SomeFloat](m: cgAba.FMat3[T]): Mat3[T] {.inline.} = cast[Mat3[T]](m)
func toCgSV[T: SomeFloat](v: SpatialVec[T]): cgAba.SpatialVec[T] {.inline.} = cast[cgAba.SpatialVec[T]](v)
func fromCgSV[T: SomeFloat](v: cgAba.SpatialVec[T]): SpatialVec[T] {.inline.} = cast[SpatialVec[T]](v)
func toCgX[T: SomeFloat](x: SpatialTransform[T]): cgAba.SpatialTransform[T] {.inline.} = cast[cgAba.SpatialTransform[T]](x)
func fromCgX[T: SomeFloat](x: cgAba.SpatialTransform[T]): SpatialTransform[T] {.inline.} = cast[SpatialTransform[T]](x)
func toCgI[T: SomeFloat](i: SpatialInertia[T]): cgAba.SpatialInertia[T] {.inline.} = cast[cgAba.SpatialInertia[T]](i)
func fromCgI[T: SomeFloat](i: cgAba.SpatialInertia[T]): SpatialInertia[T] {.inline.} = cast[SpatialInertia[T]](i)
func toCgC[T: SomeFloat](c: Cholesky6[T]): cgAba.Cholesky6[T] {.inline.} = cast[cgAba.Cholesky6[T]](c)
func fromCgC[T: SomeFloat](c: cgAba.Cholesky6[T]): Cholesky6[T] {.inline.} = cast[Cholesky6[T]](c)

func zeroSpatialVec*[T: SomeFloat](): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.zeroSpatialVec[T]())

func spatialVec*[T: SomeFloat](ang, lin: Vec3[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.spatialVec(toCgV(ang), toCgV(lin)))

func `+`*[T: SomeFloat](a, b: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.`+`(toCgSV(a), toCgSV(b)))

func `-`*[T: SomeFloat](a, b: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.`-`(toCgSV(a), toCgSV(b)))

func `-`*[T: SomeFloat](a: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.`-`(toCgSV(a)))

func `*`*[T: SomeFloat](a: SpatialVec[T]; s: T): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.`*`(toCgSV(a), s))

func dot*[T: SomeFloat](a, b: SpatialVec[T]): T {.inline.} =
  cgAba.dot(toCgSV(a), toCgSV(b))

func identitySpatialTransform*[T: SomeFloat](): SpatialTransform[T] {.inline.} =
  fromCgX(cgAba.identitySpatialTransform[T]())

func compose*[T: SomeFloat](xCB, xBA: SpatialTransform[T]): SpatialTransform[T] {.inline.} =
  fromCgX(cgAba.compose(toCgX(xCB), toCgX(xBA)))

func applyMotion*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.applyMotion(toCgX(X), toCgSV(v)))

func applyMotionInv*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.applyMotionInv(toCgX(X), toCgSV(v)))

func applyForce*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.applyForce(toCgX(X), toCgSV(f)))

func applyForceInv*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.applyForceInv(toCgX(X), toCgSV(f)))

func crossMotion*[T: SomeFloat](v1, v2: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.crossMotion(toCgSV(v1), toCgSV(v2)))

func crossForce*[T: SomeFloat](v, f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.crossForce(toCgSV(v), toCgSV(f)))

func rigidBodySpatialInertia*[T: SomeFloat](
  mass: T;
  com: Vec3[T];
  inertiaCom: Mat3[T];
): SpatialInertia[T] {.inline.} =
  fromCgI(cgAba.rigidBodySpatialInertia(mass, toCgV(com), toCgM(inertiaCom)))

func `+`*[T: SomeFloat](a, b: SpatialInertia[T]): SpatialInertia[T] {.inline.} =
  fromCgI(cgAba.`+`(toCgI(a), toCgI(b)))

func `-`*[T: SomeFloat](a, b: SpatialInertia[T]): SpatialInertia[T] {.inline.} =
  fromCgI(cgAba.`-`(toCgI(a), toCgI(b)))

func `*`*[T: SomeFloat](Ia: SpatialInertia[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.`*`(toCgI(Ia), toCgSV(v)))

func transformInertiaToParent*[T: SomeFloat](
  X: SpatialTransform[T];
  Ib: SpatialInertia[T];
): SpatialInertia[T] {.inline.} =
  fromCgI(cgAba.transformInertiaToParent(toCgX(X), toCgI(Ib)))

func solveSpd3*[T: SomeFloat](A: Mat3[T]; b: Vec3[T]): Vec3[T] {.inline.} =
  fromCgV(cgAba.solveSpd3(toCgM(A), toCgV(b)))

func invSpd3*[T: SomeFloat](A: Mat3[T]): Mat3[T] {.inline.} =
  fromCgM(cgAba.invSpd3(toCgM(A)))

func factorSpd6*[T: SomeFloat](Ia: SpatialInertia[T]): Cholesky6[T] =
  fromCgC(cgAba.factorSpd6(toCgI(Ia)))

func solveChol6*[T: SomeFloat](c: Cholesky6[T]; b: SpatialVec[T]): SpatialVec[T] {.inline.} =
  fromCgSV(cgAba.solveChol6(toCgC(c), toCgSV(b)))
