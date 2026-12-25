## 3D GJK closest-points and float64-promoted EPA penetration depth
## parameterized over `T: SomeFloat`.
##
## Delegates core Voronoi-simplex GJK and stack-buffered float64-promoted EPA
## to Cartograph widget `universal-gjk-epa3d-nim` v1.2.0 via zero-allocation
## `{.nimcall, gcsafe.}` support shims and layout-guarded result casts.

import ../math/[scalar, vec3, transform]
import ./shapes
from cg/universal_gjk_epa3d_nim/src/gjk_epa3d_lib as cgGjk import nil

const
  MaxEpaVerts* = 72     ## 4 initial + up to 64 iterations = 68 <= 72
  MaxEpaFaces* = 256    ## order-preserving compaction when fLen + hLen > 256
  MaxEpaHorizon* = 128

type
  SupportFn*[T: SomeFloat] = proc (dir: Vec3[T]): Vec3[T] {.closure.}

  ShapeSupportCtx[T: SomeFloat] = object
    shape: ptr ConvexShape[T]
    xf: Transform[T]
    origin: Vec3[T]

  GjkSimplexVertex*[T: SomeFloat] = object
    p*, pA*, pB*: Vec3[T]

  GjkResult*[T: SomeFloat] = object
    intersecting*: bool
    distance*: T
    pointA*, pointB*, normal*: Vec3[T]
    simplex*: array[4, GjkSimplexVertex[T]]
    simplexCount*: int
    iterations*: int

  EpaStatus* = enum
    esConverged
    esMaxIterations
    esDegenerate

  EpaResult*[T: SomeFloat] = object
    status*: EpaStatus
    normal*: Vec3[T] ## Unit vector from A to B (translating B by +normal*depth separates)
    depth*: T
    pointA*, pointB*: Vec3[T]
    iterations*: int

static:
  doAssert sizeof(GjkResult[float32]) == sizeof(cgGjk.GjkResult[float32])
  doAssert sizeof(GjkResult[float64]) == sizeof(cgGjk.GjkResult[float64])
  doAssert offsetOf(GjkResult[float32], simplex) == offsetOf(cgGjk.GjkResult[float32], simplex)
  doAssert offsetOf(GjkResult[float64], simplex) == offsetOf(cgGjk.GjkResult[float64], simplex)
  doAssert offsetOf(GjkResult[float32], iterations) == offsetOf(cgGjk.GjkResult[float32], iterations)
  doAssert offsetOf(GjkResult[float64], iterations) == offsetOf(cgGjk.GjkResult[float64], iterations)
  doAssert sizeof(EpaResult[float32]) == sizeof(cgGjk.EpaResult[float32])
  doAssert sizeof(EpaResult[float64]) == sizeof(cgGjk.EpaResult[float64])
  doAssert ord(esConverged) == ord(cgGjk.esConverged)
  doAssert ord(esMaxIterations) == ord(cgGjk.esMaxIterations)
  doAssert ord(esDegenerate) == ord(cgGjk.esDegenerate)

func toCgV[T: SomeFloat](v: Vec3[T]): cgGjk.Vec3[T] {.inline.} =
  cgGjk.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCgV[T: SomeFloat](v: cgGjk.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func fromCgGjk[T: SomeFloat](g: cgGjk.GjkResult[T]): GjkResult[T] {.inline.} =
  cast[GjkResult[T]](g)

func toCgGjk[T: SomeFloat](g: GjkResult[T]): cgGjk.GjkResult[T] {.inline.} =
  cast[cgGjk.GjkResult[T]](g)

func fromCgEpa[T: SomeFloat](e: cgGjk.EpaResult[T]): EpaResult[T] {.inline.} =
  cast[EpaResult[T]](e)

proc closureSupportShim[T: SomeFloat](dir: cgGjk.Vec3[T]; ctx: pointer): cgGjk.Vec3[T] {.nimcall, gcsafe.} =
  let fn = cast[ptr SupportFn[T]](ctx)
  toCgV(fn[](fromCgV(dir)))

proc shapeCoreSupportShim[T: SomeFloat](dir: cgGjk.Vec3[T]; ctx: pointer): cgGjk.Vec3[T] {.nimcall, gcsafe.} =
  let c = cast[ptr ShapeSupportCtx[T]](ctx)
  toCgV(supportCoreWorld(c[].shape[], c[].xf, fromCgV(dir), c[].origin))

proc shapeOuterSupportShim[T: SomeFloat](dir: cgGjk.Vec3[T]; ctx: pointer): cgGjk.Vec3[T] {.nimcall, gcsafe.} =
  let c = cast[ptr ShapeSupportCtx[T]](ctx)
  toCgV(supportWorld(c[].shape[], c[].xf, fromCgV(dir), c[].origin))

proc gjkClosestPoints*[T: SomeFloat](
  suppA, suppB: SupportFn[T];
  initDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T] =
  var fA = suppA
  var fB = suppB
  fromCgGjk(cgGjk.gjkClosestPointsCtx(
    closureSupportShim[T], addr fA,
    closureSupportShim[T], addr fB,
    toCgV(initDir), relTol, absTol, maxIter,
  ))

proc epaPenetration*[T: SomeFloat](
  suppA, suppB: SupportFn[T];
  gjk: GjkResult[T];
  tol: T = T(0);
  maxIter: int = 64;
): EpaResult[T] =
  var fA = suppA
  var fB = suppB
  fromCgEpa(cgGjk.epaPenetrationCtx(
    closureSupportShim[T], addr fA,
    closureSupportShim[T], addr fB,
    toCgGjk(gjk), tol, maxIter,
  ))

proc gjkEpaConvexMargin*[T: SomeFloat](
  shapeA: ConvexShape[T];
  xfA: Transform[T];
  shapeB: ConvexShape[T];
  xfB: Transform[T];
  maxIter: int = 64;
): tuple[
  hit: bool,
  usedEpa: bool,
  normal: Vec3[T],
  depth: T,
  pointA: Vec3[T],
  pointB: Vec3[T],
  status: EpaStatus,
] =
  ## Two-stage Jolt-style convex-radius query with local origin at `xfA.translation`:
  ## Stage 1 runs GJK on inner cores (zero-alloc nimcall shims); if separated by
  ## <= rA + rB, returns exact contact without invoking EPA.
  ## Stage 2 falls back to GJK + EPA on full outer shapes for deep overlaps.
  let origin = xfA.translation
  let relPos = xfB.translation - xfA.translation
  let initDir = if lengthSq(relPos) > eps[T]() * eps[T](): -relPos else: vec3(T(1), T(0), T(0))

  let rA = shapeA.convexRadius
  let rB = shapeB.convexRadius
  let rSum = rA + rB
  var ctxA = ShapeSupportCtx[T](shape: unsafeAddr shapeA, xf: xfA, origin: origin)
  var ctxB = ShapeSupportCtx[T](shape: unsafeAddr shapeB, xf: xfB, origin: origin)

  if rSum > T(0):
    let gjkCore = fromCgGjk(cgGjk.gjkClosestPointsCtx(
      shapeCoreSupportShim[T], addr ctxA,
      shapeCoreSupportShim[T], addr ctxB,
      toCgV(initDir), maxIter = maxIter,
    ))
    if not gjkCore.intersecting:
      if gjkCore.distance > rSum:
        return (
          false, false, gjkCore.normal, T(0),
          gjkCore.pointA + origin, gjkCore.pointB + origin, esConverged,
        )
      let depth = rSum - gjkCore.distance
      let pA = gjkCore.pointA + gjkCore.normal * rA + origin
      let pB = gjkCore.pointB - gjkCore.normal * rB + origin
      return (true, false, gjkCore.normal, depth, pA, pB, esConverged)

  let gjk = fromCgGjk(cgGjk.gjkClosestPointsCtx(
    shapeOuterSupportShim[T], addr ctxA,
    shapeOuterSupportShim[T], addr ctxB,
    toCgV(initDir), maxIter = maxIter,
  ))
  if not gjk.intersecting:
    return (
      false, false, gjk.normal, T(0),
      gjk.pointA + origin, gjk.pointB + origin, esConverged,
    )

  let epa = fromCgEpa(cgGjk.epaPenetrationCtx(
    shapeOuterSupportShim[T], addr ctxA,
    shapeOuterSupportShim[T], addr ctxB,
    toCgGjk(gjk), maxIter = maxIter,
  ))
  (true, true, epa.normal, epa.depth, epa.pointA + origin, epa.pointB + origin, epa.status)

proc gjkClosestShapes*[T: SomeFloat](
  sA: ConvexShape[T]; xfA: Transform[T];
  sB: ConvexShape[T]; xfB: Transform[T];
  initDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T] =
  ## Zero-allocation, non-closure GJK closest-points over `ConvexShape[T]`.
  var ctxA = ShapeSupportCtx[T](shape: unsafeAddr sA, xf: xfA, origin: zeroVec3[T]())
  var ctxB = ShapeSupportCtx[T](shape: unsafeAddr sB, xf: xfB, origin: zeroVec3[T]())
  fromCgGjk(cgGjk.gjkClosestPointsCtx(
    shapeOuterSupportShim[T], addr ctxA,
    shapeOuterSupportShim[T], addr ctxB,
    toCgV(initDir), relTol, absTol, maxIter,
  ))
