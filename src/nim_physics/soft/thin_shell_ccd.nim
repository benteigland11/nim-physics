## Layer 5: Swept Thin-Shell / Cloth VF & EE Continuous Collision Detection.
##
## Thin zero-overhead adapter over Cartograph widget `universal-thin-shell-ccd-nim`
## bridging `nim_physics/math/vec3.Vec3[T]`.

import ../math/vec3
from ../../../cg/universal_thin_shell_ccd_nim/src/thin_shell_ccd_lib as ccd_w import nil

type
  ClosestTriResult*[T: SomeFloat] = object
    point*: Vec3[T]
    bary*: array[3, T]
    distSq*: T

  ClosestSegResult*[T: SomeFloat] = object
    pointA*, pointB*: Vec3[T]
    s*, t*, distSq*: T

  CcdHit*[T: SomeFloat] = object
    hit*: bool
    toi*: T
    iters*: int
    normal*: Vec3[T]
    bary*: array[3, T]
    s*, t*: T

func toW[T: SomeFloat](v: Vec3[T]): ccd_w.Vec3[T] {.inline.} =
  ccd_w.vec3(v.x, v.y, v.z)

func fromW[T: SomeFloat](v: ccd_w.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func fromHit[T: SomeFloat](h: ccd_w.CcdHit[T]): CcdHit[T] {.inline.} =
  CcdHit[T](
    hit: h.hit,
    toi: h.toi,
    iters: h.iters,
    normal: fromW(h.normal),
    bary: h.bary,
    s: h.s,
    t: h.t,
  )

func closestPointOnTriangle*[T: SomeFloat](p, a, b, c: Vec3[T]): ClosestTriResult[T] {.inline.} =
  let r = ccd_w.closestPointOnTriangle(toW(p), toW(a), toW(b), toW(c))
  ClosestTriResult[T](point: fromW(r.point), bary: r.bary, distSq: r.distSq)

func closestPointsSegmentSegment*[T: SomeFloat](a0, a1, b0, b1: Vec3[T]): ClosestSegResult[T] {.inline.} =
  let r = ccd_w.closestPointsSegmentSegment(toW(a0), toW(a1), toW(b0), toW(b1))
  ClosestSegResult[T](pointA: fromW(r.pointA), pointB: fromW(r.pointB), s: r.s, t: r.t, distSq: r.distSq)

func accdVertexFace*[T: SomeFloat](
  v0, a0, b0, c0, v1, a1, b1, c1: Vec3[T];
  thickness: T;
  gapFactor: T = T(0.1);
  gapCap: T = T(1e-4);
  maxIters: int = 64;
): CcdHit[T] {.inline.} =
  fromHit(ccd_w.accdVertexFace(
    toW(v0), toW(a0), toW(b0), toW(c0),
    toW(v1), toW(a1), toW(b1), toW(c1),
    thickness, gapFactor, gapCap, maxIters,
  ))

func accdEdgeEdge*[T: SomeFloat](
  a0, b0, c0, d0, a1, b1, c1, d1: Vec3[T];
  thickness: T;
  gapFactor: T = T(0.1);
  gapCap: T = T(1e-4);
  maxIters: int = 64;
): CcdHit[T] {.inline.} =
  fromHit(ccd_w.accdEdgeEdge(
    toW(a0), toW(b0), toW(c0), toW(d0),
    toW(a1), toW(b1), toW(c1), toW(d1),
    thickness, gapFactor, gapCap, maxIters,
  ))

func tiVertexFace*[T: SomeFloat](
  v0, a0, b0, c0, v1, a1, b1, c1: Vec3[T];
  thickness: T = T(0);
  tol: T = T(1e-6);
  maxIters: int = 256;
): CcdHit[T] {.inline.} =
  fromHit(ccd_w.tiVertexFace(
    toW(v0), toW(a0), toW(b0), toW(c0),
    toW(v1), toW(a1), toW(b1), toW(c1),
    thickness, tol, maxIters,
  ))

func tiEdgeEdge*[T: SomeFloat](
  a0, b0, c0, d0, a1, b1, c1, d1: Vec3[T];
  thickness: T = T(0);
  tol: T = T(1e-6);
  maxIters: int = 256;
): CcdHit[T] {.inline.} =
  fromHit(ccd_w.tiEdgeEdge(
    toW(a0), toW(b0), toW(c0), toW(d0),
    toW(a1), toW(b1), toW(c1), toW(d1),
    thickness, tol, maxIters,
  ))
