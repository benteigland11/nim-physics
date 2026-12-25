## Axis-aligned bounding boxes (AABB) in 3D parameterized over `T: SomeFloat`.
##
## Thin zero-duplication wrapper over Cartograph widget
## `cg/universal_aabb3d_nim` v1.1.0 (Build Slice 47 Wave 2).

import ./vec3
import ./mat3
import ./quat
import ./transform
from cg/universal_aabb3d_nim/src/aabb3d_lib as cgAabb import nil

type
  Aabb*[T: SomeFloat] = object
    min*, max*: Vec3[T]

func toCgV[T: SomeFloat](v: Vec3[T]): cgAabb.Vec3[T] {.inline.} =
  cgAabb.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCgV[T: SomeFloat](v: cgAabb.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toCgA[T: SomeFloat](a: Aabb[T]): cgAabb.Aabb[T] {.inline.} =
  cgAabb.Aabb[T](min: toCgV(a.min), max: toCgV(a.max))

func fromCgA[T: SomeFloat](a: cgAabb.Aabb[T]): Aabb[T] {.inline.} =
  Aabb[T](min: fromCgV(a.min), max: fromCgV(a.max))

func toCgM[T: SomeFloat](m: Mat3[T]): cgAabb.Mat3[T] {.inline.} =
  cgAabb.Mat3[T](cols: [toCgV(m.cols[0]), toCgV(m.cols[1]), toCgV(m.cols[2])])

func aabb*[T: SomeFloat](mn, mx: Vec3[T]): Aabb[T] {.inline.} =
  Aabb[T](min: mn, max: mx)

func aabbFromPoints*[T: SomeFloat](pts: openArray[Vec3[T]]): Aabb[T] {.inline.} =
  fromCgA(cgAabb.aabbFromPoints(pts))

func merge*[T: SomeFloat](a, b: Aabb[T]): Aabb[T] {.inline.} =
  fromCgA(cgAabb.merge(toCgA(a), toCgA(b)))

func expand*[T: SomeFloat](a: Aabb[T]; margin: T): Aabb[T] {.inline.} =
  fromCgA(cgAabb.expand(toCgA(a), margin))

func overlaps*[T: SomeFloat](a, b: Aabb[T]): bool {.inline.} =
  ## Closed-interval overlap test (touching faces count as overlapping).
  cgAabb.overlaps(toCgA(a), toCgA(b))

func contains*[T: SomeFloat](a: Aabb[T]; p: Vec3[T]): bool {.inline.} =
  cgAabb.contains(toCgA(a), toCgV(p))

func contains*[T: SomeFloat](a, b: Aabb[T]): bool {.inline.} =
  cgAabb.contains(toCgA(a), toCgA(b))

func center*[T: SomeFloat](a: Aabb[T]): Vec3[T] {.inline.} =
  fromCgV(cgAabb.center(toCgA(a)))

func extent*[T: SomeFloat](a: Aabb[T]): Vec3[T] {.inline.} =
  ## Half-extents along each axis.
  fromCgV(cgAabb.extent(toCgA(a)))

func surfaceArea*[T: SomeFloat](a: Aabb[T]): T {.inline.} =
  cgAabb.surfaceArea(toCgA(a))

func transformed*[T: SomeFloat](a: Aabb[T]; t: Transform[T]): Aabb[T] {.inline.} =
  ## Exact tight AABB of `a` after rigid transform `t`, using the
  ## absolute-rotation method: `c' = R c + t`, `e' = |R| e`.
  fromCgA(cgAabb.transformed(toCgA(a), toCgM(toMat3(t.rotation)), toCgV(t.translation)))
