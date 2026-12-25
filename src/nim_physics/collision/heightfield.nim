## Generic 3D HeightField Terrain Collider with O(1) AABB cell-range query,
## Amanatides-Woo (1987) 2D DDA + Woop (2013) watertight raycast, and O(1)
## analytical active-edge classification parameterized over `T: SomeFloat`.
##
## Delegates core heightfield queries, DDA raycast, and active-edge logic to
## Cartograph widget `universal-heightfield3d-nim` v1.0.0 via layout-guarded
## pointer-cast read-only views (zero seq duplication). Keeps `toStaticTriMesh`
## locally as the engine bridge to `StaticTriMesh[T]`.

import ../math/[vec3, aabb]
import ./static_bvh
from cg/universal_heightfield3d_nim/src/heightfield3d_lib as cgHf import nil

type
  HeightField*[T: SomeFloat] = object
    nx*, nz*: int32          ## grid vertex counts (>= 2)
    cellSizeX*, cellSizeZ*: T
    invCellSizeX*, invCellSizeZ*: T
    origin*: Vec3[T]
    heights*: seq[T]         ## row-major: heights[iz * nx + ix]
    minH*, maxH*: T
    bounds*: Aabb[T]

static:
  doAssert sizeof(HeightField[float32]) == sizeof(cgHf.HeightField[float32])
  doAssert sizeof(HeightField[float64]) == sizeof(cgHf.HeightField[float64])
  doAssert offsetOf(HeightField[float32], bounds) == offsetOf(cgHf.HeightField[float32], bounds)
  doAssert offsetOf(HeightField[float64], bounds) == offsetOf(cgHf.HeightField[float64], bounds)

template toCgHf[T: SomeFloat](h: HeightField[T]): cgHf.HeightField[T] =
  ## Zero-copy read-only view: pointer-cast avoids copying the heights seq.
  cast[ptr cgHf.HeightField[T]](unsafeAddr h)[]

func fromCgHf[T: SomeFloat](h: cgHf.HeightField[T]): HeightField[T] {.inline.} =
  cast[HeightField[T]](h)

func toCgV[T: SomeFloat](v: Vec3[T]): cgHf.Vec3[T] {.inline.} =
  cgHf.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCgV[T: SomeFloat](v: cgHf.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toCgA[T: SomeFloat](a: Aabb[T]): cgHf.Aabb3D[T] {.inline.} =
  cgHf.Aabb3D[T](min: toCgV(a.min), max: toCgV(a.max))

func fromCgHit[T: SomeFloat](h: cgHf.HfRayHit[T]): TriRayHit[T] {.inline.} =
  TriRayHit[T](
    hit: h.hit, triIdx: h.triIdx, fraction: h.fraction, u: h.u, v: h.v,
    point: fromCgV(h.point), normal: fromCgV(h.normal),
  )

proc initHeightField*[T: SomeFloat](
  nx, nz: int;
  cellSizeX, cellSizeZ: T;
  heights: openArray[T];
  origin: Vec3[T] = zeroVec3[T]();
): HeightField[T] =
  doAssert nx >= 2 and nz >= 2, "HeightField requires nx >= 2 and nz >= 2"
  doAssert heights.len == nx * nz, "HeightField heights length must equal nx * nz"
  doAssert cellSizeX > T(0) and cellSizeZ > T(0), "HeightField cell sizes must be positive"
  fromCgHf(cgHf.initHeightField(nx, nz, cellSizeX, cellSizeZ, heights, toCgV(origin)))

func vertexAt*[T: SomeFloat](hf: HeightField[T]; ix, iz: int32): Vec3[T] {.inline, gcsafe.} =
  fromCgV(cgHf.vertexAt(toCgHf(hf), ix, iz))

func cellTriangles*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
): array[3, Vec3[T]] {.inline, gcsafe.} =
  let r = cgHf.cellTriangles(toCgHf(hf), cx, cz, upper)
  [fromCgV(r[0]), fromCgV(r[1]), fromCgV(r[2])]

func cellTriNormal*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
): Vec3[T] {.inline, gcsafe.} =
  fromCgV(cgHf.cellTriNormal(toCgHf(hf), cx, cz, upper))

func activeEdgeMaskAt*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
  cosActiveThreshold: T = T(0.9961946980917455);
): uint8 {.inline, gcsafe.} =
  cgHf.activeEdgeMaskAt(toCgHf(hf), cx, cz, upper, cosActiveThreshold)

func queryAabbCells*[T: SomeFloat](
  hf: HeightField[T];
  localQuery: Aabb[T];
): tuple[minCx, maxCx, minCz, maxCz: int32, valid: bool] {.inline, gcsafe.} =
  cgHf.queryAabbCells(toCgHf(hf), toCgA(localQuery))

func raycastHeightField*[T: SomeFloat](
  hf: HeightField[T];
  localOrigin, localDir: Vec3[T];
  maxFraction: T = T(1);
): TriRayHit[T] {.gcsafe.} =
  fromCgHit(cgHf.raycastHeightField(toCgHf(hf), toCgV(localOrigin), toCgV(localDir), maxFraction))

proc toStaticTriMesh*[T: SomeFloat](
  hf: HeightField[T];
  cosActiveThreshold: T = T(0.9961946980917455);
): StaticTriMesh[T] =
  ## Converts a HeightField into an equivalent StaticTriMesh with identical
  ## vertex positions, triangulation, and triangle indexing.
  let nVerts = int(hf.nx) * int(hf.nz)
  var verts = newSeq[Vec3[T]](nVerts)
  for iz in 0'i32 ..< hf.nz:
    for ix in 0'i32 ..< hf.nx:
      verts[int(iz) * int(hf.nx) + int(ix)] = vertexAt(hf, ix, iz)

  let cellsX = int(hf.nx) - 1
  let cellsZ = int(hf.nz) - 1
  var indices = newSeqOfCap[array[3, int32]](cellsX * cellsZ * 2)
  for cz in 0 ..< cellsZ:
    for cx in 0 ..< cellsX:
      let i00 = int32(cz * int(hf.nx) + cx)
      let i10 = i00 + 1'i32
      let i01 = i00 + hf.nx
      let i11 = i01 + 1'i32
      indices.add([i00, i01, i11]) # upper = false
      indices.add([i00, i11, i10]) # upper = true

  buildStaticTriMesh(verts, indices, cosActiveThreshold)
