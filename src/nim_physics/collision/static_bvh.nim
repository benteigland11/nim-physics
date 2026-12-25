## Generic 3D Static Triangle Mesh with flat binned-SAH BVH,
## Woop (2013) watertight ray-triangle intersection, and Jolt-style
## ActiveEdges internal-edge normal voiding parameterized over `T: SomeFloat`.
##
## Delegates core BVH construction, AABB query, Woop raycast, and ActiveEdges
## math to Cartograph widget `universal-static-bvh3d-nim` v1.0.0 via
## layout-guarded pointer-cast read-only views (zero seq duplication).

import ../math/[vec3, aabb]
from cg/universal_static_bvh3d_nim/src/static_bvh3d_lib as cgBvh import nil

const
  StaticBvhLeafCapacity* = 4
  StaticBvhBins* = 12
  StaticBvhMaxStack* = 64
  ActiveEdge01* = 1'u8  ## bit 0: edge v0 -> v1
  ActiveEdge12* = 2'u8  ## bit 1: edge v1 -> v2
  ActiveEdge20* = 4'u8  ## bit 2: edge v2 -> v0
  ActiveEdgeAll* = 7'u8

type
  StaticBvhNode*[T: SomeFloat] = object
    ## Packed flat node: 32 bytes for float32, 56 bytes for float64.
    bmin*: Vec3[T]
    bmax*: Vec3[T]
    leftOrFirst*: int32  ## internal: left child idx; leaf: first index in triOrder
    count*: int32        ## 0 => internal (right child = leftOrFirst + 1); >0 => leaf tri count

  TriRayHit*[T: SomeFloat] = object
    hit*: bool
    triIdx*: int32
    fraction*: T
    u*, v*: T            ## barycentric coords (w = 1 - u - v)
    point*: Vec3[T]
    normal*: Vec3[T]

  StaticTriMesh*[T: SomeFloat] = object
    verts*: seq[Vec3[T]]
    indices*: seq[array[3, int32]]
    faceNormals*: seq[Vec3[T]]
    activeEdges*: seq[uint8]       ## 3-bit Jolt ActiveEdges mask per triangle
    triOrder*: seq[int32]          ## leaf-reordered triangle indices
    nodes*: seq[StaticBvhNode[T]]
    bounds*: Aabb[T]

static:
  doAssert sizeof(StaticBvhNode[float32]) == 32
  doAssert sizeof(StaticBvhNode[float64]) == 56
  doAssert sizeof(StaticBvhNode[float32]) == sizeof(cgBvh.StaticBvhNode[float32])
  doAssert sizeof(StaticBvhNode[float64]) == sizeof(cgBvh.StaticBvhNode[float64])
  doAssert sizeof(StaticTriMesh[float32]) == sizeof(cgBvh.StaticTriMesh[float32])
  doAssert sizeof(StaticTriMesh[float64]) == sizeof(cgBvh.StaticTriMesh[float64])
  doAssert offsetOf(StaticTriMesh[float32], bounds) == offsetOf(cgBvh.StaticTriMesh[float32], bounds)
  doAssert offsetOf(StaticTriMesh[float64], bounds) == offsetOf(cgBvh.StaticTriMesh[float64], bounds)

template toCgMesh[T: SomeFloat](m: StaticTriMesh[T]): cgBvh.StaticTriMesh[T] =
  ## Zero-copy read-only view: pointer-cast avoids copying the 6 seq fields.
  cast[ptr cgBvh.StaticTriMesh[T]](unsafeAddr m)[]

func fromCgMesh[T: SomeFloat](m: cgBvh.StaticTriMesh[T]): StaticTriMesh[T] {.inline.} =
  cast[StaticTriMesh[T]](m)

func toCgV[T: SomeFloat](v: Vec3[T]): cgBvh.Vec3[T] {.inline.} =
  cgBvh.Vec3[T](x: v.x, y: v.y, z: v.z)

func toCgA[T: SomeFloat](a: Aabb[T]): cgBvh.Aabb3D[T] {.inline.} =
  cgBvh.Aabb3D[T](min: toCgV(a.min), max: toCgV(a.max))

func fromCgHit[T: SomeFloat](h: cgBvh.TriRayHit[T]): TriRayHit[T] {.inline.} =
  TriRayHit[T](
    hit: h.hit, triIdx: h.triIdx, fraction: h.fraction, u: h.u, v: h.v,
    point: vec3(h.point.x, h.point.y, h.point.z),
    normal: vec3(h.normal.x, h.normal.y, h.normal.z),
  )

func isEdgeActiveAgainstNeighbor*[T: SomeFloat](
  nA, nB, edgeDir: Vec3[T];
  cosActiveThreshold: T = T(0.9961946980917455);
): bool {.inline, gcsafe.} =
  cgBvh.isEdgeActiveAgainstNeighbor(toCgV(nA), toCgV(nB), toCgV(edgeDir), cosActiveThreshold)

proc buildStaticTriMesh*[T: SomeFloat](
  verts: openArray[Vec3[T]];
  indices: openArray[array[3, int32]];
  cosActiveThreshold: T = T(0.9961946980917455);
): StaticTriMesh[T] =
  var cgVerts = newSeq[cgBvh.Vec3[T]](verts.len)
  for i in 0 ..< verts.len:
    cgVerts[i] = toCgV(verts[i])
  fromCgMesh(cgBvh.buildStaticTriMesh(cgVerts, indices, cosActiveThreshold))

func woopRayTriangle*[T: SomeFloat](
  origin, dir, v0, v1, v2: Vec3[T];
  maxFraction: T;
): tuple[hit: bool, fraction, u, v: T] {.inline, gcsafe.} =
  cgBvh.woopRayTriangle(toCgV(origin), toCgV(dir), toCgV(v0), toCgV(v1), toCgV(v2), maxFraction)

func queryAabbInto*[T: SomeFloat](
  mesh: StaticTriMesh[T];
  localQuery: Aabb[T];
  outTris: var openArray[int32];
): int {.gcsafe.} =
  cgBvh.queryAabbInto(toCgMesh(mesh), toCgA(localQuery), outTris)

func raycastTriMesh*[T: SomeFloat](
  mesh: StaticTriMesh[T];
  origin, dir: Vec3[T];
  maxFraction: T = T(1);
): TriRayHit[T] {.gcsafe.} =
  fromCgHit(cgBvh.raycastTriMesh(toCgMesh(mesh), toCgV(origin), toCgV(dir), maxFraction))

func fixupInternalEdgeNormal*[T: SomeFloat](
  triNormal: Vec3[T];
  activeMask: uint8;
  contactNormal: Vec3[T];
  voronoiRegion: int;
): Vec3[T] {.inline, gcsafe.} =
  let r = cgBvh.fixupInternalEdgeNormal(toCgV(triNormal), activeMask, toCgV(contactNormal), voronoiRegion)
  vec3(r.x, r.y, r.z)
