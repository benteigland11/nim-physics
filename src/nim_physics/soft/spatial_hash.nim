## Layer 5: Deterministic Zero-Table 3D Spatial Hash Grid parameterized over `T: SomeFloat`.
##
## Designed for uniform-radius soft-body vertex self-collision (and general 3D point radius queries).
## - Flat prefix-sum cell storage (zero `std/tables` heap allocations per step)
## - Timestamp array deduplication (zero per-query hash-set allocations)
## - Strictly canonical sorted `(int32, int32)` pair output (`a < b`) for bitwise determinism
##
## Thin zero-duplication re-export wrapper over Cartograph widget
## `cg/universal_spatial_hash3d_nim` v1.3.0 (Build Slice 47 Wave 2; safe conversions Build Slice 67; reusable merge-sort scratch Build Slice 80).

import ../math/vec3
from cg/universal_spatial_hash3d_nim/src/spatial_hash3d_lib as cgHash import nil

type
  SpatialHashPair* = cgHash.SpatialHashPair
  SpatialHash3D*[T: SomeFloat] = cgHash.SpatialHash3D[T]

func `==`*(x, y: SpatialHashPair): bool {.inline.} =
  cgHash.`==`(x, y)

func `<`*(x, y: SpatialHashPair): bool {.inline.} =
  cgHash.`<`(x, y)

proc initSpatialHash3D*[T: SomeFloat](
  cellSize: T;
  expectedPoints: int = 256;
): SpatialHash3D[T] =
  doAssert cellSize > T(0), "SpatialHash3D cellSize must be > 0"
  cgHash.initSpatialHash3D(cellSize, expectedPoints)

proc rebuild*[T: SomeFloat](
  grid: var SpatialHash3D[T];
  points: openArray[Vec3[T]];
  cellSize: T = T(0);
) =
  ## Rebuilds the flat prefix-sum cell index from `points`.
  ## If `cellSize > 0`, updates the grid cell size first.
  cgHash.rebuild(grid, points, cellSize)

proc queryPairs*[T: SomeFloat](
  grid: var SpatialHash3D[T];
  points: openArray[Vec3[T]];
  queryRadius: T;
  outPairs: var seq[SpatialHashPair];
) =
  ## Finds all pairs `(a, b)` with `a < b` and `||points[b] - points[a]|| <= queryRadius`.
  ## Rebuilds the grid if `cellSize < queryRadius` or point count changed.
  ## Output is canonically sorted by `(a, b)`.
  cgHash.queryPairs(grid, points, queryRadius, outPairs)
