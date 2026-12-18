## Akinci et al. (2012) boundary-particle effective mass Psi_b = rho_0 / sum_l W_bl
## and deterministic 3D surface samplers parameterized over `T: SomeFloat`.
##
## Features:
## - O(N) power-of-two spatial hash with stack-27 bucket deduplication for `computeAkinciPsi`
## - Open/closed 2-layer static tank wall generator (`sampleTankBoundary`)
## - Rigid-shape surface samplers (`skSphere`, `skBox`, `skCapsule`, `skConvexHull`,
##   `CompoundShape`, `StaticTriMesh`) with Cycle 53 inset-0.5*dx hydrodynamic-radius
##   correction clamped to `max(0.1 * spacing, ext - 0.5 * spacing)` (Trap #8).

import std/math
import ../math/[vec3, transform]
import ../collision/[shapes, compound, static_bvh]
import ./kernels

func nextPow2Boundary(x: int): int {.inline.} =
  var p = 64
  while p < x:
    p = p shl 1
  p

func hashCellBoundary(ix, iy, iz: int32; mask: uint32): int {.inline.} =
  let h = (uint32(ix) * 73856093'u32) xor
          (uint32(iy) * 19349663'u32) xor
          (uint32(iz) * 83492791'u32)
  int(h and mask)

func computeAkinciPsi*[T: SomeFloat](
  pts: openArray[Vec3[T]];
  kernel: FluidKernel[T];
  restDensity: T;
): seq[T] =
  ## Computes Akinci et al. (2012) effective boundary particle mass:
  ##   `Psi_b = restDensity / sum_{l in N_b} W(|x_b - x_l|, H)`
  ## where the sum includes self (`l = b`). Uses an O(N) power-of-two hash grid
  ## with stack-allocated 27-bucket deduplication.
  let n = pts.len
  result = newSeq[T](n)
  if n == 0:
    return

  let invH = kernel.invH
  let h2 = kernel.h2
  let tSize = nextPow2Boundary(max(256, n * 2))
  let mask = uint32(tSize - 1)

  var cellStarts = newSeq[int32](tSize + 1)
  var cellIdx = newSeq[int32](n)
  var entries = newSeq[int32](n)

  for i in 0 ..< n:
    let hc = hashCellBoundary(
      int32(floor(pts[i].x * invH)),
      int32(floor(pts[i].y * invH)),
      int32(floor(pts[i].z * invH)),
      mask,
    )
    cellIdx[i] = int32(hc)
    inc cellStarts[hc]

  var sum = 0'i32
  for i in 0 ..< tSize:
    let c = cellStarts[i]
    cellStarts[i] = sum
    sum += c
  cellStarts[tSize] = sum

  for i in 0 ..< n:
    let hc = int(cellIdx[i])
    let dst = int(cellStarts[hc])
    entries[dst] = int32(i)
    inc cellStarts[hc]

  for i in countdown(tSize, 1):
    cellStarts[i] = cellStarts[i - 1]
  cellStarts[0] = 0'i32

  let minW = when T is float32: T(1e-6) else: T(1e-12)
  for i in 0 ..< n:
    let p = pts[i]
    let cx = int32(floor(p.x * invH))
    let cy = int32(floor(p.y * invH))
    let cz = int32(floor(p.z * invH))
    var buckets: array[27, int32]
    var nb = 0
    var wSum = T(0)
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellBoundary(cx + dx, cy + dy, cz + dz, mask))
          var dup = false
          for u in 0 ..< nb:
            if buckets[u] == hc:
              dup = true
              break
          if dup:
            continue
          buckets[nb] = hc
          inc nb
          for k in int(cellStarts[hc]) ..< int(cellStarts[hc + 1]):
            let j = int(entries[k])
            let d = p - pts[j]
            let r2 = lengthSq(d)
            if r2 < h2:
              wSum += evalW(kernel, sqrt(r2))
    result[i] = restDensity / max(wSum, minW)

func sampleTankBoundary*[T: SomeFloat](
  minCorner, maxCorner: Vec3[T];
  spacing: T;
  layers: int = 2;
  openTop: bool = true;
): seq[Vec3[T]] =
  ## Generates a `layers`-thick static wall boundary lattice surrounding the interior
  ## box `[minCorner, maxCorner]`. Fluid particles placed at `(i + 0.5) * spacing`
  ## inside `[minCorner, maxCorner]` sit `spacing` away from the innermost boundary layer.
  assert spacing > T(0), "spacing must be positive"
  let nLay = max(1, layers)
  let nx = max(1, int(round((maxCorner.x - minCorner.x) / spacing)))
  let ny = max(1, int(round((maxCorner.y - minCorner.y) / spacing)))
  let nz = max(1, int(round((maxCorner.z - minCorner.z) / spacing)))
  let yHi = if openTop: ny else: ny + nLay

  for iy in -nLay ..< yHi:
    for iz in -nLay ..< nz + nLay:
      for ix in -nLay ..< nx + nLay:
        let insideX = ix >= 0 and ix < nx
        let insideY = iy >= 0 and (if openTop: true else: iy < ny)
        let insideZ = iz >= 0 and iz < nz
        if not (insideX and insideY and insideZ):
          result.add(vec3(
            minCorner.x + (T(ix) + T(0.5)) * spacing,
            minCorner.y + (T(iy) + T(0.5)) * spacing,
            minCorner.z + (T(iz) + T(0.5)) * spacing,
          ))

func sampleSphereBoundary*[T: SomeFloat](
  radius, spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]] =
  ## Deterministic Fibonacci-sphere surface sampler with ~`spacing` separation.
  ## Applies Cycle 53 inset-0.5*spacing hydrodynamic-radius correction when enabled.
  assert radius > T(0) and spacing > T(0)
  let rEff =
    if insetHalfSpacing: max(T(0.1) * spacing, radius - T(0.5) * spacing)
    else: radius
  let area = T(4) * T(PI) * rEff * rEff
  let n = max(12, int(round(area / (spacing * spacing))))
  let goldenAngle = T(PI) * (T(3) - sqrt(T(5)))
  result = newSeq[Vec3[T]](n)
  for i in 0 ..< n:
    let y = T(1) - (T(2) * T(i) + T(1)) / T(n)
    let rRing = sqrt(max(T(0), T(1) - y * y))
    let theta = goldenAngle * T(i)
    result[i] = vec3(
      rEff * rRing * cos(theta),
      rEff * y,
      rEff * rRing * sin(theta),
    )

func sampleBoxBoundary*[T: SomeFloat](
  halfExtents: Vec3[T];
  spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]] =
  ## Deterministic 6-face grid boundary sampler for an axis-aligned box in local frame.
  assert spacing > T(0)
  let inset = if insetHalfSpacing: T(0.5) * spacing else: T(0)
  let minExt = T(0.1) * spacing
  let hx = max(minExt, halfExtents.x - inset)
  let hy = max(minExt, halfExtents.y - inset)
  let hz = max(minExt, halfExtents.z - inset)
  let nx = max(2, int(round(T(2) * hx / spacing)) + 1)
  let ny = max(2, int(round(T(2) * hy / spacing)) + 1)
  let nz = max(2, int(round(T(2) * hz / spacing)) + 1)
  for iy in 0 ..< ny:
    let fy = -hy + T(2) * hy * T(iy) / T(ny - 1)
    for iz in 0 ..< nz:
      let fz = -hz + T(2) * hz * T(iz) / T(nz - 1)
      for ix in 0 ..< nx:
        if ix == 0 or ix == nx - 1 or iy == 0 or iy == ny - 1 or iz == 0 or iz == nz - 1:
          let fx = -hx + T(2) * hx * T(ix) / T(nx - 1)
          result.add(vec3(fx, fy, fz))

func sampleCapsuleBoundary*[T: SomeFloat](
  halfHeight, radius, spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]] =
  ## Deterministic Y-axis capsule boundary sampler (cylinder rings + hemispherical caps).
  assert radius > T(0) and spacing > T(0)
  let rEff =
    if insetHalfSpacing: max(T(0.1) * spacing, radius - T(0.5) * spacing)
    else: radius
  let hh = max(T(0), halfHeight)

  # Cylinder lateral surface rings
  if hh > T(0):
    let cylH = T(2) * hh
    let nRows = max(2, int(round(cylH / spacing)) + 1)
    let circum = T(2) * T(PI) * rEff
    let nCirc = max(6, int(round(circum / spacing)))
    for ir in 0 ..< nRows:
      let y = -hh + cylH * T(ir) / T(nRows - 1)
      let phase = if (ir and 1) == 1: T(PI) / T(nCirc) else: T(0)
      for ic in 0 ..< nCirc:
        let theta = T(2) * T(PI) * T(ic) / T(nCirc) + phase
        result.add(vec3(rEff * cos(theta), y, rEff * sin(theta)))

  # Top and bottom hemispherical caps using Fibonacci sphere split
  let capPts = sampleSphereBoundary(rEff, spacing, insetHalfSpacing = false)
  let poleThresh = T(0.15) * spacing / max(rEff, T(1e-6))
  for p in capPts:
    if p.y > rEff * poleThresh:
      result.add(vec3(p.x, p.y + hh, p.z))
    elif p.y < -rEff * poleThresh:
      result.add(vec3(p.x, p.y - hh, p.z))
    elif hh == T(0):
      result.add(p)

func sampleTriangleGrid[T: SomeFloat](
  a, b, c: Vec3[T];
  spacing: T;
  dst: var seq[Vec3[T]];
) =
  let e1 = b - a
  let e2 = c - a
  let l1 = length(e1)
  let l2 = length(e2)
  let l3 = length(c - b)
  let maxL = max(l1, max(l2, l3))
  let nSteps = max(1, int(ceil(maxL / spacing)))
  let invN = T(1) / T(nSteps)
  for iu in 0 .. nSteps:
    let u = T(iu) * invN
    for iv in 0 .. (nSteps - iu):
      let v = T(iv) * invN
      let w = T(1) - u - v
      dst.add(a * w + b * u + c * v)

func deduplicateClosePoints[T: SomeFloat](
  pts: openArray[Vec3[T]];
  minDist: T;
): seq[Vec3[T]] =
  if pts.len == 0:
    return @[]
  let cellSz = max(minDist, T(1e-5))
  let invC = T(1) / cellSz
  let minD2 = minDist * minDist
  let tSize = nextPow2Boundary(max(128, pts.len * 2))
  let mask = uint32(tSize - 1)
  var buckets = newSeq[seq[int32]](tSize)
  for i in 0 ..< pts.len:
    let p = pts[i]
    let cx = int32(floor(p.x * invC))
    let cy = int32(floor(p.y * invC))
    let cz = int32(floor(p.z * invC))
    var tooClose = false
    for dz in -1'i32 .. 1'i32:
      if tooClose: break
      for dy in -1'i32 .. 1'i32:
        if tooClose: break
        for dx in -1'i32 .. 1'i32:
          let hc = hashCellBoundary(cx + dx, cy + dy, cz + dz, mask)
          for idx in buckets[hc]:
            if lengthSq(p - result[int(idx)]) < minD2:
              tooClose = true
              break
          if tooClose: break
    if not tooClose:
      let outIdx = int32(result.len)
      result.add(p)
      let hc = hashCellBoundary(cx, cy, cz, mask)
      buckets[hc].add(outIdx)

func sampleConvexShapeBoundary*[T: SomeFloat](
  shape: ConvexShape[T];
  spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]] =
  ## Samples boundary particles on any `ConvexShape[T]` in its local frame.
  case shape.kind
  of skSphere:
    return sampleSphereBoundary(shape.radius, spacing, insetHalfSpacing)
  of skBox:
    return sampleBoxBoundary(shape.halfExtents, spacing, insetHalfSpacing)
  of skCapsule:
    return sampleCapsuleBoundary(shape.halfHeight, shape.capsuleRadius, spacing, insetHalfSpacing)
  of skConvexHull:
    if shape.vertices.len == 0:
      return @[]
    var centroid = zeroVec3[T]()
    for v in shape.vertices:
      centroid = centroid + v
    centroid = centroid * (T(1) / T(shape.vertices.len))

    var rawPts: seq[Vec3[T]] = @[]
    if shape.hullTris.len > 0:
      for tri in shape.hullTris:
        let i0 = int(tri[0])
        let i1 = int(tri[1])
        let i2 = int(tri[2])
        if i0 >= 0 and i0 < shape.vertices.len and
           i1 >= 0 and i1 < shape.vertices.len and
           i2 >= 0 and i2 < shape.vertices.len:
          sampleTriangleGrid(shape.vertices[i0], shape.vertices[i1], shape.vertices[i2], spacing, rawPts)
    else:
      for v in shape.vertices:
        rawPts.add(v)

    let dedup = deduplicateClosePoints(rawPts, T(0.45) * spacing)
    if not insetHalfSpacing:
      return dedup

    let inset = T(0.5) * spacing
    let minR = T(0.1) * spacing
    result = newSeq[Vec3[T]](dedup.len)
    for i in 0 ..< dedup.len:
      let d = dedup[i] - centroid
      let dist = length(d)
      if dist > minR:
        let newDist = max(minR, dist - inset)
        result[i] = centroid + d * (newDist / dist)
      else:
        result[i] = dedup[i]

func sampleCompoundBoundary*[T: SomeFloat](
  compound: CompoundShape[T];
  spacing: T;
  insetHalfSpacing: bool = true;
): seq[Vec3[T]] =
  ## Samples all subshapes of a `CompoundShape[T]` into one combined local point
  ## array in the parent COM frame. Callers run a single `computeAkinciPsi` pass
  ## over the union so overlapping subshape joints are never double-counted (Trap #8).
  var rawPts: seq[Vec3[T]] = @[]
  for child in compound.children:
    let subPts = sampleConvexShapeBoundary(child.shape, spacing, insetHalfSpacing)
    for p in subPts:
      rawPts.add(transformPoint(child.localXf, p))
  deduplicateClosePoints(rawPts, T(0.35) * spacing)

func sampleTriMeshBoundary*[T: SomeFloat](
  mesh: StaticTriMesh[T];
  spacing: T;
): seq[Vec3[T]] =
  ## Samples static boundary particles across all triangles of `StaticTriMesh[T]`.
  assert spacing > T(0)
  var rawPts: seq[Vec3[T]] = @[]
  for tri in mesh.indices:
    let i0 = int(tri[0])
    let i1 = int(tri[1])
    let i2 = int(tri[2])
    if i0 >= 0 and i0 < mesh.verts.len and
       i1 >= 0 and i1 < mesh.verts.len and
       i2 >= 0 and i2 < mesh.verts.len:
      sampleTriangleGrid(mesh.verts[i0], mesh.verts[i1], mesh.verts[i2], spacing, rawPts)
  deduplicateClosePoints(rawPts, T(0.45) * spacing)
