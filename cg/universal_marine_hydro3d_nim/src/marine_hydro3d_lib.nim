## Pure-Nim, zero-dependency generic 3D marine hydrodynamics library over float32 and float64.
##
## Features:
## - Compact uint16 CSR convex polyhedron hull meshes with zero-allocation plane clipping
## - Exact nonlinear hydrostatics (volume, center of buoyancy, waterplane area & 2nd moments)
## - Exact analytic spherical cap hydrostatics and parallel-axis compound waterplane composition
## - Airy waves with Newton-Raphson finite-depth dispersion, Pierson-Moskowitz / JONSWAP /
##   cos^(2s) multi-directional wave spectra, Wheeler stretching, and exact du/dt kinematics
## - Dunavant 7-point (degree 5) triangle quadrature for nonlinear Froude-Krylov wrenches
## - Long-wave diffraction, 6x6 SPD Cholesky implicit added mass, Kirchhoff Coriolis-centripetal
##   (Munk moment, workless), complex-pole Prony Cummins radiation (exact ZOH + passivity check),
##   and Morison viscous drag wrenches.

import std/math

const
  MaxHullVerts* = 256
  MaxHullFaces* = 512
  MaxFaceIndices* = 2048
  MaxWaveComps* = 64
  MaxPronyTerms* = 8

type
  MarVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  MarQuat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  HullMesh*[T: SomeFloat] = object
    nv*, nf*, ni*: uint16
    verts*: array[MaxHullVerts, MarVec3[T]]
    faceOff*: array[MaxHullFaces, uint16]
    faceLen*: array[MaxHullFaces, uint8]
    indices*: array[MaxFaceIndices, uint16]

  SubmergedProps*[T: SomeFloat] = object
    volume*: T
    cb*: MarVec3[T]
    wpArea*: T
    wpCentroid*: MarVec3[T]
    wpIxx*, wpIzz*, wpIxz*: T

  WaveComp*[T: SomeFloat] = object
    amp*, omega*, k*, phase*: T
    dirX*, dirZ*: T

  MarineEnv*[T: SomeFloat] = object
    waterY*, rho*, g*, depth*: T
    nWaves*: int
    waves*: array[MaxWaveComps, WaveComp[T]]

  WaveKinematics*[T: SomeFloat] = object
    eta*: T
    vel*, accel*: MarVec3[T]
    pDyn*: T
    normal*: MarVec3[T]

  AddedMass6*[T: SomeFloat] = object
    m*: array[6, array[6, T]]

  PronyTerm*[T: SomeFloat] = object
    alpha*, beta*, c*, s*: T

  PronyState*[T: SomeFloat] = object
    zr*, zi*: array[MaxPronyTerms, T]

  MorisonParams*[T: SomeFloat] = object
    cdLin*, cdQuad*, cdAng*, areaRef*, lengthRef*: T

  MarineWrench*[T: SomeFloat] = object
    force*, torque*: MarVec3[T]

  MarineScratch*[T: SomeFloat] = object
    worldHull*: HullMesh[T]
    clipped*: HullMesh[T]
    sd*: array[MaxHullVerts, T]
    vMap*: array[MaxHullVerts, int16]
    edgeV0*: array[MaxHullVerts * 2, uint16]
    edgeV1*: array[MaxHullVerts * 2, uint16]
    edgeNew*: array[MaxHullVerts * 2, uint16]
    nEdges*: int
    capPts*: array[MaxHullVerts, uint16]
    capAng*: array[MaxHullVerts, T]
    nCap*: int

# ---------------------------------------------------------------------------
# Basic 3D Vector & Quaternion Primitives
# ---------------------------------------------------------------------------

func marVec3*[T: SomeFloat](x, y, z: T): MarVec3[T] {.inline.} =
  MarVec3[T](x: x, y: y, z: z)

func marZero*[T: SomeFloat](): MarVec3[T] {.inline.} =
  MarVec3[T](x: T(0), y: T(0), z: T(0))

func marQuat*[T: SomeFloat](x, y, z, w: T): MarQuat[T] {.inline.} =
  MarQuat[T](x: x, y: y, z: z, w: w)

func marQuatIdentity*[T: SomeFloat](): MarQuat[T] {.inline.} =
  MarQuat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func `+`*[T: SomeFloat](a, b: MarVec3[T]): MarVec3[T] {.inline.} =
  MarVec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: MarVec3[T]): MarVec3[T] {.inline.} =
  MarVec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `-`*[T: SomeFloat](a: MarVec3[T]): MarVec3[T] {.inline.} =
  MarVec3[T](x: -a.x, y: -a.y, z: -a.z)

func `*`*[T: SomeFloat](a: MarVec3[T]; s: T): MarVec3[T] {.inline.} =
  MarVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func `*`*[T: SomeFloat](s: T; a: MarVec3[T]): MarVec3[T] {.inline.} =
  MarVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func `/`*[T: SomeFloat](a: MarVec3[T]; s: T): MarVec3[T] {.inline.} =
  let invS = T(1) / s
  MarVec3[T](x: a.x * invS, y: a.y * invS, z: a.z * invS)

func marDot*[T: SomeFloat](a, b: MarVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func marCross*[T: SomeFloat](a, b: MarVec3[T]): MarVec3[T] {.inline.} =
  MarVec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x
  )

func marNormSq*[T: SomeFloat](a: MarVec3[T]): T {.inline.} =
  marDot(a, a)

func marNorm*[T: SomeFloat](a: MarVec3[T]): T {.inline.} =
  sqrt(marNormSq(a))

func marNormalize*[T: SomeFloat](a: MarVec3[T]): MarVec3[T] {.inline.} =
  let n = marNorm(a)
  if n > T(1e-30): a / n else: marVec3(T(0), T(1), T(0))

func marQuatRotate*[T: SomeFloat](q: MarQuat[T]; v: MarVec3[T]): MarVec3[T] {.inline.} =
  let qv = marVec3(q.x, q.y, q.z)
  let t = marCross(qv, v) * T(2)
  v + t * q.w + marCross(qv, t)

func marQuatRotateInv*[T: SomeFloat](q: MarQuat[T]; v: MarVec3[T]): MarVec3[T] {.inline.} =
  let qv = marVec3(-q.x, -q.y, -q.z)
  let t = marCross(qv, v) * T(2)
  v + t * q.w + marCross(qv, t)

# ---------------------------------------------------------------------------
# Hull Geometry (Compact CSR Convex Polyhedra)
# ---------------------------------------------------------------------------

func makeBoxHull*[T: SomeFloat](hx, hy, hz: T): HullMesh[T] =
  ## Creates an outward-CCW unit-centered box hull with half-extents (hx, hy, hz).
  result.nv = 8'u16
  result.nf = 6'u16
  result.ni = 24'u16
  var k = 0
  for sy in [T(-1), T(1)]:
    for c in [(T(-1), T(-1)), (T(1), T(-1)), (T(1), T(1)), (T(-1), T(1))]:
      result.verts[k] = marVec3(c[0] * hx, sy * hy, c[1] * hz)
      inc k
  const faces = [
    [0'u16, 1, 2, 3], [4'u16, 7, 6, 5],
    [0'u16, 4, 5, 1], [1'u16, 5, 6, 2],
    [2'u16, 6, 7, 3], [3'u16, 7, 4, 0]
  ]
  for fi in 0 ..< 6:
    result.faceOff[fi] = uint16(fi * 4)
    result.faceLen[fi] = 4'u8
    for j in 0 ..< 4:
      result.indices[fi * 4 + j] = faces[fi][j]

func makeCapsuleHull*[T: SomeFloat](halfH, r: T; nSeg: int = 16): HullMesh[T] =
  ## Creates an outward-CCW convex polyhedron inscribed in a Y-aligned capsule.
  ## 6 latitude rings + 2 poles: for nSeg = 16 -> 98 verts, 112 faces, 416 indices.
  let n = clamp(nSeg, 6, 24)
  let h = max(T(0), halfH)
  let rad = max(T(1e-6), r)
  var nv = 0
  result.verts[nv] = marVec3(T(0), -(h + rad), T(0)); inc nv
  let s30 = T(0.5)
  let c30 = sqrt(T(0.75))
  let ringY = [-(h + rad * c30), -(h + rad * s30), -h, h, h + rad * s30, h + rad * c30]
  let ringR = [rad * s30, rad * c30, rad, rad, rad * c30, rad * s30]
  for ri in 0 ..< 6:
    for j in 0 ..< n:
      let ang = T(2.0 * PI) * T(j) / T(n)
      result.verts[nv] = marVec3(ringR[ri] * cos(ang), ringY[ri], ringR[ri] * sin(ang))
      inc nv
  let topPole = uint16(nv)
  result.verts[nv] = marVec3(T(0), h + rad, T(0)); inc nv
  result.nv = uint16(nv)

  var nf = 0
  var ni = 0
  for j in 0 ..< n:
    let jn = (j + 1) mod n
    result.faceOff[nf] = uint16(ni)
    result.faceLen[nf] = 3'u8
    result.indices[ni] = 0'u16
    result.indices[ni + 1] = uint16(1 + j)
    result.indices[ni + 2] = uint16(1 + jn)
    ni += 3; inc nf
  for ri in 0 ..< 5:
    let b0 = 1 + ri * n
    let b1 = 1 + (ri + 1) * n
    for j in 0 ..< n:
      let jn = (j + 1) mod n
      result.faceOff[nf] = uint16(ni)
      result.faceLen[nf] = 4'u8
      result.indices[ni] = uint16(b0 + j)
      result.indices[ni + 1] = uint16(b1 + j)
      result.indices[ni + 2] = uint16(b1 + jn)
      result.indices[ni + 3] = uint16(b0 + jn)
      ni += 4; inc nf
  let bTop = 1 + 5 * n
  for j in 0 ..< n:
    let jn = (j + 1) mod n
    result.faceOff[nf] = uint16(ni)
    result.faceLen[nf] = 3'u8
    result.indices[ni] = topPole
    result.indices[ni + 1] = uint16(bTop + jn)
    result.indices[ni + 2] = uint16(bTop + j)
    ni += 3; inc nf
  result.nf = uint16(nf)
  result.ni = uint16(ni)

func hullVolumeAndCentroid*[T: SomeFloat](h: HullMesh[T]): tuple[volume: T, centroid: MarVec3[T]] =
  ## Exact signed volume and centroid of a closed outward-CCW polyhedron via tetrahedron fan.
  if h.nv < 4'u16 or h.nf < 4'u16:
    return (T(0), marZero[T]())
  let refP = h.verts[0]
  var v6 = T(0)
  var cSum = marZero[T]()
  for fi in 0 ..< int(h.nf):
    let off = int(h.faceOff[fi])
    let n = int(h.faceLen[fi])
    if n < 3: continue
    let a = h.verts[int(h.indices[off])] - refP
    for j in 1 ..< n - 1:
      let b = h.verts[int(h.indices[off + j])] - refP
      let c = h.verts[int(h.indices[off + j + 1])] - refP
      let dv6 = marDot(a, marCross(b, c))
      v6 += dv6
      cSum = cSum + (a + b + c) * dv6
  let vol = v6 / T(6)
  if abs(vol) <= T(1e-30):
    return (T(0), marZero[T]())
  (vol, refP + cSum / (T(4) * v6))

func makeHullFromTris*[T: SomeFloat](
  verts: openArray[MarVec3[T]];
  tris: openArray[array[3, int32]]
): HullMesh[T] =
  ## Builds a compact CSR HullMesh from vertices and triangle index triples.
  ## If tris is empty, constructs the bounding box hull of verts.
  if verts.len == 0:
    return HullMesh[T]()
  if tris.len == 0:
    var lo = verts[0]
    var hi = verts[0]
    for i in 1 ..< verts.len:
      lo.x = min(lo.x, verts[i].x); lo.y = min(lo.y, verts[i].y); lo.z = min(lo.z, verts[i].z)
      hi.x = max(hi.x, verts[i].x); hi.y = max(hi.y, verts[i].y); hi.z = max(hi.z, verts[i].z)
    let hx = max(T(1e-4), T(0.5) * (hi.x - lo.x))
    let hy = max(T(1e-4), T(0.5) * (hi.y - lo.y))
    let hz = max(T(1e-4), T(0.5) * (hi.z - lo.z))
    let cen = (lo + hi) * T(0.5)
    result = makeBoxHull(hx, hy, hz)
    for i in 0 ..< int(result.nv):
      result.verts[i] = result.verts[i] + cen
    return result

  let nv = min(verts.len, MaxHullVerts)
  result.nv = uint16(nv)
  for i in 0 ..< nv:
    result.verts[i] = verts[i]
  var nf = 0
  var ni = 0
  for ti in 0 ..< tris.len:
    if nf >= MaxHullFaces or ni + 3 > MaxFaceIndices:
      break
    let a = tris[ti][0]
    let b = tris[ti][1]
    let c = tris[ti][2]
    if a < 0 or b < 0 or c < 0 or int(a) >= nv or int(b) >= nv or int(c) >= nv:
      continue
    result.faceOff[nf] = uint16(ni)
    result.faceLen[nf] = 3'u8
    result.indices[ni] = uint16(a)
    result.indices[ni + 1] = uint16(b)
    result.indices[ni + 2] = uint16(c)
    ni += 3
    inc nf
  result.nf = uint16(nf)
  result.ni = uint16(ni)
  # Ensure outward-CCW winding if input triangles were inward-wound
  let (vol, _) = hullVolumeAndCentroid(result)
  if vol < T(0):
    for fi in 0 ..< int(result.nf):
      let off = int(result.faceOff[fi])
      let tmp = result.indices[off + 1]
      result.indices[off + 1] = result.indices[off + 2]
      result.indices[off + 2] = tmp

func transformHullInto*[T: SomeFloat](
  dst: var HullMesh[T]; src: HullMesh[T]; q: MarQuat[T]; pos: MarVec3[T]
) =
  ## Transforms src into dst using rigid pose (q, pos) with zero allocations.
  dst.nv = src.nv
  dst.nf = src.nf
  dst.ni = src.ni
  for i in 0 ..< int(src.nv):
    dst.verts[i] = marQuatRotate(q, src.verts[i]) + pos
  for i in 0 ..< int(src.nf):
    dst.faceOff[i] = src.faceOff[i]
    dst.faceLen[i] = src.faceLen[i]
  for i in 0 ..< int(src.ni):
    dst.indices[i] = src.indices[i]

# ---------------------------------------------------------------------------
# Hydrostatics (Zero-Alloc Convex Clipping, Analytic Sphere, Compound Combine)
# ---------------------------------------------------------------------------

func findOrAddClipEdge[T: SomeFloat](
  s: var MarineScratch[T];
  src: HullMesh[T];
  u, v: uint16;
  du, dv: T
): uint16 =
  let a = min(u, v)
  let b = max(u, v)
  for i in 0 ..< s.nEdges:
    if s.edgeV0[i] == a and s.edgeV1[i] == b:
      return s.edgeNew[i]
  let denom = du - dv
  let t = if abs(denom) > T(1e-30): clamp(du / denom, T(0), T(1)) else: T(0.5)
  let p = src.verts[int(u)] + (src.verts[int(v)] - src.verts[int(u)]) * t
  if int(s.clipped.nv) >= MaxHullVerts:
    return uint16(MaxHullVerts - 1)
  let nid = s.clipped.nv
  s.clipped.verts[int(nid)] = p
  inc s.clipped.nv
  if s.nEdges < s.edgeV0.len:
    s.edgeV0[s.nEdges] = a
    s.edgeV1[s.nEdges] = b
    s.edgeNew[s.nEdges] = nid
    inc s.nEdges
  nid

func clipHullBelowPlane*[T: SomeFloat](
  src: HullMesh[T];
  n: MarVec3[T];
  d: T;
  s: var MarineScratch[T]
): SubmergedProps[T] =
  ## Clips convex polyhedron src to half-space dot(n, x) <= d into s.clipped (zero allocs).
  ## When partially submerged, appends the waterplane cap as the last face of s.clipped.
  let eps = when T is float64: T(1e-12) else: T(1e-6)
  s.clipped.nv = 0'u16
  s.clipped.nf = 0'u16
  s.clipped.ni = 0'u16
  s.nEdges = 0
  s.nCap = 0

  var allIn = true
  var allOut = true
  for i in 0 ..< int(src.nv):
    let sd = marDot(n, src.verts[i]) - d
    s.sd[i] = sd
    if sd > eps: allIn = false
    if sd < -eps: allOut = false
    s.vMap[i] = -1'i16

  if allOut:
    return SubmergedProps[T]()

  if allIn:
    s.clipped.nv = src.nv
    s.clipped.nf = src.nf
    s.clipped.ni = src.ni
    for i in 0 ..< int(src.nv): s.clipped.verts[i] = src.verts[i]
    for i in 0 ..< int(src.nf):
      s.clipped.faceOff[i] = src.faceOff[i]
      s.clipped.faceLen[i] = src.faceLen[i]
    for i in 0 ..< int(src.ni): s.clipped.indices[i] = src.indices[i]
    let (vol, cen) = hullVolumeAndCentroid(s.clipped)
    return SubmergedProps[T](volume: max(T(0), vol), cb: cen)

  for i in 0 ..< int(src.nv):
    if s.sd[i] <= eps and int(s.clipped.nv) < MaxHullVerts:
      s.vMap[i] = int16(s.clipped.nv)
      s.clipped.verts[int(s.clipped.nv)] = src.verts[i]
      inc s.clipped.nv

  var faceBuf: array[64, uint16]
  for fi in 0 ..< int(src.nf):
    let off = int(src.faceOff[fi])
    let fn = int(src.faceLen[fi])
    var outN = 0
    for j in 0 ..< fn:
      let u = src.indices[off + j]
      let v = src.indices[off + ((j + 1) mod fn)]
      let du = s.sd[int(u)]
      let dv = s.sd[int(v)]
      let uIn = du <= eps
      let vIn = dv <= eps
      if uIn:
        let mu = uint16(s.vMap[int(u)])
        if outN < 64 and (outN == 0 or faceBuf[outN - 1] != mu):
          faceBuf[outN] = mu; inc outN
        if abs(du) <= eps:
          var dup = false
          for ci in 0 ..< s.nCap:
            if s.capPts[ci] == mu: dup = true; break
          if not dup and s.nCap < MaxHullVerts:
            s.capPts[s.nCap] = mu; inc s.nCap
      if uIn != vIn:
        let mid = findOrAddClipEdge(s, src, u, v, du, dv)
        if outN < 64 and (outN == 0 or faceBuf[outN - 1] != mid):
          faceBuf[outN] = mid; inc outN
        var dup = false
        for ci in 0 ..< s.nCap:
          if s.capPts[ci] == mid: dup = true; break
        if not dup and s.nCap < MaxHullVerts:
          s.capPts[s.nCap] = mid; inc s.nCap
    if outN > 1 and faceBuf[outN - 1] == faceBuf[0]:
      dec outN
    if outN >= 3 and int(s.clipped.nf) < MaxHullFaces and int(s.clipped.ni) + outN <= MaxFaceIndices:
      let fIdx = int(s.clipped.nf)
      s.clipped.faceOff[fIdx] = s.clipped.ni
      s.clipped.faceLen[fIdx] = uint8(outN)
      for j in 0 ..< outN:
        s.clipped.indices[int(s.clipped.ni)] = faceBuf[j]
        inc s.clipped.ni
      inc s.clipped.nf

  var wpArea = T(0)
  var wpCen = marZero[T]()
  var wpIxx = T(0)
  var wpIzz = T(0)
  var wpIxz = T(0)

  if s.nCap >= 3:
    var avg = marZero[T]()
    for i in 0 ..< s.nCap:
      avg = avg + s.clipped.verts[int(s.capPts[i])]
    avg = avg / T(s.nCap)
    let refAxis = if abs(n.x) < T(0.9): marVec3(T(1), T(0), T(0)) else: marVec3(T(0), T(0), T(1))
    let t1 = marNormalize(marCross(refAxis, n))
    let t2 = marCross(n, t1)
    for i in 0 ..< s.nCap:
      let r = s.clipped.verts[int(s.capPts[i])] - avg
      s.capAng[i] = arctan2(marDot(r, t2), marDot(r, t1))
    for i in 1 ..< s.nCap:
      let kp = s.capPts[i]
      let ka = s.capAng[i]
      var j = i - 1
      while j >= 0 and s.capAng[j] > ka:
        s.capPts[j + 1] = s.capPts[j]
        s.capAng[j + 1] = s.capAng[j]
        dec j
      s.capPts[j + 1] = kp
      s.capAng[j + 1] = ka

    if int(s.clipped.nf) < MaxHullFaces and int(s.clipped.ni) + s.nCap <= MaxFaceIndices:
      let fIdx = int(s.clipped.nf)
      s.clipped.faceOff[fIdx] = s.clipped.ni
      s.clipped.faceLen[fIdx] = uint8(min(s.nCap, 255))
      for i in 0 ..< min(s.nCap, 255):
        s.clipped.indices[int(s.clipped.ni)] = s.capPts[i]
        inc s.clipped.ni
      inc s.clipped.nf

    let p0 = s.clipped.verts[int(s.capPts[0])]
    var aSum = T(0)
    var cSum = marZero[T]()
    for i in 1 ..< s.nCap - 1:
      let p1 = s.clipped.verts[int(s.capPts[i])]
      let p2 = s.clipped.verts[int(s.capPts[i + 1])]
      let da = T(0.5) * marDot(marCross(p1 - p0, p2 - p0), n)
      aSum += da
      cSum = cSum + (p0 + p1 + p2) * (da / T(3))
    wpArea = aSum
    if wpArea > T(1e-30):
      wpCen = cSum / wpArea
      for i in 1 ..< s.nCap - 1:
        let q0 = s.clipped.verts[int(s.capPts[0])] - wpCen
        let q1 = s.clipped.verts[int(s.capPts[i])] - wpCen
        let q2 = s.clipped.verts[int(s.capPts[i + 1])] - wpCen
        let da = T(0.5) * marDot(marCross(q1 - q0, q2 - q0), n)
        wpIxx += (da / T(6)) * (q0.z*q0.z + q1.z*q1.z + q2.z*q2.z + q0.z*q1.z + q1.z*q2.z + q2.z*q0.z)
        wpIzz += (da / T(6)) * (q0.x*q0.x + q1.x*q1.x + q2.x*q2.x + q0.x*q1.x + q1.x*q2.x + q2.x*q0.x)
        wpIxz += (da / T(12)) * (T(2)*(q0.x*q0.z + q1.x*q1.z + q2.x*q2.z) +
                                 q0.x*q1.z + q1.x*q0.z + q1.x*q2.z + q2.x*q1.z + q2.x*q0.z + q0.x*q2.z)

  let (vol, cen) = hullVolumeAndCentroid(s.clipped)
  SubmergedProps[T](
    volume: max(T(0), vol), cb: cen,
    wpArea: wpArea, wpCentroid: wpCen,
    wpIxx: wpIxx, wpIzz: wpIzz, wpIxz: wpIxz
  )

func computeSubmergedProps*[T: SomeFloat](
  hullLocal: HullMesh[T];
  q: MarQuat[T];
  pos: MarVec3[T];
  nPlane: MarVec3[T];
  dPlane: T;
  s: var MarineScratch[T]
): SubmergedProps[T] =
  ## Transforms hullLocal by (q, pos) into s.worldHull and clips below dot(nPlane, x) <= dPlane.
  transformHullInto(s.worldHull, hullLocal, q, pos)
  clipHullBelowPlane(s.worldHull, nPlane, dPlane, s)

func computeAnalyticSphereSubmergedProps*[T: SomeFloat](
  center: MarVec3[T]; radius: T; nPlane: MarVec3[T]; dPlane: T
): SubmergedProps[T] =
  ## Exact analytic submerged cap of sphere(center, radius) below dot(nPlane, x) <= dPlane.
  let r = max(T(0), radius)
  if r <= T(0):
    return SubmergedProps[T]()
  let sd = marDot(nPlane, center) - dPlane
  let h = clamp(r - sd, T(0), T(2) * r)
  if h <= T(0):
    return SubmergedProps[T]()
  let vol = (T(PI) * h * h / T(3)) * (T(3) * r - h)
  let offsetAlongMinusN =
    if h >= T(2) * r: T(0)
    else: (T(3) * (T(2) * r - h) * (T(2) * r - h)) / (T(4) * (T(3) * r - h))
  let cb = center - nPlane * offsetAlongMinusN
  let rWpSq = max(T(0), h * (T(2) * r - h))
  let wpArea = T(PI) * rWpSq
  let wpI = T(0.25) * T(PI) * rWpSq * rWpSq
  let wpCen = center - nPlane * sd
  SubmergedProps[T](
    volume: vol, cb: cb,
    wpArea: wpArea, wpCentroid: wpCen,
    wpIxx: wpI, wpIzz: wpI, wpIxz: T(0)
  )

func combineSubmergedProps*[T: SomeFloat](a, b: SubmergedProps[T]): SubmergedProps[T] =
  ## Combines two disjoint submerged hull parts using volume-weighted CB and parallel-axis waterplane moments.
  let vTot = a.volume + b.volume
  let cb =
    if vTot > T(1e-30): (a.cb * a.volume + b.cb * b.volume) / vTot
    else: marZero[T]()
  let aTot = a.wpArea + b.wpArea
  var wpCen = marZero[T]()
  var wpIxx = T(0)
  var wpIzz = T(0)
  var wpIxz = T(0)
  if aTot > T(1e-30):
    wpCen = (a.wpCentroid * a.wpArea + b.wpCentroid * b.wpArea) / aTot
    let dax = a.wpCentroid.x - wpCen.x
    let daz = a.wpCentroid.z - wpCen.z
    let dbx = b.wpCentroid.x - wpCen.x
    let dbz = b.wpCentroid.z - wpCen.z
    wpIxx = a.wpIxx + a.wpArea * daz * daz + b.wpIxx + b.wpArea * dbz * dbz
    wpIzz = a.wpIzz + a.wpArea * dax * dax + b.wpIzz + b.wpArea * dbx * dbx
    wpIxz = a.wpIxz + a.wpArea * dax * daz + b.wpIxz + b.wpArea * dbx * dbz
  SubmergedProps[T](
    volume: vTot, cb: cb,
    wpArea: aTot, wpCentroid: wpCen,
    wpIxx: wpIxx, wpIzz: wpIzz, wpIxz: wpIxz
  )

# ---------------------------------------------------------------------------
# Airy Waves, Finite-Depth Dispersion, PM/JONSWAP Directional Spectra & Wheeler
# ---------------------------------------------------------------------------

func solveDispersionNewton*[T: SomeFloat](omega, depth, g: T): T =
  ## Solves omega^2 = g * k * tanh(k * depth) via Fenton-McKee guess + Newton-Raphson.
  if omega <= T(0) or g <= T(0):
    return T(0)
  let k0 = (omega * omega) / g
  if depth <= T(0) or k0 * depth > T(25):
    return k0
  var k = k0 / pow(tanh(pow(k0 * depth, T(0.75))), T(2.0 / 3.0))
  let tol = when T is float64: T(1e-14) else: T(1e-6)
  for _ in 0 ..< 10:
    let kh = k * depth
    let th = tanh(kh)
    let f = g * k * th - omega * omega
    let sech2 = T(1) - th * th
    let df = g * (th + kh * sech2)
    if abs(df) <= T(1e-30):
      break
    let step = f / df
    k -= step
    if abs(step) <= tol * max(T(1), k):
      break
  max(T(0), k)

func initMarineEnv*[T: SomeFloat](
  waterY = T(0); rho = T(1025); g = T(9.81); depth = T(1e6)
): MarineEnv[T] =
  MarineEnv[T](waterY: waterY, rho: rho, g: g, depth: depth, nWaves: 0)

func addAiryWave*[T: SomeFloat](
  env: var MarineEnv[T]; amp, omega, phase: T; dirX = T(1); dirZ = T(0)
): int {.discardable.} =
  ## Appends a linear Airy wave component; returns its index or -1 if full.
  if env.nWaves >= MaxWaveComps:
    return -1
  let dLen = sqrt(dirX * dirX + dirZ * dirZ)
  let ux = if dLen > T(1e-30): dirX / dLen else: T(1)
  let uz = if dLen > T(1e-30): dirZ / dLen else: T(0)
  let k = solveDispersionNewton(omega, env.depth, env.g)
  result = env.nWaves
  env.waves[result] = WaveComp[T](
    amp: amp, omega: omega, k: k, phase: phase, dirX: ux, dirZ: uz
  )
  inc env.nWaves

func nextPhase01(state: var uint64): float64 {.inline.} =
  state += 0x9E3779B97F4A7C15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xBF58476D1CE4E5B9'u64
  z = (z xor (z shr 27)) * 0x94D049BB133111EB'u64
  z = z xor (z shr 31)
  float64(z shr 11) * (1.0 / 9007199254740992.0)

func jonswapSpectralShape[T: SomeFloat](omega, wp, gamma: T): T =
  ## Unnormalized JONSWAP spectral density S(omega); reduces to PM when gamma == 1.
  if omega <= T(1e-12):
    return T(0)
  let r = wp / omega
  let r4 = r * r * r * r
  let pm = pow(omega, T(-5)) * exp(T(-1.25) * r4)
  if gamma <= T(1.000001):
    return pm
  let sigma = if omega <= wp: T(0.07) else: T(0.09)
  let d = (omega - wp) / (sigma * wp)
  let peakBoost = pow(gamma, exp(T(-0.5) * d * d))
  pm * peakBoost

func addPiersonMoskowitzSpectrum*[T: SomeFloat](
  env: var MarineEnv[T];
  hs, tp: T;
  nComps: int = 16;
  dirX = T(1);
  dirZ = T(0);
  seed: uint64 = 0x5EED1234'u64
) =
  ## Synthesizes a unidirectional Pierson-Moskowitz sea state normalized to exact H_s variance.
  let avail = MaxWaveComps - env.nWaves
  let n = clamp(nComps, 1, avail)
  if n <= 0 or hs <= T(0) or tp <= T(0):
    return
  let wp = T(2.0 * PI) / tp
  let wMin = T(0.4) * wp
  let wMax = T(3.2) * wp
  let dw = (wMax - wMin) / T(n)
  var weights: array[MaxWaveComps, T]
  var wSum = T(0)
  for i in 0 ..< n:
    let wi = wMin + (T(i) + T(0.5)) * dw
    let s = jonswapSpectralShape(wi, wp, T(1)) * dw
    weights[i] = s
    wSum += s
  if wSum <= T(1e-30):
    return
  let m0Target = (hs * hs) / T(16)
  var rng = seed
  for i in 0 ..< n:
    let wi = wMin + (T(i) + T(0.5)) * dw
    let varI = m0Target * (weights[i] / wSum)
    let amp = sqrt(T(2) * varI)
    let ph = T(2.0 * PI * nextPhase01(rng))
    discard addAiryWave(env, amp, wi, ph, dirX, dirZ)

func addJonswapSpectrum*[T: SomeFloat](
  env: var MarineEnv[T];
  hs, tp: T;
  gamma: T = T(3.3);
  nComps: int = 16;
  dirX = T(1);
  dirZ = T(0);
  seed: uint64 = 0x5EED1234'u64
) =
  ## Synthesizes a unidirectional JONSWAP sea state normalized to exact H_s variance.
  let avail = MaxWaveComps - env.nWaves
  let n = clamp(nComps, 1, avail)
  if n <= 0 or hs <= T(0) or tp <= T(0):
    return
  let wp = T(2.0 * PI) / tp
  let wMin = T(0.4) * wp
  let wMax = T(3.2) * wp
  let dw = (wMax - wMin) / T(n)
  var weights: array[MaxWaveComps, T]
  var wSum = T(0)
  for i in 0 ..< n:
    let wi = wMin + (T(i) + T(0.5)) * dw
    let s = jonswapSpectralShape(wi, wp, max(T(1), gamma)) * dw
    weights[i] = s
    wSum += s
  if wSum <= T(1e-30):
    return
  let m0Target = (hs * hs) / T(16)
  var rng = seed
  for i in 0 ..< n:
    let wi = wMin + (T(i) + T(0.5)) * dw
    let varI = m0Target * (weights[i] / wSum)
    let amp = sqrt(T(2) * varI)
    let ph = T(2.0 * PI * nextPhase01(rng))
    discard addAiryWave(env, amp, wi, ph, dirX, dirZ)

func addDirectionalJonswapSpectrum*[T: SomeFloat](
  env: var MarineEnv[T];
  hs, tp: T;
  gamma: T = T(3.3);
  nFreq: int = 16;
  nDir: int = 4;
  meanDirRad: T = T(0);
  spreadS: T = T(2);
  seed: uint64 = 0x5EED1234'u64
) =
  ## Synthesizes a 3D multi-directional JONSWAP sea with cos^(2s)(dtheta/2) spreading,
  ## normalized so sum(0.5 * amp_i^2) == (H_s / 4)^2 exactly.
  let avail = MaxWaveComps - env.nWaves
  if avail <= 0 or hs <= T(0) or tp <= T(0):
    return
  let nd = clamp(nDir, 1, min(avail, 16))
  let nf = clamp(nFreq, 1, avail div nd)
  let total = nf * nd
  let wp = T(2.0 * PI) / tp
  let wMin = T(0.4) * wp
  let wMax = T(3.2) * wp
  let dw = (wMax - wMin) / T(nf)
  var weights: array[MaxWaveComps, T]
  var omegas: array[MaxWaveComps, T]
  var thetas: array[MaxWaveComps, T]
  var wSum = T(0)
  var idx = 0
  let sExp = max(T(0), spreadS)
  for fi in 0 ..< nf:
    let wi = wMin + (T(fi) + T(0.5)) * dw
    let sf = jonswapSpectralShape(wi, wp, max(T(1), gamma)) * dw
    for di in 0 ..< nd:
      let dTheta =
        if nd == 1: T(0)
        else: T(-0.5 * PI) + T(PI) * (T(di) + T(0.5)) / T(nd)
      let cHalf = max(T(0), cos(T(0.5) * dTheta))
      let sd = pow(cHalf, T(2) * sExp)
      let wVal = sf * sd
      weights[idx] = wVal
      omegas[idx] = wi
      thetas[idx] = meanDirRad + dTheta
      wSum += wVal
      inc idx
  if wSum <= T(1e-30):
    return
  let m0Target = (hs * hs) / T(16)
  var rng = seed
  for k in 0 ..< total:
    let varK = m0Target * (weights[k] / wSum)
    let amp = sqrt(T(2) * varK)
    let ph = T(2.0 * PI * nextPhase01(rng))
    discard addAiryWave(env, amp, omegas[k], ph, cos(thetas[k]), sin(thetas[k]))

func evalWaveSurface*[T: SomeFloat](
  env: MarineEnv[T]; x, z, t: T
): tuple[eta, dEtaDx, dEtaDz: T, normal: MarVec3[T]] =
  ## Evaluates free-surface elevation eta(x, z, t), slope, and upward unit normal.
  var eta = T(0)
  var gx = T(0)
  var gz = T(0)
  for i in 0 ..< env.nWaves:
    let w = env.waves[i]
    let th = w.k * (w.dirX * x + w.dirZ * z) - w.omega * t + w.phase
    let s = sin(th)
    eta += w.amp * cos(th)
    gx -= w.amp * w.k * s * w.dirX
    gz -= w.amp * w.k * s * w.dirZ
  let n = marNormalize(marVec3(-gx, T(1), -gz))
  (eta, gx, gz, n)

func wheelerZ*[T: SomeFloat](y, waterY, eta, depth: T): T {.inline.} =
  ## Wheeler stretching coordinate zEff <= 0 mapping [waterY - depth, waterY + eta] -> [-depth, 0].
  let zPhys = y - waterY
  if depth <= T(0) or depth > T(1e5):
    min(T(0), zPhys - eta)
  else:
    let denom = max(T(1e-6), depth + eta)
    clamp(depth * (zPhys - eta) / denom, -depth, T(0))

func evalWaveKinematics*[T: SomeFloat](
  env: MarineEnv[T]; p: MarVec3[T]; t: T; useWheeler: bool = true
): WaveKinematics[T] =
  ## Evaluates wave elevation, orbital velocity u, local acceleration du/dt, dynamic pressure pDyn, and normal.
  let surf = evalWaveSurface(env, p.x, p.z, t)
  let zEff =
    if useWheeler: wheelerZ(p.y, env.waterY, surf.eta, env.depth)
    else: min(T(0), p.y - env.waterY)
  var vel = marZero[T]()
  var acc = marZero[T]()
  var pDyn = T(0)
  for i in 0 ..< env.nWaves:
    let w = env.waves[i]
    let th = w.k * (w.dirX * p.x + w.dirZ * p.z) - w.omega * t + w.phase
    let c = cos(th)
    let s = sin(th)
    var fp, fh, fv: T
    if env.depth <= T(0) or w.k * env.depth > T(20):
      let e = exp(w.k * zEff)
      fp = e; fh = e; fv = e
    else:
      let kh = w.k * env.depth
      let kz = w.k * (zEff + env.depth)
      let chH = cosh(kh)
      let shH = sinh(kh)
      fp = cosh(kz) / chH
      fh = cosh(kz) / shH
      fv = sinh(kz) / shH
    pDyn += env.rho * env.g * w.amp * fp * c
    let vh = w.omega * w.amp * fh * c
    let vv = w.omega * w.amp * fv * s
    vel.x += vh * w.dirX
    vel.y += vv
    vel.z += vh * w.dirZ
    let ah = w.omega * w.omega * w.amp * fh * s
    let av = -w.omega * w.omega * w.amp * fv * c
    acc.x += ah * w.dirX
    acc.y += av
    acc.z += ah * w.dirZ
  WaveKinematics[T](eta: surf.eta, vel: vel, accel: acc, pDyn: pDyn, normal: surf.normal)

# ---------------------------------------------------------------------------
# Froude-Krylov (Dunavant 7-Point Degree-5 Quadrature) & Long-Wave Diffraction
# ---------------------------------------------------------------------------

const
  Dun7W = [
    0.225,
    0.13239415278850618, 0.13239415278850618, 0.13239415278850618,
    0.12593918054482715, 0.12593918054482715, 0.12593918054482715
  ]
  Dun7B = [
    [1.0/3.0, 1.0/3.0, 1.0/3.0],
    [0.05971587178976989, 0.47014206410511505, 0.47014206410511505],
    [0.47014206410511505, 0.05971587178976989, 0.47014206410511505],
    [0.47014206410511505, 0.47014206410511505, 0.05971587178976989],
    [0.79742698535308732, 0.10128650732345633, 0.10128650732345633],
    [0.10128650732345633, 0.79742698535308732, 0.10128650732345633],
    [0.10128650732345633, 0.10128650732345633, 0.79742698535308732]
  ]

func computeFroudeKrylovWrench*[T: SomeFloat](
  clipped: HullMesh[T];
  env: MarineEnv[T];
  t: T;
  refP: MarVec3[T];
  skipLastFaceCap: bool = true;
  useWheeler: bool = true
): MarineWrench[T] =
  ## Integrates dynamic wave pressure -pDyn * n dA over submerged wetted faces via Dunavant 7-pt quadrature.
  if env.nWaves == 0 or clipped.nf == 0'u16:
    return MarineWrench[T]()
  var fTot = marZero[T]()
  var tauTot = marZero[T]()
  let nFaces = if skipLastFaceCap and clipped.nf > 0'u16: int(clipped.nf) - 1 else: int(clipped.nf)
  for fi in 0 ..< nFaces:
    let off = int(clipped.faceOff[fi])
    let fn = int(clipped.faceLen[fi])
    if fn < 3: continue
    let p0 = clipped.verts[int(clipped.indices[off])]
    for j in 1 ..< fn - 1:
      let p1 = clipped.verts[int(clipped.indices[off + j])]
      let p2 = clipped.verts[int(clipped.indices[off + j + 1])]
      let cr = marCross(p1 - p0, p2 - p0)
      let area2 = marNorm(cr)
      if area2 <= T(1e-30): continue
      let nOut = cr / area2
      let area = T(0.5) * area2
      for q in 0 ..< 7:
        let qp = p0 * T(Dun7B[q][0]) + p1 * T(Dun7B[q][1]) + p2 * T(Dun7B[q][2])
        let kin = evalWaveKinematics(env, qp, t, useWheeler)
        let df = nOut * (-kin.pDyn * area * T(Dun7W[q]))
        fTot = fTot + df
        tauTot = tauTot + marCross(qp - refP, df)
  MarineWrench[T](force: fTot, torque: tauTot)

func computeLongWaveDiffractionForce*[T: SomeFloat](
  aEff: AddedMass6[T]; accelBody: MarVec3[T]
): MarVec3[T] =
  ## Computes long-wave diffraction force A_11 * (du/dt)_body in body frame.
  marVec3(
    aEff.m[0][0] * accelBody.x + aEff.m[0][1] * accelBody.y + aEff.m[0][2] * accelBody.z,
    aEff.m[1][0] * accelBody.x + aEff.m[1][1] * accelBody.y + aEff.m[1][2] * accelBody.z,
    aEff.m[2][0] * accelBody.x + aEff.m[2][1] * accelBody.y + aEff.m[2][2] * accelBody.z
  )

# ---------------------------------------------------------------------------
# 6x6 Added Mass, Kirchhoff Coriolis-Centripetal & SPD Cholesky Solver
# ---------------------------------------------------------------------------

func zeroAddedMass*[T: SomeFloat](): AddedMass6[T] {.inline.} =
  AddedMass6[T]()

func diagonalAddedMass*[T: SomeFloat](
  a11, a22, a33, a44, a55, a66: T
): AddedMass6[T] {.inline.} =
  result.m[0][0] = a11
  result.m[1][1] = a22
  result.m[2][2] = a33
  result.m[3][3] = a44
  result.m[4][4] = a55
  result.m[5][5] = a66

func sphereAddedMass*[T: SomeFloat](rho, radius: T): AddedMass6[T] {.inline.} =
  ## Exact potential-flow added mass of a submerged sphere: A_ii = 0.5 * rho * (4/3 pi R^3).
  let r = max(T(0), radius)
  let a = T(0.5) * rho * (T(4.0 / 3.0 * PI) * r * r * r)
  diagonalAddedMass(a, a, a, T(0), T(0), T(0))

func kirchhoffCoriolisWrench*[T: SomeFloat](
  a: AddedMass6[T]; vBody, wBody: MarVec3[T]
): MarineWrench[T] =
  ## Returns -C_A(nu) * nu in body frame (Fossen 2011 Eq. 6.43), ready to add to RHS
  ## of (M_b + A) * nuDot = tau + kirchhoffCoriolisWrench(A, v, w).
  ## Strictly workless: dot(vBody, force) + dot(wBody, torque) == 0.
  let nu = [vBody.x, vBody.y, vBody.z, wBody.x, wBody.y, wBody.z]
  var pA: array[6, T]
  for i in 0 ..< 6:
    var s = T(0)
    for j in 0 ..< 6:
      s += a.m[i][j] * nu[j]
    pA[i] = s
  let pA1 = marVec3(pA[0], pA[1], pA[2])
  let pA2 = marVec3(pA[3], pA[4], pA[5])
  MarineWrench[T](
    force: marCross(pA1, wBody),
    torque: marCross(pA1, vBody) + marCross(pA2, wBody)
  )

func solveAddedMass6x6Cholesky*[T: SomeFloat](
  mPlusA: AddedMass6[T]; rhs: array[6, T]
): array[6, T] =
  ## Solves 6x6 symmetric positive-definite system (M + A) * x = rhs via L * L^T Cholesky.
  var L: array[6, array[6, T]]
  for i in 0 ..< 6:
    for j in 0 .. i:
      var sum = mPlusA.m[i][j]
      for k in 0 ..< j:
        sum -= L[i][k] * L[j][k]
      if i == j:
        L[i][j] = sqrt(max(T(1e-30), sum))
      else:
        L[i][j] = sum / L[j][j]
  var y: array[6, T]
  for i in 0 ..< 6:
    var sum = rhs[i]
    for k in 0 ..< i:
      sum -= L[i][k] * y[k]
    y[i] = sum / L[i][i]
  for i in countdown(5, 0):
    var sum = y[i]
    for k in i + 1 ..< 6:
      sum -= L[k][i] * result[k]
    result[i] = sum / L[i][i]

# ---------------------------------------------------------------------------
# Complex-Pole Prony Cummins Radiation Memory (Exact ZOH) & Passivity Check
# ---------------------------------------------------------------------------

func stepPronyZOH*[T: SomeFloat](
  st: var PronyState[T]; terms: openArray[PronyTerm[T]]; v, dt: T
): T =
  ## Advances zDot = (-alpha + i*beta)*z + v via exact zero-order hold over dt
  ## for K(t) = sum exp(-alpha*t) * (c*cos(beta*t) + s*sin(beta*t)),
  ## returning radiation damping force F_rad = -int_0^t K(t-tau) v(tau) dtau.
  var fRad = T(0)
  let n = min(terms.len, MaxPronyTerms)
  for m in 0 ..< n:
    let a = terms[m].alpha
    let b = terms[m].beta
    let p2 = a * a + b * b
    if p2 <= T(1e-30):
      continue
    let e = exp(-a * dt)
    let er = e * cos(b * dt)
    let ei = e * sin(b * dt)
    let dr = er - T(1)
    let di = ei
    let gr = (-a * dr + b * di) / p2
    let gi = (-a * di - b * dr) / p2
    let zrOld = st.zr[m]
    let ziOld = st.zi[m]
    let zrNew = er * zrOld - ei * ziOld + gr * v
    let ziNew = ei * zrOld + er * ziOld + gi * v
    st.zr[m] = zrNew
    st.zi[m] = ziNew
    fRad -= terms[m].c * zrNew + terms[m].s * ziNew
  fRad

func checkPronyPassivity*[T: SomeFloat](
  terms: openArray[PronyTerm[T]]; omegaMax: T; nSamples: int = 2000
): tuple[passive: bool, minB: T] =
  ## Checks B(omega) = Re(K_hat(i*omega)) >= 0 on [0, omegaMax] and alpha_m > 0.
  if terms.len == 0:
    return (true, T(0))
  for m in 0 ..< terms.len:
    if terms[m].alpha <= T(0):
      return (false, T(-1))
  let ns = max(1, nSamples)
  var minB = T(1e30)
  for k in 0 .. ns:
    let w = omegaMax * T(k) / T(ns)
    var bW = T(0)
    for m in 0 ..< terms.len:
      let a = terms[m].alpha
      let b = terms[m].beta
      let c = terms[m].c
      let s = terms[m].s
      let dm = b - w
      let dp = b + w
      bW += T(0.5) * ((c * a + s * dm) / (a * a + dm * dm) + (c * a + s * dp) / (a * a + dp * dp))
    if bW < minB:
      minB = bW
  (passive: minB >= -T(1e-9), minB: minB)

# ---------------------------------------------------------------------------
# Morison Viscous Drag Wrench
# ---------------------------------------------------------------------------

func evalMorisonWrench*[T: SomeFloat](
  mor: MorisonParams[T];
  rho: T;
  vRelBody, wRelBody: MarVec3[T];
  subFrac: T = T(1)
): MarineWrench[T] =
  ## Evaluates linear + quadratic hydrodynamic drag force and angular damping torque in body frame.
  let sf = clamp(subFrac, T(0), T(1))
  if sf <= T(0) or mor.areaRef <= T(0) or rho <= T(0):
    return MarineWrench[T]()
  let baseScale = T(0.5) * rho * mor.areaRef * sf
  let vMag = marNorm(vRelBody)
  let f = -vRelBody * (baseScale * (mor.cdLin + mor.cdQuad * vMag))
  let l2 = mor.lengthRef * mor.lengthRef
  let wMag = marNorm(wRelBody)
  let tau = -wRelBody * (baseScale * l2 * mor.cdAng * (T(1) + mor.lengthRef * wMag))
  MarineWrench[T](force: f, torque: tau)
