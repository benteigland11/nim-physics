## Coupled 2x2 Block Stable Neo-Hookean XPBD Tetrahedral Elasticity Solver
## parameterized over `T: SomeFloat` (Macklin & Mueller 2021, ACM SIGGRAPH MIG '21 §3.2).
##
## Self-contained 3D math + Kuhn 5-tet box mesh builder + coupled 2x2 block projector
## enforcing `lambda_eff = max(lambda, mu)` (`nu >= 0.25`) for global rest stability.

import std/math

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  Mat3*[T: SomeFloat] = object
    c0*, c1*, c2*: Vec3[T]

  TetElement*[T: SomeFloat] = object
    v*: array[4, int32]
    dmInv*: Mat3[T]
    restVol*: T
    alphaD*: T
    alphaH*: T

  TetBoxMesh*[T: SomeFloat] = object
    verts*: seq[Vec3[T]]
    tets*: seq[array[4, int32]]

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func zeroVec3*[T: SomeFloat](): Vec3[T] {.inline.} =
  vec3(T(0), T(0), T(0))

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x + b.x, a.y + b.y, a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x - b.x, a.y - b.y, a.z - b.z)

func `-`*[T: SomeFloat](a: Vec3[T]): Vec3[T] {.inline.} =
  vec3(-a.x, -a.y, -a.z)

func `*`*[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} =
  vec3(a.x * s, a.y * s, a.z * s)

func dot*[T: SomeFloat](a, b: Vec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func lengthSq*[T: SomeFloat](a: Vec3[T]): T {.inline.} =
  dot(a, a)

func cross*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)

func mat3FromColumns*[T: SomeFloat](c0, c1, c2: Vec3[T]): Mat3[T] {.inline.} =
  Mat3[T](c0: c0, c1: c1, c2: c2)

func `*`*[T: SomeFloat](m: Mat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  m.c0 * v.x + m.c1 * v.y + m.c2 * v.z

func `*`*[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(a * b.c0, a * b.c1, a * b.c2)

func transpose*[T: SomeFloat](m: Mat3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(
    vec3(m.c0.x, m.c1.x, m.c2.x),
    vec3(m.c0.y, m.c1.y, m.c2.y),
    vec3(m.c0.z, m.c1.z, m.c2.z),
  )

func determinant*[T: SomeFloat](m: Mat3[T]): T {.inline.} =
  dot(m.c0, cross(m.c1, m.c2))

func inverse*[T: SomeFloat](m: Mat3[T]): Mat3[T] =
  let r0 = cross(m.c1, m.c2)
  let r1 = cross(m.c2, m.c0)
  let r2 = cross(m.c0, m.c1)
  let det = dot(m.c0, r0)
  let invDet = T(1) / det
  transpose(mat3FromColumns(r0 * invDet, r1 * invDet, r2 * invDet))

func signedSixVol*[T: SomeFloat](a, b, c, d: Vec3[T]): T {.inline.} =
  dot(b - a, cross(c - a, d - a))

func tetVolume*[T: SomeFloat](a, b, c, d: Vec3[T]): T {.inline.} =
  signedSixVol(a, b, c, d) / T(6)

func lameParams*[T: SomeFloat](youngsModulus, poissonRatio: T): tuple[mu, lambdaEff, gamma: T] =
  let nuClamped = clamp(poissonRatio, T(0.25), T(0.499))
  let mu = youngsModulus / (T(2) * (T(1) + nuClamped))
  let lamRaw = youngsModulus * nuClamped / ((T(1) + nuClamped) * (T(1) - T(2) * nuClamped))
  let lamEff = max(lamRaw, mu)
  let gamma = T(1) + mu / lamEff
  (mu, lamEff, gamma)

func buildKuhnBoxTetMesh*[T: SomeFloat](
  nx, ny, nz: int;
  size: Vec3[T];
  origin: Vec3[T] = zeroVec3[T]();
): TetBoxMesh[T] =
  doAssert nx >= 1 and ny >= 1 and nz >= 1
  for k in 0 .. nz:
    for j in 0 .. ny:
      for i in 0 .. nx:
        result.verts.add origin + vec3(
          size.x * T(i) / T(nx),
          size.y * T(j) / T(ny),
          size.z * T(k) / T(nz),
        )
  template vid(ii, jj, kk: int): int32 =
    int32(ii + (nx + 1) * (jj + (ny + 1) * kk))
  for k in 0 ..< nz:
    for j in 0 ..< ny:
      for i in 0 ..< nx:
        let
          c000 = vid(i, j, k)
          c100 = vid(i + 1, j, k)
          c010 = vid(i, j + 1, k)
          c110 = vid(i + 1, j + 1, k)
          c001 = vid(i, j, k + 1)
          c101 = vid(i + 1, j, k + 1)
          c011 = vid(i, j + 1, k + 1)
          c111 = vid(i + 1, j + 1, k + 1)
        if ((i + j + k) and 1) == 0:
          result.tets.add [c000, c100, c010, c001]
          result.tets.add [c110, c100, c111, c010]
          result.tets.add [c101, c100, c001, c111]
          result.tets.add [c011, c010, c111, c001]
          result.tets.add [c100, c010, c111, c001]
        else:
          result.tets.add [c100, c110, c000, c101]
          result.tets.add [c010, c000, c110, c011]
          result.tets.add [c001, c000, c101, c011]
          result.tets.add [c111, c110, c011, c101]
          result.tets.add [c000, c110, c011, c101]
  for t in mitems(result.tets):
    if signedSixVol(result.verts[t[0]], result.verts[t[1]], result.verts[t[2]], result.verts[t[3]]) < T(0):
      swap(t[2], t[3])

func initTetElement*[T: SomeFloat](
  verts: openArray[Vec3[T]];
  indices: array[4, int32];
  mu, lambdaEff: T;
): TetElement[T] =
  let x0 = verts[indices[0]]
  let dm = mat3FromColumns(verts[indices[1]] - x0, verts[indices[2]] - x0, verts[indices[3]] - x0)
  let vol = determinant(dm) / T(6)
  doAssert vol > T(0), "Tetrahedron must have positive rest volume"
  TetElement[T](
    v: indices,
    dmInv: inverse(dm),
    restVol: vol,
    alphaD: T(1) / (mu * vol),
    alphaH: T(1) / (lambdaEff * vol),
  )

func evalSnhRefEnergy*[T: SomeFloat](
  pos: openArray[Vec3[T]];
  tets: openArray[TetElement[T]];
  mu0, lambdaEff0, gamma: T;
): T =
  ## Reference Stable Neo-Hookean elastic strain energy W_0(F) at phi = 1, with W_0(I) = 0.
  if mu0 <= T(0) or lambdaEff0 <= T(0):
    return T(0)
  let restShift = mu0 * (T(3) + mu0 / lambdaEff0)
  var total = T(0)
  for i in 0 ..< tets.len:
    let tet = tets[i]
    let x0 = pos[tet.v[0]]
    let ds = mat3FromColumns(pos[tet.v[1]] - x0, pos[tet.v[2]] - x0, pos[tet.v[3]] - x0)
    let f = ds * tet.dmInv
    let fSq = lengthSq(f.c0) + lengthSq(f.c1) + lengthSq(f.c2)
    let dH = determinant(f) - gamma
    let eTet = T(0.5) * tet.restVol * (mu0 * fSq + lambdaEff0 * dH * dH - restShift)
    if eTet > T(0):
      total += eTet
  total

type
  SnhStrainSummary* = object
    sumVolDF*: float64
    sumVolDJ1*: float64
    sumVolDJ2*: float64
    totalVol*: float64

func computeSnhStrainSummary*[T: SomeFloat](
  pos: openArray[Vec3[T]];
  tets: openArray[TetElement[T]];
): SnhStrainSummary =
  for i in 0 ..< tets.len:
    let tet = tets[i]
    let x0 = pos[tet.v[0]]
    let ds = mat3FromColumns(pos[tet.v[1]] - x0, pos[tet.v[2]] - x0, pos[tet.v[3]] - x0)
    let f = ds * tet.dmInv
    let c0x = float64(f.c0.x); let c0y = float64(f.c0.y); let c0z = float64(f.c0.z)
    let c1x = float64(f.c1.x); let c1y = float64(f.c1.y); let c1z = float64(f.c1.z)
    let c2x = float64(f.c2.x); let c2y = float64(f.c2.y); let c2z = float64(f.c2.z)
    let fSq = (c0x*c0x + c0y*c0y + c0z*c0z) + (c1x*c1x + c1y*c1y + c1z*c1z) + (c2x*c2x + c2y*c2y + c2z*c2z)
    let detF = c0x*(c1y*c2z - c1z*c2y) - c1x*(c0y*c2z - c0z*c2y) + c2x*(c0y*c1z - c0z*c1y)
    let v0 = float64(tet.restVol)
    let dJ = detF - 1.0
    result.sumVolDF += v0 * (fSq - 3.0)
    result.sumVolDJ1 += v0 * dJ
    result.sumVolDJ2 += v0 * dJ * dJ
    result.totalVol += v0

func scaleMat3[T: SomeFloat](m: Mat3[T]; s: T): Mat3[T] {.inline.} =
  Mat3[T](c0: m.c0 * s, c1: m.c1 * s, c2: m.c2 * s)

func solveSnhCoupled*[T: SomeFloat; V](
  pos: var openArray[V];
  invMass: openArray[T];
  tet: TetElement[T];
  gamma, dtSub: T;
  invStiffScale: T = T(1);
  invThermalStretch: T = T(1);
) {.inline.} =
  let h2 = dtSub * dtSub
  let p0 = pos[tet.v[0]]
  let p1 = pos[tet.v[1]]
  let p2 = pos[tet.v[2]]
  let p3 = pos[tet.v[3]]
  let x0 = vec3(T(p0.x), T(p0.y), T(p0.z))
  let x1 = vec3(T(p1.x), T(p1.y), T(p1.z))
  let x2 = vec3(T(p2.x), T(p2.y), T(p2.z))
  let x3 = vec3(T(p3.x), T(p3.y), T(p3.z))
  let ds = mat3FromColumns(x1 - x0, x2 - x0, x3 - x0)
  let fRaw = ds * tet.dmInv
  let f = if invThermalStretch == T(1): fRaw else: scaleMat3(fRaw, invThermalStretch)
  let rs = sqrt(lengthSq(f.c0) + lengthSq(f.c1) + lengthSq(f.c2))
  let qT = if invThermalStretch == T(1): transpose(tet.dmInv) else: scaleMat3(transpose(tet.dmInv), invThermalStretch)

  var gd0, gd1, gd2, gd3: Vec3[T]
  var cD = T(0)
  if rs > T(1e-12):
    let invR = T(1) / rs
    let mD = f * qT
    gd1 = mD.c0 * invR
    gd2 = mD.c1 * invR
    gd3 = mD.c2 * invR
    gd0 = -(gd1 + gd2 + gd3)
    cD = rs

  let cH = determinant(f) - gamma
  let cof = mat3FromColumns(cross(f.c1, f.c2), cross(f.c2, f.c0), cross(f.c0, f.c1))
  let mH = cof * qT
  let gh1 = mH.c0
  let gh2 = mH.c1
  let gh3 = mH.c2
  let gh0 = -(gh1 + gh2 + gh3)

  let w0 = invMass[tet.v[0]]
  let w1 = invMass[tet.v[1]]
  let w2 = invMass[tet.v[2]]
  let w3 = invMass[tet.v[3]]

  let aD = if invStiffScale == T(1): tet.alphaD else: tet.alphaD * invStiffScale
  let aH = if invStiffScale == T(1): tet.alphaH else: tet.alphaH * invStiffScale
  let a11 = w0 * lengthSq(gd0) + w1 * lengthSq(gd1) + w2 * lengthSq(gd2) + w3 * lengthSq(gd3) + aD / h2
  let a22 = w0 * lengthSq(gh0) + w1 * lengthSq(gh1) + w2 * lengthSq(gh2) + w3 * lengthSq(gh3) + aH / h2
  let a12 = w0 * dot(gd0, gh0) + w1 * dot(gd1, gh1) + w2 * dot(gd2, gh2) + w3 * dot(gd3, gh3)

  const ScaleThresh = when T is float32: T(1e15) else: T(1e140)
  let maxDiag = max(a11, a22)
  var dlD, dlH: T
  if maxDiag > ScaleThresh:
    let invS = T(1) / maxDiag
    let a11n = a11 * invS
    let a22n = a22 * invS
    let a12n = a12 * invS
    let detN = a11n * a22n - a12n * a12n
    if detN <= T(1e-30) or classify(detN) in {fcNan, fcInf, fcNegInf}:
      return
    let invDetN = invS / detN
    dlD = (-a22n * cD + a12n * cH) * invDetN
    dlH = (a12n * cD - a11n * cH) * invDetN
  else:
    let det = a11 * a22 - a12 * a12
    if det <= T(1e-30) or classify(det) in {fcNan, fcInf, fcNegInf}:
      return
    let invDet = T(1) / det
    dlD = (-a22 * cD + a12 * cH) * invDet
    dlH = (a12 * cD - a11 * cH) * invDet
  if classify(dlD) in {fcNan, fcInf, fcNegInf} or classify(dlH) in {fcNan, fcInf, fcNegInf}:
    return

  let dp0 = (gd0 * dlD + gh0 * dlH) * w0
  let dp1 = (gd1 * dlD + gh1 * dlH) * w1
  let dp2 = (gd2 * dlD + gh2 * dlH) * w2
  let dp3 = (gd3 * dlD + gh3 * dlH) * w3
  pos[tet.v[0]].x += dp0.x; pos[tet.v[0]].y += dp0.y; pos[tet.v[0]].z += dp0.z
  pos[tet.v[1]].x += dp1.x; pos[tet.v[1]].y += dp1.y; pos[tet.v[1]].z += dp1.z
  pos[tet.v[2]].x += dp2.x; pos[tet.v[2]].y += dp2.y; pos[tet.v[2]].z += dp2.z
  pos[tet.v[3]].x += dp3.x; pos[tet.v[3]].y += dp3.y; pos[tet.v[3]].z += dp3.z
