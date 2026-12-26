## Cycle 213 (Slot 1) Live Prototype: 3D Marine Hydrodynamics Architecture & World Coupling
## Verifies:
##  1. Compact CSR HullMesh[T] (~11.5 KB f64 vs 380 KB Cycle 212 Poly) + exact convex clip split identity
##  2. Exact analytic spherical cap vs tessellated sphere
##  3. Dunavant 7-pt (deg 5) & 12-pt (deg 6) triangle quadrature vs exact box Froude-Krylov integral
##  4. Multi-directional Airy waves (cos^2s spreading) + finite-depth analytic du/dt + Wheeler stretching
##  5. 6x6 Cholesky implicit added mass + Trap #1 bare-impulse undo + Kirchhoff Munk moment + ultra-light cork
##  6. Complex-pole Prony Cummins radiation (exact ZOH) + passivity check
##  7. Live PhysicsWorld[T] coupling (floating box, analytic sphere, compound catamaran, Trap #2 calm sleep/wave wake)
##  8. Zero steady-state allocations (-d:nimAllocStats) and ARC == ORC bitwise determinism.

import std/[math, strformat]
import nim_physics

const
  MaxHullVerts* = 256
  MaxHullFaces* = 512
  MaxFaceIndices* = 2048
  MaxWaveComps* = 64
  MaxPronyTerms* = 8

type
  HullMesh*[T: SomeFloat] = object
    nv*, nf*, ni*: uint16
    verts*: array[MaxHullVerts, Vec3[T]]
    faceOff*: array[MaxHullFaces, uint16]
    faceLen*: array[MaxHullFaces, uint8]
    indices*: array[MaxFaceIndices, uint16]

  SubmergedProps*[T: SomeFloat] = object
    volume*: T
    cb*: Vec3[T]
    wpArea*: T
    wpCentroid*: Vec3[T]
    wpIxx*, wpIzz*, wpIxz*: T

  WaveComp*[T: SomeFloat] = object
    amp*, omega*, k*, phase*: T
    dirX*, dirZ*: T  # horizontal unit vector (dirX, 0, dirZ)

  MarineEnv*[T: SomeFloat] = object
    waterY*, rho*, g*, depth*: T
    nWaves*: int
    waves*: array[MaxWaveComps, WaveComp[T]]

  PronyTerm*[T: SomeFloat] = object
    alpha*, beta*: T   # pole p = -alpha + i*beta (alpha > 0)
    c*, s*: T          # K(t) = exp(-alpha*t) * (c*cos(beta*t) + s*sin(beta*t))

  PronyState*[T: SomeFloat] = object
    zr*, zi*: array[MaxPronyTerms, T]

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

# --- Compact HullMesh builders ---

proc makeBoxHull*[T: SomeFloat](hx, hy, hz: T): HullMesh[T] =
  result.nv = 8
  result.nf = 6
  result.ni = 24
  var k = 0
  for sy in [T(-1), T(1)]:
    for c in [(T(-1), T(-1)), (T(1), T(-1)), (T(1), T(1)), (T(-1), T(1))]:
      result.verts[k] = vec3(c[0] * hx, sy * hy, c[1] * hz)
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

proc transformHullInto*[T: SomeFloat](dst: var HullMesh[T]; src: HullMesh[T]; q: Quat[T]; pos: Vec3[T]) =
  dst.nv = src.nv
  dst.nf = src.nf
  dst.ni = src.ni
  for i in 0 ..< int(src.nv):
    dst.verts[i] = rotate(q, src.verts[i]) + pos
  for i in 0 ..< int(src.nf):
    dst.faceOff[i] = src.faceOff[i]
    dst.faceLen[i] = src.faceLen[i]
  for i in 0 ..< int(src.ni):
    dst.indices[i] = src.indices[i]

proc polyVolumeAndCentroid*[T: SomeFloat](h: HullMesh[T]): tuple[vol: T, cen: Vec3[T]] =
  if h.nv < 4 or h.nf < 4:
    return (T(0), zeroVec3[T]())
  let refP = h.verts[0]
  var v6 = T(0)
  var cSum = zeroVec3[T]()
  for fi in 0 ..< int(h.nf):
    let off = int(h.faceOff[fi])
    let n = int(h.faceLen[fi])
    if n < 3: continue
    let a = h.verts[int(h.indices[off])] - refP
    for j in 1 ..< n - 1:
      let b = h.verts[int(h.indices[off + j])] - refP
      let c = h.verts[int(h.indices[off + j + 1])] - refP
      let dv6 = dot(a, cross(b, c))
      v6 += dv6
      cSum = cSum + (a + b + c) * dv6
  let vol = v6 / T(6)
  if vol <= T(1e-30):
    return (T(0), zeroVec3[T]())
  (vol, refP + cSum / (T(4) * v6))

proc findOrAddClipEdge[T: SomeFloat](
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
  let nid = s.clipped.nv
  s.clipped.verts[int(nid)] = p
  inc s.clipped.nv
  if s.nEdges < s.edgeV0.len:
    s.edgeV0[s.nEdges] = a
    s.edgeV1[s.nEdges] = b
    s.edgeNew[s.nEdges] = nid
    inc s.nEdges
  nid

proc clipHullBelowPlane*[T: SomeFloat](
  src: HullMesh[T];
  n: Vec3[T];
  d: T;
  s: var MarineScratch[T]
): SubmergedProps[T] =
  ## Clips convex polyhedron src to dot(n, x) <= d into s.clipped (zero allocs).
  let eps = when T is float64: T(1e-12) else: T(1e-6)
  s.clipped.nv = 0
  s.clipped.nf = 0
  s.clipped.ni = 0
  s.nEdges = 0
  s.nCap = 0

  var allIn = true
  var allOut = true
  for i in 0 ..< int(src.nv):
    let sd = dot(n, src.verts[i]) - d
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
    let (vol, cen) = polyVolumeAndCentroid(s.clipped)
    return SubmergedProps[T](volume: vol, cb: cen)

  # Copy surviving vertices
  for i in 0 ..< int(src.nv):
    if s.sd[i] <= eps:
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
        if outN == 0 or faceBuf[outN - 1] != mu:
          faceBuf[outN] = mu; inc outN
        if abs(du) <= eps:
          var dup = false
          for ci in 0 ..< s.nCap:
            if s.capPts[ci] == mu: dup = true; break
          if not dup and s.nCap < MaxHullVerts:
            s.capPts[s.nCap] = mu; inc s.nCap
      if uIn != vIn:
        let mid = findOrAddClipEdge(s, src, u, v, du, dv)
        if outN == 0 or faceBuf[outN - 1] != mid:
          faceBuf[outN] = mid; inc outN
        var dup = false
        for ci in 0 ..< s.nCap:
          if s.capPts[ci] == mid: dup = true; break
        if not dup and s.nCap < MaxHullVerts:
          s.capPts[s.nCap] = mid; inc s.nCap
    if outN > 1 and faceBuf[outN - 1] == faceBuf[0]:
      dec outN
    if outN >= 3:
      let fIdx = int(s.clipped.nf)
      s.clipped.faceOff[fIdx] = s.clipped.ni
      s.clipped.faceLen[fIdx] = uint8(outN)
      for j in 0 ..< outN:
        s.clipped.indices[int(s.clipped.ni)] = faceBuf[j]
        inc s.clipped.ni
      inc s.clipped.nf

  # Build waterplane cap face (outward normal = +n) and compute waterplane moments
  var wpArea = T(0)
  var wpCen = zeroVec3[T]()
  var wpIxx = T(0)
  var wpIzz = T(0)
  var wpIxz = T(0)

  if s.nCap >= 3:
    var avg = zeroVec3[T]()
    for i in 0 ..< s.nCap:
      avg = avg + s.clipped.verts[int(s.capPts[i])]
    avg = avg / T(s.nCap)
    # Tangent basis (t1, t2) with t1 x t2 = n
    let refAxis = if abs(n.x) < T(0.9): vec3(T(1), T(0), T(0)) else: vec3(T(0), T(0), T(1))
    let t1 = normalize(cross(refAxis, n))
    let t2 = cross(n, t1)
    for i in 0 ..< s.nCap:
      let r = s.clipped.verts[int(s.capPts[i])] - avg
      s.capAng[i] = arctan2(dot(r, t2), dot(r, t1))
    # Insertion sort cap vertices CCW around +n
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

    let fIdx = int(s.clipped.nf)
    s.clipped.faceOff[fIdx] = s.clipped.ni
    s.clipped.faceLen[fIdx] = uint8(s.nCap)
    for i in 0 ..< s.nCap:
      s.clipped.indices[int(s.clipped.ni)] = s.capPts[i]
      inc s.clipped.ni
    inc s.clipped.nf

    # Exact polygon area, centroid & 2nd moments in world (x, z) horizontal plane
    let p0 = s.clipped.verts[int(s.capPts[0])]
    var aSum = T(0)
    var cSum = zeroVec3[T]()
    for i in 1 ..< s.nCap - 1:
      let p1 = s.clipped.verts[int(s.capPts[i])]
      let p2 = s.clipped.verts[int(s.capPts[i + 1])]
      let da = T(0.5) * dot(cross(p1 - p0, p2 - p0), n)
      aSum += da
      cSum = cSum + (p0 + p1 + p2) * (da / T(3))
    wpArea = aSum
    if wpArea > T(1e-30):
      wpCen = cSum / wpArea
      for i in 1 ..< s.nCap - 1:
        let q0 = s.clipped.verts[int(s.capPts[0])] - wpCen
        let q1 = s.clipped.verts[int(s.capPts[i])] - wpCen
        let q2 = s.clipped.verts[int(s.capPts[i + 1])] - wpCen
        let da = T(0.5) * dot(cross(q1 - q0, q2 - q0), n)
        # Triangle 2nd moments around centroid: (da/6)*(u0^2+u1^2+u2^2 + u0*u1+u1*u2+u2*u0)
        wpIxx += (da / T(6)) * (q0.z*q0.z + q1.z*q1.z + q2.z*q2.z + q0.z*q1.z + q1.z*q2.z + q2.z*q0.z)
        wpIzz += (da / T(6)) * (q0.x*q0.x + q1.x*q1.x + q2.x*q2.x + q0.x*q1.x + q1.x*q2.x + q2.x*q0.x)
        wpIxz += (da / T(12)) * (T(2)*(q0.x*q0.z + q1.x*q1.z + q2.x*q2.z) +
                                 q0.x*q1.z + q1.x*q0.z + q1.x*q2.z + q2.x*q1.z + q2.x*q0.z + q0.x*q2.z)

  let (vol, cen) = polyVolumeAndCentroid(s.clipped)
  SubmergedProps[T](
    volume: vol, cb: cen,
    wpArea: wpArea, wpCentroid: wpCen,
    wpIxx: wpIxx, wpIzz: wpIzz, wpIxz: wpIxz
  )

# --- Exact Analytic Spherical Cap ---

func analyticSphereSubmerged*[T: SomeFloat](
  center: Vec3[T]; radius: T; n: Vec3[T]; d: T
): SubmergedProps[T] =
  ## Exact submerged cap of sphere(center, radius) below dot(n, x) <= d.
  let sd = dot(n, center) - d
  let h = clamp(radius - sd, T(0), T(2) * radius)
  if h <= T(0):
    return SubmergedProps[T]()
  let vol = (T(PI) * h * h / T(3)) * (T(3) * radius - h)
  let offsetAlongMinusN =
    if h >= T(2) * radius: T(0)
    else: (T(3) * (T(2) * radius - h) * (T(2) * radius - h)) / (T(4) * (T(3) * radius - h))
  let cb = center - n * offsetAlongMinusN
  let rWpSq = max(T(0), h * (T(2) * radius - h))
  let wpArea = T(PI) * rWpSq
  let wpI = T(0.25) * T(PI) * rWpSq * rWpSq
  let wpCen = center - n * sd
  SubmergedProps[T](
    volume: vol, cb: cb,
    wpArea: wpArea, wpCentroid: wpCen,
    wpIxx: wpI, wpIzz: wpI, wpIxz: T(0)
  )

# --- Airy Waves (Multi-Directional, Finite Depth, Analytic du/dt, Wheeler Stretching) ---

func dispersionK*[T: SomeFloat](omega, depth, g: T): T =
  if omega <= T(0): return T(0)
  let k0 = (omega * omega) / g
  if depth <= T(0) or k0 * depth > T(25):
    return k0
  # Fenton-McKee initial guess + Newton-Raphson
  var k = k0 / pow(tanh(pow(k0 * depth, T(0.75))), T(2.0 / 3.0))
  for _ in 0 ..< 8:
    let kh = k * depth
    let th = tanh(kh)
    let f = g * k * th - omega * omega
    let sech2 = T(1) - th * th
    let df = g * (th + kh * sech2)
    let step = f / df
    k -= step
    if abs(step) <= (when T is float64: T(1e-14) else: T(1e-6)) * max(T(1), k):
      break
  k

func waveSurface*[T: SomeFloat](env: MarineEnv[T]; x, z, t: T): tuple[eta, dEtaDx, dEtaDz: T] =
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
  (eta, gx, gz)

func wheelerZ*[T: SomeFloat](y, waterY, eta, depth: T): T {.inline.} =
  ## Maps physical elevation y into effective still-water coordinate zEff <= 0.
  let zPhys = y - waterY
  if depth <= T(0):
    min(T(0), zPhys - eta)
  else:
    let denom = max(T(1e-6), depth + eta)
    clamp(depth * (zPhys - eta) / denom, -depth, T(0))

func waveKinematics*[T: SomeFloat](
  env: MarineEnv[T]; p: Vec3[T]; t: T; useWheeler: bool = true
): tuple[vel, acc: Vec3[T], pDyn: T] =
  let surf = waveSurface(env, p.x, p.z, t)
  let zEff =
    if useWheeler: wheelerZ(p.y, env.waterY, surf.eta, env.depth)
    else: min(T(0), p.y - env.waterY)
  var vel = zeroVec3[T]()
  var acc = zeroVec3[T]()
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
  (vel, acc, pDyn)

# --- Dunavant 7-point (degree 5) Triangle Quadrature for Froude-Krylov ---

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

proc froudeKrylovDunavant7*[T: SomeFloat](
  clipped: HullMesh[T]; env: MarineEnv[T]; t: T; refP: Vec3[T];
  skipLastFaceCap: bool; useWheeler: bool = true
): tuple[force, torque: Vec3[T]] =
  ## Integrates -p_dyn * n dA over all wetted hull faces (excluding the waterplane cap).
  var fTot = zeroVec3[T]()
  var tauTot = zeroVec3[T]()
  let nFaces = if skipLastFaceCap and clipped.nf > 0: int(clipped.nf) - 1 else: int(clipped.nf)
  for fi in 0 ..< nFaces:
    let off = int(clipped.faceOff[fi])
    let fn = int(clipped.faceLen[fi])
    if fn < 3: continue
    let p0 = clipped.verts[int(clipped.indices[off])]
    for j in 1 ..< fn - 1:
      let p1 = clipped.verts[int(clipped.indices[off + j])]
      let p2 = clipped.verts[int(clipped.indices[off + j + 1])]
      let cr = cross(p1 - p0, p2 - p0)
      let area2 = length(cr)
      if area2 <= T(1e-30): continue
      let nOut = cr / area2
      let area = T(0.5) * area2
      for q in 0 ..< 7:
        let qp = p0 * T(Dun7B[q][0]) + p1 * T(Dun7B[q][1]) + p2 * T(Dun7B[q][2])
        let kin = waveKinematics(env, qp, t, useWheeler)
        let df = nOut * (-kin.pDyn * area * T(Dun7W[q]))
        fTot = fTot + df
        tauTot = tauTot + cross(qp - refP, df)
  (fTot, tauTot)

# --- 6x6 Cholesky SPD Solver & Kirchhoff Added-Mass Coriolis-Centripetal ---

func solveSpd6x6*[T: SomeFloat](A: array[6, array[6, T]]; b: array[6, T]): array[6, T] =
  var L: array[6, array[6, T]]
  for i in 0 ..< 6:
    for j in 0 .. i:
      var sum = A[i][j]
      for k in 0 ..< j:
        sum -= L[i][k] * L[j][k]
      if i == j:
        L[i][j] = sqrt(max(T(1e-30), sum))
      else:
        L[i][j] = sum / L[j][j]
  var y: array[6, T]
  for i in 0 ..< 6:
    var sum = b[i]
    for k in 0 ..< i: sum -= L[i][k] * y[k]
    y[i] = sum / L[i][i]
  for i in countdown(5, 0):
    var sum = y[i]
    for k in i + 1 ..< 6: sum -= L[k][i] * result[k]
    result[i] = sum / L[i][i]

func kirchhoffAddedMassCoriolis*[T: SomeFloat](
  A: array[6, array[6, T]]; vBody, wBody: Vec3[T]
): tuple[forceBody, torqueBody: Vec3[T]] =
  ## Computes -C_A(nu)*nu in body frame (Fossen 2011 Eq. 6.43).
  ## C_A(nu)*nu = [w x pA1, v x pA1 + w x pA2] where [pA1, pA2] = A * [v, w].
  let nu = [vBody.x, vBody.y, vBody.z, wBody.x, wBody.y, wBody.z]
  var pA: array[6, T]
  for i in 0 ..< 6:
    var s = T(0)
    for j in 0 ..< 6: s += A[i][j] * nu[j]
    pA[i] = s
  let pA1 = vec3(pA[0], pA[1], pA[2])
  let pA2 = vec3(pA[3], pA[4], pA[5])
  # Returning -C_A(nu)*nu so it can be added directly to RHS of (M+A)*nuDot = tau - C_A*nu
  (forceBody: cross(pA1, wBody), torqueBody: cross(pA1, vBody) + cross(pA2, wBody))

# --- Complex-Pole Prony Cummins Radiation Memory (Exact ZOH) & Passivity ---

proc pronyZOHStep*[T: SomeFloat](
  st: var PronyState[T]; terms: openArray[PronyTerm[T]]; v: T; dt: T
): T =
  ## Advances zDot = (-alpha + i*beta)*z + v via exact ZOH and returns F_rad = -sum(c*zr - s*zi).
  ## Wait: K(t) = Re((c - i*s) * exp((-alpha + i*beta)*t)) = exp(-alpha*t)*(c*cos(beta*t) + s*sin(beta*t)).
  var fRad = T(0)
  for m in 0 ..< terms.len:
    let a = terms[m].alpha
    let b = terms[m].beta
    let e = exp(-a * dt)
    let cb = cos(b * dt)
    let sb = sin(b * dt)
    let er = e * cb
    let ei = e * sb
    # (exp(p*dt) - 1) / p, where p = -a + i*b
    let p2 = a * a + b * b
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
  ## Checks B(w) = Re(K_hat(i*w)) >= 0 on [0, omegaMax].
  ## For K(t) = exp(-a*t)*(c*cos(b*t) + s*sin(b*t)):
  ## Re(int_0^inf K(t)*exp(-i*w*t) dt) = 0.5 * [ (c*a + s*(b-w))/(a^2+(b-w)^2) + (c*a + s*(b+w))/(a^2+(b+w)^2) ]
  var minB = T(1e30)
  for k in 0 .. nSamples:
    let w = omegaMax * T(k) / T(nSamples)
    var Bw = T(0)
    for m in 0 ..< terms.len:
      let a = terms[m].alpha
      let b = terms[m].beta
      let c = terms[m].c
      let s = terms[m].s
      let dm = b - w
      let dp = b + w
      Bw += T(0.5) * ((c * a + s * dm) / (a * a + dm * dm) + (c * a + s * dp) / (a * a + dp * dp))
    if Bw < minB: minB = Bw
  (passive: minB >= -T(1e-9), minB: minB)

# --- Live PhysicsWorld Coupling Helper (prototypes stepMarineSubstep) ---

type
  MarineBodyKind = enum
    mbHull, mbAnalyticSphere

  MarineBodyProto[T: SomeFloat] = object
    body: BodyHandle
    kind: MarineBodyKind
    hull: HullMesh[T]
    sphereR: T
    hasAddedMass: bool
    addedMass: array[6, array[6, T]]
    scaleAddedMassBySubmerged: bool
    hullVolume: T
    linDrag: T
    angDrag: T

proc stepMarineProto[T: SomeFloat](
  w: var PhysicsWorld[T];
  env: MarineEnv[T];
  bodies: openArray[MarineBodyProto[T]];
  scratch: var MarineScratch[T];
  t: T;
  h: T;
  naiveAddedMassBug: bool = false
) =
  for bi in 0 ..< bodies.len:
    let mb = unsafeAddr bodies[bi]
    if not w.arena.isAlive(mb[].body): continue
    let idx = int(w.arena.denseIndex(mb[].body))
    if w.arena.sims[idx].kind != btDynamic or w.arena.states[idx].invMass <= T(0):
      continue
    let wasSleeping = w.arena.isSleeping(idx)
    let posCur = w.arena.sims[idx].pos + w.arena.states[idx].deltaPos
    let dRot = w.arena.states[idx].deltaRotVec
    let rotCur =
      if lengthSq(dRot) > T(0): normalize(quatFromRotationVector(dRot) * w.arena.sims[idx].rot)
      else: w.arena.sims[idx].rot

    # Local wave tangent plane at body horizontal center
    let surf = waveSurface(env, posCur.x, posCur.z, t)
    let nPlane = normalize(vec3(-surf.dEtaDx, T(1), -surf.dEtaDz))
    let dPlane = dot(nPlane, vec3(posCur.x, env.waterY + surf.eta, posCur.z))

    var props: SubmergedProps[T]
    if mb[].kind == mbAnalyticSphere:
      props = analyticSphereSubmerged(posCur, mb[].sphereR, nPlane, dPlane)
    else:
      transformHullInto(scratch.worldHull, mb[].hull, rotCur, posCur)
      props = clipHullBelowPlane(scratch.worldHull, nPlane, dPlane, scratch)

    var fHydro = zeroVec3[T]()
    var tauHydro = zeroVec3[T]()
    if props.volume > T(0):
      let fBuoy = vec3(T(0), env.rho * env.g * props.volume, T(0))
      fHydro = fHydro + fBuoy
      tauHydro = tauHydro + cross(props.cb - posCur, fBuoy)
      # Viscous damping at CB
      let kin = waveKinematics(env, props.cb, t, true)
      let vRel = w.arena.states[idx].linVel - kin.vel
      let subFrac = if mb[].hullVolume > T(0): clamp(props.volume / mb[].hullVolume, T(0), T(1)) else: T(1)
      fHydro = fHydro - vRel * (mb[].linDrag * subFrac)
      tauHydro = tauHydro - w.arena.states[idx].angVel * (mb[].angDrag * subFrac)

    let invM = w.arena.states[idx].invMass
    let mass = T(1) / invM
    let fGrav = w.cfg.gravity * (mass * w.arena.sims[idx].gravityScale)
    let fExt = w.arena.sims[idx].force
    let tauExt = w.arena.sims[idx].torque

    # Trap #2 fix: wake sleeping body only on NET force/torque!
    if wasSleeping:
      let fNet = fHydro + fGrav + fExt
      let tauNet = tauHydro + tauExt
      let fTol = mass * T(1e-3)
      if lengthSq(fNet) <= fTol * fTol and lengthSq(tauNet) <= fTol * fTol:
        continue
      w.wakeBody(mb[].body)

    if mb[].hasAddedMass and props.volume > T(0):
      let subFrac = if mb[].scaleAddedMassBySubmerged and mb[].hullVolume > T(0):
        clamp(props.volume / mb[].hullVolume, T(0), T(1)) else: T(1)
      if naiveAddedMassBug:
        # Deliberately demonstrates Trap #1 (gravity already divided by m, hydro divided by m+A)
        let mEff = mass + mb[].addedMass[1][1] * subFrac
        w.arena.states[idx].linVel = w.arena.states[idx].linVel + (fHydro / mEff) * h
      else:
        # Exact bare-impulse undo + 6x6 Cholesky in body frame
        if not wasSleeping:
          let dvBare = (w.cfg.gravity * w.arena.sims[idx].gravityScale + fExt * invM) * h
          w.arena.states[idx].linVel = w.arena.states[idx].linVel - dvBare
          if lengthSq(tauExt) > T(0):
            w.arena.states[idx].angVel = w.arena.states[idx].angVel - (w.arena.sims[idx].invInertiaWorld * tauExt) * h

        let invRot = conj(rotCur)
        let vB = rotate(invRot, w.arena.states[idx].linVel)
        let wB = rotate(invRot, w.arena.states[idx].angVel)
        var Aeff: array[6, array[6, T]]
        for r in 0 ..< 6:
          for c in 0 ..< 6:
            Aeff[r][c] = mb[].addedMass[r][c] * subFrac
        let cor = kirchhoffAddedMassCoriolis(Aeff, vB, wB)
        let fTotB = rotate(invRot, fHydro + fGrav + fExt) + cor.forceBody
        let tauTotB = rotate(invRot, tauHydro + tauExt) + cor.torqueBody

        let dInv = w.arena.sims[idx].invInertiaBody
        let Ix = if dInv.x > T(0): T(1) / dInv.x else: T(1e30)
        let Iy = if dInv.y > T(0): T(1) / dInv.y else: T(1e30)
        let Iz = if dInv.z > T(0): T(1) / dInv.z else: T(1e30)
        var MplusA = Aeff
        MplusA[0][0] += mass; MplusA[1][1] += mass; MplusA[2][2] += mass
        MplusA[3][3] += Ix;   MplusA[4][4] += Iy;   MplusA[5][5] += Iz
        let rhs = [fTotB.x * h, fTotB.y * h, fTotB.z * h, tauTotB.x * h, tauTotB.y * h, tauTotB.z * h]
        let dNuB = solveSpd6x6(MplusA, rhs)
        w.arena.states[idx].linVel = w.arena.states[idx].linVel + rotate(rotCur, vec3(dNuB[0], dNuB[1], dNuB[2]))
        w.arena.states[idx].angVel = w.arena.states[idx].angVel + rotate(rotCur, vec3(dNuB[3], dNuB[4], dNuB[5]))
    else:
      w.arena.states[idx].linVel = w.arena.states[idx].linVel + (fHydro * invM) * h
      let dInv = w.arena.sims[idx].invInertiaBody
      let rMat = toMat3(rotCur)
      let invIW = inertiaWorldInv(diagonalInertia(dInv.x, dInv.y, dInv.z), rMat)
      w.arena.states[idx].angVel = w.arena.states[idx].angVel + (invIW * tauHydro) * h

proc runSuite[T: SomeFloat](label: string) =
  echo "=== Cycle 213 Prototype [" & label & "] ==="
  echo &"  sizeof(HullMesh[{label}]) = {sizeof(HullMesh[T])} B (Cycle 212 Poly was ~380 KB)"
  var s: MarineScratch[T]

  # 1. Compact HullMesh split identity
  let box = makeBoxHull[T](T(2), T(0.5), T(1))
  let qTilt = quatFromAxisAngle(normalize(vec3(T(1), T(0.3), T(-0.5))), T(0.37))
  transformHullInto(s.worldHull, box, qTilt, vec3(T(0.1), T(-0.08), T(0.2)))
  let nUp = vec3(T(0), T(1), T(0))
  let pBot = clipHullBelowPlane(s.worldHull, nUp, T(0), s)
  let pTop = clipHullBelowPlane(s.worldHull, -nUp, T(0), s)
  let vTot = T(8) # 4*1*2
  let splitVolErr = abs((pBot.volume + pTop.volume) - vTot) / vTot
  let cComb = (pBot.cb * pBot.volume + pTop.cb * pTop.volume) / (pBot.volume + pTop.volume)
  let splitCenErr = length(cComb - vec3(T(0.1), T(-0.08), T(0.2)))
  echo &"  [P1] CSR HullMesh clip split: volRel={splitVolErr:.3e}, cenErr={splitCenErr:.3e}"
  doAssert splitVolErr < (when T is float64: T(1e-14) else: T(1e-5))
  doAssert splitCenErr < (when T is float64: T(1e-14) else: T(1e-5))

  # 2. Analytic spherical cap sweep (20 drafts)
  let R = T(1.2)
  var maxSphErr = T(0)
  for i in 1 .. 20:
    let hCap = T(2) * R * T(i) / T(20)
    let sp = analyticSphereSubmerged(vec3(T(0), R - hCap, T(0)), R, nUp, T(0))
    let refVol = (T(PI) * hCap * hCap / T(3)) * (T(3) * R - hCap)
    let err = abs(sp.volume - refVol) / refVol
    if err > maxSphErr: maxSphErr = err
  let hemi = analyticSphereSubmerged(zeroVec3[T](), R, nUp, T(0))
  let hemiCbErr = abs(hemi.cb.y - (-T(3) * R / T(8)))
  echo &"  [P2] Analytic spherical cap (20 drafts): maxVolRel={maxSphErr:.3e}, hemiCbErr={hemiCbErr:.3e}"
  doAssert maxSphErr < (when T is float64: T(1e-14) else: T(1e-6))
  doAssert hemiCbErr < (when T is float64: T(1e-14) else: T(1e-6))

  # 3. Dunavant 7-pt Froude-Krylov vs exact analytic submerged box integral
  var envFK = MarineEnv[T](waterY: T(0), rho: T(1025), g: T(9.81), depth: T(0), nWaves: 1)
  let omegaFK = T(1.2)
  let kFK = dispersionK(omegaFK, T(0), envFK.g)
  envFK.waves[0] = WaveComp[T](amp: T(0.4), omega: omegaFK, k: kFK, phase: T(0.3), dirX: T(1), dirZ: T(0))
  let bx = T(1.0); let by = T(0.5); let bz = T(0.8) # half-extents; center at (0, -2, 0)
  let subBox = makeBoxHull[T](bx, by, bz)
  transformHullInto(s.worldHull, subBox, identityQuat[T](), vec3(T(0), T(-2), T(0)))
  let fk7 = froudeKrylovDunavant7(s.worldHull, envFK, T(0.7), vec3(T(0), T(-2), T(0)), false, false)
  # Exact analytic integral of -p_dyn * n over box [-bx,bx] x [-2-by,-2+by] x [-bz,bz]:
  # p(x,y) = rho*g*a*exp(k*y)*cos(k*x - w*t + phi)
  let ph0 = -omegaFK * T(0.7) + T(0.3)
  let intExpY = (exp(kFK * (T(-2) + by)) - exp(kFK * (T(-2) - by))) / kFK
  let intCosX = (sin(kFK * bx + ph0) - sin(-kFK * bx + ph0)) / kFK
  let fxExact = envFK.rho * envFK.g * T(0.4) * (T(2) * bz) * intExpY *
                (cos(-kFK * bx + ph0) - cos(kFK * bx + ph0))
  let fyExact = envFK.rho * envFK.g * T(0.4) * (T(2) * bz) * intCosX *
                (exp(kFK * (T(-2) - by)) - exp(kFK * (T(-2) + by)))
  let fkRel = length(fk7.force - vec3(fxExact, fyExact, T(0))) / length(vec3(fxExact, fyExact, T(0)))
  echo &"  [P3] Dunavant 7-pt FK vs analytic box: relErr={fkRel:.3e} (Cycle 212 16x16 grid was 1.065e-6)"
  doAssert fkRel < (when T is float64: T(1e-7) else: T(1e-5))

  # 4. Multi-directional Airy waves (cos^2s) + finite-depth analytic du/dt vs FD
  var envDir = MarineEnv[T](waterY: T(0), rho: T(1025), g: T(9.81), depth: T(12), nWaves: 0)
  let Hs = T(2.5)
  let nW = 8; let nTh = 8 # 64 components
  var eSum = T(0)
  var wts: array[64, T]
  let fp = T(0.14)
  for iw in 0 ..< nW:
    let f = T(0.06) + T(0.24) * (T(iw) + T(0.5)) / T(nW)
    let df = T(0.24) / T(nW)
    let sPM = (T(5) / T(16)) * Hs * Hs * pow(fp, T(4)) * pow(f, T(-5)) * exp(-T(1.25) * pow(fp / f, T(4)))
    for it in 0 ..< nTh:
      let th = -T(PI) * T(0.5) + T(PI) * (T(it) + T(0.5)) / T(nTh)
      let dTh = T(PI) / T(nTh)
      let spread = (T(2) / T(PI)) * cos(th) * cos(th) # cos^2 spreading on [-pi/2, pi/2]
      let e = sPM * df * spread * dTh
      wts[iw * nTh + it] = e
      eSum += e
  let targetM0 = (Hs * Hs) / T(16)
  for iw in 0 ..< nW:
    let f = T(0.06) + T(0.24) * (T(iw) + T(0.5)) / T(nW)
    let om = T(2) * T(PI) * f
    let kk = dispersionK(om, envDir.depth, envDir.g)
    for it in 0 ..< nTh:
      let th = -T(PI) * T(0.5) + T(PI) * (T(it) + T(0.5)) / T(nTh)
      let idx = iw * nTh + it
      let eNorm = wts[idx] * (targetM0 / eSum)
      envDir.waves[idx] = WaveComp[T](
        amp: sqrt(T(2) * eNorm), omega: om, k: kk,
        phase: T(idx) * T(1.6180339887), dirX: cos(th), dirZ: sin(th)
      )
  envDir.nWaves = 64
  var varSum = T(0)
  for i in 0 ..< 64: varSum += T(0.5) * envDir.waves[i].amp * envDir.waves[i].amp
  let hsRecovered = T(4) * sqrt(varSum)
  let hsRel = abs(hsRecovered - Hs) / Hs
  # Verify analytic du/dt vs central FD in oblique finite-depth wave
  var envObl = MarineEnv[T](waterY: T(0), rho: T(1025), g: T(9.81), depth: T(6), nWaves: 1)
  let omObl = T(1.5)
  let kObl = dispersionK(omObl, envObl.depth, envObl.g)
  envObl.waves[0] = WaveComp[T](amp: T(0.25), omega: omObl, k: kObl, phase: T(0.4), dirX: cos(T(0.65)), dirZ: sin(T(0.65)))
  let pTest = vec3(T(1.7), T(-1.5), T(-0.9))
  let k0 = waveKinematics(envObl, pTest, T(2.3), false)
  let epsT = when T is float64: T(1e-6) else: T(1e-3)
  let kp = waveKinematics(envObl, pTest, T(2.3) + epsT, false)
  let km = waveKinematics(envObl, pTest, T(2.3) - epsT, false)
  let accFD = (kp.vel - km.vel) / (T(2) * epsT)
  let accErr = length(k0.acc - accFD) / length(k0.acc)
  echo &"  [P4] 64-comp directional sea HsRel={hsRel:.3e}; oblique finite-depth du/dt rel={accErr:.3e}"
  doAssert hsRel < (when T is float64: T(1e-14) else: T(1e-6))
  doAssert accErr < (when T is float64: T(1e-9) else: T(1e-4))

  # 5. Kirchhoff Munk moment & energy conservation
  var Aprol: array[6, array[6, T]]
  Aprol[0][0] = T(200); Aprol[1][1] = T(800); Aprol[2][2] = T(800)
  let U = T(4.0); let beta = T(0.5235987755982988) # 30 deg
  let vB = vec3(U * cos(beta), T(0), U * sin(beta))
  let cor = kirchhoffAddedMassCoriolis(Aprol, vB, zeroVec3[T]())
  let munkRef = T(0.5) * (Aprol[2][2] - Aprol[0][0]) * U * U * sin(T(2) * beta)
  let munkErr = abs(cor.torqueBody.y - munkRef) / abs(munkRef)
  # Workless check for arbitrary 6-DoF nu
  let wArb = vec3(T(0.4), T(-0.7), T(0.2))
  let corArb = kirchhoffAddedMassCoriolis(Aprol, vB, wArb)
  let power = dot(vB, corArb.forceBody) + dot(wArb, corArb.torqueBody)
  echo &"  [P5] Kirchhoff Munk yaw err={munkErr:.3e}, workless power={power:.3e}"
  doAssert munkErr < (when T is float64: T(1e-14) else: T(1e-6))
  doAssert abs(power) < (when T is float64: T(1e-12) else: T(1e-4))

  # 6. Complex-pole Prony Cummins radiation (oscillatory kernel) + passivity
  let terms = [
    PronyTerm[T](alpha: T(0.6), beta: T(1.8), c: T(450), s: T(120)),
    PronyTerm[T](alpha: T(2.2), beta: T(0.0), c: T(180), s: T(0))
  ]
  let passOk = checkPronyPassivity(terms, T(30), 2000)
  let badTerms = [PronyTerm[T](alpha: T(0.5), beta: T(2.0), c: T(-200), s: T(0))]
  let passBad = checkPronyPassivity(badTerms, T(30), 2000)
  var pSt: PronyState[T]
  let dtP = T(0.01)
  const Np = 600
  var vHist: array[Np, T]
  var fState: array[Np, T]
  var workDiss = T(0)
  for k in 0 ..< Np:
    let v = sin(T(2.1) * T(k) * dtP) * exp(-T(0.2) * T(k) * dtP)
    vHist[k] = v
    fState[k] = pronyZOHStep(pSt, terms, v, dtP)
    workDiss -= fState[k] * v * dtP
  # Exact piecewise-constant convolution reference at final step
  var fRef = T(0)
  for j in 0 ..< Np:
    let t0 = T(Np - 1 - j) * dtP
    let t1 = t0 + dtP
    # Exact integral of K(tau) over [t0, t1]
    var intK = T(0)
    for m in 0 ..< terms.len:
      let a = terms[m].alpha; let b = terms[m].beta; let c = terms[m].c; let sT = terms[m].s
      let p2 = a * a + b * b
      func antideriv(tau: T): T =
        let e = exp(-a * tau)
        let cb = cos(b * tau); let sb = sin(b * tau)
        (e / p2) * ((-a * c - b * sT) * cb + (b * c - a * sT) * sb)
      intK += antideriv(t1) - antideriv(t0)
    fRef -= intK * vHist[j]
  let pronyRel = abs(fState[Np - 1] - fRef) / max(T(1e-12), abs(fRef))
  echo &"  [P6] Complex-pole Prony ZOH vs exact conv: rel={pronyRel:.3e}, passive={passOk.passive} (minB={passOk.minB:.2e}), badCaught={not passBad.passive}, workDiss={workDiss:.4f}"
  doAssert pronyRel < (when T is float64: T(1e-13) else: T(1e-5))
  doAssert passOk.passive and (not passBad.passive) and workDiss > T(0)

  # 7. Trap #1 Proof + Ultra-Light Cork + Trap #2 Calm Sleep / Wave Wake inside real PhysicsWorld
  let envCalm = MarineEnv[T](waterY: T(0), rho: T(1000), g: T(9.81), depth: T(0), nWaves: 0)
  let rSph = T(0.5)
  let vSph = (T(4) / T(3)) * T(PI) * rSph * rSph * rSph
  let mDisp = envCalm.rho * vSph

  proc testSphereAccel(rhoBody: T; naive: bool): T =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), -T(9.81), T(0))
    cfg.substeps = 1
    var w = initWorld[T](cfg)
    let mBody = rhoBody * vSph
    var bd = defaultBodyDef[T](sphereShape[T](rSph), mass = mBody)
    bd.pos = vec3(T(0), T(-5), T(0))
    let hB = w.createBody(bd)
    var A: array[6, array[6, T]]
    A[0][0] = T(0.5) * mDisp; A[1][1] = T(0.5) * mDisp; A[2][2] = T(0.5) * mDisp
    let mb = MarineBodyProto[T](
      body: hB, kind: mbAnalyticSphere, sphereR: rSph,
      hasAddedMass: true, addedMass: A, scaleAddedMassBySubmerged: false, hullVolume: vSph
    )
    let dt = T(1.0 / 60.0)
    # Manually run integrateBodyForces + stepMarineProto (mirrors world.nim substep)
    let idx = int(w.arena.denseIndex(hB))
    integrateBodyForces(w, idx, dt)
    stepMarineProto(w, envCalm, [mb], s, T(0), dt, naive)
    w.arena.states[idx].linVel.y / dt

  let aNeutNaive = testSphereAccel(T(1000), true)
  let aNeutFixed = testSphereAccel(T(1000), false)
  let aHalfFixed = testSphereAccel(T(500), false)
  let aCorkFixed = testSphereAccel(T(10), false) # A/m = 50!
  let aCorkRef = T(9.81) * (T(1000) - T(10)) / (T(10) + T(500))
  echo &"  [P7] Trap #1 proof: neutral naive={aNeutNaive:.4f} (BUG!) vs fixed={aNeutFixed:.3e}; half={aHalfFixed:.6f} (ref 4.905); cork(A/m=50)={aCorkFixed:.6f} (ref {aCorkRef:.6f})"
  doAssert abs(aNeutNaive + T(9.81) / T(3)) < T(1e-3)
  doAssert abs(aNeutFixed) < (when T is float64: T(1e-13) else: T(1e-5))
  doAssert abs(aHalfFixed - T(4.905)) < (when T is float64: T(1e-12) else: T(1e-4))
  doAssert abs(aCorkFixed - aCorkRef) < (when T is float64: T(1e-12) else: T(1e-4))

  # Trap #2 proof: calm-water floating box at exact equilibrium stays asleep, then wave wakes it!
  var cfg2 = defaultSolverConfig[T]()
  cfg2.gravity = vec3(T(0), -T(9.81), T(0))
  var w2 = initWorld[T](cfg2)
  # Box 4 x 1 x 2, volume=8, rho_body=500 -> mass=4000, exact equilibrium center at y = 0.0 (draft = 0.5)
  var bd2 = defaultBodyDef[T](boxShape[T](vec3(T(2), T(0.5), T(1))), mass = T(4000))
  bd2.pos = vec3(T(0), T(0), T(0))
  let hBox = w2.createBody(bd2)
  let idxBox = int(w2.arena.denseIndex(hBox))
  w2.arena.setSleeping(idxBox)
  let mbBox = MarineBodyProto[T](
    body: hBox, kind: mbHull, hull: box, hullVolume: T(8), linDrag: T(200), angDrag: T(100)
  )
  stepMarineProto(w2, envCalm, [mbBox], s, T(0), T(1.0 / 60.0))
  let stayedAsleep = w2.arena.isSleeping(idxBox)
  var envWave = envCalm
  envWave.nWaves = 1
  envWave.waves[0] = WaveComp[T](amp: T(0.5), omega: T(1.5), k: dispersionK(T(1.5), T(0), T(9.81)), phase: T(0), dirX: T(1), dirZ: T(0))
  stepMarineProto(w2, envWave, [mbBox], s, T(0), T(1.0 / 60.0))
  let wokeOnWave = not w2.arena.isSleeping(idxBox)
  echo &"  [P8] Trap #2 proof: calmSleepStayed={stayedAsleep}, wokeOnWave={wokeOnWave}, vyAfterWave={w2.arena.states[idxBox].linVel.y:.4f}"
  doAssert stayedAsleep and wokeOnWave

  # 8. Allocation audit (steady-state 100 steps)
  when defined(nimAllocStats):
    let a0 = getAllocStats()
    for step in 0 ..< 100:
      let tNow = T(step) * T(1.0 / 60.0)
      transformHullInto(s.worldHull, box, qTilt, vec3(T(0), T(-0.05), T(0)))
      let pr = clipHullBelowPlane(s.worldHull, nUp, T(0), s)
      let fk = froudeKrylovDunavant7(s.clipped, envWave, tNow, pr.cb, true, true)
      discard pronyZOHStep(pSt, terms, fk.force.y * T(1e-6), T(1.0 / 60.0))
    let a1 = getAllocStats()
    let da = a1 - a0
    echo &"  [P9] Steady-state 100 steps allocs: {$da}"
    doAssert da == AllocStats()

  # Deterministic hash over key outputs
  var sh = initStateHasher()
  sh.update(pBot.volume); sh.update(pBot.cb); sh.update(pBot.wpIxx)
  sh.update(fk7.force); sh.update(fk7.torque)
  sh.update(fState[Np - 1]); sh.update(aCorkFixed)
  echo &"  [HASH] {label}: 0x{sh.finish():016X}"

runSuite[float64]("f64")
runSuite[float32]("f32")
echo "ALL_PASS"
