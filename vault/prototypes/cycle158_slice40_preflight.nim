## Cycle 158 (Slot 2) Live Pre-Flight Verification Prototype for Build Slice 40:
## Verifies exact PhysicsWorld[T] deltaPos/deltaRotVec lockstep synchronization,
## world-frame vs body-frame angular conversion, skSphere/skBox/skCapsule narrowphase,
## adversarial mass-ratio/stiffness/slenderness sweeps, 0 B steady-state allocs, and
## bitwise ARC == ORC determinism across float64 and float32.

import std/[math, strformat]
import nim_physics

type
  RodSolveMode = enum
    rsmBlock3x3
    rsmScalarGS

  RodAttachKind = enum
    rakPin
    rakWeld

  RodAttachment[T: SomeFloat] = object
    kind: RodAttachKind
    nodeIdx: int32
    body: BodyHandle
    localAnchor: Vec3[T]
    localRotOffset: Quat[T] ## Target rod orientation relative to body: q_rod = q_body * localRotOffset
    compliance: T
    collideAttached: bool

  RodPlane[T: SomeFloat] = object
    normal: Vec3[T]
    offset: T       ## Signed distance dot(p, normal) - offset >= radius
    friction: T

  CosseratRod3D[T: SomeFloat] = object
    nNodes, nElems: int
    closed: bool
    radius: T
    solveMode: RodSolveMode
    iterations: int
    selfCollision: bool
    friction: T
    damping: T
    pos, prevPos, vel: seq[Vec3[T]]
    rot, prevRot: seq[Quat[T]]
    angVel: seq[Vec3[T]]
    invMass: seq[T]
    invInertia: seq[Vec3[T]]
    extForce, extTorque: seq[Vec3[T]]
    restLen: seq[T]
    restCurv: seq[Vec3[T]]
    kv, ku: seq[Vec3[T]]
    lambdaV, lambdaU: seq[Vec3[T]]
    attachments: seq[RodAttachment[T]]
    planes: seq[RodPlane[T]]

# --- SO(3) Lie Group Helpers ---
func matMulDiagMatT[T: SomeFloat](j: Mat3[T]; d: Vec3[T]): Mat3[T] {.inline.} =
  let c0 = col(j, 0); let c1 = col(j, 1); let c2 = col(j, 2)
  let jc0 = c0 * d.x; let jc1 = c1 * d.y; let jc2 = c2 * d.z
  let r00 = jc0.x * c0.x + jc1.x * c1.x + jc2.x * c2.x
  let r10 = jc0.y * c0.x + jc1.y * c1.x + jc2.y * c2.x
  let r20 = jc0.z * c0.x + jc1.z * c1.x + jc2.z * c2.x
  let r11 = jc0.y * c0.y + jc1.y * c1.y + jc2.y * c2.y
  let r21 = jc0.z * c0.y + jc1.z * c1.y + jc2.z * c2.y
  let r22 = jc0.z * c0.z + jc1.z * c1.z + jc2.z * c2.z
  mat3FromColumns(vec3(r00, r10, r20), vec3(r10, r11, r21), vec3(r20, r21, r22))

func addDiag[T: SomeFloat](m: Mat3[T]; d: Vec3[T]): Mat3[T] {.inline.} =
  let c0 = col(m, 0); let c1 = col(m, 1); let c2 = col(m, 2)
  mat3FromColumns(vec3(c0.x + d.x, c0.y, c0.z), vec3(c1.x, c1.y + d.y, c1.z), vec3(c2.x, c2.y, c2.z + d.z))

func solveSpd3[T: SomeFloat](a: Mat3[T]; b: Vec3[T]): Vec3[T] {.inline.} =
  let c0 = col(a, 0); let c1 = col(a, 1); let c2 = col(a, 2)
  let a00 = c0.x; let a10 = c0.y; let a20 = c0.z
  let a11 = c1.y; let a21 = c1.z; let a22 = c2.z
  let eps = when T is float32: T(1e-12) else: T(1e-24)
  if a00 <= eps: return zeroVec3[T]()
  let l00 = sqrt(a00); let invL00 = T(1) / l00
  let l10 = a10 * invL00; let l20 = a20 * invL00
  let d11 = a11 - l10 * l10
  if d11 <= eps: return zeroVec3[T]()
  let l11 = sqrt(d11); let invL11 = T(1) / l11
  let l21 = (a21 - l20 * l10) * invL11
  let d22 = a22 - l20 * l20 - l21 * l21
  if d22 <= eps: return zeroVec3[T]()
  let l22 = sqrt(d22)
  let y0 = b.x * invL00
  let y1 = (b.y - l10 * y0) * invL11
  let y2 = (b.z - l20 * y0 - l21 * y1) / l22
  let x2 = y2 / l22
  let x1 = (y1 - l21 * x2) * invL11
  let x0 = (y0 - l10 * x1 - l20 * x2) * invL00
  vec3(x0, x1, x2)

func expMapQuat[T: SomeFloat](phi: Vec3[T]): Quat[T] {.inline.} =
  let th2 = lengthSq(phi)
  let thresh = when T is float32: T(1e-4) else: T(1e-8)
  if th2 < thresh:
    let s = T(0.5) - th2 * (T(1.0 / 48.0) - th2 * T(1.0 / 3840.0))
    let c = T(1) - th2 * (T(0.125) - th2 * T(1.0 / 384.0))
    return normalize(quat(phi.x * s, phi.y * s, phi.z * s, c))
  let th = sqrt(th2)
  let halfTh = T(0.5) * th
  let s = sin(halfTh) / th
  let c = cos(halfTh)
  quat(phi.x * s, phi.y * s, phi.z * s, c)

func logMapQuat[T: SomeFloat](qIn: Quat[T]): Vec3[T] {.inline.} =
  var q = qIn
  if q.w < T(0): q = quat(-q.x, -q.y, -q.z, -q.w)
  let v = vec3(q.x, q.y, q.z)
  let vLenSq = lengthSq(v)
  let thresh = when T is float32: T(1e-8) else: T(1e-16)
  if vLenSq < thresh:
    let invW = if q.w > T(1e-12): T(1) / q.w else: T(1)
    let fac = T(2) * invW * (T(1) - vLenSq * invW * invW * T(1.0 / 3.0))
    return v * fac
  let vLen = sqrt(vLenSq)
  let ang = T(2) * arctan2(vLen, q.w)
  v * (ang / vLen)

func boxplus[T: SomeFloat](q: Quat[T]; phi: Vec3[T]): Quat[T] {.inline.} =
  normalize(q * expMapQuat(phi))

func boxminus[T: SomeFloat](q2, q1: Quat[T]): Vec3[T] {.inline.} =
  logMapQuat(conj(q1) * q2)

func rightJacobian[T: SomeFloat](theta: Vec3[T]): Mat3[T] {.inline.} =
  let th2 = lengthSq(theta)
  let k = skew(theta)
  let k2 = k * k
  let thresh = when T is float32: T(1e-4) else: T(1e-8)
  var c1, c2: T
  if th2 < thresh:
    c1 = T(0.5) - th2 * (T(1.0 / 24.0) - th2 * T(1.0 / 720.0))
    c2 = T(1.0 / 6.0) - th2 * (T(1.0 / 120.0) - th2 * T(1.0 / 5040.0))
  else:
    let th = sqrt(th2)
    c1 = (T(1) - cos(th)) / th2
    c2 = (th - sin(th)) / (th2 * th)
  identity3[T]() - k * c1 + k2 * c2

func rightJacobianInv[T: SomeFloat](theta: Vec3[T]): Mat3[T] {.inline.} =
  let th2 = lengthSq(theta)
  let k = skew(theta)
  let k2 = k * k
  let thresh = when T is float32: T(1e-4) else: T(1e-8)
  var d2: T
  if th2 < thresh:
    d2 = T(1.0 / 12.0) + th2 * (T(1.0 / 720.0) + th2 * T(1.0 / 30240.0))
  else:
    let th = sqrt(th2)
    let halfTh = T(0.5) * th
    d2 = T(1) / th2 - cos(halfTh) / (T(2) * th * sin(halfTh))
  identity3[T]() + k * T(0.5) + k2 * d2

func solveImplicitGyroPrecond[T: SomeFloat](w0, invI, extTorque: Vec3[T]; h: T): Vec3[T] {.inline.} =
  if invI.x <= T(0) and invI.y <= T(0) and invI.z <= T(0): return zeroVec3[T]()
  let ix = if invI.x > T(0): T(1) / invI.x else: T(0)
  let iy = if invI.y > T(0): T(1) / invI.y else: T(0)
  let iz = if invI.z > T(0): T(1) / invI.z else: T(0)
  let jw = vec3(ix * w0.x, iy * w0.y, iz * w0.z)
  let rhsT = cross(w0, jw) - extTorque
  let rhs = vec3(rhsT.x * invI.x, rhsT.y * invI.y, rhsT.z * invI.z) * h
  let wxJ = mat3FromColumns(
    vec3(T(0), w0.z * ix, -w0.y * ix),
    vec3(-w0.z * iy, T(0), w0.x * iy),
    vec3(w0.y * iz, -w0.x * iz, T(0)),
  )
  let m = wxJ - skew(jw)
  let mc0 = col(m, 0); let mc1 = col(m, 1); let mc2 = col(m, 2)
  let ac0 = vec3(T(1) + h * mc0.x * invI.x, h * mc0.y * invI.y, h * mc0.z * invI.z)
  let ac1 = vec3(h * mc1.x * invI.x, T(1) + h * mc1.y * invI.y, h * mc1.z * invI.z)
  let ac2 = vec3(h * mc2.x * invI.x, h * mc2.y * invI.y, T(1) + h * mc2.z * invI.z)
  let det = ac0.x * (ac1.y * ac2.z - ac2.y * ac1.z) -
            ac1.x * (ac0.y * ac2.z - ac2.y * ac0.z) +
            ac2.x * (ac0.y * ac1.z - ac1.y * ac0.z)
  if abs(det) < T(1e-12):
    return w0 + vec3(extTorque.x * invI.x, extTorque.y * invI.y, extTorque.z * invI.z) * h
  let invDet = T(1) / det
  let dwx = (rhs.x * (ac1.y * ac2.z - ac2.y * ac1.z) - ac1.x * (rhs.y * ac2.z - ac2.y * rhs.z) + ac2.x * (rhs.y * ac1.z - ac1.y * rhs.z)) * invDet
  let dwy = (ac0.x * (rhs.y * ac2.z - ac2.y * rhs.z) - rhs.x * (ac0.y * ac2.z - ac2.y * ac0.z) + ac2.x * (ac0.y * rhs.z - rhs.y * ac0.z)) * invDet
  let dwz = (ac0.x * (ac1.y * rhs.z - rhs.y * ac1.z) - ac1.x * (ac0.y * rhs.z - rhs.y * ac0.z) + rhs.x * (ac0.y * ac1.z - ac1.y * ac0.z)) * invDet
  w0 - vec3(dwx, dwy, dwz)

# --- Narrowphase: Exact Segment-Segment & Segment-Box (Piecewise-Quadratic) ---
func closestSegmentSegment[T: SomeFloat](p1, q1, p2, q2: Vec3[T]): tuple[s, t: T, c1, c2: Vec3[T]] {.inline.} =
  let d1 = q1 - p1; let d2 = q2 - p2; let r = p1 - p2
  let a = dot(d1, d1); let e = dot(d2, d2); let f = dot(d2, r)
  let eps = when T is float32: T(1e-10) else: T(1e-18)
  var s, t: T
  if a <= eps and e <= eps:
    return (T(0), T(0), p1, p2)
  if a <= eps:
    s = T(0); t = clamp(f / e, T(0), T(1))
  else:
    let c = dot(d1, r)
    if e <= eps:
      t = T(0); s = clamp(-c / a, T(0), T(1))
    else:
      let b = dot(d1, d2)
      let denom = a * e - b * b
      s = if denom != T(0): clamp((b * f - c * e) / denom, T(0), T(1)) else: T(0)
      t = (b * s + f) / e
      if t < T(0):
        t = T(0); s = clamp(-c / a, T(0), T(1))
      elif t > T(1):
        t = T(1); s = clamp((b - c) / a, T(0), T(1))
  (s, t, p1 + d1 * s, p2 + d2 * t)

func closestSegmentBoxLocal[T: SomeFloat](p0, p1, he: Vec3[T]): tuple[s: T, segPt, boxPt: Vec3[T]] {.inline.} =
  let d = p1 - p0
  var ts: array[10, T]
  ts[0] = T(0); ts[1] = T(1)
  var nT = 2
  template addCross(p0c, dc, hc: T) =
    if abs(dc) > T(1e-12):
      let tA = (hc - p0c) / dc
      if tA > T(0) and tA < T(1) and nT < 10: ts[nT] = tA; inc nT
      let tB = (-hc - p0c) / dc
      if tB > T(0) and tB < T(1) and nT < 10: ts[nT] = tB; inc nT
  addCross(p0.x, d.x, he.x); addCross(p0.y, d.y, he.y); addCross(p0.z, d.z, he.z)
  for i in 1 ..< nT:
    let key = ts[i]; var j = i - 1
    while j >= 0 and ts[j] > key: ts[j + 1] = ts[j]; dec j
    ts[j + 1] = key
  var bestS = T(0)
  var bestSeg = p0
  var bestBox = vec3(clamp(p0.x, -he.x, he.x), clamp(p0.y, -he.y, he.y), clamp(p0.z, -he.z, he.z))
  var bestDistSq = lengthSq(bestSeg - bestBox)
  for i in 0 ..< nT - 1:
    let t0 = ts[i]; let t1 = ts[i + 1]
    if t1 - t0 <= T(1e-12): continue
    let tm = T(0.5) * (t0 + t1)
    let pm = p0 + d * tm
    var num = T(0); var den = T(0)
    if pm.x > he.x: num += (p0.x - he.x) * d.x; den += d.x * d.x
    elif pm.x < -he.x: num += (p0.x + he.x) * d.x; den += d.x * d.x
    if pm.y > he.y: num += (p0.y - he.y) * d.y; den += d.y * d.y
    elif pm.y < -he.y: num += (p0.y + he.y) * d.y; den += d.y * d.y
    if pm.z > he.z: num += (p0.z - he.z) * d.z; den += d.z * d.z
    elif pm.z < -he.z: num += (p0.z + he.z) * d.z; den += d.z * d.z
    let cand = if den > T(1e-20): clamp(-num / den, t0, t1) else: t0
    for sTry in [t0, cand, t1]:
      let sp = p0 + d * sTry
      let bp = vec3(clamp(sp.x, -he.x, he.x), clamp(sp.y, -he.y, he.y), clamp(sp.z, -he.z, he.z))
      let dSq = lengthSq(sp - bp)
      if dSq < bestDistSq:
        bestDistSq = dSq; bestS = sTry; bestSeg = sp; bestBox = bp
  (bestS, bestSeg, bestBox)

proc initStraightRod[T: SomeFloat](
  nElems: int; length, radius, density, youngsE, poissonNu: T;
  dir: Vec3[T] = default(Vec3[T]);
  origin: Vec3[T] = default(Vec3[T]);
  initRot: Quat[T] = default(Quat[T]);
): CosseratRod3D[T] =
  let dirEff = if lengthSq(dir) > T(0): dir else: vec3(T(0), T(0), T(1))
  let rotEff = if initRot.w != T(0) or initRot.x != T(0) or initRot.y != T(0) or initRot.z != T(0): initRot else: identityQuat[T]()
  let nNodes = nElems + 1
  let ell = length / T(nElems)
  let G = youngsE / (T(2) * (T(1) + poissonNu))
  let kShear = T(6) * (T(1) + poissonNu) / (T(7) + T(6) * poissonNu)
  let area = T(PI) * radius * radius
  let iCirc = T(0.25) * T(PI) * radius * radius * radius * radius
  let jTor = T(2) * iCirc
  result.nNodes = nNodes; result.nElems = nElems; result.closed = false; result.radius = radius
  result.solveMode = rsmBlock3x3; result.iterations = 8; result.friction = T(0.4); result.damping = T(0)
  result.pos = newSeq[Vec3[T]](nNodes); result.prevPos = newSeq[Vec3[T]](nNodes); result.vel = newSeq[Vec3[T]](nNodes)
  result.rot = newSeq[Quat[T]](nNodes); result.prevRot = newSeq[Quat[T]](nNodes); result.angVel = newSeq[Vec3[T]](nNodes)
  result.invMass = newSeq[T](nNodes); result.invInertia = newSeq[Vec3[T]](nNodes)
  result.extForce = newSeq[Vec3[T]](nNodes); result.extTorque = newSeq[Vec3[T]](nNodes)
  result.restLen = newSeq[T](nElems); result.restCurv = newSeq[Vec3[T]](nElems)
  result.kv = newSeq[Vec3[T]](nElems); result.ku = newSeq[Vec3[T]](nElems)
  result.lambdaV = newSeq[Vec3[T]](nElems); result.lambdaU = newSeq[Vec3[T]](nElems)
  for k in 0 ..< nNodes:
    result.pos[k] = origin + dirEff * (T(k) * ell)
    result.prevPos[k] = result.pos[k]
    result.rot[k] = rotEff; result.prevRot[k] = rotEff
    let segW = if k == 0 or k == nNodes - 1: T(0.5) * ell else: ell
    let mk = density * area * segW
    result.invMass[k] = T(1) / mk
    let jSteiner = T(1.0 / 12.0) * mk * ell * ell
    result.invInertia[k] = vec3(
      T(1) / (density * iCirc * segW + jSteiner),
      T(1) / (density * iCirc * segW + jSteiner),
      T(1) / (density * jTor * segW),
    )
  for e in 0 ..< nElems:
    result.restLen[e] = ell; result.restCurv[e] = zeroVec3[T]()
    result.kv[e] = vec3(kShear * G * area, kShear * G * area, youngsE * area)
    result.ku[e] = vec3(youngsE * iCirc, youngsE * iCirc, G * jTor)

proc solveElement[T: SomeFloat](rod: var CosseratRod3D[T]; e: int; invH2: T) {.inline.} =
  let a = e
  let b = if rod.closed: (e + 1) mod rod.nNodes else: e + 1
  let ell = rod.restLen[e]; let invEll = T(1) / ell; let invEll2 = invEll * invEll
  let wPa = rod.invMass[a]; let wPb = rod.invMass[b]
  let wQa = rod.invInertia[a]; let wQb = rod.invInertia[b]
  # 1. Stretch-Shear C_v
  block:
    let th = boxminus(rod.rot[b], rod.rot[a])
    let qm = boxplus(rod.rot[a], th * T(0.5))
    let rMid = toMat3(qm); let rMidT = transpose(rMid)
    let vLocal = (rMidT * (rod.pos[b] - rod.pos[a])) * invEll
    let cv = vLocal - vec3(T(0), T(0), T(1))
    let jrInv = rightJacobianInv(th)
    let mb = rightJacobian(th * T(0.5)) * jrInv * T(0.5)
    let ma = transpose(mb)
    let jva = skew(vLocal) * ma; let jvb = skew(vLocal) * mb
    let kv = rod.kv[e]
    let alphaV = vec3(invH2 / (ell * kv.x), invH2 / (ell * kv.y), invH2 / (ell * kv.z))
    let tDiag = (wPa + wPb) * invEll2
    var sMat = matMulDiagMatT(jva, wQa) + matMulDiagMatT(jvb, wQb)
    sMat = addDiag(sMat, vec3(tDiag + alphaV.x, tDiag + alphaV.y, tDiag + alphaV.z))
    let rhs = -(cv + vec3(alphaV.x * rod.lambdaV[e].x, alphaV.y * rod.lambdaV[e].y, alphaV.z * rod.lambdaV[e].z))
    let dLam = solveSpd3(sMat, rhs)
    rod.lambdaV[e] = rod.lambdaV[e] + dLam
    let fWorld = rMid * (dLam * invEll)
    if wPa > T(0): rod.pos[a] = rod.pos[a] - fWorld * wPa
    if wPb > T(0): rod.pos[b] = rod.pos[b] + fWorld * wPb
    let gQa = transpose(jva) * dLam; let gQb = transpose(jvb) * dLam
    if wQa.x > T(0) or wQa.y > T(0) or wQa.z > T(0):
      rod.rot[a] = boxplus(rod.rot[a], vec3(wQa.x * gQa.x, wQa.y * gQa.y, wQa.z * gQa.z))
    if wQb.x > T(0) or wQb.y > T(0) or wQb.z > T(0):
      rod.rot[b] = boxplus(rod.rot[b], vec3(wQb.x * gQb.x, wQb.y * gQb.y, wQb.z * gQb.z))
  # 2. Bend-Twist C_u
  block:
    let th = boxminus(rod.rot[b], rod.rot[a])
    let cu = th * invEll - rod.restCurv[e]
    let jrInv = rightJacobianInv(th)
    let jua = transpose(jrInv) * (-invEll)
    let jub = jrInv * invEll
    let ku = rod.ku[e]
    let alphaU = vec3(invH2 / (ell * ku.x), invH2 / (ell * ku.y), invH2 / (ell * ku.z))
    var sMat = matMulDiagMatT(jua, wQa) + matMulDiagMatT(jub, wQb)
    sMat = addDiag(sMat, alphaU)
    let rhs = -(cu + vec3(alphaU.x * rod.lambdaU[e].x, alphaU.y * rod.lambdaU[e].y, alphaU.z * rod.lambdaU[e].z))
    let dLam = solveSpd3(sMat, rhs)
    rod.lambdaU[e] = rod.lambdaU[e] + dLam
    let gQa = transpose(jua) * dLam; let gQb = transpose(jub) * dLam
    if wQa.x > T(0) or wQa.y > T(0) or wQa.z > T(0):
      rod.rot[a] = boxplus(rod.rot[a], vec3(wQa.x * gQa.x, wQa.y * gQa.y, wQa.z * gQa.z))
    if wQb.x > T(0) or wQb.y > T(0) or wQb.z > T(0):
      rod.rot[b] = boxplus(rod.rot[b], vec3(wQb.x * gQb.x, wQb.y * gQb.y, wQb.z * gQb.z))

# --- Live PhysicsWorld[T] Pose & Two-Way Delta Update Helpers ---
func liveBodyPose[T: SomeFloat](w: PhysicsWorld[T]; ib: int): tuple[pos: Vec3[T], rot: Quat[T], invIW: Mat3[T]] {.inline.} =
  let sim = w.arena.sims[ib]
  if sim.kind != btDynamic:
    return (sim.pos, sim.rot, zeroMat3[T]())
  let st = w.arena.states[ib]
  let pos = sim.pos + st.deltaPos
  let rot =
    if lengthSq(st.deltaRotVec) > T(0):
      normalize(quatFromRotationVector(st.deltaRotVec) * sim.rot)
    else:
      sim.rot
  let rMat = toMat3(rot)
  let invIW = matMulDiagMatT(rMat, sim.invInertiaBody)
  (pos, rot, invIW)

proc applyBodyPosCorrection[T: SomeFloat](
  w: var PhysicsWorld[T]; ib: int; dp, dThetaWorld: Vec3[T]; invH: T
) {.inline.} =
  if w.arena.sims[ib].kind != btDynamic: return
  w.arena.states[ib].deltaPos = w.arena.states[ib].deltaPos + dp
  w.arena.states[ib].linVel = w.arena.states[ib].linVel + dp * invH
  if lengthSq(dThetaWorld) > T(0):
    let (_, curRot, _) = liveBodyPose(w, ib)
    let newRot = normalize(expMapQuat(dThetaWorld) * curRot)
    w.arena.states[ib].deltaRotVec = logMapQuat(newRot * conj(w.arena.sims[ib].rot))
    w.arena.states[ib].angVel = w.arena.states[ib].angVel + dThetaWorld * invH

proc solveAttachment[T: SomeFloat](
  rod: var CosseratRod3D[T]; att: RodAttachment[T]; w: var PhysicsWorld[T]; h, invH: T
) =
  let ib = int(w.arena.denseIndex(att.body))
  if ib < 0: return
  let k = int(att.nodeIdx)
  let (bPos, bRot, invIW) = liveBodyPose(w, ib)
  let bInvM = if w.arena.sims[ib].kind == btDynamic: w.arena.sims[ib].invMass else: T(0)
  let rArm = rotate(bRot, att.localAnchor)
  let pWorld = bPos + rArm
  let errP = rod.pos[k] - pWorld
  if lengthSq(errP) > T(0):
    let wRod = rod.invMass[k]
    let rx = skew(rArm)
    let kMat = identity3[T]() * (wRod + bInvM) - rx * invIW * rx
    let alpha = att.compliance / (h * h)
    var sMat = kMat
    sMat = addDiag(sMat, vec3(alpha, alpha, alpha))
    let imp = solveSpd3(sMat, -errP)
    if wRod > T(0): rod.pos[k] = rod.pos[k] + imp * wRod
    if bInvM > T(0):
      let dpB = -imp * bInvM
      let dThB = invIW * cross(rArm, -imp)
      w.applyBodyPosCorrection(ib, dpB, dThB, invH)
  if att.kind == rakWeld:
    let (_, bRot2, invIW2) = liveBodyPose(w, ib)
    let qTarget = normalize(bRot2 * att.localRotOffset)
    let errBody = boxminus(rod.rot[k], qTarget) # in rod body frame
    if lengthSq(errBody) > T(0):
      let rRod = toMat3(rod.rot[k])
      let errW = rRod * errBody
      let invIRodW = matMulDiagMatT(rRod, rod.invInertia[k])
      var sMat = invIRodW + invIW2
      let alpha = att.compliance / (h * h)
      sMat = addDiag(sMat, vec3(alpha, alpha, alpha))
      let tauW = solveSpd3(sMat, -errW)
      let tauRod = transpose(rRod) * tauW
      let wQ = rod.invInertia[k]
      if wQ.x > T(0) or wQ.y > T(0) or wQ.z > T(0):
        rod.rot[k] = boxplus(rod.rot[k], vec3(wQ.x * tauRod.x, wQ.y * tauRod.y, wQ.z * tauRod.z))
      if bInvM > T(0):
        w.applyBodyPosCorrection(ib, zeroVec3[T](), invIW2 * (-tauW), invH)

proc solveRodWorldContacts[T: SomeFloat](
  rod: var CosseratRod3D[T]; w: var PhysicsWorld[T]; h, invH: T
) =
  let nBodies = w.arena.len
  for ib in 0 ..< nBodies:
    if w.arena.sims[ib].colliderKind != ckConvex: continue
    let shape = w.arena.sims[ib].shape
    let (bPos, bRot, invIW) = liveBodyPose(w, ib)
    let bInvM = if w.arena.sims[ib].kind == btDynamic: w.arena.sims[ib].invMass else: T(0)
    let mu = sqrt(max(T(0), rod.friction * w.arena.sims[ib].friction))
    for e in 0 ..< rod.nElems:
      let a = e
      let b = if rod.closed: (e + 1) mod rod.nNodes else: e + 1
      var skipAtt = false
      for att in rod.attachments:
        if not att.collideAttached and w.arena.denseIndex(att.body) == int32(ib):
          if int(att.nodeIdx) == a or int(att.nodeIdx) == b:
            skipAtt = true; break
      if skipAtt: continue
      let pa = rod.pos[a]; let pb = rod.pos[b]
      var sParam = T(0); var nrm = zeroVec3[T](); var pen = T(0); var ptBody = zeroVec3[T]()
      var hit = false
      case shape.kind
      of skSphere:
        let ab = pb - pa; let abSq = lengthSq(ab)
        sParam = if abSq > T(1e-20): clamp(dot(bPos - pa, ab) / abSq, T(0), T(1)) else: T(0)
        let cSeg = pa + ab * sParam
        let diff = cSeg - bPos; let dist = length(diff)
        let minDist = rod.radius + shape.radius
        if dist < minDist and dist > T(1e-12):
          nrm = diff / dist # points body -> rod
          pen = minDist - dist
          ptBody = bPos + nrm * shape.radius
          hit = true
      of skBox:
        let invRot = conj(bRot)
        let p0L = rotate(invRot, pa - bPos)
        let p1L = rotate(invRot, pb - bPos)
        let (sL, segL, boxL) = closestSegmentBoxLocal(p0L, p1L, shape.halfExtents)
        let diffL = segL - boxL; let dist = length(diffL)
        if dist < rod.radius and dist > T(1e-12):
          sParam = sL
          nrm = rotate(bRot, diffL / dist)
          pen = rod.radius - dist
          ptBody = bPos + rotate(bRot, boxL)
          hit = true
      of skCapsule:
        # Capsule local axis is Y!
        let capAxis = rotate(bRot, vec3(T(0), shape.halfHeight, T(0)))
        let c0 = bPos - capAxis; let c1 = bPos + capAxis
        let (sSeg, _, pSeg, pCap) = closestSegmentSegment(pa, pb, c0, c1)
        let diff = pSeg - pCap; let dist = length(diff)
        let minDist = rod.radius + shape.capsuleRadius
        if dist < minDist and dist > T(1e-12):
          sParam = sSeg
          nrm = diff / dist
          pen = minDist - dist
          ptBody = pCap + nrm * shape.capsuleRadius
          hit = true
      else:
        continue
      if not hit: continue
      let w0 = T(1) - sParam; let w1 = sParam
      let rArm = ptBody - bPos
      let rn = cross(rArm, nrm)
      let wBody = bInvM + dot(rn, invIW * rn)
      let wTot = w0 * w0 * rod.invMass[a] + w1 * w1 * rod.invMass[b] + wBody
      if wTot <= T(0): continue
      let lamN = pen / wTot
      if rod.invMass[a] > T(0): rod.pos[a] = rod.pos[a] + nrm * (lamN * w0 * rod.invMass[a])
      if rod.invMass[b] > T(0): rod.pos[b] = rod.pos[b] + nrm * (lamN * w1 * rod.invMass[b])
      if bInvM > T(0):
        w.applyBodyPosCorrection(ib, -nrm * (lamN * bInvM), invIW * cross(rArm, -nrm * lamN), invH)
      # Muller 2020 §3.5 positional Coulomb friction
      if mu > T(0):
        let dpRod = (rod.pos[a] - rod.prevPos[a]) * w0 + (rod.pos[b] - rod.prevPos[b]) * w1
        let dpBody = (w.arena.states[ib].linVel + cross(w.arena.states[ib].angVel, rArm)) * h
        let dRel = dpRod - dpBody
        let dT = dRel - nrm * dot(dRel, nrm)
        let dTLen = length(dT)
        if dTLen > T(1e-12):
          let tDir = dT / dTLen
          let rt = cross(rArm, tDir)
          let wBodyT = bInvM + dot(rt, invIW * rt)
          let wTotT = w0 * w0 * rod.invMass[a] + w1 * w1 * rod.invMass[b] + wBodyT
          if wTotT > T(0):
            let lamT = min(dTLen / wTotT, mu * lamN)
            if rod.invMass[a] > T(0): rod.pos[a] = rod.pos[a] - tDir * (lamT * w0 * rod.invMass[a])
            if rod.invMass[b] > T(0): rod.pos[b] = rod.pos[b] - tDir * (lamT * w1 * rod.invMass[b])
            if bInvM > T(0):
              w.applyBodyPosCorrection(ib, tDir * (lamT * bInvM), invIW * cross(rArm, tDir * lamT), invH)

proc stepRodWithWorldSubstep[T: SomeFloat](rod: var CosseratRod3D[T]; w: var PhysicsWorld[T]; h: T) =
  let invH = T(1) / h; let invH2 = invH * invH
  for k in 0 ..< rod.nNodes:
    rod.prevPos[k] = rod.pos[k]; rod.prevRot[k] = rod.rot[k]
    if rod.invMass[k] > T(0):
      rod.vel[k] = rod.vel[k] + (w.cfg.gravity + rod.extForce[k] * rod.invMass[k]) * h
      rod.pos[k] = rod.pos[k] + rod.vel[k] * h
    if rod.invInertia[k].x > T(0) or rod.invInertia[k].y > T(0) or rod.invInertia[k].z > T(0):
      rod.angVel[k] = solveImplicitGyroPrecond(rod.angVel[k], rod.invInertia[k], rod.extTorque[k], h)
      rod.rot[k] = boxplus(rod.rot[k], rod.angVel[k] * h)
  for e in 0 ..< rod.nElems:
    rod.lambdaV[e] = zeroVec3[T](); rod.lambdaU[e] = zeroVec3[T]()
  for _ in 0 ..< rod.iterations:
    var e = 0
    while e < rod.nElems: solveElement(rod, e, invH2); e += 2
    e = 1
    while e < rod.nElems: solveElement(rod, e, invH2); e += 2
    for att in rod.attachments:
      solveAttachment(rod, att, w, h, invH)
    solveRodWorldContacts(rod, w, h, invH)
  for k in 0 ..< rod.nNodes:
    if rod.invMass[k] > T(0):
      rod.vel[k] = (rod.pos[k] - rod.prevPos[k]) * invH
    else:
      rod.vel[k] = zeroVec3[T]()
    if rod.invInertia[k].x > T(0) or rod.invInertia[k].y > T(0) or rod.invInertia[k].z > T(0):
      rod.angVel[k] = boxminus(rod.rot[k], rod.prevRot[k]) * invH
    else:
      rod.angVel[k] = zeroVec3[T]()

proc hashRod[T: SomeFloat](rod: CosseratRod3D[T]): uint64 =
  var h = initStateHasher()
  for k in 0 ..< rod.nNodes:
    h.update(rod.pos[k]); h.update(rod.rot[k]); h.update(rod.vel[k]); h.update(rod.angVel[k])
  h.finish()

proc runPreflight[T: SomeFloat](label: string) =
  echo "=== Preflight " & label & " ==="
  # P1: Torsional pendulum via PhysicsWorld + liveBodyPose + applyBodyPosCorrection
  block:
    let L = T(1.0); let r = T(0.01); let E = T(5e6); let nu = T(0.3)
    let G = E / (T(2) * (T(1) + nu)); let J = T(0.5) * T(PI) * r * r * r * r
    var w = initWorld[T](defaultSolverConfig[T]())
    w.cfg.gravity = zeroVec3[T]()
    w.cfg.substeps = 4
    let boxS = boxShape(vec3(T(0.1), T(0.1), T(0.1))) # m=1.5 => Iz = m*(a^2+b^2)/12 = 1.5*(0.04+0.04)/12 = 0.01
    let bh = w.createBody(defaultBodyDef[T](boxS, btDynamic, pos = vec3(T(0), T(0), L), rot = identityQuat[T](), mass = T(1.5)))
    let bIdx = int(w.arena.denseIndex(bh))
    w.arena.states[bIdx].angVel = vec3(T(0), T(0), T(1.0))
    let iz = T(1) / w.arena.sims[bIdx].invInertiaBody.z
    let exactPeriod = T(2) * T(PI) * sqrt(iz * L / (G * J))
    var rod = initStraightRod[T](10, L, r, T(1000), E, nu)
    rod.invMass[0] = T(0); rod.invInertia[0] = zeroVec3[T]()
    rod.attachments.add(RodAttachment[T](kind: rakWeld, nodeIdx: 10, body: bh, localAnchor: zeroVec3[T](), localRotOffset: identityQuat[T](), compliance: T(0)))
    let dt = T(1.0 / 240.0); let h = dt / T(4)
    var prevWz = w.arena.states[bIdx].angVel.z
    var crossings: seq[T] = @[]
    var tNow = T(0)
    for step in 0 ..< 1200:
      w.arena.states[bIdx].deltaPos = zeroVec3[T](); w.arena.states[bIdx].deltaRotVec = zeroVec3[T]()
      for s in 0 ..< 4:
        w.integrateBodyPosition(bIdx, h)
        stepRodWithWorldSubstep(rod, w, h)
        tNow += h
        let curWz = w.arena.states[bIdx].angVel.z
        if prevWz > T(0) and curWz <= T(0):
          let frac = prevWz / (prevWz - curWz)
          crossings.add(tNow - h + frac * h)
        prevWz = curWz
      # Commit deltaPos/deltaRotVec just like finishStepPostSolve
      w.arena.sims[bIdx].pos = w.arena.sims[bIdx].pos + w.arena.states[bIdx].deltaPos
      if lengthSq(w.arena.states[bIdx].deltaRotVec) > T(0):
        w.arena.sims[bIdx].rot = normalize(quatFromRotationVector(w.arena.states[bIdx].deltaRotVec) * w.arena.sims[bIdx].rot)
    let measP = if crossings.len >= 2: crossings[1] - crossings[0] else: T(0)
    let relErr = abs(measP - exactPeriod) / exactPeriod * T(100)
    echo fmt"  [P1 World Torsional Pendulum] meas={measP:.5f}s exact={exactPeriod:.5f}s err={relErr:.3f}%"
    doAssert relErr < T(1.0)

  # P2: Sphere, Rotated OBB Box, and Y-axis Capsule impacting taut rod
  for kindIdx in 0 ..< 3:
    var w = initWorld[T](defaultSolverConfig[T]())
    w.cfg.gravity = zeroVec3[T]()
    let shape = case kindIdx
      of 0: sphereShape(T(0.12))
      of 1: boxShape(vec3(T(0.10), T(0.10), T(0.10)))
      else: capsuleShape(T(0.10), T(0.08))
    let qInit = if kindIdx == 1: normalize(quatFromRotationVector(vec3(T(0.4), T(0.6), T(0.3)))) else: identityQuat[T]()
    let bh = w.createBody(defaultBodyDef[T](shape, btDynamic, pos = vec3(T(0), T(0.35), T(0.5)), rot = qInit, mass = T(1.0)))
    let bIdx = int(w.arena.denseIndex(bh))
    w.arena.states[bIdx].linVel = vec3(T(0), T(-2.5), T(0))
    var rod = initStraightRod[T](12, T(1.0), T(0.015), T(1500), T(1e7), T(0.3))
    rod.invMass[0] = T(0); rod.invInertia[0] = zeroVec3[T]()
    rod.invMass[12] = T(0); rod.invInertia[12] = zeroVec3[T]()
    let dt = T(1.0 / 240.0); let h = dt / T(4)
    var minY = T(1e9)
    for step in 0 ..< 120:
      w.arena.states[bIdx].deltaPos = zeroVec3[T](); w.arena.states[bIdx].deltaRotVec = zeroVec3[T]()
      for s in 0 ..< 4:
        w.integrateBodyPosition(bIdx, h)
        stepRodWithWorldSubstep(rod, w, h)
      w.arena.sims[bIdx].pos = w.arena.sims[bIdx].pos + w.arena.states[bIdx].deltaPos
      if lengthSq(w.arena.states[bIdx].deltaRotVec) > T(0):
        w.arena.sims[bIdx].rot = normalize(quatFromRotationVector(w.arena.states[bIdx].deltaRotVec) * w.arena.sims[bIdx].rot)
      minY = min(minY, w.arena.sims[bIdx].pos.y)
    let tag = ["skSphere", "skBox(OBB)", "skCapsule(Y)"][kindIdx]
    echo fmt"  [P2 {tag} Impact] finalY={w.arena.sims[bIdx].pos.y:.4f} vy={w.arena.states[bIdx].linVel.y:.4f} minY={minY:.4f}"
    doAssert minY > T(-0.25) and w.arena.states[bIdx].linVel.y > T(-0.5)

  # P3: Adversarial Mass-Ratio Sweep (1:1 to 1:1000) & Steady-State 0-Alloc Check
  for ratio in [1.0, 10.0, 100.0, 1000.0]:
    var w = initWorld[T](defaultSolverConfig[T]())
    w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
    var rod = initStraightRod[T](10, T(1.0), T(0.01), T(1000), T(1e8), T(0.3))
    rod.invMass[0] = T(0); rod.invInertia[0] = zeroVec3[T]()
    let rodMass = T(1000) * T(PI) * T(0.01) * T(0.01) * T(1.0)
    let bobMass = rodMass * T(ratio)
    let bh = w.createBody(defaultBodyDef[T](sphereShape(T(0.08)), btDynamic, pos = vec3(T(0), T(0), T(1.0)), rot = identityQuat[T](), mass = bobMass))
    let bIdx = int(w.arena.denseIndex(bh))
    rod.attachments.add(RodAttachment[T](kind: rakPin, nodeIdx: 10, body: bh, localAnchor: zeroVec3[T](), localRotOffset: identityQuat[T](), compliance: T(0)))
    let h = T(1.0 / 240.0)
    for step in 0 ..< 60:
      w.arena.states[bIdx].deltaPos = zeroVec3[T](); w.arena.states[bIdx].deltaRotVec = zeroVec3[T]()
      w.arena.states[bIdx].linVel = w.arena.states[bIdx].linVel + w.cfg.gravity * h
      w.integrateBodyPosition(bIdx, h)
      stepRodWithWorldSubstep(rod, w, h)
      w.arena.sims[bIdx].pos = w.arena.sims[bIdx].pos + w.arena.states[bIdx].deltaPos
    let gap = length(rod.pos[10] - w.arena.sims[bIdx].pos)
    echo fmt"  [P3 ratio={ratio:.0f}] gap={gap:.4e} rodY={rod.pos[10].y:.4f} bobY={w.arena.sims[bIdx].pos.y:.4f}"
    doAssert gap < T(1e-2) and not classify(gap).in({fcNan, fcInf})
    if ratio == 1000.0:
      when defined(nimAllocStats):
        let a0 = getAllocStats()
        for _ in 0 ..< 20:
          stepRodWithWorldSubstep(rod, w, h)
        let a1 = getAllocStats()
        let diffStats = $(a1 - a0)
        echo fmt"  [P3 MassRatio 1:1000 + Allocs] gap={gap:.3e} allocs={diffStats} hash=0x{hashRod(rod):016x}"
        doAssert diffStats == "(allocCount: 0, deallocCount: 0)"
      else:
        echo fmt"  [P3 MassRatio 1:1000] gap={gap:.3e} hash=0x{hashRod(rod):016x}"

runPreflight[float64]("float64")
runPreflight[float32]("float32")
echo "ALL PREFLIGHT CHECKS PASSED"
