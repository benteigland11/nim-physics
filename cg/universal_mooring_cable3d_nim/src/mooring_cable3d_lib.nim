## Generic 3D lumped-mass mooring line / subsea cable dynamics (T: SomeFloat, y-up).
##
## Tension-only XPBD segment constraints with XPBD axial damping, anisotropic
## (normal / axial) added mass, Morison normal/axial drag, fluid inertia,
## buoyancy with partial submergence, positional seabed contact with split
## axial/transverse Coulomb friction, clump weights / inline buoys, and
## elastic-catenary initialisation (free hanging or seabed touchdown).
## Node coordinates are stored relative to a per-line origin for f32 accuracy.
## Nim stdlib only.

import std/math

type
  MoorVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  MoorAddedMassMode* = enum
    mamAnisotropic
    mamIsotropicNormal

  MoorLineType*[T: SomeFloat] = object
    diameter*: T
    massPerLen*: T
    volumePerLen*: T
    ea*: T
    dampingBA*: T
    cdNormal*, cdAxial*: T
    caNormal*, caAxial*: T
    seabedMuAxial*, seabedMuTransverse*: T
    addedMassMode*: MoorAddedMassMode

  MoorEndKind* = enum
    meFixed
    meBody
    meFree

  MoorEnd*[T: SomeFloat] = object
    kind*: MoorEndKind
    bodyIndex*: int32
    localAnchor*: MoorVec3[T]
    target*: MoorVec3[T]
    tension*: MoorVec3[T]

  MoorEnv*[T: SomeFloat] = object
    waterY*, rho*, g*: T
    seabedY*: T
    seabedEnabled*: bool
    current*: MoorVec3[T]

  MoorFluidSample*[T: SomeFloat] = object
    u*, duDt*: MoorVec3[T]
    eta*: T

  MoorFluidFn*[T: SomeFloat] = proc (pWorld: MoorVec3[T]; t: T): MoorFluidSample[T] {.nimcall, noSideEffect, gcsafe.}

  MoorLine*[T: SomeFloat] = object
    lineType*: MoorLineType[T]
    nSegments*: int
    unstretchedLength*: T
    l0*: T
    origin*: MoorVec3[T]
    pos*, prevPos*, vel*: seq[MoorVec3[T]]
    mass*, extraMass*, extraVol*: seq[T]
    tangent*: seq[MoorVec3[T]]
    tensionLambda*: seq[T]
    endA*, endB*: MoorEnd[T]
    lambdaEndA*, lambdaEndB*: MoorVec3[T]
    iterations*: int
    active*: bool
    extForce*: seq[MoorVec3[T]]   ## optional per-node external force (N)
    velDamping*: T                ## optional per-substep velocity damping fraction
    fixedA*, fixedB*: bool
    compressiveCount*: int
    fluidU*, fluidDuDt*: seq[MoorVec3[T]]  ## optional per-node fluid samples (world frame)
    fluidEta*: seq[T]
    useFluidSamples*: bool
    invMPar*, invMPerp*: seq[T]            ## cached per-substep directional inverse masses (0 if pinned)

func moorVec3*[T: SomeFloat](x, y, z: T): MoorVec3[T] {.inline.} =
  MoorVec3[T](x: x, y: y, z: z)

func moorZero*[T: SomeFloat](): MoorVec3[T] {.inline.} =
  MoorVec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: MoorVec3[T]): MoorVec3[T] {.inline.} =
  moorVec3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`*[T: SomeFloat](a, b: MoorVec3[T]): MoorVec3[T] {.inline.} =
  moorVec3(a.x - b.x, a.y - b.y, a.z - b.z)
func `-`*[T: SomeFloat](a: MoorVec3[T]): MoorVec3[T] {.inline.} =
  moorVec3(-a.x, -a.y, -a.z)
func `*`*[T: SomeFloat](a: MoorVec3[T], s: T): MoorVec3[T] {.inline.} =
  moorVec3(a.x * s, a.y * s, a.z * s)
func `*`*[T: SomeFloat](s: T, a: MoorVec3[T]): MoorVec3[T] {.inline.} =
  moorVec3(a.x * s, a.y * s, a.z * s)
func `/`*[T: SomeFloat](a: MoorVec3[T], s: T): MoorVec3[T] {.inline.} =
  moorVec3(a.x / s, a.y / s, a.z / s)
func moorDot*[T: SomeFloat](a, b: MoorVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z
func moorNorm*[T: SomeFloat](a: MoorVec3[T]): T {.inline.} =
  sqrt(moorDot(a, a))

func defaultMoorLineType*[T: SomeFloat](): MoorLineType[T] =
  MoorLineType[T](diameter: T(0.1), massPerLen: T(500) / T(9.81), volumePerLen: T(0),
    ea: T(1e8), dampingBA: T(0), cdNormal: T(1.6), cdAxial: T(0.05),
    caNormal: T(1.0), caAxial: T(0.0), seabedMuAxial: T(0), seabedMuTransverse: T(0),
    addedMassMode: mamAnisotropic)

func defaultMoorEnv*[T: SomeFloat](): MoorEnv[T] =
  MoorEnv[T](waterY: T(-1e9), rho: T(1025), g: T(9.81), seabedY: T(-1e9),
    seabedEnabled: false, current: moorZero[T]())

func volumePerLenOf*[T: SomeFloat](lt: MoorLineType[T]): T {.inline.} =
  if lt.volumePerLen > T(0): lt.volumePerLen
  else: T(PI) * lt.diameter * lt.diameter / T(4)

func elasticCatenaryPoint*[T: SomeFloat](H, Va, w, ea, s: T): tuple[x, z: T] =
  ## Elastic free-hanging profile; s = unstretched arc length from the start end,
  ## Va = vertical tension component at the start end.
  let hh = max(H, T(1e-30))
  let ww = if abs(w) > T(1e-30): w else: T(1e-30)
  result.x = hh / ww * (arcsinh((Va + ww * s) / hh) - arcsinh(Va / hh)) + hh * s / ea
  result.z = hh / ww * (sqrt(T(1) + ((Va + ww * s) / hh)^2) - sqrt(T(1) + (Va / hh)^2)) +
    (Va * s + ww * s * s / T(2)) / ea

func solveFreeHangingCatenary*[T: SomeFloat](w, ea, length, spanX, spanZ: T): tuple[h, va: T, ok: bool] =
  ## Damped Newton with backtracking on (H, Va). spanX >= 0 horizontal, spanZ vertical.
  let chord = sqrt(spanX * spanX + spanZ * spanZ)
  var H = max(T(1e-3) * abs(w) * length,
    abs(w) * spanX * spanX / max(T(1e-9), T(8) * max(T(1e-6), length - chord)) * T(0.5))
  var Va = T(0.5) * w * (spanZ - length)
  proc resid(H, Va: T): T =
    let p = elasticCatenaryPoint(H, Va, w, ea, length)
    let fx = p.x - spanX
    let fz = p.z - spanZ
    fx * fx + fz * fz
  let tol: T = when T is float32: T(2e-6) else: T(1e-12)
  for it in 0 ..< 300:
    let p0 = elasticCatenaryPoint(H, Va, w, ea, length)
    let fx = p0.x - spanX
    let fz = p0.z - spanZ
    if abs(fx) < tol * length and abs(fz) < tol * length:
      return (H, Va, true)
    let e: T = when T is float32: T(1e-3) else: T(1e-7)
    let p1 = elasticCatenaryPoint(H * (T(1) + e), Va, w, ea, length)
    let m1 = elasticCatenaryPoint(H * (T(1) - e), Va, w, ea, length)
    let j11 = (p1.x - m1.x) / (T(2) * e * H)
    let j21 = (p1.z - m1.z) / (T(2) * e * H)
    let dv = max(T(1), abs(Va)) * e
    let p2 = elasticCatenaryPoint(H, Va + dv, w, ea, length)
    let m2 = elasticCatenaryPoint(H, Va - dv, w, ea, length)
    let j12 = (p2.x - m2.x) / (T(2) * dv)
    let j22 = (p2.z - m2.z) / (T(2) * dv)
    let det = j11 * j22 - j12 * j21
    if abs(det) < T(1e-30) or classify(det) in {fcNan, fcInf, fcNegInf}: break
    let stepH = -(j22 * fx - j12 * fz) / det
    let stepV = -(-j21 * fx + j11 * fz) / det
    let r0 = fx * fx + fz * fz
    var a = T(1)
    for ls in 0 ..< 60:
      let Hn = H + a * stepH
      if Hn > T(0) and resid(Hn, Va + a * stepV) <= (T(1) - T(1e-4) * a) * r0:
        break
      a *= T(0.5)
    H += a * stepH
    Va += a * stepV
    if classify(H) in {fcNan, fcInf, fcNegInf}: break
  (H, Va, false)

func seabedSuspendedLen[T: SomeFloat](H, w, ea, height: T): T =
  var lo = T(0)
  var hi = max(height, T(1e-9)) * T(2) + T(1)
  for _ in 0 ..< 200:
    if elasticCatenaryPoint(H, T(0), w, ea, hi).z >= height: break
    hi *= T(2)
  for _ in 0 ..< 120:
    let mid = T(0.5) * (lo + hi)
    if elasticCatenaryPoint(H, T(0), w, ea, mid).z < height: lo = mid
    else: hi = mid
  T(0.5) * (lo + hi)

func seabedSpanOf*[T: SomeFloat](H, w, ea, length, height: T): tuple[span, suspended: T] =
  ## Anchor-to-fairlead span for horizontal tension H (elastic, frictionless seabed).
  let ls = seabedSuspendedLen(H, w, ea, height)
  let laid = length - ls
  let suspX = elasticCatenaryPoint(H, T(0), w, ea, ls).x
  (laid * (T(1) + H / ea) + suspX, ls)

func solveSeabedCatenary*[T: SomeFloat](w, ea, length, fairleadHeight, span: T):
    tuple[h, suspended, laid: T, liftedOff, ok: bool] =
  ## Bisection on H(X) for a line anchored on a flat frictionless seabed.
  if w <= T(0) or fairleadHeight <= T(0) or length <= T(0):
    return (T(0), T(0), T(0), false, false)
  var hLo = T(1e-12) * w * length
  var hHi = w * length * T(1e6)
  for _ in 0 ..< 200:
    let mid = sqrt(hLo * hHi)
    if elasticCatenaryPoint(mid, T(0), w, ea, length).z > fairleadHeight: hLo = mid
    else: hHi = mid
  let hLift = sqrt(hLo * hHi)
  let xLift = elasticCatenaryPoint(hLift, T(0), w, ea, length).x
  if span >= xLift:
    return (hLift, length, T(0), true, true)
  var lo = T(1e-14) * w * length
  var hi = hLift
  for _ in 0 ..< 300:
    let mid = sqrt(lo * hi)
    if seabedSpanOf(mid, w, ea, length, fairleadHeight).span < span: lo = mid
    else: hi = mid
  let H = sqrt(lo * hi)
  let ls = seabedSpanOf(H, w, ea, length, fairleadHeight).suspended
  (H, ls, length - ls, false, true)

func nodeWorldPos*[T: SomeFloat](line: MoorLine[T]; k: int): MoorVec3[T] {.inline.} =
  line.origin + line.pos[k]

proc setMoorNodeAttachment*[T: SomeFloat](line: var MoorLine[T]; node: int; extraMass, extraVol: T) =
  if node < 0 or node >= line.mass.len: return
  line.extraMass[node] = extraMass
  line.extraVol[node] = extraVol

func attrLen*[T: SomeFloat](line: MoorLine[T]; k: int): T {.inline.} =
  if k == 0 or k == line.nSegments: T(0.5) * line.l0 else: line.l0

func computeTangent[T: SomeFloat](line: MoorLine[T]; k: int): MoorVec3[T] =
  let n = line.nSegments
  var t: MoorVec3[T]
  if k == 0: t = line.pos[1] - line.pos[0]
  elif k == n: t = line.pos[n] - line.pos[n - 1]
  else:
    let a = line.pos[k] - line.pos[k - 1]
    let b = line.pos[k + 1] - line.pos[k]
    let na = moorNorm(a)
    let nb = moorNorm(b)
    t = (if na > T(0): a / na else: a) + (if nb > T(0): b / nb else: b)
  let nt = moorNorm(t)
  if nt > T(1e-20): t / nt else: moorVec3(T(0), T(1), T(0))

proc updateMoorTangents*[T: SomeFloat](line: var MoorLine[T]) =
  when defined(cgReferenceKernels):
    for k in 0 .. line.nSegments:
      line.tangent[k] = computeTangent(line, k)
  else:
    let n = line.nSegments
    line.tangent[0] = computeTangent(line, 0)
    if n > 1:
      var previous = line.pos[1] - line.pos[0]
      var previousNorm = moorNorm(previous)
      var previousUnit = (if previousNorm > T(0): previous / previousNorm else: previous)
      for k in 1 ..< n:
        let current = line.pos[k + 1] - line.pos[k]
        let currentNorm = moorNorm(current)
        let currentUnit = (if currentNorm > T(0): current / currentNorm else: current)
        let t = previousUnit + currentUnit
        let nt = moorNorm(t)
        line.tangent[k] = (if nt > T(1e-20): t / nt else: moorVec3(T(0), T(1), T(0)))
        previous = current
        previousNorm = currentNorm
        previousUnit = currentUnit
    if n >= 1:
      line.tangent[n] = computeTangent(line, n)

proc setMoorEndKinds*[T: SomeFloat](line: var MoorLine[T]; kindA, kindB: MoorEndKind) =
  line.endA.kind = kindA
  line.endB.kind = kindB
  line.fixedA = kindA == meFixed
  line.fixedB = kindB == meFixed

proc initMoorLine*[T: SomeFloat](lt: MoorLineType[T]; nSegments: int; length: T;
    anchorWorld, fairleadWorld: MoorVec3[T]; env: MoorEnv[T]): MoorLine[T] =
  ## Allocates all seqs once; initial shape from the elastic catenary (with seabed
  ## touchdown if the anchor rests on the seabed), straight profile otherwise.
  let n = max(1, nSegments)
  result.lineType = lt
  result.nSegments = n
  result.unstretchedLength = length
  result.l0 = length / T(n)
  result.origin = anchorWorld
  result.iterations = max(8, 4 * n)
  result.active = true
  for k in 0 .. n:
    result.pos.add(moorZero[T]())
    result.prevPos.add(moorZero[T]())
    result.vel.add(moorZero[T]())
    result.mass.add(if k == 0 or k == n: T(0.5) * lt.massPerLen * result.l0 else: lt.massPerLen * result.l0)
    result.extraMass.add(T(0))
    result.extraVol.add(T(0))
    result.tangent.add(moorVec3(T(0), T(1), T(0)))
    result.extForce.add(moorZero[T]())
    result.fluidU.add(moorZero[T]())
    result.fluidDuDt.add(moorZero[T]())
    result.fluidEta.add(T(0))
    result.invMPar.add(T(0))
    result.invMPerp.add(T(0))
  for e in 0 ..< n: result.tensionLambda.add(T(0))
  result.endA = MoorEnd[T](kind: meFixed, bodyIndex: -1, target: moorZero[T]())
  result.endB = MoorEnd[T](kind: meFixed, bodyIndex: -1, target: fairleadWorld - anchorWorld)
  result.fixedA = true
  result.fixedB = true

  let b = fairleadWorld - anchorWorld
  let spanH = sqrt(b.x * b.x + b.z * b.z)
  let g = if env.g > T(0): env.g else: T(9.81)
  let wSub = (lt.massPerLen - env.rho * volumePerLenOf(lt)) * g
  let chord = moorNorm(b)
  var placed = false
  let radius = lt.diameter / T(2)
  let bedTol = T(1e-6) * max(T(1), abs(env.seabedY)) + T(1e-9)
  let anchorOnBed = env.seabedEnabled and abs(anchorWorld.y - (env.seabedY + radius)) <= bedTol
  if wSub > T(0) and chord < length * T(1.0000001) and spanH > T(1e-9) * length:
    let ux = b.x / spanH
    let uz = b.z / spanH
    if anchorOnBed and b.y > T(0):
      let sol = solveSeabedCatenary(wSub, lt.ea, length, b.y, spanH)
      if sol.ok:
        if not sol.liftedOff:
          for k in 0 .. n:
            let s = T(k) * result.l0
            var xx, yy: T
            if s <= sol.laid:
              xx = s * (T(1) + sol.h / lt.ea)
              yy = T(0)
            else:
              let p = elasticCatenaryPoint(sol.h, T(0), wSub, lt.ea, s - sol.laid)
              xx = sol.laid * (T(1) + sol.h / lt.ea) + p.x
              yy = p.z
            result.pos[k] = moorVec3(xx * ux, yy, xx * uz)
          placed = true
        else:
          let fh = solveFreeHangingCatenary(wSub, lt.ea, length, spanH, b.y)
          if fh.ok:
            for k in 0 .. n:
              let p = elasticCatenaryPoint(fh.h, fh.va, wSub, lt.ea, T(k) * result.l0)
              result.pos[k] = moorVec3(p.x * ux, p.z, p.x * uz)
            placed = true
    elif not anchorOnBed:
      let fh = solveFreeHangingCatenary(wSub, lt.ea, length, spanH, b.y)
      if fh.ok:
        placed = true
        for k in 0 .. n:
          let p = elasticCatenaryPoint(fh.h, fh.va, wSub, lt.ea, T(k) * result.l0)
          result.pos[k] = moorVec3(p.x * ux, p.z, p.x * uz)
          if env.seabedEnabled and result.pos[k].y + anchorWorld.y < env.seabedY + radius:
            placed = false
  if not placed:
    for k in 0 .. n:
      result.pos[k] = b * (T(k) / T(n))
  for k in 0 .. n:
    result.prevPos[k] = result.pos[k]
  result.updateMoorTangents()

# ---------------------------------------------------------------- dynamics
func submergedFrac*[T: SomeFloat](line: MoorLine[T]; env: MoorEnv[T]; k: int; eta: T): T {.inline.} =
  let d = line.lineType.diameter
  let surf = env.waterY + eta
  let y = line.pos[k].y + line.origin.y
  if d <= T(0):
    return (if y < surf: T(1) else: T(0))
  clamp(T(0.5) + (surf - y) / d, T(0), T(1))

func effMasses*[T: SomeFloat](line: MoorLine[T]; env: MoorEnv[T]; k: int): tuple[mPar, mPerp: T] {.inline.} =
  let lt = line.lineType
  let m = line.mass[k] + line.extraMass[k]
  let Vk = volumePerLenOf(lt) * attrLen(line, k) + line.extraVol[k]
  let eta = if line.useFluidSamples: line.fluidEta[k] else: T(0)
  let s = line.submergedFrac(env, k, eta)
  let rhoV = env.rho * Vk * s
  if lt.addedMassMode == mamAnisotropic:
    (m + rhoV * lt.caAxial, m + rhoV * lt.caNormal)
  else:
    (m + rhoV * lt.caNormal, m + rhoV * lt.caNormal)

func nodePinned*[T: SomeFloat](line: MoorLine[T]; k: int): bool {.inline.} =
  (k == 0 and line.fixedA) or (k == line.nSegments and line.fixedB)

func invMassDir[T: SomeFloat](line: MoorLine[T]; env: MoorEnv[T]; k: int; dir: MoorVec3[T]): T {.inline.} =
  if line.nodePinned(k): return T(0)
  let (mPar, mPerp) = line.effMasses(env, k)
  if mPar == mPerp: return T(1) / mPerp
  let c = moorDot(dir, line.tangent[k])
  (T(1) - c * c) / mPerp + c * c / mPar

func applyInvMass*[T: SomeFloat](line: MoorLine[T]; env: MoorEnv[T]; k: int; f: MoorVec3[T]): MoorVec3[T] {.inline.} =
  if line.nodePinned(k): return moorZero[T]()
  let (mPar, mPerp) = line.effMasses(env, k)
  if mPar == mPerp: return f / mPerp
  let q = line.tangent[k]
  let fq = q * moorDot(f, q)
  fq / mPar + (f - fq) / mPerp

func nodeInvMassMatrix*[T: SomeFloat](line: MoorLine[T]; env: MoorEnv[T]; k: int): array[9, T] {.inline.} =
  ## Row-major 3x3 inverse mass matrix of node k (all zero if pinned).
  let ip = line.invMPerp[k]
  let ia = line.invMPar[k]
  if ip == T(0) and ia == T(0): return
  let q = line.tangent[k]
  let qq = [q.x, q.y, q.z]
  for i in 0 .. 2:
    for j in 0 .. 2:
      result[3 * i + j] = (if i == j: ip else: T(0)) + (ia - ip) * qq[i] * qq[j]

proc predictMoorNodes*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T];
    fluid: MoorFluidFn[T]; t, h: T; gravity: MoorVec3[T]) =
  ## Symplectic Euler prediction with weight, buoyancy, Morison drag and fluid inertia.
  let lt = line.lineType
  let n = line.nSegments
  line.updateMoorTangents()
  for k in 0 .. n:
    line.prevPos[k] = line.pos[k]
  if line.fixedA:
    line.pos[0] = line.endA.target
  if line.fixedB:
    line.pos[n] = line.endB.target
  let vpl = volumePerLenOf(lt)
  for k in 0 .. n:
    if line.nodePinned(k):
      line.vel[k] = moorZero[T]()
      line.invMPar[k] = T(0)
      line.invMPerp[k] = T(0)
      continue
    let pw = line.origin + line.pos[k]
    var fs = MoorFluidSample[T](u: moorZero[T](), duDt: moorZero[T](), eta: T(0))
    if line.useFluidSamples:
      fs = MoorFluidSample[T](u: line.fluidU[k], duDt: line.fluidDuDt[k], eta: line.fluidEta[k])
    elif not fluid.isNil: fs = fluid(pw, t)
    let lk = attrLen(line, k)
    let Vk = vpl * lk + line.extraVol[k]
    let s = line.submergedFrac(env, k, fs.eta)
    let mDry = line.mass[k] + line.extraMass[k]
    let rhoV = env.rho * Vk * s
    let mPerp = mDry + rhoV * lt.caNormal
    let mPar = if lt.addedMassMode == mamAnisotropic: mDry + rhoV * lt.caAxial else: mPerp
    let ip = T(1) / mPerp
    let ia = T(1) / mPar
    line.invMPar[k] = ia
    line.invMPerp[k] = ip
    var f = gravity * mDry
    f.y += rhoV * env.g
    let q = line.tangent[k]
    let vr = fs.u + env.current - line.vel[k]
    let vrq = q * moorDot(vr, q)
    let vrn = vr - vrq
    f = f + vrn * (T(0.5) * env.rho * lt.diameter * lk * lt.cdNormal * moorNorm(vrn) * s)
    f = f + vrq * (T(0.5) * env.rho * T(PI) * lt.diameter * lk * lt.cdAxial * moorNorm(vrq) * s)
    let aq = q * moorDot(fs.duDt, q)
    let an = fs.duDt - aq
    f = f + (an * (T(1) + lt.caNormal) + aq * (T(1) + lt.caAxial)) * rhoV
    f = f + line.extForce[k]
    let fq = q * moorDot(f, q)
    let acc = fq * ia + (f - fq) * ip
    line.vel[k] = line.vel[k] + acc * h
    line.pos[k] = line.pos[k] + line.vel[k] * h
  for e in 0 ..< n: line.tensionLambda[e] = T(0)
  line.lambdaEndA = moorZero[T]()
  line.lambdaEndB = moorZero[T]()

when defined(cgReferenceKernels):
  proc solveMoorSegmentReference[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; e: int; h: T) =
    let a = e
    let b = e + 1
    let d = line.pos[b] - line.pos[a]
    let len = moorNorm(d)
    if len < T(1e-15): return
    let n = d / len
    let C = len - line.l0
    if C <= T(0) and line.tensionLambda[e] == T(0): return
    let iaA = line.invMPar[a]; let ipA = line.invMPerp[a]
    let iaB = line.invMPar[b]; let ipB = line.invMPerp[b]
    let qA = line.tangent[a]; let qB = line.tangent[b]
    let cA = moorDot(n, qA); let cB = moorDot(n, qB)
    let wa = if iaA == ipA: ipA else: (T(1) - cA * cA) * ipA + (cA * cA) * iaA
    let wb = if iaB == ipB: ipB else: (T(1) - cB * cB) * ipB + (cB * cB) * iaB
    let lt = line.lineType
    let alpha = line.l0 / lt.ea
    let at = alpha / (h * h)
    var beta: T
    if lt.dampingBA >= T(0): beta = lt.dampingBA / line.l0
    else: beta = -lt.dampingBA * sqrt(lt.ea * lt.massPerLen)
    let tau = line.tensionLambda[e]
    var dTau: T
    if beta > T(0):
      let gamma = at * (beta * h * h) / h
      let dCa = moorDot(-n, line.pos[a] - line.prevPos[a]) + moorDot(n, line.pos[b] - line.prevPos[b])
      dTau = (C - at * tau + gamma * dCa) / ((T(1) + gamma) * (wa + wb) + at)
    else:
      dTau = (C - at * tau) / (wa + wb + at)
    let newTau = max(T(0), tau + dTau)
    dTau = newTau - tau
    line.tensionLambda[e] = newTau
    let fImp = n * dTau
    if ipA > T(0) or iaA > T(0):
      if iaA == ipA: line.pos[a] = line.pos[a] + fImp * ipA
      else:
        let fq = qA * moorDot(fImp, qA)
        line.pos[a] = line.pos[a] + fq * iaA + (fImp - fq) * ipA
    if ipB > T(0) or iaB > T(0):
      if iaB == ipB: line.pos[b] = line.pos[b] - fImp * ipB
      else:
        let fq = qB * moorDot(fImp, qB)
        line.pos[b] = line.pos[b] - (fq * iaB + (fImp - fq) * ipB)


type MoorCoefficients[T: SomeFloat] = object
  ready: bool
  at, beta, gamma: T

template solveMoorSegmentShared(line, e, h, coef: untyped; T: typedesc; cached: static bool; isotropic: static bool = false) =
  block moorSegment:
    let a = e
    let b = e + 1
    let d = line.pos[b] - line.pos[a]
    let len = moorNorm(d)
    if len < T(1e-15): break moorSegment
    let n = d / len
    let C = len - line.l0
    if C <= T(0) and line.tensionLambda[e] == T(0): break moorSegment
    let iaA = line.invMPar[a]; let ipA = line.invMPerp[a]
    let iaB = line.invMPar[b]; let ipB = line.invMPerp[b]
    var qA, qB: MoorVec3[T]
    var wa, wb: T
    when isotropic:
      wa = ipA
      wb = ipB
    else:
      qA = line.tangent[a]; qB = line.tangent[b]
      let cA = moorDot(n, qA); let cB = moorDot(n, qB)
      wa = if iaA == ipA: ipA else: (T(1) - cA * cA) * ipA + (cA * cA) * iaA
      wb = if iaB == ipB: ipB else: (T(1) - cB * cB) * ipB + (cB * cB) * iaB
    var need = true
    when cached:
      need = not coef.ready
    if need:
      let hh = h * h
      let ea = line.lineType.ea
      let damping = line.lineType.dampingBA
      let alpha = line.l0 / ea
      coef.at = alpha / hh
      if damping >= T(0): coef.beta = damping / line.l0
      else: coef.beta = -damping * sqrt(ea * line.lineType.massPerLen)
      if coef.beta > T(0):
        coef.gamma = coef.at * (coef.beta * h * h) / h
      coef.ready = true
    let at = coef.at
    let beta = coef.beta
    let tau = line.tensionLambda[e]
    var dTau: T
    if beta > T(0):
      let gamma = coef.gamma
      let dCa = moorDot(-n, line.pos[a] - line.prevPos[a]) + moorDot(n, line.pos[b] - line.prevPos[b])
      dTau = (C - at * tau + gamma * dCa) / ((T(1) + gamma) * (wa + wb) + at)
    else:
      dTau = (C - at * tau) / (wa + wb + at)
    let newTau = max(T(0), tau + dTau)
    dTau = newTau - tau
    line.tensionLambda[e] = newTau
    let fImp = n * dTau
    if ipA > T(0) or iaA > T(0):
      if isotropic or iaA == ipA: line.pos[a] = line.pos[a] + fImp * ipA
      else:
        let fq = qA * moorDot(fImp, qA)
        line.pos[a] = line.pos[a] + fq * iaA + (fImp - fq) * ipA
    if ipB > T(0) or iaB > T(0):
      if isotropic or iaB == ipB: line.pos[b] = line.pos[b] - fImp * ipB
      else:
        let fq = qB * moorDot(fImp, qB)
        line.pos[b] = line.pos[b] - (fq * iaB + (fImp - fq) * ipB)

proc solveMoorSegmentEnv*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; e: int; h: T) =
  when defined(cgReferenceKernels):
    solveMoorSegmentReference(line, env, e, h)
  else:
    var coef: MoorCoefficients[T]
    solveMoorSegmentShared(line, e, h, coef, T, false)

proc solveMoorSweepEnv*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; h: T; parity, nSegments: int) =
  ## Solve segments parity, parity+2, ... below nSegments. Coefficients are
  ## computed lazily on the first segment that does not return early.
  var e = parity
  when defined(cgReferenceKernels):
    while e < nSegments:
      solveMoorSegmentReference(line, env, e, h)
      e += 2
  else:
    var coef: MoorCoefficients[T]
    var isotropic = parity >= 0 and parity < nSegments
    if isotropic:
      var j = parity
      while j < nSegments:
        if line.invMPar[j] != line.invMPerp[j] or line.invMPar[j + 1] != line.invMPerp[j + 1]:
          isotropic = false
          break
        j += 2
    if isotropic:
      while e < nSegments:
        solveMoorSegmentShared(line, e, h, coef, T, true, true)
        e += 2
    else:
      while e < nSegments:
        solveMoorSegmentShared(line, e, h, coef, T, true, false)
        e += 2

proc solveMoorSegment*[T: SomeFloat](line: var MoorLine[T]; e: int; h: T) =
  ## Frozen signature; uses a dry environment (no added mass).
  let env = defaultMoorEnv[T]()
  solveMoorSegmentEnv(line, env, e, h)

proc solveMoorSeabed*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; k: int) =
  if not env.seabedEnabled or line.nodePinned(k): return
  let floor = env.seabedY + line.lineType.diameter / T(2) - line.origin.y
  if line.pos[k].y < floor:
    let pen = floor - line.pos[k].y
    line.pos[k].y = floor
    let tx = line.pos[k].x - line.prevPos[k].x
    let tz = line.pos[k].z - line.prevPos[k].z
    let muA = line.lineType.seabedMuAxial
    let muT = line.lineType.seabedMuTransverse
    var q = line.tangent[k]
    q.y = T(0)
    let nq = moorNorm(q)
    if nq > T(1e-12) and muA != muT:
      q = q / nq
      let dax = tx * q.x + tz * q.z
      let trx = tx - dax * q.x
      let trz = tz - dax * q.z
      let lax = abs(dax)
      let ltr = sqrt(trx * trx + trz * trz)
      let sax = if lax <= muA * pen: T(0) else: (lax - muA * pen) / lax
      let str = if ltr <= muT * pen: T(0) else: (ltr - muT * pen) / ltr
      line.pos[k].x = line.prevPos[k].x + dax * sax * q.x + trx * str
      line.pos[k].z = line.prevPos[k].z + dax * sax * q.z + trz * str
    else:
      let tl = sqrt(tx * tx + tz * tz)
      let maxT = muA * pen
      if tl > T(1e-20):
        let scale = if tl <= maxT: T(0) else: (tl - maxT) / tl
        line.pos[k].x = line.prevPos[k].x + tx * scale
        line.pos[k].z = line.prevPos[k].z + tz * scale

func applyMass*[T: SomeFloat](line: MoorLine[T]; env: MoorEnv[T]; k: int; d: MoorVec3[T]): MoorVec3[T] {.inline.} =
  ## Applies the effective nodal mass matrix (anisotropic added mass) to d.
  let (mPar, mPerp) = line.effMasses(env, k)
  let q = line.tangent[k]
  let dq = q * moorDot(d, q)
  dq * mPar + (d - dq) * mPerp

proc solveMoorEndEnv*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; endB: bool; h: T): MoorVec3[T] =
  ## Fixed ends are pinned to their target; the pin impulse M * correction is
  ## accumulated so the end force is available. Body ends are solved by the caller
  ## (returns zero here); free ends are unconstrained.
  let n = line.nSegments
  let k = if endB: n else: 0
  let fixed = if endB: line.fixedB else: line.fixedA
  if not fixed: return moorZero[T]()
  let target = if endB: line.endB.target else: line.endA.target
  let corr = target - line.pos[k]
  let imp = line.applyMass(env, k, corr)
  if endB: line.lambdaEndB = line.lambdaEndB + imp
  else: line.lambdaEndA = line.lambdaEndA + imp
  line.pos[k] = target
  moorZero[T]()

proc solveMoorEnd*[T: SomeFloat](line: var MoorLine[T]; endB: bool; h: T): MoorVec3[T] =
  let env = defaultMoorEnv[T]()
  solveMoorEndEnv(line, env, endB, h)

proc updateMoorVelocities*[T: SomeFloat](line: var MoorLine[T]; h: T) =
  let keep = T(1) - line.velDamping
  for k in 0 .. line.nSegments:
    if line.nodePinned(k):
      line.vel[k] = moorZero[T]()
    else:
      line.vel[k] = (line.pos[k] - line.prevPos[k]) * (keep / h)
  for e in 0 ..< line.nSegments:
    if line.tensionLambda[e] < T(0): inc line.compressiveCount

func segmentTension*[T: SomeFloat](line: MoorLine[T]; e: int; h: T): T {.inline.} =
  if e < 0 or e >= line.nSegments: T(0) else: line.tensionLambda[e] / (h * h)

func moorNodeForce*[T: SomeFloat](line: MoorLine[T]; env: MoorEnv[T]; k: int; eta: T = T(0)):
    tuple[f: MoorVec3[T], drag: MoorVec3[T]] =
  ## Net external nodal load (weight + buoyancy + drag) and drag part, for diagnostics.
  let lt = line.lineType
  let lk = attrLen(line, k)
  let Vk = volumePerLenOf(lt) * lk + line.extraVol[k]
  let s = line.submergedFrac(env, k, eta)
  var f = moorVec3(T(0), -(line.mass[k] + line.extraMass[k]) * env.g, T(0))
  f.y += env.rho * Vk * s * env.g
  let q = line.tangent[k]
  let vr = env.current - line.vel[k]
  let vrq = q * moorDot(vr, q)
  let vrn = vr - vrq
  let fd = vrn * (T(0.5) * env.rho * lt.diameter * lk * lt.cdNormal * moorNorm(vrn) * s) +
    vrq * (T(0.5) * env.rho * T(PI) * lt.diameter * lk * lt.cdAxial * moorNorm(vrq) * s)
  (f + fd, fd)
