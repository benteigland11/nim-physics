## Cycle 97 (Slot 1) Research Prototype:
## Frictional Heating at Solid-Solid Contacts (Blok/Charron/Tian-Kennedy Heat Partitioning)
## & Exact Discrete First-Law Energy Conservation across Rigid-Rigid, Rigid-Soft, and Articulation Contacts.

import std/[math, strformat]

const PiVal = 3.14159265358979323846

type
  Vec3[T: SomeFloat] = object
    x, y, z: T

  Mat3[T: SomeFloat] = object
    m: array[9, T]

  FrictionHeatPartitionKind* = enum
    fhpEqual
    fhpConductivity
    fhpCharron
    fhpBlokPeclet

  FrictionHeatModel*[T: SomeFloat] = object
    enabled*: bool
    partition*: FrictionHeatPartitionKind
    efficiency*: T
    fixedBeta*: T
    contactHalfWidth*: T

  ThermalMat*[T: SomeFloat] = object
    enabled*: bool
    k*: T
    rhoCp*: T
    effusivity*: T
    heatCapacity*: T
    temp*: T

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)
func addV[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func subV[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func scV[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T: SomeFloat](a, b: Vec3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lenSq[T: SomeFloat](a: Vec3[T]): T {.inline.} = dot(a, a)
func length[T: SomeFloat](a: Vec3[T]): T {.inline.} = sqrt(lenSq(a))

func diagMat3[T: SomeFloat](a, b, c: T): Mat3[T] {.inline.} =
  Mat3[T](m: [a, T(0), T(0), T(0), b, T(0), T(0), T(0), c])

func mulM[T: SomeFloat](M: Mat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  v3(
    M.m[0] * v.x + M.m[1] * v.y + M.m[2] * v.z,
    M.m[3] * v.x + M.m[4] * v.y + M.m[5] * v.z,
    M.m[6] * v.x + M.m[7] * v.y + M.m[8] * v.z,
  )

func effusivityOf[T: SomeFloat](m: ThermalMat[T]): T {.inline.} =
  if m.effusivity > T(0): return m.effusivity
  if m.k > T(0) and m.rhoCp > T(0): return sqrt(m.k * m.rhoCp)
  max(T(0), m.k)

func evalFrictionHeatPartition*[T: SomeFloat](
  model: FrictionHeatModel[T];
  matA, matB: ThermalMat[T];
  speedA: T = T(0);
  speedB: T = T(0);
): T {.inline.} =
  if not matA.enabled and not matB.enabled: return T(0.5)
  if matA.enabled and not matB.enabled: return T(1)
  if not matA.enabled and matB.enabled: return T(0)

  case model.partition
  of fhpEqual:
    return clamp(model.fixedBeta, T(0), T(1))
  of fhpConductivity:
    let kA = max(T(0), matA.k)
    let kB = max(T(0), matB.k)
    let denom = kA + kB
    if denom <= T(1e-30): return T(0.5)
    return kA / denom
  of fhpCharron:
    let eA = effusivityOf(matA)
    let eB = effusivityOf(matB)
    let denom = eA + eB
    if denom <= T(1e-30): return T(0.5)
    return eA / denom
  of fhpBlokPeclet:
    let a = max(T(0), model.contactHalfWidth)
    let cTk = T(2.0 / PiVal)
    let kA = max(T(0), matA.k)
    let kB = max(T(0), matB.k)
    let eA2 = if matA.effusivity > T(0): matA.effusivity * matA.effusivity
              elif matA.rhoCp > T(0): kA * matA.rhoCp
              else: T(0)
    let eB2 = if matB.effusivity > T(0): matB.effusivity * matB.effusivity
              elif matB.rhoCp > T(0): kB * matB.rhoCp
              else: T(0)
    let rA = sqrt(kA * kA + cTk * abs(speedA) * a * eA2)
    let rB = sqrt(kB * kB + cTk * abs(speedB) * a * eB2)
    let denom = rA + rB
    if denom <= T(1e-30): return T(0.5)
    return rA / denom

proc runAll[T: SomeFloat](label: string) =
  echo &"========== {label} =========="

  # EXP 1: Sliding block to stop — naive vs exact midpoint telescoping
  block exp1:
    let m = T(2.0)
    let invM = T(1.0) / m
    let v0 = T(5.0)
    let k0 = T(0.5) * m * v0 * v0
    let mu = T(0.5)
    let g = T(10.0)

    let dtStop = T(1.5)
    let jMax1 = mu * m * g * dtStop
    let j1 = -min(m * v0, jMax1)
    let vAfter1 = v0 + j1 * invM
    let qPost1 = -vAfter1 * j1
    let qPre1 = -v0 * j1
    let qMid1 = -T(0.5) * (v0 + vAfter1) * j1
    let errMid1 = abs(qMid1 - k0) / k0

    var v = v0
    var qPostSum = T(0); var qPreSum = T(0); var qMidSum = T(0)
    for step in 0 ..< 10:
      let dt = T(0.1)
      let jMax = mu * m * g * dt
      let j = -min(m * v, jMax)
      let vNext = v + j * invM
      qPostSum += -vNext * j
      qPreSum += -v * j
      qMidSum += -T(0.5) * (v + vNext) * j
      v = vNext
    let errPost10 = abs(qPostSum - k0) / k0
    let errPre10 = abs(qPreSum - k0) / k0
    let errMid10 = abs(qMidSum - k0) / k0

    let vW = v0
    let jWarm = T(-22.0)
    let vAfterWarm = vW + jWarm * invM
    let dqWarm = -T(0.5) * (vW + vAfterWarm) * jWarm
    let jPull = -m * vAfterWarm
    let vFinal = vAfterWarm + jPull * invM
    let dqPull = -T(0.5) * (vAfterWarm + vFinal) * jPull
    let qSigned = max(T(0), dqWarm + dqPull)
    let qClamped = max(T(0), dqWarm) + max(T(0), dqPull)
    let errSignedW = abs(qSigned - k0) / k0
    let errClampedW = abs(qClamped - k0) / k0

    echo &"[Exp1] 1-step stop: K0={k0:.3f} | naivePost={qPost1:.3f} (100% loss) | naivePre={qPre1:.3f} (2x err) | exactMid={qMid1:.6f} (relErr={errMid1:.3e})"
    echo &"[Exp1] 10-step slide: naivePostErr={errPost10*100:.2f}% | naivePreErr={errPre10*100:.2f}% | exactMidErr={errMid10:.3e}"
    echo &"[Exp1] Warm-start overshoot: perIterClamp={qClamped:.3f} (err={errClampedW*100:.1f}%) | signedTelescope={qSigned:.6f} (relErr={errSignedW:.3e})"

  # EXP 2: 3D Spinning+Sliding Dynamic Rigid-Rigid with Eccentric Coupling
  block exp2:
    let imA = T(1.0 / 3.0); let imB = T(1.0 / 5.0)
    let iIA = diagMat3(T(1.0 / 0.8), T(1.0 / 1.2), T(1.0 / 0.5))
    let iIB = diagMat3(T(1.0 / 1.5), T(1.0 / 0.9), T(1.0 / 2.0))
    let iA = diagMat3(T(0.8), T(1.2), T(0.5))
    let iB = diagMat3(T(1.5), T(0.9), T(2.0))

    var vA = v3(T(2.5), T(0.0), T(-1.2))
    var wA = v3(T(0.7), T(-1.3), T(2.1))
    var vB = v3(T(-1.1), T(0.0), T(0.9))
    var wB = v3(T(-0.4), T(1.8), T(-0.9))

    let rA = v3(T(0.35), T(-0.5), T(0.2))
    let rB = v3(T(-0.25), T(0.4), T(-0.15))
    let t1 = v3(T(1.0), T(0.0), T(0.0))
    let t2 = v3(T(0.0), T(0.0), T(1.0))

    proc keTotal(): T =
      let mA = T(1.0) / imA; let mB = T(1.0) / imB
      T(0.5) * (mA * lenSq(vA) + dot(wA, mulM(iA, wA)) + mB * lenSq(vB) + dot(wB, mulM(iB, wB)))

    proc computeK(dir1, dir2: Vec3[T]): T =
      let r1A = cross(rA, dir1); let r2A = cross(rA, dir2)
      let r1B = cross(rB, dir1); let r2B = cross(rB, dir2)
      (if dir1 == dir2: imA + imB else: T(0)) +
      dot(r1A, mulM(iIA, r2A)) + dot(r1B, mulM(iIB, r2B))

    let k11 = computeK(t1, t1)
    let k12 = computeK(t1, t2)
    let k22 = computeK(t2, t2)
    let det = k11 * k22 - k12 * k12

    let kStart = keTotal()
    let pStart = addV(scV(vA, T(1.0) / imA), scV(vB, T(1.0) / imB))
    var qFricAcc = T(0)
    let mu = T(0.4)
    let jn = T(8.0)
    var jt1 = T(0.8); var jt2 = T(-0.5)

    block warm:
      let vRel0 = subV(addV(vB, cross(wB, rB)), addV(vA, cross(wA, rA)))
      let pT = addV(scV(t1, jt1), scV(t2, jt2))
      vA = subV(vA, scV(pT, imA)); wA = subV(wA, mulM(iIA, cross(rA, pT)))
      vB = addV(vB, scV(pT, imB)); wB = addV(wB, mulM(iIB, cross(rB, pT)))
      let vRel1 = subV(addV(vB, cross(wB, rB)), addV(vA, cross(wA, rA)))
      qFricAcc += -T(0.5) * dot(addV(vRel0, vRel1), pT)

    for iter in 0 ..< 8:
      let vRel = subV(addV(vB, cross(wB, rB)), addV(vA, cross(wA, rA)))
      let vt1 = dot(vRel, t1); let vt2 = dot(vRel, t2)
      let dJ1Raw = -(k22 * vt1 - k12 * vt2) / det
      let dJ2Raw = -(-k12 * vt1 + k11 * vt2) / det
      var nJ1 = jt1 + dJ1Raw; var nJ2 = jt2 + dJ2Raw
      let maxF = mu * jn
      let mag = sqrt(nJ1 * nJ1 + nJ2 * nJ2)
      if mag > maxF and mag > T(0):
        let sc = maxF / mag
        nJ1 *= sc; nJ2 *= sc
      let dJ1 = nJ1 - jt1; let dJ2 = nJ2 - jt2
      jt1 = nJ1; jt2 = nJ2
      qFricAcc += -(vt1 * dJ1 + vt2 * dJ2) -
                  T(0.5) * (k11 * dJ1 * dJ1 + T(2) * k12 * dJ1 * dJ2 + k22 * dJ2 * dJ2)
      let pT = addV(scV(t1, dJ1), scV(t2, dJ2))
      vA = subV(vA, scV(pT, imA)); wA = subV(wA, mulM(iIA, cross(rA, pT)))
      vB = addV(vB, scV(pT, imB)); wB = addV(wB, mulM(iIB, cross(rB, pT)))

    let kEnd = keTotal()
    let dK = kStart - kEnd
    let pEnd = addV(scV(vA, T(1.0) / imA), scV(vB, T(1.0) / imB))
    let relEnergyErr = abs(qFricAcc - dK) / max(kStart, T(1))
    let pErr = length(subV(pEnd, pStart))
    echo &"[Exp2] 3D Rigid-Rigid spin+slide: dK={dK:.9f} J | qFric={qFricAcc:.9f} J | relErr={relEnergyErr:.3e} | |dP|={pErr:.3e}"

  # EXP 3: Heat Partitioning Models
  block exp3:
    let steel = ThermalMat[T](enabled: true, k: T(50.0), rhoCp: T(3.8465e6), heatCapacity: T(500.0), temp: T(300.0))
    let alum  = ThermalMat[T](enabled: true, k: T(205.0), rhoCp: T(2.43e6), heatCapacity: T(500.0), temp: T(300.0))
    let ptfe  = ThermalMat[T](enabled: true, k: T(0.25), rhoCp: T(2.2e6), heatCapacity: T(500.0), temp: T(300.0))
    let adiab = ThermalMat[T](enabled: true, k: T(0.0), rhoCp: T(0.0), heatCapacity: T(500.0), temp: T(300.0))

    let bCond = evalFrictionHeatPartition(FrictionHeatModel[T](enabled: true, partition: fhpConductivity), steel, alum)
    let bChar = evalFrictionHeatPartition(FrictionHeatModel[T](enabled: true, partition: fhpCharron), steel, alum)
    let bCharPtfe = evalFrictionHeatPartition(FrictionHeatModel[T](enabled: true, partition: fhpCharron), steel, ptfe)
    let bAdiab = evalFrictionHeatPartition(FrictionHeatModel[T](enabled: true, partition: fhpCharron), steel, adiab)

    let mBlok = FrictionHeatModel[T](enabled: true, partition: fhpBlokPeclet, contactHalfWidth: T(0.005))
    let bBlokLowPe  = evalFrictionHeatPartition(mBlok, steel, alum, T(0.0), T(0.0))
    let bBlokHighEq = evalFrictionHeatPartition(mBlok, steel, alum, T(1e4), T(1e4))
    let bPinOnDisk  = evalFrictionHeatPartition(mBlok, steel, alum, T(0.0), T(20.0))

    echo &"[Exp3] Steel/Al: cond={bCond:.6f} | charron={bChar:.6f} | Blok(Pe=0)={bBlokLowPe:.6f} (diffCond={abs(bBlokLowPe-bCond):.2e}) | Blok(Pe->inf,eq)={bBlokHighEq:.6f} (diffChar={abs(bBlokHighEq-bChar):.2e})"
    echo &"[Exp3] Steel/PTFE Charron={bCharPtfe:.6f} | Steel/Adiab={bAdiab:.6f} | Stationary Steel pin on 20m/s Al disk beta_pin={bPinOnDisk:.6f}"

  # EXP 4: Coupled Frictional Heating + Solid-Solid Conductance G_c in BE Solve
  block exp4:
    let cA = T(120.0); let cB = T(300.0)
    let tA0 = T(310.0); let tB0 = T(290.0)
    let dt = T(0.01)
    let dQFric = T(42.0)
    let beta = T(0.3832)
    let qA = beta * dQFric; let qB = (T(1) - beta) * dQFric

    for gcVal in [0.0, 10.0, 1e3, 1e6]:
      let gc = T(gcVal)
      let a11 = cA + dt * gc; let a22 = cB + dt * gc; let a12 = -dt * gc
      let det = a11 * a22 - a12 * a12
      let rhsA = cA * tA0 + qA; let rhsB = cB * tB0 + qB
      let tA = (a22 * rhsA - a12 * rhsB) / det
      let tB = (-a12 * rhsA + a11 * rhsB) / det

      let dTExact = ((tA0 - tB0) + dQFric * (beta / cA - (T(1) - beta) / cB)) /
                    (T(1) + dt * gc * (T(1) / cA + T(1) / cB))
      let eBefore = cA * tA0 + cB * tB0
      let eAfter = cA * tA + cB * tB
      let consErr = abs((eAfter - eBefore) - dQFric) / dQFric
      let dTErr = abs((tA - tB) - dTExact)
      echo &"[Exp4] Gc={gcVal:9.1f} W/K: tA={tA:.6f} tB={tB:.6f} | dT_err={dTErr:.2e} | E_cons_relErr={consErr:.2e}"

  # EXP 5: Rigid-Soft Frictional Heating (XPBD Positional + Dynamic Impulse)
  block exp5:
    let mv = T(0.25); let invMv = T(1.0) / mv
    let h = T(0.01)
    let xPrev = v3(T(0), T(0), T(0))
    let xPreFric = v3(T(0.05), T(0.0), T(0.02))
    let pen = T(0.01); let mu = T(0.6)
    let dX = subV(xPreFric, xPrev)
    let dLen = length(dX)
    let maxCorr = mu * pen
    let corrLen = min(dLen, maxCorr)
    let xPost = subV(xPreFric, scV(dX, corrLen / dLen))
    let vBefore = scV(subV(xPreFric, xPrev), T(1) / h)
    let vAfter = scV(subV(xPost, xPrev), T(1) / h)
    let dKPos = T(0.5) * mv * (lenSq(vBefore) - lenSq(vAfter))
    let jPos = scV(subV(xPost, xPreFric), mv / h)
    let qPos = -T(0.5) * dot(addV(vBefore, vAfter), jPos)
    echo &"[Exp5a] Soft-Static XPBD positional: dK={dKPos:.9f} J | qPos={qPos:.9f} J | relErr={abs(qPos-dKPos)/dKPos:.2e}"

    var vv = v3(T(4.0), T(0.0), T(-1.5))
    var rv = v3(T(-1.0), T(0.0), T(0.5))
    var rw = v3(T(0.2), T(0.5), T(-0.3))
    let imR = T(1.0 / 2.0)
    let iIR = diagMat3(T(1.0 / 0.4), T(1.0 / 0.6), T(1.0 / 0.5))
    let iR = diagMat3(T(0.4), T(0.6), T(0.5))
    let r = v3(T(0.2), T(0.3), T(-0.1))
    let n = v3(T(0), T(1), T(0))
    let jN = T(1.5)

    let ke0 = T(0.5) * (mv * lenSq(vv) + (T(1) / imR) * lenSq(rv) + dot(rw, mulM(iR, rw)))
    let vRel = subV(vv, addV(rv, cross(rw, r)))
    let vT = subV(vRel, scV(n, dot(vRel, n)))
    let vTLen = length(vT)
    let tHat = scV(vT, T(1) / vTLen)
    let rt = cross(r, tHat)
    let kT = invMv + imR + dot(rt, mulM(iIR, rt))
    let jT = clamp(-vTLen / kT, -mu * jN, mu * jN)
    let qVel = -jT * vTLen - T(0.5) * kT * jT * jT
    let impT = scV(tHat, jT)
    vv = addV(vv, scV(impT, invMv))
    rv = subV(rv, scV(impT, imR))
    rw = subV(rw, mulM(iIR, cross(r, impT)))
    let ke1 = T(0.5) * (mv * lenSq(vv) + (T(1) / imR) * lenSq(rv) + dot(rw, mulM(iR, rw)))
    let dKVel = ke0 - ke1
    echo &"[Exp5b] Soft-Dynamic impulse: dK={dKVel:.9f} J | qVel={qVel:.9f} J | relErr={abs(qVel-dKVel)/dKVel:.2e}"

  # EXP 6: Articulation Contact Off-Diagonal k12 Trap
  block exp6:
    let k11 = T(0.8); let k22 = T(1.1); let k12 = T(0.45)
    let vt1 = T(3.0); let vt2 = T(-2.0)
    let maxJt = T(1.5)
    var dJ1 = -vt1 / k11; var dJ2 = -vt2 / k22
    let mag = sqrt(dJ1 * dJ1 + dJ2 * dJ2)
    if mag > maxJt:
      let sc = maxJt / mag
      dJ1 *= sc; dJ2 *= sc
    let vt1Post = vt1 + k11 * dJ1 + k12 * dJ2
    let vt2Post = vt2 + k12 * dJ1 + k22 * dJ2
    let qExact = -T(0.5) * ((vt1 + vt1Post) * dJ1 + (vt2 + vt2Post) * dJ2)
    let qDiagOnly = -(vt1 * dJ1 + vt2 * dJ2) - T(0.5) * (k11 * dJ1 * dJ1 + k22 * dJ2 * dJ2)
    let diagErrPct = abs(qDiagOnly - qExact) / abs(qExact) * T(100)
    echo &"[Exp6] Art off-diag k12 trap: qExact={qExact:.6f} J | qDiagOnly={qDiagOnly:.6f} J | diagErr={diagErrPct:.2f}%"

runAll[float64]("FLOAT64")
runAll[float32]("FLOAT32")
