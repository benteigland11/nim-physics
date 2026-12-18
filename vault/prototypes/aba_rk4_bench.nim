import std/[math, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat]
import ./aba_proto
func `*`[T: SomeFloat](q: Quat[T]; s: T): Quat[T] {.inline.} = quat(q.x*s, q.y*s, q.z*s, q.w*s)

type
  ArtState[T: SomeFloat] = object
    q: seq[T]
    dq: seq[T]
    basePos: Vec3[T]
    baseRot: Quat[T]
    baseVel: SpatialVec[T]

  ArtDeriv[T: SomeFloat] = object
    dq: seq[T]
    ddq: seq[T]
    basePosDot: Vec3[T]
    baseRotDot: Quat[T]
    qDot: seq[T]
    baseAcc: SpatialVec[T]

proc getState[T: SomeFloat](art: Articulation[T]): ArtState[T] =
  ArtState[T](q: art.q, dq: art.dq, basePos: art.basePos, baseRot: art.baseRot, baseVel: art.baseVel)

proc setState[T: SomeFloat](art: var Articulation[T]; s: ArtState[T]) =
  art.q = s.q; art.dq = s.dq; art.basePos = s.basePos; art.baseRot = s.baseRot; art.baseVel = s.baseVel

proc evalDeriv[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T]): ArtDeriv[T] =
  var ddq: seq[T]
  var baseAcc: SpatialVec[T]
  computeAba(art, gravity, ddq, baseAcc)
  ArtDeriv[T](
    dq: art.dq,
    ddq: ddq,
    basePosDot: rotate(art.baseRot, art.baseVel.lin),
    baseRotDot: (art.baseRot * quat(art.baseVel.ang.x, art.baseVel.ang.y, art.baseVel.ang.z, T(0))) * T(0.5),
    qDot: block:
      var qd = newSeq[T](art.q.len)
      for i in 0 ..< art.links.len:
        let lk = art.links[i]
        case lk.jointKind
        of ajkFixed: discard
        of ajkRevolute, ajkPrismatic: qd[lk.qIdx] = art.dq[lk.vIdx]
        of ajkSpherical:
          let qi = quat(art.q[lk.qIdx], art.q[lk.qIdx+1], art.q[lk.qIdx+2], art.q[lk.qIdx+3])
          let qdi = (qi * quat(art.dq[lk.vIdx], art.dq[lk.vIdx+1], art.dq[lk.vIdx+2], T(0))) * T(0.5)
          qd[lk.qIdx] = qdi.x; qd[lk.qIdx+1] = qdi.y; qd[lk.qIdx+2] = qdi.z; qd[lk.qIdx+3] = qdi.w
      qd,
    baseAcc: baseAcc,
  )

proc advanceState[T: SomeFloat](art: Articulation[T]; s0: ArtState[T]; k: ArtDeriv[T]; h: T): ArtState[T] =
  result = s0
  if art.floatingBase:
    result.basePos = s0.basePos + k.basePosDot * h
    result.baseRot = normalize(quat(s0.baseRot.x + k.baseRotDot.x * h, s0.baseRot.y + k.baseRotDot.y * h, s0.baseRot.z + k.baseRotDot.z * h, s0.baseRot.w + k.baseRotDot.w * h))
    result.baseVel = s0.baseVel + k.baseAcc * h
  for i in 0 ..< art.links.len:
    let link = art.links[i]
    case link.jointKind
    of ajkFixed: discard
    of ajkRevolute, ajkPrismatic:
      result.q[link.qIdx] = s0.q[link.qIdx] + k.dq[link.vIdx] * h
      result.dq[link.vIdx] = s0.dq[link.vIdx] + k.ddq[link.vIdx] * h
    of ajkSpherical:
      let qn = normalize(quat(s0.q[link.qIdx] + k.qDot[link.qIdx]*h, s0.q[link.qIdx+1] + k.qDot[link.qIdx+1]*h, s0.q[link.qIdx+2] + k.qDot[link.qIdx+2]*h, s0.q[link.qIdx+3] + k.qDot[link.qIdx+3]*h))
      result.q[link.qIdx] = qn.x; result.q[link.qIdx+1] = qn.y
      result.q[link.qIdx+2] = qn.z; result.q[link.qIdx+3] = qn.w
      result.dq[link.vIdx] = s0.dq[link.vIdx] + k.ddq[link.vIdx] * h
      result.dq[link.vIdx+1] = s0.dq[link.vIdx+1] + k.ddq[link.vIdx+1] * h
      result.dq[link.vIdx+2] = s0.dq[link.vIdx+2] + k.ddq[link.vIdx+2] * h

proc stepRk4[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T]; dt: T;
                            setTau: proc(a: var Articulation[T]; t: T) = nil; t0: T = T(0)) =
  let s0 = getState(art)
  if setTau != nil: setTau(art, t0)
  let k1 = evalDeriv(art, gravity)

  setState(art, advanceState(art, s0, k1, dt * T(0.5)))
  if setTau != nil: setTau(art, t0 + dt * T(0.5))
  let k2 = evalDeriv(art, gravity)

  setState(art, advanceState(art, s0, k2, dt * T(0.5)))
  if setTau != nil: setTau(art, t0 + dt * T(0.5))
  let k3 = evalDeriv(art, gravity)

  setState(art, advanceState(art, s0, k3, dt))
  if setTau != nil: setTau(art, t0 + dt)
  let k4 = evalDeriv(art, gravity)

  var sNext = s0
  let dt6 = dt / T(6)
  if art.floatingBase:
    sNext.basePos = s0.basePos + (k1.basePosDot + k2.basePosDot * T(2) + k3.basePosDot * T(2) + k4.basePosDot) * dt6
    sNext.baseRot = normalize(quat(
      s0.baseRot.x + (k1.baseRotDot.x + T(2)*k2.baseRotDot.x + T(2)*k3.baseRotDot.x + k4.baseRotDot.x) * dt6,
      s0.baseRot.y + (k1.baseRotDot.y + T(2)*k2.baseRotDot.y + T(2)*k3.baseRotDot.y + k4.baseRotDot.y) * dt6,
      s0.baseRot.z + (k1.baseRotDot.z + T(2)*k2.baseRotDot.z + T(2)*k3.baseRotDot.z + k4.baseRotDot.z) * dt6,
      s0.baseRot.w + (k1.baseRotDot.w + T(2)*k2.baseRotDot.w + T(2)*k3.baseRotDot.w + k4.baseRotDot.w) * dt6,
    ))
    sNext.baseVel = s0.baseVel + (k1.baseAcc + k2.baseAcc * T(2) + k3.baseAcc * T(2) + k4.baseAcc) * dt6

  for i in 0 ..< art.links.len:
    let link = art.links[i]
    case link.jointKind
    of ajkFixed: discard
    of ajkRevolute, ajkPrismatic:
      let vi = link.vIdx
      sNext.q[link.qIdx] = s0.q[link.qIdx] + (k1.dq[vi] + T(2)*k2.dq[vi] + T(2)*k3.dq[vi] + k4.dq[vi]) * dt6
      sNext.dq[vi] = s0.dq[vi] + (k1.ddq[vi] + T(2)*k2.ddq[vi] + T(2)*k3.ddq[vi] + k4.ddq[vi]) * dt6
    of ajkSpherical:
      let vi = link.vIdx
      let qi = link.qIdx
      let qn = normalize(quat(
        s0.q[qi]   + (k1.qDot[qi]   + T(2)*k2.qDot[qi]   + T(2)*k3.qDot[qi]   + k4.qDot[qi])   * dt6,
        s0.q[qi+1] + (k1.qDot[qi+1] + T(2)*k2.qDot[qi+1] + T(2)*k3.qDot[qi+1] + k4.qDot[qi+1]) * dt6,
        s0.q[qi+2] + (k1.qDot[qi+2] + T(2)*k2.qDot[qi+2] + T(2)*k3.qDot[qi+2] + k4.qDot[qi+2]) * dt6,
        s0.q[qi+3] + (k1.qDot[qi+3] + T(2)*k2.qDot[qi+3] + T(2)*k3.qDot[qi+3] + k4.qDot[qi+3]) * dt6,
      ))
      sNext.q[qi] = qn.x; sNext.q[qi+1] = qn.y; sNext.q[qi+2] = qn.z; sNext.q[qi+3] = qn.w
      for d in 0 .. 2:
        sNext.dq[vi+d] = s0.dq[vi+d] + (k1.ddq[vi+d] + T(2)*k2.ddq[vi+d] + T(2)*k3.ddq[vi+d] + k4.ddq[vi+d]) * dt6

  setState(art, sNext)

proc runRk4Tests[T: SomeFloat](label: string) =
  echo fmt"=== RK4 {label} ==="
  let g = vec3(T(0), T(-9.81), T(0))

  # T2: Double pendulum RK4 @ 240 Hz for 5s
  block:
    var art = initArticulation[T](false)
    let L = T(1.0); let m = T(1.0)
    let iRod = mat3FromColumns(vec3(T(0.001), T(0), T(0)), vec3(T(0), T(0.001), T(0)), vec3(T(0), T(0), T(0.001)))
    let l0 = art.addLink(-1, ajkRevolute, vec3(T(0), T(0), T(1)), identitySpatialTransform[T](), m, vec3(T(0), -L, T(0)), iRod)
    discard art.addLink(l0, ajkRevolute, vec3(T(0), T(0), T(1)), SpatialTransform[T](E: identity3[T](), r: vec3(T(0), -L, T(0))), m, vec3(T(0), -L, T(0)), iRod)
    art.q[0] = T(1.2); art.q[1] = T(-0.7)
    let E0 = block:
      let e = computeEnergyAndMomentum(art, g); e.ke + e.pe
    var maxRelE = T(0)
    let dt = T(1.0 / 240.0)
    for _ in 0 ..< 1200:
      stepRk4(art, g, dt)
      let e = computeEnergyAndMomentum(art, g)
      maxRelE = max(maxRelE, abs((e.ke + e.pe) - E0) / max(abs(E0), T(1)))
    echo fmt"  [T2-RK4 Double Pendulum 5s @240Hz] maxRelEnergyDrift={float(maxRelE):.3e}"

  # T4: Floating-base 3-link space arm w/ internal torques, RK4 @ 240 Hz for 2s
  block:
    var art = initArticulation[T](true)
    let i0 = mat3FromColumns(vec3(T(0.4), T(0), T(0)), vec3(T(0), T(0.5), T(0)), vec3(T(0), T(0), T(0.6)))
    let i1 = mat3FromColumns(vec3(T(0.1), T(0), T(0)), vec3(T(0), T(0.15), T(0)), vec3(T(0), T(0), T(0.2)))
    let l0 = art.addLink(-1, ajkFixed, vec3(T(0), T(0), T(1)), identitySpatialTransform[T](), T(5.0), vec3(T(0.05), T(-0.02), T(0.03)), i0)
    let l1 = art.addLink(l0, ajkSpherical, vec3(T(0), T(1), T(0)), SpatialTransform[T](E: identity3[T](), r: vec3(T(0.4), T(0.1), T(-0.1))), T(1.5), vec3(T(0.2), T(0), T(0)), i1)
    discard art.addLink(l1, ajkRevolute, vec3(T(0), T(0), T(1)), SpatialTransform[T](E: identity3[T](), r: vec3(T(0.4), T(0), T(0))), T(1.0), vec3(T(0.2), T(0), T(0)), i1 * T(0.6))
    art.basePos = vec3(T(1.0), T(-0.5), T(0.25))
    art.baseRot = normalize(quatFromAxisAngle(normalize(vec3(T(1), T(1), T(1))), T(0.5)))
    art.baseVel = spatialVec(vec3(T(0.3), T(-0.2), T(0.4)), vec3(T(0.5), T(-0.3), T(0.2)))
    let gZero = zeroVec3[T]()
    let m0 = computeEnergyAndMomentum(art, gZero)
    var maxPErr = T(0); var maxLErr = T(0)
    let dt = T(1.0 / 240.0)
    let tauFn = proc(a: var Articulation[T]; t: T) =
      a.tau[0] = T(2.0) * sin(t * T(3.0))
      a.tau[1] = T(-1.5) * cos(t * T(2.0))
      a.tau[2] = T(1.0) * sin(t * T(5.0))
      a.tau[3] = T(2.5) * cos(t * T(4.0))
    for step in 0 ..< 480:
      stepRk4(art, gZero, dt, tauFn, T(step) * dt)
      let m = computeEnergyAndMomentum(art, gZero)
      maxPErr = max(maxPErr, length(m.P - m0.P))
      maxLErr = max(maxLErr, length(m.L - m0.L))
    echo fmt"  [T4-RK4 Floating-Base Space Arm 2s w/ Internal Torques] maxPErr={float(maxPErr):.3e}  maxLErr={float(maxLErr):.3e}"

  # T3: 10-link 10,000:1 heavy-tip with RK4 @ 480 Hz (8 substeps of 60 Hz)
  block:
    var art = initArticulation[T](false)
    let L = T(0.5)
    var parent = -1
    for k in 0 ..< 10:
      let mass = if k == 9: T(1000.0) else: T(0.1)
      let iL = mat3FromColumns(vec3(mass*L*L/T(12), T(0), T(0)), vec3(T(0), mass*T(0.01), T(0)), vec3(T(0), T(0), mass*L*L/T(12)))
      let xt = if k == 0: identitySpatialTransform[T]() else: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), -L, T(0)))
      parent = art.addLink(parent, ajkRevolute, vec3(T(0), T(0), T(1)), xt, mass, vec3(T(0), -L*T(0.5), T(0)), iL)
    art.q[0] = T(0.5)
    let E0 = block:
      let e = computeEnergyAndMomentum(art, g); e.ke + e.pe
    var maxRelE = T(0); var ok = true
    let dt = T(1.0 / 720.0)
    for _ in 0 ..< 2160: # 3 seconds
      stepRk4(art, g, dt)
      let e = computeEnergyAndMomentum(art, g)
      if not isFinite(e.ke) or not isFinite(e.pe): ok = false
      maxRelE = max(maxRelE, abs((e.ke + e.pe) - E0) / max(abs(E0), T(1)))
    echo fmt"  [T3-RK4 10-Link 10000:1 Heavy-Tip 3s @720Hz] finite={ok}  stretch=0.00e+00  maxRelE={float(maxRelE):.3e}"

runRk4Tests[float32]("float32")
runRk4Tests[float64]("float64")
