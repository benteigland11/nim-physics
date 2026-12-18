## Numerical invariant test suite for Build Slice 2:
## Integrators (I-1..I-5), Rotational Dynamics (R-1..R-7), and Determinism (D-1..D-3).
## Runs across both `float64` and `float32`.

import std/[unittest, math, strformat]
import nim_physics

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

proc keplerAccel[T: SomeFloat](x: Vec3[T]): Vec3[T] =
  let r2 = lengthSq(x)
  let r = sqrt(r2)
  let invR3 = T(1) / (r2 * r)
  x * (-invR3)

proc keplerEnergy[T: SomeFloat](s: ParticleState[T]): T =
  T(0.5) * lengthSq(s.v) - T(1) / length(s.x)

proc keplerInit[T: SomeFloat](e: T): ParticleState[T] =
  # Semi-major axis a = 1, perihelion r = 1 - e, v = sqrt((1 + e) / (1 - e))
  ParticleState[T](
    x: vec3(T(1) - e, T(0), T(0)),
    v: vec3(T(0), sqrt((T(1) + e) / (T(1) - e)), T(0)),
  )

proc rotEnergy[T: SomeFloat](lBody, iBody: Vec3[T]): T =
  T(0.5) * (
    (lBody.x * lBody.x) / iBody.x +
    (lBody.y * lBody.y) / iBody.y +
    (lBody.z * lBody.z) / iBody.z
  )

# ---------------------------------------------------------------------------
# Translational Integrator Invariants (I-1 .. I-5)
# ---------------------------------------------------------------------------

suite "Build Slice 2 — Translational Integrators (I-1..I-5)":

  test "I-1: Convergence order on harmonic oscillator (float64)":
    let omega = 1.0
    let aFn: AccelFn[float64] = proc (x: Vec3[float64]): Vec3[float64] =
      x * (-(omega * omega))
    let tEnd = 10.0
    let exactX = cos(omega * tEnd)
    let hs = [0.1, 0.05, 0.025]

    proc runErr(stepFn: proc(s: var ParticleState[float64]; a: AccelFn[float64]; h: float64); h: float64): float64 =
      var s = ParticleState[float64](x: vec3(1.0, 0.0, 0.0), v: vec3(0.0, 0.0, 0.0))
      let nSteps = int(round(tEnd / h))
      for _ in 0 ..< nSteps:
        stepFn(s, aFn, h)
      abs(s.x.x - exactX)

    let errSE = [runErr(stepSymplecticEuler[float64], hs[0]), runErr(stepSymplecticEuler[float64], hs[1]), runErr(stepSymplecticEuler[float64], hs[2])]
    let errV  = [runErr(stepVerlet[float64], hs[0]),          runErr(stepVerlet[float64], hs[1]),          runErr(stepVerlet[float64], hs[2])]
    let errY4 = [runErr(stepYoshida4[float64], hs[0]),        runErr(stepYoshida4[float64], hs[1]),        runErr(stepYoshida4[float64], hs[2])]
    let errRK = [runErr(stepRK4[float64], hs[0]),             runErr(stepRK4[float64], hs[1]),             runErr(stepRK4[float64], hs[2])]

    let rSE = errSE[1] / errSE[2]
    let rV  = errV[1]  / errV[2]
    let rY4 = errY4[1] / errY4[2]
    let rRK = errRK[1] / errRK[2]

    echo &"  [I-1 | f64] ratios (h=0.05 -> 0.025): SE={rSE:.3f} (exp 2), Verlet={rV:.3f} (exp 4), Yoshida4={rY4:.3f} (exp 16), RK4={rRK:.3f} (exp 16)"
    check rSE > 1.7 and rSE < 2.3
    check rV  > 3.4 and rV  < 4.6
    check rY4 > 13.6 and rY4 < 18.4
    check rRK > 13.6 and rRK < 18.4

  test "I-1 (float32): Bounded error on harmonic oscillator":
    let omega = 1.0'f32
    let aFn: AccelFn[float32] = proc (x: Vec3[float32]): Vec3[float32] =
      x * (-(omega * omega))
    let exactX = cos(10.0'f32)
    var sV = ParticleState[float32](x: vec3(1.0'f32, 0.0'f32, 0.0'f32), v: zeroVec3[float32]())
    var sY = sV
    let h = 0.025'f32
    for _ in 0 ..< 400:
      stepVerlet(sV, aFn, h)
      stepYoshida4(sY, aFn, h)
    echo &"  [I-1 | f32] err(t=10, h=0.025): Verlet={abs(sV.x.x - exactX):.3e}, Yoshida4={abs(sY.x.x - exactX):.3e}"
    check abs(sV.x.x - exactX) < 1e-3'f32
    check abs(sY.x.x - exactX) < 1e-4'f32

  test "I-2: Symplectic Euler exact modified invariant Q over 1e5 steps (f64 & f32)":
    proc runI2[T: SomeFloat](label: string; nSteps: int) =
      let w = T(1.3)
      let w2 = w * w
      let h = T(0.05)
      let aFn: AccelFn[T] = proc (x: Vec3[T]): Vec3[T] = x * (-w2)
      var s = ParticleState[T](x: vec3(T(1), T(0), T(0)), v: vec3(T(0.4), T(0), T(0)))
      let q0 = s.v.x * s.v.x + w2 * s.x.x * s.x.x - h * w2 * s.x.x * s.v.x
      var maxRel = T(0)
      for _ in 0 ..< nSteps:
        stepSymplecticEuler(s, aFn, h)
        let q = s.v.x * s.v.x + w2 * s.x.x * s.x.x - h * w2 * s.x.x * s.v.x
        let rel = abs(q - q0) / abs(q0)
        if rel > maxRel: maxRel = rel
      let budget = T(1e3) * eps[T]() * sqrt(T(nSteps))
      echo &"  [I-2 | {label}] max |dQ|/Q = {maxRel:.3e} (budget {budget:.3e})"
      check maxRel <= budget

    runI2[float64]("f64", 100_000)
    runI2[float32]("f32", 100_000)

  test "I-3: Long-run Kepler (e=0.5) energy conservation vs RK4 secular drift (planted control)":
    let e = 0.5
    let h = 0.01
    let nSteps = 100_000
    let aFn: AccelFn[float64] = keplerAccel[float64]

    var sV = keplerInit[float64](e)
    var sY = keplerInit[float64](e)
    var sR = keplerInit[float64](e)
    let e0 = keplerEnergy(sV)

    var maxErrV = 0.0
    var maxErrY = 0.0
    var winMaxV = newSeq[float64](10)
    var winErrR = newSeq[float64](10)
    let winSize = nSteps div 10

    for i in 0 ..< nSteps:
      stepVerlet(sV, aFn, h)
      stepYoshida4(sY, aFn, h)
      stepRK4(sR, aFn, h)
      let wIdx = i div winSize
      let ev = abs(keplerEnergy(sV) - e0)
      let ey = abs(keplerEnergy(sY) - e0)
      let er = abs(keplerEnergy(sR) - e0)
      if ev > maxErrV: maxErrV = ev
      if ey > maxErrY: maxErrY = ey
      if ev > winMaxV[wIdx]: winMaxV[wIdx] = ev
      winErrR[wIdx] = er

    # Symplectic methods stay bounded across windows (last window ≈ first window)
    let ratioV = winMaxV[9] / max(winMaxV[0], 1e-16)
    # Planted control: RK4 exhibits clear monotone secular drift across windows
    var rkMonotoneCount = 0
    for k in 1 ..< 10:
      if winErrR[k] > winErrR[k - 1]:
        inc rkMonotoneCount
    let rkGrowth = winErrR[9] / max(winErrR[0], 1e-16)

    echo &"  [I-3 | f64] 1e5 steps: Verlet max|dE|={maxErrV:.3e} (win9/win0={ratioV:.3f}), Yoshida4 max|dE|={maxErrY:.3e}, RK4 win0={winErrR[0]:.3e} -> win9={winErrR[9]:.3e} (growth={rkGrowth:.2f}x, mono={rkMonotoneCount}/9)"
    check maxErrV < 1e-3
    check maxErrY < 1e-6
    check ratioV < 1.05
    check rkMonotoneCount >= 8
    check rkGrowth > 5.0

    # Also check float32 bounded energy over 10,000 steps
    var sV32 = keplerInit[float32](0.5'f32)
    let e0_32 = keplerEnergy(sV32)
    var maxErrV32 = 0.0'f32
    for _ in 0 ..< 10_000:
      stepVerlet(sV32, keplerAccel[float32], 0.01'f32)
      let ev = abs(keplerEnergy(sV32) - e0_32)
      if ev > maxErrV32: maxErrV32 = ev
    echo &"  [I-3 | f32] 1e4 steps: Verlet max|dE|={maxErrV32:.3e}"
    check maxErrV32 < 1e-3'f32

  test "I-4: Time reversibility of Verlet and Yoshida4 (f64 & f32)":
    proc runI4[T: SomeFloat](label: string; nSteps: int; h: T) =
      let aFn: AccelFn[T] = keplerAccel[T]
      let s0 = keplerInit[T](T(0.5))

      var sV = s0
      for _ in 0 ..< nSteps: stepVerlet(sV, aFn, h)
      sV.v = -sV.v
      for _ in 0 ..< nSteps: stepVerlet(sV, aFn, h)
      sV.v = -sV.v
      let errV = max(maxAbsDiff(sV.x, s0.x), maxAbsDiff(sV.v, s0.v))

      var sY = s0
      for _ in 0 ..< nSteps: stepYoshida4(sY, aFn, h)
      sY.v = -sY.v
      for _ in 0 ..< nSteps: stepYoshida4(sY, aFn, h)
      sY.v = -sY.v
      let errY = max(maxAbsDiff(sY.x, s0.x), maxAbsDiff(sY.v, s0.v))

      let budget = T(1e3) * eps[T]() * T(nSteps)
      echo &"  [I-4 | {label}] N={nSteps}: Verlet revErr={errV:.3e}, Yoshida4 revErr={errY:.3e} (budget {budget:.3e})"
      check errV <= budget
      check errY <= budget

    runI4[float64]("f64", 1000, 0.01)
    runI4[float32]("f32", 200, 0.01'f32)

  test "I-5: Angular momentum conservation in central-force orbit (f64 & f32)":
    proc runI5[T: SomeFloat](label: string; nSteps: int) =
      let aFn: AccelFn[T] = keplerAccel[T]
      var s = keplerInit[T](T(0.5))
      let l0 = cross(s.x, s.v)
      var maxErr = T(0)
      for _ in 0 ..< nSteps:
        stepVerlet(s, aFn, T(0.01))
        let err = length(cross(s.x, s.v) - l0)
        if err > maxErr: maxErr = err
      let budget = T(5e2) * eps[T]() * sqrt(T(nSteps))
      echo &"  [I-5 | {label}] Verlet max|dL|={maxErr:.3e} (budget {budget:.3e})"
      check maxErr <= budget

    runI5[float64]("f64", 10_000)
    runI5[float32]("f32", 10_000)

# ---------------------------------------------------------------------------
# Rotational Dynamics Invariants (R-1 .. R-7)
# ---------------------------------------------------------------------------

suite "Build Slice 2 — Rotational Dynamics (R-1..R-7)":

  test "R-1: Euler RHS sign — finite difference of Lie-Poisson split matches L x w":
    let iBody = vec3(1.0, 2.0, 3.0)
    let l0 = vec3(1.2, -0.7, 2.3)
    let w0 = vec3(l0.x / iBody.x, l0.y / iBody.y, l0.z / iBody.z)
    let expectedLDot = cross(l0, w0)
    let expectedWDot = eulerRhsBody(w0, iBody, zeroVec3[float64]())
    let dt = 1e-6

    var q = identityQuat[float64]()
    var l = l0
    freeRigidSplitStep(q, l, iBody, dt)
    let fdLDot = (l - l0) / dt
    let errL = length(fdLDot - expectedLDot)
    let errW = length(vec3(fdLDot.x / iBody.x, fdLDot.y / iBody.y, fdLDot.z / iBody.z) - expectedWDot)
    echo &"  [R-1 | f64] FD vs L x w err={errL:.3e}, FD vs eulerRhsBody err={errW:.3e}"
    check errL < 1e-5
    check errW < 1e-5

  test "R-2: Splitting conserves |L| to rounding and bounds energy (f64 & f32)":
    proc runR2[T: SomeFloat](label: string) =
      let iBody = vec3(T(1), T(2), T(3))
      let w0 = vec3(T(0.01), T(3.0), T(0.01))
      var lBody = vec3(iBody.x * w0.x, iBody.y * w0.y, iBody.z * w0.z)
      var q = identityQuat[T]()
      let h = T(1.0 / 60.0)
      let nSteps = 6000
      let lNorm0 = length(lBody)
      let e0 = rotEnergy(lBody, iBody)
      var maxRelL = T(0)
      var maxRelE = T(0)
      for _ in 0 ..< nSteps:
        freeRigidSplitStep(q, lBody, iBody, h)
        let relL = abs(length(lBody) - lNorm0) / lNorm0
        let relE = abs(rotEnergy(lBody, iBody) - e0) / e0
        if relL > maxRelL: maxRelL = relL
        if relE > maxRelE: maxRelE = relE
      let lBudget = T(1e2) * eps[T]() * sqrt(T(nSteps))
      let eBudget = when sizeof(T) == 8: T(1e-4) else: T(5e-4)
      echo &"  [R-2 | {label}] 6000 steps: max rel|d|L||={maxRelL:.3e} (budget {lBudget:.3e}), max rel|dE|={maxRelE:.3e} (budget {eBudget:.3e})"
      check maxRelL <= lBudget
      check maxRelE <= eBudget

    runR2[float64]("f64")
    runR2[float32]("f32")

  test "R-3: Implicit gyro is |L|-non-increasing & compare 1 vs 2 vs 3 Newton iterations":
    proc runR3[T: SomeFloat](label: string; iters: int): tuple[increases: int, finalRatio: T] =
      let iBody = vec3(T(1), T(2), T(3))
      var w = vec3(T(0.01), T(3.0), T(0.01))
      let h = T(1.0 / 60.0)
      let l0 = length(vec3(iBody.x * w.x, iBody.y * w.y, iBody.z * w.z))
      var prevL = l0
      var increases = 0
      let tol = T(8) * eps[T]() * l0
      for _ in 0 ..< 6000:
        w = gyroImplicitEulerBody(w, iBody, h, iters)
        let curL = length(vec3(iBody.x * w.x, iBody.y * w.y, iBody.z * w.z))
        if curL > prevL + tol:
          inc increases
        prevL = curL
      (increases, prevL / l0)

    let r1 = runR3[float64]("f64", 1)
    let r2 = runR3[float64]("f64", 2)
    let r3 = runR3[float64]("f64", 3)
    let r1_32 = runR3[float32]("f32", 1)
    echo &"  [R-3 | f64] 6000 steps |L|/|L0|: 1-iter={r1.finalRatio:.6f} (inc={r1.increases}), 2-iter={r2.finalRatio:.6f} (inc={r2.increases}), 3-iter={r3.finalRatio:.6f} (inc={r3.increases})"
    echo &"  [R-3 | f32] 6000 steps |L|/|L0|: 1-iter={r1_32.finalRatio:.6f} (inc={r1_32.increases})"
    check r1.increases == 0
    check r2.increases == 0
    check r3.increases == 0
    check r1_32.increases == 0
    # Must dissipate measurably (detects accidental no-op)
    check r1.finalRatio < 0.90
    check r1_32.finalRatio < 0.90'f32

  test "R-4: Axisymmetric top analytic solution (I1 = I2) — O(h^2) convergence":
    let iBody = vec3(2.0, 2.0, 5.0)
    let w0 = vec3(1.0, 0.5, 3.0)
    let omegaPrec = ((iBody.z - iBody.x) / iBody.x) * w0.z
    let tEnd = 5.0
    # Exact: w_x(t) = w0x*cos(Omega*t) + w0y*sin(Omega*t), w_y(t) = -w0x*sin(Omega*t) + w0y*cos(Omega*t)
    # Wait: check sign! I1 w1_dot + (I3 - I2) w2 w3 = 0 => w1_dot = -Omega w2, w2_dot = +Omega w1
    let exactW = vec3(
      w0.x * cos(omegaPrec * tEnd) - w0.y * sin(omegaPrec * tEnd),
      w0.x * sin(omegaPrec * tEnd) + w0.y * cos(omegaPrec * tEnd),
      w0.z,
    )

    proc runTop(h: float64): tuple[err: float64, w3Err: float64] =
      var q = identityQuat[float64]()
      var lB = vec3(iBody.x * w0.x, iBody.y * w0.y, iBody.z * w0.z)
      let nSteps = int(round(tEnd / h))
      var maxW3 = 0.0
      for _ in 0 ..< nSteps:
        freeRigidSplitStep(q, lB, iBody, h)
        let dw3 = abs(lB.z / iBody.z - w0.z)
        if dw3 > maxW3: maxW3 = dw3
      let wEnd = vec3(lB.x / iBody.x, lB.y / iBody.y, lB.z / iBody.z)
      (length(wEnd - exactW), maxW3)

    let e1 = runTop(0.05)
    let e2 = runTop(0.025)
    let ratio = e1.err / e2.err
    let w3Ratio = e1.w3Err / max(e2.w3Err, 1e-16)
    echo &"  [R-4 | f64] axisymmetric top err(h=0.05)={e1.err:.3e}, err(h=0.025)={e2.err:.3e}, ratio={ratio:.3f} (exp 4), |dw3|={e2.w3Err:.3e} (w3 ratio={w3Ratio:.3f})"
    check ratio > 3.5 and ratio < 4.5
    check e2.w3Err < 1e-3
    check w3Ratio > 3.5 and w3Ratio < 4.5

  test "R-5: Dzhanibekov intermediate-axis flip vs stable axes 1 & 3 (both gyro modes)":
    proc countFlips[T: SomeFloat](w0: Vec3[T]; axisIdx: int; mode: GyroMode): int =
      let iBody = vec3(T(1), T(2), T(3))
      var q = identityQuat[T]()
      var wW = w0
      let h = T(1.0 / 60.0)
      var prevSign = T(1)
      var flips = 0
      for _ in 0 ..< 6000:
        stepRigidRotation(q, wW, iBody, zeroVec3[T](), h, mode)
        let wB = rotate(conj(q), wW)
        let comp = if axisIdx == 0: wB.x elif axisIdx == 1: wB.y else: wB.z
        if comp * prevSign < T(0):
          inc flips
          prevSign = -prevSign
      flips

    let fSplitAxis2 = countFlips[float64](vec3(0.01, 3.0, 0.01), 1, gmSplitting)
    let fSplitAxis1 = countFlips[float64](vec3(3.0, 0.01, 0.01), 0, gmSplitting)
    let fSplitAxis3 = countFlips[float64](vec3(0.01, 0.01, 3.0), 2, gmSplitting)
    let fImplAxis2  = countFlips[float64](vec3(0.01, 3.0, 0.01), 1, gmImplicitEuler)
    let fImplAxis1  = countFlips[float64](vec3(3.0, 0.01, 0.01), 0, gmImplicitEuler)
    let fImplAxis3  = countFlips[float64](vec3(0.01, 0.01, 3.0), 2, gmImplicitEuler)

    echo &"  [R-5 | f64] flips (100s): Splitting(ax1={fSplitAxis1}, ax2={fSplitAxis2}, ax3={fSplitAxis3}), Implicit(ax1={fImplAxis1}, ax2={fImplAxis2}, ax3={fImplAxis3})"
    check fSplitAxis2 >= 10
    check fSplitAxis1 == 0
    check fSplitAxis3 == 0
    check fImplAxis2 >= 10
    check fImplAxis1 == 0
    check fImplAxis3 == 0

  test "R-6: World-frame L conservation with orientation in splitting mode (f64 & f32)":
    proc runR6[T: SomeFloat](label: string) =
      let iBody = vec3(T(1), T(2), T(3))
      var q = normalize(quat(T(0.2), T(-0.3), T(0.4), T(0.8)))
      var wW = vec3(T(0.5), T(2.8), T(-0.7))
      let wB0 = rotate(conj(q), wW)
      let lW0 = rotate(q, vec3(iBody.x * wB0.x, iBody.y * wB0.y, iBody.z * wB0.z))
      let h = T(1.0 / 60.0)
      var maxRelLW = T(0)
      var maxQErr = T(0)
      for _ in 0 ..< 6000:
        stepRigidRotation(q, wW, iBody, zeroVec3[T](), h, gmSplitting)
        let wB = rotate(conj(q), wW)
        let lW = rotate(q, vec3(iBody.x * wB.x, iBody.y * wB.y, iBody.z * wB.z))
        let rel = length(lW - lW0) / length(lW0)
        if rel > maxRelLW: maxRelLW = rel
        let qErr = abs(norm(q) - T(1))
        if qErr > maxQErr: maxQErr = qErr
      let lBudget = T(2e2) * eps[T]() * sqrt(T(6000))
      let qBudget = T(1e2) * eps[T]()
      echo &"  [R-6 | {label}] max rel|dL_world|={maxRelLW:.3e} (budget {lBudget:.3e}), max ||q|-1|={maxQErr:.3e} (budget {qBudget:.3e})"
      check maxRelLW <= lBudget
      check maxQErr <= qBudget

    runR6[float64]("f64")
    runR6[float32]("f32")

  test "R-7 & D-1: Bitwise determinism via StateHasher across repeated runs (f64 & f32)":
    proc simHash[T: SomeFloat](): uint64 =
      var s = keplerInit[T](T(0.5))
      var q = normalize(quat(T(0.1), T(-0.2), T(0.3), T(0.9)))
      var wW = vec3(T(0.01), T(3.0), T(0.01))
      let iBody = vec3(T(1), T(2), T(3))
      for _ in 0 ..< 1000:
        stepVerlet(s, keplerAccel[T], T(0.01))
        stepRigidRotation(q, wW, iBody, zeroVec3[T](), T(1.0 / 60.0), gmSplitting)
      var hasher = initStateHasher()
      hasher.update(s.x)
      hasher.update(s.v)
      hasher.update(q)
      hasher.update(wW)
      hasher.finish()

    let h64a = simHash[float64]()
    let h64b = simHash[float64]()
    let h32a = simHash[float32]()
    let h32b = simHash[float32]()
    echo &"  [R-7/D-1] f64 hash=0x{h64a:016x}, f32 hash=0x{h32a:016x}"
    check h64a == h64b
    check h32a == h32b

# ---------------------------------------------------------------------------
# Determinism & Cross-Precision Checks (D-2, D-3)
# ---------------------------------------------------------------------------

suite "Build Slice 2 — Determinism & Cross-Precision (D-2, D-3)":

  test "D-2: StateHasher normalizes -0.0 to +0.0 for both f32 and f64":
    var hPos64 = initStateHasher()
    var hNeg64 = initStateHasher()
    hPos64.update(0.0'f64)
    hNeg64.update(-0.0'f64)
    check hPos64.finish() == hNeg64.finish()

    var hPos32 = initStateHasher()
    var hNeg32 = initStateHasher()
    hPos32.update(0.0'f32)
    hNeg32.update(-0.0'f32)
    check hPos32.finish() == hNeg32.finish()

  test "D-3: Cross-precision f32 vs f64 agreement on harmonic oscillator and axisymmetric top":
    # Harmonic oscillator (100 steps)
    let a64: AccelFn[float64] = proc (x: Vec3[float64]): Vec3[float64] = -x
    let a32: AccelFn[float32] = proc (x: Vec3[float32]): Vec3[float32] = -x
    var s64 = ParticleState[float64](x: vec3(1.0, 0.0, 0.0), v: zeroVec3[float64]())
    var s32 = ParticleState[float32](x: vec3(1.0'f32, 0.0'f32, 0.0'f32), v: zeroVec3[float32]())
    for _ in 0 ..< 100:
      stepVerlet(s64, a64, 0.025)
      stepVerlet(s32, a32, 0.025'f32)
    let hoDiff = abs(float64(s32.x.x) - s64.x.x)

    # Axisymmetric top (100 steps)
    let i64 = vec3(2.0, 2.0, 5.0)
    let i32 = vec3(2.0'f32, 2.0'f32, 5.0'f32)
    var q64 = identityQuat[float64]()
    var q32 = identityQuat[float32]()
    var w64 = vec3(1.0, 0.5, 3.0)
    var w32 = vec3(1.0'f32, 0.5'f32, 3.0'f32)
    for _ in 0 ..< 100:
      stepRigidRotation(q64, w64, i64, zeroVec3[float64](), 1.0 / 60.0, gmSplitting)
      stepRigidRotation(q32, w32, i32, zeroVec3[float32](), 1.0'f32 / 60.0'f32, gmSplitting)
    let topDiff = length(vec3(float64(w32.x) - w64.x, float64(w32.y) - w64.y, float64(w32.z) - w64.z))

    let budget = 1e3 * float64(eps[float32]()) * 100.0
    echo &"  [D-3] f32 vs f64 (100 steps): HO diff={hoDiff:.3e}, top diff={topDiff:.3e} (budget {budget:.3e})"
    check hoDiff <= budget
    check topDiff <= budget
