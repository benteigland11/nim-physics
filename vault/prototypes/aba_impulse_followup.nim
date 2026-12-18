import std/[math, times, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat]
import ./aba_impulse_coupling_proto

proc testStiffPdModes[T: SomeFloat](useImplicit: bool; hertz: T; warmStart: bool; label: string) =
  var art = initArticulation[T](floatingBase = false)
  let linkI = mat3FromColumns(vec3(T(0.05), T(0), T(0)), vec3(T(0), T(0.05), T(0)), vec3(T(0), T(0), T(0.05)))
  let l0 = art.addLink(-1, ajkRevolute, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.8), T(0))),
                       T(2.0), vec3(T(0.25), T(0), T(0)), linkI, damping = T(40.0), stiffness = T(4000.0), qTarget = T(-1.2))
  let l1 = art.addLink(l0, ajkRevolute, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(0.5), T(0), T(0))),
                       T(1.5), vec3(T(0.25), T(0), T(0)), linkI, damping = T(30.0), stiffness = T(3000.0), qTarget = T(-0.6))
  let l2 = art.addLink(l1, ajkRevolute, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(0.5), T(0), T(0))),
                       T(1.0), vec3(T(0.25), T(0), T(0)), linkI, damping = T(20.0), stiffness = T(2000.0), qTarget = T(-0.3))
  art.q[0] = T(-0.3); art.q[1] = T(-0.2); art.q[2] = T(-0.1)

  let dt = T(1.0 / 60.0)
  let substeps = 4
  let h = dt / T(substeps)
  let gravity = vec3(T(0), T(-9.81), T(0))
  let normal = vec3(T(0), T(1), T(0))
  var baseAcc = zeroSpatialVec[T]()
  var maxPen = T(0)
  var cachedImp = T(0)

  let hc = if hertz > T(0): min(hertz, T(0.25) / h) else: T(0)
  let omega = T(2.0 * PI) * hc
  let a1 = T(2) * T(1.0) + h * omega
  let a2 = h * omega * a1
  let a3 = T(1) / (T(1) + a2)
  let biasRate = if hertz > T(0): omega / a1 else: T(0.2) / h
  let massCoeff = if hertz > T(0): a2 * a3 else: T(1)
  let impCoeff = if hertz > T(0): a3 else: T(0)

  for frame in 0 ..< 120:
    for sub in 0 ..< substeps:
      computeAba(art, gravity, baseAcc, dtImplicit = h)
      for j in 0 ..< art.dq.len: art.dq[j] += art.ddqScratch[j] * h
      recomputeLinkVelocities(art)
      if not useImplicit:
        var dummy = zeroSpatialVec[T]()
        computeAba(art, gravity, dummy, dtImplicit = T(0))

      let X = art.xWorld[l2]
      let tipW = X.r + transpose(X.E) * vec3(T(0.5), T(0), T(0))
      let sep = tipW.y
      if sep < T(0.02):
        if sep < T(0): maxPen = max(maxPen, -sep)
        let wN = worldPointWrenchInLink(art, l2, tipW, normal)
        let kN = dot(wN, querySpatialImpulseResponse(art, l2, wN))
        let nMass = if kN > T(0): T(1) / kN else: T(0)
        var nImp = if warmStart and sep <= T(0): cachedImp else: T(0)
        if nImp > T(0):
          applyImpulseFullTree(art, l2, wN * nImp)
        for iter in 0 ..< 4:
          let vn = dot(worldPointVelocity(art, l2, tipW), normal)
          let bias = if sep < T(0): max(sep * biasRate, T(-4.0)) else: sep / h
          let mC = if sep < T(0): massCoeff else: T(1)
          let iC = if sep < T(0): impCoeff else: T(0)
          var dN = -nMass * mC * (vn + bias) - iC * nImp
          let newN = max(nImp + dN, T(0))
          dN = newN - nImp; nImp = newN
          if dN != T(0): applyImpulseFullTree(art, l2, wN * dN)
        cachedImp = nImp
      else:
        cachedImp = T(0)

      for j in 0 ..< art.q.len:
        art.q[j] += art.dq[j] * h

  let endTip = art.xWorld[l2].r + transpose(art.xWorld[l2].E) * vec3(T(0.5), T(0), T(0))
  echo fmt"[{label}] maxPen={maxPen*1000:.2f}mm  endTipY={endTip.y*1000:.2f}mm  endImp={cachedImp:.2f}"

proc benchScaling[T: SomeFloat](nLinks: int; label: string) =
  var art = initArticulation[T](floatingBase = true)
  let boxI = mat3FromColumns(vec3(T(0.05), T(0), T(0)), vec3(T(0), T(0.05), T(0)), vec3(T(0), T(0), T(0.05)))
  discard art.addLink(-1, ajkFixed, vec3(T(0), T(0), T(1)), identitySpatialTransform[T](), T(2.0), zeroVec3[T](), boxI)
  for i in 1 ..< nLinks:
    discard art.addLink(i - 1, ajkRevolute, vec3(T(0), T(0), T(1)),
                        SpatialTransform[T](E: identity3[T](), r: vec3(T(0.3), T(0), T(0))),
                        T(1.0), vec3(T(0.15), T(0), T(0)), boxI)
  var baseAcc = zeroSpatialVec[T]()
  computeAba(art, vec3(T(0), T(-9.81), T(0)), baseAcc, dtImplicit = T(1.0 / 240.0))
  let leaf = nLinks - 1
  let wN = worldPointWrenchInLink(art, leaf, vec3(T(0.3) * T(leaf), T(0), T(0)), vec3(T(0), T(1), T(0)))
  let N = 50_000
  var sink = T(0)
  let t0 = cpuTime()
  for _ in 0 ..< N:
    let dv = querySpatialImpulseResponse(art, leaf, wN)
    sink += dv.lin.y
  let qNs = (cpuTime() - t0) * 1e9 / float(N)
  let t1 = cpuTime()
  for _ in 0 ..< N:
    applyImpulseFullTree(art, leaf, wN * T(1e-7))
  let aNs = (cpuTime() - t1) * 1e9 / float(N)
  echo fmt"[Scale {label} n={nLinks}] queryLeaf={qNs:.1f} ns  applyFull={aNs:.1f} ns  sink={sink:.2e}"

when isMainModule:
  echo "=== Stiff PD Contact Modes (f64) ==="
  testStiffPdModes[float64](true,  30.0, false, "implicit M~, 30Hz, cold")
  testStiffPdModes[float64](true,  30.0, true,  "implicit M~, 30Hz, warm")
  testStiffPdModes[float64](true,  60.0, true,  "implicit M~, 60Hz, warm")
  testStiffPdModes[float64](true,   0.0, true,  "implicit M~, hard Baumgarte, warm")
  testStiffPdModes[float64](false,  0.0, true,  "bare M,      hard Baumgarte, warm")
  echo ""
  echo "=== Impulse Scaling ==="
  benchScaling[float32](6,  "f32")
  benchScaling[float32](20, "f32")
  benchScaling[float32](50, "f32")
  benchScaling[float64](6,  "f64")
  benchScaling[float64](20, "f64")
  benchScaling[float64](50, "f64")
