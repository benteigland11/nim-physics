## Slice 89 research probe (cycle 352): predict lagged flex-host coupling failure
## from the 6x6 added-mass spectral radius kappa = rho(M^-1 A_d), A_d = sum_i d_i b_i b_i^T,
## b_i = host-frame [linear; angular] participation of unit-mass mode i,
## d_i = 1/(1 + beta h^2 w_i^2), beta = 1/4. Also reruns the Slice 88 sweep energy numbers.
import std/[math, strformat]
import ../../tests/slice88_common
import ../../tests/slice88_pair

proc kappa[T: SomeFloat](ratio, spec: float64; h: float64; dOne = false): float64 =
  var p = makePair[T](ratio, v88[T](0,0,0), spec)
  var A: array[6, array[6, float64]]
  for b in p.beams:
    let fb = p.w.flexBodyView(b)
    let n = fb.nm
    let freqs = p.w.flexModeFrequencies(b)
    for i in 0 ..< n:
      var qd: array[4, T]
      var q0: array[4, T]
      qd[i] = T(1)
      p.w.setFlexModalState(b, q0, qd)
      let m = p.w.flexBodyView(b).flexMomentum([T(0),T(0),T(0)])
      var v: array[6, float64]
      for k in 0 ..< 3:
        v[k] = float64(m.linear[k]); v[3+k] = float64(m.angular[k])
      let wi = float64(freqs[i])
      let d = if dOne: 1.0 else: 1.0/(1.0 + 0.25*h*h*wi*wi)
      for r in 0 ..< 6:
        for c in 0 ..< 6: A[r][c] += d*v[r]*v[c]
  let dd = int(p.w.arena.denseIndex(p.host))
  let st = p.w.arena.states[dd]
  let sm = p.w.arena.sims[dd]
  var s: array[6, float64]
  for k in 0 ..< 3: s[k] = sqrt(float64(st.invMass))
  s[3] = sqrt(float64(sm.invInertiaBody.x)); s[4] = sqrt(float64(sm.invInertiaBody.y)); s[5] = sqrt(float64(sm.invInertiaBody.z))
  var B: array[6, array[6, float64]]
  for r in 0 ..< 6:
    for c in 0 ..< 6: B[r][c] = s[r]*A[r][c]*s[c]
  # power iteration (B symmetric PSD)
  var x = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5]
  var lam = 0.0
  for it in 0 ..< 500:
    var y: array[6, float64]
    for r in 0 ..< 6:
      for c in 0 ..< 6: y[r] += B[r][c]*x[c]
    var nrm = 0.0
    for r in 0 ..< 6: nrm += y[r]*y[r]
    nrm = sqrt(nrm)
    if nrm == 0.0: return 0.0
    lam = nrm
    for r in 0 ..< 6: x[r] = y[r]/nrm
  lam

proc sweepE[T: SomeFloat](ratio, seconds, spec: float64): float64 =
  var p = makePair[T](ratio, v88[T](0,0,2), spec)
  let e0 = p.totalEnergy()
  result = 1.0
  for i in 0 ..< int(seconds*60.0):
    p.w.step(T(1)/T(60))
    let e = p.totalEnergy()
    if not (e == e): return Inf
    result = max(result, e/e0)

when isMainModule:
  let h = 1.0/240.0
  for spec in [150.0, 10.0]:
    for ratio in [0.01, 0.1, 0.3, 1.0, 2.0, 3.0, 4.0, 5.0, 10.0]:
      let k = kappa[float64](ratio, spec, h)
      let k1 = kappa[float64](ratio, spec, h, true)
      let e = sweepE[float64](ratio, (if spec == 10.0: 5.0 else: 20.0), spec)
      echo &"I/m {spec:6.1f} ratio {ratio:6.2f}: kappa_d {k:.5f} kappa_1 {k1:.5f} maxE/E0 {e:.6f}"
