## Slice 88: gravity sag and hanging-beam prestress through step().
import std/[unittest, math, strformat]
import ./slice88_common

proc independentHanging(d: FlexBeamDef[float64]; ne: int; prestress: bool): float64 =
  ## Independent planar Hermite assembly and inverse iteration for the lowest mode.
  let n = 2*ne
  let l = d.L/float64(ne)
  var k = newSeq[float64](n*n)
  var m = newSeq[float64](n*n)
  let gp = [-sqrt(3.0/5.0), 0.0, sqrt(3.0/5.0)]
  let gw = [5.0/9.0, 8.0/9.0, 5.0/9.0]
  for e in 0 ..< ne:
    for g in 0 ..< 3:
      let t = (gp[g]+1.0)/2.0
      let wt = gw[g]*l/2.0
      let x = (float64(e)+t)*l
      let sh = [1.0-3.0*t*t+2.0*t*t*t, l*(t-2.0*t*t+t*t*t), 3.0*t*t-2.0*t*t*t, l*(t*t*t-t*t)]
      let ds = [(-6.0*t+6.0*t*t)/l, 1.0-4.0*t+3.0*t*t, (6.0*t-6.0*t*t)/l, 3.0*t*t-2.0*t]
      let dd = [(-6.0+12.0*t)/(l*l), (-4.0+6.0*t)/l, (6.0-12.0*t)/(l*l), (6.0*t-2.0)/l]
      let tension = if prestress: d.rho*d.A*9.81*(d.L-x) else: 0.0
      for a in 0 ..< 4:
        let i = 2*e+a-2
        if i < 0: continue
        for b in 0 ..< 4:
          let j = 2*e+b-2
          if j < 0: continue
          k[i*n+j] += wt*(d.E*d.Iz*dd[a]*dd[b] + tension*ds[a]*ds[b])
          m[i*n+j] += wt*d.rho*d.A*sh[a]*sh[b]
  var lc = newSeq[float64](n*n)
  doAssert factorDenseCholesky(k, n, lc)
  var x = newSeq[float64](n)
  for i in 0 ..< n: x[i] = 1.0
  var rhs = newSeq[float64](n)
  var y = newSeq[float64](n)
  var next = newSeq[float64](n)
  for it in 0 ..< 80:
    for i in 0 ..< n:
      rhs[i] = 0.0
      for j in max(0,i-3) .. min(n-1,i+3): rhs[i] += m[i*n+j]*x[j]
    solveDenseCholesky(lc, n, rhs, y, next)
    let scale = abs(next[n-2])
    for i in 0 ..< n: x[i] = next[i]/scale
  var num, den = 0.0
  for i in 0 ..< n:
    for j in max(0,i-3) .. min(n-1,i+3):
      num += x[i]*k[i*n+j]*x[j]
      den += x[i]*m[i*n+j]*x[j]
  sqrt(num/den)

proc hangingFrequency[T: SomeFloat](prestress: bool): float64 =
  var w = world88[T](true)
  let host = w.body88(btStatic)
  var d = kaneDef88[T](host, 12, 8)
  d.axisLocal = v88[T](0,-1,0)
  d.axisYLocal = v88[T](1,0,0)
  d.gravityPrestress = prestress
  let h = w.addFlexBeam(d)
  var q = newSeq[T](8)
  var v = newSeq[T](8)
  q[0] = T(0.05)
  w.setFlexModalState(h, q, v)
  var prev = float64(w.flexTipDeflectionLocal(h).y)
  var times: seq[float64]
  for i in 0 ..< 60*20:
    w.step(T(1.0/60.0))
    let cur = float64(w.flexTipDeflectionLocal(h).y)
    if prev < 0.0 and cur >= 0.0:
      let frac = -prev/(cur-prev)
      times.add((float64(i)+frac)/60.0)
    prev = cur
  doAssert times.len >= 5
  # Least-squares period from successive upward crossings.
  let cnt = float64(times.len)
  var mi, mt = 0.0
  for i, t in times:
    mi += float64(i)/cnt
    mt += t/cnt
  var num, den = 0.0
  for i, t in times:
    num += (float64(i)-mi)*(t-mt)
    den += (float64(i)-mi)*(float64(i)-mi)
  2.0*PI/(num/den)

proc staticTests[T: SomeFloat](label: string) =
  suite "Slice 88 static and prestress " & label:
    test "horizontal cantilever sag with Rayleigh damping":
      var w = world88[T](true)
      let host = w.body88(btStatic)
      var d = kaneDef88[T](host, 10, 16)
      let w1 = (1.875104*1.875104)*sqrt(float64(d.E)*float64(d.Iz)/(float64(d.rho)*float64(d.A)*10000.0))
      d.rayleighMass = T(0.8*w1)
      d.rayleighStiffness = T(0.2/w1)
      let h = w.addFlexBeam(d)
      for _ in 0 ..< 60*12: w.step(T(1.0/60.0))
      let tip = w.flexNodeWorldPos(h, 10)
      let exact = -float64(d.rho)*float64(d.A)*9.81*10000.0/(8.0*float64(d.E)*float64(d.Iz))
      let err = abs(float64(tip.y)-exact)/abs(exact)
      echo &"S88 sag {label}: tip {float64(tip.y):.6f} m, analytic {exact:.6f} m, relative error {err:.3e}"
      check err <= 0.003

    test "tip point load matches PL^3/(3EI)":
      var w = world88[T]()
      let host = w.body88(btStatic)
      var d = kaneDef88[T](host, 10, 16)
      d.rayleighMass = T(3.0)
      d.rayleighStiffness = T(0.05)
      let h = w.addFlexBeam(d)
      for _ in 0 ..< 60*12:
        w.applyFlexNodeForce(h, 10, v88[T](0,0,2))
        w.step(T(1.0/60.0))
      let z = float64(w.flexTipDeflectionLocal(h).z)
      let exact = 2.0*1000.0/(3.0*float64(d.E)*float64(d.Iy))
      echo &"S88 point load {label}: tip z {z:.6f} m, analytic {exact:.6f} m"
      check abs(z-exact)/exact < 0.003

    test "hanging beam frequency versus full 40-element FE":
      var tmp = world88[float64]()
      let host = tmp.body88(btStatic)
      let d = kaneDef88[float64](host, 40, 8)
      let reference = independentHanging(d, 40, true)
      let unprestressed = independentHanging(d, 40, false)
      let f = hangingFrequency[T](true)
      let f0 = hangingFrequency[T](false)
      let err = abs(f-reference)/reference
      echo &"S88 hanging {label}: {f:.6f} rad/s, full FE {reference:.6f}, relative error {err:.3e}; unprestressed {f0:.6f} (full FE {unprestressed:.6f})"
      check err <= 0.005
      check f > unprestressed
      check f > f0

staticTests[float64]("f64")
staticTests[float32]("f32")
