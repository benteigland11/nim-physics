## Cycle 277 (Slot 1) probes for Slice 70: transport, hydrostatics, waves and dam break.
## Build from the repository root with: nim c -d:release --path:. vault/prototypes/cycle277_free_surface_probe.nim
import std/[math, strformat, os, strutils, times]
import cycle277_free_surface_lib
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib

proc f4(x: float64): string = &"{x:.4f}"
proc fe(x: float64): string = &"{x:.3e}"

proc bounds[T](s: Sim[T]): tuple[lo, hi: float64] =
  result = (Inf, -Inf)
  for c in s.C:
    if c != c: return (NaN, NaN)
    result.lo = min(result.lo, float64(c))
    result.hi = max(result.hi, float64(c))

proc initShape[T](s: Sim[T]; kind: int; rotating = false) =
  let (nx, ny, nz) = (s.n[0], s.n[1], s.n[2])
  let cx = (if kind == 1 and not rotating: 0.5 else: 0.25)
  for k in 0 ..< nz:
    for j in 0 ..< ny:
      for i in 0 ..< nx:
        let c = s.ci(i,j,k)
        if kind == 0:
          let x0 = float64(i)/float64(nx)
          let x1 = float64(i+1)/float64(nx)
          s.C[c] = T(max(0.0, min(x1, 0.58)-max(x0,0.28))*float64(nx))
        else:
          var cnt = 0
          const m = 6
          let nm = (if kind == 1: m else: 1)
          for a in 0 ..< m:
            for b in 0 ..< m:
              for e in 0 ..< nm:
                let x = (float64(i)+(float64(a)+0.5)/m)/float64(nx)
                let z = (float64(k)+(float64(b)+0.5)/m)/float64(nz)
                let y = (if kind == 1: (float64(j)+(float64(e)+0.5)/m)/float64(ny) else: cx)
                if (x-cx)^2+(y-cx)^2+(z-cx)^2 < (if kind == 1 and not rotating: 0.28^2 else: 0.18^2): inc cnt
          s.C[c] = T(float64(cnt)/float64(m*m*nm))

proc transportTest[T](kind: int; comp, rotating: bool) =
  let n = (if kind == 1: 16 else: 32)
  let s = newSim[T](n, (if kind == 1: n else: 1), (if kind == 0: 1 else: n), 1.0/float64(n), px=true, py=true)
  s.d.periodic[2] = true
  s.compressive = comp
  s.initShape(kind, rotating)
  let initial = s.C
  let v0 = s.volume
  let steps = (if rotating: 200 else: 100)
  let duration = (if rotating: 0.5 else: 1.0)
  let dt = T(duration/float64(steps))
  var lo = Inf
  var hi = -Inf
  var verr = 0.0
  var midL1 = 0.0
  for step in 0 ..< steps:
    for c in 0 ..< s.C.len:
      let q = s.co(c)
      let x = (float64(q[0])+0.5)/float64(n)
      let z = (float64(q[2])+0.5)/float64(s.n[2])
      let xf = float64(q[0])/float64(n)
      let zf = float64(q[2])/float64(s.n[2])
      if not rotating:
        s.u[0][s.lf(c,0)] = T(1)
        if kind == 1:
          s.u[1][s.lf(c,1)] = T(1)
          s.u[2][s.lf(c,2)] = T(1)
      else:
        let sgn = (if step < steps div 2: 1.0 else: -1.0)
        # periodic divergence-free vortex; forward then reversed to the starting time
        s.u[0][s.lf(c,0)] = T(sgn * 2.0 * sin(2*PI*xf) * cos(2*PI*z))
        s.u[2][s.lf(c,2)] = T(sgn * -2.0 * cos(2*PI*x) * sin(2*PI*zf))
    s.transport(dt)
    let b = s.bounds
    lo = min(lo,b.lo); hi = max(hi,b.hi)
    verr = max(verr, abs(s.volume-v0)/v0)
    if rotating and step == steps div 2 - 1:
      for c in 0 ..< s.C.len: midL1 += abs(float64(s.C[c]-initial[c]))
  var l1, sum0 = 0.0
  var mixed, mixed0 = 0
  for c in 0 ..< s.C.len:
    l1 += abs(float64(s.C[c]-initial[c]))
    sum0 += float64(initial[c])
    if s.C[c] > T(0.05) and s.C[c] < T(0.95): inc mixed
    if initial[c] > T(0.05) and initial[c] < T(0.95): inc mixed0
  let name = ["slab","sphere3d","disk2d"][kind]
  let fieldName = if rotating: "vortex-reverse" else: "translate"
  let schemeName = if comp: "compressive" else: "donor"
  echo &"transport T={$T} shape={name} field={fieldName} scheme={schemeName} volErr={fe(verr)} bounds=[{lo:.6g},{hi:.6g}] L1rel={l1/sum0:.5f} mixed={mixed}/{mixed0} excessCells={fe(s.excessVol)} changeAtReversal={midL1/sum0:.5f}"

proc lake[T](depth: float64; mode: GhostMode) =
  let s = newSim[T](16,1,12,1.0/16)
  s.mode = mode
  var eta = newSeq[float64](16)
  for i in 0 ..< 16: eta[i] = depth
  s.fillHeight(eta)
  let v0 = s.volume
  var vmax, dmax, perr = 0.0
  let analytic = 9.81*(depth-0.5/16)
  for step in 0 ..< 120:
    s.step(T(0.01))
    vmax = max(vmax,s.maxSpeed)
    for i in 0 ..< 16: dmax = max(dmax,abs(s.depth(i)-depth)/float64(s.h))
    perr = max(perr,abs(float64(s.p[s.ci(0,0,0)])-analytic)/analytic)
  echo &"lake T={$T} depth={depth:.5f} mode={mode} bottom={float64(s.p[0]):.6f} analytic={analytic:.6f} maxPressureErr={fe(perr)} maxSpeed={fe(vmax)} maxDepthChange/h={fe(dmax)} volErr={fe(abs(s.volume-v0)/v0)} cg={float64(s.iters)/float64(s.steps):.2f}"

proc wave[T](n: int; depth, ampRel: float64; mode: GhostMode; comp = true; macc = false) =
  let start = epochTime()
  let h = 1.0/float64(n)
  let nz = max(int(ceil((depth+0.1875)/h)), 8)
  let s = newSim[T](n,1,nz,h)
  s.mode = mode
  s.compressive = comp
  s.macc = macc
  let amp = ampRel*depth
  var eta = newSeq[float64](n)
  for i in 0 ..< n: eta[i] = depth + amp*cos(PI*(float64(i)+0.5)/float64(n))
  s.fillHeight(eta)
  let k = PI
  let exact = 2*PI/sqrt(9.81*k*tanh(k*depth))
  let v0 = s.volume
  proc signal(): float64 =
    for i in 0 ..< n:
      result += 2.0/float64(n)*(s.depth(i)-depth)*cos(PI*(float64(i)+0.5)/float64(n))
  var prev = signal()
  var prevT = 0.0
  var crossings: seq[float64]
  var peak2 = 0.0
  var peak1 = 0.0
  var verr = 0.0
  var lo = Inf
  var hi = -Inf
  var failed = false
  let finish = 2.5*exact
  try:
    while s.t < finish - 1e-12:
      let dt = s.chooseDt(finish-s.t, min(0.01, 0.4*h))
      s.step(dt)
      let cur = signal()
      if cur != cur or abs(cur) > 1:
        failed = true
        break
      if (prev > 0 and cur <= 0) or (prev < 0 and cur >= 0):
        crossings.add(prevT + (s.t-prevT)*prev/(prev-cur))
      if s.t >= 0.75*exact and s.t <= 1.25*exact: peak1 = max(peak1,cur)
      if s.t >= 1.75*exact and s.t <= 2.25*exact: peak2 = max(peak2,cur)
      prev = cur; prevT = s.t
      verr = max(verr,abs(s.volume-v0)/v0)
      let b = s.bounds
      lo = min(lo,b.lo); hi = max(hi,b.hi)
  except ValueError as e:
    echo "wave error: ", e.msg
    failed = true
  var period = NaN
  # successive zero crossings are half periods; use the first five when available
  if crossings.len >= 2:
    let m = min(crossings.len,5)
    period = 2.0*(crossings[m-1]-crossings[0])/float64(m-1)
  let err = abs(exact/period-1.0)
  echo &"wave T={$T} n={n}x{nz} d={depth:.3f} amp/d={ampRel:.3f} mode={mode} comp={comp} macc={macc} failed={failed} exact={f4(exact)} period={f4(period)} freqErr={100*err:.2f}% cross={crossings.len} peak1={peak1/amp:.3f} peak2={peak2/amp:.3f} volErr={fe(verr)} bounds=[{lo:.4g},{hi:.4g}] cg={float64(s.iters)/float64(max(1,s.steps)):.1f} steps={s.steps} time={epochTime()-start:.2f}s"

proc front[T](s: Sim[T]; threshold: float64): float64 =
  ## Interpolated crossing of the column-depth threshold, scanning from the right.
  let n = s.n[0]
  let h = float64(s.h)
  for i in countdown(n-1,0):
    let d = s.depth(i)
    if d > threshold:
      if i == n-1: return float64(n)*h
      let d2 = s.depth(i+1)
      return (float64(i)+0.5 + (d-threshold)/max(d-d2,1e-30))*h
  0.0

proc tip[T](s: Sim[T]): float64 =
  ## Leading edge on the bottom row: farthest bottom cell with C > 0.05, plus its partial width.
  let h = float64(s.h)
  for i in countdown(s.n[0]-1,0):
    let c = s.C[s.ci(i,0,0)]
    if c > T(0.05):
      return (float64(i)+float64(c))*h
  0.0

proc dam[T](n: int; mode: GhostMode; comp=true; macc=false) =
  let start = epochTime()
  let a = 0.25
  let h = a/float64(n)
  let s = newSim[T](6*n,1,3*n,h)
  s.mode = mode; s.compressive = comp; s.macc = macc
  for k in 0 ..< 2*n:
    for i in 0 ..< n:
      s.C[s.ci(i,0,k)] = T(1)
  let v0 = s.volume
  let e0 = s.energy
  let scale = sqrt(2*9.81/a)
  var emax = 1.0
  var verr = 0.0
  var lo = Inf
  var hi = -Inf
  var failed = false
  var outp = ""
  var divmax = 0.0
  try:
    for mark in [1.0,1.4142135623730951,2.0,2.8284271247461903,3.0]:
      let target = mark/scale
      while s.t < target-1e-12:
        s.step(s.chooseDt(target-s.t,0.01))
        let e = s.energy
        emax = max(emax,e.total/e0.total)
        verr = max(verr,abs(s.volume-v0)/v0)
        let b = s.bounds
        lo = min(lo,b.lo); hi = max(hi,b.hi)
        divmax = max(divmax,float64(maxAbsDivergence(s.d,s.mask,s.h,s.u[0],s.u[1],s.u[2])))
        if s.maxSpeed > 100 or s.maxSpeed != s.maxSpeed:
          raise newException(ValueError,"unstable")
      outp.add &" [T={mark:.3f} Z.1={front(s,0.1*a)/a:.3f} Z.2={front(s,0.2*a)/a:.3f} tip={tip(s)/a:.3f}]"
  except ValueError as e:
    echo "dam error: ",e.msg
    failed = true
  let e = s.energy
  echo &"dam T={$T} cells/a={n} grid={s.n[0]}x{s.n[2]} mode={mode} comp={comp} macc={macc} failed={failed}{outp} Emax={emax:.5f} Eend={e.total/e0.total:.5f} cz={e0.cz:.4f}->{e.cz:.4f} volErr={fe(verr)} bounds=[{lo:.4g},{hi:.4g}] divAfterTransport={fe(divmax)} divProjected={fe(s.projDiv)} cg={float64(s.iters)/float64(max(1,s.steps)):.1f} cgMax={s.maxIters} steps={s.steps} time={epochTime()-start:.2f}s excess={fe(s.excessVol)}"

proc ritter[T]() =
  # shallow long-reservoir check; report-only
  let n = 160
  let h = 0.05
  let s = newSim[T](n,1,16,h)
  let x0 = 4.0
  let h0 = 0.5
  for i in 0 ..< 80:
    for k in 0 ..< 10: s.C[s.ci(i,0,k)]=T(1)
  let v0 = s.volume
  let finish = 0.4
  while s.t < finish-1e-12: s.step(s.chooseDt(finish-s.t,0.005))
  let c0 = sqrt(9.81*h0)
  var err, count = 0.0
  for i in 0 ..< n:
    let x = (float64(i)+0.5)*h
    let xi = (x-x0)/finish
    if xi >= -0.5*c0 and xi <= c0:
      let refh = (2*c0-xi)^2/(9*9.81)
      err += abs(s.depth(i)-refh)
      count += 1
  echo &"ritter T={$T} t={finish:.2f} meanAbsDepthError/h0={err/count/h0:.4f} front.1={front(s,0.05):.4f} front.05={front(s,0.025):.4f} ritterTip={x0+2*c0*finish:.4f} volErr={fe(abs(s.volume-v0)/v0)}"

proc all[T](which: string) =
  case which
  of "transport":
    for kind in 0..2:
      for rot in [false,true]:
        if kind==0 and rot: continue
        for comp in [false,true]:
          transportTest[T](kind,comp,rot)
  of "lake":
    for d in [0.25,0.265625,0.28]:
      for m in [gmZero,gmOwn,gmAverage,gmLocal,gmGibou,gmHybrid]:
        lake[T](d,m)
  of "wave":
    for n in [16,32]:
      for d in [0.125,0.25,0.5]:
        wave[T](n,d,0.01,gmAdaptive)
  of "ghostwave":
    for m in [gmZero,gmOwn,gmAverage,gmLocal,gmGibou,gmHybrid]:
      for d in [0.25,0.5]:
        wave[T](32,d,0.01,m)
    wave[T](32,0.25,0.001,gmHybrid)
    wave[T](32,0.25,0.01,gmHybrid,false)
    wave[T](32,0.25,0.01,gmHybrid,true,true)
  of "dam":
    for n in [8,16]:
      dam[T](n,gmAdaptive)
  of "ghosdam":
    for m in [gmZero,gmOwn,gmAverage,gmLocal,gmGibou]:
      dam[T](8,m)
    dam[T](8,gmHybrid,false)
    dam[T](8,gmHybrid,true,true)
  of "ritter":
    ritter[T]()
  of "adaptive":
    for n in [16,32,64]:
      for d in [0.125,0.25,0.5]:
        if n == 64 and d != 0.25: continue
        wave[T](n,d,0.01,gmAdaptive)
    for n in [8,16]:
      dam[T](n,gmAdaptive)
    for d in [0.125,0.25]:
      wave[T](32,d,0.10,gmAdaptive)
      wave[T](32,d,0.10,gmOwn)
    wave[T](32,0.25,0.01,gmAdaptive,false)
  of "quick":
    lake[T](0.265625,gmOwn)
    transportTest[T](0,true,false)
    dam[T](4,gmOwn)
  else:
    raise newException(ValueError,"unknown test " & which)

when isMainModule:
  let which = if paramCount()>0: paramStr(1) else: "quick"
  let prec = if paramCount()>1: paramStr(2) else: "both"
  if prec in ["both","64"]: all[float64](which)
  if prec in ["both","32"]: all[float32](which)
