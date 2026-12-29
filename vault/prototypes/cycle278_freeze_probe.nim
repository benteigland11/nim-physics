
## Cycle 278 (Slot 2): reproduce and diagnose the f32 pressure divergence spike, and compare ghost rules.
## Build: nim c -d:release --path:. -o:/tmp/c278 vault/prototypes/cycle278_freeze_probe.nim
import std/[math, strformat, os, strutils, times]
import cycle278_diag_lib
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib

proc front[T](s: Sim[T]; threshold: float64): float64 =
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
  let h = float64(s.h)
  for j in 0 ..< s.n[1]:
    for i in countdown(s.n[0]-1,0):
      let c = s.C[s.ci(i,j,0)]
      if c > T(0.05):
        result = max(result, (float64(i)+float64(c))*h)
        break

proc dam[T](n: int; mode: GhostMode; strategy: string; ny = 1; worldDt = false) =
  let start = epochTime()
  diag = DiagState(strategy: strategy)
  let a = 0.25
  let h = a/float64(n)
  let s = newSim[T](6*n,ny,3*n,h)
  s.mode = mode
  for k in 0 ..< 2*n:
    for j in 0 ..< ny:
      for i in 0 ..< n: s.C[s.ci(i,j,k)] = T(1)
  let v0 = s.volume
  let e0 = s.energy
  let scale = sqrt(2*9.81/a)
  var emax = 1.0
  var verr = 0.0
  var outp = ""
  var failed = false
  var maxSub = 0
  try:
    for mark in [2.0,3.0]:
      let target = mark/scale
      while s.t < target-1e-12:
        if worldDt:
          # Fixed world step of 1/60 s, split into equal substeps.
          let endT = min(target, s.t + 1.0/60.0)
          var remaining = endT - s.t
          var sub = 0
          while remaining > 1e-12:
            var wave = 0.0
            for i in 0 ..< s.n[0]: wave = max(wave, s.depth(i))
            let speed = max(max(s.maxSpeed(), 0.5*sqrt(9.81*wave)), 1e-12)
            var lim = float64(s.cfl)*h/speed
            var count = max(1, int(ceil(remaining/lim - 1e-10)))
            let dt = remaining/float64(count)
            s.step(T(dt))
            remaining -= dt
            inc sub
          maxSub = max(maxSub, sub)
        else:
          s.step(s.chooseDt(target-s.t,0.01))
        emax = max(emax, s.energy.total/e0.total)
        verr = max(verr, abs(s.volume-v0)/v0)
      outp.add &" T={mark:.0f}: bulk={front(s,0.1*a)/a:.4f} tip={tip(s)/a:.4f}"
  except ValueError as e:
    echo "error: ", e.msg
    failed = true
  let e = s.energy
  echo &"dam T={$T} n={n} ny={ny} worldDt={worldDt} mode={mode} strategy={strategy} failed={failed}{outp} Emax={emax:.5f} cz={e0.cz:.4f}->{e.cz:.4f} volErr={verr:.3e} div={s.projDiv:.4e} spikes={diag.spikes} retries={diag.retries} cold={diag.coldRetries} promoted={diag.failed} maxTrueAtFirstSolve={diag.maxTrue:.4e} cg={s.iters} steps={s.steps} maxSub={maxSub} time={epochTime()-start:.2f}s"

proc lake[T](depth: float64; mode: GhostMode; strategy: string) =
  diag = DiagState(strategy: strategy)
  let s = newSim[T](16,1,12,1.0/16)
  s.mode = mode
  var eta = newSeq[float64](16)
  for i in 0 ..< 16: eta[i] = depth
  s.fillHeight(eta)
  # Same bottom-centre pressure as the continuous hydrostatic field.
  let analytic = 9.81*(depth - 0.5/16)
  var vmax, dmax, perr = 0.0
  var failed = false
  try:
    for step in 0 ..< 120:
      s.step(T(0.01))
      vmax = max(vmax,s.maxSpeed)
      for i in 0 ..< 16: dmax = max(dmax,abs(s.depth(i)-depth)*16)
      perr = max(perr,abs(float64(s.p[0])-analytic)/analytic)
  except ValueError as e:
    echo "error: ",e.msg
    failed = true
  echo &"lake T={$T} depth={depth:.5f} mode={mode} strategy={strategy} failed={failed} bottom={float64(s.p[0]):.6f} analytic={analytic:.6f} pressureErr={perr:.3e} maxSpeed={vmax:.3e} depthChange/h={dmax:.3e} div={s.projDiv:.3e} retries={diag.retries}"

proc wave[T](n: int; depth: float64; mode: GhostMode; strategy: string) =
  diag = DiagState(strategy: strategy)
  let start = epochTime()
  let h = 1.0/float64(n)
  let nz = max(int(ceil((depth+0.1875)/h)), 8)
  let s = newSim[T](n,1,nz,h)
  s.mode = mode
  let amp = 0.01*depth
  var eta = newSeq[float64](n)
  for i in 0 ..< n: eta[i] = depth + amp*cos(PI*(float64(i)+0.5)/float64(n))
  s.fillHeight(eta)
  let exact = 2*PI/sqrt(9.81*PI*tanh(PI*depth))
  proc signal(): float64 =
    for i in 0 ..< n:
      result += 2.0/float64(n)*(s.depth(i)-depth)*cos(PI*(float64(i)+0.5)/float64(n))
  var prev = signal()
  var prevT = 0.0
  var crossings: seq[float64]
  var peak2 = 0.0
  var failed = false
  let finish = 2.5*exact
  try:
    while s.t < finish-1e-12:
      s.step(s.chooseDt(finish-s.t, min(0.01,0.4*h)))
      let cur = signal()
      if (prev > 0 and cur <= 0) or (prev < 0 and cur >= 0):
        crossings.add(prevT + (s.t-prevT)*prev/(prev-cur))
      if s.t >= 1.75*exact and s.t <= 2.25*exact: peak2 = max(peak2,cur)
      prev = cur; prevT = s.t
  except ValueError as e:
    echo "wave error: ",e.msg
    failed = true
  var period = NaN
  if crossings.len >= 2:
    let m = min(crossings.len,5)
    period = 2.0*(crossings[m-1]-crossings[0])/float64(m-1)
  echo &"wave T={$T} n={n} d={depth:.3f} mode={mode} strategy={strategy} failed={failed} freqErr={100*abs(exact/period-1):.2f}% amp2={peak2/amp:.3f} div={s.projDiv:.3e} retries={diag.retries} cold={diag.coldRetries} promoted={diag.failed} time={epochTime()-start:.2f}s"

proc run[T](which: string) =
  case which
  of "diagnose":
    dam[T](16, gmAdaptive, "diagnose")
  of "trace":
    dam[T](16, gmAdaptive, "trace")
  of "prevent":
    for strategy in ["prevent", "preventboth"]:
      previousDt = 0
      dam[T](16, gmAdaptive, strategy)
      previousDt = 0
      dam[T](8, gmAdaptive, strategy, ny=2, worldDt=true)
  of "original":
    dam[T](16, gmAdaptive, "original", ny=1, worldDt=true)
    dam[T](8, gmAdaptive, "original", ny=2, worldDt=true)
  of "retry":
    for n in [8,16]: dam[T](n, gmAdaptive, "retry")
  of "acc64":
    dam[T](16, gmAdaptive, "acc64")
  of "cold":
    dam[T](16, gmAdaptive, "cold")
  of "ghost":
    for n in [8,16]:
      for m in [gmOwn,gmAdaptive]:
        dam[T](n,m,"retry")
    for d in [0.25,0.265625,0.28]:
      for m in [gmOwn,gmAdaptive]:
        lake[T](d,m,"retry")
  of "3d":
    dam[T](8,gmOwn,"retry",ny=2,worldDt=true)
    dam[T](8,gmAdaptive,"retry",ny=2,worldDt=true)
    dam[T](16,gmAdaptive,"retry",ny=1,worldDt=true)
  of "wave":
    for d in [0.125,0.25,0.5]:
      wave[T](32,d,gmAdaptive,"retry")
  else:
    raise newException(ValueError, "unknown probe " & which)

let which = (if paramCount()>0: paramStr(1) else: "diagnose")
if paramCount()>1 and paramStr(2)=="32": run[float32](which)
elif paramCount()>1 and paramStr(2)=="64": run[float64](which)
else:
  run[float64](which)
  run[float32](which)
