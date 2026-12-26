include cycle221_mooring_xpbd_proto

proc bis(f: proc(x: float64): float64, lo0, hi0: float64): float64 =
  var lo = lo0; var hi = hi0
  let flo = f(lo)
  for i in 0 ..< 300:
    let m = 0.5*(lo+hi); let fm = f(m)
    if (fm > 0) == (flo > 0): lo = m else: hi = m
  0.5*(lo+hi)

proc seabedAnalytic(w, EA, L, hFair, span: float64): tuple[TH, ls, LB, xsus: float64] =
  # frictionless: X(TH) = LB (1 + TH/EA) + xsus(TH); LB = L - ls; ls from height
  proc lsOf(TH: float64): float64 =
    bis(proc(s: float64): float64 = catZ(TH, 0.0, w, EA, s) - hFair, 0.0, L)
  proc X(TH: float64): float64 =
    let ls = lsOf(TH)
    (L - ls) * (1.0 + TH / EA) + catX(TH, 0.0, w, EA, ls)
  # if fully suspended even at minimal TH, handle separately
  let TH = bis(proc(t: float64): float64 = X(t) - span, 1.0, 1e12)
  let ls = lsOf(TH)
  (TH, ls, L - ls, catX(TH, 0.0, w, EA, ls))

proc seabedRun(n: int, mu: float64, EA: float64, vd: float64, spanX: float64 = 90.0) =
  let w = 500.0
  let g = 9.81
  let L = 100.0
  var ln = makeLine(n, L, EA, w / g, 0.0, v3(0, -20, 0), v3(spanX, 0, 0))
  ln.useSeabed = true
  ln.seabedY = -20.0
  ln.radius = 0.0
  ln.mu = mu
  let h = 1.0 / 240.0
  var t = 0.0
  while t < 240.0:
    stepLine(ln, h, 4 * n, v3(0, -g, 0), vd)
    t += h
  let an = seabedAnalytic(w, EA, L, 20.0, spanX)
  # compare nodes to analytic profile: laid portion straight on seabed, then catenary from touchdown
  var sumSq = 0.0
  var maxErr = 0.0
  var maxPen = 0.0
  let l0 = L / float64(n)
  for k in 0 .. n:
    let s = float64(k) * l0
    var xa, ya: float64
    if s <= an.LB:
      xa = s * (1.0 + an.TH / EA)
      ya = -20.0
    else:
      let ss = s - an.LB
      xa = an.LB * (1.0 + an.TH / EA) + catX(an.TH, 0.0, w, EA, ss)
      ya = -20.0 + catZ(an.TH, 0.0, w, EA, ss)
    let e = sqrt(pow(ln.pos[k].x - xa, 2.0) + pow(ln.pos[k].y - ya, 2.0))
    sumSq += e*e
    maxErr = max(maxErr, e)
    maxPen = max(maxPen, -20.0 - ln.pos[k].y)
  let rms = sqrt(sumSq / float64(n+1))
  let TB = sqrt(an.TH*an.TH + pow(w*an.ls, 2.0))
  echo &"seabed N={n} mu={mu} EA={EA:.3g}: analytic TH={an.TH:.3f} ls={an.ls:.4f} LB={an.LB:.4f} xsus={an.xsus:.4f} TB={TB:.3f} Tz={w*an.ls:.3f} | rmsErr={rms:.5f} maxErr={maxErr:.5f} maxPen={maxPen:.2e} | sim last-seg tension={tension(ln, n-1, h):.3f} vmax={maxSpeed(ln):.2e} compressiveCount={ln.negTensionCount}"
  # print node heights briefly
  var hs = ""
  for k in 0 .. n: hs.add(&"{ln.pos[k].x:.2f}/{ln.pos[k].y:.2f} ")
  echo "   nodes: ", hs

proc compressionTest(n: int) =
  # Horizontal line, ends pushed together from 20 m to 10 m: must stay slack, zero tension, no push.
  let w = 50.0
  let g = 9.81
  let L = 20.0
  var ln = makeLine(n, L, 1.0e7, w / g, 0.0, v3(0, 0, 0), v3(20, 0, 0))
  # move end B to x=10 instantly and give tiny vertical perturbation
  ln.pos[n] = v3(10, 0, 0)
  ln.pos[n div 2].y = -0.01
  let h = 1.0 / 240.0
  var t = 0.0
  var maxTen = 0.0
  var maxLen = 0.0
  while t < 30.0:
    stepLine(ln, h, 32, v3(0, -g, 0), 0.02)
    for e in 0 ..< ln.n: maxTen = max(maxTen, tension(ln, e, h))
    t += h
  for e in 0 ..< ln.n: maxLen = max(maxLen, norm(ln.pos[e+1] - ln.pos[e]))
  var lowest = 0.0
  for p in ln.pos: lowest = min(lowest, p.y)
  echo &"compression/slack N={n}: max segment tension over run={maxTen:.4f} N, compressive lambda count={ln.negTensionCount}, lowest y={lowest:.4f}, max seg len={maxLen:.5f} (l0={ln.l0:.5f}), endB=({ln.pos[n].x:.3f},{ln.pos[n].y:.3f})"

proc dampingSweep() =
  # dynamic: release from straight line, measure max speed and stability with segment damping, stiff EA, large dt
  for EA in [1.0e8, 1.0e10]:
    for sub in [1, 4]:
      for z in [0.0, 0.1, 1.0]:
        let w = 500.0
        let g = 9.81
        let L = 150.0
        let mPerLen = w / g
        let n = 64
        let l0 = L / float64(n)
        let beta = if z > 0: z * sqrt(EA * mPerLen) else: 0.0
        var ln = makeLine(n, L, EA, mPerLen, beta, v3(-60, 0, 0), v3(60, 15, 0))
        let h = (1.0/60.0) / float64(sub)
        var t = 0.0
        var peak = 0.0
        var finite = true
        var latePeak = 0.0
        while t < 60.0:
          for s in 0 ..< sub:
            stepLine(ln, h, 16, v3(0, -g, 0), 0.0)
          t += 1.0/60.0
          let ms = maxSpeed(ln)
          if ms.classify in {fcNan, fcInf}: finite = false
          peak = max(peak, ms)
          if t > 50.0: latePeak = max(latePeak, ms)
        echo &"dyn EA={EA:.3g} sub={sub} zeta={z}: finite={finite} peakSpeed={peak:.4f} lateSpeed(50-60s)={latePeak:.4e} compressiveCount={ln.negTensionCount}"

when isMainModule:
  echo "== seabed =="
  for n in [20, 40, 80]:
    seabedRun(n, 0.0, 1.0e8, 0.01)
  seabedRun(40, 0.5, 1.0e8, 0.01)
  seabedRun(40, 0.0, 1.0e8, 0.01, 95.0)
  seabedRun(80, 0.0, 1.0e8, 0.01, 95.0)
  echo "== slack/compression =="
  compressionTest(16)
  echo "== dynamic damping =="
  dampingSweep()
