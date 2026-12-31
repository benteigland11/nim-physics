import std/[math, strformat]
import nim_physics
for ld in [1.5, 6.0, 20.0, 50.0]:
  for n in [8, 16, 48]:
    for frac in [0.3, 0.8]:
      let kd = 2.0 * PI / ld
      let hd = frac * min(0.142 * tanh(kd) * ld, 0.78)
      let (w, st) = solveStreamFunction[float64](hd, 1.0, ld, sfiLength, n = n)
      let (wp, sp) = solveStreamFunction[float64](hd, 1.0, w.period, sfiPeriod, n = n)
      let (ws, ss) = solveStreamFunction[float64](hd, 1.0, w.period, sfiPeriod, currentKind = sfcStokes, n = n)
      if st != sfOk or sp != sfOk or ss != sfOk:
        echo &"ld={ld} n={n} frac={frac} st={st} period={w.period} sp={sp} ss={ss} libm={detLibmVersion()}"
