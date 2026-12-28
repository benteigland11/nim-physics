include cycle245_lib
import std/[math, strformat]
let g = 9.81
for (n, m) in [(32, 4), (32, 8), (48, 8)]:
  let p = Prob(n: n, deep: false, hOverD: 0.3, specVal: 0.3/50.0, spec: spLength, cur: cuEuler, curVal: 0.0)
  let s = solve(p, m)
  let z = s.z; let k = z[0]
  var mono = true
  for i in 1..n:
    if z[9+i] > z[9+i-1] + 1e-12: mono = false
  var bs = ""
  for j in 1..6: bs.add &"{z[n+9+j]:.3e} "
  var es = ""
  for i in countup(0, n, max(1, n div 8)): es.add &"{z[9+i]/k:.4f} "
  echo &"DIAG N={n} M={m} c/sqrt(gd)={z[3]*sqrt(g/k)/sqrt(g):.6f} monotone={mono} trough/d={z[9+n]/k:.5f} B1..B6={bs} eta/d(crest->trough)={es}"
