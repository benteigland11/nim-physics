## Cycle 238 prototype: Gerstner trochoidal wave (deep water, exact; Gerstner 1802, Constantin 2001).
## Particle label (a, b), b <= 0 (b = 0 is the free surface), theta = k a - omega t:
##   x = a - r(b) sin(theta),  y = yBar + b + r(b) cos(theta),  r(b) = rs * exp(k b),  omega^2 = g k.
## yBar = waterY + k rs^2 / 2 puts the x-averaged surface at waterY.
import std/[math, strutils]

type Gerstner* = object
  k*, omega*, rs*, yBar*, g*: float

proc initGerstner*(H, L, waterY: float; g = 9.81): Gerstner =
  let k = 2 * PI / L
  let rs = H / 2
  Gerstner(k: k, omega: sqrt(g * k), rs: rs, yBar: waterY + k * rs * rs / 2, g: g)

proc pos*(w: Gerstner; a, b, t: float): (float, float) =
  let th = w.k * a - w.omega * t
  let r = w.rs * exp(w.k * b)
  (a - r * sin(th), w.yBar + b + r * cos(th))

proc velAcc*(w: Gerstner; a, b, t: float): (float, float, float, float) =
  let th = w.k * a - w.omega * t
  let r = w.rs * exp(w.k * b)
  # d/dt of x = a - r sin(th): r omega cos(th); y: r omega sin(th)
  (r * w.omega * cos(th), r * w.omega * sin(th), r * w.omega^2 * sin(th), -r * w.omega^2 * cos(th))

proc invert*(w: Gerstner; x, y, t: float; iters = 50): (float, float, int) =
  ## Eulerian point -> label (a, b) by 2-D Newton; returns (a, b, iterations)
  var a = x
  var b = min(0.0, y - w.yBar)
  for it in 0 ..< iters:
    let th = w.k * a - w.omega * t
    let r = w.rs * exp(w.k * b)
    let fx = a - r * sin(th) - x
    let fy = w.yBar + b + r * cos(th) - y
    if abs(fx) + abs(fy) < 1e-13 * (1 + abs(x) + abs(y)): return (a, b, it)
    let j11 = 1 - w.k * r * cos(th)
    let j12 = -w.k * r * sin(th)
    let j21 = -w.k * r * sin(th)
    let j22 = 1 + w.k * r * cos(th)
    let det = j11 * j22 - j12 * j21     # = 1 - (k r)^2  (Jacobian, time independent)
    # damped step: clamp to a quarter wavelength-scale so steep (k r -> 1) cases cannot jump branches
    let lim = 0.25 / w.k
    let da = ( j22 * fx - j12 * fy) / det
    let db = (-j21 * fx + j11 * fy) / det
    let sc = min(1.0, lim / max(1e-300, max(abs(da), abs(db))))
    a -= sc * da
    b = min(0.0, b - sc * db)   # labels stay in the fluid (b <= 0)
  (a, b, iters)

proc etaAt*(w: Gerstner; x, t: float): float =
  ## surface height at Eulerian x: solve x = a - rs sin(k a - omega t) (monotone for k rs < 1)
  var a = x
  for it in 0 ..< 60:
    let th = w.k * a - w.omega * t
    let f = a - w.rs * sin(th) - x
    let df = 1 - w.k * w.rs * cos(th)
    let da = f / df
    a -= max(-0.25 / w.k, min(0.25 / w.k, da))
    if abs(da) < 1e-14 * (1 + abs(x)): break
  w.pos(a, 0, t)[1]

when isMainModule:
  let L = 100.0
  for steep in [0.05, 0.10, 0.142, 0.95 / PI]:   # H/L; last is k rs = 0.95
    let w = initGerstner(steep * L, L, 0.0)
    # 1. dynamic BC: on b = 0, (accel + g yhat) must be normal to the surface curve x_a, y_a
    var dyn, jac, drift, mean = 0.0
    for i in 0 ..< 400:
      let a = L * float(i) / 400
      let t = 1.234
      let th = w.k * a - w.omega * t
      let r = w.rs
      let xa = 1 - w.k * r * cos(th)
      let ya = -w.k * r * sin(th)
      let (_, _, ax, ay) = w.velAcc(a, 0, t)
      dyn = max(dyn, abs((ax * xa + (ay + w.g) * ya)) / (w.g * sqrt(xa*xa + ya*ya)))
      # Jacobian d(x,y)/d(a,b) = 1 - (k r(b))^2 at b = -3 m, at two times
      let rb = w.rs * exp(w.k * -3.0)
      jac = max(jac, abs((1 - w.k*rb*cos(th)) * (1 + w.k*rb*cos(th)) - (w.k*rb*sin(th))^2 - (1 - (w.k*rb)^2)))
    # 2. orbit closure after 100 periods
    let T = 2 * PI / w.omega
    let (x0, y0) = w.pos(7.0, -2.0, 0.0)
    let (x1, y1) = w.pos(7.0, -2.0, 100 * T)
    drift = abs(x1 - x0) + abs(y1 - y0)
    # 3. mean surface level over one wavelength (Eulerian average)
    let n = 2000
    for i in 0 ..< n: mean += w.etaAt(L * (float(i) + 0.5) / float(n), 0.3)
    mean /= float(n)
    # 4. inversion round trip incl. near-surface points
    var inv, maxIt = 0.0
    for i in 0 ..< 50:
      let a = L * float(i) / 50
      for b in [-0.001, -0.5, -5.0, -40.0]:
        let (x, y) = w.pos(a, b, 2.0)
        let (aa, bb, it) = w.invert(x, y, 2.0)
        inv = max(inv, abs(aa - a) + abs(bb - b))
        maxIt = max(maxIt, float(it))
    echo "H/L=", formatFloat(steep, ffDecimal, 4), " krs=", formatFloat(w.k*w.rs, ffDecimal, 3),
      " dynBC=", formatFloat(dyn, ffScientific, 2), " jac=", formatFloat(jac, ffScientific, 2),
      " orbit100T=", formatFloat(drift, ffScientific, 2), " meanEta=", formatFloat(mean, ffScientific, 2),
      " invErr=", formatFloat(inv, ffScientific, 2), " invIters<=", int(maxIt)
