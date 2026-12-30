## Cycle 294 spec-freeze probe: reduced 1D checks of the frozen muscle,
## winch and frequency rules, plus closed-form Atwood cylinder geometry.
## Standalone; does not modify the engine.
import std/[math, strformat]

proc curve[T](v, vmax, ecc: T): tuple[f, slope: T] =
  if v <= -vmax: return (T(0), T(0))
  if v <= T(0):
    let s = -v
    let den = vmax + s / T(0.25)
    let f = (vmax - s) / den
    return (f, vmax * T(5) / (den * den))
  let q = vmax / T(4)
  (T(1) + (ecc - T(1)) * v / (v + q), (ecc - T(1)) * q / ((v + q) * (v + q)))

proc muscle[T](warm, relax: bool): tuple[finalSpeed, maxSpeed, jump: float] =
  let h = T(1) / T(240)
  let w = T(10) # 0.1 kg
  let vmax = T(2)
  var v, lam = T(0)
  var prevLam = T(0)
  for s in 0 ..< 40:
    let c = curve(v, vmax, T(1.4))
    let base = T(500) * (c.f - c.slope * v)
    let d = h * T(500) * c.slope
    if warm:
      v -= w * lam
    else:
      lam = T(0)
    let passes = if relax: 3 else: 2
    for it in 0 ..< passes:
      let u = v + w * lam
      var nl = max(T(0), (h * base + d * u) / (T(1) + d * w))
      nl = min(nl, h * T(500) * T(1.4))
      nl = min(nl, max(T(0), (u + vmax) / w))
      v -= w * (nl - lam)
      lam = nl
    result.maxSpeed = max(result.maxSpeed, float(-v))
    result.jump = max(result.jump, float(abs(lam - prevLam)))
    prevLam = lam
  result.finalSpeed = float(-v)

proc hardWinch[T](feedForward: bool): tuple[violation, speed: float] =
  ## 2 kg load hanging under gravity; reel in a hard tendon at 0.5 m/s for 1 s,
  ## then hold for 1 s. x is downward displacement; limit length decreases.
  let h = T(1) / T(240)
  var x = T(1)
  var v = T(0)
  var limit = T(1)
  var lam = T(0)
  for s in 0 ..< 480:
    let old = limit
    if s < 240: limit -= T(0.5) * h
    let rate = if feedForward: (limit - old) / h else: T(0)
    v += T(9.81) * h
    v -= lam / T(2)
    for it in 0 ..< 2:
      let cNew = x - limit
      let cOld = x - (if feedForward: old else: limit)
      var bias = T(0)
      if cNew < T(0): bias = cNew / h
      elif cOld <= T(0): bias = cNew / h
      else:
        bias = max(T(0), min(T(0.2) * cOld / h, T(4)) - rate)
      let nl = max(T(0), lam + (v + bias) * T(2))
      v -= (nl - lam) / T(2)
      lam = nl
    x += h * v
    let cEnd = x - limit
    let target = rate - min(cEnd, T(0)) / h
    let nr = max(T(0), lam + (v - target) * T(2))
    v -= (nr - lam) / T(2)
    lam = nr
    if s < 240:
      result.violation = max(result.violation, float(x - limit))
    if s == 239: result.speed = float(v)

proc frequency[T](substeps: int): float =
  let h = T(1) / T(60) / T(substeps)
  let m = T(2)
  let k = T(200)
  let x0eq = m * T(9.81) / k
  var x = x0eq + T(0.01)
  var v, lam = T(0)
  var prev = x - x0eq
  var crossings: seq[float]
  let n = 60 * substeps * 2
  for s in 0 ..< n:
    v += T(9.81) * h
    v -= lam / m
    for it in 0 ..< 3:
      let d = h * h * k
      let nl = max(T(0), (h * k * x + d * (v + lam / m)) / (T(1) + d / m))
      v -= (nl - lam) / m
      lam = nl
    x += h * v
    let y = x - x0eq
    if prev > T(0) and y <= T(0):
      let t = (float(s) + float(prev / (prev - y))) * float(h)
      crossings.add(t)
    prev = y
  float(crossings.len - 1) / (crossings[^1] - crossings[0])

proc atwood() =
  # Cylinder radius 0.5, axis z. Left and right masses hang at x = -0.5, +0.5.
  # Upper route over the top, side site (0, 1, 0).
  let r = 0.5
  let y = 2.0
  let a = [-r, -y]
  let b = [r, -y]
  let ra = hypot(a[0], a[1])
  let ph = arccos((a[0]*b[0] + a[1]*b[1]) / (ra*ra))
  let beta = arccos(r / ra)
  let shortArc = ph - 2*beta
  let longArc = 2*PI - ph - 2*beta
  let t = sqrt(ra*ra-r*r)
  echo &"Atwood cylinder: short arc={shortArc:.9f}, long arc={longArc:.9f}, upper length={2*t+r*longArc:.9f}, expected={2*y+PI*r:.9f}"

proc run[T]() =
  echo "=== ", $T, " ==="
  for warm in [false, true]:
    for relax in [false, true]:
      let m = muscle[T](warm, relax)
      echo &"muscle warm={warm} relax={relax}: final={m.finalSpeed:.6f} max={m.maxSpeed:.6f}"
  for ff in [false, true]:
    let q = hardWinch[T](ff)
    echo &"hard winch feedForward={ff}: maxViolation={q.violation:.6f} speedAtEndOfReel={q.speed:.6f}"
  let exact = sqrt(200.0 / 2.0) / (2*PI)
  for ss in [4, 8, 16]:
    let f = frequency[T](ss)
    echo &"frequency substeps={ss}: {f:.6f} Hz relative error={abs(f-exact)/exact*100:.4f}%"

run[float64]()
run[float32]()
atwood()
