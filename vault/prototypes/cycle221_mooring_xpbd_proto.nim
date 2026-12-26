## Cycle 221 (Slot 1) scratch prototype: tension-only XPBD mooring line vs analytical elastic catenary.
## Standalone (no engine imports). Run from /workspace/nim-physics-scratch/cycle221.

import std/[math, strformat]

type
  V3 = object
    x, y, z: float64

func v3(x, y, z: float64): V3 = V3(x: x, y: y, z: z)
func `+`(a, b: V3): V3 = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`(a, b: V3): V3 = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`(a: V3, s: float64): V3 = v3(a.x * s, a.y * s, a.z * s)
func dot(a, b: V3): float64 = a.x * b.x + a.y * b.y + a.z * b.z
func norm(a: V3): float64 = sqrt(dot(a, a))

# ---------------- Analytical elastic catenary (MAP++ form, unstretched arc s) ----------------
func catX(H, Va, w, EA, s: float64): float64 =
  H / w * (arcsinh((Va + w * s) / H) - arcsinh(Va / H)) + H * s / EA

func catZ(H, Va, w, EA, s: float64): float64 =
  H / w * (sqrt(1.0 + pow((Va + w * s) / H, 2.0)) - sqrt(1.0 + pow(Va / H, 2.0))) +
    (Va * s + w * s * s / 2.0) / EA

proc solveFreeHanging(w, EA, L, spanX, spanZ: float64): tuple[H, Va: float64, ok: bool] =
  ## 2x2 Newton with backtracking line search on (H, Va): catX(L) = spanX, catZ(L) = spanZ.
  # Inextensible initial guess from the chord.
  let chord = sqrt(spanX * spanX + spanZ * spanZ)
  var H = max(1e-3 * w * L, w * spanX * spanX / max(1e-9, 8.0 * max(1e-6, L - chord)) * 0.5)
  var Va = 0.5 * w * (spanZ - L)
  proc resid(H, Va: float64): float64 =
    let fx = catX(H, Va, w, EA, L) - spanX
    let fz = catZ(H, Va, w, EA, L) - spanZ
    fx * fx + fz * fz
  for it in 0 ..< 200:
    let fx = catX(H, Va, w, EA, L) - spanX
    let fz = catZ(H, Va, w, EA, L) - spanZ
    if abs(fx) < 1e-12 * L and abs(fz) < 1e-12 * L:
      return (H, Va, true)
    let e = 1e-7
    let j11 = (catX(H * (1 + e), Va, w, EA, L) - catX(H * (1 - e), Va, w, EA, L)) / (2 * e * H)
    let j21 = (catZ(H * (1 + e), Va, w, EA, L) - catZ(H * (1 - e), Va, w, EA, L)) / (2 * e * H)
    let dv = max(1.0, abs(Va)) * e
    let j12 = (catX(H, Va + dv, w, EA, L) - catX(H, Va - dv, w, EA, L)) / (2 * dv)
    let j22 = (catZ(H, Va + dv, w, EA, L) - catZ(H, Va - dv, w, EA, L)) / (2 * dv)
    let det = j11 * j22 - j12 * j21
    if abs(det) < 1e-300: break
    let stepH = -(j22 * fx - j12 * fz) / det
    let stepV = -(-j21 * fx + j11 * fz) / det
    let r0 = fx * fx + fz * fz
    var a = 1.0
    for ls in 0 ..< 60:
      let Hn = H + a * stepH
      if Hn > 0.0 and resid(Hn, Va + a * stepV) <= (1.0 - 1e-4 * a) * r0:
        break
      a *= 0.5
    H += a * stepH
    Va += a * stepV
  (H, Va, false)

# ---------------- Lumped-mass tension-only XPBD line ----------------
type
  Line = object
    n: int                 # segments; n+1 nodes
    l0: float64            # unstretched segment length
    pos, prev, vel: seq[V3]
    invM: seq[float64]
    lam: seq[float64]
    alpha: float64         # compliance = l0 / EA
    beta: float64          # damping stiffness (N s / m) = BA / l0
    fixedA, fixedB: bool
    seabedY: float64
    useSeabed: bool
    mu: float64
    radius: float64
    minLambda: float64     # most negative lambda seen (compression check)
    negTensionCount: int

proc solveSegment(ln: var Line, e: int, h: float64) =
  let a = e
  let b = e + 1
  let d = ln.pos[b] - ln.pos[a]
  let len = norm(d)
  if len < 1e-15: return
  let n = d * (1.0 / len)
  let C = len - ln.l0
  let wa = ln.invM[a]
  let wb = ln.invM[b]
  let at = ln.alpha / (h * h)
  if C <= 0.0 and ln.lam[e] == 0.0:
    return   # slack and inactive: tension-only
  var dl: float64
  if ln.beta > 0.0:
    let gamma = at * (ln.beta * h * h) / h
    let dCa = dot(n * -1.0, ln.pos[a] - ln.prev[a])
    let dCb = dot(n, ln.pos[b] - ln.prev[b])
    dl = (-C - at * ln.lam[e] - gamma * (dCa + dCb)) / ((1.0 + gamma) * (wa + wb) + at)
  else:
    dl = (-C - at * ln.lam[e]) / (wa + wb + at)
  # tension-only: accumulated multiplier cannot become negative (compression)
  let newLam = min(0.0, ln.lam[e] + dl)  # lambda <= 0 is tension
  dl = newLam - ln.lam[e]
  ln.lam[e] = newLam
  ln.pos[a] = ln.pos[a] - n * (wa * dl)
  ln.pos[b] = ln.pos[b] + n * (wb * dl)

proc solveSeabed(ln: var Line, k: int) =
  if not ln.useSeabed: return
  let floor = ln.seabedY + ln.radius
  if ln.pos[k].y < floor:
    let pen = floor - ln.pos[k].y
    ln.pos[k].y = floor
    # positional Coulomb friction on tangential displacement within the substep
    if ln.mu > 0.0:
      let tx = ln.pos[k].x - ln.prev[k].x
      let tz = ln.pos[k].z - ln.prev[k].z
      let tl = sqrt(tx * tx + tz * tz)
      let maxT = ln.mu * pen
      if tl > 1e-15:
        let scale = if tl <= maxT: 0.0 else: (tl - maxT) / tl
        ln.pos[k].x = ln.prev[k].x + tx * scale
        ln.pos[k].z = ln.prev[k].z + tz * scale

proc stepLine(ln: var Line, h: float64, iters: int, accel: V3, velDamp: float64) =
  for k in 0 .. ln.n:
    ln.prev[k] = ln.pos[k]
    if ln.invM[k] > 0.0:
      ln.vel[k] = ln.vel[k] + accel * h
      ln.pos[k] = ln.pos[k] + ln.vel[k] * h
  for e in 0 ..< ln.n: ln.lam[e] = 0.0
  for it in 0 ..< iters:
    var e = 0
    while e < ln.n:
      solveSegment(ln, e, h)
      e += 2
    e = 1
    while e < ln.n:
      solveSegment(ln, e, h)
      e += 2
    for k in 0 .. ln.n:
      if ln.invM[k] > 0.0: solveSeabed(ln, k)
  for e in 0 ..< ln.n:
    if ln.lam[e] > ln.minLambda: ln.minLambda = ln.lam[e]  # most positive (compressive) lambda
    if ln.lam[e] > 0.0: inc ln.negTensionCount
  for k in 0 .. ln.n:
    if ln.invM[k] > 0.0:
      ln.vel[k] = (ln.pos[k] - ln.prev[k]) * ((1.0 - velDamp) / h)

proc makeLine(n: int, L, EA, mPerLen, beta: float64, a, b: V3): Line =
  result.n = n
  result.l0 = L / float64(n)
  result.alpha = result.l0 / EA
  result.beta = beta
  let mNode = mPerLen * result.l0
  for k in 0 .. n:
    let t = float64(k) / float64(n)
    result.pos.add(a + (b - a) * t)
    result.prev.add(a + (b - a) * t)
    result.vel.add(v3(0, 0, 0))
    var m = mNode
    if k == 0 or k == n: m = 0.5 * mNode
    result.invM.add(1.0 / m)
  result.invM[0] = 0.0
  result.invM[n] = 0.0
  for e in 0 ..< n: result.lam.add(0.0)

proc maxSpeed(ln: Line): float64 =
  for v in ln.vel: result = max(result, norm(v))

proc tension(ln: Line, e: int, h: float64): float64 = -ln.lam[e] / (h * h)

# ---------------- Experiments ----------------
proc catenaryTest(n, substeps, iters: int, EA: float64, zeta: float64, label: string, vd: float64 = 0.0, dur: float64 = 120.0) =
  # Suspended line between (-60, 0, 0) and (60, 15, 0), L = 150 m, w = 500 N/m submerged.
  let w = 500.0
  let g = 9.81
  let mPerLen = w / g
  let L = 150.0
  let A = v3(-60, 0, 0)
  let B = v3(60, 15, 0)
  let sol = solveFreeHanging(w, EA, L, B.x - A.x, B.y - A.y)
  let l0 = L / float64(n)
  let beta = if zeta > 0: zeta * sqrt(EA * mPerLen) else: 0.0   # BA / l0 = zeta sqrt(EA w_mass)
  var ln = makeLine(n, L, EA, mPerLen, beta, A, B)
  let dt = 1.0 / 60.0
  let h = dt / float64(substeps)
  var steps = 0
  var t = 0.0
  while t < dur:
    for s in 0 ..< substeps:
      stepLine(ln, h, iters, v3(0, -g, 0), vd)
    t += dt
    inc steps
  # compare with analytical shape: node k is at unstretched arc s = k*l0
  var sumSq = 0.0
  var maxErr = 0.0
  var sag = 0.0
  for k in 0 .. n:
    let s = float64(k) * l0
    let xa = A.x + catX(sol.H, sol.Va, w, EA, s)
    let ya = A.y + catZ(sol.H, sol.Va, w, EA, s)
    let e = sqrt(pow(ln.pos[k].x - xa, 2.0) + pow(ln.pos[k].y - ya, 2.0))
    sumSq += e * e
    maxErr = max(maxErr, e)
    sag = max(sag, max(A.y, B.y) - ya)
  let rms = sqrt(sumSq / float64(n + 1))
  # lowest point of the analytical curve is where Va + w s = 0
  let endTensionB = sqrt(sol.H * sol.H + pow(sol.Va + w * L, 2.0))
  let simTenB = tension(ln, n - 1, h)
  echo &"{label} N={n} sub={substeps} it={iters} EA={EA:.3g} zeta={zeta} vd={vd}: solverOK={sol.ok} H={sol.H:.3f} Va={sol.Va:.3f} | rmsErr={rms:.5f} m maxErr={maxErr:.5f} m (sag {sag:.3f} m) | T_B analytical={endTensionB:.2f} sim(last seg)={simTenB:.2f} | vmax={maxSpeed(ln):.3e} minLambda={ln.minLambda:.3e}"

proc verticalStretchTest(n, substeps, iters: int, EA: float64) =
  # Vertical hanging line, top fixed: stretched length = L + w L^2 / (2 EA); top tension = w L.
  let w = 500.0
  let g = 9.81
  let L = 50.0
  let A = v3(0, 0, 0)
  let B = v3(0, -L, 0)
  var ln = makeLine(n, L, EA, w / g, 0.0, A, B)
  ln.invM[n] = 2.0 * float64(n) / ((w / g) * L)
  let h = (1.0 / 60.0) / float64(substeps)
  var t = 0.0
  while t < 60.0:
    for s in 0 ..< substeps:
      stepLine(ln, h, iters, v3(0, -g, 0), 0.02)
    t += 1.0 / 60.0
  let expect = L + w * L * L / (2.0 * EA)
  let got = -ln.pos[n].y
  let topT = tension(ln, 0, h)
  echo &"vertical N={n} sub={substeps} it={iters} EA={EA:.3g}: length sim={got:.6f} analytical={expect:.6f} relErr={(got - expect) / (expect - L):.3e} (of stretch) | top tension sim={topT:.3f} wL={w * L:.3f}"

proc slackTest(n, substeps, iters: int) =
  # Line longer than span, both ends fixed: must go slack, no compression.
  let w = 500.0
  let g = 9.81
  let L = 40.0
  var ln = makeLine(n, L, 1.0e7, w / g, 0.0, v3(0, 0, 0), v3(10, 0, 0))
  let h = (1.0 / 60.0) / float64(substeps)
  var t = 0.0
  var maxTen = 0.0
  while t < 60.0:
    for s in 0 ..< substeps:
      stepLine(ln, h, iters, v3(0, -g, 0), 0.05)
      for e in 0 ..< ln.n: maxTen = max(maxTen, tension(ln, e, h))
    t += 1.0 / 60.0
  var lowest = 0.0
  for p in ln.pos: lowest = min(lowest, p.y)
  echo &"slack N={n} sub={substeps}: lowest y={lowest:.4f} (expect ~ -sqrt((L/2)^2-(span/2)^2) for inextensible ~ {-sqrt(400.0 - 25.0):.4f}) | negative-lambda count={ln.negTensionCount} | end segment tension={tension(ln, 0, h):.3f}"

proc seabedTest(n: int, mu: float64) =
  # Anchor end on seabed, far end pulled horizontally by moving the end node kinematically.
  let w = 500.0
  let g = 9.81
  let L = 100.0
  var ln = makeLine(n, L, 1.0e8, w / g, 0.0, v3(0, -20, 0), v3(80, 0, 0))
  ln.useSeabed = true
  ln.seabedY = -20.0
  ln.radius = 0.05
  ln.mu = mu
  let h = 1.0 / 240.0
  var t = 0.0
  while t < 90.0:
    for k in 0 .. ln.n:
      discard
    stepLine(ln, h, 16, v3(0, -g, 0), 0.05)
    t += h
  var laid = 0
  var minY = 1e9
  for k in 0 .. ln.n:
    if ln.pos[k].y <= ln.seabedY + ln.radius + 1e-6: inc laid
    minY = min(minY, ln.pos[k].y)
  # touchdown estimate: first node above seabed
  var tdp = -1
  for k in 0 .. ln.n:
    if ln.pos[k].y > ln.seabedY + ln.radius + 1e-4:
      tdp = k
      break
  echo &"seabed mu={mu}: nodes on seabed={laid}/{n+1} minY={minY:.5f} floor={ln.seabedY + ln.radius:.5f} first suspended node={tdp} x_tdp={(if tdp >= 0: ln.pos[tdp].x else: NaN):.3f} | fairlead-end segment tension={tension(ln, n - 1, h):.2f}"

proc substepStability(EA: float64, zeta: float64) =
  for sub in [1, 2, 4, 8]:
    catenaryTest(32, sub, 8, EA, zeta, "stab")

when isMainModule:
  echo "== analytical free-hanging solve =="
  let s = solveFreeHanging(500.0, 1.0e8, 150.0, 120.0, 15.0)
  echo &"H={s.H:.6f} Va={s.Va:.6f} ok={s.ok}  check x(L)={catX(s.H, s.Va, 500.0, 1.0e8, 150.0):.9f} z(L)={catZ(s.H, s.Va, 500.0, 1.0e8, 150.0):.9f}"
  echo "== suspended catenary, convergence in N =="
  for n in [8, 16, 32, 64, 128]:
    catenaryTest(n, 4, 4 * n, 1.0e8, 0.0, "conv")
  echo "== substep invariance =="
  substepStability(1.0e8, 0.0)
  echo "== stiff line, few iterations =="
  for it in [4, 16, 64]:
    catenaryTest(32, 4, it, 1.0e10, 0.0, "iters")
  echo "== vertical stretch =="
  for sub in [1, 4]:
    verticalStretchTest(20, sub, 80, 1.0e6)
  echo "== slack =="
  slackTest(16, 4, 32)
  echo "== seabed =="
  seabedTest(40, 0.0)
  seabedTest(40, 0.5)

  echo "== damped settling, convergence in N =="
  for n in [8, 16, 32, 64, 128]:
    catenaryTest(n, 4, 4 * n, 1.0e8, 0.0, "dconv", 0.01, 240.0)
  echo "== damped settling, substeps =="
  for sub in [1, 2, 4, 8, 16]:
    catenaryTest(32, sub, 64, 1.0e8, 0.0, "dstab", 0.01, 240.0)
  echo "== damped settling, XPBD segment damping zeta =="
  for z in [0.1, 1.0]:
    catenaryTest(32, 4, 64, 1.0e8, z, "dzeta", 0.0, 240.0)
