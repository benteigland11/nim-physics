## Cycle 222 (Slot 2) scratch prototype: Slice 56 spec-freeze probes.
## Standalone (no engine imports). Generic over T = float32 / float64.
## Covers: f32 vs f64 catenary accuracy, iteration budget vs N/EA, submerged weight & partial
## submergence, Morison node drag in steady current, added-mass isotropic vs anisotropic,
## seabed friction axial/transverse split under a horizontal pull, clump weight.

import std/[math, strformat]

type
  V3[T] = object
    x, y, z: T

func v3[T](x, y, z: T): V3[T] = V3[T](x: x, y: y, z: z)
func addv[T](a, b: V3[T]): V3[T] = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func subv[T](a, b: V3[T]): V3[T] = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func mulv[T](a: V3[T], s: T): V3[T] = v3(a.x * s, a.y * s, a.z * s)
func dot[T](a, b: V3[T]): T = a.x * b.x + a.y * b.y + a.z * b.z
func norm[T](a: V3[T]): T = sqrt(dot(a, a))

func catX[T](H, Va, w, EA, s: T): T =
  H / w * (arcsinh((Va + w * s) / H) - arcsinh(Va / H)) + H * s / EA
func catZ[T](H, Va, w, EA, s: T): T =
  H / w * (sqrt(T(1) + ((Va + w * s) / H)^2) - sqrt(T(1) + (Va / H)^2)) + (Va * s + w * s * s / T(2)) / EA

proc solveFreeHanging[T](w, EA, L, spanX, spanZ: T): tuple[H, Va: T, ok: bool] =
  let chord = sqrt(spanX * spanX + spanZ * spanZ)
  var H = max(T(1e-3) * w * L, w * spanX * spanX / max(T(1e-9), T(8) * max(T(1e-6), L - chord)) * T(0.5))
  var Va = T(0.5) * w * (spanZ - L)
  proc resid(H, Va: T): T =
    let fx = catX(H, Va, w, EA, L) - spanX
    let fz = catZ(H, Va, w, EA, L) - spanZ
    fx * fx + fz * fz
  let tol: T = when T is float32: T(2e-6) else: T(1e-12)
  for it in 0 ..< 300:
    let fx = catX(H, Va, w, EA, L) - spanX
    let fz = catZ(H, Va, w, EA, L) - spanZ
    if abs(fx) < tol * L and abs(fz) < tol * L:
      return (H, Va, true)
    let e: T = when T is float32: T(1e-3) else: T(1e-7)
    let j11 = (catX(H * (T(1) + e), Va, w, EA, L) - catX(H * (T(1) - e), Va, w, EA, L)) / (T(2) * e * H)
    let j21 = (catZ(H * (T(1) + e), Va, w, EA, L) - catZ(H * (T(1) - e), Va, w, EA, L)) / (T(2) * e * H)
    let dv = max(T(1), abs(Va)) * e
    let j12 = (catX(H, Va + dv, w, EA, L) - catX(H, Va - dv, w, EA, L)) / (T(2) * dv)
    let j22 = (catZ(H, Va + dv, w, EA, L) - catZ(H, Va - dv, w, EA, L)) / (T(2) * dv)
    let det = j11 * j22 - j12 * j21
    if abs(det) < T(1e-30): break
    let stepH = -(j22 * fx - j12 * fz) / det
    let stepV = -(-j21 * fx + j11 * fz) / det
    let r0 = fx * fx + fz * fz
    var a = T(1)
    for ls in 0 ..< 60:
      let Hn = H + a * stepH
      if Hn > T(0) and resid(Hn, Va + a * stepV) <= (T(1) - T(1e-4) * a) * r0:
        break
      a *= T(0.5)
    H += a * stepH
    Va += a * stepV
  (H, Va, false)

type
  Line[T] = object
    n: int
    l0: T
    pos, prev, vel, force: seq[V3[T]]
    mNode: seq[T]
    invM: seq[T]
    lam: seq[T]
    alpha, beta: T
    seabedY, muAx, muTr, radius: T
    useSeabed: bool
    rho, diam, cdn, cdt, can, cat: T
    waterY: T
    current: V3[T]
    useHydro: bool
    aniso: bool
    massExtra: seq[T]
    volExtra: seq[T]
    compressive: int

func attrLen[T](ln: Line[T], k: int): T =
  if k == 0 or k == ln.n: T(0.5) * ln.l0 else: ln.l0

func nodeTangent[T](ln: Line[T], k: int): V3[T] =
  var t: V3[T]
  if k == 0: t = subv(ln.pos[1], ln.pos[0])
  elif k == ln.n: t = subv(ln.pos[ln.n], ln.pos[ln.n-1])
  else:
    let a = subv(ln.pos[k], ln.pos[k-1]); let b = subv(ln.pos[k+1], ln.pos[k])
    let na = norm(a); let nb = norm(b)
    t = addv((if na > T(0): mulv(a, T(1)/na) else: a), (if nb > T(0): mulv(b, T(1)/nb) else: b))
  let nt = norm(t)
  if nt > T(0): mulv(t, T(1)/nt) else: v3(T(0), T(1), T(0))

func submergedFrac[T](ln: Line[T], k: int): T =
  let d = ln.waterY - ln.pos[k].y
  let r = max(ln.radius, T(1e-6))
  clamp(T(0.5) + d / (T(2) * r), T(0), T(1))

func effMass[T](ln: Line[T], k: int): tuple[mPar, mPerp: T] =
  let lk = attrLen(ln, k)
  let Vk = T(PI) * ln.diam * ln.diam / T(4) * lk + ln.volExtra[k]
  let s = if ln.useHydro: ln.submergedFrac(k) else: T(0)
  let m = ln.mNode[k] + ln.massExtra[k]
  if ln.aniso:
    (m + ln.rho * Vk * ln.cat * s, m + ln.rho * Vk * ln.can * s)
  else:
    let mi = m + ln.rho * Vk * ln.can * s
    (mi, mi)

func invMassDir[T](ln: Line[T], k: int, dir: V3[T]): T =
  if ln.invM[k] == T(0): return T(0)
  let (mPar, mPerp) = ln.effMass(k)
  if mPar == mPerp: return T(1) / mPerp
  let q = ln.nodeTangent(k)
  let c = dot(dir, q)
  (T(1) - c*c) / mPerp + c*c / mPar

func applyInvMass[T](ln: Line[T], k: int, f: V3[T]): V3[T] =
  if ln.invM[k] == T(0): return v3(T(0), T(0), T(0))
  let (mPar, mPerp) = ln.effMass(k)
  if mPar == mPerp: return mulv(f, T(1) / mPerp)
  let q = ln.nodeTangent(k)
  let fq = mulv(q, dot(f, q))
  addv(mulv(fq, T(1)/mPar), mulv(subv(f, fq), T(1)/mPerp))

proc solveSegment[T](ln: var Line[T], e: int, h: T) =
  let a = e
  let b = e + 1
  let d = subv(ln.pos[b], ln.pos[a])
  let len = norm(d)
  if len < T(1e-15): return
  let n = mulv(d, T(1) / len)
  let C = len - ln.l0
  let wa = ln.invMassDir(a, n)
  let wb = ln.invMassDir(b, n)
  let at = ln.alpha / (h * h)
  if C <= T(0) and ln.lam[e] == T(0): return
  var dl: T
  if ln.beta > T(0):
    let gamma = at * (ln.beta * h * h) / h
    let dCa = dot(mulv(n, T(-1)), subv(ln.pos[a], ln.prev[a]))
    let dCb = dot(n, subv(ln.pos[b], ln.prev[b]))
    dl = (-C - at * ln.lam[e] - gamma * (dCa + dCb)) / ((T(1) + gamma) * (wa + wb) + at)
  else:
    dl = (-C - at * ln.lam[e]) / (wa + wb + at)
  let newLam = min(T(0), ln.lam[e] + dl)
  dl = newLam - ln.lam[e]
  ln.lam[e] = newLam
  ln.pos[a] = subv(ln.pos[a], ln.applyInvMass(a, mulv(n, dl)))
  ln.pos[b] = addv(ln.pos[b], ln.applyInvMass(b, mulv(n, dl)))

proc solveSeabed[T](ln: var Line[T], k: int) =
  if not ln.useSeabed: return
  let floor = ln.seabedY + ln.radius
  if ln.pos[k].y < floor:
    let pen = floor - ln.pos[k].y
    ln.pos[k].y = floor
    let tx = ln.pos[k].x - ln.prev[k].x
    let tz = ln.pos[k].z - ln.prev[k].z
    var q = ln.nodeTangent(k)
    q.y = T(0)
    let nq = norm(q)
    if nq > T(1e-12) and (ln.muAx != ln.muTr):
      q = mulv(q, T(1)/nq)
      let dax = tx * q.x + tz * q.z
      let trx = tx - dax * q.x
      let trz = tz - dax * q.z
      let lax = abs(dax); let ltr = sqrt(trx*trx + trz*trz)
      let sax = if lax <= ln.muAx * pen: T(0) else: (lax - ln.muAx * pen) / lax
      let str = if ltr <= ln.muTr * pen: T(0) else: (ltr - ln.muTr * pen) / ltr
      ln.pos[k].x = ln.prev[k].x + dax * sax * q.x + trx * str
      ln.pos[k].z = ln.prev[k].z + dax * sax * q.z + trz * str
    else:
      let tl = sqrt(tx * tx + tz * tz)
      let maxT = ln.muAx * pen
      if tl > T(1e-15):
        let scale = if tl <= maxT: T(0) else: (tl - maxT) / tl
        ln.pos[k].x = ln.prev[k].x + tx * scale
        ln.pos[k].z = ln.prev[k].z + tz * scale

func hydroForces[T](ln: Line[T], k: int): V3[T] =
  let lk = attrLen(ln, k)
  let Vk = T(PI) * ln.diam * ln.diam / T(4) * lk + ln.volExtra[k]
  let s = ln.submergedFrac(k)
  let g = T(9.81)
  var f = v3(T(0), -(ln.mNode[k] + ln.massExtra[k]) * g, T(0))
  f.y += ln.rho * Vk * s * g
  let q = ln.nodeTangent(k)
  let vr = subv(ln.current, ln.vel[k])
  let vrq = mulv(q, dot(vr, q))
  let vrn = subv(vr, vrq)
  let fd = addv(mulv(vrn, T(0.5) * ln.rho * ln.diam * lk * ln.cdn * norm(vrn) * s),
           mulv(vrq, T(0.5) * ln.rho * T(PI) * ln.diam * lk * ln.cdt * norm(vrq) * s))
  addv(f, fd)

proc stepLine[T](ln: var Line[T], h: T, iters: int, accel: V3[T], velDamp: T) =
  for k in 0 .. ln.n:
    ln.prev[k] = ln.pos[k]
    if ln.invM[k] > T(0):
      var a: V3[T]
      if ln.useHydro:
        a = ln.applyInvMass(k, addv(ln.hydroForces(k), ln.force[k]))
      else:
        a = addv(accel, ln.applyInvMass(k, ln.force[k]))
      ln.vel[k] = addv(ln.vel[k], mulv(a, h))
      ln.pos[k] = addv(ln.pos[k], mulv(ln.vel[k], h))
  for e in 0 ..< ln.n: ln.lam[e] = T(0)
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
      if ln.invM[k] > T(0): solveSeabed(ln, k)
  for e in 0 ..< ln.n:
    if ln.lam[e] > T(0): inc ln.compressive
  for k in 0 .. ln.n:
    if ln.invM[k] > T(0):
      ln.vel[k] = mulv(subv(ln.pos[k], ln.prev[k]), (T(1) - velDamp) / h)

proc makeLine[T](n: int, L, EA, mPerLen: T, a, b: V3[T]): Line[T] =
  result.n = n
  result.l0 = L / T(n)
  result.alpha = result.l0 / EA
  result.beta = T(0)
  result.aniso = true
  result.waterY = T(1e9)
  let mN = mPerLen * result.l0
  for k in 0 .. n:
    let t = T(k) / T(n)
    result.pos.add(addv(a, mulv(subv(b, a), t)))
    result.prev.add(addv(a, mulv(subv(b, a), t)))
    result.vel.add(v3(T(0), T(0), T(0)))
    result.force.add(v3(T(0), T(0), T(0)))
    result.mNode.add(if k == 0 or k == n: T(0.5) * mN else: mN)
    result.invM.add(T(1) / mN)
    result.volExtra.add(T(0)); result.massExtra.add(T(0))
  result.invM[0] = T(0); result.invM[n] = T(0)
  for e in 0 ..< n: result.lam.add(T(0))

proc maxSpeed[T](ln: Line[T]): T =
  for v in ln.vel: result = max(result, norm(v))

proc suspended[T](n, iters: int, EA: T, substeps = 4, dur = T(120)): tuple[rms, sag, tenRel, vmax: T, ok: bool] =
  let w = T(500); let g = T(9.81); let L = T(150)
  let A = v3(T(-60), T(0), T(0)); let B = v3(T(60), T(15), T(0))
  let sol = solveFreeHanging(w, EA, L, B.x - A.x, B.y - A.y)
  var ln = makeLine[T](n, L, EA, w / g, A, B)
  let dt = T(1.0/60.0); let h = dt / T(substeps)
  var t = T(0)
  while t < dur:
    for s in 0 ..< substeps: stepLine(ln, h, iters, v3(T(0), -g, T(0)), T(0.01))
    t += dt
  var sumSq = T(0); var lowest = T(0)
  let l0 = L / T(n)
  for k in 0 .. n:
    let s = T(k) * l0
    let xa = A.x + catX(sol.H, sol.Va, w, EA, s)
    let ya = A.y + catZ(sol.H, sol.Va, w, EA, s)
    sumSq += (ln.pos[k].x - xa)^2 + (ln.pos[k].y - ya)^2
    lowest = min(lowest, ya)
  let sag = max(A.y, B.y) - lowest
  let smid = L - T(0.5) * l0
  let tAn = sqrt(sol.H^2 + (sol.Va + w * smid)^2)
  let tSim = -ln.lam[n-1] / (h*h)
  (sqrt(sumSq / T(n+1)), sag, (tSim - tAn)/tAn, maxSpeed(ln), sol.ok)

proc part1[T](label: string) =
  echo "== 1. suspended catenary ", label, " (iters = 4N, 4 substeps)"
  for n in [8, 16, 32, 64, 128]:
    let r = suspended[T](n, 4*n, T(1e8))
    echo &"  N={n}: solverOK={r.ok} rms={r.rms:.6f} m rms/sag={r.rms/r.sag*100:.5f}% lastSegTenRelErr={r.tenRel:.3e} vmax={r.vmax:.2e}"
  echo "== 2. iteration budget ", label, " (4 substeps)"
  for n in [16, 32, 64]:
    for EA in [T(1e6), T(1e8), T(1e10)]:
      var line = &"  N={n} EA={EA:.0e}:"
      for mult in [1, 2, 4, 8]:
        let r = suspended[T](n, mult*n, EA)
        line.add(&"  it={mult}N rms/sag={r.rms/r.sag*100:.4f}% tenRel={r.tenRel:.2e}")
      echo line

proc vertical[T](label: string) =
  let g = T(9.81); let L = T(50); let n = 20
  let mPerLen = T(500)/g
  for (rho, diam, tag) in [(T(0), T(0.1), "dry"), (T(1025), T(0.1), "submerged heavy"), (T(1025), T(0.3), "buoyant")]:
    var ln = makeLine[T](n, L, T(1e7), mPerLen, v3(T(0), T(0), T(0)), v3(T(0), -L, T(0)))
    ln.invM[n] = T(1) / ln.mNode[n]
    ln.useHydro = rho > T(0)
    ln.rho = rho; ln.diam = diam; ln.waterY = T(0); ln.radius = diam / T(2)
    let h = T(1.0/240.0)
    var t = T(0)
    while t < T(60):
      stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0.05))
      t += h
    let topTen = -ln.lam[0] / (h*h)
    let Vk = T(PI)*diam*diam/T(4)
    let wsub = (mPerLen - rho*Vk) * g
    echo &"  {label} vertical {tag}: top-seg tension={topTen:.3f} N, expected wsub*(L - l0/2)={wsub*(L - ln.l0/T(2)):.3f} N, bottom y={ln.pos[n].y:.4f}, vmax={maxSpeed(ln):.2e}"
  block:
    let rho = T(1025); let diam = T(0.1)
    var ln = makeLine[T](n, L, T(1e7), mPerLen, v3(T(0), T(10), T(0)), v3(T(0), T(10) - L, T(0)))
    ln.invM[n] = T(1) / ln.mNode[n]
    ln.useHydro = true; ln.rho = rho; ln.diam = diam; ln.waterY = T(0); ln.radius = diam/T(2)
    let h = T(1.0/240.0)
    var t = T(0)
    while t < T(60):
      stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0.05))
      t += h
    var buoy = T(0)
    for k in 0 .. n:
      buoy += rho * T(PI)*diam*diam/T(4) * attrLen(ln, k) * ln.submergedFrac(k) * g
    let expect = mPerLen*g*L - buoy - (mPerLen*g - rho*T(PI)*diam*diam/T(4)*g) * ln.l0/T(2)
    echo &"  {label} vertical partial (top +10 m): top-seg tension={-ln.lam[0]/(h*h):.3f} N, expected from nodal buoyancy={expect:.3f} N, bottom y={ln.pos[n].y:.4f}"

proc current[T](label: string) =
  let w = T(500); let g = T(9.81); let L = T(150); let n = 32
  for U in [T(0.5), T(1.0), T(2.0)]:
    let A = v3(T(-60), T(0), T(0)); let B = v3(T(60), T(15), T(0))
    var ln = makeLine[T](n, L, T(1e8), w/g, A, B)
    ln.useHydro = true; ln.rho = T(1025); ln.diam = T(0.1); ln.waterY = T(100)
    ln.radius = T(0.05); ln.cdn = T(1.6); ln.cdt = T(0.05); ln.can = T(1.0); ln.cat = T(0.0)
    ln.current = v3(U, T(0), T(0))
    let h = T(1.0/240.0)
    var t = T(0)
    while t < T(120):
      stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0))
      t += h
    var fdx = T(0)
    for k in 1 ..< n: fdx += ln.hydroForces(k).x
    let dA = subv(ln.pos[1], ln.pos[0]); let tA = -ln.lam[0]/(h*h)
    let dB = subv(ln.pos[n], ln.pos[n-1]); let tB = -ln.lam[n-1]/(h*h)
    let rAx = -tA * dA.x / norm(dA) + tB * dB.x / norm(dB)
    var mid = 0
    for k in 0 .. n:
      if ln.pos[k].y < ln.pos[mid].y: mid = k
    echo &"  {label} current U={U}: total drag x={fdx:.2f} N, support reaction x={rAx:.2f} N, lowest node x={ln.pos[mid].x:.3f} z={ln.pos[mid].z:.3f}, vmax={maxSpeed(ln):.2e}, compressive={ln.compressive}"

proc addedMass[T](label: string) =
  let g = T(9.81); let L = T(150); let n = 32
  let mPerLen = T(13.76); let diam = T(0.124)
  for aniso in [true, false]:
    let A = v3(T(-60), T(0), T(0)); let B = v3(T(60), T(15), T(0))
    var ln = makeLine[T](n, L, T(2515288), mPerLen, A, B)
    ln.useHydro = true; ln.rho = T(1025); ln.diam = diam; ln.waterY = T(100); ln.radius = diam/T(2)
    ln.can = T(1.0); ln.cat = T(0.0)
    ln.aniso = aniso
    let h = T(1.0/480.0)
    var t = T(0)
    while t < T(60):
      stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0.05)); t += h
    let y0 = ln.pos[n div 2].y
    for k in 1 ..< n: ln.vel[k].z = T(0.5) * sin(T(PI) * T(k)/T(n))
    var crossings: seq[T] = @[]
    var prevZ = ln.pos[n div 2].z
    t = T(0)
    while t < T(40):
      stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0)); t += h
      let z = ln.pos[n div 2].z
      if (prevZ < T(0) and z >= T(0)) or (prevZ > T(0) and z <= T(0)): crossings.add(t)
      prevZ = z
    var per = T(0)
    if crossings.len >= 3: per = T(2) * (crossings[^1] - crossings[0]) / T(crossings.len - 1)
    echo &"  {label} transverse pluck aniso={aniso}: zero crossings={crossings.len} period={per:.4f} s, settled mid y={y0:.4f}, vmax={maxSpeed(ln):.2e}"
  for aniso in [true, false]:
    var ln = makeLine[T](n, T(50), T(2515288), mPerLen, v3(T(0), T(0), T(0)), v3(T(0), T(-50), T(0)))
    ln.invM[n] = T(1) / ln.mNode[n]
    ln.useHydro = true; ln.rho = T(1025); ln.diam = diam; ln.waterY = T(100); ln.radius = diam/T(2)
    ln.can = T(1.0); ln.cat = T(0.0); ln.aniso = aniso
    let h = T(1.0/960.0)
    var t = T(0)
    while t < T(30):
      stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0.05)); t += h
    let y0 = ln.pos[n].y
    ln.vel[n].y = T(-0.5)
    var crossings: seq[T] = @[]
    var prev = ln.pos[n].y - y0
    t = T(0)
    while t < T(10):
      stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0)); t += h
      let d = ln.pos[n].y - y0
      if (prev < T(0) and d >= T(0)) or (prev > T(0) and d <= T(0)): crossings.add(t)
      prev = d
    var per = T(0)
    if crossings.len >= 3: per = T(2) * (crossings[^1] - crossings[0]) / T(crossings.len - 1)
    echo &"  {label} axial bottom impulse aniso={aniso}: crossings={crossings.len} period={per:.5f} s, eq bottom y={y0:.4f}"

proc frictionPull[T](label: string) =
  let g = T(9.81); let L = T(50); let n = 25
  let mPerLen = T(500)/g
  for dir in ["axial", "transverse"]:
    for (muA, muT) in [(T(0.5), T(0.5)), (T(0.2), T(0.8)), (T(0.8), T(0.2))]:
      var ln = makeLine[T](n, L, T(1e8), mPerLen, v3(T(0), T(-20), T(0)), v3(L, T(-20), T(0)))
      ln.useSeabed = true; ln.seabedY = T(-20); ln.radius = T(0)
      ln.muAx = muA; ln.muTr = muT
      ln.invM[n] = T(1)/ln.mNode[n]
      let h = T(1.0/240.0)
      var t = T(0)
      while t < T(5):
        stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0.05)); t += h
      let Ntot = mPerLen * g * L
      let muEff = if dir == "axial": muA else: muT
      var fSlip = T(-1)
      var f = T(0)
      let fMax = T(1.5) * max(muA, muT) * Ntot
      let p0 = ln.pos[n]
      t = T(0)
      while t < T(60):
        f = fMax * t / T(60)
        ln.force[n] = if dir == "axial": v3(f, T(0), T(0)) else: v3(T(0), T(0), f)
        stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0.02))
        let disp = norm(subv(ln.pos[n], p0))
        if fSlip < T(0) and disp > T(0.05): fSlip = f
        t += h
      echo &"  {label} pull {dir} muAx={muA} muTr={muT}: slip onset force={fSlip:.1f} N, mu_eff*W={muEff*Ntot:.1f} N, ratio={fSlip/(muEff*Ntot):.3f}, end disp={norm(subv(ln.pos[n],p0)):.3f} m"

proc clump[T](label: string) =
  let w = T(500); let g = T(9.81); let L = T(150); let n = 32
  let A = v3(T(-60), T(0), T(0)); let B = v3(T(60), T(15), T(0))
  var ln = makeLine[T](n, L, T(1e8), w/g, A, B)
  let kc = n div 2
  ln.massExtra[kc] = T(2000)
  let h = T(1.0/240.0)
  var t = T(0)
  while t < T(120):
    stepLine(ln, h, 4*n, v3(T(0), -g, T(0)), T(0.02)); t += h
  let dA = subv(ln.pos[1], ln.pos[0]); let tA = -ln.lam[0]/(h*h)
  let dB = subv(ln.pos[n], ln.pos[n-1]); let tB = -ln.lam[n-1]/(h*h)
  let vA = -tA * dA.y / norm(dA)
  let vB = tB * dB.y / norm(dB)
  let total = w*L + T(2000)*g
  let t1 = subv(ln.pos[kc], ln.pos[kc-1]); let t2 = subv(ln.pos[kc+1], ln.pos[kc])
  let ang = arccos(clamp(dot(t1, t2)/(norm(t1)*norm(t2)), T(-1), T(1))) * T(180/PI)
  echo &"  {label} clump 2000 kg at mid: vertical support sum={vA+vB:.2f} N vs total weight={total:.2f} N, kink angle={ang:.3f} deg, clump y={ln.pos[kc].y:.4f}, vmax={maxSpeed(ln):.2e}"

when isMainModule:
  part1[float64]("f64")
  part1[float32]("f32")
  echo "== 3. submerged weight"
  vertical[float64]("f64"); vertical[float32]("f32")
  echo "== 4. Morison current"
  current[float64]("f64"); current[float32]("f32")
  echo "== 5. added mass"
  addedMass[float64]("f64"); addedMass[float32]("f32")
  echo "== 6. seabed friction split"
  frictionPull[float64]("f64"); frictionPull[float32]("f32")
  echo "== 7. clump weight"
  clump[float64]("f64"); clump[float32]("f32")
