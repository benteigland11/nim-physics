## Cycle 222 (Slot 2) focused probe B: f32 settling floor, taut-line added-mass periods,
## uniform-pull seabed friction split. Standalone, generic T.
import std/[math, strformat]

type V3[T] = object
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

proc solveFH[T](w, EA, L, spanX, spanZ: T): tuple[H, Va: T] =
  var H = w * spanX * spanX / max(T(1e-6), T(8) * max(T(1e-6), L - spanX)) * T(0.5)
  var Va = T(0.5) * w * (spanZ - L)
  let e: T = when T is float32: T(1e-3) else: T(1e-7)
  for it in 0 ..< 300:
    let fx = catX(H, Va, w, EA, L) - spanX
    let fz = catZ(H, Va, w, EA, L) - spanZ
    let j11 = (catX(H * (T(1) + e), Va, w, EA, L) - catX(H * (T(1) - e), Va, w, EA, L)) / (T(2) * e * H)
    let j21 = (catZ(H * (T(1) + e), Va, w, EA, L) - catZ(H * (T(1) - e), Va, w, EA, L)) / (T(2) * e * H)
    let dv = max(T(1), abs(Va)) * e
    let j12 = (catX(H, Va + dv, w, EA, L) - catX(H, Va - dv, w, EA, L)) / (T(2) * dv)
    let j22 = (catZ(H, Va + dv, w, EA, L) - catZ(H, Va - dv, w, EA, L)) / (T(2) * dv)
    let det = j11 * j22 - j12 * j21
    if abs(det) < T(1e-30): break
    var sH = -(j22 * fx - j12 * fz) / det
    var sV = -(-j21 * fx + j11 * fz) / det
    var a = T(1)
    let r0 = fx*fx + fz*fz
    for ls in 0 ..< 60:
      let Hn = H + a * sH
      let gx = catX(Hn, Va + a*sV, w, EA, L) - spanX
      let gz = catZ(Hn, Va + a*sV, w, EA, L) - spanZ
      if Hn > T(0) and gx*gx + gz*gz <= r0: break
      a *= T(0.5)
    H += a * sH; Va += a * sV
  (H, Va)

type Line[T] = object
  n: int
  l0, alpha: T
  pos, prev, vel, force: seq[V3[T]]
  invM, mNode, lam: seq[T]
  grav: T
  seabed: bool
  seabedY, muA, muT: T
  # added mass
  mAddN, mAddT: T   # added mass per interior node (normal, tangential)
  aniso: bool
  useAM: bool

func tangent[T](ln: Line[T], k: int): V3[T] =
  var t: V3[T]
  if k == 0: t = subv(ln.pos[1], ln.pos[0])
  elif k == ln.n: t = subv(ln.pos[ln.n], ln.pos[ln.n-1])
  else:
    let a = subv(ln.pos[k], ln.pos[k-1]); let b = subv(ln.pos[k+1], ln.pos[k])
    t = addv(mulv(a, T(1)/max(norm(a), T(1e-30))), mulv(b, T(1)/max(norm(b), T(1e-30))))
  let nt = norm(t)
  if nt > 0: mulv(t, T(1)/nt) else: v3(T(1), T(0), T(0))

func masses[T](ln: Line[T], k: int): tuple[mPar, mPerp: T] =
  let m = ln.mNode[k]
  if not ln.useAM: return (m, m)
  if ln.aniso: (m + ln.mAddT, m + ln.mAddN)
  else: (m + ln.mAddN, m + ln.mAddN)

func invDir[T](ln: Line[T], k: int, d: V3[T]): T =
  if ln.invM[k] == 0: return T(0)
  let (mp, mn) = ln.masses(k)
  if mp == mn: return T(1)/mn
  let q = ln.tangent(k); let c = dot(d, q)
  (T(1) - c*c)/mn + c*c/mp

func applyInv[T](ln: Line[T], k: int, f: V3[T]): V3[T] =
  if ln.invM[k] == 0: return v3(T(0), T(0), T(0))
  let (mp, mn) = ln.masses(k)
  if mp == mn: return mulv(f, T(1)/mn)
  let q = ln.tangent(k)
  let fq = mulv(q, dot(f, q))
  addv(mulv(fq, T(1)/mp), mulv(subv(f, fq), T(1)/mn))

proc solveSeg[T](ln: var Line[T], e: int, h: T) =
  let d = subv(ln.pos[e+1], ln.pos[e])
  let len = norm(d)
  if len <= 0: return
  let n = mulv(d, T(1)/len)
  let C = len - ln.l0
  if C <= 0 and ln.lam[e] == 0: return
  let wa = ln.invDir(e, n); let wb = ln.invDir(e+1, n)
  let at = ln.alpha / (h*h)
  let dl0 = (-C - at*ln.lam[e]) / (wa + wb + at)
  let nl = min(T(0), ln.lam[e] + dl0)
  let dl = nl - ln.lam[e]
  ln.lam[e] = nl
  ln.pos[e] = subv(ln.pos[e], ln.applyInv(e, mulv(n, dl)))
  ln.pos[e+1] = addv(ln.pos[e+1], ln.applyInv(e+1, mulv(n, dl)))

proc solveBed[T](ln: var Line[T], k: int) =
  if not ln.seabed: return
  if ln.pos[k].y < ln.seabedY:
    let pen = ln.seabedY - ln.pos[k].y
    ln.pos[k].y = ln.seabedY
    let tx = ln.pos[k].x - ln.prev[k].x
    let tz = ln.pos[k].z - ln.prev[k].z
    var q = ln.tangent(k); q.y = 0
    let nq = norm(q)
    if nq > T(1e-12):
      q = mulv(q, T(1)/nq)
      let dax = tx*q.x + tz*q.z
      let rx = tx - dax*q.x; let rz = tz - dax*q.z
      let la = abs(dax); let lr = sqrt(rx*rx + rz*rz)
      let sa = if la <= ln.muA*pen: T(0) else: (la - ln.muA*pen)/la
      let sr = if lr <= ln.muT*pen: T(0) else: (lr - ln.muT*pen)/lr
      ln.pos[k].x = ln.prev[k].x + dax*sa*q.x + rx*sr
      ln.pos[k].z = ln.prev[k].z + dax*sa*q.z + rz*sr

proc step[T](ln: var Line[T], h: T, iters: int, vd: T) =
  for k in 0 .. ln.n:
    ln.prev[k] = ln.pos[k]
    if ln.invM[k] > 0:
      let a = addv(v3(T(0), -ln.grav, T(0)), ln.applyInv(k, ln.force[k]))
      ln.vel[k] = addv(ln.vel[k], mulv(a, h))
      ln.pos[k] = addv(ln.pos[k], mulv(ln.vel[k], h))
  for e in 0 ..< ln.n: ln.lam[e] = 0
  for it in 0 ..< iters:
    var e = 0
    while e < ln.n: solveSeg(ln, e, h); e += 2
    e = 1
    while e < ln.n: solveSeg(ln, e, h); e += 2
    for k in 0 .. ln.n:
      if ln.invM[k] > 0: solveBed(ln, k)
  for k in 0 .. ln.n:
    if ln.invM[k] > 0: ln.vel[k] = mulv(subv(ln.pos[k], ln.prev[k]), (T(1) - vd)/h)

proc mk[T](n: int, L, EA, mpl: T, a, b: V3[T]): Line[T] =
  result.n = n; result.l0 = L/T(n); result.alpha = result.l0/EA
  for k in 0 .. n:
    let t = T(k)/T(n)
    result.pos.add(addv(a, mulv(subv(b, a), t))); result.prev.add(result.pos[k])
    result.vel.add(v3(T(0),T(0),T(0))); result.force.add(v3(T(0),T(0),T(0)))
    result.mNode.add(if k == 0 or k == n: T(0.5)*mpl*result.l0 else: mpl*result.l0)
    result.invM.add(T(1))
  result.invM[0] = 0; result.invM[n] = 0
  for e in 0 ..< n: result.lam.add(0)

proc vmax[T](ln: Line[T]): T =
  for v in ln.vel: result = max(result, norm(v))

# ---- A. f32 settling floor of suspended catenary ----
proc settle[T](label: string, n: int, vd: T, dur: T) =
  let w = T(500); let g = T(9.81); let L = T(150); let EA = T(1e8)
  let A = v3(T(-60), T(0), T(0)); let B = v3(T(60), T(15), T(0))
  let sol = solveFH(w, EA, L, T(120), T(15))
  var ln = mk[T](n, L, EA, w/g, A, B)
  ln.grav = g
  let h = T(1.0/240.0)
  var t = T(0)
  var vmaxLate = T(0)
  while t < dur:
    step(ln, h, 4*n, vd); t += h
    if t > dur - T(10): vmaxLate = max(vmaxLate, vmax(ln))
  var ss = T(0); var low = T(0)
  for k in 0 .. n:
    let s = T(k)*ln.l0
    let xa = A.x + catX(sol.H, sol.Va, w, EA, s)
    let ya = A.y + catZ(sol.H, sol.Va, w, EA, s)
    ss += (ln.pos[k].x - xa)^2 + (ln.pos[k].y - ya)^2
    low = min(low, ya)
  let sag = -low
  echo &"  {label} N={n} vd={vd} dur={dur}: rms/sag={sqrt(ss/T(n+1))/sag*100:.5f}% vmax={vmax(ln):.3e} maxVLast10s={vmaxLate:.3e}"

# ---- B. taut horizontal line, added mass ----
proc taut[T](label: string) =
  let n = 32; let L = T(100); let EA = T(2.515288e6)
  let rho = T(1025); let d = T(0.124)
  let rhoV = rho * T(PI) * d*d / T(4)
  for mpl in [T(4)*rhoV, T(0.9)*rhoV]:
    for mode in 0 .. 2:  # 0 none, 1 iso normal, 2 aniso
      # stretch to tension: ends at 0 and L, rest length L/1.02
      var ln = mk[T](n, L/T(1.02), EA, mpl, v3(T(0),T(0),T(0)), v3(L, T(0), T(0)))
      ln.grav = 0
      ln.useAM = mode != 0
      ln.aniso = mode == 2
      ln.mAddN = rhoV * ln.l0 * T(1.0)
      ln.mAddT = rhoV * ln.l0 * T(0.5)
      let h = T(1.0/4000.0)
      var t = T(0)
      while t < T(2): step(ln, h, 2*n, T(0.2)); t += h
      let ten = -ln.lam[n div 2] / (h*h)
      # transverse pluck in z
      for k in 1 ..< n: ln.vel[k].z = T(0.05) * sin(T(PI)*T(k)/T(n))
      var cr: seq[T] = @[]
      var pz = ln.pos[n div 2].z
      t = 0
      while t < T(30):
        step(ln, h, 2*n, T(0)); t += h
        let z = ln.pos[n div 2].z
        if (pz < 0 and z >= 0) or (pz > 0 and z <= 0): cr.add(t)
        pz = z
      let per = if cr.len >= 3: T(2)*(cr[^1]-cr[0])/T(cr.len-1) else: T(0)
      let mN = if mode == 0: mpl else: mpl + rhoV*T(1.0)
      let thT = T(2)*L/sqrt(ten/mN)
      # axial: impulse on a node along x
      for k in 1 ..< n: ln.vel[k] = v3(T(0),T(0),T(0))
      for k in 1 ..< n: ln.vel[k].x = T(0.02) * sin(T(PI)*T(k)/T(n))
      var cr2: seq[T] = @[]
      let x0 = ln.pos[n div 4].x
      var px = ln.pos[n div 4].x - x0
      t = 0
      while t < T(3):
        step(ln, h, 2*n, T(0)); t += h
        let dx = ln.pos[n div 4].x - x0
        if (px < 0 and dx >= 0) or (px > 0 and dx <= 0): cr2.add(t)
        px = dx
      let per2 = if cr2.len >= 3: T(2)*(cr2[^1]-cr2[0])/T(cr2.len-1) else: T(0)
      let mA = if mode == 0: mpl elif mode == 1: mpl + rhoV else: mpl + T(0.5)*rhoV
      let thA = T(2)*L/sqrt(EA/mA)
      echo &"  {label} m'={mpl:.3f} rhoV={rhoV:.3f} mode={mode} T={ten:.1f} N | transverse period={per:.5f} s theory={thT:.5f} ratio={per/thT:.4f} ({cr.len} cr) | axial period={per2:.5f} s theory(fixed-fixed fund.)={thA:.5f} ratio={per2/thA:.4f} ({cr2.len} cr)"

# ---- C. uniform pull friction ----
proc fric[T](label: string) =
  let n = 25; let L = T(50); let g = T(9.81); let mpl = T(500)/g
  for (muA, muT) in [(T(0.3), T(0.3)), (T(0.1), T(0.6)), (T(0.6), T(0.1))]:
    for dir in ["axial", "trans"]:
      var line = &"  {label} muA={muA} muT={muT} {dir}:"
      for frac in [T(0.9), T(1.1)]:
        var ln = mk[T](n, L, T(1e8), mpl, v3(T(0), T(0), T(0)), v3(L, T(0), T(0)))
        ln.invM[0] = 1; ln.invM[n] = 1   # both ends free
        ln.grav = g; ln.seabed = true; ln.seabedY = 0; ln.muA = muA; ln.muT = muT
        let W = mpl*g*L
        let mu = if dir == "axial": muA else: muT
        let F = frac * mu * W
        for k in 0 .. n:
          let share = if k == 0 or k == n: T(0.5)/T(n) else: T(1)/T(n)
          ln.force[k] = if dir == "axial": v3(F*share, T(0), T(0)) else: v3(T(0), T(0), F*share)
        let h = T(1.0/240.0)
        var t = T(0)
        let p0 = ln.pos[n div 2]
        while t < T(5): step(ln, h, 2*n, T(0)); t += h
        let disp = norm(subv(ln.pos[n div 2], p0))
        line.add(&"  F/(mu W)={frac}: midDisp={disp:.3e} m")
      echo line

when isMainModule:
  echo "== A. settling floor f64"
  for n in [32, 64, 128]:
    for vd in [0.01, 0.05]: settle[float64]("f64", n, vd, 120.0)
  echo "== A. settling floor f32"
  for n in [32, 64, 128]:
    for vd in [0.01'f, 0.05'f]: settle[float32]("f32", n, vd, 120.0'f)
  echo "== B. taut line added mass f64"; taut[float64]("f64")
  echo "== B. taut line added mass f32"; taut[float32]("f32")
  echo "== C. friction split f64"; fric[float64]("f64")
  echo "== C. friction split f32"; fric[float32]("f32")
