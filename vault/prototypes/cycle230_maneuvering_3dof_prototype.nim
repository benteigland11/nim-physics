## Cycle 230 (Slot 2) Slice 58 standalone 3-DOF maneuvering prototype.
## B4-70 four-quadrant propeller (Smogeli 2006 Table A.3), blended unified slipstream (note 230),
## Fujii rudder normal force, cross-flow drag strips, Kirchhoff added mass (Munk moment),
## slender-body linear sway lift. Ship particulars are ENGINEERING ASSUMPTIONS (generic 100 m hull),
## not a benchmark ship. Prototype only (vault), not src.
import std/[math, strformat]

const TabS = [
  [2.5350E-02, 0.0, 2.4645E-03, 0.0],
  [1.7820E-01, -7.4777E-01, 2.6718E-02, -1.1081E-01],
  [1.4674E-02, -1.3822E-02, 1.6056E-03, 1.5909E-04],
  [2.8054E-02, 1.0077E-01, 6.5822E-03, 1.6455E-02],
  [-1.6328E-02, -1.1318E-02, -2.2497E-03, -2.0601E-03],
  [-5.3041E-02, 4.7186E-02, -7.8062E-03, 8.5343E-03],
  [6.0605E-04, 1.0666E-02, 2.4126E-04, 8.7856E-04],
  [3.6823E-02, -9.0239E-03, 6.1475E-03, -3.1327E-03],
  [-2.5429E-03, -7.8452E-03, -1.6065E-03, -9.6650E-04],
  [-1.7680E-02, 2.3941E-02, -3.3291E-03, 4.3190E-03],
  [2.7331E-03, 8.0787E-03, 1.2311E-03, 1.2453E-03],
  [2.1436E-02, -1.4942E-04, 3.1123E-03, 9.5986E-05],
  [-2.4782E-03, -3.1925E-03, -1.2559E-03, -7.9986E-04],
  [1.2317E-03, 9.2620E-03, 1.3948E-03, 1.5073E-03],
  [5.0980E-03, 1.5527E-03, 8.8397E-04, 2.4595E-04],
  [7.8076E-03, -6.5683E-03, 5.0358E-05, -1.6918E-03],
  [-3.7816E-03, -6.1655E-04, -7.9990E-04, 5.1603E-04],
  [3.5353E-03, 5.1033E-03, 1.3345E-03, 1.1504E-03],
  [5.3014E-03, -6.0263E-04, 1.1928E-03, -4.7976E-04],
  [2.1940E-03, -8.2244E-03, -1.3556E-04, -1.4566E-03],
  [-2.8306E-03, -6.3789E-04, -7.0825E-04, 2.3280E-04]]

proc evalProp[T](va, n, d, rho: T): tuple[thrust, torque: T] =
  let om = T(0.7) * T(PI) * n * d
  let beta = arctan2(va, om)
  var ct, cq: T
  for k in 0 .. 20:
    let c = cos(T(k) * beta); let s = sin(T(k) * beta)
    ct += T(TabS[k][0]) * c + T(TabS[k][1]) * s
    cq += T(TabS[k][2]) * c + T(TabS[k][3]) * s
  let q = T(0.5) * rho * (va*va + om*om)
  (ct * q * T(PI) / T(4) * d * d, cq * q * T(PI) / T(4) * d * d * d)

proc slipUR[T](va, uR0, n, thrust, d, rho, km, eta, eps, b: T): T =
  let q = T(8) * thrust / (rho * T(PI) * d * d)
  let radA = max(va*va + q, T(0))
  let uA = uR0 + km * (sqrt(radA) - abs(va))
  let uRv = uR0 - (T(1) - km) * (sqrt(va*va + abs(q)) - abs(va))
  let om = T(0.7) * T(PI) * n * d
  let den = sqrt(va*va + om*om)
  let cb = if den > T(0): om / den else: T(0)
  let t = clamp((cb + b) / (T(2) * b), T(0), T(1))
  let sg = t * t * (T(3) - T(2) * t)
  let uRP = sg * uA + (T(1) - sg) * uRv
  let p = eta * uRP * abs(uRP) + (T(1) - eta) * uR0 * abs(uR0)
  if p == T(0): T(0) else: eps * copySign(sqrt(abs(p)), p)

type Ship[T] = object
  L, B, d, rho, m, mx, my, iz, jz, k, D, w, tP, nTau: T
  aR, lam, xR, gammaR, tR, aH, xH, eps, kappa, eta, blend, cdX: T
  nStrips: int
  useLift: bool
  nrCoef: T
type St[T] = object
  x, y, psi, u, v, r, n, delta: T

proc mkShip[T](): Ship[T] =
  result.L = T(100); result.B = T(16); result.d = T(6); result.rho = T(1025)
  result.m = result.rho * T(0.7) * result.L * result.B * result.d
  result.mx = T(0.05) * result.m; result.my = T(0.9) * result.m
  result.iz = result.m * (T(0.25) * result.L)^2; result.jz = T(0.5) * result.iz
  result.k = T(0.5) * result.rho * T(2200) * T(0.003)
  result.D = T(4); result.w = T(0.3); result.tP = T(0.2); result.nTau = T(5)
  result.aR = T(12); result.lam = T(1.8); result.xR = -T(0.5) * result.L
  result.gammaR = T(0.5); result.tR = T(0.3); result.aH = T(0.3); result.xH = -T(0.45) * result.L
  result.eps = T(1.137); result.kappa = T(0.551); result.eta = T(0.914); result.blend = T(0.1)
  result.cdX = T(0.8); result.nStrips = 20; result.useLift = true

type Tel[T] = object
  thrust, uR, fN, alphaR: T

proc forces[T](s: Ship[T]; st: St[T]; tel: var Tel[T]): tuple[X, Y, N: T] =
  let va = (T(1) - s.w) * st.u
  let pr = evalProp(va, st.n, s.D, s.rho)
  tel.thrust = pr.thrust
  var X = (T(1) - s.tP) * pr.thrust - s.k * st.u * abs(st.u)
  var Y, N: T
  # rudder
  let uR = slipUR(va, va, st.n, pr.thrust, s.D, s.rho, s.kappa, s.eta, s.eps, s.blend)
  let vR = s.gammaR * (st.v + s.xR * st.r)
  let fa = T(6.13) * s.lam / (T(2.25) + s.lam)
  let alpha = st.delta - arctan2(vR, uR)
  let fN = T(0.5) * s.rho * s.aR * fa * (uR*uR + vR*vR) * sin(alpha)
  tel.uR = uR; tel.fN = fN; tel.alphaR = alpha
  X += -(T(1) - s.tR) * fN * sin(st.delta)
  Y += (T(1) + s.aH) * fN * cos(st.delta)
  N += (s.xR + s.aH * s.xH) * fN * cos(st.delta)
  # cross-flow strips
  let dx = s.L / T(s.nStrips)
  for i in 0 ..< s.nStrips:
    let xi = -s.L / T(2) + (T(i) + T(0.5)) * dx
    let vl = st.v + xi * st.r
    let f = -T(0.5) * s.rho * s.cdX * s.d * dx * abs(vl) * vl
    Y += f; N += xi * f
  if s.useLift:
    let U = sqrt(st.u*st.u + st.v*st.v)
    Y += -T(0.5) * s.rho * T(PI) * s.d * s.d * U * st.v
  if s.nrCoef != T(0):
    let U2 = sqrt(st.u*st.u + st.v*st.v)
    N += -s.nrCoef * T(0.5) * s.rho * T(PI) * s.d * s.d * U2 * s.L * s.L * st.r
  (X, Y, N)

proc stepShip[T](s: Ship[T]; st: var St[T]; nCmd, dCmd, dt: T; tel: var Tel[T]) =
  let rate = T(2.32) * T(PI) / T(180)   # 2.32 deg/s rudder rate (assumption)
  let dd = clamp(dCmd - st.delta, -rate * dt, rate * dt)
  st.delta += dd
  st.n += (nCmd - st.n) * (dt / (s.nTau + dt))
  let f = forces(s, st, tel)
  let mX = s.m + s.mx; let mY = s.m + s.my; let iZ = s.iz + s.jz
  let du = (f.X + mY * st.v * st.r) / mX
  let dv = (f.Y - mX * st.u * st.r) / mY
  let dr = (f.N - (s.my - s.mx) * st.u * st.v) / iZ
  st.u += du * dt; st.v += dv * dt; st.r += dr * dt
  st.psi += st.r * dt
  st.x += (st.u * cos(st.psi) - st.v * sin(st.psi)) * dt
  st.y += (st.u * sin(st.psi) + st.v * cos(st.psi)) * dt

proc run[T](label: string; nr: float) =
  var s = mkShip[T]()
  s.nrCoef = T(nr)
  let dt = T(0.05)
  var tel: Tel[T]
  echo "== ", label, " nrCoef=", nr
  # 1. self-propulsion
  var st: St[T]
  let nC = T(2.0)
  for i in 0 ..< 40000: stepShip(s, st, nC, T(0), dt, tel)
  let res = (T(1) - s.tP) * tel.thrust - s.k * st.u * abs(st.u)
  echo &"  S58-3 self-prop n=2.0: u*={st.u:.5f} m/s T={tel.thrust/1e3:.3f} kN (1-t)T-R={res:.3e} N v={st.v:.2e} r={st.r:.2e} uR={tel.uR:.4f}"
  let approach = st
  # 2. turning circle both sides
  for sgn in [T(1), T(-1)]:
    var t2 = approach; t2.x = 0; t2.y = 0; t2.psi = 0
    var adv, trans, tdiam = T(NaN)
    var got90, got180 = false
    var finite = true
    for i in 0 ..< 60000:
      stepShip(s, t2, nC, sgn * T(35) * T(PI) / T(180), dt, tel)
      if not (t2.u == t2.u and t2.r == t2.r): finite = false; break
      if not got90 and abs(t2.psi) >= T(PI) / T(2): got90 = true; adv = t2.x; trans = abs(t2.y)
      if not got180 and abs(t2.psi) >= T(PI): got180 = true; tdiam = abs(t2.y)
      if got180 and abs(t2.psi) > T(4) * T(PI): break
    let U = sqrt(t2.u*t2.u + t2.v*t2.v)
    let R = if t2.r != T(0): U / abs(t2.r) else: T(Inf)
    echo &"  S58-4 35deg sgn={sgn:+.0f}: finite={finite} advance={adv/s.L:.4f}L transfer={trans/s.L:.4f}L TD={tdiam/s.L:.4f}L steadyR={R/s.L:.4f}L Ustd/U0={U/approach.u:.4f} r={t2.r:+.5f} drift={radToDeg(arctan2(-t2.v,t2.u)):+.3f}deg"
  # 3. zig-zag 10/10
  block:
    var t3 = approach; t3.psi = 0
    var cmd = T(10) * T(PI) / T(180)
    var overs: seq[T]
    var peak = T(0); var phase = 0
    for i in 0 ..< 40000:
      stepShip(s, t3, nC, cmd, dt, tel)
      let psiDeg = -radToDeg(t3.psi)
      if cmd > 0 and psiDeg >= T(10): cmd = -cmd; phase = 1; peak = psiDeg
      elif cmd < 0 and psiDeg <= T(-10): cmd = -cmd; phase = 2; peak = psiDeg
      if phase == 1: peak = max(peak, psiDeg)
      if phase == 2: peak = min(peak, psiDeg)
      if phase == 1 and -t3.r < 0 and overs.len == 0: overs.add(peak - T(10)); phase = 0
      elif phase == 2 and -t3.r > 0 and overs.len == 1: overs.add(-T(10) - peak); phase = 0
      if overs.len >= 2: break
    echo &"  S58-5 zigzag 10/10 (+delta turns starboard; heading measured -psi): overshoots={overs}"
  # 4. crash stop
  block:
    var t4 = approach; t4.x = 0
    discard forces(s, t4, tel)  # fresh telemetry baseline
    var maxDT = T(0); var prevT = tel.thrust; var jumpAt, jumpN, jumpU = T(0); var maxDUR = T(0)
    var prevUR = tel.uR
    var stopT = T(-1); var finite = true
    var minUR, maxUR = tel.uR
    for i in 0 ..< 40000:
      stepShip(s, t4, -nC, T(0), dt, tel)
      if not (tel.uR == tel.uR and tel.thrust == tel.thrust): finite = false
      if abs(tel.thrust - prevT) > maxDT:
        maxDT = abs(tel.thrust - prevT); jumpAt = T(i+1) * dt; jumpN = t4.n; jumpU = t4.u
      prevT = tel.thrust
      maxDUR = max(maxDUR, abs(tel.uR - prevUR)); prevUR = tel.uR
      minUR = min(minUR, tel.uR); maxUR = max(maxUR, tel.uR)
      if stopT < 0 and t4.u <= T(0): stopT = T(i+1) * dt; break
    echo &"  S58-6 crash stop n:+2->-2 (tau=5s): finite={finite} stop time={stopT:.2f}s track reach={t4.x/s.L:.4f}L max|dT|/step={maxDT/1e3:.4f} kN at t={jumpAt:.2f}s n={jumpN:.4f} u={jumpU:.4f} max|duR|/step={maxDUR:.5f} uR range=[{minUR:.4f},{maxUR:.4f}]"
  # 5. sweep: rudder angle +-90 and reversed inflow, finiteness
  block:
    var bad = 0; var tot = 0
    for ui in -8 .. 8:
      for ni in -6 .. 6:
        for di in -18 .. 18:
          var tt: St[T]
          tt.u = T(ui); tt.v = T(ui) * T(0.1); tt.r = T(0.01) * T(ni); tt.n = T(ni) * T(0.5)
          tt.delta = T(di * 5) * T(PI) / T(180)
          let f = forces(s, tt, tel)
          inc tot
          if not (f.X == f.X and f.Y == f.Y and f.N == f.N and abs(f.X) < T(1e9)): inc bad
    echo &"  S58-A force sweep u[-8,8] n[-3,3] delta[-90,90]: non-finite {bad}/{tot}"

for nr in [0.0, 0.25]:
  run[float64]("float64", nr)
  run[float32]("float32", nr)
