# Cycle 253 prototype: alpha<->e inversion, oblique sphere-wall impact (Hertz+Tsuji+Mindlin), spatial-hash cost.
import std/[math, strformat, random, monotimes, times, algorithm]
import ../../cg/universal_spatial_hash3d_nim/src/spatial_hash3d_lib as sh  # plain import: queryPairs' sort needs `<` visible at instantiation; `import nil` fails

type Mat = object
  E, nu, R, rho: float

proc derived(m: Mat): (float, float, float, float, float) =
  # sphere vs rigid wall: E* = E/(1-nu^2), G* = G/(2-nu), R* = R, m* = m
  let Es = m.E / (1.0 - m.nu*m.nu)
  let G = m.E / (2.0*(1.0 + m.nu))
  let Gs = G / (2.0 - m.nu)
  let mass = m.rho * 4.0/3.0*PI*m.R^3
  let I = 0.4*mass*m.R*m.R
  (Es, Gs, mass, I, 4.0/3.0*Es*sqrt(m.R))

proc normalCOR(m: Mat; alpha, v0: float): float =
  let (_, _, mass, _, kh) = derived(m)
  let dmax = pow(15.0*mass*v0*v0/(16.0*(kh*0.75)), 0.4)
  let h = 3.0*dmax/v0/4000.0
  var d = 0.0; var v = v0
  template acc(d, v: float): float =
    (if d <= 0.0: 0.0 else: -max(kh*pow(d,1.5) + alpha*sqrt(mass*kh)*pow(d,0.25)*v, 0.0)/mass)
  var a = acc(d, v); var t = 0.0
  while true:
    v += 0.5*h*a; d += h*v; a = acc(d, v); v += 0.5*h*a; t += h
    if d <= 0.0 and t > h: break
  -v/v0

proc alphaForE(m: Mat; e: float): float =
  var lo = 0.0; var hi = 5.0
  for _ in 0..<60:
    let mid = 0.5*(lo+hi)
    if normalCOR(m, mid, 1.0) > e: lo = mid else: hi = mid
  0.5*(lo+hi)

type ObRes = object
  vtOut, vnOut, omegaROut: float
  maxPen: float

proc oblique(m: Mat; alpha, mu, vn, vt: float; incremental: bool): ObRes =
  let (_, Gs, mass, I, kh) = derived(m)
  let dmax = pow(15.0*mass*vn*vn/(16.0*(kh*0.75)), 0.4)
  let h = 3.0*dmax/vn/6000.0
  var z = 0.0                 # overlap delta (positive = penetration)
  var vz = vn                 # approach speed (into wall)
  var vx = vt; var w = 0.0    # omega_y
  var xi = 0.0; var ft = 0.0
  var t = 0.0
  var res: ObRes
  proc forces(z, vz, vx, w: float; xi, ft: var float; dt: float): (float, float) =
    if z <= 0.0:
      xi = 0.0; ft = 0.0
      return (0.0, 0.0)
    let fn = max(kh*pow(z,1.5) + alpha*sqrt(mass*kh)*pow(z,0.25)*vz, 0.0)
    let kt = 8.0*Gs*sqrt(m.R*z)
    let u = vx - w*m.R
    var f: float
    if incremental:
      ft += -kt*u*dt
      f = ft
    else:
      xi += u*dt
      f = -kt*xi
    let cap = mu*fn
    if abs(f) > cap:
      f = cap*sgn(f).float
      if incremental: ft = f else: xi = -f/kt
    (fn, f)
  var (fn, f) = forces(z, vz, vx, w, xi, ft, 0.0)
  while true:
    # symplectic Euler (velocity first) with force at current state
    vz += -fn/mass*h
    vx += f/mass*h
    w += -m.R*f/I*h
    z += vz*h
    t += h
    res.maxPen = max(res.maxPen, z)
    (fn, f) = forces(z, vz, vx, w, xi, ft, h)
    if z <= 0.0 and t > h: break
  res.vtOut = vx; res.vnOut = -vz; res.omegaROut = w*m.R
  res

let glass = Mat(E: 63e9, nu: 0.23, R: 0.0025, rho: 2500.0)
let steel = Mat(E: 210e9, nu: 0.29, R: 0.005, rho: 7850.0)
echo "== alpha <-> e inversion (bisection, speed-independent) =="
for e in [0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99]:
  let a = alphaForE(glass, e)
  let back = normalCOR(glass, a, 1.0)
  let back2 = normalCOR(steel, a, 7.3)
  echo &"e={e:.2f} alpha={a:.6f} e_back(glass,1m/s)={back:.6f} err={back-e:+.2e} e_back(steel,7.3m/s)={back2:.6f}"

echo "== oblique sphere-wall: sliding-regime check vs rigid-body Coulomb result =="
let mu = 0.3
for (name, mat, e) in [("glass", glass, 0.95), ("steel", steel, 0.9)]:
  let a = alphaForE(mat, e)
  let vn = 1.0
  for psi in [0.5, 1.0, 2.0, 3.0, 3.5, 4.0, 6.0, 10.0, 20.0]:
    # psi = vt / (mu (1+e) vn); sliding throughout iff psi >= 7/2 (solid sphere, omega0 = 0)
    let vt = psi*mu*(1.0+e)*vn
    for inc in [false, true]:
      let r = oblique(mat, a, mu, vn, vt, inc)
      let rigVt = vt - mu*(1.0+e)*vn
      let rigW = 2.5*mu*(1.0+e)*vn
      let et = (r.vtOut - r.omegaROut)/vt       # contact-point tangential COR (omega0 = 0)
      let tag = if inc: "incr" else: "disp"
      if psi >= 3.5:
        echo &"{name} psi={psi:5.1f} {tag}: en={r.vnOut/vn:.5f} vt'={r.vtOut:.5f} (rigid {rigVt:.5f}, rel {(r.vtOut-rigVt)/vt:+.1e}) wR'={r.omegaROut:.5f} (rigid {rigW:.5f}, rel {(r.omegaROut-rigW)/rigW:+.1e}) et={et:+.4f}"
      else:
        echo &"{name} psi={psi:5.1f} {tag}: en={r.vnOut/vn:.5f} vt'={r.vtOut:.5f} wR'={r.omegaROut:.5f} et={et:+.4f} (rigid no-slip limit et={-0.4:+.4f}? see note)"

echo "== spatial hash queryPairs cost (widget universal-spatial-hash3d-nim) =="
type P = object
  x, y, z: float
randomize(253)
for n in [1000, 10000]:
  for ratio in [1.0, 3.0]:
    let rmin = 0.005
    let rmax = rmin*ratio
    # loose random packing ~ solid fraction 0.3 in a cube
    var vol = 0.0
    var rad = newSeq[float](n)
    for i in 0..<n:
      rad[i] = rmin + rand(1.0)*(rmax-rmin); vol += 4.0/3.0*PI*rad[i]^3
    let L = cbrt(vol/0.3)
    var pts = newSeq[P](n)
    for i in 0..<n: pts[i] = P(x: rand(L), y: rand(L), z: rand(L))
    var grid = sh.initSpatialHash3D[float](2.0*rmax, n)
    var pairs: seq[sh.SpatialHashPair]
    var best = 1e9
    for rep in 0..<7:
      let t0 = getMonoTime()
      sh.rebuild(grid, pts, 2.0*rmax)
      sh.queryPairs(grid, pts, 2.0*rmax, pairs)
      var touching = 0
      for p in pairs:
        let dx = pts[p.a].x-pts[p.b].x; let dy = pts[p.a].y-pts[p.b].y; let dz = pts[p.a].z-pts[p.b].z
        if dx*dx+dy*dy+dz*dz < (rad[p.a]+rad[p.b])^2: inc touching
      let dt = (getMonoTime()-t0).inNanoseconds.float/1e3
      best = min(best, dt)
      if rep == 6: echo &"n={n} ratio=1:{ratio:.0f} candidates={pairs.len} touching={touching} cand/touch={pairs.len.float/max(touching,1).float:.1f} best_us={best:.1f} us/grain={best/n.float:.3f}"
