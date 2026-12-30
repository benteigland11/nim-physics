import std/[strformat, math]
import nim_physics

proc ke[T](w: PhysicsWorld[T]; h: BodyHandle; m, iDiag: T): T =
  let v = w.bodyLinVel(h)
  let om = w.bodyAngVel(h)
  T(0.5) * m * dot(v, v) + T(0.5) * iDiag * dot(om, om)

proc slide[T: SomeFloat](v0, mu: T; dt: T; label: string) =
  var w = initWorld[T]()
  discard w.createStaticBox(vec3(T(50), T(0.5), T(50)), vec3(T(0), T(-0.5), T(0)), friction = mu)
  let m = T(2)
  let h = w.createBoxBody(vec3(T(0.25), T(0.25), T(0.25)), vec3(T(0), T(0.25), T(0)), mass = m, friction = mu)
  for _ in 0 ..< 30: w.step(dt)   # settle
  discard w.setBodyLinVel(h, vec3(v0, T(0), T(0)))
  let I = m * T(2) * T(0.25*0.25) / T(3)
  let g = abs(w.cfg.gravity.y)
  let e0 = w.ke(h, m, I) + m * g * w.bodyPos(h).y
  var steps = 0
  var x0 = w.bodyPos(h).x
  while steps < 20000:
    w.step(dt); inc steps
    if length(w.bodyLinVel(h)) < T(1e-4) and steps > 5: break
  let e1 = w.ke(h, m, I) + m * g * w.bodyPos(h).y
  let dist = w.bodyPos(h).x - x0
  let coul = mu * m * g * dist        # Coulomb work = mu m g d
  echo fmt"P1 slide {label} v0={float(v0):.2f} mu={float(mu):.2f} dt={float(dt):.5f}: dE={float(e0-e1):.6e} halfmv2={float(T(0.5)*m*v0*v0):.6e} mu*m*g*d={float(coul):.6e} relErr(dE vs 1/2mv2)={float((e0-e1)/(T(0.5)*m*v0*v0)-T(1)):.3e} steps={steps}"

proc bounce[T: SomeFloat](e: T; dt: T; label: string) =
  var w = initWorld[T]()
  discard w.createStaticBox(vec3(T(50), T(0.5), T(50)), vec3(T(0), T(-0.5), T(0)), restitution = e)
  let m = T(1); let r = T(0.1)
  let h = w.createSphereBody(r, vec3(T(0), T(1.0), T(0)), mass = m, restitution = e)
  let I = T(0.4) * m * r * r
  let g = abs(w.cfg.gravity.y)
  var prevVy = T(0)
  var eBefore = w.ke(h, m, I) + m * g * w.bodyPos(h).y
  var n = 0
  for s in 0 ..< 2000:
    let vyPre = w.bodyLinVel(h).y
    let ePre = w.ke(h, m, I) + m * g * w.bodyPos(h).y
    w.step(dt)
    let vy = w.bodyLinVel(h).y
    if vyPre < T(-0.5) and vy > T(0):
      let ePost = w.ke(h, m, I) + m * g * w.bodyPos(h).y
      let keIn = T(0.5) * m * vyPre * vyPre
      let predicted = (T(1) - e*e) * keIn
      echo fmt"P2 bounce {label} e={float(e):.2f} dt={float(dt):.5f} #{n}: stepLoss={float(ePre-ePost):.6e} (1-e^2)KEpre={float(predicted):.6e} ratio={float((ePre-ePost)/predicted):.4f} vOut/vIn={float(-vy/vyPre):.4f}"
      inc n
      if n >= 3: break

for dt in [1.0/60.0, 1.0/240.0]:
  slide[float64](3.0, 0.4, dt, "f64")
  slide[float32](3.0'f32, 0.4'f32, float32(dt), "f32")
  slide[float64](0.05, 0.4, dt, "f64")
  slide[float64](30.0, 0.8, dt, "f64")
for e in [0.0, 0.5, 0.9]:
  bounce[float64](e, 1.0/60.0, "f64")
  bounce[float64](e, 1.0/240.0, "f64")

# P3: implicit conduction on a chain of N bodies, Jacobi vs CG
proc chain(N: int; C, G, dt: float) =
  # (C/dt + L) T1 = C/dt T0 ; L Laplacian with conductance G
  var t0 = newSeq[float](N); t0[0] = 1000.0
  let a = C/dt
  proc mul(x: seq[float]): seq[float] =
    result = newSeq[float](N)
    for i in 0..<N:
      var s = a*x[i]
      if i > 0: s += G*(x[i]-x[i-1])
      if i < N-1: s += G*(x[i]-x[i+1])
      result[i] = s
  var b = newSeq[float](N)
  for i in 0..<N: b[i] = a*t0[i]
  # Jacobi
  var x = t0
  var it = 0
  while it < 100000:
    var nx = newSeq[float](N)
    for i in 0..<N:
      var s = b[i]; var d = a
      if i > 0: s += G*x[i-1]; d += G
      if i < N-1: s += G*x[i+1]; d += G
      nx[i] = s/d
    var r = 0.0
    let ax = mul(nx)
    for i in 0..<N: r = max(r, abs(ax[i]-b[i]))
    x = nx; inc it
    if r < 1e-10*a*1000.0: break
  let jac = it
  # CG
  var xc = t0
  var rr = newSeq[float](N); let ax0 = mul(xc)
  for i in 0..<N: rr[i] = b[i]-ax0[i]
  var p = rr; var rs = 0.0
  for v in rr: rs += v*v
  var cgIt = 0
  while sqrt(rs) > 1e-10*a*1000.0 and cgIt < 10000:
    let ap = mul(p); var pap = 0.0
    for i in 0..<N: pap += p[i]*ap[i]
    let al = rs/pap
    for i in 0..<N: xc[i] += al*p[i]; rr[i] -= al*ap[i]
    var rn = 0.0
    for v in rr: rn += v*v
    for i in 0..<N: p[i] = rr[i] + rn/rs*p[i]
    rs = rn; inc cgIt
  var s0, s1 = 0.0
  for i in 0..<N: s0 += C*t0[i]; s1 += C*xc[i]
  echo fmt"P3 chain N={N} G*dt/C={G*dt/C:.3e}: jacobiIters={jac} cgIters={cgIt} heatSumRelErr={(s1-s0)/s0:.2e}"

# copper 1 cm spheres touching: C = m cp = 8960*4.19e-6*385 ~ 1.445 J/K ; a~1e-4 m, k=400 -> G = 2 a k = 0.08 W/K
for (N, G) in [(10, 0.08), (10, 8.0), (100, 0.08), (100, 8.0), (1000, 8.0)]:
  chain(N, 1.445, G, 1.0/60.0)
chain(100, 0.001, 8.0, 1.0/60.0)
