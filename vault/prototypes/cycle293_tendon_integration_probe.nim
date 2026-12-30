## Cycle 293 research probe: tendon integration, side selection, damping,
## articulation response and joint conventions. Does not modify the engine.
## Run from /workspace/nim-physics:
##   nim c -r -d:release --hints:off --parallelBuild:1 --nimcache:/tmp/c293/nimcache \
##     -o:/tmp/c293/probe vault/prototypes/cycle293_tendon_integration_probe.nim
import std/[math, strformat]
import ../../src/nim_physics

func v3[T](x, y, z: float): Vec3[T] = vec3(T(x), T(y), T(z))

type
  DampLaw = enum combined, currentGated, endGated, crossingSpringOnly
  Relax = enum noRelax, retain, postPosition, freshDouble

proc elastic[T](x, v, k, c, w, lam, h: T; law = combined): T =
  ## Returns the new accumulated tensile impulse. v already contains lam.
  if law == currentGated and x <= T(0): return T(0)
  let cc = if law == crossingSpringOnly and x <= T(0): T(0) else: c
  let d = h * (h * k + cc)
  if d <= T(0): return T(0)
  result = max(T(0), (h * k * x + d * (v + w * lam)) / (T(1) + d * w))
  if law == endGated and x <= T(0) and result > T(0):
    let vn = v - w * (result - lam)
    if x + h * vn <= T(0): result = T(0)

proc setLam[T](v, lam: var T; nl, w: T) =
  v -= w * (nl - lam)
  lam = nl

proc hard[T](x, v, w, lam, h: T; useBias: bool; beta: T): T =
  let bias =
    if useBias:
      if x < T(0): x / h else: beta * x / h
    else:
      if x < T(0): x / h else: T(0)
  max(T(0), lam + (v + bias) / w)

proc tgsProbe[T]() =
  echo "=== TGS ", $T, " ==="
  let h = T(1) / T(240)
  let m = T(2)
  let k = T(200)
  let g = T(9.81)
  for warm in [false, true]:
    for rl in [noRelax, retain, postPosition, freshDouble]:
      var x = T(0.15)
      var v = T(0)
      var lam = T(0)
      var maxE = -1e9
      let e0 = 0.5 * 200.0 * 0.15 * 0.15 - 2.0 * 9.81 * 0.15
      for s in 0 ..< 480:
        v += h * g
        let x0 = x
        if warm:
          v -= lam / m
        else:
          lam = T(0)
        for it in 0 ..< 2:
          let nl = elastic(x0, v, k, T(0), T(1) / m, lam, h)
          setLam(v, lam, nl, T(1) / m)
        x += h * v
        case rl
        of noRelax: discard
        of retain:
          let nl = elastic(x0, v, k, T(0), T(1) / m, lam, h)
          setLam(v, lam, nl, T(1) / m)
        of postPosition:
          let nl = elastic(x, v, k, T(0), T(1) / m, lam, h)
          setLam(v, lam, nl, T(1) / m)
        of freshDouble:
          let nl = elastic(x0, v, k, T(0), T(1) / m, T(0), h)
          v -= nl / m
          lam += nl
        let e = 0.5 * float64(m) * float64(v) * float64(v) +
                0.5 * float64(k) * max(0.0, float64(x)) * max(0.0, float64(x)) - float64(m) * float64(g) * float64(x)
        maxE = max(maxE, e - e0)
      echo &"elastic warm={warm} relax={rl}: x={float64(x):.6f} v={float64(v):.6f} tension={float64(lam/h):.4f} maxEnergyRise={maxE:.6f}"

  # Hard cable: (a) slack catch, (b) initially violated by 2 cm.
  for initial in [-0.2, 0.02]:
    for beta in [1.0, 0.2]:
      for relax in [false, true]:
        var x = T(initial)
        var v = T(0)
        var lam = T(0)
        var maxX = float64(x)
        var firstV = 0.0
        for s in 0 ..< 240:
          v += h * g
          let x0 = x
          v -= lam
          for it in 0 ..< 2:
            let nl = hard(x0, v, T(1), lam, h, true, T(beta))
            setLam(v, lam, nl, T(1))
          x += h * v
          if relax:
            let nl = hard(x, v, T(1), lam, h, false, T(beta))
            setLam(v, lam, nl, T(1))
          maxX = max(maxX, float64(x))
          if s == 0: firstV = float64(v)
        echo &"hard x0={initial:.2f} beta={beta:.1f} relax={relax}: firstV={firstV:.6f} x={float64(x):.6f} v={float64(v):.6f} maxX={maxX:.6f} tension={float64(lam/h):.4f}"

proc chainRelaxProbe[T]() =
  echo "=== coupled chain ", $T, " ==="
  let h = T(1) / T(240)
  let m1 = T(1)
  let m2 = T(3)
  let k = T(400)
  for rl in [noRelax, retain, postPosition, freshDouble]:
    var x1 = T(0.08)
    var x2 = T(0.16)
    var v1 = T(0)
    var v2 = T(0)
    var l1 = T(0)
    var l2 = T(0)
    var c1 = T(0)
    var c2 = T(0)
    proc solve(c1, c2: T) =
      let n1 = elastic(c1, v1, k, T(2), T(1)/m1, l1, h)
      v1 -= (n1-l1)/m1
      l1 = n1
      let w2 = T(1)/m1 + T(1)/m2
      let n2 = elastic(c2, v2-v1, k, T(2), w2, l2, h)
      v1 += (n2-l2)/m1
      v2 -= (n2-l2)/m2
      l2 = n2
    proc energy(): float64 =
      let a=max(0.0,float64(x1))
      let b=max(0.0,float64(x2-x1))
      0.5*float64(m1)*float64(v1)*float64(v1)+0.5*float64(m2)*float64(v2)*float64(v2) +
        0.5*float64(k)*(a*a+b*b) - 9.81*(float64(m1)*float64(x1)+float64(m2)*float64(x2))
    let e0=energy()
    var maxRise= -1e9
    var maxForceErr=0.0
    for s in 0 ..< 480:
      v1 += h*T(9.81); v2 += h*T(9.81)
      c1=x1; c2=x2-x1
      v1 -= l1/m1
      v1 += l2/m1; v2 -= l2/m2
      solve(c1,c2); solve(c1,c2)
      x1 += h*v1; x2 += h*v2
      case rl
      of noRelax: discard
      of retain: solve(c1,c2)
      of postPosition: solve(x1,x2-x1)
      of freshDouble:
        l1=T(0); l2=T(0)
        solve(c1,c2)
      maxRise=max(maxRise,energy()-e0)
      let expected1=max(T(0), k*(c1+h*v1)+T(2)*v1)
      let expected2=max(T(0), k*(c2+h*(v2-v1))+T(2)*(v2-v1))
      maxForceErr=max(maxForceErr,abs(float64(l1/h-expected1)))
      maxForceErr=max(maxForceErr,abs(float64(l2/h-expected2)))
    echo &"chain relax={rl}: x1={float64(x1):.6f} x2={float64(x2):.6f} tension1={float64(l1/h):.4f} tension2={float64(l2/h):.4f} maxEnergyRise={maxRise:.6f} maxConstitutiveError={maxForceErr:.4f}"

proc dampingProbe[T]() =
  echo "=== damping ", $T, " ==="
  let h = T(1) / T(240)
  let k = T(1000)
  let c = T(100)
  # A slow approach that remains slack for the whole substep.
  for law in DampLaw:
    let x = T(-0.001)
    let v = T(0.1)
    let lam = elastic(x, v, k, c, T(1), T(0), h, law)
    echo &"slack step {law}: impulse={float64(lam):.8f} endX={float64(x+h*(v-lam)):.8f}"

  for law in DampLaw:
    var worstRise = -1e9
    var minImp = 1e9
    var maxIterDiff = 0.0
    var catches = 0
    var maxXfast = -1e9
    var firstFast = 0.0
    for speed in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0]:
      for xinit in [-0.2, -0.01, -0.001, 0.0, 0.0005, 0.02]:
        var x = T(xinit)
        var v = T(speed)
        var lam = T(0)
        let e0 = 0.5 * float64(v) * float64(v) + 0.5 * float64(k) * max(0.0, float64(x)) * max(0.0, float64(x))
        for s in 0 ..< 480:
          # Warm start with the previous impulse.
          v -= lam
          let x0 = x
          var first = T(0)
          for it in 0 ..< 2:
            let nl = elastic(x0, v, k, c, T(1), lam, h, law)
            setLam(v, lam, nl, T(1))
            minImp = min(minImp, float64(lam))
            if it == 0: first = lam else: maxIterDiff = max(maxIterDiff, abs(float64(lam-first)))
          if s == 0 and speed == 100.0 and xinit == -0.01: firstFast = float64(lam)
          x += h * v
          let e = 0.5 * float64(v) * float64(v) + 0.5 * float64(k) * max(0.0, float64(x)) * max(0.0, float64(x))
          worstRise = max(worstRise, (e-e0)/max(e0, 1e-12))
          if speed == 100.0: maxXfast = max(maxXfast, float64(x))
        inc catches
    echo &"sweep {law}: cases={catches} worstRelativeEnergyRise={worstRise:.6e} minImpulse={minImp:.3f} secondIterChange={maxIterDiff:.3e} firstImpulse100mps={firstFast:.6f} maxX100mps={maxXfast:.6f}"

  # Returning toward slack from a stretched state; also test stale warm starts.
  for law in DampLaw:
    let x = T(0.001)
    var v = T(-2)
    var lam = T(0)
    let nl = elastic(x, v, k, c, T(1), lam, h, law)
    setLam(v, lam, nl, T(1))
    var v2 = T(-2)
    var warmLam = T(0.3)
    v2 -= warmLam
    let nl2 = elastic(T(-0.01), v2, k, c, T(1), warmLam, h, law)
    setLam(v2, warmLam, nl2, T(1))
    echo &"release {law}: impulse={float64(lam):.8f} v={float64(v):.6f}; stale warm release impulse={float64(warmLam):.8f} v={float64(v2):.6f}"

  # Elastic row plus a hard maximum length at 0.02 m, separately accumulated.
  block:
    var x = T(-0.1)
    var v = T(5)
    var le, lh = T(0)
    var maxX = -1e9
    var maxLh = 0.0
    for s in 0 ..< 240:
      let x0 = x
      le = T(0); lh = T(0)
      for it in 0 ..< 4:
        let ne = elastic(x0, v, k, T(5), T(1), le, h, endGated)
        setLam(v, le, ne, T(1))
        let nh = hard(x0 - T(0.02), v, T(1), lh, h, true, T(1))
        setLam(v, lh, nh, T(1))
      x += h * v
      maxX = max(maxX, float64(x))
      maxLh = max(maxLh, float64(lh))
    echo &"two rows: maxX={maxX:.8f} maxHardImpulse={maxLh:.6f} finalX={float64(x):.6f}"

type
  WrapMode = enum shortest, windingSide, dotSide, persistent
  Wrap[T] = object
    len: T
    wrapped: bool
    dir: int
    gradA, mid: Vec3[T]
    fallback: bool

func ang[T](a, b, n: Vec3[T]): T =
  arctan2(dot(cross(a, b), n), dot(a, b))

proc spherePath[T](a, b, side: Vec3[T]; r: T; mode: WrapMode;
                   prevMid = zeroVec3[T](); hasPrev = false; historyFirst = false): Wrap[T] =
  let ra = length(a)
  let rb = length(b)
  let d = b - a
  let dd = lengthSq(d)
  var t = T(0)
  if dd > T(0): t = clamp(-dot(a, d) / dd, T(0), T(1))
  let clear = length(a + d * t) >= r
  let e1 = a / ra
  let ph = arctan2(length(cross(a, b)), dot(a, b))
  var cr = cross(e1, b / rb)
  let tol = when T is float32: T(1e-5) else: T(1e-10)
  var e2: Vec3[T]
  var fallback = false
  if length(cr) > tol:
    e2 = cross(normalize(cr), e1)
  else:
    fallback = true
    # Prefer the side site, then history, then a deterministic axis.
    var cand = zeroVec3[T]()
    if historyFirst and hasPrev:
      cand = prevMid - e1 * dot(prevMid, e1)
    if length(cand) <= T(1e-6) and mode in {windingSide, dotSide}:
      cand = side - e1 * dot(side, e1)
    if length(cand) <= T(1e-6) and hasPrev:
      cand = prevMid - e1 * dot(prevMid, e1)
    if length(cand) <= T(1e-6):
      var ax = v3[T](0, 0, 1)
      if abs(e1.z) > T(0.9): ax = v3[T](1, 0, 0)
      cand = cross(e1, ax)
    e2 = normalize(cand)

  let ba = arccos(clamp(r / ra, T(-1), T(1)))
  let bb = arccos(clamp(r / rb, T(-1), T(1)))
  let n = cross(e1, e2)
  var dir = 1
  let sp = e1 * dot(side, e1) + e2 * dot(side, e2)
  if mode in {windingSide, dotSide} and length(sp) > T(1e-6):
    if mode == dotSide:
      dir = if dot(side, e2) < T(0): -1 else: 1
    else:
      var a1 = ang(e1, sp, n)
      var a2 = ang(sp, e1 * cos(ph) + e2 * sin(ph), n)
      let om = a1 + a2
      dir = if abs(om - ph) < T(PI): 1 else: -1
  elif mode == persistent and hasPrev and not clear:
    let mp = e1 * cos((ph) / T(2)) + e2 * sin(ph / T(2))
    let am = (ph - T(2) * T(PI)) / T(2)
    let mm = e1 * cos(am) + e2 * sin(am)
    dir = if dot(mm, prevMid) > dot(mp, prevMid): -1 else: 1

  var arc = if dir > 0: ph - ba - bb else: T(2) * T(PI) - ph - ba - bb
  if dir > 0 and clear:
    arc = T(0)
  result.fallback = fallback
  if arc > T(0):
    let start = if dir > 0: ba else: -ba
    let finish = start + T(dir) * arc
    let ta = (e1 * cos(start) + e2 * sin(start)) * r
    let middle = (start + finish) / T(2)
    result.len = sqrt((ra-r)*(ra+r)) + sqrt((rb-r)*(rb+r)) + r * arc
    result.wrapped = true
    result.dir = dir
    result.gradA = -normalize(ta - a)
    result.mid = (e1 * cos(middle) + e2 * sin(middle)) * r
  else:
    result.len = length(d)
    result.wrapped = false
    result.dir = 0
    result.gradA = if length(d) > T(0): -normalize(d) else: zeroVec3[T]()
    result.mid = zeroVec3[T]()

proc wrapProbe[T]() =
  echo "=== wrapping ", $T, " ==="
  let r = T(0.5)
  # Antipodal sweep: B crosses B = +X through z = 0.
  for mode in [shortest, persistent, windingSide, dotSide]:
    let a = v3[T](-1, 0, 0)
    let side = v3[T](0, 0.8, 0.6)
    var prev: Wrap[T]
    var maxL, maxG = 0.0
    for i in 0 .. 200:
      let t = 0.2 - 0.4 * float(i) / 200.0
      let b = v3[T](sqrt(1.0-t*t), t, 0)
      let p = spherePath(a, b, side, r, mode, prev.mid, i > 0 and prev.wrapped)
      if i > 0:
        maxL = max(maxL, abs(float64(p.len-prev.len)))
        maxG = max(maxG, float64(length(p.gradA-prev.gradA)))
      prev = p
    echo &"antipodal {mode}: maxLengthStep={maxL:.6f} maxGradStep={maxG:.6f}"

  block:
    let a = v3[T](-1, 0, 0)
    let side = v3[T](0, 0.8, 0.6)
    var prev: Wrap[T]
    var maxG = 0.0
    for i in 0 .. 200:
      let t = 0.2 - 0.4 * float(i) / 200.0
      let b = v3[T](sqrt(1.0-t*t), t, 0)
      let p = spherePath(a, b, side, r, windingSide, prev.mid, i > 0 and prev.wrapped, true)
      if i > 0: maxG = max(maxG, float64(length(p.gradA-prev.gradA)))
      prev = p
    echo &"antipodal windingSide history-first: maxGradStep={maxG:.6f}"

  # Endpoint B moves around the sphere; A is fixed. Includes lift-off regions.
  # Exclude coincident endpoints at 0 and 360 degrees, whose gradient is undefined.
  for mode in [shortest, windingSide, dotSide]:
    let a = v3[T](1, 0, 0)
    let side = v3[T](-1, 1, 0.7)
    var prev: Wrap[T]
    var maxL, maxG = 0.0
    var at = 0.0
    var wrapped = 0
    var jumps = 0
    for i in 1 .. 719:
      let th = T(float(i) * PI / 360.0)
      let b = vec3(cos(th), sin(th), T(0))
      let p = spherePath(a, b, side, r, mode)
      if p.wrapped: inc wrapped
      if i > 1:
        let dl = abs(float64(p.len-prev.len))
        if dl > maxL:
          maxL = dl
          at = float(i)*0.5
        if dl > 0.05: inc jumps
        maxG = max(maxG, float64(length(p.gradA-prev.gradA)))
      prev = p
    echo &"orbit {mode}: wrapped={wrapped}/719 maxLengthStep={maxL:.6f} atDeg={at:.1f} jumps>0.05={jumps} maxGradStep={maxG:.6f}"

  # Clear straight segment; side site on the same side.
  block:
    let a = v3[T](-1, 0.7, 0)
    let b = v3[T](1, 0.7, 0)
    for sz in [0.0, 1.0, 5.0]:
      let side = v3[T](0, 1, sz)
      let p = spherePath(a, b, side, r, windingSide)
      let q = spherePath(a, b, -side, r, windingSide)
      echo &"clear segment side z={sz:.1f}: same-side wrapped={p.wrapped} len={float64(p.len):.6f}; opposite wrapped={q.wrapped} len={float64(q.len):.6f}"
    let p0 = spherePath(a, b, v3[T](0, 0, 1), r, windingSide)
    echo &"perpendicular side: wrapped={p0.wrapped} len={float64(p0.len):.6f}"
    let a2 = v3[T](-1, 0, 0)
    let b2 = v3[T](1, 0, 0)
    let p1 = spherePath(a2, b2, v3[T](0, 0, 1), r, windingSide)
    let p2 = spherePath(a2, a2, v3[T](0, 1, 0), r, windingSide)
    let p3 = spherePath(b2, a2, v3[T](0, 1, 0), r, windingSide)
    let p4 = spherePath(a2, b2, v3[T](0, 1, 0), r, windingSide)
    echo &"exact antipodal: fallback={p1.fallback} len={float64(p1.len):.6f} mid=({float64(p1.mid.x):.3f},{float64(p1.mid.y):.3f},{float64(p1.mid.z):.3f})"
    echo &"coincident endpoints: wrapped={p2.wrapped} len={float64(p2.len):.6f}; reversed antipodal lengths={float64(p3.len):.6f},{float64(p4.len):.6f}"

  # Out-of-plane side site: compare projected winding against an alternative
  # constructed from a side site whose axial component varies.
  block:
    let a = v3[T](-1, 0.1, 0)
    let b = v3[T](1, -0.1, 0)
    var prev = spherePath(a, b, v3[T](0, -1, 0), r, windingSide)
    var maxG = 0.0
    for i in 1 .. 200:
      let th = -PI/2 + PI * float(i) / 200.0
      let side = v3[T](0, sin(th), cos(th))
      let p = spherePath(a, b, side, r, windingSide)
      maxG = max(maxG, float64(length(p.gradA-prev.gradA)))
      prev = p
    echo &"antipodal moving side site through plane normal: maxGradStep={maxG:.6f}"
  block:
    let a = v3[T](-1, 0.1, 0)
    let b = v3[T](1, 0.2, 0)
    var prev = spherePath(a, b, v3[T](0, -1, 0), r, windingSide)
    var maxG = 0.0
    for i in 1 .. 200:
      let th = -PI/2 + PI * float(i) / 200.0
      let side = v3[T](0, sin(th), cos(th))
      let p = spherePath(a, b, side, r, windingSide)
      maxG = max(maxG, float64(length(p.gradA-prev.gradA)))
      prev = p
    echo &"nonantipodal moving side site through plane normal: maxGradStep={maxG:.6f}"

proc artChain[T](floating: bool): Articulation[T] =
  result = initArticulation[T](floatingBase = floating)
  for i in 0 ..< 3:
    var x = identitySpatialTransform[T]()
    if i > 0: x.r = v3[T](0.5, 0, 0)
    let kind = if i == 0 and not floating: ajFixed else: ajRevolute
    let idx = result.addLink(defaultArtLinkDef[T](int32(i-1), kind, T(1),
      diagonalInertia(T(0.02), T(0.02), T(0.02)), xTree = x,
      axis = v3[T](0, 0, 1), com = v3[T](0.25, 0, 0)))
    discard idx
  result.q[0] = if floating: T(0.2) else: T(0)
  let last = result.q.len-1
  result.q[last] = T(0.7)
  result.q[last-1] = T(0.4)
  result.finalizeArticulation()
  result.forwardKinematics()

proc artProbe[T]() =
  echo "=== articulation ", $T, " ==="
  for floating in [false, true]:
    let links = [0, 1, 2]
    let locals = [v3[T](0.1, 0.1, 0), v3[T](0.3, -0.1, 0), v3[T](0.45, 0.0, 0)]
    proc pts(a: Articulation[T]): array[3, Vec3[T]] =
      for i in 0 ..< 3:
        result[i] = transformPoint(linkWorldTransform(a, links[i]), locals[i])
    proc grads(a: Articulation[T]): tuple[len: T, g: array[3, Vec3[T]]] =
      let p = pts(a)
      let u0 = normalize(p[1]-p[0])
      let u1 = normalize(p[2]-p[1])
      result.len = length(p[1]-p[0]) + length(p[2]-p[1])
      result.g = [-u0, u0-u1, u1]
    var art = artChain[T](floating)
    var baseAcc = zeroSpatialVec[T]()
    var ddq = newSeq[T](art.nV)
    computeAba(art, zeroVec3[T](), baseAcc, ddq)
    let p = pts(art)
    let gr = grads(art)
    var buf = newSeq[SpatialVec[T]](3)
    var coupled = T(0)
    var diagonal = T(0)
    var wrenches: array[3, SpatialVec[T]]
    for i in 0 ..< 3:
      wrenches[i] = worldPointWrenchInLink(art, i, p[i], gr.g[i])
      queryFullTreeImpulseResponse(art, i, wrenches[i], buf)
      for j in 0 ..< 3:
        let wj = worldPointWrenchInLink(art, j, p[j], gr.g[j])
        let term = dot(wj, buf[j])
        coupled += term
        if i == j: diagonal += term

    var hardArt = art
    # Give the chain an initial lengthening disturbance.
    let before0 = art.dq[art.dq.len-1]
    hardArt.dq[hardArt.dq.len-1] = before0 - T(2)
    hardArt.recomputeLinkVelocities()
    proc rate(a: Articulation[T]): T =
      let p = pts(a)
      let g = grads(a)
      for i in 0 ..< 3:
        result += dot(g.g[i], linkWorldPointVel(a, i, p[i]))
    var diagArt = hardArt
    let r0 = rate(hardArt)
    for which in 0 .. 1:
      if which == 0:
        let lam = max(T(0), r0 / coupled)
        for i in 0 ..< 3:
          hardArt.applyImpulseFullTree(i, spatialVec(wrenches[i].ang * -lam, wrenches[i].lin * -lam))
        echo &"floating={floating} Wcoupled={float64(coupled):.6f} Wdiagonal={float64(diagonal):.6f} rate before={float64(r0):.6f} coupled after={float64(rate(hardArt)):.6f}"
      else:
        let lam = max(T(0), r0 / diagonal)
        for i in 0 ..< 3:
          diagArt.applyImpulseFullTree(i, spatialVec(wrenches[i].ang * -lam, wrenches[i].lin * -lam))
        echo &"floating={floating} diagonal after={float64(rate(diagArt)):.6f}"

    # Elastic bilateral spring toward the initial length, zero gravity.
    var sim = hardArt
    let h = T(1)/T(240)
    let rest = gr.len
    let k = T(100)
    proc energy(a: var Articulation[T]): float64 =
      let e = computeEnergyAndMomentum(a, zeroVec3[T]())
      let c = float64(grads(a).len - rest)
      float64(e.ke) + 0.5 * float64(k) * c * c
    let e0 = energy(sim)
    var emin = e0
    var emax = e0
    for s in 0 ..< 240:
      computeAba(sim, zeroVec3[T](), baseAcc, ddq, dtImplicit=h)
      if sim.floatingBase: sim.baseVel = sim.baseVel + baseAcc*h
      for j in 0 ..< sim.nV: sim.dq[j] += ddq[j]*h
      sim.recomputeLinkVelocities()
      let pp = pts(sim)
      let gg = grads(sim)
      var ww: array[3, SpatialVec[T]]
      for i in 0 ..< 3: ww[i] = worldPointWrenchInLink(sim, i, pp[i], gg.g[i])
      var w = T(0)
      for i in 0 ..< 3:
        queryFullTreeImpulseResponse(sim, i, ww[i], buf)
        for j in 0 ..< 3: w += dot(ww[j], buf[j])
      let c = gg.len-rest
      let d = h*h*k
      let lam = (h*k*c + d*rate(sim))/(T(1)+d*w)
      for i in 0 ..< 3:
        sim.applyImpulseFullTree(i, spatialVec(ww[i].ang * -lam, ww[i].lin * -lam))
      integrateArticulationPositions(sim, h)
      let e = energy(sim)
      emin = min(emin,e); emax=max(emax,e)
    echo &"floating={floating} elastic 1 s: initialEnergy={e0:.6f} min={emin:.6f} max={emax:.6f} final={energy(sim):.6f}"

func hingeAngle[T](w: PhysicsWorld[T]; j: JointDef[T]): T =
  let qa = w.bodyRot(j.bodyA)
  let qb = w.bodyRot(j.bodyB)
  let ax = normalize(rotate(qa, j.localAxisA))
  let a = normalize(rotate(qa, j.localRefA))
  let b = normalize(rotate(qb, j.localRefB))
  arctan2(dot(cross(a,b),ax), dot(a,b))

proc liveProbe[T]() =
  echo "=== live world ", $T, " ==="
  let h = T(1)/T(240)
  let z = zeroVec3[T]()
  # External tendon impulses around a real PhysicsWorld step. This is a
  # split prototype; it cannot insert iterations into the engine's TGS loop.
  for hardCable in [false, true]:
    var cfg = defaultSolverConfig[T]()
    cfg.substeps = 1
    var w = initWorld[T](cfg)
    let floor = w.createBoxBody(v3[T](2, 0.5, 2), v3[T](0, -1.7, 0), mass=T(0), kind=btStatic)
    discard floor
    let m = T(2)
    let b = w.createSphereBody(T(0.1), v3[T](0,-1,0), mass=m)
    var lam = T(0)
    var rest = T(1)
    var suspLen, suspTen, floorLen, floorTen = 0.0
    var minGap = 1e9
    for phase in 0 ..< 3:
      for s in 0 ..< 720:
        if phase == 1 and s < 240: rest += T(0.4)/T(240)
        if phase == 2 and s < 240: rest -= T(0.4)/T(240)
        let p = w.bodyPos(b)
        let l = length(p)
        let u = p/l
        let vp = dot(w.bodyLinVel(b),u) + dot(cfg.gravity*h,u)
        # Reuse previous impulse for warm starting.
        var v = vp - lam/m
        for it in 0 ..< 2:
          let nl =
            if hardCable: hard(l-rest, v, T(1)/m, lam, h, true, T(0.2))
            else: elastic(l-rest, v, T(200), T(20), T(1)/m, lam, h, endGated)
          setLam(v, lam, nl, T(1)/m)
        discard w.setBodyLinVel(b, w.bodyLinVel(b) - u*(vp-v))
        w.step(h)
        minGap=min(minGap,float64(w.bodyPos(b).y - T(-1.1)))
      let l = float64(length(w.bodyPos(b)))
      if phase == 0:
        suspLen=l; suspTen=float64(lam/h)
      elif phase == 1:
        echo &"hard={hardCable} suspended: length={suspLen:.6f} tension={suspTen:.4f}"
        floorLen=l; floorTen=float64(lam/h)
        echo &"hard={hardCable} lowered: length={floorLen:.6f} tension={floorTen:.4f} minFloorGap={minGap:.6f}"
      else:
        echo &"hard={hardCable} raised: length={l:.6f} tension={float64(lam/h):.4f}"

  # Hinge driven by the existing velocity motor in both directions.
  for direction in [1, -1]:
    var cfg=defaultSolverConfig[T]()
    cfg.gravity=z
    var w=initWorld[T](cfg)
    let a=w.createSphereBody(T(0.1),z,mass=T(0),kind=btStatic,collisionMask=0'u32)
    let b=w.createSphereBody(T(0.1),z,mass=T(1),collisionMask=0'u32)
    var jd=hingeJointDef(a,b,z,z,v3[T](0,0,1),v3[T](0,0,1),
      enableMotor=true,motorMode=jmmVelocity,motorSpeed=T(direction*4),maxMotorTorque=T(10))
    let jh=w.addJoint(jd)
    jd=w.joints[int(jh.index)].def
    var prev=hingeAngle(w,jd)
    var unwrapped=prev
    for s in 0 ..< 120:
      w.step(T(1)/T(60))
      let now=hingeAngle(w,jd)
      var delta=now-prev
      if delta > T(PI): delta -= T(2*PI)
      if delta < -T(PI): delta += T(2*PI)
      unwrapped += delta
      prev=now
    echo &"hinge direction={direction}: wrapped={float64(prev):.6f} unwrapped={float64(unwrapped):.6f} omegaZ={float64(w.bodyAngVel(b).z):.6f}"

  # Prismatic motor and the exact derivative under an off-axis displacement.
  block:
    var cfg=defaultSolverConfig[T]()
    cfg.gravity=z
    var w=initWorld[T](cfg)
    let a=w.createSphereBody(T(0.1),z,mass=T(0),kind=btStatic,collisionMask=0'u32)
    let b=w.createSphereBody(T(0.1),z,mass=T(1),collisionMask=0'u32)
    let jd=prismaticJointDef(a,b,z,z,v3[T](1,0,0),enableMotor=true,
      motorMode=jmmVelocity,motorSpeed=T(1),maxMotorForce=T(10))
    let jh=w.addJoint(jd)
    for s in 0 ..< 30: w.step(T(1)/T(60))
    let def=w.joints[int(jh.index)].def
    let ax=normalize(rotate(w.bodyRot(a)*def.localFrameA,v3[T](1,0,0)))
    echo &"prismatic: position=({float64(w.bodyPos(b).x):.6f},{float64(w.bodyPos(b).y):.6f},{float64(w.bodyPos(b).z):.6f}) s={float64(dot(w.bodyPos(b)-w.bodyPos(a),ax)):.6f}"
    let d=v3[T](0.3,0.2,0)
    let aaxis=v3[T](1,0,0)
    let omega=v3[T](0,0,1)
    let eps=when T is float32: T(0.002) else: T(0.00001)
    let qp=quatFromAxisAngle(omega,eps)
    let qm=quatFromAxisAngle(omega,-eps)
    let fd=(dot(d,rotate(qp,aaxis))-dot(d,rotate(qm,aaxis)))/(T(2)*eps)
    let exact=dot(cross(aaxis,d),omega)
    echo &"prismatic off-axis angular derivative: finiteDifference={float64(fd):.6f} exact={float64(exact):.6f} existingAnchorTerm=0"

  # Checkpoint round trip of the live world.
  block:
    var w=initWorld[T]()
    let b=w.createSphereBody(T(0.1),v3[T](0,1,0))
    var cp=initWorldCheckpoint[T]()
    let saved=w.saveCheckpoint(cp)
    w.step(T(1)/T(60))
    let first=w.worldStateHash()
    let restored=w.restoreCheckpoint(cp)
    w.step(T(1)/T(60))
    echo &"checkpoint: saved={saved} restored={restored} replayEqual={first == w.worldStateHash()} y={float64(w.bodyPos(b).y):.6f}"

proc muscleProbe[T]() =
  echo "=== muscle ", $T, " ==="
  let h=T(1)/T(240)
  let f0=T(500)
  let vmax=T(2)
  let aa=T(0.25)
  proc fv(v: T): T =
    let s = -v
    if s >= vmax: return T(0)
    if s >= T(0): return (vmax-s)/(vmax+s/aa)
    let e = -s
    T(1)+T(0.4)*e/(e+vmax/T(4))
  for implicit in [false,true]:
    var v=T(0)
    var minV=0.0
    for s in 0 ..< 20:
      let f=f0*fv(v)
      var lam=h*f
      if implicit:
        let eps=when T is float32: T(0.001) else: T(0.00001)
        let slope=max(T(0),f0*(fv(v+eps)-fv(v-eps))/(T(2)*eps))
        lam=max(T(0),h*f/(T(1)+h*slope*T(10)))
      v -= lam*T(10) # mass 0.1 kg
      minV=min(minV,float64(v))
    echo &"implicit={implicit}: final shortening speed={float64(-v):.6f} max shortening speed={-minV:.6f}"

proc runAll[T]() =
  tgsProbe[T]()
  chainRelaxProbe[T]()
  dampingProbe[T]()
  wrapProbe[T]()
  artProbe[T]()
  liveProbe[T]()
  muscleProbe[T]()

stdout.flushFile()
runAll[float64]()
runAll[float32]()
