## Cycle 292 research probe: analytic sphere/cylinder tendon wrapping and
## projected implicit tension solve. Standalone; does not modify the engine.
## Run: nim c -r --hints:off -o:/tmp/s74/cycle292_tendon_probe vault/prototypes/cycle292_tendon_probe.nim
import std/[math, strformat, random]

type
  V[T] = array[3, T]
  M[T] = array[3, V[T]]
  Kind = enum sphere, cylinder
  Path[T] = object
    length: T
    wrapped: bool
    arc: T
    gA, gB, gC, rotC: V[T]

proc add[T](a, b: V[T]): V[T] = [a[0]+b[0], a[1]+b[1], a[2]+b[2]]
proc sub[T](a, b: V[T]): V[T] = [a[0]-b[0], a[1]-b[1], a[2]-b[2]]
proc mul[T](a: V[T], s: T): V[T] = [a[0]*s, a[1]*s, a[2]*s]
proc dot[T](a, b: V[T]): T = a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
proc cross[T](a, b: V[T]): V[T] =
  [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
proc norm[T](a: V[T]): T = sqrt(dot(a, a))
proc unit[T](a: V[T]): V[T] =
  let n = norm(a)
  if n == T(0): [T(0), T(0), T(0)] else: mul(a, T(1)/n)

proc rotate[T](v, w: V[T]): V[T] =
  let th = norm(w)
  if th == T(0): return v
  let k = mul(w, T(1)/th)
  add(add(mul(v, cos(th)), mul(cross(k, v), sin(th))), mul(k, dot(k, v)*(T(1)-cos(th))))

proc toLocal[T](v: V[T], basis: M[T]): V[T] =
  [dot(v, basis[0]), dot(v, basis[1]), dot(v, basis[2])]
proc toWorld[T](v: V[T], basis: M[T]): V[T] =
  add(add(mul(basis[0], v[0]), mul(basis[1], v[1])), mul(basis[2], v[2]))

proc eval[T](kind: Kind, a, b, c: V[T], basis: M[T], r: T, side: int = 0): Path[T] =
  let A = toLocal(sub(a, c), basis)
  let B = toLocal(sub(b, c), basis)
  var p = A
  var q = B
  var dz = T(0)
  if kind == cylinder:
    p[2] = 0; q[2] = 0
    dz = B[2]-A[2]
  let ra = norm(p)
  let rb = norm(q)
  doAssert ra > r and rb > r, "endpoint inside wrapping object"
  let d = sub(q, p)
  let dd = dot(d, d)
  var t = T(0)
  if dd > 0: t = clamp(-dot(p, d)/dd, T(0), T(1))
  let intersects = norm(add(p, mul(d, t))) < r
  let e1 = unit(p)
  let ph = arctan2(norm(cross(p, q)), dot(p, q))
  var n = cross(p, q)
  if norm(n) <= T(1e-12)*ra*rb or norm(n) == 0:
    # Deterministic fallback for coincident or antipodal directions.
    var ax: V[T] = [T(0), T(0), T(1)]
    if kind == sphere and abs(e1[2]) > T(0.9): ax = [T(1), T(0), T(0)]
    n = cross(e1, ax)
  let e2 = cross(unit(n), e1)
  let preferred = side
  var arc = T(0)
  var sign = T(1)
  if preferred < 0:
    sign = -1
    arc = T(2)*T(PI)-ph-arccos(clamp(r/ra, T(-1), T(1)))-arccos(clamp(r/rb, T(-1), T(1)))
  elif preferred > 0 or intersects:
    arc = ph-arccos(clamp(r/ra, T(-1), T(1)))-arccos(clamp(r/rb, T(-1), T(1)))

  var ga, gb: V[T]
  if arc > 0:
    let ba = arccos(clamp(r/ra, T(-1), T(1)))
    let bb = arccos(clamp(r/rb, T(-1), T(1)))
    let angA = sign*ba
    let angB = if sign > 0: ph-bb else: -(T(2)*T(PI)-ph)+bb
    let ta = mul(add(mul(e1, cos(angA)), mul(e2, sin(angA))), r)
    let tb = mul(add(mul(e1, cos(angB)), mul(e2, sin(angB))), r)
    let s = sqrt((ra-r)*(ra+r)) + sqrt((rb-r)*(rb+r)) + r*arc
    let l = sqrt(s*s+dz*dz)
    var ua = mul(unit(sub(ta, p)), s/l)
    var ub = mul(unit(sub(tb, q)), s/l)
    ua[2] += dz/l
    ub[2] -= dz/l
    ga = mul(ua, T(-1)); gb = mul(ub, T(-1))
    result.length = l
    result.wrapped = true
    result.arc = arc
  else:
    let ab = sub(B, A)
    result.length = norm(ab)
    gb = unit(ab)
    ga = mul(gb, T(-1))
  result.gA = toWorld(ga, basis)
  result.gB = toWorld(gb, basis)
  result.gC = mul(add(result.gA, result.gB), T(-1))
  result.rotC = mul(add(cross(sub(a,c), result.gA), cross(sub(b,c), result.gB)), T(-1))

proc identity[T](): M[T] =
  [[T(1),T(0),T(0)], [T(0),T(1),T(0)], [T(0),T(0),T(1)]]

proc up[T](v: V[T]): V[float64] = [float64(v[0]),float64(v[1]),float64(v[2])]
proc down[T](v: V[float64]): V[T] = [T(v[0]),T(v[1]),T(v[2])]
proc rv(rng: var Rand, lo, hi: float64): V[float64] =
  [rng.rand(lo..hi), rng.rand(lo..hi), rng.rand(lo..hi)]

proc checkGeometry[T]() =
  var rng = initRand(292)
  var maxL, maxG = 0.0
  var wrapped, straight = 0
  let eps = 1e-6
  for i in 0..<600:
    let kind = if i mod 2 == 0: sphere else: cylinder
    let side = if i mod 5 == 0: -1 else: 0
    var a = rv(rng,-1.5,1.5)
    var b = rv(rng,-1.5,1.5)
    if i mod 3 != 0:
      a[0] = -abs(a[0])-0.4
      b[0] = abs(b[0])+0.4
    let rv0 = rv(rng,-1,1)
    var basis = identity[float64]()
    for j in 0..<3: basis[j] = rotate(basis[j], rv0)
    var c = rv(rng,-0.5,0.5)
    # Add offset so the prototype also checks translation.
    a = add(a,c); b = add(b,c)
    let at = down[T](a); let bt=down[T](b); let ct=down[T](c)
    var basist: M[T]
    for j in 0..<3: basist[j]=down[T](basis[j])
    let r=T(0.3)
    # Round-trip inputs for the reference derivatives.
    a=up(at); b=up(bt); c=up(ct)
    for j in 0..<3: basis[j]=up(basist[j])
    var inside=false
    for pt in [a,b]:
      var d=sub(pt,c)
      if kind==cylinder: d=sub(d,mul(basis[2],dot(d,basis[2])))
      if norm(d)<=0.32: inside=true
    if inside: continue
    let p=eval[T](kind,at,bt,ct,basist,r,side)
    let refp=eval[float64](kind,a,b,c,basis,float64(r),side)
    if p.wrapped: inc wrapped else: inc straight
    maxL=max(maxL,abs(float64(p.length)-refp.length)/max(1.0,refp.length))
    let analytic=[up(p.gA),up(p.gB),up(p.gC),up(p.rotC)]
    for group in 0..<4:
      for j in 0..<3:
        var vals: array[2,float64]
        for k in 0..<2:
          var delta: V[float64]=[0.0,0.0,0.0]
          delta[j]=if k==0: eps else: -eps
          var aa=a; var bb=b; var cc=c; var bs=basis
          case group
          of 0: aa=add(aa,delta)
          of 1: bb=add(bb,delta)
          of 2: cc=add(cc,delta)
          else:
            for m in 0..<3: bs[m]=rotate(bs[m],delta)
          vals[k]=eval[float64](kind,aa,bb,cc,bs,float64(r),side).length
        let fd=(vals[0]-vals[1])/(2*eps)
        maxG=max(maxG,abs(fd-analytic[group][j]))
  echo &"geometry {$T}: wrapped={wrapped}, straight={straight}, max relative length error={maxL:.3e}, max gradient/finite-difference error={maxG:.3e}"
  if T is float64:
    doAssert maxG < 1e-4
  else:
    doAssert maxL < 1e-4 and maxG < 5e-3

proc solveImpulse[T](c, jdV, k, damping, w, lambda, h: T, hard=false): T =
  ## Positive lambda is a tensile impulse; it decreases the length rate.
  var dl: T
  if hard:
    dl=(jdV+c/h)/w
  else:
    let den=h*(h*k+damping)
    let compliance=T(1)/den
    dl=(jdV+compliance*(h*k*c-lambda))/(w+compliance)
  let next=max(T(0),lambda+dl)
  result=next-lambda

proc dynamics[T]() =
  let g=T(9.81)
  echo "--- ", $T, " ---"
  block:
    let m=T(2); let k=T(200); let h=T(1)/T(240)
    let c=T(2)*T(0.5)*sqrt(k*m)
    var x=m*g/k+T(0.01)
    var v=T(0)
    var lam=T(0)
    for s in 0..<1440:
      v += h*g
      lam=T(0)
      lam += solveImpulse[T](x,v,k,c,T(1)/m,lam,h)
      v -= lam/m
      x += h*v
    echo &"suspension extension={float64(x):.8f}, analytic={float64(m*g/k):.8f}, velocity={float64(v):.3e}"
    doAssert abs(float64(x)-2*9.81/200)<1e-4

  # Hard Atwood machine; x1 and x2 are downward coordinates.
  block:
    let m1=T(3); let m2=T(2); let h=T(1)/T(240)
    var v1=T(0); var v2=T(0); var lengthError=T(0)
    for s in 0..<240:
      v1 += h*g; v2 += h*g
      let dl=solveImpulse[T](T(0),v1+v2,T(0),T(0),T(1)/m1+T(1)/m2,T(0),h,hard=true)
      v1 -= dl/m1; v2 -= dl/m2
      lengthError += h*(v1+v2)
    echo &"Atwood v1={float64(v1):.6f}, analytic={9.81/5:.6f}, length drift={float64(lengthError):.3e}"
    doAssert abs(float64(v1)-9.81/5)<1e-4

  # Slack then taut catch: free fall 0.2 m, then inelastic stop.
  block:
    let m=T(1); let h=T(1)/T(480)
    var x=T(-0.2); var v=T(0); var maxX=T(-1)
    for s in 0..<480:
      v += h*g
      let dl=solveImpulse[T](x,v,T(0),T(0),T(1)/m,T(0),h,hard=true)
      v -= dl/m
      x += h*v
      maxX=max(maxX,x)
    echo &"catch final x={float64(x):.8f}, v={float64(v):.6f}, max extension={float64(maxX):.3e}"
    doAssert abs(float64(x))<1e-5

  # Stiff elastic tendon: explicit symplectic Euler vs implicit projected solve.
  block:
    let m=T(1); let k=T(1e6); let h=T(1)/T(240)
    var xe=T(0.001); var ve=T(0)
    var xi=T(0.001); var vi=T(0)
    let e0=0.5*float64(k)*0.001*0.001
    var eiMax=0.0
    for s in 0..<120:
      let dl=solveImpulse[T](xi,vi,k,T(0),T(1)/m,T(0),h)
      vi -= dl/m
      xi += h*vi
      let ext=max(0.0,float64(xi))
      let ei=0.5*float64(k)*ext*ext+0.5*float64(m)*float64(vi)*float64(vi)
      eiMax=max(eiMax,ei)
    # Direct two-sided spring only to illustrate explicit stiffness failure.
    for s in 0..<10:
      ve -= h*k*xe/m
      xe += h*ve
    echo &"stiff spring: initial energy={e0:.3e}, implicit max energy={eiMax:.3e}, explicit x after 10 steps={float64(xe):.3e}"
    doAssert eiMax <= e0*(1+1e-4)

proc benchmarks() =
  let g=9.81
  let id=identity[float64]()
  let z: V[float64]=[0.0,0.0,0.0]
  let aa: V[float64]=[-1.0,0.3,0.0]
  let bb: V[float64]=[1.0,0.3,0.0]
  let p=eval[float64](sphere,aa,bb,z,id,0.5,1)
  let q=eval[float64](sphere,aa,bb,z,id,0.5,-1)
  echo &"sphere paths: positive side={p.length:.8f} (arc {p.arc:.6f}), negative side={q.length:.8f} (arc {q.arc:.6f})"
  let c1: V[float64]=[-1.0,0.0,0.0]
  let c2: V[float64]=[1.0,0.0,0.4]
  let cp=eval[float64](cylinder,c1,c2,z,id,0.5,1)
  echo &"cylinder helix length={cp.length:.8f}, arc={cp.arc:.6f}, tangent length={cp.arc*0.5:.8f}"
  let analytic=sqrt(pow(2*sqrt(1.0-0.25)+0.5*(PI-2*arccos(0.5)),2)+0.4*0.4)
  echo &"cylinder closed form={analytic:.8f}"
  doAssert abs(cp.length-analytic)<1e-12

  # Hard catch impulse for m=1 falling 0.2 m.
  let vc=sqrt(2*g*0.2)
  echo &"free-fall catch speed={vc:.6f}, time={sqrt(0.4/g):.6f}, impulse={vc:.6f}"
  echo &"Atwood tension={2*3*2*g/5:.6f}"
  echo &"two free bodies: reduced mass={2*3/5:.6f}, frequency={sqrt(200/(1.2))/(2*PI):.6f} Hz"
  echo &"suspension frequency={sqrt(200.0/2)/(2*PI):.6f} Hz"

  for mu in [0.2,0.4]:
    echo &"capstan mu={mu:.1f}, theta=pi, ratio={exp(mu*PI):.6f}"
  echo &"capstan critical angle for 3:1, mu=0.4: {ln(3.0)/0.4:.6f} rad"
  let act=1-exp(-0.01/0.01)
  echo &"activation after 0.01 s={act:.6f}; after another 0.04 s deactivation={act*exp(-1.0):.6f}"

checkGeometry[float64]()
checkGeometry[float32]()
dynamics[float64]()
dynamics[float32]()
benchmarks()
