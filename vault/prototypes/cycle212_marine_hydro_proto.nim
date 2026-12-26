## Cycle 212 (Slot 0) Live Prototype: 3D Marine Hydrodynamics
## Nonlinear hydrostatics (exact convex clipping), Airy waves, Froude-Krylov pressure,
## sphere added mass, and Cummins radiation memory via Prony state-space.
## Verified in float64 and float32; steady-state allocation audit via -d:nimAllocStats.

import std/[math, strformat]

const
  MaxV = 400
  MaxF = 720
  MaxFV = 64

type
  V3[T: SomeFloat] = object
    x*, y*, z*: T
  Q4[T: SomeFloat] = object
    x*, y*, z*, w*: T
  Face = object
    n: int
    idx: array[MaxFV, int]
  Poly[T: SomeFloat] = object
    nv*, nf*: int
    v*: array[MaxV, V3[T]]
    f*: array[MaxF, Face]

func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`[T: SomeFloat](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func `/`[T: SomeFloat](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x / s, a.y / s, a.z / s)
func dot[T: SomeFloat](a, b: V3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lenSq[T: SomeFloat](a: V3[T]): T {.inline.} = dot(a, a)
func len[T: SomeFloat](a: V3[T]): T {.inline.} = sqrt(lenSq(a))
func norm[T: SomeFloat](a: V3[T]): V3[T] {.inline.} =
  let l = len(a)
  if l > T(0): a / l else: v3(T(0), T(0), T(0))

func q4[T: SomeFloat](x, y, z, w: T): Q4[T] {.inline.} = Q4[T](x: x, y: y, z: z, w: w)
func qaxis[T: SomeFloat](ax: V3[T]; ang: T): Q4[T] {.inline.} =
  let u = norm(ax); let s = sin(ang*T(0.5))
  q4(u.x*s, u.y*s, u.z*s, cos(ang*T(0.5)))
func qrot[T: SomeFloat](q: Q4[T]; v: V3[T]): V3[T] {.inline.} =
  let u = v3(q.x, q.y, q.z)
  let t = cross(u, v) * T(2)
  v + t * q.w + cross(u, t)

proc makeBox[T: SomeFloat](hx, hy, hz: T): Poly[T] =
  result.nv = 8
  var k = 0
  for sy in [T(-1), T(1)]:
    for c in [(T(-1), T(-1)), (T(1), T(-1)), (T(1), T(1)), (T(-1), T(1))]:
      result.v[k] = v3(c[0]*hx, sy*hy, c[1]*hz); inc k
  const faces = [[0,1,2,3],[4,7,6,5],[0,4,5,1],[1,5,6,2],[2,6,7,3],[3,7,4,0]]  # outward CCW
  result.nf = 6
  for i in 0 ..< 6:
    result.f[i].n = 4
    for j in 0 ..< 4: result.f[i].idx[j] = faces[i][j]

proc makeIcoSphere[T: SomeFloat](r: T; sub: int): Poly[T] =
  let t = T((1.0 + sqrt(5.0)) / 2.0)
  var vs: array[MaxV, V3[T]]
  var nv = 0
  for s1 in [T(-1), T(1)]:
    for s2 in [T(-1), T(1)]:
      vs[nv] = v3(T(0), s1, s2*t); inc nv
      vs[nv] = v3(s1, s2*t, T(0)); inc nv
      vs[nv] = v3(s2*t, T(0), s1); inc nv
  var fs: array[MaxF, array[3, int]]
  var nf = 0
  var emin = T(1e30)
  for i in 0 ..< 12:
    for j in i+1 ..< 12:
      emin = min(emin, len(vs[i]-vs[j]))
  for i in 0 ..< 12:
    for j in i+1 ..< 12:
      for k in j+1 ..< 12:
        let a = vs[i]; let b = vs[j]; let c = vs[k]
        if len(a-b) < emin*T(1.001) and len(b-c) < emin*T(1.001) and len(c-a) < emin*T(1.001):
          var tri = [i, j, k]
          if dot(cross(b - a, c - a), a + b + c) < T(0): swap(tri[1], tri[2])
          fs[nf] = tri; inc nf
  for s in 0 ..< sub:
    var nfs = 0
    var newf: array[MaxF, array[3, int]]
    for fi in 0 ..< nf:
      let tri = fs[fi]
      var mid: array[3, int]
      for e in 0 ..< 3:
        let p = vs[tri[e]]; let q = vs[tri[(e+1) mod 3]]
        let m = (p + q) * T(0.5)
        var found = -1
        for vi in 0 ..< nv:
          if lenSq(vs[vi] - m) < T(1e-10) * max(T(1e-30), lenSq(p)): found = vi
        if found < 0:
          vs[nv] = m; found = nv; inc nv
        mid[e] = found
      newf[nfs] = [tri[0], mid[0], mid[2]]; inc nfs
      newf[nfs] = [tri[1], mid[1], mid[0]]; inc nfs
      newf[nfs] = [tri[2], mid[2], mid[1]]; inc nfs
      newf[nfs] = [mid[0], mid[1], mid[2]]; inc nfs
    nf = nfs
    for i in 0 ..< nf: fs[i] = newf[i]
  result.nv = nv
  for i in 0 ..< nv: result.v[i] = norm(vs[i]) * r
  result.nf = nf
  for i in 0 ..< nf:
    result.f[i].n = 3
    for j in 0 ..< 3: result.f[i].idx[j] = fs[i][j]

proc transformPoly[T: SomeFloat](p: Poly[T]; q: Q4[T]; pos: V3[T]): Poly[T] {.noinit.} =
  result.nv = p.nv; result.nf = p.nf
  for i in 0 ..< p.nv: result.v[i] = qrot(q, p.v[i]) + pos
  for i in 0 ..< p.nf: result.f[i] = p.f[i]

type MassProps[T: SomeFloat] = object
  vol*: T
  cen*: V3[T]

func massProps[T: SomeFloat](p: Poly[T]): MassProps[T] =
  var v6 = T(0)
  var c = v3(T(0), T(0), T(0))
  for fi in 0 ..< p.nf:
    let f = p.f[fi]
    let a = p.v[f.idx[0]]
    for j in 1 ..< f.n - 1:
      let b = p.v[f.idx[j]]
      let cc = p.v[f.idx[j+1]]
      let sv = dot(a, cross(b, cc))
      v6 += sv
      c = c + (a + b + cc) * sv
  result.vol = v6 / T(6)
  if abs(v6) > T(0): result.cen = c / (T(4) * v6)

type ClipResult[T: SomeFloat] = object
  p: Poly[T]
  capN: int
  cap: array[MaxFV, V3[T]]
  empty: bool

proc clipSubmerged[T: SomeFloat](src: Poly[T]; n: V3[T]; d: T; result: var ClipResult[T]) {.noinit.} =
  ## Keep dot(n, x) <= d.
  ## Cycle 212 refinement: .noinit. result/locals + compact touched-edge cache replace the
  ## MaxV x MaxV edge table, removing ~1 MB of per-call stack memset/memcpy (bitwise identical).
  result.empty = false
  result.capN = 0
  var dist {.noinit.}: array[MaxV, T]
  var nBelow = 0
  for i in 0 ..< src.nv:
    dist[i] = dot(n, src.v[i]) - d
    if dist[i] <= T(0): inc nBelow
  if nBelow == 0:
    result.empty = true
    return
  if nBelow == src.nv:
    result.p = src
    result.capN = 0
    return
  var outp {.noinit.}: Poly[T]
  outp.nv = 0
  outp.nf = 0
  var remap {.noinit.}: array[MaxV, int]
  for i in 0 ..< src.nv:
    if dist[i] <= T(0):
      remap[i] = outp.nv
      outp.v[outp.nv] = src.v[i]; inc outp.nv
    else:
      remap[i] = -1
  # Compact edge cache: only edges actually crossed by the plane are stored (linear scan).
  var eLo {.noinit.}, eHi {.noinit.}, eIp {.noinit.}: array[MaxFV * 4, int]
  var eN = 0
  var capPts: array[MaxFV, int]
  var capN = 0
  template addCap(ip: int) =
    var seen = false
    for c in 0 ..< capN:
      if capPts[c] == ip: seen = true
    if not seen:
      capPts[capN] = ip; inc capN
  for fi in 0 ..< src.nf:
    let f = src.f[fi]
    var newf: Face
    newf.n = 0
    for j in 0 ..< f.n:
      let ia = f.idx[j]
      let ib = f.idx[(j + 1) mod f.n]
      let da = dist[ia]; let db = dist[ib]
      if da <= T(0):
        newf.idx[newf.n] = remap[ia]; inc newf.n
      if (da < T(0) and db > T(0)) or (da > T(0) and db < T(0)):
        let lo = min(ia, ib); let hi = max(ia, ib)
        var ip = -1
        for e in 0 ..< eN:
          if eLo[e] == lo and eHi[e] == hi: ip = eIp[e]
        if ip < 0:
          let tt = da / (da - db)
          let pnt = src.v[ia] + (src.v[ib] - src.v[ia]) * tt
          ip = outp.nv
          outp.v[outp.nv] = pnt; inc outp.nv
          eLo[eN] = lo; eHi[eN] = hi; eIp[eN] = ip; inc eN
        addCap(ip)
        newf.idx[newf.n] = ip; inc newf.n
    if newf.n >= 3:
      outp.f[outp.nf] = newf; inc outp.nf
  for i in 0 ..< src.nv:
    if dist[i] == T(0):
      addCap(remap[i])
  if capN >= 3:
    var cen = v3(T(0), T(0), T(0))
    for c in 0 ..< capN: cen = cen + outp.v[capPts[c]]
    cen = cen / T(capN)
    var u = cross(n, v3(T(1), T(0), T(0)))
    if lenSq(u) < T(1e-6): u = cross(n, v3(T(0), T(0), T(1)))
    u = norm(u)
    let w = cross(n, u)
    var ang: array[MaxFV, T]
    for c in 0 ..< capN:
      let r = outp.v[capPts[c]] - cen
      ang[c] = arctan2(dot(r, w), dot(r, u))
    for a in 1 ..< capN:
      var b = a
      while b > 0 and ang[b-1] > ang[b]:
        swap(ang[b-1], ang[b]); swap(capPts[b-1], capPts[b]); dec b
    var cf: Face
    cf.n = capN
    for c in 0 ..< capN:
      cf.idx[c] = capPts[c]
      result.cap[c] = outp.v[capPts[c]]
    var nn = v3(T(0), T(0), T(0))
    for c in 1 ..< capN - 1:
      nn = nn + cross(result.cap[c] - result.cap[0], result.cap[c+1] - result.cap[0])
    if dot(nn, n) < T(0):
      for c in 0 ..< capN div 2:
        swap(cf.idx[c], cf.idx[capN-1-c])
        swap(result.cap[c], result.cap[capN-1-c])
    outp.f[outp.nf] = cf; inc outp.nf
    result.capN = capN
  result.p = outp

type SubmProps[T: SomeFloat] = object
  vol: T
  cen: V3[T]
  wpArea: T
  wpCen: V3[T]
  wpIxx, wpIzz, wpIxz: T
  nCap: int

func polygonPlaneProps[T: SomeFloat](pts: array[MaxFV, V3[T]]; n: int; up: V3[T]):
    tuple[area: T, cen: V3[T], ixx, izz, ixz: T] =
  if n < 3: return
  var a2 = T(0)
  var cx = T(0); var cz = T(0)
  let o = pts[0]
  for i in 1 ..< n - 1:
    let p1 = pts[i]; let p2 = pts[i+1]
    let cr = cross(p1 - o, p2 - o)
    let ta = T(0.5) * dot(cr, up)
    a2 += ta
    cx += ta * (o.x + p1.x + p2.x) / T(3)
    cz += ta * (o.z + p1.z + p2.z) / T(3)
  let area = abs(a2)
  if area <= T(0): return
  let gx = cx / a2; let gz = cz / a2
  var ixx = T(0); var izz = T(0); var ixz = T(0)
  for i in 1 ..< n - 1:
    let p1 = pts[i]; let p2 = pts[i+1]
    let cr = cross(p1 - o, p2 - o)
    let ta = abs(T(0.5) * dot(cr, up))
    let xs = [o.x, p1.x, p2.x]; let zs = [o.z, p1.z, p2.z]
    ixx += (ta / T(6)) * (xs[0]*xs[0] + xs[1]*xs[1] + xs[2]*xs[2] + xs[0]*xs[1] + xs[1]*xs[2] + xs[2]*xs[0])
    izz += (ta / T(6)) * (zs[0]*zs[0] + zs[1]*zs[1] + zs[2]*zs[2] + zs[0]*zs[1] + zs[1]*zs[2] + zs[2]*zs[0])
    ixz += (ta / T(12)) * (T(2)*(xs[0]*zs[0] + xs[1]*zs[1] + xs[2]*zs[2]) + xs[0]*zs[1] + xs[1]*zs[0] + xs[1]*zs[2] + xs[2]*zs[1] + xs[2]*zs[0] + xs[0]*zs[2] + xs[2]*zs[0])
  let IxxC = izz - area * gz * gz
  let IzzC = ixx - area * gx * gx
  let IxzC = ixz - area * gx * gz
  var cy = T(0)
  for i in 0 ..< n: cy += pts[i].y
  result = (area, v3(gx, cy / T(n), gz), IxxC, IzzC, IxzC)

proc submergedProps[T: SomeFloat](world: Poly[T]; n: V3[T]; d: T): SubmProps[T] {.noinit.} =
  var c {.noinit.}: ClipResult[T]
  clipSubmerged(world, n, d, c)
  result.vol = T(0); result.cen = v3(T(0), T(0), T(0))
  result.wpArea = T(0); result.wpCen = v3(T(0), T(0), T(0))
  result.wpIxx = T(0); result.wpIzz = T(0); result.wpIxz = T(0); result.nCap = 0
  if c.empty: return
  let mp = massProps(c.p)
  result.vol = mp.vol
  result.cen = mp.cen
  result.nCap = c.capN
  if c.capN >= 3:
    let wp = polygonPlaneProps(c.cap, c.capN, n)
    result.wpArea = wp.area
    result.wpCen = wp.cen
    result.wpIxx = wp.ixx
    result.wpIzz = wp.izz
    result.wpIxz = wp.ixz

type Load[T: SomeFloat] = object
  f, tau: V3[T]

proc hydrostaticSurfaceIntegral[T: SomeFloat](sub: Poly[T]; rho, g, waterY: T; refp: V3[T]): Load[T] =
  for fi in 0 ..< sub.nf:
    let f = sub.f[fi]
    let a = sub.v[f.idx[0]]
    for j in 1 ..< f.n - 1:
      let b = sub.v[f.idx[j]]
      let c = sub.v[f.idx[j+1]]
      let cr = cross(b - a, c - a)
      let area = T(0.5) * len(cr)
      let nrm = norm(cr)
      let mids = [(a + b) * T(0.5), (b + c) * T(0.5), (c + a) * T(0.5)]
      for m in mids:
        let p = max(T(0), rho * g * (waterY - m.y))
        let df = nrm * (-p * area / T(3))
        result.f = result.f + df
        result.tau = result.tau + cross(m - refp, df)

func dispersionK[T: SomeFloat](omega, h, g: T): tuple[k: T, iters: int] =
  var k = omega * omega / g
  if h < T(1e30):
    let ks = omega / sqrt(g * h)
    k = max(k, ks)
  var it = 0
  for i in 0 ..< 80:
    var f, df: T
    if h >= T(1e30):
      f = g * k - omega * omega
      df = g
    else:
      let kh = k * h
      let th = tanh(kh)
      f = g * k * th - omega * omega
      df = g * th + g * kh * (T(1) - th * th)
    let dk = f / df
    k -= dk
    inc it
    if abs(dk) <= T(4) * (when T is float32: T(1.1920929e-7) else: T(2.220446049250313e-16)) * k: break
  (k, it)

type WaveComp[T: SomeFloat] = object
  a, omega, k, phase: T
  dir: V3[T]

func wavePressureDyn[T: SomeFloat](w: WaveComp[T]; x: V3[T]; t, depth, rho, g: T): T =
  let th = w.k * dot(w.dir, x) - w.omega * t + w.phase
  let z = min(x.y, T(0))
  let fac = if depth >= T(1e30): exp(w.k * z) else: cosh(w.k * (z + depth)) / cosh(w.k * depth)
  rho * g * w.a * fac * cos(th)

func waveVel[T: SomeFloat](w: WaveComp[T]; x: V3[T]; t, depth: T): V3[T] =
  let th = w.k * dot(w.dir, x) - w.omega * t + w.phase
  let z = min(x.y, T(0))
  var fh, fv: T
  if depth >= T(1e30):
    fh = exp(w.k * z); fv = fh
  else:
    fh = cosh(w.k * (z + depth)) / sinh(w.k * depth)
    fv = sinh(w.k * (z + depth)) / sinh(w.k * depth)
  result = w.dir * (w.omega * w.a * fh * cos(th))
  result.y = w.omega * w.a * fv * sin(th)

func fnv(h: var uint64; x: uint64) =
  for b in 0 ..< 8:
    h = h xor ((x shr (8*b)) and 0xff'u64)
    h = h * 1099511628211'u64
func hashT[T: SomeFloat](h: var uint64; x: T) =
  when T is float32:
    var y = x
    if y == 0'f32: y = 0'f32
    fnv(h, uint64(cast[uint32](y)))
  else:
    var y = x
    if y == 0.0: y = 0.0
    fnv(h, cast[uint64](y))

proc runChecks[T: SomeFloat](tag: string): uint64 =
  let g = T(9.81)
  let rho = T(1000)
  echo "===== ", tag, " ====="
  var H = 14695981039346656037'u64

  block: # C1a axis aligned box
    let box = makeBox[T](T(1.0), T(0.5), T(0.75))
    var maxVolErr = T(0); var maxCenErr = T(0); var maxWpErr = T(0)
    for io in 0 ..< 21:
      let yw = T(-0.5) + T(io) / T(20)
      let sp = submergedProps(box, v3(T(0), T(1), T(0)), yw)
      let hs = clamp(yw + T(0.5), T(0), T(1))
      let vref = T(2.0) * T(1.5) * hs
      maxVolErr = max(maxVolErr, abs(sp.vol - vref) / T(3))
      if hs > T(0): maxCenErr = max(maxCenErr, abs(sp.cen.y - (T(-0.5) + hs / T(2))))
      if hs > T(0) and hs < T(1): maxWpErr = max(maxWpErr, abs(sp.wpArea - T(3.0)) / T(3))
      hashT(H, sp.vol)
    echo &"C1a axis-aligned box clip (21 offsets): maxVolErr={maxVolErr:.3e} maxCenErr={maxCenErr:.3e} maxWpAreaErr={maxWpErr:.3e}"

  block: # C1b rotated split identity
    let box = makeBox[T](T(1.0), T(0.5), T(0.75))
    var maxVolErr = T(0); var maxCenErr = T(0); var maxWp = T(0); var cases = 0
    for iax in 0 ..< 4:
      let axis = case iax
        of 0: v3(T(1), T(0), T(0))
        of 1: v3(T(0), T(0), T(1))
        of 2: norm(v3(T(0.4), T(1), T(0.2)))
        else: norm(v3(T(-0.3), T(0.5), T(1)))
      for ia in 0 ..< 13:
        let ang = T(ia) * T(0.13)
        let q = qaxis(axis, ang)
        let wp = transformPoly(box, q, v3(T(0.3), T(0.2), T(-0.1)))
        let mpt = massProps(wp)
        var ymin = T(1e30); var ymax = T(-1e30)
        for i in 0 ..< wp.nv:
          ymin = min(ymin, wp.v[i].y); ymax = max(ymax, wp.v[i].y)
        for io in 1 ..< 20:
          let yw = ymin + (ymax - ymin) * T(io) / T(20)
          let lo = submergedProps(wp, v3(T(0), T(1), T(0)), yw)
          let hi = submergedProps(wp, v3(T(0), T(-1), T(0)), -yw)
          let vs = lo.vol + hi.vol
          maxVolErr = max(maxVolErr, abs(vs - mpt.vol) / mpt.vol)
          let cmix = (lo.cen * lo.vol + hi.cen * hi.vol) / vs
          maxCenErr = max(maxCenErr, len(cmix - mpt.cen))
          if lo.nCap >= 3 and hi.nCap >= 3:
            maxWp = max(maxWp, abs(lo.wpArea - hi.wpArea) / lo.wpArea)
          inc cases
          hashT(H, lo.vol); hashT(H, lo.cen.y)
    echo &"C1b rotated box split identity ({cases} cases): maxVolErr={maxVolErr:.3e} maxCenMixErr={maxCenErr:.3e} maxWpMismatch={maxWp:.3e}"

  block: # C1c tilted plane through centre
    let a = T(1.0); let b = T(0.5); let c = T(0.75)
    let box = makeBox[T](a, b, c)
    var maxErr = T(0)
    for ip in 0 ..< 9:
      let phi = T(ip) * T(0.05)
      let n = v3(T(0), cos(phi), sin(phi))
      let sp = submergedProps(box, n, T(0))
      maxErr = max(maxErr, abs(sp.vol - T(4) * a * b * c) / (T(8) * a * b * c))
      hashT(H, sp.vol)
    echo &"C1c box cut by tilted plane through centre (half volume): maxRelErr={maxErr:.3e}"

  block: # C2 sphere cap
    let R = T(1)
    for sub in 1 .. 2:
      let sph = makeIcoSphere[T](R, sub)
      let mp = massProps(sph)
      var maxVolErr = T(0); var maxCenErr = T(0)
      var maxSplit = T(0); var maxSplitCen = T(0)
      for io in 1 ..< 20:
        let yw = T(-1) + T(2) * T(io) / T(20)
        let sp = submergedProps(sph, v3(T(0), T(1), T(0)), yw)
        let h = yw + R
        let vref = T(PI) * h * h * (T(3) * R - h) / T(3)
        let y0 = -R; let y1 = -R + h
        let M = T(PI) * ((R*R*(y1*y1 - y0*y0))/T(2) - (y1^4 - y0^4)/T(4))
        let ybar = M / vref
        maxVolErr = max(maxVolErr, abs(sp.vol - vref) / vref)
        maxCenErr = max(maxCenErr, abs(sp.cen.y - ybar))
        let hi = submergedProps(sph, v3(T(0), T(-1), T(0)), -yw)
        maxSplit = max(maxSplit, abs(sp.vol + hi.vol - mp.vol) / mp.vol)
        let cmix = (sp.cen * sp.vol + hi.cen * hi.vol) / (sp.vol + hi.vol)
        maxSplitCen = max(maxSplitCen, len(cmix - mp.cen))
        hashT(H, sp.vol)
      echo &"C2 icosphere sub={sub} nv={sph.nv} nf={sph.nf} V={mp.vol:.6f} (sphere {4.0/3.0*PI:.6f}): cap vol maxRelErr(vs analytic sphere)={maxVolErr:.3e} cen maxAbsErr={maxCenErr:.3e}; poly split identity volErr={maxSplit:.3e} cenErr={maxSplitCen:.3e}"

  block: # C3 surface integral
    let box = makeBox[T](T(1.0), T(0.5), T(0.75))
    var maxF = T(0); var maxT = T(0)
    for ia in 0 ..< 7:
      let q = qaxis(norm(v3(T(0.3), T(0.2), T(1))), T(ia) * T(0.07))
      let wp = transformPoly(box, q, v3(T(0), T(0.1), T(0)))
      for io in 2 ..< 10:
        let yw = T(-0.6) + T(io) * T(0.12)
        var c {.noinit.}: ClipResult[T]
        clipSubmerged(wp, v3(T(0), T(1), T(0)), yw, c)
        if c.empty: continue
        let mp = massProps(c.p)
        if mp.vol <= T(1e-6): continue
        let ld = hydrostaticSurfaceIntegral(c.p, rho, g, yw, v3(T(0), T(0), T(0)))
        let fref = v3(T(0), rho * g * mp.vol, T(0))
        let tref = cross(mp.cen, fref)
        maxF = max(maxF, len(ld.f - fref) / len(fref))
        let tn = len(tref)
        if tn > T(1e-3) * len(fref): maxT = max(maxT, len(ld.tau - tref) / tn)
        else: maxT = max(maxT, len(ld.tau - tref) / len(fref))
    echo &"C3 surface-pressure integral vs Archimedes volume/centroid: maxRelForceErr={maxF:.3e} maxTorqueErr={maxT:.3e}"

  block: # C4 floating box
    let L = T(4); let B = T(2); let Hh = T(1)
    let rhoB = T(500)
    let m = rhoB * L * B * Hh
    let box = makeBox[T](L/2, Hh/2, B/2)
    let dt = T(1) / T(240)
    var y = T(0.3)
    var vy = T(0)
    for s in 0 ..< 240 * 60:
      let wp = transformPoly(box, qaxis(v3(T(0),T(1),T(0)), T(0)), v3(T(0), y, T(0)))
      let sp = submergedProps(wp, v3(T(0), T(1), T(0)), T(0))
      let acc = -g + rho * g * sp.vol / m - T(0.8) * vy
      vy += acc * dt
      y += vy * dt
    let draft = Hh/2 - y
    let draftRef = rhoB / rho * Hh
    echo &"C4a floating box settle: draft={draft:.7f} ref={draftRef:.7f} err={abs(draft-draftRef):.3e} vy={vy:.3e}"
    hashT(H, y)
    y = -draftRef + T(0.02)
    vy = T(0)
    var yPrev = y
    var tPrev = T(0)
    var crossings: array[8, T]
    var nc = 0
    var t = T(0)
    let dt2 = T(1) / T(2400)
    for s in 0 ..< 2400 * 20:
      let wp = transformPoly(box, qaxis(v3(T(0),T(1),T(0)), T(0)), v3(T(0), y, T(0)))
      let sp = submergedProps(wp, v3(T(0), T(1), T(0)), T(0))
      let acc = -g + rho * g * sp.vol / m
      vy += acc * dt2
      y += vy * dt2
      t += dt2
      let d = y
      if yPrev < T(0) and d >= T(0) and nc < 8:
        crossings[nc] = tPrev + dt2 * (-yPrev) / (d - yPrev); inc nc
      yPrev = d; tPrev = t
    let period = if nc >= 3: (crossings[nc-1] - crossings[0]) / T(nc - 1) else: T(0)
    let pref = T(2) * T(PI) / sqrt(rho * g * L * B / m)
    echo &"C4b heave period: measured={period:.6f} analytic={pref:.6f} relErr={abs(period-pref)/pref:.3e} (nc={nc})"
    hashT(H, period)

  block: # C5 metacentre and roll
    let L = T(4); let B = T(2); let Hh = T(1)
    let rhoB = T(500)
    let m = rhoB * L * B * Hh
    let box = makeBox[T](L/2, Hh/2, B/2)
    let draft = T(0.5)
    let sp = submergedProps(box, v3(T(0), T(1), T(0)), T(0))
    let V = sp.vol
    let KB = sp.cen.y - (-Hh/2)
    let KG = Hh/2
    let BM = sp.wpIxx / V
    let GM = KB + BM - KG
    let BMref = B * B / (T(12) * draft)
    echo &"C5a hydrostatics: V={V:.6f} wpArea={sp.wpArea:.6f} wpIxx={sp.wpIxx:.6f} KB={KB:.6f} BM={BM:.6f} (ref {BMref:.6f}) GM={GM:.6f}"
    hashT(H, GM)
    var maxGzErr = T(0); var maxGzWs = T(0)
    for ip in 1 ..< 8:
      let phi = T(ip) * T(0.02)
      let q = qaxis(v3(T(1), T(0), T(0)), phi)
      var lo = T(-1); var hi = T(1)
      for it in 0 ..< 60:
        let mid = T(0.5) * (lo + hi)
        let s2 = submergedProps(transformPoly(box, q, v3(T(0), mid, T(0))), v3(T(0), T(1), T(0)), T(0))
        if s2.vol > V: lo = mid else: hi = mid
      let yc = T(0.5) * (lo + hi)
      let s2 = submergedProps(transformPoly(box, q, v3(T(0), yc, T(0))), v3(T(0), T(1), T(0)), T(0))
      let gpos = v3(T(0), yc, T(0))
      let gz = gpos.z - s2.cen.z
      let gzWall = GM * sin(phi)
      let gzWallSided = sin(phi) * (GM + T(0.5) * BM * tan(phi) * tan(phi))
      maxGzErr = max(maxGzErr, abs(abs(gz) - gzWall))
      maxGzWs = max(maxGzWs, abs(abs(gz) - gzWallSided))
      if ip == 1 or ip == 7:
        echo &"   GZ(phi={phi:.3f}) = {gz:.6f}  GM sin phi = {gzWall:.6f}  vol={s2.vol:.6f}"
    echo &"C5b |GZ| phi<=0.14 rad: maxAbsErr vs GM sin(phi)={maxGzErr:.3e}; vs wall-sided sin(phi)(GM + BM tan^2(phi)/2)={maxGzWs:.3e}"

    let Ixx = m * (Hh*Hh + B*B) / T(12)
    var phi = T(0.05); var om = T(0)
    let dt = T(1) / T(2400)
    var t = T(0); var prev = phi; var tprev = T(0)
    var cr: array[8, T]; var nc = 0
    for s in 0 ..< 2400 * 30:
      let q = qaxis(v3(T(1), T(0), T(0)), phi)
      var lo = T(-1); var hi = T(1)
      for it in 0 ..< 40:
        let mid = T(0.5) * (lo + hi)
        let s2 = submergedProps(transformPoly(box, q, v3(T(0), mid, T(0))), v3(T(0), T(1), T(0)), T(0))
        if s2.vol > V: lo = mid else: hi = mid
      let yc = T(0.5) * (lo + hi)
      let s2 = submergedProps(transformPoly(box, q, v3(T(0), yc, T(0))), v3(T(0), T(1), T(0)), T(0))
      let gpos = v3(T(0), yc, T(0))
      let fb = v3(T(0), rho * g * s2.vol, T(0))
      let tau = cross(s2.cen - gpos, fb)
      om += (tau.x / Ixx) * dt
      phi += om * dt
      t += dt
      if prev < T(0) and phi >= T(0) and nc < 8:
        cr[nc] = tprev + dt * (-prev) / (phi - prev); inc nc
      prev = phi; tprev = t
    let period = if nc >= 3: (cr[nc-1] - cr[0]) / T(nc - 1) else: T(0)
    let pref = T(2) * T(PI) * sqrt(Ixx / (m * g * GM))
    echo &"C5c roll period: measured={period:.6f} analytic={pref:.6f} relErr={abs(period-pref)/pref:.3e} nc={nc} finalPhi={phi:.5f}"
    hashT(H, period)

  block: # C6 dispersion
    var maxRes = T(0); var maxIt = 0
    for h in [T(5), T(20), T(200), T(1e30)]:
      for iw in 0 ..< 8:
        let omega = T(0.3) + T(iw) * T(0.4)
        let (k, it) = dispersionK(omega, h, g)
        let lhs = if h >= T(1e30): g * k else: g * k * tanh(k * h)
        maxRes = max(maxRes, abs(lhs - omega*omega) / (omega*omega))
        maxIt = max(maxIt, it)
        hashT(H, k)
    echo &"C6 Airy dispersion Newton (4 depths x 8 freqs): maxRelResidual={maxRes:.3e} maxIters={maxIt}"

  block: # C7 pressure decay
    let omega = T(1.2)
    let (k, _) = dispersionK(omega, T(1e30), g)
    let wc = WaveComp[T](a: T(0.5), omega: omega, k: k, phase: T(0), dir: v3(T(1), T(0), T(0)))
    var maxErr = T(0)
    for iz in 0 ..< 6:
      let z = -T(iz) * T(0.5)
      let p = wavePressureDyn(wc, v3(T(0), z, T(0)), T(0), T(1e30), rho, g)
      let pref = rho * g * T(0.5) * exp(k * z)
      maxErr = max(maxErr, abs(p - pref))
    let u0 = waveVel(wc, v3(T(0), T(0), T(0)), T(0), T(1e30))
    echo &"C7 deep-water dynamic pressure decay: maxAbsErr={maxErr:.3e}; surface horiz velocity={u0.x:.6f} ref={omega*T(0.5):.6f}; k={k:.6f}"

  block: # C8 Froude-Krylov dynamic pressure on fully submerged box (analytic face integrals)
    let omega = T(0.9)
    let (k, _) = dispersionK(omega, T(1e30), g)
    let amp = T(0.4)
    let wc = WaveComp[T](a: amp, omega: omega, k: k, phase: T(0), dir: v3(T(1), T(0), T(0)))
    let hx = T(0.6); let hy = T(0.4); let hz = T(0.5)
    let yc = T(-2.0)
    let box = transformPoly(makeBox[T](hx, hy, hz), qaxis(v3(T(0), T(1), T(0)), T(0)), v3(T(0), yc, T(0)))
    var maxErr = T(0); var maxF = T(0)
    for it in 0 ..< 12:
      let t = T(it) * T(0.37)
      # numerical: integrate -p_dyn n dS over triangles, 16x16 barycentric quadrature per triangle
      var fn = v3(T(0), T(0), T(0))
      const NQ = 16
      for fi in 0 ..< box.nf:
        let f = box.f[fi]
        let a = box.v[f.idx[0]]
        for jj in 1 ..< f.n - 1:
          let b = box.v[f.idx[jj]]
          let c = box.v[f.idx[jj+1]]
          let cr = cross(b - a, c - a)
          let area = T(0.5) * len(cr)
          let nrm = norm(cr)
          var acc = T(0)
          for iu in 0 ..< NQ:
            for iv in 0 ..< NQ - iu:
              for half in 0 ..< 2:
                var u = (T(iu) + (if half == 0: T(1)/T(3) else: T(2)/T(3))) / T(NQ)
                var v = (T(iv) + (if half == 0: T(1)/T(3) else: T(2)/T(3))) / T(NQ)
                if half == 1 and iu + iv >= NQ - 1: continue
                if u + v >= T(1): continue
                let pnt = a + (b - a) * u + (c - a) * v
                acc += wavePressureDyn(wc, pnt, t, T(1e30), rho, g)
          # count samples
          var cnt = 0
          for iu in 0 ..< NQ:
            for iv in 0 ..< NQ - iu:
              for half in 0 ..< 2:
                let u = (T(iu) + (if half == 0: T(1)/T(3) else: T(2)/T(3))) / T(NQ)
                let v = (T(iv) + (if half == 0: T(1)/T(3) else: T(2)/T(3))) / T(NQ)
                if half == 1 and iu + iv >= NQ - 1: continue
                if u + v >= T(1): continue
                inc cnt
          let pavg = acc / T(cnt)
          fn = fn + nrm * (-pavg * area)
      # analytic: vertical force = rho g a (e^{k yb} - e^{k yt}) * (2 sin(k hx)/k) * (2 hz) * cos(-omega t)
      let yb = yc - hy; let yt = yc + hy
      let fy = rho * g * amp * (exp(k*yb) - exp(k*yt)) * (T(2)*sin(k*hx)/k) * (T(2)*hz) * cos(-omega * t)
      # horizontal force: side faces x = +-hx, normals +-x; p = rho g a e^{ky} cos(k x - omega t)
      # F_x = ∫_{x=-hx} p dA - ∫_{x=+hx} p dA
      let intY = (exp(k*yt) - exp(k*yb)) / k
      let fx = rho * g * amp * intY * (T(2)*hz) * (cos(-k*hx - omega*t) - cos(k*hx - omega*t))
      maxErr = max(maxErr, max(abs(fn.y - fy), abs(fn.x - fx)))
      maxF = max(maxF, max(abs(fy), abs(fx)))
      hashT(H, fn.y)
    echo &"C8 Froude-Krylov on submerged box (12 phases, 16x16 quadrature): maxAbsErr={maxErr:.3e} maxAbsF={maxF:.3f} maxRelErr={maxErr/maxF:.3e}"

  block: # C9 added mass
    let R = T(0.5)
    let mAdded = T(2)/T(3) * T(PI) * rho * R * R * R
    let displaced = T(4)/T(3) * T(PI) * rho * R * R * R
    echo &"C9 sphere added mass = {mAdded:.6f} kg = {mAdded/displaced:.6f} x displaced mass (exact 1/2)"

  block: # C10 Prony
    const NP = 3
    let cc = [T(3.0), T(1.5), T(0.7)]
    let al = [T(0.4), T(1.1), T(2.5)]
    let dt = T(0.01)
    const N = 4000
    var z: array[NP, T]
    var hist: array[N, T]
    var maxErr = T(0)
    var energy = T(0)
    var maxF = T(0)
    for s in 0 ..< N:
      let t = T(s) * dt
      let vel = sin(T(1.7) * t) * exp(-T(0.05) * t) + T(0.3) * sin(T(0.6) * t)
      hist[s] = vel
      var F = T(0)
      for j in 0 ..< NP:
        let e = exp(-al[j] * dt)
        z[j] = e * z[j] + (T(1) - e) / al[j] * cc[j] * vel
        F -= z[j]
      # Exact convolution for velocity held constant (= hist[i]) on [i dt, (i+1) dt);
      # state after step s is at time (s+1) dt.
      var Fc = T(0)
      for i in 0 .. s:
        for j in 0 ..< NP:
          let lagNear = T(s - i) * dt
          let lagFar = T(s - i + 1) * dt
          Fc -= cc[j] / al[j] * (exp(-al[j] * lagNear) - exp(-al[j] * lagFar)) * hist[i]
      if s > 10:
        maxErr = max(maxErr, abs(F - Fc))
        maxF = max(maxF, abs(F))
      energy += -F * vel * dt
      hashT(H, F)
    echo &"C10 Prony state-space vs exact piecewise-constant convolution (N={N}): maxAbsErr={maxErr:.3e} maxAbsF={maxF:.4f} relErr={maxErr/maxF:.3e}; work integral of -F.v = {energy:.6f}"


  block: # C12 sphere added mass: submerged sphere heave decay under gravity, implicit added-mass coupling
    let R = T(0.5)
    let rhoS = T(500)
    let ms = rhoS * T(4) / T(3) * T(PI) * R * R * R
    let ma = T(0.5) * rho * T(4) / T(3) * T(PI) * R * R * R
    let Fg = -(ms - rho * T(4) / T(3) * T(PI) * R * R * R) * g   # net buoyancy (upward)
    let dt = T(1) / T(1000)
    var vImp = T(0); var vNo = T(0)
    for s in 0 ..< 1000:
      # implicit: (m + ma) (v' - v) = Fg dt
      vImp += Fg * dt / (ms + ma)
      vNo += Fg * dt / ms
    let aImp = Fg / (ms + ma); let aNo = Fg / ms
    echo &"C12 submerged sphere (R=0.5, rho_s=500) rise: m={ms:.4f} ma={ma:.4f}; accel with added mass={vImp/T(1):.6f} (analytic {aImp:.6f}, err {abs(vImp-aImp):.3e}); without={vNo:.6f} (analytic {aNo:.6f}); ratio a_with/a_without={vImp/vNo:.6f} (analytic {(ms)/(ms+ma):.6f})"
    hashT(H, vImp)

  block: # C13 floating sphere (neutral half-submerged) heave with constant added mass: period
    let R = T(0.5)
    let Vs = T(4) / T(3) * T(PI) * R * R * R
    let ms = T(0.5) * rho * Vs          # floats half submerged
    let ma = T(0.5) * rho * Vs          # high-frequency sphere limit ~ half displaced mass of full sphere (approx for floating sphere)
    let dt = T(1) / T(4800)
    for useMa in [false, true]:
      let meff = ms + (if useMa: ma else: T(0))
      var y = T(0.01); var vy = T(0)
      var prev = y; var tp = T(0); var t = T(0)
      var cr: array[16, T]; var nc = 0
      for s in 0 ..< 4800 * 12:
        # submerged spherical cap height h = R - y (y = centre height above still water), small amplitude |y| < R
        let h = clamp(R - y, T(0), T(2) * R)
        let vsub = T(PI) * h * h * (T(3) * R - h) / T(3)
        let acc = (-ms * g + rho * g * vsub) / meff
        vy += acc * dt
        y += vy * dt
        t += dt
        if prev < T(0) and y >= T(0) and nc < 16:
          cr[nc] = tp + dt * (-prev) / (y - prev); inc nc
        prev = y; tp = t
      let period = if nc >= 3: (cr[nc-1] - cr[0]) / T(nc - 1) else: T(0)
      let pref = T(2) * T(PI) * sqrt(meff / (rho * g * T(PI) * R * R))
      echo &"C13 floating sphere heave (addedMass={useMa}): measured={period:.6f} analytic={pref:.6f} relErr={abs(period-pref)/pref:.3e} nc={nc}"
      hashT(H, period)

  block: # C14 Pierson-Moskowitz & JONSWAP spectra: variance m0 -> Hs = 4 sqrt(m0)
    proc pmS[T: SomeFloat](f, hs, fp: T): T =
      let a = hs * hs / T(4) * pow(T(1.057) * fp, T(4))
      a * pow(f, T(-5)) * exp(-T(1.25) * pow(fp / f, T(4)))
    proc jsS[T: SomeFloat](f, hs, fp, gamma: T): T =
      let sig = if f <= fp: T(0.07) else: T(0.09)
      let r = (f / fp - T(1)) / (sqrt(T(2)) * sig)
      let c = T(1) - T(0.287) * ln(gamma)
      c * pmS(f, hs, fp) * pow(gamma, exp(-r * r))
    for hs in [T(1.0), T(3.5)]:
      for fp in [T(0.08), T(0.12)]:
        var m0pm = T(0); var m0js = T(0)
        const NF = 200000
        let f0 = T(0.2) * fp; let f1 = T(20) * fp
        let df = (f1 - f0) / T(NF)
        for i in 0 ..< NF:
          let f = f0 + (T(i) + T(0.5)) * df
          m0pm += pmS(f, hs, fp) * df
          m0js += jsS(f, hs, fp, T(3.3)) * df
        echo &"C14 Hs={hs:.2f} fp={fp:.3f}: PM 4sqrt(m0)={4*sqrt(m0pm):.5f} (relErr {abs(4*sqrt(m0pm)-hs)/hs:.3e}); JONSWAP g=3.3 4sqrt(m0)={4*sqrt(m0js):.5f} (relErr {abs(4*sqrt(m0js)-hs)/hs:.3e})"
        hashT(H, m0pm); hashT(H, m0js)

  block: # C15 Wheeler stretching: z* = D (D + z)/(D + eta) - D maps z = eta -> 0 and z = -D -> -D
    let D = T(20)
    var maxTop = T(0); var maxBot = T(0); var mono = true
    for ie in -5 .. 5:
      let eta = T(ie) * T(0.6)
      let top = D * (D + eta) / (D + eta) - D
      let bot = D * (D - D) / (D + eta) - D
      maxTop = max(maxTop, abs(top)); maxBot = max(maxBot, abs(bot + D))
      var prevz = T(-1e30)
      for iz in 0 .. 40:
        let z = -D + (eta + D) * T(iz) / T(40)
        let zs = D * (D + z) / (D + eta) - D
        if zs < prevz: mono = false
        prevz = zs
    echo &"C15 Wheeler stretching (D=20, eta in [-3,3]): max|z*(eta)|={maxTop:.3e} max|z*(-D)+D|={maxBot:.3e} monotone={mono}"

  block: # C16 Morison drag on a fixed vertical pile element: Fd = 0.5 rho Cd D |u| u, inertia = rho Cm pi D^2/4 du/dt
    let omega = T(0.8)
    let (k, _) = dispersionK(omega, T(1e30), g)
    let wc = WaveComp[T](a: T(1.0), omega: omega, k: k, phase: T(0), dir: v3(T(1), T(0), T(0)))
    let Dp = T(0.5); let Cd = T(1.0); let Cm = T(2.0)
    var maxFd = T(0); var maxFi = T(0); var sumFd = T(0); var maxFdDu = T(0)
    const NM = 64
    for i in 0 ..< NM:
      let t = T(i) * (T(2) * T(PI) / omega) / T(NM)
      let u = waveVel(wc, v3(T(0), T(-1), T(0)), t, T(1e30)).x
      let fd = T(0.5) * rho * Cd * Dp * abs(u) * u
      # analytic local acceleration: u = omega*a*exp(kz)*cos(kx - omega t) -> du/dt = omega^2*a*exp(kz)*sin(kx - omega t)
      let du = omega * omega * T(1.0) * exp(-k) * sin(-omega * t)
      let eps = when T is float32: T(1e-2) else: T(1e-4)
      let duFd = (waveVel(wc, v3(T(0), T(-1), T(0)), t + eps, T(1e30)).x - waveVel(wc, v3(T(0), T(-1), T(0)), t - eps, T(1e30)).x) / (T(2) * eps)
      maxFdDu = max(maxFdDu, abs(duFd - du))
      let fi = rho * Cm * T(PI) * Dp * Dp / T(4) * du
      let th = -omega * t
      let ua = omega * T(1.0) * exp(-k)
      let fdRef = T(0.5) * rho * Cd * Dp * ua * ua * abs(cos(th)) * cos(th)
      let fiRef = -rho * Cm * T(PI) * Dp * Dp / T(4) * omega * ua * sin(omega * t)  # u = ua*cos(omega t) at x=0 -> du/dt = -omega*ua*sin(omega t)
      maxFd = max(maxFd, abs(fd - fdRef)); maxFi = max(maxFi, abs(fi - fiRef))
      sumFd += fd
      hashT(H, fd)
    echo &"C16 Morison pile (D=0.5, Cd=1, Cm=2, z=-1): maxAbsErr drag={maxFd:.3e} inertia={maxFi:.3e}; cycle-mean drag={sumFd/T(NM):.3e}; central-FD du/dt vs analytic maxAbsErr={maxFdDu:.3e}"

  block: # C11 alloc
    let box = makeBox[T](T(1.0), T(0.5), T(0.75))
    when defined(nimAllocStats):
      let a0 = getAllocStats()
    var acc = T(0)
    for s in 0 ..< 2000:
      let ang = T(0.2) * sin(T(s) * T(0.01))
      let q = qaxis(norm(v3(T(0.2), T(0.1), T(1))), ang)
      let wp = transformPoly(box, q, v3(T(0), T(0.05) * cos(T(s) * T(0.013)), T(0)))
      let sp = submergedProps(wp, v3(T(0), T(1), T(0)), T(0))
      acc += sp.vol + sp.cen.y
    when defined(nimAllocStats):
      let a1 = getAllocStats()
      echo &"C11 steady-state allocs over 2000 clip evaluations: {$(a1 - a0)} (acc={acc:.4f})"
    else:
      echo &"C11 acc={acc:.4f}"
  result = H


let h64 = runChecks[float64]("float64")
let h32 = runChecks[float32]("float32")
echo &"hash f64=0x{h64:016X} f32=0x{h32:016X}"
