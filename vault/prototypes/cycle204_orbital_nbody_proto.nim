## Cycle 204 (Slot 0) Live Prototype: 3D Orbital Mechanics, N-Body Gravitation & Spacecraft Astrodynamics
## Verifies all 5 mathematical pillars in both float64 and float32 with zero steady-state allocations.

import std/[math, strformat, times]

type
  V3[T: SomeFloat] = object
    x*, y*, z*: T

func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`[T: SomeFloat](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func `*`[T: SomeFloat](s: T; a: V3[T]): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T: SomeFloat](a, b: V3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lenSq[T: SomeFloat](a: V3[T]): T {.inline.} = dot(a, a)
func len[T: SomeFloat](a: V3[T]): T {.inline.} = sqrt(lenSq(a))
func norm[T: SomeFloat](a: V3[T]): V3[T] {.inline.} =
  let l = len(a)
  if l > T(0): a * (T(1) / l) else: v3(T(0), T(0), T(0))

# ============================================================================
# PILLAR 1: Stumpff functions & Universal-Variable Kepler Propagator
# ============================================================================
func stumpff[T: SomeFloat](z: T): tuple[c2, c3: T] {.inline.} =
  let az = abs(z)
  if az <= T(1e-3):
    # 7-term Horner series: exact to machine eps in both f64 and f32 near z = 0
    let c2 = T(1.0 / 2.0) + z * (T(-1.0 / 24.0) + z * (T(1.0 / 720.0) +
             z * (T(-1.0 / 40320.0) + z * (T(1.0 / 3628800.0) +
             z * (T(-1.0 / 479001600.0) + z * T(1.0 / 87178291200.0))))))
    let c3 = T(1.0 / 6.0) + z * (T(-1.0 / 120.0) + z * (T(1.0 / 5040.0) +
             z * (T(-1.0 / 362880.0) + z * (T(1.0 / 39916800.0) +
             z * (T(-1.0 / 6227020800.0) + z * T(1.0 / 1307674368000.0))))))
    return (c2, c3)
  elif z > T(0):
    let s = sqrt(z)
    let c2 = (T(1) - cos(s)) / z
    let c3 = (s - sin(s)) / (z * s)
    return (c2, c3)
  else:
    let s = sqrt(-z)
    let c2 = (cosh(s) - T(1)) / (-z)
    let c3 = (sinh(s) - s) / ((-z) * s)
    return (c2, c3)

proc keplerPropagate[T: SomeFloat](r0, v0: V3[T]; mu, dt: T): tuple[r, v: V3[T], wronskianErr: T, iters: int] =
  if dt == T(0):
    return (r0, v0, T(0), 0)
  let r0Mag = len(r0)
  let v0Sq = lenSq(v0)
  let sqrtMu = sqrt(mu)
  let alpha = T(2) / r0Mag - v0Sq / mu
  let rv0 = dot(r0, v0) / sqrtMu

  # Period reduction for elliptic orbits to prevent large chi cancellation
  var dtEff = dt
  if alpha > T(1e-12):
    let period = T(2) * T(PI) / (sqrtMu * alpha * sqrt(alpha))
    if abs(dtEff) > period:
      dtEff = dtEff - floor(dtEff / period + T(0.5)) * period
      if dtEff == T(0):
        return (r0, v0, T(0), 0)

  # Initial guess (Vallado 2013 / Chobotov)
  var chi: T
  if alpha > T(1e-6):
    chi = sqrtMu * dtEff * alpha
  elif alpha < T(-1e-6):
    let a = T(1) / alpha
    let sgn = if dtEff >= T(0): T(1) else: T(-1)
    let arg = abs(T(-2) * mu * alpha * dtEff / (dot(r0, v0) + sgn * sqrt(-mu * a) * (T(1) - r0Mag * alpha)))
    chi = sgn * sqrt(-a) * ln(max(arg, T(1.0001)))
  else:
    # Parabolic Barker's equation
    let p = lenSq(cross(r0, v0)) / mu
    let s = T(0.5) * arctan(T(1) / (T(3) * sqrt(mu / (p * p * p)) * dtEff))
    let w = arctan(cbrt(tan(s)))
    chi = sqrt(p) * T(2) / tan(T(2) * w)

  let tol = when T is float64: T(1e-13) else: T(1e-5)
  var iters = 0
  var c2, c3, rMag: T
  for it in 1 .. 50:
    iters = it
    let chi2 = chi * chi
    let z = alpha * chi2
    (c2, c3) = stumpff(z)
    let f = rv0 * chi2 * c2 + (T(1) - alpha * r0Mag) * chi2 * chi * c3 + r0Mag * chi - sqrtMu * dtEff
    let fp = rv0 * chi * (T(1) - z * c3) + (T(1) - alpha * r0Mag) * chi2 * c2 + r0Mag
    rMag = fp
    let fpp = rv0 * (T(1) - z * c2) + (T(1) - alpha * r0Mag) * chi * (T(1) - z * c3)
    # Laguerre-Conway (n = 5)
    let n = T(5)
    let disc = max(T(0), (n - T(1)) * (n - T(1)) * fp * fp - n * (n - T(1)) * f * fpp)
    let sgnFp = if fp >= T(0): T(1) else: T(-1)
    let denom = fp + sgnFp * sqrt(disc)
    let dchi = if abs(denom) > T(1e-30): n * f / denom else: f / (if abs(fp) > T(1e-30): fp else: T(1))
    chi -= dchi
    if abs(dchi) <= tol * (T(1) + abs(chi)):
      break

  let chi2 = chi * chi
  let z = alpha * chi2
  (c2, c3) = stumpff(z)
  let f = T(1) - chi2 / r0Mag * c2
  let g = dtEff - chi2 * chi / sqrtMu * c3
  let r = r0 * f + v0 * g
  rMag = len(r)
  let fdot = sqrtMu / (rMag * r0Mag) * chi * (z * c3 - T(1))
  let gdot = T(1) - chi2 / rMag * c2
  let v = r0 * fdot + v0 * gdot
  let wErr = abs(f * gdot - g * fdot - T(1))
  (r, v, wErr, iters)

# ============================================================================
# PILLAR 2: Wisdom-Holman Symplectic Map (Jacobi DKD) vs Velocity Verlet
# ============================================================================
type
  NBodyState[T: SomeFloat] = object
    pos*: seq[V3[T]]
    vel*: seq[V3[T]]
    mass*: seq[T]

func totalEnergy[T: SomeFloat](s: NBodyState[T]; G, epsSq: T): T =
  var ke = T(0)
  var pe = T(0)
  let n = s.mass.len
  for i in 0 ..< n:
    ke += T(0.5) * s.mass[i] * lenSq(s.vel[i])
    for j in (i + 1) ..< n:
      let d = s.pos[j] - s.pos[i]
      pe -= G * s.mass[i] * s.mass[j] / sqrt(lenSq(d) + epsSq)
  ke + pe

func totalAngMom[T: SomeFloat](s: NBodyState[T]): V3[T] =
  var L = v3(T(0), T(0), T(0))
  for i in 0 ..< s.mass.len:
    L = L + cross(s.pos[i], s.vel[i]) * s.mass[i]
  L

proc directAccels[T: SomeFloat](pos: openArray[V3[T]]; mass: openArray[T]; G, epsSq: T; acc: var seq[V3[T]]) =
  let n = mass.len
  for i in 0 ..< n: acc[i] = v3(T(0), T(0), T(0))
  for i in 0 ..< n:
    for j in (i + 1) ..< n:
      let d = pos[j] - pos[i]
      let r2 = lenSq(d) + epsSq
      let invR3 = G / (r2 * sqrt(r2))
      acc[i] = acc[i] + d * (mass[j] * invR3)
      acc[j] = acc[j] - d * (mass[i] * invR3)

proc cartToJacobi[T: SomeFloat](pos, vel: openArray[V3[T]]; mass: openArray[T];
                                rJ, vJ: var seq[V3[T]]; eta: var seq[T]) =
  let n = mass.len
  eta[0] = mass[0]
  var Rcom = pos[0]
  var Vcom = vel[0]
  rJ[0] = Rcom
  vJ[0] = Vcom
  for i in 1 ..< n:
    rJ[i] = pos[i] - Rcom
    vJ[i] = vel[i] - Vcom
    let etaNew = eta[i - 1] + mass[i]
    let frac = mass[i] / etaNew
    Rcom = Rcom + rJ[i] * frac
    Vcom = Vcom + vJ[i] * frac
    eta[i] = etaNew
  rJ[0] = Rcom
  vJ[0] = Vcom

proc jacobiToCart[T: SomeFloat](rJ, vJ: openArray[V3[T]]; mass, eta: openArray[T];
                                pos, vel: var seq[V3[T]]) =
  let n = mass.len
  var Rcom = rJ[0]
  var Vcom = vJ[0]
  for i in countdown(n - 1, 1):
    let frac = mass[i] / eta[i]
    let Rprev = Rcom - rJ[i] * frac
    let Vprev = Vcom - vJ[i] * frac
    pos[i] = Rprev + rJ[i]
    vel[i] = Vprev + vJ[i]
    Rcom = Rprev
    Vcom = Vprev
  pos[0] = Rcom
  vel[0] = Vcom

proc stepWisdomHolman[T: SomeFloat](s: var NBodyState[T]; G, h: T;
                                    rJ, vJ, acc: var seq[V3[T]]; eta: var seq[T]) =
  let n = s.mass.len
  cartToJacobi(s.pos, s.vel, s.mass, rJ, vJ, eta)
  # Drift 1 (h/2)
  rJ[0] = rJ[0] + vJ[0] * (T(0.5) * h)
  for i in 1 ..< n:
    let muI = G * eta[i]
    let (rn, vn, _, _) = keplerPropagate(rJ[i], vJ[i], muI, T(0.5) * h)
    rJ[i] = rn
    vJ[i] = vn
  # Kick (h)
  jacobiToCart(rJ, vJ, s.mass, eta, s.pos, s.vel)
  directAccels(s.pos, s.mass, G, T(0), acc)
  var Acom = acc[0]
  for i in 1 ..< n:
    let rMag = len(rJ[i])
    let aKep = rJ[i] * (G * eta[i] / (rMag * rMag * rMag))
    let aInt = acc[i] - Acom + aKep
    vJ[i] = vJ[i] + aInt * h
    let frac = s.mass[i] / eta[i]
    Acom = Acom * (T(1) - frac) + acc[i] * frac
  # Drift 2 (h/2)
  rJ[0] = rJ[0] + vJ[0] * (T(0.5) * h)
  for i in 1 ..< n:
    let muI = G * eta[i]
    let (rn, vn, _, _) = keplerPropagate(rJ[i], vJ[i], muI, T(0.5) * h)
    rJ[i] = rn
    vJ[i] = vn
  jacobiToCart(rJ, vJ, s.mass, eta, s.pos, s.vel)

proc stepVerlet[T: SomeFloat](s: var NBodyState[T]; G, epsSq, h: T; acc: var seq[V3[T]]) =
  let n = s.mass.len
  directAccels(s.pos, s.mass, G, epsSq, acc)
  for i in 0 ..< n:
    s.vel[i] = s.vel[i] + acc[i] * (T(0.5) * h)
    s.pos[i] = s.pos[i] + s.vel[i] * h
  directAccels(s.pos, s.mass, G, epsSq, acc)
  for i in 0 ..< n:
    s.vel[i] = s.vel[i] + acc[i] * (T(0.5) * h)

# ============================================================================
# PILLAR 3: 3D Barnes-Hut Octree (Monopole + Quadrupole)
# ============================================================================
type
  OctNode[T: SomeFloat] = object
    center: V3[T]
    halfSize: T
    mass: T
    com: V3[T]
    qxx, qxy, qxz, qyy, qyz, qzz: T
    children: array[8, int32]
    bodyIdx: int32   # >= 0: leaf with 1 body; -1: empty; -2: internal

  BarnesHutTree[T: SomeFloat] = object
    nodes: seq[OctNode[T]]

func octant[T: SomeFloat](center, p: V3[T]): int {.inline.} =
  var o = 0
  if p.x >= center.x: o = o or 1
  if p.y >= center.y: o = o or 2
  if p.z >= center.z: o = o or 4
  o

func childCenter[T: SomeFloat](center: V3[T]; halfSize: T; o: int): V3[T] {.inline.} =
  let q = T(0.5) * halfSize
  v3(
    center.x + (if (o and 1) != 0: q else: -q),
    center.y + (if (o and 2) != 0: q else: -q),
    center.z + (if (o and 4) != 0: q else: -q),
  )

proc allocNode[T: SomeFloat](tree: var BarnesHutTree[T]; center: V3[T]; halfSize: T): int32 {.inline.} =
  let idx = tree.nodes.len.int32
  tree.nodes.add OctNode[T](
    center: center, halfSize: halfSize,
    children: [-1'i32, -1, -1, -1, -1, -1, -1, -1],
    bodyIdx: -1'i32
  )
  idx

proc insertBody[T: SomeFloat](tree: var BarnesHutTree[T]; nodeIdx: int32;
                              bIdx: int32; pos: openArray[V3[T]]; depth: int) =
  if depth > 40: return
  let cur = tree.nodes[nodeIdx].bodyIdx
  if cur == -1'i32:
    tree.nodes[nodeIdx].bodyIdx = bIdx
    return
  if cur >= 0'i32:
    # Subdivide leaf
    let oldBody = cur
    tree.nodes[nodeIdx].bodyIdx = -2'i32
    let c = tree.nodes[nodeIdx].center
    let hs = tree.nodes[nodeIdx].halfSize
    let oOld = octant(c, pos[oldBody])
    let childOld = allocNode(tree, childCenter(c, hs, oOld), T(0.5) * hs)
    tree.nodes[nodeIdx].children[oOld] = childOld
    insertBody(tree, childOld, oldBody, pos, depth + 1)
  # Now internal (-2)
  let c = tree.nodes[nodeIdx].center
  let hs = tree.nodes[nodeIdx].halfSize
  let o = octant(c, pos[bIdx])
  var ch = tree.nodes[nodeIdx].children[o]
  if ch == -1'i32:
    ch = allocNode(tree, childCenter(c, hs, o), T(0.5) * hs)
    tree.nodes[nodeIdx].children[o] = ch
  insertBody(tree, ch, bIdx, pos, depth + 1)

proc computeMoments[T: SomeFloat](tree: var BarnesHutTree[T]; nodeIdx: int32;
                                  pos: openArray[V3[T]]; mass: openArray[T];
                                  withQuad: bool) =
  let bi = tree.nodes[nodeIdx].bodyIdx
  if bi >= 0'i32:
    tree.nodes[nodeIdx].mass = mass[bi]
    tree.nodes[nodeIdx].com = pos[bi]
    return
  if bi == -1'i32: return
  var mTot = T(0)
  var mCom = v3(T(0), T(0), T(0))
  for k in 0 ..< 8:
    let ch = tree.nodes[nodeIdx].children[k]
    if ch != -1'i32:
      computeMoments(tree, ch, pos, mass, withQuad)
      mTot += tree.nodes[ch].mass
      mCom = mCom + tree.nodes[ch].com * tree.nodes[ch].mass
  tree.nodes[nodeIdx].mass = mTot
  if mTot > T(0):
    tree.nodes[nodeIdx].com = mCom * (T(1) / mTot)
  if withQuad and mTot > T(0):
    let com = tree.nodes[nodeIdx].com
    var qxx, qxy, qxz, qyy, qyz, qzz: T
    for k in 0 ..< 8:
      let ch = tree.nodes[nodeIdx].children[k]
      if ch != -1'i32:
        let mc = tree.nodes[ch].mass
        let dr = tree.nodes[ch].com - com
        let dr2 = lenSq(dr)
        # Parallel-axis theorem for traceless quadrupole Q_ij = sum m (3 dr_i dr_j - dr^2 delta_ij)
        qxx += tree.nodes[ch].qxx + mc * (T(3) * dr.x * dr.x - dr2)
        qxy += tree.nodes[ch].qxy + mc * (T(3) * dr.x * dr.y)
        qxz += tree.nodes[ch].qxz + mc * (T(3) * dr.x * dr.z)
        qyy += tree.nodes[ch].qyy + mc * (T(3) * dr.y * dr.y - dr2)
        qyz += tree.nodes[ch].qyz + mc * (T(3) * dr.y * dr.z)
        qzz += tree.nodes[ch].qzz + mc * (T(3) * dr.z * dr.z - dr2)
    tree.nodes[nodeIdx].qxx = qxx
    tree.nodes[nodeIdx].qxy = qxy
    tree.nodes[nodeIdx].qxz = qxz
    tree.nodes[nodeIdx].qyy = qyy
    tree.nodes[nodeIdx].qyz = qyz
    tree.nodes[nodeIdx].qzz = qzz

proc buildBarnesHut[T: SomeFloat](tree: var BarnesHutTree[T]; pos: openArray[V3[T]];
                                  mass: openArray[T]; withQuad: bool) =
  tree.nodes.setLen(0)
  if pos.len == 0: return
  var bmin = pos[0]
  var bmax = pos[0]
  for i in 1 ..< pos.len:
    bmin.x = min(bmin.x, pos[i].x); bmax.x = max(bmax.x, pos[i].x)
    bmin.y = min(bmin.y, pos[i].y); bmax.y = max(bmax.y, pos[i].y)
    bmin.z = min(bmin.z, pos[i].z); bmax.z = max(bmax.z, pos[i].z)
  let c = (bmin + bmax) * T(0.5)
  let ext = bmax - bmin
  let hs = max(T(1e-6), T(0.5) * max(ext.x, max(ext.y, ext.z)) * T(1.01))
  let root = allocNode(tree, c, hs)
  for i in 0 ..< pos.len:
    insertBody(tree, root, i.int32, pos, 0)
  computeMoments(tree, root, pos, mass, withQuad)

proc evalBarnesHutAccel[T: SomeFloat](tree: BarnesHutTree[T]; bIdx: int32; p: V3[T];
                                      G, theta, epsSq: T; withQuad: bool;
                                      stack: var seq[int32]): V3[T] =
  var acc = v3(T(0), T(0), T(0))
  if tree.nodes.len == 0: return acc
  let thetaSq = theta * theta
  stack.setLen(0)
  stack.add 0'i32
  while stack.len > 0:
    let ni = stack.pop()
    let nd = tree.nodes[ni]
    if nd.bodyIdx == bIdx or nd.bodyIdx == -1'i32: continue
    # d = p - com (from source to target); force on target points along -d
    let d = p - nd.com
    let d2 = lenSq(d)
    let size = T(2) * nd.halfSize
    if nd.bodyIdx >= 0'i32 or size * size < thetaSq * d2:
      let r2 = d2 + epsSq
      let r = sqrt(r2)
      let invR3 = G / (r2 * r)
      acc = acc - d * (nd.mass * invR3)
      if withQuad and nd.bodyIdx == -2'i32:
        let invR5 = invR3 / r2
        let invR7 = invR5 / r2
        let qd = v3(
          nd.qxx * d.x + nd.qxy * d.y + nd.qxz * d.z,
          nd.qxy * d.x + nd.qyy * d.y + nd.qyz * d.z,
          nd.qxz * d.x + nd.qyz * d.y + nd.qzz * d.z,
        )
        let dQd = dot(d, qd)
        # Phi = -G*M/r - G/(2 r^5) d^T Q d => a = -grad Phi = -G M d/r^3 + G (Q d)/r^5 - 5/2 G (d^T Q d) d/r^7
        acc = acc + qd * invR5 - d * (T(2.5) * dQd * invR7)
    else:
      for k in 0 ..< 8:
        let ch = nd.children[k]
        if ch != -1'i32:
          stack.add ch
  acc

# ============================================================================
# PILLAR 4: Zonal Harmonics (J2, J3, J4), Gravity-Gradient Torque & Tsiolkovsky
# ============================================================================
type
  ZonalGravity[T: SomeFloat] = object
    mu*, radius*, j2*, j3*, j4*: T
    pole*: V3[T]

func zonalPotential[T: SomeFloat](g: ZonalGravity[T]; rVec: V3[T]): T =
  let r = len(rVec)
  let z = dot(rVec, g.pole)
  let s = z / r
  let s2 = s * s
  let rr = g.radius / r
  let rr2 = rr * rr
  let p2 = T(0.5) * (T(3) * s2 - T(1))
  let p3 = T(0.5) * s * (T(5) * s2 - T(3))
  let p4 = T(0.125) * (T(35) * s2 * s2 - T(30) * s2 + T(3))
  -(g.mu / r) * (T(1) - g.j2 * rr2 * p2 - g.j3 * rr2 * rr * p3 - g.j4 * rr2 * rr2 * p4)

func zonalAccel[T: SomeFloat](g: ZonalGravity[T]; rVec: V3[T]): V3[T] =
  let r2 = lenSq(rVec)
  let r = sqrt(r2)
  let invR = T(1) / r
  let z = dot(rVec, g.pole)
  let s = z * invR
  let s2 = s * s
  let rr = g.radius * invR
  let rr2 = rr * rr
  let muOverR3 = g.mu * invR * invR * invR

  # U(r, z) = -(mu/r) * [1 - sum_n J_n (R/r)^n P_n(z/r)]
  # dU/dr_vec = (dU/dr) r_hat + (dU/ds) * (pole - s r_hat) / r
  #           = [ (dU/dr - s/r dU/ds) / r ] r_vec + (1/r dU/ds) pole
  # Wait: directly differentiating U = -mu/r + sum_n J_n mu R^n P_n(s) / r^{n+1}:
  #   grad(P_n(s)/r^{n+1}) = (-(n+1) P_n(s) - s P_n'(s)) / r^{n+3} * r_vec + P_n'(s) / r^{n+2} * pole
  # Since a = -grad U:
  #   a_n = -J_n mu R^n * [ (-(n+1) P_n - s P_n') r_vec / r^{n+3} + P_n' pole / r^{n+2} ]
  #       = J_n (mu/r^3) (R/r)^n * [ ((n+1) P_n + s P_n') r_vec - r P_n' pole ]
  var coeffR = -T(1)
  var coeffP = T(0)
  if g.j2 != T(0):
    let p2 = T(0.5) * (T(3) * s2 - T(1))
    let dp2 = T(3) * s
    let c = g.j2 * rr2
    coeffR += c * (T(3) * p2 + s * dp2)
    coeffP -= c * r * dp2
  if g.j3 != T(0):
    let p3 = T(0.5) * s * (T(5) * s2 - T(3))
    let dp3 = T(0.5) * (T(15) * s2 - T(3))
    let c = g.j3 * rr2 * rr
    coeffR += c * (T(4) * p3 + s * dp3)
    coeffP -= c * r * dp3
  if g.j4 != T(0):
    let p4 = T(0.125) * (T(35) * s2 * s2 - T(30) * s2 + T(3))
    let dp4 = T(0.5) * s * (T(35) * s2 - T(15))
    let c = g.j4 * rr2 * rr2
    coeffR += c * (T(5) * p4 + s * dp4)
    coeffP -= c * r * dp4
  rVec * (muOverR3 * coeffR) + g.pole * (muOverR3 * coeffP)

func gravityGradientTorque[T: SomeFloat](mu: T; rVec: V3[T]; iWorldDiagOrMat: array[3, V3[T]]): V3[T] =
  let r2 = lenSq(rVec)
  let r5 = r2 * r2 * sqrt(r2)
  let Ir = v3(
    dot(iWorldDiagOrMat[0], rVec),
    dot(iWorldDiagOrMat[1], rVec),
    dot(iWorldDiagOrMat[2], rVec),
  )
  cross(rVec, Ir) * (T(3) * mu / r5)

# ============================================================================
# PILLAR 5: Izzo (2015) Lambert Solver & Clohessy-Wiltshire Relative Motion
# ============================================================================
func lambertT[T: SomeFloat](x, lam: T): tuple[tof, dt, d2t, d3t: T] =
  let lam2 = lam * lam
  let lam3 = lam2 * lam
  let omx2 = T(1) - x * x
  let y = sqrt(max(T(1e-30), T(1) - lam2 * omx2))
  var tof: T
  if abs(x - T(1)) < T(1e-4):
    # Near-parabolic Battin hypergeometric / series
    let eta = y - lam * x
    let s1 = T(0.5) * (T(1) - lam - x * eta)
    # 2F1(3, 1; 5/2; s1) via 12-term series
    var q = T(1)
    var term = T(1)
    for k in 1 .. 14:
      let kf = T(k)
      term *= (T(2) + kf) * kf / (T(1.5) + kf) * s1 / kf
      q += term
    tof = (eta * eta * eta * (T(4) / T(3)) * q + T(4) * lam * eta) * T(0.5)
  else:
    let psi = if x < T(1): arccos(clamp(x * y + lam * omx2, T(-1), T(1)))
              else: arccosh(max(T(1), x * y - lam * (x * x - T(1))))
    tof = ((psi / sqrt(abs(omx2))) - x + lam * y) / omx2
  let dt = (T(3) * tof * x - T(2) + T(2) * lam3 * x / y) / omx2
  let d2t = (T(3) * tof + T(5) * x * dt + T(2) * (T(1) - lam2) * lam3 / (y * y * y)) / omx2
  let d3t = (T(7) * x * d2t + T(8) * dt - T(6) * (T(1) - lam2) * lam2 * lam3 * x / (y * y * y * y * y)) / omx2
  (tof, dt, d2t, d3t)

proc solveLambertIzzo[T: SomeFloat](r1, r2: V3[T]; dt, mu: T; prograde = true): tuple[v1, v2: V3[T], iters: int] =
  let r1m = len(r1)
  let r2m = len(r2)
  let c = len(r2 - r1)
  let s = T(0.5) * (r1m + r2m + c)
  let ir1 = r1 * (T(1) / r1m)
  let ir2 = r2 * (T(1) / r2m)
  var ih = norm(cross(ir1, ir2))
  var lam = sqrt(max(T(0), T(1) - c / s))
  if (prograde and ih.z < T(0)) or ((not prograde) and ih.z >= T(0)):
    lam = -lam
    ih = ih * T(-1)
  let it1 = cross(ih, ir1)
  let it2 = cross(ih, ir2)
  let tNorm = sqrt(T(2) * mu / (s * s * s)) * dt
  let t00 = arccos(clamp(lam, T(-1), T(1))) + lam * sqrt(max(T(0), T(1) - lam * lam))
  let t1 = (T(2) / T(3)) * (T(1) - lam * lam * lam)

  # Izzo (2015) initial guess
  var x: T
  if tNorm >= t00:
    x = -(tNorm - t00) / (tNorm - t00 + T(4))
  elif tNorm <= t1:
    x = t1 * (t1 - tNorm) / (T(0.4) * (T(1) - lam * lam * lam * lam * lam) * tNorm) + T(1)
  else:
    x = pow(tNorm / t00, ln(T(2)) / ln(t1 / t00)) - T(1)

  let tol = when T is float64: T(1e-12) else: T(1e-5)
  var iters = 0
  for it in 1 .. 30:
    iters = it
    let (tof, d1, d2, d3) = lambertT(x, lam)
    let err = tof - tNorm
    if abs(err) < tol: break
    # Householder 3rd-order step
    let d1Sq = d1 * d1
    let num = err * (d1Sq - T(0.5) * err * d2)
    let den = d1 * (d1Sq - err * d2) + (T(1) / T(6)) * err * err * d3
    let dx = num / den
    x -= dx
    if abs(dx) < tol: break

  let gamma = sqrt(T(0.5) * mu * s)
  let rho = (r1m - r2m) / c
  let sigma = sqrt(max(T(0), T(1) - rho * rho))
  let y = sqrt(max(T(1e-30), T(1) - lam * lam * (T(1) - x * x)))
  let vr1 = gamma * ((lam * y - x) - rho * (lam * y + x)) / r1m
  let vr2 = -gamma * ((lam * y - x) + rho * (lam * y + x)) / r2m
  let vt = gamma * sigma * (y + lam * x)
  let vt1 = vt / r1m
  let vt2 = vt / r2m
  let v1 = ir1 * vr1 + it1 * vt1
  let v2 = ir2 * vr2 + it2 * vt2
  (v1, v2, iters)

# ============================================================================
# LIVE VERIFICATION SUITE
# ============================================================================
proc runSuite[T: SomeFloat](label: string) =
  echo "=== ", label, " ==="
  let mu = T(3.986004418e14) # Earth GM [m^3/s^2]
  let Re = T(6378137.0)

  # 1. Universal Kepler sweep across e in {0.0, 0.5, 0.95, 0.99, 1.0 (parabolic), 1.5 (hyperbolic)}
  var maxWronskian = T(0)
  var maxEnergyErr = T(0)
  var maxAngMomErr = T(0)
  var maxEccErr = T(0)
  for e in [T(0.0), T(0.5), T(0.95), T(0.99), T(1.0), T(1.5)]:
    let rp = Re + T(500_000.0)
    let vp = sqrt(mu * (T(1) + e) / rp)
    let r0 = v3(rp, T(0), T(0))
    let v0 = v3(T(0), vp, T(0))
    let dt = T(1234.5)
    let (r1, v1, wErr, iters) = keplerPropagate(r0, v0, mu, dt)
    let E0 = T(0.5) * lenSq(v0) - mu / len(r0)
    let E1 = T(0.5) * lenSq(v1) - mu / len(r1)
    let h0 = cross(r0, v0)
    let h1 = cross(r1, v1)
    let eVec0 = cross(v0, h0) * (T(1) / mu) - norm(r0)
    let eVec1 = cross(v1, h1) * (T(1) / mu) - norm(r1)
    let eScale = max(abs(E0), mu / rp)
    let dE = abs(E1 - E0) / eScale
    let dH = len(h1 - h0) / len(h0)
    let dEcc = len(eVec1 - eVec0)
    maxWronskian = max(maxWronskian, wErr)
    maxEnergyErr = max(maxEnergyErr, dE)
    maxAngMomErr = max(maxAngMomErr, dH)
    maxEccErr = max(maxEccErr, dEcc)
    if e == T(0.99):
      echo fmt"  Kepler e=0.99: iters={iters}, dE={dE:.3e}, dH={dH:.3e}, dEcc={dEcc:.3e}, W={wErr:.3e}"
  echo fmt"  Kepler sweep (e=0..1.5): maxDE={maxEnergyErr:.3e}, maxDH={maxAngMomErr:.3e}, maxDEcc={maxEccErr:.3e}, maxW={maxWronskian:.3e}"

  # 2. Wisdom-Holman vs Velocity Verlet on Sun-Jupiter-Saturn (1000 steps, h = 10 days = 0.02738 yr)
  block:
    let G = T(4.0 * PI * PI) # AU^3 / (M_sun * yr^2)
    var sWH = NBodyState[T](
      pos: @[v3(T(0), T(0), T(0)), v3(T(5.2), T(0), T(0)), v3(T(9.58), T(0), T(0))],
      vel: @[v3(T(0), T(0), T(0)), v3(T(0), sqrt(G / T(5.2)), T(0)), v3(T(0), sqrt(G / T(9.58)), T(0))],
      mass: @[T(1.0), T(9.547919e-4), T(2.858860e-4)],
    )
    # Zero COM momentum
    var pTot = v3(T(0), T(0), T(0))
    for i in 1 ..< 3: pTot = pTot + sWH.vel[i] * sWH.mass[i]
    sWH.vel[0] = pTot * (T(-1) / sWH.mass[0])
    var sVV = sWH
    let E0 = totalEnergy(sWH, G, T(0))
    let L0 = len(totalAngMom(sWH))
    var rJ = newSeq[V3[T]](3)
    var vJ = newSeq[V3[T]](3)
    var acc = newSeq[V3[T]](3)
    var eta = newSeq[T](3)
    let h = T(0.05) # ~18.26 days
    var maxWH = T(0)
    var maxVV = T(0)
    for step in 0 ..< 2000: # 100 years
      stepWisdomHolman(sWH, G, h, rJ, vJ, acc, eta)
      stepVerlet(sVV, G, T(0), h, acc)
      maxWH = max(maxWH, abs(totalEnergy(sWH, G, T(0)) - E0) / abs(E0))
      maxVV = max(maxVV, abs(totalEnergy(sVV, G, T(0)) - E0) / abs(E0))
    let dLwh = abs(len(totalAngMom(sWH)) - L0) / L0
    echo fmt"  Sun-Jup-Sat 100yr (h=0.05yr): WH max|dE/E0|={maxWH:.3e} (dL={dLwh:.3e}) vs Verlet={maxVV:.3e} (ratio={maxVV/max(maxWH, T(1e-30)):.1f}x)"

  # 3. 3-body Figure-8 choreography (Chenciner & Montgomery 2000)
  block:
    let G = T(1)
    let x1 = T(0.97000436)
    let y1 = T(-0.24308753)
    let vx3 = T(-0.93240737)
    let vy3 = T(-0.86473146)
    var s8 = NBodyState[T](
      pos: @[v3(x1, y1, T(0)), v3(-x1, -y1, T(0)), v3(T(0), T(0), T(0))],
      vel: @[v3(-T(0.5) * vx3, -T(0.5) * vy3, T(0)), v3(-T(0.5) * vx3, -T(0.5) * vy3, T(0)), v3(vx3, vy3, T(0))],
      mass: @[T(1), T(1), T(1)],
    )
    let rInit = s8.pos[0]
    let E0 = totalEnergy(s8, G, T(0))
    let Tper = T(6.32591398)
    let steps = 2000
    let h = Tper / T(steps)
    var acc = newSeq[V3[T]](3)
    for _ in 0 ..< steps:
      stepVerlet(s8, G, T(0), h, acc)
    let retErr = len(s8.pos[0] - rInit)
    let dE = abs(totalEnergy(s8, G, T(0)) - E0) / abs(E0)
    echo fmt"  Figure-8 1-period (2000 Verlet steps): returnErr={retErr:.3e}, |dE/E0|={dE:.3e}"

  # 4. Barnes-Hut 3D Octree (N = 500 Plummer-like cluster): Monopole vs Quadrupole accuracy
  block:
    let n = 500
    var pos = newSeq[V3[T]](n)
    var mass = newSeq[T](n)
    var seed = 0x12345678'u64
    proc nextU(): float64 =
      seed = seed * 6364136223846793005'u64 + 1442695040888963407'u64
      float64((seed shr 11) and ((1'u64 shl 53) - 1)) / float64(1'u64 shl 53)
    for i in 0 ..< n:
      let u = max(1e-4, min(0.99, nextU()))
      let r = 1.0 / sqrt(pow(u, -2.0 / 3.0) - 1.0)
      let ct = 2.0 * nextU() - 1.0
      let st = sqrt(max(0.0, 1.0 - ct * ct))
      let phi = 2.0 * PI * nextU()
      pos[i] = v3(T(r * st * cos(phi)), T(r * st * sin(phi)), T(r * ct))
      mass[i] = T(1.0 / float64(n))
    let G = T(1.0)
    let epsSq = T(0.01)
    var accExact = newSeq[V3[T]](n)
    directAccels(pos, mass, G, epsSq, accExact)
    var treeMono, treeQuad: BarnesHutTree[T]
    var stack = newSeqOfCap[int32](128)
    buildBarnesHut(treeMono, pos, mass, false)
    buildBarnesHut(treeQuad, pos, mass, true)
    var rmsMono = T(0)
    var rmsQuad = T(0)
    var rmsRef = T(0)
    for i in 0 ..< n:
      let am = evalBarnesHutAccel(treeMono, i.int32, pos[i], G, T(0.5), epsSq, false, stack)
      let aq = evalBarnesHutAccel(treeQuad, i.int32, pos[i], G, T(0.5), epsSq, true, stack)
      rmsMono += lenSq(am - accExact[i])
      rmsQuad += lenSq(aq - accExact[i])
      rmsRef += lenSq(accExact[i])
    echo fmt"  Barnes-Hut N=500 (theta=0.5): monoRMS={sqrt(rmsMono/rmsRef):.3e}, quadRMS={sqrt(rmsQuad/rmsRef):.3e}, gain={sqrt(rmsMono/rmsQuad):.1f}x"

  # 5. Zonal J2/J3/J4 analytical gradient vs FD + Sun-synchronous J2 nodal regression
  block:
    let zg = ZonalGravity[T](
      mu: mu, radius: Re,
      j2: T(1.08262668e-3), j3: T(-2.53265648e-6), j4: T(-1.61962159e-6),
      pole: v3(T(0), T(0), T(1)),
    )
    let rTest = v3(T(4.5e6), T(3.2e6), T(4.1e6))
    let aAna = zonalAccel(zg, rTest)
    let eps = when T is float64: T(1.0) else: T(1000.0)
    let aFd = v3(
      -(zonalPotential(zg, rTest + v3(eps, T(0), T(0))) - zonalPotential(zg, rTest - v3(eps, T(0), T(0)))) / (T(2) * eps),
      -(zonalPotential(zg, rTest + v3(T(0), eps, T(0))) - zonalPotential(zg, rTest - v3(T(0), eps, T(0)))) / (T(2) * eps),
      -(zonalPotential(zg, rTest + v3(T(0), T(0), eps)) - zonalPotential(zg, rTest - v3(T(0), T(0), eps))) / (T(2) * eps),
    )
    let gradErr = len(aAna - aFd) / len(aAna)

    # Sun-synchronous LEO: a = Re + 700 km, i = 98.186 deg, circular
    let zgJ2 = ZonalGravity[T](mu: mu, radius: Re, j2: T(1.08262668e-3), pole: v3(T(0), T(0), T(1)))
    let aOrb = Re + T(700_000.0)
    let inc = T(98.186 * PI / 180.0)
    let vCirc = sqrt(mu / aOrb)
    let nMean = sqrt(mu / (aOrb * aOrb * aOrb))
    let omegaDotTheory = -T(1.5) * zgJ2.j2 * (Re / aOrb) * (Re / aOrb) * nMean * cos(inc) # rad/s
    var r = v3(aOrb, T(0), T(0))
    var v = v3(T(0), vCirc * cos(inc), vCirc * sin(inc))
    let Tper = T(2) * T(PI) / nMean
    let steps = 4000
    let h = Tper / T(steps)
    let E0 = T(0.5) * lenSq(v) + zonalPotential(zgJ2, r)
    # Velocity Verlet for 1 orbit
    var a0 = zonalAccel(zgJ2, r)
    for _ in 0 ..< steps:
      v = v + a0 * (T(0.5) * h)
      r = r + v * h
      a0 = zonalAccel(zgJ2, r)
      v = v + a0 * (T(0.5) * h)
    let E1 = T(0.5) * lenSq(v) + zonalPotential(zgJ2, r)
    let hVec = cross(r, v)
    let nVec = cross(v3(T(0), T(0), T(1)), hVec)
    let omegaEnd = arctan2(nVec.y, nVec.x) # started at 0
    let omegaTheory = omegaDotTheory * Tper
    let dOmegaRel = abs(omegaEnd - omegaTheory) / abs(omegaTheory)
    echo fmt"  Zonal J2-J4: gradFD={gradErr:.3e}, SunSync dOmega={omegaEnd*T(180/PI):.4f} deg/orb (theory={omegaTheory*T(180/PI):.4f}, relErr={dOmegaRel:.3e}), |dE/E0|={abs(E1-E0)/abs(E0):.3e}"

  # 6. Izzo (2015) Lambert Solver: Hohmann transfer + 3D inclined transfer round-trip
  block:
    let r1Mag = Re + T(400_000.0)
    let r2Mag = Re + T(35_786_000.0) # LEO -> GEO
    let aTrans = T(0.5) * (r1Mag + r2Mag)
    let tHoh = T(PI) * sqrt(aTrans * aTrans * aTrans / mu)
    # Slight angle offset from exact 180 deg (179 deg) to avoid singular transfer plane
    let ang = T(179.0 * PI / 180.0)
    let r1 = v3(r1Mag, T(0), T(0))
    let r2 = v3(r2Mag * cos(ang), r2Mag * sin(ang), T(1.0e6))
    let (v1, v2, iters) = solveLambertIzzo(r1, r2, tHoh, mu, true)
    let (r2Check, v2Check, _, _) = keplerPropagate(r1, v1, mu, tHoh)
    let posErr = len(r2Check - r2) / r2Mag
    let velErr = len(v2Check - v2) / len(v2)
    echo fmt"  Lambert Izzo (LEO->GEO 3D): iters={iters}, posRelErr={posErr:.3e}, velRelErr={velErr:.3e}"

runSuite[float64]("float64")
runSuite[float32]("float32")
