## Analytic pressure-field (hydroelastic) contact patches in 3D, generic over `T: SomeFloat`.
##
## Pressure Field Contact (Elandt et al. 2019) gives each compliant object an internal pressure field
## that is zero on its surface. The contact surface is where the two fields are equal (or the rigid
## surface when one object is rigid) and the wrench is the integral of pressure over that surface.
##
## Provided here, with no heap allocation (fixed-capacity patches):
## - linear fields: sphere p = E (1 - |x|/r), box p = E dist_to_boundary / min(half)
## - sphere vs plane: exact-annulus rho rule (rings x sectors points)
## - box vs plane: exact split of the box cross-section into its 6 face cells; force and moment are
##   exact (edge-midpoint fan quadrature is exact for quadratic integrands)
## - sphere vs sphere: equal-pressure surface by bisection per ring, projected-area force
## - closed forms (sphere-halfspace, face-down box, equal sphere pair) and a high-resolution
##   unequal sphere-pair oracle for tests
## Vectors are length-3 arrays; a plane is (unit normal n, offset) with points x on it n.x = offset,
## n pointing out of the rigid side toward the compliant object.

import std/math

const
  PatchCapacity* = 128 ## Maximum quadrature points per patch.
  PolyCapacity = 32

type
  PfVec*[T: SomeFloat] = array[3, T]

  PressureFieldKind* = enum
    pfSphere, pfBox

  PatchQuad*[T: SomeFloat] = object
    count*: int                                   ## Number of quadrature points.
    points*: array[PatchCapacity, PfVec[T]]       ## World points on the contact surface.
    areas*: array[PatchCapacity, T]               ## Area weights (projected area for sphere pairs).
    pressures*: array[PatchCapacity, T]           ## Pressure p_i at each point.
    gradients*: array[PatchCapacity, T]           ## Effective normal pressure gradient g_i > 0.
    normal*: PfVec[T]                             ## Patch normal (rigid/first body toward the other).
    boundary*: array[PatchCapacity, bool]         ## Zero-pressure quadrature point inside the contact region.
    area*: T                                      ## Sum of area weights.
    force*: T                                     ## Net normal force sum(a_i p_i).
    centroid*: PfVec[T]                           ## Area centroid.
    pressureCenter*: PfVec[T]                     ## Pressure-weighted centroid (centre of pressure).
    moment*: PfVec[T]                             ## Moment of the normal forces about the area centroid.
    maxPressure*: T
    depth*: T                                     ## Geometric penetration depth (<= 0 when apart).
    truncated*: bool                              ## True when capacity forced a coarser rule.

  Poly[T: SomeFloat] = object
    n: int
    v: array[PolyCapacity, PfVec[T]]

template machEps(T: typedesc): untyped =
  (when T is float32: T(1.1920929e-7) else: T(2.220446049250313e-16))

func pfv*[T: SomeFloat](x, y, z: T): PfVec[T] {.inline.} = [x, y, z]
func vadd*[T: SomeFloat](a, b: PfVec[T]): PfVec[T] {.inline.} = [a[0]+b[0], a[1]+b[1], a[2]+b[2]]
func vsub*[T: SomeFloat](a, b: PfVec[T]): PfVec[T] {.inline.} = [a[0]-b[0], a[1]-b[1], a[2]-b[2]]
func vscale*[T: SomeFloat](a: PfVec[T]; s: T): PfVec[T] {.inline.} = [a[0]*s, a[1]*s, a[2]*s]
func vdot*[T: SomeFloat](a, b: PfVec[T]): T {.inline.} = a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
func vcross*[T: SomeFloat](a, b: PfVec[T]): PfVec[T] {.inline.} =
  [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
func vnorm*[T: SomeFloat](a: PfVec[T]): T {.inline.} = sqrt(vdot(a, a))

func orthonormalBasis*[T: SomeFloat](n: PfVec[T]): (PfVec[T], PfVec[T]) {.inline.} =
  ## Branchless orthonormal basis (Duff et al. 2017) of the plane orthogonal to unit n.
  let s = (if n[2] >= T(0): T(1) else: T(-1))
  let a = T(-1) / (s + n[2])
  let b = n[0] * n[1] * a
  ([T(1) + s * n[0] * n[0] * a, s * b, -s * n[0]], [b, s + n[1] * n[1] * a, -n[1]])

# --- Fields --------------------------------------------------------------------------------------

func spherePressure*[T: SomeFloat](E, r: T; xLocal: PfVec[T]): T {.inline.} =
  ## Linear sphere field: E at the centre, 0 on the surface and outside.
  E * max(T(0), T(1) - vnorm(xLocal) / r)

func boxPressure*[T: SomeFloat](E: T; half, xLocal: PfVec[T]): T {.inline.} =
  ## Box field: E * dist_to_boundary / min(half) inside, 0 outside.
  let hm = min(half[0], min(half[1], half[2]))
  let dist = min(half[0] - abs(xLocal[0]), min(half[1] - abs(xLocal[1]), half[2] - abs(xLocal[2])))
  E * max(T(0), dist) / hm

# --- Closed forms --------------------------------------------------------------------------------

func sphereHalfspaceForce*[T: SomeFloat](E, r, d: T): T =
  ## Net force of a linear-field sphere pressed by depth d into a rigid half-space:
  ## pi E d^2 (1 - 2d / (3r)) for d <= r (general form for r < d < 2r).
  if d <= T(0): return T(0)
  if d <= r: return T(PI) * E * d * d * (T(1) - T(2) * d / (T(3) * r))
  let c0 = abs(r - min(d, T(2) * r))
  T(2) * T(PI) * E * ((r*r - c0*c0) / T(2) - (r*r*r - c0*c0*c0) / (T(3) * r))

func boxFaceDownForce*[T: SomeFloat](E: T; half: PfVec[T]; d: T): T =
  ## Net force of a box (half extents a, b, c) pressed face-down (its z face) by depth d <= min(half):
  ## (4E/h_m) [d(a-d)(b-d) + (a+b-2d) d^2/2 + d^3/3].
  if d <= T(0): return T(0)
  let a = half[0]
  let b = half[1]
  let hm = min(half[0], min(half[1], half[2]))
  T(4) * E / hm * (d * (a - d) * (b - d) + (a + b - T(2) * d) * d * d / T(2) + d * d * d / T(3))

func equalSpherePairForce*[T: SomeFloat](E, r, d: T): T =
  ## Two equal compliant spheres overlapping by d: the bisecting plane, pi E (d/2)^2 (1 - d/(3r)).
  if d <= T(0): return T(0)
  T(PI) * E * (d / T(2)) * (d / T(2)) * (T(1) - d / (T(3) * r))

# --- Patch helpers -------------------------------------------------------------------------------

func addPoint[T: SomeFloat](q: var PatchQuad[T]; x: PfVec[T]; a, p, g: T; keepNonPositive = false;
                            contactRegion = false) {.inline.} =
  if q.count >= PatchCapacity or a <= T(0) or
      (p <= T(0) and not keepNonPositive and not (contactRegion and p == T(0))):
    if q.count >= PatchCapacity: q.truncated = true
    return
  q.points[q.count] = x
  q.areas[q.count] = a
  q.pressures[q.count] = p
  q.gradients[q.count] = g
  q.boundary[q.count] = contactRegion and p <= T(0)
  inc q.count

func finalizePatch[T: SomeFloat](q: var PatchQuad[T]) =
  ## Area, force, centroids and moment over the contact region, including its zero-pressure quadrature points (margin points with
  ## p <= 0 carry no force; the centroid falls back to all points when none is positive).
  var area, allArea, force, mx: T
  var c, call, cp: PfVec[T]
  for i in 0 ..< q.count:
    allArea += q.areas[i]
    call = vadd(call, vscale(q.points[i], q.areas[i]))
    if q.pressures[i] <= T(0) and not q.boundary[i]: continue
    area += q.areas[i]
    let f = q.areas[i] * q.pressures[i]
    force += f
    c = vadd(c, vscale(q.points[i], q.areas[i]))
    cp = vadd(cp, vscale(q.points[i], f))
    mx = max(mx, q.pressures[i])
  q.area = area
  q.force = force
  q.maxPressure = mx
  if area > T(0): q.centroid = vscale(c, T(1) / area)
  elif allArea > T(0): q.centroid = vscale(call, T(1) / allArea)
  if force > T(0): q.pressureCenter = vscale(cp, T(1) / force)
  var m: PfVec[T]
  for i in 0 ..< q.count:
    if q.pressures[i] <= T(0): continue
    m = vadd(m, vcross(vsub(q.points[i], q.centroid), vscale(q.normal, q.areas[i] * q.pressures[i])))
  q.moment = m

func patchMomentAbout*[T: SomeFloat](q: PatchQuad[T]; point: PfVec[T]): PfVec[T] =
  ## Moment of the patch normal forces (along q.normal) about an arbitrary point.
  for i in 0 ..< q.count:
    if q.pressures[i] > T(0):
      result = vadd(result, vcross(vsub(q.points[i], point), vscale(q.normal, q.areas[i] * q.pressures[i])))

func insideConvex[T: SomeFloat](poly: openArray[PfVec[T]]; n, x: PfVec[T]): bool =
  ## Orientation-agnostic point-in-convex-polygon test, in the plane with normal n.
  var pos, neg = false
  for i in 0 ..< poly.len:
    let a = poly[i]
    let b = poly[(i + 1) mod poly.len]
    let e = vsub(b, a)
    let s = vdot(vcross(e, vsub(x, a)), n)
    let tol = T(64) * machEps(T) * vnorm(e) * (vnorm(vsub(x, a)) + vnorm(e))
    if s > tol: pos = true
    elif s < -tol: neg = true
    if pos and neg: return false
  true

func clipHalf[T: SomeFloat](src: Poly[T]; w: PfVec[T]; c: T): Poly[T] =
  ## Sutherland-Hodgman: keep w.x + c >= 0.
  if src.n == 0: return
  for i in 0 ..< src.n:
    let a = src.v[i]
    let b = src.v[(i + 1) mod src.n]
    let fa = vdot(w, a) + c
    let fb = vdot(w, b) + c
    if fa >= T(0):
      if result.n < PolyCapacity:
        result.v[result.n] = a
        inc result.n
    if (fa >= T(0)) != (fb >= T(0)):
      let t = fa / (fa - fb)
      if result.n < PolyCapacity:
        result.v[result.n] = vadd(a, vscale(vsub(b, a), t))
        inc result.n

# --- Sphere vs plane -----------------------------------------------------------------------------

func sphereVsPlanePatch*[T: SomeFloat](E, r: T; center, n: PfVec[T]; offset: T; rings = 16; sectors = 8;
                                       clip: openArray[PfVec[T]] = []; gradFloor = T(1e-3);
                                       margin = T(0)): PatchQuad[T] =
  ## Compliant sphere (modulus E, radius r) against a rigid plane. Rings use the exact-annulus rho rule
  ## (rho = distance to the centre is linear across a ring, ring area is exact). Points outside the
  ## optional convex clip polygon (on the plane) are dropped. With margin > 0 the linear field is
  ## extended to radius r + margin and the extra rings carry p <= 0 (speculative points, no force until
  ## they close); the positive region keeps its own rings.
  result.normal = n
  let c0 = vdot(n, center) - offset
  result.depth = r - c0
  let mg = max(T(0), margin)
  if result.depth <= -mg or rings < 1 or sectors < 1: return
  let ac0 = abs(c0)
  if ac0 >= r + mg: return
  let foot = vsub(center, vscale(n, c0))
  let (t1, t2) = orthonormalBasis(n)
  let posRings = (if ac0 < r: min(rings, PatchCapacity) else: 0)
  let marRings = (if mg > T(0): (if posRings > 0: max(1, posRings div 4) else: min(rings, PatchCapacity)) else: 0)
  let nTot = max(1, posRings + marRings)
  let ns = max(1, min(sectors, PatchCapacity div nTot))
  if ns < sectors: result.truncated = true
  template ring(rho0, rho1, p: T) =
    let ann = T(PI) * (rho1 - rho0) * (rho1 + rho0)
    let rhom = T(0.5) * (rho0 + rho1)
    let s = sqrt(max(T(0), rhom * rhom - c0 * c0))
    let g = max(E * ac0 / (r * rhom), gradFloor * E / r)
    for j in 0 ..< ns:
      let ang = T(2) * T(PI) * (T(j) + T(0.5)) / T(ns)
      let x = vadd(foot, vadd(vscale(t1, s * cos(ang)), vscale(t2, s * sin(ang))))
      if clip.len >= 3 and not insideConvex(clip, n, x): continue
      result.addPoint(x, ann / T(ns), p, g, mg > T(0))
  if posRings > 0:
    let dd = r - ac0
    for k in 0 ..< posRings:
      let rho0 = ac0 + dd * T(k) / T(posRings)
      let rho1 = ac0 + dd * T(k + 1) / T(posRings)
      ring(rho0, rho1, E * dd * (T(1) - (T(k) + T(0.5)) / T(posRings)) / r)
  if marRings > 0:
    let lo = max(ac0, r)
    let span = r + mg - lo
    for k in 0 ..< marRings:
      let rho0 = lo + span * T(k) / T(marRings)
      let rho1 = lo + span * T(k + 1) / T(marRings)
      ring(rho0, rho1, -E * ((lo - r) + span * (T(k) + T(0.5)) / T(marRings)) / r)
  result.finalizePatch()

# --- Box vs plane --------------------------------------------------------------------------------

func boxPlaneDepth*[T: SomeFloat](half: PfVec[T]; rot: array[3, PfVec[T]]; pos, n: PfVec[T]; offset: T): T =
  ## Deepest vertex penetration of a box (columns of rot are its world axes) below the plane.
  let offL = offset - vdot(n, pos)
  offL + abs(vdot(rot[0], n)) * half[0] + abs(vdot(rot[1], n)) * half[1] + abs(vdot(rot[2], n)) * half[2]

func boxVsPlanePatch*[T: SomeFloat](E: T; half: PfVec[T]; rot: array[3, PfVec[T]]; pos, n: PfVec[T]; offset: T;
                                    clip: openArray[PfVec[T]] = []; gradFloor = T(1e-3);
                                    margin = T(0)): PatchQuad[T] =
  ## Compliant box against a rigid plane. The cross-section polygon is split exactly into the box's six
  ## face cells (where one face is nearest); pressure is linear in each cell, so the fan edge-midpoint
  ## rule gives exact force and moment. The optional convex clip polygon (world, on the plane) bounds
  ## the rigid face. With margin > 0 the cross-section is taken with the box inflated by margin and the
  ## linear field extended outside (speculative points with p <= 0).
  result.normal = n
  let mg = max(T(0), margin)
  let hm = min(half[0], min(half[1], half[2]))
  let nL = [vdot(rot[0], n), vdot(rot[1], n), vdot(rot[2], n)]
  let offL = offset - vdot(n, pos)
  let ext = abs(nL[0]) * half[0] + abs(nL[1]) * half[1] + abs(nL[2]) * half[2]
  result.depth = offL + ext
  if result.depth <= -mg or offL - ext >= T(0): return
  let (u1, u2) = orthonormalBasis(nL)
  let cp = vscale(nL, offL)
  let L = T(2) * (half[0] + half[1] + half[2])
  var poly: Poly[T]
  poly.n = 4
  poly.v[0] = vadd(cp, vadd(vscale(u1, L), vscale(u2, L)))
  poly.v[1] = vadd(cp, vadd(vscale(u1, -L), vscale(u2, L)))
  poly.v[2] = vadd(cp, vadd(vscale(u1, -L), vscale(u2, -L)))
  poly.v[3] = vadd(cp, vadd(vscale(u1, L), vscale(u2, -L)))
  for a in 0 .. 2:
    var w: PfVec[T]
    w[a] = T(-1)
    poly = clipHalf(poly, w, half[a] + mg)
    w[a] = T(1)
    poly = clipHalf(poly, w, half[a] + mg)
  if clip.len >= 3:
    var cl: array[PolyCapacity, PfVec[T]]
    let m = min(clip.len, PolyCapacity)
    for i in 0 ..< m:
      let dlt = vsub(clip[i], pos)
      cl[i] = [vdot(rot[0], dlt), vdot(rot[1], dlt), vdot(rot[2], dlt)]
    var area2: T
    for i in 1 ..< m - 1:
      area2 += vdot(vcross(vsub(cl[i], cl[0]), vsub(cl[i + 1], cl[0])), nL)
    let sg = (if area2 >= T(0): T(1) else: T(-1))
    for i in 0 ..< m:
      let a = cl[i]
      let b = cl[(i + 1) mod m]
      let w = vscale(vcross(nL, vsub(b, a)), sg)
      poly = clipHalf(poly, w, -vdot(w, a))
  if poly.n < 3: return
  var cells: array[12, Poly[T]]
  var ntri = 0
  for f in 0 .. 5:
    let fa = f div 2
    let fs = (if f mod 2 == 0: T(1) else: T(-1))
    var cell = poly
    for g in 0 .. 5:
      if g == f: continue
      let ga = g div 2
      let gs = (if g mod 2 == 0: T(1) else: T(-1))
      var w: PfVec[T]
      w[ga] = w[ga] - gs
      w[fa] = w[fa] + fs
      let c = half[ga] - half[fa]
      if g < f:
        # Ties (a cell lying entirely on a medial plane) go to the lower-index face.
        var onPlane = true
        let tol = T(64) * machEps(T) * (half[0] + half[1] + half[2])
        for vi in 0 ..< cell.n:
          if abs(vdot(w, cell.v[vi]) + c) > tol:
            onPlane = false
            break
        if onPlane:
          cell.n = 0
          break
      cell = clipHalf(cell, w, c)
      if cell.n < 3: break
    if mg > T(0) and cell.n >= 3:
      # Split at the zero-pressure surface so quadrature triangles never straddle it.
      # Store the positive contact region before the speculative margin region.
      var zw: PfVec[T]
      zw[fa] = -fs
      cells[f] = clipHalf(cell, zw, half[fa])
      cells[f + 6] = clipHalf(cell, vscale(zw, T(-1)), -half[fa])
    else:
      cells[f] = cell
  # Prefer exact edge-midpoint quadrature for the positive region; if the margin region makes
  # three-point quadrature exceed capacity, reduce only the margin region's sampling when possible.
  var posTri = 0
  for f in 0 .. 11:
    if cells[f].n >= 3:
      ntri += cells[f].n - 2
      if f < 6: posTri += cells[f].n - 2
  let mixed = 3 * ntri > PatchCapacity and 3 * posTri + (ntri - posTri) <= PatchCapacity and mg > T(0)
  let posPerTri = (if 3 * ntri <= PatchCapacity or mixed: 3 else: 1)
  if 3 * ntri > PatchCapacity: result.truncated = true
  let k = E / hm
  template toWorld(xl: PfVec[T]): PfVec[T] =
    vadd(pos, vadd(vscale(rot[0], xl[0]), vadd(vscale(rot[1], xl[1]), vscale(rot[2], xl[2]))))
  for ci in 0 .. 11:
    let f = ci mod 6
    let perTri = (if mixed and ci >= 6: 1 else: posPerTri)
    let cell = cells[ci]
    if cell.n < 3: continue
    let fa = f div 2
    let fs = (if f mod 2 == 0: T(1) else: T(-1))
    let g = max(-k * fs * nL[fa], gradFloor * k)
    template pr(xl: PfVec[T]): T =
      (if mg > T(0): k * (half[fa] - fs * xl[fa]) else: k * max(T(0), half[fa] - fs * xl[fa]))
    for i in 1 .. cell.n - 2:
      let a = cell.v[0]
      let b = cell.v[i]
      let c = cell.v[i + 1]
      let ta = T(0.5) * vnorm(vcross(vsub(b, a), vsub(c, a)))
      if ta <= T(0): continue
      if perTri == 3:
        for m in [vscale(vadd(a, b), T(0.5)), vscale(vadd(b, c), T(0.5)), vscale(vadd(c, a), T(0.5))]:
          result.addPoint(toWorld(m), ta / T(3), pr(m), g, mg > T(0), ci < 6)
      else:
        let m = vscale(vadd(a, vadd(b, c)), T(1) / T(3))
        result.addPoint(toWorld(m), ta, pr(m), g, mg > T(0), ci < 6)
  result.finalizePatch()

# --- Sphere vs sphere ----------------------------------------------------------------------------

func equalPressureAxial*[T: SomeFloat](E1, r1, E2, r2, D, s: T; iterations: int; margin = T(0)): T =
  ## Axial coordinate t (from centre 1 toward centre 2, distance D apart) at radial distance s where the
  ## two (linearly extended) sphere fields are equal, by bisection between the two surfaces (inflated by
  ## margin / 2 each); the bracket widens to [0, D] when the surfaces do not bracket the root.
  template f(t: T): T =
    E1 * (T(1) - sqrt(t * t + s * s) / r1) - E2 * (T(1) - sqrt((D - t) * (D - t) + s * s) / r2)
  let R1 = r1 + T(0.5) * margin
  let R2 = r2 + T(0.5) * margin
  var lo = D - sqrt(max(T(0), R2 * R2 - s * s))
  var hi = sqrt(max(T(0), R1 * R1 - s * s))
  if lo > hi: swap(lo, hi)
  if margin > T(0) and (f(lo) < T(0) or f(hi) > T(0)):
    lo = T(0)
    hi = D
  for _ in 0 ..< iterations:
    let mid = T(0.5) * (lo + hi)
    if f(mid) > T(0): lo = mid else: hi = mid
  T(0.5) * (lo + hi)

func sphereVsSpherePatch*[T: SomeFloat](E1, r1: T; c1: PfVec[T]; E2, r2: T; c2: PfVec[T]; rings = 16;
                                        sectors = 8; iterations = (when T is float32: 12 else: 30);
                                        gradFloor = T(1e-3); margin = T(0)): PatchQuad[T] =
  ## Two compliant spheres. Normal points from sphere 1 to sphere 2; area weights are projected areas
  ## on the plane orthogonal to the normal (the net axial force is the projected-area integral). With
  ## margin > 0 both fields are extended by margin / 2 (speculative points with p <= 0).
  let dv = vsub(c2, c1)
  let D = vnorm(dv)
  result.depth = r1 + r2 - D
  let mg = max(T(0), margin)
  if result.depth <= -mg or D <= T(0) or rings < 1 or sectors < 1: return
  let n = vscale(dv, T(1) / D)
  result.normal = n
  if D <= abs(r1 - r2): return
  let R1 = r1 + T(0.5) * mg
  let R2 = r2 + T(0.5) * mg
  let a = (D * D + R1 * R1 - R2 * R2) / (T(2) * D)
  let smax = sqrt(max(T(0), R1 * R1 - a * a))
  let c0 = equalPressureAxial(E1, r1, E2, r2, D, T(0), iterations, mg)
  if c0 <= T(0) or c0 >= R1 or smax <= T(0): return
  let (t1, t2) = orthonormalBasis(n)
  let nr = min(rings, PatchCapacity)
  let ns = max(1, min(sectors, PatchCapacity div nr))
  if ns < sectors: result.truncated = true
  let den = R1 * R1 - c0 * c0
  template sOf(rho: T): T = smax * sqrt(max(T(0), (rho * rho - c0 * c0) / den))
  for k in 0 ..< nr:
    let rho0 = c0 + (R1 - c0) * T(k) / T(nr)
    let rho1 = c0 + (R1 - c0) * T(k + 1) / T(nr)
    let s0 = sOf(rho0)
    let s1 = sOf(rho1)
    let ann = T(PI) * (s1 * s1 - s0 * s0)
    let sm = sOf(T(0.5) * (rho0 + rho1))
    let t = equalPressureAxial(E1, r1, E2, r2, D, sm, iterations, mg)
    let q1 = sqrt(t * t + sm * sm)
    let q2 = sqrt((D - t) * (D - t) + sm * sm)
    let p = E1 * (T(1) - q1 / r1)
    let g1 = E1 * abs(t) / (r1 * max(q1, machEps(T)))
    let g2 = E2 * abs(D - t) / (r2 * max(q2, machEps(T)))
    let g = max(g1 * g2 / max(g1 + g2, machEps(T)), gradFloor * min(E1 / r1, E2 / r2))
    let base = vadd(c1, vscale(n, t))
    for j in 0 ..< ns:
      let ang = T(2) * T(PI) * (T(j) + T(0.5)) / T(ns)
      let x = vadd(base, vadd(vscale(t1, sm * cos(ang)), vscale(t2, sm * sin(ang))))
      result.addPoint(x, ann / T(ns), p, g, mg > T(0))
  result.finalizePatch()

func sphereSphereForceOracle*[T: SomeFloat](E1, r1, E2, r2, D: T; rings = 2000; iterations = 60): T =
  ## High-resolution reference for the net axial force of two compliant spheres (midpoint rule in the
  ## radial coordinate, bisection to the equal-pressure surface). For tests and validation.
  if r1 + r2 - D <= T(0) or D <= abs(r1 - r2): return T(0)
  let a = (D * D + r1 * r1 - r2 * r2) / (T(2) * D)
  let smax = sqrt(max(T(0), r1 * r1 - a * a))
  for k in 0 ..< rings:
    let s0 = smax * T(k) / T(rings)
    let s1 = smax * T(k + 1) / T(rings)
    let sm = T(0.5) * (s0 + s1)
    let t = equalPressureAxial(E1, r1, E2, r2, D, sm, iterations)
    let p = E1 * max(T(0), T(1) - sqrt(t * t + sm * sm) / r1)
    result += T(PI) * (s1 * s1 - s0 * s0) * p
