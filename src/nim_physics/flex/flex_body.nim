## Floating-frame modal beam: inertia invariants and Newmark integration (Slice 88).
## The floating frame is the host frame; the root is clamped (tangent frame).
## The host carries the undeformed beam mass and inertia. Modal equations are linear
## in the deformation; the rigid host inertia does not vary with q.
import std/math
import ../math/[scalar, vec3, mat3]
import ../dynamics/arena
import ./beam_fe3d
import ./sym_eigen
from cg/universal_onb3d_nim/src/onb3d_lib as cgOnb import nil

const
  MaxFlexElements* = 40
  MaxFlexModes* = 24

type
  Fv*[T: SomeFloat] = array[3, T]
  Fm*[T: SomeFloat] = array[3, array[3, T]]

  FlexBeamDef*[T: SomeFloat] = object
    host*: BodyHandle
    rootLocal*: Vec3[T]
    axisLocal*: Vec3[T]
    axisYLocal*: Vec3[T]       ## zero selects an automatic perpendicular section axis
    L*, E*, G*, A*, Iy*, Iz*, J*, rho*: T
    elements*: int
    modes*: int
    zeta*: T                  ## modal damping ratio for every mode
    modeZeta*: array[MaxFlexModes, T]
    useModeZeta*: bool
    rayleighMass*, rayleighStiffness*: T
    stiffening*: bool
    gravityPrestress*: bool

  FlexMassProperties*[T: SomeFloat] = object
    mass*: T
    center*: Vec3[T]           ## undeformed centre of mass in host coordinates
    firstMoment*: Vec3[T]
    inertia*: Mat3[T]          ## about the host origin, host coordinates

  Compensated* = object
    value*: float64
    correction*: float64

  FlexEnergy*[T: SomeFloat] = object
    kinetic*, elastic*, prestress*, total*: T

  FlexLedger* = object
    initial*: float64
    frameWork*: Compensated        ## inertial and gravity loading of the relative deformation
    pointWork*: Compensated
    rotationalWork*: Compensated   ## Coriolis, centrifugal and Euler forces on deformation
    dissipated*: Compensated
    prestressWork*: Compensated    ## change of prestress potential at changing frame loading
    reactionWork*: Compensated     ## mechanical work delivered to the host by lagged impulses
    reactionAngularImpulse*: array[3, Compensated] ## world-space angular impulse delivered to the host

  FlexFrame*[T: SomeFloat] = object
    omega*, alpha*: Fv[T]
    a0*: Fv[T]                 ## specific force at the root
    aCom*: Fv[T]               ## host centre acceleration minus gravity
    gravity*: Fv[T]

  FlexState*[T: SomeFloat] = object
    q*, qd*, qdd*: seq[T]
    pending*: bool
    pendingForce*, pendingTorque*: Vec3[T]   ## world-space linear and angular impulse
    ledger*: FlexLedger
    stiffening*: bool
    loads*: seq[T]             ## projected point loads, cleared after each world frame
    hasLoads*: bool
    started*: bool
    prevLin*, prevAng*: Vec3[T]
    hasPrev*: bool
    frame*: FlexFrame[T]
    ## Generalized forces of the previous substep, grouped as in the ledger.
    prevForces*: seq[T]
    prevCent*, prevAxial*: T
    modalGrowth*: bool
    growthCount*: uint32
    couplingWarnings*: uint32

  FlexBody*[T: SomeFloat] = object
    def*: FlexBeamDef[T]
    nm*: int
    axes*: array[3, Fv[T]]     ## beam x, y, z axes in host coordinates, stored as rows -> use as columns
    nodes*: seq[Vec3[T]]       ## undeformed node positions, host coordinates
    phi*: seq[T]               ## [(node*6 + component)*nm + mode], host coordinates
    torsion*: seq[T]           ## ∫ rho Ip phi_torsion dm-like integral, per mode
    torsionS*: seq[T]
    s*: array[3, seq[T]]
    S*: array[9, seq[T]]
    p*: array[9, seq[T]]
    lambda*, g1*, g2*, damp*: seq[T]
    mass*: T
    state*: FlexState[T]
    # preallocated scratch
    lu*, kk*, cc*: seq[T]
    rhs*, qp*, vp*, forces*: seq[T]
    solveA*, solveX*: seq[float64]  ## double-precision solve; results are cast back to T

func add*(c: var Compensated; x: float64) {.inline.} =
  ## Neumaier compensated accumulation.
  let t = c.value + x
  if abs(c.value) >= abs(x):
    c.correction += (c.value - t) + x
  else:
    c.correction += (x - t) + c.value
  c.value = t

func total*(c: Compensated): float64 {.inline.} = c.value + c.correction

func fv*[T: SomeFloat](v: Vec3[T]): Fv[T] {.inline.} = [v.x, v.y, v.z]
func toVec*[T: SomeFloat](v: Fv[T]): Vec3[T] {.inline.} = vec3(v[0], v[1], v[2])
func fdot*[T: SomeFloat](a, b: Fv[T]): T {.inline.} = a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
func fcross*[T: SomeFloat](a, b: Fv[T]): Fv[T] {.inline.} =
  [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]
func fmul*[T: SomeFloat](m: Fm[T]; v: Fv[T]): Fv[T] =
  for i in 0 ..< 3:
    for j in 0 ..< 3: result[i] += m[i][j]*v[j]
func skew*[T: SomeFloat](w: Fv[T]): Fm[T] =
  result[0][1] = -w[2]
  result[0][2] = w[1]
  result[1][0] = w[2]
  result[1][2] = -w[0]
  result[2][0] = -w[1]
  result[2][1] = w[0]
func flexFinite*[T: SomeFloat](x: T): bool {.inline.} = classify(x) notin {fcNan, fcInf, fcNegInf}
func flexFinite*[T: SomeFloat](v: Vec3[T]): bool {.inline.} =
  flexFinite(v.x) and flexFinite(v.y) and flexFinite(v.z)

func initFlexBeamDef*[T: SomeFloat](host: BodyHandle; L, E, G, A, Iy, Iz, J, rho: T;
                      elements = 10; modes = 6): FlexBeamDef[T] =
  FlexBeamDef[T](host: host, rootLocal: zeroVec3[T](), axisLocal: vec3(T(1), T(0), T(0)),
    axisYLocal: zeroVec3[T](), L: L, E: E, G: G, A: A, Iy: Iy, Iz: Iz, J: J, rho: rho,
    elements: elements, modes: modes, zeta: T(0), stiffening: true, gravityPrestress: true,
    useModeZeta: false, rayleighMass: T(0), rayleighStiffness: T(0))

func properties*[T: SomeFloat](d: FlexBeamDef[T]): BeamProperties =
  initBeamProperties(float64(d.L), float64(d.E), float64(d.G), float64(d.A),
    float64(d.Iy), float64(d.Iz), float64(d.J), float64(d.rho), float64(d.Iy) + float64(d.Iz))

func frameAxes*[T: SomeFloat](d: FlexBeamDef[T]): array[3, Fv[float64]] =
  if d.elements < 1 or d.elements > MaxFlexElements:
    raise newException(ValueError, "flex beam: elements must be in 1..40")
  if d.modes < 1 or d.modes > MaxFlexModes or d.modes > 6*d.elements:
    raise newException(ValueError, "flex beam: invalid number of modes (1..24)")
  validateBeam(d.properties, d.elements)
  if not (flexFinite(d.rootLocal) and flexFinite(d.axisLocal) and flexFinite(d.axisYLocal)):
    raise newException(ValueError, "flex beam: non-finite frame")
  for z in [d.zeta, d.rayleighMass, d.rayleighStiffness]:
    if not flexFinite(z) or z < T(0):
      raise newException(ValueError, "flex beam: damping must be finite and non-negative")
  if d.useModeZeta:
    for i in 0 ..< d.modes:
      if not flexFinite(d.modeZeta[i]) or d.modeZeta[i] < T(0):
        raise newException(ValueError, "flex beam: invalid modal damping")
  var x = [float64(d.axisLocal.x), float64(d.axisLocal.y), float64(d.axisLocal.z)]
  let nx = sqrt(fdot(x, x))
  if not (nx > 0.0) or not flexFinite(nx):
    raise newException(ValueError, "flex beam: axisLocal must be non-zero")
  for i in 0 ..< 3: x[i] /= nx
  var y: Fv[float64]
  if d.axisYLocal == zeroVec3[T]():
    let (t1, _) = cgOnb.duffOnb(cgOnb.onbVec3(x[0], x[1], x[2]))
    y = [t1.x, t1.y, t1.z]
    # Keep the natural section orientation for the default +x beam.
    if abs(x[0] - 1.0) < 1e-15: y = [0.0, 1.0, 0.0]
  else:
    y = [float64(d.axisYLocal.x), float64(d.axisYLocal.y), float64(d.axisYLocal.z)]
    let ny = sqrt(fdot(y, y))
    if not (ny > 0.0): raise newException(ValueError, "flex beam: invalid section axis")
    for i in 0 ..< 3: y[i] /= ny
    let proj = fdot(x, y)
    for i in 0 ..< 3: y[i] -= proj*x[i]
  let ny = sqrt(fdot(y, y))
  if ny < 1e-8: raise newException(ValueError, "flex beam: section axis is parallel to beam axis")
  for i in 0 ..< 3: y[i] /= ny
  result = [x, y, fcross(x, y)]

func flexBeamMassProperties*[T: SomeFloat](d: FlexBeamDef[T]): FlexMassProperties[T] =
  ## Undeformed beam mass properties about the host origin.
  let ax = frameAxes(d)
  let l = float64(d.L)
  let m = float64(d.rho)*float64(d.A)*l
  let o = [float64(d.rootLocal.x), float64(d.rootLocal.y), float64(d.rootLocal.z)]
  var second: Fm[float64]
  let s1 = l*l/2.0
  let s2 = l*l*l/3.0
  let lin = float64(d.rho)*float64(d.A)
  for i in 0 ..< 3:
    for j in 0 ..< 3:
      second[i][j] = m*o[i]*o[j] + lin*(o[i]*ax[0][j] + o[j]*ax[0][i])*s1 +
                     lin*ax[0][i]*ax[0][j]*s2
      # Iz = ∫ y^2 dA, Iy = ∫ z^2 dA
      second[i][j] += float64(d.rho)*l*(float64(d.Iz)*ax[1][i]*ax[1][j] +
                                        float64(d.Iy)*ax[2][i]*ax[2][j])
  let tr = second[0][0]+second[1][1]+second[2][2]
  var c, f: Fv[T]
  for i in 0 ..< 3:
    c[i] = T(o[i] + ax[0][i]*l/2.0)
    f[i] = T(m*(o[i] + ax[0][i]*l/2.0))
  var it: Fm[T]
  for i in 0 ..< 3:
    for j in 0 ..< 3:
      it[i][j] = T((if i == j: tr else: 0.0) - second[i][j])
  result.mass = T(m)
  result.center = toVec(c)
  result.firstMoment = toVec(f)
  result.inertia = mat3FromColumns(
    vec3(it[0][0], it[1][0], it[2][0]),
    vec3(it[0][1], it[1][1], it[2][1]),
    vec3(it[0][2], it[1][2], it[2][2]))

func castSeq[T: SomeFloat](_: typedesc[T]; a: seq[float64]): seq[T] =
  result = newSeq[T](a.len)
  for i in 0 ..< a.len:
    result[i] = T(a[i])
    if not flexFinite(result[i]):
      raise newException(ValueError, "flex beam: precomputed value exceeds scalar range")

proc allocateFlexScratch*[T: SomeFloat](b: var FlexBody[T]) =
  let n = b.nm
  b.lu = newSeq[T](n*n)
  b.kk = newSeq[T](n*n)
  b.cc = newSeq[T](n*n)
  b.rhs = newSeq[T](n)
  b.qp = newSeq[T](n)
  b.vp = newSeq[T](n)
  b.forces = newSeq[T](5*n)
  b.solveA = newSeq[float64](n*n)
  b.solveX = newSeq[float64](n)

proc initFlexBody*[T: SomeFloat](d: FlexBeamDef[T]; factor: CholeskyFactorizer = nil): FlexBody[T] =
  let ax = frameAxes(d)
  let n = d.modes
  let ne = d.elements
  let props = d.properties
  let fe = assembleBeam(float64, props, ne, clamped = true)
  let nd = fe.n
  let eig = solveSymEigen(float64, fe.k, fe.m, nd, n, factor)
  let l = float64(d.L)/float64(ne)
  let mu = float64(d.rho)*float64(d.A)
  let ip = float64(d.rho)*(float64(d.Iy)+float64(d.Iz))
  let root = [float64(d.rootLocal.x), float64(d.rootLocal.y), float64(d.rootLocal.z)]

  var phi = newSeq[float64]((ne+1)*6*n)
  result.nodes = newSeq[Vec3[T]](ne+1)
  for node in 0 .. ne:
    let x = float64(node)*l
    result.nodes[node] = vec3(T(root[0]+ax[0][0]*x), T(root[1]+ax[0][1]*x), T(root[2]+ax[0][2]*x))
    if node == 0: continue
    for c in 0 ..< 6:
      let group = (c div 3)*3
      for j in 0 ..< 3:
        for m in 0 ..< n:
          phi[(node*6+c)*n+m] += ax[j][c-group]*eig.vectors[(6*(node-1)+group+j)*n+m]

  var sv: array[3, seq[float64]]
  var pp, ss: array[9, seq[float64]]
  for k in 0 ..< 3: sv[k] = newSeq[float64](n)
  for k in 0 ..< 9:
    pp[k] = newSeq[float64](n)
    ss[k] = newSeq[float64](n*n)
  var tor = newSeq[float64](n)
  var torS = newSeq[float64](n*n)

  # Continuous integrals of the interpolated fields: exact equivalent of the
  # consistent-mass contractions, including Hermite rotational coupling.
  # Four-point Gauss integrates products of cubic fields (degree 6) exactly.
  let ga = sqrt((3.0 + 2.0*sqrt(6.0/5.0))/7.0)
  let gb = sqrt((3.0 - 2.0*sqrt(6.0/5.0))/7.0)
  let wa = (18.0-sqrt(30.0))/36.0
  let wb = (18.0+sqrt(30.0))/36.0
  let gp = [-ga, -gb, gb, ga]
  let gw = [wa, wb, wb, wa]
  var sh: array[3, seq[float64]]
  for k in 0 ..< 3: sh[k] = newSeq[float64](n)
  var th = newSeq[float64](n)
  for e in 0 ..< ne:
    for g in 0 ..< gp.len:
      let xi = (gp[g]+1.0)/2.0
      let x = (float64(e)+xi)*l
      let wt = gw[g]*l/2.0
      let shape = beamDisplacementShape(xi, l)
      for m in 0 ..< n:
        for k in 0 ..< 3: sh[k][m] = 0.0
        th[m] = 0.0
        for dof in 0 ..< 12:
          let node = e + dof div 6
          let c = dof mod 6
          if node == 0: continue
          let v = eig.vectors[(6*(node-1)+c)*n+m]
          for k in 0 ..< 3:
            if shape[k][dof] != 0.0:
              let amount = shape[k][dof]*v
              for h in 0 ..< 3: sh[h][m] += ax[k][h]*amount
        th[m] = (1.0-xi)*(if e == 0: 0.0 else: eig.vectors[(6*(e-1)+3)*n+m]) +
                xi*eig.vectors[(6*e+3)*n+m]
      var r: Fv[float64]
      for h in 0 ..< 3: r[h] = root[h] + ax[0][h]*x
      let wm = wt*mu
      for a in 0 ..< n:
        tor[a] += wt*ip*th[a]
        for k in 0 ..< 3:
          sv[k][a] += wm*sh[k][a]
          for j in 0 ..< 3: pp[k*3+j][a] += wm*sh[k][a]*r[j]
        for b in 0 ..< n:
          torS[a*n+b] += wt*ip*th[a]*th[b]
          for k in 0 ..< 3:
            if sh[k][a] != 0.0:
              for j in 0 ..< 3:
                ss[k*3+j][a*n+b] += wm*sh[k][a]*sh[j][b]

  proc reduce(mat: seq[float64]): seq[float64] =
    result = newSeq[float64](n*n)
    var tmp = newSeq[float64](nd*n)
    for i in 0 ..< nd:
      for j in max(0, i-11) .. min(nd-1, i+11):
        let v = mat[i*nd+j]
        if v != 0.0:
          for b in 0 ..< n: tmp[i*n+b] += v*eig.vectors[j*n+b]
    for a in 0 ..< n:
      for b in 0 ..< n:
        var s = 0.0
        for i in 0 ..< nd: s += eig.vectors[i*n+a]*tmp[i*n+b]
        result[a*n+b] = s

  result.def = d
  result.nm = n
  result.mass = T(mu*float64(d.L))
  for i in 0 ..< 3:
    for j in 0 ..< 3: result.axes[i][j] = T(ax[i][j])
  result.phi = castSeq(T, phi)
  result.torsion = castSeq(T, tor)
  result.torsionS = castSeq(T, torS)
  for k in 0 ..< 3: result.s[k] = castSeq(T, sv[k])
  for k in 0 ..< 9:
    result.S[k] = castSeq(T, ss[k])
    result.p[k] = castSeq(T, pp[k])
  result.g1 = castSeq(T, reduce(fe.g1))
  result.g2 = castSeq(T, reduce(fe.g2))
  result.lambda = newSeq[T](n)
  result.damp = newSeq[T](n)
  for m in 0 ..< n:
    let lam = eig.values[m]
    if not (lam > 0.0): raise newException(ValueError, "flex beam: non-positive modal stiffness")
    let z = if d.useModeZeta: float64(d.modeZeta[m]) else: float64(d.zeta)
    result.lambda[m] = T(lam)
    result.damp[m] = T(2.0*z*sqrt(lam) + float64(d.rayleighMass) + float64(d.rayleighStiffness)*lam)
    if not flexFinite(result.lambda[m]) or not flexFinite(result.damp[m]):
      raise newException(ValueError, "flex beam: modal stiffness exceeds scalar range")
  result.state = FlexState[T](
    q: newSeq[T](n), qd: newSeq[T](n), qdd: newSeq[T](n), loads: newSeq[T](n),
    prevForces: newSeq[T](5*n), stiffening: d.stiffening)
  result.allocateFlexScratch()

func luSolve*[T: SomeFloat](a: var seq[T]; x: var seq[T]; n: int): bool =
  ## Dense LU with partial pivoting, in place; no allocation.
  for i in 0 ..< n:
    var p = i
    var best = abs(a[i*n+i])
    for r in i+1 ..< n:
      if abs(a[r*n+i]) > best:
        best = abs(a[r*n+i])
        p = r
    if not (best > T(0)) or not flexFinite(best): return false
    if p != i:
      for c in 0 ..< n: swap(a[i*n+c], a[p*n+c])
      swap(x[i], x[p])
    let piv = a[i*n+i]
    for r in i+1 ..< n:
      let f = a[r*n+i]/piv
      a[r*n+i] = f
      if f != T(0):
        for c in i+1 ..< n: a[r*n+c] -= f*a[i*n+c]
        x[r] -= f*x[i]
  for i in countdown(n-1, 0):
    var s = x[i]
    for c in i+1 ..< n: s -= a[i*n+c]*x[c]
    x[i] = s/a[i*n+i]
    if not flexFinite(x[i]): return false
  true

func prestressCoeffs*[T: SomeFloat](b: FlexBody[T]; f: FlexFrame[T]): tuple[cent, axial: T] =
  if not b.state.stiffening: return (T(0), T(0))
  let wx = fdot(f.omega, b.axes[0])
  var cent = fdot(f.omega, f.omega) - wx*wx
  if cent < T(0): cent = T(0)
  var a0 = f.a0
  if not b.def.gravityPrestress:
    for k in 0 ..< 3: a0[k] += f.gravity[k]
  (cent, -fdot(a0, b.axes[0]))

func quadratic*(T: typedesc[SomeFloat]; m, q: openArray[T]; n: int): T =
  for i in 0 ..< n:
    for j in 0 ..< n: result += q[i]*m[i*n+j]*q[j]

func energyParts*[T: SomeFloat](b: FlexBody[T]): Fv[T] =
  ## Relative kinetic, elastic and prestress energy.
  let n = b.nm
  for i in 0 ..< n:
    result[0] += T(0.5)*b.state.qd[i]*b.state.qd[i]
    result[1] += T(0.5)*b.lambda[i]*b.state.q[i]*b.state.q[i]
  result[2] = T(0.5)*(b.state.prevCent*quadratic(T, b.g1, b.state.q, n) +
                      b.state.prevAxial*quadratic(T, b.g2, b.state.q, n))

func flexEnergyValue*[T: SomeFloat](b: FlexBody[T]): float64 =
  ## Same energy accumulated in float64 for ledger comparisons.
  let n = b.nm
  for i in 0 ..< n:
    result += 0.5*float64(b.state.qd[i])*float64(b.state.qd[i])
    result += 0.5*float64(b.lambda[i])*float64(b.state.q[i])*float64(b.state.q[i])
    for j in 0 ..< n:
      let kg = float64(b.state.prevCent)*float64(b.g1[i*n+j]) +
               float64(b.state.prevAxial)*float64(b.g2[i*n+j])
      result += 0.5*kg*float64(b.state.q[i])*float64(b.state.q[j])

func ledgerResidual*[T: SomeFloat](b: FlexBody[T]): float64 =
  ## Current relative energy minus initial energy and booked work.
  let l = b.state.ledger
  b.flexEnergyValue() - l.initial - l.frameWork.total - l.pointWork.total -
    l.rotationalWork.total + l.dissipated.total - l.prestressWork.total

func sumVec[T: SomeFloat](b: FlexBody[T]; z: openArray[T]): Fv[T] =
  for k in 0 ..< 3:
    for a in 0 ..< b.nm: result[k] += b.s[k][a]*z[a]

func corrPos[T: SomeFloat](b: FlexBody[T]; z: openArray[T]): Fm[T] =
  ## ∫ u(z)_k r_l dm
  for k in 0 ..< 3:
    for l in 0 ..< 3:
      var s = T(0)
      for a in 0 ..< b.nm: s += b.p[k*3+l][a]*z[a]
      result[k][l] = s

func corrTwo[T: SomeFloat](b: FlexBody[T]; x, y: openArray[T]): Fm[T] =
  ## ∫ u(x)_k u(y)_l dm
  let n = b.nm
  var sy: array[3, array[MaxFlexModes, T]]
  for k in 0 ..< 3:
    for l in 0 ..< 3:
      var total = T(0)
      for a in 0 ..< n:
        if x[a] == T(0): continue
        var row = T(0)
        let base = a*n
        for c in 0 ..< n: row += b.S[k*3+l][base+c]*y[c]
        total += x[a]*row
      result[k][l] = total
  discard sy

func tensorCross[T: SomeFloat](t: Fm[T]): Fv[T] {.inline.} =
  ## From t[k][l] = ∫ X_k Y_l to ∫ X × Y.
  [t[1][2]-t[2][1], t[2][0]-t[0][2], t[0][1]-t[1][0]]

func transposeM[T: SomeFloat](t: Fm[T]): Fm[T] =
  for i in 0 ..< 3:
    for j in 0 ..< 3: result[i][j] = t[j][i]

func applyRight[T: SomeFloat](t, m: Fm[T]): Fm[T] =
  ## ∫ X_k (M Y)_l from ∫ X_k Y_j.
  for k in 0 ..< 3:
    for l in 0 ..< 3:
      for j in 0 ..< 3: result[k][l] += t[k][j]*m[l][j]

func flexMomentum*[T: SomeFloat](b: FlexBody[T]; omega: Fv[T]): tuple[linear, angular: Fv[T]] =
  ## Deformation contribution to momentum, host coordinates, about the host origin.
  ## The undeformed rigid momentum is carried by the host itself.
  let q = b.state.q
  let v = b.state.qd
  let u = sumVec(b, q)
  let ud = sumVec(b, v)
  let wu = fcross(omega, u)
  for k in 0 ..< 3: result.linear[k] = ud[k] + wu[k]
  let pq = corrPos(b, q)
  let pv = corrPos(b, v)
  let qq = corrTwo(b, q, q)
  let qv = corrTwo(b, q, v)
  let om = skew(omega)
  var t: Fm[T]
  let rV = transposeM(pv)             # ∫ r v
  let rQ = transposeM(pq)
  let rWq = applyRight(rQ, om)        # ∫ r (ω × u)
  let uWr = applyRight(pq, om)        # ∫ u (ω × r)
  let uWq = applyRight(qq, om)        # ∫ u (ω × u)
  for k in 0 ..< 3:
    for l in 0 ..< 3:
      t[k][l] = rV[k][l] + rWq[k][l] + uWr[k][l] + qv[k][l] + uWq[k][l]
  result.angular = tensorCross(t)
  var twist = T(0)
  for a in 0 ..< b.nm: twist += b.torsion[a]*v[a]
  for k in 0 ..< 3: result.angular[k] += b.axes[0][k]*twist

func flexParticipation*[T: SomeFloat](b: FlexBody[T]; mode: int): array[6, T] =
  ## Host-frame linear and angular momentum (about the host origin) of unit modal velocity
  ## in the undeformed configuration: [∫φ dm; ∫ r×φ dm + torsion]. Slice 89 coupling.
  var z: array[MaxFlexModes, T]
  z[mode] = T(1)
  let lin = sumVec(b, z.toOpenArray(0, b.nm-1))
  let ang = tensorCross(transposeM(corrPos(b, z.toOpenArray(0, b.nm-1))))
  for k in 0 ..< 3:
    result[k] = lin[k]
    result[3+k] = ang[k] + b.axes[0][k]*b.torsion[mode]

func flexDeflectionMoment*[T: SomeFloat](b: FlexBody[T]): Vec3[T] =
  ## Integrated deformation displacement ∫ u dm, host coordinates.
  toVec(sumVec(b, b.state.q))

func operators[T: SomeFloat](f: FlexFrame[T]): tuple[om, b: Fm[T]] =
  result.om = skew(f.omega)
  let al = skew(f.alpha)
  for k in 0 ..< 3:
    for l in 0 ..< 3:
      result.b[k][l] = al[k][l]
      for j in 0 ..< 3: result.b[k][l] += result.om[k][j]*result.om[j][l]

proc assembleOperators[T: SomeFloat](b: var FlexBody[T]; f: FlexFrame[T]) =
  let n = b.nm
  let (om, bb) = operators(f)
  let (cent, axial) = b.prestressCoeffs(f)
  # a0 at the root, whereas p uses positions relative to the host origin.
  let root = fv(b.def.rootLocal)
  let rootRot = fmul(bb, root)
  var base: Fv[T]
  for k in 0 ..< 3: base[k] = f.a0[k] - rootRot[k]
  let axAlpha = fdot(f.alpha, b.axes[0])
  for i in 0 ..< n:
    var force = b.state.loads[i] - b.torsion[i]*axAlpha
    for k in 0 ..< 3:
      force -= b.s[k][i]*base[k]
      for l in 0 ..< 3: force -= b.p[k*3+l][i]*bb[k][l]
    b.forces[i] = force - b.state.loads[i]   # frame load
    b.forces[n+i] = b.state.loads[i]         # point load
    for j in 0 ..< n:
      var d = T(0)
      var c = T(0)
      for kl in 0 ..< 9:
        let s = b.S[kl][i*n+j]
        if s != T(0):
          let k = kl div 3
          let l = kl mod 3
          d += bb[k][l]*s
          c += T(2)*om[k][l]*s
      let idx = i*n+j
      b.kk[idx] = cent*b.g1[idx] + axial*b.g2[idx] + d
      if i == j:
        b.kk[idx] += b.lambda[i]
      b.cc[idx] = c
      if i == j: b.cc[idx] += b.damp[i]

proc categoryForces[T: SomeFloat](b: var FlexBody[T]; f: FlexFrame[T]; acc: openArray[T]) =
  ## Fill force groups 2..4 for the current q, qd. Groups: 0 frame, 1 point,
  ## 2 rotating-frame deformation, 3 damping, 4 elastic + prestress.
  let n = b.nm
  discard acc
  let (om, bb) = operators(f)
  let (cent, axial) = b.prestressCoeffs(f)
  for i in 0 ..< n:
    var rot, pot = T(0)
    for j in 0 ..< n:
      let idx = i*n+j
      let kp = cent*b.g1[idx] + axial*b.g2[idx] + (if i == j: b.lambda[i] else: T(0))
      pot -= kp*b.state.q[j]
      for kl in 0 ..< 9:
        let s = b.S[kl][idx]
        if s != T(0):
          let k = kl div 3
          let l = kl mod 3
          rot -= bb[k][l]*s*b.state.q[j] + T(2)*om[k][l]*s*b.state.qd[j]
    b.forces[2*n+i] = rot
    b.forces[3*n+i] = -b.damp[i]*b.state.qd[i]
    b.forces[4*n+i] = pot

proc potentialIndefinite[T: SomeFloat](b: var FlexBody[T]; f: FlexFrame[T]): bool =
  ## Cholesky test of the symmetric part of the tangent stiffness.
  let n = b.nm
  let (_, bb) = operators(f)
  let (cent, axial) = b.prestressCoeffs(f)
  var scale = T(0)
  for i in 0 ..< n:
    for j in 0 ..< n:
      var d = T(0)
      for kl in 0 ..< 9:
        let k = kl div 3
        let l = kl mod 3
        # Use only centrifugal softening; Euler term is not a restoring potential.
        d += (bb[k][l] - skew(f.alpha)[k][l])*b.S[kl][i*n+j]
      b.lu[i*n+j] = cent*b.g1[i*n+j] + axial*b.g2[i*n+j] + d
    b.lu[i*n+i] += b.lambda[i]
    scale = max(scale, b.lambda[i])
  for i in 0 ..< n:
    for j in i+1 ..< n:
      let avg = T(0.5)*(b.lu[i*n+j]+b.lu[j*n+i])
      b.lu[i*n+j] = avg
      b.lu[j*n+i] = avg
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = b.lu[i*n+j]
      for k in 0 ..< j: s -= b.lu[i*n+k]*b.lu[j*n+k]
      if i == j:
        if not (s > T(0)) or not flexFinite(s): return true
        b.lu[i*n+j] = sqrt(s)
      else:
        b.lu[i*n+j] = s/b.lu[j*n+j]
  discard scale
  false

proc flexReaction[T: SomeFloat](b: FlexBody[T]; f: FlexFrame[T]): tuple[force, torque: Fv[T]] =
  ## Equal and opposite inertial force and moment about the host origin due to deformation.
  let q = b.state.q
  let v = b.state.qd
  let a = b.state.qdd
  let (om, bb) = operators(f)
  let u = sumVec(b, q)
  let du = sumVec(b, v)
  let ddu = sumVec(b, a)
  let c1 = fmul(om, du)
  let c2 = fmul(bb, u)
  for k in 0 ..< 3:
    result.force[k] = -(ddu[k] + T(2)*c1[k] + c2[k])

  # ΔA = ü + 2 Ω u̇ + B u
  # moment = ∫ r×ΔA + ∫ u×(a_com - g + B r) + ∫ u×ΔA
  let ra = transposeM(corrPos(b, a))
  let rv = transposeM(corrPos(b, v))
  let rq = transposeM(corrPos(b, q))
  let pq = corrPos(b, q)
  let qa = corrTwo(b, q, a)
  let qv = corrTwo(b, q, v)
  let qq = corrTwo(b, q, q)
  let rvOm = applyRight(rv, om)
  let rqB = applyRight(rq, bb)
  let uBr = applyRight(pq, bb)
  let qvOm = applyRight(qv, om)
  let qqB = applyRight(qq, bb)
  var t: Fm[T]
  for k in 0 ..< 3:
    for l in 0 ..< 3:
      t[k][l] = ra[k][l] + T(2)*rvOm[k][l] + rqB[k][l] + uBr[k][l] +
                qa[k][l] + T(2)*qvOm[k][l] + qqB[k][l]
  let m = tensorCross(t)
  let mg = fcross(u, f.aCom)
  var twist = T(0)
  for i in 0 ..< b.nm: twist += b.torsion[i]*a[i]
  for k in 0 ..< 3:
    result.torque[k] = -(m[k] + mg[k] + b.axes[0][k]*twist)

proc markGrowth*[T: SomeFloat](b: var FlexBody[T]) =
  if not b.state.modalGrowth: inc b.state.growthCount
  b.state.modalGrowth = true

proc advanceFlex*[T: SomeFloat](b: var FlexBody[T]; f: FlexFrame[T]; h: T; restart = false): tuple[force, torque: Fv[T]] =
  ## One Newmark average-acceleration substep (beta = 1/4, gamma = 1/2).
  let n = b.nm
  b.assembleOperators(f)
  let (cent, axial) = b.prestressCoeffs(f)
  let h2 = h*h

  if restart and b.state.started:
    # Slice 89: re-evaluate the start acceleration with the current frame, so the
    # trapezoid sees one host acceleration over the step (equivalent to implicit
    # midpoint in momentum form; Note 363). The work ledger starts from these forces.
    b.categoryForces(f, b.state.q)
    for i in 0 ..< n:
      var acc = T(0)
      for g in 0 ..< 5: acc += b.forces[g*n+i]
      b.state.qdd[i] = acc
    for i in 0 ..< 5*n: b.state.prevForces[i] = b.forces[i]
  if not b.state.started:
    b.categoryForces(f, b.state.q)
    for i in 0 ..< n:
      var acc = T(0)
      for g in 0 ..< 5: acc += b.forces[g*n+i]
      b.state.qdd[i] = acc
    for i in 0 ..< 5*n: b.state.prevForces[i] = b.forces[i]
    if b.state.prevCent != cent or b.state.prevAxial != axial:
      let before = b.flexEnergyValue()
      b.state.prevCent = cent
      b.state.prevAxial = axial
      if b.state.ledger.initial == 0.0 and b.flexEnergyValue() == 0.0:
        discard before
      else:
        b.state.ledger.prestressWork.add(b.flexEnergyValue() - before)
    b.state.started = true

  # Solve in double precision: for stiff modes the acceleration is large and the
  # displacement predictor cancels significant digits in float32.
  discard h2
  let hh = float64(h)
  for i in 0 ..< n:
    var r = float64(b.forces[i]) + float64(b.forces[n+i])
    for j in 0 ..< n:
      let idx = i*n+j
      let qp = float64(b.state.q[j]) + hh*float64(b.state.qd[j]) +
               0.25*hh*hh*float64(b.state.qdd[j])
      let vp = float64(b.state.qd[j]) + 0.5*hh*float64(b.state.qdd[j])
      b.solveA[idx] = (if i == j: 1.0 else: 0.0) + 0.5*hh*float64(b.cc[idx]) +
                      0.25*hh*hh*float64(b.kk[idx])
      r -= float64(b.cc[idx])*vp + float64(b.kk[idx])*qp
    b.solveX[i] = r

  var ok = luSolve(b.solveA, b.solveX, n)
  if ok:
    for i in 0 ..< n:
      let acc = b.solveX[i]
      let qp = float64(b.state.q[i]) + hh*float64(b.state.qd[i]) +
               0.25*hh*hh*float64(b.state.qdd[i])
      let vp = float64(b.state.qd[i]) + 0.5*hh*float64(b.state.qdd[i])
      let q1 = T(qp + 0.25*hh*hh*acc)
      let v1 = T(vp + 0.5*hh*acc)
      let a1 = T(acc)
      if not flexFinite(q1) or not flexFinite(v1) or not flexFinite(a1): ok = false
      b.qp[i] = q1
      b.vp[i] = v1
      b.rhs[i] = a1
  if not ok:
    b.markGrowth()
    return
  # qp and vp now hold the new state. Book the work with endpoint-averaged forces.
  var oldQ: array[MaxFlexModes, T]
  for i in 0 ..< n:
    oldQ[i] = b.state.q[i]
  var potOld = 0.0
  for i in 0 ..< n:
    potOld += 0.5*float64(b.lambda[i])*float64(oldQ[i])*float64(oldQ[i])
    for j in 0 ..< n:
      potOld += 0.5*(float64(b.state.prevCent)*float64(b.g1[i*n+j]) +
                     float64(b.state.prevAxial)*float64(b.g2[i*n+j]))*float64(oldQ[i])*float64(oldQ[j])
  for i in 0 ..< n:
    b.state.q[i] = b.qp[i]
    b.state.qd[i] = b.vp[i]
    b.state.qdd[i] = b.rhs[i]
  b.categoryForces(f, b.state.q)
  var work: array[5, float64]
  for g in 0 ..< 5:
    for i in 0 ..< n:
      let dq = float64(b.state.q[i]) - float64(oldQ[i])
      work[g] += dq*0.5*(float64(b.state.prevForces[g*n+i]) + float64(b.forces[g*n+i]))
  var potNew = 0.0
  for i in 0 ..< n:
    potNew += 0.5*float64(b.lambda[i])*float64(b.state.q[i])*float64(b.state.q[i])
    for j in 0 ..< n:
      potNew += 0.5*(float64(cent)*float64(b.g1[i*n+j]) +
                     float64(axial)*float64(b.g2[i*n+j]))*float64(b.state.q[i])*float64(b.state.q[j])
  b.state.ledger.frameWork.add(work[0])
  b.state.ledger.pointWork.add(work[1])
  b.state.ledger.rotationalWork.add(work[2])
  b.state.ledger.dissipated.add(-work[3])
  b.state.ledger.prestressWork.add(potNew - potOld + work[4])
  for i in 0 ..< 5*n: b.state.prevForces[i] = b.forces[i]
  b.state.prevCent = cent
  b.state.prevAxial = axial
  b.state.frame = f

  # Growth detection: indefinite tangent stiffness or deflection beyond the linear range.
  var growth = b.potentialIndefinite(f)
  let d = b.def
  let ei = min(d.Iy, d.Iz)*d.E
  let compression = fdot(f.a0, b.axes[0])*d.rho*d.A*d.L
  if b.state.stiffening and compression >= T(7.84)*ei/(d.L*d.L):
    growth = true
  let tip = b.def.elements
  var disp2 = T(0)
  for k in 0 ..< 3:
    var u = T(0)
    for m in 0 ..< n: u += b.phi[(tip*6+k)*n+m]*b.state.q[m]
    disp2 += u*u
  if disp2 > d.L*d.L: growth = true
  if growth: b.markGrowth()
  else: b.state.modalGrowth = false

  result = b.flexReaction(f)

type
  FlexHandle* = object
    index*, gen*: uint32

  FlexSlot*[T: SomeFloat] = object
    alive*: bool
    gen*: uint32
    body*: FlexBody[T]

  FlexCapture*[T: SomeFloat] = object
    lin*, ang*: Vec3[T]
    pos*: Vec3[T]
    momentum*, angular*, offset*: Vec3[T]  ## world-space deformation momentum before the pending impulse
    predF*, predT*: Vec3[T]   ## condensed reaction already applied to a dynamic host this substep (Slice 89)
    hasPred*: bool
    condensed*: bool          ## beam advances with the consistent-start (restart) Newmark step
    constrained*: bool        ## host has joints or contacts: lagged Slice 88 coupling is kept
    kappa*: T                 ## coupling number rho(M^-1 K) of the host at the last prediction

  FlexDry*[T: SomeFloat] = object
    ## Preallocated copy of the mutable modal state for the condensed-coupling dry run,
    ## plus the host-frame unit-mass modal participation [∫φ dm; ∫r×φ dm] per mode.
    q*, qd*, qdd*, prevForces*: seq[T]
    ledger*: FlexLedger
    frame*: FlexFrame[T]
    prevCent*, prevAxial*: T
    started*, modalGrowth*, pending*, hasPrev*: bool
    growthCount*: uint32
    pendingForce*, pendingTorque*, prevLin*, prevAng*: Vec3[T]
    part*: seq[array[6, T]]
    kfd*: array[6, array[6, float64]]   ## per-beam finite-difference sensitivity (verification mode)


  FlexSystem*[T: SomeFloat] = object
    slots*: seq[FlexSlot[T]]
    liveCount*: int
    couplingWarnings*: uint32
    capture*: seq[FlexCapture[T]]
    dry*: seq[FlexDry[T]]       ## transient, rebuilt on add and restore
    fdSensitivity*: bool         ## verification only: finite-difference reaction sensitivity
    lagged*: bool                ## verification only: Slice 88 one-substep-lagged coupling for every host
    poolPtr*: pointer
