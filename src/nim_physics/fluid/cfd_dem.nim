## Slice 80 — unresolved CFD-DEM: volume-averaged coupling between DEM spheres and a MAC fluid.
##
## Closures, trilinear transfer and the weighted-Laplacian helper come from
## cg/universal_cfd_dem_closures_nim. EulerianFluid.p keeps its usual kinematic meaning
## (physical pressure / fluidDensity); multiply by fluidDensity to obtain pascals.
##
## Out of scope (OQ-S80-4): grains whose centre lies in a solid cell get no drag and no
## pressure force; solid cells have void fraction epsMin.

import std/math
import ../math/vec3
import cg/universal_cfd_dem_closures_nim/src/cfd_dem_closures_lib as cl
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib as mg
import cg/universal_fluid_coupling3d_nim/src/fluid_coupling3d_lib as fc

export cl

type
  CfdDemClosure* = enum
    cdGidaspow,          ## Ergun below eps = 0.8, Wen-Yu otherwise
    cdDiFelice,
    cdSchillerNaumann    ## isolated grain, no voidage correction

  CfdDemConfig*[T: SomeFloat] = object
    closure*: CfdDemClosure
    epsMin*: T
    fluidViscosity*: T     ## dynamic viscosity, Pa s; must equal fluidDensity * nu
    pressureForce*: bool   ## model A: -V_p grad(p)
    enabled*: bool

  CfdDemStats*[T: SomeFloat] = object
    momentumExchanged*: Vec3[T]  ## cumulative impulse delivered to grains by drag (N s)
    fluidMomentumExchanged*: Vec3[T] ## cumulative impulse actually spread to the fluid
    pressureImpulse*: Vec3[T]    ## cumulative model-A pressure impulse on grains
    dragWork*: T                 ## cumulative work of drag on grains (J)
    exchangeEnergyChange*: T     ## KE change of both phases during the last drag exchange
    maxEpsChange*: T
    continuityResidual*: T       ## max |div(eps_f u) + (eps - eps_prev)/dt| (1/s)
    cgIters*: int
    minSlipRatio*, maxSlipRatio*: T ## over grains with nonzero slip, immediately around each exchange

  CfdDemHandle* = distinct int32

  FaceEpsOp*[T: SomeFloat] = object
    ## E x = sum over non-solid neighbours of (eps_f - 1) (x_c - x_n).
    dims*: GridDims
    edges*: seq[LatticeEdge[T]]
    active*: seq[uint8]
    dirichlet*: bool

  CfdDemState*[T: SomeFloat] = object
    granular*, fluid*: int32
    cfg*: CfdDemConfig[T]
    eps*, epsPrev*: seq[T]
    faceEps*: array[3, seq[T]]
    faceMass*: array[3, seq[T]]  ## rho_f eps_f h^3; 0 on prescribed faces
    counts*: seq[int32]
    op*: FaceEpsOp[T]
    stats*: CfdDemStats[T]
    pressureValid*: bool
    solidDensity*: T
    meanPressureGrad*: Vec3[T]   ## uniform supporting pressure gradient in a fully periodic box (Pa/m)
    plantedControl*: bool        ## verification control: perturbs one spread weight (not serialized)
    cycleDt*: T                  ## remaining fluid time when coupling is subcycled
    continuityDt*: T             ## world substep used for the void-fraction change rate
    predicted*: bool
    predictedDt*: T
    predictedPressure*: seq[T]
    contactAccel*: seq[Vec3[T]]  ## mean contact acceleration of the previous DEM interval
    fluidAccel*: seq[Vec3[T]]    ## current fluid acceleration applied during DEM (transient)
    grainStart*: seq[Vec3[T]]    ## scratch
    cycleVel*: seq[Vec3[T]]      ## scratch
    exchangeSlip*: seq[Vec3[T]]  ## slip immediately after the last drag exchange (transient)
    exchangeSeen*: seq[bool]
    correctionDt*: T
    correctionInterval*: T
    demPending*: bool
    ledgerActive*: bool          ## transient conservation tracking for a closed periodic box
    transportCorrection*: Vec3[T]
    fluidPressureImpulse*: Vec3[T]
    mixturePressureImpulse*: Vec3[T]
    ledgerGrainPressure0*: Vec3[T]
    hydrostatic*: seq[T]         ## scratch: analytically removed hydrostatic part of pressure

func initCfdDemConfig*[T: SomeFloat](fluidViscosity: T = T(0.001)): CfdDemConfig[T] =
  CfdDemConfig[T](closure: cdGidaspow, epsMin: T(0.35), fluidViscosity: fluidViscosity,
                  pressureForce: true, enabled: true)

func finiteCd[T](x: T): bool {.inline.} = x == x and x != T(Inf) and x != T(NegInf)

func cfdDemConfigError*[T: SomeFloat](cfg: CfdDemConfig[T]; rho, nu: T): string =
  if not finiteCd(cfg.epsMin) or cfg.epsMin <= T(0) or cfg.epsMin > T(1):
    return "CfdDemConfig: epsMin must be in (0, 1]"
  if not finiteCd(rho) or rho <= T(0):
    return "CfdDemConfig: fluid density must be finite and > 0"
  if not finiteCd(cfg.fluidViscosity) or cfg.fluidViscosity <= T(0):
    return "CfdDemConfig: fluidViscosity must be finite and > 0"
  let expected = rho * nu
  let tol = (when T is float32: T(1e-5) else: T(1e-10))
  if abs(cfg.fluidViscosity - expected) > tol * max(abs(cfg.fluidViscosity), abs(expected)):
    return "CfdDemConfig: fluidViscosity must equal fluidDensity * nu"
  ""

func cdComponent*[T](v: Vec3[T]; c: int): T {.inline.} =
  case c
  of 0: v.x
  of 1: v.y
  else: v.z

func cdSet[T](v: var Vec3[T]; c: int; x: T) {.inline.} =
  case c
  of 0: v.x = x
  of 1: v.y = x
  else: v.z = x

func cdFaceIndex*(d: GridDims; c, i, j, k: int): int {.inline.} =
  case c
  of 0: d.uIndex(i, j, k)
  of 1: d.vIndex(i, j, k)
  else: d.wIndex(i, j, k)

func cdFaceDims*(d: GridDims; c: int): array[3, int] {.inline.} =
  result = [d.nx, d.ny, d.nz]
  result[c] += 1

func latticeActive*[T](op: FaceEpsOp[T]; c: int): bool {.inline.} = op.active[c] != 0
func latticeEdge*[T](op: FaceEpsOp[T]; c, side: int): LatticeEdge[T] {.inline.} =
  op.edges[c * 6 + side]

proc applyExtra*[T: SomeFloat](op: var FaceEpsOp[T]; x: openArray[T]; y: var openArray[T]) =
  mixin addWeightedLaplacianExtra
  addWeightedLaplacianExtra(op, op.dims.cellCount, x, y)

proc constantNullSpace*[T: SomeFloat](op: FaceEpsOp[T]): bool {.inline.} =
  not op.dirichlet

func dragCoefficient*[T: SomeFloat](closure: CfdDemClosure; rho, mu, d, slip, eps: T): T {.inline.} =
  ## Per-grain linear drag coefficient (N s / m).
  case closure
  of cdGidaspow: gidaspowBeta(rho, mu, d, slip, eps)
  of cdDiFelice: diFeliceBeta(rho, mu, d, slip, eps)
  of cdSchillerNaumann: schillerNaumannBeta(rho, mu, d, slip)

proc initCfdDemState*[T: SomeFloat; F](f: F; granular, fluid: int32; cfg: CfdDemConfig[T]): CfdDemState[T] =
  let d = f.dims
  let n = d.cellCount
  result.granular = granular
  result.fluid = fluid
  result.cfg = cfg
  result.eps = newSeq[T](n)
  result.epsPrev = newSeq[T](n)
  for c in 0 ..< n:
    result.eps[c] = T(1)
    result.epsPrev[c] = T(1)
  result.counts = newSeq[int32](n)
  let counts = [d.uCount, d.vCount, d.wCount]
  for c in 0 .. 2:
    result.faceEps[c] = newSeq[T](counts[c])
    result.faceMass[c] = newSeq[T](counts[c])
    for q in 0 ..< counts[c]: result.faceEps[c][q] = T(1)
  result.op = FaceEpsOp[T](dims: d, edges: newSeq[LatticeEdge[T]](n * 6), active: newSeq[uint8](n))
  result.hydrostatic = newSeq[T](n)
  result.predictedPressure = newSeq[T](n)

func gridCoord*[T; F](f: F; x: Vec3[T]): array[3, T] {.inline.} =
  result = [(x.x - f.cfg.origin.x) / f.cfg.h, (x.y - f.cfg.origin.y) / f.cfg.h,
            (x.z - f.cfg.origin.z) / f.cfg.h]

func cellStencil*[T; F](f: F; x: Vec3[T]): LatticeStencil[T] =
  var q = gridCoord[T, F](f, x)
  for c in 0 .. 2: q[c] -= T(0.5)
  trilinearWeights(initRegularLattice([f.dims.nx, f.dims.ny, f.dims.nz], f.dims.periodic), q)

func containingCell*[T; F](f: F; x: Vec3[T]): int =
  ## Cell containing x, wrapped on periodic axes and clamped on the others.
  let q = gridCoord[T, F](f, x)
  let n = [f.dims.nx, f.dims.ny, f.dims.nz]
  var idx: array[3, int]
  for c in 0 .. 2:
    if f.dims.periodic[c]:
      var r = q[c] - floor(q[c] / T(n[c])) * T(n[c])
      if r < T(0): r += T(n[c])
      idx[c] = clamp(int(floor(r)), 0, n[c] - 1)
    else:
      if q[c] <= T(0): idx[c] = 0
      elif q[c] >= T(n[c]): idx[c] = n[c] - 1
      else: idx[c] = clamp(int(floor(q[c])), 0, n[c] - 1)
  f.dims.cellIndex(idx[0], idx[1], idx[2])

func faceStencil*[T; F](s: CfdDemState[T]; f: F; c: int; x: Vec3[T]): LatticeStencil[T] =
  ## MAC-face stencil. Prescribed (wall / solid) faces are excluded and the remaining
  ## weights renormalized; sampling and spreading both use this stencil.
  var fd = [f.dims.nx, f.dims.ny, f.dims.nz]
  if not f.dims.periodic[c]: fd[c] += 1
  var q = gridCoord[T, F](f, x)
  for a in 0 .. 2:
    if a != c: q[a] -= T(0.5)
  result = trilinearWeights(initRegularLattice(fd, f.dims.periodic), q)
  if f.dims.periodic[c]:
    # MAC arrays retain a duplicate upper face on periodic axes; remap compact indices.
    for k in 0 .. 7:
      let q = int(result.index[k])
      let i = q mod fd[0]
      let j = (q div fd[0]) mod fd[1]
      let l = q div (fd[0] * fd[1])
      result.index[k] = int32(cdFaceIndex(f.dims, c, i, j, l))
  var removed = false
  var total = T(0)
  for k in 0 .. 7:
    if result.weight[k] != T(0):
      if s.faceMass[c][int(result.index[k])] <= T(0):
        result.weight[k] = T(0)
        removed = true
      else:
        total += result.weight[k]
  if removed and total > T(0):
    for k in 0 .. 7: result.weight[k] /= total
  if removed and total == T(0):
    # A grain exactly on or beyond a closed wall samples only the wall's prescribed
    # face. Use the nearest interior faces so it still exchanges momentum with fluid.
    let n = fd[c]
    if n > 1 and not f.dims.periodic[c]:
      var shifted = q
      if q[c] <= T(0):
        shifted[c] = T(1)
      elif q[c] >= T(n - 1):
        shifted[c] = T(n - 2)
      if shifted[c] != q[c]:
        var inner = trilinearWeights[T](initRegularLattice(fd, f.dims.periodic), shifted)
        var innerTotal = T(0)
        for k in 0 .. 7:
          if inner.weight[k] != T(0):
            if s.faceMass[c][int(inner.index[k])] <= T(0):
              inner.weight[k] = T(0)
            else:
              innerTotal += inner.weight[k]
        if innerTotal > T(0):
          for k in 0 .. 7:
            inner.weight[k] /= innerTotal
          return inner

func sampleFluidVel*[T; F](s: CfdDemState[T]; f: F; x: Vec3[T]): Vec3[T] =
  let su = faceStencil(s, f, 0, x)
  let sv = faceStencil(s, f, 1, x)
  let sw = faceStencil(s, f, 2, x)
  vec3(sampleLattice(su, f.u), sampleLattice(sv, f.v), sampleLattice(sw, f.w))

func cdSides(d: GridDims; c: int; idx: array[3, int]): tuple[a, b: int] =
  ## Lower and upper cells of a face; -1 outside the domain.
  var lo = idx
  var hi = idx
  lo[c] -= 1
  let n = [d.nx, d.ny, d.nz]
  for side in 0 .. 1:
    var q = (if side == 0: lo else: hi)
    if q[c] < 0 or q[c] >= n[c]:
      if d.periodic[c]:
        q[c] = floorMod(q[c], n[c])
      else:
        if side == 0: result.a = -1 else: result.b = -1
        continue
    let cell = d.cellIndex(q[0], q[1], q[2])
    if side == 0: result.a = cell else: result.b = cell

proc updateFaceEps*[T; F](s: var CfdDemState[T]; f: F) =
  let d = f.dims
  let h = f.cfg.h
  let vol = h * h * h
  let n = [d.nx, d.ny, d.nz]
  for c in 0 .. 2:
    let fd = cdFaceDims(d, c)
    for k in 0 ..< fd[2]:
      for j in 0 ..< fd[1]:
        for i in 0 ..< fd[0]:
          let idx = [i, j, k]
          let fi = cdFaceIndex(d, c, i, j, k)
          let (a, b) = cdSides(d, c, idx)
          let ka = (if a >= 0: int(f.cellKind[a]) elif d.openSide[2*c]: int(mg.cellOpen) else: int(mg.cellSolid))
          let kb = (if b >= 0: int(f.cellKind[b]) elif d.openSide[2*c+1]: int(mg.cellOpen) else: int(mg.cellSolid))
          let fa = ka == int(mg.cellFluid)
          let fb = kb == int(mg.cellFluid)
          var e = T(1)
          if fa and fb: e = T(0.5) * (s.eps[a] + s.eps[b])
          elif fa: e = s.eps[a]
          elif fb: e = s.eps[b]
          s.faceEps[c][fi] = e
          let blocked = ka == int(mg.cellSolid) or kb == int(mg.cellSolid) or not (fa or fb)
          s.faceMass[c][fi] = (if blocked: T(0) else: f.cfg.fluidDensity * e * vol)

proc finishDeposit*[T; F](s: var CfdDemState[T]; f: F) =
  let h = f.cfg.h
  let vol = h * h * h
  var mx = T(0)
  for c in 0 ..< s.eps.len:
    var e = T(1) - s.eps[c] / vol
    e = clamp(e, s.cfg.epsMin, T(1))
    if f.cellKind[c] == mg.cellSolid: e = s.cfg.epsMin
    s.eps[c] = e
    mx = max(mx, abs(e - s.epsPrev[c]))
  s.stats.maxEpsChange = mx
  s.updateFaceEps(f)

proc addGrainToDeposit*[T; F](s: var CfdDemState[T]; f: F; x: Vec3[T]; radius: T) {.inline.} =
  let st = cellStencil[T, F](f, x)
  let v = T(4) / T(3) * T(PI) * radius * radius * radius
  spreadLattice(st, v, s.eps)
  inc s.counts[containingCell[T, F](f, x)]

proc beginDeposit*[T](s: var CfdDemState[T]) =
  for c in 0 ..< s.eps.len:
    s.epsPrev[c] = s.eps[c]
    s.eps[c] = T(0)
    s.counts[c] = 0

proc depositVoidFraction*[T; F](s: var CfdDemState[T]; f: F; positions: openArray[Vec3[T]];
                               radii: openArray[T]) =
  ## Saves the previous void fraction and deposits grain volumes with trilinear weights.
  s.beginDeposit()
  for i in 0 ..< positions.len:
    s.addGrainToDeposit(f, positions[i], radii[i])
  s.finishDeposit(f)

proc syncPorousAliases*[T; F](f: var F) =
  let d = f.dims
  if d.periodic[0]:
    for k in 0 ..< d.nz:
      for j in 0 ..< d.ny: f.u[d.uIndex(d.nx, j, k)] = f.u[d.uIndex(0, j, k)]
  if d.periodic[1]:
    for k in 0 ..< d.nz:
      for i in 0 ..< d.nx: f.v[d.vIndex(i, d.ny, k)] = f.v[d.vIndex(i, 0, k)]
  if d.periodic[2]:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx: f.w[d.wIndex(i, j, d.nz)] = f.w[d.wIndex(i, j, 0)]

proc spreadImpulse*[T; F](s: CfdDemState[T]; f: var F; x: Vec3[T]; impulse: Vec3[T];
                          plant = false): Vec3[T] =
  ## Spreads a momentum impulse to MAC faces with the transpose of sampleFluidVel.
  ## Returns the momentum delivered to the fluid under the spread weights.
  for c in 0 .. 2:
    var st = faceStencil(s, f, c, x)
    let imp = cdComponent(impulse, c)
    if plant:
      for k in 0 .. 7:
        if st.weight[k] != T(0):
          st.weight[k] *= T(1.001)
          break
    case c
    of 0: spreadLatticeScaled(st, imp, s.faceMass[0], f.u)
    of 1: spreadLatticeScaled(st, imp, s.faceMass[1], f.v)
    else: spreadLatticeScaled(st, imp, s.faceMass[2], f.w)
    var delivered = T(0)
    for k in 0 .. 7: delivered += st.weight[k] * imp
    cdSet(result, c, delivered)
  syncPorousAliases[T, F](f)

proc samplePressureGradient*[T; F](s: CfdDemState[T]; f: F; x: Vec3[T]): Vec3[T] =
  ## Physical pressure gradient (Pa/m) at x from the fluid's last projection.
  ## Face gradients are interpolated with the same MAC weights as the velocity.
  if not s.pressureValid: return zeroVec3[T]()
  let d = f.dims
  let rho = f.cfg.fluidDensity
  for c in 0 .. 2:
    let st = faceStencil(s, f, c, x)
    var sum = T(0)
    let fd = cdFaceDims(d, c)
    for k in 0 .. 7:
      if st.weight[k] == T(0): continue
      let fi = int(st.index[k])
      let idx = [fi mod fd[0], (fi div fd[0]) mod fd[1], fi div (fd[0] * fd[1])]
      let (a, b) = cdSides(d, c, idx)
      let pa = (if a >= 0 and f.cellKind[a] == mg.cellFluid: f.p[a] else: T(0))
      let pb = (if b >= 0 and f.cellKind[b] == mg.cellFluid: f.p[b] else: T(0))
      sum += st.weight[k] * (pb - pa)
    cdSet(result, c, rho * sum / f.cfg.h)
  result = result + s.meanPressureGrad

proc exchangeGrains*[T; F; G](s: var CfdDemState[T]; f: var F; g: var G; dt: T) =
  ## Model-A pressure impulse followed by pairwise-implicit drag, in grain index order.
  let h = f.cfg.h
  let vol = h * h * h
  let rho = f.cfg.fluidDensity
  s.stats.exchangeEnergyChange = T(0)
  s.stats.minSlipRatio = T(1)
  s.stats.maxSlipRatio = T(0)
  if s.exchangeSlip.len != g.pos.len:
    s.exchangeSlip.setLen(g.pos.len)
    s.exchangeSeen.setLen(g.pos.len)
  for i in 0 ..< g.pos.len: s.exchangeSeen[i] = false
  for i in 0 ..< g.pos.len:
    let x = g.pos[i]
    let home = containingCell[T, F](f, x)
    if f.cellKind[home] != mg.cellFluid: continue
    let st = cellStencil[T, F](f, x)
    var epsFluid = T(0)
    var count = 1'i32
    for k in 0 .. 7:
      let c = int(st.index[k])
      if st.weight[k] != T(0):
        epsFluid += st.weight[k] * (if f.cellKind[c] == mg.cellFluid: s.eps[c] else: T(0))
        count = max(count, s.counts[c])
    let eps = max(epsFluid, s.cfg.epsMin)
    var mf = rho * epsFluid * vol / T(count)
    let diameter = T(2) * g.radius[i]
    let r = g.radius[i]
    let vpVol = T(4) / T(3) * T(PI) * r * r * r
    # Apply buoyancy before drag so both balance the gravity already added by the DEM step.
    if s.cfg.pressureForce and s.pressureValid:
      let jp = samplePressureGradient(s, f, x) * (-dt * vpVol)
      g.vel[i] = g.vel[i] + jp / g.mass[i]
      s.stats.pressureImpulse = s.stats.pressureImpulse + jp
    if mf > T(0):
      let sts = [faceStencil(s, f, 0, x), faceStencil(s, f, 1, x), faceStencil(s, f, 2, x)]
      # The fluid response actually sampled by the grain is sum_k w_k^2 / M_k.
      # Use the largest component response. Grains are updated sequentially
      # (Gauss-Seidel): each grain sees the fluid updated by preceding grains,
      # so dividing the fluid mass by the shared-cell count would under-apply drag.
      var response = T(0)
      for c in 0 .. 2:
        var rc = T(0)
        for k in 0 .. 7:
          if sts[c].weight[k] != T(0):
            let wk = sts[c].weight[k]
            rc += wk * wk / s.faceMass[c][int(sts[c].index[k])]
        response = max(response, rc)
      if response > T(0):
        mf = T(1) / response
      let uf = vec3(sampleLattice(sts[0], f.u), sampleLattice(sts[1], f.v), sampleLattice(sts[2], f.w))
      let vp = g.vel[i]
      let slip = uf - vp
      let speed = length(slip)
      if speed > T(0):
        # Gravity and pressure have already changed the grain velocity this substep.
        # Iterate the frozen coefficient to the slip at the end of the implicit exchange,
        # so the nonlinear closure is exact at the steady terminal velocity.
        var beta = dragCoefficient(s.cfg.closure, rho, s.cfg.fluidViscosity, diameter, speed, eps)
        let wRel = T(1) / mf + T(1) / g.mass[i]
        var evalSpeed = speed
        for iteration in 0 ..< 20:
          let endSpeed = speed / (T(1) + dt * beta * wRel)
          if abs(endSpeed - evalSpeed) <= (when T is float32: T(1e-6) else: T(1e-13)) * speed:
            break
          evalSpeed = endSpeed
          beta = dragCoefficient(s.cfg.closure, rho, s.cfg.fluidViscosity, diameter, evalSpeed, eps)
        let imp = fc.evalPorousRigidDarcyImpulse(
          fc.fcVec3(uf.x, uf.y, uf.z), fc.fcVec3(vp.x, vp.y, vp.z), fc.zeroFcVec3[T](),
          mf, T(1) / g.mass[i], T(0), dt, beta / mf, T(0))
        let js = vec3(imp.impSolid.x, imp.impSolid.y, imp.impSolid.z)
        let jf = vec3(imp.impFluid.x, imp.impFluid.y, imp.impFluid.z)
        let plant = s.plantedControl and i == 0
        var dke = T(0)
        for c in 0 .. 2:
          var fcst = sts[c]
          if plant:
            for k in 0 .. 7:
              if fcst.weight[k] != T(0):
                fcst.weight[k] *= T(1.001)
                break
          let j = cdComponent(jf, c)
          for k in 0 .. 7:
            if fcst.weight[k] == T(0): continue
            let q = int(fcst.index[k])
            let m = s.faceMass[c][q]
            let old = (case c
              of 0: f.u[q]
              of 1: f.v[q]
              else: f.w[q])
            let du = fcst.weight[k] * j / m
            dke += m * (old * du + T(0.5) * du * du)
            case c
            of 0: f.u[q] = old + du
            of 1: f.v[q] = old + du
            else: f.w[q] = old + du
        g.vel[i] = vp + js / g.mass[i]
        let dv = g.vel[i] - vp
        dke += dot(js, vp) + T(0.5) * g.mass[i] * dot(dv, dv)
        s.stats.exchangeEnergyChange += dke
        s.stats.momentumExchanged = s.stats.momentumExchanged + js
        var delivered = jf
        if plant:
          for c in 0 .. 2:
            var stc = sts[c]
            for k in 0 .. 7:
              if stc.weight[k] != T(0):
                cdSet(delivered, c, cdComponent(delivered, c) + T(0.001) * stc.weight[k] * cdComponent(jf, c))
                break
        s.stats.fluidMomentumExchanged = s.stats.fluidMomentumExchanged + delivered
        s.stats.dragWork += dot(js, (vp + g.vel[i]) * T(0.5))
        let uf2 = vec3(sampleLattice(sts[0], f.u), sampleLattice(sts[1], f.v), sampleLattice(sts[2], f.w))
        s.exchangeSlip[i] = uf2 - g.vel[i]
        s.exchangeSeen[i] = true
        let ratio = dot(uf2 - g.vel[i], slip) / dot(slip, slip)
        s.stats.minSlipRatio = min(s.stats.minSlipRatio, ratio)
        s.stats.maxSlipRatio = max(s.stats.maxSlipRatio, ratio)
  syncPorousAliases[T, F](f)

proc buildFaceEpsOp*[T; F](s: var CfdDemState[T]; f: F) =
  let d = f.dims
  let n = [d.nx, d.ny, d.nz]
  s.op.dims = d
  s.op.dirichlet = d.hasDirichlet(f.cellKind)
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        let c = d.cellIndex(i, j, k)
        let active = f.cellKind[c] == mg.cellFluid
        s.op.active[c] = uint8(ord(active))
        for side in 0 .. 5:
          var e = LatticeEdge[T](connected: false, neighbor: -1, weight: T(0), dirichlet: T(0))
          if active:
            let axis = side div 2
            let upper = (side mod 2) == 1
            var q = [i, j, k]
            var face = [i, j, k]
            if upper:
              q[axis] += 1
              face[axis] += 1
            else:
              q[axis] -= 1
            let fi = cdFaceIndex(d, axis, face[0], face[1], face[2])
            if q[axis] < 0 or q[axis] >= n[axis]:
              if d.periodic[axis]:
                q[axis] = floorMod(q[axis], n[axis])
                let nb = d.cellIndex(q[0], q[1], q[2])
                if f.cellKind[nb] != mg.cellSolid:
                  e.connected = true
                  e.weight = s.faceEps[axis][fi] - T(1)
                  if f.cellKind[nb] == mg.cellFluid: e.neighbor = int32(nb)
              elif d.openSide[2 * axis + (if upper: 1 else: 0)]:
                e.connected = true
                e.weight = s.faceEps[axis][fi] - T(1)
            else:
              let nb = d.cellIndex(q[0], q[1], q[2])
              if f.cellKind[nb] != mg.cellSolid:
                e.connected = true
                e.weight = s.faceEps[axis][fi] - T(1)
                if f.cellKind[nb] == mg.cellFluid: e.neighbor = int32(nb)
          s.op.edges[c * 6 + side] = e

func porousResidual*[T; F](s: CfdDemState[T]; f: F; dt: T): T =
  ## max over fluid cells of |div(eps_f u) + (eps - eps_prev) / dt|.
  let d = f.dims
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        let c = d.cellIndex(i, j, k)
        if f.cellKind[c] != mg.cellFluid: continue
        let u0 = d.uIndex(i, j, k)
        let u1 = d.uIndex(i + 1, j, k)
        let v0 = d.vIndex(i, j, k)
        let v1 = d.vIndex(i, j + 1, k)
        let w0 = d.wIndex(i, j, k)
        let w1 = d.wIndex(i, j, k + 1)
        let divergence = (s.faceEps[0][u1] * f.u[u1] - s.faceEps[0][u0] * f.u[u0] +
                   s.faceEps[1][v1] * f.v[v1] - s.faceEps[1][v0] * f.v[v0] +
                   s.faceEps[2][w1] * f.w[w1] - s.faceEps[2][w0] * f.w[w0]) / f.cfg.h
        result = max(result, abs(divergence + (s.eps[c] - s.epsPrev[c]) / (if s.continuityDt > T(0): s.continuityDt else: dt)))

proc addPorousGravity*[T; F](f: var F; dt: T; gravity: Vec3[T]) =
  for c in 0 .. 2:
    for q in 0 ..< f.porous[0].faceMass[c].len:
      if f.porous[0].faceMass[c][q] > T(0):
        let dv = dt * cdComponent(gravity, c)
        case c
        of 0: f.u[q] += dv
        of 1: f.v[q] += dv
        else: f.w[q] += dv
  syncPorousAliases[T, F](f)

func fullyPeriodic*[T; F](f: F): bool {.inline.} =
  f.dims.periodic[0] and f.dims.periodic[1] and f.dims.periodic[2]

proc addPeriodicMeanPressure*[T; F](f: var F; dt: T; gravity: Vec3[T]) =
  ## In a fully periodic box no wall supports the mixture. Apply the uniform pressure
  ## gradient that supports the mean mixture weight, to both phases.
  if not fullyPeriodic[T, F](f): return
  template s: untyped = f.porous[0]
  s.meanPressureGrad = zeroVec3[T]()
  if not f.cfg.applyGravity: return
  var epsMean = T(0)
  for e in s.eps: epsMean += e
  epsMean /= T(s.eps.len)
  var rhoMix = f.cfg.fluidDensity * epsMean
  # Solid density is stored through the world adapter in solidDensity.
  rhoMix += s.solidDensity * (T(1) - epsMean)
  s.meanPressureGrad = gravity * rhoMix
  f.addPorousGravity(dt, s.meanPressureGrad * (-T(1) / f.cfg.fluidDensity))

proc fillPorousHydrostatic*[T; F](s: var CfdDemState[T]; f: F; gravity: Vec3[T]) =
  ## Removes the linear hydrostatic pressure from the fluid before the projection, so the
  ## pressure solver resolves the much smaller dynamic pressure to full relative accuracy.
  let d = f.dims
  let n = [d.nx, d.ny, d.nz]
  var g = gravity
  var reference = [T(0.5) * T(n[0]), T(0.5) * T(n[1]), T(0.5) * T(n[2])]
  var chosen = false
  for c in 0 .. 2:
    if d.periodic[c]:
      cdSet(g, c, T(0))
    elif not chosen:
      if d.openSide[2*c+1]:
        reference[c] = T(n[c]) + T(0.5)
        chosen = true
      elif d.openSide[2*c]:
        reference[c] = T(-0.5)
        chosen = true
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        let c = d.cellIndex(i, j, k)
        var ph = T(0)
        if f.cellKind[c] == mg.cellFluid:
          let idx = [i, j, k]
          for a in 0 .. 2:
            ph += cdComponent(g, a) * (T(idx[a]) + T(0.5) - reference[a]) * f.cfg.h
        s.hydrostatic[c] = ph
proc removePorousHydrostatic*[T; F](s: var CfdDemState[T]; f: var F; dt: T; gravity: Vec3[T]) =
  s.fillPorousHydrostatic(f, gravity)
  subtractGradientMac(f.dims, f.cellKind, f.cfg.h, dt, s.hydrostatic, f.u, f.v, f.w)
  for c in 0 ..< f.p.len:
    f.p[c] = (if f.cellKind[c] == mg.cellFluid: f.p[c] - s.hydrostatic[c] else: T(0))

proc restorePorousHydrostatic*[T; F](s: CfdDemState[T]; f: var F) =
  for c in 0 ..< f.p.len:
    if f.cellKind[c] == mg.cellFluid: f.p[c] += s.hydrostatic[c]

func cfdDemFluidMomentum*[T; F](s: CfdDemState[T]; f: F): Vec3[T] =
  ## sum over unique faces of rho_f * eps_f * h^3 * u_f.
  let d = f.dims
  var acc: array[3, T]
  for c in 0 .. 2:
    var fd = cdFaceDims(d, c)
    if d.periodic[c]: fd[c] -= 1
    for k in 0 ..< fd[2]:
      for j in 0 ..< fd[1]:
        for i in 0 ..< fd[0]:
          let q = cdFaceIndex(d, c, i, j, k)
          let u = (case c
            of 0: f.u[q]
            of 1: f.v[q]
            else: f.w[q])
          acc[c] += s.faceMass[c][q] * u
  vec3(acc[0], acc[1], acc[2])

func cfdDemFluidKinetic*[T; F](s: CfdDemState[T]; f: F): T =
  let d = f.dims
  for c in 0 .. 2:
    var fd = cdFaceDims(d, c)
    if d.periodic[c]: fd[c] -= 1
    for k in 0 ..< fd[2]:
      for j in 0 ..< fd[1]:
        for i in 0 ..< fd[0]:
          let q = cdFaceIndex(d, c, i, j, k)
          let u = (case c
            of 0: f.u[q]
            of 1: f.v[q]
            else: f.w[q])
          result += T(0.5) * s.faceMass[c][q] * u * u


func periodicLedgerPossible*[T; F](f: F): bool =
  if not fullyPeriodic[T, F](f): return false
  for k in f.cellKind:
    if k != mg.cellFluid: return false
  true

func porousGravityImpulse*[T; F](s: CfdDemState[T]; f: F; dt: T; gravity: Vec3[T]): Vec3[T] =
  let d = f.dims
  var acc: array[3, T]
  for c in 0 .. 2:
    var fd = cdFaceDims(d, c)
    if d.periodic[c]: fd[c] -= 1
    var mass = T(0)
    for k in 0 ..< fd[2]:
      for j in 0 ..< fd[1]:
        for i in 0 ..< fd[0]:
          mass += s.faceMass[c][cdFaceIndex(d, c, i, j, k)]
    acc[c] = mass * dt * cdComponent(gravity, c)
  vec3(acc[0], acc[1], acc[2])

proc addPorousFlux*[T; F](s: CfdDemState[T]; f: var F; impulse: Vec3[T]) =
  ## Applies a uniform superficial-flux correction. div(eps_f u) is unchanged.
  let h = f.cfg.h
  let mass = f.cfg.fluidDensity * h * h * h * T(f.dims.cellCount)
  let q = impulse / mass
  for c in 0 .. 2:
    for k in 0 ..< s.faceEps[c].len:
      if s.faceMass[c][k] > T(0):
        let dv = cdComponent(q, c) / s.faceEps[c][k]
        case c
        of 0: f.u[k] += dv
        of 1: f.v[k] += dv
        else: f.w[k] += dv
  syncPorousAliases[T, F](f)
proc predictPorousDynamicPressureCore[T; F](s: var CfdDemState[T]; f: var F; dt: T; gravity: Vec3[T]) =
  ## Applies the previous dynamic pressure to the fluid before drag. The following
  ## projection solves only for the correction, reducing the splitting error of implicit drag.
  if not s.pressureValid or dt <= T(0): return
  if f.cfg.applyGravity and not fullyPeriodic[T, F](f):
    s.fillPorousHydrostatic(f, gravity)
  else:
    for c in 0 ..< s.hydrostatic.len: s.hydrostatic[c] = T(0)
  for c in 0 ..< f.p.len:
    s.predictedPressure[c] = (if f.cellKind[c] == mg.cellFluid: f.p[c] - s.hydrostatic[c] else: T(0))
  subtractGradientMac(f.dims, f.cellKind, f.cfg.h, dt, s.predictedPressure, f.u, f.v, f.w)
  if fullyPeriodic[T, F](f) and f.cfg.applyGravity:
    var epsMean = T(0)
    for e in s.eps: epsMean += e
    epsMean /= T(s.eps.len)
    let rhoMix = f.cfg.fluidDensity * epsMean + s.solidDensity * (T(1) - epsMean)
    s.meanPressureGrad = gravity * rhoMix
    let net = gravity - s.meanPressureGrad / f.cfg.fluidDensity
    for c in 0 .. 2:
      for q in 0 ..< s.faceMass[c].len:
        if s.faceMass[c][q] > T(0):
          let dv = dt * cdComponent(net, c)
          case c
          of 0: f.u[q] += dv
          of 1: f.v[q] += dv
          else: f.w[q] += dv
  syncPorousAliases[T, F](f)
  s.predicted = true
  s.predictedDt = dt

proc predictPorousDynamicPressure*[T; F](s: var CfdDemState[T]; f: var F; dt: T; gravity: Vec3[T]) =
  if not s.ledgerActive:
    predictPorousDynamicPressureCore(s, f, dt, gravity)
    return
  let before = cfdDemFluidMomentum(s, f)
  predictPorousDynamicPressureCore(s, f, dt, gravity)
  if s.predicted:
    let after = cfdDemFluidMomentum(s, f)
    var change = after - before
    if f.cfg.applyGravity and fullyPeriodic[T, F](f):
      change = change - porousGravityImpulse(s, f, dt, gravity)
      let h = f.cfg.h
      s.mixturePressureImpulse = s.mixturePressureImpulse - (s.meanPressureGrad * (dt * h * h * h * T(f.dims.cellCount)))
    s.fluidPressureImpulse = s.fluidPressureImpulse + (change)

proc projectPorous*[T; F](s: var CfdDemState[T]; f: var F; dt: T; rhs: var seq[T];
                          scratch: var CgScratch[T]): CgResult[T] =
  ## Face-eps weighted projection enforcing div(eps_f u) + (eps - eps_prev)/dt = 0.
  s.updateFaceEps(f)
  s.buildFaceEpsOp(f)
  let d = f.dims
  let factor = -f.cfg.h * f.cfg.h / dt
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        let c = d.cellIndex(i, j, k)
        if f.cellKind[c] != mg.cellFluid:
          rhs[c] = T(0)
          continue
        let u0 = d.uIndex(i, j, k)
        let u1 = d.uIndex(i + 1, j, k)
        let v0 = d.vIndex(i, j, k)
        let v1 = d.vIndex(i, j + 1, k)
        let w0 = d.wIndex(i, j, k)
        let w1 = d.wIndex(i, j, k + 1)
        let divergence = (s.faceEps[0][u1] * f.u[u1] - s.faceEps[0][u0] * f.u[u0] +
                   s.faceEps[1][v1] * f.v[v1] - s.faceEps[1][v0] * f.v[v0] +
                   s.faceEps[2][w1] * f.w[w1] - s.faceEps[2][w0] * f.w[w0]) / f.cfg.h
        rhs[c] = factor * (divergence + (s.eps[c] - s.epsPrev[c]) / (if s.continuityDt > T(0): s.continuityDt else: dt))
  if s.predicted:
    for c in 0 ..< f.p.len:
      s.predictedPressure[c] = f.p[c]
      f.p[c] = T(0)
  result = cgSolveOp(d, f.cellKind, rhs, f.p, f.cfg.cgTol, f.cfg.cgMaxIter, scratch, s.op)
  subtractGradientMac(d, f.cellKind, f.cfg.h, dt, f.p, f.u, f.v, f.w)
  if s.predicted:
    let scale = dt / s.predictedDt
    for c in 0 ..< f.p.len:
      if f.cellKind[c] == mg.cellFluid:
        f.p[c] = s.predictedPressure[c] + scale * f.p[c]
  s.pressureValid = true
  s.stats.cgIters += result.iterations
  s.stats.continuityResidual = max(s.stats.continuityResidual, s.porousResidual(f, dt))

