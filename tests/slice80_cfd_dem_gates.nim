## Build Slice 80 — unresolved CFD-DEM gates (vault/320-slice80-spec-freeze.md).
## All dynamic cases advance through PhysicsWorld.step / stepParallel.
import std/[math, strformat, strutils, times, os, random]
import nim_physics

var failures80: seq[string]

proc gate80(ok: bool; msg: string) =
  if not ok:
    failures80.add(msg)
    echo "FAIL: ", msg

proc finish80() =
  if failures80.len > 0:
    echo failures80.len, " failed checks"
    quit(1)
  echo "ALL SLICE 80 CHECKS PASSED"

type Scene80[T: SomeFloat] = object
  w: PhysicsWorld[T]
  gh: GranularHandle
  fh: EulerianHandle
  ch: CfdDemHandle

func finite80(x: SomeFloat): bool = x == x and abs(x) != type(x)(Inf)
func sphereVol80(d: float): float = PI * d * d * d / 6
func diam80(v: float): float = pow(6 * v / PI, 1.0 / 3)
func rel80(a, b: float): float =
  if b == 0: abs(a) else: abs(a - b) / abs(b)

proc diameterForRe80(re, rhoF, rhoP, mu, g: float): float =
  var lo = 1e-7
  var hi = 0.2
  for _ in 0 ..< 100:
    let m = sqrt(lo * hi)
    let v = schillerNaumannTerminal(rhoP, rhoF, mu, m, g)
    if rhoF * v * m / mu < re: lo = m else: hi = m
  sqrt(lo * hi)

proc create80[T: SomeFloat](nx, ny, nz: int; h, rhoF, mu: float;
    positions: seq[Vec3[float]]; velocities: seq[Vec3[float]]; d, rhoP: float;
    mode: int; gravity: bool; closure = cdGidaspow; stiffness = 0.001;
    floorY = -1.0; coupling = true; epsMin = 0.35; radScale = 1.0): Scene80[T] =
  ## mode 0 closed, 1 fully periodic, 2 column periodic in x/z with open top.
  var wc = defaultSolverConfig[T]()
  wc.gravity = (if gravity: vec3(T(0), T(-9.81), T(0)) else: zeroVec3[T]())
  wc.substeps = 1
  result.w = initWorld[T](wc)
  var ec = defaultEulerianConfig[T](nx, ny, nz, T(h))
  if mode == 1:
    for s in 0 .. 5: ec.boundary[s] = ebPeriodic
  elif mode == 2:
    for s in [0, 1, 4, 5]: ec.boundary[s] = ebPeriodic
    ec.boundary[3] = ebOpen
  ec.fluidDensity = T(rhoF)
  ec.nu = T(mu / rhoF)
  ec.applyGravity = gravity
  result.fh = result.w.addEulerianFluid(initEulerianFluid(ec))
  var gc = initGranularConfig[T]()
  gc.stiffnessScale = T(stiffness)
  var g = initGranularSystem[T](gc)
  let mat = g.addGranularMaterial(initGranularMaterial(T(1e6), T(0.3), T(rhoP), T(0.2), T(0.5), T(0.1)))
  for i, p in positions:
    let v = if velocities.len > 0: velocities[i] else: zeroVec3[float]()
    discard g.addGrain(vec3(T(p.x), T(p.y), T(p.z)), T(0.5 * d * radScale), mat,
                       vec3(T(v.x), T(v.y), T(v.z)))
  if floorY >= 0:
    discard g.addGranularPlane(vec3(T(0), T(floorY), T(0)), vec3(T(0), T(1), T(0)))
  result.gh = result.w.addGranularSystem(g)
  if coupling:
    var cfg = initCfdDemConfig[T](T(rhoF) * ec.nu)
    cfg.closure = closure
    cfg.epsMin = T(epsMin)
    result.ch = result.w.coupleGranularFluid(result.gh, result.fh, cfg)

proc lattice80(nx, ny, nz: int; lx, ly, lz: float; y0 = 0.0): seq[Vec3[float]] =
  for k in 0 ..< nz:
    for j in 0 ..< ny:
      for i in 0 ..< nx:
        result.add vec3((float(i) + 0.5) * lx / float(nx),
                        y0 + (float(j) + 0.5) * ly / float(ny),
                        (float(k) + 0.5) * lz / float(nz))

proc totalMomentum80[T](s: Scene80[T]): Vec3[float] =
  template f: untyped = s.w.eulerian(s.fh)
  let a = cfdDemFluidMomentum(f.porous[0], f)
  let b = granularMomentum(s.w.granular(s.gh))
  vec3(float(a.x) + float(b.x), float(a.y) + float(b.y), float(a.z) + float(b.z))

proc momentumScale80[T](s: Scene80[T]): float =
  template f: untyped = s.w.eulerian(s.fh)
  template st: untyped = f.porous[0]
  let d = f.dims
  var fd: array[3, int]
  for c in 0 .. 2:
    fd = cdFaceDims(d, c)
    if d.periodic[c]: fd[c] -= 1
    for k in 0 ..< fd[2]:
      for j in 0 ..< fd[1]:
        for i in 0 ..< fd[0]:
          let q = cdFaceIndex(d, c, i, j, k)
          let u = (case c
            of 0: f.u[q]
            of 1: f.v[q]
            else: f.w[q])
          result += abs(float(st.faceMass[c][q]) * float(u))
  for i in 0 ..< s.w.granular(s.gh).pos.len:
    result += float(s.w.granular(s.gh).mass[i]) * float(length(s.w.granular(s.gh).vel[i]))

proc continuity80[T](s: Scene80[T]; dt, uref: float): float =
  ## Recomputes the normalized continuity residual independently of the stored statistic.
  template f: untyped = s.w.eulerian(s.fh)
  template st: untyped = f.porous[0]
  let d = f.dims
  let h = float(f.cfg.h)
  for k in 0 ..< d.nz:
    for j in 0 ..< d.ny:
      for i in 0 ..< d.nx:
        let c = d.cellIndex(i, j, k)
        if int(f.cellKind[c]) != 0: continue
        var divg = 0.0
        for axis in 0 .. 2:
          var idx = [i, j, k]
          let q0 = cdFaceIndex(d, axis, i, j, k)
          idx[axis] += 1
          let q1 = cdFaceIndex(d, axis, idx[0], idx[1], idx[2])
          let a = (case axis
            of 0: float(f.u[q0])
            of 1: float(f.v[q0])
            else: float(f.w[q0]))
          let b = (case axis
            of 0: float(f.u[q1])
            of 1: float(f.v[q1])
            else: float(f.w[q1]))
          divg += (float(st.faceEps[axis][q1]) * b - float(st.faceEps[axis][q0]) * a) / h
        let r = abs(divg + float(st.eps[c] - st.epsPrev[c]) / dt) * h / uref
        result = max(result, r)

proc gateClosures80[T: SomeFloat]() =
  let tol = (when T is float32: 1e-5 else: 1e-12)
  var worst = 0.0
  template near(label: string; a: untyped; b: float) =
    let got = float(a)
    let e = rel80(got, b)
    worst = max(worst, e)
    gate80(e <= tol, "S80-1 " & label & ": got " & $got & ", expected " & $b & ", rel " & $e)
  near("SN Cd Re=1", schillerNaumannCd(T(1)), 27.6)
  near("SN Cd Re=10", schillerNaumannCd(T(10)), 4.151065940489262)
  near("SN Cd Re=2000", schillerNaumannCd(T(2000)), 0.44)
  near("SN beta", schillerNaumannBeta(T(1000), T(0.001), T(0.0005), T(0.02)), 8.15059891450492e-06)
  near("Di Felice chi", diFeliceChi(T(1)), 3.488975896217073)
  near("Di Felice force", diFeliceForce(T(1000), T(0.001), T(0.0005), T(0.02), T(0.6)), 4.858896704276649e-07)
  near("Gidaspow Ergun", gidaspowVolumetricBeta(T(1000), T(0.001), T(0.0005), T(0.02), T(0.45)), 441833.3333333334)
  near("Gidaspow Wen-Yu", gidaspowVolumetricBeta(T(1000), T(0.001), T(0.0005), T(0.02), T(0.9)), 15979.163774149663)
  near("Ergun dP", ergunPressureDrop(T(0.004), T(0.45), T(0.0005), T(1000), T(0.001), T(0.16)), 1328.8120713305898)
  near("Wen-Yu Umf", wenYuUmf(T(2500), T(1000), T(0.001), T(0.0005), T(9.81)), 0.0021912781891524134)
  near("RZ .1", richardsonZakiN(T(0.1)), 4.65)
  near("RZ .5", richardsonZakiN(T(0.5)), 4.492453353111651)
  near("RZ 10", richardsonZakiN(T(10)), 3.4950442327868387)
  near("RZ 600", richardsonZakiN(T(600)), 2.4)
  let lo = gidaspowVolumetricBeta(T(1000), T(0.001), T(0.0005), T(0.02), T(0.799999))
  let lo2 = if T is float32:
      gidaspowVolumetricBeta(T(1000), T(0.001), T(0.0005), T(0.02), T(0.79999))
    else: lo
  let hi = gidaspowVolumetricBeta(T(1000), T(0.001), T(0.0005), T(0.02), T(0.8))
  echo &"S80-1 {$T} max relative error={worst:.3e}; Gidaspow at eps=0.8: Ergun={float(lo2):.6f}, Wen-Yu={float(hi):.6f}, jump={float(hi-lo2):.6f} ({float((hi-lo2)/lo2)*100:.3f}%)"

  # Weighted projection of the 1D column of probe P3, driven with an explicit drag field.
  let h = 0.01
  var ec = defaultEulerianConfig[T](1, 40, 1, T(h))
  for side in [0, 1, 4, 5]: ec.boundary[side] = ebPeriodic
  ec.boundary[3] = ebOpen
  ec.fluidDensity = T(1000)
  ec.nu = T(1e-6)
  var f = initEulerianFluid(ec)
  f.resetCellsFromUser()
  var st = initCfdDemState[T, EulerianFluid[T]](f, 0, 0, initCfdDemConfig[T](T(0.001)))
  for j in 0 ..< 40:
    st.eps[j] = (if j >= 4 and j < 20: T(0.45) else: T(1))
    st.epsPrev[j] = st.eps[j]
  st.updateFaceEps(f)
  let U = 0.004
  for j in 0 .. 40:
    let q = f.dims.vIndex(0, j, 0)
    f.v[q] = T(U) / st.faceEps[1][q]
  ec.wallVelocity[2] = vec3(T(0), f.v[f.dims.vIndex(0, 0, 0)], T(0))
  f.cfg.wallVelocity = ec.wallVelocity
  let dt = T(0.001)
  for j in 4 ..< 20:
    for side in 0 .. 0:
      let q = f.dims.vIndex(0, j, 0)
      let ef = float(st.faceEps[1][q])
      let u = float(f.v[q])
      let beta = float(gidaspowVolumetricBeta(T(1000), T(0.001), T(0.0005), T(u), T(ef)))
      f.v[q] = T(u - float(dt) * beta * u / (1000 * ef))
  f.porous.add(st)
  discard f.projectFluidPorous(dt)
  let dp = 1000.0 * float(f.p[5] - f.p[18])
  let erg = float(ergunPressureDrop(T(U), T(0.45), T(0.0005), T(1000), T(0.001), T(0.13)))
  echo &"S80 projection {$T}: interior dP={dp:.6f} Pa Ergun={erg:.6f} Pa ratio={dp/erg:.6f}"
  gate80(rel80(dp, erg) <= 0.10, "S80 weighted projection column")

proc gateSettling80[T: SomeFloat]() =
  let rhoF = 1000.0
  let rhoP = 2500.0
  let mu = 0.001
  var worst = 0.0
  var worstCont = 0.0
  for re in [0.01, 1.0, 100.0]:
    let d = diameterForRe80(re, rhoF, rhoP, mu, 9.81)
    let vf = schillerNaumannTerminal(rhoP, rhoF, mu, d, 9.81)
    let tau = rhoP * d * d / (18 * mu)
    for inv in [60.0, 240.0, 1000.0]:
      let dt = 1.0 / inv
      let h = 16.0 * d
      var s = create80[T](4, 40, 4, h, rhoF, mu, @[vec3(2*h, 30*h, 2*h)], @[],
                          d, rhoP, 0, true, cdSchillerNaumann)
      let relax = max(tau, vf / 9.81)
      let steps = max(6, int(ceil(6.0 * relax / dt)))
      let y0 = float(s.w.granular(s.gh).pos[0].y)
      var vprev = 0.0
      for step in 0 ..< steps:
        vprev = float(s.w.granular(s.gh).pos[0].y)
        s.w.step(T(dt))
      let p = s.w.granular(s.gh).pos[0]
      let vp = float(s.w.granular(s.gh).vel[0].y)
      let uf = float(sampleFluidVel(s.w.eulerian(s.fh).porous[0], s.w.eulerian(s.fh), p).y)
      let speed = abs(uf - vp)
      let err = rel80(speed, vf)
      let errAbs = rel80(abs(vp), vf)
      worst = max(worst, err)
      let cont = continuity80(s, dt, vf)
      worstCont = max(worstCont, cont / float(s.w.eulerian(s.fh).cfg.cgTol))
      echo &"S80-2 {$T} Re={re:g} dt=1/{inv:g} steps={steps} d={d:.6g} vt={vf:.6g} vp={vp:.6g} uf={uf:.6g} slip={speed:.6g} relSlip={err:.4e} relAbs={errAbs:.4e} dy/dt={(float(p.y)-vprev)/dt:.6g} totalDy={float(p.y)-y0:.6g}"
      gate80(err <= 0.03, &"S80-2 {$T} Re={re} dt={dt}: relative slip error {err}")
      if re == 0.01:
        let stokes = (rhoP-rhoF)*9.81*d*d/(18*mu)
        let es = rel80(speed, stokes)
        echo &"S80-2 {$T} Stokes dt=1/{inv:g}: {stokes:.6g} rel={es:.4e}"
        gate80(es <= 0.03, &"S80-2 {$T} Stokes dt={dt}: {es}")
      gate80(cont <= 10 * float(s.w.eulerian(s.fh).cfg.cgTol), &"S80-8 settling continuity {cont}")
  echo &"S80-2 {$T} worst={worst:.4e}; settling continuity/cgTol max={worstCont:.4e}"

proc periodicBox80[T: SomeFloat](ratio, epsTarget: float; air = false): Scene80[T] =
  var rng = initRand(80)
  let nx = 4
  let ny = 4
  let nz = 4
  let h = 0.004
  let rhoF = if air: 1.2 else: 1000.0
  let mu = if air: 1.8e-5 else: 0.001
  var pos: seq[Vec3[float]]
  var vel: seq[Vec3[float]]
  let count = 256
  # FCC lattice: non-overlapping even at eps = 0.4.
  for k in 0 ..< 4:
    for j in 0 ..< 4:
      for i in 0 ..< 4:
        for b in [[0.0,0.0,0.0],[0.5,0.5,0.0],[0.5,0.0,0.5],[0.0,0.5,0.5]]:
          pos.add vec3((float(i)+b[0]+0.21)*h,
                       (float(j)+b[1]+0.17)*h,
                       (float(k)+b[2]+0.13)*h)
          vel.add vec3(rng.rand(0.02)-0.01, rng.rand(0.02)-0.01, rng.rand(0.02)-0.01)
  let d = diam80(h*h*h*float(nx*ny*nz)*(1-epsTarget)/float(count))
  result = create80[T](nx, ny, nz, h, rhoF, mu, pos, vel, d, ratio*rhoF, 1, false,
                       cdGidaspow, stiffness=0.0001)

proc momentumCase80[T: SomeFloat](ratio, epsTarget: float; air=false; plant=false): tuple[full, exchange, energy, minSlip, maxSlip, cont: float] =
  var s = periodicBox80[T](ratio, epsTarget, air)
  s.w.cfdState(s.ch).plantedControl = plant
  let dt = 1.0/240
  result.minSlip = 1
  result.maxSlip = 0
  result.energy = -Inf
  let scale0 = momentumScale80(s)
  for step in 0 ..< 6:
    let p0 = totalMomentum80(s)
    let e0 = s.w.cfdDemStats(s.ch)
    s.w.step(T(dt))
    let p1 = totalMomentum80(s)
    let e1 = s.w.cfdDemStats(s.ch)
    let full = float(length(p1-p0))/scale0
    let dx = (e1.momentumExchanged-e0.momentumExchanged) +
             (e1.fluidMomentumExchanged-e0.fluidMomentumExchanged)
    let ex = sqrt(float(dx.x)^2 + float(dx.y)^2 + float(dx.z)^2)/scale0
    result.full = max(result.full, full)
    result.exchange = max(result.exchange, ex)
    result.energy = max(result.energy, float(e1.exchangeEnergyChange))
    result.minSlip = min(result.minSlip, float(e1.minSlipRatio))
    result.maxSlip = max(result.maxSlip, float(e1.maxSlipRatio))
    result.cont = max(result.cont, continuity80(s, dt, 0.01))

proc gateMomentum80[T: SomeFloat]() =
  let tol = (when T is float32: 1e-5 else: 1e-12)
  for ratio in [1.05, 2.5, 2000.0]:
    for dense in [false, true]:
      let e = (if dense: 0.4 else: 0.8)
      let r = momentumCase80[T](ratio, e, air=(ratio == 2000.0))
      echo &"S80-3/4 {$T} ratio={ratio:g} eps={e:g} full-step momentum={r.full:.4e} exchange={r.exchange:.4e} max exchange dKE={r.energy:.4e} slip=[{r.minSlip:.6f},{r.maxSlip:.6f}] continuity={r.cont:.4e}"
      gate80(r.full <= tol, &"S80-3 {$T} ratio={ratio} eps={e}: full-step relative momentum error {r.full}")
      gate80(r.exchange <= tol, &"S80-3 {$T} exchange error {r.exchange}")
      gate80(r.energy <= 0, &"S80-4 {$T} ratio={ratio} eps={e}: energy change {r.energy}")
      gate80(r.minSlip > 0 and r.maxSlip < 1, &"S80-4 {$T} ratio={ratio} eps={e}: slip [{r.minSlip},{r.maxSlip}]")
  when T is float64:
    let c = momentumCase80[T](2.5, 0.8, plant=true)
    echo &"S80-3 planted control full-step={c.full:.4e} exchange={c.exchange:.4e}"
    gate80(c.full > tol and c.exchange > tol, "S80-3 planted control did not fail the momentum gate")

proc planePressure80[T](s: Scene80[T]; j: int): float =
  template f: untyped = s.w.eulerian(s.fh)
  for k in 0 ..< f.dims.nz:
    for i in 0 ..< f.dims.nx:
      result += float(f.cfg.fluidDensity) * float(f.p[f.dims.cellIndex(i,j,k)])
  result /= float(f.dims.nx * f.dims.nz)

proc planeEps80[T](s: Scene80[T]; j: int): float =
  template f: untyped = s.w.eulerian(s.fh)
  for k in 0 ..< f.dims.nz:
    for i in 0 ..< f.dims.nx:
      result += float(f.porous[0].eps[f.dims.cellIndex(i,j,k)])
  result /= float(f.dims.nx * f.dims.nz)

const
  bedRhoF80 = 1000.0
  bedRhoP80 = 1500.0
  bedMu80 = 0.002
  bedD80 = 0.002
  bedH80 = 0.004
  bedSide80 = 4
  bedLayers80 = 36
  bedNx80 = 2
  bedNy80 = 40
  bedDt80 = 1.0 / 1000.0

type BedResult80 = object
  eps, interiorDp, totalDp, ergun, umf, meanY, cont, seconds: float

proc makeBed80[T: SomeFloat](): Scene80[T] =
  ## Tall bed resting on the bottom of the fluid domain. Its height reduces the
  ## relative influence of the smeared void fraction at the two ends of the bed.
  let d = bedD80
  let h = bedH80
  var pos: seq[Vec3[float]]
  for layer in 0 ..< bedLayers80:
    for k in 0 ..< bedSide80:
      for i in 0 ..< bedSide80:
        pos.add vec3((float(i)+0.5)*d, (float(layer)+0.5)*d, (float(k)+0.5)*d)
  result = create80[T](bedNx80, bedNy80, bedNx80, h, bedRhoF80, bedMu80, pos, @[], d, bedRhoP80,
                       2, true, cdGidaspow, stiffness=0.1, floorY=0)

proc interiorEps80[T](s: Scene80[T]): float =
  for j in 5 .. 7: result += planeEps80(s,j)/3

proc setInflow80[T](s: var Scene80[T]; u: float; initialize=false) =
  template f: untyped = s.w.eulerian(s.fh)
  let d = f.dims
  let ef = float(f.porous[0].faceEps[1][d.vIndex(0,0,0)])
  f.cfg.wallVelocity[2] = vec3(T(0), T(u/ef), T(0))
  if initialize:
    for k in 0 ..< d.nz:
      for j in 0 .. d.ny:
        for i in 0 ..< d.nx:
          let q = d.vIndex(i,j,k)
          f.v[q] = T(u / float(f.porous[0].faceEps[1][q]))

proc runBed80[T: SomeFloat](baseScene: Scene80[T]; baseU, frac: float): BedResult80 =
  let t0 = epochTime()
  var s = baseScene
  let h = bedH80
  let u = frac*baseU
  setInflow80(s,u,initialize=true)
  let steps = 200
  let avg = 60
  for step in 0 ..< steps:
    s.w.step(T(bedDt80))
    if step == 0 or step mod 10 == 9:
      result.cont = max(result.cont, continuity80(s,bedDt80,max(u,1e-12))/float(s.w.eulerian(s.fh).cfg.cgTol))
    if step >= steps-avg:
      var ysum = 0.0
      for p in s.w.granular(s.gh).pos:
        ysum += float(p.y)
      # Pressure taps: the lowest cell centre and a cell above the fluidized bed.
      let j0 = 0
      let top = bedNy80-2
      let hydroTotal = bedRhoF80*9.81*float(top-j0)*h
      result.totalDp += (planePressure80(s,j0)-planePressure80(s,top)-hydroTotal)/float(avg)
      result.eps += interiorEps80(s)/float(avg)
      let dpGrad = (planePressure80(s,5)-planePressure80(s,8))/(3*h) - bedRhoF80*9.81
      result.interiorDp += dpGrad*3*h/float(avg)
      result.meanY += ysum/float(s.w.granular(s.gh).pos.len)/float(avg)
  result.ergun = float(ergunPressureDrop(T(u),T(result.eps),T(bedD80),T(bedRhoF80),T(bedMu80),T(3*h)))
  result.umf = float(ergunUmf(T(bedRhoP80),T(bedRhoF80),T(bedMu80),T(bedD80),T(9.81),T(result.eps)))
  result.seconds=epochTime()-t0
  echo &"S80 bed {$T} U/Umf={frac:g} U={u:.6g} Umf0={baseU:.6g} eps={result.eps:.5f} interior dP={result.interiorDp:.5f} Ergun={result.ergun:.5f} ratio={result.interiorDp/result.ergun:.5f} total dP={result.totalDp:.5f} meanY/h={result.meanY/h:.4f} cont/tol={result.cont:.3e} time={result.seconds:.2f}s"

proc bedWeight80(): float =
  let n = bedLayers80*bedSide80*bedSide80
  let area = float(bedNx80*bedNx80)*bedH80*bedH80
  float(n)*(bedRhoP80-bedRhoF80)*9.81*sphereVol80(bedD80)/area

proc gateBed80[T: SomeFloat]() =
  var packed: seq[BedResult80]
  var fluidized: seq[BedResult80]
  let fracs = [0.25,0.5,0.9,1.3,2.0]
  var settled = makeBed80[T]()
  for _ in 0 ..< 100:
    settled.w.step(T(bedDt80))
  let base = float(ergunUmf(T(bedRhoP80),T(bedRhoF80),T(bedMu80),T(bedD80),T(9.81),T(interiorEps80(settled))))
  for fr in fracs:
    let r=runBed80[T](settled,base,fr)
    if fr<1:
      packed.add r
      gate80(rel80(r.interiorDp,r.ergun)<=0.10, &"S80-5 {$T} U/Umf={fr}: dP/Ergun={r.interiorDp/r.ergun}")
    else:
      fluidized.add r
      let wgt=bedWeight80()
      echo &"S80-6 {$T} U/Umf={fr:g}: total excess dP={r.totalDp:.5f} Pa buoyant W/A={wgt:.5f} Pa rel={rel80(r.totalDp,wgt):.4e}"
      gate80(rel80(r.totalDp,wgt)<=0.05, &"S80-6 {$T} U/Umf={fr}: fluidized pressure rel={rel80(r.totalDp,wgt)}")
    gate80(r.cont<=10, &"S80-8 {$T} bed U/Umf={fr}: continuity/cgTol={r.cont}")

  # Intersection of the least-squares packed-bed line and the fluidized plateau.
  var xs: seq[float]
  var ys: seq[float]
  for i,r in packed:
    xs.add fracs[i]
    ys.add r.interiorDp/(3*bedH80) * (float(bedLayers80)*bedD80)
  var mx,my: float
  for i in 0..<xs.len:
    mx+=xs[i]/3
    my+=ys[i]/3
  var num,den: float
  for i in 0..<xs.len:
    num+=(xs[i]-mx)*(ys[i]-my)
    den+=(xs[i]-mx)^2
  let slope=num/den
  let intercept=my-slope*mx
  var plateau=0.0
  for r in fluidized: plateau+=r.totalDp/2
  let knee=(plateau-intercept)/slope
  var eps=0.0
  for r in packed: eps+=r.eps/3
  let umf=float(ergunUmf(T(bedRhoP80),T(bedRhoF80),T(bedMu80),T(bedD80),T(9.81),T(eps)))
  let measured=knee*base
  let wy=float(wenYuUmf(T(bedRhoP80),T(bedRhoF80),T(bedMu80),T(bedD80),T(9.81)))
  echo &"S80-6 {$T} knee U={measured:.6g} m/s Ergun Umf(eps={eps:.5f})={umf:.6g} rel={rel80(measured,umf):.4e}; Wen-Yu={wy:.6g} m/s (reported only)"
  gate80(rel80(measured,umf)<=0.10,&"S80-6 {$T} minimum fluidization relative error {rel80(measured,umf)}")

proc gateHindered80[T: SomeFloat]() =
  let rhoF=1000.0
  let rhoP=1100.0
  let mu=0.01
  let h=0.002
  for e in [0.6,0.7,0.8,0.9]:
    # 216 grains on a 6^3 lattice in a 3^3 periodic cell domain.
    let n=3
    let count=216
    let d=diam80(h*h*h*float(n*n*n)*(1-e)/float(count))
    let pos=lattice80(6,6,6,float(n)*h,float(n)*h,float(n)*h)
    var s=create80[T](n,n,n,h,rhoF,mu,pos, @[],d,rhoP,1,true,cdDiFelice,stiffness=0.0001)
    let vt=schillerNaumannTerminal(rhoP,rhoF,mu,d,9.81)
    let re=rhoF*vt*d/mu
    let nz=richardsonZakiN(re)
    let expected=vt*pow(e,nz)
    let dt=0.001
    var cont=0.0
    for step in 0..<30:
      s.w.step(T(dt))
      cont=max(cont,continuity80(s,dt,vt)/float(s.w.eulerian(s.fh).cfg.cgTol))
    var vp=0.0
    for v in s.w.granular(s.gh).vel: vp+=float(v.y)/float(count)
    var uf=0.0
    template f:untyped=s.w.eulerian(s.fh)
    for k in 0..<n:
      for j in 0..<n:
        for i in 0..<n:
          uf+=float(f.v[f.dims.vIndex(i,j,k)])/float(n*n*n)
    # Sedimentation velocity relative to the volume-averaged mixture velocity.
    let mixture=e*uf+(1-e)*vp
    let settling=mixture-vp
    let err=rel80(settling,expected)
    echo &"S80-7 {$T} eps={e:g} Re={re:.4f} n={nz:.4f} vp={vp:.6g} uf={uf:.6g} settling={settling:.6g} slip={uf-vp:.6g} RZ={expected:.6g} rel={err:.4e} relSlip={rel80(uf-vp,expected):.4e} cont/tol={cont:.3e}"
    gate80(err<=0.15,&"S80-7 {$T} eps={e}: hindered settling relative error {err}")
    gate80(cont<=10,&"S80-8 {$T} hindered eps={e}: continuity/cgTol={cont}")

template allocDelta80(body: untyped): int =
  when defined(nimAllocStats):
    let before=getAllocStats()
    body
    let diff=getAllocStats()-before
    let str= $diff
    let a=str.find("allocCount: ")
    let b=str.find(",",a)
    parseInt(str[a+12..<b])
  else:
    body
    -1

proc smallScene80[T: SomeFloat](coupling=true): Scene80[T] =
  let h=0.004
  var pos=lattice80(3,4,3,4*h,8*h,4*h)
  for p in pos.mitems: p.y=0.5*h+p.y*0.7
  create80[T](4,8,4,h,1000,0.001,pos,@[],0.001,2500,0,true,cdGidaspow,
             stiffness=0.0001,floorY=0,coupling=coupling)

proc checkContinuityScene80[T: SomeFloat](s: var Scene80[T]; steps:int; dt:float; label:string)=
  var worst=0.0
  for i in 0..<steps:
    s.w.step(T(dt))
    worst=max(worst,continuity80(s,dt,0.01))
  let tol=float(s.w.eulerian(s.fh).cfg.cgTol)
  echo &"S80-8 {$T} {label}: max normalized continuity={worst:.4e}, limit={10*tol:.4e}"
  gate80(worst<=10*tol,&"S80-8 {$T} {label}: {worst}")

proc gateContinuity80[T: SomeFloat]() =
  var s=smallScene80[T]()
  checkContinuityScene80(s,20,1.0/240,"closed tank")
  var p=periodicBox80[T](2.5,0.7)
  checkContinuityScene80(p,10,1.0/240,"periodic box")

proc gateDeterminism80[T: SomeFloat]() =
  var serial=smallScene80[T]()
  let dt=T(1.0/240)
  for _ in 0..<8: serial.w.step(dt)
  let href=worldStateHash(serial.w)
  for workers in [1,4,8]:
    var s=smallScene80[T]()
    var pool=initForkJoinPool(workers)
    for _ in 0..<8: s.w.stepParallel(dt,pool)
    pool.shutdown()
    let hh=worldStateHash(s.w)
    echo &"S80-9 {$T} serial={href} parallel({workers})={hh}"
    gate80(hh==href,&"S80-9 {$T} parallel {workers} hash mismatch")

  var a=smallScene80[T]()
  for _ in 0..<4: a.w.step(dt)
  gate80(ssCfdDem in coveredSubsystems(a.w),"S80-9 CFDM snapshot section missing")
  let snap=saveWorldBytes(a.w)
  gate80(snap.error==seOk,"S80-9 snapshot save failed")
  var b=initWorld[T]()
  let err=restoreWorldBytes(b,snap.data)
  gate80(err==seOk,"S80-9 snapshot restore failed")
  if err==seOk:
    var same=worldStateHash(a.w)==worldStateHash(b)
    for _ in 0..<4:
      a.w.step(dt)
      b.step(dt)
      same=same and worldStateHash(a.w)==worldStateHash(b)
    let ha=worldStateHash(a.w)
    let hb=worldStateHash(b)
    echo "S80-9 ", $T, " snapshot bytes=", snap.data.len, " continued hash a=", ha, " b=", hb, " same=", same
    gate80(same,&"S80-9 {$T} snapshot continuation mismatch")


  let plainWorld=initWorld[T]()
  let old=saveWorldBytes(plainWorld)
  var restored=smallScene80[T]()
  let oldErr=restoreWorldBytes(restored.w,old.data)
  gate80(old.error==seOk and oldErr==seOk and restored.w.cfdDemLinks.len==0,
         &"S80-9 {$T} snapshot without CFDM did not restore")

  var coupled=smallScene80[T](true)
  var off=smallScene80[T](false)
  var off2=smallScene80[T](false)
  # Warm up past the settling transient: DEM contact and pair arrays grow
  # their capacity while the packing forms (probe: last growth near step 35),
  # then the steady window must allocate nothing at all.
  for _ in 0..<60:
    coupled.w.step(dt); off.w.step(dt); off2.w.step(dt)
  let ac=allocDelta80:
    for _ in 0..<60: coupled.w.step(dt)
  let ao=allocDelta80:
    for _ in 0..<60: off.w.step(dt)
  for _ in 0..<60: off2.w.step(dt)
  echo &"S80-9 {$T} allocations over 60 steady steps (after 60 warm-up): coupled={ac}, uncoupled={ao}; uncoupled hash={worldStateHash(off.w)}"
  gate80(worldStateHash(off.w)==worldStateHash(off2.w),"S80-9 uncoupled repeat mismatch")
  when defined(nimAllocStats):
    gate80(ac==0,&"S80-9 {$T} coupled allocations={ac}")
    gate80(ao==0,&"S80-9 {$T} uncoupled allocations={ao}")

  # Invalid configurations are rejected at coupling time.
  var bad=smallScene80[T](false)
  var rejected=0
  var cfg=initCfdDemConfig[T](T(0.002))
  try:
    discard bad.w.coupleGranularFluid(bad.gh,bad.fh,cfg)
  except ValueError:
    inc rejected
  cfg=initCfdDemConfig[T](T(0.001))
  cfg.epsMin=T(0)
  try:
    discard bad.w.coupleGranularFluid(bad.gh,bad.fh,cfg)
  except ValueError:
    inc rejected
  echo &"S80-9 {$T} invalid coupling configurations rejected={rejected}/2"
  gate80(rejected==2,"S80-9 invalid configuration acceptance")

proc gateAdversarial80[T: SomeFloat]() =
  ## Two-way coupling entrains the initially quiescent fluid (Note 322).
  ## Drag depends on the velocity relative to the local fluid, as in S80-2.
  ## Both criteria use the same 1.1 limit; absolute speeds remain reported.
  var cases=0
  var worst=0.0
  var worstCase=""
  var nonfinite=0
  var badEps=0
  var fast=0
  var worstAbs=0.0
  var absFast=0
  var worstFluid=0.0
  for ratio in [1.05,2.5,2000.0]:
    for d in [0.0001,0.0005,0.005]:
      for cellRatio in [1.5,3.0,8.0]:
        for dt in [1.0/60,1.0/240,1.0/2000]:
          let air=ratio==2000.0
          let rhoF=(if air:1.2 else:1000.0)
          let mu=(if air:1.8e-5 else:0.001)
          let h=cellRatio*d
          # Two grains near a shared face; the second case-independent placement
          # puts one grain close to the lower boundary on every third configuration.
          var pos: seq[Vec3[float]]
          pos.add vec3(1.5*h,2.5*h,1.5*h)
          pos.add vec3(1.5*h+0.25*h,2.5*h+max(0.3*h,1.01*d),1.5*h)
          var s=create80[T](3,4,3,h,rhoF,mu,pos,@[],d,ratio*rhoF,0,true,
                           cdGidaspow,stiffness=0.000001)
          let vt=schillerNaumannTerminal(ratio*rhoF,rhoF,mu,d,9.81)
          var local=0.0
          var localAbs=0.0
          for step in 0..<4:
            s.w.step(T(dt))
            for i in 0..<s.w.granular(s.gh).pos.len:
              let v=s.w.granular(s.gh).vel[i]
              let p=s.w.granular(s.gh).pos[i]
              if not (finite80(v.x) and finite80(v.y) and finite80(v.z) and
                      finite80(p.x) and finite80(p.y) and finite80(p.z)):
                inc nonfinite
              let uf=sampleFluidVel(s.w.eulerian(s.fh).porous[0],s.w.eulerian(s.fh),p)
              let slipRatio=float(length(uf-v))/vt
              let absRatio=float(length(v))/vt
              if not finite80(slipRatio):
                inc nonfinite
              local=max(local,slipRatio)
              localAbs=max(localAbs,absRatio)
              worstFluid=max(worstFluid,float(length(uf))/vt)
            for e in s.w.voidFraction(s.ch):
              if not finite80(e) or e<T(0.35) or e>T(1): inc badEps
            template f:untyped=s.w.eulerian(s.fh)
            for q in 0..<f.u.len:
              if not finite80(f.u[q]): inc nonfinite
            for q in 0..<f.v.len:
              if not finite80(f.v[q]): inc nonfinite
            for q in 0..<f.w.len:
              if not finite80(f.w[q]): inc nonfinite
            for q in 0..<f.p.len:
              if not finite80(f.p[q]): inc nonfinite
          inc cases
          if localAbs>worstAbs: worstAbs=localAbs
          if localAbs>1.1: inc absFast
          if local>worst or not finite80(local):
            worst=local
            worstCase= &"ratio={ratio:g}, d={d:g}, cell/d={cellRatio:g}, dt={dt:.6g}"
          if local>1.1:
            inc fast
            echo &"S80-10 {$T} overspeed ratio={ratio:g} d={d:g} cell/d={cellRatio:g} dt={dt:.6g}: max slip/vt={local:.6f} max v/vt={localAbs:.6f}"
  echo &"S80-10 {$T} cases={cases} nonfinite={nonfinite} bad eps={badEps} overspeed cases={fast} max slip/vt={worst:.6f} ({worstCase}); absolute overspeed cases={absFast} max v/vt={worstAbs:.6f} max fluid/vt={worstFluid:.6f}"
  gate80(cases==81 and nonfinite==0 and badEps==0 and fast==0,
         &"S80-10 {$T}: cases={cases}, nonfinite={nonfinite}, badEps={badEps}, overspeed={fast}")

  # Additional control: isolated grains in a larger tank retain the original
  # absolute-speed criterion with the same limit.
  var controls=0
  var controlWorst=0.0
  for ratio in [1.05,2.5,2000.0]:
    let air=ratio==2000.0
    let rhoF=(if air:1.2 else:1000.0)
    let mu=(if air:1.8e-5 else:0.001)
    let d=0.0001
    let h=16.0*d
    for dt in [1.0/60,1.0/240,1.0/2000]:
      var s=create80[T](3,8,3,h,rhoF,mu,@[vec3(1.5*h,6.5*h,1.5*h)],@[],d,ratio*rhoF,0,true,
                       cdSchillerNaumann,stiffness=0.000001)
      let vt=schillerNaumannTerminal(ratio*rhoF,rhoF,mu,d,9.81)
      var local=0.0
      for step in 0..<4:
        s.w.step(T(dt))
        let v=float(length(s.w.granular(s.gh).vel[0]))/vt
        if not finite80(v): inc nonfinite
        local=max(local,v)
      inc controls
      controlWorst=max(controlWorst,local)
      gate80(finite80(local) and local<=1.1,
        &"S80-10 {$T} isolated control ratio={ratio:g} dt={dt:.6g}: absolute v/vt={local:.6f}")
  echo &"S80-10 {$T} isolated controls={controls} max absolute v/vt={controlWorst:.6f}"
  gate80(controls==9 and nonfinite==0, &"S80-10 {$T}: isolated controls={controls}, nonfinite={nonfinite}")
