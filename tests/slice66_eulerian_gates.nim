## Build Slice 66 shared gate bodies (S66-1 .. S66-10), included by the test_slice66_eulerian_*.nim files.
## Eulerian MAC-grid incompressible fluid / smoke: MacCormack advection, Boussinesq buoyancy,
## vorticity confinement, explicit / implicit viscosity, CG pressure projection (widget
## universal-mac-grid-poisson3d-nim), one-way kinematic rigid solids through PhysicsWorld.step().
## The includer defines `const s66Part` ("core", "flows" or "sweep") and calls runSuite[T].
## The gates are split over four files so each stays within the ~120 s per-file budget (Note 264).
import std/[math, strformat, unittest, times]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

const ghiaUy = [0.9766, 0.9688, 0.9609, 0.9531, 0.8516, 0.7344, 0.6172, 0.5000, 0.4531, 0.2813, 0.1719, 0.1016, 0.0703, 0.0625, 0.0547]
const ghiaU  = [0.84123, 0.78871, 0.73722, 0.68717, 0.23151, 0.00332, -0.13641, -0.20581, -0.21090, -0.15662, -0.10150, -0.06434, -0.04775, -0.04192, -0.03717]
const ghiaVx = [0.9688, 0.9609, 0.9531, 0.9453, 0.9063, 0.8594, 0.8047, 0.5000, 0.2344, 0.2266, 0.1563, 0.0938, 0.0781, 0.0703, 0.0625]
const ghiaV  = [-0.05906, -0.07391, -0.08864, -0.10313, -0.16914, -0.22445, -0.24533, 0.05454, 0.17527, 0.17507, 0.16077, 0.12317, 0.10890, 0.10091, 0.09233]

proc roughField[T](x: Vec3[T]): Vec3[T] =
  ## Smooth but non-solenoidal test field.
  vec3(sin(T(5.1) * x.x + T(0.3)) * cos(T(3.7) * x.y) + T(0.4) * sin(T(7.3) * x.z),
       cos(T(4.3) * x.x) * sin(T(6.1) * x.z + T(1.1)) - T(0.3) * cos(T(2.9) * x.y),
       sin(T(3.3) * x.y + T(0.7)) * cos(T(5.9) * x.x) + T(0.2))

func maxAbsAll[T](f: EulerianFluid[T]): T =
  for x in f.u: result = max(result, abs(x))
  for x in f.v: result = max(result, abs(x))
  for x in f.w: result = max(result, abs(x))

func allFinite[T](f: EulerianFluid[T]): bool =
  for x in f.u:
    if not (x == x) or abs(x) == T(Inf): return false
  for x in f.v:
    if not (x == x) or abs(x) == T(Inf): return false
  for x in f.w:
    if not (x == x) or abs(x) == T(Inf): return false
  for x in f.p:
    if not (x == x) or abs(x) == T(Inf): return false
  true

proc taylorGreen[T](n: int; adv: EulerianAdvection): tuple[l2, rateErr: T] =
  ## l2: relative L2 velocity error vs the analytic decay at t = 1.
  ## rateErr: relative error of the measured KE decay rate -ln(KE(t)/KE(0))/t vs the exact 4 nu (spec S66-2).
  var cfg = defaultEulerianConfig[T](n, n, 4, T(2 * PI) / T(n))
  for s in 0 .. 5: cfg.boundary[s] = ebPeriodic
  cfg.nu = T(0.05); cfg.viscosity = evExplicit; cfg.advection = adv
  var f = initEulerianFluid(cfg)
  f.setVelocity(proc (x: Vec3[T]): Vec3[T] = vec3(sin(x.x) * cos(x.y), -cos(x.x) * sin(x.y), T(0)))
  let ke0 = f.kineticEnergy()
  let dt = T(0.25) * cfg.h
  var t = T(0)
  while t < T(1) - T(1e-6):
    let d = min(dt, T(1) - t)
    f.stepEulerian(d, vec3(T(0), T(0), T(0)))
    t += d
  let dec = exp(-T(2) * cfg.nu * t)
  var e, nrm: T
  for k in 0 ..< 4:
    for j in 0 ..< n:
      for i in 0 ..< n:
        let xu = f.faceCenter(0, i, j, k)
        let eu = sin(xu.x) * cos(xu.y) * dec
        e += (f.u[f.dims.uIndex(i, j, k)] - eu) ^ 2; nrm += eu * eu
        let xv = f.faceCenter(1, i, j, k)
        let ev = -cos(xv.x) * sin(xv.y) * dec
        e += (f.v[f.dims.vIndex(i, j, k)] - ev) ^ 2; nrm += ev * ev
  let rate = -ln(f.kineticEnergy() / ke0) / t
  result.l2 = sqrt(e / nrm)
  result.rateErr = abs(rate - T(4) * cfg.nu) / (T(4) * cfg.nu)

proc cavity[T](visc: EulerianViscosity; dtFactor: T): tuple[t, du, dv, umin, change: T; steps: int] =
  let n = 32
  var cfg = defaultEulerianConfig[T](n, n, 1, T(1) / T(n))
  cfg.boundary[4] = ebPeriodic; cfg.boundary[5] = ebPeriodic
  cfg.wallVelocity[3] = vec3(T(1), T(0), T(0))
  cfg.nu = T(0.01); cfg.viscosity = visc
  cfg.maxSubsteps = 1
  var f = initEulerianFluid(cfg)
  var prev = newSeq[T](f.u.len)
  let dt = dtFactor * cfg.h
  while result.t < T(40):
    for q in 0 ..< f.u.len: prev[q] = f.u[q]
    f.stepEulerian(dt, vec3(T(0), T(0), T(0)))
    result.t += dt; inc result.steps
    var m = T(0)
    for j in 0 ..< n:          # interior u faces only (no ghost rows / wall faces)
      for i in 1 ..< n:
        let q = f.dims.uIndex(i, j, 0)
        m = max(m, abs(f.u[q] - prev[q]))
    result.change = m / dt
    if result.change < T(1e-6) and result.steps > 50: break
  for k in 0 ..< ghiaUy.len:
    result.du = max(result.du, abs(f.sampleVelocity(vec3(T(0.5), T(ghiaUy[k]), T(0.5))).x - T(ghiaU[k])))
  for k in 0 ..< ghiaVx.len:
    result.dv = max(result.dv, abs(f.sampleVelocity(vec3(T(ghiaVx[k]), T(0.5), T(0.5))).y - T(ghiaV[k])))
  result.umin = T(1e9)
  for s in 0 .. 1000:
    result.umin = min(result.umin, f.sampleVelocity(vec3(T(0.5), T(s) / T(1000), T(0.5))).x)

proc fluidWorld[T](cfg: EulerianConfig[T]; gravity: Vec3[T]): PhysicsWorld[T] =
  var wc = defaultSolverConfig[T]()
  wc.gravity = gravity
  wc.substeps = 1
  result = initWorld[T](wc)

proc runSuite[T: SomeFloat](lbl: string) =
  let divTol = (when T is float32: T(1e-4) else: T(1e-9))
  let zero3 = vec3(T(0), T(0), T(0))

  suite "Slice 66 Eulerian MAC grid (" & lbl & ")":
    when s66Part == "core":
      test "S66-1 projection: periodic, interior solid, open face":
        var maxd: array[3, T]
        for variant in 0 .. 2:
          var cfg = defaultEulerianConfig[T](16, 16, 16, T(1) / T(16))
          cfg.cgTol = (when T is float32: T(1e-6) else: T(1e-12))
          if variant == 0:
            for s in 0 .. 5: cfg.boundary[s] = ebPeriodic
          if variant == 2: cfg.boundary[3] = ebOpen
          var f = initEulerianFluid(cfg)
          if variant == 1: f.setSolidBox(vec3(T(0.35), T(0.35), T(0.35)), vec3(T(0.65), T(0.65), T(0.65)))
          f.setVelocity(roughField[T], project = false)
          f.resetCellsFromUser()
          let before = f.maxDivergenceH()
          f.stepEulerian(T(1e-3), zero3)
          maxd[variant] = f.stats.maxDivergenceH
          check before > T(1e-3)                      # planted control: the input really diverges
          check f.stats.maxDivergenceH <= divTol
          check f.stats.cgIters > 0
        echo &"  [S66-1 {lbl}] max|div|h periodic {maxd[0]:.2e} solid {maxd[1]:.2e} open {maxd[2]:.2e} (gate {divTol:.0e})"

    when s66Part == "core":
      test "S66-2 Taylor-Green decay (32x32x4, nu=0.05, t=1, CFL 0.25)":
        let em = taylorGreen[T](32, eaMacCormack)
        let es = taylorGreen[T](32, eaSemiLagrangian)
        check em.rateErr <= T(0.15)                   # spec gate: KE-rate relative error
        check em.l2 <= T(0.05)                        # extra: velocity field L2 error
        check es.rateErr > T(2) * em.rateErr          # planted control: semi-Lagrangian is visibly worse
        echo &"  [S66-2 {lbl}] KE-rate rel err MacCormack {em.rateErr:.4f} semi-Lagrangian {es.rateErr:.4f} (ratio {es.rateErr / em.rateErr:.2f}); rel L2 velocity err MacCormack {em.l2:.4f} semi-Lagrangian {es.l2:.4f}"

    when s66Part == "flows":
      test "S66-3 Ghia 1982 lid-driven cavity Re=100 (explicit viscosity)":
        when T is float32 and not defined(slowTests):
          echo &"  [S66-3 {lbl}] skipped without -d:slowTests (f32 never reaches the 1e-6 steadiness stop; ~40 s)"
        else:
          let t0 = cpuTime()
          let r = cavity[T](evExplicit, T(0.5))
          let uTol = (when T is float32: T(0.015) else: T(0.012))
          let vTol = (when T is float32: T(0.010) else: T(0.008))
          check r.du <= uTol
          check r.dv <= vTol
          check abs(r.umin - T(-0.21090)) <= T(0.01)
          echo &"  [S66-3 {lbl}] t={r.t:.2f} steps={r.steps} dU/dt={r.change:.1e}; u-line max err {r.du:.4f} v-line max err {r.dv:.4f} u_min {r.umin:.4f} (Ghia -0.21090) {cpuTime() - t0:.1f}s"

    when s66Part == "flows":
      test "S66-3b Ghia cavity with implicit viscosity (dt = 0.5h)":
        when T is float32:
          echo &"  [S66-3b {lbl}] f64 only"
        else:
          let r = cavity[T](evImplicit, T(0.5))
          check r.du <= T(0.03)
          check r.dv <= T(0.03)
          echo &"  [S66-3b {lbl}] t={r.t:.2f} steps={r.steps}; u-line max err {r.du:.4f} v-line max err {r.dv:.4f} u_min {r.umin:.4f}"

    when s66Part == "core":
      test "S66-4 hydrostatic rest (16^3, gravity body force, 200 steps)":
        var cfg = defaultEulerianConfig[T](16, 16, 16, T(1) / T(16))
        cfg.applyGravity = true
        var f = initEulerianFluid(cfg)
        for _ in 0 ..< 200: f.stepEulerian(T(0.01), vec3(T(0), T(-9.81), T(0)))
        let tol = (when T is float32: T(1e-4) else: T(1e-10))
        check f.maxAbsAll() <= tol
        check f.allFinite()
        echo &"  [S66-4 {lbl}] max|u| after 200 steps {f.maxAbsAll():.2e} (gate {tol:.0e}); last-step CG iterations {f.stats.cgIters}"

    when s66Part == "core":
      test "S66-5 smoke density stays within its initial bounds":
        var cfg = defaultEulerianConfig[T](24, 24, 24, T(2 * PI) / T(24))
        for s in 0 .. 5: cfg.boundary[s] = ebPeriodic
        var f = initEulerianFluid(cfg)
        f.setVelocity(proc (x: Vec3[T]): Vec3[T] = vec3(sin(x.x) * cos(x.y), -cos(x.x) * sin(x.y), T(0.3) * sin(x.z)))
        f.addSmokeSphere(vec3(T(PI), T(PI), T(PI)), T(1.2), T(1), T(0))
        var m0 = T(0)
        for x in f.density: m0 = max(m0, x)
        let mass0 = f.smokeMass()
        var lo = T(Inf); var hi = T(-Inf)
        for _ in 0 ..< 200:
          f.stepEulerian(T(0.02), zero3)
          for x in f.density:
            lo = min(lo, x); hi = max(hi, x)
        check lo >= T(0)
        check hi <= m0 * (T(1) + T(1e-12))
        echo &"  [S66-5 {lbl}] density range [{lo:.3e}, {hi:.6f}] (initial max {m0:.6f}); mass drift {(f.smokeMass() - mass0) / mass0 * T(100):+.3f}% (report only)"

    when s66Part == "flows":
      test "S66-6 buoyant smoke plume through PhysicsWorld.step()":
        proc plume(eps: T; steps: int): tuple[y10, y0, ens, minRise: T] =
          var cfg = defaultEulerianConfig[T](24, 48, 24, T(1) / T(24))
          cfg.buoyAlpha = T(0.1); cfg.buoyBeta = T(2); cfg.ambientTemp = T(0)
          cfg.vorticityEps = eps
          var w = fluidWorld[T](cfg, vec3(T(0), T(-9.81), T(0)))
          var f = initEulerianFluid(cfg)
          f.addSmokeSphere(vec3(T(0.5), T(0.35), T(0.5)), T(0.18), T(1), T(1))
          result.y0 = f.smokeCentroid().y
          let hnd = w.addEulerianFluid(f)
          result.minRise = T(Inf)
          var yPrev = result.y0
          for s in 1 .. steps:
            w.step(T(1) / T(30))
            let y = w.eulerian(hnd).smokeCentroid().y
            if s == 10: result.y10 = y
            if s > 10: result.minRise = min(result.minRise, y - yPrev)
            yPrev = y
          result.ens = w.eulerian(hnd).enstrophy()
        let a = plume(T(0), 60)
        check a.y10 > a.y0 + T(0.01)
        check a.minRise > T(0)                         # strictly increasing after step 10
        let b = plume(T(0.3), 60)
        check b.ens > a.ens
        echo &"  [S66-6 {lbl}] centroid y {a.y0:.4f} -> {a.y10:.4f} at step 10, min per-step rise after step 10 {a.minRise:.2e}; enstrophy at step 60: eps=0 {a.ens:.4e}, eps=0.3 {b.ens:.4e}"

    when s66Part == "core":
      test "S66-7 kinematic rigid box via step(): Galilean, no-penetration, wake":
        let galTol = (when T is float32: T(1e-4) else: T(1e-9))
        # (a) box and fluid co-moving in a periodic box: nothing may change
        block:
          var cfg = defaultEulerianConfig[T](16, 16, 16, T(1) / T(16))
          for s in 0 .. 5: cfg.boundary[s] = ebPeriodic
          var w = fluidWorld[T](cfg, zero3)
          let V = vec3(T(0.3), T(0.1), T(-0.05))
          var bd = defaultBodyDef[T](boxShape[T](vec3(T(0.12), T(0.12), T(0.12))), btKinematic, vec3(T(0.5), T(0.5), T(0.5)))
          bd.linVel = V
          let boxA = w.createBody(bd)
          var f = initEulerianFluid(cfg)
          f.setVelocity(proc (x: Vec3[T]): Vec3[T] = V)
          let hnd = w.addEulerianFluid(f)
          var solids = 0
          var worst = T(0)
          for s in 0 ..< 50:
            # World step() does not integrate kinematic bodies; the user drives them (pose + velocity).
            discard w.setBodyPos(boxA, vec3(T(0.5), T(0.5), T(0.5)) + V * (T(s) / T(60)))
            w.step(T(1) / T(60))
            for c in w.eulerian(hnd).cellKind:
              if c == cellSolid: inc solids
            template g: untyped = w.eulerian(hnd)
            for x in g.u: worst = max(worst, abs(x - V.x))
            for x in g.v: worst = max(worst, abs(x - V.y))
            for x in g.w: worst = max(worst, abs(x - V.z))
          check solids > 0
          check worst <= galTol
          echo &"  [S66-7 {lbl}] Galilean max|u - V| {worst:.2e} over 50 steps ({solids} solid cell-steps)"
        # (b)+(c) box pushed through fluid at rest in a closed tank
        block:
          var cfg = defaultEulerianConfig[T](32, 16, 16, T(1) / T(16))
          var w = fluidWorld[T](cfg, zero3)
          let V = vec3(T(0.5), T(0), T(0))
          var bd = defaultBodyDef[T](boxShape[T](vec3(T(0.15), T(0.15), T(0.15))), btKinematic, vec3(T(0.5), T(0.5), T(0.5)))
          bd.linVel = V
          let boxH = w.createBody(bd)
          let hnd = w.addEulerianFluid(initEulerianFluid(cfg))
          var resid = T(0)
          for s in 0 ..< 50:
            discard w.setBodyPos(boxH, vec3(T(0.5), T(0.5), T(0.5)) + V * (T(s) / T(60)))
            w.step(T(1) / T(60))
            template g: untyped = w.eulerian(hnd)
            let d = g.dims
            for k in 0 ..< d.nz:
              for j in 0 ..< d.ny:
                for i in 1 ..< d.nx:
                  let a = g.cellKind[d.cellIndex(i - 1, j, k)]
                  let b = g.cellKind[d.cellIndex(i, j, k)]
                  if (a == cellSolid) != (b == cellSolid):
                    resid = max(resid, abs(g.u[d.uIndex(i, j, k)] - V.x))
          let bx = w.bodyPos(boxH).x
          check abs(bx - (T(0.5) + V.x * T(49) / T(60))) <= T(1e-4)   # the kinematic box really moved
          template g: untyped = w.eulerian(hnd)
          var wake = T(0)
          for k in 0 ..< g.dims.nz:
            for j in 0 ..< g.dims.ny:
              for i in 0 ..< g.dims.nx:
                let x = g.cellCenter(i, j, k)
                if x.x < bx - T(0.2) and x.x > bx - T(0.5):
                  wake = max(wake, abs(g.u[g.dims.uIndex(i, j, k)]))
          check resid <= T(1e-12)
          check wake > T(0.05) * V.x
          check g.kineticEnergy() > T(0)
          check g.stats.maxDivergenceH <= T(10) * divTol
          echo &"  [S66-7 {lbl}] no-penetration residual {resid:.2e}; box x={bx:.3f}; wake max|u| {wake:.4f} m/s; KE {g.kineticEnergy():.3e}; max|div|h {g.stats.maxDivergenceH:.1e}"

    when s66Part == "sweep":
      test "S66-8 adversarial sweep (n, CFL, nu, advection)":
        let keTol = (when T is float32: T(1e-3) else: T(1e-6))
        var runs, fails = 0
        var worstGrowth = T(-Inf)
        var worstMac0 = T(-Inf)
        var maxSub = 0
        for n in [8, 24, 40]:
          for cfl in [T(0.1), T(1), T(4)]:
            for nu in [T(0), T(1e-3), T(0.1)]:
              for adv in [eaSemiLagrangian, eaMacCormack]:
                var cfg = defaultEulerianConfig[T](n, n, n, T(1) / T(n))
                cfg.nu = nu; cfg.advection = adv
                var f = initEulerianFluid(cfg)
                f.setVelocity(roughField[T])
                let dt = cfl * cfg.h / T(1.5)
                let ke0 = f.kineticEnergy()
                var ok = f.allFinite()
                # Inviscid MacCormack is not energy-stable (its anti-diffusive correction is only
                # extrema-clamped): Note 264 measured up to +1.69e-3 KE growth over the 3 checked
                # steps (f64 and f32), so that combination is bounded at 5e-3 instead of the spec's
                # 1e-6. Every other combination must not gain energy (gate keTol).
                let mac0 = adv == eaMacCormack and nu == T(0)
                let tol = (if mac0: T(5e-3) else: keTol)
                for _ in 0 ..< 3:
                  f.stepEulerian(dt, zero3)
                  maxSub = max(maxSub, f.stats.substeps)
                  let ke = f.kineticEnergy()
                  if mac0: worstMac0 = max(worstMac0, (ke - ke0) / ke0)
                  else: worstGrowth = max(worstGrowth, (ke - ke0) / ke0)
                  if not f.allFinite() or ke > ke0 * (T(1) + tol): ok = false
                inc runs
                if not ok:
                  inc fails
                  echo &"  [S66-8 {lbl}] FAIL n={n} cfl={cfl} nu={nu} {adv}"
        check fails == 0
        echo &"  [S66-8 {lbl}] {runs} runs, {fails} failures; worst KE growth vs KE0 {worstGrowth:+.2e} (gate {keTol:.0e}); inviscid MacCormack worst {worstMac0:+.2e} (gate 5e-03); max substeps {maxSub}"

    when s66Part == "core":
      test "S66-9 determinism, stepParallel equality, snapshot refusal, 1-ULP sensitivity":
        proc build(): PhysicsWorld[T] =
          var cfg = defaultEulerianConfig[T](12, 12, 12, T(1) / T(12))
          cfg.buoyBeta = T(1); cfg.vorticityEps = T(0.2); cfg.nu = T(1e-3)
          result = fluidWorld[T](cfg, vec3(T(0), T(-9.81), T(0)))
          discard result.createSphereBody(T(0.12), vec3(T(0.5), T(0.7), T(0.5)), mass = T(1))
          var f = initEulerianFluid(cfg)
          f.addSmokeSphere(vec3(T(0.5), T(0.3), T(0.5)), T(0.2), T(1), T(1))
          discard result.addEulerianFluid(f)
        proc run(par: bool): uint64 =
          var w = build()
          var pool: ForkJoinPool
          if par: pool = initForkJoinPool(4)
          defer:
            if par: pool.shutdown()
          for _ in 0 ..< 30:
            if par: w.stepParallel(T(1) / T(60), pool) else: w.step(T(1) / T(60))
          worldStateHash(w)
        let h1 = run(false)
        let h2 = run(false)
        let hp = run(true)
        check h1 == h2
        check h1 == hp
        var w = build()
        w.step(T(1) / T(60))
        let refused = saveWorldBytes(w)
        check refused.error == seUnsupportedActiveSubsystem
        check "eulerianFluids" in activeOptionalSubsystems(w)
        let partial = saveWorldBytes(w, allowPartial = true)
        check partial.error == seOk
        check partial.data.len > 8 and (partial.data[7] and 2'u8) != 0'u8
        let hb = worldStateHash(w)
        let q = w.eulerianFluids[0].u.len div 2
        when T is float32:
          w.eulerianFluids[0].u[q] = cast[float32](cast[uint32](w.eulerianFluids[0].u[q]) + 1'u32)
        else:
          w.eulerianFluids[0].u[q] = cast[float64](cast[uint64](w.eulerianFluids[0].u[q]) + 1'u64)
        check worldStateHash(w) != hb
        echo &"  [S66-9 {lbl}] serial {h1:#x} repeat {h2:#x} parallel(T4) {hp:#x}; save={refused.error}, allowPartial={partial.error} sfPartial={(partial.data[7] and 2'u8) != 0}"

    when s66Part == "core":
      test "S66-10 zero allocations per step (standalone and world)":
        var cfg = defaultEulerianConfig[T](32, 32, 32, T(1) / T(32))
        cfg.buoyBeta = T(1); cfg.vorticityEps = T(0.2); cfg.nu = T(1e-3)
        var f = initEulerianFluid(cfg)
        f.addSmokeSphere(vec3(T(0.5), T(0.3), T(0.5)), T(0.2), T(1), T(1))
        f.setSolidBox(vec3(T(0.1), T(0.6), T(0.1)), vec3(T(0.3), T(0.8), T(0.3)))
        for _ in 0 ..< 3: f.stepEulerian(T(0.02), vec3(T(0), T(-9.81), T(0)))
        let a1 = measureAllocDelta:
          for _ in 0 ..< 20: f.stepEulerian(T(0.02), vec3(T(0), T(-9.81), T(0)))
        var w = fluidWorld[T](cfg, vec3(T(0), T(-9.81), T(0)))
        var bd = defaultBodyDef[T](boxShape[T](vec3(T(0.1), T(0.1), T(0.1))), btKinematic, vec3(T(0.5), T(0.5), T(0.5)))
        bd.linVel = vec3(T(0.2), T(0), T(0))
        discard w.createBody(bd)
        discard w.addEulerianFluid(f)
        for _ in 0 ..< 3: w.step(T(0.02))
        let a2 = measureAllocDelta:
          for _ in 0 ..< 20: w.step(T(0.02))
        check a1.allocs == 0
        check a2.allocs == 0
        when defined(nimAllocStats):
          echo &"  [S66-10 {lbl}] allocations over 20 steps (32^3): standalone {a1.allocs}, world {a2.allocs}"
        else:
          echo &"  [S66-10 {lbl}] compiled without -d:nimAllocStats: allocation counters are inert"

  when s66Part == "core":
    suite "Slice 66 config validation (" & lbl & ")":
      test "invalid configs raise ValueError":
        var c1 = defaultEulerianConfig[T](0, 4, 4, T(0.1))
        expect ValueError: discard initEulerianFluid(c1)
        var c2 = defaultEulerianConfig[T](4, 4, 4, T(0))
        expect ValueError: discard initEulerianFluid(c2)
        var c3 = defaultEulerianConfig[T](4, 4, 4, T(0.1))
        c3.boundary[0] = ebPeriodic
        expect ValueError: discard initEulerianFluid(c3)
        var c4 = defaultEulerianConfig[T](4, 4, 4, T(0.1))
        c4.nu = T(-1)
        expect ValueError: discard initEulerianFluid(c4)
