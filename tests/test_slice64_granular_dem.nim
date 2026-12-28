## Build Slice 64 — Granular DEM (Hertz-Mindlin, rolling resistance, rigid coupling)
##
##   S64-1: Hertz contact duration vs closed form (grain-wall and grain-grain)
##   S64-2: Damping round trip and speed-independent restitution
##   S64-3a: Oblique sliding impact vs the analytic gross-slip solution (psi >= 7/2); S64-3b micro-slip report
##   S64-4: Frictionless elastic gas: momentum, angular momentum and energy
##   S64-5: Rolling resistance: analytic stopping distance, no creep
##   S64-6a: Silo filling follows Janssen saturation; S64-6b: rolling friction steepens a collapsed column
##   S64-7: Adversarial sweep (30 m/s impacts, 1:4 radius ratio, invalid input)
##   S64-8: World step(): serial == stepParallel(T4) hash, two-way momentum balance, snapshot round-trip, bed supports a box
##   S64-9: Verlet neighbor list never misses a brute-force contact

import std/[unittest, math, strformat, random, algorithm]
import nim_physics

proc rawStep[T: SomeFloat](s: var GranularSystem[T]; h: T; g: Vec3[T]) =
  s.demStepBegin()
  s.demPairForces(h)
  s.demPlaneContacts(h)
  s.demStepEnd(h, g)

proc cfgFor[T: SomeFloat](steps: int; vRef: T): GranularConfig[T] =
  result = initGranularConfig[T]()
  result.stepsPerContact = steps
  result.vRef = vRef
  result.gravity = zeroVec3[T]()

proc hasPair(pairs: seq[SpatialHashPair]; a, b: int32): bool =
  var lo = 0
  var hi = pairs.len
  let key = SpatialHashPair(a: a, b: b)
  while lo < hi:
    let mid = (lo + hi) shr 1
    if pairs[mid] < key: lo = mid + 1 else: hi = mid
  lo < pairs.len and pairs[lo] == key

proc wallImpact[T: SomeFloat](e, mu, vn, vt: T; steps: int): tuple[tc, vx, vy, wz: T, m: T] =
  ## One grain hitting the y = 0 plane from gap 0; returns contact time and exit state.
  var s = initGranularSystem[T](cfgFor[T](steps, vn))
  let mat = s.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), e, mu))
  let r = T(0.005)
  discard s.addGrain(vec3(T(0), r, T(0)), r, mat, vel = vec3(vt, -vn, T(0)))
  discard s.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
  let h = s.granularTimestep()
  var t = T(0)
  var gapPrev = T(0)
  for _ in 0 ..< steps * 10:
    s.rawStep(h, zeroVec3[T]())
    t += h
    let gap = s.pos[0].y - r
    if gap > T(0) and t > h:
      result.tc = t - h * gap / (gap - gapPrev)
      break
    gapPrev = gap
  result.vx = s.vel[0].x
  result.vy = s.vel[0].y
  result.wz = s.omega[0].z
  result.m = s.mass[0]

proc hertzEnergy[T: SomeFloat](s: GranularSystem[T]): T =
  ## Kinetic + Hertz elastic energy (single material, grain-grain only).
  result = s.granularKineticEnergy()
  let mat = s.materials[0]
  let eStar = effectiveModulus(mat.youngs, mat.poisson, mat.youngs, mat.poisson)
  for a in 0 ..< s.pos.len:
    for b in a + 1 ..< s.pos.len:
      let d = s.radius[a] + s.radius[b] - length(s.pos[b] - s.pos[a])
      if d > T(0):
        let kh = hertzStiffness(eStar, effectiveRadius(s.radius[a], s.radius[b]))
        result += T(0.4) * kh * pow(d, T(2.5))

template granularSuite(T: typedesc; label: string) {.dirty.} =
  suite "Slice 64 granular DEM " & label:
    const isF32 = T is float32
    let lbl {.inject.} = label

    test "S64-1: Hertz contact duration (wall and pair)":
      let r = T(0.005)
      for v0 in [T(0.1), T(1), T(5)]:
        let imp = wallImpact[T](T(1), T(0), v0, T(0), 4000)
        let tcW = contactDuration(effectiveModulus(T(1e7), T(0.3), T(0), T(0)), r, imp.m, v0)
        let errW = abs(imp.tc - tcW) / tcW
        # head-on pair
        var s = initGranularSystem[T](cfgFor[T](4000, v0))
        let mat = s.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(1), T(0)))
        discard s.addGrain(vec3(-r, T(0), T(0)), r, mat, vel = vec3(v0 / T(2), T(0), T(0)))
        discard s.addGrain(vec3(r, T(0), T(0)), r, mat, vel = vec3(-v0 / T(2), T(0), T(0)))
        let h = s.granularTimestep()
        var t = T(0)
        var gapPrev = T(0)
        var tcP = T(0)
        for _ in 0 ..< 40000:
          s.rawStep(h, zeroVec3[T]())
          t += h
          let gap = length(s.pos[1] - s.pos[0]) - T(2) * r
          if gap > T(0) and t > h:
            tcP = t - h * gap / (gap - gapPrev)
            break
          gapPrev = gap
        let eP = effectiveModulus(T(1e7), T(0.3), T(1e7), T(0.3))
        let tcRef = contactDuration(eP, r / T(2), s.mass[0] / T(2), v0)
        let errP = abs(tcP - tcRef) / tcRef
        echo &"  [S64-1 {lbl}] v={v0:.2f} wall rel err {errW:.3e}, pair rel err {errP:.3e}"
        let tol = when isF32: T(2e-3) else: T(5e-4)
        check errW <= tol
        check errP <= tol

    test "S64-2: damping round trip and speed-independent restitution":
      when not isF32:
        var worst = 0.0
        for e in [0.05, 0.3, 0.7, 0.95, 0.999]:
          worst = max(worst, abs(restitutionForAlpha(alphaForRestitution(e)) - e))
        echo &"  [S64-2 {lbl}] alpha round-trip worst {worst:.3e}"
        check worst <= 1e-12
      var es: seq[T]
      for v0 in [T(0.1), T(1), T(5)]:
        let imp = wallImpact[T](T(0.7), T(0), v0, T(0), 2000)
        es.add(imp.vy / v0)
      let spread = max(es) - min(es)
      echo &"  [S64-2 {lbl}] measured e = {es[0]:.6f}, {es[1]:.6f}, {es[2]:.6f} (target 0.7), spread {spread:.3e}"
      check spread <= (when isF32: T(1e-3) else: T(1e-4))
      check abs(es[1] - T(0.7)) <= T(5e-3)

    test "S64-3a/b: oblique sliding impact matches gross-slip theory":
      let mu = T(0.3)
      let r = T(0.005)
      # e = 1 (no damping): Coulomb sliding throughout, theory is exact.
      # e = 0.8: the Tsuji damping spike at contact onset makes mu*F_n briefly exceed the
      # freshly loaded tangential spring, a short step-size-independent stick phase; reported and bounded.
      for e in [T(1), T(0.8)]:
        var worst = T(0)
        for psi in [T(3.5), T(4), T(6), T(10), T(20)]:
          let vt = psi * mu * (T(1) + e)
          let imp = wallImpact[T](e, mu, T(1), vt, 2000)
          let em = imp.vy
          let vtPred = vt - mu * (T(1) + em)
          let wPred = T(2.5) * mu * (T(1) + em)
          let errV = abs(imp.vx - vtPred) / vtPred
          let errW = abs(-imp.wz * r - wPred) / wPred
          worst = max(worst, max(errV, errW))
          echo &"  [S64-3a {lbl}] e={e:.1f} psi={psi:.1f} measured e={em:.5f} vt' err {errV:.3e} omega err {errW:.3e}"
        let tol = if e == T(1): (when isF32: T(3e-3) else: T(5e-4)) else: (when isF32: T(3e-3) else: T(2e-3))
        check worst <= tol
      let e = T(0.8)
      # micro-slip regime: report only
      for psi in [T(0.5), T(1), T(2)]:
        let vt = psi * mu * (T(1) + e)
        let imp = wallImpact[T](e, mu, T(1), vt, 2000)
        let vcOut = imp.vx + imp.wz * r
        echo &"  [S64-3b {lbl}] psi={psi:.1f} tangential restitution (contact point) {vcOut / vt:.4f}"
        check classify(float(vcOut)) notin {fcNan, fcInf, fcNegInf}

    test "S64-4: frictionless elastic gas conserves momentum and energy":
      var s = initGranularSystem[T](cfgFor[T](50, T(2)))
      let mat = s.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(1), T(0)))
      var rng = initRand(64)
      let r = T(0.005)
      for i in 0 ..< 4:
        for j in 0 ..< 4:
          for k in 0 ..< 4:
            let p = vec3(T(i), T(j), T(k)) * T(0.0102)
            let v = vec3(T(rng.rand(2.0) - 1.0), T(rng.rand(2.0) - 1.0), T(rng.rand(2.0) - 1.0))
            discard s.addGrain(p, r * T(0.9 + 0.2 * rng.rand(1.0)), mat, vel = v)
      let p0 = s.granularMomentum()
      let l0 = s.granularAngularMomentum()
      let e0 = s.hertzEnergy()
      var scale = T(0)
      for i in 0 ..< s.pos.len: scale += s.mass[i] * length(s.vel[i])
      let h = s.granularTimestep()
      var maxDE = T(0)
      var contactsSeen = 0
      for step in 0 ..< 600:
        s.rawStep(h, zeroVec3[T]())
        contactsSeen += s.stats.contacts
        if step mod 20 == 0:
          maxDE = max(maxDE, abs(s.hertzEnergy() - e0) / e0)
      let dP = length(s.granularMomentum() - p0) / scale
      let dL = length(s.granularAngularMomentum() - l0) / (scale * T(0.05))
      let dEend = abs(s.hertzEnergy() - e0) / e0
      echo &"  [S64-4 {lbl}] contacts {contactsSeen}, |dP|/sum m|v| {dP:.3e}, |dL| rel {dL:.3e}, max |dE|/E {maxDE:.3e}, end {dEend:.3e}"
      check contactsSeen > 100
      check dP <= (when isF32: T(1e-5) else: T(1e-12))
      check dL <= (when isF32: T(1e-4) else: T(1e-10))
      check maxDE <= T(1e-2)

    test "S64-5: rolling resistance stops a rolling sphere at the analytic distance":
      var cfg = cfgFor[T](20, T(1))
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      var s = initGranularSystem[T](cfg)
      let muR = T(0.1)
      let mat = s.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(0.5), T(0.8), muR))
      let r = T(0.005)
      let v0 = T(0.3)
      let m = T(2500) * T(4) / T(3) * T(PI) * r * r * r
      let kh = hertzStiffness(effectiveModulus(T(1e7), T(0.3), T(0), T(0)), r)
      let d0 = pow(m * T(9.81) / kh, T(2) / T(3))
      discard s.addGrain(vec3(T(0), r - d0, T(0)), r, mat, vel = vec3(v0, T(0), T(0)), omega = vec3(T(0), T(0), -v0 / r))
      discard s.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
      let h = s.granularTimestep()
      var t = T(0)
      var xStop = T(-1)
      var tStop = T(0)
      while t < T(0.8):
        s.rawStep(h, cfg.gravity)
        t += h
        if xStop < T(0) and s.vel[0].x <= T(0):
          xStop = s.pos[0].x; tStop = t
      let sPred = T(0.7) * v0 * v0 / (muR * T(9.81))
      let tPred = v0 / (muR * T(9.81) / T(1.4))
      let xA = s.pos[0].x
      for _ in 0 ..< int(T(0.2) / h):
        s.rawStep(h, cfg.gravity)
      let creep = abs(s.pos[0].x - xA)
      let errS = abs(xStop - sPred) / sPred
      echo &"  [S64-5 {lbl}] stop distance {xStop:.5f} m (pred {sPred:.5f}, rel err {errS:.3e}), stop time {tStop:.4f} s (pred {tPred:.4f}), creep over 0.2 s {creep:.3e} m"
      check errS <= T(0.03)
      check creep <= T(1e-3) * r
      check abs(s.vel[0].x) <= T(1e-3) * v0

    test "S64-6a: silo filling follows Janssen saturation":
      var cfg = cfgFor[T](20, T(1))
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      var s = initGranularSystem[T](cfg)
      let mat = s.addGranularMaterial(initGranularMaterial(T(1e6), T(0.3), T(2500), T(0.2), T(0.5)))
      let w = T(0.033)
      discard s.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
      discard s.addGranularPlane(zeroVec3[T](), vec3(T(1), T(0), T(0)))
      discard s.addGranularPlane(vec3(w, T(0), T(0)), vec3(T(-1), T(0), T(0)))
      discard s.addGranularPlane(zeroVec3[T](), vec3(T(0), T(0), T(1)))
      discard s.addGranularPlane(vec3(T(0), T(0), w), vec3(T(0), T(0), T(-1)))
      var rng = initRand(6401)
      let eFloor = effectiveModulus(T(1e6), T(0.3), T(0), T(0))
      var weights, loads: seq[float]
      for layer in 0 ..< 14:
        var top = T(0)
        for i in 0 ..< s.pos.len: top = max(top, s.pos[i].y + s.radius[i])
        for i in 0 ..< 3:
          for k in 0 ..< 3:
            let rr = T(0.0045 + 0.001 * rng.rand(1.0))
            let jitter = T(0.0005 * (rng.rand(2.0) - 1.0))
            discard s.addGrain(vec3(T(0.0055) + T(i) * T(0.011) + jitter, top + T(0.006), T(0.0055) + T(k) * T(0.011) - jitter), rr, mat)
        let h = s.granularTimestep()
        for _ in 0 ..< int(T(0.09) / h):
          s.rawStep(h, cfg.gravity)
        var load = T(0)
        var wt = T(0)
        for i in 0 ..< s.pos.len:
          wt += s.mass[i] * T(9.81)
          let d = s.radius[i] - s.pos[i].y
          if d > T(0): load += hertzStiffness(eFloor, s.radius[i]) * pow(d, T(1.5))
        weights.add(float(wt)); loads.add(float(load))
      # fit F = Finf (1 - exp(-W / Wc)); Finf by least squares for each Wc
      var best = (sse: Inf, wc: 0.0, finf: 0.0)
      var wc = weights[0] * 0.05
      while wc < weights[^1] * 50:
        var num, den: float
        for i in 0 ..< weights.len:
          let g = 1.0 - exp(-weights[i] / wc)
          num += g * loads[i]; den += g * g
        let finf = num / den
        var sse = 0.0
        for i in 0 ..< weights.len:
          let rsd = loads[i] - finf * (1.0 - exp(-weights[i] / wc))
          sse += rsd * rsd
        if sse < best.sse: best = (sse, wc, finf)
        wc *= 1.01
      var mean = 0.0
      for l in loads: mean += l
      mean /= loads.len.float
      var sst = 0.0
      for l in loads: sst += (l - mean) * (l - mean)
      let r2 = 1.0 - best.sse / sst
      let ratio = loads[^1] / weights[^1]
      var maxOv = T(0)
      for i in 0 ..< s.pos.len: maxOv = max(maxOv, (s.radius[i] - s.pos[i].y) / s.radius[i])
      echo &"  [S64-6a {lbl}] {s.pos.len} grains: base load / weight at max fill {ratio:.3f}, Janssen fit R^2 {r2:.4f}, Finf {best.finf:.4f} N, Wc {best.wc:.4f} N"
      check r2 >= 0.98
      check ratio <= 0.8

    test "S64-6b: rolling friction steepens a collapsed column":
      proc collapse(muR: T): tuple[height, runout: T] =
        var cfg = cfgFor[T](20, T(1))
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        var s = initGranularSystem[T](cfg)
        let mat = s.addGranularMaterial(initGranularMaterial(T(1e6), T(0.3), T(2500), T(0.3), T(0.5), muR))
        discard s.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
        var rng = initRand(6402)
        for k in 0 ..< 12:
          for i in 0 ..< 2:
            for j in 0 ..< 2:
              let rr = T(0.0045 + 0.001 * rng.rand(1.0))
              discard s.addGrain(vec3(T(i) * T(0.0105), T(0.006) + T(k) * T(0.0105), T(j) * T(0.0105)), rr, mat)
        let h = s.granularTimestep()
        for _ in 0 ..< int(T(0.6) / h):
          s.rawStep(h, cfg.gravity)
        for i in 0 ..< s.pos.len:
          result.height = max(result.height, s.pos[i].y + s.radius[i])
          let c = vec3(s.pos[i].x - T(0.00525), T(0), s.pos[i].z - T(0.00525))
          result.runout = max(result.runout, length(c))
      let a = collapse(T(0))
      let b = collapse(T(0.3))
      echo &"  [S64-6b {lbl}] mu_r=0: height {a.height:.4f} m runout {a.runout:.4f} m; mu_r=0.3: height {b.height:.4f} m runout {b.runout:.4f} m"
      check b.height > a.height
      check b.runout < a.runout

    test "S64-7: adversarial sweep":
      let r = T(0.005)
      var maxOv = T(0)
      # (a) 30 m/s onto a plane, real glass stiffness
      block:
        var s = initGranularSystem[T](cfgFor[T](20, T(30)))
        let mat = s.addGranularMaterial(initGranularMaterial(T(63e9), T(0.23), T(2500), T(0.9), T(0.3)))
        discard s.addGrain(vec3(T(0), r + T(1e-4), T(0)), r, mat, vel = vec3(T(5), T(-30), T(0)))
        discard s.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
        let h = s.granularTimestep()
        for _ in 0 ..< 200:
          s.rawStep(h, zeroVec3[T]())
          maxOv = max(maxOv, s.stats.maxOverlapRatio)
        check s.vel[0].y > T(0)
        check s.pos[0].y > r
      # (b) head-on 30 m/s each, grains separate (no pass-through)
      block:
        var s = initGranularSystem[T](cfgFor[T](20, T(60)))
        let mat = s.addGranularMaterial(initGranularMaterial(T(63e9), T(0.23), T(2500), T(0.5), T(0.3)))
        discard s.addGrain(vec3(-r - T(1e-4), T(0), T(0)), r, mat, vel = vec3(T(30), T(0), T(0)))
        discard s.addGrain(vec3(r + T(1e-4), T(0), T(0)), r, mat, vel = vec3(T(-30), T(0), T(0)))
        let h = s.granularTimestep()
        for _ in 0 ..< 200:
          s.rawStep(h, zeroVec3[T]())
          maxOv = max(maxOv, s.stats.maxOverlapRatio)
        check s.pos[0].x < s.pos[1].x
        check s.vel[0].x < T(0) and s.vel[1].x > T(0)
      # (c) 1:4 radius ratio cloud with fast random velocities in a box
      block:
        var s = initGranularSystem[T](cfgFor[T](20, T(10)))
        let mat = s.addGranularMaterial(initGranularMaterial(T(63e9), T(0.23), T(2500), T(0.6), T(0.4), T(0.05)))
        let mat2 = s.addGranularMaterial(initGranularMaterial(T(2e10), T(0.4), T(1200), T(0.9), T(0.2)))
        var rng = initRand(6407)
        for i in 0 ..< 4:
          for j in 0 ..< 4:
            for k in 0 ..< 4:
              let big = (i + j + k) mod 3 == 0
              let rr = if big: T(0.008) else: T(0.002)
              let v = vec3(T(rng.rand(20.0) - 10.0), T(rng.rand(20.0) - 10.0), T(rng.rand(20.0) - 10.0))
              discard s.addGrain(vec3(T(i), T(j), T(k)) * T(0.017) + vec3(T(0.009), T(0.009), T(0.009)), rr, (if big: mat else: mat2), vel = v)
        let L = T(0.07)
        discard s.addGranularPlane(zeroVec3[T](), vec3(T(1), T(0), T(0)))
        discard s.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
        discard s.addGranularPlane(zeroVec3[T](), vec3(T(0), T(0), T(1)))
        discard s.addGranularPlane(vec3(L, L, L), vec3(T(-1), T(0), T(0)))
        discard s.addGranularPlane(vec3(L, L, L), vec3(T(0), T(-1), T(0)))
        discard s.addGranularPlane(vec3(L, L, L), vec3(T(0), T(0), T(-1)))
        let h = s.granularTimestep()
        var finite = true
        var escaped = 0
        for _ in 0 ..< 1500:
          s.rawStep(h, zeroVec3[T]())
          maxOv = max(maxOv, s.stats.maxOverlapRatio)
        for i in 0 ..< s.pos.len:
          for c in [s.pos[i].x, s.pos[i].y, s.pos[i].z, s.vel[i].x, s.omega[i].y]:
            if classify(float(c)) in {fcNan, fcInf, fcNegInf}: finite = false
          if s.pos[i].x < T(0) or s.pos[i].x > L or s.pos[i].y < T(0) or s.pos[i].y > L or s.pos[i].z < T(0) or s.pos[i].z > L: inc escaped
        check finite
        check escaped == 0
      echo &"  [S64-7 {lbl}] max overlap / radius across the sweep {maxOv:.4f}"
      check maxOv <= T(0.05)
      # (d) invalid input
      var s = initGranularSystem[T]()
      let m = s.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(0.5), T(0.3)))
      expect ValueError: discard s.addGrain(zeroVec3[T](), T(0), m)
      expect ValueError: discard s.addGrain(zeroVec3[T](), T(-1), m)
      expect ValueError: discard s.addGrain(vec3(T(NaN), T(0), T(0)), r, m)
      expect ValueError: discard s.addGrain(zeroVec3[T](), r, 7'i32)
      expect ValueError: discard s.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(0), T(0.3)))
      expect ValueError: discard s.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(1.5), T(0.3)))
      expect ValueError: discard s.addGranularMaterial(initGranularMaterial(T(1e7), T(0.5), T(2500), T(0.5), T(0.3)))
      expect ValueError: discard s.addGranularPlane(zeroVec3[T](), zeroVec3[T]())

    test "S64-8: world step(): parity, two-way momentum, snapshot round-trip, supported box":
      proc bedWorld(): PhysicsWorld[T] =
        var wc = defaultSolverConfig[T]()
        wc.gravity = vec3(T(0), T(-9.81), T(0))
        wc.substeps = 2
        result = initWorld[T](wc)
        discard result.createStaticBox(vec3(T(0.2), T(0.05), T(0.2)), vec3(T(0), T(-0.05), T(0)))
        discard result.createBoxBody(vec3(T(0.012), T(0.012), T(0.012)), vec3(T(0.0105), T(0.0452), T(0.0105)), mass = T(0.02))
        discard result.createSphereBody(T(0.01), vec3(T(1.0), T(0.01), T(0)), mass = T(0.05))
        var g = initGranularSystem[T](cfgFor[T](20, T(1)))
        let mat = g.addGranularMaterial(initGranularMaterial(T(1e6), T(0.3), T(2500), T(0.3), T(0.5)))
        for i in 0 ..< 3:
          for j in 0 ..< 3:
            for k in 0 ..< 2:
              discard g.addGrain(vec3(T(i) * T(0.0105), T(0.005) + T(k) * T(0.0102), T(j) * T(0.0105)), T(0.005), mat)
        discard result.addGranularSystem(g)
      proc run(par: bool): (uint64, PhysicsWorld[T]) =
        var w = bedWorld()
        var pool: ForkJoinPool
        if par: pool = initForkJoinPool(4)
        defer:
          if par: pool.shutdown()
        for _ in 0 ..< 150:
          if par: w.stepParallel(T(1e-3), pool) else: w.step(T(1e-3))
        (worldStateHash(w), w)
      let (hs, ws) = run(false)
      let (hp, _) = run(true)
      check hs == hp
      let boxY = ws.arena.sims[1].pos.y
      let boxV = length(ws.arena.states[1].linVel)
      echo &"  [S64-8 {lbl}] serial hash {hs:#x} parallel(T4) {hp:#x}; box on bed y={boxY:.4f} m |v|={boxV:.3e} m/s"
      check boxY > T(0.015) + T(0.012)   # box rests on the bed (more than 1.5 grain layers above the floor)
      check boxV < T(0.05)
      # Slice 65 (snapshot wave 4) added the GRAN chunk: the granular world now saves and round-trips bit-exactly
      let snap = saveWorldBytes(ws)
      check snap.error == seOk
      let ldw = loadWorldBytes[T](snap.data)
      check ldw.error == seOk
      check ldw.world.worldStateHash() == worldStateHash(ws)
      # two-way momentum balance in zero gravity
      var wc = defaultSolverConfig[T]()
      wc.gravity = zeroVec3[T]()
      var w = initWorld[T](wc)
      discard w.createSphereBody(T(0.02), zeroVec3[T](), mass = T(0.05))
      var g = initGranularSystem[T](cfgFor[T](20, T(2)))
      let mat = g.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(0.6), T(0.4)))
      let dirs = [vec3(T(1), T(0), T(0)), vec3(T(-1), T(0.2), T(0)), vec3(T(0), T(1), T(0.3)), vec3(T(0.3), T(-1), T(0)),
                  vec3(T(0), T(0), T(1)), vec3(T(0.5), T(0.5), T(-1))]
      for d in dirs:
        let n = normalize(d)
        discard g.addGrain(n * T(0.04), T(0.005), mat, vel = n * T(-2) + vec3(T(0.3), T(0), T(0)))
      let gh = w.addGranularSystem(g)
      proc totalP(w: PhysicsWorld[T]): Vec3[T] =
        w.granular(gh).granularMomentum() + w.arena.states[0].linVel * (T(1) / w.arena.sims[0].invMass)
      var scale = T(0)
      for i in 0 ..< w.granular(gh).pos.len: scale += w.granular(gh).mass[i] * T(2)
      let p0 = totalP(w)
      var touched = false
      for _ in 0 ..< 60:
        w.step(T(1e-3))
        if length(w.arena.states[0].linVel) > T(0): touched = true
      let dP = length(totalP(w) - p0) / scale
      echo &"  [S64-8 {lbl}] two-way momentum |dP|/scale {dP:.3e}, body speed {length(w.arena.states[0].linVel):.4e} m/s"
      check touched
      check dP <= (when isF32: T(1e-5) else: T(1e-9))

    test "S64-9: Verlet neighbor list never misses a brute-force contact":
      var s = initGranularSystem[T](cfgFor[T](20, T(2)))
      let mat = s.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(0.9), T(0.3)))
      var rng = initRand(6409)
      let L = T(0.06)
      for i in 0 ..< 80:
        let p = vec3(T(0.006) + T(rng.rand(0.048)), T(0.006) + T(rng.rand(0.048)), T(0.006) + T(rng.rand(0.048)))
        let v = vec3(T(rng.rand(4.0) - 2.0), T(rng.rand(4.0) - 2.0), T(rng.rand(4.0) - 2.0))
        discard s.addGrain(p, T(0.0035 + 0.002 * rng.rand(1.0)), mat, vel = v)
      for (p, n) in [(zeroVec3[T](), vec3(T(1), T(0), T(0))), (zeroVec3[T](), vec3(T(0), T(1), T(0))),
                     (zeroVec3[T](), vec3(T(0), T(0), T(1))), (vec3(L, L, L), vec3(T(-1), T(0), T(0))),
                     (vec3(L, L, L), vec3(T(0), T(-1), T(0))), (vec3(L, L, L), vec3(T(0), T(0), T(-1)))]:
        discard s.addGranularPlane(p, n)
      let h = s.granularTimestep()
      var mism = 0
      var missing = 0
      var total = 0
      for step in 0 ..< 1500:
        var brute = 0
        var miss = 0
        for a in 0 ..< s.pos.len:
          for b in a + 1 ..< s.pos.len:
            if length(s.pos[b] - s.pos[a]) < s.radius[a] + s.radius[b]:
              inc brute
              if s.pairs.len > 0 and not s.pairs.hasPair(int32(a), int32(b)) and step > 0: inc miss
        s.rawStep(h, zeroVec3[T]())
        if s.stats.contacts != brute: inc mism
        missing += miss
        total += brute
      let rb = s.stats.neighborRebuilds
      echo &"  [S64-9 {lbl}] {total} brute-force contacts over 1500 steps, count mismatches {mism}, missing from list {missing}, rebuilds {rb}"
      check total > 100
      check mism == 0
      check missing == 0
      check rb > 1 and rb < 1500

granularSuite(float64, "f64")
granularSuite(float32, "f32")
