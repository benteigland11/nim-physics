## Build Slice 81 — restitution anchors + CCD rounded-shell approach bound (vault/325-slice81-spec-freeze.md).
## Every dynamic case advances through PhysicsWorld.step / stepParallel.
import std/[math, strformat, strutils]
import nim_physics
import nim_physics/dynamics/solver_simd
from cg/universal_rotational_ccd3d_nim/src/rotational_ccd3d_lib as cg81 import nil
import ../examples/ccd_bullets_spinning_walls

var failures81: seq[string]

proc gate81(ok: bool; msg: string) =
  if not ok:
    failures81.add(msg)
    echo "FAIL: ", msg

proc finish81() =
  if failures81.len > 0:
    echo failures81.len, " failed checks"
    quit(1)
  echo "ALL SLICE 81 CHECKS PASSED"

func finite81(x: float): bool = x == x and abs(x) != Inf

type Bullets81 = object
  ccd: bool
  nb: int
  speed, rest, wallHalf, fric: float
  substeps: int
  order: SolveOrder

func base81(): Bullets81 =
  Bullets81(ccd: false, nb: 16, speed: 10, rest: 0.9, wallHalf: 0.02, fric: 0.1, substeps: 4, order: soCanonical)

proc build81[T: SomeFloat](o: Bullets81): PhysicsWorld[T] =
  ## The ccd_small_bullets bench scene, parametrized (Notes 323-324).
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = int32(o.substeps)
  cfg.solveOrder = o.order
  result = initWorld[T](cfg = cfg, initialBodyCap = 32)
  result.reserveScratch(32, 128, 256)
  discard result.createStaticBox(vec3(T(10), T(0.5), T(10)), vec3(T(0), T(-0.5), T(0)))
  for sx in [1.0, -1.0]:
    var wd = defaultBodyDef[T](boxShape(vec3(T(o.wallHalf), T(3.0), T(6.0))), btStatic,
      pos = vec3(T(sx * (1.98 + o.wallHalf)), T(3.0), T(0)))
    wd.restitution = T(o.rest)
    discard result.createBody(wd)
  for k in 0 ..< o.nb:
    let z = T(k mod 4) * T(0.6) - T(0.9)
    let y = T(0.6) + T(k div 4) * T(0.5)
    let dir = if (k and 1) == 0: T(1) else: T(-1)
    var bd = defaultBodyDef[T](sphereShape(T(0.05)), btDynamic, pos = vec3(T(0), y, z), mass = T(0.05))
    bd.linVel = vec3(dir * T(o.speed), T(0.5), T(0))
    bd.restitution = T(o.rest)
    bd.friction = T(o.fric)
    bd.ccdEnabled = o.ccd
    discard result.createBody(bd)

proc mechE81[T: SomeFloat](w: PhysicsWorld[T]): float =
  ## KE (translational + rotational, isotropic sphere inertia) + gravitational PE of dynamic bodies.
  for i in 0 ..< w.arena.sims.len:
    if w.arena.sims[i].kind != btDynamic: continue
    let st = w.arena.states[i]
    let m = 1.0 / float(st.invMass)
    let iI = 1.0 / float(w.arena.sims[i].invInertiaBody.x)
    result += 0.5 * m * float(dot(st.linVel, st.linVel)) + 0.5 * iI * float(dot(st.angVel, st.angVel)) +
      m * 9.81 * float(w.arena.sims[i].pos.y)

proc energyRun81[T: SomeFloat](o: Bullets81; steps = 600; pump = 1.0): tuple[ok: bool; ratio: float; failStep: int] =
  ## Max over steps of E/E0. `pump` > 1 scales every velocity each step (planted control only).
  var w = build81[T](o)
  let e0 = mechE81(w)
  var emax = e0
  result = (true, 1.0, -1)
  for s in 0 ..< steps:
    try:
      w.step(T(1.0 / 60.0))
    except CatchableError:
      return (false, Inf, s)
    if pump != 1.0:
      for i in 0 ..< w.arena.states.len:
        if w.arena.sims[i].kind == btDynamic:
          w.arena.states[i].linVel = w.arena.states[i].linVel * T(pump)
    let e = mechE81(w)
    if not finite81(e): return (false, Inf, s)
    for i in 0 ..< w.arena.sims.len:
      let p = w.arena.sims[i].pos
      if not (finite81(float(p.x)) and finite81(float(p.y)) and finite81(float(p.z))):
        return (false, Inf, s)
    emax = max(emax, e)
  result = (true, emax / e0, -1)

# --- S81-1 energy-creation sweep ----------------------------------------------------------------------------
proc gateEnergy81*[T: SomeFloat]() =
  var cases: seq[(string, Bullets81)]
  for e in [0.0, 0.3, 0.6, 0.9]:
    for nb in [5, 8, 12, 16]:
      for sp in [10.0, 30.0, 60.0]:
        for ccd in [false, true]:
          var o = base81(); o.rest = e; o.nb = nb; o.speed = sp; o.ccd = ccd
          cases.add((&"e={e} nb={nb} v={sp} ccd={ccd}", o))
  for wh in [0.02, 0.1, 0.5]:
    var o = base81(); o.wallHalf = wh; cases.add((&"wallHalf={wh}", o))
  for mu in [0.0, 0.1, 0.5]:
    var o = base81(); o.fric = mu; cases.add((&"fric={mu}", o))
  for ss in [1, 4, 8, 16]:
    var o = base81(); o.substeps = ss; cases.add((&"substeps={ss}", o))
  for ccd in [false, true]:
    var o = base81(); o.order = soColoredSimd; o.ccd = ccd; cases.add((&"coloredSimd ccd={ccd}", o))
  block:
    var o = base81(); o.nb = 6; cases.add(("nb=6", o))
  var worst = 1.0
  var worstName = ""
  var bad = 0
  for (name, o) in cases:
    let r = energyRun81[T](o)
    if not r.ok or r.ratio > 1.0 + 1e-3:
      inc bad
      gate81(false, &"S81-1 {$T} {name}: ok={r.ok} failStep={r.failStep} Emax/E0={r.ratio}")
    if r.ratio > worst:
      worst = r.ratio; worstName = name
  echo &"S81-1 T={$T} cases={cases.len} bad={bad} worst Emax/E0={worst:.6f} ({worstName})"
  # Planted control: a 1 % velocity pump per step must be caught by the same gate.
  let pc = energyRun81[T](base81(), steps = 120, pump = 1.01)
  echo &"S81-1 T={$T} planted 1%/step pump: Emax/E0={pc.ratio:.4f}"
  gate81(pc.ratio > 1.0 + 1e-3, &"S81-1 {$T} planted control not detected ({pc.ratio})")

# --- S81-2 single wall impact: friction-limited spin change -------------------------------------------------
proc gateSpin81*[T: SomeFloat]() =
  for mu in [0.1, 0.0, 0.5]:
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.gravity = vec3(T(0), T(0), T(0))
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
    var wd = defaultBodyDef[T](boxShape(vec3(T(0.02), T(3.0), T(6.0))), btStatic, pos = vec3(T(-2.0), T(1.0), T(0)))
    wd.restitution = T(0.9); wd.friction = T(mu)
    discard w.createBody(wd)
    let r = 0.05
    var bd = defaultBodyDef[T](sphereShape(T(r)), btDynamic, pos = vec3(T(-1.6), T(1.0), T(0)), mass = T(0.05))
    bd.linVel = vec3(T(-8.85), T(-5.42), T(0))
    bd.angVel = vec3(T(0), T(0), T(111.6))
    bd.restitution = T(0.9); bd.friction = T(mu)
    let h = w.createBody(bd)
    discard h
    let i = w.arena.sims.len - 1
    let v0 = w.arena.states[i].linVel
    let om0 = w.arena.states[i].angVel
    for _ in 0 ..< 12: w.step(T(1.0 / 60.0))
    let v1 = w.arena.states[i].linVel
    let om1 = w.arena.states[i].angVel
    let m = 0.05
    let iI = 0.4 * m * r * r
    let jn = m * abs(float(v1.x - v0.x))
    let dOm = float(length(om1 - om0))
    let bound = r * (if mu == 0.0: 0.0 else: sqrt(mu * mu)) * jn / iI
    let tol = if mu == 0.0: (when T is float64: 1e-9 else: 1e-4) * float(length(om0)) else: 0.05 * bound + 1e-6
    echo &"S81-2 T={$T} mu={mu}: vx {float(v0.x):.3f} -> {float(v1.x):.3f}, Jn={jn:.5f}, |dOmega|={dOm:.4f}, bound={bound:.4f}"
    gate81(v1.x > 0, &"S81-2 {$T} mu={mu}: sphere did not rebound (vx={float(v1.x)})")
    gate81(dOm <= bound + tol, &"S81-2 {$T} mu={mu}: |dOmega| {dOm} exceeds Coulomb bound {bound}")


func sameVec81[T: SomeFloat](a, b: Vec3[T]): bool =
  when T is float32:
    cast[uint32](a.x) == cast[uint32](b.x) and cast[uint32](a.y) == cast[uint32](b.y) and cast[uint32](a.z) == cast[uint32](b.z)
  else:
    cast[uint64](a.x) == cast[uint64](b.x) and cast[uint64](a.y) == cast[uint64](b.y) and cast[uint64](a.z) == cast[uint64](b.z)

proc buildSlider81[T: SomeFloat](gap, spin: float; axis: int): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  result = initWorld[T](cfg = cfg, initialBodyCap = 8)
  var wd = defaultBodyDef[T](boxShape(vec3(T(0.02), T(3.0), T(6.0))), btStatic, pos = vec3(T(2.0), T(3.0), T(0)))
  wd.restitution = T(0.9)
  discard result.createBody(wd)
  var bd = defaultBodyDef[T](sphereShape(T(0.05)), btDynamic,
    pos = vec3(T(1.98 - 0.05 - gap), T(2.0), T(0.05)), mass = T(0.05))
  var om = vec3(T(0), T(0), T(0))
  if axis == 0: om.x = T(spin) elif axis == 1: om.y = T(spin) else: om.z = T(spin)
  bd.angVel = om
  bd.linVel = vec3(T(-0.0117), T(0), T(-1.546))
  bd.restitution = T(0.9); bd.friction = T(0.1); bd.ccdEnabled = true
  discard result.createBody(bd)

proc noImpulseZeroToi81[T: SomeFloat](w: PhysicsWorld[T]; i: int; before: BodyState[T]; dt: T): bool =
  ## CCD stall detector: clamped at toi = 0 with no discrete contact impulse and
  ## no velocity change beyond gravity (which would indicate a CCD impact impulse).
  if w.scratch.ccdBodyToi.len <= i or w.scratch.ccdBodyClamped[i] == 0'u8 or w.scratch.ccdBodyToi[i] > T(0):
    return false
  for c in w.scratch.contacts:
    if int(c.bodyA) == i or int(c.bodyB) == i:
      for pi in 0 ..< c.count:
        if c.points[pi].totalNormalImpulse > T(0): return false
  let expected = before.linVel + w.cfg.gravity * dt
  let v = w.arena.states[i].linVel
  let dv = float(length(v - expected))
  let dw = float(length(w.arena.states[i].angVel - before.angVel))
  let tol = when T is float32: 1e-4 else: 1e-9
  dv <= tol and dw <= tol * max(1.0, float(length(before.angVel)))

# --- S81-3 CCD stall: a spinning sphere touching a wall keeps moving ------------------------------------------
proc gateStall81*[T: SomeFloat]() =
  var stalls = 0
  var worstFrac = Inf
  for gap in [1e-5, 1e-4, 1e-3]:
    for spin in [5.0, 30.0, 200.0]:
      for axis in 0 .. 2:
        var w = buildSlider81[T](gap, spin, axis)
        let i = w.arena.sims.len - 1
        var zeroRun = 0
        for s in 0 ..< 40:
          let p0 = w.arena.sims[i].pos
          let before = w.arena.states[i]
          w.step(T(1.0 / 60.0))
          let p1 = w.arena.sims[i].pos
          let v = w.arena.states[i].linVel
          if noImpulseZeroToi81(w, i, before, T(1.0 / 60.0)):
            inc zeroRun
          else:
            zeroRun = 0
          if zeroRun >= 2:
            inc stalls
            gate81(false, &"S81-3 {$T} gap={gap} spin={spin} axis={axis}: toi=0 without impulse on consecutive steps (step {s})")
            break
          let vt = vec3(T(0), before.linVel.y, before.linVel.z)
          let vt1 = vec3(T(0), v.y, v.z)
          let expect = min(float(length(vt)), float(length(vt1))) / 60.0
          let moved = float(length(vec3(T(0), p1.y - p0.y, p1.z - p0.z)))
          if expect > 0.0:
            worstFrac = min(worstFrac, moved / expect)
            if not finite81(moved) or moved < 0.5 * expect:
              inc stalls
              gate81(false, &"S81-3 {$T} gap={gap} spin={spin} axis={axis}: moved {moved} < 0.5*|v_t|dt {expect} at step {s}")
              break
  echo &"S81-3 T={$T} 27 cases, stalls={stalls}, min moved/(|v|dt)={worstFrac:.4f}"
  # Planted control: the 1.2.0 full-radius bound flags the stalled configuration of Note 324 as approaching,
  # the 1.3.0 core bound does not.
  let s = sphereShape(T(0.05))
  let n = vec3(T(-0.9999856), T(-0.00033480264), T(-0.005356842))
  let disp = vec3(T(-0.00019577204), T(0.0044253985), T(-0.025767004))
  let dTheta = vec3(T(0.2), T(0.5), T(-0.4))
  let u = normalize(dTheta)
  let lin = float(dot(zeroVec3[T]() - disp, n))
  let fullB = lin + float(computeAxisRadius(s, identityTransform[T](), identityQuat[T](), u)) * float(length(cross(dTheta, n)))
  let coreB = lin + float(coreAxisRadius(s, identityTransform[T](), identityQuat[T](), u)) * float(length(cross(dTheta, n)))
  echo &"S81-3 T={$T} planted: linear approach {lin:.3e}, full-radius bound {fullB:.3e} (>0 = stall), core bound {coreB:.3e}"
  gate81(fullB > 0 and coreB <= 0, &"S81-3 {$T} planted control: full={fullB} core={coreB}")

  # Drive the same detector with a legacy decision: at each real step, evaluate the
  # 1.2.0 full-radius bound and, if it would clamp at time zero, restore the start pose.
  block legacy:
    var w = buildSlider81[T](5e-5, 30.0, 2)
    let i = 1
    let dt = T(1.0 / 60.0)
    var run = 0
    var legacyStall = false
    for _ in 0 ..< 10:
      let sim0 = w.arena.sims[i]
      let st0 = w.arena.states[i]
      w.step(dt)
      let disp = w.arena.sims[i].pos - sim0.pos
      # Exact separating plane of this axis-aligned wall (stable in both precisions).
      let wallN = vec3(T(-1), T(0), T(0))
      let separation = T(1.98) - sim0.pos.x - sim0.shape.radius
      let dr = w.arena.states[i].deltaRotVec
      let wl = length(dr)
      var approach = -dot(disp, wallN)
      if wl > eps[T]():
        approach += computeAxisRadius(sim0.shape, identityTransform[T](), sim0.rot, dr / wl) *
                    length(cross(dr, wallN))
      let legacyClamp = separation > T(0) and separation <= T(1e-4) and approach > T(0)
      if legacyClamp:
        w.arena.sims[i].pos = sim0.pos
        w.arena.sims[i].rot = sim0.rot
        w.arena.states[i].deltaPos = zeroVec3[T]()
        w.arena.states[i].deltaRotVec = zeroVec3[T]()
        w.scratch.ccdBodyToi[i] = T(0)
        w.scratch.ccdBodyClamped[i] = 1'u8
      if noImpulseZeroToi81(w, i, st0, dt): inc run else: run = 0
      if run >= 2: legacyStall = true
    echo &"S81-3 T={$T} planted legacy detector control: stall detected={legacyStall}"
    gate81(legacyStall, &"S81-3 {$T} legacy full-radius control did not reproduce a stall")

# --- S81-5 rounded shapes spinning into a thin wall: no tunnelling -------------------------------------------
proc gateTunnel81*[T: SomeFloat]() =
  var tunnelled = 0
  var cases = 0
  let hullV = [vec3(T(0.06), T(0), T(0)), vec3(T(-0.06), T(0), T(0)), vec3(T(0), T(0.06), T(0)),
               vec3(T(0), T(-0.06), T(0)), vec3(T(0), T(0), T(0.06)), vec3(T(0), T(0), T(-0.06))]
  for kind in 0 .. 1:
    for speed in [20.0, 60.0]:
      for spin in [0.0, 50.0, 300.0]:
        inc cases
        var cfg = defaultSolverConfig[T]()
        cfg.enableSleeping = false
        cfg.gravity = vec3(T(0), T(0), T(0))
        cfg.substeps = 4
        var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
        discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.005), T(2.0), T(2.0))), btStatic, pos = vec3(T(1.0), T(0), T(0))))
        let sh = if kind == 0: capsuleShape(T(0.08), T(0.03)) else: convexHullShape(hullV, T(0.02))
        var bd = defaultBodyDef[T](sh, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(0.2))
        bd.linVel = vec3(T(speed), T(0), T(0))
        bd.angVel = vec3(T(spin * 0.3), T(spin), T(spin * 0.7))
        bd.ccdEnabled = true
        discard w.createBody(bd)
        let i = w.arena.sims.len - 1
        for _ in 0 ..< 30: w.step(T(1.0 / 60.0))
        let x = float(w.arena.sims[i].pos.x)
        if not finite81(x) or x > 1.0:
          inc tunnelled
          gate81(false, &"S81-5 {$T} kind={kind} v={speed} spin={spin}: tunnelled to x={x}")
  echo &"S81-5 T={$T} {cases} rounded-shape cases, tunnelled={tunnelled}"

# --- S81-7 determinism ----------------------------------------------------------------------------------------
proc gateDeterminism81*[T: SomeFloat]() =
  for order in [soCanonical, soColoredSimd]:
    for ccd in [false, true]:
      var o = base81(); o.order = order; o.ccd = ccd
      var ws = build81[T](o)
      var hs = 14695981039346656037'u64
      for _ in 0 ..< 120:
        ws.step(T(1.0 / 60.0))
        hs = (hs xor worldStateHash(ws)) * 1099511628211'u64
      var line = &"S81-7 T={$T} order={order} ccd={ccd} serial={hs.toHex}"
      for tc in [1, 4, 8]:
        var wp = build81[T](o)
        var pool = initForkJoinPool(tc)
        var hp = 14695981039346656037'u64
        for _ in 0 ..< 120:
          wp.stepParallel(T(1.0 / 60.0), pool)
          hp = (hp xor worldStateHash(wp)) * 1099511628211'u64
        pool.shutdown()
        line.add &" T{tc}={hp.toHex}"
        gate81(hp == hs, &"S81-7 {$T} order={order} ccd={ccd} workers={tc}: parallel hash differs")
      echo line


# --- S81-1 planted control: old midpoint restitution arms --------------------------------------------------
proc oldMidpointRestitution81[T: SomeFloat](arena: var BodyArena[T]; c: var SolverContact[T]) =
  ## Test-local reimplementation of the pre-Slice-81 restitution pass.
  let ia = int(c.bodyA)
  let ib = int(c.bodyB)
  for pi in 0 ..< c.count:
    let bias = c.points[pi].restitutionBias
    if bias > T(0) and c.points[pi].totalNormalImpulse > T(0):
      let pAcur = arena.sims[ia].pos + arena.states[ia].deltaPos
      let pBcur = arena.sims[ib].pos + arena.states[ib].deltaPos
      let midCur = (pAcur + c.points[pi].rA + pBcur + c.points[pi].rB) * T(0.5)
      let rA = midCur - pAcur
      let rB = midCur - pBcur
      let n = c.normal
      let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
      let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
      let vn = dot(vB - vA, n)
      let dLambda = -c.points[pi].normalMass * (vn - bias)
      if dLambda > T(0):
        c.points[pi].totalNormalImpulse += dLambda
        let pN = n * dLambda
        if arena.sims[ia].kind == btDynamic:
          arena.states[ia].linVel = arena.states[ia].linVel - pN * arena.states[ia].invMass
          arena.states[ia].angVel = arena.states[ia].angVel - (arena.sims[ia].invInertiaWorld * cross(rA, pN))
        if arena.sims[ib].kind == btDynamic:
          arena.states[ib].linVel = arena.states[ib].linVel + pN * arena.states[ib].invMass
          arena.states[ib].angVel = arena.states[ib].angVel + (arena.sims[ib].invInertiaWorld * cross(rB, pN))
      c.points[pi].restitutionBias = T(0)

proc gateRestitutionControls81*[T: SomeFloat]() =
  var w = build81[T](base81())
  let dt = T(1.0 / 60.0)
  var checked = 0
  var oldBad = 0
  var fixedBad = 0
  var simdMismatch = 0
  var oldWorst = 1.0
  var fixedWorst = 1.0
  for s in 0 ..< 120:
    var startPos: seq[Vec3[T]]
    var startState = w.arena.states
    for i in 0 ..< w.arena.sims.len: startPos.add(w.arena.sims[i].pos)
    w.step(dt)
    for original in w.scratch.contacts:
      let ia = int(original.bodyA)
      let ib = int(original.bodyB)
      let wallA = ia in 1 .. 2 and ib >= 3
      let wallB = ib in 1 .. 2 and ia >= 3
      if not (wallA or wallB): continue
      var c = original
      var eligible = false
      for pi in 0 ..< c.count:
        let pt = c.points[pi]
        c.points[pi].restitutionBias =
          if pt.vn0 < -w.cfg.restitutionThreshold and c.restitution > T(0): -c.restitution * pt.vn0
          else: T(0)
        if c.points[pi].restitutionBias > T(0) and pt.totalNormalImpulse > T(0):
          eligible = true
      if not eligible: continue

      # Reconstruct an incoming state at the pose reached by the real step.
      var arena = w.arena
      for i in [ia, ib]:
        arena.sims[i].pos = startPos[i]
        arena.states[i].deltaPos = w.arena.sims[i].pos - startPos[i]
        if w.arena.sims[i].kind == btDynamic:
          arena.states[i].linVel = startState[i].linVel + w.cfg.gravity * dt
          arena.states[i].angVel = startState[i].angVel

      var aOld = arena
      var aNew = arena
      var cOld = c
      var cNew = c
      oldMidpointRestitution81(aOld, cOld)
      applyRestitutionOneContact(aNew, cNew)
      let bi = if wallA: ib else: ia

      proc ke(a: BodyArena[T]; i: int): float =
        let st = a.states[i]
        let m = 1.0 / float(st.invMass)
        let it = 1.0 / float(a.sims[i].invInertiaBody.x)
        0.5 * m * float(dot(st.linVel, st.linVel)) + 0.5 * it * float(dot(st.angVel, st.angVel))

      let before = ke(arena, bi)
      let rOld = ke(aOld, bi) / before
      let rNew = ke(aNew, bi) / before
      inc checked
      oldWorst = max(oldWorst, rOld)
      fixedWorst = max(fixedWorst, rNew)
      if rOld > 1.0 + 1e-3: inc oldBad
      if not finite81(rNew) or rNew > 1.0 + 1e-3: inc fixedBad

      # Four disjoint copies of this contact run through the SIMD kernel.
      var many = arena
      var cs: seq[SolverContact[T]]
      for lane in 0 ..< 4:
        var cc = c
        for side in 0 .. 1:
          let src = if side == 0: ia else: ib
          let dst = int32(many.sims.len)
          many.sims.add(arena.sims[src])
          many.states.add(arena.states[src])
          if side == 0: cc.bodyA = dst else: cc.bodyB = dst
        cs.add(cc)
      var wide: SolverContactWide4[T]
      packOneWide4(many, cs, [0'i32, 1'i32, 2'i32, 3'i32], wide)
      applyRestitutionColorChunkWide4(many, wide)
      for lane in 0 ..< 4:
        let x = many.states[int(cs[lane].bodyA)]
        let y = many.states[int(cs[lane].bodyB)]
        if not sameVec81(x.linVel, aNew.states[ia].linVel) or not sameVec81(x.angVel, aNew.states[ia].angVel) or
           not sameVec81(y.linVel, aNew.states[ib].linVel) or not sameVec81(y.angVel, aNew.states[ib].angVel):
          inc simdMismatch

  echo &"S81-1 T={$T} midpoints control: contacts={checked}, old energy gains={oldBad} (worst {oldWorst:.6f}), fixed gains={fixedBad} (worst {fixedWorst:.6f}); SIMD mismatches={simdMismatch}"
  gate81(checked > 0 and oldBad > 0, &"S81-1 {$T} old midpoint control did not fail on the base case")
  gate81(fixedBad == 0, &"S81-1 {$T} fixed-anchor restitution created energy")
  gate81(simdMismatch == 0, &"S81-7 {$T} SIMD and scalar restitution differ ({simdMismatch})")

# --- S81-7 stall-scene determinism and allocations ------------------------------------------------------------
proc gateStallDeterminism81*[T: SomeFloat]() =
  var hashes: array[4, uint64]
  for mode in 0 .. 3:
    var pool: ForkJoinPool
    let workers = [0, 1, 4, 8]
    if mode > 0: pool = initForkJoinPool(workers[mode])
    var h = 14695981039346656037'u64
    for axis in 0 .. 2:
      var w = buildSlider81[T](1e-5, [5.0, 30.0, 200.0][axis], axis)
      for _ in 0 ..< 40:
        if mode == 0: w.step(T(1.0 / 60.0))
        else: w.stepParallel(T(1.0 / 60.0), pool)
        h = (h xor worldStateHash(w)) * 1099511628211'u64
    if mode > 0: pool.shutdown()
    hashes[mode] = h
    gate81(h == hashes[0], &"S81-7 {$T} S81-3 workers={workers[mode]}: parallel hash differs")
  echo &"S81-7 T={$T} S81-3 serial={hashes[0].toHex} T1={hashes[1].toHex} T4={hashes[2].toHex} T8={hashes[3].toHex}"

  for ccd in [false, true]:
    var o = base81(); o.ccd = ccd
    var w = build81[T](o)
    for _ in 0 ..< 40: w.step(T(1.0 / 60.0))
    let before = getOccupiedMem()
    for _ in 0 ..< 40: w.step(T(1.0 / 60.0))
    let delta = getOccupiedMem() - before
    echo &"S81-7 T={$T} allocations ccd={ccd}: {delta} B over 40 steady steps"
    gate81(delta == 0, &"S81-7 {$T} ccd={ccd}: steady-state allocation {delta} B")

# --- S81-4 widget unit checks through the installed widget and the engine bridge -----------------------------
proc gateWidget81*[T: SomeFloat]() =
  let q = identityQuat[T]()
  let id = identityTransform[T]()
  let u = vec3(T(0), T(0), T(1))
  let ball = sphereShape(T(0.05))
  gate81(coreAxisRadius(ball, id, q, u) == T(0), &"S81-4 {$T} sphere at COM")
  let off = vec3(T(0.3), T(0.4), T(2))
  gate81(abs(coreAxisRadius(ball, transform(q, off), q, u) - length(cross(off, u))) <= T(1e-6),
         &"S81-4 {$T} offset sphere")
  let cap = capsuleShape(T(0.12), T(0.03))
  let hull = convexHullShape([vec3(T(0.1), T(0), T(0)), vec3(T(0), T(0.1), T(0)),
                              vec3(T(0), T(0), T(0.1)), vec3(T(-0.1), T(-0.1), T(0))], T(0.02))
  let tri = triShape(vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1)), T(0.01))
  let bx = boxShape(vec3(T(0.3), T(0.4), T(0.5)))
  gate81(abs((computeAxisRadius(cap, id, q, u) - coreAxisRadius(cap, id, q, u)) - T(0.03)) <= T(1e-6),
         &"S81-4 {$T} capsule rounding")
  gate81(abs((computeAxisRadius(hull, id, q, u) - coreAxisRadius(hull, id, q, u)) - T(0.02)) <= T(1e-6),
         &"S81-4 {$T} hull rounding")
  gate81(abs((computeAxisRadius(tri, id, q, u) - coreAxisRadius(tri, id, q, u)) - T(0.01)) <= T(1e-6),
         &"S81-4 {$T} triangle rounding")
  gate81(coreAxisRadius(bx, id, q, u) == computeAxisRadius(bx, id, q, u), &"S81-4 {$T} box unchanged")

  let wb = cg81.sphereShape(T(0.05))
  let ww = cg81.boxShape(cg81.vec3(T(0.02), T(3), T(6)))
  let mw = RigidMotion[T](pos0: vec3(T(0.07), T(0), T(0)), rot0: q,
    disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: id)
  let wmw = cg81.RigidMotion[T](pos0: cg81.vec3(T(0.07), T(0), T(0)), rot0: cg81.identityQuat[T](),
    disp: cg81.zeroVec3[T](), dTheta: cg81.zeroVec3[T](), localXf: cg81.identityTransform[T]())
  var cases = 0
  for gap in [1e-5, 5e-5, 9e-5]:
    for spin in [0.1, 0.5, 3.0]:
      for approaching in [false, true]:
        let dx = if approaching: T(0.01) else: T(-0.002)
        let m = RigidMotion[T](pos0: vec3(T(-gap), T(0), T(0)), rot0: q,
          disp: vec3(dx, T(0.0044), T(-0.0258)), dTheta: vec3(T(0.2), T(spin), T(-0.4)), localXf: id)
        let wm = cg81.RigidMotion[T](pos0: cg81.vec3(m.pos0.x, m.pos0.y, m.pos0.z), rot0: cg81.identityQuat[T](),
          disp: cg81.vec3(m.disp.x, m.disp.y, m.disp.z), dTheta: cg81.vec3(m.dTheta.x, m.dTheta.y, m.dTheta.z),
          localXf: cg81.identityTransform[T]())
        let r = toiQApca(ball, m, boxShape(vec3(T(0.02), T(3), T(6))), mw)
        let wr = cg81.toiQApca(wb, wm, ww, wmw)
        inc cases
        if approaching:
          # 1.2.0 also reports tsHit at toi = 0 for every one of these approaching cases.
          gate81(r.status == tsHit and abs(r.toi - T(0)) <= T(1e-6), &"S81-4 {$T} engine approaching gap={gap}")
          gate81(wr.status == cg81.tsHit and abs(wr.toi - T(0)) <= T(1e-6), &"S81-4 {$T} widget approaching gap={gap}")
        else:
          gate81(r.status == tsSeparated, &"S81-4 {$T} engine separating gap={gap}: {r.status}")
          gate81(wr.status == cg81.tsSeparated, &"S81-4 {$T} widget separating gap={gap}: {wr.status}")

  # Approaching from farther away while spinning about the wall normal: both versions
  # advance to the same non-zero time of impact.
  let spinAxis = RigidMotion[T](pos0: vec3(T(-0.5), T(0), T(0)), rot0: q,
    disp: vec3(T(1), T(0), T(0)), dTheta: vec3(T(3), T(0), T(0)), localXf: id)
  let rn = toiQApca(ball, spinAxis, boxShape(vec3(T(0.02), T(3), T(6))), mw, T(1), T(1e-4))
  gate81(rn.status == tsHit and rn.toi > T(0) and abs(float(rn.toi) - 0.49995) <= 1e-4,
         &"S81-4 {$T} axial-spin approach: {rn.status} {float(rn.toi)}")
  echo &"S81-4 T={$T} core-radius checks and {cases} direct/bridged TOI cases"

proc gateViability81*[T: SomeFloat]() =
  let a = runCcdRange[T](180)
  let b = runCcdRange[T](180, workers = 8)
  checkCcdRange(&"S81 viability {$T}", a)
  gate81(a.hash == b.hash, &"S81 viability {$T}: serial and 8-worker runs differ")
  gate81(a.steps == 180, &"S81 viability {$T}: incomplete run")


# --- S81-8 independent reference check: single-bounce apex ratio and energy non-increase ---------------------
# Spec amendment (Note 326): Note 325 asked for h1/h0 = e^2 within 2 % at 60 Hz. Measured at 60 Hz x 4 substeps the
# ratio is 0.912 e^2 for every e, identically on pre-Slice-81 main (27c87ab), because the bounce uses the speed at
# the start of the impact step (4.251 m/s vs analytic 4.429 m/s); it converges as dt shrinks (0.991 at 240 Hz).
# So the e^2 check runs at 240 Hz, and at 60 Hz the restitution law itself (v_out = e * v_in) is checked exactly.
proc bounce81[T: SomeFloat](e: float; ccd, parallel: bool; dt: float): tuple[ratio, vRatio, eRise: float; hash: uint64] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  var w = initWorld[T](cfg = cfg, initialBodyCap = 8)
  var gd = defaultBodyDef[T](boxShape(vec3(T(5), T(0.5), T(5))), btStatic, pos = vec3(T(0), T(-0.5), T(0)))
  gd.restitution = T(e)
  discard w.createBody(gd)
  let r = 0.1
  let h0 = 1.0
  var bd = defaultBodyDef[T](sphereShape(T(r)), btDynamic, pos = vec3(T(0), T(h0 + r), T(0)), mass = T(1))
  bd.restitution = T(e)
  bd.friction = T(0.3)
  bd.ccdEnabled = ccd
  discard w.createBody(bd)
  let i = w.arena.sims.len - 1
  var pool: ForkJoinPool
  if parallel: pool = initForkJoinPool(4)
  var bounced = false
  var apex, vin, vout = 0.0
  var ePrev = mechE81(w)
  var eRise = 0.0
  var hs = 14695981039346656037'u64
  for s in 0 ..< int(4.0 / dt):
    let vPre = float(w.arena.states[i].linVel.y)
    if parallel: w.stepParallel(T(dt), pool) else: w.step(T(dt))
    hs = (hs xor worldStateHash(w)) * 1099511628211'u64
    let vy = float(w.arena.states[i].linVel.y)
    let y = float(w.arena.sims[i].pos.y) - r
    if not bounced and vy > 0:
      bounced = true; vin = vPre; vout = vy
    if bounced:
      apex = max(apex, y)
      if vy < 0: break
    let e1 = mechE81(w)
    eRise = max(eRise, e1 - ePrev)
    ePrev = e1
  if parallel: pool.shutdown()
  result = (apex / h0, vout / max(-vin, 1e-12), eRise, hs)

proc gateBounce81*[T: SomeFloat]() =
  let etol = when T is float32: 1e-4 else: 1e-9
  for e in [0.5, 0.7, 0.9, 1.0]:
    for ccd in [false, true]:
      let a = bounce81[T](e, ccd, false, 1.0 / 240.0)
      let b = bounce81[T](e, ccd, true, 1.0 / 240.0)
      let c = bounce81[T](e, ccd, false, 1.0 / 60.0)
      let d = bounce81[T](e, ccd, true, 1.0 / 60.0)
      let want = e * e
      let relErr = abs(a.ratio - want) / want
      echo &"S81-8 T={$T} e={e} ccd={ccd}: 240Hz h1/h0={a.ratio:.5f} (e^2={want:.4f}, relErr={relErr:.4f}); 60Hz h1/h0={c.ratio:.5f} vout/vin={c.vRatio:.7f}; max step energy rise {max(a.eRise, c.eRise):.2e} J; serial==parallel={a.hash == b.hash and c.hash == d.hash}"
      gate81(relErr <= 0.02, &"S81-8 {$T} e={e} ccd={ccd}: 240 Hz h1/h0 {a.ratio} vs e^2 {want}")
      gate81(abs(c.vRatio - e) <= (when T is float32: 1e-5 else: 1e-9), &"S81-8 {$T} e={e} ccd={ccd}: 60 Hz vout/vin {c.vRatio} != e")
      gate81(max(a.eRise, c.eRise) <= etol, &"S81-8 {$T} e={e} ccd={ccd}: energy rose by {max(a.eRise, c.eRise)} J in one step")
      gate81(a.hash == b.hash and c.hash == d.hash, &"S81-8 {$T} e={e} ccd={ccd}: serial and parallel differ")
