## Build Slice 67 shared gate bodies. The includer defines s67Part and calls runSuite[T].
import std/[random, math, strutils, unittest, tables, atomics, os, posix, monotimes, times, algorithm]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib
import ./slice67_nonfinite_fixtures
export slice67_nonfinite_fixtures

proc cExit(code: cint) {.importc: "_exit", header: "<unistd.h>", nodecl.}
proc threadId(): clong {.importc: "gettid", header: "<unistd.h>", nodecl.}

func maxFinite[T: SomeFloat](): T =
  when sizeof(T) == 4: T(3.4028234663852886e38) else: T(1.7976931348623157e308)
func tinyFinite[T: SomeFloat](): T =
  when sizeof(T) == 4: cast[T](1'u32) else: cast[T](1'u64)
func badValues[T: SomeFloat](): array[3, T] = [T(NaN), T(Inf), T(NegInf)]

func txt(s: cstring): string =
  if s == nil: "" else: $s

proc putBits[X](dst: var string; x: X) {.inline.} =
  let n = dst.len
  dst.setLen(n + sizeof(X))
  copyMem(addr dst[n], unsafeAddr x, sizeof(X))

proc capture[X](x: X; dst: var string) =
  when X is (float32 or float64 or SomeInteger or bool or char or enum):
    putBits(dst, x)
  elif X is string:
    dst.add $x.len & ":" & x
  elif X is distinct:
    var c = x
    putBits(dst, c)
  elif X is (pointer or ptr or proc or cstring or ref):
    discard
  elif X is seq:
    putBits(dst, x.len)
    for i in 0 ..< x.len: capture(x[i], dst)
  elif X is array:
    for i in low(X) .. high(X): capture(x[i], dst)
  elif X is object or X is tuple:
    for k, v in fieldPairs(x):
      capture(v, dst)
  else:
    discard

proc captureWorld[T: SomeFloat](w: PhysicsWorld[T]): string =
  ## Raw bits of public world data, excluding validation diagnostics.
  for k, v in fieldPairs(w):
    when k != "numerical" and k != "sleepTrackers":
      capture(v, result)

# Independent finite observer; does not use the engine's finite-check helpers.
proc observedFinite[X](x: X): bool =
  when X is (float32 or float64):
    classify(x) notin {fcNan, fcInf, fcNegInf}
  elif X is (SomeOrdinal or string or pointer or ptr or proc or cstring or distinct or ref):
    true
  elif X is (seq or array):
    for i in 0 ..< x.len:
      when X is array:
        if not observedFinite(x[low(X) + i]): return false
      else:
        if not observedFinite(x[i]): return false
    true
  elif X is (object or tuple):
    for _, v in fieldPairs(x):
      if not observedFinite(v): return false
    true
  else:
    true

proc worldObservedFinite[T: SomeFloat](w: PhysicsWorld[T]): bool =
  for i in 0 ..< w.arena.len:
    let p = unsafeAddr w.arena.sims[i]
    let s = unsafeAddr w.arena.states[i]
    if not (observedFinite(p.pos) and observedFinite(p.rot) and observedFinite(p.force) and
            observedFinite(p.torque) and observedFinite(s.linVel) and observedFinite(s.angVel)):
      return false
  for a in w.articulations:
    if a.alive and not (observedFinite(a.basePos) and observedFinite(a.baseRot) and
        observedFinite(a.baseVel) and observedFinite(a.q) and observedFinite(a.dq)): return false
  for g in w.granularSystems:
    if not (observedFinite(g.pos) and observedFinite(g.vel) and observedFinite(g.omega)): return false
  for m in w.mpmSystems:
    if not (observedFinite(m.core.particles) and observedFinite(m.core.particleTau)): return false
  for f in w.eulerianFluids:
    if not (observedFinite(f.u) and observedFinite(f.v) and observedFinite(f.w) and
            observedFinite(f.density) and observedFinite(f.temperature)): return false
  for r in w.cosseratRods:
    if not (observedFinite(r.core.pos) and observedFinite(r.core.vel) and
            observedFinite(r.core.rot) and observedFinite(r.core.angVel)): return false
  if w.emSystem.particles.len > 0:
    for p in w.emSystem.particles:
      if not (observedFinite(p.pos) and observedFinite(p.vel)): return false
  for a in w.aeroSystem.attachments:
    if a.active:
      if not (observedFinite(a.wagY1) and observedFinite(a.wagY2) and observedFinite(a.omega) and
              observedFinite(a.lastVi) and observedFinite(a.lastThrust) and observedFinite(a.lastTorque)):
        return false
  for v in w.vehicleSystem.vehicles:
    if not observedFinite(v.states): return false
  if w.orbitalSystem.spacecraft.len > 0:
    if not (observedFinite(w.orbitalSystem.spacecraft) and observedFinite(w.orbitalSystem.time)): return false
  for m in w.marineSystem.bodies:
    if not (observedFinite(m.pronyStates) and observedFinite(m.lastSubmergedVol) and
            observedFinite(m.lastBuoyancyForce) and observedFinite(m.lastHydroTorque) and
            observedFinite(m.lastRadiationForce)): return false
  for l in w.mooringSystem.lines:
    if l.active and not (observedFinite(l.pos) and observedFinite(l.vel)): return false
  for p in w.propulsionSystem.propellers:
    if not (observedFinite(p.rps) and observedFinite(p.lastThrust) and observedFinite(p.lastTorque)): return false
  true

type
  CbData[T] = object
    value: T
    component: int
    mainTid: clong
    calls: Atomic[int]
    workerCalls: Atomic[int]
    mode: int             ## 0 all callbacks return value; 1 multiple planted friction faults; 2 wait for a worker
    raiseUser: bool

proc testWind[T: SomeFloat](p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  let d = cast[ptr CbData[T]](ctx)
  discard d.calls.fetchAdd(1)
  if d.raiseUser:
    {.cast(gcsafe).}:
      raise newException(IOError, "user wind callback failure")
  result = vec3(T(3), T(0), T(0))
  case d.component
  of 0: result.x = d.value
  of 1: result.y = d.value
  else: result.z = d.value

proc testFriction[T: SomeFloat](ia, ib: int32; muA, muB: T; ctx: pointer): T {.nimcall, gcsafe.} =
  let d = cast[ptr CbData[T]](ctx)
  discard d.calls.fetchAdd(1)
  if threadId() != d.mainTid:
    discard d.workerCalls.fetchAdd(1)
  elif d.mode == 2 and d.workerCalls.load() == 0:
    # The calling thread steals work and may otherwise finish every chunk before
    # a worker is scheduled under load. Give the workers a bounded chance to run.
    var tries = 0
    while d.workerCalls.load() == 0 and tries < 2000:
      {.cast(gcsafe).}:
        sleep(1)
      inc tries
    if d.workerCalls.load() == 0:
      d.mode = 0
  if d.mode == 1:
    if ia >= 100 and ia < 400: return d.value
    return T(0.5)
  d.value

proc attachFriction[T: SomeFloat](w: var PhysicsWorld[T]; d: ptr CbData[T]) =
  d.mainTid = threadId()
  w.pairFrictionOverride = testFriction[T]
  w.pairFrictionUserPtr = cast[pointer](d)

proc attachWind[T: SomeFloat](w: var PhysicsWorld[T]; d: ptr CbData[T]) =
  d.mainTid = threadId()
  w.aeroSystem.setWind(testWind[T], cast[pointer](d))

func lowThresholds(): ParallelWorldConfig =
  result = defaultParallelWorldConfig()
  result.minParallelPairs = 1
  result.minParallelBroadphaseLeaves = 1
  result.minParallelIslands = 1

proc callStep[T: SomeFloat](w: var PhysicsWorld[T]; dt: T; entry: int; pool: var ForkJoinPool;
                            raised: var bool): NumericalDiagnostic =
  raised = false
  try:
    case entry
    of 0:
      w.step(dt)
      result = w.lastNumericalDiagnostic()
    of 1:
      w.stepParallel(dt, pool, lowThresholds())
      result = w.lastNumericalDiagnostic()
    of 2: result = w.tryStep(dt)
    else: result = w.tryStepParallel(dt, pool, lowThresholds())
  except NumericalError as e:
    raised = true
    result = e.diagnostic

type
  InjectCase = tuple[name, scene, path: string, sub: NumericalSubsystem, index: int, field: string]

proc injectionCases(): seq[InjectCase] =
  # Cycle 264 (Note 265): direct state and dt cases.
  result = @[
    ("rigid.force", "rigid", "arena.sims[1].force.x", nsBody, 1, "force"),
    ("rigid.torque", "rigid", "arena.sims[1].torque.y", nsBody, 1, "torque"),
    ("rigid.pos", "rigid", "arena.sims[1].pos.x", nsBody, 1, "pos"),
    ("rigid.linVel", "rigid", "arena.sims[1].linVel.x", nsBody, 1, "linVel"),
    ("rigid.angVel", "rigid", "arena.sims[1].angVel.y", nsBody, 1, "angVel"),
    ("rigid.rot", "rigid", "arena.sims[1].rot.x", nsBody, 1, "rot"),
    ("rigid.friction", "rigid", "arena.sims[1].friction", nsBody, 1, "friction"),
    ("rigid.gravity", "rigid", "cfg.gravity.y", nsConfig, -1, "gravity"),
    ("rigid.contactHertz", "rigid", "cfg.contactHertz", nsConfig, -1, "contactHertz"),
    ("rigid.speculativeMargin", "rigid", "cfg.speculativeMargin", nsConfig, -1, "speculativeMargin"),
    ("rigid.dt", "rigid", "dt", nsTime, -1, "dt"),
    ("rigid.sleeping_pos", "rigid.sleeping_pos", "arena.sims[1].pos.x", nsBody, 1, "pos"),
    ("par.force", "rigid", "arena.sims[1].force.x", nsBody, 1, "force"),
    ("par.pos", "rigid", "arena.sims[1].pos.x", nsBody, 1, "pos"),
    ("par.dt", "rigid", "dt", nsTime, -1, "dt"),
    ("joint.restLength", "joint", "joints[0].def.restLength", nsJoint, 0, "def"),
    ("joint.anchor", "joint", "joints[0].def.localAnchorA.x", nsJoint, 0, "def"),
    ("art.fExt", "art", "articulations[0].fExt[1].lin.x", nsArticulation, 0, "fExt"),
    ("art.tau", "art", "articulations[0].tau[0]", nsArticulation, 0, "tau"),
    ("art.q", "art", "articulations[0].q[0]", nsArticulation, 0, "q"),
    ("gran.vel", "gran", "granularSystems[0].vel[0].x", nsGranular, 0, "vel"),
    ("mpm.vel", "mpm", "mpmSystems[0].core.particles[0].vel.x", nsMpm, 0, "particles"),
    ("mpm.pos", "mpm", "mpmSystems[0].core.particles[0].pos.x", nsMpm, 0, "particles"),
    ("euler.u", "euler", "eulerianFluids[0].u[200]", nsEulerian, 0, "u"),
    ("euler.density", "euler", "eulerianFluids[0].density[290]", nsEulerian, 0, "density"),
  ]
  # Fix the velocity state paths.
  result[3].path = "arena.states[1].linVel.x"
  result[4].path = "arena.states[1].angVel.y"
  # Note 266: direct-write cases.
  let more: seq[InjectCase] = @[
    ("rod.pos", "rod", "cosseratRods[1].core.pos[2].y", nsRod, 1, "pos"),
    ("rod.vel", "rod", "cosseratRods[1].core.vel[2].x", nsRod, 1, "vel"),
    ("rod.extForce", "rod", "cosseratRods[1].core.extForce[2].x", nsRod, 1, "extForce"),
    ("mooring.pos", "ocean", "mooringSystem.lines[0].pos[2].y", nsMooring, 0, "pos"),
    ("mooring.vel", "ocean", "mooringSystem.lines[0].vel[2].x", nsMooring, 0, "vel"),
    ("mooring.current", "ocean", "mooringSystem.env.current.x", nsMooring, -1, "env"),
    ("marine.waterY", "ocean", "marineSystem.env.waterY", nsMarine, -1, "env"),
    ("marine.waveAmp", "ocean", "marineSystem.env.waves[0].amp", nsMarine, -1, "env"),
    ("em.particleVel", "em", "emSystem.particles[0].vel.x", nsEm, 0, "vel"),
    ("em.uniformB", "em", "emSystem.uniformB.z", nsEm, -1, "uniformB"),
    ("em.loopCurrent", "em", "emSystem.loops[0].current", nsEm, -1, "loops"),
    ("aero.incidence", "aero", "aeroSystem.attachments[0].incidence", nsAero, 0, "incidence"),
    ("aero.omega", "aero", "aeroSystem.attachments[1].omega", nsAero, 1, "omega"),
    ("aero.rho", "aero", "aeroSystem.rho", nsAero, -1, "rho"),
    ("vehicle.throttle", "vehicle", "vehicleSystem.vehicles[0].controls.throttle", nsVehicle, 0, "controls"),
    ("vehicle.wheelOmega", "vehicle", "vehicleSystem.vehicles[0].states[0].omega", nsVehicle, 0, "states"),
    ("vehicle.springK", "vehicle", "vehicleSystem.vehicles[0].wheels[0].springK", nsVehicle, 0, "wheels"),
    ("orbital.mu", "orbital", "orbitalSystem.centrals[0].mu", nsOrbital, -1, "centrals"),
    ("orbital.propellant", "orbital", "orbitalSystem.spacecraft[0].thruster.propellantMass", nsOrbital, -1, "spacecraft"),
    ("orbital.pos", "orbital", "arena.sims[0].pos.x", nsBody, 0, "pos"),
    ("mesh.vertex", "mesh", "staticMeshes[0].verts[12].y", nsStaticMesh, 0, "verts"),
    ("heightfield.height", "heightfield", "heightFields[0].heights[12]", nsHeightField, 0, "heights"),
    ("heightfield.cell", "heightfield", "heightFields[0].cellSizeX", nsHeightField, 0, "cellSizeX"),
    ("compound.child", "compound", "compounds[0].children[0].shape.convexRadius", nsCompound, 0, "children"),
    ("fracture.threshold", "fracture", "fractureSystem.bodies[0].desc.impulseThreshold", nsFracture, 0, "desc"),
    ("fracture.blast", "fracture", "fractureSystem.bodies[0].desc.blastSpeed", nsFracture, 0, "desc"),
    ("parallel.force", "parallel", "arena.sims[1].force.x", nsBody, 1, "force"),
    ("parallel.pos", "parallel", "arena.sims[2].pos.y", nsBody, 2, "pos"),
    ("parallel.friction", "parallel", "arena.sims[3].friction", nsBody, 3, "friction"),
    ("parallel.dt", "parallel", "dt", nsTime, -1, "dt"),
    ("sleep.timeBeforeSleep", "rigid", "sleepCfg.timeBeforeSleep", nsConfig, -1, "timeBeforeSleep"),
    ("gran.radius", "gran", "granularSystems[0].radius[0]", nsGranular, 0, "radius"),
    ("propulsion.rps", "propulsion", "propulsionSystem.propellers[0].rps", nsPropulsion, 0, "rps"),
  ]
  result.add more

proc caseWorld[T: SomeFloat](name: string): PhysicsWorld[T] =
  if name == "parallel": parallelScene[T]()
  elif name == "rigid.sleeping_pos": buildCore[T](name, T(0)).w
  else: scene[T](name)

proc putPath[T: SomeFloat](w: var PhysicsWorld[T]; path: string; v: T): T =
  var old = 0.0
  doAssert setPath(w, path, float64(v), old), "path not found: " & path
  T(old)

proc restorePath[T: SomeFloat](w: var PhysicsWorld[T]; path: string; old: T; dirty: bool) =
  discard putPath(w, path, old)
  if dirty: w.markStaticGeometryDirty()

func isGeometry(c: InjectCase): bool =
  c.sub in {nsStaticMesh, nsHeightField, nsCompound}

const
  goldenBox64 = "649AD052D0382103/1134"
  goldenHash64 = "82517790A9179997/66"
  goldenScenes64 = [
    ("rigid", "2A100E66C55C9534/AD6124CE45DCFFDC", "2A100E66C55C9534/AD6124CE45DCFFDC"),
    ("joint", "7C417E501AC37233/67353D569902540D", "7C417E501AC37233/67353D569902540D"),
    ("art", "7863C84D325396F1/C2EAFC3176D0471B", "7863C84D325396F1/C2EAFC3176D0471B"),
    ("gran", "6B712B3F0B6B2649/0741A2911F6125D3", "6B712B3F0B6B2649/0741A2911F6125D3"),
    ("mpm", "F6D0EB9990F65DAD/D8C0EB21C3B6BD50", "F6D0EB9990F65DAD/D8C0EB21C3B6BD50"),
    ("euler", "8B60CF24269FDBBB/6860054F3E57C972", "8B60CF24269FDBBB/6860054F3E57C972"),
    ("rod", "9FF7B8C9E8CF6A22/72817ED84D752A1E", "9FF7B8C9E8CF6A22/72817ED84D752A1E"),
    ("ocean", "FDCFF8767AE3EEDF/C27957B930EDB067", "FDCFF8767AE3EEDF/C27957B930EDB067"),
    ("em", "02BA9163CF67AB33/6EACFB05CEA81C36", "02BA9163CF67AB33/6EACFB05CEA81C36"),
    ("aero", "B2C0545704DA89B5/058803F63FE0192C", "B2C0545704DA89B5/058803F63FE0192C"),
    ("vehicle", "F99B5CB5D1A5FB16/248113EDECE09D2D", "F99B5CB5D1A5FB16/248113EDECE09D2D"),
    ("orbital", "57C9C3BA5567D72B/C729F39A6D18A3EC", "57C9C3BA5567D72B/C729F39A6D18A3EC"),
    ("combined", "BFAB2EB4E95F31C9/BCD743C998F896B0", "BFAB2EB4E95F31C9/BCD743C998F896B0"),
    ("fracture", "456735F624423DC3/4447511BF51D81AA", "456735F624423DC3/4447511BF51D81AA"),
    ("mesh", "0E676F524F1DC748/E86225C92F133C96", "0E676F524F1DC748/E86225C92F133C96"),
    ("heightfield", "C200182CCAEA6B43/32D21FB16391683A", "C200182CCAEA6B43/32D21FB16391683A"),
    ("compound", "454F4D4F63702C69/5909AF70C6DE07F7", "454F4D4F63702C69/5909AF70C6DE07F7"),
    ("emptyGran", "E5DA673C90210B44/487B6B102D1E567A", "E5DA673C90210B44/487B6B102D1E567A"),
    ("contacts256", "159547AF6186EB30/520B5BFBE3A56D15", "159547AF6186EB30/520B5BFBE3A56D15"),
    ("gran64", "6FB1F47ED351F3F0/797DFC61A2DE5F1B", "6FB1F47ED351F3F0/797DFC61A2DE5F1B"),
  ]
  goldenBox32 = "783E003530ED6C10/1134"
  goldenHash32 = "82517790A9179997/66"
  goldenScenes32 = [
    ("rigid", "E80C748BA7686184/BB54273EC1A39A9F", "E80C748BA7686184/BB54273EC1A39A9F"),
    ("joint", "3903EE74DDB60261/4F83CE46AFB3D176", "3903EE74DDB60261/4F83CE46AFB3D176"),
    ("art", "E03B23B10F153736/0E58946B3F6E5678", "E03B23B10F153736/0E58946B3F6E5678"),
    ("gran", "431C4CBEE596BA22/692921CD1E2C98CC", "431C4CBEE596BA22/692921CD1E2C98CC"),
    ("mpm", "2A52EE6A80D620AA/3B991BCEB747C883", "2A52EE6A80D620AA/3B991BCEB747C883"),
    ("euler", "C528460DE9BE2E76/303E9C270650571C", "C528460DE9BE2E76/303E9C270650571C"),
    ("rod", "3A96B335EB0EB3E5/D549D6C6FE20BE65", "3A96B335EB0EB3E5/D549D6C6FE20BE65"),
    ("ocean", "C86E8AF306AA5E31/1FAA30E8E0D164FD", "C86E8AF306AA5E31/1FAA30E8E0D164FD"),
    ("em", "3318119606041F99/733431F89257484B", "3318119606041F99/733431F89257484B"),
    ("aero", "1A56518CFA7E1C06/FE11DF56FD5A920F", "1A56518CFA7E1C06/FE11DF56FD5A920F"),
    ("vehicle", "9E1273897A9C9126/6A1670D8AAFC252B", "9E1273897A9C9126/6A1670D8AAFC252B"),
    ("orbital", "8BD520C681DA8CDE/69B7118F700D6CE1", "8BD520C681DA8CDE/69B7118F700D6CE1"),
    ("combined", "03DCB6C82695A9C0/7ED8D72938B5AB01", "03DCB6C82695A9C0/7ED8D72938B5AB01"),
    ("fracture", "8D5D196D86219532/54C95EA451542F0B", "8D5D196D86219532/54C95EA451542F0B"),
    ("mesh", "CEF2DEE4EEE535A3/6FE184CD5E9E1F7A", "CEF2DEE4EEE535A3/6FE184CD5E9E1F7A"),
    ("heightfield", "3F418FC2709BE133/D0B61A3234C41055", "3F418FC2709BE133/D0B61A3234C41055"),
    ("compound", "7DCDA4D7A3162051/AA0C31B1D7EA8531", "7DCDA4D7A3162051/AA0C31B1D7EA8531"),
    ("emptyGran", "E5DA673C90210B44/19CE5169EB601D7D", "E5DA673C90210B44/19CE5169EB601D7D"),
    ("contacts256", "422EB99D1B4B288B/66B0406E5003752C", "422EB99D1B4B288B/66B0406E5003752C"),
    ("gran64", "A727A43CE8538F08/3263605D4AECA34D", "A727A43CE8538F08/3263605D4AECA34D"),
  ]


proc freeBodyWorld[T: SomeFloat](overflow: bool): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  var d = defaultBodyDef[T](sphereShape(T(0.2)), btDynamic, zeroVec3[T](), mass = T(1))
  if overflow:
    d.pos.x = maxFinite[T]()
    d.linVel.x = maxFinite[T]()
  discard result.createBody(d)

proc sameBytes[T: SomeFloat](a, b: PhysicsWorld[T]): bool =
  let x = saveWorldBytes(a, allowPartial = true)
  let y = saveWorldBytes(b, allowPartial = true)
  x.error == y.error and x.data == y.data and worldStateHash(a) == worldStateHash(b)

proc apiState[T: SomeFloat](w: PhysicsWorld[T]): string =
  result = $w.arena.len & "|" & $w.staticMeshes.len & "|" & $w.heightFields.len & "|" &
           $w.compounds.len & "|" & $w.joints.len
  let hits = w.overlapAabb(aabb(vec3(T(-100), T(-100), T(-100)), vec3(T(100), T(100), T(100))))
  for h in hits:
    result.add "|" & $packBodyHandle(h.body)
  for i in 0 ..< w.arena.len:
    result.add "|" & $w.arena.isSleeping(i)
  let s = saveWorldBytes(w, allowPartial = true)
  result.add "|" & $s.error & "|"
  for b in s.data: result.add char(b)
  result.add captureWorld(w)

func compoundFixture[T: SomeFloat](radius: T): CompoundBuildResult[T] =
  buildCompoundShape[T]([
    compoundChildInput(boxShape(vec3(T(0.3), T(0.3), T(0.3))), mass = T(1)),
    compoundChildInput(sphereShape(radius), transform(identityQuat[T](), vec3(T(0.4), T(0), T(0))), mass = T(1))])

func smallHeightField[T: SomeFloat](): HeightField[T] =
  initHeightField[T](5, 5, T(1), T(1), newSeq[T](25), vec3(T(-2), T(0), T(-2)))

template runCore[T: SomeFloat](lbl: string) =
  suite "Slice 67 numerical validation (" & lbl & ")":
    test "S67-1 pre-step rejection through all four entry points":
      var pool = initForkJoinPool(4)
      var runs = 0
      var failures = 0
      let dt0 = T(1) / T(60)
      for c in injectionCases():
        var base = caseWorld[T](c.scene)
        if c.scene == "rigid.sleeping_pos":
          for _ in 0 ..< 180: base.step(dt0)
        elif c.scene != "parallel":
          base.step(dt0)
        else:
          base.stepParallel(dt0, pool)
        var control = base
        let controlSaved = saveWorldBytes(control, allowPartial = true)
        let controlHash = worldStateHash(control)
        for v in badValues[T]():
          for entry in 0 .. 3:
            var w = base
            var cb = CbData[T](value: T(0.5))
            attachFriction(w, addr cb)
            if c.scene == "aero":
              attachWind(w, addr cb)
              cb.value = T(3)
            let d0 = control.captureWorld
            var dt = dt0
            var old = T(0)
            if c.path == "dt": dt = v
            else:
              old = putPath(w, c.path, v)
              if c.isGeometry: w.markStaticGeometryDirty()
            let before = captureWorld(w)
            var raised = false
            let d = callStep(w, dt, entry, pool, raised)
            inc runs
            var ok = d.phase == npPreStep and d.fault == nfNonFinite and d.subsystem == c.sub and
                     int(d.index) == c.index and txt(d.field) == c.field
            if entry < 2: ok = ok and raised
            else: ok = ok and not raised
            ok = ok and d == w.lastNumericalDiagnostic()
            ok = ok and not w.isNumericallyFaulted()
            ok = ok and cb.calls.load() == 0
            let same = before == captureWorld(w)
            ok = ok and same
            if c.path != "dt":
              restorePath(w, c.path, old, c.isGeometry)
            w.pairFrictionOverride = nil
            w.pairFrictionUserPtr = nil
            if c.scene == "aero":
              w.aeroSystem.wind = control.aeroSystem.wind
              w.aeroSystem.windCtx = control.aeroSystem.windCtx
              w.aeroSystem.windId = control.aeroSystem.windId
            let restored = saveWorldBytes(w, allowPartial = true)
            let restoredSame = restored.error == controlSaved.error and restored.data == controlSaved.data and
                               worldStateHash(w) == controlHash
            ok = ok and restoredSame and captureWorld(w) == d0
            if not ok:
              inc failures
              if failures <= 30:
                checkpoint c.name & " entry=" & $entry & " diag=" & describe(d) &
                  " raised=" & $raised & " unchanged=" & $same & " restored=" & $restoredSame &
                  " callbacks=" & $cb.calls.load()
      pool.shutdown()
      checkpoint "S67-1 runs=" & $runs & " failures=" & $failures
      echo "  [S67-1 ", lbl, "] ", runs, " rejections checked, ", failures, " failures"
      check failures == 0

    test "S67-2 retry after repair and finite non-positive time steps":
      var checked = 0
      let dt = T(1) / T(60)
      for c in injectionCases():
        var w = caseWorld[T](c.scene)
        var control = w
        var old = T(0)
        var used = dt
        if c.path == "dt": used = T(NaN)
        else:
          old = putPath(w, c.path, T(NaN))
          if c.isGeometry: w.markStaticGeometryDirty()
        let d = w.tryStep(used)
        check d.phase == npPreStep and not d.isOk
        if c.path != "dt": restorePath(w, c.path, old, c.isGeometry)
        let stepDt = if c.scene == "gran": T(1) / T(2000) else: dt
        var equal = 0
        for _ in 0 ..< 21:
          let r = w.tryStep(stepDt)
          control.step(stepDt)
          if r.isOk and worldStateHash(w) == worldStateHash(control): inc equal
        if equal != 21:
          checkpoint c.name & ": " & $equal & "/21, " & describe(w.lastNumericalDiagnostic())
        check equal == 21
        inc checked
      var w = coreScene[T]("rigid")
      var pool = initForkJoinPool(4)
      for z in [T(0), -T(0), T(-1)]:
        let before = captureWorld(w)
        let beforeDiag = w.lastNumericalDiagnostic()
        w.step(z)
        w.stepParallel(z, pool)
        check w.tryStep(z).isOk
        check w.tryStepParallel(z, pool).isOk
        check captureWorld(w) == before
        check w.lastNumericalDiagnostic() == beforeDiag
      pool.shutdown()
      echo "  [S67-2 ", lbl, "] ", checked, " fields retried for 21 steps"

    test "S67-3 original defects, collision fallback and spatial hash":
      var count = 0
      for path in ["articulations[0].fExt[1].lin.x", "articulations[0].tau[0]", "articulations[0].q[0]"]:
        for v in badValues[T]():
          var w = scene[T]("art")
          discard putPath(w, path, v)
          let d = w.tryStep(T(1) / T(60))
          check d.phase == npPreStep and d.subsystem == nsArticulation and d.fault == nfNonFinite
          if d.phase == npPreStep and d.subsystem == nsArticulation: inc count
      check count == 9

      for v in [T(1e20), T(1e30), maxFinite[T]()]:
        for which in 0 .. 1:
          var w = scene[T]("art")
          w.articulations[0].tau[0] = v
          if which == 1: w.articulations[0].fExt[1].lin.x = v
          var defect = false
          try:
            for _ in 0 ..< 5:
              let d = w.tryStep(T(1) / T(60))
              if not d.isOk:
                check w.isNumericallyFaulted() == (d.phase in {npPostStep, npCallback})
                break
              check worldObservedFinite(w)
          except Defect as e:
            defect = true
            checkpoint "articulation defect: " & $e.name
          check not defect
      for v in [T(1e20), T(1e30)]:
        var w = scene[T]("gran")
        w.granularSystems[0].radius[0] = v
        w.granularSystems[0].rMax = v
        var defect = false
        try:
          for _ in 0 ..< 3:
            let d = w.tryStep(T(1) / T(2000))
            if not d.isOk: break
            check worldObservedFinite(w)
        except Defect as e:
          defect = true
          checkpoint "granular defect: " & $e.name
        check not defect

      let he = vec3(T(0.5), T(0.5), T(0.5))
      for v in badValues[T]():
        let m = collideBoxBox(he, identityTransform[T](), he, transform(identityQuat[T](), vec3(v, T(0), T(0))))
        check m.count == 0
      for parallel in [false, true]:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        let big = vec3(T(1e31), T(1e31), T(1e31))
        discard w.createBoxBody(big, zeroVec3[T](), mass = T(1))
        discard w.createBoxBody(big, vec3(T(1), T(0), T(0)), mass = T(1))
        var pool = initForkJoinPool(4)
        let d = if parallel: w.tryStepParallel(T(1) / T(60), pool, lowThresholds()) else: w.tryStep(T(1) / T(60))
        pool.shutdown()
        checkpoint "huge boxes: " & describe(d)
        check not d.isOk
        check w.isNumericallyFaulted()

      for n in [16, 32, 64]:
        var w = initWorld[T]()
        discard w.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
        discard w.addArticulation(buildChain[T](true, vec3(T(0), T(3.2), T(0)), n))
        var faultStep = 0
        var defect = false
        try:
          for k in 1 .. 60:
            let d = w.tryStep(T(1) / T(60))
            if not d.isOk:
              faultStep = k
              break
        except Defect as e:
          defect = true
          checkpoint $e.name & ": " & e.msg
        check not defect
        check faultStep > 0
        check w.isNumericallyFaulted()
        echo "  [S67-3 ", lbl, "] chain ", n, " fault at step ", faultStep, ": ",
          describe(w.lastNumericalDiagnostic())

      for axis in 0 .. 2:
        for v in [T(NaN), T(Inf), T(NegInf), T(1e15), T(-1e15), T(1e20), T(-1e20), T(1e30), T(-1e30)]:
          var pts = @[zeroVec3[T](), vec3(T(0.1), T(0), T(0)), vec3(T(3), T(3), T(3))]
          case axis
          of 0: pts[0].x = v
          of 1: pts[0].y = v
          else: pts[0].z = v
          var grid = initSpatialHash3D[T](T(1))
          var pairs: seq[SpatialHashPair]
          var defect = false
          try:
            grid.rebuild(pts)
            grid.queryPairs(pts, T(1), pairs)
          except Defect as e:
            defect = true
            checkpoint "hash defect " & $e.name
          check not defect

      when sizeof(T) == 4:
        check directBox[T]() == goldenBox32
        check directHash[T]() == goldenHash32
      else:
        check directBox[T]() == goldenBox64
        check directHash[T]() == goldenHash64

    test "S67-5 post-step faults, latching, clearing and rollback":
      let dt = T(1) / T(60)
      var pool = initForkJoinPool(4)
      for entry in 0 .. 3:
        var w = freeBodyWorld[T](true)
        var raised = false
        let d = callStep(w, T(1), entry, pool, raised)
        check d.phase == npPostStep
        check d.subsystem == nsBody
        check txt(d.field) == "pos"
        check w.isNumericallyFaulted()
        check raised == (entry < 2)
        var cb = CbData[T](value: T(0.5))
        attachFriction(w, addr cb)
        let frozen = captureWorld(w)
        for _ in 0 ..< 3:
          var r2 = false
          let again = callStep(w, dt, entry, pool, r2)
          check again == d
          check r2 == (entry < 2)
          check captureWorld(w) == frozen
        check cb.calls.load() == 0
        check not w.clearNumericalFault().isOk
        check w.isNumericallyFaulted()

        # Manual repair followed by clear permits the next step.
        var manual = w
        manual.arena.sims[0].pos = zeroVec3[T]()
        manual.arena.states[0].linVel = zeroVec3[T]()
        check manual.clearNumericalFault().isOk
        check not manual.isNumericallyFaulted()
        check manual.tryStep(dt).isOk

      # Aero cases: omega and rho at the maximum finite value.
      block:
        var w = scene[T]("aero")
        w.aeroSystem.attachments[1].omega = maxFinite[T]()
        let d = w.tryStep(dt)
        checkpoint "aero omega: " & describe(d)
        check d.phase == npPostStep
        check w.isNumericallyFaulted()
        var v = scene[T]("aero")
        v.aeroSystem.rho = maxFinite[T]()
        let e = v.tryStep(dt)
        checkpoint "aero rho: " & describe(e)
        check e.phase == npPostStep
        check v.isNumericallyFaulted()

      # Checkpoint restore and replay.
      for parallel in [false, true]:
        var w = freeBodyWorld[T](false)
        w.arena.sims[0].pos.x = maxFinite[T]()
        var cp = initWorldCheckpoint[T]()
        check w.saveCheckpoint(cp) == seOk
        let initial = w
        w.arena.states[0].linVel.x = maxFinite[T]()
        # The checkpoint itself contains finite initial state; restore it to a finite control.
        check not w.tryStep(T(1)).isOk
        check w.restoreCheckpoint(cp) == seOk
        check not w.isNumericallyFaulted()
        check w.sameBytes(initial)
        var control = initial
        # Make replay positions small and identical.
        discard w.setBodyPos(w.arena.sims[0].handle, zeroVec3[T]())
        discard control.setBodyPos(control.arena.sims[0].handle, zeroVec3[T]())
        discard w.setBodyLinVel(w.arena.sims[0].handle, vec3(T(1), T(2), T(0)))
        discard control.setBodyLinVel(control.arena.sims[0].handle, vec3(T(1), T(2), T(0)))
        var matches = 0
        for _ in 0 ..< 10:
          if parallel: w.stepParallel(dt, pool)
          else: w.step(dt)
          control.step(dt)
          if w.sameBytes(control): inc matches
        check matches == 10

        var rb = freeBodyWorld[T](true)
        let before = rb
        var rcp = initWorldCheckpoint[T]()
        let d = if parallel: rb.tryStepParallelRollback(T(1), pool, rcp)
                else: rb.tryStepRollback(T(1), rcp)
        check d.fault == nfNonFinite and d.phase == npPostStep
        check d.rollback == nrRestored
        check not rb.isNumericallyFaulted()
        check rb.lastNumericalDiagnostic().isOk
        check rb.sameBytes(before)

        var eu = scene[T]("euler")
        let euBefore = captureWorld(eu)
        var ecp = initWorldCheckpoint[T]()
        let e = if parallel: eu.tryStepParallelRollback(dt, pool, ecp)
                else: eu.tryStepRollback(dt, ecp)
        check e.fault == nfRollbackUnavailable
        check txt(e.field) == "checkpoint"
        check captureWorld(eu) == euBefore
        check not w.isNumericallyFaulted()

      # Skipping mode stores the fault; switching policy does not clear a latch.
      block:
        var w = freeBodyWorld[T](true)
        w.setNumericalPolicy(npSkipReported)
        w.step(T(1))
        check w.isNumericallyFaulted()
        let d = w.lastNumericalDiagnostic()
        w.setNumericalPolicy(npLegacyOff)
        check w.tryStep(dt) == d
        w.setNumericalPolicy(npStrict)
        var raised = false
        try: w.step(dt)
        except NumericalError as e: raised = e.diagnostic == d
        check raised

      # Optional bounds.
      block:
        var w = coreScene[T]("rigid")
        var c = defaultNumericalConfig[T]()
        c.maxDt = T(0.1)
        c.maxMagnitude = T(25)
        w.setNumericalConfig(c)
        check w.tryStep(T(0.1)).isOk
        let over = w.tryStep(T(0.2))
        check over.fault == nfOutOfRange and over.subsystem == nsTime
        w.arena.sims[1].pos.x = T(26)
        let mag = w.tryStep(dt)
        check mag.fault == nfOutOfRange and mag.subsystem == nsBody and txt(mag.field) == "pos"
        for bad in [T(-1), T(NaN), T(Inf)]:
          var rejected = false
          try:
            var invalid = c
            invalid.maxDt = bad
            w.setNumericalConfig(invalid)
          except NumericalError as e:
            rejected = e.diagnostic.phase == npApi and e.diagnostic.subsystem == nsConfig
          check rejected
          check w.numericalConfig() == c
      pool.shutdown()

    test "S67-6 atomic body, force, setter and joint APIs":
      let dt = T(1) / T(60)
      var base = coreScene[T]("joint")
      base.cfg.enableSleeping = true
      for _ in 0 ..< 240: base.step(dt)
      check base.arena.isSleeping(1)
      check base.joints.len == 1
      let h = base.arena.sims[1].handle
      let j = JointHandle(index: 0'u32, gen: base.joints[0].gen)
      let hf = smallHeightField[T]()
      let mesh = hf.toStaticTriMesh()
      let names = ["create.pos", "create.rot", "create.linVel", "create.angVel", "create.mass",
        "create.shape", "create.friction", "mesh.pos", "mesh.rot", "mesh.friction",
        "height.pos", "height.restitution", "compound.pos", "compound.rot", "compound.linVel",
        "compound.angVel", "compound.gravityScale", "force", "impulseAtPoint", "impulsePoint",
        "impulse", "torque", "angularImpulse", "setPos", "setRot", "setTransform.pos",
        "setTransform.rot", "setLinVel", "setAngVel", "addJoint", "motor", "servo", "limits",
        "breakThresholds"]

      proc callApi(w: var PhysicsWorld[T]; name: string; v: T) =
        var d = defaultBodyDef[T](sphereShape(T(0.2)), btDynamic, vec3(T(5), T(5), T(5)), mass = T(1))
        let vec = vec3(v, T(0), T(0))
        let q = Quat[T](x: v, y: T(0), z: T(0), w: T(1))
        case name
        of "create.pos":
          d.pos = vec; discard w.createBody(d)
        of "create.rot":
          d.rot = q; discard w.createBody(d)
        of "create.linVel":
          d.linVel = vec; discard w.createBody(d)
        of "create.angVel":
          d.angVel = vec; discard w.createBody(d)
        of "create.mass":
          d.mass = v; discard w.createBody(d)
        of "create.shape":
          d.shape = sphereShape(if v == T(0.25): T(0.25) else: abs(v)); discard w.createBody(d)
        of "create.friction":
          d.friction = v; discard w.createBody(d)
        of "mesh.pos": discard w.createStaticTriMeshBody(mesh, pos = vec)
        of "mesh.rot": discard w.createStaticTriMeshBody(mesh, rot = q)
        of "mesh.friction": discard w.createStaticTriMeshBody(mesh, friction = v)
        of "height.pos": discard w.createHeightFieldBody(hf, pos = vec)
        of "height.restitution": discard w.createHeightFieldBody(hf, restitution = v)
        of "compound.pos": discard w.createCompoundBody(compoundFixture(T(0.3)), btDynamic, vec)
        of "compound.rot": discard w.createCompoundBody(compoundFixture(T(0.3)), btDynamic, zeroVec3[T](), q)
        of "compound.linVel": discard w.createCompoundBody(compoundFixture(T(0.3)), btDynamic, linVel = vec)
        of "compound.angVel": discard w.createCompoundBody(compoundFixture(T(0.3)), btDynamic, angVel = vec)
        of "compound.gravityScale": discard w.createCompoundBody(compoundFixture(T(0.3)), btDynamic, gravityScale = v)
        of "force": w.applyForce(h, vec)
        of "impulseAtPoint": w.applyImpulse(h, vec, vec3(T(0.1), T(0.4), T(0)))
        of "impulsePoint": w.applyImpulse(h, vec3(T(1), T(0), T(0)), vec)
        of "impulse": w.applyImpulse(h, vec)
        of "torque": w.applyTorque(h, vec)
        of "angularImpulse": w.applyAngularImpulse(h, vec)
        of "setPos": discard w.setBodyPos(h, vec)
        of "setRot": discard w.setBodyRot(h, q)
        of "setTransform.pos": discard w.setBodyTransform(h, vec, identityQuat[T]())
        of "setTransform.rot": discard w.setBodyTransform(h, vec3(T(0), T(1), T(0)), q)
        of "setLinVel": discard w.setBodyLinVel(h, vec)
        of "setAngVel": discard w.setBodyAngVel(h, vec)
        of "addJoint":
          var jd = w.joints[0].def
          jd.restLength = v
          discard w.addJoint(jd)
        of "motor": discard w.setJointMotor(j, true, v, T(1))
        of "servo": discard w.setJointServo(j, true, T(0), T(1), hertz = v)
        of "limits": discard w.setJointLimits(j, true, T(0), v)
        of "breakThresholds": discard w.setJointBreakThresholds(j, T(100), v)
        else: doAssert false
      var runs = 0
      var failures = 0
      for policy in [npStrict, npSkipReported]:
        for name in names:
          for v in badValues[T]():
            var w = base
            w.setNumericalPolicy(policy)
            let before = apiState(w)
            var rejected = false
            try:
              callApi(w, name, v)
            except NumericalError as e:
              rejected = e.diagnostic.phase == npApi
            let unchanged = apiState(w) == before
            var valid = true
            try:
              callApi(w, name, T(0.25))
            except NumericalError as e:
              valid = false
              checkpoint name & " valid retry: " & describe(e.diagnostic)
            inc runs
            if not (rejected and unchanged and valid and not w.isNumericallyFaulted()):
              inc failures
              checkpoint name & " rejected=" & $rejected & " unchanged=" & $unchanged & " valid=" & $valid
      check failures == 0
      echo "  [S67-6 ", lbl, "] ", runs, " invalid API calls checked, ", failures, " failures"

      # Accumulated overflow.
      block:
        var w = base
        w.arena.sims[1].force.x = maxFinite[T]()
        let before = apiState(w)
        var d = default(NumericalDiagnostic)
        try: w.applyForce(h, vec3(maxFinite[T](), T(0), T(0)))
        except NumericalError as e: d = e.diagnostic
        check d.phase == npApi and d.fault == nfOutOfRange
        check apiState(w) == before
        check w.arena.isSleeping(1)

      # Derived inverse mass overflow.
      block:
        var w = base
        let before = apiState(w)
        var d = default(NumericalDiagnostic)
        try:
          discard w.createBody(defaultBodyDef[T](sphereShape(T(0.2)), btDynamic,
            zeroVec3[T](), mass = tinyFinite[T]()))
        except NumericalError as e: d = e.diagnostic
        check d.phase == npApi and d.fault == nfOutOfRange and txt(d.field) == "mass"
        check apiState(w) == before

      # Existing no-op behavior for invalid handles.
      block:
        var w = base
        let before = captureWorld(w)
        w.applyForce(InvalidBodyHandle, vec3(T(NaN), T(0), T(0)))
        w.applyTorque(w.arena.sims[0].handle, vec3(T(NaN), T(0), T(0)))
        check not w.setBodyPos(InvalidBodyHandle, vec3(T(NaN), T(0), T(0)))
        check not w.setJointMotor(InvalidJointHandle, true, T(NaN), T(1))
        check captureWorld(w) == before
        var d = defaultBodyDef[T](sphereShape(T(0.2)), btDynamic, zeroVec3[T](), mass = T(1))
        d.rot = Quat[T](x: T(0), y: T(0), z: T(0), w: T(0))
        let created = w.createBody(d)
        check w.arena.sims[int(w.arena.denseIndex(created))].rot == identityQuat[T]()

      # Legacy opt-out preserves direct API writes.
      block:
        var w = freeBodyWorld[T](false)
        w.setNumericalPolicy(npLegacyOff)
        w.applyForce(w.arena.sims[0].handle, vec3(T(NaN), T(0), T(0)))
        check classify(w.arena.sims[0].force.x) == fcNan

    test "S67-7 wind and friction callbacks and parallel determinism":
      let dt = T(1) / T(60)
      var pool = initForkJoinPool(4)
      for attachment in 0 .. 2:
        for v in badValues[T]():
          for parallel in [false, true]:
            var w = scene[T]("aero")
            for k in 0 ..< w.aeroSystem.attachments.len:
              w.aeroSystem.attachments[k].active = k == attachment
            var cb = CbData[T](value: v, component: attachment)
            attachWind(w, addr cb)
            let d = if parallel: w.tryStepParallel(dt, pool, lowThresholds()) else: w.tryStep(dt)
            checkpoint "wind attachment " & $attachment & ": " & describe(d)
            check d.phase == npCallback and d.fault == nfNonFinite and d.subsystem == nsCallback
            check int(d.index) == attachment
            check txt(d.field) == "wind"
            check txt(d.component) == ["x", "y", "z"][attachment]
            check w.isNumericallyFaulted()
      # Strict wind failure raises; arbitrary user exceptions propagate unchanged.
      block:
        var w = scene[T]("aero")
        var cb = CbData[T](value: T(NaN))
        attachWind(w, addr cb)
        expect NumericalError:
          w.step(dt)
        var u = scene[T]("aero")
        var ex = CbData[T](value: T(1), raiseUser: true)
        attachWind(u, addr ex)
        expect IOError:
          u.step(dt)

      let big = parallelScene[T]()
      for large in [false, true]:
        for v in badValues[T]():
          for parallel in [false, true]:
            var w = if large: big else: coreScene[T]("rigid")
            var cb = CbData[T](value: v)
            attachFriction(w, addr cb)
            let d = if parallel: w.tryStepParallel(dt, pool) else: w.tryStep(dt)
            check d.phase == npCallback and d.subsystem == nsCallback
            check txt(d.field) == "pairFrictionOverride"
            check d.index >= 0 and d.subIndex >= 0
            if d.index >= 0 and int(d.index) < w.arena.len:
              check d.handle == packBodyHandle(w.arena.sims[int(d.index)].handle)
            check cb.calls.load() > 0
            check w.isNumericallyFaulted()

        for v in [T(-1), T(0.5)]:
          var hashes: seq[string]
          for policy in [npStrict, npLegacyOff]:
            for parallel in [false, true]:
              var w = if large: big else: coreScene[T]("rigid")
              var cb = CbData[T](value: v)
              if large and parallel: cb.mode = 2
              attachFriction(w, addr cb)
              var ok = true
              for _ in 0 ..< 2:
                let d = if parallel: w.tryStepParallel(dt, pool) else: w.tryStep(dt)
                ok = ok and d.isOk
              check ok
              check cb.calls.load() > 0
              if large and parallel:
                check cb.workerCalls.load() >= 1
              hashes.add $toHex(worldStateHash(w))
          var allSame = true
          for x in hashes:
            if x != hashes[0]: allSame = false
          check allSame

      # Warm up once so both layers of the stacks are in contact in float32 too;
      # the cold float32 scene otherwise reports only ground contacts (index 0).
      var settled = big
      check settled.tryStep(dt).isOk
      var serialPlans: seq[NumericalDiagnostic]
      var first = default(NumericalDiagnostic)
      var have = false
      for repeat in 0 ..< 3:
        var a = settled
        var b = settled
        var ca = CbData[T](value: T(NaN), mode: 1)
        var cb = CbData[T](value: T(NaN), mode: 1)
        attachFriction(a, addr ca)
        attachFriction(b, addr cb)
        let da = a.tryStep(dt)
        let db = b.tryStepParallel(dt, pool)
        check da.phase == npCallback
        check da == db
        check int(da.index) >= 100
        if have: check da == first
        else:
          first = da
          have = true
        serialPlans.add da
      check serialPlans.len == 3
      pool.shutdown()

    test "S67-8 static geometry registration and later edits":
      let dt = T(1) / T(60)
      var rejected = 0
      var later = 0
      for v in badValues[T]():
        for kind in 0 .. 2:
          var w = initWorld[T]()
          var d = default(NumericalDiagnostic)
          try:
            case kind
            of 0:
              var mesh = smallHeightField[T]().toStaticTriMesh()
              mesh.verts[0].x = v
              discard w.createStaticTriMeshBody(mesh)
            of 1:
              var hf = smallHeightField[T]()
              hf.heights[3] = v
              discard w.createHeightFieldBody(hf)
            else:
              var c = compoundFixture(T(0.3))
              c.compound.children[0].shape.convexRadius = v
              discard w.createCompoundBody(c, btDynamic, zeroVec3[T]())
            discard v
          except NumericalError as e:
            d = e.diagnostic
          if d.phase == npApi and not d.isOk: inc rejected
          check d.phase == npApi and not d.isOk
          check w.arena.len == 0
          check w.staticMeshes.len == 0 and w.heightFields.len == 0 and w.compounds.len == 0

      for kind in 0 .. 2:
        for append in [false, true]:
          var w = initWorld[T]()
          let hf = smallHeightField[T]()
          case kind
          of 0: discard w.createStaticTriMeshBody(hf.toStaticTriMesh())
          of 1: discard w.createHeightFieldBody(hf)
          else: discard w.createCompoundBody(compoundFixture(T(0.3)), btDynamic, zeroVec3[T]())
          check w.tryStep(dt).isOk
          var idx = 0
          if append:
            idx = 1
            case kind
            of 0: w.staticMeshes.add(w.staticMeshes[0])
            of 1: w.heightFields.add(w.heightFields[0])
            else: w.compounds.add(w.compounds[0])
          var old = T(0)
          case kind
          of 0:
            old = w.staticMeshes[idx].verts[0].y
            w.staticMeshes[idx].verts[0].y = T(NaN)
          of 1:
            old = w.heightFields[idx].heights[0]
            w.heightFields[idx].heights[0] = T(Inf)
          else:
            old = w.compounds[idx].children[1].localXf.translation.x
            w.compounds[idx].children[1].localXf.translation.x = T(NegInf)
          if not append: w.markStaticGeometryDirty()
          let before = captureWorld(w)
          let d = w.tryStep(dt)
          check d.phase == npPreStep and d.fault == nfNonFinite
          check int(d.index) == idx
          check d.subsystem == [nsStaticMesh, nsHeightField, nsCompound][kind]
          if kind == 2:
            check txt(d.field) == "children" and d.subIndex == 1
          check captureWorld(w) == before
          if not d.isOk: inc later
          check not w.tryStep(dt).isOk
          check not w.revalidateStaticGeometry().isOk
          case kind
          of 0: w.staticMeshes[idx].verts[0].y = old
          of 1: w.heightFields[idx].heights[0] = old
          else: w.compounds[idx].children[1].localXf.translation.x = old
          check w.revalidateStaticGeometry().isOk
          check w.tryStep(dt).isOk
      check rejected == 9
      check later == 6

    test "S67-9 compatibility, snapshots and determinism":
      var pool = initForkJoinPool(4)
      const golden = when sizeof(T) == 4: goldenScenes32 else: goldenScenes64
      var matched = 0
      for (name, serialGolden, parallelGolden) in golden:
        for policy in [npStrict, npSkipReported, npLegacyOff]:
          var a = makeScene[T](name)
          var b = a
          a.setNumericalPolicy(policy)
          b.setNumericalPolicy(policy)
          var ok = true
          for _ in 0 ..< 12:
            let da = a.tryStep(dtOf[T](name))
            let db = b.tryStepParallel(dtOf[T](name), pool)
            ok = ok and da.isOk and db.isOk
          let sameA = digest(a) == serialGolden
          let sameB = digest(b) == parallelGolden
          if not (ok and sameA and sameB):
            checkpoint name & " " & $policy & " serial=" & digest(a) & " expected=" & serialGolden &
              " parallel=" & digest(b) & " diag=" & describe(a.lastNumericalDiagnostic())
          check ok and sameA and sameB
          if ok and sameA and sameB: inc matched
      check matched == 60

      let dt = T(1) / T(60)
      # Empty granular system and existing finite negative conventions.
      block:
        var w = makeScene[T]("emptyGran")
        discard w.granularSystems[0].granularTimestep()
        for _ in 0 ..< 3: check w.tryStep(dt).isOk
        var o = scene[T]("ocean")
        check o.mooringSystem.lines[0].lineType.dampingBA == T(-0.05)
        check o.tryStep(dt).isOk

      block:
        var w = scene[T]("em")
        w.emSystem.particles[0].qOverM = T(1.75882001076e11)
        let d = w.checkWorldFinite(T(1e-12))
        check d.isOk
        check w.tryStep(T(1e-12)).isOk

      block:
        var w = scene[T]("gran")
        w.granularSystems[0].materials[0].youngs = T(2.1e11)
        check w.checkWorldFinite(T(1) / T(2000)).isOk
        check w.tryStep(T(1) / T(2000)).isOk

      for (radius, mu) in [(1.0e6, 1.0e8), (6.771e6, 3.986004418e14), (1.496e11, 1.32712440018e20)]:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        cfg.substeps = 1
        var w = initWorld[T](cfg)
        w.orbitalSystem.addCentralBody(mu = T(mu))
        var bd = defaultBodyDef(sphereShape(T(1)), btDynamic, pos = vec3(T(radius), T(0), T(0)), mass = T(10))
        bd.linVel = vec3(T(0), sqrt(T(mu) / T(radius)), T(0))
        let h = w.createBody(bd)
        w.orbitalSystem.addSpacecraft(h)
        let odt = if radius > 1e10: T(60) else: T(1)
        var legacy = w
        legacy.setNumericalPolicy(npLegacyOff)
        for _ in 0 ..< 5:
          check w.checkWorldFinite(odt).isOk
          let d = w.tryStep(odt)
          legacy.step(odt)
          if not d.isOk:
            checkpoint "orbital scale " & $radius & ": " & describe(d)
          check d.isOk
        check worldStateHash(w) == worldStateHash(legacy)

      # Policy changes do not affect bytes or hashes; a finite change does.
      var w = coreScene[T]("rigid")
      w.step(dt)
      let saved = saveWorldBytes(w)
      check saved.error == seOk
      let hash0 = worldStateHash(w)
      for policy in [npSkipReported, npLegacyOff, npStrict]:
        w.setNumericalPolicy(policy)
        check saveWorldBytes(w).data == saved.data
        check worldStateHash(w) == hash0
      var changed = w
      changed.arena.sims[3].pos.x += T(1)
      check worldStateHash(changed) != hash0

      # Refuse to save non-finite data without changing destinations.
      var checkpointData = initWorldCheckpoint[T]()
      check w.saveCheckpoint(checkpointData) == seOk
      let previousCheckpoint = @(checkpointData.checkpointBytes())
      var bad = w
      bad.arena.sims[1].pos.x = T(NaN)
      var dst = @[1'u8, 2'u8, 3'u8]
      check saveWorldBytesInto(bad, dst) == seNonFiniteValue
      check dst == @[1'u8, 2'u8, 3'u8]
      check saveWorldBytes(bad, allowPartial = true).error == seNonFiniteValue
      check bad.saveCheckpoint(checkpointData, allowPartial = true) == seNonFiniteValue
      check @(checkpointData.checkpointBytes()) == previousCheckpoint

      # Legacy saving retains the previous behavior for an unlatched world.
      var legacyBad = bad
      legacyBad.setNumericalPolicy(npLegacyOff)
      check saveWorldBytes(legacyBad).error == seOk

      # Faulted worlds with finite serialized data cannot be saved either.
      block:
        var aero = freeBodyWorld[T](true)
        check not aero.tryStep(T(1)).isOk
        check saveWorldBytes(aero).error == seNonFiniteValue
        aero.arena.sims[0].pos = zeroVec3[T]()
        aero.arena.sims[0].force = zeroVec3[T]()
        aero.arena.sims[0].torque = zeroVec3[T]()
        aero.arena.states[0].linVel = zeroVec3[T]()
        aero.arena.states[0].angVel = zeroVec3[T]()
        let whole = saveWorldBytes(aero)
        check whole.error in {seNonFiniteValue, seInconsistentState}

      # A latched callback fault can leave all serialized values finite.
      block:
        var a = scene[T]("aero")
        var cb = CbData[T](value: T(NaN))
        attachWind(a, addr cb)
        check a.tryStep(dt).phase == npCallback
        a.aeroSystem.setWind(nil)
        a.aeroSystem.windId = w.aeroSystem.windId
        let s = saveWorldBytes(a, allowPartial = true)
        check s.error in {seInconsistentState, seNonFiniteValue}

      # Failed restore preserves the latched fault; successful restore preserves policy.
      var faulted = freeBodyWorld[T](true)
      faulted.setNumericalPolicy(npSkipReported)
      let fault = faulted.tryStep(T(1))
      check faulted.isNumericallyFaulted()
      var corrupt = saved.data
      corrupt[0] = corrupt[0] xor 0xFF'u8
      let beforeFailed = captureWorld(faulted)
      check restoreWorldBytes(faulted, corrupt) != seOk
      check faulted.isNumericallyFaulted()
      check faulted.lastNumericalDiagnostic() == fault
      check captureWorld(faulted) == beforeFailed

      check restoreWorldBytes(faulted, saved.data) == seOk
      check not faulted.isNumericallyFaulted()
      check faulted.lastNumericalDiagnostic().isOk
      check faulted.numericalConfig().policy == npSkipReported
      check saveWorldBytes(faulted).data == saved.data
      let loaded = loadWorldBytes[T](saved.data)
      check loaded.error == seOk
      check loaded.world.numericalConfig().policy == npStrict

      # Restoring without static geometry retains the destination dirty flag.
      block:
        var t = scene[T]("heightfield")
        let noStatic = saveWorldBytes(t, flags = {})
        check noStatic.error == seOk
        t.heightFields[0].heights[0] = T(NaN)
        t.markStaticGeometryDirty()
        check restoreWorldBytes(t, noStatic.data) == seOk
        let d = t.tryStep(dt)
        check d.phase == npPreStep and d.subsystem == nsHeightField
        check restoreWorldBytes(t, saveWorldBytes(w).data) == seOk
        check t.tryStep(dt).isOk
      pool.shutdown()

    test "S67-10 no steady-state allocations":
      when not defined(nimAllocStats):
        check false
        checkpoint "S67-10 requires -d:nimAllocStats"
      for name in ["empty", "spheres1000", "contacts256", "mpm216", "euler"]:
        var strict = makeScene[T](name)
        var legacy = makeScene[T](name)
        legacy.setNumericalPolicy(npLegacyOff)
        let dt = dtOf[T](name)
        for _ in 0 ..< 10:
          strict.step(dt)
          legacy.step(dt)
        let a = measureAllocDelta:
          for _ in 0 ..< 20: strict.step(dt)
        let b = measureAllocDelta:
          for _ in 0 ..< 20: legacy.step(dt)
        var faults = 0
        let scans = measureAllocDelta:
          for _ in 0 ..< 100:
            if not strict.checkWorldFinite(dt, npPreStep).isOk: inc faults
            if not strict.checkWorldFinite(dt, npPostStep).isOk: inc faults
        echo "  [S67-10 ", lbl, "] ", name, " strict=", a.allocs, " legacy=", b.allocs,
          " scans=", scans.allocs
        check a.allocs == 0
        check a.allocs == b.allocs
        check scans.allocs == 0
        check faults == 0

proc sweepWorld[T: SomeFloat](target: int): PhysicsWorld[T] =
  const scenes = ["rigid", "rigid", "rigid", "rigid", "joint", "art", "gran", "gran", "mpm",
                  "euler", "rod", "em", "aero", "vehicle", "orbital", "ocean", "ocean",
                  "propulsion", "fracture"]
  scene[T](scenes[target])

func sweepPath(target, axis: int): string =
  let a = ["x", "y", "z"][axis]
  case target
  of 0: "cfg.gravity." & a
  of 1: "arena.sims[1].pos." & a
  of 2: "arena.states[1].linVel." & a
  of 3: "arena.sims[1].rot." & a
  of 4: "joints[0].def.restLength"
  of 5: "articulations[0].fExt[1].lin." & a
  of 6: "granularSystems[0].vel[0]." & a
  of 7: "granularSystems[0].radius[0]"
  of 8: "mpmSystems[0].core.particles[0].pos." & a
  of 9: "eulerianFluids[0].u[200]"
  of 10: "cosseratRods[1].core.pos[2]." & a
  of 11: "emSystem.particles[0].vel." & a
  of 12: "aeroSystem.attachments[0].incidence"
  of 13: "vehicleSystem.vehicles[0].controls.throttle"
  of 14: "orbitalSystem.centrals[0].mu"
  of 15: "marineSystem.env.waterY"
  of 16: "mooringSystem.env.current." & a
  of 17: "propulsionSystem.propellers[0].rps"
  else: "fractureSystem.bodies[0].desc.impulseThreshold"

proc sweepCase[T: SomeFloat](target: int; value: T; axis: int; order: SolveOrder;
                             sleeping, parallel: bool): string =
  var w = sweepWorld[T](target)
  w.cfg.solveOrder = order
  w.cfg.enableSleeping = sleeping
  discard putPath(w, sweepPath(target, axis), value)
  let dt = if target in {6, 7}: T(1) / T(2000) else: T(1) / T(60)
  var pool: ForkJoinPool
  if parallel: pool = initForkJoinPool(4)
  try:
    var reported = false
    for k in 1 .. 5:
      let d = if parallel: w.tryStepParallel(dt, pool, lowThresholds()) else: w.tryStep(dt)
      if not d.isOk:
        reported = true
        result.add "fault " & $k & " " & describe(d)
        break
      if not worldObservedFinite(w):
        result = "FAIL successful step left non-finite state at " & $k
        break
      result.add "ok" & $toHex(worldStateHash(w)) & ";"
    if result.len > 0 and not result.startsWith("FAIL"):
      if classify(value) in {fcNan, fcInf, fcNegInf} and not reported:
        result = "FAIL non-finite injection was not reported"
  finally:
    if parallel: pool.shutdown()

proc scaleWorld[T: SomeFloat](scale: T): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81) * scale, T(0))
  cfg.substeps = 2
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(30) * scale, T(0.5) * scale, T(30) * scale),
                                 vec3(T(0), T(-0.5) * scale, T(0)))
  discard result.createBoxBody(vec3(T(0.3) * scale, T(0.3) * scale, T(0.3) * scale),
                               vec3(T(0), T(0.3) * scale, T(0)), mass = T(1))

proc isolated(body: proc (): string): string =
  when defined(linux):
    var fds: array[0 .. 1, cint]
    doAssert posix.pipe(fds) == 0
    flushFile(stdout)
    let pid = fork()
    doAssert pid >= 0
    if pid == 0:
      discard posix.close(fds[0])
      discard alarm(5)
      var msg = ""
      try:
        msg = body()
      except CatchableError as e:
        msg = "FAIL exception " & $e.name & ": " & e.msg
      except Defect as e:
        msg = "FAIL defect " & $e.name & ": " & e.msg
      if msg.len > 0:
        var written = 0
        while written < msg.len:
          let n = posix.write(fds[1], addr msg[written], msg.len - written)
          if n <= 0: break
          written += n
      cExit(0)
    discard posix.close(fds[1])
    var buf: array[4096, char]
    while true:
      let n = posix.read(fds[0], addr buf[0], buf.len)
      if n <= 0: break
      for i in 0 ..< n: result.add buf[i]
    discard posix.close(fds[0])
    var status: cint
    discard waitpid(pid, status, 0)
    if WIFSIGNALED(status):
      let sig = WTERMSIG(status)
      result = if sig == SIGALRM: "FAIL timeout" else: "FAIL signal " & $sig
    elif WIFEXITED(status) and WEXITSTATUS(status) != 0:
      result = "FAIL child exit " & $WEXITSTATUS(status)
    elif result.len == 0:
      result = "FAIL child returned no result"
  else:
    result = body()

proc sweepDetached[T: SomeFloat](target: int; value: T; axis: int; order: SolveOrder;
                                 sleeping, parallel: bool): string =
  isolated(proc (): string = sweepCase[T](target, value, axis, order, sleeping, parallel))

proc scaleCase[T: SomeFloat](scale: T): string =
  var w = scaleWorld[T](scale)
  let dt = T(1) / T(60)
  for k in 1 .. 10:
    let d = w.tryStep(dt)
    if not d.isOk:
      return "FAIL scale control " & $scale & " step " & $k & ": " & describe(d)
    if not worldObservedFinite(w):
      return "FAIL scale control non-finite"
  "PASS"

proc scaleReject[T: SomeFloat](scale: T; axis, field: int; value: T): string =
  var w = scaleWorld[T](scale)
  let a = ["x", "y", "z"][axis]
  let path = case field
    of 0: "arena.sims[1].pos." & a
    of 1: "arena.states[1].linVel." & a
    else: "arena.states[1].angVel." & a
  discard putPath(w, path, value)
  let before = captureWorld(w)
  let d = w.tryStep(T(1) / T(60))
  let expected = ["pos", "linVel", "angVel"][field]
  if d.phase == npPreStep and d.subsystem == nsBody and d.index == 1 and txt(d.field) == expected and
     captureWorld(w) == before:
    return "PASS"
  "FAIL scale rejection: " & describe(d)

template runSweep[T: SomeFloat](lbl: string) =
  suite "Slice 67 adversarial sweep (" & lbl & ")":
    test "S67-4 266 isolated subsystem injections":
      var rng = initRand(0x6700266)
      let values = [T(NaN), T(Inf), T(NegInf), T(0), -T(0), tinyFinite[T](),
                    T(1e6), T(-1e6), T(1e20), T(-1e20), T(1e30), T(-1e30),
                    maxFinite[T](), -maxFinite[T]()]
      let orders = [soCanonical, soColoredScalar, soColoredSimd]
      var cases = 0
      var parallelCases = 0
      var failures = 0
      for target in 0 ..< 19:
        for value in values:
          let axis = rng.rand(2)
          let order = orders[rng.rand(2)]
          let sleeping = cases mod 2 == 0
          inc cases
          let serial = sweepDetached[T](target, value, axis, order, sleeping, false)
          var ok = not serial.startsWith("FAIL")
          var parallel = ""
          if target <= 7:
            inc parallelCases
            parallel = sweepDetached[T](target, value, axis, order, sleeping, true)
            if parallel != serial: ok = false
          if not ok:
            inc failures
            checkpoint "target=" & sweepPath(target, axis) & " value=" & $value &
              " order=" & $order & " sleeping=" & $sleeping & "\nserial: " & serial &
              "\nparallel: " & parallel
      echo "  [S67-4 ", lbl, "] ", cases, " serial cases, ", parallelCases,
        " parallel cases, ", failures, " failures"
      check cases == 266
      check failures == 0

    test "S67-4 rigid scale matrix":
      var rejections = 0
      var controls = 0
      for scale in [T(1e-6), T(1), T(1e6)]:
        let s = scale
        for axis in 0 .. 2:
          for field in 0 .. 2:
            for value in badValues[T]():
              let ax = axis
              let fi = field
              let va = value
              let r = isolated(proc (): string = scaleReject[T](s, ax, fi, va))
              if r == "PASS": inc rejections
              else: checkpoint r
        let r = isolated(proc (): string = scaleCase[T](s))
        if r == "PASS": inc controls
        else: checkpoint r
      check rejections == 81
      check controls == 3

    test "S67-4 extreme time steps":
      let limited = isolated(proc (): string =
        var w = parallelScene[T]()
        var c = defaultNumericalConfig[T]()
        c.maxDt = T(1)
        w.setNumericalConfig(c)
        var cb = CbData[T](value: T(0.5))
        attachFriction(w, addr cb)
        let before = captureWorld(w)
        let d = w.tryStep(T(1e20))
        if d.phase == npPreStep and d.fault == nfOutOfRange and d.subsystem == nsTime and
           cb.calls.load() == 0 and captureWorld(w) == before:
          return "PASS"
        "FAIL maxDt: " & describe(d))
      checkpoint limited
      check limited == "PASS"

      for parallel in [false, true]:
        let par = parallel
        let r = isolated(proc (): string =
          var w = initWorld[T]()
          discard w.createSphereBody(T(0.3), vec3(T(0), T(1), T(0)), mass = T(1))
          discard w.createSphereBody(T(0.3), vec3(T(0.4), T(1), T(0)), mass = T(1))
          var pool: ForkJoinPool
          if par: pool = initForkJoinPool(4)
          try:
            for _ in 0 ..< 3:
              let d = if par: w.tryStepParallel(T(1e30), pool, lowThresholds())
                      else: w.tryStep(T(1e30))
              if not d.isOk: return "reported " & describe(d)
              if not worldObservedFinite(w): return "FAIL non-finite state without diagnostic"
            return "finite"
          finally:
            if par: pool.shutdown())
        checkpoint r
        check not r.startsWith("FAIL")
