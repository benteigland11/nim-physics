## Slice 61 Slot 1 probe (Cycle 241): read-before-write poisoning for ORBT/VEHI/FRAC field classification.
## Ephemeral: nim c -r -d:release --hints:off --path:src vault/prototypes/slice61_snapshot_field_probe.nim
import std/[strutils, math]
import nim_physics

proc buildVeh[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 2
  var sc = defaultSleepConfig[T]()
  sc.timeBeforeSleep = T(1e9)
  result = initWorld[T](cfg, sc)
  discard result.createBody(defaultBodyDef[T](boxShape(vec3(T(200), T(1), T(200))), btStatic, pos = vec3(T(0), T(-1), T(0))))
  let v0 = result.makeFourWheelVehicle(vec3(T(0), T(0.89), T(0)), mass = T(1500), arbK = T(12000))
  var c0 = result.vehicleSystem.vehicles[int(v0)].controls
  c0.throttle = T(0.6); c0.steerAngle = T(0.08)
  result.setVehicleControls(v0, c0)

proc buildOrb[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 2
  var sc = defaultSleepConfig[T]()
  sc.timeBeforeSleep = T(1e9)
  result = initWorld[T](cfg, sc)
  let mu = T(100000)
  result.orbitalSystem.addCentralBody(mu = mu, poleAxis = vec3(T(0), T(0), T(1)),
    omegaVec = vec3(T(0), T(0), T(0.01)), rEq = T(90), j2 = T(1e-3),
    atmoRefRadius = T(95), atmoRho0 = T(1e-3), atmoScaleHeight = T(10))
  for i in 0 ..< 3:
    let r = T(100) + T(i) * T(3)
    var bd = defaultBodyDef[T](sphereShape(T(0.5)), btDynamic, pos = vec3(r, T(0), T(i) * T(0.5)), mass = T(10) + T(i))
    bd.linVel = vec3(T(0), sqrt(mu / r), T(0))
    bd.linDamping = T(0); bd.angDamping = T(0)
    let h = result.createBody(bd)
    result.orbitalSystem.addNBodyMember(h)
    if i == 0:
      result.orbitalSystem.addSpacecraft(h, enableGravityGradient = true, dragAreaCd = T(2),
        thruster = OrbitalThruster[T](active: true, dirLocal: vec3(T(0), T(1), T(0)), dryMass: T(6),
          propellantMass: T(4), mdot: T(0.01), exhaustVel: T(300), scaleInertiaWithMass: true))
  result.orbitalSystem.nbodyG = T(1)
  result.orbitalSystem.nbodyEps = T(0.1)
  result.orbitalSystem.nbodyMode = onbBarnesHut
  result.orbitalSystem.nbodyTheta = T(0.5)
  result.orbitalSystem.nbodyUseQuadrupole = true

proc buildFrac[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[T](cfg = cfg, initialBodyCap = 64)
  let blockH = result.createBody(BodyDef[T](kind: btDynamic, pos: zeroVec3[T](), rot: identityQuat[T](),
    mass: T(100), shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))), friction: T(0.4), restitution: T(0.3), gravityScale: T(1)))
  var d = defaultBrittleBodyDesc[T](impulseThreshold = T(40), fragmentCount = 12, density = T(100))
  d.fractureToughnessGc = T(20); d.blastSpeed = T(1.5); d.maxGeneration = 2; d.skinInset = T(0)
  d.cooldownSteps = 30
  discard result.registerBrittleBody(blockH, d)
  discard result.createBody(BodyDef[T](kind: btDynamic, pos: vec3(T(-0.92), T(0.08), T(0.05)), rot: identityQuat[T](),
    linVel: vec3(T(20), T(0), T(0)), mass: T(10), shape: sphereShape(T(0.25)), friction: T(0.4), restitution: T(0.3), gravityScale: T(1)))

var surprises = 0
template poisonCase(T: typedesc; builder: untyped; warm: int; name: string; expectSame: bool; body: untyped) =
  block:
    var a = builder[T]()
    let dt = T(1) / T(60)
    for _ in 0 ..< warm: a.step(dt)
    var b {.inject.} = a
    body
    for _ in 0 ..< 120:
      a.step(dt); b.step(dt)
    let same = worldStateHash(a) == worldStateHash(b)
    let verdict = if same: "DERIVED" else: "STATE"
    if same != expectSame: inc surprises
    echo "  [" & $T & "] " & alignLeft(name, 48) & " -> " & alignLeft(verdict, 8) & (if same == expectSame: "" else: " SURPRISE")

proc run(T: typedesc) =
  let nanT = T(NaN)
  echo "VEHI (warm 60)"
  poisonCase(T, buildVeh, 60, "CONTROL wheel omega += 1", false):
    for s in b.vehicleSystem.vehicles[0].states.mitems: s.omega += T(1)
  poisonCase(T, buildVeh, 60, "compression += 1e-3", false):
    for s in b.vehicleSystem.vehicles[0].states.mitems: s.compression += T(1e-3)
  poisonCase(T, buildVeh, 60, "inContact = false", false):
    for s in b.vehicleSystem.vehicles[0].states.mitems: s.inContact = false
  poisonCase(T, buildVeh, 60, "transient.u/v += 1e-2", false):
    for s in b.vehicleSystem.vehicles[0].states.mitems: (s.transient.u += T(1e-2); s.transient.v += T(1e-2))
  poisonCase(T, buildVeh, 60, "spinAngle += 0.1", false):
    for s in b.vehicleSystem.vehicles[0].states.mitems: s.spinAngle += T(0.1)
  poisonCase(T, buildVeh, 60, "controls.throttle += 0.1", false):
    b.vehicleSystem.vehicles[0].controls.throttle += T(0.1)
  poisonCase(T, buildVeh, 60, "time += 1", false):
    b.vehicleSystem.time += T(1)
  poisonCase(T, buildVeh, 60, "compressionVel = NaN", true):
    for s in b.vehicleSystem.vehicles[0].states.mitems: s.compressionVel = nanT
  poisonCase(T, buildVeh, 60, "suspForce/normalLoad/fx/fy/mz = NaN", true):
    for s in b.vehicleSystem.vehicles[0].states.mitems:
      s.suspForce = nanT; s.normalLoad = nanT; s.fx = nanT; s.fy = nanT; s.mz = nanT
  poisonCase(T, buildVeh, 60, "contactPoint/Normal = NaN", true):
    for s in b.vehicleSystem.vehicles[0].states.mitems: (s.contactPoint = vec3(nanT, nanT, nanT); s.contactNormal = vec3(nanT, nanT, nanT))
  poisonCase(T, buildVeh, 60, "groundBody=Invalid, groundDenseIdx=-1", true):
    for s in b.vehicleSystem.vehicles[0].states.mitems: (s.groundBody = InvalidBodyHandle; s.groundDenseIdx = -1'i32)
  poisonCase(T, buildVeh, 60, "steerAngle += 0.1", true):
    for s in b.vehicleSystem.vehicles[0].states.mitems: s.steerAngle += T(0.1)
  poisonCase(T, buildVeh, 60, "sinkage = NaN (no soil)", true):
    for s in b.vehicleSystem.vehicles[0].states.mitems: s.sinkage = nanT
  echo "ORBT (warm 60, Barnes-Hut, J2, drag, thruster burning)"
  poisonCase(T, buildOrb, 60, "CONTROL propellantMass *= 0.5", false):
    b.orbitalSystem.spacecraft[0].thruster.propellantMass *= T(0.5)
  poisonCase(T, buildOrb, 60, "time += 1", false):
    b.orbitalSystem.time += T(1)
  poisonCase(T, buildOrb, 60, "thruster.active = false", false):
    b.orbitalSystem.spacecraft[0].thruster.active = false
  poisonCase(T, buildOrb, 60, "fixed central pos += 1e-3", false):
    b.orbitalSystem.centrals[0].pos.x += T(1e-3)
  poisonCase(T, buildOrb, 60, "scratchPos/Acc/Mass = NaN", true):
    for p in b.orbitalSystem.scratchPos.mitems: p = default(typeof(p))
    for m in b.orbitalSystem.scratchMass.mitems: m = nanT
    for p in b.orbitalSystem.scratchAcc.mitems: p = default(typeof(p))
  poisonCase(T, buildOrb, 60, "scratchDenseIdx = -7", true):
    for x in b.orbitalSystem.scratchDenseIdx.mitems: x = -7'i32
  poisonCase(T, buildOrb, 60, "bhTree = default", true):
    b.orbitalSystem.bhTree = default(typeof(b.orbitalSystem.bhTree))
  poisonCase(T, buildOrb, 60, "nbodyBodies reversed (order)", true):
    let n = b.orbitalSystem.nbodyBodies.len
    for i in 0 ..< n div 2: swap(b.orbitalSystem.nbodyBodies[i], b.orbitalSystem.nbodyBodies[n - 1 - i])
  block hashGap:
    var a = buildOrb[T]()
    for _ in 0 ..< 10: a.step(T(1) / T(60))
    var b = a
    b.orbitalSystem.nbodyBodies[2] = b.orbitalSystem.nbodyBodies[1]  # membership changed, len same
    var c = a
    c.orbitalSystem.centrals[0].atmoRho0 *= T(2)
    echo "  [" & $T & "] HASH GAP nbody membership changed, hash equal at t0: " & $(worldStateHash(a) == worldStateHash(b))
    echo "  [" & $T & "] HASH GAP atmoRho0 doubled, hash equal at t0:        " & $(worldStateHash(a) == worldStateHash(c))
  echo "FRAC"
  poisonCase(T, buildFrac, 0, "nextSeed += 1 (pre-impact)", false):
    b.fractureSystem.nextSeed += 1
  poisonCase(T, buildFrac, 0, "totalEvents += 1 (pre-impact)", false):
    b.fractureSystem.totalEvents += 1
  poisonCase(T, buildFrac, 0, "scratch = default (pre-impact)", true):
    b.fractureSystem.scratch = default(typeof(b.fractureSystem.scratch))
  poisonCase(T, buildFrac, 0, "bodies[0].active = false (pre-impact)", false):
    b.fractureSystem.bodies[0].active = false
  block frInfo:
    var w = buildFrac[T]()
    var evStep = -1
    for s in 0 ..< 60:
      w.step(T(1) / T(60))
      if evStep < 0 and w.fractureEvents.len > 0: evStep = s
    var nv, nf, nfv, maxV, maxF = 0
    for e in w.fractureSystem.bodies:
      nv += e.desc.poly.vertices.len; nf += e.desc.poly.faces.len
      maxV = max(maxV, e.desc.poly.vertices.len); maxF = max(maxF, e.desc.poly.faces.len)
      for f in e.desc.poly.faces: nfv += f.verts.len
    echo "  [" & $T & "] first event step=" & $evStep & " entries=" & $w.fractureSystem.bodies.len &
      " totalEvents=" & $w.fractureSystem.totalEvents & " polyVerts=" & $nv & " faces=" & $nf &
      " faceIdx=" & $nfv & " maxV=" & $maxV & " maxF=" & $maxF &
      " estPolyBytes=" & $(nv * 3 * sizeof(T) + nf * 4 + nfv * 4)
  poisonCase(T, buildFrac, 20, "post-impact cooldownRemaining += 50", false):
    for e in b.fractureSystem.bodies.mitems: e.cooldownRemaining += 50
  poisonCase(T, buildFrac, 20, "post-impact generation += 1", false):
    for e in b.fractureSystem.bodies.mitems: e.generation += 1
  poisonCase(T, buildFrac, 20, "post-impact lastEvents.setLen(0)", true):
    b.fractureSystem.lastEvents.setLen(0)

run(float64)
run(float32)
echo "surprises=", surprises
