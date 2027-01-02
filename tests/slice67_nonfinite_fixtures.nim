## Slice 67 fixtures: finite subsystems, geometry and performance scenes.
import std/[math, strutils, random]
import nim_physics

when defined(f32):
  type R* = float32
else:
  type R* = float64

func boxI[T: SomeFloat](m, h: T): Mat3[T] =
  diagonalInertia(T(2) * m * h * h / T(3), T(2) * m * h * h / T(3), T(2) * m * h * h / T(3))

proc buildArt[T](): Articulation[T] =
  result = initArticulation[T](floatingBase = true, basePos = vec3(T(4), T(1.2), T(0)), baseRot = identityQuat[T]())
  var root = defaultArtLinkDef[T](-1'i32, ajFixed, T(2), boxI(T(2), T(0.15)))
  root.hasCollider = true
  root.shape = boxShape(vec3(T(0.15), T(0.15), T(0.15)))
  var prev = result.addLink(root)
  for i in 1 ..< 3:
    var d = defaultArtLinkDef[T](prev, ajRevolute, T(1), boxI(T(1), T(0.1)),
      xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.3), T(0))),
      axis = vec3(T(0), T(0), T(1)))
    d.hasCollider = true
    d.shape = boxShape(vec3(T(0.1), T(0.1), T(0.1)))
    prev = result.addLink(d)

proc sceneKind(c: string): string = c.split('.')[0]

type Handle*[T] = object
  w*: PhysicsWorld[T]
  h*: array[4, BodyHandle]


proc buildCore*[T](c: string; v: T): Handle[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 2
  cfg.enableSleeping = c == "rigid.sleeping_pos"
  result.w = initWorld[T](cfg)
  template w: untyped = result.w
  discard w.createStaticBox(vec3(T(30), T(0.5), T(30)), vec3(T(0), T(-0.5), T(0)))
  # dense 1: injected body; 2: touching neighbour; 3: far isolated body
  result.h[1] = w.createBoxBody(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(0), T(0.3), T(0)), mass = T(2))
  result.h[2] = w.createBoxBody(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(0.6), T(0.3), T(0)), mass = T(2))
  result.h[3] = w.createBoxBody(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(-20), T(0.3), T(20)), mass = T(2),
                                ccdEnabled = false)
  case c.sceneKind
  of "joint":
    discard w.addJoint(distanceJointDef[T](result.h[1], result.h[2], zeroVec3[T](), zeroVec3[T](), T(0.6)))
  of "art":
    discard w.addArticulation(buildArt[T]())
  of "gran":
    var gc = initGranularConfig[T]()
    gc.stiffnessScale = T(1e-4)
    var g = initGranularSystem[T](gc)
    let m = g.addGranularMaterial(initGranularMaterial(T(7e10), T(0.22), T(2500), T(0.6), T(0.4)))
    discard g.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
    for i in 0 ..< 4:
      discard g.addGrain(vec3(T(8) + T(0.019) * T(i), T(0.0099), T(0)), T(0.01), m)
    discard w.addGranularSystem(g)
  of "mpm":
    var mpm = initMlsMpmSystem[T](nx = 12'i32, ny = 12'i32, nz = 12'i32, h = T(0.05),
      origin = vec3(T(10), T(0), T(0)), gravity = vec3(T(0), T(-9.81), T(0)), maxSubsteps = 8'i32)
    let mi = mpm.addMpmMaterial(mpmElastic[T](T(2e4), T(0.3)))
    discard mpm.addMpmBox(vec3(T(10.2), T(0.1), T(0.2)), vec3(T(10.4), T(0.3), T(0.4)),
      zeroVec3[T](), T(1000), T(0.05), mi, snapCount = true)
    discard w.addMlsMpmSystem(mpm)
  of "euler":
    var ec = defaultEulerianConfig[T](8, 8, 8, T(0.2))
    ec.origin = vec3(T(10), T(0), T(0))
    ec.buoyAlpha = T(1)
    var f = initEulerianFluid[T](ec)
    f.addSmokeSphere(vec3(T(10.8), T(0.8), T(0.8)), T(0.4), T(1), T(1))
    discard w.addEulerianFluid(f)
  else: discard


proc noSleep[T: SomeFloat](): SleepConfig[T] =
  result = defaultSleepConfig[T]()
  result.timeBeforeSleep = T(1e9)

proc buildVehicle[T: SomeFloat](drop = T(0); twoCars = false; soil = false): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 2
  result = initWorld[T](cfg, noSleep[T]())
  let ground = result.createBody(defaultBodyDef[T](boxShape(vec3(T(200), T(1), T(200))), btStatic, pos = vec3(T(0), T(-1), T(0))))
  if soil:
    result.registerBodySoil(ground, drySandSoil[T]())
  let v0 = result.makeFourWheelVehicle(vec3(T(0), T(0.89) + drop, T(0)), mass = T(1500), arbK = T(12000))
  var c0 = result.vehicleSystem.vehicles[int(v0)].controls
  c0.throttle = T(0.6); c0.steerAngle = T(0.08)
  result.setVehicleControls(v0, c0)
  if twoCars:
    let v1 = result.makeFourWheelVehicle(vec3(T(-12), T(0.89), T(4)), mass = T(1500), arbK = T(8000), awd = true)
    var c1 = result.vehicleSystem.vehicles[int(v1)].controls
    c1.throttle = T(0.8); c1.steerAngle = T(-0.05)
    result.setVehicleControls(v1, c1)

proc buildOrbital[T: SomeFloat](mode: OrbitalNBodyMode = onbBarnesHut; burn = true;
                                drag = true; zonals = true): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 2
  result = initWorld[T](cfg, noSleep[T]())
  let mu = T(100000)
  result.orbitalSystem.addCentralBody(mu = mu, poleAxis = vec3(T(0), T(0), T(1)),
    omegaVec = vec3(T(0), T(0), T(0.01)), rEq = T(90),
    j2 = (if zonals: T(1e-3) else: T(0)), j3 = (if zonals: T(2e-4) else: T(0)),
    j4 = (if zonals: T(-1e-4) else: T(0)),
    atmoRefRadius = T(95), atmoRho0 = (if drag: T(1e-3) else: T(0)), atmoScaleHeight = T(10))
  for i in 0 ..< 3:
    let r = T(100) + T(i) * T(3)
    var bd = defaultBodyDef[T](sphereShape(T(0.5)), btDynamic, pos = vec3(r, T(0), T(i) * T(0.5)), mass = T(10) + T(i))
    bd.linVel = vec3(T(0), sqrt(mu / r), T(0))
    bd.linDamping = T(0); bd.angDamping = T(0)
    let h = result.createBody(bd)
    result.orbitalSystem.addNBodyMember(h)
    if i == 0:
      result.orbitalSystem.addSpacecraft(h, enableGravityGradient = true, dragAreaCd = T(2),
        thruster = OrbitalThruster[T](active: burn, dirLocal: vec3(T(0), T(1), T(0)), dryMass: T(6),
          propellantMass: T(4), mdot: T(2.0), exhaustVel: T(300), scaleInertiaWithMass: true))
  result.orbitalSystem.nbodyG = T(1)
  result.orbitalSystem.nbodyEps = T(0.1)
  result.orbitalSystem.nbodyMode = mode
  result.orbitalSystem.nbodyTheta = T(0.5)
  result.orbitalSystem.nbodyUseQuadrupole = true

proc buildCombined[T: SomeFloat](): PhysicsWorld[T] =
  ## Vehicle on soil + brittle block + marine body with propulsion.
  result = buildVehicle[T](soil = true)
  let blockH = result.createBody(BodyDef[T](kind: btDynamic, pos: vec3(T(30), T(0.5), T(30)), rot: identityQuat[T](),
    mass: T(100), shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))), friction: T(0.4), restitution: T(0.3)))
  var d = defaultBrittleBodyDesc[T](impulseThreshold = T(40.0), fragmentCount = 8, density = T(100))
  d.maxGeneration = 1
  discard result.registerBrittleBody(blockH, d)
  result.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
  let hullShape = boxShape(vec3(T(3), T(0.8), T(1.2)))
  var bDef = defaultBodyDef[T](hullShape, btDynamic, pos = vec3(T(0), T(0), T(60)), mass = T(8000))
  let boat = result.createBody(bDef)
  discard result.marineSystem.attachMarineBody(boat, hullPartFromShape(hullShape),
    addedMass = diagonalAddedMass[T](T(2000), T(6000), T(2000), T(3500), T(3500), T(3500)),
    hasAddedMass = true, useFroudeKrylov = true)
  discard result.attachPropeller(boat, vec3(T(-3), T(-0.5), T(0)), vec3(T(1), T(0), T(0)),
    T(0.6), T(0.3), T(0.2), T(-3),
    PropellerCurve[T](kind: pcQuadraticKT, k0: T(0.2931), k1: T(-0.2753), k2: T(-0.1385)))

# ---------------------------------------------------------------------------
# Parity driver
# ---------------------------------------------------------------------------
proc buildOcean[T: SomeFloat](nSeg = 24; rodElems = 16; hs = T(1.0); waves = true): tuple[w: PhysicsWorld[T], buoy: BodyHandle] =
  ## Scene (A): JONSWAP sea, 8,000 kg buoy with a heave Prony term and added
  ## mass, 4 lines x nSeg segments with seabed contact, 0.6 m/s current, a
  ## rodElems-segment Cosserat rod welded to the buoy and a clamped rod.
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
  w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
  if waves and hs > T(0):
    addDirectionalJonswapSpectrum(w.marineSystem.env, hs = hs, tp = T(6.5), gamma = T(3.3),
      nFreq = 12, nDir = 4, meanDirRad = T(0.2), spreadS = T(2.0))
  let buoyShape = boxShape(vec3(T(2), T(0.8), T(2)))
  var bDef = defaultBodyDef[T](buoyShape, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(8000))
  bDef.linDamping = T(0.05); bDef.angDamping = T(0.08)
  let buoy = w.createBody(bDef)
  let mIdx = w.marineSystem.attachMarineBody(buoy, hullPartFromShape(buoyShape),
    addedMass = diagonalAddedMass[T](T(2000), T(6000), T(2000), T(3500), T(3500), T(3500)),
    hasAddedMass = true, useFroudeKrylov = true,
    morison = MorisonParams[T](cdLin: T(0.2), cdQuad: T(0.8), cdAng: T(0.4), areaRef: T(4), lengthRef: T(4)))
  discard w.marineSystem.addPronyTerm(mIdx, 1, PronyTerm[T](alpha: T(0.9), beta: T(1.6), c: T(1400), s: T(300)))
  w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(30), seabedEnabled = true, useMarineEnv = true)
  w.setMooringCurrent(vec3(T(0.6), T(0), T(0.15)))
  var lt = defaultMoorLineType[T]()
  lt.diameter = T(0.08); lt.massPerLen = T(35); lt.ea = T(4.0e7); lt.dampingBA = T(-0.05)
  lt.cdNormal = T(1.6); lt.cdAxial = T(0.05); lt.caNormal = T(1); lt.caAxial = T(0)
  lt.seabedMuAxial = T(0.2); lt.seabedMuTransverse = T(0.5)
  for d in [vec3(T(1), T(0), T(0)), vec3(T(-1), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(-1))]:
    discard w.addMooringLine(lt, nSeg, T(65),
      moorFixed(vec3(d.x * T(52), T(-29.96), d.z * T(52))), moorBody(buoy, vec3(d.x * T(1.6), T(-0.5), d.z * T(1.6))))
  # Rod welded to the buoy top, hanging sideways/up from the deck.
  let segLen = T(1) / T(16)
  var wr = initStraightRod[T](rodElems, segLen * T(rodElems), T(0.02), T(1200), T(5.0e6), T(0.35),
    dir = vec3(T(0.3), T(1), T(0.1)), origin = vec3(T(0), T(0.8), T(0)), iterations = 16, damping = T(1.0))
  wr.attachWeld(0'i32, buoy, vec3(T(0), T(0.8), T(0)))
  discard w.addCosseratRod(wr)
  var rod = initStraightRod[T](16, T(1), T(0.02), T(1200), T(5.0e6), T(0.35), iterations = 24, damping = T(1.5))
  rod.clampNode(0)
  discard w.addCosseratRod(rod)
  (w, buoy)

proc buildRods[T: SomeFloat](): PhysicsWorld[T] =
  ## Scene (B): rsmScalarGS closed ring rod with self-collision plus a ground plane.
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 4
  var w = initWorld[T](cfg = cfg)
  var ring = initCircularRingRod[T](24, T(0.5), T(0.02), T(1200), T(1.0e6), T(0.35),
    zPerturb = T(0.05), solveMode = rsmScalarGS, friction = T(0.6))
  ring.addRodPlane(vec3(T(0), T(1), T(0)), T(-0.2), T(0.9))
  for k in 0 ..< ring.core.nNodes:
    ring.core.pos[k].y += T(0.6)
    ring.core.vel[k].x += T(0.4)
  discard w.addCosseratRod(ring)
  var open = initStraightRod[T](12, T(1.2), T(0.015), T(1200), T(2.0e6), T(0.35),
    dir = vec3(T(1), T(0), T(0)), origin = vec3(T(-0.6), T(0.3), T(0.8)), solveMode = rsmScalarGS)
  open.addRodPlane(vec3(T(0), T(1), T(0)), T(-0.2), T(0.3))
  discard w.addCosseratRod(open)
  w

# ---------------------------------------------------------------------------
# Gates
# ---------------------------------------------------------------------------
proc buildEm[T: SomeFloat](nParticles = 16): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  let dA = result.createBody(defaultBodyDef(sphereShape(T(0.3)), btDynamic, vec3(T(-1), T(0), T(0)), mass = T(1)))
  let dB = result.createBody(defaultBodyDef(sphereShape(T(0.3)), btDynamic, vec3(T(0.2), T(0.1), T(0)), mass = T(1)))
  discard result.addEmDipole(dA, vec3(T(0), T(2), T(0)))
  discard result.addEmDipole(dB, vec3(T(0.3), T(-2), T(0)))
  let lb = result.createBody(defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(0), T(2), T(0)), mass = T(2)))
  discard result.addEmCircularLoop(vec3(T(0), T(0), T(0)), vec3(T(0), T(1), T(0)), T(0.5), T(50), body = lb)
  discard result.addEmCircularLoop(vec3(T(0), T(-3), T(0)), vec3(T(0), T(1), T(0)), T(0.4), T(20))  # fixed coil
  result.emSystem.uniformB = vec3(T(0), T(0), T(0.5))
  result.emSystem.uniformE = vec3(T(0.1), T(0), T(0))
  for i in 0 ..< nParticles:
    let pk = if i mod 2 == 0: epBoris else: epHigueraCary
    discard result.addEmChargedParticle(vec3(T(5) + T(i) * T(0.1), T(0), T(0)), vec3(T(0), T(1) + T(i) * T(0.05), T(0.2)), T(2), pk)

proc gust[T: SomeFloat](p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  vec3(T(3) + T(2) * sin(T(0.7) * t + T(0.1) * p.x), T(0), T(0.5) * cos(t))

proc gustAlt[T: SomeFloat](p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  vec3(T(-2) + T(0.3) * cos(T(1.3) * t), T(0.2) * sin(t), T(0))

proc buildAero[T: SomeFloat](nTotal = 3; register = true): PhysicsWorld[T] =
  ## nTotal = total attachments (the base scene has 3: Wagner surface, rotor, sphere).
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.80665), T(0))
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  var pd = defaultBodyDef(boxShape(vec3(T(0.6), T(0.06), T(1.5))), btDynamic, vec3(T(0), T(500), T(0)), mass = T(10))
  pd.linVel = vec3(T(20), T(0), T(0))
  let plate = result.createBody(pd)
  let polar = AirfoilPolar[T](clAlpha: T(2.0 * PI), alphaZero: T(0), alphaStall: T(15.0 * PI / 180.0),
    cd0: T(0.01), cm0: T(0), aspectRatio: T(8), oswaldE: T(0.9))
  discard result.aeroSystem.addLiftingSurface(plate, span = T(3), chord = T(0.375), polar = polar, nStrips = 16,
    incidence = T(0.08), wagner = true, groundEffect = false)
  let rp = AirfoilPolar[T](clAlpha: T(2.0 * PI), alphaZero: T(0), alphaStall: T(14.0 * PI / 180.0),
    cd0: T(0.012), cm0: T(0), aspectRatio: T(1000), oswaldE: T(1))
  let rs = RotorSpec[T](numBlades: 2, radius: T(0.5), rHub: T(0.08), chord: T(0.05),
    theta0: T(10.0 * PI / 180.0), twist: T(0), polar: rp, nRadial: 8, nAzimuth: 16)
  let hb = result.createBody(defaultBodyDef(boxShape(vec3(T(0.2), T(0.1), T(0.2))), btDynamic, vec3(T(5), T(300), T(0)), mass = T(1.5)))
  if nTotal >= 2:
    discard result.aeroSystem.addRotor(hb, rs, omega = T(150))
  if nTotal >= 3:
    var sd = defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(-5), T(200), T(0)), mass = T(0.5))
    sd.linVel = vec3(T(8), T(0), T(0)); sd.angVel = vec3(T(0), T(0), T(30))
    let sb = result.createBody(sd)
    discard result.aeroSystem.addSphere(sb, radius = T(0.2), magnus = true)
  for i in 0 ..< nTotal - 3:
    var e = defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(-8) - T(i), T(150), T(2)), mass = T(0.5))
    e.linVel = vec3(T(6), T(0), T(0)); e.angVel = vec3(T(0), T(0), T(20))
    let b = result.createBody(e)
    discard result.aeroSystem.addSphere(b, radius = T(0.2), magnus = true)
  if register:
    discard result.registerWind("gust", gust[T])
    result.setWindByName("gust")
  else:
    result.aeroSystem.setWind(gust[T])

proc buildTerrain[T](kind: string; input: T; badInput = false): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 2
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  var hs = newSeq[T](25)
  if badInput and kind != "compound":
    hs[12] = input
  var hf = initHeightField[T](5, 5, T(1), T(1), hs, vec3(T(-2), T(0), T(-2)))
  case kind
  of "mesh":
    discard result.createStaticTriMeshBody(hf.toStaticTriMesh())
  of "heightfield":
    discard result.createHeightFieldBody(hf)
  of "compound":
    let r = if badInput: input else: T(0.3)
    let c = buildCompoundShape[T]([
      compoundChildInput(boxShape(vec3(T(0.3), T(0.3), T(0.3))), mass = T(1)),
      compoundChildInput(sphereShape(r), transform(identityQuat[T](), vec3(T(0.4), T(0), T(0))), mass = T(1))])
    discard result.createStaticBox(vec3(T(10), T(0.5), T(10)), vec3(T(0), T(-0.5), T(0)))
    discard result.createCompoundBody(c, btDynamic, vec3(T(0), T(0.35), T(0)))
    return
  else: discard
  discard result.createBoxBody(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(0), T(0.32), T(0)), mass = T(2))
  discard result.createSphereBody(T(0.3), vec3(T(1.1), T(0.32), T(1.1)), mass = T(1))

proc terrain*[T](kind: string): PhysicsWorld[T] = buildTerrain[T](kind, T(0))
proc terrainBad*[T](kind: string; v: T): PhysicsWorld[T] = buildTerrain[T](kind, v, true)

proc scene*[T](name: string): PhysicsWorld[T] =
  case name
  of "rod": result = buildRods[T]()
  of "ocean", "marine", "mooring":
    result = buildOcean[T](nSeg = 8, rodElems = 6).w
  of "em": result = buildEm[T](4)
  of "aero": result = buildAero[T]()
  of "vehicle": result = buildVehicle[T](soil = true)
  of "orbital": result = buildOrbital[T]()
  of "fracture":
    var cfg = defaultSolverConfig[T]()
    cfg.substeps = 2
    cfg.enableSleeping = false
    result = initWorld[T](cfg = cfg, initialBodyCap = 128)
    discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
    let slabH = result.createBody(BodyDef[T](kind: btDynamic, pos: vec3(T(0), T(1.0), T(0)),
      rot: identityQuat[T](), linVel: vec3(T(0), T(-6.0), T(0)),
      mass: T(12.8), shape: boxShape(vec3(T(0.8), T(0.1), T(0.8))), friction: T(0.3),
      restitution: T(0.15), gravityScale: T(1)))
    var d = defaultBrittleBodyDesc[T](impulseThreshold = T(1.5), fragmentCount = 6, density = T(25.0))
    d.maxGeneration = 1
    d.cooldownSteps = 5
    d.minFragmentMass = T(0.5)
    d.blastSpeed = T(1.2)
    discard result.registerBrittleBody(slabH, d)
  of "combined", "propulsion":
    result = buildCombined[T]()
    let p = PropellerHandle(0)
    result.setPropellerRps(p, T(5))
  of "mesh", "heightfield", "compound": result = terrain[T](name)
  else: result = buildCore[T](name & ".control", T(0)).w

proc coreScene*[T](name: string): PhysicsWorld[T] = buildCore[T](name & ".control", T(0)).w

proc makeScene*[T](name: string): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 2
  cfg.enableSleeping = false
  case name
  of "empty":
    result = initWorld[T](cfg)
  of "spheres1000":
    cfg.gravity = zeroVec3[T]()
    result = initWorld[T](cfg)
    for i in 0 ..< 1000:
      discard result.createBody(defaultBodyDef(sphereShape(T(0.2)), btDynamic,
        vec3(T(i mod 10), T((i div 10) mod 10), T(i div 100)), mass = T(1)))
  of "contacts256":
    result = initWorld[T](cfg)
    discard result.createStaticBox(vec3(T(30), T(0.5), T(30)), vec3(T(0), T(-0.5), T(0)))
    for layer in 0 ..< 4:
      for i in 0 ..< 8:
        for j in 0 ..< 8:
          discard result.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)),
            vec3(T(i) * T(1.0), T(0.5) + T(layer), T(j) * T(1.0)), mass = T(1))
  of "gran64", "gran512":
    result = initWorld[T](cfg)
    var gc = initGranularConfig[T]()
    gc.stiffnessScale = T(1e-4)
    var g = initGranularSystem[T](gc)
    let m = g.addGranularMaterial(initGranularMaterial(T(7e10), T(0.22), T(2500), T(0.6), T(0.4)))
    discard g.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
    let n = if name == "gran64": 4 else: 8
    for i in 0 ..< n:
      for j in 0 ..< n:
        for k in 0 ..< n:
          discard g.addGrain(vec3(T(i)*T(0.0195), T(0.0099) + T(k)*T(0.0195), T(j)*T(0.0195)), T(0.01), m)
    discard result.addGranularSystem(g)
  of "mpm216", "mpm1728":
    result = initWorld[T](cfg)
    let n = if name == "mpm216": 6 else: 12
    var mpm = initMlsMpmSystem[T](nx = 24'i32, ny = 24'i32, nz = 24'i32, h = T(0.05),
      origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)), maxSubsteps = 8'i32)
    let mi = mpm.addMpmMaterial(mpmElastic[T](T(2e4), T(0.3)))
    let size = T(n) * T(0.05)
    discard mpm.addMpmBox(vec3(T(0.2), T(0.1), T(0.2)), vec3(T(0.2) + size, T(0.1) + size, T(0.2) + size),
      zeroVec3[T](), T(1000), T(0.05), mi, snapCount = true)
    discard result.addMlsMpmSystem(mpm)
  of "euler16", "euler32":
    result = initWorld[T](cfg)
    let n = if name == "euler16": 16 else: 32
    var ec = defaultEulerianConfig[T](n, n, n, T(0.2))
    ec.buoyAlpha = T(1)
    var f = initEulerianFluid[T](ec)
    let mid = T(n) * T(0.1)
    f.addSmokeSphere(vec3(mid, mid, mid), mid * T(0.4), T(1), T(1))
    discard result.addEulerianFluid(f)
  of "terrain257":
    result = initWorld[T](cfg)
    let n = 257
    var hs = newSeq[T](n*n)
    for i in 0 ..< hs.len: hs[i] = T(0.01) * sin(T(i mod n) * T(0.1))
    let hf = initHeightField[T](n, n, T(0.25), T(0.25), hs, zeroVec3[T]())
    discard result.createHeightFieldBody(hf)
    discard result.createStaticTriMeshBody(hf.toStaticTriMesh(), pos = vec3(T(100), T(0), T(0)))
    discard result.createSphereBody(T(0.3), vec3(T(2), T(0.3), T(2)), mass = T(1))
  of "ocean":
    result = scene[T]("ocean")
  of "emptyGran":
    result = initWorld[T](cfg)
    discard result.addGranularSystem(initGranularSystem[T]())
  else:
    result = scene[T](name)

proc dtOf*[T](name: string): T =
  if name.startsWith("gran"): T(1) / T(2000) else: T(1) / T(60)

proc sizeOf*[T](name: string; w: PhysicsWorld[T]): string =
  if name.startsWith("gran") or name == "emptyGran": "grains=" & $w.granularSystems[0].pos.len
  elif name.startsWith("mpm"): "particles=" & $w.mpmSystems[0].core.particles.len
  elif name.startsWith("euler"): "cells=" & $w.eulerianFluids[0].density.len
  elif name == "terrain257": "heights=" & $w.heightFields[0].heights.len & ",triangles=" & $w.staticMeshes[0].indices.len
  else: "bodies=" & $w.arena.len & ",pairs=" & $w.scratch.pairs.len & ",cachedContacts=" & $w.cache.curr.len & "/" & $w.cache.prev.len & ",events=" & $w.lastActiveContacts.len

proc digest*[T](w: PhysicsWorld[T]): string =
  let s = saveWorldBytes(w, allowPartial = true)
  var h = 1469598103934665603'u64
  for b in s.data:
    h = (h xor uint64(b)) * 1099511628211'u64
  toHex(worldStateHash(w)) & "/" & toHex(h)


proc directBox*[T: SomeFloat](): string =
  var rng = initRand(265)
  var h = 1469598103934665603'u64
  proc mix(x: uint64) =
    h = (h xor x) * 1099511628211'u64
  var contacts = 0
  for i in 0 ..< 2000:
    let p = vec3(T(rng.rand(-1.0 .. 1.0)), T(rng.rand(-1.0 .. 1.0)), T(rng.rand(-1.0 .. 1.0)))
    let q = normalize(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(rng.rand(-1.0 .. 1.0))))
    let m = collideBoxBox(vec3(T(0.5), T(0.4), T(0.3)), identityTransform[T](),
                          vec3(T(0.4), T(0.5), T(0.3)), transform(q, p))
    if m.count > 0: inc contacts
    mix(cast[uint64](int64(m.count)))
    for k in 0 ..< int(m.count):
      for v in [m.normal.x, m.normal.y, m.normal.z, m.points[k].worldA.x, m.points[k].worldA.y,
                m.points[k].worldA.z]:
        mix(cast[uint64](float64(v)))
  return toHex(h) & "/" & $contacts

proc directHash*[T: SomeFloat](): string =
  var rng = initRand(265)
  var h = 1469598103934665603'u64
  proc mix(x: uint64) =
    h = (h xor x) * 1099511628211'u64
  # Advance the generator exactly as the 2,000-pair box test does.
  for _ in 0 ..< 8000: discard rng.rand(-1.0 .. 1.0)
  h = 1469598103934665603'u64
  var pts: seq[Vec3[T]]
  for i in 0 ..< 500:
    pts.add vec3(T(rng.rand(-10.0 .. 10.0)), T(rng.rand(-10.0 .. 10.0)), T(rng.rand(-10.0 .. 10.0)))
  # Include large finite coordinates whose old signed hash still fits.
  pts.add vec3(T(1e8), T(-1e8), T(12345))
  var pairs: seq[SpatialHashPair]
  try:
    var grid = initSpatialHash3D[T](T(1))
    grid.rebuild(pts)
    grid.queryPairs(pts, T(1), pairs)
    for p in pairs:
      mix(cast[uint64](int64(p.a)))
      mix(cast[uint64](int64(p.b)))
    return toHex(h) & "/" & $pairs.len
  except CatchableError as e:
    return "error: " & e.msg

func chainBoxI[T: SomeFloat](m, hx, hy, hz: T): Mat3[T] =
  let c = m / T(3)
  diagonalInertia(c * (hy*hy + hz*hz), c * (hx*hx + hz*hz), c * (hx*hx + hy*hy))

proc buildChain*[T: SomeFloat](floating: bool; base: Vec3[T]; nLinks: int; massRatio = T(1)): Articulation[T] =
  result = initArticulation[T](floatingBase = floating, basePos = base, baseRot = identityQuat[T]())
  var root = defaultArtLinkDef[T](-1'i32, (if floating: ajFixed else: ajRevolute), T(4), chainBoxI(T(4), T(0.2), T(0.2), T(0.2)),
    axis = vec3(T(0), T(0), T(1)))
  root.hasCollider = true
  root.shape = boxShape(vec3(T(0.2), T(0.2), T(0.2)))
  if not floating:
    root.stiffness = T(40); root.damping = T(2); root.targetPos = T(0.4)
  var prev = result.addLink(root)
  for i in 1 ..< nLinks:
    let kind = if i mod 2 == 1: ajSpherical else: ajRevolute
    let m = if i mod 2 == 0: T(1.5) * massRatio else: T(1.5)
    var d = defaultArtLinkDef[T](prev, kind, m, chainBoxI(m, T(0.08), T(0.2), T(0.08)),
      xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(-0.45), T(0))),
      axis = vec3(T(1), T(0), T(0)), com = vec3(T(0), T(-0.2), T(0)))
    d.damping = T(0.3); d.armature = T(0.01)
    if kind == ajSpherical:
      d.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(0.8), swingLimitZ: T(0.7),
        twistLower: T(-0.5), twistUpper: T(0.5), baumgarte: T(0.2))
    else:
      d.limit = ArtLimitConfig[T](enabled: true, lower: T(-0.6), upper: T(0.9), baumgarte: T(0.2))
    d.hasCollider = true
    d.shape = boxShape(vec3(T(0.08), T(0.2), T(0.08)))
    d.colliderOffset = transform(identityQuat[T](), vec3(T(0), T(-0.2), T(0)))
    d.friction = T(0.6)
    prev = result.addLink(d)



proc parallelScene*[T](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = 2
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(60), T(0.5), T(60)), vec3(T(0), T(-0.5), T(0)))
  # 16 x 16 separated stacks of two boxes each: 512 dynamic bodies.
  for i in 0 ..< 16:
    for j in 0 ..< 16:
      let x = T(i) * T(2) - T(15)
      let z = T(j) * T(2) - T(15)
      discard result.createBoxBody(vec3(T(0.4), T(0.4), T(0.4)), vec3(x, T(0.4), z), mass = T(2))
      discard result.createBoxBody(vec3(T(0.4), T(0.4), T(0.4)), vec3(x + T(0.05), T(1.2), z), mass = T(2))

proc setPath*[X](x: var X; path: string; value: float64; old: var float64): bool =
  ## Sets the scalar at an exact path such as aeroSystem.attachments[0].omega.
  when X is float32 or X is float64:
    if path.len == 0:
      old = float64(x)
      x = X(value)
      return true
  elif X is (SomeOrdinal or string or pointer or proc):
    discard
  elif X is distinct:
    discard
  elif X is seq or X is array:
    if path.len > 0 and path[0] == '[':
      let e = path.find(']')
      let i = parseInt(path[1 ..< e])
      if i >= int(x.low) and i <= int(x.high):
        when typeof(x.low) is (enum or char or bool):
          # Enumerated array keys (such as flight ledger channels) use ordinal paths.
          return setPath(x[typeof(x.low)(i)], path[e + 1 .. ^1], value, old)
        else:
          return setPath(x[i], path[e + 1 .. ^1], value, old)
  elif X is object or X is tuple:
    var p = path
    if p.len > 0 and p[0] == '.': p = p[1 .. ^1]
    var e = 0
    while e < p.len and p[e] notin {'.', '['}: inc e
    let head = p[0 ..< e]
    for k, v in fieldPairs(x):
      if k == head:
        when typeof(v) is (enum or bool or char or SomeInteger or string or pointer or proc or distinct):
          return false
        else:
          return setPath(v, p[e .. ^1], value, old)
  false

