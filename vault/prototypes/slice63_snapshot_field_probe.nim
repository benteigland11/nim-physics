## Slice 63 Slot 1 probe (Cycle 249): read-before-write poisoning for ARTI/EMAG/AERO field classification.
## Ephemeral: nim c -r -d:release --hints:off --path:src vault/prototypes/slice63_snapshot_field_probe.nim
import std/[strutils, math]
import nim_physics

func boxI[T: SomeFloat](m, hx, hy, hz: T): Mat3[T] =
  let c = m / T(3)
  diagonalInertia(c * (hy*hy + hz*hz), c * (hx*hx + hz*hz), c * (hx*hx + hy*hy))

proc buildChain[T: SomeFloat](floating: bool; base: Vec3[T]; nLinks: int): Articulation[T] =
  result = initArticulation[T](floatingBase = floating, basePos = base, baseRot = identityQuat[T]())
  var root = defaultArtLinkDef[T](-1'i32, (if floating: ajFixed else: ajRevolute), T(4), boxI(T(4), T(0.2), T(0.2), T(0.2)),
    axis = vec3(T(0), T(0), T(1)))
  root.hasCollider = true
  root.shape = boxShape(vec3(T(0.2), T(0.2), T(0.2)))
  if not floating:
    root.stiffness = T(40); root.damping = T(2); root.targetPos = T(0.4)
  var prev = result.addLink(root)
  for i in 1 ..< nLinks:
    let kind = if i mod 2 == 1: ajSpherical else: ajRevolute
    var d = defaultArtLinkDef[T](prev, kind, T(1.5), boxI(T(1.5), T(0.08), T(0.2), T(0.08)),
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

proc buildArt[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(30), T(0.5), T(30)), vec3(T(0), T(-0.5), T(0)), friction = T(0.5))
  for i in 0 ..< 3:
    var def = defaultBodyDef(boxShape(vec3(T(0.3), T(0.3), T(0.3))), btDynamic, vec3(T(0.2) * T(i), T(0.3) + T(0.61) * T(i), T(0)), mass = T(2))
    discard result.createBody(def)
  discard result.addArticulation(buildChain[T](true, vec3(T(0.1), T(3.2), T(0.05)), 7))
  var arm = buildChain[T](false, vec3(T(3), T(2.5), T(0)), 4)
  for k in 0 ..< arm.tau.len: arm.tau[k] = T(0.5)
  discard result.addArticulation(arm)

proc buildEm[T: SomeFloat](): PhysicsWorld[T] =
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
  result.emSystem.uniformB = vec3(T(0), T(0), T(0.5))
  result.emSystem.uniformE = vec3(T(0.1), T(0), T(0))
  for i in 0 ..< 16:
    let pk = if i mod 2 == 0: epBoris else: epHigueraCary
    discard result.addEmChargedParticle(vec3(T(5) + T(i) * T(0.1), T(0), T(0)), vec3(T(0), T(1) + T(i) * T(0.05), T(0.2)), T(2), pk)

proc gust[T: SomeFloat](p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  vec3(T(3) + T(2) * sin(T(0.7) * t + T(0.1) * p.x), T(0), T(0.5) * cos(t))

proc buildAero[T: SomeFloat](): PhysicsWorld[T] =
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
  discard result.aeroSystem.addRotor(hb, rs, omega = T(150))
  var sd = defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(-5), T(200), T(0)), mass = T(0.5))
  sd.linVel = vec3(T(8), T(0), T(0)); sd.angVel = vec3(T(0), T(0), T(30))
  let sb = result.createBody(sd)
  discard result.aeroSystem.addSphere(sb, radius = T(0.2), magnus = true)
  result.aeroSystem.setWind(gust[T])

var surprises = 0
var notes: seq[string]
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
    if same != expectSame: (inc surprises; notes.add($T & " " & name))
    echo "  [" & $T & "] " & alignLeft(name, 52) & " -> " & alignLeft(verdict, 8) & (if same == expectSame: "" else: " SURPRISE")

proc nanSv[T](x: var seq[SpatialVec[T]]; v: T) =
  for s in x.mitems:
    s = default(SpatialVec[T])
    s.ang = vec3(v, v, v); s.lin = vec3(v, v, v)

proc run(T: typedesc) =
  let nanT = T(NaN)
  echo "ARTI (warm 60; floating 7-link chain + fixed 4-link PD arm, boxes, ground)"
  poisonCase(T, buildArt, 60, "CONTROL q[0] += 0.01 (arm)", false):
    b.articulations[1].q[0] += T(0.01)
  poisonCase(T, buildArt, 60, "dq += 0.1", false):
    for x in b.articulations[0].dq.mitems: x += T(0.1)
  poisonCase(T, buildArt, 60, "tau += 1 (arm)", false):
    for x in b.articulations[1].tau.mitems: x += T(1)
  poisonCase(T, buildArt, 60, "basePos.y += 1e-3", false):
    b.articulations[0].basePos.y += T(1e-3)
  poisonCase(T, buildArt, 60, "baseVel.v += 0.1", false):
    b.articulations[0].baseVel.lin.x += T(0.1)
  poisonCase(T, buildArt, 60, "xParent/xWorld/qWorld = default", true):
    for a in b.articulations.mitems:
      for x in a.xParent.mitems: x = default(typeof(x))
      for x in a.xWorld.mitems: x = default(typeof(x))
      for x in a.qWorld.mitems: x = default(typeof(x))
  poisonCase(T, buildArt, 60, "v/c/pA/a/fImp/dV = NaN", true):
    for a in b.articulations.mitems:
      nanSv(a.v, nanT); nanSv(a.c, nanT); nanSv(a.pA, nanT); nanSv(a.a, nanT); nanSv(a.fImp, nanT); nanSv(a.dV, nanT)
  poisonCase(T, buildArt, 60, "P1 fExt[1].lin.x = 0.5 (user input, read by ABA)", false):
    b.articulations[0].fExt[1].lin.x = T(0.5)
  poisonCase(T, buildArt, 60, "IA/U1/D1/u1/U3/D3inv/u3/cholBase = default", true):
    for a in b.articulations.mitems:
      for x in a.IA.mitems: x = default(typeof(x))
      nanSv(a.U1, nanT)
      for x in a.D1.mitems: x = nanT
      for x in a.u1.mitems: x = nanT
      for x in a.U3.mitems: x = default(typeof(x))
      for x in a.D3inv.mitems: x = default(typeof(x))
      for x in a.u3.mitems: x = default(typeof(x))
      a.cholBase = default(typeof(a.cholBase))
  poisonCase(T, buildArt, 60, "impVisited/impPath/impMu1/impMu3/ddqBuf/rneaF", true):
    for a in b.articulations.mitems:
      for x in a.impVisited.mitems: x = true
      for x in a.impPath.mitems: x = 99'i32
      for x in a.impMu1.mitems: x = nanT
      for x in a.impMu3.mitems: x = default(typeof(x))
      for x in a.ddqBuf.mitems: x = nanT
      nanSv(a.rneaF, nanT)
  poisonCase(T, buildArt, 60, "OQ-S63-1 impStamp = 7 (onChain false)", true):
    for a in b.articulations.mitems:
      for x in a.impStamp.mitems: x = 7'u32
  poisonCase(T, buildArt, 60, "linkInertia = default (config-derived, addLink)", false):
    for a in b.articulations.mitems:
      for x in a.linkInertia.mitems: x = default(typeof(x))
  poisonCase(T, buildArt, 60, "qTree = default (config-derived, addLink)", false):
    for a in b.articulations.mitems:
      for x in a.qTree.mitems: x = default(typeof(x))
  poisonCase(T, buildArt, 60, "scratch.artContacts/artLimits/artDdq poison", true):
    for c in b.scratch.artContacts.mitems: (c.jn = nanT; c.jt1 = nanT; c.point = vec3(nanT, nanT, nanT))
    for l in b.scratch.artLimits.mitems: (l.jAccum = nanT; l.violation = nanT)
    for x in b.scratch.artDdq.mitems: x = nanT
  echo "EMAG (warm 30; dipoles, loop on body, uniform B+E, 16 Boris/HC particles)"
  poisonCase(T, buildEm, 30, "CONTROL particle pos.x += 1e-3", false):
    b.emSystem.particles[3].pos.x += T(1e-3)
  poisonCase(T, buildEm, 30, "particle vel += 1e-3", false):
    for p in b.emSystem.particles.mitems: p.vel.y += T(1e-3)
  poisonCase(T, buildEm, 30, "particle active=false", false):
    b.emSystem.particles[0].active = false
  poisonCase(T, buildEm, 30, "dipole momentLocal *= 1.01 (config)", false):
    b.emSystem.dipoles[0].momentLocal = b.emSystem.dipoles[0].momentLocal * T(1.01)
  poisonCase(T, buildEm, 30, "scratch = default", true):
    b.emSystem.scratch = default(typeof(b.emSystem.scratch))
  echo "AERO (warm 30; Wagner surface, rotor, Magnus sphere, time-dependent wind)"
  poisonCase(T, buildAero, 30, "CONTROL rotor omega += 1 (config)", false):
    b.aeroSystem.attachments[1].omega += T(1)
  poisonCase(T, buildAero, 30, "time += 1 (wind is time-indexed)", false):
    b.aeroSystem.time += T(1)
  poisonCase(T, buildAero, 30, "wagY1/wagY2 += 1e-2", false):
    for y in b.aeroSystem.attachments[0].wagY1.mitems: y += T(1e-2)
    for y in b.aeroSystem.attachments[0].wagY2.mitems: y += T(1e-2)
  poisonCase(T, buildAero, 30, "P2 lastVi/lastThrust/lastTorque = NaN", true):
    for a in b.aeroSystem.attachments.mitems: (a.lastVi = nanT; a.lastThrust = nanT; a.lastTorque = nanT)
  poisonCase(T, buildAero, 30, "scratchDenseIdx/Force/Torque/Rot poison", true):
    for x in b.aeroSystem.scratchDenseIdx.mitems: x = -7'i32
    for x in b.aeroSystem.scratchForce.mitems: x = vec3(nanT, nanT, nanT)
    for x in b.aeroSystem.scratchTorque.mitems: x = vec3(nanT, nanT, nanT)
    for x in b.aeroSystem.scratchRot.mitems: x = default(typeof(x))
  block aeroHashNow:
    var a = buildAero[T]()
    for _ in 0 ..< 30: a.step(T(1) / T(60))
    var b = a
    for x in b.aeroSystem.attachments.mitems: x.lastVi = x.lastVi + T(1)
    var c = a
    c.aeroSystem.windCtx = cast[pointer](0x1234)
    echo "  [" & $T & "] hash sees lastVi change at t0 (must serialize for parity): " & $(worldStateHash(a) != worldStateHash(b))
    echo "  [" & $T & "] hash sees windCtx change at t0: " & $(worldStateHash(a) != worldStateHash(c))
  block sizes:
    var w = buildArt[T]()
    var nl, nq, nv = 0
    for a in w.articulations: (nl += a.links.len; nq += a.q.len; nv += a.dq.len)
    let perLinkT = 3 + 12 + 1 + 3 + 9 + 4 + 7 + 3 + 7 + 2  # axis, xTree, mass, com, inertia, arm/damp/stiff/target, limit T, box shape (T3)+radius, offset, fric/rest
    let perLinkB = 4 + 1 + 1 + 1 + 1 + 1                   # parent, kind, limit.enabled, hasCollider, shapeKind, selfCollide
    let artB = w.articulations.len * (8 + 1 + 1 + 10 * sizeof(T) + 12 + 6 * sizeof(T)) + nl * (perLinkT * sizeof(T) + perLinkB) + (nq + 2 * nv) * sizeof(T)
    echo "  [" & $T & "] ARTI arts=" & $w.articulations.len & " links=" & $nl & " nQ=" & $nq & " nV=" & $nv & " estBytes=" & $artB
    var e = buildEm[T]()
    let em = e.emSystem
    echo "  [" & $T & "] EMAG dipoles=" & $em.dipoles.len & " loops=" & $em.loops.len & " particles=" & $em.particles.len &
      " sizeof(dipole)=" & $sizeof(em.dipoles[0]) & " sizeof(loop)=" & $sizeof(em.loops[0]) & " sizeof(particle)=" & $sizeof(em.particles[0])
    var r = buildAero[T]()
    var wag = 0
    for a in r.aeroSystem.attachments: wag += a.wagY1.len + a.wagY2.len
    echo "  [" & $T & "] AERO attachments=" & $r.aeroSystem.attachments.len & " wagnerT=" & $wag &
      " sizeof(attachment,inline)=" & $sizeof(r.aeroSystem.attachments[0])

run(float64)
run(float32)
echo "surprises=", surprises
for n in notes: echo "  SURPRISE: ", n
