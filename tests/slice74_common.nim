## Shared Slice 74 fixtures and failure collection. Not a test executable.
import std/[math, strformat]
import nim_physics

type
  Report* = object
    failures*: seq[string]
    checks*: int

  Frame74*[T: SomeFloat] = object
    rot*: Quat[T]
    shift*: Vec3[T]

func tol*[T: SomeFloat](a, b: float): float =
  when T is float32: b else: a

func identityFrame*[T: SomeFloat](): Frame74[T] =
  Frame74[T](rot: identityQuat[T](), shift: zeroVec3[T]())

func tiltedFrame*[T: SomeFloat](): Frame74[T] =
  Frame74[T](rot: quatFromAxisAngle(normalize(vec3(T(1), T(2), T(3))), T(0.7)),
             shift: vec3(T(100), T(-100), T(50)))

func v*[T: SomeFloat](x, y: float; z = 0.0): Vec3[T] = vec3(T(x), T(y), T(z))

func dir*[T: SomeFloat](f: Frame74[T]; x, y: float; z = 0.0): Vec3[T] =
  rotate(f.rot, v[T](x, y, z))

func pt*[T: SomeFloat](f: Frame74[T]; x, y: float; z = 0.0): Vec3[T] =
  f.shift + f.dir(x, y, z)

func back*[T: SomeFloat](f: Frame74[T]; p: Vec3[T]): Vec3[T] =
  rotate(conj(f.rot), p - f.shift)

func rel*[A: SomeFloat; B: SomeFloat](a: A; b: B): float =
  abs(float(a) - float(b)) / max(1.0, abs(float(b)))

func f64*[T: SomeFloat](x: T): float = float(x)

proc expect*(r: var Report; condition: bool; message: string) =
  inc r.checks
  if not condition:
    r.failures.add(message)

proc le*(r: var Report; actual, limit: float; message: string) =
  r.expect(actual <= limit, &"{message}: {actual:.10g} > {limit:.10g}")

proc near74*(r: var Report; actual, expected, limit: float; message: string) =
  r.le(rel(actual, expected), limit, &"{message} (actual {actual:.10g}, expected {expected:.10g})")

proc close*(r: var Report; actual, expected, limit: float; message: string) =
  r.le(abs(actual - expected), limit, &"{message} (actual {actual:.10g}, expected {expected:.10g})")

func dt74*[T: SomeFloat](): T = T(1) / T(60)

proc world74*[T: SomeFloat](gravity = true; f: Frame74[T] = identityFrame[T]();
                            substeps = 4; sleeping = false): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = if gravity: f.dir(0, -9.81, 0) else: zeroVec3[T]()
  cfg.substeps = substeps
  cfg.velocityIterations = 2
  cfg.enableWarmStarting = true
  cfg.enableRelaxation = true
  cfg.enableSleeping = sleeping
  initWorld[T](cfg)

proc sphere74*[T: SomeFloat](w: var PhysicsWorld[T]; pos: Vec3[T]; mass = 1.0;
                             kind = btDynamic; radius = 0.2; collide = false;
                             rot: Quat[T] = identityQuat[T]()): BodyHandle =
  w.createSphereBody(T(radius), pos, T(mass), kind, rot,
    collisionLayer = (if collide: 1'u32 else: 0'u32),
    collisionMask = (if collide: 1'u32 else: 0'u32))

proc anchor74*[T: SomeFloat](w: var PhysicsWorld[T]; pos: Vec3[T];
                             kind = btStatic; rot: Quat[T] = identityQuat[T]()): BodyHandle =
  w.sphere74(pos, 1.0, kind, 0.2, false, rot)

proc guide74*[T: SomeFloat](w: var PhysicsWorld[T]; b: BodyHandle;
                            f: Frame74[T] = identityFrame[T]()): JointHandle =
  let a = w.anchor74(w.bodyPos(b), btStatic, f.rot)
  w.addJoint(prismaticJointDef(a, b, zeroVec3[T](), zeroVec3[T](), v[T](0, 1)))

proc guided74*[T: SomeFloat](w: var PhysicsWorld[T]; x, y, z, mass: float;
                             f: Frame74[T] = identityFrame[T]()): BodyHandle =
  result = w.sphere74(f.pt(x, y, z), mass, btDynamic, 0.2, false, f.rot)
  discard w.guide74(result, f)

func fixedPt*[T: SomeFloat](x, y: float; z = 0.0; f: Frame74[T] = identityFrame[T]()): TendonElement[T] =
  tendonPoint(tendonWorldSite(f.pt(x, y, z)))

func bodyPt*[T: SomeFloat](b: BodyHandle): TendonElement[T] =
  tendonPoint(tendonSite(b, zeroVec3[T]()))

func fixedSite*[T: SomeFloat](x, y: float; z = 0.0; f: Frame74[T] = identityFrame[T]()): TendonSite[T] =
  tendonWorldSite(f.pt(x, y, z))

func def74*[T: SomeFloat](elements: openArray[TendonElement[T]]; rest = 1.0;
                          law = tlElastic; k = 100.0; c = 0.0): TendonDef[T] =
  result = defaultTendonDef[T]()
  result.branches = @[tendonBranch(elements)]
  result.law = law
  result.restLength = T(rest)
  result.maxLength = T(rest)
  if law == tlHard:
    result.stiffness = T(0)
    result.damping = T(0)
  else:
    result.stiffness = T(k)
    result.damping = T(c)

func fixedDef74*[T: SomeFloat](terms: openArray[TendonJointTerm[T]]; rest: float;
                               law = tlHard; k = 100.0; c = 0.0; offset = 0.0): TendonDef[T] =
  result = defaultTendonDef[T]()
  result.jointTerms = @terms
  result.offset = T(offset)
  result.law = law
  result.restLength = T(rest)
  result.maxLength = T(rest)
  if law == tlHard:
    result.stiffness = T(0)
    result.damping = T(0)
  else:
    result.stiffness = T(k)
    result.damping = T(c)

func term74*[T: SomeFloat](j: JointHandle; c: float): TendonJointTerm[T] =
  TendonJointTerm[T](joint: j, coef: T(c))

proc add74*[T: SomeFloat](w: var PhysicsWorld[T]; elements: openArray[TendonElement[T]];
                          rest = 1.0; law = tlElastic; k = 100.0; c = 0.0): TendonHandle =
  w.addTendon(def74(elements, rest, law, k, c))

proc hang74*[T: SomeFloat](w: var PhysicsWorld[T]; length: float; rest: float;
                           law = tlElastic; k = 200.0; c = 0.0; mass = 2.0;
                           f: Frame74[T] = identityFrame[T]()): tuple[body: BodyHandle, tendon: TendonHandle] =
  result.body = w.guided74(0, -length, 0, mass, f)
  result.tendon = w.add74([fixedPt(0.0, 0.0, 0.0, f), bodyPt[T](result.body)], rest, law, k, c)

proc atwood74*[T: SomeFloat](w: var PhysicsWorld[T]; m1 = 3.0; m2 = 2.0;
                             sliding = false; f: Frame74[T] = identityFrame[T]()):
                             tuple[a, b: BodyHandle, tendon: TendonHandle] =
  result.a = w.guided74(-0.5, -2, 0, m1, f)
  result.b = w.guided74(0.5, -2, 0, m2, f)
  if sliding:
    result.tendon = w.add74([bodyPt[T](result.a), fixedPt(-0.5, 0.0, 0.0, f),
      fixedPt(0.5, 0.0, 0.0, f), bodyPt[T](result.b)], 5.0, tlHard)
  else:
    result.tendon = w.add74([bodyPt[T](result.a),
      withTendonSide(tendonWorldCylinder(f.pt(0, 0), f.dir(0, 0, 1), T(0.5)),
        fixedSite(0.0, 1.0, 0.0, f)),
      bodyPt[T](result.b)], 4.0 + PI * 0.5, tlHard)

proc hinge74*[T: SomeFloat](w: var PhysicsWorld[T]; inertia: float; motor = 0.0;
                            useMotor = false; collide = false): tuple[anchor, body: BodyHandle, joint: JointHandle] =
  result.anchor = w.anchor74(zeroVec3[T]())
  result.body = w.sphere74(v[T](if collide: 0.0 else: 0.0, 0.0), 1.0, btDynamic, 0.2, collide)
  let i = int(w.arena.denseIndex(result.body))
  w.arena.setBodyMassProperties(i, T(1), v[T](inertia, inertia, inertia))
  var jd = hingeJointDef(result.anchor, result.body, zeroVec3[T](), zeroVec3[T](),
    v[T](0, 0, 1), v[T](0, 0, 1))
  if useMotor:
    jd.enableMotor = true
    jd.motorSpeed = T(motor)
    jd.maxMotorTorque = T(1000)
  result.joint = w.addJoint(jd)

proc jacobianEntry*[T: SomeFloat](w: PhysicsWorld[T]; t: TendonHandle; b: BodyHandle): TendonJacobianEntry[T] =
  for e in w.tendonJacobian(t):
    if e.body == b: return e

type
  Crossing* = object
    previous*: float
    time*: float
    times*: seq[float]
    started*: bool

proc sample*(c: var Crossing; value, dt: float) =
  if c.started:
    if c.previous > 0.0 and value <= 0.0:
      c.times.add(c.time - dt + dt * c.previous / (c.previous - value))
  c.started = true
  c.previous = value
  c.time += dt

func frequency*(c: Crossing): float =
  if c.times.len < 2: 0.0
  else: float(c.times.len - 1) / (c.times[^1] - c.times[0])

template runReport*(name: static string; body: untyped) =
  var r {.inject.} = Report()
  body
  for failure in r.failures:
    echo "  FAIL ", name, ": ", failure
  check r.failures.len == 0

func prec*[T: SomeFloat](): string =
  when T is float32: "f32" else: "f64"
