## Shared helpers for Slice 88 flexible-beam tests.
import std/[math, strutils, os]
import nim_physics
export nim_physics

const
  Fixture88* = parentDir(currentSourcePath()) / "fixtures" / "kane_spinup_chain_ref.csv"

proc v88*[T: SomeFloat](x, y, z: float64): Vec3[T] = vec3(T(x), T(y), T(z))

proc world88*[T: SomeFloat](gravity = false; substeps = 4): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = if gravity: v88[T](0, -9.81, 0) else: zeroVec3[T]()
  cfg.substeps = substeps
  result = initWorld[T](cfg)
  result.reserveScratch(32, 128, 128)

proc body88*[T: SomeFloat](w: var PhysicsWorld[T]; kind: BodyType; mass = 100.0;
                          pos = zeroVec3[T]()): BodyHandle =
  var d = defaultBodyDef[T](boxShape(v88[T](0.5, 0.5, 0.5)), kind, pos = pos, mass = T(mass))
  d.collisionLayer = 0
  d.collisionMask = 0
  w.createBody(d)

proc kaneDef88*[T: SomeFloat](host: BodyHandle; elements = 10; modes = 6): FlexBeamDef[T] =
  result = initFlexBeamDef[T](host, T(10), T(7e10), T(2.7e10), T(4e-4), T(2e-7), T(2e-7),
                              T(4e-7), T(3000), elements, modes)
  result.axisYLocal = v88[T](0, 1, 0)

proc setInertia88*[T: SomeFloat](w: var PhysicsWorld[T]; host: BodyHandle; baseMass: float64;
                                baseInertia: float64; beams: openArray[FlexBeamDef[T]]) =
  var m = baseMass
  var inertia = v88[T](baseInertia, baseInertia, baseInertia)
  for d in beams:
    let p = flexBeamMassProperties(d)
    m += float64(p.mass)
    inertia.x += p.inertia.cols[0].x
    inertia.y += p.inertia.cols[1].y
    inertia.z += p.inertia.cols[2].z
  w.arena.setBodyMassProperties(int(w.arena.denseIndex(host)), T(m), inertia)

proc loadFixture88*(): seq[array[4, float64]] =
  for line in readFile(Fixture88).splitLines():
    if line.len == 0 or line[0] == '#' or line[0] == 't': continue
    let p = line.split(',')
    doAssert p.len == 4
    var row: array[4, float64]
    for i in 0 ..< 4: row[i] = parseFloat(p[i])
    result.add(row)

proc kaneSpeed88*(t: float64): float64 =
  const ts = 15.0
  const ws = 6.0
  if t < ts: ws/ts*(t - ts/(2.0*PI)*sin(2.0*PI*t/ts)) else: ws

proc kaneAngle88*(t: float64): float64 =
  const ts = 15.0
  const ws = 6.0
  let c = ts/(2.0*PI)
  if t < ts: ws/ts*(t*t/2.0 + c*c*(cos(2.0*PI*t/ts)-1.0)) else: ws*(t-ts/2.0)

type
  Spin88*[T: SomeFloat] = object
    w*: PhysicsWorld[T]
    host*: BodyHandle
    beam*: FlexHandle
    joint*: JointHandle
    axis*: Vec3[T]
    kinematic*: bool

proc makeSpin88*[T: SomeFloat](axis: Vec3[T]; kinematic = false; damping = 0.0): Spin88[T] =
  result.w = world88[T]()
  result.axis = normalize(axis)
  result.kinematic = kinematic
  if kinematic:
    result.host = result.w.body88(btKinematic)
    result.beam = result.w.addFlexBeam(kaneDef88[T](result.host))
  else:
    let base = result.w.body88(btStatic)
    result.host = result.w.body88(btDynamic, 2000.0)
    var d = kaneDef88[T](result.host)
    d.zeta = T(damping)
    result.w.setInertia88(result.host, 2000.0, 100000.0, [d])
    result.beam = result.w.addFlexBeam(d)
    result.joint = result.w.addJoint(hingeJointDef[T](base, result.host, zeroVec3[T](), zeroVec3[T](),
      result.axis, result.axis, enableMotor = true, motorSpeed = T(0), maxMotorTorque = T(1e9)))

proc driveSpin88*[T: SomeFloat](s: var Spin88[T]; stepIndex: int) =
  let t1 = float64(stepIndex+1)/60.0
  let speed = T(kaneSpeed88(t1))
  if s.kinematic:
    discard s.w.setBodyAngVel(s.host, s.axis*speed)
  else:
    discard s.w.setJointMotor(s.joint, true, speed, T(1e9))

proc afterSpin88*[T: SomeFloat](s: var Spin88[T]; stepIndex: int) =
  ## The engine leaves kinematic poses to the caller.
  if s.kinematic:
    let t1 = float64(stepIndex+1)/60.0
    discard s.w.setBodyRot(s.host, quatFromAxisAngle(s.axis, T(kaneAngle88(t1))))
