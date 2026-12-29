## Cycle 265: recheck the historical long-chain collision defect OQ-S63-5.
import std/[strutils, posix]
import nim_physics
import cycle265_fixtures
import cycle265_validate

func boxI[T: SomeFloat](m, hx, hy, hz: T): Mat3[T] =
  let c = m / T(3)
  diagonalInertia(c * (hy*hy + hz*hz), c * (hx*hx + hz*hz), c * (hx*hx + hy*hy))

proc buildChain[T: SomeFloat](floating: bool; base: Vec3[T]; nLinks: int; massRatio = T(1)): Articulation[T] =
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
    let m = if i mod 2 == 0: T(1.5) * massRatio else: T(1.5)
    var d = defaultArtLinkDef[T](prev, kind, m, boxI(m, T(0.08), T(0.2), T(0.08)),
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


proc c_exit(code: cint) {.importc: "_exit", header: "<unistd.h>", nodecl.}
const prec = when defined(f32): "f32" else: "f64"

for n in [16, 32, 64]:
  flushFile(stdout)
  let pid=fork()
  if pid == 0:
    discard alarm(5)
    var completed=0
    try:
      var w=initWorld[R]()
      discard w.createStaticBox(vec3(R(20),R(0.5),R(20)),vec3(R(0),R(-0.5),R(0)))
      discard w.addArticulation(buildChain[R](true,vec3(R(0),R(3.2),R(0)),n))
      var vs=initValidationState(npSkipReported)
      for k in 1..60:
        let d=w.guardedStep(vs,R(1)/R(60))
        if d.fault != nfNone:
          echo prec,"|chain|",n,"|step=",k,"|",describe(d)
          break
        completed=k
      echo prec,"|chain|",n,"|completed=",completed,"|qFinite=",not hasBad(w.articulations[0].q)
    except Exception as e:
      echo prec,"|chain|",n,"|completed=",completed,"|",e.name,": ",e.msg
    flushFile(stdout)
    c_exit(0)
  var status:cint
  discard waitpid(pid,status,0)
  if WIFSIGNALED(status):
    echo prec,"|chain|",n,"|signal=",WTERMSIG(status)
