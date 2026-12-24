## Example 3: 7-Link Floating-Base Articulated Ragdoll (Featherstone ABA + Joint Limits)
import std/[math, strformat]
import nim_physics

func boxInertia(m, hx, hy, hz: float64): Mat3[float64] =
  let c = m / 3.0
  diagonalInertia(
    c * (hy * hy + hz * hz),
    c * (hx * hx + hz * hz),
    c * (hx * hx + hy * hy),
  )

proc buildRagdoll(basePos: Vec3[float64]): Articulation[float64] =
  result = initArticulation[float64](floatingBase = true, basePos = basePos, baseRot = identityQuat[float64]())

  var torso = defaultArtLinkDef[float64](-1'i32, ajFixed, 8.0, boxInertia(8.0, 0.18, 0.28, 0.12))
  torso.hasCollider = true
  torso.shape = boxShape(vec3(0.18, 0.28, 0.12))
  torso.friction = 0.6
  let iTorso = result.addLink(torso)

  var head = defaultArtLinkDef[float64](iTorso, ajSpherical, 2.5, boxInertia(2.5, 0.11, 0.11, 0.11),
    xTree = SpatialTransform[float64](E: identity3[float64](), r: vec3(0.0, 0.30, 0.0)),
    com = vec3(0.0, 0.12, 0.0))
  head.damping = 0.5
  head.armature = 0.01
  head.limit = ArtLimitConfig[float64](enabled: true, swingLimitY: 0.7, swingLimitZ: 0.6,
    twistLower: -0.8, twistUpper: 0.8, baumgarte: 0.2)
  head.hasCollider = true
  head.shape = sphereShape(0.11)
  head.colliderOffset = transform(identityQuat[float64](), vec3(0.0, 0.12, 0.0))
  head.friction = 0.5
  discard result.addLink(head)

  var lArm = defaultArtLinkDef[float64](iTorso, ajSpherical, 2.0, boxInertia(2.0, 0.15, 0.06, 0.06),
    xTree = SpatialTransform[float64](E: identity3[float64](), r: vec3(-0.22, 0.20, 0.0)),
    com = vec3(-0.15, 0.0, 0.0))
  lArm.damping = 0.4
  lArm.armature = 0.01
  lArm.limit = ArtLimitConfig[float64](enabled: true, swingLimitY: 1.1, swingLimitZ: 1.0,
    twistLower: -1.0, twistUpper: 1.0, baumgarte: 0.2)
  lArm.hasCollider = true
  lArm.shape = boxShape(vec3(0.14, 0.055, 0.055))
  lArm.colliderOffset = transform(identityQuat[float64](), vec3(-0.15, 0.0, 0.0))
  lArm.friction = 0.6
  let iLArm = result.addLink(lArm)

  var lFore = defaultArtLinkDef[float64](iLArm, ajRevolute, 1.5, boxInertia(1.5, 0.14, 0.05, 0.05),
    xTree = SpatialTransform[float64](E: identity3[float64](), r: vec3(-0.30, 0.0, 0.0)),
    axis = vec3(0.0, 0.0, 1.0), com = vec3(-0.14, 0.0, 0.0))
  lFore.damping = 0.3
  lFore.armature = 0.01
  lFore.limit = ArtLimitConfig[float64](enabled: true, lower: -0.1, upper: 2.2, baumgarte: 0.2)
  lFore.hasCollider = true
  lFore.shape = boxShape(vec3(0.13, 0.05, 0.05))
  lFore.colliderOffset = transform(identityQuat[float64](), vec3(-0.14, 0.0, 0.0))
  lFore.friction = 0.6
  discard result.addLink(lFore)

  var rArm = defaultArtLinkDef[float64](iTorso, ajSpherical, 2.0, boxInertia(2.0, 0.15, 0.06, 0.06),
    xTree = SpatialTransform[float64](E: identity3[float64](), r: vec3(0.22, 0.20, 0.0)),
    com = vec3(0.15, 0.0, 0.0))
  rArm.damping = 0.4
  rArm.armature = 0.01
  rArm.limit = ArtLimitConfig[float64](enabled: true, swingLimitY: 1.1, swingLimitZ: 1.0,
    twistLower: -1.0, twistUpper: 1.0, baumgarte: 0.2)
  rArm.hasCollider = true
  rArm.shape = boxShape(vec3(0.14, 0.055, 0.055))
  rArm.colliderOffset = transform(identityQuat[float64](), vec3(0.15, 0.0, 0.0))
  rArm.friction = 0.6
  discard result.addLink(rArm)

  var lThigh = defaultArtLinkDef[float64](iTorso, ajSpherical, 3.5, boxInertia(3.5, 0.07, 0.18, 0.07),
    xTree = SpatialTransform[float64](E: identity3[float64](), r: vec3(-0.10, -0.30, 0.0)),
    com = vec3(0.0, -0.18, 0.0))
  lThigh.damping = 0.5
  lThigh.armature = 0.01
  lThigh.limit = ArtLimitConfig[float64](enabled: true, swingLimitY: 1.0, swingLimitZ: 0.9,
    twistLower: -0.7, twistUpper: 0.7, baumgarte: 0.2)
  lThigh.hasCollider = true
  lThigh.shape = boxShape(vec3(0.065, 0.17, 0.065))
  lThigh.colliderOffset = transform(identityQuat[float64](), vec3(0.0, -0.18, 0.0))
  lThigh.friction = 0.6
  let iLThigh = result.addLink(lThigh)

  var lShin = defaultArtLinkDef[float64](iLThigh, ajRevolute, 2.5, boxInertia(2.5, 0.06, 0.18, 0.06),
    xTree = SpatialTransform[float64](E: identity3[float64](), r: vec3(0.0, -0.36, 0.0)),
    axis = vec3(1.0, 0.0, 0.0), com = vec3(0.0, -0.18, 0.0))
  lShin.damping = 0.4
  lShin.armature = 0.01
  lShin.limit = ArtLimitConfig[float64](enabled: true, lower: -2.1, upper: 0.05, baumgarte: 0.2)
  lShin.hasCollider = true
  lShin.shape = boxShape(vec3(0.055, 0.17, 0.055))
  lShin.colliderOffset = transform(identityQuat[float64](), vec3(0.0, -0.18, 0.0))
  lShin.friction = 0.6
  discard result.addLink(lShin)

  result.forwardKinematics()

proc main() =
  var w = initWorld[float64]()
  discard w.createStaticBox(vec3(20.0, 0.5, 20.0), vec3(0.0, -0.5, 0.0))
  let artH = w.addArticulation(buildRagdoll(vec3(0.0, 1.6, 0.0)))
  let artIdx = w.getArticulationIdx(artH)

  var peakArtContacts = 0
  let dt = 1.0 / 60.0
  for _ in 0 ..< 180:
    w.step(dt)
    if w.scratch.artContacts.len > peakArtContacts:
      peakArtContacts = w.scratch.artContacts.len

  let torsoY = w.articulations[artIdx].basePos.y
  let torsoSpd = length(w.articulations[artIdx].baseVel.lin)
  var allFinite = classify(torsoY) notin {fcNan, fcInf, fcNegInf}
  for li in 0 ..< w.articulations[artIdx].links.len:
    let p = w.articulations[artIdx].xWorld[li].r
    if classify(p.x) in {fcNan, fcInf, fcNegInf} or
       classify(p.y) in {fcNan, fcInf, fcNegInf} or
       classify(p.z) in {fcNan, fcInf, fcNegInf}:
      allFinite = false

  doAssert allFinite, "Non-finite ragdoll link pose detected"
  doAssert torsoY >= 0.05 and torsoY <= 0.50, "Unexpected ragdoll torsoY=" & $torsoY
  doAssert torsoSpd < 0.10, "Ragdoll did not settle: torsoSpd=" & $torsoSpd
  doAssert peakArtContacts >= 4, "Expected >= 4 peak articulation contacts, got " & $peakArtContacts

  echo fmt"[ragdoll] PASS: torsoY={torsoY:.4f} m, torsoSpd={torsoSpd:.4f} m/s, peakArtContacts={peakArtContacts}, finite={allFinite}"

main()
