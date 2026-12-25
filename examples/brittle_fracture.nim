## Runnable Example — 3D Brittle Fracture & Convex Voronoi Fragmentation
##
## Demonstrates:
##   1. Projectile shattering an anchored static concrete wall (foundation stays static,
##      upper shards become dynamic and scatter).
##   2. Falling glass slab undergoing multi-generation shatter (gen 0 -> gen 1 -> gen 2).

import std/[strformat, strutils]
import nim_physics

proc runAnchoredWallDemo() =
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.81, 0.0)
  cfg.substeps = 4
  cfg.enableSleeping = false
  var w = initWorld[float64](cfg = cfg, initialBodyCap = 64)

  discard w.createStaticBox(vec3(20.0, 0.5, 20.0), vec3(0.0, -0.5, 0.0))

  let wall = w.createBody(BodyDef[float64](
    kind: btStatic,
    pos: vec3(0.0, 1.0, 0.0),
    rot: identityQuat[float64](),
    shape: boxShape(vec3(0.2, 1.0, 1.0)),
    friction: 0.6,
    restitution: 0.1,
  ))
  var desc = defaultBrittleBodyDesc[float64](impulseThreshold = 30.0, fragmentCount = 12, density = 2400.0)
  desc.anchorPlaneNormal = vec3(0.0, 1.0, 0.0)
  desc.anchorPlaneDist = 0.55
  desc.staticBlastSpeed = 2.5
  desc.maxGeneration = 1
  discard w.registerBrittleBody(wall, desc)

  discard w.createBody(BodyDef[float64](
    kind: btDynamic,
    pos: vec3(-0.9, 1.3, 0.0),
    rot: identityQuat[float64](),
    linVel: vec3(18.0, 0.0, 0.0),
    mass: 15.0,
    shape: sphereShape(0.3),
    friction: 0.4,
    restitution: 0.2,
    gravityScale: 0.0,
  ))

  var staticShards = 0
  var dynShards = 0
  for stepIdx in 0 ..< 40:
    w.step(1.0 / 60.0)
    if w.fractureEvents.len > 0:
      let ev = w.fractureEvents[0]
      for ch in ev.childHandles:
        if w.arena.sims[int(w.arena.denseIndex(ch))].kind == btStatic:
          inc staticShards
        else:
          inc dynShards
      echo fmt"[Wall] Shattered at step {stepIdx}: {ev.childHandles.len} shards ({staticShards} anchored static, {dynShards} dynamic), crackArea={ev.crackArea:.3f} m^2"

  echo fmt"[Wall] Final live bodies={w.bodyCount}, stateHash=0x{toHex(worldStateHash(w), 16)}"

proc runFallingGlassDemo() =
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.81, 0.0)
  cfg.substeps = 2
  cfg.enableSleeping = false
  var w = initWorld[float64](cfg = cfg, initialBodyCap = 128)

  discard w.createStaticBox(vec3(20.0, 0.5, 20.0), vec3(0.0, -0.5, 0.0))

  let slab = w.createBody(BodyDef[float64](
    kind: btDynamic,
    pos: vec3(0.0, 3.0, 0.0),
    rot: normalize(quatFromAxisAngle(vec3(1.0, 0.0, 0.4), 0.35)),
    linVel: vec3(0.0, -6.0, 0.0),
    mass: 12.8,
    shape: boxShape(vec3(0.8, 0.1, 0.8)),
    friction: 0.3,
    restitution: 0.15,
    gravityScale: 1.0,
  ))
  var desc = defaultBrittleBodyDesc[float64](impulseThreshold = 1.5, fragmentCount = 6, density = 25.0)
  desc.maxGeneration = 2
  desc.cooldownSteps = 5
  desc.minFragmentMass = 0.5
  desc.blastSpeed = 1.2
  discard w.registerBrittleBody(slab, desc)

  var totalEvents = 0
  for stepIdx in 0 ..< 90:
    w.step(1.0 / 60.0)
    for ev in w.fractureEvents:
      inc totalEvents
      echo fmt"[Glass] Gen-{ev.generation} fracture at step {stepIdx}: {ev.childHandles.len} shards, J={ev.totalImpulse:.2f} N*s"

  echo fmt"[Glass] Total fracture events={totalEvents}, final live bodies={w.bodyCount}, stateHash=0x{toHex(worldStateHash(w), 16)}"

when isMainModule:
  runAnchoredWallDemo()
  runFallingGlassDemo()
