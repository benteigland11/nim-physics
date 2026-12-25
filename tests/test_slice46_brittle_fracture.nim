## Build Slice 46 — 3D Brittle Fracture & Convex Voronoi Fragmentation
## 10-Gate Verification & Adversarial Test Suite (f64 & f32).

import std/[unittest, math, algorithm]
import nim_physics

template computeWorldMomentum[T: SomeFloat](
  w: PhysicsWorld[T];
  outMass: var T;
  outP: var Vec3[T];
  outL: var Vec3[T];
) =
  outMass = T(0)
  outP = zeroVec3[T]()
  outL = zeroVec3[T]()
  for i in 0 ..< w.arena.len:
    if w.arena.sims[i].kind != btDynamic:
      continue
    let invM = w.arena.sims[i].invMass
    if invM <= T(0):
      continue
    let m = T(1) / invM
    let pos = w.arena.sims[i].pos
    let vel = w.arena.states[i].linVel
    let ang = w.arena.states[i].angVel
    outMass += m
    outP = outP + vel * m
    # Compute I_world * ang from diagonal body inertia
    let q = w.arena.sims[i].rot
    let invI = w.arena.sims[i].invInertiaBody
    let iBody = vec3(
      if invI.x > T(0): T(1) / invI.x else: T(0),
      if invI.y > T(0): T(1) / invI.y else: T(0),
      if invI.z > T(0): T(1) / invI.z else: T(0),
    )
    let wLocal = rotate(inverse(q), ang)
    let lBodyLocal = vec3(iBody.x * wLocal.x, iBody.y * wLocal.y, iBody.z * wLocal.z)
    let lSpin = rotate(q, lBodyLocal)
    outL = outL + cross(pos, vel * m) + lSpin

suite "Slice 46 — 3D Brittle Fracture & Convex Voronoi Fragmentation":

  test "S46-1: exact half-space clipping, Euler chi = 2, and degenerate cuts (f64 & f32)":
    template runS46_1(T: typedesc) =
      let tol = when T is float32: T(1e-5) else: T(1e-13)
      let box = makeBoxPolyhedron(cfVec3(T(1), T(1), T(1)))
      check polyEulerCharacteristic(box) == 2

      # Axis-aligned half cut
      let half = clipHalfSpace(box, cfVec3(T(1), T(0), T(0)), T(0))
      check polyEulerCharacteristic(half) == 2
      check abs(polyMassProperties(half, T(1)).volume - T(4)) <= tol

      # Exact edge cut (x + y <= 0)
      let edgeCut = clipHalfSpace(box, cfVec3(T(1), T(1), T(0)), T(0))
      check polyEulerCharacteristic(edgeCut) == 2
      check abs(polyMassProperties(edgeCut, T(1)).volume - T(4)) <= tol

      # Exact 3-vertex corner cut (x + y + z <= 1) -> removes tet of vol 4/3
      let vertCut = clipHalfSpace(box, cfVec3(T(1), T(1), T(1)), T(1))
      check polyEulerCharacteristic(vertCut) == 2
      check abs(polyMassProperties(vertCut, T(1)).volume - (T(8) - T(4) / T(3))) <= tol

      # Coplanar face cut (x <= 1) leaves box unchanged
      let cop = clipHalfSpace(box, cfVec3(T(1), T(0), T(0)), T(1))
      check polyEulerCharacteristic(cop) == 2
      check abs(polyMassProperties(cop, T(1)).volume - T(8)) <= tol

      # Empty half-space cut (x <= -1) returns empty polyhedron
      let emptyP = clipHalfSpace(box, cfVec3(T(1), T(0), T(0)), T(-1))
      check emptyP.faces.len == 0

    runS46_1(float64)
    runS46_1(float32)

  test "S46-2: bounded 3D Voronoi tessellation (K = 2, 8, 16, 32, 64) invariants (f64 & f32)":
    template runS46_2(T: typedesc) =
      let tol = when T is float32: T(2e-5) else: T(1e-13)
      let box = makeBoxPolyhedron(cfVec3(T(1.0), T(0.6), T(0.4)))
      let parentProps = polyMassProperties(box, T(2500))
      let iScale = parentProps.inertiaCom[0] + parentProps.inertiaCom[4] + parentProps.inertiaCom[8]

      for k in [2, 8, 16, 32, 64]:
        var cfg = defaultVoronoiConfig[T](fragmentCount = k, seed = uint64(4600 + k), density = T(2500))
        cfg.seedMode = cfsmUniform
        let res = voronoiFracturePolyhedron(box, cfg)
        check res.fragments.len == k
        check abs(res.totalVolume - parentProps.volume) / parentProps.volume <= tol
        check abs(res.totalMass - parentProps.mass) / parentProps.mass <= tol
        check res.crackArea > T(0)

        var comSum = cfZeroVec3[T]()
        var iSteiner: array[9, T]
        for frag in res.fragments:
          check polyEulerCharacteristic(frag.poly) == 2
          comSum = comSum + frag.localCom * frag.mass
          let r = frag.localCom
          let r2 = cfLengthSq(r)
          let q = frag.principalRot
          let ex = cfRotateVec(q, cfVec3(T(1), T(0), T(0)))
          let ey = cfRotateVec(q, cfVec3(T(0), T(1), T(0)))
          let ez = cfRotateVec(q, cfVec3(T(0), T(0), T(1)))
          let cols = [ex, ey, ez]
          let lam = [frag.principalInertia.x, frag.principalInertia.y, frag.principalInertia.z]
          for a in 0 ..< 3:
            for b in 0 ..< 3:
              var iLoc = T(0)
              for c in 0 ..< 3:
                let va = if a == 0: cols[c].x elif a == 1: cols[c].y else: cols[c].z
                let vb = if b == 0: cols[c].x elif b == 1: cols[c].y else: cols[c].z
                iLoc += lam[c] * va * vb
              let ra = if a == 0: r.x elif a == 1: r.y else: r.z
              let rb = if b == 0: r.x elif b == 1: r.y else: r.z
              let delta = if a == b: T(1) else: T(0)
              iSteiner[a * 3 + b] += iLoc + frag.mass * (r2 * delta - ra * rb)

        let comErr = cfLength(comSum * (T(1) / res.totalMass) - parentProps.com)
        check comErr <= tol
        var maxIErr = T(0)
        for idx in 0 ..< 9:
          maxIErr = max(maxIErr, abs(iSteiner[idx] - parentProps.inertiaCom[idx]))
        check maxIErr / iScale <= tol

    runS46_2(float64)
    runS46_2(float32)

  test "S46-3: impact-radial seeding (>= 3x finer near impact) & plane-slice exact split":
    template runS46_3(T: typedesc) =
      let box = makeBoxPolyhedron(cfVec3(T(1.0), T(1.0), T(0.5)))
      var cfg = defaultVoronoiConfig[T](fragmentCount = 16, seed = 42'u64, density = T(2500))
      cfg.seedMode = cfsmImpactRadial
      cfg.impactLocal = cfVec3(T(0.95), T(0), T(0))
      cfg.radialPower = T(2.0)
      cfg.radialFraction = T(0.75)
      let res = voronoiFracturePolyhedron(box, cfg)
      check res.fragments.len == 16

      var byDist: seq[tuple[d: T, vol: T]] = @[]
      for frag in res.fragments:
        byDist.add((d: cfLength(frag.localCom - cfg.impactLocal), vol: frag.volume))
      byDist.sort(proc(a, b: tuple[d: T, vol: T]): int = cmp(a.d, b.d))
      var nearVol = T(0)
      var farVol = T(0)
      for i in 0 ..< 4:
        nearVol += byDist[i].vol
        farVol += byDist[byDist.len - 1 - i].vol
      check farVol / nearVol >= T(3.0)

      # Plane-slice exact 2-half split
      var pCfg = defaultVoronoiConfig[T](fragmentCount = 2, seed = 7'u64, density = T(2000))
      pCfg.seedMode = cfsmPlaneSlice
      pCfg.impactLocal = cfZeroVec3[T]()
      pCfg.sliceNormal = cfVec3(T(0), T(1), T(0))
      let pRes = voronoiFracturePolyhedron(box, pCfg)
      check pRes.fragments.len == 2
      let tol = when T is float32: T(1e-5) else: T(1e-13)
      check abs(pRes.fragments[0].volume - T(2.0)) <= tol
      check abs(pRes.fragments[1].volume - T(2.0)) <= tol

    runS46_3(float64)
    runS46_3(float32)

  test "S46-4: 6-DoF zero-momentum blast projection (f64 & f32)":
    template runS46_4(T: typedesc) =
      let masses = @[T(1.2), T(0.8), T(1.5), T(0.6), T(2.1), T(0.9), T(1.1), T(0.7)]
      let relPos = @[
        cfVec3(T( 0.4), T( 0.2), T( 0.1)), cfVec3(T(-0.3), T( 0.5), T(-0.2)),
        cfVec3(T( 0.1), T(-0.4), T( 0.3)), cfVec3(T(-0.5), T(-0.1), T(-0.4)),
        cfVec3(T( 0.2), T( 0.3), T(-0.5)), cfVec3(T(-0.2), T(-0.6), T( 0.2)),
        cfVec3(T( 0.6), T(-0.2), T(-0.1)), cfVec3(T(-0.4), T( 0.1), T( 0.5)),
      ]
      var rawVel = newSeq[CfVec3[T]](masses.len)
      for i in 0 ..< masses.len:
        rawVel[i] = relPos[i] * T(6.0) + cfVec3(T(2.0), T(-1.3), T(0.7))

      let blast = projectZeroMomentumBlast(masses, relPos, rawVel)
      var rMean = cfZeroVec3[T]()
      var mTot = T(0)
      for i in 0 ..< masses.len:
        mTot += masses[i]
        rMean = rMean + relPos[i] * masses[i]
      rMean = rMean * (T(1) / mTot)

      var pNet = cfZeroVec3[T]()
      var lNet = cfZeroVec3[T]()
      var ke = T(0)
      for i in 0 ..< masses.len:
        pNet = pNet + blast[i] * masses[i]
        lNet = lNet + cfCross(relPos[i] - rMean, blast[i]) * masses[i]
        ke += T(0.5) * masses[i] * cfLengthSq(blast[i])

      let tol = when T is float32: T(1e-4) else: T(1e-13)
      check cfLength(pNet) <= tol
      check cfLength(lNet) <= tol
      check ke > T(1.0)

    runS46_4(float64)
    runS46_4(float32)

  test "S46-5: E2E PhysicsWorld.step() projectile vs brittle block (substeps=4, e=0.3, exact M/P/L)":
    template runS46_5(T: typedesc) =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 4
      cfg.enableSleeping = false
      var w = initWorld[T](cfg = cfg, initialBodyCap = 64)

      # Brittle dynamic block at origin (density 200, vol 8 -> mass 1600? Let's use halfExtents 0.5 -> vol 1, density 100 -> mass 100)
      let blockH = w.createBody(BodyDef[T](
        kind: btDynamic,
        pos: vec3(T(0), T(0), T(0)),
        rot: identityQuat[T](),
        linVel: zeroVec3[T](),
        angVel: zeroVec3[T](),
        mass: T(100.0),
        shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))),
        friction: T(0.4),
        restitution: T(0.3),
        gravityScale: T(1),
      ))
      var bDesc = defaultBrittleBodyDesc[T](impulseThreshold = T(40.0), fragmentCount = 12, density = T(100.0))
      bDesc.fractureToughnessGc = T(20.0)
      bDesc.blastSpeed = T(1.5)
      bDesc.maxGeneration = 1
      bDesc.skinInset = T(0)
      check w.registerBrittleBody(blockH, bDesc)

      # Fast dynamic projectile approaching from -X (triggers speculative contact inside substeps=4!)
      let projH = w.createBody(BodyDef[T](
        kind: btDynamic,
        pos: vec3(T(-0.92), T(0.08), T(0.05)),
        rot: identityQuat[T](),
        linVel: vec3(T(20.0), T(0), T(0)),
        angVel: zeroVec3[T](),
        mass: T(10.0),
        shape: sphereShape(T(0.25)),
        friction: T(0.4),
        restitution: T(0.3),
        gravityScale: T(1),
      ))
      check projH.isValid()

      # Twin world without fracture to isolate exact fracture-transition M/P/L conservation
      var wRef = initWorld[T](cfg = cfg, initialBodyCap = 16)
      discard wRef.createBody(BodyDef[T](
        kind: btDynamic, pos: vec3(T(0), T(0), T(0)), rot: identityQuat[T](),
        linVel: zeroVec3[T](), angVel: zeroVec3[T](), mass: T(100.0),
        shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))),
        friction: T(0.4), restitution: T(0.3), gravityScale: T(1),
      ))
      discard wRef.createBody(BodyDef[T](
        kind: btDynamic, pos: vec3(T(-0.92), T(0.08), T(0.05)), rot: identityQuat[T](),
        linVel: vec3(T(20.0), T(0), T(0)), angVel: zeroVec3[T](), mass: T(10.0),
        shape: sphereShape(T(0.25)),
        friction: T(0.4), restitution: T(0.3), gravityScale: T(1),
      ))

      var mRef, mAfter: T
      var pRef, pAfter, lRef, lAfter: Vec3[T]
      let dt = T(1.0 / 60.0)
      var fracStep = -1
      var fragCount = 0
      for stepIdx in 0 ..< 15:
        w.step(dt)
        wRef.step(dt)
        if w.fractureEvents.len > 0 and fracStep < 0:
          fracStep = stepIdx
          fragCount = w.fractureEvents[0].childHandles.len
          computeWorldMomentum(wRef, mRef, pRef, lRef)
          computeWorldMomentum(w, mAfter, pAfter, lAfter)
          break

      check fracStep >= 0
      check fragCount == 12
      check not w.arena.isAlive(blockH)
      check w.bodyCount == 13 # 1 projectile + 12 fragments

      let tol = when T is float32: T(1e-4) else: T(1e-13)
      check abs(mAfter - mRef) / mRef <= tol
      check length(pAfter - pRef) / max(T(1), length(pRef)) <= tol
      check length(lAfter - lRef) / max(T(1), length(lRef) + length(pRef)) <= tol

      # Step 20 more frames and verify no NaN/Inf and bounded speeds
      for _ in 0 ..< 20:
        w.step(dt)
      for i in 0 ..< w.arena.len:
        let p = w.arena.sims[i].pos
        let v = w.arena.states[i].linVel
        check not (isNaN(p.x) or isNaN(p.y) or isNaN(p.z))
        check not (isNaN(v.x) or isNaN(v.y) or isNaN(v.z))
        check length(v) < T(100.0)

    runS46_5(float64)
    runS46_5(float32)

  test "S46-6: E2E static-to-dynamic anchored wall fracture (anchorPlaneNormal = +Y)":
    template runS46_6(T: typedesc) =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      cfg.substeps = 4
      cfg.enableSleeping = false
      var w = initWorld[T](cfg = cfg, initialBodyCap = 64)

      discard w.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))

      # Static concrete wall standing from y = 0 to y = 2.0 (center y = 1.0)
      let wallH = w.createBody(BodyDef[T](
        kind: btStatic,
        pos: vec3(T(0), T(1.0), T(0)),
        rot: identityQuat[T](),
        shape: boxShape(vec3(T(0.2), T(1.0), T(1.0))),
        friction: T(0.6),
        restitution: T(0.1),
      ))
      var wDesc = defaultBrittleBodyDesc[T](impulseThreshold = T(30.0), fragmentCount = 12, density = T(2400.0))
      wDesc.anchorPlaneNormal = vec3(T(0), T(1), T(0))
      wDesc.anchorPlaneDist = T(0.55) # Bottom base shards stay btStatic
      wDesc.staticBlastSpeed = T(2.5)
      wDesc.maxGeneration = 1
      check w.registerBrittleBody(wallH, wDesc)

      # Heavy wrecking ball hitting upper wall
      discard w.createBody(BodyDef[T](
        kind: btDynamic,
        pos: vec3(T(-0.9), T(1.3), T(0)),
        rot: identityQuat[T](),
        linVel: vec3(T(18.0), T(0), T(0)),
        mass: T(15.0),
        shape: sphereShape(T(0.3)),
        friction: T(0.4),
        restitution: T(0.2),
        gravityScale: T(0),
      ))

      let dt = T(1.0 / 60.0)
      var shattered = false
      var anchoredCount = 0
      var dynamicCount = 0
      for _ in 0 ..< 20:
        w.step(dt)
        if w.fractureEvents.len > 0:
          shattered = true
          for ch in w.fractureEvents[0].childHandles:
            let idx = int(w.arena.denseIndex(ch))
            if w.arena.sims[idx].kind == btStatic:
              inc anchoredCount
            else:
              inc dynamicCount
          break

      check shattered
      check anchoredCount >= 1
      check dynamicCount >= 4

      # Simulate post-shatter scatter
      for _ in 0 ..< 20:
        w.step(dt)
      for i in 0 ..< w.arena.len:
        check not isNaN(w.arena.sims[i].pos.y)

    runS46_6(float64)
    runS46_6(float32)

  test "S46-7: multi-generation recursive fracture (falling glass slab gen 0 -> 1 -> 2)":
    template runS46_7(T: typedesc) =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      cfg.substeps = 2
      cfg.enableSleeping = false
      var w = initWorld[T](cfg = cfg, initialBodyCap = 128)

      discard w.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))

      # Glass slab dropped from height onto floor (halfExtents 0.8 x 0.1 x 0.8 -> vol 0.512, mass 12.8 at density 25)
      let slabH = w.createBody(BodyDef[T](
        kind: btDynamic,
        pos: vec3(T(0), T(3.0), T(0)),
        rot: normalize(quatFromAxisAngle(vec3(T(1), T(0), T(0.4)), T(0.35))),
        linVel: vec3(T(0), T(-6.0), T(0)),
        mass: T(12.8),
        shape: boxShape(vec3(T(0.8), T(0.1), T(0.8))),
        friction: T(0.3),
        restitution: T(0.15),
        gravityScale: T(1),
      ))
      var gDesc = defaultBrittleBodyDesc[T](impulseThreshold = T(1.5), fragmentCount = 6, density = T(25.0))
      gDesc.maxGeneration = 2
      gDesc.cooldownSteps = 5
      gDesc.minFragmentMass = T(0.5)
      gDesc.blastSpeed = T(1.2)
      check w.registerBrittleBody(slabH, gDesc)

      let dt = T(1.0 / 60.0)
      var gen1Step = -1
      var gen2Step = -1
      var maxGenSeen = 0
      for stepIdx in 0 ..< 90:
        w.step(dt)
        for ev in w.fractureEvents:
          maxGenSeen = max(maxGenSeen, ev.generation)
          if ev.generation == 1 and gen1Step < 0:
            gen1Step = stepIdx
          elif ev.generation == 2 and gen2Step < 0:
            gen2Step = stepIdx

      check gen1Step >= 0
      check gen2Step >= gen1Step + 5 # cooldownSteps respected!
      check maxGenSeen == 2 # maxGeneration cap respected (no gen 3!)
      check w.bodyCount <= 50 # no runaway debris

    runS46_7(float64)
    runS46_7(float32)

  test "S46-8: Griffith energy gating blocks weak impacts & 0.00 Allocs/step for skConvexHull":
    var cfg = defaultSolverConfig[float64]()
    cfg.gravity = vec3(0.0, -9.81, 0.0)
    cfg.substeps = 2
    cfg.enableSleeping = false
    var w = initWorld[float64](cfg = cfg, initialBodyCap = 32)
    w.reserveScratch(32, 128, 256)

    discard w.createStaticBox(vec3(10.0, 0.5, 10.0), vec3(0.0, -0.5, 0.0))

    # Build a convex-hull brittle block resting on floor with high Griffith toughness G_c
    let poly = makeBoxPolyhedron(cfVec3(0.3'f64, 0.3'f64, 0.3'f64))
    let tris = triangulatePolyhedron(poly)
    var verts = newSeq[Vec3[float64]](poly.vertices.len)
    for i in 0 ..< poly.vertices.len:
      verts[i] = fromCfVec3(poly.vertices[i])
    let hullH = w.createBody(BodyDef[float64](
      kind: btDynamic,
      pos: vec3(0.0, 0.31, 0.0),
      rot: identityQuat[float64](),
      mass: 20.0,
      shape: convexHullShape(verts, tris, 0.0),
      friction: 0.5,
      restitution: 0.05,
      gravityScale: 1.0,
    ))
    var desc = defaultBrittleBodyDesc[float64](impulseThreshold = 0.5, fragmentCount = 8, density = 20.0 / 0.216)
    desc.fractureToughnessGc = 1.0e5 # Huge G_c -> E_avail < G_c * A_crack must block fracture!
    check w.registerBrittleBody(hullH, desc)

    let dt = 1.0 / 60.0
    # Part A: Resting contact exceeds impulseThreshold (0.5), but Griffith G_c blocks fracture
    for _ in 0 ..< 10:
      w.step(dt)
    check w.arena.isAlive(hullH)
    check w.fractureSystem.totalEvents == 0'u64

    # Part B: Sub-threshold steady-state skConvexHull stepping must allocate 0 bytes
    var subDesc = defaultBrittleBodyDesc[float64](impulseThreshold = 1000.0, fragmentCount = 8, density = 20.0 / 0.216)
    subDesc.fractureToughnessGc = 1.0e5
    check w.registerBrittleBody(hullH, subDesc)
    for _ in 0 ..< 10:
      w.step(dt)
    when defined(nimAllocStats):
      let before = getAllocStats()
      for _ in 0 ..< 20:
        w.step(dt)
      let after = getAllocStats()
      let delta = after - before
      check $delta == "(allocCount: 0, deallocCount: 0)"
    else:
      for _ in 0 ..< 20:
        w.step(dt)
    check w.arena.isAlive(hullH)
    check w.fractureSystem.totalEvents == 0'u64

  test "S46-9: adversarial parameter sweep (scales 0.2..4.0m, speeds 2..60m/s, mass ratios 0.05..20x, K=4..32)":
    template runSweep(T: typedesc) =
      type CaseSpec = tuple[scale: float64, speed: float64, massRatio: float64, k: int]
      const cases: array[6, CaseSpec] = [
        (0.2,  60.0, 0.05,  4),
        (0.5,  15.0, 0.25,  8),
        (1.0,  25.0, 1.0,  16),
        (2.0,  10.0, 5.0,  12),
        (4.0,   2.5, 20.0,  8),
        (0.8,  40.0, 2.0,  32),
      ]
      for ci in 0 ..< cases.len:
        let c = cases[ci]
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        cfg.substeps = 2
        cfg.enableSleeping = false
        var w = initWorld[T](cfg = cfg, initialBodyCap = c.k + 8)

        let half = T(0.5 * c.scale)
        let blockMass = T(10.0)
        let vol = T(c.scale * c.scale * c.scale)
        let density = blockMass / vol
        let bH = w.createBody(BodyDef[T](
          kind: btDynamic,
          pos: zeroVec3[T](),
          rot: identityQuat[T](),
          mass: blockMass,
          shape: boxShape(vec3(half, half, half)),
          friction: T(0.3),
          restitution: T(0.2),
          gravityScale: T(1),
        ))
        var desc = defaultBrittleBodyDesc[T](impulseThreshold = T(1.0), fragmentCount = c.k, density = density)
        desc.maxGeneration = 1
        desc.minFragmentVolume = vol * T(1e-6)
        desc.seed = uint64(9000 + ci)
        check w.registerBrittleBody(bH, desc)

        let pR = T(0.2 * c.scale)
        let projMass = blockMass * T(c.massRatio)
        discard w.createBody(BodyDef[T](
          kind: btDynamic,
          pos: vec3(-(half + pR + T(0.02 * c.scale)), T(0.05 * c.scale), zeroVec3[T]().z),
          rot: identityQuat[T](),
          linVel: vec3(T(c.speed), T(0), T(0)),
          mass: projMass,
          shape: sphereShape(pR),
          friction: T(0.3),
          restitution: T(0.2),
          ccdEnabled: true,
          gravityScale: T(1),
        ))

        let dt = T(1.0 / 60.0)
        for _ in 0 ..< 15:
          w.step(dt)
        for i in 0 ..< w.arena.len:
          let p = w.arena.sims[i].pos
          let v = w.arena.states[i].linVel
          check not (isNaN(p.x) or isNaN(p.y) or isNaN(p.z) or isNaN(v.x) or isNaN(v.y) or isNaN(v.z))
          check classify(p.x) != fcInf and classify(v.x) != fcInf
          if w.arena.sims[i].colliderKind == ckConvex and w.arena.sims[i].shape.kind == skConvexHull:
            check w.arena.sims[i].shape.vertices.len >= 4
            check w.arena.sims[i].shape.hullTris.len >= 4

    runSweep(float64)
    runSweep(float32)

  test "S46-10: bitwise determinism S == T1 == T4 == T8 across serial and parallel step (f64 & f32)":
    proc runDet[T: SomeFloat]() =
      proc buildDetWorld(): PhysicsWorld[T] =
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.substeps = 4
        cfg.enableSleeping = false
        result = initWorld[T](cfg = cfg, initialBodyCap = 64)
        discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
        let bH = result.createBody(BodyDef[T](
          kind: btDynamic,
          pos: vec3(T(0), T(1.2), T(0)),
          rot: identityQuat[T](),
          mass: T(50.0),
          shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))),
          friction: T(0.4),
          restitution: T(0.25),
          gravityScale: T(1),
        ))
        var desc = defaultBrittleBodyDesc[T](impulseThreshold = T(15.0), fragmentCount = 10, density = T(50.0))
        desc.blastSpeed = T(1.0)
        desc.maxGeneration = 1
        discard result.registerBrittleBody(bH, desc)
        discard result.createBody(BodyDef[T](
          kind: btDynamic,
          pos: vec3(T(-1.0), T(1.25), T(0.05)),
          rot: identityQuat[T](),
          linVel: vec3(T(16.0), T(0), T(0)),
          mass: T(8.0),
          shape: sphereShape(T(0.25)),
          friction: T(0.4),
          restitution: T(0.25),
          gravityScale: T(1),
        ))

      let dt = T(1.0 / 60.0)
      var wSerial = buildDetWorld()
      for _ in 0 ..< 25:
        wSerial.step(dt)
      let hSerial = worldStateHash(wSerial)
      check wSerial.fractureSystem.totalEvents >= 1'u64

      for nt in [1, 4, 8]:
        var wPar = buildDetWorld()
        var pool = initForkJoinPool(nt)
        for _ in 0 ..< 25:
          wPar.stepParallel(dt, pool)
        let hPar = worldStateHash(wPar)
        pool.shutdown()
        check hPar == hSerial

    runDet[float64]()
    runDet[float32]()
