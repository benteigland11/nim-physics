## Build Slice 16 Verification Suite:
##   - RK4-Z1: Zero-alloc ArtRk4Scratch bitwise match + 0.00 allocs/step
##   - HYD-1: Central Monaghan-Cleary boundary viscosity (exact P & L conservation, passive)
##   - HYD-2: Opt-in Akinci (2013) cohesion C(r) + curvature surface tension (droplet rounding, P & L)
##   - HYD-3: Opt-in Akinci (2013) fluid-solid adhesion A(r) (symmetric pull, P & L)
##   - HYD-4: Zero-cost opt-in off switch (bitwise identical when nu_b = gamma = beta = 0)
##   - MPW-1: 4-paradigm zero-G momentum conservation (Fluid + Rigid + Soft + Articulation)
##   - MPW-2: 4-paradigm gravity tank stability & buoyancy
##   - MPW-3: Direct Rigid-Articulation 2-way narrowphase contact (restitution, P conservation, friction passivity)
##   - MPW-4: Direct Rigid-Soft + Fluid 3-way simultaneous coupling (0.00 allocs/step with SoftRigidScratch)
##   - MPW-5: Bitwise determinism across serial & T=1,2,4,8
##   - MPW-6: Steady-state heap allocations == 0.00/step (serial & T=4, ALL features active)
##   - MPW-7: Static immovability, sleeping wake, dead-handle safety
##   - MPW-8: Turbulent Morton Z-order fluid locality determinism & zero-alloc check

import std/[unittest, math]
import ../src/nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

proc buildArtFromLinks[T: SomeFloat](
  links: openArray[ArtLinkDef[T]];
  floatingBase: bool;
): Articulation[T] =
  result = initArticulation[T](floatingBase = floatingBase)
  for l in links:
    discard result.addLink(l)
  result.finalizeArticulation()

proc makeArt2[T: SomeFloat](basePos, baseLinVel: Vec3[T]): Articulation[T] =
  var links: seq[ArtLinkDef[T]] = @[]
  let boxShape = boxShape(vec3(T(0.08), T(0.08), T(0.08)))
  let boxI = boxInertia(T(1.5), vec3(T(0.08), T(0.08), T(0.08)))
  let iMat = mat3FromColumns(
    vec3(boxI.x, T(0), T(0)),
    vec3(T(0), boxI.y, T(0)),
    vec3(T(0), T(0), boxI.z),
  )
  links.add(ArtLinkDef[T](
    parent: -1'i32, jointKind: ajFixed, axis: vec3(T(0), T(0), T(1)),
    xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
    mass: T(1.5), com: zeroVec3[T](), inertiaCom: iMat,
    hasCollider: true, shape: boxShape, colliderOffset: identityTransform[T](),
    friction: T(0.3), restitution: T(0.5),
  ))
  links.add(ArtLinkDef[T](
    parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
    xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.20), T(0), T(0))),
    mass: T(1.2), com: zeroVec3[T](), inertiaCom: iMat,
    hasCollider: true, shape: boxShape, colliderOffset: identityTransform[T](),
    friction: T(0.3), restitution: T(0.5),
  ))
  result = buildArtFromLinks[T](links, true)
  result.basePos = basePos
  result.baseVel = spatialVec(zeroVec3[T](), baseLinVel)
  result.forwardKinematics()

proc totalLinearMomentum[T: SomeFloat](
  f: PbfFluidSystem[T];
  w: PhysicsWorld[T];
  rHandles: openArray[BodyHandle];
  softs: openArray[SoftBody[T]];
  arts: var openArray[Articulation[T]];
): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< f.pos.len:
    result = result + f.vel[i] * f.particleMass
  for h in rHandles:
    let idx = w.arena.denseIndex(h)
    if idx >= 0 and w.arena.sims[idx].invMass > T(0):
      result = result + w.arena.states[idx].linVel * (T(1) / w.arena.sims[idx].invMass)
  for s in 0 ..< softs.len:
    for i in 0 ..< softs[s].localPos.len:
      if softs[s].invMass[i] > T(0):
        result = result + softs[s].vel[i] * (T(1) / softs[s].invMass[i])
  for a in 0 ..< arts.len:
    arts[a].forwardKinematics()
    for l in 0 ..< arts[a].links.len:
      let m = arts[a].links[l].mass
      if m <= T(0): continue
      let xW = arts[a].xWorld[l]
      let eT = transpose(xW.E)
      let vCom = eT * arts[a].v[l].lin + cross(eT * arts[a].v[l].ang, eT * arts[a].links[l].com)
      result = result + vCom * m

proc totalAngularMomentumOrigin[T: SomeFloat](
  f: PbfFluidSystem[T];
  w: PhysicsWorld[T];
  rHandles: openArray[BodyHandle];
): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< f.pos.len:
    result = result + cross(f.pos[i], f.vel[i] * f.particleMass)
  for h in rHandles:
    let idx = w.arena.denseIndex(h)
    if idx >= 0 and w.arena.sims[idx].invMass > T(0):
      let m = T(1) / w.arena.sims[idx].invMass
      result = result + cross(w.arena.sims[idx].pos, w.arena.states[idx].linVel * m)
      let iw = inverse(w.arena.sims[idx].invInertiaWorld)
      result = result + iw * w.arena.states[idx].angVel

proc totalFluidRigidKE[T: SomeFloat](
  f: PbfFluidSystem[T];
  w: PhysicsWorld[T];
  rHandles: openArray[BodyHandle];
): T =
  result = T(0)
  for i in 0 ..< f.pos.len:
    result += T(0.5) * f.particleMass * lengthSq(f.vel[i])
  for h in rHandles:
    let idx = w.arena.denseIndex(h)
    if idx >= 0 and w.arena.sims[idx].invMass > T(0):
      let m = T(1) / w.arena.sims[idx].invMass
      result += T(0.5) * m * lengthSq(w.arena.states[idx].linVel)
      let iw = inverse(w.arena.sims[idx].invInertiaWorld)
      let om = w.arena.states[idx].angVel
      result += T(0.5) * dot(om, iw * om)

proc runSlice16Suite[T: SomeFloat](precLabel: string) =
  let isF64 = sizeof(T) == 8

  suite "Build Slice 16 [" & precLabel & "]":
    test "RK4-Z1: Zero-alloc ArtRk4Scratch bitwise-exact vs stepArticulationRk4":
      var links: seq[ArtLinkDef[T]] = @[]
      let boxI = boxInertia(T(1.5), vec3(T(0.1), T(0.1), T(0.1)))
      let iMat = mat3FromColumns(
        vec3(boxI.x, T(0), T(0)),
        vec3(T(0), boxI.y, T(0)),
        vec3(T(0), T(0), boxI.z),
      )
      links.add(ArtLinkDef[T](
        parent: -1'i32, jointKind: ajFixed,
        xTree: SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]()),
        mass: T(1.5), inertiaCom: iMat,
      ))
      links.add(ArtLinkDef[T](
        parent: 0'i32, jointKind: ajRevolute, axis: vec3(T(0), T(0), T(1)),
        xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.3), T(0), T(0))),
        mass: T(1.0), inertiaCom: iMat,
      ))
      links.add(ArtLinkDef[T](
        parent: 1'i32, jointKind: ajSpherical,
        xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.3), T(0), T(0))),
        mass: T(0.8), inertiaCom: iMat,
      ))
      var aRef = buildArtFromLinks[T](links, true)
      var aZero = buildArtFromLinks[T](links, true)
      aRef.baseVel = spatialVec(vec3(T(0.3), T(-0.2), T(0.5)), vec3(T(1.0), T(-0.5), T(0.2)))
      aRef.dq[0] = T(1.1); aRef.dq[1] = T(-0.4); aRef.dq[2] = T(0.7); aRef.dq[3] = T(-0.3)
      aZero.baseVel = aRef.baseVel
      aZero.dq = aRef.dq
      var scratch: ArtRk4Scratch[T]
      let g = vec3(T(0), T(-9.81), T(0))
      let dt = T(1.0 / 240.0)
      for _ in 0 ..< 5:
        stepArticulationRk4(aRef, g, dt)
        stepArticulationRk4ZeroAlloc(aZero, g, dt, scratch)
      let allocs = measureAllocDelta:
        for _ in 0 ..< 30:
          stepArticulationRk4ZeroAlloc(aZero, g, dt, scratch)
      for _ in 0 ..< 30:
        stepArticulationRk4(aRef, g, dt)
      var maxDiff = T(0)
      maxDiff = max(maxDiff, length(aRef.basePos - aZero.basePos))
      maxDiff = max(maxDiff, abs(aRef.baseRot.x - aZero.baseRot.x) + abs(aRef.baseRot.y - aZero.baseRot.y) +
                             abs(aRef.baseRot.z - aZero.baseRot.z) + abs(aRef.baseRot.w - aZero.baseRot.w))
      for j in 0 ..< aRef.q.len: maxDiff = max(maxDiff, abs(aRef.q[j] - aZero.q[j]))
      for j in 0 ..< aRef.dq.len: maxDiff = max(maxDiff, abs(aRef.dq[j] - aZero.dq[j]))
      check maxDiff == T(0)
      when defined(nimAllocStats):
        check allocs.allocs == 0

    test "HYD-1: Central Monaghan-Cleary boundary viscosity conserves P & L and is passive":
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T]()
      fCfg.substeps = 1; fCfg.iterations = 0; fCfg.vorticityEps = T(0); fCfg.xsphViscosity = T(0)
      var f = initPbfFluid[T](fCfg, 64)
      f.addFluidBox(vec3(T(-0.10), T(-0.05), T(-0.05)), 4, 4, 4)
      for i in 0 ..< f.vel.len:
        f.vel[i] = vec3(T(1.5), T(0.4), T(-0.2))
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T](); wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      var rDef = defaultBodyDef(
        boxShape(vec3(T(0.07), T(0.07), T(0.07))),
        btDynamic,
        pos = vec3(T(0.14), T(0.03), T(0.02)),
        mass = T(2.0),
      )
      rDef.linVel = vec3(T(-0.8), T(-0.2), T(0.1))
      rDef.linDamping = T(0); rDef.angDamping = T(0)
      let hR = w.createBody(rDef)
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.boundaryViscosity = T(50.0) # high viscosity passivity test
      mpCfg.enableRigidSoftContact = false
      mpCfg.enableRigidArtContact = false
      var c = initMultiPhysicsCoupler[T](mpCfg)
      c.registerRigid(w, f, hR)
      var emptyS: seq[SoftBody[T]] = @[]
      var emptyA: seq[Articulation[T]] = @[]
      let p0 = totalLinearMomentum(f, w, [hR], emptyS, emptyA)
      let l0 = totalAngularMomentumOrigin(f, w, [hR])
      let ke0 = totalFluidRigidKE(f, w, [hR])
      for _ in 0 ..< 15:
        c.stepMultiPhysics(f, w, emptyS, emptyA, zeroVec3[T](), T(1.0 / 120.0))
      let p1 = totalLinearMomentum(f, w, [hR], emptyS, emptyA)
      let l1 = totalAngularMomentumOrigin(f, w, [hR])
      let ke1 = totalFluidRigidKE(f, w, [hR])
      let dp = length(p1 - p0)
      let dl = length(l1 - l0)
      check dp < (if isF64: T(1e-11) else: T(5e-4))
      check dl < (if isF64: T(1e-11) else: T(5e-4))
      check ke1 <= ke0 + (if isF64: T(1e-9) else: T(1e-3))

    test "HYD-2: Akinci (2013) cohesion C(r) + curvature rounds ellipsoid droplet & conserves P":
      let sp = T(0.05)
      let hK = T(2.0) * sp
      check evalCohesionC(T(0), hK) == T(0)
      check evalCohesionC(hK, hK) == T(0)
      check evalCohesionC(T(0.75) * hK, hK) > T(0)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T]()
      fCfg.substeps = 1; fCfg.iterations = 4; fCfg.vorticityEps = T(0); fCfg.xsphViscosity = T(0.01)
      var f = initPbfFluid[T](fCfg, 160)
      f.addFluidBox(vec3(T(-0.125), T(-0.125), T(-0.125)), 6, 6, 6)
      proc aspectRatio(sys: PbfFluidSystem[T]): T =
        var com = zeroVec3[T]()
        for p in sys.pos: com = com + p
        com = com * (T(1) / T(sys.pos.len))
        var maxR = T(0)
        var sumR = T(0)
        for p in sys.pos:
          let r = length(p - com)
          if r > maxR: maxR = r
          sumR += r
        maxR / (sumR / T(sys.pos.len))
      let initRatio = aspectRatio(f)
      var w = initWorld[T](defaultSolverConfig[T]())
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.surfaceTensionGamma = T(0.8)
      mpCfg.useSurfaceCurvature = true
      var c = initMultiPhysicsCoupler[T](mpCfg)
      var emptyS: seq[SoftBody[T]] = @[]
      var emptyA: seq[Articulation[T]] = @[]
      let p0 = totalLinearMomentum(f, w, newSeq[BodyHandle](), emptyS, emptyA)
      for _ in 0 ..< 100:
        c.stepMultiPhysics(f, w, emptyS, emptyA, zeroVec3[T](), T(0.004))
      let finalRatio = aspectRatio(f)
      let p1 = totalLinearMomentum(f, w, newSeq[BodyHandle](), emptyS, emptyA)
      check finalRatio < initRatio * T(0.85)
      check length(p1 - p0) < (if isF64: T(1e-11) else: T(1e-3))

    test "HYD-3: Akinci (2013) adhesion A(r) pulls fluid & solid symmetrically with exact P & L":
      let sp = T(0.05)
      let hK = T(2.0) * sp
      check evalAdhesionA(T(0.4) * hK, hK) == T(0)
      check evalAdhesionA(hK, hK) == T(0)
      check evalAdhesionA(T(0.75) * hK, hK) > T(0)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T]()
      fCfg.substeps = 1; fCfg.iterations = 0; fCfg.vorticityEps = T(0); fCfg.xsphViscosity = T(0)
      var f = initPbfFluid[T](fCfg, 27)
      f.addFluidBox(vec3(T(-0.08), T(-0.05), T(-0.05)), 3, 3, 3)
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T](); wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      var rDef = defaultBodyDef(
        boxShape(vec3(T(0.06), T(0.06), T(0.06))),
        btDynamic,
        pos = vec3(T(0.14), T(0.0), T(0.0)),
        mass = T(1.0),
      )
      rDef.linDamping = T(0); rDef.angDamping = T(0)
      let hR = w.createBody(rDef)
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.adhesionBeta = T(1.5)
      mpCfg.enableRigidSoftContact = false
      mpCfg.enableRigidArtContact = false
      var c = initMultiPhysicsCoupler[T](mpCfg)
      c.registerRigid(w, f, hR)
      var emptyS: seq[SoftBody[T]] = @[]
      var emptyA: seq[Articulation[T]] = @[]
      let p0 = totalLinearMomentum(f, w, [hR], emptyS, emptyA)
      let l0 = totalAngularMomentumOrigin(f, w, [hR])
      for _ in 0 ..< 15:
        c.stepMultiPhysics(f, w, emptyS, emptyA, zeroVec3[T](), T(1.0 / 120.0))
      let p1 = totalLinearMomentum(f, w, [hR], emptyS, emptyA)
      let l1 = totalAngularMomentumOrigin(f, w, [hR])
      let rIdx = w.arena.denseIndex(hR)
      check w.arena.states[rIdx].linVel.x < T(-1e-6) # pulled toward fluid on -x
      check length(p1 - p0) < (if isF64: T(1e-12) else: T(1e-4))
      check length(l1 - l0) < (if isF64: T(1e-12) else: T(1e-4))

    test "HYD-4: Opt-in off switch is bitwise-exact when nu_b = gamma = beta = 0":
      proc runOff(useCurvFlag: bool): uint64 =
        let sp = T(0.05)
        var fCfg = defaultPbfConfig[T](sp)
        fCfg.gravity = zeroVec3[T](); fCfg.substeps = 1; fCfg.iterations = 4
        var f = initPbfFluid[T](fCfg, 27)
        f.addFluidBox(zeroVec3[T](), 3, 3, 3)
        var w = initWorld[T](defaultSolverConfig[T]())
        let hR = w.createBody(defaultBodyDef(
          boxShape(vec3(T(0.05), T(0.05), T(0.05))),
          btDynamic, pos = vec3(T(0.18), T(0.05), T(0.05)), mass = T(1.0),
        ))
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.boundaryViscosity = T(0); mpCfg.surfaceTensionGamma = T(0); mpCfg.adhesionBeta = T(0)
        mpCfg.useSurfaceCurvature = useCurvFlag
        var c = initMultiPhysicsCoupler[T](mpCfg)
        c.registerRigid(w, f, hR)
        var emptyS: seq[SoftBody[T]] = @[]
        var emptyA: seq[Articulation[T]] = @[]
        for _ in 0 ..< 5:
          c.stepMultiPhysics(f, w, emptyS, emptyA, zeroVec3[T](), T(1.0 / 60.0))
        multiPhysicsStateHash(f, w, emptyS, emptyA)
      check runOff(true) == runOff(false)

    test "MPW-1: 4-paradigm zero-G linear momentum conservation":
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T]()
      fCfg.substeps = 2; fCfg.iterations = 4; fCfg.vorticityEps = T(0); fCfg.xsphViscosity = T(0)
      var f = initPbfFluid[T](fCfg, 125)
      f.addFluidBox(vec3(T(-0.12), T(-0.12), T(-0.12)), 5, 5, 5)
      for i in 0 ..< f.vel.len: f.vel[i] = vec3(T(0.8), T(0.1), T(-0.1))
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T](); wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      var rDef = defaultBodyDef(
        boxShape(vec3(T(0.08), T(0.08), T(0.08))),
        btDynamic, pos = vec3(T(0.28), T(0.0), T(0.0)), mass = T(4.096),
      )
      rDef.linVel = vec3(T(-0.5), T(0.05), T(0.0)); rDef.linDamping = T(0); rDef.angDamping = T(0)
      let hR = w.createBody(rDef)
      let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.14), T(0.14), T(0.14)))
      var sb = initTetSoftBody[T](tetMesh, T(800.0), T(1e4), T(0.3))
      sb.origin = vec3(T(0.0), T(0.26), T(0.0))
      for i in 0 ..< sb.vel.len: sb.vel[i] = vec3(T(0.0), T(-0.5), T(0.0))
      var softs = @[sb]
      var arts = @[makeArt2[T](vec3(T(0.0), T(-0.26), T(0.0)), vec3(T(0.0), T(0.4), T(0.0)))]
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.boundaryViscosity = T(1.5)
      mpCfg.surfaceTensionGamma = T(0.0)
      mpCfg.adhesionBeta = T(0.5)
      mpCfg.enableRigidSoftContact = false
      var c = initMultiPhysicsCoupler[T](mpCfg)
      c.registerRigid(w, f, hR)
      c.registerSoft(softs[0], f, sskTriCentroid, insetDistance = T(0.5) * sp)
      c.registerArt(arts[0], f)
      let p0 = totalLinearMomentum(f, w, [hR], softs, arts)
      let pScale = max(T(1), length(p0))
      var maxRel = T(0)
      for _ in 0 ..< 25:
        c.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), T(1.0 / 120.0))
        let p = totalLinearMomentum(f, w, [hR], softs, arts)
        let rel = length(p - p0) / pScale
        if rel > maxRel: maxRel = rel
      check maxRel < (if isF64: T(1e-10) else: T(5e-4))

    test "MPW-2: 4-paradigm gravity tank stability & buoyancy":
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.substeps = 2; fCfg.iterations = 5
      var f = initPbfFluid[T](fCfg, 216)
      f.addFluidBox(vec3(T(0.05), T(0.05), T(0.05)), 6, 6, 6)
      let tank = sampleTankBoundary(zeroVec3[T](), vec3(T(0.45), T(0.50), T(0.45)), sp, layers = 2, openTop = true)
      f.setStaticBoundaries(tank)
      var wCfg = defaultSolverConfig[T]()
      wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      discard w.createBody(defaultBodyDef(
        boxShape(vec3(T(0.5), T(0.05), T(0.5))),
        btStatic, pos = vec3(T(0.22), T(-0.05), T(0.22)), mass = T(0),
      ))
      # Light buoyant box (density 300 kg/m^3 < 1000 kg/m^3)
      let hR = w.createBody(defaultBodyDef(
        boxShape(vec3(T(0.06), T(0.06), T(0.06))),
        btDynamic, pos = vec3(T(0.20), T(0.18), T(0.20)), mass = T(0.52),
      ))
      let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.10), T(0.10), T(0.10)))
      var sb = initTetSoftBody[T](tetMesh, T(800.0), T(1.5e4), T(0.35))
      sb.origin = vec3(T(0.28), T(0.32), T(0.15))
      var softs = @[sb]
      var arts = @[makeArt2[T](vec3(T(0.12), T(0.36), T(0.28)), zeroVec3[T]())]
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.boundaryViscosity = T(0.1)
      var c = initMultiPhysicsCoupler[T](mpCfg)
      c.registerRigid(w, f, hR)
      c.registerSoft(softs[0], f)
      c.registerArt(arts[0], f)
      let y0 = w.arena.sims[w.arena.denseIndex(hR)].pos.y
      for _ in 0 ..< 25:
        c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
      let y1 = w.arena.sims[w.arena.denseIndex(hR)].pos.y
      for p in f.pos:
        check not p.x.isNaN and not p.y.isNaN and not p.z.isNaN
      check y1 > y0

    test "MPW-3: Direct Rigid-Articulation 2-way contact restitution, P conservation & friction passivity":
      let sp = T(0.05)
      var f = initPbfFluid[T](defaultPbfConfig[T](sp), 0)
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T](); wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      var rDef = defaultBodyDef(
        boxShape(vec3(T(0.08), T(0.08), T(0.08))),
        btDynamic, pos = vec3(T(-0.145), T(0.0), T(0.0)), mass = T(2.0),
      )
      rDef.linVel = vec3(T(2.0), T(0.0), T(0.0))
      rDef.friction = T(0.0); rDef.restitution = T(0.75)
      rDef.linDamping = T(0); rDef.angDamping = T(0)
      let hR = w.createBody(rDef)
      var arts = @[makeArt2[T](vec3(T(0.0), T(0.0), T(0.0)), zeroVec3[T]())]
      arts[0].links[0].friction = T(0.0)
      arts[0].links[0].restitution = T(0.75)
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.rigidArtPgsIters = 20
      mpCfg.rigidArtBaumgarte = T(0)
      var c = initMultiPhysicsCoupler[T](mpCfg)
      c.registerRigid(w, f, hR)
      c.registerArt(arts[0], f)
      var emptyS: seq[SoftBody[T]] = @[]
      let p0 = totalLinearMomentum(f, w, [hR], emptyS, arts)
      c.stepMultiPhysics(f, w, emptyS, arts, zeroVec3[T](), T(1.0 / 240.0))
      let p1 = totalLinearMomentum(f, w, [hR], emptyS, arts)
      let rVx = w.arena.states[w.arena.denseIndex(hR)].linVel.x
      let artBaseVx = arts[0].baseVel.lin.x
      let eMeas = (artBaseVx - rVx) / T(2.0)
      check abs(eMeas - T(0.75)) < (if isF64: T(1e-11) else: T(1e-4))
      check length(p1 - p0) < (if isF64: T(1e-12) else: T(1e-4))

      # Oblique friction passivity check (mu = 0.3)
      w.arena.sims[w.arena.denseIndex(hR)].pos = vec3(T(-0.145), T(0.0), T(0.0))
      w.arena.sims[w.arena.denseIndex(hR)].friction = T(0.3)
      w.arena.sims[w.arena.denseIndex(hR)].restitution = T(0.2)
      w.arena.states[w.arena.denseIndex(hR)].linVel = vec3(T(1.5), T(1.2), T(0.0))
      arts[0].basePos = zeroVec3[T]()
      arts[0].baseVel = spatialVec(zeroVec3[T](), zeroVec3[T]())
      arts[0].links[0].friction = T(0.3)
      arts[0].links[0].restitution = T(0.2)
      arts[0].forwardKinematics()
      let pF0 = totalLinearMomentum(f, w, [hR], emptyS, arts)
      c.stepMultiPhysics(f, w, emptyS, arts, zeroVec3[T](), T(1.0 / 240.0))
      let pF1 = totalLinearMomentum(f, w, [hR], emptyS, arts)
      check length(pF1 - pF0) < (if isF64: T(1e-12) else: T(1e-4))
      check abs(w.arena.states[w.arena.denseIndex(hR)].linVel.y) < T(1.2)

    test "MPW-4: Direct Rigid-Soft + Fluid 3-way simultaneous coupling & zero-alloc SoftRigidScratch":
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T](); fCfg.substeps = 1; fCfg.iterations = 4
      var f = initPbfFluid[T](fCfg, 27)
      f.addFluidBox(vec3(T(-0.08), T(-0.05), T(-0.05)), 3, 3, 3)
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T](); wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      var rDef = defaultBodyDef(
        boxShape(vec3(T(0.07), T(0.07), T(0.07))),
        btDynamic, pos = vec3(T(0.14), T(0.0), T(0.0)), mass = T(2.0),
      )
      rDef.linVel = vec3(T(-1.2), T(0.0), T(0.0))
      rDef.linDamping = T(0); rDef.angDamping = T(0)
      let hR = w.createBody(rDef)
      let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.12), T(0.12), T(0.12)))
      var sb = initTetSoftBody[T](tetMesh, T(800.0), T(1.5e4), T(0.35))
      sb.origin = vec3(T(0.02), T(-0.03), T(-0.03))
      var softs = @[sb]
      var emptyA: seq[Articulation[T]] = @[]
      var mpCfg = defaultMultiPhysicsConfig[T]()
      mpCfg.enableRigidSoftContact = true
      var c = initMultiPhysicsCoupler[T](mpCfg)
      c.registerRigid(w, f, hR)
      c.registerSoft(softs[0], f)
      for _ in 0 ..< 3:
        c.stepMultiPhysics(f, w, softs, emptyA, zeroVec3[T](), T(1.0 / 120.0))
      let allocs = measureAllocDelta:
        for _ in 0 ..< 10:
          c.stepMultiPhysics(f, w, softs, emptyA, zeroVec3[T](), T(1.0 / 120.0))
      check w.arena.states[w.arena.denseIndex(hR)].linVel.x > T(-1.2)
      when defined(nimAllocStats):
        check allocs.allocs == 0

    test "MPW-5 & MPW-6: Parallel bitwise determinism (serial == T=1,2,4,8) & 0.00 allocs/step":
      proc build4PScene(): tuple[
        f: PbfFluidSystem[T], w: PhysicsWorld[T],
        softs: seq[SoftBody[T]], arts: seq[Articulation[T]],
        c: MultiPhysicsCoupler[T]
      ] =
        let sp = T(0.05)
        var fCfg = defaultPbfConfig[T](sp)
        fCfg.substeps = 2; fCfg.iterations = 4; fCfg.vorticityEps = T(0.01)
        var f = initPbfFluid[T](fCfg, 64)
        f.addFluidBox(vec3(T(0.02), T(0.02), T(0.02)), 4, 4, 4)
        var wCfg = defaultSolverConfig[T]()
        wCfg.substeps = 1
        var w = initWorld[T](wCfg)
        var rDef = defaultBodyDef(
          boxShape(vec3(T(0.06), T(0.06), T(0.06))),
          btDynamic, pos = vec3(T(0.18), T(0.12), T(0.10)), mass = T(1.5),
        )
        rDef.linVel = vec3(T(-0.5), T(0.0), T(0.0))
        let hR = w.createBody(rDef)
        let tetMesh = boxTetMesh[T](2, 2, 2, vec3(T(0.10), T(0.10), T(0.10)))
        var sb = initTetSoftBody[T](tetMesh, T(800.0), T(1.5e4), T(0.35))
        sb.origin = vec3(T(0.08), T(0.24), T(0.06))
        var softs = @[sb]
        var arts = @[makeArt2[T](vec3(T(0.22), T(0.26), T(0.12)), vec3(T(-0.2), T(-0.3), T(0.0)))]
        var mpCfg = defaultMultiPhysicsConfig[T]()
        mpCfg.boundaryViscosity = T(0.25)
        mpCfg.surfaceTensionGamma = T(0.05)
        mpCfg.adhesionBeta = T(0.05)
        mpCfg.enableRigidSoftContact = true
        mpCfg.enableRigidArtContact = true
        var c = initMultiPhysicsCoupler[T](mpCfg)
        c.registerRigid(w, f, hR)
        c.registerSoft(softs[0], f)
        c.registerArt(arts[0], f)
        (f, w, softs, arts, c)

      let g = vec3(T(0), T(-9.81), T(0))
      let dt = T(1.0 / 120.0)

      var s0 = build4PScene()
      for _ in 0 ..< 2:
        s0.c.stepMultiPhysics(s0.f, s0.w, s0.softs, s0.arts, g, dt)
      let serAllocs = measureAllocDelta:
        for _ in 0 ..< 8:
          s0.c.stepMultiPhysics(s0.f, s0.w, s0.softs, s0.arts, g, dt)
      let refHash = multiPhysicsStateHash(s0.f, s0.w, s0.softs, s0.arts)
      when defined(nimAllocStats):
        check serAllocs.allocs == 0

      for nt in [1, 2, 4, 8]:
        var spScene = build4PScene()
        var pool = initForkJoinPool(nt)
        for _ in 0 ..< 2:
          spScene.c.stepMultiPhysicsParallel(spScene.f, spScene.w, spScene.softs, spScene.arts, g, dt, pool)
        let parAllocs = measureAllocDelta:
          for _ in 0 ..< 8:
            spScene.c.stepMultiPhysicsParallel(spScene.f, spScene.w, spScene.softs, spScene.arts, g, dt, pool)
        let h = multiPhysicsStateHash(spScene.f, spScene.w, spScene.softs, spScene.arts)
        pool.shutdown()
        check h == refHash
        when defined(nimAllocStats):
          if nt == 4:
            check parAllocs.allocs == 0

    test "MPW-7: Static immovability, sleeping wake & dead-handle safety":
      let sp = T(0.05)
      var fCfg = defaultPbfConfig[T](sp)
      fCfg.gravity = zeroVec3[T](); fCfg.substeps = 1; fCfg.iterations = 4
      var f = initPbfFluid[T](fCfg, 27)
      f.addFluidBox(vec3(T(-0.05), T(-0.05), T(-0.05)), 3, 3, 3)
      for i in 0 ..< f.vel.len: f.vel[i] = vec3(T(1.5), T(0.0), T(0.0))
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T](); wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      let hStat = w.createBody(defaultBodyDef(
        boxShape(vec3(T(0.06), T(0.06), T(0.06))),
        btStatic, pos = vec3(T(0.14), T(0.0), T(0.0)), mass = T(0),
      ))
      let hSleep = w.createBody(defaultBodyDef(
        boxShape(vec3(T(0.06), T(0.06), T(0.06))),
        btDynamic, pos = vec3(T(0.12), T(0.08), T(0.0)), mass = T(1.0),
      ))
      let hDead = w.createBody(defaultBodyDef(
        boxShape(vec3(T(0.05), T(0.05), T(0.05))),
        btDynamic, pos = vec3(T(0.50), T(0.0), T(0.0)), mass = T(1.0),
      ))
      let sIdx = w.arena.denseIndex(hSleep)
      w.arena.sims[sIdx].setKind = bsSleeping
      var c = initMultiPhysicsCoupler[T]()
      c.registerRigid(w, f, hStat)
      c.registerRigid(w, f, hSleep)
      c.registerRigid(w, f, hDead)
      discard w.destroyBody(hDead)
      var emptyS: seq[SoftBody[T]] = @[]
      var emptyA: seq[Articulation[T]] = @[]
      for _ in 0 ..< 5:
        c.stepMultiPhysics(f, w, emptyS, emptyA, zeroVec3[T](), T(1.0 / 60.0))
      let statIdx = w.arena.denseIndex(hStat)
      check length(w.arena.states[statIdx].linVel) == T(0)
      check w.arena.sims[w.arena.denseIndex(hSleep)].setKind == bsAwake

    test "MPW-8: Turbulent Morton Z-order fluid locality determinism & zero-alloc":
      proc runTurbulent(mortonEvery: int; nt: int): tuple[h: uint64, allocs: int64] =
        let sp = T(0.05)
        var cfg = defaultPbfConfig[T](sp)
        cfg.substeps = 1; cfg.iterations = 3; cfg.mortonSortInterval = mortonEvery
        var f = initPbfFluid[T](cfg, 512)
        f.addFluidBox(zeroVec3[T](), 8, 8, 8)
        var rng = 0x9E3779B9'u32
        for i in countdown(f.pos.len - 1, 1):
          rng = rng * 1664525'u32 + 1013904223'u32
          let j = int(rng mod uint32(i + 1))
          swap(f.pos[i], f.pos[j])
          swap(f.vel[i], f.vel[j])
        f.reserveFluidScratch(f.pos.len, 0, 32)
        let dt = T(1.0 / 60.0)
        if nt <= 1:
          for _ in 0 ..< 2: f.step(dt)
          let a = measureAllocDelta:
            for _ in 0 ..< 8: f.step(dt)
          (fluidStateHash(f), a.allocs)
        else:
          var pool = initForkJoinPool(nt)
          for _ in 0 ..< 2: f.stepParallel(dt, pool)
          let a = measureAllocDelta:
            for _ in 0 ..< 8: f.stepParallel(dt, pool)
          let h = fluidStateHash(f)
          pool.shutdown()
          (h, a.allocs)

      let r1 = runTurbulent(4, 1)
      let r4 = runTurbulent(4, 4)
      check r1.h == r4.h
      when defined(nimAllocStats):
        check r1.allocs == 0
        check r4.allocs == 0

runSlice16Suite[float32]("float32")
runSlice16Suite[float64]("float64")
