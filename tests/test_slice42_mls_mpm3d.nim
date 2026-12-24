## Build Slice 42 — 10-Gate Verification Suite for 3D MLS-MPM Elastoplasticity & Two-Way Coupling
##
## Runs all 10 gates (S42-1 through S42-10) in both float64 and float32:
##   S42-1:  Exact Signed 3x3 SVD Adversarial Suite (1,000+ cases)
##   S42-2:  Free-Space APIC Linear & Angular Momentum Conservation
##   S42-3:  1-SVD/step Post-G2P Yield-Surface Compliance (Von Mises, Snow, Drucker-Prager)
##   S42-4:  Two-Way Rigid Coupling Conservation (ckConvex + ckCompound) & Sensor/Mask Isolation
##   S42-5:  Adversarial Mass-Ratio Sweep (0.1 .. 100.0)
##   S42-6:  Sleep Wake-on-Impulse & Gravity Elastic Bed Support
##   S42-7:  ckHeightField O(1) Sloped Terrain SDF Coupling
##   S42-8:  Snow Splat vs Elastic Rebound & Von Mises Ductile Flattening
##   S42-9:  3D Drucker-Prager Granular Column Collapse Friction Sweep (20, 30, 40 deg)
##   S42-10: Bit-Exact step() == stepParallel(T1/T4/T8), ARC == ORC, Zero-Alloc (-d:nimAllocStats)

import std/[unittest, math, algorithm, strformat]
import nim_physics

# --- Deterministic PRNG for adversarial SVD suite ---
type SplitMix64 = object
  state: uint64

proc nextU64(rng: var SplitMix64): uint64 =
  rng.state += 0x9e3779b97f4a7c15'u64
  var z = rng.state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

proc nextFloat[T: SomeFloat](rng: var SplitMix64): T =
  let u = float64(rng.nextU64() shr 11) * (1.0 / 9007199254740992.0)
  T(2.0 * u - 1.0)

proc matFrobNorm[T: SomeFloat](m: Mat3[T]): T =
  let c0 = col(m, 0); let c1 = col(m, 1); let c2 = col(m, 2)
  sqrt(lengthSq(c0) + lengthSq(c1) + lengthSq(c2))

proc checkSvdExact[T: SomeFloat](F: Mat3[T]; tol: T) =
  let (U, S, V) = signedSvd3(F)
  let sMat = mat3FromColumns(
    vec3(S.x, T(0), T(0)),
    vec3(T(0), S.y, T(0)),
    vec3(T(0), T(0), S.z),
  )
  let recon = U * sMat * transpose(V)
  let scale = max(T(1), matFrobNorm(F))
  check matFrobNorm(F - recon) <= tol * scale
  check matFrobNorm(transpose(U) * U - identity3[T]()) <= tol
  check matFrobNorm(transpose(V) * V - identity3[T]()) <= tol
  check abs(determinant(U) - T(1)) <= tol
  check abs(determinant(V) - T(1)) <= tol
  check S.x >= S.y - tol * scale
  check S.y >= abs(S.z) - tol * scale

proc totalRigidMomentum[T: SomeFloat](w: PhysicsWorld[T]): tuple[P, L: Vec3[T]] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  for ib in 0 ..< w.arena.len:
    let sim = w.arena.sims[ib]
    if sim.kind != btDynamic: continue
    let m = T(1) / sim.invMass
    let v = w.arena.states[ib].linVel
    let om = w.arena.states[ib].angVel
    let rMat = toMat3(sim.rot)
    let iBody = vec3(
      if sim.invInertiaBody.x > T(0): T(1) / sim.invInertiaBody.x else: T(0),
      if sim.invInertiaBody.y > T(0): T(1) / sim.invInertiaBody.y else: T(0),
      if sim.invInertiaBody.z > T(0): T(1) / sim.invInertiaBody.z else: T(0),
    )
    let c0 = col(rMat, 0); let c1 = col(rMat, 1); let c2 = col(rMat, 2)
    let iW = mat3FromColumns(
      c0 * (iBody.x * c0.x) + c1 * (iBody.y * c1.x) + c2 * (iBody.z * c2.x),
      c0 * (iBody.x * c0.y) + c1 * (iBody.y * c1.y) + c2 * (iBody.z * c2.y),
      c0 * (iBody.x * c0.z) + c1 * (iBody.y * c1.z) + c2 * (iBody.z * c2.z),
    )
    P = P + v * m
    L = L + cross(sim.pos, v * m) + iW * om
  (P, L)

proc runAllGates[T: SomeFloat](label: string) =
  let svdTol = when T is float32: T(2e-5) else: T(1e-12)
  let momTol = when T is float32: T(2e-4) else: T(1e-12)
  let yldTol = when T is float32: T(1e-5) else: T(1e-12)

  suite "Slice 42 (" & label & ") — 3D MLS-MPM Elastoplasticity & Two-Way Coupling":

    test "S42-1: Exact Signed 3x3 SVD Adversarial Suite (1,000+ cases)":
      var count = 0
      # Edge cases: identity, zero, reflections, rank-1, rank-2, extreme scales, near-degenerate
      let edgeCases = [
        identity3[T](),
        zeroMat3[T](),
        mat3FromColumns(vec3(T(-1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1))),
        mat3FromColumns(vec3(T(-1), T(0), T(0)), vec3(T(0), T(-1), T(0)), vec3(T(0), T(0), T(-1))),
        mat3FromColumns(vec3(T(1), T(2), T(3)), vec3(T(2), T(4), T(6)), vec3(T(3), T(6), T(9))),
        mat3FromColumns(vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(1), T(1), T(0))),
        mat3FromColumns(vec3(T(1e-7), T(0), T(0)), vec3(T(0), T(1e-7), T(0)), vec3(T(0), T(0), T(1e-7))),
        mat3FromColumns(vec3(T(1e7), T(0), T(0)), vec3(T(0), T(1e7), T(0)), vec3(T(0), T(0), T(1e7))),
        mat3FromColumns(vec3(T(1), T(0), T(0)), vec3(T(0), T(1) + T(1e-6), T(0)), vec3(T(0), T(0), T(1) - T(1e-6))),
      ]
      for m in edgeCases:
        checkSvdExact(m, svdTol)
        inc count

      var rng = SplitMix64(state: 0x51a42_0001'u64)
      for k in 0 ..< 1050:
        let scaleExp = (k mod 15) - 7  # 1e-7 .. 1e+7
        let sc = pow(T(10), T(scaleExp))
        var m = mat3FromColumns(
          vec3(rng.nextFloat[:T](), rng.nextFloat[:T](), rng.nextFloat[:T]()) * sc,
          vec3(rng.nextFloat[:T](), rng.nextFloat[:T](), rng.nextFloat[:T]()) * sc,
          vec3(rng.nextFloat[:T](), rng.nextFloat[:T](), rng.nextFloat[:T]()) * sc,
        )
        if k mod 17 == 0:
          # Rank-2
          m = mat3FromColumns(col(m, 0), col(m, 1), col(m, 0) * T(0.5) - col(m, 1) * T(0.3))
        elif k mod 23 == 0:
          # Rank-1
          m = mat3FromColumns(col(m, 0), col(m, 0) * T(-2), col(m, 0) * T(0.25))
        checkSvdExact(m, svdTol)
        inc count
      check count >= 1000

    test "S42-2: Free-Space APIC Linear & Angular Momentum Conservation":
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = zeroVec3[T]()
      wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      var mpm = initMlsMpmSystem[T](
        nx = 20'i32, ny = 20'i32, nz = 20'i32, h = T(0.05),
        origin = zeroVec3[T](), gravity = zeroVec3[T](),
        boundaryPad = 0'i32, maxSubsteps = 4'i32,
      )
      let mEl = mpm.addMpmMaterial(mpmElastic[T](T(5e4), T(0.3)))
      discard mpm.addMpmBox(vec3(T(0.25), T(0.42), T(0.45)), vec3(T(0.35), T(0.52), T(0.55)), vec3(T(1.8), T(0), T(0)), T(1000), T(0.025), mEl)
      discard mpm.addMpmBox(vec3(T(0.45), T(0.48), T(0.45)), vec3(T(0.55), T(0.58), T(0.55)), vec3(T(-1.8), T(0), T(0)), T(1000), T(0.025), mEl)
      let si = w.addMlsMpmSystem(mpm)
      let (p0, l0) = w.mpmSystems[si].mpmMomentum()
      for _ in 0 ..< 30:
        w.step(T(1e-3))
      let (p1, l1) = w.mpmSystems[si].mpmMomentum()
      let dP = length(p1 - p0)
      let dL = length(l1 - l0)
      check dP < momTol
      check dL < momTol

    test "S42-3: 1-SVD/step Post-G2P Yield-Surface Invariant":
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = vec3(T(0), T(-9.81), T(0))
      wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      var mpm = initMlsMpmSystem[T](
        nx = 20'i32, ny = 20'i32, nz = 20'i32, h = T(0.05),
        origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)),
        maxSubsteps = 4'i32,
      )
      let mVm = mpm.addMpmMaterial(mpmVonMises[T](T(1e5), T(0.3), T(1500)))
      let mSn = mpm.addMpmMaterial(mpmSnow[T](T(1e5), T(0.2)))
      let mSa = mpm.addMpmMaterial(mpmSand[T](T(1e5), T(0.3), T(30)))
      discard mpm.addMpmBox(vec3(T(0.22), T(0.18), T(0.45)), vec3(T(0.30), T(0.26), T(0.53)), vec3(T(0), T(-4.0), T(0)), T(2000), T(0.025), mVm)
      discard mpm.addMpmBox(vec3(T(0.44), T(0.18), T(0.45)), vec3(T(0.52), T(0.26), T(0.53)), vec3(T(0), T(-4.0), T(0)), T(400), T(0.025), mSn)
      discard mpm.addMpmBox(vec3(T(0.66), T(0.18), T(0.45)), vec3(T(0.74), T(0.26), T(0.53)), vec3(T(0), T(-4.0), T(0)), T(1600), T(0.025), mSa)
      let si = w.addMlsMpmSystem(mpm)
      for _ in 0 ..< 25:
        w.step(T(1e-3))

      var vmEx = T(0); var snowEx = T(0); var sandEx = T(0)
      for p in w.mpmSystems[si].core.particles:
        let mat = w.mpmSystems[si].core.materials[int(p.matIdx)]
        let (_, S, _) = signedSvd3(p.F)
        case mat.kind
        of mmkVonMises:
          let e0 = ln(max(S.x, T(1e-5))); let e1 = ln(max(S.y, T(1e-5))); let e2 = ln(max(S.z, T(1e-5)))
          let meanE = (e0 + e1 + e2) / T(3)
          let dNorm = sqrt((e0 - meanE)*(e0 - meanE) + (e1 - meanE)*(e1 - meanE) + (e2 - meanE)*(e2 - meanE))
          let yb = mat.sigmaY / (sqrt(T(6)) * mat.mu0)
          if dNorm > yb: vmEx = max(vmEx, dNorm - yb)
        of mmkSnow:
          let lo = T(1) - mat.thetaC; let hi = T(1) + mat.thetaS
          for sv in [S.x, S.y, S.z]:
            if sv < lo: snowEx = max(snowEx, lo - sv)
            if sv > hi: snowEx = max(snowEx, sv - hi)
        of mmkSand:
          let e0 = ln(max(S.x, T(1e-5))); let e1 = ln(max(S.y, T(1e-5))); let e2 = ln(max(S.z, T(1e-5)))
          let trE = e0 + e1 + e2
          if trE > T(0):
            sandEx = max(sandEx, trE)
          else:
            let meanE = trE / T(3)
            let dNorm = sqrt((e0 - meanE)*(e0 - meanE) + (e1 - meanE)*(e1 - meanE) + (e2 - meanE)*(e2 - meanE))
            let dg = dNorm + ((T(3)*mat.lam0 + T(2)*mat.mu0)/(T(2)*mat.mu0)) * trE * mat.alphaDP
            if dg > T(0): sandEx = max(sandEx, dg)
        else: discard
      check vmEx <= yldTol
      check snowEx <= yldTol
      check sandEx <= yldTol

    test "S42-4: Two-Way Rigid Coupling Conservation & Sensor/Mask Isolation":
      # Part A: Isotropic sphere off-center impact -> exact |dP| and |dL| conservation
      block:
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = zeroVec3[T]()
        wCfg.substeps = 1
        var w = initWorld[T](wCfg)
        let sphH = w.createSphereBody(T(0.09), vec3(T(0.55), T(0.53), T(0.50)), mass = T(0.25), friction = T(0.4), restitution = T(0.2))
        var mpm = initMlsMpmSystem[T](
          nx = 20'i32, ny = 20'i32, nz = 20'i32, h = T(0.05),
          origin = zeroVec3[T](), gravity = zeroVec3[T](),
          boundaryPad = 0'i32, maxSubsteps = 4'i32,
        )
        let mEl = mpm.addMpmMaterial(mpmElastic[T](T(8e4), T(0.3)))
        discard mpm.addMpmBox(vec3(T(0.34), T(0.44), T(0.46)), vec3(T(0.44), T(0.54), T(0.54)), vec3(T(3.0), T(0), T(0)), T(1000), T(0.025), mEl)
        let si = w.addMlsMpmSystem(mpm)
        let (pR0, lR0) = totalRigidMomentum(w)
        let (pM0, lM0) = w.mpmSystems[si].mpmMomentum()
        for _ in 0 ..< 30:
          w.step(T(1e-3))
        let (pR1, lR1) = totalRigidMomentum(w)
        let (pM1, lM1) = w.mpmSystems[si].mpmMomentum()
        check length((pR1 + pM1) - (pR0 + pM0)) < momTol
        check length((lR1 + lM1) - (lR0 + lM0)) < momTol
        check length(w.bodyLinVel(sphH)) > T(0.1)

      # Part B: Rotated skBox + rotated skCapsule + rotated 2-child ckCompound + isSensor + layer-masked
      block:
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = zeroVec3[T]()
        wCfg.substeps = 1
        var w = initWorld[T](wCfg)
        let qRot = quatFromAxisAngle(normalize(vec3(T(1), T(2), T(1))), T(0.6))
        let boxH = w.createBoxBody(vec3(T(0.06), T(0.06), T(0.06)), vec3(T(0.52), T(0.50), T(0.50)), mass = T(0.2), rot = qRot, friction = T(0.4), restitution = T(0.1))
        let capH = w.createCapsuleBody(T(0.04), T(0.05), vec3(T(0.52), T(0.32), T(0.50)), mass = T(0.2), rot = qRot, friction = T(0.4), restitution = T(0.1))
        var cChildren = @[
          compoundChildInput(boxShape(vec3(T(0.05), T(0.03), T(0.04))), transform(identityQuat[T](), vec3(T(-0.04), T(0), T(0))), T(0.15)),
          compoundChildInput(sphereShape(T(0.045)), transform(identityQuat[T](), vec3(T(0.04), T(0.02), T(0))), T(0.15)),
        ]
        let compBuilt = buildCompoundShape(cChildren)
        let compH = w.createCompoundBody(compBuilt, authoringPos = vec3(T(0.52), T(0.68), T(0.50)), authoringRot = qRot, friction = T(0.4), restitution = T(0.1))
        # Overlapping sensor body (must be ignored by MPM)
        let sensH = w.createBoxBody(vec3(T(0.25), T(0.25), T(0.25)), vec3(T(0.40), T(0.50), T(0.50)), mass = T(0.5), isSensor = true)
        # Overlapping layer-masked body (layer 2, mask = 1 -> must be ignored)
        let maskH = w.createBoxBody(vec3(T(0.25), T(0.25), T(0.25)), vec3(T(0.40), T(0.50), T(0.50)), mass = T(0.5), collisionLayer = 2'u32, collisionMask = 0'u32)

        var mpm = initMlsMpmSystem[T](
          nx = 20'i32, ny = 20'i32, nz = 20'i32, h = T(0.05),
          origin = zeroVec3[T](), gravity = zeroVec3[T](),
          boundaryPad = 0'i32, maxSubsteps = 4'i32, collisionMask = 1'u32,
        )
        let mEl = mpm.addMpmMaterial(mpmElastic[T](T(8e4), T(0.3)))
        discard mpm.addMpmBox(vec3(T(0.34), T(0.46), T(0.46)), vec3(T(0.44), T(0.54), T(0.54)), vec3(T(3.5), T(0), T(0)), T(1000), T(0.025), mEl)
        discard mpm.addMpmBox(vec3(T(0.34), T(0.28), T(0.46)), vec3(T(0.44), T(0.36), T(0.54)), vec3(T(3.5), T(0), T(0)), T(1000), T(0.025), mEl)
        discard mpm.addMpmBox(vec3(T(0.34), T(0.64), T(0.46)), vec3(T(0.44), T(0.72), T(0.54)), vec3(T(3.5), T(0), T(0)), T(1000), T(0.025), mEl)
        let si = w.addMlsMpmSystem(mpm)
        let (pR0, _) = totalRigidMomentum(w)
        let (pM0, _) = w.mpmSystems[si].mpmMomentum()
        for _ in 0 ..< 25:
          w.step(T(1e-3))
        let (pR1, _) = totalRigidMomentum(w)
        let (pM1, _) = w.mpmSystems[si].mpmMomentum()
        check length((pR1 + pM1) - (pR0 + pM0)) < momTol
        check length(w.bodyLinVel(boxH)) > T(0.1)
        check length(w.bodyLinVel(capH)) > T(0.1)
        check length(w.bodyLinVel(compH)) > T(0.1)
        check length(w.bodyLinVel(sensH)) == T(0)
        check length(w.bodyLinVel(maskH)) == T(0)

    test "S42-5: Adversarial Mass-Ratio Sweep (0.1 .. 100.0)":
      let ratios = [T(0.1), T(0.5), T(1.0), T(10.0), T(100.0)]
      var prevSpeed = T(1e9)
      for ratio in ratios:
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = zeroVec3[T]()
        wCfg.substeps = 1
        var w = initWorld[T](wCfg)
        var mpm = initMlsMpmSystem[T](
          nx = 18'i32, ny = 18'i32, nz = 18'i32, h = T(0.05),
          origin = zeroVec3[T](), gravity = zeroVec3[T](),
          boundaryPad = 0'i32, maxSubsteps = 4'i32,
        )
        let mEl = mpm.addMpmMaterial(mpmElastic[T](T(5e4), T(0.3)))
        discard mpm.addMpmBox(vec3(T(0.28), T(0.40), T(0.40)), vec3(T(0.38), T(0.50), T(0.50)), vec3(T(3.0), T(0), T(0)), T(1000), T(0.025), mEl)
        var mMpm = T(0)
        for p in mpm.core.particles: mMpm += p.mass
        let sphH = w.createSphereBody(T(0.08), vec3(T(0.48), T(0.45), T(0.45)), mass = mMpm * ratio, friction = T(0.2), restitution = T(0.1))
        let si = w.addMlsMpmSystem(mpm)
        let (pR0, _) = totalRigidMomentum(w)
        let (pM0, _) = w.mpmSystems[si].mpmMomentum()
        for _ in 0 ..< 25:
          w.step(T(1e-3))
        let (pR1, _) = totalRigidMomentum(w)
        let (pM1, _) = w.mpmSystems[si].mpmMomentum()
        let vMag = length(w.bodyLinVel(sphH))
        check classify(vMag) != fcNan and classify(vMag) != fcInf
        check length((pR1 + pM1) - (pR0 + pM0)) < momTol
        check vMag > T(0)
        check vMag < prevSpeed
        prevSpeed = vMag

    test "S42-6: Sleep Wake-on-Impulse & Gravity Elastic Bed Support":
      # Part A: Sleeping dynamic sphere woken by MPM impact
      block:
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = zeroVec3[T]()
        wCfg.substeps = 1
        wCfg.enableSleeping = true
        var w = initWorld[T](wCfg)
        let sphH = w.createSphereBody(T(0.08), vec3(T(0.50), T(0.45), T(0.45)), mass = T(0.25))
        let idx = int(w.arena.denseIndex(sphH))
        w.arena.setSleeping(idx)
        check w.isBodySleeping(sphH)
        var mpm = initMlsMpmSystem[T](
          nx = 18'i32, ny = 18'i32, nz = 18'i32, h = T(0.05),
          origin = zeroVec3[T](), gravity = zeroVec3[T](),
          boundaryPad = 0'i32, maxSubsteps = 4'i32,
        )
        let mEl = mpm.addMpmMaterial(mpmElastic[T](T(8e4), T(0.3)))
        discard mpm.addMpmBox(vec3(T(0.32), T(0.40), T(0.40)), vec3(T(0.42), T(0.50), T(0.50)), vec3(T(3.5), T(0), T(0)), T(1000), T(0.025), mEl)
        discard w.addMlsMpmSystem(mpm)
        for _ in 0 ..< 25:
          w.step(T(1e-3))
        check not w.isBodySleeping(sphH)
        check w.bodyPos(sphH).x > T(0.51)
        check w.bodyLinVel(sphH).x > T(0.5)

      # Part B: 2 kg dynamic sphere dropped onto elastic MPM bed settles without tunneling
      block:
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        wCfg.substeps = 2
        var w = initWorld[T](wCfg)
        let sphH = w.createSphereBody(T(0.09), vec3(T(0.45), T(0.46), T(0.45)), mass = T(2.0), friction = T(0.4), restitution = T(0.0))
        var mpm = initMlsMpmSystem[T](
          nx = 18'i32, ny = 18'i32, nz = 18'i32, h = T(0.05),
          origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)),
          maxSubsteps = 8'i32, boundaryPad = 2'i32,
        )
        let mBed = mpm.addMpmMaterial(mpmElastic[T](T(2e5), T(0.3)))
        discard mpm.addMpmBox(vec3(T(0.20), T(0.10), T(0.20)), vec3(T(0.70), T(0.32), T(0.70)), zeroVec3[T](), T(1500), T(0.025), mBed)
        discard w.addMlsMpmSystem(mpm)
        for _ in 0 ..< 60:
          w.step(T(1.0 / 120.0))
        let yFinal = w.bodyPos(sphH).y
        check yFinal > T(0.18) and yFinal < T(0.44)

    test "S42-7: ckHeightField O(1) Sloped Terrain SDF Coupling":
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = vec3(T(0), T(-9.81), T(0))
      wCfg.substeps = 1
      var w = initWorld[T](wCfg)
      let nxH = 12'i32; let nzH = 12'i32
      var heights = newSeq[T](int(nxH * nzH))
      for iz in 0 ..< int(nzH):
        for ix in 0 ..< int(nxH):
          heights[iz * int(nxH) + ix] = max(T(0.08), T(0.60) - T(0.55) * (T(ix) * T(0.1)))
      let hf = initHeightField[T](nxH, nzH, T(0.1), T(0.1), heights, zeroVec3[T]())
      let hfBody = w.createHeightFieldBody(hf, friction = T(0.2), restitution = T(0.0))
      let hfIdx = int(w.arena.sims[int(w.arena.denseIndex(hfBody))].staticColliderIdx)

      var mpm = initMlsMpmSystem[T](
        nx = 22'i32, ny = 20'i32, nz = 16'i32, h = T(0.05),
        origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)),
        maxSubsteps = 8'i32,
      )
      let mSa = mpm.addMpmMaterial(mpmSand[T](T(5e4), T(0.3), T(20)))
      discard mpm.addMpmBox(vec3(T(0.18), T(0.48), T(0.34)), vec3(T(0.30), T(0.60), T(0.46)), zeroVec3[T](), T(1600), T(0.025), mSa)
      let si = w.addMlsMpmSystem(mpm)
      var x0 = T(0)
      for p in w.mpmSystems[si].core.particles: x0 += p.pos.x
      x0 /= T(w.mpmSystems[si].core.particles.len)
      for _ in 0 ..< 140:
        w.step(T(2e-3))
      var x1 = T(0)
      var minPhi = T(1e9)
      for p in w.mpmSystems[si].core.particles:
        x1 += p.pos.x
        let r = heightFieldSdfWorld(w.heightFields[hfIdx], zeroVec3[T](), identityQuat[T](), fromMpmVec3(p.pos))
        if r.hit and r.phi < minPhi: minPhi = r.phi
      x1 /= T(w.mpmSystems[si].core.particles.len)
      check x1 > x0 + T(0.05)
      check minPhi >= -T(0.05)

    test "S42-8: Snow Splat vs Elastic Rebound & Von Mises Ductile Flattening":
      # Snow vs Elastic drop
      proc runDrop(mat: MpmMaterial[T]; density: T): tuple[minJp, yMean, spreadX: T] =
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        wCfg.substeps = 1
        var w = initWorld[T](wCfg)
        var mpm = initMlsMpmSystem[T](
          nx = 20'i32, ny = 20'i32, nz = 20'i32, h = T(0.05),
          origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)),
          wallFriction = T(0.6), wallRestitution = T(0), maxSubsteps = 8'i32,
        )
        let mi = mpm.addMpmMaterial(mat)
        discard mpm.addMpmSphere(vec3(T(0.50), T(0.32), T(0.50)), T(0.08), vec3(T(0), T(-5.5), T(0)), density, T(0.025), mi)
        let si = w.addMlsMpmSystem(mpm)
        for _ in 0 ..< 60:
          w.step(T(1e-3))
        var minJp = T(1e9); var ym = T(0); var minX = T(1e9); var maxX = T(-1e9)
        for p in w.mpmSystems[si].core.particles:
          if p.Jp < minJp: minJp = p.Jp
          ym += p.pos.y
          if p.pos.x < minX: minX = p.pos.x
          if p.pos.x > maxX: maxX = p.pos.x
        (minJp, ym / T(w.mpmSystems[si].core.particles.len), maxX - minX)

      let sn = runDrop(mpmSnow[T](T(1.4e5), T(0.2)), T(400))
      let el = runDrop(mpmElastic[T](T(1.4e5), T(0.2)), T(400))
      check sn.minJp < T(0.7)
      check el.yMean > sn.yMean

      # Von Mises ductile flattening (> 35% height reduction) & volume preservation (|meanDetF - 1| < 0.05)
      block:
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        wCfg.substeps = 1
        var w = initWorld[T](wCfg)
        var mpm = initMlsMpmSystem[T](
          nx = 20'i32, ny = 20'i32, nz = 20'i32, h = T(0.05),
          origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)),
          wallFriction = T(0.2), wallRestitution = T(0), maxSubsteps = 8'i32,
        )
        let mVm = mpm.addMpmMaterial(mpmVonMises[T](T(2e5), T(0.35), T(1200)))
        discard mpm.addMpmBox(vec3(T(0.42), T(0.18), T(0.42)), vec3(T(0.58), T(0.38), T(0.58)), vec3(T(0), T(-5.0), T(0)), T(2500), T(0.025), mVm)
        let si = w.addMlsMpmSystem(mpm)
        var yMin0 = T(1e9); var yMax0 = T(-1e9)
        for p in w.mpmSystems[si].core.particles:
          if p.pos.y < yMin0: yMin0 = p.pos.y
          if p.pos.y > yMax0: yMax0 = p.pos.y
        let h0 = yMax0 - yMin0
        for _ in 0 ..< 70:
          w.step(T(1e-3))
        var yMin1 = T(1e9); var yMax1 = T(-1e9); var sumDet = T(0)
        for p in w.mpmSystems[si].core.particles:
          if p.pos.y < yMin1: yMin1 = p.pos.y
          if p.pos.y > yMax1: yMax1 = p.pos.y
          sumDet += determinant(fromMpmMat3(p.F))
        let h1 = yMax1 - yMin1
        let meanDet = sumDet / T(w.mpmSystems[si].core.particles.len)
        check (h0 - h1) / h0 > T(0.35)
        check abs(meanDet - T(1)) < T(0.05)

    test "S42-9: 3D Drucker-Prager Granular Column Collapse Sweep (20, 30, 40 deg)":
      proc runCollapse(phiDeg: T): tuple[normRunout, h95, thetaEffDeg: T] =
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        wCfg.substeps = 1
        var w = initWorld[T](wCfg)
        var mpm = initMlsMpmSystem[T](
          nx = 24'i32, ny = 18'i32, nz = 24'i32, h = T(0.05),
          origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)),
          wallFriction = T(0.8), wallRestitution = T(0), maxSubsteps = 8'i32,
        )
        let mSa = mpm.addMpmMaterial(mpmSand[T](T(5e4), T(0.3), phiDeg))
        let r0 = T(0.10)
        let cx = T(0.60); let cz = T(0.60); let yBase = T(0.10)
        discard mpm.addMpmCylinder(vec3(cx, yBase, cz), r0, T(0.28), zeroVec3[T](), T(1600), T(0.025), mSa)
        let si = w.addMlsMpmSystem(mpm)
        for _ in 0 ..< 120:
          w.step(T(2e-3))
        var radii = newSeqOfCap[T](w.mpmSystems[si].core.particles.len)
        var heights = newSeqOfCap[T](w.mpmSystems[si].core.particles.len)
        for p in w.mpmSystems[si].core.particles:
          let dx = p.pos.x - cx; let dz = p.pos.z - cz
          radii.add(sqrt(dx * dx + dz * dz))
          heights.add(max(T(0), p.pos.y - yBase))
        radii.sort()
        heights.sort()
        let idx95 = min(radii.len - 1, int(T(radii.len) * T(0.95)))
        let r95 = radii[idx95]
        let h95 = heights[idx95]
        let normRunout = (r95 - r0) / r0
        let thetaEff = arctan2(h95, max(r95, T(1e-6))) * T(180) / T(PI)
        (normRunout, h95, thetaEff)

      let c20 = runCollapse(T(20))
      let c30 = runCollapse(T(30))
      let c40 = runCollapse(T(40))
      echo &"  [S42-9 {label}] phi=20: runout={c20.normRunout:.3f} H95={c20.h95:.4f} th={c20.thetaEffDeg:.1f} | phi=30: runout={c30.normRunout:.3f} H95={c30.h95:.4f} th={c30.thetaEffDeg:.1f} | phi=40: runout={c40.normRunout:.3f} H95={c40.h95:.4f} th={c40.thetaEffDeg:.1f}"
      check c20.normRunout > c30.normRunout and c30.normRunout > c40.normRunout
      check c20.h95 < c30.h95 and c30.h95 < c40.h95
      check c20.thetaEffDeg < c30.thetaEffDeg and c30.thetaEffDeg < c40.thetaEffDeg

    test "S42-10: Bit-Exact step() == stepParallel(T1/T4/T8) & Zero Steady-State Allocs":
      proc runParity(usePar: bool; nThreads: int; measureAllocs: bool): uint64 =
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        wCfg.substeps = 2
        wCfg.solveOrder = soColoredSimd
        var w = initWorld[T](wCfg)
        discard w.createStaticBox(vec3(T(5), T(0.1), T(5)), vec3(T(0.5), T(0.0), T(0.5)))
        # Multi-island scene (2 separate rigid islands + coupled MPM)
        discard w.createBoxBody(vec3(T(0.06), T(0.06), T(0.06)), vec3(T(0.35), T(0.30), T(0.50)), mass = T(0.5))
        discard w.createBoxBody(vec3(T(0.06), T(0.06), T(0.06)), vec3(T(0.65), T(0.30), T(0.50)), mass = T(0.5))
        discard w.createSphereBody(T(0.06), vec3(T(2.50), T(0.30), T(0.50)), mass = T(0.5))
        discard w.createSphereBody(T(0.06), vec3(T(-1.50), T(0.30), T(0.50)), mass = T(0.5))

        var mpm = initMlsMpmSystem[T](
          nx = 20'i32, ny = 20'i32, nz = 20'i32, h = T(0.05),
          origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)),
          maxSubsteps = 4'i32,
        )
        let mEl = mpm.addMpmMaterial(mpmElastic[T](T(8e4), T(0.3)))
        let mSn = mpm.addMpmMaterial(mpmSnow[T](T(8e4), T(0.2)))
        discard mpm.addMpmBox(vec3(T(0.30), T(0.15), T(0.45)), vec3(T(0.40), T(0.23), T(0.55)), zeroVec3[T](), T(1000), T(0.025), mEl)
        discard mpm.addMpmBox(vec3(T(0.60), T(0.15), T(0.45)), vec3(T(0.70), T(0.23), T(0.55)), zeroVec3[T](), T(500), T(0.025), mSn)
        discard w.addMlsMpmSystem(mpm)

        var pool: ForkJoinPool
        if usePar:
          pool = initForkJoinPool(nThreads)
        defer:
          if usePar: pool.shutdown()

        let dt = T(1e-3)
        # Warmup 5 steps
        for _ in 0 ..< 5:
          if usePar: w.stepParallel(dt, pool)
          else: w.step(dt)

        when defined(nimAllocStats):
          let a0 = getAllocStats()
        for _ in 0 ..< 40:
          if usePar: w.stepParallel(dt, pool)
          else: w.step(dt)
        when defined(nimAllocStats):
          if measureAllocs:
            let diff = $(getAllocStats() - a0)
            echo &"  [S42-10 {label}] steady-state 40 steps allocs: {diff}"
            check diff == "(allocCount: 0, deallocCount: 0)"

        w.worldStateHash()

      let hSer = runParity(false, 1, true)
      let hT1  = runParity(true,  1, false)
      let hT4  = runParity(true,  4, false)
      let hT8  = runParity(true,  8, false)
      echo &"  [S42-10 {label}] hash={hSer:#x}"
      check hSer == hT1
      check hSer == hT4
      check hSer == hT8

runAllGates[float64]("float64")
runAllGates[float32]("float32")
