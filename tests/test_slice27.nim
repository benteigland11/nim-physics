## Build Slice 27 Verification Suite (Cycle 107)
## Covers:
##   - DVF-1: Howell C-11, C-14, Concentric Spheres (R1/R2=0.5), 6-Face Cube (Halton4D & RobertsR4, N=1024), Discs
##   - DVF-2: Moving reflective baffle (eps=0.10, split-face sharing bulk DOF) 0% -> 100% occlusion, W12==0, ambAccumErr==0
##   - DVF-3: Coupled dynamic-shutter transient inside live MultiPhysicsCoupler thermal PCG (First-Law, Second-Law, cache hits)
##   - THEXP-1: Free heating & cooling SNH cube volume == theta(T)^3 * V0 (texIsotropicExp & texIsotropicLinear, scalar == SIMD)
##   - THEXP-2: Clamped-cube thermal stress vs nonlinear SNH PK1 & linearized -3*K_SNH*alpha_L*dT
##   - KELV-1: Adiabatic Aluminum stretch cools (dT < 0, within < 1% of Lord Kelvin analytical, First-Law)
##   - GJ-1: Adiabatic entropic rubber (tsmEntropicRubber) stretch heats (dT > 0, U_el == 0), constant-tension heating contracts (dL < 0), First-Law
##   - THEXP-3: High-eta_th = 2.5 Mayer-compensated coupled conduction + radiation inside monolithic thermal PCG
##   - COUP-27: Simultaneous dynamic BVH baffle + active F_th(T) soft cube expansion + Helmholtz monolithic thermal PCG
##   - REG-1 / ALLOC-1 / DET-1: Disabled-path bit-identity, (0,0) steady-state allocs (cached & refresh, ARC/ORC), S==T1==T4==T8

import std/[unittest, math, strformat]
import ../src/nim_physics

const SigmaSB64 = 5.670374419e-8

func softBodyVolume[T: SomeFloat](sb: SoftBody[T]): float64 =
  var vol = 0.0
  for i in 0 ..< sb.tets.len:
    let tet = sb.tets[i]
    let x0 = sb.localPos[tet.v[0]]
    let e1 = sb.localPos[tet.v[1]] - x0
    let e2 = sb.localPos[tet.v[2]] - x0
    let e3 = sb.localPos[tet.v[3]] - x0
    let c = cross(e2, e3)
    vol += float64(dot(e1, c)) / 6.0
  vol

proc makeRigidBox[T: SomeFloat](
  w: var PhysicsWorld[T];
  c: var MultiPhysicsCoupler[T];
  f: PbfFluidSystem[T];
  pos: Vec3[T];
  halfExt: Vec3[T];
  st: SolidThermalState[T];
): int =
  let h = w.createBody(defaultBodyDef(boxShape[T](halfExt), btStatic, pos))
  let idx = c.rigidBinds.len
  c.registerRigid(w, f, h)
  c.setRigidThermal(idx, st)
  idx

proc runSlice27Suite[T: SomeFloat](label: string) =
  const isF32 = T is float32

  suite "Slice 27 — Dynamic BVH View Factors & Thermoelastic SNH Coupling (" & label & ")":

    test "DVF-1: Howell C-11, C-14, Concentric Spheres (R1/R2=0.5), 6-Face Cube (Halton4D & RobertsR4, N=1024), Discs":
      let recipTol = when isF32: 1e-6 else: 1e-13
      let rotId = identityQuat[T]()
      let rotFlipX = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))
      let exactC11 = float64(viewFactorParallelRectangles(T(1), T(1), T(1)))
      let exactC14 = float64(viewFactorPerpRectangles(T(1), T(1), T(1)))

      for sampler in [qskHalton4D, qskRobertsR4]:
        # 1a. Howell C-11 parallel 1x1 plates at separation 1m
        var pC11 = @[
          initQuadPatch[T](T(0.5), T(0.5), T(1.0), Transform[T](translation: vec3(T(0), T(0), T(0)), rotation: rotId)),
          initQuadPatch[T](T(0.5), T(0.5), T(1.0), Transform[T](translation: vec3(T(0), T(0), T(1)), rotation: rotFlipX)),
        ]
        var eC11 = initDynamicRadiativeEnclosure(pC11, closedEnclosure = false, raysPerPatch = 1024, sampler = sampler)
        check eC11.refreshDynamicRadiativeEnclosure()
        let fC11 = eC11.viewFactorMatrix()
        let errC11 = abs(float64(fC11[1]) - exactC11)
        check errC11 < 3e-3
        check fC11[0] == T(0) and fC11[3] == T(0)
        check abs(float64(pC11[0].area * fC11[1] - pC11[1].area * fC11[2])) <= recipTol

        # 1b. Howell C-14 perpendicular 1x1 plates sharing an edge
        # Plate 0: z = 0, x in [0,1], y in [0,1], normal +Z
        # Plate 1: y = 0, x in [0,1], z in [0,1], normal +Y (rotated -pi/2 around X)
        let rotToPosY = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(-PI * 0.5))
        var pC14 = @[
          initQuadPatch[T](T(0.5), T(0.5), T(1.0), Transform[T](translation: vec3(T(0.5), T(0.5), T(0)), rotation: rotId)),
          initQuadPatch[T](T(0.5), T(0.5), T(1.0), Transform[T](translation: vec3(T(0.5), T(0), T(0.5)), rotation: rotToPosY)),
        ]
        var eC14 = initDynamicRadiativeEnclosure(pC14, closedEnclosure = false, raysPerPatch = 1024, sampler = sampler)
        check eC14.refreshDynamicRadiativeEnclosure()
        let fC14 = eC14.viewFactorMatrix()
        let errC14 = abs(float64(fC14[1]) - exactC14)
        check errC14 < 3e-3
        check fC14[0] == T(0) and fC14[3] == T(0)
        check abs(float64(pC14[0].area * fC14[1] - pC14[1].area * fC14[2])) <= recipTol

        # 1c. Concentric spheres (R1 = 1, R2 = 2, inward outer sphere): F12 = 1, F21 = 0.25, F22 = 0.75
        var pSph = @[
          initSpherePatch[T](T(1.0), T(0.7), Transform[T](translation: zeroVec3[T](), rotation: rotId), inwardFacing = false),
          initSpherePatch[T](T(2.0), T(0.3), Transform[T](translation: zeroVec3[T](), rotation: rotId), inwardFacing = true),
        ]
        var eSph = initDynamicRadiativeEnclosure(pSph, closedEnclosure = true, raysPerPatch = 1024, sampler = sampler)
        check eSph.refreshDynamicRadiativeEnclosure()
        let fSph = eSph.viewFactorMatrix()
        check fSph[0] == T(0)
        check abs(float64(fSph[1]) - 1.0) < 3e-3
        check abs(float64(fSph[2]) - 0.25) < 3e-3
        check abs(float64(fSph[3]) - 0.75) < 3e-3
        let recipSph = abs(float64(pSph[0].area * fSph[1] - pSph[1].area * fSph[2]))
        check recipSph <= recipTol * float64(pSph[1].area)

        # 1d. 6-Face closed unit cube: opposite faces == exactC11, adjacent faces == exactC14, diag == 0
        let rNegZ = rotFlipX
        let rPosX = quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(PI * 0.5))
        let rNegX = quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(-PI * 0.5))
        let rPosY = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(-PI * 0.5))
        let rNegY = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI * 0.5))
        var pCube = @[
          initQuadPatch[T](T(0.5), T(0.5), T(0.8), Transform[T](translation: vec3(T(0), T(0), T(-0.5)), rotation: rotId)),  # +Z
          initQuadPatch[T](T(0.5), T(0.5), T(0.8), Transform[T](translation: vec3(T(0), T(0), T(0.5)),  rotation: rNegZ)),  # -Z
          initQuadPatch[T](T(0.5), T(0.5), T(0.8), Transform[T](translation: vec3(T(-0.5), T(0), T(0)), rotation: rPosX)),  # +X
          initQuadPatch[T](T(0.5), T(0.5), T(0.8), Transform[T](translation: vec3(T(0.5), T(0), T(0)),  rotation: rNegX)),  # -X
          initQuadPatch[T](T(0.5), T(0.5), T(0.8), Transform[T](translation: vec3(T(0), T(-0.5), T(0)), rotation: rPosY)),  # +Y
          initQuadPatch[T](T(0.5), T(0.5), T(0.8), Transform[T](translation: vec3(T(0), T(0.5), T(0)),  rotation: rNegY)),  # -Y
        ]
        var eCube = initDynamicRadiativeEnclosure(pCube, closedEnclosure = true, raysPerPatch = 1024, sampler = sampler)
        check eCube.refreshDynamicRadiativeEnclosure()
        let fCube = eCube.viewFactorMatrix()
        var sqErr = 0.0
        var cnt = 0
        for i in 0 ..< 6:
          check fCube[i * 6 + i] == T(0)
          for j in 0 ..< 6:
            if i == j: continue
            let exact = if (i div 2 == j div 2): exactC11 else: exactC14
            let d = float64(fCube[i * 6 + j]) - exact
            sqErr += d * d
            inc cnt
            check abs(float64(pCube[i].area * fCube[i * 6 + j] - pCube[j].area * fCube[j * 6 + i])) <= recipTol
        let rmsCube = sqrt(sqErr / float64(cnt))
        check rmsCube < 3e-3
        if sampler == qskRobertsR4:
          echo &"  [{label}] DVF-1 (RobertsR4): errC11={errC11:.3e}, errC14={errC14:.3e}, rmsCube={rmsCube:.3e}"

      # 1e. Parallel coaxial unit discs (R1=R2=0.5, H=1): exact Howell C-41
      let exactDisc = float64(viewFactorCoaxialDisks(T(0.5), T(0.5), T(1.0)))
      var pDisc = @[
        initDiscPatch[T](T(0.5), T(1.0), Transform[T](translation: vec3(T(0), T(0), T(0)), rotation: rotId)),
        initDiscPatch[T](T(0.5), T(1.0), Transform[T](translation: vec3(T(0), T(0), T(1)), rotation: rotFlipX)),
      ]
      var eDisc = initDynamicRadiativeEnclosure(pDisc, closedEnclosure = false, raysPerPatch = 4096, sampler = qskHalton4D)
      check eDisc.refreshDynamicRadiativeEnclosure()
      let fDisc = eDisc.viewFactorMatrix()
      check abs(float64(fDisc[1]) - exactDisc) < 3e-3
      check fDisc[0] == T(0) and fDisc[3] == T(0)

    test "DVF-2: Moving reflective baffle (eps=0.10, split-face sharing bulk DOF) 0% -> 100% occlusion":
      var w = initWorld[T](defaultSolverConfig[T]())
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      let st0 = SolidThermalState[T](enabled: true, temp: T(900), heatCapacity: T(1000))
      let st1 = SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(500))
      let st2 = SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(1000))
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(-0.5)), vec3(T(0.5), T(0.5), T(0.05)), st0)
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(0)), vec3(T(0.6), T(0.6), T(0.01)), st1)
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(0.5)), vec3(T(0.5), T(0.5), T(0.05)), st2)

      let rotPosZ = identityQuat[T]()
      let rotNegZ = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))
      # 4 patches: Heater (solid 0), Baffle front & back (both solid 1, eps=0.10), Receiver (solid 2)
      var patches = @[
        initQuadPatch[T](T(0.5), T(0.5), T(0.9), Transform[T](translation: vec3(T(0), T(0), T(-0.5)), rotation: rotPosZ), MpKindRigid, 0'i32, 0'i32),
        initQuadPatch[T](T(0.6), T(0.6), T(0.10), Transform[T](translation: vec3(T(2.0), T(0), T(-0.01)), rotation: rotNegZ), MpKindRigid, 1'i32, 0'i32),
        initQuadPatch[T](T(0.6), T(0.6), T(0.10), Transform[T](translation: vec3(T(2.0), T(0), T(0.01)),  rotation: rotPosZ), MpKindRigid, 1'i32, 0'i32),
        initQuadPatch[T](T(0.5), T(0.5), T(0.9), Transform[T](translation: vec3(T(0), T(0), T(0.5)),  rotation: rotNegZ), MpKindRigid, 2'i32, 0'i32),
      ]
      var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = false, raysPerPatch = 1024, sampler = qskRobertsR4)

      let xs = [T(2.0), T(0.8), T(0.4), T(0.0)]
      var prevF = 1e9
      var w12Full = -1.0
      var ambErr = 1.0
      for x in xs:
        enc.patches[1].worldXform.translation.x = x
        enc.patches[2].worldXform.translation.x = x
        check c.applyDynamicRadiativeEnclosure(enc)
        let fMat = enc.viewFactorMatrix()
        let f03 = float64(fMat[0 * 4 + 3])
        check f03 <= prevF + 1e-6
        prevF = f03
        # Check no self-loops and no duplicate edges
        for ei in 0 ..< c.solidRadiativeEdges.len:
          let e = c.solidRadiativeEdges[ei]
          check not (e.kindA == e.kindB and e.ownA == e.ownB and e.subA == e.subB)
          for ej in (ei + 1) ..< c.solidRadiativeEdges.len:
            let e2 = c.solidRadiativeEdges[ej]
            check not (e.kindA == e2.kindA and e.ownA == e2.ownA and e.subA == e2.subA and
                       e.kindB == e2.kindB and e.ownB == e2.ownB and e.subB == e2.subB)
        if x == T(0.0):
          # At 100% occlusion, W_02 must be strictly 0.0 (no radiative edge between solid 0 and solid 2)
          w12Full = float64(enc.wMat[0 * 4 + 3])
          var edge02 = 0.0
          for e in c.solidRadiativeEdges:
            if e.ownA == 0'i32 and e.ownB == 2'i32:
              edge02 += float64(e.wRad)
          check w12Full == 0.0
          check edge02 == 0.0
          let expectedAmb = float64(enc.wAmb[1]) + float64(enc.wAmb[2])
          ambErr = abs(float64(c.rigidThermal[1].radAmbientExchange) - expectedAmb)
          check ambErr <= (when isF32: 1e-6 else: 1e-14)
      echo &"  [{label}] DVF-2: W12_full={w12Full:.3e}, ambAccumErr={ambErr:.3e}"

    test "DVF-3: Coupled dynamic-shutter transient inside live MultiPhysicsCoupler thermal PCG":
      var w = initWorld[T](defaultSolverConfig[T]())
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      c.cfg.radAmbientTemp = T(300)
      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      let c0 = T(1500); let c1 = T(500); let c2 = T(1000)
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(-0.5)), vec3(T(0.5), T(0.5), T(0.05)),
        SolidThermalState[T](enabled: true, temp: T(1000), heatCapacity: c0))
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(0)), vec3(T(0.6), T(0.6), T(0.01)),
        SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: c1))
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(0.5)), vec3(T(0.5), T(0.5), T(0.05)),
        SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: c2))

      let rotPosZ = identityQuat[T]()
      let rotNegZ = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))
      var patches = @[
        initQuadPatch[T](T(0.5), T(0.5), T(0.9), Transform[T](translation: vec3(T(0), T(0), T(-0.5)), rotation: rotPosZ), MpKindRigid, 0'i32, 0'i32),
        initQuadPatch[T](T(0.6), T(0.6), T(0.2), Transform[T](translation: vec3(T(0), T(0), T(-0.01)), rotation: rotNegZ), MpKindRigid, 1'i32, 0'i32),
        initQuadPatch[T](T(0.6), T(0.6), T(0.2), Transform[T](translation: vec3(T(0), T(0), T(0.01)),  rotation: rotPosZ), MpKindRigid, 1'i32, 0'i32),
        initQuadPatch[T](T(0.5), T(0.5), T(0.9), Transform[T](translation: vec3(T(0), T(0), T(0.5)),  rotation: rotNegZ), MpKindRigid, 2'i32, 0'i32),
      ]
      var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = false, raysPerPatch = 512, sampler = qskRobertsR4)
      let dt = T(0.5)
      let eInit = float64(c0) * 1000.0 + float64(c1) * 300.0 + float64(c2) * 300.0
      var qAmbOut = 0.0
      var sGenTotal = 0.0

      # 20 steps: step 0 initial refresh, steps 1..4 static (4 cache hits), steps 5..14 moving (10 refreshes), steps 15..19 static (5 cache hits)
      for step in 0 ..< 20:
        let xBaf =
          if step < 5: T(0.0)
          elif step < 15: T(1.5) * T(step - 4) / T(10.0)
          else: T(1.5)
        enc.patches[1].worldXform.translation.x = xBaf
        enc.patches[2].worldXform.translation.x = xBaf
        discard c.applyDynamicRadiativeEnclosure(enc)
        let tPrev = [float64(c.rigidThermal[0].temp), float64(c.rigidThermal[1].temp), float64(c.rigidThermal[2].temp)]
        discard applyCoupledThermalImplicitPcg(c, f, dt, 0, false, nil)
        let tCur = [float64(c.rigidThermal[0].temp), float64(c.rigidThermal[1].temp), float64(c.rigidThermal[2].temp)]
        var qAmbStep = 0.0
        for s in 0 ..< 3:
          let wa = float64(c.rigidThermal[s].radAmbientExchange)
          qAmbStep += float64(dt) * SigmaSB64 * wa * float64(diffT4Factored(c.rigidThermal[s].temp, T(300)))
        qAmbOut += qAmbStep
        # Entropy generation of solids + ambient reservoir at 300 K
        let dSSolids = float64(c0) * ln(tCur[0] / tPrev[0]) +
                       float64(c1) * ln(tCur[1] / tPrev[1]) +
                       float64(c2) * ln(tCur[2] / tPrev[2])
        let dSStep = dSSolids + qAmbStep / 300.0
        check dSStep >= -1e-6
        sGenTotal += dSStep

      check enc.refreshCount == 11
      check enc.cacheHitCount == 9
      let eEnd = float64(c0) * float64(c.rigidThermal[0].temp) +
                 float64(c1) * float64(c.rigidThermal[1].temp) +
                 float64(c2) * float64(c.rigidThermal[2].temp) + qAmbOut
      let relFirstLaw = abs(eEnd - eInit) / eInit
      check relFirstLaw <= (when isF32: 1e-5 else: 1e-12)
      check sGenTotal > 0.0
      echo &"  [{label}] DVF-3: relFirstLaw={relFirstLaw:.3e}, Sgen={sGenTotal:.4f} J/K, refreshes={enc.refreshCount}, cacheHits={enc.cacheHitCount}"

    test "THEXP-1: Free heating & cooling SNH cube volume == theta(T)^3 * V0 (scalar == Wide-4 SIMD)":
      let mCube = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      let v0 = 1.0
      let expExp = initIsoExpExpansion[T](T(1e-3), T(300))
      let expLin = initIsoLinearExpansion[T](T(1e-3), T(300))
      let volTol = when isF32: 2e-4 else: 1e-5

      for modeIdx in 0 ..< 2:
        let em = if modeIdx == 0: expExp else: expLin
        for temp in [T(400), T(250)]:
          let theta = evalThermalStretch(em, temp)
          let invTh = T(1) / theta
          let expectedV = pow(float64(theta), 3.0) * v0
          var sbScalar = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e5), poissonRatio = T(0.3))
          var sbSimd = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e5), poissonRatio = T(0.3))
          var cfgSc = defaultSoftSolverConfig[T]()
          cfgSc.substeps = 8; cfgSc.contactPasses = 8; cfgSc.velDamping = T(25.0); cfgSc.useSimdSnh = false
          var cfgSi = cfgSc; cfgSi.useSimdSnh = true
          var pool1 = initForkJoinPool(1)
          defer: pool1.shutdown()
          for _ in 0 ..< 120:
            stepSoftBodyParallel(sbScalar, T(0.01), pool1, zeroVec3[T](), [], cfgSc, invThermalStretch = invTh)
            stepSoftBodyParallel(sbSimd, T(0.01), pool1, zeroVec3[T](), [], cfgSi, invThermalStretch = invTh)
          let vSc = softBodyVolume(sbScalar)
          let vSi = softBodyVolume(sbSimd)
          let errSc = abs(vSc - expectedV) / expectedV
          let errSi = abs(vSi - expectedV) / expectedV
          check errSc < volTol
          check errSi < volTol
          check hashSoftBody(sbScalar) == hashSoftBody(sbSimd)
          if modeIdx == 0 and temp == T(400):
            echo &"  [{label}] THEXP-1 (T=400K): V_sc={vSc:.6f}, V_simd={vSi:.6f}, exact={expectedV:.6f}, relErr={errSc:.3e}"

    test "THEXP-2: Clamped-cube thermal stress vs nonlinear SNH PK1 & linearized -3*K_SNH*alpha_L*dT":
      let mCube = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      let sb = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(1e7), poissonRatio = T(0.3))
      let mu0 = float64(sb.snhMu); let lam0 = float64(sb.snhLambda)
      let kSnh = lam0 - mu0 / 3.0
      let alphaL = T(1e-5)
      let dT = T(10.0) # small thermal strain eps_th = 1e-4
      let em = initIsoExpExpansion[T](alphaL, T(300))
      let sum = computeSnhStrainSummary(sb) # clamped at F = I
      let temp = T(300) + dT
      let ev = evalSnhThermoO1(sum, mu0, lam0, float64(temp), 1.0, 0.0, 0.0, em, false)
      # For clamped F = I, F_e = (1/theta)*I => dE_el/dT = -alpha_L * 3 * V_0 * sigma_iso
      # So hydrostatic stress sigma_iso = -dE_el/dT / (3 * alpha_L * V_0)
      let sigmaFromThermo = -ev.dEdT / (3.0 * float64(alphaL) * sum.totalVol)
      # Exact nonlinear SNH PK1 hydrostatic stress at F_e = s*I:
      # P_iso = mu0*(s - s^2) + lam0*(s^3 - 1)*s^2  (with s = 1/theta)
      let s = exp(-float64(alphaL) * float64(dT))
      let sigmaPk1 = s * (mu0 * (s - s * s) + lam0 * (s * s * s - 1.0) * s * s)
      let sigmaLin = -3.0 * kSnh * float64(alphaL) * float64(dT)
      let relPk1 = abs(sigmaFromThermo - sigmaPk1) / abs(sigmaPk1)
      let relLin = abs(sigmaFromThermo - sigmaLin) / abs(sigmaLin)
      check relPk1 < (when isF32: 1e-4 else: 1e-12)
      check relLin < (when isF32: 2e-3 else: 1e-3)
      echo &"  [{label}] THEXP-2: sigma_thermo={sigmaFromThermo:.2f} Pa, sigma_lin={sigmaLin:.2f} Pa, relPk1={relPk1:.3e}, relLin={relLin:.3e}"

    test "KELV-1: Adiabatic Aluminum stretch cools (dT < 0, < 1% of Lord Kelvin analytical, First-Law)":
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      let mCube = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      # Aluminum: E = 70 GPa, nu = 0.33, rho = 2700 kg/m^3, c_p = 900 J/(kg*K), alpha_L = 2.3e-5 / K
      var sb = initTetSoftBody[T](mCube, density = T(2700), youngsModulus = T(7e10), poissonRatio = T(0.33))
      let cV = T(2700.0 * 900.0) # 2.43e6 J/K for 1 m^3
      let t0 = T(300.0)
      let alphaL = T(2.3e-5)
      let em = initIsoExpExpansion[T](alphaL, t0)
      c.registerSoft(sb, f)
      c.setSoftThermal(0, SolidThermalState[T](
        enabled: true, temp: t0, heatCapacity: cV,
        softeningModel: defaultThermalSofteningModel[T](),
        expansionModel: em,
        thermoMode: thmHelmholtzThermoelastic,
        useMayerComp: true,
      ))
      var softs = @[sb]
      c.syncSoftThermoStrainPrev(softs)
      let sum0 = c.softStrainPrev[0]
      let ev0 = evalSnhThermoO1(sum0, float64(softs[0].snhMu), float64(softs[0].snhLambda), float64(t0), 1.0, 0.0, 0.0, em, true)

      # Prescribed isotropic volumetric stretch eps_v = 3e-3 (linear stretch 1 + 1e-3)
      let epsLin = T(1e-3)
      for i in 0 ..< softs[0].localPos.len:
        softs[0].localPos[i] = softs[0].localPos[i] * (T(1) + epsLin)
      c.updateSoftThermoSummaries(softs)
      let sum1 = c.softStrainCurr[0]
      let ev1AtT0 = evalSnhThermoO1(sum1, float64(softs[0].snhMu), float64(softs[0].snhLambda), float64(t0), 1.0, 0.0, 0.0, em, true)
      let dWMech = ev1AtT0.eEl - ev0.eEl

      discard applyCoupledThermalImplicitPcg(c, f, T(0.01), 0, false, nil)
      let tEnd = c.softThermal[0].temp
      let dT = float64(tEnd) - float64(t0)
      # Lord Kelvin analytical cooling: dT = -3 * K_SNH * alpha_L * T0 * V0 * eps_v / C_V
      let kSnh = float64(softs[0].snhLambda) - float64(softs[0].snhMu) / 3.0
      let epsV = pow(1.0 + float64(epsLin), 3.0) - 1.0
      let dTKelvin = -3.0 * kSnh * float64(alphaL) * float64(t0) * sum0.totalVol * epsV / float64(cV)
      let relKelvin = abs(dT - dTKelvin) / abs(dTKelvin)
      check dT < 0.0
      check relKelvin < 0.01

      let evEnd = evalSnhThermoO1(sum1, float64(softs[0].snhMu), float64(softs[0].snhLambda), float64(tEnd), 1.0, 0.0, 0.0, em, true)
      let uInit = float64(cV) * float64(t0) + ev0.uEl + ev0.uComp + dWMech
      let uEnd = float64(cV) * float64(tEnd) + evEnd.uEl + evEnd.uComp
      let relFirstLaw = abs(uEnd - uInit) / abs(uInit)
      check relFirstLaw <= (when isF32: 1e-6 else: 1e-13)
      echo &"  [{label}] KELV-1: dT={dT:.5f} K (Kelvin={dTKelvin:.5f} K, relErr={relKelvin:.3e}), relFirstLaw={relFirstLaw:.3e}"

    test "GJ-1: Adiabatic entropic rubber stretch heats (dT>0, U_el==0), constant-tension heating contracts (dL<0)":
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      let mCube = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      var sb = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e6), poissonRatio = T(0.45))
      let cV = T(1.8e6)
      let t0 = T(300.0)
      let sm = ThermalSofteningModel[T](kind: tsmEntropicRubber, phiMin: T(0.1), phiMax: T(5.0), tRef: t0)
      let em = defaultThermalExpansionModel[T]()
      c.registerSoft(sb, f)
      c.setSoftThermal(0, SolidThermalState[T](
        enabled: true, temp: t0, heatCapacity: cV,
        softeningModel: sm,
        expansionModel: em,
        thermoMode: thmHelmholtzThermoelastic,
        useMayerComp: true,
      ))
      var softs = @[sb]
      c.syncSoftThermoStrainPrev(softs)
      let sum0 = c.softStrainPrev[0]
      let ev0 = evalSnhThermoO1(sum0, float64(softs[0].snhMu), float64(softs[0].snhLambda), float64(t0), 1.0, 1.0 / 300.0, 0.0, em, true)

      # Isochoric uniaxial stretch lambda = 1.5 along Y (x, z scaled by 1/sqrt(1.5))
      let lam = T(1.5)
      let invSq = T(1.0 / sqrt(1.5))
      for i in 0 ..< softs[0].localPos.len:
        let p = softs[0].localPos[i]
        softs[0].localPos[i] = vec3(p.x * invSq, p.y * lam, p.z * invSq)
      c.updateSoftThermoSummaries(softs)
      let sum1 = c.softStrainCurr[0]
      let ev1AtT0 = evalSnhThermoO1(sum1, float64(softs[0].snhMu), float64(softs[0].snhLambda), float64(t0), 1.0, 1.0 / 300.0, 0.0, em, true)
      check abs(ev1AtT0.uEl) <= 1e-9 # Ideal entropic rubber: U_el = E_el - T*dE_el/dT == 0!
      let dWMech = ev1AtT0.eEl - ev0.eEl

      discard applyCoupledThermalImplicitPcg(c, f, T(0.01), 0, false, nil)
      let tEnd = c.softThermal[0].temp
      let dT = float64(tEnd) - float64(t0)
      check dT > 0.0 # Gough-Joule heating on stretch!
      let phiEnd = float64(evalStiffnessScale(sm, tEnd))
      let dPhiEnd = float64(evalStiffnessDeriv(sm, tEnd))
      let evEnd = evalSnhThermoO1(sum1, float64(softs[0].snhMu), float64(softs[0].snhLambda), float64(tEnd), phiEnd, dPhiEnd, 0.0, em, true)
      check abs(evEnd.uEl) / max(abs(evEnd.eEl), 1.0) <= (when isF32: 1e-6 else: 1e-13)
      let uInit = float64(cV) * float64(t0) + ev0.uEl + dWMech
      let uEnd = float64(cV) * float64(tEnd) + evEnd.uEl
      let relFirstLaw = abs(uEnd - uInit) / abs(uInit)
      check relFirstLaw <= (when isF32: 1e-6 else: 1e-13)

      # Part 2: Constant-tension heating contracts stretched entropic rubber (dL < 0)
      var sbCold = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e5), poissonRatio = T(0.35))
      var sbHot = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e5), poissonRatio = T(0.35))
      for i in 0 ..< sbCold.localPos.len:
        if sbCold.localPos[i].y < T(-0.49):
          sbCold.invMass[i] = T(0)
          sbHot.invMass[i] = T(0)
        elif sbCold.localPos[i].y > T(0.49):
          sbCold.extAccel[i] = vec3(T(0), T(150.0), T(0))
          sbHot.extAccel[i] = vec3(T(0), T(150.0), T(0))
      var cfg = defaultSoftSolverConfig[T]()
      cfg.substeps = 8; cfg.contactPasses = 4; cfg.velDamping = T(8.0)
      let invPhiCold = T(1) / evalStiffnessScale(sm, T(300))
      let invPhiHot = T(1) / evalStiffnessScale(sm, T(450))
      for _ in 0 ..< 50:
        stepSoftBody(sbCold, T(0.01), zeroVec3[T](), [], cfg, invStiffScale = invPhiCold)
        stepSoftBody(sbHot, T(0.01), zeroVec3[T](), [], cfg, invStiffScale = invPhiHot)
      var maxYCold = T(-1e9); var maxYHot = T(-1e9)
      for i in 0 ..< sbCold.localPos.len:
        if sbCold.localPos[i].y > maxYCold: maxYCold = sbCold.localPos[i].y
        if sbHot.localPos[i].y > maxYHot: maxYHot = sbHot.localPos[i].y
      let dL = float64(maxYHot - maxYCold)
      check dL < 0.0
      echo &"  [{label}] GJ-1: dT_stretch=+{dT:.5f} K, U_el={evEnd.uEl:.3e}, dL_heat={dL:.5f} m, relFirstLaw={relFirstLaw:.3e}"

    test "THEXP-3: High-eta_th = 2.5 Mayer-compensated coupled conduction + radiation inside monolithic PCG":
      var w = initWorld[T](defaultSolverConfig[T]())
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      c.cfg.radAmbientTemp = T(300)
      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      let mCube = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      var sb = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(1e7), poissonRatio = T(0.35))
      let mu0 = float64(sb.snhMu); let lam0 = float64(sb.snhLambda)
      let kSnh = lam0 - mu0 / 3.0
      # Choose alphaL & C_V such that eta_th = 9 * K_SNH * V0 * alpha_L^2 * T0 / C_V = 2.5
      let alphaL = T(2e-3)
      let t0 = T(300.0)
      let cV = T((9.0 * kSnh * 1.0 * 4e-6 * 300.0) / 2.5)
      let em = initIsoExpExpansion[T](alphaL, t0)
      c.registerSoft(sb, f)
      c.setSoftThermal(0, SolidThermalState[T](
        enabled: true, temp: t0, heatCapacity: cV,
        conductivity: T(50),
        expansionModel: em,
        thermoMode: thmHelmholtzThermoelastic,
        useMayerComp: true,
      ))
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(-1)), vec3(T(0.5), T(0.5), T(0.5)),
        SolidThermalState[T](enabled: true, temp: T(800), heatCapacity: cV, conductivity: T(50)))

      # Add both a radiative edge (W = 0.8 m^2) and a conductive contact edge (G = 200 W/K)
      c.solidRadiativeEdges.add(SolidRadiativeEdge[T](
        kindA: MpKindRigid, ownA: 0'i32, subA: 0'i32,
        kindB: MpKindSoft, ownB: 0'i32, subB: 0'i32,
        wRad: T(0.8), nodeA: -1'i32, nodeB: -1'i32,
      ))
      c.cfg.enableSolidContactConduction = true
      c.cfg.solidContactThermal.kind = tccConstant; c.cfg.solidContactThermal.constantConductance = T(200)
      c.solidThermalEdges.add(SolidThermalEdge[T](
        kindA: MpKindRigid, ownA: 0'i32, subA: 0'i32,
        kindB: MpKindSoft, ownB: 0'i32, subB: 0'i32,
        forceN: T(100),
      ))

      var softs = @[sb]
      c.syncSoftThermoStrainPrev(softs)
      let sum0 = c.softStrainPrev[0]
      let ev0 = evalSnhThermoO1(sum0, mu0, lam0, float64(t0), 1.0, 0.0, 0.0, em, true)
      let eInit = float64(cV) * 800.0 + float64(cV) * 300.0 + ev0.uEl + ev0.uComp

      let iters = applyCoupledThermalImplicitPcg(c, f, T(0.5), 0, false, nil)
      let tRig = float64(c.rigidThermal[0].temp)
      let tSoft = float64(c.softThermal[0].temp)
      let evEnd = evalSnhThermoO1(sum0, mu0, lam0, tSoft, 1.0, 0.0, 0.0, em, true)
      let eEnd = float64(cV) * tRig + float64(cV) * tSoft + evEnd.uEl + evEnd.uComp
      let relFirstLaw = abs(eEnd - eInit) / eInit
      check iters <= 10 * 2 # <= 10 Picard iters (each 2-node PCG takes 1-2 CG iters)
      check tSoft > 300.0 and tRig < 800.0
      check relFirstLaw <= (when isF32: 1e-5 else: 1e-13)
      echo &"  [{label}] THEXP-3 (eta_th=2.5): T_rig={tRig:.2f} K, T_soft={tSoft:.2f} K, pcgIters={iters}, relFirstLaw={relFirstLaw:.3e}"

    test "COUP-27: Simultaneous dynamic BVH baffle + active F_th(T) soft cube expansion + Helmholtz thermal PCG":
      var w = initWorld[T](defaultSolverConfig[T]())
      var c = initMultiPhysicsCoupler[T]()
      c.cfg.enableSolidThermalCoupling = true
      c.cfg.radAmbientTemp = T(300)
      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      let c0 = T(2000); let c1 = T(500); let c2 = T(1000)
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(-0.5)), vec3(T(0.5), T(0.5), T(0.05)),
        SolidThermalState[T](enabled: true, temp: T(900), heatCapacity: c0))
      discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(0)), vec3(T(0.6), T(0.6), T(0.01)),
        SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: c1))

      let mCube = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      var sb = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e6), poissonRatio = T(0.35))
      let mu0 = float64(sb.snhMu); let lam0 = float64(sb.snhLambda)
      let em = initIsoExpExpansion[T](T(5e-4), T(300))
      c.registerSoft(sb, f)
      c.setSoftThermal(0, SolidThermalState[T](
        enabled: true, temp: T(300), heatCapacity: c2,
        expansionModel: em,
        thermoMode: thmHelmholtzThermoelastic,
        useMayerComp: true,
      ))
      var softs = @[sb]
      c.syncSoftThermoStrainPrev(softs)

      let rotPosZ = identityQuat[T]()
      let rotNegZ = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))
      var patches = @[
        initQuadPatch[T](T(0.5), T(0.5), T(0.90), Transform[T](translation: vec3(T(0), T(0), T(-0.5)), rotation: rotPosZ), MpKindRigid, 0'i32, 0'i32),
        initQuadPatch[T](T(0.6), T(0.6), T(0.10), Transform[T](translation: vec3(T(0), T(0), T(-0.01)), rotation: rotNegZ), MpKindRigid, 1'i32, 0'i32),
        initQuadPatch[T](T(0.6), T(0.6), T(0.10), Transform[T](translation: vec3(T(0), T(0), T(0.01)),  rotation: rotPosZ), MpKindRigid, 1'i32, 0'i32),
        initQuadPatch[T](T(0.5), T(0.5), T(0.90), Transform[T](translation: vec3(T(0), T(0), T(0.5)),  rotation: rotNegZ), MpKindSoft,  0'i32, 0'i32),
      ]
      var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = false, raysPerPatch = 512, sampler = qskRobertsR4)
      discard c.applyDynamicRadiativeEnclosure(enc)
      let w02Closed = float64(enc.wMat[0 * 4 + 3])
      check w02Closed == 0.0

      let evInit = evalSnhThermoO1(c.softStrainPrev[0], mu0, lam0, 300.0, 1.0, 0.0, 0.0, em, true)
      let uInit = float64(c0) * 900.0 + float64(c1) * 300.0 + float64(c2) * 300.0 + evInit.uEl + evInit.uComp
      var qAmbOut = 0.0
      var wMechIn = 0.0
      let dt = T(0.25)
      var sbCfg = defaultSoftSolverConfig[T]()
      sbCfg.substeps = 4; sbCfg.contactPasses = 4; sbCfg.velDamping = T(10.0)

      for step in 0 ..< 30:
        let xBaf =
          if step < 5: T(0.0)
          elif step < 15: T(1.5) * T(step - 4) / T(10.0)
          else: T(1.5)
        enc.patches[1].worldXform.translation.x = xBaf
        enc.patches[2].worldXform.translation.x = xBaf
        discard c.applyDynamicRadiativeEnclosure(enc)

        let invTh = T(1) / evalThermalStretch(em, c.softThermal[0].temp)
        stepSoftBody(softs[0], T(0.02), zeroVec3[T](), [], sbCfg, invThermalStretch = invTh)
        let tOld = float64(c.softThermal[0].temp)
        let evPrevOld = evalSnhThermoO1(c.softStrainPrev[0], mu0, lam0, tOld, 1.0, 0.0, 0.0, em, true)
        c.updateSoftThermoSummaries(softs)
        let evCurrOld = evalSnhThermoO1(c.softStrainCurr[0], mu0, lam0, tOld, 1.0, 0.0, 0.0, em, true)
        wMechIn += evCurrOld.eEl - evPrevOld.eEl

        discard applyCoupledThermalImplicitPcg(c, f, dt, 0, false, nil)
        qAmbOut += float64(dt) * SigmaSB64 * (
          float64(c.rigidThermal[0].radAmbientExchange) * float64(diffT4Factored(c.rigidThermal[0].temp, T(300))) +
          float64(c.rigidThermal[1].radAmbientExchange) * float64(diffT4Factored(c.rigidThermal[1].temp, T(300))) +
          float64(c.softThermal[0].radAmbientExchange)  * float64(diffT4Factored(c.softThermal[0].temp, T(300)))
        )

      let w02Open = float64(enc.wMat[0 * 4 + 3])
      let vSoft = softBodyVolume(softs[0])
      let evEnd = evalSnhThermoO1(c.softStrainCurr[0], mu0, lam0, float64(c.softThermal[0].temp), 1.0, 0.0, 0.0, em, true)
      let uEnd = float64(c0) * float64(c.rigidThermal[0].temp) +
                 float64(c1) * float64(c.rigidThermal[1].temp) +
                 float64(c2) * float64(c.softThermal[0].temp) + evEnd.uEl + evEnd.uComp + qAmbOut - wMechIn
      let relFirstLaw = abs(uEnd - uInit) / uInit
      check w02Open > 0.1
      check vSoft > 1.01
      check relFirstLaw <= (when isF32: 1e-5 else: 1e-12)
      echo &"  [{label}] COUP-27: W02_closed={w02Closed:.3e}, W02_open={w02Open:.6f}, V_soft={vSoft:.6f}, T_soft={float64(c.softThermal[0].temp):.2f} K, relFirstLaw={relFirstLaw:.3e}"

    test "REG-1 / ALLOC-1 / DET-1: Disabled-path bit-identity, (0,0) steady-state allocs & S==T1==T4==T8":
      # 1. REG-1: invThermalStretch == T(1) produces 100% bitwise-identical SoftBody hash to default call
      let mCube = boxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
      var sbA = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(5e5), poissonRatio = T(0.35))
      var sbB = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(5e5), poissonRatio = T(0.35))
      for _ in 0 ..< 10:
        stepSoftBody(sbA, T(0.01))
        stepSoftBody(sbB, T(0.01), invThermalStretch = T(1))
      check hashSoftBody(sbA) == hashSoftBody(sbB)

      # 2. DET-1 & ALLOC-1: Run identical dynamic BVH + thermoelastic loop across Serial, T=1, T=4, T=8
      proc runDetTrial(nThreads: int; checkAllocs: bool): uint64 =
        var w = initWorld[T](defaultSolverConfig[T]())
        var c = initMultiPhysicsCoupler[T]()
        c.cfg.enableSolidThermalCoupling = true
        c.cfg.radAmbientTemp = T(300)
        var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
        discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(-0.5)), vec3(T(0.5), T(0.5), T(0.05)),
          SolidThermalState[T](enabled: true, temp: T(900), heatCapacity: T(2000)))
        discard makeRigidBox(w, c, f, vec3(T(0), T(0), T(0)), vec3(T(0.6), T(0.6), T(0.01)),
          SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(500)))
        var sb = initTetSoftBody[T](mCube, density = T(1000), youngsModulus = T(2e6), poissonRatio = T(0.35))
        let em = initIsoExpExpansion[T](T(5e-4), T(300))
        c.registerSoft(sb, f)
        c.setSoftThermal(0, SolidThermalState[T](
          enabled: true, temp: T(300), heatCapacity: T(1000),
          expansionModel: em, thermoMode: thmHelmholtzThermoelastic, useMayerComp: true,
        ))
        var softs = @[sb]
        c.syncSoftThermoStrainPrev(softs)
        let rotPosZ = identityQuat[T]()
        let rotNegZ = quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))
        var patches = @[
          initQuadPatch[T](T(0.5), T(0.5), T(0.90), Transform[T](translation: vec3(T(0), T(0), T(-0.5)), rotation: rotPosZ), MpKindRigid, 0'i32, 0'i32),
          initQuadPatch[T](T(0.6), T(0.6), T(0.10), Transform[T](translation: vec3(T(0), T(0), T(-0.01)), rotation: rotNegZ), MpKindRigid, 1'i32, 0'i32),
          initQuadPatch[T](T(0.6), T(0.6), T(0.10), Transform[T](translation: vec3(T(0), T(0), T(0.01)),  rotation: rotPosZ), MpKindRigid, 1'i32, 0'i32),
          initQuadPatch[T](T(0.5), T(0.5), T(0.90), Transform[T](translation: vec3(T(0), T(0), T(0.5)),  rotation: rotNegZ), MpKindSoft,  0'i32, 0'i32),
        ]
        var enc = initDynamicRadiativeEnclosure(patches, closedEnclosure = false, raysPerPatch = 256, sampler = qskRobertsR4)
        var pool: ForkJoinPool
        var poolPtr: ptr ForkJoinPool = nil
        if nThreads > 0:
          pool = initForkJoinPool(nThreads)
          poolPtr = addr pool
        defer:
          if nThreads > 0:
            pool.shutdown()

        # Warmup 2 steps (one closed, one open so solidRadiativeEdges reaches max capacity = 3)
        discard c.applyDynamicRadiativeEnclosure(enc, poolPtr)
        c.updateSoftThermoSummaries(softs)
        discard applyCoupledThermalImplicitPcg(c, f, T(0.1), 0, false, poolPtr)
        enc.patches[1].worldXform.translation.x = T(0.8)
        enc.patches[2].worldXform.translation.x = T(0.8)
        discard c.applyDynamicRadiativeEnclosure(enc, poolPtr)
        discard applyCoupledThermalImplicitPcg(c, f, T(0.1), 0, false, poolPtr)
        var sbCfg = defaultSoftSolverConfig[T]()
        sbCfg.substeps = 2; sbCfg.contactPasses = 2; sbCfg.velDamping = T(8.0)
        stepSoftBody(softs[0], T(0.01), zeroVec3[T](), [], sbCfg, invThermalStretch = T(1))

        when defined(nimAllocStats):
          let a0 = getAllocStats()
        # 10 steady-state steps: 5 moving refreshes + 5 static cache hits
        for step in 0 ..< 10:
          if step < 5:
            let xB = T(0.8) + T(0.15) * T(step + 1)
            enc.patches[1].worldXform.translation.x = xB
            enc.patches[2].worldXform.translation.x = xB
          discard c.applyDynamicRadiativeEnclosure(enc, poolPtr)
          let invTh = T(1) / evalThermalStretch(em, c.softThermal[0].temp)
          stepSoftBody(softs[0], T(0.01), zeroVec3[T](), [], sbCfg, invThermalStretch = invTh)
          c.updateSoftThermoSummaries(softs)
          discard applyCoupledThermalImplicitPcg(c, f, T(0.1), 0, false, poolPtr)
        when defined(nimAllocStats):
          if checkAllocs:
            let a1 = getAllocStats()
            let allocStr = $(a1 - a0)
            echo &"  [{label}] ALLOC-1: steady-state delta = {allocStr}"
            check allocStr == "(allocCount: 0, deallocCount: 0)"

        var sh = initStateHasher()
        sh.update(c.rigidThermal[0].temp)
        sh.update(c.rigidThermal[1].temp)
        sh.update(c.softThermal[0].temp)
        for p in softs[0].localPos: sh.update(p)
        for v in enc.wMat: sh.update(v)
        sh.finish()

      let hS  = runDetTrial(0, true)
      let hT1 = runDetTrial(1, false)
      let hT4 = runDetTrial(4, false)
      let hT8 = runDetTrial(8, false)
      check hS == hT1
      check hS == hT4
      check hS == hT8
      echo &"  [{label}] DET-1: hash=0x{hS:016x} S==T1==T4==T8={hS == hT1 and hS == hT4 and hS == hT8}"

runSlice27Suite[float64]("f64")
runSlice27Suite[float32]("f32")
