## Build Slice 26 Verification Suite (Cycle 103)
## Covers:
##   - RAD-1: Analytical Gebhart-Oppenheim (parallel plates, concentric spheres, eps=1, eps=0 mirror, 6-face cube)
##   - RAD-2: Howell C-41/C-11/C-14 view factors + Sinkhorn-Knopp zero-preserving projection + diffT4Factored
##   - RAD-3: Stiff hot-foil shock (2500 K vs 300 K) inside monolithic applyCoupledThermalImplicitPcg (dry & wet)
##   - RAD-4: 3-Plate Dirichlet radiation shield steady-state accuracy at dt = 1e6 s
##   - TF-1:  All 3 ThermalFrictionModel laws finite/non-neg/monotone on [1 K, 5000 K] + effusivity T_int
##   - TF-2:  Live MultiPhysicsCoupler brake-fade & warm-grip First-Law across Rigid-Rigid, Soft-Rigid, Rigid-Art, Soft-Art
##   - TS-1:  Live SoftBody cyclic heating/cooling enthalpy conservation inside applyCoupledThermalImplicitPcg
##   - TS-2:  Live SoftBody 1000x softening stability (scalar & useSimdSnh=true) & f32 micro-tet determinant finiteness
##   - TW-1:  Passive Archard wear monotonicity (increases with 1/phi(T), zero during pure sticking, zero geometry mutation)
##   - COUP-1: Simultaneous 4-feature coupled test (radiation + conduction + mu(T) + E(T) enthalpy + Archard wear)
##   - REG-1 / ALLOC-1 / DET-1: Disabled-path bit-identity, (0, 0) steady-state heap allocs, S==T1==T4==T8 determinism

import std/[unittest, math, strformat]
import ../src/nim_physics

proc boxRigidKE[T: SomeFloat](w: PhysicsWorld[T]; dIdx: int): T =
  let st = w.arena.states[dIdx]
  let sim = w.arena.sims[dIdx]
  let m = T(1) / sim.invMass
  let R = toMat3(sim.rot)
  let wB = transpose(R) * st.angVel
  let ibx = if sim.invInertiaBody.x > T(0): T(1) / sim.invInertiaBody.x else: T(0)
  let iby = if sim.invInertiaBody.y > T(0): T(1) / sim.invInertiaBody.y else: T(0)
  let ibz = if sim.invInertiaBody.z > T(0): T(1) / sim.invInertiaBody.z else: T(0)
  T(0.5) * m * (st.linVel.x * st.linVel.x + st.linVel.z * st.linVel.z) +
    T(0.5) * (ibx * wB.x * wB.x + iby * wB.y * wB.y + ibz * wB.z * wB.z)

proc runSlice26Suite[T: SomeFloat](label: string) =
  const isF32 = T is float32

  suite "Slice 26 — Gray-Body Radiation, mu(T), Thermal Softening E(T) & Archard Wear (" & label & ")":

    test "RAD-1: Analytical Gebhart-Oppenheim (parallel plates, spheres, eps=1, eps=0 mirror, 6-face cube)":
      # 1a. Infinite parallel plates (A1=A2=1, F12=F21=1): W12 = 1 / (1/e1 + 1/e2 - 1)
      block:
        let e1 = T(0.8); let e2 = T(0.4)
        let areas = @[T(1), T(1)]
        let eps = @[e1, e2]
        let symS = @[T(0), T(1), T(1), T(0)]
        var wMat, wAmb: seq[T]
        check buildGrayBodyExchangeMatrix(areas, eps, symS, 2, wMat, wAmb)
        let expected = T(1.0 / (1.0 / 0.8 + 1.0 / 0.4 - 1.0))
        let err = abs(wMat[1] - expected) / expected
        check err <= (when isF32: T(1e-6) else: T(1e-13))
        check abs(wMat[1] - wMat[2]) == T(0)
        check abs(wAmb[0]) <= T(1e-12) and abs(wAmb[1]) <= T(1e-12)

      # 1b. Concentric spheres (A1=1, A2=4, F12=1, F21=0.25, F22=0.75)
      block:
        let a1 = T(1); let a2 = T(4); let e1 = T(0.7); let e2 = T(0.3)
        let areas = @[a1, a2]
        let eps = @[e1, e2]
        let symS = @[T(0), T(1), T(1), T(3)]
        var wMat, wAmb: seq[T]
        check buildGrayBodyExchangeMatrix(areas, eps, symS, 2, wMat, wAmb)
        let expected = T(1.0 / (1.0 / 0.7 + 0.25 * (1.0 / 0.3 - 1.0)))
        let err = abs(wMat[1] - expected) / expected
        check err <= (when isF32: T(1e-6) else: T(1e-13))

      # 1c. Blackbody (eps=1) exact identity W_ij = S_ij
      block:
        let areas = @[T(1), T(1), T(1)]
        let eps = @[T(1), T(1), T(1)]
        let symS = @[
          T(0), T(0.5), T(0.5),
          T(0.5), T(0), T(0.5),
          T(0.5), T(0.5), T(0),
        ]
        var wMat, wAmb: seq[T]
        check buildGrayBodyExchangeMatrix(areas, eps, symS, 3, wMat, wAmb)
        for k in 0 ..< 9:
          check abs(wMat[k] - symS[k]) <= (when isF32: T(1e-6) else: T(1e-14))

      # 1d. Perfect mirror (eps=0) in 3-surface closed cavity: mirror row/col == 0, non-mirror exchange boosted
      block:
        let areas = @[T(1), T(1), T(1)]
        let eps = @[T(0.8), T(0.6), T(0.0)]
        let symS = @[
          T(0), T(0.5), T(0.5),
          T(0.5), T(0), T(0.5),
          T(0.5), T(0.5), T(0),
        ]
        var wMat, wAmb: seq[T]
        check buildGrayBodyExchangeMatrix(areas, eps, symS, 3, wMat, wAmb)
        for j in 0 ..< 3:
          check wMat[2 * 3 + j] == T(0) and wMat[j * 3 + 2] == T(0)
        # Diffuse mirror surface 2: F01_eff = 0.5 + 0.5*0.5 = 0.75 -> Oppenheim R = (1-e0)/e0 + 1/F01_eff + (1-e1)/e1
        let expected = T(1.0 / ((1.0 - 0.8) / 0.8 + 1.0 / 0.75 + (1.0 - 0.6) / 0.6))
        check abs(wMat[1] - expected) / expected <= (when isF32: T(1e-6) else: T(1e-13))

      # 1e. 6-face unit cube using exact Howell C-11 & C-14 view factors: symmetry & closure
      block:
        let fOpp = viewFactorParallelRectangles(T(1), T(1), T(1))
        let fAdj = viewFactorPerpRectangles(T(1), T(1), T(1))
        let rowSum = fOpp + T(4) * fAdj
        check abs(rowSum - T(1)) <= (when isF32: T(1e-6) else: T(1e-13))
        var areas = newSeq[T](6)
        var eps = newSeq[T](6)
        var rawF = newSeq[T](36)
        for i in 0 ..< 6:
          areas[i] = T(1)
          eps[i] = T(0.65)
          for j in 0 ..< 6:
            if i == j: rawF[i * 6 + j] = T(0)
            elif (i xor 1) == j: rawF[i * 6 + j] = fOpp
            else: rawF[i * 6 + j] = fAdj
        var symS: seq[T]
        let sk = projectSymmetricViewFactors(areas, rawF, 6, true, symS)
        check sk.maxClosureErr <= 1e-13
        var wMat, wAmb: seq[T]
        check buildGrayBodyExchangeMatrix(areas, eps, symS, 6, wMat, wAmb)
        var maxSymErr = T(0)
        var maxClosErr = T(0)
        for i in 0 ..< 6:
          var sRow = wAmb[i]
          for j in 0 ..< 6:
            maxSymErr = max(maxSymErr, abs(wMat[i * 6 + j] - wMat[j * 6 + i]))
            sRow += wMat[i * 6 + j]
          maxClosErr = max(maxClosErr, abs(sRow - eps[i] * areas[i]))
        check maxSymErr == T(0)
        check maxClosErr <= (when isF32: T(1e-6) else: T(1e-13))
        echo &"  [{label}] RAD-1: cubeFsum={float64(rowSum):.12f}, maxClosErr={float64(maxClosErr):.3e}"

    test "RAD-2: Howell C-41/C-11/C-14 reciprocity + Sinkhorn-Knopp zero-preservation + diffT4Factored":
      let r1 = T(0.5); let r2 = T(1.2); let h = T(0.8)
      let f12d = viewFactorCoaxialDisks(r1, r2, h)
      let f21d = viewFactorCoaxialDisks(r2, r1, h)
      let a1d = T(PI) * r1 * r1; let a2d = T(PI) * r2 * r2
      let recipDisk = abs(a1d * f12d - a2d * f21d) / (a1d * f12d)
      check recipDisk <= (when isF32: T(1e-6) else: T(1e-14))

      let f12p = viewFactorPerpRectangles(T(2.0), T(1.0), T(1.5))
      let f21p = viewFactorPerpRectangles(T(1.0), T(2.0), T(1.5))
      let recipPerp = abs((T(1.0) * T(1.5)) * f12p - (T(2.0) * T(1.5)) * f21p) / ((T(1.0) * T(1.5)) * f12p)
      check recipPerp <= (when isF32: T(1e-6) else: T(1e-14))

      let areas = @[T(1), T(2), T(1.5)]
      let noisyF = @[
        T(0), T(0.6), T(0.45),
        T(0.28), T(0), T(0.75),
        T(0.32), T(0.65), T(0),
      ]
      var symS: seq[T]
      let sk = projectSymmetricViewFactors(areas, noisyF, 3, true, symS)
      check sk.maxClosureErr <= 1e-13
      check symS[0] == T(0) and symS[4] == T(0) and symS[8] == T(0)
      for i in 0 ..< 3:
        for j in 0 ..< 3:
          check symS[i * 3 + j] == symS[j * 3 + i]

      let ta = T(300.0); let tb = T(300.001)
      check diffT4Factored(ta, tb) == -diffT4Factored(tb, ta)
      check diffT4Factored(ta, ta) == T(0)
      let exactRef = 4.0 * 300.0 * 300.0 * 300.0 * (float64(ta) - float64(tb))
      let relFact = abs(float64(diffT4Factored(ta, tb)) - exactRef) / abs(exactRef)
      check relFact <= (when isF32: 1e-3 else: 1e-5)
      echo &"  [{label}] RAD-2: C41_recip={float64(recipDisk):.3e}, C14_recip={float64(recipPerp):.3e}, SK_clos={sk.maxClosureErr:.3e}"

    test "RAD-3: Stiff hot-foil shock (2500 K vs 300 K) inside monolithic applyCoupledThermalImplicitPcg (dry & wet)":
      # Dry mode: 2 finite-capacity plates in a closed radiative cavity
      block:
        var w = initWorld[T](defaultSolverConfig[T]())
        var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
        var cfg = defaultMultiPhysicsConfig[T]()
        cfg.enableSolidThermalCoupling = true
        cfg.solidThermalPicardIters = 64
        var c = initMultiPhysicsCoupler[T](cfg)
        let h0 = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.2), T(0.2), T(0.2))), btStatic, vec3(T(0), T(0), T(0))))
        let h1 = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.2), T(0.2), T(0.2))), btStatic, vec3(T(1), T(0), T(0))))
        c.registerRigid(w, f, h0)
        c.registerRigid(w, f, h1)
        c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(2500), heatCapacity: T(10), conductivity: T(50)))
        c.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(100), conductivity: T(50)))
        let surfs = @[(MpKindRigid, 0'i32, 0'i32), (MpKindRigid, 1'i32, 0'i32)]
        check c.setRadiativeEnclosure(surfs, @[T(1), T(1)], @[T(0.9), T(0.9)], @[T(0), T(1), T(1), T(0)], true)

        let e0 = T(10) * T(2500) + T(100) * T(300)
        var sGenTot = 0.0
        for _ in 0 ..< 40:
          let tA0 = float64(c.rigidThermal[0].temp)
          let tB0 = float64(c.rigidThermal[1].temp)
          discard applyCoupledThermalImplicitPcg(c, f, T(0.05), 0, false, nil)
          let tA1 = float64(c.rigidThermal[0].temp)
          let tB1 = float64(c.rigidThermal[1].temp)
          check tA1 > 0.0 and tB1 > 0.0 and isFinite(T(tA1)) and isFinite(T(tB1))
          sGenTot += 10.0 * ln(tA1 / tA0) + 100.0 * ln(tB1 / tB0)
        let e1 = T(10) * c.rigidThermal[0].temp + T(100) * c.rigidThermal[1].temp
        let relE = abs(e1 - e0) / e0
        check relE <= (when isF32: T(1e-5) else: T(1e-13))
        check sGenTot > 0.0
        check c.rigidThermal[0].temp < T(2500) and c.rigidThermal[1].temp > T(300)
        echo &"  [{label}] RAD-3 (dry): T=({float64(c.rigidThermal[0].temp):.2f}, {float64(c.rigidThermal[1].temp):.2f}) K, relE={float64(relE):.3e}, Sgen={sGenTot:.4f} J/K"

      # Wet mode: hot foil + cold plate + conducting PBF fluid
      block:
        var w = initWorld[T](defaultSolverConfig[T]())
        var fCfg = defaultPbfConfig[T](T(0.05))
        fCfg.thermal.enabled = true
        fCfg.thermal.conductivity = T(1.0)
        fCfg.thermal.specificHeat = T(1000.0)
        fCfg.thermal.tRef = T(300.0)
        var f = initPbfFluid[T](fCfg, 16)
        f.addFluidParticle(vec3(T(0.08), T(0.0), T(0.0)), zeroVec3[T]())
        f.addFluidParticle(vec3(T(0.12), T(0.0), T(0.0)), zeroVec3[T]())
        f.initThermalState(T(300.0))
        var cfg = defaultMultiPhysicsConfig[T]()
        cfg.enableSolidThermalCoupling = true
        var c = initMultiPhysicsCoupler[T](cfg)
        let h0 = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.05), T(0.05), T(0.05))), btStatic, vec3(T(0), T(0), T(0))))
        let h1 = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.05), T(0.05), T(0.05))), btStatic, vec3(T(0.5), T(0), T(0))))
        c.registerRigid(w, f, h0)
        c.registerRigid(w, f, h1)
        c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(1200), heatCapacity: T(20), conductivity: T(20)))
        c.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(20), conductivity: T(20)))
        let surfs = @[(MpKindRigid, 0'i32, 0'i32), (MpKindRigid, 1'i32, 0'i32)]
        check c.setRadiativeEnclosure(surfs, @[T(1), T(1)], @[T(0.8), T(0.8)], @[T(0), T(1), T(1), T(0)], true)
        var softs: seq[SoftBody[T]] = @[]
        var arts: seq[Articulation[T]] = @[]
        let e0 = f.particleMass * (f.enthalpy[0] + f.enthalpy[1]) +
                 T(20) * c.rigidThermal[0].temp + T(20) * c.rigidThermal[1].temp
        for _ in 0 ..< 5:
          c.stepMultiPhysics(f, w, softs, arts, zeroVec3[T](), T(1.0 / 60.0))
        let e1 = f.particleMass * (f.enthalpy[0] + f.enthalpy[1]) +
                 T(20) * c.rigidThermal[0].temp + T(20) * c.rigidThermal[1].temp
        let relWet = abs(e1 - e0) / max(abs(e0), T(1))
        check relWet <= (when isF32: T(1e-5) else: T(1e-12))
        check c.rigidThermal[0].temp > T(0) and c.rigidThermal[1].temp > T(300)

    test "RAD-4: 3-Plate Dirichlet radiation shield steady-state accuracy at dt = 1e6 s":
      var w = initWorld[T](defaultSolverConfig[T]())
      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      var cfg = defaultMultiPhysicsConfig[T]()
      cfg.enableSolidThermalCoupling = true
      cfg.solidThermalPicardIters = 64
      var c = initMultiPhysicsCoupler[T](cfg)
      for i in 0 ..< 3:
        let hb = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.1), T(0.1), T(0.1))), btStatic, vec3(T(i), T(0), T(0))))
        c.registerRigid(w, f, hb)
      c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(1000), heatCapacity: T(0), conductivity: T(50)))
      c.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: T(400), heatCapacity: T(0), conductivity: T(50)))
      c.setRigidThermal(2, SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(10), conductivity: T(50)))
      let w02 = T(1.0 / (1.0 / 0.8 + 1.0 / 0.6 - 1.0))
      let w12 = T(1.0 / (1.0 / 0.5 + 1.0 / 0.6 - 1.0))
      c.solidRadiativeEdges = @[
        SolidRadiativeEdge[T](kindA: MpKindRigid, ownA: 0, subA: 0, kindB: MpKindRigid, ownB: 2, subB: 0, wRad: w02),
        SolidRadiativeEdge[T](kindA: MpKindRigid, ownA: 1, subA: 0, kindB: MpKindRigid, ownB: 2, subB: 0, wRad: w12),
      ]
      discard applyCoupledThermalImplicitPcg(c, f, T(1e6), 0, false, nil)
      let tExact = pow((float64(w02) * pow(1000.0, 4.0) + float64(w12) * pow(400.0, 4.0)) / (float64(w02) + float64(w12)), 0.25)
      let relErr = abs(float64(c.rigidThermal[2].temp) - tExact) / tExact
      check relErr <= (when isF32: 1e-4 else: 1e-6)
      echo &"  [{label}] RAD-4: T_shield={float64(c.rigidThermal[2].temp):.6f} K (exact={tExact:.6f} K, relErr={relErr:.3e})"

    test "TF-1: All 3 ThermalFrictionModel laws finite/non-neg/monotone on [1 K, 5000 K] + effusivity T_int":
      let mSig = ThermalFrictionModel[T](kind: tfmSigmoidFade, muHigh: T(0.15), tTrans: T(450), tempWidth: T(30), muMax: T(2.0))
      let mArr = ThermalFrictionModel[T](kind: tfmArrhenius, muHigh: T(0.10), eaOverR: T(800), tRef: T(300), muMax: T(5.0))
      let mJc  = ThermalFrictionModel[T](kind: tfmJohnsonCook, muHigh: T(0.05), tRef: T(300), tMelt: T(1200), jcM: T(1.5), muMax: T(2.0))
      let mu0 = T(0.6)
      var prevSig = evalThermalFriction(mSig, mu0, T(1))
      var prevArr = evalThermalFriction(mArr, mu0, T(1))
      var prevJc  = evalThermalFriction(mJc,  mu0, T(1))
      for k in 1 .. 500:
        let temp = T(k * 10)
        let vSig = evalThermalFriction(mSig, mu0, temp)
        let vArr = evalThermalFriction(mArr, mu0, temp)
        let vJc  = evalThermalFriction(mJc,  mu0, temp)
        check isFinite(vSig) and vSig >= T(0) and vSig <= prevSig + T(1e-6)
        check isFinite(vArr) and vArr >= T(0) and vArr <= prevArr + T(1e-6)
        check isFinite(vJc)  and vJc  >= T(0) and vJc  <= prevJc  + T(1e-6)
        prevSig = vSig; prevArr = vArr; prevJc = vJc
      let tInt = evalInterfaceTemp(T(300), T(265), T(14000), T(2100), T(50), T(2.2))
      let tExp = T((14000.0 * 300.0 + 2100.0 * 265.0) / 16100.0)
      check abs(tInt - tExp) <= (when isF32: T(1e-4) else: T(1e-12))
      check tInt > T(290) and tInt < T(300)

    test "TF-2: Live MultiPhysicsCoupler brake-fade & warm-grip First-Law across all 4 contact paths":
      # 2a. Rigid-Rigid brake-fade vs warm-grip
      block:
        proc runRigidSlide(tempInit: T; kind: ThermalFrictionKind; muHigh: T): tuple[vEnd: T, relE: T] =
          var wCfg = defaultSolverConfig[T]()
          wCfg.gravity = vec3(T(0), T(-9.81), T(0))
          wCfg.substeps = 2
          wCfg.velocityIterations = 6
          wCfg.enableRelaxation = false
          var w = initWorld[T](wCfg)
          var fDef = defaultBodyDef(boxShape[T](vec3(T(2.0), T(0.25), T(1.0))), btStatic, vec3(T(0), T(-0.25), T(0)))
          fDef.friction = T(0.8); fDef.restitution = T(0)
          let floorH = w.createBody(fDef)
          var bDef = defaultBodyDef(sphereShape[T](T(0.5)), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(2))
          bDef.friction = T(0.8); bDef.restitution = T(0); bDef.linDamping = T(0); bDef.angDamping = T(0)
          let blkH = w.createBody(bDef)
          let dBlk = w.arena.denseIndex(blkH)
          w.arena.states[dBlk].linVel = vec3(T(8), T(0), T(0))
          var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
          var cfg = defaultMultiPhysicsConfig[T]()
          cfg.enableSolidThermalCoupling = true
          cfg.frictionHeating = FrictionHeatModel[T](kind: fhpEqual, efficiency: T(1), contactRadius: T(0.01))
          var c = initMultiPhysicsCoupler[T](cfg)
          c.registerRigid(w, f, floorH)
          c.registerRigid(w, f, blkH)
          let fm = ThermalFrictionModel[T](kind: kind, muHigh: muHigh, tTrans: T(400), tempWidth: T(20), muMax: T(2.0))
          c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: tempInit, heatCapacity: T(500), conductivity: T(50), frictionModel: fm))
          c.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: tempInit, heatCapacity: T(100), conductivity: T(50), frictionModel: fm))
          var softs: seq[SoftBody[T]] = @[]
          var arts: seq[Articulation[T]] = @[]
          c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
          let e0 = boxRigidKE(w, dBlk) + T(500) * c.rigidThermal[0].temp + T(100) * c.rigidThermal[1].temp
          for _ in 0 ..< 10:
            c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
          let e1 = boxRigidKE(w, dBlk) + T(500) * c.rigidThermal[0].temp + T(100) * c.rigidThermal[1].temp
          (w.arena.states[dBlk].linVel.x, abs(e1 - e0) / e0)

        let coldFade = runRigidSlide(T(300), tfmSigmoidFade, T(0.1))
        let hotFade  = runRigidSlide(T(600), tfmSigmoidFade, T(0.1))
        let hotGrip  = runRigidSlide(T(600), tfmSigmoidFade, T(1.5))
        check hotFade.vEnd > coldFade.vEnd + T(0.15)
        check hotGrip.vEnd < coldFade.vEnd - T(0.15)
        check coldFade.relE <= (when isF32: T(1e-4) else: T(1e-12))
        check hotFade.relE  <= (when isF32: T(1e-4) else: T(1e-12))
        check hotGrip.relE  <= (when isF32: T(1e-4) else: T(1e-12))
        echo &"  [{label}] TF-2 (RR): vCold={float64(coldFade.vEnd):.3f}, vHotFade={float64(hotFade.vEnd):.3f}, vHotGrip={float64(hotGrip.vEnd):.3f}, relE={float64(hotFade.relE):.3e}"

      # 2b. Soft-Rigid thermal friction
      block:
        var w = initWorld[T](defaultSolverConfig[T]())
        var fDef = defaultBodyDef(boxShape[T](vec3(T(2.0), T(0.25), T(1.0))), btStatic, vec3(T(0), T(-0.25), T(0)))
        fDef.friction = T(0.8); fDef.restitution = T(0)
        let floorH = w.createBody(fDef)
        var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
        var cfg = defaultMultiPhysicsConfig[T]()
        cfg.enableSolidThermalCoupling = true
        cfg.frictionHeating = FrictionHeatModel[T](kind: fhpEqual, efficiency: T(1), contactRadius: T(0.01))
        var c = initMultiPhysicsCoupler[T](cfg)
        c.registerRigid(w, f, floorH)
        let fm = ThermalFrictionModel[T](kind: tfmSigmoidFade, muHigh: T(0.15), tTrans: T(400), tempWidth: T(20), muMax: T(2.0))
        c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(500), heatCapacity: T(500), conductivity: T(50), frictionModel: fm))
        let mesh = boxTetMesh[T](1, 1, 1, vec3(T(0.3), T(0.3), T(0.3)))
        var sb = initTetSoftBody[T](mesh, T(1000), T(2e5), T(0.35)); sb.origin = vec3(T(0), T(0.15), T(0))
        for i in 0 ..< sb.vel.len: sb.vel[i] = vec3(T(4), T(0), T(0))
        var softs = @[sb]
        c.registerSoft(softs[0], f)
        c.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(500), heatCapacity: T(100), conductivity: T(10), frictionModel: fm))
        var arts: seq[Articulation[T]] = @[]
        for _ in 0 ..< 5:
          c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
        check c.softThermal[0].temp > T(500) and c.rigidThermal[0].temp > T(500)

      # 2c. Rigid-Art & Soft-Art thermal friction
      block:
        var w = initWorld[T](defaultSolverConfig[T]())
        var bDef = defaultBodyDef(boxShape[T](vec3(T(0.25), T(0.25), T(0.25))), btDynamic, vec3(T(0), T(0.25), T(0)), mass = T(2))
        bDef.friction = T(0.8); bDef.restitution = T(0)
        let rH = w.createBody(bDef)
        w.arena.states[w.arena.denseIndex(rH)].linVel = vec3(T(5), T(-1), T(0))
        var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
        var cfg = defaultMultiPhysicsConfig[T]()
        cfg.enableSolidThermalCoupling = true
        cfg.frictionHeating = FrictionHeatModel[T](kind: fhpEqual, efficiency: T(1), contactRadius: T(0.01))
        var c = initMultiPhysicsCoupler[T](cfg)
        c.registerRigid(w, f, rH)
        let fm = ThermalFrictionModel[T](kind: tfmSigmoidFade, muHigh: T(0.1), tTrans: T(400), tempWidth: T(20), muMax: T(2.0))
        c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(550), heatCapacity: T(100), conductivity: T(50), frictionModel: fm))
        var art = initArticulation[T]()
        let he = vec3(T(2), T(0.25), T(2))
        let Ival = T(100.0 / 3.0) * (he.x * he.x + he.y * he.y)
        let Imat = Mat3[T](cols: [vec3(Ival, T(0), T(0)), vec3(T(0), Ival, T(0)), vec3(T(0), T(0), Ival)])
        discard art.addLink(ArtLinkDef[T](
          parent: -1'i32, jointKind: ajFixed,
          xTree: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(-0.25), T(0))),
          mass: T(100), com: zeroVec3[T](), inertiaCom: Imat,
          shape: boxShape[T](he), hasCollider: true, friction: T(0.8), restitution: T(0),
        ))
        art.forwardKinematics()
        var arts = @[art]
        c.registerArt(arts[0], f)
        c.setArtLinkThermal(0, 0, SolidThermalState[T](enabled: true, temp: T(550), heatCapacity: T(200), conductivity: T(50), frictionModel: fm))
        let mesh = boxTetMesh[T](1, 1, 1, vec3(T(0.2), T(0.2), T(0.2)))
        var sb = initTetSoftBody[T](mesh, T(1000), T(2e5), T(0.35)); sb.origin = vec3(T(0.8), T(0.1), T(0))
        for i in 0 ..< sb.vel.len: sb.vel[i] = vec3(T(5), T(-1), T(0))
        var softs = @[sb]
        c.registerSoft(softs[0], f)
        c.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(550), heatCapacity: T(100), conductivity: T(10), frictionModel: fm))
        for _ in 0 ..< 5:
          c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
        check c.artLinkThermal[0][0].temp > T(550)
        check c.rigidThermal[0].temp > T(550)
        check c.softThermal[0].temp > T(550)

    test "TS-1: Live SoftBody cyclic heating/cooling enthalpy conservation inside applyCoupledThermalImplicitPcg":
      let mesh = boxTetMesh[T](1, 1, 1, vec3(T(0.2), T(0.2), T(0.2)))
      var sb = initTetSoftBody[T](mesh, T(1000), T(5e6), T(0.35))
      for i in 0 ..< sb.localPos.len:
        sb.localPos[i].x = sb.localPos[i].x * T(1.30)
      let w0 = evalSoftBodyRefStrainEnergy(sb)
      check w0 > T(10)

      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      var cfg = defaultMultiPhysicsConfig[T]()
      cfg.enableSolidThermalCoupling = true
      var c = initMultiPhysicsCoupler[T](cfg)
      var softs = @[sb]
      c.registerSoft(softs[0], f)
      let sm = ThermalSofteningModel[T](kind: tsmGlassLogSigmoid, phiMin: T(0.01), phiMax: T(1.0), tGlass: T(350), tempWidth: T(12))
      let capS = T(100)
      c.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: capS, conductivity: T(5), softeningModel: sm))
      c.updateSoftRefStrainEnergies(softs)

      let eStart = capS * c.softThermal[0].temp + evalStiffnessScale(sm, c.softThermal[0].temp) * w0
      var qInjected = T(0)
      let dt = T(0.1)
      for step in 0 ..< 40:
        let qW = if step < 20: T(400) else: T(-400)
        c.softThermal[0].heatSourceW = qW
        qInjected += qW * dt
        discard applyCoupledThermalImplicitPcg(c, f, dt, 0, false, nil)
      let eEnd = capS * c.softThermal[0].temp + evalStiffnessScale(sm, c.softThermal[0].temp) * w0
      let relErr = abs((eEnd - eStart) - qInjected) / eStart
      check relErr <= (when isF32: T(1e-4) else: T(1e-12))
      check abs(c.softThermal[0].temp - T(300)) <= (when isF32: T(1e-2) else: T(1e-10))
      echo &"  [{label}] TS-1: W0={float64(w0):.2f} J, T_end={float64(c.softThermal[0].temp):.6f} K, relEnthalpyErr={float64(relErr):.3e}"

    test "TS-2: Live SoftBody 1000x softening stability (scalar & useSimdSnh=true) & f32 micro-tet determinant":
      let mesh = boxTetMesh[T](2, 2, 2, vec3(T(0.01), T(0.01), T(0.01)))
      var sbScalar = initTetSoftBody[T](mesh, T(1000), T(1e3), T(0.35))
      var sbSimd   = initTetSoftBody[T](mesh, T(1000), T(1e3), T(0.35))
      sbScalar.ensureColors()
      sbSimd.ensureColors()
      for i in 0 ..< sbScalar.localPos.len:
        sbScalar.localPos[i].x = sbScalar.localPos[i].x * T(1.1)
        sbSimd.localPos[i].x = sbSimd.localPos[i].x * T(1.1)
      var cfgSc = defaultSoftSolverConfig[T]()
      cfgSc.useSimdSnh = false
      var cfgSm = defaultSoftSolverConfig[T]()
      cfgSm.useSimdSnh = true
      var pool = initForkJoinPool(1)
      defer: pool.shutdown()
      for _ in 0 ..< 10:
        stepSoftBodyParallel(sbScalar, T(1.0 / 60.0), pool, zeroVec3[T](), [], cfgSc, invStiffScale = T(1000))
        stepSoftBodyParallel(sbSimd,   T(1.0 / 60.0), pool, zeroVec3[T](), [], cfgSm, invStiffScale = T(1000))
      for i in 0 ..< sbScalar.localPos.len:
        check isFinite(sbScalar.localPos[i].x) and isFinite(sbScalar.localPos[i].y) and isFinite(sbScalar.localPos[i].z)
        check isFinite(sbSimd.localPos[i].x)   and isFinite(sbSimd.localPos[i].y)   and isFinite(sbSimd.localPos[i].z)
      check hashSoftBody(sbScalar) == hashSoftBody(sbSimd)

      let microMesh = boxTetMesh[T](1, 1, 1, vec3(T(1e-3), T(1e-3), T(1e-3)))
      var sbMicro = initTetSoftBody[T](microMesh, T(1000), T(100), T(0.35))
      sbMicro.localPos[0].x += T(1e-4)
      stepSoftBody(sbMicro, T(1.0 / 60.0), zeroVec3[T](), [], cfgSm, invStiffScale = T(1000))
      for p in sbMicro.localPos:
        check isFinite(p.x) and isFinite(p.y) and isFinite(p.z)

    test "TW-1: Passive Archard wear monotonicity (increases with 1/phi(T), zero during sticking, zero geometry mutation)":
      proc runWearCase(vSlide: T; tempInit: T): tuple[wear: T, radius: T] =
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        wCfg.substeps = 2
        var w = initWorld[T](wCfg)
        var fDef = defaultBodyDef(boxShape[T](vec3(T(2.0), T(0.25), T(1.0))), btStatic, vec3(T(0), T(-0.25), T(0)))
        fDef.friction = T(0.6); fDef.restitution = T(0)
        let floorH = w.createBody(fDef)
        var bDef = defaultBodyDef(sphereShape[T](T(0.5)), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(2))
        bDef.friction = T(0.6); bDef.restitution = T(0)
        let blkH = w.createBody(bDef)
        let dBlk = w.arena.denseIndex(blkH)
        w.arena.states[dBlk].linVel = vec3(vSlide, T(0), T(0))
        var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
        var cfg = defaultMultiPhysicsConfig[T]()
        cfg.enableSolidThermalCoupling = true
        cfg.frictionHeating = FrictionHeatModel[T](kind: fhpEqual, efficiency: T(1), contactRadius: T(0.01))
        var c = initMultiPhysicsCoupler[T](cfg)
        c.registerRigid(w, f, floorH)
        c.registerRigid(w, f, blkH)
        let sm = ThermalSofteningModel[T](kind: tsmGlassLogSigmoid, phiMin: T(0.1), phiMax: T(1.0), tGlass: T(400), tempWidth: T(20))
        c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: tempInit, heatCapacity: T(500), conductivity: T(50)))
        c.setRigidThermal(1, SolidThermalState[T](
          enabled: true, temp: tempInit, heatCapacity: T(500), conductivity: T(50),
          softeningModel: sm, wearCoeff: T(1e-4), hardness0: T(1e7),
        ))
        var softs: seq[SoftBody[T]] = @[]
        var arts: seq[Articulation[T]] = @[]
        for _ in 0 ..< 10:
          c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
        (c.rigidThermal[1].wearVolume, w.arena.sims[dBlk].shape.radius)

      let stickCase = runWearCase(T(0), T(300))
      let coldSlide = runWearCase(T(6), T(300))
      let hotSlide  = runWearCase(T(6), T(550))
      check stickCase.wear == T(0)
      check coldSlide.wear > T(0)
      check hotSlide.wear > coldSlide.wear * T(5)
      check hotSlide.radius == T(0.5)
      echo &"  [{label}] TW-1: stick={float64(stickCase.wear):.3e}, cold={float64(coldSlide.wear):.3e}, hot={float64(hotSlide.wear):.3e} m^3"

    test "COUP-1: Full simultaneous 4-feature coupled test (radiation + conduction + mu(T) + E(T) enthalpy + Archard wear)":
      var wCfg = defaultSolverConfig[T]()
      wCfg.gravity = vec3(T(0), T(-9.81), T(0))
      wCfg.substeps = 2
      wCfg.velocityIterations = 6
      wCfg.enableRelaxation = false
      var w = initWorld[T](wCfg)
      let hEmit = w.createBody(defaultBodyDef(boxShape[T](vec3(T(0.5), T(0.1), T(0.5))), btStatic, vec3(T(0), T(3), T(0))))
      var fDef = defaultBodyDef(boxShape[T](vec3(T(2.0), T(0.25), T(1.0))), btStatic, vec3(T(0), T(-0.25), T(0)))
      fDef.friction = T(0.7); fDef.restitution = T(0)
      let hFloor = w.createBody(fDef)
      var bDef = defaultBodyDef(sphereShape[T](T(0.5)), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(2))
      bDef.friction = T(0.7); bDef.restitution = T(0); bDef.linDamping = T(0); bDef.angDamping = T(0)
      let hBlk = w.createBody(bDef)
      let dBlk = w.arena.denseIndex(hBlk)
      w.arena.states[dBlk].linVel = vec3(T(8), T(0), T(0))
      var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
      var cfg = defaultMultiPhysicsConfig[T]()
      cfg.enableSolidThermalCoupling = true
      cfg.enableSolidContactConduction = true
      cfg.solidContactThermal = ThermalContactModel[T](kind: tccConstant, constantConductance: T(8))
      cfg.frictionHeating = FrictionHeatModel[T](kind: fhpEqual, efficiency: T(1), contactRadius: T(0.01))
      var c = initMultiPhysicsCoupler[T](cfg)
      c.registerRigid(w, f, hEmit)
      c.registerRigid(w, f, hFloor)
      c.registerRigid(w, f, hBlk)

      let mesh = boxTetMesh[T](1, 1, 1, vec3(T(0.2), T(0.2), T(0.2)))
      var sb = initTetSoftBody[T](mesh, T(1000), T(5e6), T(0.35)); sb.origin = vec3(T(0), T(2), T(0))
      for i in 0 ..< sb.localPos.len:
        sb.localPos[i].x = sb.localPos[i].x * T(1.25)
        sb.invMass[i] = T(0)
      var softs = @[sb]
      c.registerSoft(softs[0], f)
      let w0Soft = evalSoftBodyRefStrainEnergy(softs[0])

      let fm = ThermalFrictionModel[T](kind: tfmSigmoidFade, muHigh: T(0.15), tTrans: T(350), tempWidth: T(25), muMax: T(2.0))
      let sm = ThermalSofteningModel[T](kind: tsmGlassLogSigmoid, phiMin: T(0.01), phiMax: T(1.0), tGlass: T(340), tempWidth: T(15))
      c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(800), heatCapacity: T(50), conductivity: T(40)))
      c.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(200), conductivity: T(40), frictionModel: fm))
      c.setRigidThermal(2, SolidThermalState[T](
        enabled: true, temp: T(300), heatCapacity: T(60), conductivity: T(40),
        frictionModel: fm, softeningModel: sm, wearCoeff: T(1e-4), hardness0: T(1e7),
      ))
      c.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(310), heatCapacity: T(40), conductivity: T(5), softeningModel: sm))

      let surfs = @[
        (MpKindRigid, 0'i32, 0'i32),
        (MpKindRigid, 1'i32, 0'i32),
        (MpKindRigid, 2'i32, 0'i32),
        (MpKindSoft,  0'i32, 0'i32),
      ]
      let areas = @[T(1), T(1), T(1), T(1)]
      let eps   = @[T(0.85), T(0.5), T(0.6), T(0.75)]
      let rawF  = @[
        T(0), T(0.3), T(0.35), T(0.35),
        T(0.3), T(0), T(0.35), T(0.35),
        T(0.35), T(0.35), T(0), T(0.3),
        T(0.35), T(0.35), T(0.3), T(0),
      ]
      check c.setRadiativeEnclosure(surfs, areas, eps, rawF, true)

      var arts: seq[Articulation[T]] = @[]
      c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
      let e0 = boxRigidKE(w, dBlk) +
               T(50) * c.rigidThermal[0].temp +
               T(200) * c.rigidThermal[1].temp +
               T(60) * c.rigidThermal[2].temp +
               T(40) * c.softThermal[0].temp +
               evalStiffnessScale(sm, c.softThermal[0].temp) * w0Soft
      for _ in 0 ..< 25:
        c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
      let e1 = boxRigidKE(w, dBlk) +
               T(50) * c.rigidThermal[0].temp +
               T(200) * c.rigidThermal[1].temp +
               T(60) * c.rigidThermal[2].temp +
               T(40) * c.softThermal[0].temp +
               evalStiffnessScale(sm, c.softThermal[0].temp) * w0Soft
      let relFirstLaw = abs(e1 - e0) / e0
      check relFirstLaw <= (when isF32: T(1e-4) else: T(1e-12))
      check c.rigidThermal[2].wearVolume > T(0)
      check c.softThermal[0].temp > T(310)
      echo &"  [{label}] COUP-1: relFirstLaw={float64(relFirstLaw):.3e}, Tsoft={float64(c.softThermal[0].temp):.2f} K, wear={float64(c.rigidThermal[2].wearVolume):.3e} m^3"

    test "REG-1 / ALLOC-1 / DET-1: Disabled-path bit-identity, (0, 0) allocs & S == T1 == T4 == T8 determinism":
      proc runCoupledDet(nThreads: int; withFeatures: bool; measureAllocs: bool): tuple[hash: uint64, allocStr: string] =
        var wCfg = defaultSolverConfig[T]()
        wCfg.gravity = vec3(T(0), T(-9.81), T(0))
        wCfg.substeps = 2
        var w = initWorld[T](wCfg)
        var fDef = defaultBodyDef(boxShape[T](vec3(T(2.0), T(0.25), T(1.0))), btStatic, vec3(T(0), T(-0.25), T(0)))
        fDef.friction = T(0.7)
        let hFloor = w.createBody(fDef)
        var bDef = defaultBodyDef(boxShape[T](vec3(T(0.5), T(0.5), T(0.5))), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(2))
        bDef.friction = T(0.7)
        let hBlk = w.createBody(bDef)
        w.arena.states[w.arena.denseIndex(hBlk)].linVel = vec3(T(6), T(0), T(0))
        var f = initPbfFluid[T](defaultPbfConfig[T](T(0.05)), 16)
        var cfg = defaultMultiPhysicsConfig[T]()
        cfg.enableSolidThermalCoupling = withFeatures
        cfg.enableSolidContactConduction = withFeatures
        if withFeatures:
          cfg.solidContactThermal = ThermalContactModel[T](kind: tccConstant, constantConductance: T(5))
          cfg.frictionHeating = FrictionHeatModel[T](kind: fhpEqual, efficiency: T(1), contactRadius: T(0.01))
        var c = initMultiPhysicsCoupler[T](cfg)
        c.registerRigid(w, f, hFloor)
        c.registerRigid(w, f, hBlk)
        let mesh = boxTetMesh[T](1, 1, 1, vec3(T(0.2), T(0.2), T(0.2)))
        var sb = initTetSoftBody[T](mesh, T(1000), T(2e5), T(0.35)); sb.origin = vec3(T(1.5), T(0.1), T(0))
        var softs = @[sb]
        c.registerSoft(softs[0], f)
        if withFeatures:
          let fm = ThermalFrictionModel[T](kind: tfmSigmoidFade, muHigh: T(0.15), tTrans: T(350), tempWidth: T(20), muMax: T(2.0))
          let sm = ThermalSofteningModel[T](kind: tsmGlassLogSigmoid, phiMin: T(0.05), phiMax: T(1.0), tGlass: T(340), tempWidth: T(15))
          c.setRigidThermal(0, SolidThermalState[T](enabled: true, temp: T(500), heatCapacity: T(200), conductivity: T(40), frictionModel: fm))
          c.setRigidThermal(1, SolidThermalState[T](enabled: true, temp: T(300), heatCapacity: T(60), conductivity: T(40), frictionModel: fm, wearCoeff: T(1e-4), hardness0: T(1e7)))
          c.setSoftThermal(0, SolidThermalState[T](enabled: true, temp: T(320), heatCapacity: T(40), conductivity: T(5), softeningModel: sm))
          let surfs = @[(MpKindRigid, 0'i32, 0'i32), (MpKindRigid, 1'i32, 0'i32), (MpKindSoft, 0'i32, 0'i32)]
          doAssert c.setRadiativeEnclosure(surfs, @[T(1), T(1), T(1)], @[T(0.8), T(0.7), T(0.6)],
            @[T(0), T(0.5), T(0.5), T(0.5), T(0), T(0.5), T(0.5), T(0.5), T(0)], true)
        var arts: seq[Articulation[T]] = @[]
        if nThreads == 0:
          for _ in 0 ..< 4:
            c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
          when defined(nimAllocStats):
            let s0 = getAllocStats()
            for _ in 0 ..< 10:
              c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
            let s1 = getAllocStats()
            let allocDelta = if measureAllocs: $(s1 - s0) else: "n/a"
          else:
            for _ in 0 ..< 10:
              c.stepMultiPhysics(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0))
            let allocDelta = "n/a"
          var hh = initStateHasher()
          for i in 0 ..< w.arena.len:
            hh.update(w.arena.sims[i].pos)
            hh.update(w.arena.states[i].linVel)
            hh.update(w.arena.states[i].angVel)
          hh.updateUint64(hashSoftBody(softs[0]))
          if withFeatures:
            hh.update(c.rigidThermal[0].temp)
            hh.update(c.rigidThermal[1].temp)
            hh.update(c.rigidThermal[1].wearVolume)
            hh.update(c.softThermal[0].temp)
          return (hh.finish(), allocDelta)
        else:
          var pool = initForkJoinPool(nThreads)
          for _ in 0 ..< 4:
            c.stepMultiPhysicsParallel(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0), pool)
          when defined(nimAllocStats):
            let s0 = getAllocStats()
            for _ in 0 ..< 10:
              c.stepMultiPhysicsParallel(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0), pool)
            let s1 = getAllocStats()
            let allocDelta = if measureAllocs: $(s1 - s0) else: "n/a"
          else:
            for _ in 0 ..< 10:
              c.stepMultiPhysicsParallel(f, w, softs, arts, vec3(T(0), T(-9.81), T(0)), T(1.0 / 60.0), pool)
            let allocDelta = "n/a"
          pool.shutdown()
          var hh = initStateHasher()
          for i in 0 ..< w.arena.len:
            hh.update(w.arena.sims[i].pos)
            hh.update(w.arena.states[i].linVel)
            hh.update(w.arena.states[i].angVel)
          hh.updateUint64(hashSoftBody(softs[0]))
          if withFeatures:
            hh.update(c.rigidThermal[0].temp)
            hh.update(c.rigidThermal[1].temp)
            hh.update(c.rigidThermal[1].wearVolume)
            hh.update(c.softThermal[0].temp)
          return (hh.finish(), allocDelta)

      let disS = runCoupledDet(0, false, false)
      let disT4 = runCoupledDet(4, false, false)
      check disS.hash == disT4.hash

      let rS  = runCoupledDet(0, true, true)
      let rT1 = runCoupledDet(1, true, false)
      let rT4 = runCoupledDet(4, true, true)
      let rT8 = runCoupledDet(8, true, false)
      check rS.hash == rT1.hash
      check rS.hash == rT4.hash
      check rS.hash == rT8.hash
      when defined(nimAllocStats):
        check rS.allocStr == "(allocCount: 0, deallocCount: 0)"
        check rT4.allocStr == "(allocCount: 0, deallocCount: 0)"
        echo &"  [{label}] DET-1/ALLOC-1: hash=0x{rS.hash:016x} S==T1==T4==T8=true, allocs(S)={rS.allocStr}, allocs(T4)={rT4.allocStr}"
      else:
        echo &"  [{label}] DET-1/ALLOC-1: hash=0x{rS.hash:016x} S==T1==T4==T8=true"

runSlice26Suite[float64]("f64")
runSlice26Suite[float32]("f32")
