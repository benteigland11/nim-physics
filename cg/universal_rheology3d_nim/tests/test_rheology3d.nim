import std/[unittest, math]
import ../src/rheology3d_lib

proc runRheologyTests[T: SomeFloat](label: string) =
  let eps = when T is float32: T(1e-4) else: T(1e-11)

  suite "universal-rheology3d-nim (" & label & ")":
    test "Papanastasiou factor continuity and limits":
      let m = T(100.0)
      check abs(papFactor(m, T(0)) - m) < eps
      check abs(papFactor(m, T(1e-7)) - m) < T(1e-2)
      let fLo = papFactor(m, T(0.999e-6))
      let fHi = papFactor(m, T(1.001e-6))
      check abs(fLo - fHi) < m * (when T is float32: T(1e-3) else: T(1e-6))
      check abs(papFactor(m, T(1.0)) - T(1.0)) < eps
      check papFactor(T(0), T(1.0)) == T(0)

    test "Constitutive viscosity models":
      let noneDef = defaultRheology[T]()
      check evalEffectiveViscosity(noneDef, T(5.0), T(100.0), T(1000.0), T(0.05)) == T(0)

      var newt = defaultRheology[T]()
      newt.kind = rkNewtonian; newt.viscosity = T(12.5)
      check abs(evalEffectiveViscosity(newt, T(3.0), T(0), T(1000.0), T(0.05)) - T(12.5)) < eps

      var thin = defaultRheology[T]()
      thin.kind = rkPowerLaw; thin.consistencyK = T(10.0); thin.flowIndexN = T(0.5)
      var thick = thin; thick.flowIndexN = T(1.5)
      let muThin = evalEffectiveViscosity(thin, T(4.0), T(0), T(1000.0), T(0.05))
      let muThick = evalEffectiveViscosity(thick, T(4.0), T(0), T(1000.0), T(0.05))
      check muThin < muThick

      var bing = defaultRheology[T]()
      bing.kind = rkBingham; bing.viscosity = T(5.0); bing.yieldStress = T(100.0); bing.regM = T(100.0); bing.muMax = T(2e4)
      let muZero = evalEffectiveViscosity(bing, T(0), T(0), T(1000.0), T(0.05))
      let muHigh = evalEffectiveViscosity(bing, T(10.0), T(0), T(1000.0), T(0.05))
      check abs(muZero - T(10005.0)) < T(1e-2)
      check abs(muHigh - T(15.0)) < T(1e-2)

      var hb = defaultRheology[T]()
      hb.kind = rkHerschelBulkley; hb.consistencyK = T(8.0); hb.flowIndexN = T(0.5); hb.yieldStress = T(50.0); hb.regM = T(100.0)
      check evalEffectiveViscosity(hb, T(4.0), T(0), T(1000.0), T(0.05)) > T(15.0)

      var dp = defaultRheology[T]()
      dp.kind = rkDruckerPrager; dp.viscosity = T(2.0); dp.yieldStress = T(20.0)
      dp.frictionMuS = T(0.5); dp.frictionMu2 = T(0.8); dp.inertialI0 = T(0.279); dp.regM = T(100.0)
      let muLowP = evalEffectiveViscosity(dp, T(1.0), T(10.0), T(1500.0), T(0.05))
      let muHighP = evalEffectiveViscosity(dp, T(1.0), T(500.0), T(1500.0), T(0.05))
      check muHighP > muLowP

    test "Strain-rate invariant vanishes on rigid rotation and matches pure shear":
      # Skew-symmetric velocity gradient (rigid rotation)
      check evalStrainRateInvariant(T(0), T(-3), T(2), T(3), T(0), T(-1), T(-2), T(1), T(0)) == T(0)
      # Simple shear du/dy = gamma => gdot = gamma
      let gd = evalStrainRateInvariant(T(0), T(4.0), T(0), T(0), T(0), T(0), T(0), T(0), T(0))
      check abs(gd - T(4.0)) < eps

    test "SymMat3 closed-form inverse & singular fallback":
      let a = SymMat3[T](xx: T(4.0), xy: T(1.0), xz: T(0.5), yy: T(5.0), yz: T(-0.25), zz: T(3.0))
      let invA = invertSymMat3(a)
      let b = mulSymMat3Vec3(a, T(1.5), T(-2.0), T(0.75))
      let x = mulSymMat3Vec3(invA, b.x, b.y, b.z)
      check abs(x.x - T(1.5)) < eps
      check abs(x.y - T(-2.0)) < eps
      check abs(x.z - T(0.75)) < eps
      let sing = SymMat3[T](xx: T(2.0), yy: T(0), zz: T(4.0))
      let invS = invertSymMat3(sing)
      check abs(invS.xx - T(0.5)) < eps and invS.yy == T(0) and abs(invS.zz - T(0.25)) < eps

    test "Macklin granular pairwise contact & Coulomb friction":
      # No contact when separated
      let none = evalMacklinGranularPair(T(0.1), T(0), T(0), T(0), T(0), T(0), T(0.05), T(1), T(1), T(0.5), T(0.4))
      check not none.hasContact
      # Static sticking against wall (wJ = 0)
      let stick = evalMacklinGranularPair(T(0), T(0.04), T(0), T(0.002), T(0), T(0), T(0.05), T(1), T(0), T(0.5), T(0.4))
      check stick.hasContact
      check abs(stick.dpIy - T(0.01)) < eps
      check abs(stick.dpIx - T(-0.002)) < eps
      # Kinetic sliding when tangential exceeds muStatic * pen
      let slide = evalMacklinGranularPair(T(0), T(0.04), T(0), T(0.02), T(0), T(0), T(0.05), T(1), T(0), T(0.5), T(0.4))
      check slide.hasContact
      check abs(slide.dpIx - T(-0.004)) < eps
      # Equal-mass symmetry
      let a = evalMacklinGranularPair(T(0), T(0.04), T(0), T(0.02), T(0), T(0), T(0.05), T(1), T(1), T(0.5), T(0.4))
      let b = evalMacklinGranularPair(T(0), T(-0.04), T(0), T(-0.02), T(0), T(0), T(0.05), T(1), T(1), T(0.5), T(0.4))
      check abs(a.dpIx + b.dpIx) < eps and abs(a.dpIy + b.dpIy) < eps

    test "Thermal conductance, enthalpy & thermal viscosity":
      # Cleary-Monaghan harmonic-mean conductance
      check abs(clearyConductance(T(10.0), T(10.0)) - T(20.0)) < eps
      check abs(clearyConductance(T(1.0), T(100.0)) - clearyConductance(T(100.0), T(1.0))) < eps
      check clearyConductance(T(0.0), T(10.0)) == T(0)

      # Voller-Prakash conservative enthalpy roundtrip across solid/mushy/liquid
      var tp = defaultThermalPhase[T]()
      tp.enabled = true; tp.specificHeat = T(2000.0); tp.latentHeat = T(100000.0)
      tp.tSolidus = T(272.0); tp.tLiquidus = T(274.0)
      let stS = evalEnthalpyState(tp, enthalpyFromTemp(tp, T(260.0)))
      let stM = evalEnthalpyState(tp, enthalpyFromTemp(tp, T(273.0)))
      let stL = evalEnthalpyState(tp, enthalpyFromTemp(tp, T(290.0)))
      check abs(stS.temp - T(260.0)) < T(1e-3) and stS.liquidFrac == T(0)
      check abs(stM.temp - T(273.0)) < T(1e-3) and abs(stM.liquidFrac - T(0.5)) < T(1e-3)
      check abs(stL.temp - T(290.0)) < T(1e-3) and stL.liquidFrac == T(1)

      # Arrhenius, VFT, and Carman-Kozeny mushy-zone viscosity
      var tvArr = defaultThermalVisc[T]()
      tvArr.kind = tvkArrhenius; tvArr.muRef = T(1.0); tvArr.tRef = T(300.0); tvArr.activationTemp = T(6000.0); tvArr.muMax = T(1e6)
      let muHot = evalThermalViscosity(tvArr, T(600.0), T(1.0)).mu
      let muCold = evalThermalViscosity(tvArr, T(250.0), T(1.0)).mu
      check muCold > muHot * T(1e4)

      var tvMush = defaultThermalVisc[T]()
      tvMush.kind = tvkMushyZone; tvMush.muRef = T(0.01); tvMush.tRef = T(274.0)
      tvMush.mushyFactor = T(100.0); tvMush.mushyYieldMax = T(500.0); tvMush.muMax = T(1e4)
      let rSol = evalThermalViscosity(tvMush, T(260.0), T(0.0))
      let rLiq = evalThermalViscosity(tvMush, T(280.0), T(1.0))
      check rSol.mu > rLiq.mu * T(100.0) and abs(rSol.extraYield - T(500.0)) < eps and rLiq.extraYield == T(0)


    test "v1.2.0 thermal buoyancy, CSS Marangoni & surface thermal BCs":
      var bB = defaultThermalBuoyancy[T]()
      bB.kind = tbkBoussinesq; bB.beta = T(2e-3); bB.tRef = T(300.0)
      let aHot = evalBoussinesqAccel(bB, T(350.0), T(0), T(-9.81), T(0))
      check aHot.y > T(0.9) and aHot.x == T(0) and aHot.z == T(0)

      var bE = defaultThermalBuoyancy[T]()
      bE.kind = tbkThermalExpansion; bE.beta = T(1e-3); bE.tRef = T(300.0)
      let rhoHot = evalThermalRestDensity(bE, T(1000.0), T(400.0))
      check abs(rhoHot - T(1000.0 / 1.1)) < T(1e-2)

      var mDef = defaultMarangoni[T]()
      mDef.kind = mkConservativeCss; mDef.sigmaT = T(-1e-3); mDef.tRef = T(300.0)
      let piTop = evalMarangoniStressTensor(mDef, T(0), T(-500.0), T(0), T(310.0), T(0.0021))
      check abs(piTop.yy) < eps
      check piTop.xx < T(0) and abs(piTop.xx - piTop.zz) < eps
      let piInt = evalMarangoniStressTensor(mDef, T(0), T(-1.0), T(0), T(310.0), T(0.0021))
      check piInt.xx == T(0) and piInt.yy == T(0) and piInt.zz == T(0)

      var sbc = defaultThermalSurfaceBc[T]()
      sbc.enabled = true; sbc.hConv = T(50.0); sbc.emissivity = T(0.8); sbc.tAmbient = T(300.0); sbc.surfaceHeatFlux = T(1000.0)
      let (q, dq) = evalSurfaceHeatFluxJac(sbc, T(1000.0))
      check abs(q - evalSurfaceHeatFlux(sbc, T(1000.0))) < T(1e-2)
      check dq > T(50.0)

runRheologyTests[float64]("f64")
runRheologyTests[float32]("f32")

test "v1.3.0 interfacial CSS tensor, Carman-Kozeny Citardauq & multi-physics CFL parity (f32 & f64)":
  proc verifyV13[T: SomeFloat]() =
    var pair = defaultInterfacialTensionPair[T]()
    pair.sigma0 = T(0.05); pair.sigmaT = T(-0.001); pair.tRef = T(300)
    var pi = SymMat3[T]()
    accumInterfacialCssTensor(pi, pair, T(0), T(10), T(0), T(310), T(0.1), T(1), T(0.05))
    # sigma(310) = 0.04, delta = 10, n = (0,1,0) => xx = zz = 0.4, yy = 0
    let tol = when T is float32: T(1e-5) else: T(1e-12)
    check abs(pi.xx - T(0.4)) <= tol
    check abs(pi.yy) <= tol
    check abs(pi.zz - T(0.4)) <= tol

    # Citardauq exactness for nonlinear Darcy-Forchheimer
    let (vx, vy, vz) = solveImplicitDarcyForchheimer(T(3), T(-4), T(0), T(0.01), T(500), T(25), T(2.5))
    let s1 = sqrt(vx * vx + vy * vy + vz * vz)
    let res = abs(s1 + T(0.01) * T(2.5) * (T(500) * s1 + T(25) * s1 * s1) - T(5)) / T(5)
    check res <= tol

    # Extreme Carman-Kozeny A_mush=1e8 finite in float32 & float64
    var dp = defaultDarcyPorous[T]()
    dp.kind = dpkMushyCarmanKozeny; dp.mushyCoeff = T(1e8); dp.mushyEps = T(1e-4)
    let aD = evalCarmanKozenyAlpha(dp, T(0), T(1000))
    let (ux1, _, _) = solveImplicitDarcyForchheimer(T(1), T(0), T(0), T(0.01), aD, T(0), T(1))
    check ux1 > T(0) and ux1 < T(1e-6)

    # Multi-physics CFL nSub parity
    var mp = defaultMultiPhysicsCfl[T]()
    mp.enableCapillary = true; mp.enableMarangoni = true; mp.enableBuoyancy = true
    let nCap = computeMultiPhysicsCflSubsteps(
      T(1) / T(60), T(0.01), T(0.021), T(0), T(9.81), T(0), T(0), T(100), T(0.5), T(0),
      T(0.45), T(0.25), 1, 64, mp
    )
    check nCap == 4
  verifyV13[float32]()
  verifyV13[float64]()

test "v1.4.0: TL-CSS wetting force, series Robin-Cleary wall conductance & imposed wall flux (f32 & f64)":
  proc verifyV14[T: SomeFloat]() =
    let wm = initWettingModel[T](T(0.0728), T(60.0) * T(PI) / T(180.0))
    check wm.enabled
    let f60 = evalTripleLineYoungForce(T(1e-6), wm.sigma0, cos(wm.contactAngleRad), T(100.0), wm.xiWallTl, T(0), T(0), T(1), T(-10), T(0), T(0))
    check f60.z > T(0) and abs(f60.x) <= T(1e-12)
    let f90 = evalTripleLineYoungForce(T(1e-6), wm.sigma0, T(0), T(100.0), wm.xiWallTl, T(0), T(0), T(1), T(-10), T(0), T(0))
    check f90.x == T(0) and f90.y == T(0) and f90.z == T(0)
    # Adiabatic wall (k_b = 0, h_b = 0) -> 0
    check evalRobinWallConductance(T(10), T(0), T(0), T(0.01), T(0.5)) == T(0)
    # Pure Robin (k_b = 0, h_b > 0) -> strictly positive & bounded above by 4*k_f*gBase
    let gRobLo = evalRobinWallConductance(T(10), T(0), T(1.0), T(0.01), T(0.5))
    let gRobHi = evalRobinWallConductance(T(10), T(0), T(1e8), T(0.01), T(0.5))
    check gRobLo > T(0) and gRobLo < gRobHi
    check abs(gRobHi - T(20.0)) < T(1e-3)
    # Imposed flux power
    check abs(evalWallImposedFluxPower(T(1000.0), T(0.04)) - T(40.0)) < T(1e-5)
  verifyV14[float32]()
  verifyV14[float64]()

test "v1.5.0: Dynamic wetting (hysteresis, Cox-Voinov, thermocapillary) & solid contact conductance (f32 & f64)":
  proc verifyV15[T: SomeFloat]() =
    var wm = initWettingModel[T](T(0.0728), T(80.0) * T(PI) / T(180.0))
    wm.thetaRecRad = T(50.0) * T(PI) / T(180.0)
    wm.thetaAdvRad = T(110.0) * T(PI) / T(180.0)
    wm.hysteresisVelScale = T(0.01)
    wm.coxVoinovLogRatio = T(10.0)
    wm.coxVoinovViscosity = T(0.001)
    wm.sigmaT = T(-1.5e-4)
    wm.tRef = T(300.0)
    wm.thetaT = T(-0.002)
    check hasDynamicWetting(wm)
    check hasVelocityDependentWetting(wm)
    let sa = evalWettingSigmaAndAngles(wm, T(350.0), true)
    check sa.sigma < wm.sigma0 and sa.thetaEq < wm.contactAngleRad
    check sa.thetaRec <= sa.thetaEq and sa.thetaEq <= sa.thetaAdv
    # Advancing (uCl > 0) lowers cos(theta_d); receding (uCl < 0) raises cos(theta_d)
    let cEq = cos(sa.thetaEq)
    let cAdv = evalDynamicWettingCosTheta(wm, sa.sigma, sa.thetaEq, sa.thetaRec, sa.thetaAdv, T(0.2), T(0.001), T(0))
    let cRec = evalDynamicWettingCosTheta(wm, sa.sigma, sa.thetaEq, sa.thetaRec, sa.thetaAdv, T(-0.2), T(0.001), T(0))
    check cAdv < cEq and cRec > cEq
    # Secant passivity under high stiffness aStiff = 500
    let cPass = evalDynamicWettingCosTheta(wm, sa.sigma, sa.thetaEq, sa.thetaRec, sa.thetaAdv, T(0.05), T(0.001), T(500))
    let du = T(500) * (cPass - cEq)
    check abs(du) <= T(0.05) + T(1e-5)
    # Solid-solid thermal contact conductance: CMY ~ Fn^0.95, Hertz ~ Fn^(1/3)
    var cmy = defaultThermalContactModel[T]()
    cmy.kind = tccCmyPlastic; cmy.roughnessRms = T(1e-6); cmy.asperitySlope = T(0.1)
    cmy.microhardness = T(1e9); cmy.apparentArea = T(1e-4)
    let g1 = evalSolidContactConductance(cmy, T(100), T(200), T(10))
    let g2 = evalSolidContactConductance(cmy, T(100), T(200), T(100))
    let expCmy = ln(g2 / g1) / ln(T(10))
    check abs(expCmy - T(0.95)) < T(1e-4)
    var hz = defaultThermalContactModel[T]()
    hz.kind = tccHertzElastic; hz.effectiveRadius = T(0.05); hz.effectiveModulus = T(1e11)
    let h1 = evalSolidContactConductance(hz, T(100), T(200), T(10))
    let h2 = evalSolidContactConductance(hz, T(100), T(200), T(80))
    let expHz = ln(h2 / h1) / ln(T(8))
    check abs(expHz - T(1.0 / 3.0)) < T(1e-4)
  verifyV15[float32]()
  verifyV15[float64]()

suite "v1.6.0 Anisotropic Porous Media, Deformable K(J) & Frictional Heating":
  test "Anisotropic Knupp-Lage Newton-Cholesky, Deformable K(J) & Blok/Charron Partitioning (f64 & f32)":
    let wI64 = SymMat3[float64](xx: 1.0, yy: 1.0, zz: 1.0)
    let qI64 = RheoQuat[float64](x: 0.0, y: 0.0, z: 0.0, w: 1.0)
    let sol64 = solveAnisoDarcyForchheimerPrincipal(
      RheoVec3[float64](x: 1.0, y: 1.0, z: 0.0), wI64, 1e6, qI64, 1e-3, 1e-5, 1e-4, 1e-6, 0.0
    )
    check sol64.u1.x > sol64.u1.y * 50.0
    let (phiC, kC) = evalDeformablePermeabilityScale[float64](pfkKozenyCarman, 0.6, 0.35, 0.0, 0.0)
    check phiC >= 9.9e-5 and kC > 0.0
    var fm = defaultFrictionHeatModel[float64]()
    fm.kind = fhpBlokPeclet
    check abs(evalFrictionHeatPartition(fm, 60.0, 20.0, 3000.0, 1000.0, 0.0, 0.0) - 0.75) < 1e-12
    check evalFrictionHeatPartition(fm, 10.0, 10.0, 1000.0, 1000.0, 1e4, 0.0) > 0.99

    let wI32 = SymMat3[float32](xx: 1.0'f32, yy: 1.0'f32, zz: 1.0'f32)
    let qI32 = RheoQuat[float32](x: 0.0'f32, y: 0.0'f32, z: 0.0'f32, w: 1.0'f32)
    let sol32 = solveAnisoDarcyForchheimerPrincipal(
      RheoVec3[float32](x: 1.0'f32, y: 1.0'f32, z: 0.0'f32), wI32, 1e6'f32, qI32, 1e-3'f32, 1e-5'f32, 1e-4'f32, 1e-6'f32, 0.0'f32
    )
    check sol32.u1.x > sol32.u1.y * 50.0'f32
    let (phiH, kH) = evalDeformablePermeabilityScale[float32](pfkHolmesMow, 0.6'f32, 0.35'f32, 2.0'f32, 1.5'f32)
    check phiH >= 9.9e-5'f32 and kH > 0.0'f32

  test "Slice 26 gray-body radiation, view factors, Sinkhorn-Knopp, mu(T), phi(T) & Archard wear":
    # Analytical parallel plates & mirror cavity
    var wMat, wAmb: seq[float64]
    check buildGrayBodyExchangeMatrix(@[1.0, 1.0], @[0.8, 0.4], @[0.0, 1.0, 1.0, 0.0], 2, wMat, wAmb)
    check abs(wMat[1] - 1.0 / (1.0 / 0.8 + 1.0 / 0.4 - 1.0)) < 1e-13
    # Howell C-11 + C-14 unit cube closure
    let fOpp = viewFactorParallelRectangles(1.0, 1.0, 1.0)
    let fAdj = viewFactorPerpRectangles(1.0, 1.0, 1.0)
    check abs(fOpp + 4.0 * fAdj - 1.0) < 1e-13
    # Howell C-41 reciprocity
    let f12 = viewFactorCoaxialDisks(0.5, 1.2, 0.8)
    let f21 = viewFactorCoaxialDisks(1.2, 0.5, 0.8)
    check abs(0.25 * f12 - 1.44 * f21) < 1e-13
    # Sinkhorn-Knopp zero preservation
    var symS: seq[float64]
    let sk = projectSymmetricViewFactors(@[1.0, 2.0, 1.5], @[0.0, 0.6, 0.45, 0.28, 0.0, 0.75, 0.32, 0.65, 0.0], 3, true, symS)
    check sk.maxClosureErr <= 1e-13
    check symS[0] == 0.0 and symS[4] == 0.0 and symS[8] == 0.0
    check diffT4Factored(300.0, 300.001) == -diffT4Factored(300.001, 300.0)
    # Note 102 mu(T), phi(T), T_int, Archard wear (f64 & f32)
    let fm = ThermalFrictionModel[float64](kind: tfmSigmoidFade, muHigh: 0.15, tTrans: 450.0, tempWidth: 30.0, muMax: 2.0)
    check evalThermalFriction(fm, 0.8, 300.0) > evalThermalFriction(fm, 0.8, 600.0)
    let tInt = evalInterfaceTemp(300.0, 265.0, 14000.0, 2100.0, 50.0, 2.2)
    check tInt > 290.0 and tInt < 300.0
    let sm = ThermalSofteningModel[float64](kind: tsmGlassLogSigmoid, phiMin: 0.01, phiMax: 1.0, tGlass: 350.0, tempWidth: 12.0)
    check evalStiffnessScale(sm, 300.0) > evalStiffnessScale(sm, 450.0)
    check evalStiffnessDeriv(sm, 350.0) < 0.0
    check evalArchardWearVolume(1e-4, 100.0, 1e7, 0.1) > evalArchardWearVolume(1e-4, 100.0, 1e7, 1.0) * 9.0
    let fOpp32 = viewFactorParallelRectangles(1.0'f32, 1.0'f32, 1.0'f32)
    let fAdj32 = viewFactorPerpRectangles(1.0'f32, 1.0'f32, 1.0'f32)
    check abs(fOpp32 + 4.0'f32 * fAdj32 - 1.0'f32) < 1e-6'f32

  test "Slice 27: zero-alloc radiative scratch, tsmEntropicRubber, evalStiffnessDeriv2, ThermalExpansion & evalSnhThermoO1":
    var sc: RadiativeEnclosureScratch
    var symS, wMat, wAmb: seq[float64]
    let areas = @[1.0, 1.0]
    let eps = @[0.8, 0.4]
    let rawF = @[0.0, 1.0, 1.0, 0.0]
    discard projectSymmetricViewFactorsZeroAlloc(areas, rawF, 2, true, symS, sc)
    check buildGrayBodyExchangeMatrixZeroAlloc(areas, eps, symS, 2, wMat, wAmb, sc)
    let expected = 1.0 / (1.0 / 0.8 + 1.0 / 0.4 - 1.0)
    check abs(wMat[1] - expected) / expected < 1e-13

    let smRub = ThermalSofteningModel[float64](kind: tsmEntropicRubber, phiMin: 0.1, phiMax: 5.0, tRef: 300.0)
    check abs(evalStiffnessScale(smRub, 450.0) - 1.5) < 1e-13
    check abs(evalStiffnessDeriv(smRub, 450.0) - 1.0 / 300.0) < 1e-13
    check evalStiffnessDeriv2(smRub, 450.0) == 0.0

    let smLog = ThermalSofteningModel[float64](kind: tsmGlassLogSigmoid, phiMin: 0.01, phiMax: 1.0, tGlass: 350.0, tempWidth: 15.0)
    let d1p = evalStiffnessDeriv(smLog, 355.0 + 1e-5)
    let d1m = evalStiffnessDeriv(smLog, 355.0 - 1e-5)
    let d2fd = (d1p - d1m) / 2e-5
    check abs(evalStiffnessDeriv2(smLog, 355.0) - d2fd) / max(abs(d2fd), 1e-9) < 1e-6

    let em = initIsoExpExpansion[float64](1e-3, 300.0)
    check abs(evalThermalStretch(em, 400.0) - exp(0.1)) < 1e-14
    let sum = SnhStrainSummary(sumVolDF: 0.0, sumVolDJ1: 0.0, sumVolDJ2: 0.0, totalVol: 1.0)
    let ev = evalSnhThermoO1(sum, 3.8e6, 5.7e6, 310.0, 1.0, 0.0, 0.0, em, true)
    check ev.eEl > 0.0 and ev.uComp > 0.0

  test "v1.9.0: absorptanceSafe, degenerate masking, and Hottel-Gebhart participating media":
    for tau in [1e-2, 1e-4, 1e-6, 1e-8]:
      let exact = tau * (1.0 - tau * (0.5 - tau * (1.0/6.0 - tau * (1.0/24.0 - tau / 120.0))))
      check abs(absorptanceSafe(tau) - exact) / exact < 1e-12
    check absorptanceSafe(0.0) == 0.0
    check absorptanceSafe(-1.0) == 0.0
    check abs(evalRosselandRadConductivity(1000.0, 2.0) - (16.0 * StefanBoltzmannSigma * 1e9 / 6.0)) < 1e-9

    # Degenerate zero-area patch masking
    let areasDeg = [0.0, 1.0, 1.0]
    let epsDeg = [0.8, 0.8, 0.5]
    let rawFDeg = [0.0, 0.5, 0.5, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0]
    var symS = newSeq[float64](9)
    var wMat = newSeq[float64](9)
    var wAmb = newSeq[float64](3)
    var sc: RadiativeEnclosureScratch
    discard projectSymmetricViewFactorsZeroAlloc(areasDeg, rawFDeg, 3, true, symS, sc)
    check buildGrayBodyExchangeMatrixZeroAlloc(areasDeg, epsDeg, symS, 3, wMat, wAmb, sc)
    check wMat[0] == 0.0 and wMat[1] == 0.0 and wMat[3] == 0.0
    let exp12 = 1.0 / (1.0 / 0.8 + 1.0 / 0.5 - 1.0)
    check abs(wMat[1 * 3 + 2] - exp12) / exp12 < 1e-12

    # Hottel-Gebhart parallel gray plates with uniform optical depth tau = 0.5
    let tau = 0.5
    let tr = exp(-tau)
    let al = absorptanceSafe(tau)
    let areas2 = [1.0, 1.0]
    let eps2 = [0.8, 0.6]
    let rawStau = [0.0, tr, tr, 0.0]
    let rawSsg = [al, al]
    let rawSa = [0.0, 0.0]
    var outStau, outSsg, outSymSa, outSS, outSG, outGG, outTotSA, outGA: seq[float64]
    var hsc: HottelZoneScratch
    let (_, cErr) = projectParticipatingClosureZeroAlloc(
      areas2, rawStau, rawSsg, rawSa, 2, 1, true, outStau, outSsg, outSymSa, hsc)
    check cErr < 1e-13
    check buildHottelGebhartZeroAlloc(
      areas2, eps2, outStau, outSsg, outSymSa, 2, 1, outSS, outSG, outGG, outTotSA, outGA, hsc)
    # Exact analytical parallel gray plates with uniform optical depth tau = 0.5
    let denom = 1.0 - (1.0 - eps2[0]) * (1.0 - eps2[1]) * tr * tr
    let ss01Exact = eps2[0] * eps2[1] * tr / denom
    let sg0Exact = eps2[0] * al * (1.0 + (1.0 - eps2[1]) * tr) / denom
    check abs(outSS[1] - ss01Exact) < 1e-12
    check abs(outSG[0] - sg0Exact) < 1e-12
    check abs(outSS[1] - outSS[2]) < 1e-14

  test "v1.10.0: 3-phase enthalpy, C0 Nukiyama boiling, vapor plume, condensation & flux-limited P1":
    var tp = defaultThermalPhase[float64]()
    tp.enabled = true; tp.latentHeatVap = 2.257e6; tp.tBoilLo = 373.15; tp.tBoilHi = 373.65
    let h = enthalpyFromTemp3Phase(tp, 373.15, 0.4)
    let st = evalEnthalpyState3Phase(tp, h)
    check abs(st.vaporFrac - 0.4) < 1e-12
    check abs(st.liquidFrac - 0.6) < 1e-12
    let boil = waterAtmNukiyamaBoiling[float64](0.25)
    check abs(boil.qChf64 / 1e6 - 1.1078) < 0.002
    check abs(boil.qMin64 / 1e3 - 19.016) < 0.05
    let (_, hMajTrans, regTrans) = evalNukiyamaFluxAndMajorant(boil, boil.tSat + 50.0)
    check regTrans == brTransition and hMajTrans > 0.0
    var vp = defaultVaporPlume[float64]()
    vp.buoyancyKind = vbkVirtualMass; vp.enableDrag = true; vp.enableCondensation = true
    let ab = evalVaporBuoyancyAccel(vp, 1.0, RheoVec3[float64](x: 0.0, y: -9.81, z: 0.0))
    check ab.y > 18.0 and ab.y <= 19.63
    check abs(evalHarmathyTerminalVel(vp, 9.81) - 0.239708) < 1e-3
    check evalRanzMarshallCondConductance(vp, 0.05, 0.0, 8e-6, 8e-6, 0.1) > 0.0
    let vo = VaporOpticalDef[float64](enabled: true, kappaLiquid: 120.0, kappaVapor: 0.5, betaLiquid: 200.0, betaVapor: 0.5, kappaDirtyEps: 2.0, enableFluxLimiter: true)
    check abs(evalVaporOpticalKappa(vo, 0.5) - 60.25) < 1e-12
    check evalFluxLimitedP1Weight(0.05, 8e-6, 8e-6, true) <= pow(8e-6, 2.0 / 3.0) + 1e-12

  test "Slice 30: WSGGM Smith 1982 presets, Delta-Eddington, Weighted Sinkhorn & Specular Hottel-Gebhart":
    for kind in [wpkSmithCO2, wpkSmithH2ODilute, wpkSmithH2O1Atm, wpkSmithRatio1, wpkSmithRatio2]:
      let m = initWsggPreset[float64](kind, 0.3)
      let a = evalWsggWeights(m, 1500.0)
      check abs(a[0] + a[1] + a[2] + a[3] - 1.0) <= 1e-15
      check evalWsggTotalEmissivity(m, 1500.0, 0.5) > 0.0
    let mInterp = initWsggSmithInterpolated[float64](0.2, 0.2)
    let mRef = initWsggPreset[float64](wpkSmithRatio1, 0.4)
    check abs(mInterp.kBand[1] - mRef.kBand[1]) < 1e-14
    let de = evalDeltaEddington(0.4, 2.5, 0.8)
    check abs((de.kappaA + (1.0 - de.gStar) * de.sigmaStar) - de.betaTr) < 1e-15
    var hits = 0
    let mH2O = initWsggPreset[float64](wpkSmithH2O1Atm, 0.3)
    let (gEff, flx) = evalWsggEdgeLinearization(mH2O, [0.0, 0.0, 0.0, 1.0, 0.0], 2390.0, 2340.0, hits)
    check hits > 0 and gEff >= 0.0 and flx != 0.0
    var sc: HottelZoneScratch
    var symSs, outW, outWa, outSG, outGG, outGA, outSelf: seq[float64]
    let areas = [1.0, 1.0, 1.0]
    let eps = [0.7, 0.6, 0.0]
    let rhoS = [0.2, 0.1, 1.0]
    let rawSs = [0.2, 0.9, 0.5, 0.9, 0.2, 0.5, 0.5, 0.5, 0.0]
    let remR = [0.1, 0.1, 0.0]
    let proj = projectSpecularWeightedSinkhornZeroAlloc(areas, rhoS, rawSs, remR, 3, true, symSs, sc)
    check proj.maxWeightedClosureErr < 1e-12
    check buildSpecularHottelExchangeZeroAlloc(areas, eps, rhoS, symSs, [0.1, 0.1, 0.0], [0.0, 0.0, 0.0], 3, 1,
      outW, outWa, outSG, outGG, outGA, outSelf, sc)
    check outW[2] == 0.0 and outSelf[2] == 0.0

  test "Slice 31: Multi-species NCG Colburn-Hougen, Henry partition, RP/KM cavitation & Schnerr-Sauer":
    var ncg = defaultNcgWaterAir[float64]()
    ncg.enabled = true
    let pSat100 = evalPSat(ncg, 373.15)
    check abs(evalTSat(ncg, pSat100) - 373.15) < 1e-12
    let tDew0 = evalDewPoint(ncg, 101325.0, 0.0)
    let tDew10 = evalDewPoint(ncg, 101325.0, 0.10)
    check tDew10 < tDew0
    let ch = evalColburnHougenExact(ncg, 101325.0, 353.15, 0.05, 5000.0, 10.0)
    check ch.iters <= 5 and ch.hEff > 0.0 and ch.hEff < 5000.0 and ch.tInt > 353.15 and ch.tInt < ch.tDew
    let hp = evalHenryPartition(ncg, 101325.0, 298.15, 5e-5, 0.0)
    check abs(hp.fDiss + hp.fFree - 5e-5) < 1e-15 and hp.wEq > 1e-5 and hp.wEq < 4e-5
    var vp = defaultVaporPlume[float64]()
    vp.enableCondensation = true
    let gPure = evalRanzMarshallCondConductance(vp, 0.05, 0.0, 8e-6, 8e-6, 0.1)
    var ncgOff = defaultNcgWaterAir[float64]()
    check evalPairCondConductance(vp, ncgOff, 0.05, 0.0, 0.05, 0.0, 373.15, 353.15, 8e-6, 8e-6, 0.1) == gPure
    let gSup = evalPairCondConductance(vp, ncg, 0.05, 0.0, 0.05, 0.0, 373.15, 353.15, 8e-6, 8e-6, 0.1)
    check gSup > 0.0 and gSup < gPure
    var cav = defaultCavitationWater[float64]()
    cav.enabled = true
    cav.uRef = 10.0
    let pStag = evalLocalFluidPressure(cav, 0.0, 8e-6, 1e-3, RheoVec3[float64](x: 0.0, y: 0.0, z: 0.0), RheoVec3[float64](x: 0.0, y: 0.0, z: 0.0))
    let pSuc = evalLocalFluidPressure(cav, 0.0, 8e-6, 1e-3, RheoVec3[float64](x: 15.0, y: 0.0, z: 0.0), RheoVec3[float64](x: 0.0, y: 0.0, z: 0.0))
    check abs(pStag - cav.pRef) < 1e-9 and pSuc < cav.pRef
    let st0 = BubbleState[float64](r: 1e-3, rDot: 0.0, r0: 1e-3, pGas0: 100.0)
    let res = stepBubbleAdaptiveRk4(cav, st0, 101325.0, 2338.0, 1e-4)
    check res.state.r < 1e-3 and res.substeps > 0
    let ss = stepSchnerrSauerLogistic(cav, 0.0, 500.0, 2338.0, 1e-4, 1e-3)
    check ss.fv > 0.0 and ss.fv <= 1.0 and ss.alphaV > 0.0 and ss.alphaV <= 1.0

  test "Slice 32 (v1.13.0): Soot pentagamma/GP2, gas+soot superposition, particle-cloud optics & combustion kinetics":
    check abs(evalPentagamma(1.0) - PI * PI * PI * PI / 15.0) < 1e-13
    let mSoot2 = initWsggSootGaussPlanck2[float64](4.3389, 1500.0)
    var maxErrGP2 = 0.0
    for k in 0 .. 100:
      let xi = pow(10.0, -3.0 + 4.30103 * float64(k) / 100.0)
      let eEx = evalSootTotalEmissivityExact(xi)
      let fvL = xi * PlanckC2 / (4.3389 * 1500.0)
      maxErrGP2 = max(maxErrGP2, abs(evalWsggTotalEmissivity(mSoot2, 1500.0, fvL) - eEx))
    check maxErrGP2 <= 0.022
    let mGas = initWsggPreset[float64](wpkSmithRatio2, pWc = 0.2)
    let epsG = evalWsggTotalEmissivity(mGas, 1500.0, 0.3)
    let epsC = 1.0 - exp(-0.675)
    check abs(evalWsggSuperposedEmissivity(mGas, 1500.0, 0.3, 0.675) - (epsG + epsC - epsG * epsC)) < 1e-13
    var pc = defaultParticleCloudOptical[float64]()
    pc.enabled = true; pc.diamM = 200.0e-6
    let optGeo = evalParticleCloudOptics(pc, 1e-5, 1500.0)
    check abs(optGeo.qAbs + optGeo.qSca - 2.0) < 1e-4 and optGeo.sigmaTr > 0.0
    var so = defaultSootOptical[float64]()
    so.enabled = true
    let st = stepSootAndCombustionKinetics(so, 1e-6, 0.05, 0.23, 1400.0, 0.01, 0.01)
    check st.fvNew >= 0.0 and st.fvNew <= so.fvMax and st.qCombJ > 0.0
    var nm = 0
    let p1 = evalWsggFluxLimitedP1Edge(mGas, 0.0, 0.0, 0.0, 0.0, 1500.0, 1000.0, 1e-3, 1e-3, 1e-4, true, nm, 0.5, 0.5)
    check p1.gEff > 0.0 and p1.flux > 0.0

suite "Slice 33 Cavitation Acoustic Telemetry & Franc Erosion (v1.14.0)":
  test "Keller-Miksis monopole telemetry and First-Law bound":
    var cav = defaultCavitationWater[float64]()
    cav.enabled = true
    let st = BubbleState[float64](r: 5e-4, rDot: 0.0, r0: 5e-4, pGas0: 2000.0)
    let res = stepBubbleAdaptiveRk4(cav, st, 101325.0, 2339.0, 2e-4)
    check res.eAcousticCapped <= res.eAvail + 1e-18
    check res.eAcousticRaw > 0.0
    check res.sPeakPos > 0.0
    check res.tPeakRel >= 0.0 and res.tPeakRel <= 2e-4

  test "Franc 2-stage work conservation and elastic immunity":
    var def = defaultCavitationErosionSteel[float64]()
    def.enabled = true
    var st = CavitationErosionState[float64]()
    accumulateCavitationErosion(def, st, 0.01, 1.0e8)
    check st.pitCount == 0
    check st.eMatTotal == 0.0
    accumulateCavitationErosion(def, st, 0.025, 4.0e8)
    check st.pitCount == 1
    check abs(st.incubationDamage - 1.0) < 1e-12
    let workRecon = st.incubationDamage * def.eIncubation + def.uErosion * st.erodedVolume
    check abs(st.eMatTotal - workRecon) < 1e-15

  test "Slice 34: 2-step combustion Riccati conservation, quenching & dissociation":
    let d = defaultMethaneTwoStep[float64]()
    let e0 = evalElementalMassFractions(d, 0.055, 0.22, 0.0, 0.0, 0.0)
    let r = stepTwoStepCombustionRiccati(d, 0.055, 0.22, 0.0, 0.0, 0.0, 1800.0, 1.0, 0.005)
    let e1 = evalElementalMassFractions(d, r.yFuel, r.yO2, r.yCO, r.yCO2, r.yH2O)
    check abs(e1.yC - e0.yC) < 1e-14
    check abs(e1.yH - e0.yH) < 1e-14
    check abs(e1.yO - e0.yO) < 1e-14
    let rDiss = stepTwoStepCombustionRiccati(d, 0.0, 0.0, 0.0, 0.25, 0.10, 2600.0, 1.0, 0.05)
    check rDiss.qCombJ < -1000.0
    let rCold = stepTwoStepCombustionRiccati(d, 0.0, 0.15, 0.05, 0.05, 0.10, 950.0, 1.0, 0.02)
    let rHot = stepTwoStepCombustionRiccati(d, 0.0, 0.15, 0.05, 0.05, 0.10, 1800.0, 1.0, 0.02)
    check rCold.yCO > 10.0 * rHot.yCO

  test "Slice 34: Talbot K_th, Planck band partition & Dirichlet diagonal tangent":
    let kCont = evalTalbotKth(1e-4, 0.1)
    let kFree = evalTalbotKth(1e4, 0.1)
    check kCont > 0.05 and kFree > 0.50 and kFree < 0.60
    check evalFouledEmissivity(0.05, 0.92, 1.0e6, 2.0e-6) > 0.75
    let pm = initPlanckBandModel[float64]([1.5, 3.0, 8.0], [0.8, 2.2, 5.0, 12.0])
    let a = evalWsggWeights(pm, 1500.0)
    let da = evalWsggWeightDeriv(pm, 1500.0)
    check abs(a[0] + a[1] + a[2] + a[3] - 1.0) < 1e-14
    check abs(da[0] + da[1] + da[2] + da[3]) < 1e-14
    var w: array[MaxWsggBands, float64] = [0.94, 0.85, 0.08, 0.05, 0.0]
    let (gD, flx) = evalMultiBandDirichletFluxAndDiagTan(pm, w, 300.0, 5778.0)
    check gD > 0.0 and flx < 0.0

  test "Slice 35: soot fouling thermal resistance, Arthur/NSC burn-off, bubble dispersion & Bjerknes (v1.16.0)":
    let sf = defaultSootFoulingThermal[float64](enabled = true)
    check abs(evalSootDepositConductivity(sf, 600.0) - 0.041) < 1e-12
    var sfP = sf; sfP.kind = sfkPorousEffective
    check evalSootDepositConductivity(sfP, 300.0) < evalSootDepositConductivity(sfP, 900.0)
    check evalSootDepositConductivity(sfP, 900.0) < evalSootDepositConductivity(sfP, 1200.0)
    let gClean = 5.0
    check evalFouledRobinWallConductance(gClean, 0.01, 0.0) == gClean
    let gFoul = evalFouledRobinWallConductance(gClean, 0.01, 0.01)
    check gFoul > 0.0 and gFoul < gClean
    let br = evalArthurCoCo2Branching(1000.0)
    check abs((br.nuCo + br.nuCo2) - (1.0 + br.nuO2)) < 1e-14
    let ox = defaultWallSootOxidation[float64](enabled = true)
    check evalWallSootOxidationRate(ox, 1200.0, 0.21, 0.35, br) > evalWallSootOxidationRate(ox, 700.0, 0.21, 0.35, br)
    let cloud = defaultBubbleCloudWater[float64](enabled = true)
    let dWood = evalBubbleCloudDispersion(cloud, 0.01, 1e-4, 0.0)
    check dWood.cPhase < 150.0 and dWood.alphaAtt == 0.0
    let dStop = evalBubbleCloudDispersion(cloud, 0.01, 1e-4, dWood.omega0 * 1.1)
    check dStop.alphaAtt > 0.0
    let bj = defaultBjerknesWater[float64](enabled = true)
    let fSame = evalSecondaryBjerknesHarmonicPair(
      cloud, bj, RheoVec3[float64](x: 0, y: 0, z: 0), RheoVec3[float64](x: 0.005, y: 0, z: 0),
      1e-4, 1e-4, 1e4, 2.0 * PI * 20000.0
    )
    check fSame.x > 0.0

  test "Slice 36 wall-cake spallation, shear erosion & thermal-shock delamination":
    var cfg = defaultWallSootSpallation[float64](true)
    cfg.enableThermalShock = true
    let rLow = evalWallSootSpallationStep(cfg, 1e-8, 4e-4, 0.1, 0.0, 0.01)
    check rLow.dvTotal == 0.0
    let rHigh = evalWallSootSpallationStep(cfg, 1e-8, 4e-4, 25.0, 400.0, 0.01)
    check rHigh.dvTotal > 0.0 and rHigh.dvTotal <= 1e-8
    check rHigh.xiThermal > 0.0
    check rHigh.dvPart > 0.0
    var ksCfg = defaultWallSootSpallation[float64](true)
    ksCfg.mode = wseKernSeaton
    let rKs = evalWallSootSpallationStep(ksCfg, 1e-8, 4e-4, 15.0, 0.0, 0.01)
    check rKs.dvTotal > 0.0 and rKs.dvTotal <= 1e-8

  test "Slice 37 non-spherical flake drag, hindered settling, Wood impaction & wall sticking (v1.18.0)":
    let vSph = evalFlakeTerminalSpeed(fdmHaiderLevenspiel, 200e-6, 1800.0, 1.0, 998.0, 1e-3, 9.81)
    let vFlk = evalFlakeTerminalSpeed(fdmHaiderLevenspiel, 200e-6, 1800.0, 0.45, 998.0, 1e-3, 9.81)
    check vFlk.vTerm > 0.0 and vFlk.vTerm < vSph.vTerm
    let nRz = evalRichardsonZakiExp(vFlk.reP)
    check nRz > 2.35 and nRz <= 4.7
    let aStar = 0.60 / (nRz + 2.0)
    let jPeak = aStar * evalFlakeDriftVelScalar(vFlk.vTerm, 1800.0, 998.0, aStar, 0.60, nRz)
    let jLeft = (0.7 * aStar) * evalFlakeDriftVelScalar(vFlk.vTerm, 1800.0, 998.0, 0.7 * aStar, 0.60, nRz)
    let jRight = (1.3 * aStar) * evalFlakeDriftVelScalar(vFlk.vTerm, 1800.0, 998.0, 1.3 * aStar, 0.60, nRz)
    check jPeak > jLeft and jPeak > jRight
    let vWood = evalWoodTurbImpactionVel(1800.0, 50e-6, 998.0, 1e-3, 10.0)
    check vWood > 0.0
    let cfg = defaultFlakeTransport[float64](true)
    check evalFlakeWallStickingProb(cfg, 0.1, 600.0) > evalFlakeWallStickingProb(cfg, 10.0, 600.0)

suite "Flake population balance & Shields resuspension":
  test "constant-kernel Smoluchowski order (MPE vs MPRK22) and stiff positivity":
    let v0C = 1.0e-15
    let volsC = [v0C, 2.0 * v0C, 4.0 * v0C, 8.0 * v0C]
    let beta0C = 1.0e-12
    var betaC: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
    var sZero: array[MaxFlakeSizeBins, float64]
    for i in 0 ..< 4:
      for j in 0 ..< 4: betaC[i][j] = beta0C
    var cfgMpe = defaultFlakePbe[float64](enabled = true)
    cfgMpe.enableBreakup = false; cfgMpe.useMprk2 = false
    var cfgMprk = defaultFlakePbe[float64](enabled = true)
    cfgMprk.enableBreakup = false; cfgMprk.useMprk2 = true
    let nInitC = 1.0e12
    let aInitC = [nInitC * v0C, 0.0, 0.0, 0.0]
    let tTotC = 0.25
    let nExactC = nInitC / (1.0 + 0.5 * beta0C * nInitC * tTotC)
    proc ntotErr(cfg: FlakePbeDef[float64]; nSteps: int): float64 =
      var a = aInitC
      let dt = tTotC / float64(nSteps)
      for _ in 0 ..< nSteps: a = stepFlakePbe(cfg, 4, dt, volsC, betaC, sZero, a)
      var nT = 0.0
      for k in 0 ..< 4: nT += a[k] / volsC[k]
      abs(nT - nExactC) / nExactC
    let ordMpe = log2(ntotErr(cfgMpe, 10) / ntotErr(cfgMpe, 20))
    check ordMpe > 0.90 and ordMpe < 1.15
    var aRef = aInitC
    for _ in 0 ..< 4000: aRef = stepFlakePbe(cfgMprk, 4, tTotC / 4000.0, volsC, betaC, sZero, aRef)
    proc refErr(nSteps: int): float64 =
      var a = aInitC
      for _ in 0 ..< nSteps: a = stepFlakePbe(cfgMprk, 4, tTotC / float64(nSteps), volsC, betaC, sZero, a)
      for k in 0 ..< 4: result = max(result, abs(a[k] - aRef[k]))
    let ordMprk = log2(refErr(10) / refErr(20))
    check ordMprk > 1.90 and ordMprk < 2.20

    var stiff = defaultFlakePbe[float64](enabled = true)
    stiff.kBreakup = 0.05
    let d4 = [10e-6, 25e-6, 63e-6, 160e-6]
    var v4, s4: array[MaxFlakeSizeBins, float64]
    var b4: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
    for k in 0 ..< 4:
      v4[k] = (PI / 6.0) * d4[k] * d4[k] * d4[k]
      s4[k] = evalBreakupRate(stiff, k, d4[k], d4[0], 5000.0)
      for j in 0 ..< 4: b4[k][j] = evalCoagKernel(stiff, d4[k], d4[j], 0.0, 0.0, 5000.0, 300.0, 1e-3)
    var a = [0.005, 0.003, 0.001, 0.001]
    for _ in 0 ..< 200:
      a = stepFlakePbe(stiff, 4, 1.0, v4, b4, s4, a)
      var sm = 0.0
      for k in 0 ..< 4:
        check a[k] > 0.0
        sm += a[k]
      check abs(sm - 0.010) / 0.010 < 1e-11

  test "Soulsby-Whitehouse critical shear ordering and Meyer-Peter-Muller":
    let bed = defaultBedResuspension[float64](enabled = true)
    let t0 = evalCriticalBedShear(bed, 25e-6, 2650.0, 998.0, 1e-3, 9.81).tauCrit
    let t1 = evalCriticalBedShear(bed, 80e-6, 2650.0, 998.0, 1e-3, 9.81).tauCrit
    let t2 = evalCriticalBedShear(bed, 250e-6, 2650.0, 998.0, 1e-3, 9.81).tauCrit
    check t0 < t1 and t1 < t2
    check abs(evalMeyerPeterMullerPhi(0.15, 0.05) - 8.0 * pow(0.10, 1.5)) < 1e-14
    check evalBedResuspensionFlux(bed, 250e-6, 2650.0, 998.0, 1e-3, 9.81, 0.5 * t2, 1.0) == 0.0
    check evalBedResuspensionFlux(bed, 25e-6, 2650.0, 998.0, 1e-3, 9.81, 0.5 * (t1 + t2), 1.0) > 0.0

  test "v1.20.0 ParticipatingMediaDef WSGG/scattering fields & 4-way hasParticipatingP1":
    var pm64 = defaultParticipatingMedia[float64]()
    check not hasParticipatingP1(pm64)
    pm64.kind = pmkGrayUniform
    pm64.enableP1FluidDiffusion = true
    check not hasParticipatingP1(pm64)
    pm64.scatteringSigma = 0.25
    check hasParticipatingP1(pm64)
    pm64.scatteringSigma = 0.0
    pm64.wsgg.nAbsBands = 3
    check hasParticipatingP1(pm64)
    var pm32 = defaultParticipatingMedia[float32]()
    pm32.kind = pmkGrayUniform
    pm32.enableP1FluidDiffusion = true
    pm32.asymmetryG = 0.4'f32
    check not hasParticipatingP1(pm32)
    pm32.scatteringSigma = 0.1'f32
    check hasParticipatingP1(pm32)

  test "v1.20.0 symMat3FromPrincipal & solveAnisoDarcyForchheimerPrincipal non-unit/near-zero q parity":
    let qZero64 = RheoQuat[float64](x: 0.0, y: 0.0, z: 0.0, w: 0.0)
    let sZero64 = symMat3FromPrincipal(qZero64, 1e-8, 2e-8, 5e-8)
    check abs(sZero64.xx - 1e-8) < 1e-20 and abs(sZero64.yy - 2e-8) < 1e-20 and abs(sZero64.zz - 5e-8) < 1e-20
    check abs(sZero64.xy) < 1e-20 and abs(sZero64.xz) < 1e-20 and abs(sZero64.yz) < 1e-20
    let invN = 1.0 / sqrt(0.6*0.6 + 0.8*0.8 + 1.2*1.2 + 2.4*2.4)
    let qRaw64 = RheoQuat[float64](x: 0.6, y: -0.8, z: 1.2, w: 2.4)
    let qNorm64 = RheoQuat[float64](x: 0.6 * invN, y: -0.8 * invN, z: 1.2 * invN, w: 2.4 * invN)
    let sRaw64 = symMat3FromPrincipal(qRaw64, 1e-8, 2e-8, 5e-8)
    let sNorm64 = symMat3FromPrincipal(qNorm64, 1e-8, 2e-8, 5e-8)
    check abs(sRaw64.xx - sNorm64.xx) < 1e-20 and abs(sRaw64.xy - sNorm64.xy) < 1e-20
    let wEff = SymMat3[float64](xx: 1.0, yy: 1.0, zz: 1.0)
    let rRaw = solveAnisoDarcyForchheimerPrincipal(
      RheoVec3[float64](x: 1.5, y: -0.7, z: 0.4),
      wEff, 0.01, qRaw64, 1e-8, 2e-8, 5e-8, 1e-6, 0.5,
    )
    let rNorm = solveAnisoDarcyForchheimerPrincipal(
      RheoVec3[float64](x: 1.5, y: -0.7, z: 0.4),
      wEff, 0.01, qNorm64, 1e-8, 2e-8, 5e-8, 1e-6, 0.5,
    )
    check abs(rRaw.u1.x - rNorm.u1.x) < 1e-14 and abs(rRaw.u1.y - rNorm.u1.y) < 1e-14 and abs(rRaw.u1.z - rNorm.u1.z) < 1e-14
    let sZero32 = symMat3FromPrincipal(RheoQuat[float32](x: 0'f32, y: 0'f32, z: 0'f32, w: 0'f32), 1e-8'f32, 2e-8'f32, 5e-8'f32)
    check abs(sZero32.xx - 1e-8'f32) < 1e-14'f32
