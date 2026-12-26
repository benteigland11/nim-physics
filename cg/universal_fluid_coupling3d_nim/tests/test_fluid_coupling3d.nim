import std/[unittest, math]
import fluid_coupling3d_lib

suite "universal-fluid-coupling3d-nim":
  test "tetrahedral exterior face extraction":
    # Single tetrahedron has 4 exterior faces
    let oneTet = @[[0'i32, 1'i32, 2'i32, 3'i32]]
    check extractTetBoundaryTris(oneTet).len == 4
    # Two tetrahedra sharing face (0,1,2) have 6 exterior faces
    let twoTets = @[[0'i32, 1'i32, 2'i32, 3'i32], [0'i32, 2'i32, 1'i32, 4'i32]]
    check extractTetBoundaryTris(twoTets).len == 6

  test "barycentric Akinci binding, inset, and exact momentum conservation (f32 & f64)":
    proc runCheck[T: SomeFloat]() =
      let verts = @[
        fcVec3(T(0), T(0), T(0)),
        fcVec3(T(0.1), T(0), T(0)),
        fcVec3(T(0.1), T(0.1), T(0)),
        fcVec3(T(0), T(0.1), T(0)),
      ]
      let tris = @[[0'i32, 1'i32, 2'i32], [0'i32, 2'i32, 3'i32]]
      let bnd = buildDeformableSurfaceBinding(verts, tris, T(0.105), T(1000.0), dskTriCentroid, T(0))
      check bnd.triVerts.len == 2
      check bnd.restPsi.len == 2
      for psi in bnd.restPsi:
        check psi > T(0)

      var samplePos: seq[FcVec3[T]]
      updateDeformableSamplePositions(bnd, verts, samplePos)
      check samplePos.len == 2

      let invMass = @[T(2), T(2), T(2), T(2)]
      # Shared vertices 0 and 2 between tri 0 and tri 1
      let sVal = computeSharedVertexInvMass(
        bnd, invMass,
        @[0'i32, 1'i32],
        @[fcVec3(T(1), T(0), T(0)), fcVec3(T(1), T(0), T(0))],
      )
      check sVal > T(0)

      var pos = verts
      let imp = fcVec3(T(0.3), T(-0.2), T(0.5))
      applyCanonicalBarycentricReactions(
        bnd, invMass,
        @[FcContactReaction[T](sampleIdx: 0'i32, impulse: imp)],
        pos,
      )
      # Total mass-weighted displacement must equal imp exactly
      var totalP = zeroFcVec3[T]()
      for i in 0 ..< pos.len:
        let m = T(1) / invMass[i]
        totalP = totalP + (pos[i] - verts[i]) * m
      let tol = when T is float64: T(1e-14) else: T(1e-6)
      check length(totalP - imp) < tol


      # Akinci (2013) cohesion C(r) & adhesion A(r) + Monaghan-Cleary central boundary viscosity
      let hK = T(0.1)
      check evalCohesionC(T(0), hK) == T(0)
      check evalCohesionC(hK, hK) == T(0)
      check evalCohesionC(T(0.75) * hK, hK) > T(0)
      check evalAdhesionA(T(0.4) * hK, hK) == T(0)
      check evalAdhesionA(hK, hK) == T(0)
      check evalAdhesionA(T(0.75) * hK, hK) > T(0)
      let xib = fcVec3(T(0.04), T(0.02), T(0.0))
      let vib = fcVec3(T(1.5), T(-0.3), T(0.0))
      let r = length(xib)
      let gradW = xib * (T(-5000.0) / r)
      let jV = computeBoundaryViscosityImpulse(
        xib, vib, gradW, hK, T(0.008), T(50.0), T(0.125), T(0.15), T(1000.0), T(1000.0), T(8.5), 4
      )
      # Strictly dissipative (jV . vib <= 0) and collinear with xib (xib x jV == 0)
      check dot(jV, vib) <= T(0)
      check length(cross(xib, jV)) < tol

    runCheck[float32]()
    runCheck[float64]()

  test "v1.4.0 dynamic-boundary grad1 masking & equal-and-opposite CSS Marangoni reaction":
    proc runV14[T: SomeFloat]() =
      let sp = T(0.05)
      let h = T(2.1) * sp
      let rho0 = T(1000.0)
      let m = rho0 * sp * sp * sp
      let fPos = fcVec3(T(0), T(0), T(0))
      var dbPos = @[fcVec3(T(0), -sp, T(0)), fcVec3(T(0), -T(2) * sp, T(0))]
      var dbPsi = @[m, m]
      let gMask = evalDynamicBoundaryGrad1Mask(fPos, dbPos, dbPsi, rho0, h)
      check gMask.y < T(0)
      let piI = FcSymMat3[T](xx: T(-5.0), yy: T(0), zz: T(-5.0))
      let (impF, impS) = evalCoupledMarangoniPairImpulse(piI, fcVec3(T(100.0), T(0), T(0)), m, rho0, m, T(0.005))
      let sumImp = impF + impS
      let tol = when T is float64: T(1e-15) else: T(1e-7)
      check length(impF) > T(0)
      check length(sumImp) <= tol
    runV14[float32]()
    runV14[float64]()

  test "v1.5.0 volume-weighted CSS wall impulse, monolithic Darcy diagonal & two-way porous rigid drag":
    proc runV15[T: SomeFloat]() =
      let tol = when T is float64: T(1e-14) else: T(1e-6)
      # Volume-weighted CSS wall impulse is density-ratio-invariant and exact momentum conserving
      let pi = FcSymMat3[T](xx: T(-5), yy: T(0), zz: T(-5))
      let vol = T(0.05 * 0.05 * 0.05)
      let (jF, jS) = evalCoupledMarangoniVolumeImpulse(pi, fcVec3(T(100), T(0), T(0)), vol, T(1000) * vol, T(1000), T(0.005))
      check length(jF) > T(0)
      check length(jF + jS) <= tol

      # Monolithic Darcy diagonal helper
      var blk = FcSymMat3[T](xx: T(0.125), yy: T(0.125), zz: T(0.125))
      addMonolithicDarcyDiagonal(blk, T(0.125), T(0.01), T(1000))
      check abs(blk.xx - T(1.375)) <= tol
      check abs(blk.yy - T(1.375)) <= tol
      check abs(blk.zz - T(1.375)) <= tol

      # Two-way porous rigid drag (GS & per-body-count Jacobi) conserves P, L and dissipates KE
      let mf = T(0.125); let mB = T(0.05); let invI = T(100.0)
      let rArm = fcVec3(T(0.04), T(0.02), T(-0.01))
      let vF = fcVec3(T(1.5), T(-0.4), T(0.3))
      let vB = fcVec3(T(0.2), T(0.1), T(0.0))
      let wB = fcVec3(T(0), T(0.5), T(0))
      let vBp = vB + cross(wB, rArm)
      for nB in [1'i32, 16'i32]:
        let (impF, impS, angS) = evalPorousRigidDarcyImpulse(vF, vBp, rArm, mf, T(1) / mB, invI, T(0.01), T(1e4), T(5.0), nB)
        check length(impF + impS) <= tol
        let vF1 = vF + impF * (T(1) / mf)
        let vB1 = vB + impS * (T(1) / mB)
        let wB1 = wB + angS * invI
        let ke0 = T(0.5) * mf * dot(vF, vF) + T(0.5) * mB * dot(vB, vB) + T(0.5) / invI * dot(wB, wB)
        let ke1 = T(0.5) * mf * dot(vF1, vF1) + T(0.5) * mB * dot(vB1, vB1) + T(0.5) / invI * dot(wB1, wB1)
        check ke1 < ke0
    runV15[float32]()
    runV15[float64]()

  test "v1.6.0: Coupled TL-CSS wall reaction & porous SoftBody / Articulation Darcy-Forchheimer (f32 & f64)":
    proc runV16[T: SomeFloat]() =
      let tol = when T is float32: T(1e-5) else: T(1e-13)
      # TL-CSS reaction conservation
      let fTl = fcVec3(T(0), T(0), T(0.25))
      let xF = fcVec3(T(0.01), T(0.02), T(0.03))
      let xCom = fcVec3(T(-0.02), T(0.0), T(0.0))
      let (impS, angS) = evalCoupledTripleLineWallReaction(fTl, xF, xCom, T(1e-6), T(100.0), T(1e-4), T(0.01))
      let impF = fTl * T(0.01)
      check length(impF + impS) <= tol
      check length(cross(xF - xCom, impF) + angS) <= tol

      # Porous SoftBody impulse with pinned vertex 0
      let vF = fcVec3(T(2.0), T(-0.5), T(0.3))
      let vV = [zeroFcVec3[T](), zeroFcVec3[T](), zeroFcVec3[T]()]
      let bw = [T(0.5), T(0.3), T(0.2)]
      let invM = [T(0), T(10.0), T(10.0)]
      let cnts = [4'i32, 4'i32, 4'i32]
      let (pF, vImp) = evalPorousSoftDarcyImpulse(vF, vV, bw, invM, cnts, T(0.05), T(0.01), T(5000), T(50), true)
      check length(vImp[0]) == T(0)
      check length(vImp[1]) > T(0) and length(pF) > T(0)

      # Porous Articulation link impulse
      let (aF, artS) = evalPorousArtLinkDarcyImpulse(vF, zeroFcVec3[T](), T(0.5), T(25.0), T(0.01), T(2000), T(20), 16'i32)
      check length(aF + artS) <= tol
      check length(aF) > T(0)
    runV16[float32]()
    runV16[float64]()

test "v1.7.0: Pair-aggregated solid-solid thermal contact conduction & heatSourceW conservation (f32 & f64)":
  proc runV17[T: SomeFloat]() =
    var nodes = @[
      FcSolidThermalNode[T](temperature: T(400), heatCapacity: T(500), conductivity: T(200), heatSourceW: T(10)),
      FcSolidThermalNode[T](temperature: T(300), heatCapacity: T(800), conductivity: T(100), heatSourceW: T(0)),
    ]
    var m = FcThermalContactModel[T](
      kind: fcTccCmyPlastic, roughnessRms: T(1e-6), asperitySlope: T(0.1),
      microhardness: T(1e9), apparentArea: T(1e-4))
    # 4 manifold points summing to 40 N must give identical edge conductance to 1 point of 40 N
    var e1, e4: seq[FcSolidThermalEdge[T]]
    aggregateSolidThermalEdges(@[(0'i32, 1'i32, T(40))], nodes, m, e1)
    aggregateSolidThermalEdges(@[(0'i32, 1'i32, T(10)), (1'i32, 0'i32, T(10)), (0'i32, 1'i32, T(10)), (1'i32, 0'i32, T(10))], nodes, m, e4)
    check e1.len == 1 and e4.len == 1
    let tol = when T is float32: T(1e-5) else: T(1e-12)
    check abs(e1[0].conductance - e4[0].conductance) <= tol * max(T(1), e1[0].conductance)
    let e0 = nodes[0].heatCapacity * nodes[0].temperature + nodes[1].heatCapacity * nodes[1].temperature
    let dt = T(0.5)
    stepImplicitSolidThermalNetwork(nodes, e4, dt)
    let eAfter = nodes[0].heatCapacity * nodes[0].temperature + nodes[1].heatCapacity * nodes[1].temperature
    check abs((eAfter - e0) - dt * T(10)) / e0 <= tol
    check nodes[0].temperature < T(400.01) and nodes[1].temperature > T(300)
  runV17[float32]()
  runV17[float64]()

suite "v1.8.0 Frictional Heating Partitioning & Coupled Implicit Thermal Step":
  test "Node-swap invariance, Blok/Charron partitioning & exact energy conservation (f64 & f32)":
    var nodes64 = @[
      FcSolidThermalNode[float64](temperature: 300.0, heatCapacity: 100.0, conductivity: 60.0, thermalEffusivity: 3000.0, heatSourceW: 0.0),
      FcSolidThermalNode[float64](temperature: 300.0, heatCapacity: 200.0, conductivity: 20.0, thermalEffusivity: 1000.0, heatSourceW: 0.0),
    ]
    var edges64: seq[FcSolidThermalEdge[float64]]
    var tcm64 = FcThermalContactModel[float64](kind: fcTccNone)
    # Intentionally pass swapped node order (1, 0) with sweepSpeedA=0 (for node 1), sweepSpeedB=1000 (for node 0)
    aggregateSolidThermalEdgesWithFriction(
      @[(a: 1'i32, b: 0'i32, normalForceN: 10.0, frictionEnergyJ: 40.0, sweepSpeedA: 0.0, sweepSpeedB: 1000.0)],
      nodes64, tcm64, edges64,
    )
    check edges64.len == 1 and edges64[0].nodeA == 0'i32 and edges64[0].nodeB == 1'i32
    check abs(edges64[0].sweepSpeedA - 1000.0) < 1e-12 and abs(edges64[0].sweepSpeedB) < 1e-12
    var fhm64 = defaultFcFrictionHeatModel[float64]()
    fhm64.kind = fcFhpCharron
    stepImplicitSolidThermalNetworkWithFriction(nodes64, edges64, fhm64, 0.01)
    let dE = 100.0 * (nodes64[0].temperature - 300.0) + 200.0 * (nodes64[1].temperature - 300.0)
    check abs(dE - 40.0) / 40.0 < 1e-12
    check abs(100.0 * (nodes64[0].temperature - 300.0) - 30.0) / 30.0 < 1e-12

    var nodes32 = @[
      FcSolidThermalNode[float32](temperature: 300.0'f32, heatCapacity: 100.0'f32, conductivity: 60.0'f32, thermalEffusivity: 3000.0'f32, heatSourceW: 0.0'f32),
      FcSolidThermalNode[float32](temperature: 300.0'f32, heatCapacity: 200.0'f32, conductivity: 20.0'f32, thermalEffusivity: 1000.0'f32, heatSourceW: 0.0'f32),
    ]
    var edges32: seq[FcSolidThermalEdge[float32]]
    var tcm32 = FcThermalContactModel[float32](kind: fcTccNone)
    aggregateSolidThermalEdgesWithFriction(
      @[(a: 0'i32, b: 1'i32, normalForceN: 10.0'f32, frictionEnergyJ: 40.0'f32, sweepSpeedA: 0.0'f32, sweepSpeedB: 0.0'f32)],
      nodes32, tcm32, edges32,
    )
    var fhm32 = defaultFcFrictionHeatModel[float32]()
    fhm32.kind = fcFhpBlokPeclet
    stepImplicitSolidThermalNetworkWithFriction(nodes32, edges32, fhm32, 0.01'f32)
    let dE32 = 100.0'f32 * (nodes32[0].temperature - 300.0'f32) + 200.0'f32 * (nodes32[1].temperature - 300.0'f32)
    check abs(dE32 - 40.0'f32) / 40.0'f32 < 2e-4'f32

  test "Slice 26 monolithic gray-body radiative + soft-body discrete enthalpy PCG & Archard wear":
    # 2-body closed hot-foil radiative shock + soft-body discrete enthalpy conservation
    var nodes = @[
      FcSolidThermalNode[float64](temperature: 2500.0, heatCapacity: 10.0, conductivity: 50.0, thermalEffusivity: 1000.0, heatSourceW: 0.0),
      FcSolidThermalNode[float64](temperature: 300.0, heatCapacity: 100.0, conductivity: 50.0, thermalEffusivity: 1000.0, heatSourceW: 0.0),
    ]
    let radEdges = @[FcRadiativeEdge[float64](nodeA: 0'i32, nodeB: 1'i32, wRad: 0.8)]
    let sm = FcThermalSofteningModel[float64](kind: fcTsmGlassLogSigmoid, phiMin: 0.01, phiMax: 1.0, tGlass: 350.0, tempWidth: 12.0)
    let softModels = @[FcThermalSofteningModel[float64](kind: fcTsmNone), sm]
    let softW0 = @[0.0, 2000.0]
    let e0 = 10.0 * nodes[0].temperature + 100.0 * nodes[1].temperature + evalFcStiffnessScale(sm, nodes[1].temperature) * 2000.0
    for _ in 0 ..< 10:
      discard stepMonolithicRadiativeEnthalpyPcg(nodes, [], radEdges, @[0.0, 0.0], 300.0, softModels, softW0, 0.05)
    let e1 = 10.0 * nodes[0].temperature + 100.0 * nodes[1].temperature + evalFcStiffnessScale(sm, nodes[1].temperature) * 2000.0
    check abs(e1 - e0) / e0 < 1e-12
    check nodes[0].temperature > 0.0 and nodes[1].temperature > 300.0
    check evalFcArchardWearVolume(1e-4, 50.0, 0.5, 1e7, 0.1) > evalFcArchardWearVolume(1e-4, 50.0, 0.5, 1e7, 1.0) * 9.0

  test "Slice 27: split-face aggregateRadiativePatches & Helmholtz evalFcSnhThermoO1":
    let patchSolids = @[0'i32, 1'i32, 1'i32, 2'i32]
    var wMat = newSeq[float64](16)
    wMat[0 * 4 + 1] = 0.2; wMat[1 * 4 + 0] = 0.2
    wMat[2 * 4 + 3] = 0.3; wMat[3 * 4 + 2] = 0.3
    wMat[1 * 4 + 2] = 0.5; wMat[2 * 4 + 1] = 0.5 # same-solid self-pair -> must skip
    let wAmb = @[0.1, 0.15, 0.25, 0.1]
    var edges: seq[FcRadiativeEdge[float64]]
    var solidAmb: seq[float64]
    aggregateRadiativePatches(patchSolids, wMat, wAmb, 3, edges, solidAmb)
    check edges.len == 2
    check abs(solidAmb[1] - 0.40) < 1e-14
    let em = FcThermalExpansionModel[float64](kind: fcTexIsotropicExp, alphaL: 5e-4, tRef: 300.0, minStretch: 0.25, maxStretch: 4.0)
    let sum = FcSnhStrainSummary(sumVolDF: 0.0, sumVolDJ1: 0.0, sumVolDJ2: 0.0, totalVol: 1.0)
    let ev = evalFcSnhThermoO1(sum, 7.4e5, 1.7e6, 320.0, 1.0, 0.0, 0.0, em, true)
    check ev.eEl > 0.0 and ev.uComp > 0.0

  test "v1.11.0: Participating-media radiative edge aggregation & volume-weighted zone distribution":
    let patchSolids = @[0'i32, 0'i32, 1'i32]
    let outSG = @[0.1, 0.2, 0.3, 0.4, 0.5, 0.0] # 3 patches x 2 zones
    let outGG = @[0.0, 0.25, 0.25, 0.0]         # 2 x 2 zones
    let outGA = @[0.05, 0.15]
    var wEdges: seq[FcFluidWallRadEdge[float64]]
    var zEdges: seq[FcFluidZoneRadEdge[float64]]
    var zAmb: seq[float64]
    aggregateParticipatingRadEdges(patchSolids, 2, 2, outSG, outGG, outGA, wEdges, zEdges, zAmb)
    check wEdges.len == 3
    check abs(wEdges[0].wRad - 0.4) < 1e-14 # solid 0, zone 0: 0.1 + 0.3
    check abs(wEdges[1].wRad - 0.6) < 1e-14 # solid 0, zone 1: 0.2 + 0.4
    check zEdges.len == 1 and abs(zEdges[0].wRad - 0.25) < 1e-14
    check abs(zAmb[1] - 0.15) < 1e-14
    var wts, zVol: seq[float64]
    evalVolumeWeightedZoneWeights(@[1.0, 3.0, 2.0], @[0'i32, 0'i32, 1'i32], 2, wts, zVol)
    check abs(wts[0] - 0.25) < 1e-14 and abs(wts[1] - 0.75) < 1e-14 and abs(wts[2] - 1.0) < 1e-14

  test "v1.12.0: Conjugate Nukiyama wall boiling Positive Majorant & zero-alloc vapor voxel rasterization":
    let boil = waterAtmFcNukiyamaWallBoiling[float64](0.25)
    let (qTrans, gMaj, reg) = evalFcNukiyamaWallFluxAndMajorant(boil, boil.tSat + 50.0, 1e-4)
    check reg == fcBrTransition and qTrans > 0.0 and gMaj > 0.0
    var vg = initFcVaporVoxelGrid[float64](2, 2, 2, FcVec3[float64](x: 0.0, y: 0.0, z: 0.0), FcVec3[float64](x: 1.0, y: 1.0, z: 1.0))
    var dirty = false
    let pts = @[FcVec3[float64](x: 0.25, y: 0.25, z: 0.25)]
    check rasterizeFcFluidVaporToVoxelGrid(vg, pts, @[0.0], 120.0, 0.5, 2.0, dirty)
    check dirty and abs(vg.kappa[0] - 120.0) < 1e-12
    dirty = false
    check not rasterizeFcFluidVaporToVoxelGrid(vg, pts, @[0.005], 120.0, 0.5, 2.0, dirty)
    check not dirty


suite "v1.13.0 Multi-Band WSGGM Positive-Majorant PCG":
  test "Positive-Majorant non-monotone band stays SPD and conserves antisymmetric flux":
    var hits = 0
    # Synthetic non-monotone band where aA[3] < aB[3] enough to make dE < 0 for tA > tB
    let wB = [0.0, 0.0, 0.0, 1.0, 0.0]
    let aA = [0.9, 0.0, 0.0, 0.05, 0.0]
    let aB = [0.8, 0.0, 0.0, 0.15, 0.0]
    let aM = [0.85, 0.0, 0.0, 0.10, 0.0]
    let daM = [0.0, 0.0, 0.0, -0.002, 0.0]
    let (gEff, flx) = evalFcMultiBandRadEdgeMajorant(wB, aA, aB, aM, daM, 4, 2390.0, 2340.0, 5.670374419e-8, hits)
    check hits == 1
    check gEff > 0.0
    var diag = [100.0, 100.0]
    var rhs = [0.0, 0.0]
    assembleFcMultiBandRadEdgePcg(diag, rhs, 0, 1, 0.1, gEff, flx)
    check diag[0] > 100.0 and diag[1] > 100.0
    check abs(rhs[0] + rhs[1]) < 1e-12


suite "v1.14.0 Energy-Budgeted Central Cavitation Collapse Impulse":
  test "Exact momentum conservation, energy cap, and resolution independence":
    let fp = fcVec3(0.0, 0.0, 0.0)
    let bPos = [fcVec3(0.02, 0.0, 0.0), fcVec3(0.02, 0.01, 0.0), fcVec3(0.02, -0.01, 0.0)]
    let bPsi = [1e-3, 1e-3, 1e-3]
    let bInvM = [0.5, 0.5, 0.5]
    var fImp = zeroFcVec3[float64]()
    var bImps = [zeroFcVec3[float64](), zeroFcVec3[float64](), zeroFcVec3[float64]()]
    let jTot = distributeFcCentralCavitationImpulse(fp, 5.0, 4e-4, 0.01, 0.01, 1.0, 0.25, 0.1, bPos, bPsi, bInvM, fImp, bImps)
    check jTot > 0.0
    var sumX = fImp.x; var sumY = fImp.y; var sumZ = fImp.z
    for b in bImps:
      sumX += b.x; sumY += b.y; sumZ += b.z
    check abs(sumX) < 1e-14 and abs(sumY) < 1e-14 and abs(sumZ) < 1e-14
    # Energy cap check: 0.5 * invMSys * jTot^2 <= eta * eAvail
    check 0.5 * (1.0 + 0.5) * jTot * jTot <= 0.25 * 0.1 + 1e-12


suite "v1.15.0 Dual-Channel Soot/Cloud Dirty Gating & SPD Combustion Dual-Commit":
  test "Dual-channel dirty gate and First-Law dual-commit":
    let k0 = [0.2, 0.3]; let s0 = [0.1, 0.1]
    check checkFcDualChannelMediaDirty(k0, k0, s0, s0, 1e-3, false) == true
    check checkFcDualChannelMediaDirty(k0, k0, s0, s0, 1e-3, true) == false
    let s1 = [0.1, 0.15]
    check checkFcDualChannelMediaDirty(k0, k0, s1, s0, 1e-3, true) == true
    var bAcc = 0.0; var qOut = 5.0
    commitFcCombustionHeatDual(bAcc, qOut, 12.5)
    check abs(bAcc - 12.5) < 1e-14 and abs(qOut - (-7.5)) < 1e-14

suite "Slice 33 Schenke Solid-Angle Cavitation Erosion Weights (v1.16.0)":
  test "closed cavity solid-angle sum is strictly capped <= 1":
    let center = FcVec3[float64](x: 0.0, y: 0.0, z: 0.0)
    var bPos = @[
      FcVec3[float64](x: 0.01, y: 0.0, z: 0.0),
      FcVec3[float64](x: -0.01, y: 0.0, z: 0.0),
      FcVec3[float64](x: 0.0, y: 0.01, z: 0.0),
      FcVec3[float64](x: 0.0, y: -0.01, z: 0.0),
      FcVec3[float64](x: 0.0, y: 0.0, z: 0.01),
      FcVec3[float64](x: 0.0, y: 0.0, z: -0.01),
    ]
    var bPsi = @[1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4]
    var phi = newSeq[float64](6)
    let tot = computeFcSchenkeSolidAngleWeights(center, 0.005, 0.05, bPos, bPsi, phi)
    check tot <= 1.0 + 1e-12
    check tot > 0.99
    for p in phi:
      check abs(p - tot / 6.0) < 1e-12

  test "Slice 34: cold-wall soot fouling volume projection onto radiative patches":
    var patches = @[
      FcWallFoulPatch[float64](center: FcVec3[float64](x: 0.0, y: 0.0, z: 0.0), area: 0.04, sootFoulThickness: 0.0),
      FcWallFoulPatch[float64](center: FcVec3[float64](x: 0.2, y: 0.0, z: 0.0), area: 0.04, sootFoulThickness: 0.0),
    ]
    let sbPos = @[
      FcVec3[float64](x: 0.01, y: 0.0, z: 0.0),
      FcVec3[float64](x: 0.19, y: 0.0, z: 0.0),
    ]
    let sbFoulVol = @[8.0e-8, 0.0]
    syncFcWallSootFouling(sbPos, sbFoulVol, patches)
    check abs(patches[0].sootFoulThickness - 2.0e-6) < 1e-15
    check patches[1].sootFoulThickness == 0.0

  test "Slice 35 (v1.18.0): 3D Amanatides-Woo DDA bubble-cloud acoustic voxel grid":
    var g = initFcAcousticVoxelGrid[float64](
      10, 2, 2, FcVec3[float64](x: 0.0, y: 0.0, z: 0.0), FcVec3[float64](x: 1.0, y: 0.2, z: 0.2)
    )
    rasterizeFcBubbleCloudToAcousticGrid(
      g,
      @[FcVec3[float64](x: 0.45, y: 0.05, z: 0.05), FcVec3[float64](x: 0.55, y: 0.05, z: 0.05)],
      @[0.01, 0.01], @[1e-4, 1e-4]
    )
    let (tau, tr, zP) = ddaFcAcousticPath(
      g, FcVec3[float64](x: 0.0, y: 0.05, z: 0.05), FcVec3[float64](x: 1.0, y: 0.05, z: 0.05),
      1482.0, 998.2,
      proc(aV, r0: float64): tuple[cPhase, alphaAtt, zProbe: float64] {.noSideEffect, gcsafe.} =
        (200.0, 5.0, 998.2 * 200.0)
    )
    let tauExp = 0.8 / 1482.0 + 0.2 / 200.0
    check abs(tau - tauExp) < 1e-12
    check abs(tr - exp(-5.0 * 0.2)) < 1e-12
    check abs(zP - 998.2 * 1482.0) < 1e-9

suite "Slice 36 Multi-Band Causal Acoustic DDA (v1.19.0)":
  test "single-pass multi-band DDA matches per-band analytical attenuation":
    var cache: FcAcousticBandVoxelCache[float64]
    ensureFcAcousticBandVoxelCache(cache, 4, 4, 4, 3, FcVec3[float64](x: 0.0, y: 0.0, z: 0.0), FcVec3[float64](x: 1.0, y: 1.0, z: 1.0))
    for cid in 0 ..< 64:
      cache.cellActive[cid] = 1'u8
      for b in 0 ..< 3:
        cache.cArrBand[cid * 3 + b] = [1482.0, 500.0, 1482.0][b]
        cache.alphaBand[cid * 3 + b] = [0.5, 10.0, 0.0][b]
        cache.zBand[cid * 3 + b] = 1.48e6
    var res: FcMultiBandPathResult
    ddaFcAcousticPathMultiBand(cache, 1482.0, 998.2, FcVec3[float64](x: 0.0, y: 0.5, z: 0.5), FcVec3[float64](x: 1.0, y: 0.5, z: 0.5), res)
    check res.nBands == 3
    check abs(res.ampTrans[0] - exp(-0.5)) < 1e-12
    check abs(res.ampTrans[1] - exp(-10.0)) < 1e-12
    check abs(res.ampTrans[2] - 1.0) < 1e-12
    check abs(res.tauArr[1] - 1.0 / 500.0) < 1e-12

  test "Slice 37 mean cloud band attenuation & multi-segment folded DDA (v1.20.0)":
    var cache: FcAcousticBandVoxelCache[float64]
    ensureFcAcousticBandVoxelCache(cache, 4, 4, 4, 2, fcVec3(0.0, 0.0, 0.0), fcVec3(4.0, 4.0, 4.0))
    for cid in 0 ..< 64:
      cache.cellActive[cid] = 1'u8
      cache.cArrBand[cid * 2 + 0] = 1500.0
      cache.cArrBand[cid * 2 + 1] = 1200.0
      cache.alphaBand[cid * 2 + 0] = 0.5
      cache.alphaBand[cid * 2 + 1] = 2.0
      cache.zBand[cid * 2 + 0] = 1.5e6
      cache.zBand[cid * 2 + 1] = 1.2e6
    var mArr: array[2, float64]
    computeMeanFcCloudBandAttenuation(cache, mArr)
    check abs(mArr[0] - 1.0) < 1e-12
    check abs(mArr[1] - 4.0) < 1e-12
    let pts = [fcVec3(1.0, 1.0, 2.0), fcVec3(2.0, 0.0, 2.0), fcVec3(3.0, 1.0, 2.0)]
    var res: FcMultiBandPathResult
    ddaFcAcousticPathMultiSegment(cache, 1500.0, 1000.0, pts, 3, res)
    let expectedDist = 2.0 * sqrt(2.0)
    check abs(res.optDepth[0] - 0.5 * expectedDist) < 1e-9
    check abs(res.optDepth[1] - 2.0 * expectedDist) < 1e-9
    check abs(res.tauArr[0] - expectedDist / 1500.0) < 1e-9
    check abs(res.zProbe[1] - 1.2e6) < 1e-9

  test "v1.22.0 computeMeanFcCloudBandAttenuationArrays parity (f64 & f32, active/inactive, empty)":
    var cache64: FcAcousticBandVoxelCache[float64]
    ensureFcAcousticBandVoxelCache(cache64, 2, 2, 2, 3, fcVec3(0.0, 0.0, 0.0), fcVec3(2.0, 2.0, 2.0))
    for cid in 0 ..< 8:
      cache64.cellActive[cid] = if (cid and 1) == 0: 1'u8 else: 0'u8
      cache64.alphaBand[cid * 3 + 0] = 0.5 * float64(cid + 1)
      cache64.alphaBand[cid * 3 + 1] = -1.0 # clamped to 0
      cache64.alphaBand[cid * 3 + 2] = 2.0
    var mRef, mArr: array[3, float64]
    computeMeanFcCloudBandAttenuation(cache64, mRef)
    computeMeanFcCloudBandAttenuationArrays(
      cache64.nx, cache64.ny, cache64.nz, cache64.nBands,
      cache64.cellActive, cache64.alphaBand, mArr,
    )
    for b in 0 ..< 3:
      check mRef[b] == mArr[b]
    check abs(mArr[1]) == 0.0
    check abs(mArr[2] - 2.0) < 1e-14 # 4 active / 8 cells * 2.0 * 2 = 2.0
    var cache32: FcAcousticBandVoxelCache[float32]
    ensureFcAcousticBandVoxelCache(cache32, 2, 2, 2, 2, fcVec3(0'f32, 0'f32, 0'f32), fcVec3(2'f32, 2'f32, 2'f32))
    for cid in 0 ..< 8:
      cache32.cellActive[cid] = 1'u8
      cache32.alphaBand[cid * 2 + 0] = 1.25'f32
      cache32.alphaBand[cid * 2 + 1] = 0.75'f32
    var m32: array[2, float64]
    computeMeanFcCloudBandAttenuationArrays(
      cache32.nx, cache32.ny, cache32.nz, cache32.nBands,
      cache32.cellActive, cache32.alphaBand, m32,
    )
    check abs(m32[0] - 2.5) < 1e-12 and abs(m32[1] - 1.5) < 1e-12
    var emptyAct: seq[uint8] = @[]
    var emptyAlpha: seq[float64] = @[]
    m32 = [9.0, 9.0]
    computeMeanFcCloudBandAttenuationArrays(0, 0, 0, 2, emptyAct, emptyAlpha, m32)
    check m32[0] == 0.0 and m32[1] == 0.0
