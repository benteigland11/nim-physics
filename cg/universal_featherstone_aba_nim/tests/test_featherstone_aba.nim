import std/[unittest, math]
import featherstone_aba_lib

func boxI[T: SomeFloat](mass, hx, hy, hz: T): FMat3[T] =
  let sx = T(2) * hx; let sy = T(2) * hy; let sz = T(2) * hz
  fMat3FromCols(
    fVec3(mass * (sy * sy + sz * sz) / T(12), T(0), T(0)),
    fVec3(T(0), mass * (sx * sx + sz * sz) / T(12), T(0)),
    fVec3(T(0), T(0), mass * (sx * sx + sy * sy) / T(12)),
  )

proc runSuite[T: SomeFloat](label: string) =
  let tol = when T is float64: T(1e-13) else: T(1e-5)

  suite "Featherstone ABA (" & label & ")":
    test "ABA <-> RNEA exact inverse (fixed & floating)":
      let g = fVec3(T(0), T(-9.81), T(0))
      for floating in [false, true]:
        var tree = initAbaTree[T](floatingBase = floating, basePos = fVec3(T(0.2), T(-0.1), T(0.3)))
        let r0 = tree.addLink(defaultAbaLinkDef[T](-1'i32, if floating: ajFixed else: ajRevolute, T(2.0), boxI(T(2.0), T(0.2), T(0.2), T(0.2))))
        let r1 = tree.addLink(defaultAbaLinkDef[T](r0, ajSpherical, T(1.2), boxI(T(1.2), T(0.15), T(0.1), T(0.1)),
          xTree = SpatialTransform[T](E: identityFMat3[T](), r: fVec3(T(0.4), T(0), T(0))), com = fVec3(T(0.15), T(0), T(0))))
        discard tree.addLink(defaultAbaLinkDef[T](r1, ajPrismatic, T(0.9), boxI(T(0.9), T(0.1), T(0.1), T(0.1)),
          xTree = SpatialTransform[T](E: identityFMat3[T](), r: fVec3(T(0.3), T(0), T(0))), axis = fVec3(T(1), T(0), T(0))))
        tree.finalizeTree()
        if floating:
          tree.baseVel = spatialVec(fVec3(T(0.2), T(-0.3), T(0.4)), fVec3(T(0.5), T(-0.1), T(0.2)))
        for j in 0 ..< tree.nV:
          tree.dq[j] = T(0.2) * T(j + 1) - T(0.3)
          tree.tau[j] = T(0.7) * sin(T(j + 1))
        var bAcc = zeroSpatialVec[T]()
        var ddq = newSeq[T](tree.nV)
        computeAba(tree, g, bAcc, ddq)
        var bForce = zeroSpatialVec[T]()
        var tauRec = newSeq[T](tree.nV)
        computeRnea(tree, g, bAcc, ddq, bForce, tauRec)
        for j in 0 ..< tree.nV:
          check abs(tauRec[j] - tree.tau[j]) <= tol
        if floating:
          check max(length(bForce.ang), length(bForce.lin)) <= tol

    test "Double pendulum RK4 energy conservation":
      var tree = initAbaTree[T](floatingBase = false)
      let iRod = boxI(T(1.0), T(0.05), T(0.5), T(0.05))
      let p0 = tree.addLink(defaultAbaLinkDef[T](-1'i32, ajRevolute, T(1.0), iRod, com = fVec3(T(0), T(-0.5), T(0))))
      discard tree.addLink(defaultAbaLinkDef[T](p0, ajRevolute, T(1.0), iRod,
        xTree = SpatialTransform[T](E: identityFMat3[T](), r: fVec3(T(0), T(-1.0), T(0))), com = fVec3(T(0), T(-0.5), T(0))))
      tree.finalizeTree()
      tree.q[0] = T(1.0); tree.q[1] = T(-0.6)
      let g = fVec3(T(0), T(-9.81), T(0))
      let e0 = block:
        let em = computeEnergyAndMomentum(tree, g); em.ke + em.pe
      for _ in 0 ..< 480: # 2 s at 240 Hz
        stepRk4(tree, g, T(1.0 / 240.0))
      let em1 = computeEnergyAndMomentum(tree, g)
      let relErr = abs((em1.ke + em1.pe) - e0) / max(abs(e0), T(1))
      let eTol = when T is float64: T(1e-7) else: T(5e-4)
      check relErr <= eTol

    test "Impulse propagation consistency":
      var tree = initAbaTree[T](floatingBase = true)
      let r0 = tree.addLink(defaultAbaLinkDef[T](-1'i32, ajFixed, T(3.0), boxI(T(3.0), T(0.2), T(0.2), T(0.2))))
      discard tree.addLink(defaultAbaLinkDef[T](r0, ajRevolute, T(1.0), boxI(T(1.0), T(0.2), T(0.1), T(0.1)),
        xTree = SpatialTransform[T](E: identityFMat3[T](), r: fVec3(T(0.4), T(0), T(0))), com = fVec3(T(0.2), T(0), T(0))))
      tree.finalizeTree()
      var bAcc = zeroSpatialVec[T]()
      var ddq = newSeq[T](tree.nV)
      computeAba(tree, zeroFVec3[T](), bAcc, ddq)
      let imp = spatialVec(fVec3(T(0.1), T(-0.2), T(0.3)), fVec3(T(0.5), T(1.0), T(-0.4)))
      let dvQuery = querySpatialImpulseResponse(tree, 1, imp)
      applyImpulseFullTree(tree, 1, imp)
      check length(tree.v[1].ang - dvQuery.ang) <= tol
      check length(tree.v[1].lin - dvQuery.lin) <= tol


    test "Zero-alloc RK4 bitwise identical to stepRk4":
      var tRef = initAbaTree[T](floatingBase = true)
      var tZero = initAbaTree[T](floatingBase = true)
      let iBox = boxI(T(1.5), T(0.1), T(0.1), T(0.1))
      for t in [addr tRef, addr tZero]:
        let r0 = t[].addLink(defaultAbaLinkDef[T](-1'i32, ajFixed, T(1.5), iBox))
        let r1 = t[].addLink(defaultAbaLinkDef[T](r0, ajRevolute, T(1.0), iBox,
          xTree = SpatialTransform[T](E: identityFMat3[T](), r: fVec3(T(0.3), T(0), T(0)))))
        discard t[].addLink(defaultAbaLinkDef[T](r1, ajSpherical, T(0.8), iBox,
          xTree = SpatialTransform[T](E: identityFMat3[T](), r: fVec3(T(0.3), T(0), T(0)))))
        t[].finalizeTree()
        t[].baseVel = spatialVec(fVec3(T(0.2), T(-0.3), T(0.4)), fVec3(T(0.5), T(-0.2), T(0.1)))
        t[].dq[0] = T(0.8); t[].dq[1] = T(-0.3); t[].dq[2] = T(0.5); t[].dq[3] = T(-0.2)
      var scratch: AbaRk4Scratch[T]
      let g = fVec3(T(0), T(-9.81), T(0))
      for _ in 0 ..< 20:
        stepRk4(tRef, g, T(1.0 / 240.0))
        stepRk4ZeroAlloc(tZero, g, T(1.0 / 240.0), scratch)
      check length(tRef.basePos - tZero.basePos) == T(0)
      for j in 0 ..< tRef.q.len: check tRef.q[j] == tZero.q[j]
      for j in 0 ..< tRef.dq.len: check tRef.dq[j] == tZero.dq[j]


    test "v1.2.0: layout-verified bridgeComputeAba/Rnea/PropagateUpSingle/QuerySpatialImpulseResponse parity":
      var tRef = initAbaTree[T](floatingBase = true)
      var tBr = initAbaTree[T](floatingBase = true)
      let iBox = boxI(T(2.0), T(0.15), T(0.12), T(0.1))
      for t in [addr tRef, addr tBr]:
        let r0 = t[].addLink(defaultAbaLinkDef[T](-1'i32, ajFixed, T(2.0), iBox))
        let r1 = t[].addLink(defaultAbaLinkDef[T](r0, ajRevolute, T(1.2), iBox,
          xTree = SpatialTransform[T](E: identityFMat3[T](), r: fVec3(T(0.35), T(0), T(0))),
          com = fVec3(T(0.15), T(0), T(0))))
        discard t[].addLink(defaultAbaLinkDef[T](r1, ajSpherical, T(0.9), iBox,
          xTree = SpatialTransform[T](E: identityFMat3[T](), r: fVec3(T(0.3), T(0), T(0)))))
        t[].finalizeTree()
        t[].baseVel = spatialVec(fVec3(T(0.1), T(-0.2), T(0.3)), fVec3(T(0.4), T(-0.1), T(0.2)))
        t[].dq[0] = T(0.5); t[].dq[1] = T(-0.3); t[].dq[2] = T(0.2); t[].dq[3] = T(0.1)
        t[].tau[0] = T(0.7); t[].tau[1] = T(-0.2); t[].tau[2] = T(0.4); t[].tau[3] = T(-0.1)
      let g = fVec3(T(0), T(-9.81), T(0))
      var bAccRef, bAccBr = zeroSpatialVec[T]()
      var ddqRef = newSeq[T](tRef.nV)
      var ddqBr = newSeq[T](tBr.nV)
      computeAba(tRef, g, bAccRef, ddqRef)
      bridgeComputeAba(tBr, g, bAccBr, ddqBr)
      check bAccRef == bAccBr
      check ddqRef == ddqBr
      var bWRef, bWBr = zeroSpatialVec[T]()
      var tauRef = newSeq[T](tRef.nV)
      var tauBr = newSeq[T](tBr.nV)
      computeRnea(tRef, g, bAccRef, ddqRef, bWRef, tauRef)
      bridgeComputeRnea(tBr, g, bAccBr, ddqBr, bWBr, tauBr)
      check bWRef == bWBr
      check tauRef == tauBr
      let imp = spatialVec(fVec3(T(0.1), T(-0.2), T(0.3)), fVec3(T(0.5), T(0.4), T(-0.3)))
      let dvRef = querySpatialImpulseResponse(tRef, 2, imp)
      let dvBr = bridgeQuerySpatialImpulseResponse(tBr, 2, imp)
      check dvRef == dvBr

runSuite[float32]("float32")
runSuite[float64]("float64")
