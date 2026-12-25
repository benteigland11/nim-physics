import std/[unittest, math, algorithm]
import convex_fracture3d_lib

suite "universal-convex-fracture3d-nim":
  test "exact half-space clipping, Euler chi = 2, and degenerate cuts (f64 & f32)":
    template runClipChecks(T: typedesc) =
      let box = makeBoxPolyhedron(cfVec3(T(1), T(1), T(1)))
      check polyEulerCharacteristic(box) == 2
      let p0 = polyMassProperties(box, T(1))
      check abs(p0.volume - T(8)) <= (when T is float32: T(1e-5) else: T(1e-13))

      # Axis-aligned half cut -> volume = 4
      let half = clipHalfSpace(box, cfVec3(T(1), T(0), T(0)), T(0))
      check polyEulerCharacteristic(half) == 2
      check abs(polyMassProperties(half, T(1)).volume - T(4)) <= (when T is float32: T(1e-5) else: T(1e-13))

      # Diagonal cut passing exactly through opposite edges (x + y <= 0) -> volume = 4
      let diagEdge = clipHalfSpace(box, cfVec3(T(1), T(1), T(0)), T(0))
      check polyEulerCharacteristic(diagEdge) == 2
      check abs(polyMassProperties(diagEdge, T(1)).volume - T(4)) <= (when T is float32: T(1e-5) else: T(1e-13))

      # Diagonal corner cut passing through 3 vertices (x + y + z <= 1) -> removes corner tet of vol 8/6 = 4/3
      let cornerCut = clipHalfSpace(box, cfVec3(T(1), T(1), T(1)), T(1))
      check polyEulerCharacteristic(cornerCut) == 2
      let expectedVol = T(8) - T(4) / T(3)
      check abs(polyMassProperties(cornerCut, T(1)).volume - expectedVol) <= (when T is float32: T(1e-5) else: T(1e-13))

      # Coplanar face cut (x <= 1) leaves box unchanged
      let coplanar = clipHalfSpace(box, cfVec3(T(1), T(0), T(0)), T(1))
      check polyEulerCharacteristic(coplanar) == 2
      check abs(polyMassProperties(coplanar, T(1)).volume - T(8)) <= (when T is float32: T(1e-5) else: T(1e-13))

    runClipChecks(float64)
    runClipChecks(float32)

  test "bounded Voronoi tessellation preserves volume, CoM, Steiner inertia, and chi = 2":
    template runVoronoiChecks(T: typedesc) =
      let box = makeBoxPolyhedron(cfVec3(T(1.0), T(0.6), T(0.4)))
      let parentProps = polyMassProperties(box, T(2500))
      let tol = when T is float32: T(1e-4) else: T(1e-12)

      for k in [2, 8, 16, 32]:
        var cfg = defaultVoronoiConfig[T](fragmentCount = k, seed = uint64(100 + k), density = T(2500))
        cfg.seedMode = cfsmUniform
        let res = voronoiFracturePolyhedron(box, cfg)
        check res.fragments.len == k
        check abs(res.totalVolume - parentProps.volume) <= tol * parentProps.volume
        check abs(res.totalMass - parentProps.mass) <= tol * parentProps.mass
        check res.crackArea > T(0)

        var comSum = cfZeroVec3[T]()
        var iSteiner: array[9, T]
        for frag in res.fragments:
          check polyEulerCharacteristic(frag.poly) == 2
          comSum = comSum + frag.localCom * frag.mass
          # Rotate principal inertia back to parent frame + parallel-axis term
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
              var iLocal = T(0)
              for c in 0 ..< 3:
                let va = if a == 0: cols[c].x elif a == 1: cols[c].y else: cols[c].z
                let vb = if b == 0: cols[c].x elif b == 1: cols[c].y else: cols[c].z
                iLocal += lam[c] * va * vb
              let ra = if a == 0: r.x elif a == 1: r.y else: r.z
              let rb = if b == 0: r.x elif b == 1: r.y else: r.z
              let delta = if a == b: T(1) else: T(0)
              iSteiner[a * 3 + b] += iLocal + frag.mass * (r2 * delta - ra * rb)

        let comErr = cfLength(comSum * (T(1) / res.totalMass) - parentProps.com)
        check comErr <= tol
        var maxIErr = T(0)
        for idx in 0 ..< 9:
          maxIErr = max(maxIErr, abs(iSteiner[idx] - parentProps.inertiaCom[idx]))
        check maxIErr <= tol * (parentProps.inertiaCom[0] + parentProps.inertiaCom[4] + parentProps.inertiaCom[8])

    runVoronoiChecks(float64)
    runVoronoiChecks(float32)

  test "impact-radial seeding clusters finer fragments near impact & plane-slice splits cleanly":
    let box = makeBoxPolyhedron(cfVec3(1.0'f64, 1.0'f64, 0.5'f64))
    var cfg = defaultVoronoiConfig[float64](fragmentCount = 16, seed = 42'u64, density = 2500.0)
    cfg.seedMode = cfsmImpactRadial
    cfg.impactLocal = cfVec3(0.95, 0.0, 0.0)
    cfg.radialPower = 2.0
    cfg.radialFraction = 0.75
    let res = voronoiFracturePolyhedron(box, cfg)
    check res.fragments.len == 16

    var byDist: seq[tuple[d: float64, vol: float64]] = @[]
    for frag in res.fragments:
      byDist.add((d: cfLength(frag.localCom - cfg.impactLocal), vol: frag.volume))
    byDist.sort(proc(a, b: tuple[d: float64, vol: float64]): int = cmp(a.d, b.d))
    var nearVol = 0.0
    var farVol = 0.0
    for i in 0 ..< 4:
      nearVol += byDist[i].vol
      farVol += byDist[byDist.len - 1 - i].vol
    check farVol / nearVol >= 3.0

    # Plane-slice mode
    var pCfg = defaultVoronoiConfig[float64](fragmentCount = 2, seed = 1'u64, density = 1000.0)
    pCfg.seedMode = cfsmPlaneSlice
    pCfg.impactLocal = cfVec3(0.0, 0.0, 0.0)
    pCfg.sliceNormal = cfVec3(0.0, 1.0, 0.0)
    let pRes = voronoiFracturePolyhedron(box, pCfg)
    check pRes.fragments.len == 2
    check abs(pRes.fragments[0].volume - 2.0) < 1e-12
    check abs(pRes.fragments[1].volume - 2.0) < 1e-12

  test "zero-momentum 6-DoF blast projection & Griffith energy":
    let masses = @[1.2'f64, 0.8, 1.5, 0.6, 2.1, 0.9, 1.1, 0.7]
    let relPos = @[
      cfVec3( 0.4,  0.2,  0.1), cfVec3(-0.3,  0.5, -0.2),
      cfVec3( 0.1, -0.4,  0.3), cfVec3(-0.5, -0.1, -0.4),
      cfVec3( 0.2,  0.3, -0.5), cfVec3(-0.2, -0.6,  0.2),
      cfVec3( 0.6, -0.2, -0.1), cfVec3(-0.4,  0.1,  0.5),
    ]
    var rawVel = newSeq[CfVec3[float64]](masses.len)
    for i in 0 ..< masses.len:
      rawVel[i] = relPos[i] * 5.0 + cfVec3(1.5, -0.8, 0.4)

    let blast = projectZeroMomentumBlast(masses, relPos, rawVel, maxBlastEnergy = 50.0)
    var pNet = cfZeroVec3[float64]()
    var lNet = cfZeroVec3[float64]()
    var ke = 0.0
    var rMean = cfZeroVec3[float64]()
    var mTot = 0.0
    for i in 0 ..< masses.len:
      mTot += masses[i]
      rMean = rMean + relPos[i] * masses[i]
    rMean = rMean * (1.0 / mTot)
    for i in 0 ..< masses.len:
      pNet = pNet + blast[i] * masses[i]
      lNet = lNet + cfCross(relPos[i] - rMean, blast[i]) * masses[i]
      ke += 0.5 * masses[i] * cfLengthSq(blast[i])
    check cfLength(pNet) <= 1e-13
    check cfLength(lNet) <= 1e-13
    check ke > 0.0 and ke <= 50.0 + 1e-12

    check abs(griffithSurfaceEnergy(80.0, 2.5) - 200.0) < 1e-12
    check abs(availableImpactEnergy(100.0, 10.0, 50.0, 0.25) - 400.0) < 1e-12
