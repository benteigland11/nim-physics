import std/[unittest, math]
import ../src/snh_xpbd_lib

proc runSnhSuite[T: SomeFloat]() =
  test "Kuhn 5-tet mesh volume and rest-state zero drift":
    let mesh = buildKuhnBoxTetMesh[T](2, 2, 2, vec3(T(1), T(1), T(1)))
    check mesh.tets.len == 40
    let (mu, lam, gamma) = lameParams(T(1e5), T(0.3))
    var elems: seq[TetElement[T]] = @[]
    var totalV = T(0)
    for t in mesh.tets:
      let el = initTetElement(mesh.verts, t, mu, lam)
      totalV += el.restVol
      elems.add el
    check abs(totalV - T(1)) < T(1e-5)

    var pos = mesh.verts
    var invM = newSeq[T](pos.len)
    for i in 0 ..< invM.len: invM[i] = T(1)
    let h = T(1.0 / 600.0)
    for _ in 0 ..< 100:
      for el in elems:
        solveSnhCoupled(pos, invM, el, gamma, h)
    var maxDrift = T(0)
    for i in 0 ..< pos.len:
      let d = sqrt(lengthSq(pos[i] - mesh.verts[i]))
      if d > maxDrift: maxDrift = d
    when T is float64:
      check maxDrift < 1e-14
    else:
      check maxDrift < 1e-6'f32

  test "Inversion recovery from -2*V0":
    let restVerts = @[
      vec3(T(0), T(0), T(0)),
      vec3(T(1), T(0), T(0)),
      vec3(T(0), T(1), T(0)),
      vec3(T(0), T(0), T(1)),
    ]
    let (mu, lam, gamma) = lameParams(T(1e5), T(0.35))
    let el = initTetElement(restVerts, [0'i32, 1'i32, 2'i32, 3'i32], mu, lam)
    var pos = restVerts
    pos[3] = vec3(T(0), T(0), T(-2))
    let invM = @[T(1), T(1), T(1), T(1)]
    let h = T(1.0 / 600.0)
    for _ in 0 ..< 100:
      solveSnhCoupled(pos, invM, el, gamma, h)
    let volRatio = tetVolume(pos[0], pos[1], pos[2], pos[3]) / el.restVol
    check volRatio > T(0.99)

  test "Slice 26 invStiffScale=1000 micro-tet f32-safe determinant & evalSnhRefEnergy":
    let m = buildKuhnBoxTetMesh[T](1, 1, 1, vec3(T(1e-3), T(1e-3), T(1e-3)))
    let (mu, lam, gamma) = lameParams(T(100), T(0.35))
    var tets: seq[TetElement[T]]
    for ti in m.tets:
      tets.add initTetElement(m.verts, ti, mu, lam)
    var pos = m.verts
    check evalSnhRefEnergy(pos, tets, mu, lam, gamma) <= T(1e-12)
    pos[1].x += T(2e-4)
    check evalSnhRefEnergy(pos, tets, mu, lam, gamma) > T(0)
    var invM = newSeq[T](pos.len)
    for i in 0 ..< invM.len: invM[i] = T(1e3)
    for tet in tets:
      solveSnhCoupled(pos, invM, tet, gamma, T(1.0 / 600.0), invStiffScale = T(1000))
    for p in pos:
      check classify(p.x) notin {fcNan, fcInf, fcNegInf}
      check classify(p.y) notin {fcNan, fcInf, fcNegInf}
      check classify(p.z) notin {fcNan, fcInf, fcNegInf}

suite "SNH XPBD float32":
  runSnhSuite[float32]()

suite "SNH XPBD float64":
  runSnhSuite[float64]()

  test "Slice 27: active invThermalStretch free expansion & computeSnhStrainSummary":
    let m = buildKuhnBoxTetMesh[float64](1, 1, 1, vec3(1.0, 1.0, 1.0))
    let (mu0, lam0, gamma) = lameParams(2e5, 0.3)
    var pos = m.verts
    var invM = newSeq[float64](pos.len)
    for i in 0 ..< invM.len: invM[i] = 1.0
    var tets: seq[TetElement[float64]]
    for ti in m.tets: tets.add initTetElement(pos, ti, mu0, lam0)
    let sum0 = computeSnhStrainSummary(pos, tets)
    check abs(sum0.totalVol - 1.0) < 1e-12
    check abs(sum0.sumVolDF) < 1e-12 and abs(sum0.sumVolDJ1) < 1e-12
    let theta = 1.1
    var vel = newSeq[Vec3[float64]](pos.len)
    var prev = pos
    let h = 0.002
    for _ in 0 ..< 250:
      for i in 0 ..< pos.len:
        prev[i] = pos[i]
        pos[i] = pos[i] + vel[i] * h
      for _ in 0 ..< 4:
        for t in 0 ..< tets.len:
          solveSnhCoupled(pos, invM, tets[t], gamma, h, 1.0, 1.0 / theta)
      for i in 0 ..< pos.len:
        vel[i] = (pos[i] - prev[i]) * (1.0 / h) * 0.85
    let sum1 = computeSnhStrainSummary(pos, tets)
    check abs((sum1.sumVolDJ1 + sum1.totalVol) - theta * theta * theta) < 1e-4
