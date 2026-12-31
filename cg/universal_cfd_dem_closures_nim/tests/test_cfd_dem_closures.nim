import std/[unittest, math]
import cfd_dem_closures_lib

type
  Chain = object
    weights: seq[float64]

func latticeActive(a: Chain; c: int): bool = c != 3
func latticeEdge(a: Chain; c, side: int): LatticeEdge[float64] =
  case side
  of 0:
    if c > 0 and c - 1 != 3:
      return LatticeEdge[float64](connected: true, neighbor: int32(c - 1), weight: a.weights[c - 1])
  of 1:
    if c < 2:
      return LatticeEdge[float64](connected: true, neighbor: int32(c + 1), weight: a.weights[c])
    if c == 2:
      return LatticeEdge[float64](connected: true, neighbor: -1, weight: a.weights[2])
  else: discard

proc closures[T: SomeFloat](tol: float64) =
  template near(a, b: untyped) =
    let got = float64(a)
    let want = float64(b)
    check abs(got - want) <= tol * abs(want)

  near(schillerNaumannCd(T(1)), 27.6)
  near(schillerNaumannCd(T(10)), 4.151065940489262)
  near(schillerNaumannCd(T(2000)), 0.44)
  near(schillerNaumannBeta(T(1000), T(0.001), T(0.0005), T(0.02)), 8.15059891450492e-06)
  near(diFeliceChi(T(1)), 3.488975896217073)
  near(diFeliceChi(T(100)), 3.1263770133200133)
  near(diFeliceForce(T(1000), T(0.001), T(0.0005), T(0.02), T(0.6)), 4.858896704276649e-07)
  near(gidaspowVolumetricBeta(T(1000), T(0.001), T(0.0005), T(0.02), T(0.45)), 441833.3333333334)
  near(gidaspowVolumetricBeta(T(1000), T(0.001), T(0.0005), T(0.02), T(0.9)), 15979.163774149663)
  near(gidaspowBeta(T(1000), T(0.001), T(0.0005), T(0.02), T(0.45)), 5.257804371632918e-05)
  near(gidaspowBeta(T(1000), T(0.001), T(0.0005), T(0.02), T(0.8)), 1.3840443647319542e-05)
  near(ergunPressureDrop(T(0.004), T(0.45), T(0.0005), T(1000), T(0.001), T(0.16)), 1328.8120713305898)
  near(wenYuUmf(T(2500), T(1000), T(0.001), T(0.0005), T(9.81)), 0.0021912781891524134)
  near(richardsonZakiN(T(0.1)), 4.65)
  near(richardsonZakiN(T(0.5)), 4.492453353111651)
  near(richardsonZakiN(T(10)), 3.4950442327868387)
  near(richardsonZakiN(T(600)), 2.4)

  # Zero-slip limits remain finite.
  for v in [diFeliceBeta(T(1000), T(0.001), T(0.0005), T(0), T(0.6)),
            gidaspowBeta(T(1000), T(0.001), T(0.0005), T(0), T(0.9)),
            schillerNaumannBeta(T(1000), T(0.001), T(0.0005), T(0))]:
    check v.classify == fcNormal and v > T(0)

  let umf = ergunUmf(T(2500), T(1000), T(0.001), T(0.0005), T(9.81), T(0.45))
  near(ergunPressureGradient(umf, T(0.45), T(0.0005), T(1000), T(0.001)),
       1500.0 * 9.81 * 0.55)

suite "closures":
  test "float64 reference values": closures[float64](1e-12)
  test "float32 reference values": closures[float32](1e-5)

suite "lattice transfer":
  test "weights sum to one and spread is the transpose":
    for periodic in [false, true]:
      let l = initRegularLattice([3, 4, 2], [periodic, periodic, periodic])
      var field = newSeq[float64](24)
      for i in 0 ..< field.len: field[i] = sin(float64(i) * 1.3) + 0.2
      for p in [[0.2, 1.7, 0.4], [-0.3, 3.8, 1.95], [2.0, 0.0, 1.0], [3.25, -4.5, 0.0]]:
        let s = trilinearWeights(l, p)
        var total = 0.0
        for w in s.weight:
          check w >= 0.0
          total += w
        check abs(total - 1.0) < 1e-14
        var spread = newSeq[float64](24)
        spreadLattice(s, 2.5, spread)
        var lhs = 0.0
        for i in 0 ..< field.len: lhs += spread[i] * field[i]
        check abs(lhs - 2.5 * sampleLattice(s, field)) < 1e-13

  test "linear field is reproduced":
    let l = initRegularLattice([4, 4, 4])
    var field = newSeq[float64](64)
    for k in 0 ..< 4:
      for j in 0 ..< 4:
        for i in 0 ..< 4:
          field[l.latticeIndex(i, j, k)] = 1.0 + 2.0 * float64(i) - float64(j) + 3.0 * float64(k)
    let s = trilinearWeights(l, [1.25, 2.5, 0.75])
    check abs(sampleLattice(s, field) - (1.0 + 2.5 - 2.5 + 2.25)) < 1e-14

  test "weighted laplacian extra operator":
    let a = Chain(weights: @[-0.5, -0.2, -0.4])
    let x = @[1.0, 2.0, 4.0, 9.0]
    var y = newSeq[float64](4)
    addWeightedLaplacianExtra(a, 4, x, y)
    check abs(y[0] - 0.5) < 1e-14
    check abs(y[1] - (-0.5 + 0.4)) < 1e-14
    check abs(y[2] - (-0.4 - 1.6)) < 1e-14
    check y[3] == 0.0
