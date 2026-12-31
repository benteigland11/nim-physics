import std/[unittest, math]
import thermal_network_lib

proc cooling[T: SomeFloat](dt: T): T =
  var nodes = @[HeatNode[T](capacity: T(10), temperature: T(400), convectionHA: T(2))]
  var s: HeatScratch[T]
  let tau = T(10) / T(2)
  var t = T(0)
  var worst = T(0)
  while t < T(5) * tau:
    discard solveImplicitHeat(nodes, newSeq[HeatEdge[T]](), T(300), dt, T(1e-12), 50, s)
    t += dt
    worst = max(worst, abs(nodes[0].temperature - lumpedCooling(T(400), T(300), tau, t)) / T(100))
  worst

suite "thermal network":
  test "backward-Euler cooling converges to the closed form (f64, f32)":
    let e1 = cooling[float64](0.1)
    let e2 = cooling[float64](0.05)
    check e1 < 1e-2
    check e2 < e1 * 0.6       # first order
    check cooling[float32](0.1'f32) < 1.1e-2

  test "two-body equilibrium and exact energy ledger":
    var nodes = @[HeatNode[float64](capacity: 2.0, temperature: 500.0),
                  HeatNode[float64](capacity: 6.0, temperature: 300.0)]
    let edges = @[HeatEdge[float64](a: 0, b: 1, conductance: 0.5)]
    var s: HeatScratch[float64]
    let e0 = 2.0 * 500.0 + 6.0 * 300.0
    for _ in 0 ..< 2000:
      let st = solveImplicitHeat(nodes, edges, 300.0, 0.1, 1e-14, 50, s)
      check st.converged
      check nodes[0].temperature >= nodes[1].temperature - 1e-9
    let e1 = 2.0 * nodes[0].temperature + 6.0 * nodes[1].temperature
    check abs(e1 - e0) / e0 < 1e-12
    check abs(nodes[0].temperature - twoBodyEquilibrium(2.0, 500.0, 6.0, 300.0)) < 1e-9

  test "sources, losses and reservoir close the ledger":
    var nodes = @[HeatNode[float64](capacity: 1.0, temperature: 350.0, convectionHA: 0.3, radiationEpsA: 0.01, source: 5.0),
                  HeatNode[float64](capacity: 3.0, temperature: 320.0, radiationEpsA: 0.02),
                  HeatNode[float64](temperature: 290.0, reservoir: true)]
    let edges = @[HeatEdge[float64](a: 0, b: 1, conductance: 2.0), HeatEdge[float64](a: 1, b: 2, conductance: 0.7)]
    var s: HeatScratch[float64]
    let before = 1.0 * 350.0 + 3.0 * 320.0
    let st = solveImplicitHeat(nodes, edges, 295.0, 0.05, 1e-14, 50, s)
    let after = 1.0 * nodes[0].temperature + 3.0 * nodes[1].temperature
    check abs((after - before) - (st.sourceHeat - st.convectionLoss - st.radiationLoss - st.reservoirHeat)) < 1e-10
    check nodes[2].temperature == 290.0
    check nodes[0].source == 0.0

  test "stiff chain: CG converges and stays within bounds":
    var nodes = newSeq[HeatNode[float64]](100)
    for i in 0 ..< nodes.len: nodes[i] = HeatNode[float64](capacity: 1e-3, temperature: (if i == 0: 1000.0 else: 300.0))
    var edges: seq[HeatEdge[float64]]
    for i in 0 ..< 99: edges.add HeatEdge[float64](a: int32(i), b: int32(i + 1), conductance: 8.0)
    var s: HeatScratch[float64]
    let st = solveImplicitHeat(nodes, edges, 300.0, 1.0 / 60.0, 1e-12, 500, s)
    check st.converged
    check st.iterations <= 200
    for n in nodes: check n.temperature >= 300.0 - 1e-6 and n.temperature <= 1000.0 + 1e-6

  test "contact helpers":
    check abs(effusivitySplit(3.0, 1.0) - 0.75) < 1e-15
    check effusivitySplit(0.0, 0.0) == 0.5
    let es = 200e9 / (2.0 * 0.91)
    check effectiveCurvatureRadius(1.0 / 0.01, 0.0, 0.5) == 0.01
    check effectiveCurvatureRadius(0.0, 0.0, 0.5) == 0.5
    let a = hertzSpotRadius(10.0, 0.01, es)
    check abs(a - cbrt(3.0 * 10.0 * 0.01 / (4.0 * es))) < 1e-18
    check hertzSpotRadius(-1.0, 0.01, es) == 0.0
    check abs(constrictionConductance(1e-4, 400.0, 400.0) - 0.08) < 1e-15
    check biotNumber(10.0, 0.01, 400.0) < 0.1

  test "radiative cooling matches the closed form to first order":
    proc run(dt: float64): float64 =
      var nodes = @[HeatNode[float64](capacity: 5.0, temperature: 1200.0, radiationEpsA: 0.01)]
      var s: HeatScratch[float64]
      var t = 0.0
      while t < 600.0 - 1e-9:
        discard solveImplicitHeat(nodes, newSeq[HeatEdge[float64]](), 0.0, dt, 1e-14, 20, s)
        t += dt
      abs(nodes[0].temperature - radiativeCooling(1200.0, 5.0, 0.01, 600.0)) / radiativeCooling(1200.0, 5.0, 0.01, 600.0)
    let e1 = run(1.0)
    let e2 = run(0.5)
    check e1 < 1e-2
    check e2 < e1 * 0.6
