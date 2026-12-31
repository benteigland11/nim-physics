## Example: a hot item resting on a cooler item that sits on a fixed-temperature base.
import thermal_network_lib

var nodes = @[
  HeatNode[float64](capacity: 1.5, temperature: 450.0, convectionHA: 0.05, radiationEpsA: 0.002),
  HeatNode[float64](capacity: 4.0, temperature: 300.0, convectionHA: 0.1),
  HeatNode[float64](temperature: 295.0, reservoir: true)]
let a = hertzSpotRadius(20.0, effectiveCurvatureRadius(1.0 / 0.02, 0.0, 0.01), 1.0 / ((1.0 - 0.34 * 0.34) / 110e9 + (1.0 - 0.33 * 0.33) / 70e9))
let edges = @[
  HeatEdge[float64](a: 0, b: 1, conductance: constrictionConductance(a, 400.0, 237.0)),
  HeatEdge[float64](a: 1, b: 2, conductance: 0.5)]
var scratch: HeatScratch[float64]
let before = 1.5 * 450.0 + 4.0 * 300.0
var outflow = 0.0
for step in 0 ..< 600:
  let st = solveImplicitHeat(nodes, edges, 295.0, 0.5, 1e-12, 100, scratch)
  doAssert st.converged
  outflow += st.convectionLoss + st.radiationLoss + st.reservoirHeat
let after = 1.5 * nodes[0].temperature + 4.0 * nodes[1].temperature
doAssert abs((before - after) - outflow) < 1e-6 * before
echo "item temperatures after 300 s: ", nodes[0].temperature, " K, ", nodes[1].temperature, " K"
