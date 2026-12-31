## Example: thermal brake — a steel block slides to rest on a cast-iron plate, the friction work
## becomes heat, then both cool by contact conduction, convection and radiation (Build Slice 78).
import std/strformat
import nim_physics

proc main() =
  var w = initWorld[float64]()
  let plate = w.createStaticBox(vec3(20.0, 0.5, 20.0), vec3(0.0, -0.5, 0.0), friction = 0.6)
  let pad = w.createBoxBody(vec3(0.05, 0.05, 0.05), vec3(0.0, 0.05, 0.0), mass = 2.0, friction = 0.6)
  for _ in 0 ..< 120: w.step(1.0 / 60.0)          # settle before the brake event
  var steel = defaultThermalMaterial[float64]()
  var iron = defaultThermalMaterial[float64]()
  iron.heatCapacity = 460.0; iron.conductivity = 52.0; iron.density = 7200.0; iron.emissivity = 0.6
  w.setThermal(pad, steel, 293.15)
  w.setThermal(plate, iron, 293.15)              # static: a fixed-temperature heat sink
  w.setThermalEnvironment(293.15)
  doAssert w.biotNumber(pad) < 0.1, "lumped model needs Bi < 0.1"
  let e0 = w.thermalEnergy()
  discard w.setBodyLinVel(pad, vec3(10.0, 0.0, 0.0))
  var peak = 0.0
  for _ in 0 ..< 600:
    w.step(1.0 / 60.0)
    peak = max(peak, w.temperature(pad))
  let l = w.thermalLedger()
  let rhs = l.dissipationHeat + l.externalHeat - l.convectionLoss - l.radiationLoss - l.reservoirHeat
  doAssert abs((w.thermalEnergy() - e0) - rhs) < 1e-9 * e0, "heat ledger must close"
  doAssert abs(l.dissipationHeat - 0.5 * 2.0 * 10.0 * 10.0) < 1e-3 * 100.0
  echo &"[thermal_brake] PASS: friction heat {l.dissipationHeat:.3f} J (1/2 m v^2 = 100 J), pad peak {peak - 273.15:.3f} C, " &
       &"now {w.temperature(pad) - 273.15:.3f} C; into plate {l.reservoirHeat:.3f} J, convection {l.convectionLoss:.4f} J, radiation {l.radiationLoss:.4f} J"

main()
