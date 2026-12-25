import std/strformat
import convex_fracture3d_lib

proc main() =
  let blockPoly = makeBoxPolyhedron(cfVec3(1.0'f64, 0.5'f64, 0.25'f64))
  var cfg = defaultVoronoiConfig[float64](fragmentCount = 12, seed = 2026'u64, density = 2400.0)
  cfg.seedMode = cfsmImpactRadial
  cfg.impactLocal = cfVec3(0.85, 0.0, 0.0)

  let res = voronoiFracturePolyhedron(blockPoly, cfg)
  let eReq = griffithSurfaceEnergy(80.0, res.crackArea)
  let eAvail = availableImpactEnergy(400.0, 12.0, res.totalMass, 0.2)

  echo fmt"Fragments: {res.fragments.len}, totalMass: {res.totalMass:.3f} kg, crackArea: {res.crackArea:.3f} m^2"
  echo fmt"Griffith energy required: {eReq:.2f} J, available impact energy: {eAvail:.2f} J"

main()
