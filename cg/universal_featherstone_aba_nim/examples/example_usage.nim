import std/[math, strformat]
import featherstone_aba_lib

proc main() =
  var tree = initAbaTree[float64](floatingBase = false)
  let iRod = fMat3FromCols(
    fVec3(0.0835, 0.0, 0.0),
    fVec3(0.0, 0.001, 0.0),
    fVec3(0.0, 0.0, 0.0835),
  )
  let p0 = tree.addLink(defaultAbaLinkDef[float64](-1'i32, ajRevolute, 1.0, iRod, com = fVec3(0.0, -0.5, 0.0)))
  discard tree.addLink(defaultAbaLinkDef[float64](p0, ajRevolute, 1.0, iRod,
    xTree = SpatialTransform[float64](E: identityFMat3[float64](), r: fVec3(0.0, -1.0, 0.0)),
    com = fVec3(0.0, -0.5, 0.0)))
  tree.finalizeTree()
  tree.q[0] = 1.0
  tree.q[1] = -0.5

  let gravity = fVec3(0.0, -9.81, 0.0)
  let e0 = block:
    let em = computeEnergyAndMomentum(tree, gravity); em.ke + em.pe
  for _ in 0 ..< 240:
    stepRk4(tree, gravity, 1.0 / 240.0)
  let em1 = computeEnergyAndMomentum(tree, gravity)
  let relDrift = abs((em1.ke + em1.pe) - e0) / max(abs(e0), 1.0)
  echo fmt"Double pendulum 1.0s RK4: q=({tree.q[0]:.4f}, {tree.q[1]:.4f}) relEnergyDrift={relDrift:.3e}"

main()
