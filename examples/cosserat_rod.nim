## Example 5: 3D Lie-Theoretic XPBD Cosserat Cantilever Rod Under Gravity
import std/[math, strformat]
import nim_physics

proc main() =
  var cfg = defaultSolverConfig[float64]()
  cfg.substeps = 4
  var w = initWorld[float64](cfg = cfg)

  let nSeg = 16
  let L = 1.0
  let r = 0.02
  let rho = 1200.0
  let E = 5.0e6
  let nu = 0.35

  var rod = initStraightRod[float64](nSeg, L, r, rho, E, nu, iterations = 24, damping = 1.5)
  rod.clampNode(0)
  let rIdx = w.addCosseratRod(rod)

  let dt = 1.0 / 60.0
  for _ in 0 ..< 180:
    w.step(dt)

  let restSegLen = L / float64(nSeg)
  var maxStretchErr = 0.0
  var allFinite = true
  for i in 0 .. nSeg:
    let p = w.cosseratRods[rIdx].nodePos(i)
    if classify(p.x) in {fcNan, fcInf, fcNegInf} or
       classify(p.y) in {fcNan, fcInf, fcNegInf} or
       classify(p.z) in {fcNan, fcInf, fcNegInf}:
      allFinite = false
    if i > 0:
      let pPrev = w.cosseratRods[rIdx].nodePos(i - 1)
      let segLen = length(p - pPrev)
      let err = abs(segLen - restSegLen) / restSegLen
      if err > maxStretchErr: maxStretchErr = err

  let yTip = w.cosseratRods[rIdx].nodePos(nSeg).y
  doAssert allFinite, "Non-finite Cosserat rod node detected"
  doAssert yTip >= -1.00 and yTip <= -0.50, "Unexpected cantilever yTip=" & $yTip
  doAssert maxStretchErr < 0.01, "Excessive stretch error: " & $(maxStretchErr * 100.0) & "%"

  echo fmt"[cosserat_rod] PASS: yTip={yTip:.5f} m, maxStretchErr={maxStretchErr * 100.0:.4f}%, finite={allFinite}"

main()
