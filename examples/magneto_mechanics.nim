## Runnable Example: 3D Magneto-Mechanics in PhysicsWorld[float64]
##
## Demonstrates three coupled electromagnetic & rigid-body phenomena:
##   1. Neodymium dipole spheres snapping together onto GJK/EPA contact
##   2. High-speed magnet braking & levitating over a thin copper sheet (Reitz-Saslow)
##   3. Maxwell anti-Helmholtz gradient coil launching a dipole with Newton-III chassis recoil

import std/strformat
import nim_physics

proc demoDipoleSnap() =
  echo "--- Demo 1: Neodymium Dipole Snap onto GJK/EPA Contact ---"
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.81, 0.0)
  cfg.substeps = 4
  var w = initWorld[float64](cfg = cfg)
  discard w.createStaticBox(vec3(5.0, 0.5, 5.0), vec3(0.0, -0.5, 0.0))

  let rad = 0.025
  let hA = w.createSphereBody(rad, vec3(-0.045, rad, 0.0), mass = 0.05, friction = 0.5, restitution = 0.05)
  let hB = w.createSphereBody(rad, vec3( 0.045, rad, 0.0), mass = 0.05, friction = 0.5, restitution = 0.05)
  discard w.addEmDipole(hA, vec3(1.5, 0.0, 0.0), softening = 0.005)
  discard w.addEmDipole(hB, vec3(1.5, 0.0, 0.0), softening = 0.005)

  let sep0 = length(w.bodyPos(hB) - w.bodyPos(hA))
  for _ in 0 ..< 120:
    w.step(1.0 / 120.0)
  let sep1 = length(w.bodyPos(hB) - w.bodyPos(hA))
  echo fmt"  Initial separation = {sep0:.4f} m -> Final snapped separation = {sep1:.4f} m (2R = {2.0 * rad:.4f} m)"
  doAssert sep1 < 2.15 * rad

proc demoCopperMaglevBraking() =
  echo "--- Demo 2: Copper-Sheet Maglev Braking & Levitation (Reitz-Saslow) ---"
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.81, 0.0)
  cfg.substeps = 4
  var w = initWorld[float64](cfg = cfg)

  let hMag = w.createSphereBody(0.015, vec3(0.0, 0.025, 0.0), mass = 0.05)
  discard w.setBodyLinVel(hMag, vec3(25.0, 0.0, 0.0))
  discard w.addEmDipole(hMag, vec3(0.0, 3.0, 0.0))
  # 2 mm copper sheet: v0 = 2 / (mu0 * sigma * d) ~ 13.72 m/s
  discard w.addEmConductingSheet(zeroVec3[float64](), vec3(0.0, 1.0, 0.0), v0 = 13.72, softening = 0.005)

  for _ in 0 ..< 120:
    w.step(1.0 / 240.0)
  let pEnd = w.bodyPos(hMag)
  let vEnd = w.bodyLinVel(hMag)
  echo fmt"  After 0.5 s: x = {pEnd.x:.3f} m, y = {pEnd.y:.4f} m, vx = {vEnd.x:.3f} m/s (from 25.0 m/s)"
  doAssert vEnd.x < 24.5 and pEnd.y > 0.01

proc demoAntiHelmholtzLaunch() =
  echo "--- Demo 3: Dynamic Anti-Helmholtz Gradient Coil Launch + Newton-III Recoil ---"
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = zeroVec3[float64]()
  cfg.substeps = 4
  var w = initWorld[float64](cfg = cfg)

  let hCoil = w.createBoxBody(vec3(0.15, 0.08, 0.25), vec3(0.0, 0.4, 0.0), mass = 2.0)
  let hSlug = w.createSphereBody(0.02, vec3(0.0, 0.0, 0.0), mass = 0.1)
  discard w.addEmMaxwellGradientPair(vec3(0.0, -0.4, 0.0), vec3(0.0, 0.0, 1.0), radius = 0.2, current = 400.0, body = hCoil)
  discard w.addEmDipole(hSlug, vec3(0.0, 0.0, 4.0))

  for _ in 0 ..< 120:
    w.step(1.0 / 240.0)
  let vSlug = w.bodyLinVel(hSlug)
  let vCoil = w.bodyLinVel(hCoil)
  let pNet = vSlug.z * 0.1 + vCoil.z * 2.0
  echo fmt"  Slug vz = {vSlug.z:+.4f} m/s, Coil recoil vz = {vCoil.z:+.4f} m/s, Net Pz = {pNet:.3e} kg*m/s"
  doAssert vSlug.z > 0.02 and vCoil.z < -0.001 and abs(pNet) < 1e-12

echo "=== Nim Physics — 3D Electromagnetics & Magneto-Mechanics Example ==="
demoDipoleSnap()
demoCopperMaglevBraking()
demoAntiHelmholtzLaunch()
echo "=== All 3 Magneto-Mechanics Demos Passed ==="
