import std/[math, strformat]
import orbital_nbody3d_lib

proc main() =
  let mu = 398600.4418
  let r1 = orbVec3(7000.0, 0.0, 0.0)
  let r2 = orbVec3(0.0, 42164.0, 3000.0)
  let tof = 18900.0
  let lam = solveLambertIzzo(r1, r2, tof, mu, prograde = true)
  let prop = keplerPropagate(r1, lam.v1, mu, tof)
  let el = cartesianToElements(r1, lam.v1, mu)
  let err = orbNorm(prop.r - r2)
  echo fmt"Lambert transfer valid={lam.valid} iters={lam.iters} a={el.a:.2f} km e={el.e:.4f} err={err:.3e} km"

  let burn = tsiolkovskySubstep(1000.0, 3000.0, 10.0, 3000.0, 300.0)
  echo fmt"Tsiolkovsky burn dv={burn.dvMag:.3f} m/s finalMass={burn.newMass:.1f} kg"

main()
