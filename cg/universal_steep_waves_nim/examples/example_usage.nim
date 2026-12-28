import std/strutils
import ../src/steep_waves_lib

let s5 = initStokes5FromPeriod[float64](height = 6.0, depth = 40.0, period = 8.0)
let etaCrest = stokesEta(s5, 0.0, 0.0) - s5.depth
let etaTrough = stokesEta(s5, s5.wavelength * 0.5, 0.0) - s5.depth
let (uCrest, vCrest) = stokesVel(s5, 0.0, s5.depth + etaCrest, 0.0)
echo "Stokes-5: L=", formatFloat(s5.wavelength, ffDecimal, 3),
     " m, c=", formatFloat(s5.c, ffDecimal, 3),
     " m/s, crest=", formatFloat(etaCrest, ffDecimal, 3),
     " m, trough=", formatFloat(etaTrough, ffDecimal, 3),
     " m, uCrest=", formatFloat(uCrest, ffDecimal, 3),
     " m/s, vCrest=", formatFloat(vCrest, ffDecimal, 3), " m/s"

let gw = initGerstnerFromPeriod[float64](height = 6.0, period = 8.0, waterY = 0.0)
let gCrest = gerstnerEta(gw, 0.0, 0.0)
let gKin = gerstnerKinematics(gw, 0.0, gCrest - 0.5, 0.0, 1025.0)
echo "Gerstner: L=", formatFloat(gw.wavelength, ffDecimal, 3),
     " m, crest=", formatFloat(gCrest, ffDecimal, 3),
     " m, u(-0.5m)=", formatFloat(gKin.u, ffDecimal, 3),
     " m/s, invIters=", gKin.iters
