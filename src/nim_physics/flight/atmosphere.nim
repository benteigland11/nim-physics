## Flight atmosphere: US Standard Atmosphere 1976 and the legacy F-16 model.
from cg/universal_finite_check_nim/src/finite_check_lib import isFiniteBits, allFinite3, allFinite4, allFinite
import std/math
import ./flight_types
from cg/universal_aerodynamics3d_nim/src/aerodynamics3d_lib import IsaState, evalIsa1976, sutherlandViscosity
export IsaState

type
  AtmosphereMode* = enum amIsa1976Geometric, amIsa1976Geopotential, amLegacyF16
  AtmosphereConfig*[T: SomeFloat] = object
    mode*: AtmosphereMode           ## keeps the documented generic API; no scalar stored in DF-1
  FlightAir*[T: SomeFloat] = object
    isa*: IsaState[T]
    mach*, dynamicPressure*: T
    flags*: FlightFlags

func flightAir*[T: SomeFloat](cfg: AtmosphereConfig[T]; altitudeM, airspeed: T): FlightAir[T] =
  checkFlight(allFinite3(altitudeM, airspeed, T(0)), "atmosphere input is not finite")
  var h = altitudeM
  case cfg.mode
  of amIsa1976Geometric, amIsa1976Geopotential:
    if cfg.mode == amIsa1976Geometric:
      let r0 = T(6356766.0)
      checkFlight(altitudeM > -r0 / T(2), "geometric altitude is below the supported range")
      h = r0 * altitudeM / (r0 + altitudeM)
    if h < T(-1000) or h > T(20000):
      result.flags.incl ffAtmosphere
      h = clamp(h, T(-1000), T(20000))
    result.isa = evalIsa1976[T](h)
  of amLegacyF16:
    if h < T(-1000) or h > T(20000):
      result.flags.incl ffAtmosphere
      h = clamp(h, T(-1000), T(20000))
    let hf = h / T(FlightFeet)
    let f = T(1) - T(0.703e-5) * hf
    let tr = if hf < T(35000): T(519) * f else: T(390)
    let tk = tr * T(5) / T(9)
    let rho = T(0.002377) * pow(f, T(4.14)) * T(FlightDensityUnit)
    result.isa = IsaState[T](
      temperature: tk,
      pressure: rho * T(287.05287) * tk,
      density: rho,
      speedOfSound: sqrt(T(1.4) * T(1716.3) * tr) * T(FlightFeet),
      dynViscosity: sutherlandViscosity(tk))
  result.mach = airspeed / result.isa.speedOfSound
  result.dynamicPressure = T(0.5) * result.isa.density * airspeed * airspeed
