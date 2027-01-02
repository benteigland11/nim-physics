## Embedded reduced F-16 numerical data.
## The numerical data in this file were not originally authored under the MIT license.
## Provenance and licensing status: THIRD_PARTY_F16.md.
from cg/universal_finite_check_nim/src/finite_check_lib import isFiniteBits, allFinite3, allFinite4, allFinite
import ./aircraft
import ../math/[vec3, mat3]

const
  F16_cx* = [
    -0.099, -0.048, -0.022, -0.04, -0.083,
    -0.081, -0.038, -0.02, -0.038, -0.073,
    -0.081, -0.04, -0.021, -0.039, -0.076,
    -0.063, -0.021, -0.004, -0.025, -0.072,
    -0.025, 0.016, 0.032, 0.006, -0.046,
    0.044, 0.083, 0.094, 0.062, 0.012,
    0.097, 0.127, 0.128, 0.087, 0.024,
    0.113, 0.137, 0.13, 0.085, 0.025,
    0.145, 0.162, 0.154, 0.1, 0.043,
    0.167, 0.177, 0.161, 0.11, 0.053,
    0.174, 0.179, 0.155, 0.104, 0.047,
    0.166, 0.167, 0.138, 0.091, 0.04]
  F16_cm* = [
    0.205, 0.081, -0.046, -0.174, -0.259,
    0.168, 0.077, -0.02, -0.145, -0.202,
    0.186, 0.107, -0.009, -0.121, -0.184,
    0.196, 0.11, -0.005, -0.127, -0.193,
    0.213, 0.11, -0.006, -0.129, -0.199,
    0.251, 0.141, 0.01, -0.102, -0.15,
    0.245, 0.127, 0.006, -0.097, -0.16,
    0.238, 0.119, -0.001, -0.113, -0.167,
    0.252, 0.133, 0.014, -0.087, -0.104,
    0.231, 0.108, 0.0, -0.084, -0.076,
    0.198, 0.081, -0.013, -0.069, -0.041,
    0.192, 0.093, 0.032, -0.006, -0.005]
  F16_cz* = [0.77, 0.241, -0.1, -0.416, -0.731, -1.053, -1.366, -1.646, -1.917, -2.12, -2.248, -2.229]
  F16_cl* = [
    0.0, -0.001, -0.003, -0.001, 0.0, 0.007, 0.009,
    0.0, -0.004, -0.009, -0.01, -0.01, -0.01, -0.011,
    0.0, -0.008, -0.017, -0.02, -0.022, -0.023, -0.023,
    0.0, -0.012, -0.024, -0.03, -0.034, -0.034, -0.037,
    0.0, -0.016, -0.03, -0.039, -0.047, -0.049, -0.05,
    0.0, -0.022, -0.041, -0.054, -0.06, -0.063, -0.068,
    0.0, -0.022, -0.045, -0.057, -0.069, -0.081, -0.089,
    0.0, -0.021, -0.04, -0.054, -0.067, -0.079, -0.088,
    0.0, -0.015, -0.016, -0.023, -0.033, -0.06, -0.091,
    0.0, -0.008, -0.002, -0.006, -0.036, -0.058, -0.076,
    0.0, -0.013, -0.01, -0.014, -0.035, -0.062, -0.077,
    0.0, -0.015, -0.019, -0.027, -0.035, -0.059, -0.076]
  F16_cn* = [
    0.0, 0.018, 0.038, 0.056, 0.064, 0.074, 0.079,
    0.0, 0.019, 0.042, 0.057, 0.077, 0.086, 0.09,
    0.0, 0.018, 0.042, 0.059, 0.076, 0.093, 0.106,
    0.0, 0.019, 0.042, 0.058, 0.074, 0.089, 0.106,
    0.0, 0.019, 0.043, 0.058, 0.073, 0.08, 0.096,
    0.0, 0.018, 0.039, 0.053, 0.057, 0.062, 0.08,
    0.0, 0.013, 0.03, 0.032, 0.029, 0.049, 0.068,
    0.0, 0.007, 0.017, 0.012, 0.007, 0.022, 0.03,
    0.0, 0.004, 0.004, 0.002, 0.012, 0.028, 0.064,
    0.0, -0.014, -0.035, -0.046, -0.034, -0.012, 0.015,
    0.0, -0.017, -0.047, -0.071, -0.065, -0.002, 0.011,
    0.0, -0.033, -0.057, -0.073, -0.041, -0.013, -0.001]
  F16_dlda* = [
    -0.041, -0.041, -0.042, -0.04, -0.043, -0.044, -0.043,
    -0.052, -0.053, -0.053, -0.052, -0.049, -0.048, -0.049,
    -0.053, -0.053, -0.052, -0.051, -0.048, -0.048, -0.047,
    -0.056, -0.053, -0.051, -0.052, -0.049, -0.047, -0.045,
    -0.05, -0.05, -0.049, -0.048, -0.043, -0.042, -0.042,
    -0.056, -0.051, -0.049, -0.048, -0.042, -0.041, -0.037,
    -0.082, -0.066, -0.043, -0.042, -0.042, -0.02, -0.003,
    -0.059, -0.043, -0.035, -0.037, -0.036, -0.028, -0.013,
    -0.042, -0.038, -0.026, -0.031, -0.025, -0.013, -0.01,
    -0.038, -0.027, -0.016, -0.026, -0.021, -0.014, -0.003,
    -0.027, -0.023, -0.018, -0.017, -0.016, -0.011, -0.007,
    -0.017, -0.016, -0.014, -0.012, -0.011, -0.01, -0.008]
  F16_dldr* = [
    0.005, 0.007, 0.013, 0.018, 0.015, 0.021, 0.023,
    0.017, 0.016, 0.013, 0.015, 0.014, 0.011, 0.01,
    0.014, 0.014, 0.011, 0.015, 0.013, 0.01, 0.011,
    0.01, 0.014, 0.012, 0.014, 0.013, 0.011, 0.011,
    -0.005, 0.013, 0.011, 0.014, 0.012, 0.01, 0.011,
    0.009, 0.009, 0.009, 0.014, 0.011, 0.009, 0.01,
    0.019, 0.012, 0.008, 0.014, 0.011, 0.008, 0.008,
    0.005, 0.005, 0.005, 0.015, 0.01, 0.01, 0.01,
    0.0, 0.0, 0.0, 0.013, 0.008, 0.006, 0.006,
    -0.005, 0.004, 0.005, 0.011, 0.008, 0.005, 0.014,
    -0.011, 0.009, 0.003, 0.006, 0.007, 0.0, 0.02,
    0.008, 0.007, 0.005, 0.001, 0.003, 0.001, 0.0]
  F16_dnda* = [
    0.001, 0.002, -0.006, -0.011, -0.015, -0.024, -0.022,
    -0.027, -0.014, -0.008, -0.011, -0.015, -0.01, 0.002,
    -0.017, -0.016, -0.006, -0.01, -0.014, -0.004, -0.003,
    -0.013, -0.016, -0.006, -0.009, -0.012, -0.002, -0.005,
    -0.012, -0.014, -0.005, -0.008, -0.011, -0.001, -0.003,
    -0.016, -0.019, -0.008, -0.006, -0.008, 0.003, -0.001,
    0.001, -0.021, -0.005, 0.0, -0.002, 0.014, -0.009,
    0.017, 0.002, 0.007, 0.004, 0.002, 0.006, -0.009,
    0.011, 0.012, 0.004, 0.007, 0.006, -0.001, -0.001,
    0.017, 0.016, 0.007, 0.01, 0.012, 0.004, 0.003,
    0.008, 0.015, 0.006, 0.004, 0.011, 0.004, -0.002,
    0.016, 0.011, 0.006, 0.01, 0.011, 0.006, 0.001]
  F16_dndr* = [
    -0.018, -0.028, -0.037, -0.048, -0.043, -0.052, -0.062,
    -0.052, -0.051, -0.041, -0.045, -0.044, -0.034, -0.034,
    -0.052, -0.043, -0.038, -0.045, -0.041, -0.036, -0.027,
    -0.052, -0.046, -0.04, -0.045, -0.041, -0.036, -0.028,
    -0.054, -0.045, -0.04, -0.044, -0.04, -0.035, -0.027,
    -0.049, -0.049, -0.038, -0.045, -0.038, -0.028, -0.027,
    -0.059, -0.057, -0.037, -0.047, -0.034, -0.024, -0.023,
    -0.051, -0.052, -0.03, -0.048, -0.035, -0.023, -0.023,
    -0.03, -0.03, -0.027, -0.049, -0.035, -0.02, -0.019,
    -0.037, -0.033, -0.024, -0.045, -0.029, -0.016, -0.009,
    -0.026, -0.03, -0.019, -0.033, -0.022, -0.01, -0.025,
    -0.013, -0.008, -0.013, -0.016, -0.009, -0.014, -0.01]
  F16_cxq* = [-0.267, -0.11, 0.308, 1.34, 2.08, 2.91, 2.76, 2.05, 1.5, 1.49, 1.83, 1.21]
  F16_cyr* = [0.882, 0.852, 0.876, 0.958, 0.962, 0.974, 0.819, 0.483, 0.59, 1.21, -0.493, -1.04]
  F16_cyp* = [-0.108, -0.108, -0.188, 0.11, 0.258, 0.226, 0.344, 0.362, 0.611, 0.529, 0.298, -0.227]
  F16_czq* = [-8.8, -25.8, -28.9, -31.4, -31.2, -30.7, -27.7, -28.2, -29.0, -29.8, -38.3, -35.3]
  F16_clr* = [-0.126, -0.026, 0.063, 0.113, 0.208, 0.23, 0.319, 0.437, 0.68, 0.1, 0.447, -0.33]
  F16_clp* = [-0.36, -0.359, -0.443, -0.42, -0.383, -0.375, -0.329, -0.294, -0.23, -0.21, -0.12, -0.1]
  F16_cmq* = [-7.21, -5.4, -5.23, -5.26, -6.11, -6.64, -5.69, -6.0, -6.2, -6.4, -6.6, -6.0]
  F16_cnr* = [-0.38, -0.363, -0.378, -0.386, -0.37, -0.453, -0.55, -0.582, -0.595, -0.637, -1.02, -0.84]
  F16_cnp* = [0.061, 0.052, 0.052, -0.012, -0.013, -0.024, 0.05, 0.15, 0.13, 0.158, 0.24, 0.15]
  F16_engine_idle* = [
    1060.0, 635.0, 60.0, -1020.0, -2700.0, -3600.0,
    670.0, 425.0, 25.0, -710.0, -1900.0, -1400.0,
    880.0, 690.0, 345.0, -300.0, -1300.0, -595.0,
    1140.0, 1010.0, 755.0, 350.0, -247.0, -342.0,
    1500.0, 1330.0, 1130.0, 910.0, 600.0, -200.0,
    1860.0, 1700.0, 1525.0, 1360.0, 1100.0, 700.0]
  F16_engine_military* = [
    12680.0, 12680.0, 12610.0, 12640.0, 12390.0, 11680.0,
    9150.0, 9150.0, 9312.0, 9839.0, 10176.0, 9848.0,
    6200.0, 6313.0, 6610.0, 7090.0, 7750.0, 8050.0,
    3950.0, 4040.0, 4290.0, 4660.0, 5320.0, 6100.0,
    2450.0, 2470.0, 2600.0, 2840.0, 3250.0, 3800.0,
    1400.0, 1400.0, 1560.0, 1660.0, 1930.0, 2310.0]
  F16_engine_maximum* = [
    20000.0, 21420.0, 22700.0, 24240.0, 26070.0, 28886.0,
    15000.0, 15700.0, 16860.0, 18910.0, 21075.0, 23319.0,
    10800.0, 11225.0, 12250.0, 13760.0, 15975.0, 18300.0,
    7000.0, 7323.0, 8154.0, 9285.0, 11115.0, 13484.0,
    4000.0, 4435.0, 5000.0, 5700.0, 6860.0, 8642.0,
    2500.0, 2600.0, 2835.0, 3215.0, 3950.0, 5057.0]

  F16Mass* = 20500.0 * FlightPounds
  F16InertiaFactor = (FlightPoundForce / FlightFeet) * FlightFeet * FlightFeet
  UsGovLicense* = "US government work (17 U.S.C. §105)"
  UnknownLicense* = "No explicit license found; see THIRD_PARTY_F16.md"

func castAxis[T: SomeFloat](a: openArray[float64]): seq[T] =
  result = newSeq[T](a.len)
  for i in 0 ..< a.len: result[i] = T(a[i])

proc loadAircraftSet*[T: SomeFloat](name: string): AircraftSet[T] =
  assertFlightFloat(T)
  checkFlight(name == "f16-reduced", "unknown aircraft set: " & name)
  result.name = name
  result.revision = "DF-1"
  result.mass = T(F16Mass)
  result.wingArea = T(300.0 * FlightFeet * FlightFeet)
  result.span = T(30.0 * FlightFeet)
  result.chord = T(11.32 * FlightFeet)
  result.xcg = T(0.35)
  result.xcgRef = T(0.35)
  let ix = T(9496.0 * F16InertiaFactor)
  let iy = T(55814.0 * F16InertiaFactor)
  let iz = T(63100.0 * F16InertiaFactor)
  let ixz = T(982.0 * F16InertiaFactor)
  result.inertiaBody = mat3FromColumns(
    vec3(ix, T(0), -ixz), vec3(T(0), iy, T(0)), vec3(-ixz, T(0), iz))
  result.engineMomentum = T(160.0 * F16InertiaFactor)
  result.limits = ControlLimits[T](
    elevator: radOf(T(25)), aileron: radOf(T(21.5)), rudder: radOf(T(30)),
    elevatorRate: radOf(T(60)), aileronRate: radOf(T(80)), rudderRate: radOf(T(120)),
    timeConstant: T(0.0495))

  result.tables.cx = initFlightTable2[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](CanonicalElevatorDeg), castAxis[T](F16_cx))
  result.tables.cm = initFlightTable2[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](CanonicalElevatorDeg), castAxis[T](F16_cm))
  result.tables.cz = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_cz))
  result.tables.cl = initFlightTable2[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](CanonicalAbsBetaDeg), castAxis[T](F16_cl))
  result.tables.cn = initFlightTable2[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](CanonicalAbsBetaDeg), castAxis[T](F16_cn))
  result.tables.dlda = initFlightTable2[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](CanonicalBetaDeg), castAxis[T](F16_dlda))
  result.tables.dldr = initFlightTable2[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](CanonicalBetaDeg), castAxis[T](F16_dldr))
  result.tables.dnda = initFlightTable2[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](CanonicalBetaDeg), castAxis[T](F16_dnda))
  result.tables.dndr = initFlightTable2[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](CanonicalBetaDeg), castAxis[T](F16_dndr))
  result.tables.damping[diCXq] = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_cxq))
  result.tables.damping[diCYr] = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_cyr))
  result.tables.damping[diCYp] = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_cyp))
  result.tables.damping[diCZq] = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_czq))
  result.tables.damping[diClr] = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_clr))
  result.tables.damping[diClp] = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_clp))
  result.tables.damping[diCmq] = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_cmq))
  result.tables.damping[diCnr] = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_cnr))
  result.tables.damping[diCnp] = initFlightTable1[T](castAxis[T](CanonicalAlphaDeg), castAxis[T](F16_cnp))
  for kind in 0 .. 2:
    var vals: seq[T]
    case kind
    of 0:
      for v in F16_engine_idle: vals.add T(v * FlightPoundForce)
    of 1:
      for v in F16_engine_military: vals.add T(v * FlightPoundForce)
    else:
      for v in F16_engine_maximum: vals.add T(v * FlightPoundForce)
    let et = initFlightTable2[T](castAxis[T](CanonicalEngineAltitudeFt), castAxis[T](CanonicalEngineMach), vals)
    case kind
    of 0: result.engine.idle = et
    of 1: result.engine.military = et
    else: result.engine.maximum = et

  result.provenance = @[
    DataProvenance(source: "NASA TP-1538, Nguyen et al.", revision: "1979-12", sha256: "aae0ece64474291368c0b4c816d3ab327c6100329e6eb030c2f4545d0913feb3", license: UsGovLicense, attribution: "L. T. Nguyen et al., NASA", kind: pkPublished),
    DataProvenance(source: "NASA/TM-2003-212145, Garza and Morelli", revision: "2003-01", sha256: "df7eb1a40f18c5d025de7759c4c227a36c283b8522f89dd9bed5c7d6b6aaedc9", license: UsGovLicense, attribution: "F. R. Garza and E. A. Morelli, NASA", kind: pkReduced),
    DataProvenance(source: "Stevens and Lewis, Aircraft Control and Simulation", revision: "1992", sha256: "", license: UnknownLicense, attribution: "B. L. Stevens and F. L. Lewis", kind: pkReduced),
    DataProvenance(source: "Caltech / Richard Murray F-16 model", revision: "1995-12-30", sha256: "06f744f56d132d01230677ea5418be1e9156f80fb69e8cca5ab87aca19b0bbed", license: UnknownLicense, attribution: "Caltech / Richard Murray", kind: pkReduced),
    DataProvenance(source: "Eugene A. Morelli MATLAB F-16 model", revision: "2000", sha256: "", license: UnknownLicense, attribution: "Copyright (C) 2000 Eugene A. Morelli", kind: pkReduced),
    DataProvenance(source: "NASA Bruce Jackson DAVE-ML F-16", revision: "Mod K, 2011-01-28", sha256: "6da3fad6192ebf2bd16170c379890df5db03e67a00e9bbdd1b58646803491e73", license: UnknownLicense, attribution: "Bruce Jackson, NASA Langley; Eugene A. Morelli", kind: pkReduced)
  ]
  validateAircraftSet(result)

proc scaledAircraft*[T: SomeFloat](s: AircraftSet[T]; massRatio: T): AircraftSet[T] =
  assertFlightFloat(T)
  checkFlight(isFiniteBits(massRatio) and massRatio > T(0), "aircraft mass ratio must be finite and positive")
  validateAircraftSet(s)
  result = s
  result.mass = s.mass * massRatio
  result.inertiaBody = s.inertiaBody * massRatio
  validateAircraftSet(result)

