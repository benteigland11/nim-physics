import std/strformat
import curve_validation_lib

let refPts = [
  DataPoint[float64](x: 0.0, y: 1.00),
  DataPoint[float64](x: 1.0, y: 1.50),
  DataPoint[float64](x: 2.0, y: 2.50),
  DataPoint[float64](x: 3.0, y: 3.90),
]
let curve = initReferenceCurve(refPts)

let observed = [
  DataPoint[float64](x: 1.0, y: 1.52),
  DataPoint[float64](x: 1.5, y: 2.03),
  DataPoint[float64](x: 2.5, y: 3.25),
  DataPoint[float64](x: 3.0, y: 4.02),
]

let metrics = validateAgainstCurve(observed, curve, minRelTol = -0.05, maxRelTol = 0.10)
echo fmt"Validated {metrics.count} samples: inBand={metrics.inBandCount}/{metrics.count} allInBand={metrics.allInBand}"
echo fmt"L1={metrics.l1:.5f} L2={metrics.l2:.5f} Linf={metrics.linf:.5f} maxRel={metrics.maxRelErr:.5f}"

let stepSizes = [0.04, 0.02, 0.01, 0.005]
let errors = [0.016, 0.004, 0.001, 0.00025]
let fit = estimateConvergenceOrder(stepSizes, errors)
echo fmt"Convergence order p={fit.order:.4f}, R^2={fit.rSquared:.6f} ({fit.validPoints} points)"
