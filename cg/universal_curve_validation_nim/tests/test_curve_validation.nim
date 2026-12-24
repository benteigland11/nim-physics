import std/[math, unittest]
import curve_validation_lib

proc runCurveTests[T: SomeFloat]() =
  let rawPts = [
    DataPoint[T](x: T(3.0), y: T(3.90)),
    DataPoint[T](x: T(1.0), y: T(1.45)),
    DataPoint[T](x: T(2.0), y: T(2.55)),
    DataPoint[T](x: T(0.0), y: T(1.00)),
  ]
  let curve = initReferenceCurve(rawPts)
  check curve.points.len == 4
  check curve.points[0].x == T(0.0)
  check curve.points[3].x == T(3.0)

  # Endpoint clamping & knots
  check abs(evalCurve(curve, T(-1.0)) - T(1.00)) < T(1e-6)
  check abs(evalCurve(curve, T(0.0)) - T(1.00)) < T(1e-6)
  check abs(evalCurve(curve, T(2.0)) - T(2.55)) < T(1e-6)
  check abs(evalCurve(curve, T(5.0)) - T(3.90)) < T(1e-6)

  # Interior linear interpolation
  check abs(evalCurve(curve, T(1.5)) - T(2.00)) < T(1e-5)
  check abs(evalCurve(curve, T(2.5)) - T(3.225)) < T(1e-5)

  # Asymmetric relative tolerance validation
  let samples = [
    DataPoint[T](x: T(1.0), y: T(1.50)),
    DataPoint[T](x: T(2.0), y: T(2.60)),
    DataPoint[T](x: T(3.0), y: T(4.05)),
  ]
  let metrics = validateAgainstCurve(samples, curve, minRelTol = T(-0.05), maxRelTol = T(0.10))
  check metrics.count == 3
  check metrics.inBandCount == 3
  check metrics.allInBand
  check metrics.meanSignedBias > T(0)
  check metrics.minSignedRelErr > T(0)
  check metrics.maxSignedRelErr < T(0.05)
  check metrics.l1 > T(0)
  check metrics.l2 >= metrics.l1 - T(1e-6)
  check metrics.linf >= metrics.l2 - T(1e-6)

  # Narrower tolerance rejects largest outlier
  let strict = validateAgainstCurve(samples, curve, minRelTol = T(-0.02), maxRelTol = T(0.02))
  check strict.inBandCount == 1
  check not strict.allInBand

  # Convergence order estimation: p = 1 and p = 2
  let hs = [T(0.1), T(0.05), T(0.025), T(0.0125)]
  let e1 = [T(0.2), T(0.1), T(0.05), T(0.025)]
  let fit1 = estimateConvergenceOrder(hs, e1)
  check fit1.validPoints == 4
  check abs(fit1.order - T(1.0)) < T(1e-4)
  check fit1.rSquared > T(0.9999)

  let e2 = [T(0.04), T(0.01), T(0.0025), T(0.000625)]
  let fit2 = estimateConvergenceOrder(hs, e2)
  check fit2.validPoints == 4
  check abs(fit2.order - T(2.0)) < T(1e-4)
  check fit2.rSquared > T(0.9999)

  # Filtering non-positive entries
  let hsMixed = [T(0.1), T(0.0), T(0.05), T(0.025)]
  let eMixed = [T(0.2), T(0.1), T(0.1), T(0.05)]
  let fitMixed = estimateConvergenceOrder(hsMixed, eMixed)
  check fitMixed.validPoints == 3
  check abs(fitMixed.order - T(1.0)) < T(1e-4)

suite "universal-curve-validation-nim":
  test "float64 interpolation, asymmetric validation, and convergence order":
    runCurveTests[float64]()

  test "float32 interpolation, asymmetric validation, and convergence order":
    runCurveTests[float32]()

  test "error handling for empty and duplicate curves":
    expect(ValueError):
      discard initReferenceCurve(newSeq[DataPoint[float64]]())
    expect(ValueError):
      discard initReferenceCurve([
        DataPoint[float64](x: 1.0, y: 2.0),
        DataPoint[float64](x: 1.0, y: 3.0),
      ])
    expect(ValueError):
      let emptyCurve = ReferenceCurve[float64](points: @[])
      discard evalCurve(emptyCurve, 0.5)

    let emptyMetrics = validateAgainstCurve(
      newSeq[DataPoint[float64]](),
      initReferenceCurve([DataPoint[float64](x: 0.0, y: 1.0)]),
    )
    check emptyMetrics.count == 0
    check not emptyMetrics.allInBand
