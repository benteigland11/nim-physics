## universal-steep-waves-nim v1.1.0: Fourier stream-function steady waves
## (Rienecker & Fenton 1981; Fenton 1988). Quick checks: published Table 3 fixture,
## linear limit, and the single-crest branch guard.
import std/[unittest, math]
import ../src/steep_waves_lib

suite "universal-steep-waves-nim — stream-function waves (Fenton 1988)":
  test "published deep-water fixture (H/L = 0.09762055, d = 50 L, N = 10)":
    let (w, st) = solveStreamFunction[float64](0.09762055, 50.0, 1.0, sfiLength, n = 10, heightSteps = 1)
    check st == sfOk
    let kk = w.k
    check abs(kk * w.height - 0.613368) <= 5e-7
    check abs(w.period * sqrt(9.81 * kk) - 5.994646) <= 5e-7
    check abs(w.c * sqrt(kk / 9.81) - 1.048133) <= 5e-7
    check abs(w.q * sqrt(kk * kk * kk / 9.81) - 0.043984) <= 5e-7
    const etaRef = [0.3611, 0.3262, 0.2421, 0.1410, 0.0422, -0.0459, -0.1196, -0.1775, -0.2190, -0.2440, -0.2523]
    for m in 0 .. 10:
      check abs(w.keta[m] - etaRef[m]) <= 5e-5
    const bRef = [0.287008, 0.004529, 0.000375, 0.000038, 0.000004, 0.000001]
    for j in 0 .. 5:
      check abs(w.b[j] - bRef[j]) <= 5e-7
    let (w32, st32) = solveStreamFunction[float32](0.09762055'f32, 50.0'f32, 1.0'f32, sfiLength, n = 10, heightSteps = 1)
    check st32 == sfOk
    check abs(float64(w32.c) - w.c) / w.c <= 1e-6

  test "linear limit: c converges to linear dispersion at order >= 1.9":
    for kd in [0.5, 1.5, 4.0]:
      let L = 10.0
      let k = 2.0 * PI / L
      let d = kd / k
      let cLin = sqrt(9.81 * tanh(kd) / k)
      var prev = 0.0
      for eps in [0.02, 0.01, 0.005]:
        let (w, st) = solveStreamFunction[float64](2.0 * eps / k, d, L, sfiLength)
        check st == sfOk
        let err = abs(w.c - cLin)
        if prev > 0.0:
          check log2(prev / err) >= 1.9
        prev = err

  test "single-crest guard rejects the spurious long-wave branch":
    let (wa, sa) = solveStreamFunction[float64](0.3, 1.0, 50.0, sfiLength)
    check sa == sfOk
    check abs(wa.c / sqrt(9.81) - 1.100488) <= 1e-5
    for m in 1 .. wa.n:
      check wa.keta[m] <= wa.keta[m - 1] + 1e-7 * wa.k * wa.height
    let (wb, sb) = solveStreamFunction[float64](0.3, 1.0, 50.0, sfiLength, n = 32, heightSteps = 4, allowRetry = false)
    check sb == sfMultiCrest
    check sb != sfOk
    let (_, sBad) = solveStreamFunction[float64](-1.0, 1.0, 10.0, sfiLength)
    check sBad == sfBadInput
    let (w0, s0) = solveStreamFunction[float64](0.0, 1.0, 10.0, sfiLength)
    check s0 == sfOk
    check abs(w0.c - sqrt(9.81 * tanh(2.0 * PI / 10.0) / (2.0 * PI / 10.0))) <= 1e-12
