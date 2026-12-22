import std/[unittest, math]
import spectral_psd_lib

suite "SpectralPsd":
  test "IEC 61260-1 decidecade & octave band bank geometry (f64 and f32)":
    let bank64 = initAcousticBandBank[float64](abkDecidecade, 0, 16, 1000.0)
    check bank64.nBands == 16
    check abs(bank64.fCenterHz[0] - 1000.0) < 1e-12
    check abs(bank64.fCenterHz[10] - 10000.0) < 1e-9
    for b in 0 ..< bank64.nBands - 1:
      check abs(bank64.fHighHz[b] - bank64.fLowHz[b + 1]) < 1e-9
    let oct32 = initAcousticBandBank[float32](abkOctave, -1, 5, 1000.0)
    check oct32.nBands == 5
    check abs(float64(oct32.fCenterHz[1]) - 1000.0) < 1e-3

  test "Blake (1986) broadband cavitation weights sum to unity":
    let bank = initAcousticBandBank[float64](abkDecidecade, 0, 16, 1000.0)
    var w: array[MaxAcousticBands, float64]
    evalCavitationBandWeights(bank, 2.0e-4, 101325.0, 1000.0, 1.4, w)
    var s = 0.0
    for b in 0 ..< bank.nBands:
      check w[b] >= 0.0
      s += w[b]
    check abs(s - 1.0) < 1e-14

  test "Welch Hann PSD Parseval identity and exact band-sum conservation":
    let bank = initAcousticBandBank[float64](abkDecidecade, 0, 16, 1000.0)
    var sc = initSpectralPsdScratch(1024, wkHann)
    var summary: BandSpectralSummary
    let fs = 100000.0
    let dt = 1.0 / fs
    var samples = newSeq[float64](2048)
    for i in 0 ..< samples.len:
      let t = float64(i) * dt
      samples[i] = 2.0 * sin(2.0 * PI * 1000.0 * t) + 0.5 * cos(2.0 * PI * 10000.0 * t)
    computeWelchPsd(samples, dt, 1e-6, bank, sc, summary)
    let parsevalRel = abs(summary.msPsdTotal - summary.msTimeWeighted) / max(summary.msTimeWeighted, 1e-30)
    let bandSumRel = abs((summary.msInBands + summary.msOutOfBand) - summary.msPsdTotal) / max(summary.msPsdTotal, 1e-30)
    check parsevalRel < 1e-13
    check bandSumRel < 1e-14
    check summary.bandMs[0] > 1.5
    check summary.bandMs[10] > 0.08
