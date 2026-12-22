import std/[math, strformat]
import ../src/spectral_psd_lib

let bank = initAcousticBandBank[float64](abkDecidecade, 0, 16, 1000.0)
var sc = initSpectralPsdScratch(512, wkHann)
var summary: BandSpectralSummary
let fs = 100000.0
let dt = 1.0 / fs
var samples = newSeq[float64](1024)
for i in 0 ..< samples.len:
  let t = float64(i) * dt
  samples[i] = 1.5 * sin(2.0 * PI * 1000.0 * t) + 0.4 * sin(2.0 * PI * 6309.57 * t)
computeWelchPsd(samples, dt, 1e-6, bank, sc, summary)
echo fmt"Parseval msTime={summary.msTimeWeighted:.6f} msPsd={summary.msPsdTotal:.6f}"
echo fmt"1 kHz band SPL={summary.bandSplDb[0]:.2f} dB, 6.3 kHz band SPL={summary.bandSplDb[8]:.2f} dB"
