## Offline example usage of AcousticProbe3D.

import std/[math, strformat]
import acoustic_probe3d_lib

let dtBin = 1e-5
let cSound = 1482.0
let rhoL = 998.0
let sourcePos = acousticVec3(0.0, 0.0, 0.0)

var probeNear = initAcousticProbe3D(acousticVec3(1.0, 0.0, 0.0), dtBin, 1024)
var probeFar = initAcousticProbe3D(acousticVec3(2.0, 0.0, 0.0), dtBin, 1024)

depositMonopoleEvent(probeNear, sourcePos, 0.001, cSound, rhoL, 1.0e-4, 4.38e-5, 8331.0)
depositMonopoleEvent(probeFar, sourcePos, 0.001, cSound, rhoL, 1.0e-4, 4.38e-5, 8331.0)

let mNear = computeProbeMetrics(probeNear, 1024)
let mFar = computeProbeMetrics(probeFar, 1024)
let dropDb = mNear.splDb - mFar.splDb

echo &"Near probe: pPeak={mNear.pPeakMax:.2f} Pa, SPL={mNear.splDb:.4f} dB, SEL={mNear.selDb:.4f} dB"
echo &"Far  probe: pPeak={mFar.pPeakMax:.2f} Pa, SPL={mFar.splDb:.4f} dB, SEL={mFar.selDb:.4f} dB"
echo &"Distance-doubling drop: {dropDb:.4f} dB (theoretical {20.0 * log10(2.0):.4f} dB)"
assert abs(dropDb - 20.0 * log10(2.0)) < 1e-4
