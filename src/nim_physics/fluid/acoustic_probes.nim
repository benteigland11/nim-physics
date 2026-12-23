## Retarded-Time Far-Field Monopole Acoustic Probes (ISO 18405) & Broadband Spectral PSD
## Re-exported from Cartograph widgets `universal-acoustic-probe3d-nim` (v1.4.0) and
## `universal-spectral-psd-nim` (v1.0.0) with `Vec3[T]` overloads and Welch PSD glue.

import ../math/vec3
import ../../../cg/universal_acoustic_probe3d_nim/src/acoustic_probe3d_lib
import ../../../cg/universal_spectral_psd_nim/src/spectral_psd_lib

export acoustic_probe3d_lib
export spectral_psd_lib

func initAcousticProbe3D*[T: SomeFloat](
  pos: Vec3[T];
  dtBin: float64;
  capPow2: int;
  rMin = 0.005;
  pRef = 1e-6;
): AcousticProbe3D[T] {.inline.} =
  acoustic_probe3d_lib.initAcousticProbe3D(
    acousticVec3(pos.x, pos.y, pos.z), dtBin, capPow2, rMin, pRef
  )

func depositMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: Vec3[T];
  tEmit, cSound, rhoL: float64;
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  acoustic_probe3d_lib.depositMonopoleEvent(
    pr, acousticVec3(srcPos.x, srcPos.y, srcPos.z),
    tEmit, cSound, rhoL, acImpulseSigned, eAcoustic, sPeakPos
  )

func depositAttenuatedMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: Vec3[T];
  tEmit, tauEff, ampTrans, zProbe: float64;
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  acoustic_probe3d_lib.depositAttenuatedMonopoleEvent(
    pr, acousticVec3(srcPos.x, srcPos.y, srcPos.z),
    tEmit, tauEff, ampTrans, zProbe, acImpulseSigned, eAcoustic, sPeakPos
  )

func depositMultiBandMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: Vec3[T];
  tEmit: float64;
  nBands: int;
  tauArr, ampTrans, zProbe, bandWeights: openArray[float64];
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  acoustic_probe3d_lib.depositMultiBandMonopoleEvent(
    pr, acousticVec3(srcPos.x, srcPos.y, srcPos.z),
    tEmit, nBands, tauArr, ampTrans, zProbe, bandWeights,
    acImpulseSigned, eAcoustic, sPeakPos
  )

func computeProbeWelchPsd*[T: SomeFloat](
  pr: AcousticProbe3D[T];
  startOffset, nSamples: int;
  workBuf: var openArray[float64];
  bank: AcousticBandBank[T];
  sc: var SpectralPsdScratch;
  summary: var BandSpectralSummary;
  hopSamples: int = 0;
) {.inline.} =
  ## Zero-allocation glue composing `universal-acoustic-probe3d-nim` waveform
  ## extraction with `universal-spectral-psd-nim` Welch PSD & ISO 18405 bands.
  let n = min(min(max(nSamples, 0), pr.mask + 1), workBuf.len)
  extractProbeWaveform(pr, startOffset, n, workBuf)
  computeWelchPsd(workBuf.toOpenArray(0, max(n - 1, 0)), pr.dtBin, pr.pRef, bank, sc, summary, hopSamples)

func depositPanelRadiationEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  panelCenter: Vec3[T];
  tEmit, dtStep, cSound, rhoExt, qDdotVol, stepRadExt: float64;
) {.inline.} =
  ## Slice 38: baffled elastic-wall far-field radiation deposition (`Vec3[T]` overload).
  acoustic_probe3d_lib.depositPanelRadiationEvent(
    pr, acousticVec3(panelCenter.x, panelCenter.y, panelCenter.z),
    tEmit, dtStep, cSound, rhoExt, qDdotVol, stepRadExt
  )
