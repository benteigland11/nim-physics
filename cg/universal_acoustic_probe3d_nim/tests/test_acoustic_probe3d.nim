import std/[unittest, math]
import acoustic_probe3d_lib

proc runProbeChecks[T: SomeFloat](tol: float64) =
  let dtBin = 1e-5
  let cSound = 1482.0
  let rhoL = 998.0
  let src = acousticVec3(T(0), T(0), T(0))

  # 1/r spreading & -6.0206 dB distance doubling
  var p1 = initAcousticProbe3D(acousticVec3(T(1), T(0), T(0)), dtBin, 1024)
  var p2 = initAcousticProbe3D(acousticVec3(T(2), T(0), T(0)), dtBin, 1024)
  depositMonopoleEvent(p1, src, 0.001, cSound, rhoL, 1.0e-4, 4.0e-5, 8000.0)
  depositMonopoleEvent(p2, src, 0.001, cSound, rhoL, 1.0e-4, 4.0e-5, 8000.0)

  let m1 = computeProbeMetrics(p1, 1024)
  let m2 = computeProbeMetrics(p2, 1024)
  check abs(m1.pPeakMax / m2.pPeakMax - 2.0) < tol
  check abs((m1.splDb - m2.splDb) - 20.0 * log10(2.0)) < 1e-4
  check abs((m1.selDb - m2.selDb) - 20.0 * log10(2.0)) < 1e-4
  check m1.overflowCount == 0
  check m2.overflowCount == 0

  # Time-of-flight arrival bin difference
  var bin1 = -1
  var bin2 = -1
  for k in 0 ..< probeCapacity(p1):
    if p1.pPeak[k] > 0.0 and bin1 < 0: bin1 = k
    if p2.pPeak[k] > 0.0 and bin2 < 0: bin2 = k
  let expectedDelta = (1.0 / cSound) / dtBin
  check abs(float64(bin2 - bin1) - expectedDelta) <= 1.5

  # Coherent (+6.0206 dB) vs incoherent (+3.0103 dB) two-source gain
  var pSingle = initAcousticProbe3D(acousticVec3(T(1), T(0), T(0)), dtBin, 1024)
  var pCoh = initAcousticProbe3D(acousticVec3(T(1), T(0), T(0)), dtBin, 1024)
  var pIncoh = initAcousticProbe3D(acousticVec3(T(1), T(0), T(0)), dtBin, 1024)
  depositMonopoleEvent(pSingle, src, 0.001, cSound, rhoL, 0.05, 0.0, 500.0)
  depositMonopoleEvent(pCoh, src, 0.001, cSound, rhoL, 0.05, 0.0, 500.0)
  depositMonopoleEvent(pCoh, src, 0.001, cSound, rhoL, 0.05, 0.0, 500.0)
  depositMonopoleEvent(pIncoh, src, 0.001, cSound, rhoL, 0.05, 0.0, 500.0)
  depositMonopoleEvent(pIncoh, src, 0.003, cSound, rhoL, 0.05, 0.0, 500.0)
  let ms = computeProbeMetrics(pSingle, 1024)
  let mc = computeProbeMetrics(pCoh, 1024)
  let mi = computeProbeMetrics(pIncoh, 1024)
  check abs((mc.splDb - ms.splDb) - 20.0 * log10(2.0)) < 1e-4
  check abs((mi.splDb - ms.splDb) - 10.0 * log10(2.0)) < 1e-4

  # Signed impulse telescoping (zero DC sum)
  var pZero = initAcousticProbe3D(acousticVec3(T(1), T(0), T(0)), dtBin, 256)
  depositMonopoleEvent(pZero, src, 0.0005, cSound, rhoL, 0.02, 0.0, 100.0)
  depositMonopoleEvent(pZero, src, 0.0006, cSound, rhoL, -0.02, 0.0, 0.0)
  var waveSum = 0.0
  for v in pZero.pWave:
    waveSum += v
  check abs(waveSum) < 1e-10

  # Horizon overflow protection & sliding window advance
  var pSmall = initAcousticProbe3D(acousticVec3(T(1), T(0), T(0)), 1e-4, 32)
  depositMonopoleEvent(pSmall, src, 1.0, cSound, rhoL, 0.01, 1e-5, 100.0)
  check pSmall.overflowCount == 1
  check pSmall.totalDeposited == 0
  advanceProbeWindow(pSmall, 8)
  check pSmall.baseBin == 8
  resetAcousticProbe(pSmall, 0)
  check pSmall.baseBin == 0
  check pSmall.overflowCount == 0

suite "AcousticProbe3D":
  test "float64 retarded-time 1/r, coherence, telescoping, overflow":
    runProbeChecks[float64](1e-12)

  test "float32 retarded-time 1/r, coherence, telescoping, overflow":
    runProbeChecks[float32](1e-5)

  test "v1.1.0 attenuated monopole deposition matches clean limit & scales SEL by T^2":
    let cSound = 1482.0
    let rhoL = 998.2
    let zClean = rhoL * cSound
    var pClean = initAcousticProbe3D(acousticVec3(1.0, 0.0, 0.0), 1e-5, 1024)
    var pAtt0 = initAcousticProbe3D(acousticVec3(1.0, 0.0, 0.0), 1e-5, 1024)
    var pAttHalf = initAcousticProbe3D(acousticVec3(1.0, 0.0, 0.0), 1e-5, 1024)
    let src = acousticVec3(0.0, 0.0, 0.0)
    depositMonopoleEvent(pClean, src, 0.001, cSound, rhoL, 0.05, 1e-3, 500.0)
    depositAttenuatedMonopoleEvent(pAtt0, src, 0.001, 1.0 / cSound, 1.0, zClean, 0.05, 1e-3, 500.0)
    depositAttenuatedMonopoleEvent(pAttHalf, src, 0.001, 1.0 / cSound, 0.5, zClean, 0.05, 1e-3, 500.0)
    let mC = computeProbeMetrics(pClean, 1024)
    let m0 = computeProbeMetrics(pAtt0, 1024)
    let mH = computeProbeMetrics(pAttHalf, 1024)
    check abs(mC.selDb - m0.selDb) < 1e-12
    check abs((mH.selDb - m0.selDb) - 20.0 * log10(0.5)) < 1e-12

  test "v1.2.0 multi-band monopole deposition, waveform extraction & band SEL":
    var pr = initAcousticProbe3D[float64](acousticVec3(1.0, 0.0, 0.0), 1e-4, 256)
    let tauArr = [0.001, 0.002, 0.003]
    let ampTrans = [1.0, 0.5, 0.1]
    let zProbe = [1.5e6, 1.5e6, 1.5e6]
    let weights = [0.5, 0.3, 0.2]
    depositMultiBandMonopoleEvent(
      pr, acousticVec3(0.0, 0.0, 0.0), 0.0, 3,
      tauArr, ampTrans, zProbe, weights, 0.1, 1.0, 100.0,
    )
    check pr.nBands == 3
    check pr.totalMultiBandDeposits == 1'i64
    check pr.eSelBand[0] > pr.eSelBand[1]
    check pr.eSelBand[1] > pr.eSelBand[2]
    check computeProbeBandSelDb(pr, 0) > computeProbeBandSelDb(pr, 2)
    var buf = newSeq[float64](64)
    extractProbeWaveform(pr, 0, 64, buf)
    check buf[10] > 0.0
    resetAcousticProbe(pr)
    check pr.eSelBand[0] == 0.0
    check pr.totalMultiBandDeposits == 0'i64

  test "v1.3.0 signed-phase reflected multi-band deposition & diffuse energy bin":
    var pr = initAcousticProbe3D[float64](acousticVec3(3.0, 1.0, 0.0), 1e-5, 512)
    let tauDir = [0.002]
    let ampPos = [1.0]
    let ampNeg = [-1.0]
    let zArr = [1.5e6]
    let wArr = [1.0]
    depositReflectedMultiBandEvent(pr, 3.0, 0.0, 1, tauDir, ampPos, zArr, wArr, 1.0, 10.0, 100.0)
    depositReflectedMultiBandEvent(pr, 3.0, 0.0, 1, tauDir, ampNeg, zArr, wArr, 1.0, 10.0, 100.0)
    var waveSum = 0.0
    for v in pr.pWave: waveSum += v
    check abs(waveSum) < 1e-12
    check pr.eSelBand[0] > 0.0
    let prevSel = pr.eSelBand[0]
    depositDiffuseEnergyBin(pr, 50'i64, 0, 2.5)
    check abs((pr.eSelBand[0] - prevSel) - 2.5) < 1e-12
    check abs(pr.eSel[50] - 2.5) < 1e-12

suite "AcousticProbe3D panel radiation":
  test "baffled panel far-field radiation deposit and horizon overflow":
    var pr = initAcousticProbe3D[float64](acousticVec3(2.0, 0.0, 0.0), 1e-4, 256)
    depositPanelRadiationEvent(pr, acousticVec3(0.0, 0.0, 0.0), 0.0, 1e-4, 343.0, 1.225, 0.5, 1e-3)
    check pr.totalDeposited == 1
    let m = computeProbeMetrics(pr, 256)
    check m.selTotal > 0.0 and m.pPeakMax > 0.0
    depositPanelRadiationEvent(pr, acousticVec3(0.0, 0.0, 0.0), 10.0, 1e-4, 343.0, 1.225, 0.5, 1e-3)
    check pr.overflowCount == 1
