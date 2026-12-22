## Pure-Nim, zero-dependency IEC 61260-1 / ISO 18405 broadband spectral analysis
## primitives parameterized over `T: SomeFloat` (`float32` & `float64`).
##
## Features:
## - IEC 61260-1 base-10 decidecade (1/3-octave) and octave filter bank geometry
##   (`AcousticBandBank[T]`, exact geometric edges `fLow`, `fCenter`, `fHigh`).
## - Deterministic Blake (1986) / Franc-Michel (2004) broadband cavitation collapse
##   spectral weights normalized to unit sum.
## - Zero-allocation radix-2 Cooley-Tukey FFT (`fftRadix2InPlace`) with precomputed
##   bit-reversal and twiddle tables (`SpectralPsdScratch`).
## - Welch overlapped-segment one-sided Power Spectral Density (PSD) and Energy
##   Spectral Density (ESD) with Rect, Hann, Hamming, and Blackman windows,
##   exact Parseval conservation, and exact band-sum integration.

import std/math

const
  MaxAcousticBands* = 24
  TwoPi = 2.0 * PI

type
  AcousticBandKind* = enum
    abkDecidecade  ## Base-10 decidecade (1/3-octave): G = 10^0.1
    abkOctave      ## Base-10 octave: G = 10^0.3

  AcousticBandBank*[T: SomeFloat] = object
    kind*: AcousticBandKind
    nBands*: int
    fCenterHz*: array[MaxAcousticBands, T]
    fLowHz*: array[MaxAcousticBands, T]
    fHighHz*: array[MaxAcousticBands, T]
    omegaRad*: array[MaxAcousticBands, T]
    bwHz*: array[MaxAcousticBands, T]

  WindowKind* = enum
    wkRect
    wkHann
    wkHamming
    wkBlackman

  SpectralPsdScratch* = object
    nFft*: int
    log2N*: int
    winKind*: WindowKind
    s1*: float64
    s2*: float64
    enbwBins*: float64
    window*: seq[float64]
    cosTbl*: seq[float64]
    sinTbl*: seq[float64]
    bitRev*: seq[int32]
    reBuf*: seq[float64]
    imBuf*: seq[float64]
    psd*: seq[float64]
    esd*: seq[float64]

  BandSpectralSummary* = object
    nBands*: int
    dfHz*: float64
    enbwHz*: float64
    msTimeWeighted*: float64
    msPsdTotal*: float64
    msInBands*: float64
    msOutOfBand*: float64
    bandMs*: array[MaxAcousticBands, float64]
    bandSplDb*: array[MaxAcousticBands, float64]
    bandPsdDb*: array[MaxAcousticBands, float64]
    bandBinCount*: array[MaxAcousticBands, int32]

func initAcousticBandBank*[T: SomeFloat](
  kind: AcousticBandKind;
  mStart, nBands: int;
  fRefHz = 1000.0;
): AcousticBandBank[T] =
  ## Builds an IEC 61260-1 base-10 decidecade or octave band bank starting at
  ## band index `mStart` relative to `fRefHz` (default 1000 Hz).
  let nb = clamp(nBands, 1, MaxAcousticBands)
  let fRef = max(fRefHz, 1e-6)
  result.kind = kind
  result.nBands = nb
  let stepExp = if kind == abkDecidecade: 0.1 else: 0.3
  let halfEdge = 0.5 * stepExp
  for b in 0 ..< nb:
    let m = float64(mStart + b)
    let fc = fRef * pow(10.0, m * stepExp)
    let fl = fRef * pow(10.0, m * stepExp - halfEdge)
    let fh = fRef * pow(10.0, m * stepExp + halfEdge)
    result.fCenterHz[b] = T(fc)
    result.fLowHz[b] = T(fl)
    result.fHighHz[b] = T(fh)
    result.omegaRad[b] = T(TwoPi * fc)
    result.bwHz[b] = T(fh - fl)

func evalCavitationBandWeights*[T: SomeFloat](
  bank: AcousticBandBank[T];
  r0Bubble, p0Pa, rhoL, gammaG: float64;
  weights: var array[MaxAcousticBands, float64];
) {.inline.} =
  ## Evaluates deterministic Blake (1986) / Franc-Michel (2004) broadband
  ## cavitation collapse spectral weights centered on the Minnaert frequency
  ## `f0 = sqrt(3 * gammaG * p0Pa / rhoL) / (2 * pi * r0Bubble)`, normalized to
  ## `sum(weights[0 ..< bank.nBands]) == 1.0`. Falls back to uniform weights
  ## if `f0 <= 0`.
  let nb = bank.nBands
  if nb <= 0:
    return
  let f0 =
    if r0Bubble > 1e-9 and p0Pa > 0.0 and rhoL > 0.0 and gammaG > 0.0:
      sqrt(3.0 * gammaG * p0Pa / rhoL) / (TwoPi * r0Bubble)
    else:
      0.0
  var wSum = 0.0
  if f0 > 0.0:
    for b in 0 ..< nb:
      let ratio = float64(bank.fCenterHz[b]) / f0
      let r2 = ratio * ratio
      let denom = (1.0 + r2) * (1.0 + r2)
      let wb = (r2 / max(denom, 1e-30)) * max(float64(bank.bwHz[b]), 1e-12)
      weights[b] = wb
      wSum += wb
  if wSum <= 1e-30:
    let u = 1.0 / float64(nb)
    for b in 0 ..< nb:
      weights[b] = u
  else:
    let inv = 1.0 / wSum
    for b in 0 ..< nb:
      weights[b] *= inv

func initSpectralPsdScratch*(
  nFftPow2: int;
  winKind: WindowKind = wkHann;
): SpectralPsdScratch =
  ## Allocates reusable radix-2 FFT twiddle/bit-reversal tables, window weights,
  ## and one-sided PSD/ESD scratch buffers for zero-allocation steady-state runs.
  var n = 16
  var lg = 4
  while n < nFftPow2:
    n = n shl 1
    inc lg
  result.nFft = n
  result.log2N = lg
  result.winKind = winKind
  result.window = newSeq[float64](n)
  result.cosTbl = newSeq[float64](n shr 1)
  result.sinTbl = newSeq[float64](n shr 1)
  result.bitRev = newSeq[int32](n)
  result.reBuf = newSeq[float64](n)
  result.imBuf = newSeq[float64](n)
  result.psd = newSeq[float64]((n shr 1) + 1)
  result.esd = newSeq[float64]((n shr 1) + 1)
  var s1 = 0.0
  var s2 = 0.0
  for i in 0 ..< n:
    let phi = TwoPi * float64(i) / float64(n)
    let w =
      case winKind
      of wkRect: 1.0
      of wkHann: 0.5 * (1.0 - cos(phi))
      of wkHamming: 0.54 - 0.46 * cos(phi)
      of wkBlackman: 0.42 - 0.5 * cos(phi) + 0.08 * cos(2.0 * phi)
    result.window[i] = w
    s1 += w
    s2 += w * w
  result.s1 = s1
  result.s2 = s2
  result.enbwBins = float64(n) * s2 / max(s1 * s1, 1e-30)
  for k in 0 ..< (n shr 1):
    let ang = -TwoPi * float64(k) / float64(n)
    result.cosTbl[k] = cos(ang)
    result.sinTbl[k] = sin(ang)
  for i in 0 ..< n:
    var x = i
    var r = 0
    for _ in 0 ..< lg:
      r = (r shl 1) or (x and 1)
      x = x shr 1
    result.bitRev[i] = int32(r)

func fftRadix2InPlace*(sc: var SpectralPsdScratch) =
  ## Iterative in-place radix-2 Cooley-Tukey FFT on `sc.reBuf` / `sc.imBuf`.
  let n = sc.nFft
  for i in 0 ..< n:
    let j = int(sc.bitRev[i])
    if j > i:
      swap(sc.reBuf[i], sc.reBuf[j])
      swap(sc.imBuf[i], sc.imBuf[j])
  var half = 1
  var step = n shr 1
  while half < n:
    let size = half shl 1
    var start = 0
    while start < n:
      var twIdx = 0
      for k in 0 ..< half:
        let i0 = start + k
        let i1 = i0 + half
        let wr = sc.cosTbl[twIdx]
        let wi = sc.sinTbl[twIdx]
        let xr = sc.reBuf[i1]
        let xi = sc.imBuf[i1]
        let tr = wr * xr - wi * xi
        let ti = wr * xi + wi * xr
        sc.reBuf[i1] = sc.reBuf[i0] - tr
        sc.imBuf[i1] = sc.imBuf[i0] - ti
        sc.reBuf[i0] = sc.reBuf[i0] + tr
        sc.imBuf[i0] = sc.imBuf[i0] + ti
        twIdx += step
      start += size
    half = size
    step = step shr 1

func computeWelchPsd*[T: SomeFloat](
  samples: openArray[float64];
  dtBin, pRef: float64;
  bank: AcousticBandBank[T];
  sc: var SpectralPsdScratch;
  summary: var BandSpectralSummary;
  hopSamples: int = 0;
) =
  ## Computes one-sided Welch overlapped-segment PSD (`sc.psd`, Pa^2/Hz) and
  ## ESD (`sc.esd`, Pa^2*s/Hz) and integrates exact band mean-square pressure,
  ## band SPL (dB re pRef), and band-averaged PSD level (dB re pRef^2/Hz).
  let n = sc.nFft
  let nHalf = n shr 1
  let fs = 1.0 / max(dtBin, 1e-12)
  let df = fs / float64(n)
  let hop = if hopSamples > 0: hopSamples else: max(n shr 1, 1)
  let nTotal = samples.len
  let nSegs = if nTotal >= n: 1 + (nTotal - n) div hop else: 1
  for k in 0 .. nHalf:
    sc.psd[k] = 0.0
  var msTimeAccum = 0.0
  for seg in 0 ..< nSegs:
    let off = seg * hop
    var segMs = 0.0
    for i in 0 ..< n:
      let s = if off + i < nTotal: samples[off + i] else: 0.0
      let ws = s * sc.window[i]
      sc.reBuf[i] = ws
      sc.imBuf[i] = 0.0
      segMs += ws * ws
    msTimeAccum += segMs / max(sc.s2, 1e-30)
    fftRadix2InPlace(sc)
    let scale = 1.0 / max(fs * sc.s2, 1e-30)
    for k in 0 .. nHalf:
      let mag2 = sc.reBuf[k] * sc.reBuf[k] + sc.imBuf[k] * sc.imBuf[k]
      let factor = if k == 0 or k == nHalf: 1.0 else: 2.0
      sc.psd[k] += factor * mag2 * scale
  let invSegs = 1.0 / float64(nSegs)
  let tDur = float64(n) * dtBin
  var msPsdTot = 0.0
  for k in 0 .. nHalf:
    sc.psd[k] *= invSegs
    sc.esd[k] = sc.psd[k] * tDur
    msPsdTot += sc.psd[k] * df
  summary.nBands = bank.nBands
  summary.dfHz = df
  summary.enbwHz = sc.enbwBins * df
  summary.msTimeWeighted = msTimeAccum * invSegs
  summary.msPsdTotal = msPsdTot
  summary.msInBands = 0.0
  summary.msOutOfBand = 0.0
  for b in 0 ..< bank.nBands:
    summary.bandMs[b] = 0.0
    summary.bandBinCount[b] = 0'i32
  for k in 0 .. nHalf:
    let fk = float64(k) * df
    let binE = sc.psd[k] * df
    var assigned = false
    for b in 0 ..< bank.nBands:
      if fk >= float64(bank.fLowHz[b]) and fk < float64(bank.fHighHz[b]):
        summary.bandMs[b] += binE
        inc summary.bandBinCount[b]
        summary.msInBands += binE
        assigned = true
        break
    if not assigned:
      summary.msOutOfBand += binE
  let pRefSafe = max(pRef, 1e-12)
  let pRef2 = pRefSafe * pRefSafe
  for b in 0 ..< bank.nBands:
    let bMs = summary.bandMs[b]
    summary.bandSplDb[b] = if bMs > 1e-60: 10.0 * log10(bMs / pRef2) else: -300.0
    let bw = max(float64(bank.bwHz[b]), 1e-12)
    summary.bandPsdDb[b] = if bMs > 1e-60: 10.0 * log10((bMs / bw) / pRef2) else: -300.0
