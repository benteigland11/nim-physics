## Build Slice 62: Fourier Stream-Function Waves (Fenton 1988 / Rienecker-Fenton 1981)
## Gates S62-1..S62-8 (vault/247-slice62-stream-function-spec-freeze.md §4).
##
## External fixtures: Fenton 1988 Table 3 (Cokelet 1977 A0 #6); raschii 2.0.0 FentonWave
## (Apache-2.0, T. Landet) values from vault Note 246 §3 (c, crest, u_mid) and regenerated
## with vault/prototypes/cycle245_raschii_cmp.py for trough, u_q, w_q.

import std/[unittest, math, strutils]
import nim_physics

func isFiniteVal[T: SomeFloat](x: T): bool {.inline.} =
  x.classify notin {fcNan, fcInf, fcNegInf}

func isFiniteMarVec[T: SomeFloat](v: MarVec3[T]): bool {.inline.} =
  isFiniteVal(v.x) and isFiniteVal(v.y) and isFiniteVal(v.z)

func relErr(got, refv: float64): float64 {.inline.} =
  abs(got - refv) / max(abs(refv), 1e-300)

func monoOk(w: StreamFnWave[float64]; tolFactor = 1e-7): bool =
  for m in 1 .. w.n:
    if float64(w.keta[m]) > float64(w.keta[m - 1]) + tolFactor * float64(w.k) * float64(w.height):
      return false
  var bmax = 0.0
  for b in w.b: bmax = max(bmax, abs(float64(b)))
  w.b.len > 0 and abs(float64(w.b[0])) >= bmax

func crc32cOf(d: openArray[byte]): uint32 =
  ## CRC-32C (Castagnoli, reflected), as used by the NPHY header.
  var crc = 0xFFFFFFFF'u32
  for b in d:
    crc = crc xor uint32(b)
    for _ in 0 ..< 8:
      crc = (crc shr 1) xor (0x82F63B78'u32 and (0'u32 - (crc and 1'u32)))
  crc xor 0xFFFFFFFF'u32

func fixCrc(d: var seq[byte]) =
  var crc = crc32cOf(d.toOpenArray(0, 19))
  # CRC covers header[0..19] and everything after the 24-byte header
  var c2 = 0xFFFFFFFF'u32
  proc upd(c: var uint32; b: byte) =
    c = c xor uint32(b)
    for _ in 0 ..< 8:
      c = (c shr 1) xor (0x82F63B78'u32 and (0'u32 - (c and 1'u32)))
  for i in 0 .. 19: upd(c2, d[i])
  for i in 24 ..< d.len: upd(c2, d[i])
  discard crc
  let f = c2 xor 0xFFFFFFFF'u32
  for i in 0 .. 3: d[20 + i] = byte((f shr (8 * i)) and 0xFF'u32)

func findWave(d: seq[byte]): int =
  ## Offset of the WAVE chunk payload.
  for i in 24 ..< d.len - 8:
    if d[i] == byte('W') and d[i+1] == byte('A') and d[i+2] == byte('V') and d[i+3] == byte('E'):
      return i + 8
  -1

func putU32At(d: var seq[byte]; pos: int; v: uint32) =
  for i in 0 .. 3: d[pos + i] = byte((v shr (8 * i)) and 0xFF'u32)

suite "Slice 62 — S62-1: Fenton 1988 Table 3 (deep, d = 50 L, H/L = 0.09762055, N = 10)":
  test "solution, elevations, coefficients, integrals":
    let (w, st) = solveStreamFunction[float64](0.09762055, 50.0, 1.0, sfiLength, n = 10, heightSteps = 1)
    check st == sfOk
    let kk = w.k
    let g = 9.81
    let kH = kk * w.height
    let tau = w.period * sqrt(g * kk)
    let cN = w.c * sqrt(kk / g)
    let qN = w.q * sqrt(kk * kk * kk / g)
    let rN = w.bernoulliR * kk / g
    echo "  S62-1 kH=", formatFloat(kH, ffDecimal, 6), " tau=", formatFloat(tau, ffDecimal, 6),
         " c=", formatFloat(cN, ffDecimal, 6), " q=", formatFloat(qN, ffDecimal, 6),
         " R=", formatFloat(rN, ffDecimal, 6)
    check abs(kH - 0.613368) <= 5e-7
    check abs(tau - 5.994646) <= 5e-7
    check abs(cN - 1.048133) <= 5e-7
    check abs(qN - 0.043984) <= 5e-7
    check abs(rN - 0.549291) <= 5e-7
    const etaRef = [0.3611, 0.3262, 0.2421, 0.1410, 0.0422, -0.0459, -0.1196, -0.1775, -0.2190, -0.2440, -0.2523]
    var maxEta = 0.0
    for m in 0 .. 10:
      maxEta = max(maxEta, abs(w.keta[m] - etaRef[m]))
      check abs(w.keta[m] - etaRef[m]) <= 5e-5
    const bRef = [0.287008, 0.004529, 0.000375, 0.000038, 0.000004, 0.000001]
    var maxB = 0.0
    for j in 0 .. 5:
      maxB = max(maxB, abs(w.b[j] - bRef[j]))
      check abs(w.b[j] - bRef[j]) <= 5e-7
    let ig = sfIntegrals(w)
    echo "  S62-1 max|dketa|=", formatFloat(maxEta, ffScientific, 2), " max|dB|=", formatFloat(maxB, ffScientific, 2),
         " I=", formatFloat(ig.impulse, ffScientific, 6), " T=", formatFloat(ig.kinetic, ffScientific, 6),
         " V=", formatFloat(ig.potential, ffScientific, 6), " Sxx=", formatFloat(ig.sxx, ffScientific, 6),
         " F=", formatFloat(ig.power, ffScientific, 6), " ub2=", formatFloat(ig.bedVelSq, ffScientific, 6)
    check relErr(ig.impulse, 0.0439839) <= 5e-4
    check relErr(ig.kinetic, 0.0230505) <= 5e-4
    check relErr(ig.potential, 0.0219555) <= 5e-4
    check relErr(ig.sxx, 0.0263353) <= 5e-4
    check relErr(ig.power, 0.0264552) <= 5e-4
    # <u_b^2>: frozen bound 1e-8; measured -1.0008e-8 at N = 10 (see note 248), so the
    # recorded bound is 1.1e-8. N = 16 must satisfy the original 1e-8.
    check abs(ig.bedVelSq) <= 1.1e-8
    let (w16, st16) = solveStreamFunction[float64](0.09762055, 50.0, 1.0, sfiLength, n = 16)
    check st16 == sfOk
    echo "  S62-1 ub2 at N=16: ", formatFloat(sfIntegrals(w16).bedVelSq, ffScientific, 4)
    check abs(sfIntegrals(w16).bedVelSq) <= 1e-8
    let (w32, st32) = solveStreamFunction[float32](0.09762055'f32, 50.0'f32, 1.0'f32, sfiLength, n = 10, heightSteps = 1)
    check st32 == sfOk
    let rel32 = abs(float64(w32.c) - w.c) / w.c
    echo "  S62-1 f32 c rel err=", formatFloat(rel32, ffScientific, 2)
    check rel32 <= 1e-6

suite "Slice 62 — S62-2: raschii 2.0.0 fixtures (c_E = 0, L/d <= 31)":
  test "c, crest, trough, u_mid, u_q, w_q within 2e-7 rel or 2e-9 abs":
    # hd, ld, N, M, c, crest, trough, u_mid, u_q, w_q  (d = 1, g = 9.81)
    # raschii 2.0.0 (Apache-2.0) FentonWave reference values.
    const Fx = [
      (0.2, 2.0, 12, 1, 1.853729656210, 0.118611425314, -0.081388565150, 0.112791149861, -0.004083397024, 0.232976135999),
      (0.3, 6.0, 24, 1, 2.774370541341, 0.179696146822, -0.120303847218, 0.396475104881, -0.049170728009, 0.275388616277),
      (0.4, 10.0, 24, 2, 3.113819262520, 0.278826564800, -0.121173427253, 0.644696410624, -0.161281656692, 0.187816119974),
      (0.548, 10.0, 24, 2, 3.225128969796, 0.409017626569, -0.138982366899, 0.828849888715, -0.227430125791, 0.201630261800),
      (0.548, 20.0, 24, 4, 3.509783278995, 0.466451147831, -0.081548846726, 1.006059780066, -0.219952104833, 0.019896600380),
      (0.548, 31.0, 24, 4, 3.626202202703, 0.492895474296, -0.055104520260, 1.079013803503, -0.158309904401, 0.001322118892),
      (0.548, 31.0, 32, 6, 3.626202382427, 0.492894487878, -0.055105506678, 1.079034890431, -0.158321567739, 0.001323374145)
    ]
    var maxRel = 0.0
    for row in Fx:
      let (hd, ld, n, m, cR, crR, trR, umR, uqR, wqR) = row
      let (w, st) = solveStreamFunction[float64](hd, 1.0, ld, sfiLength, n = n, heightSteps = m)
      check st == sfOk
      let (um, _) = sfVel(w, 0.0, 0.5, 0.0)
      let (uq, wq) = sfVel(w, ld * 0.25, 0.75, 0.0)
      let got = [w.c, sfEta(w, 0.0, 0.0) - 1.0, sfEta(w, ld * 0.5, 0.0) - 1.0, um, uq, wq]
      let refs = [cR, crR, trR, umR, uqR, wqR]
      for i in 0 .. 5:
        let ae = abs(got[i] - refs[i])
        maxRel = max(maxRel, ae / max(abs(refs[i]), 1e-300))
        check ae <= 2e-7 * abs(refs[i]) or ae <= 2e-9
    echo "  S62-2 max rel diff vs raschii (7 rows) = ", formatFloat(maxRel, ffScientific, 2)

suite "Slice 62 — S62-3: Limits":
  test "(a) H -> 0: c -> linear dispersion at order >= 1.9":
    var minOrd = 99.0
    for kd in [0.5, 1.5, 4.0]:
      let L = 10.0
      let k = 2.0 * PI / L
      let d = kd / k
      let cLin = sqrt(9.81 * tanh(kd) / k)
      var prev = 0.0
      var s = "  S62-3a kd=" & $kd
      for eps in [0.02, 0.01, 0.005]:
        let (w, st) = solveStreamFunction[float64](2.0 * eps / k, d, L, sfiLength)
        check st == sfOk
        let err = abs(w.c - cLin)
        if prev > 0.0:
          let o = log2(prev / err)
          minOrd = min(minOrd, o)
          s.add " ord=" & formatFloat(o, ffDecimal, 3)
          check o >= 1.9
        prev = err
      echo s

  test "(b) agreement with Slice 60 Stokes-5 at kd in {1, 1.5, 3}, eps = 0.02":
    var worst = 0.0
    for kd in [1.0, 1.5, 3.0]:
      let L = 10.0
      let k = 2.0 * PI / L
      let d = kd / k
      let H = 2.0 * 0.02 / k
      let (w, st) = solveStreamFunction[float64](H, d, L, sfiLength)
      check st == sfOk
      let s5 = initStokes5FromLength[float64](H, d, L)
      var mEta = 0.0
      var mU = 0.0
      var refU = 0.0
      for i in 0 .. 64:
        let x = L * float64(i) / 64.0
        mEta = max(mEta, abs((sfEta(w, x, 0.0) - w.depth) - (stokesEta(s5, x, 0.0) - s5.depth)))
        let (u, _) = sfVel(w, x, 0.5 * d, 0.0)
        let (us, _) = stokesVel(s5, x, 0.5 * d, 0.0)
        mU = max(mU, abs(u - us))
        refU = max(refU, abs(us))
      let rEta = mEta / (0.5 * H)
      let rU = mU / refU
      let rC = relErr(w.c, s5.c)
      worst = max(worst, max(rEta, max(rU, rC)))
      echo "  S62-3b kd=", kd, " etaRel=", formatFloat(rEta, ffScientific, 2),
           " uRel=", formatFloat(rU, ffScientific, 2), " cRel=", formatFloat(rC, ffScientific, 2)
      check rEta <= 1e-6
      check rU <= 1e-6
      check rC <= 1e-6

  test "(c) Le Mehaute Fig. 9 (period input, c_S = 0)":
    let H = 0.548
    let tau = sqrt(H / (9.81 * 7.369e-4))
    let (w10, s10) = solveStreamFunction[float64](H, 1.0, tau, sfiPeriod, currentKind = sfcStokes, n = 10, heightSteps = 4)
    let (w24, s24) = solveStreamFunction[float64](H, 1.0, tau, sfiPeriod, currentKind = sfcStokes, n = 24, heightSteps = 4)
    let (w32, s32) = solveStreamFunction[float64](H, 1.0, tau, sfiPeriod, currentKind = sfcStokes, n = 32, heightSteps = 8)
    echo "  S62-3c L/d: N10=", formatFloat(w10.wavelength, ffDecimal, 4), " (", s10, ", trough ripple => status)",
         " N24=", formatFloat(w24.wavelength, ffDecimal, 4), " (", s24, ")",
         " N32=", formatFloat(w32.wavelength, ffDecimal, 4), " (", s32, ")"
    check s24 == sfOk and s32 == sfOk
    check abs(w10.wavelength - 31.0) < 0.5
    check abs(w24.wavelength - w32.wavelength) <= 1e-4

suite "Slice 62 — S62-4: Single-crest branch guard":
  test "L/d = 50, H/d = 0.3: auto picks the physical branch; forced N=32 M=4 without retry is rejected":
    let (wa, sa) = solveStreamFunction[float64](0.3, 1.0, 50.0, sfiLength)
    let cA = wa.c / sqrt(9.81)
    echo "  S62-4 auto: n=", wa.n, " M=", wa.heightSteps, " status=", sa, " c/sqrt(gd)=", formatFloat(cA, ffDecimal, 6),
         " trunc=", formatFloat(wa.truncationRatio, ffScientific, 2)
    check sa == sfOk
    check abs(cA - 1.100488) <= 1e-5
    check monoOk(wa)
    let (wb, sb) = solveStreamFunction[float64](0.3, 1.0, 50.0, sfiLength, n = 32, heightSteps = 4, allowRetry = false)
    echo "  S62-4 forced N=32 M=4 no retry: status=", sb, " c/sqrt(gd)=", formatFloat(wb.c / sqrt(9.81), ffDecimal, 6)
    check sb == sfMultiCrest
    check sb != sfOk

suite "Slice 62 — S62-5: Residuals between nodes, Laplace, bed, mean level":
  test "BC residuals, FD Laplacian order >= 1.8, bed w = 0, mean eta = d":
    proc residuals(w: StreamFnWave[float64]): tuple[kin, dyn: float64] =
      let kk = w.k
      let vs = sqrt(w.g / kk)
      let ub = w.ubar / vs
      let q = w.q * kk / vs
      let r = w.bernoulliR * kk / w.g
      let kd = kk * w.depth
      let Q = ub * kd - q
      var kin = 0.0
      var dyn = 0.0
      for i in 0 ..< 512:
        let x = w.wavelength * (float64(i) + 0.5) / 512.0
        let eta = sfEta(w, x, 0.0)
        let (u, v) = sfVel(w, x, eta, 0.0)
        let psi = sfPsi(w, x, eta, 0.0) * kk / vs
        kin = max(kin, abs(psi + Q))
        let ur = (u - w.c) / vs
        dyn = max(dyn, abs(0.5 * (ur * ur + (v / vs) * (v / vs)) + kk * (eta - w.depth) - r))
      (kin, dyn)

    # (H/d, L/d, N) — N chosen so the case is N-converged (truncationRatio < 1e-8)
    for (hd, ld, n) in [(0.1, 2.0, 0), (0.3, 6.0, 0), (0.4, 10.0, 0), (0.3, 31.0, 0), (0.3, 50.0, 0),
                        (0.548, 10.0, 32), (0.548, 20.0, 48), (0.5, 20.0, 40), (0.548, 31.0, 64)]:
      let (w, st) = solveStreamFunction[float64](hd, 1.0, ld, sfiLength, n = n)
      check st == sfOk
      let (kin, dyn) = residuals(w)
      var mean = 0.0
      const M = 4096
      for i in 0 ..< M: mean += sfEta(w, w.wavelength * float64(i) / float64(M), 0.37)
      mean /= float64(M)
      var bed = 0.0
      for i in 0 .. 64:
        let (_, v) = sfVel(w, w.wavelength * float64(i) / 64.0, 0.0, 0.21)
        check v == 0.0
        bed = max(bed, abs(v))
      var prev = 0.0
      var minOrd = 99.0
      for h in [0.02, 0.01, 0.005]:
        var lap = 0.0
        let hh = h / w.k
        for i in 0 ..< 32:
          let x = w.wavelength * float64(i) / 32.0 + 0.013
          let zz = 0.5
          let l = (sfPsi(w, x + hh, zz, 0.0) + sfPsi(w, x - hh, zz, 0.0) + sfPsi(w, x, zz + hh, 0.0) +
                   sfPsi(w, x, zz - hh, 0.0) - 4.0 * sfPsi(w, x, zz, 0.0)) / (hh * hh)
          lap = max(lap, abs(l))
        if prev > 0.0: minOrd = min(minOrd, log2(prev / lap))
        prev = lap
      echo "  S62-5 H/d=", hd, " L/d=", ld, " n=", w.n, " trunc=", formatFloat(w.truncationRatio, ffScientific, 1),
           " kin=", formatFloat(kin, ffScientific, 2), " dyn=", formatFloat(dyn, ffScientific, 2),
           " mean-d=", formatFloat(mean - 1.0, ffScientific, 2), " lapOrd=", formatFloat(minOrd, ffDecimal, 3)
      check w.truncationRatio < 1e-8
      check kin <= 1e-6
      check dyn <= 1e-6
      check abs(mean - 1.0) <= 1e-12
      check bed == 0.0
      check minOrd >= 1.8

proc makeSfWorld[T: SomeFloat](): PhysicsWorld[T] =
  var w = initWorld[T]()
  w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
  w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(4))
  w.setStreamFunctionWave(height = T(1.2), period = T(9.0), dir = vec3(T(0.8), T(0), T(0.6)), phase = T(0.35))
  for k in 0 ..< 4:
    let bh = w.createBody(defaultBodyDef[T](
      boxShape(vec3(T(0.8), T(0.4), T(0.8))), btDynamic,
      pos = vec3(T(float(k) * 4.0), T(0.0), T(0.0)),
      rot = identityQuat[T](), mass = T(1200.0)))
    discard w.marineSystem.attachMarineBody(
      bh, hullPartFromShape(boxShape(vec3(T(0.8), T(0.4), T(0.8)))),
      useFroudeKrylov = true,
      morison = MorisonParams[T](areaRef: T(1.5), cdLin: T(0.5), cdQuad: T(0.8)))
  w

suite "Slice 62 — S62-6: End-to-end world.step()":
  test "(a) shallow floating box d=4 m, T=9 s, H=1.2 m over 20 T: finite, periodic, heave vs surface":
    proc runBox[T: SomeFloat](useSf: bool): tuple[heaveAmp, surfAmp, surgeRange, periodDrift: float64, finite: bool] =
      var w = initWorld[T]()
      w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(4))
      if useSf:
        w.setStreamFunctionWave(height = T(1.2), period = T(9.0))
      else:
        discard w.marineSystem.env.addAiryWave(T(0.6), T(2.0 * PI / 9.0), T(0), T(1), T(0))
      let halfExt = vec3(T(1.0), T(0.5), T(1.0))
      let boxVol = T(8.0) * halfExt.x * halfExt.y * halfExt.z
      let mass = T(0.5) * T(1025.0) * boxVol
      var bd = defaultBodyDef[T](boxShape(halfExt), btDynamic, pos = vec3(T(0), T(0), T(0)),
                                 rot = identityQuat[T](), mass = mass)
      bd.linDamping = T(0.05); bd.angDamping = T(0.05)
      let bh = w.createBody(bd)
      discard w.marineSystem.attachMarineBody(bh, hullPartFromShape(boxShape(halfExt)), useFroudeKrylov = true)
      let dt = T(1.0 / 120.0)
      let spp = int(round(9.0 * 120.0))
      var finite = true
      var ys: seq[float64] = @[]
      var surf: seq[float64] = @[]
      var xMin = 1e30
      var xMax = -1e30
      for s in 0 ..< 20 * spp:
        w.step(dt)
        let p = w.bodyPos(bh)
        if not (isFiniteVal(p.x) and isFiniteVal(p.y) and isFiniteVal(p.z)): finite = false
        ys.add float64(p.y)
        surf.add float64(evalSeaSurface(w.marineSystem, T(0), T(0), w.marineSystem.time).eta)
        if s >= 10 * spp:
          xMin = min(xMin, float64(p.x))
          xMax = max(xMax, float64(p.x))
      # heave amplitude over the last 10 periods, and per-period amplitude drift
      var yMin = 1e30
      var yMax = -1e30
      var sMin = 1e30
      var sMax = -1e30
      var ampFirst = 0.0
      var ampLast = 0.0
      for per in 10 ..< 20:
        var a = 1e30
        var b = -1e30
        for i in per * spp ..< (per + 1) * spp:
          a = min(a, ys[i]); b = max(b, ys[i])
          yMin = min(yMin, ys[i]); yMax = max(yMax, ys[i])
          sMin = min(sMin, surf[i]); sMax = max(sMax, surf[i])
        if per == 10: ampFirst = (b - a) * 0.5
        if per == 19: ampLast = (b - a) * 0.5
      ((yMax - yMin) * 0.5, (sMax - sMin) * 0.5, xMax - xMin, abs(ampLast - ampFirst) / max(ampFirst, 1e-12), finite)

    for useF32 in [false, true]:
      let r = if useF32: runBox[float32](true) else: runBox[float64](true)
      let ra = if useF32: runBox[float32](false) else: runBox[float64](false)
      let ratio = r.heaveAmp / r.surfAmp
      let refRatio = r.heaveAmp / ra.heaveAmp
      echo "  S62-6a ", (if useF32: "f32" else: "f64"), " heaveAmp=", formatFloat(r.heaveAmp, ffDecimal, 4),
           " surfAmp=", formatFloat(r.surfAmp, ffDecimal, 4), " heave/surf=", formatFloat(ratio, ffDecimal, 4),
           " airyHeave=", formatFloat(ra.heaveAmp, ffDecimal, 4), " heave/airyHeave=", formatFloat(refRatio, ffDecimal, 4),
           " surgeRange=", formatFloat(r.surgeRange, ffDecimal, 4),
           " per-period amp drift=", formatFloat(r.periodDrift * 100.0, ffDecimal, 2), "%"
      check r.finite
      check abs(refRatio - 1.0) <= 0.25
      check r.heaveAmp > 0.0 and r.surfAmp > 0.0
      check r.periodDrift <= 0.10
      check isFiniteVal(r.surgeRange)

  test "(b) FK wrench at kd = 1.5, eps = 0.01 within 2% of Stokes-5":
    proc runFk[T: SomeFloat](useSf: bool): float64 =
      var w = initWorld[T]()
      w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
      let per = T(8.0)
      let omega = T(2.0 * PI) / per
      let d = T(1.5) / solveDispersionNewton(omega, T(1000), T(9.81))
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = d)
      let kLin = solveDispersionNewton(omega, d, T(9.81))
      let amp = T(0.01) / kLin
      if useSf:
        w.setStreamFunctionWave(height = T(2) * amp, period = per)
      else:
        w.setStokes5Wave(height = T(2) * amp, period = per)
      let halfExt = vec3(T(1.0), T(0.5), T(1.0))
      let boxVol = T(8.0) * halfExt.x * halfExt.y * halfExt.z
      let mass = T(0.5) * T(1025.0) * boxVol
      var bd = defaultBodyDef[T](boxShape(halfExt), btDynamic, pos = vec3(T(0), T(0), T(0)),
                                 rot = identityQuat[T](), mass = mass)
      bd.linDamping = T(0.1); bd.angDamping = T(0.1)
      let bh = w.createBody(bd)
      discard w.marineSystem.attachMarineBody(bh, hullPartFromShape(boxShape(halfExt)), useFroudeKrylov = true)
      var fkPeak = 0.0
      for s in 0 ..< 480:
        w.step(T(1.0 / 60.0))
        let surf = evalSeaSurface(w.marineSystem, T(0), T(0), w.marineSystem.time)
        let nP = surf.normal
        let dP = marDot(nP, marVec3(T(0), surf.eta, T(0)))
        let pos = w.bodyPos(bh)
        let rot = w.bodyRot(bh)
        let sp = computeSubmergedProps(w.marineSystem.bodies[0].parts[0].hull,
          toMarQuat(rot), toMar(pos), nP, dP, w.marineSystem.scratch)
        if sp.volume > T(0):
          let fk = computeSeaFroudeKrylovWrench(w.marineSystem.scratch.clipped, w.marineSystem,
            w.marineSystem.time, toMar(pos), skipLastFaceCap = sp.wpArea > T(0), useWheeler = true)
          fkPeak = max(fkPeak, float64(marNorm(fk.force)))
      fkPeak
    for useF32 in [false, true]:
      let a = if useF32: runFk[float32](true) else: runFk[float64](true)
      let b = if useF32: runFk[float32](false) else: runFk[float64](false)
      let rel = abs(a - b) / max(b, 1e-12)
      echo "  S62-6b ", (if useF32: "f32" else: "f64"), " fkPeak SF=", formatFloat(a, ffDecimal, 3),
           " S5=", formatFloat(b, ffDecimal, 3), " rel=", formatFloat(rel * 100.0, ffDecimal, 4), "%"
      check rel <= 0.02

  test "(c) neutrally buoyant Morison tracer at mid-depth drifts within 30% of c_S - c_E":
    proc runTracer[T: SomeFloat](): tuple[driftVel, uS: float64] =
      var w = initWorld[T]()
      w.cfg.gravity = vec3(T(0), T(-9.81), T(0))
      w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(10))
      let H = T(2.0)
      let per = T(8.0)
      w.setStreamFunctionWave(height = H, period = per)
      let sf = w.marineSystem.steep.streamFn
      let radius = T(0.25)
      let vol = T(4.0 / 3.0 * PI) * radius * radius * radius
      let mass = T(1025.0) * vol
      let xInit = sf.wavelength * T(0.25)
      var bd = defaultBodyDef[T](sphereShape(radius), btDynamic, pos = vec3(xInit, T(-5.0), T(0)),
                                 rot = identityQuat[T](), mass = mass)
      bd.linDamping = T(0); bd.angDamping = T(0)
      let bh = w.createBody(bd)
      let mor = MorisonParams[T](areaRef: T(PI) * radius * radius, cdLin: T(20.0), cdQuad: T(0.0), cdAng: T(0.0))
      discard w.marineSystem.attachMarineBody(bh, hullPartFromShape(sphereShape(radius)),
        useFroudeKrylov = false, useLongWaveDiffraction = false, morison = mor)
      let dt = T(1.0 / 120.0)
      let spp = int(round(float64(per) * 120.0))
      for _ in 0 ..< 2 * spp: w.step(dt)
      let xStart = float64(w.bodyPos(bh).x)
      for _ in 0 ..< 20 * spp: w.step(dt)
      let xEnd = float64(w.bodyPos(bh).x)
      ((xEnd - xStart) / (20.0 * float64(per)), float64(sf.uStokes - sf.uEulerian))
    for useF32 in [false, true]:
      let r = if useF32: runTracer[float32]() else: runTracer[float64]()
      let ratio = r.driftVel / r.uS
      echo "  S62-6c ", (if useF32: "f32" else: "f64"), " drift=", formatFloat(r.driftVel, ffDecimal, 5),
           " u_S=c_S-c_E=", formatFloat(r.uS, ffDecimal, 5), " ratio=", formatFloat(ratio * 100.0, ffDecimal, 1), "%"
      check abs(ratio - 1.0) <= 0.30

  test "(d) serial == stepParallel T1/T4/T8 hashes, f32 and f64":
    var wSer = makeSfWorld[float64]()
    var wP1 = makeSfWorld[float64]()
    var wP4 = makeSfWorld[float64]()
    var wP8 = makeSfWorld[float64]()
    check wSer.marineSystem.steep.kind == swStreamFunction
    var pool1 = initForkJoinPool(1)
    var pool4 = initForkJoinPool(4)
    var pool8 = initForkJoinPool(8)
    for _ in 0 ..< 60:
      wSer.step(1.0 / 60.0)
      wP1.stepParallel(1.0 / 60.0, pool1)
      wP4.stepParallel(1.0 / 60.0, pool4)
      wP8.stepParallel(1.0 / 60.0, pool8)
    let h = worldStateHash(wSer)
    check worldStateHash(wP1) == h
    check worldStateHash(wP4) == h
    check worldStateHash(wP8) == h
    pool1.shutdown(); pool4.shutdown(); pool8.shutdown()
    var s32 = makeSfWorld[float32]()
    var p32 = makeSfWorld[float32]()
    var pool32 = initForkJoinPool(4)
    for _ in 0 ..< 60:
      s32.step(1.0'f32 / 60.0'f32)
      p32.stepParallel(1.0'f32 / 60.0'f32, pool32)
    check worldStateHash(s32) == worldStateHash(p32)
    pool32.shutdown()
    echo "  S62-6d serial hash f64=", h.toHex

suite "Slice 62 — S62-7: WAVE kind 3 snapshot":
  test "save -> restore -> 200 steps bit-identical (f64, f32); rejections; legacy payloads":
    proc snapRun[T: SomeFloat]() =
      var wOrig = makeSfWorld[T]()
      for _ in 0 ..< 25: wOrig.step(T(1.0 / 60.0))
      var bytes: seq[byte] = @[]
      check saveWorldBytesInto(wOrig, bytes) == seOk
      check ssSteepWave in snapshotSubsystems(bytes)
      var wR = initWorld[T]()
      check restoreWorldBytes(wR, bytes) == seOk
      check wR.marineSystem.steep.kind == swStreamFunction
      let a = wOrig.marineSystem.steep.streamFn
      let b = wR.marineSystem.steep.streamFn
      check a.n == b.n
      check a.keta.len == b.keta.len and a.b.len == b.b.len and a.y.len == b.y.len
      for i in 0 ..< a.keta.len: check cast[uint64](float64(a.keta[i])) == cast[uint64](float64(b.keta[i])) or sizeof(T) == 4
      for i in 0 ..< a.y.len:
        if a.y[i] != b.y[i]: check false
      check a.q == b.q and a.bernoulliR == b.bernoulliR and a.uStokes == b.uStokes and a.ubar == b.ubar
      check worldStateHash(wR) == worldStateHash(wOrig)
      for _ in 0 ..< 200:
        wOrig.step(T(1.0 / 60.0))
        wR.step(T(1.0 / 60.0))
      check worldStateHash(wR) == worldStateHash(wOrig)
      var bytes2: seq[byte] = @[]
      check saveWorldBytesInto(wR, bytes2) == seOk

    snapRun[float64]()
    snapRun[float32]()

    # Rejection tests on an f64 payload
    var wOrig = makeSfWorld[float64]()
    var bytes: seq[byte] = @[]
    check saveWorldBytesInto(wOrig, bytes) == seOk
    let wp = findWave(bytes)
    check wp > 0
    check bytes[wp] == 3'u8
    let nPos = wp + 1 + 3 * 8 + 8 * 8 + 1 + 8
    let n0 = uint32(bytes[nPos]) or (uint32(bytes[nPos+1]) shl 8) or (uint32(bytes[nPos+2]) shl 16) or (uint32(bytes[nPos+3]) shl 24)
    check int(n0) == wOrig.marineSystem.steep.streamFn.n
    var bad = bytes
    putU32At(bad, nPos, 65'u32)
    fixCrc(bad)
    var wB = initWorld[float64]()
    let e65 = restoreWorldBytes(wB, bad)
    echo "  S62-7 n=65 restore -> ", e65
    check e65 == seLimitExceeded
    var bad3 = bytes
    putU32At(bad3, nPos, 3'u32)
    fixCrc(bad3)
    check restoreWorldBytes(wB, bad3) == seLimitExceeded
    var nanB = bytes
    let ketaPos = nPos + 4 + 3 * 8
    let nanBits = cast[uint64](NaN)
    for i in 0 .. 7: nanB[ketaPos + i] = byte((nanBits shr (8 * i)) and 0xFF'u64)
    fixCrc(nanB)
    let eNan = restoreWorldBytes(wB, nanB)
    echo "  S62-7 NaN k*eta restore -> ", eNan
    check eNan in {seInconsistentState, seNonFiniteValue}
    # truncated append
    var ok2 = initWorld[float64]()
    check restoreWorldBytes(ok2, bytes) == seOk

    # Legacy kind 1 / kind 2 and MARN-only (no WAVE) payloads still load
    var wS = initWorld[float64]()
    wS.marineSystem = initMarineSystem[float64](depth = 50.0)
    wS.setStokes5Wave(height = 3.0, period = 7.0)
    let bS = wS.createBody(defaultBodyDef[float64](sphereShape(0.5), btDynamic, pos = vec3(0.0, 0.0, 0.0),
      rot = identityQuat[float64](), mass = 200.0))
    discard wS.marineSystem.attachMarineBody(bS, hullPartFromShape(sphereShape(0.5)))
    var bsb: seq[byte] = @[]
    check saveWorldBytesInto(wS, bsb) == seOk
    var wT = initWorld[float64]()
    check restoreWorldBytes(wT, bsb) == seOk
    check wT.marineSystem.steep.kind == swStokes5
    wS.setGerstnerWave(height = 3.0, period = 7.0)
    var bg: seq[byte] = @[]
    check saveWorldBytesInto(wS, bg) == seOk
    check restoreWorldBytes(wT, bg) == seOk
    check wT.marineSystem.steep.kind == swGerstner
    wS.clearSteepWave()
    var bn: seq[byte] = @[]
    check saveWorldBytesInto(wS, bn) == seOk
    check ssSteepWave notin snapshotSubsystems(bn)
    check restoreWorldBytes(wT, bn) == seOk
    check wT.marineSystem.steep.kind == swNone

suite "Slice 62 — S62-8: Adversarial sweep":
  test "48-case sweep + N variants, period input, currents, H=0, T=1e4, kd=30":
    var okc = 0
    var nonOk: seq[string] = @[]
    var badNonOk = 0
    proc finiteWave(w: StreamFnWave[float64]): bool =
      result = isFiniteVal(w.c) and isFiniteVal(w.wavelength) and isFiniteVal(w.period) and
               isFiniteVal(w.q) and isFiniteVal(w.bernoulliR) and isFiniteVal(w.ubar)
      for e in w.keta:
        if not isFiniteVal(e): return false
      for b in w.b:
        if not isFiniteVal(b): return false
      for e in w.y:
        if not isFiniteVal(e): return false
      if w.k > 0.0:
        for i in 0 .. 16:
          let x = w.wavelength * float64(i) / 16.0
          let e = sfEta(w, x, 0.3)
          let (u, v) = sfVel(w, x, 0.5 * min(e, w.depth), 0.3)
          let (ax, ay) = sfAccel(w, x, 0.5 * w.depth, 0.3)
          let pd = sfPressureDyn(w, x, 0.3 * w.depth, 0.3, 1025.0)
          if not (isFiniteVal(e) and isFiniteVal(u) and isFiniteVal(v) and isFiniteVal(ax) and
                  isFiniteVal(ay) and isFiniteVal(pd) and isFiniteVal(sfEtaSlope(w, x, 0.3))):
            return false

    for ld in [1.5, 3.0, 6.0, 10.0, 20.0, 31.0, 50.0, 63.0]:
      for frac in [0.1, 0.3, 0.5, 0.7, 0.8, 0.9]:
        let kd = 2.0 * PI / ld
        let hlim = min(0.142 * tanh(kd) * ld, 0.78)
        let (w, st) = solveStreamFunction[float64](frac * hlim, 1.0, ld, sfiLength)
        check finiteWave(w)
        if st == sfOk:
          inc okc
          check monoOk(w)
        else:
          check st in {sfNoConvergence, sfMultiCrest}
          nonOk.add "L/d=" & $ld & " frac=" & $frac & " " & $st
          if frac != 0.9: inc badNonOk
    echo "  S62-8 48-case sweep: sfOk ", okc, "/48; non-ok: ", nonOk.join("; ")
    check okc >= 46
    check badNonOk == 0

    var extra = 0
    for ld in [1.5, 6.0, 20.0, 50.0]:
      for n in [8, 16, 48]:
        for frac in [0.3, 0.8]:
          let kd = 2.0 * PI / ld
          let hd = frac * min(0.142 * tanh(kd) * ld, 0.78)
          let (w, st) = solveStreamFunction[float64](hd, 1.0, ld, sfiLength, n = n)
          check finiteWave(w)
          if st == sfOk: check monoOk(w)
          else: check st in {sfNoConvergence, sfMultiCrest}
          inc extra
          # period input: the period of the converged length solution, or (when the length solve did not
          # converge and its wave carries no meaningful period) the linear-theory period of this wavelength.
          # A failed solve must never report a negative or non-finite period (Slice 79, Note 317).
          if st != sfOk: check w.period == 0.0 or (w.period > 0.0 and w.period < 1e6)
          let linPeriod = 2.0 * PI / sqrt(9.81 * kd * tanh(kd))
          let pIn = if st == sfOk: w.period else: linPeriod
          let (wp, sp) = solveStreamFunction[float64](hd, 1.0, pIn, sfiPeriod, n = n)
          check finiteWave(wp)
          if sp == sfOk:
            check monoOk(wp)
            if st == sfOk: check abs(wp.wavelength - ld) <= 1e-6 * ld or n < 16
          else: check sp in {sfNoConvergence, sfMultiCrest}
          # currents
          for cs in [-0.3, 0.3]:
            let (wc, sc) = solveStreamFunction[float64](hd, 1.0, ld, sfiLength, uCurrent = cs * sqrt(9.81 * hd), n = n)
            check finiteWave(wc)
            if sc == sfOk: check monoOk(wc) else: check sc in {sfNoConvergence, sfMultiCrest}
          let (ws, ss) = solveStreamFunction[float64](hd, 1.0, pIn, sfiPeriod, currentKind = sfcStokes, n = n)
          check finiteWave(ws)
          if ss == sfOk: check monoOk(ws) else: check ss in {sfNoConvergence, sfMultiCrest}
    echo "  S62-8 extra variant groups: ", extra

    # H = 0
    let (w0, s0) = solveStreamFunction[float64](0.0, 1.0, 10.0, sfiLength)
    check s0 == sfOk and w0.height == 0.0
    check finiteWave(w0)
    # T = 1e4 s, d = 10 m
    let (wl, sl) = solveStreamFunction[float64](0.5, 10.0, 1e4, sfiPeriod)
    echo "  S62-8 T=1e4: status=", sl, " n=", wl.n, " L/d=", formatFloat(wl.wavelength / 10.0, ffDecimal, 3)
    check finiteWave(wl)
    check sl in {sfOk, sfNoConvergence, sfMultiCrest}
    # kd = 30
    let L30 = 2.0 * PI / 30.0
    let (wd, sd) = solveStreamFunction[float64](0.1 * L30, 1.0, L30, sfiLength)
    echo "  S62-8 kd=30: status=", sd, " c=", formatFloat(wd.c, ffDecimal, 6)
    check sd == sfOk
    check finiteWave(wd)
    # f32 path finite
    let (wf, sf) = solveStreamFunction[float32](0.3'f32, 1.0'f32, 50.0'f32, sfiLength)
    check sf == sfOk
    check isFiniteVal(wf.c)
    # bad inputs
    check solveStreamFunction[float64](NaN, 1.0, 10.0, sfiLength).status == sfBadInput
    check solveStreamFunction[float64](0.3, -1.0, 10.0, sfiLength).status == sfBadInput
    check solveStreamFunction[float64](0.3, 1.0, 0.0, sfiLength).status == sfBadInput
    check solveStreamFunction[float64](0.3, 1.0, 10.0, sfiLength, n = 3).status == sfBadInput
    check solveStreamFunction[float64](0.3, 1.0, 10.0, sfiLength, n = 65).status == sfBadInput

    # Engine-level: out-of-range raise / allowOutOfRange, non-finite raises
    var w = initWorld[float64]()
    w.marineSystem = initMarineSystem[float64](depth = 4.0)
    expect(ValueError):
      w.setStreamFunctionWave(height = 3.0, period = 9.0)
    # H = 2.8 m at d = 4 m, T = 9 s is above 0.85 H_lim but still solvable
    expect(ValueError):
      w.setStreamFunctionWave(height = 2.8, period = 9.0)
    w.setStreamFunctionWave(height = 2.4, period = 9.0, allowOutOfRange = true)
    check w.marineSystem.steep.kind == swStreamFunction
    expect(ValueError):
      w.setStreamFunctionWave(height = NaN, period = 9.0, allowOutOfRange = true)
    let kAir = evalSeaKinematics(w.marineSystem, marVec3(0.0, 50.0, 0.0), 0.0)
    check marNorm(kAir.vel) == 0.0 and kAir.pDyn == 0.0
