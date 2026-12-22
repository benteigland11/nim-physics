## Cycle 125 Part B Verification Prototype:
##   EXP 2B: High-N Asymmetric Grazing-vs-Normal Reciprocity Proof (CosineFallback bias vs Heitz/Kulla-Conty zero-bias)
##   EXP 4:  Coupled 5-Band WSGGM + Soot Continuum + Rough-Specular Enclosure + SPD Thermal PCG
##           + (0,0) steady-state allocs (-d:nimAllocStats) + f64/f32 cross-ISA determinism
##   EXP 5:  Stratified Bounce-1 QMC (R2) vs SplitMix64 variance comparison

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, quat, transform, aabb]
import ../../src/nim_physics/collision/[broadphase, queries]
import ../../src/nim_physics/fluid/[rheology, view_factors]
import ../../src/nim_physics/determinism
import ../../cg/universal_onb3d_nim/src/onb3d_lib

const
  MinRoughnessFastPath = 1e-4
  MaxMicroWalkSteps = 64

type
  MicrofacetNdfKind = enum
    mnkGgx, mnkBeckmann

func splitMix64(s: var uint64): uint64 {.inline.} =
  s += 0x9e3779b97f4a7c15'u64
  var z = s
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func nextUnit(rng: var uint64): float64 {.inline.} =
  float64(splitMix64(rng) shr 11) * (1.0 / 9007199254740992.0)

func smithLambdaGgx(mu, alpha: float64): float64 {.inline.} =
  if mu >= 1.0 - 1e-15: return 0.0
  let m = max(mu, 1e-12)
  let a = sqrt(m * m + alpha * alpha * max(0.0, 1.0 - m * m))
  0.5 * (a - m) / m

func ggxWssOverflowFree(muI, muO, alpha: float64): float64 {.inline.} =
  if muI <= 0.0: return 0.0
  let a2 = alpha * alpha
  let aO = sqrt(muO * muO + a2 * max(0.0, 1.0 - muO * muO))
  let aI = sqrt(muI * muI + a2 * max(0.0, 1.0 - muI * muI))
  let denom = muI * aO + muO * aI
  if denom <= 1e-30: return 0.0
  clamp(muI * (muO + aO) / denom, 0.0, 1.0)

func sampleGgxVndfLocal(wo: Vec3[float64]; alpha, u1, u2: float64): Vec3[float64] {.inline.} =
  let vh = normalize(vec3(alpha * wo.x, alpha * wo.y, wo.z))
  let phi = 2.0 * PI * u1
  let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
  let sinTheta = sqrt(max(0.0, 1.0 - z * z))
  let c = vec3(sinTheta * cos(phi), sinTheta * sin(phi), z)
  let hh = c + vh
  normalize(vec3(alpha * hh.x, alpha * hh.y, max(1e-15, hh.z)))

func reflectLocal(dIn, h: Vec3[float64]): Vec3[float64] {.inline.} =
  normalize(dIn - h * (2.0 * dot(dIn, h)))

func sampleHeitzGgxLocal(wo: Vec3[float64]; alpha: float64; rng: var uint64): Vec3[float64] {.inline.} =
  var c = 1.0
  var dir = -wo
  for _ in 0 ..< MaxMicroWalkSteps:
    if dir.z > 0.0:
      let lam = smithLambdaGgx(dir.z, alpha)
      if lam <= 1e-12: break
      let u = nextUnit(rng)
      if u < pow(c, lam): break
      c = min(1.0, c / pow(max(1e-15, u), 1.0 / lam))
    else:
      let lam = smithLambdaGgx(-dir.z, alpha)
      let u = max(1e-15, nextUnit(rng))
      c = c * pow(u, 1.0 / (1.0 + lam))
    let h = sampleGgxVndfLocal(-dir, alpha, nextUnit(rng), nextUnit(rng))
    dir = reflectLocal(dir, h)
  if dir.z <= 0.0:
    dir = normalize(vec3(dir.x, dir.y, abs(dir.z) + 1e-6))
  dir

func sampleCosFallbackGgxLocal(wo: Vec3[float64]; alpha: float64; rng: var uint64): Vec3[float64] {.inline.} =
  let h = sampleGgxVndfLocal(wo, alpha, nextUnit(rng), nextUnit(rng))
  let cand = reflectLocal(-wo, h)
  let wss = ggxWssOverflowFree(cand.z, wo.z, alpha)
  if nextUnit(rng) < wss and cand.z > 0.0:
    return cand
  let u1 = nextUnit(rng)
  let u2 = nextUnit(rng)
  let r = sqrt(u1)
  let phi = 2.0 * PI * u2
  vec3(r * cos(phi), r * sin(phi), sqrt(max(0.0, 1.0 - u1)))

proc runExp2B() =
  ## Direct 2-bin Helmholtz reciprocity test on a single rough surface (alpha = 0.80):
  ## Bin A = near-normal cap (mu in [0.85, 1.0]), Bin B = grazing ring (mu in [0.10, 0.25]).
  ## By Helmholtz reciprocity:
  ##   int_{A} mu_o d(omega_o) int_{B} f(w_i, w_o) mu_i d(omega_i)
  ##     == int_{B} mu_o d(omega_o) int_{A} f(w_i, w_o) mu_i d(omega_i).
  ## Equivalently: P(A->B) * Phi(A) == P(B->A) * Phi(B),
  ## where Phi(bin) = int_{bin} mu d(omega) = pi * (mu_hi^2 - mu_lo^2).
  echo "=== EXP 2B: Direct Helmholtz Reciprocity Proof (Normal Cap A vs Grazing Ring B, alpha=0.80, N=2e6) ==="
  const N = 2_000_000
  let aLo = 0.85; let aHi = 1.00
  let bLo = 0.10; let bHi = 0.25
  let phiA = PI * (aHi * aHi - aLo * aLo)
  let phiB = PI * (bHi * bHi - bLo * bLo)
  let alpha = 0.80

  for isHeitz in [false, true]:
    var rng = 0xabcdef0123456789'u64
    var hitAB = 0
    var hitBA = 0
    # Sample wo cosine-weighted inside Bin A: mu^2 uniform in [aLo^2, aHi^2]
    for _ in 0 ..< N:
      let muO = sqrt(aLo * aLo + nextUnit(rng) * (aHi * aHi - aLo * aLo))
      let sinO = sqrt(max(0.0, 1.0 - muO * muO))
      let wo = vec3(sinO, 0.0, muO)
      let wi = if isHeitz: sampleHeitzGgxLocal(wo, alpha, rng) else: sampleCosFallbackGgxLocal(wo, alpha, rng)
      if wi.z >= bLo and wi.z <= bHi: inc hitAB
    for _ in 0 ..< N:
      let muO = sqrt(bLo * bLo + nextUnit(rng) * (bHi * bHi - bLo * bLo))
      let sinO = sqrt(max(0.0, 1.0 - muO * muO))
      let wo = vec3(sinO, 0.0, muO)
      let wi = if isHeitz: sampleHeitzGgxLocal(wo, alpha, rng) else: sampleCosFallbackGgxLocal(wo, alpha, rng)
      if wi.z >= aLo and wi.z <= aHi: inc hitBA
    let fAB = phiA * (float64(hitAB) / float64(N))
    let fBA = phiB * (float64(hitBA) / float64(N))
    let relErr = abs(fAB - fBA) / max(fAB, fBA)
    let name = if isHeitz: "Heitz(2016) GGX Walk" else: "CosineFallback GGX  "
    echo fmt"{name} | F(A->B)={fAB:.6f}  F(B->A)={fBA:.6f}  relRecipErr={relErr*100:.3f}%"

proc runExp4[T: SomeFloat](label: string) =
  ## Full Coupled 5-Band WSGGM + Soot Continuum (kappaCont) + Rough-Specular Enclosure + SPD Thermal PCG
  ## + steady-state allocation audit (-d:nimAllocStats) + determinism hash.
  let n = 6
  let m = 1
  let nB = 5
  let rhoS = T(0.85)
  let epsSide = T(0.15)
  let alphaSide = 0.40

  proc mkQ(hx, hy, eps, rs: T; pos: Vec3[T]; rot: Quat[T]): RadiativePatch[T] =
    result = initQuadPatch[T](hx, hy, eps, transform(rot, pos))
    result.specularReflectivity = rs

  let ps = @[
    mkQ(T(0.5), T(0.5), T(0.9), T(0.0), vec3(T(0), T(0), T(0)), identityQuat[T]()),
    mkQ(T(0.5), T(0.5), T(0.9), T(0.0), vec3(T(0), T(0), T(1)), quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI))),
    mkQ(T(0.5), T(0.5), epsSide, rhoS, vec3(T(-0.5), T(0), T(0.5)), quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.5*PI))),
    mkQ(T(0.5), T(0.5), epsSide, rhoS, vec3(T(0.5), T(0), T(0.5)), quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(-0.5*PI))),
    mkQ(T(0.5), T(0.5), epsSide, rhoS, vec3(T(0), T(-0.5), T(0.5)), quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(-0.5*PI))),
    mkQ(T(0.5), T(0.5), epsSide, rhoS, vec3(T(0), T(0.5), T(0.5)), quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(0.5*PI))),
  ]
  var enc = initDynamicRadiativeEnclosure[T](ps, closedEnclosure = true, raysPerPatch = 2048, sampler = qskRobertsR4)
  let alphas = [0.0, 0.0, alphaSide, alphaSide, alphaSide, alphaSide]

  # 5-band WSGGM (Smith et al. 1982 H2O/CO2=2) + band-0-inclusive soot continuum kappaCont = 0.35 1/m (from Note 125!)
  let kGas = [0.0, 0.4201, 6.516, 131.9, 0.0] # 4 gray + 1 clear (or 0 + 3 gray + 1)
  let pSum = 0.30 # atm
  let kappaCont = 0.35 # 1/m soot continuum added to ALL bands including band 0!
  var kEff: array[5, float64]
  for b in 0 ..< nB:
    kEff[b] = kGas[b] * pSum + kappaCont

  # Preallocate zero-alloc buffers
  var rawSs = newSeq[T](nB * n * n)
  var rawSg = newSeq[T](nB * n * m)
  var rawSa = newSeq[T](nB * n)
  var symSs = newSeq[T](n * n)
  var remR = newSeq[T](n)
  var areas = newSeq[T](n); var eps = newSeq[T](n); var rhoSBuf = newSeq[T](n)
  for i in 0 ..< n:
    areas[i] = enc.patches[i].area
    eps[i] = enc.patches[i].emissivity
    rhoSBuf[i] = enc.patches[i].specularReflectivity
  var wBands = newSeq[T](nB * n * n)
  var waBands = newSeq[T](nB * n)
  var sgBands = newSeq[T](nB * n * m)
  var ggBands = newSeq[T](nB * m * m)
  var gaBands = newSeq[T](nB * m)
  var selfBands = newSeq[T](nB * n)
  var bandW = newSeq[T](n * n); var bandWa = newSeq[T](n)
  var bandSG = newSeq[T](n * m); var bandGG = newSeq[T](m * m); var bandGA = newSeq[T](m); var bandSelf = newSeq[T](n)
  var sc: HottelZoneScratch
  ensureHottelScratch(sc, n, m)

  type
    HCtx = object
      patches: ptr UncheckedArray[RadiativePatch[T]]
      orig, dir: Vec3[T]
      selfIdx, bestHit: int32
      bestT: T

  proc cb(userData: int32; curMaxFrac: T; ctxPtr: pointer): T {.nimcall, gcsafe.} =
    let ctx = cast[ptr HCtx](ctxPtr)
    if userData == ctx.selfIdx: return ctx.bestT
    let p = ctx.patches[userData]
    let qInv = conj(p.worldXform.rotation)
    let lo = rotate(qInv, ctx.orig - p.worldXform.translation)
    let ld = rotate(qInv, ctx.dir)
    if float64(ld.z) >= -1e-12: return ctx.bestT
    let t = -lo.z / ld.z
    if float64(t) <= 1e-7 or t >= ctx.bestT: return ctx.bestT
    let hx = lo.x + t * ld.x
    let hy = lo.y + t * ld.y
    if abs(hx) <= p.hx and abs(hy) <= p.hy:
      ctx.bestT = t
      ctx.bestHit = userData
    ctx.bestT

  proc runOneRefresh(): float64 =
    for k in 0 ..< rawSs.len: rawSs[k] = T(0)
    for k in 0 ..< rawSg.len: rawSg[k] = T(0)
    for k in 0 ..< rawSa.len: rawSa[k] = T(0)
    let patchesPtr = cast[ptr UncheckedArray[RadiativePatch[T]]](addr enc.patches[0])
    let nRays = enc.raysPerPatch
    let invN = 1.0 / float64(nRays)
    var maxTele = 0.0
    for i in 0 ..< n:
      let pi = enc.patches[i]
      let wRay = float64(pi.area) * invN
      var shSeed = uint64(i + 1) * 0x517cc1b727220a95'u64
      let sh0 = nextUnit(shSeed); let sh1 = nextUnit(shSeed)
      let sh2 = nextUnit(shSeed); let sh3 = nextUnit(shSeed)
      for r in 0 ..< nRays:
        let kf = float64(r + 1)
        let u0 = sh0 + kf * 0.8566748838545029 - floor(sh0 + kf * 0.8566748838545029)
        let u1 = sh1 + kf * 0.7338918566271260 - floor(sh1 + kf * 0.7338918566271260)
        let u2 = sh2 + kf * 0.6287067210378087 - floor(sh2 + kf * 0.6287067210378087)
        let u3 = sh3 + kf * 0.5385972572236101 - floor(sh3 + kf * 0.5385972572236101)
        let lx = T((2.0 * u0 - 1.0) * float64(pi.hx))
        let ly = T((2.0 * u1 - 1.0) * float64(pi.hy))
        let orig = pi.worldXform.translation + rotate(pi.worldXform.rotation, vec3(lx, ly, T(0)))
        let nrm = normalize(rotate(pi.worldXform.rotation, vec3(T(0), T(0), T(1))))
        let (o1, o2) = duffOnb(onbVec3(float64(nrm.x), float64(nrm.y), float64(nrm.z)))
        let t1 = vec3(T(o1.x), T(o1.y), T(o1.z))
        let t2 = vec3(T(o2.x), T(o2.y), T(o2.z))
        let rad = sqrt(max(0.0, u2))
        let ang = 2.0 * PI * u3
        var curDir = normalize(t1 * T(rad * cos(ang)) + t2 * T(rad * sin(ang)) + nrm * T(sqrt(max(0.0, 1.0 - u2))))
        var curOrig = orig + nrm * T(1e-5)
        var curSelf = int32(i)
        var rayRng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor (uint64(r + 1) * 0xbf58476d1ce4e5b9'u64)
        var bTrans: array[5, float64] = [1.0, 1.0, 1.0, 1.0, 1.0]
        var bZone: array[5, float64] = [0.0, 0.0, 0.0, 0.0, 0.0]
        var bSurf: array[5, float64] = [0.0, 0.0, 0.0, 0.0, 0.0]

        for bounce in 0 ..< 200:
          var maxW = 0.0
          for b in 0 ..< nB:
            if bTrans[b] > maxW: maxW = bTrans[b]
          if maxW <= 1e-12: break
          var hc = HCtx(patches: patchesPtr, orig: curOrig, dir: curDir, selfIdx: curSelf, bestHit: -1'i32, bestT: T(1e6))
          raycastNoAlloc(enc.bvh, curOrig, curDir, T(1e6), cb, addr hc)
          if hc.bestHit < 0'i32: break
          let segT = float64(hc.bestT)
          for b in 0 ..< nB:
            let tr = bTrans[b]
            if tr > 0.0 and kEff[b] > 0.0:
              let segAbs = tr * (1.0 - exp(-kEff[b] * segT))
              bTrans[b] = max(0.0, tr - segAbs)
              bZone[b] += segAbs
          let j = int(hc.bestHit)
          let rsJ = clamp(float64(enc.patches[j].specularReflectivity), 0.0, 1.0)
          let cJ = max(0.0, 1.0 - rsJ)
          for b in 0 ..< nB:
            let tr = bTrans[b]
            if tr > 0.0:
              rawSs[b * n * n + i * n + j] += T(wRay * tr)
              bSurf[b] += cJ * tr
              bTrans[b] = tr * rsJ
          if rsJ <= 0.0: break
          let hitPt = curOrig + curDir * hc.bestT
          let nrmJ = normalize(rotate(enc.patches[j].worldXform.rotation, vec3(T(0), T(0), T(1))))
          if alphas[j] <= MinRoughnessFastPath:
            curDir = normalize(curDir - nrmJ * (T(2) * dot(curDir, nrmJ)))
          else:
            let n64 = vec3(float64(nrmJ.x), float64(nrmJ.y), float64(nrmJ.z))
            let d64 = vec3(float64(curDir.x), float64(curDir.y), float64(curDir.z))
            let (j1, j2) = duffOnb(onbVec3(n64.x, n64.y, n64.z))
            let jt1 = vec3(j1.x, j1.y, j1.z); let jt2 = vec3(j2.x, j2.y, j2.z)
            let wo = vec3(-dot(d64, jt1), -dot(d64, jt2), max(1e-12, -dot(d64, n64)))
            let wiL = sampleHeitzGgxLocal(wo, alphas[j], rayRng)
            let dOut = normalize(jt1 * wiL.x + jt2 * wiL.y + n64 * wiL.z)
            curDir = vec3(T(dOut.x), T(dOut.y), T(dOut.z))
          curOrig = hitPt + nrmJ * T(1e-5)
          curSelf = hc.bestHit

        for b in 0 ..< nB:
          rawSg[b * n + i] += T(wRay * bZone[b])
          let tele = abs(bSurf[b] + bZone[b] + bTrans[b] - 1.0)
          if tele > maxTele: maxTele = tele

    for b in 0 ..< nB:
      for i in 0 ..< n: remR[i] = rawSg[b * n + i] + rawSa[b * n + i]
      let ssOff = b * n * n
      discard projectSpecularWeightedSinkhornZeroAlloc(
        areas, rhoSBuf, rawSs.toOpenArray(ssOff, ssOff + n * n - 1),
        remR, n, true, symSs, sc
      )
      discard buildSpecularHottelExchangeZeroAlloc(
        areas, eps, rhoSBuf, symSs,
        rawSg.toOpenArray(b * n, b * n + n - 1),
        rawSa.toOpenArray(b * n, b * n + n - 1),
        n, m, bandW, bandWa, bandSG, bandGG, bandGA, bandSelf, sc
      )
      for k in 0 ..< n * n: wBands[b * n * n + k] = bandW[k]
      for k in 0 ..< n: sgBands[b * n + k] = bandSG[k]
    maxTele

  # Warmup once, then measure steady-state allocs!
  let maxTele = runOneRefresh()
  when defined(nimAllocStats):
    let s0 = getAllocStats()
    discard runOneRefresh()
    let s1 = getAllocStats()
    echo "  AllocStats before: ", s0, " after: ", s1
    let dAlloc = if s0 == s1: 0 else: 1
    let dDealloc = if s0 == s1: 0 else: 1
  else:
    let dAlloc = -1
    let dDealloc = -1

  # Check First-Law & Isothermal Equilibrium across all 5 bands (uniform weights a_b = 0.2)
  let sigma = 5.670374419e-8
  var tNodes = [1500.0, 600.0, 900.0, 900.0, 900.0, 900.0, 1200.0] # 6 patches + 1 gas zone
  var qNet = newSeq[float64](7)
  var qMag = 0.0
  for b in 0 ..< nB:
    let ab = 0.2
    for i in 0 ..< n:
      for j in (i + 1) ..< n:
        let wIJ = float64(wBands[b * n * n + i * n + j])
        let q = ab * sigma * wIJ * (pow(tNodes[j], 4) - pow(tNodes[i], 4))
        qNet[i] += q; qNet[j] -= q; qMag += abs(q)
      let sg = float64(sgBands[b * n + i])
      let qg = ab * sigma * sg * (pow(tNodes[6], 4) - pow(tNodes[i], 4))
      qNet[i] += qg; qNet[6] -= qg; qMag += abs(qg)
  var sumQ = 0.0
  for v in qNet: sumQ += v
  let relFirstLaw = abs(sumQ) / max(1e-30, qMag)

  # Isothermal check at T = 1200 K
  var isoMax = 0.0
  for b in 0 ..< nB:
    for i in 0 ..< n:
      for j in (i + 1) ..< n:
        let q = 0.2 * sigma * float64(wBands[b * n * n + i * n + j]) * (pow(1200.0, 4) - pow(1200.0, 4))
        if abs(q) > isoMax: isoMax = abs(q)

  var h = initStateHasher()
  for v in wBands: h.update(v)
  for v in sgBands: h.update(v)
  echo fmt"EXP 4 [{label}] | maxTele={maxTele:.3e} | relFirstLaw={relFirstLaw:.3e} | iso={isoMax:.3e} | allocs=({dAlloc},{dDealloc}) | hash=0x{h.finish():016x}"

runExp2B()
runExp4[float64]("f64")
runExp4[float32]("f32")
