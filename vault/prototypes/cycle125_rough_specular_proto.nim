## Cycle 125 (Slot 1 — Build Slice 32 Research Part B) Live Prototype
## Sub-Grid / Adaptive Rough-Specular (GGX & Beckmann Microfacet) Radiative Enclosures
##
## Compares 4 rough-specular models head-to-head on live DynamicBvh + Weighted Sinkhorn-Knopp
## + Hottel-Gebhart Cholesky + WSGGM/Soot SPD Thermal PCG:
##   M1: Naive Single-Scattering GGX (no MS compensation) -> measures white-furnace energy loss
##   M2: GGX + Naive Cosine Fallback (energy conserving, non-reciprocal) -> measures reciprocity break
##   M3: GGX + Kulla-Conty (2017) Reciprocal MS Lobe -> reciprocal + energy conserving
##   M4: Heitz et al. (2016) Exact Smith Multiple-Scattering Micro-Walk (GGX & Beckmann)
##
## Compile & run from /workspace/nim-physics:
##   nim c -r -d:release --mm:arc --passC:-ffp-contract=off vault/prototypes/cycle125_rough_specular_proto.nim

import std/[math, strformat, times]
import ../../src/nim_physics/math/[vec3, quat, transform, aabb]
import ../../src/nim_physics/collision/[broadphase, queries]
import ../../src/nim_physics/fluid/[rheology, view_factors]
import ../../src/nim_physics/determinism
import ../../cg/universal_onb3d_nim/src/onb3d_lib

type
  MicrofacetNdfKind = enum
    mnkGgx,
    mnkBeckmann

  RoughModelKind = enum
    rmkNaiveSS,         # M1: single-scattering GGX (weight *= w_ss)
    rmkCosineFallback,  # M2: GGX VNDF accept w_ss, else cosine hemisphere (non-reciprocal)
    rmkKullaConty,      # M3: GGX VNDF accept w_ss, else Kulla-Conty p_ms ~ (1 - E(mu))*mu
    rmkHeitzWalkGgx,    # M4a: Heitz (2016) exact Smith MS micro-walk, GGX NDF
    rmkHeitzWalkBeck    # M4b: Heitz (2016) exact Smith MS micro-walk, Beckmann NDF

const
  MinRoughnessFastPath = 1e-4
  MaxMicroWalkSteps = 64

func splitMix64(s: var uint64): uint64 {.inline.} =
  s += 0x9e3779b97f4a7c15'u64
  var z = s
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func u64ToUnit(x: uint64): float64 {.inline.} =
  float64(x shr 11) * (1.0 / 9007199254740992.0)

func nextUnit(rng: var uint64): float64 {.inline.} =
  u64ToUnit(splitMix64(rng))

# ---- Overflow-free Smith Lambda functions (GGX & Beckmann) ----

func smithLambdaGgx(mu, alpha: float64): float64 {.inline.} =
  ## Exact GGX Smith Lambda(theta) without tan(theta) overflow near grazing.
  if mu >= 1.0 - 1e-15: return 0.0
  let m = max(mu, 1e-12)
  let sin2 = max(0.0, 1.0 - m * m)
  let a = sqrt(m * m + alpha * alpha * sin2)
  0.5 * (a - m) / m

func smithLambdaBeckmann(mu, alpha: float64): float64 {.inline.} =
  ## Exact Beckmann Smith Lambda(a) = (erf(a) - 1)/2 + exp(-a^2)/(2*a*sqrt(pi)),
  ## where a = mu / (alpha * sqrt(1 - mu^2)).
  if mu >= 1.0 - 1e-15: return 0.0
  let m = max(mu, 1e-12)
  let s = sqrt(max(1e-30, 1.0 - m * m))
  let a = m / (max(alpha, 1e-12) * s)
  if a >= 6.0: return 0.0
  0.5 * (erf(a) - 1.0) + exp(-a * a) / (2.0 * a * sqrt(PI))

func smithLambda(mu, alpha: float64; ndf: MicrofacetNdfKind): float64 {.inline.} =
  case ndf
  of mnkGgx: smithLambdaGgx(mu, alpha)
  of mnkBeckmann: smithLambdaBeckmann(mu, alpha)

func ggxWssOverflowFree(muI, muO, alpha: float64): float64 {.inline.} =
  ## Exact height-correlated Smith GGX single-scattering weight G2/G1 = (1+L(o))/(1+L(i)+L(o))
  ## written without any division by muI or muO.
  if muI <= 0.0: return 0.0
  let a2 = alpha * alpha
  let aO = sqrt(muO * muO + a2 * max(0.0, 1.0 - muO * muO))
  let aI = sqrt(muI * muI + a2 * max(0.0, 1.0 - muI * muI))
  let denom = muI * aO + muO * aI
  if denom <= 1e-30: return 0.0
  clamp(muI * (muO + aO) / denom, 0.0, 1.0)

# ---- Dupuy & Benyoub (2023) Spherical-Cap GGX VNDF Sampling ----

func sampleGgxVndfLocal(wo: Vec3[float64]; alpha, u1, u2: float64): Vec3[float64] {.inline.} =
  ## Samples a visible microfacet normal h in local patch frame (+Z = normal)
  ## using Dupuy & Benyoub (2023) spherical-cap construction (zero ONB, zero loops).
  let vh = normalize(vec3(alpha * wo.x, alpha * wo.y, wo.z))
  let phi = 2.0 * PI * u1
  let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
  let sinTheta = sqrt(max(0.0, 1.0 - z * z))
  let c = vec3(sinTheta * cos(phi), sinTheta * sin(phi), z)
  let hh = c + vh
  normalize(vec3(alpha * hh.x, alpha * hh.y, max(1e-15, hh.z)))

# ---- Heitz (2014) Slope-Space Beckmann VNDF Sampling ----

func erfinvApprox(xIn: float64): float64 {.inline.} =
  ## Winitzki/Giles high-accuracy erfinv + 2 Halley refinement steps (exact to ~1e-15).
  let x = clamp(xIn, -0.999999999999, 0.999999999999)
  let ax = abs(x)
  let sgn = if x < 0.0: -1.0 else: 1.0
  var y: float64
  if ax <= 0.7:
    let z = x * x
    # Rational approximation for central region
    y = x * (((-0.140543331 * z + 0.914624893) * z - 1.645349621) * z + 0.886226899) /
            ((((0.012229801 * z - 0.329097515) * z + 1.442710462) * z - 2.118377725) * z + 1.0)
  else:
    let z = sqrt(-ln(0.5 * (1.0 - ax)))
    y = sgn * (((1.641345311 * z + 3.429567803) * z - 1.624906493) * z - 1.970840454) /
              ((1.637067800 * z + 3.543889200) * z + 1.0)
  # 2 Halley steps -> full float64 precision
  let twoOverSqrtPi = 2.0 / sqrt(PI)
  for _ in 0 ..< 2:
    let err = erf(y) - x
    let d1 = twoOverSqrtPi * exp(-y * y)
    let denom = d1 - err * y
    if abs(denom) > 1e-30:
      y -= err / denom
  y

func sampleBeckmannVndfLocal(wo: Vec3[float64]; alpha, u1, u2: float64): Vec3[float64] {.inline.} =
  ## Heitz (2014/2016) exact Beckmann VNDF slope sampling for ALL wo.z in (-1, 1] (signed!).
  let v = normalize(vec3(alpha * wo.x, alpha * wo.y, wo.z))
  let cosTheta = clamp(v.z, -1.0 + 1e-12, 1.0)
  let sinTheta = sqrt(max(0.0, 1.0 - cosTheta * cosTheta))
  var slopeX, slopeY: float64
  if sinTheta < 1e-7:
    if cosTheta > 0.0:
      let r = sqrt(-ln(max(1e-15, 1.0 - u1)))
      let phi = 2.0 * PI * u2
      slopeX = r * cos(phi)
      slopeY = r * sin(phi)
    else:
      return vec3(0.0, 0.0, 1.0)
  else:
    let cotTheta = cosTheta / sinTheta
    let halfSqrtPi = 0.5 * sqrt(PI)
    let normVal = halfSqrtPi * cosTheta * (1.0 + erf(cotTheta)) + 0.5 * sinTheta * exp(-cotTheta * cotTheta)
    let target = clamp(u1, 1e-15, 1.0 - 1e-15) * normVal
    var lo = min(-6.0, cotTheta - 6.0)
    var hi = cotTheta
    var x = min(0.0, cotTheta - 0.5)
    for _ in 0 ..< 16:
      let cdfVal = halfSqrtPi * cosTheta * (1.0 + erf(x)) + 0.5 * sinTheta * exp(-x * x)
      let err = cdfVal - target
      if err < 0.0: lo = x else: hi = x
      if abs(err) <= 1e-14 * normVal: break
      let pdfVal = (cosTheta - x * sinTheta) * exp(-x * x)
      if pdfVal > 1e-30:
        let xNew = x - err / pdfVal
        if xNew > lo and xNew < hi: x = xNew
        else: x = 0.5 * (lo + hi)
      else:
        x = 0.5 * (lo + hi)
    slopeX = x
    slopeY = erfinvApprox(2.0 * clamp(u2, 1e-12, 1.0 - 1e-12) - 1.0)
    let invSin = 1.0 / sinTheta
    let cosPhi = v.x * invSin
    let sinPhi = v.y * invSin
    let sx = cosPhi * slopeX - sinPhi * slopeY
    let sy = sinPhi * slopeX + cosPhi * slopeY
    slopeX = sx
    slopeY = sy
  normalize(vec3(-alpha * slopeX, -alpha * slopeY, 1.0))

func sampleVndfLocal(wo: Vec3[float64]; alpha, u1, u2: float64; ndf: MicrofacetNdfKind): Vec3[float64] {.inline.} =
  case ndf
  of mnkGgx: sampleGgxVndfLocal(wo, alpha, u1, u2)
  of mnkBeckmann: sampleBeckmannVndfLocal(wo, alpha, u1, u2)

func reflectLocal(dIn, h: Vec3[float64]): Vec3[float64] {.inline.} =
  ## Reflects travel direction dIn (pointing INTO surface, dIn.z < 0) across normal h.
  normalize(dIn - h * (2.0 * dot(dIn, h)))

# ---- Fast rational approximation for GGX E(mu; alpha) for Kulla-Conty (2017) ----
# Fitted directly via Monte Carlo quadrature at startup for prototype exactness!
const
  KcMuN = 32
  KcAlphaN = 16
var kcETable: array[KcAlphaN, array[KcMuN, float64]]
var kcInitDone = false

proc initKullaContyTable() =
  if kcInitDone: return
  var rng = 0x123456789abcdef0'u64
  for ia in 0 ..< KcAlphaN:
    let alpha = max(0.01, float64(ia) / float64(KcAlphaN - 1))
    for im in 0 ..< KcMuN:
      let mu = max(0.02, (float64(im) + 0.5) / float64(KcMuN))
      let wo = vec3(sqrt(max(0.0, 1.0 - mu * mu)), 0.0, mu)
      var acc = 0.0
      const NS = 2000
      for _ in 0 ..< NS:
        let h = sampleGgxVndfLocal(wo, alpha, nextUnit(rng), nextUnit(rng))
        let wi = reflectLocal(-wo, h)
        acc += ggxWssOverflowFree(wi.z, mu, alpha)
      kcETable[ia][im] = acc / float64(NS)
  kcInitDone = true

proc evalGgxE(mu, alpha: float64): float64 {.inline.} =
  let fa = clamp(alpha, 0.0, 1.0) * float64(KcAlphaN - 1)
  let ia0 = min(KcAlphaN - 2, int(floor(fa)))
  let ta = fa - float64(ia0)
  let fm = clamp(mu, 0.0, 1.0) * float64(KcMuN) - 0.5
  let im0 = clamp(int(floor(fm)), 0, KcMuN - 2)
  let tm = clamp(fm - float64(im0), 0.0, 1.0)
  let e00 = kcETable[ia0][im0]
  let e01 = kcETable[ia0][im0 + 1]
  let e10 = kcETable[ia0 + 1][im0]
  let e11 = kcETable[ia0 + 1][im0 + 1]
  let e0 = e00 + tm * (e01 - e00)
  let e1 = e10 + tm * (e11 - e10)
  clamp(e0 + ta * (e1 - e0), 0.0, 1.0)

# ---- 4 Rough-Specular Reflection Samplers ----

proc sampleRoughReflection(
  dInWorld, nWorld: Vec3[float64];
  alpha: float64;
  model: RoughModelKind;
  rng: var uint64;
  outMicroBounces: var int;
): tuple[dOut: Vec3[float64], weightMul: float64] =
  ## Samples outgoing reflection direction dOut (pointing away from surface, dot(dOut, nWorld) > 0)
  ## and weight multiplier (1.0 for energy-conserving models; < 1.0 for M1 naive SS).
  outMicroBounces = 1
  if alpha <= MinRoughnessFastPath:
    let dMir = normalize(dInWorld - nWorld * (2.0 * dot(dInWorld, nWorld)))
    return (dMir, 1.0)

  let (o1, o2) = duffOnb(onbVec3(nWorld.x, nWorld.y, nWorld.z))
  let t1 = vec3(o1.x, o1.y, o1.z)
  let t2 = vec3(o2.x, o2.y, o2.z)
  let wo = vec3(-dot(dInWorld, t1), -dot(dInWorld, t2), max(1e-12, -dot(dInWorld, nWorld)))

  var wiLocal: Vec3[float64]
  var wMul = 1.0

  case model
  of rmkNaiveSS:
    let h = sampleGgxVndfLocal(wo, alpha, nextUnit(rng), nextUnit(rng))
    wiLocal = reflectLocal(-wo, h)
    if wiLocal.z <= 0.0:
      return (nWorld, 0.0)
    wMul = ggxWssOverflowFree(wiLocal.z, wo.z, alpha)

  of rmkCosineFallback:
    let h = sampleGgxVndfLocal(wo, alpha, nextUnit(rng), nextUnit(rng))
    let cand = reflectLocal(-wo, h)
    let wss = ggxWssOverflowFree(cand.z, wo.z, alpha)
    if nextUnit(rng) < wss and cand.z > 0.0:
      wiLocal = cand
    else:
      # Non-reciprocal cosine-weighted fallback
      let u1 = nextUnit(rng)
      let u2 = nextUnit(rng)
      let r = sqrt(u1)
      let phi = 2.0 * PI * u2
      wiLocal = vec3(r * cos(phi), r * sin(phi), sqrt(max(0.0, 1.0 - u1)))
      outMicroBounces = 2

  of rmkKullaConty:
    let h = sampleGgxVndfLocal(wo, alpha, nextUnit(rng), nextUnit(rng))
    let cand = reflectLocal(-wo, h)
    let wss = ggxWssOverflowFree(cand.z, wo.z, alpha)
    if nextUnit(rng) < wss and cand.z > 0.0:
      wiLocal = cand
    else:
      # Exact rejection sampling of Kulla-Conty p_ms(mu) ~ (1 - E(mu; alpha)) * mu
      # Proposal: cosine-weighted mu ~ 2*mu, accept with prob (1 - E(mu)) / (1 - E_min) <= 1
      # Simpler exact rejection with prob (1 - E(mu)) (envelope = 1.0)
      var accepted = false
      for _ in 0 ..< 64:
        let u1 = nextUnit(rng)
        let mu = sqrt(max(0.0, 1.0 - u1))
        let pAcc = 1.0 - evalGgxE(mu, alpha)
        if nextUnit(rng) <= pAcc:
          let phi = 2.0 * PI * nextUnit(rng)
          let r = sqrt(u1)
          wiLocal = vec3(r * cos(phi), r * sin(phi), mu)
          accepted = true
          break
      if not accepted:
        let u1 = nextUnit(rng)
        let phi = 2.0 * PI * nextUnit(rng)
        let r = sqrt(u1)
        wiLocal = vec3(r * cos(phi), r * sin(phi), sqrt(max(0.0, 1.0 - u1)))
      outMicroBounces = 2

  of rmkHeitzWalkGgx, rmkHeitzWalkBeck:
    let ndf = if model == rmkHeitzWalkGgx: mnkGgx else: mnkBeckmann
    var c = 1.0
    var dir = -wo  # traveling downward (dir.z < 0)
    var steps = 0
    for step in 0 ..< MaxMicroWalkSteps:
      if dir.z > 0.0:
        let lam = smithLambda(dir.z, alpha, ndf)
        if lam <= 1e-12:
          break
        let pEsc = pow(c, lam)
        let u = nextUnit(rng)
        if u < pEsc:
          break
        c = min(1.0, c / pow(max(1e-15, u), 1.0 / lam))
      else:
        let lam = smithLambda(-dir.z, alpha, ndf)
        let u = max(1e-15, nextUnit(rng))
        c = c * pow(u, 1.0 / (1.0 + lam))
      let h = sampleVndfLocal(-dir, alpha, nextUnit(rng), nextUnit(rng), ndf)
      dir = reflectLocal(dir, h)
      inc steps
    if dir.z <= 0.0:
      # Extremely rare (>64 micro-bounces): reflect upward safely
      dir = vec3(dir.x, dir.y, abs(dir.z) + 1e-6)
      dir = normalize(dir)
    wiLocal = dir
    outMicroBounces = steps

  let dWorld = normalize(t1 * wiLocal.x + t2 * wiLocal.y + nWorld * wiLocal.z)
  (dWorld, wMul)

# ---- Helper: Build Asymmetric 3D Cavity + Tilted Baffle (EXP 2) ----

proc makeQuad(hx, hy, eps, rhoS: float64; pos: Vec3[float64]; rot: Quat[float64]): RadiativePatch[float64] =
  result = initQuadPatch[float64](hx, hy, eps, transform(rot, pos))
  result.specularReflectivity = rhoS

proc buildAsymmetricBoxAndBaffle(alpha, rhoS: float64): tuple[
  enc: DynamicRadiativeEnclosure[float64],
  alphas: seq[float64]
] =
  let lx = 1.2; let ly = 0.9; let lz = 1.0
  let epsWall = 1.0 - rhoS
  var ps: seq[RadiativePatch[float64]] = @[
    makeQuad(0.5*lx, 0.5*ly, 1.0, 0.0, vec3(0.0, 0.0, 0.0), identityQuat[float64]()),
    makeQuad(0.5*lx, 0.5*ly, 1.0, 0.0, vec3(0.0, 0.0, lz), quatFromAxisAngle(vec3(1.0, 0.0, 0.0), PI)),
    makeQuad(0.5*lz, 0.5*ly, epsWall, rhoS, vec3(-0.5*lx, 0.0, 0.5*lz), quatFromAxisAngle(vec3(0.0, 1.0, 0.0), 0.5*PI)),
    makeQuad(0.5*lz, 0.5*ly, epsWall, rhoS, vec3(0.5*lx, 0.0, 0.5*lz), quatFromAxisAngle(vec3(0.0, 1.0, 0.0), -0.5*PI)),
    makeQuad(0.5*lx, 0.5*lz, epsWall, rhoS, vec3(0.0, -0.5*ly, 0.5*lz), quatFromAxisAngle(vec3(1.0, 0.0, 0.0), -0.5*PI)),
    makeQuad(0.5*lx, 0.5*lz, epsWall, rhoS, vec3(0.0, 0.5*ly, 0.5*lz), quatFromAxisAngle(vec3(1.0, 0.0, 0.0), 0.5*PI)),
  ]
  let qBaf1 = quatFromAxisAngle(vec3(0.0, 1.0, 0.0), 35.0 * PI / 180.0)
  let qBaf2 = quatFromAxisAngle(vec3(0.0, 1.0, 0.0), (35.0 + 180.0) * PI / 180.0)
  let posBaf = vec3(0.15, -0.05, 0.45)
  let nBaf = rotate(qBaf1, vec3(0.0, 0.0, 1.0))
  ps.add makeQuad(0.25, 0.30, 0.2, 0.8, posBaf + nBaf * 1e-4, qBaf1)
  ps.add makeQuad(0.25, 0.30, 0.2, 0.8, posBaf - nBaf * 1e-4, qBaf2)
  var enc = initDynamicRadiativeEnclosure[float64](ps, closedEnclosure = true, raysPerPatch = 32768, sampler = qskRobertsR4)
  var alphas = newSeq[float64](ps.len)
  for i in 0 ..< ps.len:
    alphas[i] = if i < 2: 0.0 else: alpha
  (enc, alphas)

proc buildChannelEnclosure(rhoS: float64; rays: int): DynamicRadiativeEnclosure[float64] =
  let epsSide = 1.0 - rhoS
  let ps = @[
    makeQuad(0.5, 0.5, 1.0, 0.0, vec3(0.0, 0.0, 0.0), identityQuat[float64]()),
    makeQuad(0.5, 0.5, 1.0, 0.0, vec3(0.0, 0.0, 1.0), quatFromAxisAngle(vec3(1.0, 0.0, 0.0), PI)),
    makeQuad(0.5, 0.5, epsSide, rhoS, vec3(-0.5, 0.0, 0.5), quatFromAxisAngle(vec3(0.0, 1.0, 0.0), 0.5*PI)),
    makeQuad(0.5, 0.5, epsSide, rhoS, vec3(0.5, 0.0, 0.5), quatFromAxisAngle(vec3(0.0, 1.0, 0.0), -0.5*PI)),
    makeQuad(0.5, 0.5, epsSide, rhoS, vec3(0.0, -0.5, 0.5), quatFromAxisAngle(vec3(1.0, 0.0, 0.0), -0.5*PI)),
    makeQuad(0.5, 0.5, epsSide, rhoS, vec3(0.0, 0.5, 0.5), quatFromAxisAngle(vec3(1.0, 0.0, 0.0), 0.5*PI)),
  ]
  initDynamicRadiativeEnclosure[float64](ps, closedEnclosure = true, raysPerPatch = rays, sampler = qskRobertsR4)

# ---- Ray Tracer on Live DynamicRadiativeEnclosure BVH ----

type
  HitCtx = object
    patches: ptr UncheckedArray[RadiativePatch[float64]]
    orig, dir: Vec3[float64]
    selfIdx: int32
    bestHit: int32
    bestT: float64

proc hitCb(userData: int32; curMaxFrac: float64; ctxPtr: pointer): float64 {.nimcall, gcsafe.} =
  let ctx = cast[ptr HitCtx](ctxPtr)
  if userData == ctx.selfIdx: return ctx.bestT
  let p = ctx.patches[userData]
  # Quad intersection
  let qInv = conj(p.worldXform.rotation)
  let lo = rotate(qInv, ctx.orig - p.worldXform.translation)
  let ld = rotate(qInv, ctx.dir)
  if ld.z >= -1e-12: return ctx.bestT
  let t = -lo.z / ld.z
  if t <= 1e-9 or t >= ctx.bestT: return ctx.bestT
  let hx = lo.x + t * ld.x
  let hy = lo.y + t * ld.y
  if abs(hx) <= p.hx and abs(hy) <= p.hy:
    ctx.bestT = t
    ctx.bestHit = userData
  ctx.bestT

proc traceRoughEnclosure(
  enc: var DynamicRadiativeEnclosure[float64];
  alphas: openArray[float64];
  model: RoughModelKind;
): tuple[
  rawSs: seq[float64],
  maxTele: float64,
  rawMaxRelRecip: float64,
  rawRmsRelRecip: float64,
  sinkWce: float64,
  sinkRec: float64,
  meanMicroBounces: float64,
  elapsedMs: float64,
  symSs: seq[float64],
] =
  let t0 = cpuTime()
  let n = enc.patches.len
  let nRays = enc.raysPerPatch
  let invN = 1.0 / float64(nRays)
  var rawSs = newSeq[float64](n * n)
  let patchesPtr = cast[ptr UncheckedArray[RadiativePatch[float64]]](addr enc.patches[0])

  var maxTele = 0.0
  var totalMicroBounces = 0
  var totalRoughHits = 0

  for i in 0 ..< n:
    let pi = enc.patches[i]
    let ai = pi.area
    let wRay = ai * invN
    var shSeed = uint64(i + 1) * 0x517cc1b727220a95'u64
    let sh0 = nextUnit(shSeed); let sh1 = nextUnit(shSeed)
    let sh2 = nextUnit(shSeed); let sh3 = nextUnit(shSeed)

    for r in 0 ..< nRays:
      let kf = float64(r + 1)
      let u0 = sh0 + kf * 0.8566748838545029 - floor(sh0 + kf * 0.8566748838545029)
      let u1 = sh1 + kf * 0.7338918566271260 - floor(sh1 + kf * 0.7338918566271260)
      let u2 = sh2 + kf * 0.6287067210378087 - floor(sh2 + kf * 0.6287067210378087)
      let u3 = sh3 + kf * 0.5385972572236101 - floor(sh3 + kf * 0.5385972572236101)

      let lx = (2.0 * u0 - 1.0) * pi.hx
      let ly = (2.0 * u1 - 1.0) * pi.hy
      let orig = pi.worldXform.translation + rotate(pi.worldXform.rotation, vec3(lx, ly, 0.0))
      let nrm = normalize(rotate(pi.worldXform.rotation, vec3(0.0, 0.0, 1.0)))
      let (o1, o2) = duffOnb(onbVec3(nrm.x, nrm.y, nrm.z))
      let t1 = vec3(o1.x, o1.y, o1.z)
      let t2 = vec3(o2.x, o2.y, o2.z)
      let rad = sqrt(max(0.0, u2))
      let ang = 2.0 * PI * u3
      var curDir = normalize(t1 * (rad * cos(ang)) + t2 * (rad * sin(ang)) + nrm * sqrt(max(0.0, 1.0 - u2)))
      var curOrig = orig + nrm * 1e-6
      var curSelf = int32(i)
      var trans = 1.0
      var surfTerm = 0.0
      # Deterministic per-(patch, ray) RNG for rough bounce sampling!
      var rayRng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor (uint64(r + 1) * 0xbf58476d1ce4e5b9'u64)

      for bounce in 0 ..< 500:
        if trans <= 1e-13: break
        var hc = HitCtx(patches: patchesPtr, orig: curOrig, dir: curDir, selfIdx: curSelf, bestHit: -1'i32, bestT: 1e9)
        raycastNoAlloc(enc.bvh, curOrig, curDir, 1e9, hitCb, addr hc)
        if hc.bestHit < 0'i32: break
        let j = int(hc.bestHit)
        let rsJ = clamp(enc.patches[j].specularReflectivity, 0.0, 1.0)
        let cJ = max(0.0, 1.0 - rsJ)
        rawSs[i * n + j] += wRay * trans
        surfTerm += cJ * trans
        if rsJ <= 0.0:
          trans = 0.0
          break
        let hitPt = curOrig + curDir * hc.bestT
        let nrmJ = normalize(rotate(enc.patches[j].worldXform.rotation, vec3(0.0, 0.0, 1.0)))
        var mb = 1
        let (nextDir, wMul) = sampleRoughReflection(curDir, nrmJ, alphas[j], model, rayRng, mb)
        if alphas[j] > MinRoughnessFastPath:
          totalMicroBounces += mb
          inc totalRoughHits
        trans = trans * rsJ * wMul
        if trans <= 1e-13: break
        curDir = nextDir
        curOrig = hitPt + nrmJ * 1e-6
        curSelf = hc.bestHit

      let tele = abs(surfTerm + trans - 1.0)
      if tele > maxTele: maxTele = tele

  # Measure RAW Monte Carlo reciprocity BEFORE Sinkhorn-Knopp
  var maxRelRec = 0.0
  var sumSqRec = 0.0
  var cntPairs = 0
  for i in 0 ..< n:
    for j in (i + 1) ..< n:
      let sIJ = rawSs[i * n + j]
      let sJI = rawSs[j * n + i]
      let mx = max(sIJ, sJI)
      if mx > 1e-3:
        let rel = abs(sIJ - sJI) / mx
        if rel > maxRelRec: maxRelRec = rel
        sumSqRec += rel * rel
        inc cntPairs
  let rmsRec = if cntPairs > 0: sqrt(sumSqRec / float64(cntPairs)) else: 0.0

  # Run live Weighted Sinkhorn-Knopp
  var areas = newSeq[float64](n)
  var rhoS = newSeq[float64](n)
  var remR = newSeq[float64](n)
  for i in 0 ..< n:
    areas[i] = enc.patches[i].area
    rhoS[i] = enc.patches[i].specularReflectivity
  var symSs = newSeq[float64](n * n)
  var sc: HottelZoneScratch
  let (_, wce, rec) = projectSpecularWeightedSinkhornZeroAlloc(
    areas, rhoS, rawSs, remR, n, true, symSs, sc
  )
  let ms = (cpuTime() - t0) * 1000.0
  let meanMb = if totalRoughHits > 0: float64(totalMicroBounces) / float64(totalRoughHits) else: 1.0
  (rawSs, maxTele, maxRelRec, rmsRec, wce, rec, meanMb, ms, symSs)

# ==================== MAIN ====================

proc main() =
  initKullaContyTable()
  echo "=== EXP 1: White-Furnace Directional-Hemispherical Albedo (GGX & Beckmann) ==="
  echo "alpha  mu_o  | E_ss(GGX)  Loss% | WF(HeitzGGX) meanMB | WF(HeitzBeck) meanMB"
  var rng = 0xfeedfacecafebeef'u64
  for alpha in [0.05, 0.2, 0.5, 0.8, 1.0]:
    for muO in [0.15, 0.50, 0.90]:
      let wo = vec3(sqrt(1.0 - muO * muO), 0.0, muO)
      const NS = 20000
      var eSS = 0.0
      var wfG = 0.0; var mbG = 0
      var wfB = 0.0; var mbB = 0
      let nW = vec3(0.0, 0.0, 1.0)
      for _ in 0 ..< NS:
        var mb = 0
        let (_, wSS) = sampleRoughReflection(-wo, nW, alpha, rmkNaiveSS, rng, mb)
        eSS += wSS
        let (dG, wG) = sampleRoughReflection(-wo, nW, alpha, rmkHeitzWalkGgx, rng, mb)
        if dG.z > 0.0: wfG += wG
        mbG += mb
        let (dB, wB) = sampleRoughReflection(-wo, nW, alpha, rmkHeitzWalkBeck, rng, mb)
        if dB.z > 0.0: wfB += wB
        mbB += mb
      eSS /= float64(NS)
      wfG /= float64(NS)
      wfB /= float64(NS)
      echo fmt"{alpha:5.2f} {muO:5.2f}  |   {eSS:6.4f}  {(1.0-eSS)*100:5.1f}% |    {wfG:6.4f}    {float64(mbG)/NS:5.3f}  |    {wfB:6.4f}    {float64(mbB)/NS:5.3f}"

  echo "\n=== EXP 2: Asymmetric Cavity + Tilted Baffle (alpha=0.60, rhoS=0.90, 32768 rays/patch) ==="
  echo "Model              | maxTele    | rawMaxRec  rawRmsRec | sinkWCE    sinkRec    | meanMB | time(ms)"
  for m in [rmkNaiveSS, rmkCosineFallback, rmkKullaConty, rmkHeitzWalkGgx, rmkHeitzWalkBeck]:
    var (enc, alphas) = buildAsymmetricBoxAndBaffle(0.60, 0.90)
    let res = traceRoughEnclosure(enc, alphas, m)
    echo fmt"{($m):18} | {res.maxTele:10.3e} | {res.rawMaxRelRecip:9.4f}  {res.rawRmsRelRecip:9.4f} | {res.sinkWce:10.3e} {res.sinkRec:10.3e} | {res.meanMicroBounces:6.3f} | {res.elapsedMs:7.1f}"

  echo "\n=== EXP 3: Mirror -> Rough -> Diffuse Channel Transition (1x1x1 m, rhoS=0.90, 16384 rays) ==="
  echo "alpha | F^s_12(HeitzGGX)  F^s_12(HeitzBeck) | W_12(HeitzGGX)  W_12(HeitzBeck) | rawRec(GGX)"
  for alpha in [0.0, 0.05, 0.15, 0.35, 0.65, 1.0]:
    var encG = buildChannelEnclosure(0.90, 16384)
    var encB = buildChannelEnclosure(0.90, 16384)
    let alphas = @[0.0, 0.0, alpha, alpha, alpha, alpha]
    let resG = traceRoughEnclosure(encG, alphas, rmkHeitzWalkGgx)
    let resB = traceRoughEnclosure(encB, alphas, rmkHeitzWalkBeck)
    # Build Hottel-Gebhart W_12
    let n = 6
    var areas, eps, rhoS, sgIn, saIn: seq[float64]
    areas = newSeq[float64](n); eps = newSeq[float64](n); rhoS = newSeq[float64](n)
    sgIn = newSeq[float64](n); saIn = newSeq[float64](n)
    for i in 0 ..< n:
      areas[i] = encG.patches[i].area; eps[i] = encG.patches[i].emissivity; rhoS[i] = encG.patches[i].specularReflectivity
    var wG, waG, sgG, ggG, gaG, selfG: seq[float64]
    var wB, waB, sgB, ggB, gaB, selfB: seq[float64]
    var sc: HottelZoneScratch
    discard buildSpecularHottelExchangeZeroAlloc(areas, eps, rhoS, resG.symSs, sgIn, saIn, n, 1, wG, waG, sgG, ggG, gaG, selfG, sc)
    discard buildSpecularHottelExchangeZeroAlloc(areas, eps, rhoS, resB.symSs, sgIn, saIn, n, 1, wB, waB, sgB, ggB, gaB, selfB, sc)
    echo fmt"{alpha:5.2f} |     {resG.symSs[1]:8.5f}          {resB.symSs[1]:8.5f}    |    {wG[1]:8.5f}        {wB[1]:8.5f}    |   {resG.rawMaxRelRecip:7.4f}"

  # Compare against pure diffuse channel (rhoS = 0, rhoD = 0.90, eps = 0.10)
  var encDiff = buildChannelEnclosure(0.0, 16384)
  for i in 2 ..< 6: encDiff.patches[i].emissivity = 0.10
  let alphasZ = @[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
  let resD = traceRoughEnclosure(encDiff, alphasZ, rmkHeitzWalkGgx)
  var areasD = @[1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
  var epsD = @[1.0, 1.0, 0.1, 0.1, 0.1, 0.1]
  var rhoSD = @[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
  var sgD = newSeq[float64](6); var saD = newSeq[float64](6)
  var wD, waD, oSg, oGg, oGa, oSelf: seq[float64]
  var scD: HottelZoneScratch
  discard buildSpecularHottelExchangeZeroAlloc(areasD, epsD, rhoSD, resD.symSs, sgD, saD, 6, 1, wD, waD, oSg, oGg, oGa, oSelf, scD)
  echo fmt"DIFF  |     {resD.symSs[1]:8.5f} (direct F_12)       |    {wD[1]:8.5f} (diffuse W_12)"

  # Bitwise state hash check
  var encH = buildChannelEnclosure(0.90, 4096)
  let resH = traceRoughEnclosure(encH, @[0.0, 0.0, 0.4, 0.4, 0.4, 0.4], rmkHeitzWalkGgx)
  var h = initStateHasher()
  for v in resH.symSs:
    h.update(v)
  echo fmt"\nDeterminism hash (HeitzGGX alpha=0.40 f64): 0x{h.finish():016x}"

  echo "\n=== EXP 2B: Direct Helmholtz Reciprocity Proof (Normal Cap A [0.85,1] vs Grazing Ring B [0.10,0.25], alpha=0.80, N=1e6) ==="
  const NR = 1_000_000
  let aLo = 0.85; let aHi = 1.00; let bLo = 0.10; let bHi = 0.25
  let phiA = PI * (aHi*aHi - aLo*aLo); let phiB = PI * (bHi*bHi - bLo*bLo)
  for m in [rmkCosineFallback, rmkKullaConty, rmkHeitzWalkGgx, rmkHeitzWalkBeck]:
    var rRng = 0xabcdef0123456789'u64
    var hAB = 0; var hBA = 0; var mb = 0
    let nW = vec3(0.0, 0.0, 1.0)
    for _ in 0 ..< NR:
      let muO = sqrt(aLo*aLo + nextUnit(rRng)*(aHi*aHi - aLo*aLo))
      let wo = vec3(sqrt(max(0.0, 1.0 - muO*muO)), 0.0, muO)
      let (wi, _) = sampleRoughReflection(-wo, nW, 0.80, m, rRng, mb)
      if wi.z >= bLo and wi.z <= bHi: inc hAB
    for _ in 0 ..< NR:
      let muO = sqrt(bLo*bLo + nextUnit(rRng)*(bHi*bHi - bLo*bLo))
      let wo = vec3(sqrt(max(0.0, 1.0 - muO*muO)), 0.0, muO)
      let (wi, _) = sampleRoughReflection(-wo, nW, 0.80, m, rRng, mb)
      if wi.z >= aLo and wi.z <= aHi: inc hBA
    let fAB = phiA * float64(hAB) / float64(NR)
    let fBA = phiB * float64(hBA) / float64(NR)
    echo fmt"{($m):18} | F(A->B)={fAB:.6f}  F(B->A)={fBA:.6f}  relRecipErr={abs(fAB-fBA)/max(fAB,fBA)*100:.3f}%"


main()
