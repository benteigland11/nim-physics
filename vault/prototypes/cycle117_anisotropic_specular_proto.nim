
## Cycle 117 (Slot 1) Live Prototype: Anisotropic Scattering (Delta-Eddington / Transport P1)
## + Specular-Diffuse Surface Reflection (deterministic BVH specular chains) in Dynamic BVH Enclosures,
## coupled to the Cycle 116 J+1-band WSGGM Positive-Majorant SPD Picard.
## Compiles against live src/nim_physics (view_factors BVH patches, raycastNoAlloc, absorptanceSafe,
## VoxelMediaGrid DDA grid, evalRosselandRadConductivity).
##
## EXP A: specular-diffuse exchange factors on the live dynamic BVH (image-method mirror-wall box)
## EXP B: anisotropic scattering (Delta-Eddington / transport P1, two-stream slab, DDA split, droplet plume)
## EXP C: coupled multi-band WSGGM + specular-diffuse BVH + anisotropic scattering SPD thermal PCG

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, quat, transform]
import ../../src/nim_physics/collision/[broadphase, queries]
import ../../src/nim_physics/fluid/[rheology, view_factors]
import ../../src/nim_physics/determinism
import ../../cg/universal_onb3d_nim/src/onb3d_lib

# ----------------------------------------------------------------------------------
# Deterministic sampling helpers (verbatim copies of module-private view_factors.nim helpers)
# ----------------------------------------------------------------------------------
func vfSplitMix64(state: var uint64): uint64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func vfU64ToUnit(x: uint64): float64 {.inline.} =
  float64(x shr 11) * (1.0 / 9007199254740992.0)

func vfRadicalInverse(idx: int; base: int): float64 {.inline.} =
  let invBase = 1.0 / float64(base)
  var invBaseN = invBase
  var n = idx
  var res = 0.0
  while n > 0:
    let d = n mod base
    res += float64(d) * invBaseN
    n = n div base
    invBaseN *= invBase
  res

func vfFrac1(x: float64): float64 {.inline.} =
  x - floor(x)

func vfBuildOnb[T: SomeFloat](n: Vec3[T]): tuple[t1, t2: Vec3[T]] {.inline.} =
  let (o1, o2) = duffOnb(onbVec3(n.x, n.y, n.z))
  (vec3(o1.x, o1.y, o1.z), vec3(o2.x, o2.y, o2.z))

const
  MaxWsggBands = 4
  MaxWsggTotalBands = 5
  MaxNz = 4                # gas zones
  MaxNs = 6                # surfaces
  MaxNt = MaxNs + MaxNz    # thermal nodes
  MaxChainBounces = 100000  # hard safety cap on deterministic specular bounces
  SpecWeightCutoff = 1e-13 # deterministic termination once residual specular weight is negligible

# ----------------------------------------------------------------------------------
# Cycle 116 WSGGM (verbatim Smith, Shen & Friedman 1982 coefficients), inlined copy
# ----------------------------------------------------------------------------------
type WsggModel[T: SomeFloat] = object
  nAbsBands: int
  kPress: array[MaxWsggBands, T]
  bCoeff: array[MaxWsggBands, array[4, float64]]
  tMinClamp, tMaxClamp: float64

func initWsggH2O1Atm[T: SomeFloat](): WsggModel[T] =
  result.nAbsBands = 3
  result.tMinClamp = 600.0; result.tMaxClamp = 2400.0
  result.kPress = [T(0.4496), T(7.113), T(119.7), T(0)]
  result.bCoeff[0] = [ 6.324e-1, -8.358e-4,  6.135e-7, -13.03e-11]
  result.bCoeff[1] = [-0.2016e-1,  7.145e-4, -5.212e-7,  9.868e-11]
  result.bCoeff[2] = [ 3.500e-1, -5.040e-4,  2.425e-7, -3.888e-11]

func initWsggGray[T: SomeFloat](kappa: T): WsggModel[T] =
  result.nAbsBands = 1
  result.tMinClamp = 1.0; result.tMaxClamp = 1e9
  result.kPress = [kappa, T(0), T(0), T(0)]
  result.bCoeff[0] = [1.0, 0.0, 0.0, 0.0]

func evalWsggWeights[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggTotalBands, float64] {.inline.} =
  let tc = clamp(tempK, m.tMinClamp, m.tMaxClamp)
  var sumAbs = 0.0
  for k in 0 ..< m.nAbsBands:
    let c = m.bCoeff[k]
    result[k + 1] = max(0.0, ((c[3] * tc + c[2]) * tc + c[1]) * tc + c[0])
    sumAbs += result[k + 1]
  if sumAbs > 1.0:
    for k in 1 .. m.nAbsBands: result[k] /= sumAbs
    result[0] = 0.0
  else: result[0] = 1.0 - sumAbs

func evalWsggWeightDeriv[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggTotalBands, float64] {.inline.} =
  if tempK <= m.tMinClamp or tempK >= m.tMaxClamp: return
  var sumD = 0.0
  for k in 0 ..< m.nAbsBands:
    let c = m.bCoeff[k]
    let ak = ((c[3] * tempK + c[2]) * tempK + c[1]) * tempK + c[0]
    result[k + 1] = if ak > 0.0: (3.0 * c[3] * tempK + 2.0 * c[2]) * tempK + c[1] else: 0.0
    sumD += result[k + 1]
  result[0] = -sumD

func eblack(t: float64): float64 {.inline.} =
  let t2 = t * t
  StefanBoltzmannSigma * t2 * t2

func evalWsggBandEmissive[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggTotalBands, float64] {.inline.} =
  let w = evalWsggWeights(m, tempK)
  let eb = eblack(tempK)
  for k in 0 .. m.nAbsBands: result[k] = w[k] * eb

func evalWsggEdgeLinearization[T: SomeFloat](m: WsggModel[T]; wBand: array[MaxWsggTotalBands, float64];
    ti, tj: float64): tuple[gEff, defectIJ, exactFluxIJ: float64, nonMono: int] {.inline.} =
  ## Cycle 116 Positive-Majorant Defect-Correction Picard split.
  let ei = evalWsggBandEmissive(m, ti)
  let ej = evalWsggBandEmissive(m, tj)
  let dT = ti - tj
  let hGray = StefanBoltzmannSigma * (ti + tj) * (ti * ti + tj * tj)
  let tm = 0.5 * (ti + tj)
  let wMid = evalWsggWeights(m, tm)
  for k in 0 .. m.nAbsBands:
    let wk = wBand[k]
    if wk <= 0.0: continue
    let dE = ei[k] - ej[k]
    result.exactFluxIJ += wk * dE
    var hk: float64
    if abs(dT) > 1e-9: hk = dE / dT
    else:
      let dw = evalWsggWeightDeriv(m, tm)
      let tm3 = tm * tm * tm
      hk = StefanBoltzmannSigma * (4.0 * wMid[k] * tm3 + dw[k] * tm3 * tm)
    if hk >= 0.0: result.gEff += wk * hk
    else:
      inc result.nonMono
      result.gEff += wk * max(0.0, wMid[k] * hGray)
  result.defectIJ = result.exactFluxIJ - result.gEff * dT

# ----------------------------------------------------------------------------------
# Surface optics + Delta-Eddington / transport scaling
# ----------------------------------------------------------------------------------
type SurfOptics = object
  eps*, rhoS*, rhoD*: float64

func makeSurf(eps, rhoS: float64): SurfOptics =
  SurfOptics(eps: eps, rhoS: rhoS, rhoD: 1.0 - eps - rhoS)

func transportBeta(ka, ss, g: float64): float64 {.inline.} =
  ## Transport extinction beta_tr = kappa_a + (1 - g) sigma_s.
  ka + ss * (1.0 - g)

type DeltaEddington = object
  f*, tauScale*, omegaP*, gP*, betaTr*, ssP*: float64

func deltaEddingtonScale(ka, ss, g: float64): DeltaEddington =
  ## Joseph, Wiscombe & Weinman (1976): forward-peak fraction f = g^2.
  let omega = if ka + ss > 0.0: ss / (ka + ss) else: 0.0
  let f = g * g
  result.f = f
  result.tauScale = 1.0 - omega * f
  result.omegaP = omega * (1.0 - f) / result.tauScale
  result.gP = (g - f) / (1.0 - f)
  result.ssP = (1.0 - f) * ss
  result.betaTr = ka + (1.0 - result.gP) * result.ssP

func radConductivityTransport[T: SomeFloat](temp: T; ka, ss, g: float64): float64 {.inline.} =
  float64(evalRosselandRadConductivity(temp, T(transportBeta(ka, ss, g))))

# ----------------------------------------------------------------------------------
# Geometry
# ----------------------------------------------------------------------------------
func quadXf[T: SomeFloat](cx, cy, cz: T; axis: Vec3[T]; ang: T): Transform[T] =
  transform(quatFromAxisAngle(axis, ang), vec3(cx, cy, cz))

proc makeBox[T: SomeFloat](Lx, Ly, Lz: T): seq[RadiativePatch[T]] =
  ## Closed box x in [0,Lx], y in [0,Ly], z in [0,Lz]; inward normals.
  ## 0 bottom z=0, 1 top z=Lz, 2 x=0, 3 x=Lx, 4 y=0, 5 y=Ly.
  let X = vec3(T(1), T(0), T(0)); let Y = vec3(T(0), T(1), T(0))
  result = @[
    initQuadPatch(Lx / 2, Ly / 2, T(1), quadXf(Lx / 2, Ly / 2, T(0), X, T(0))),
    initQuadPatch(Lx / 2, Ly / 2, T(1), quadXf(Lx / 2, Ly / 2, Lz, X, T(PI))),
    initQuadPatch(Lz / 2, Ly / 2, T(1), quadXf(T(0), Ly / 2, Lz / 2, Y, T(PI / 2))),
    initQuadPatch(Lz / 2, Ly / 2, T(1), quadXf(Lx, Ly / 2, Lz / 2, Y, T(-PI / 2))),
    initQuadPatch(Lx / 2, Lz / 2, T(1), quadXf(Lx / 2, T(0), Lz / 2, X, T(-PI / 2))),
    initQuadPatch(Lx / 2, Lz / 2, T(1), quadXf(Lx / 2, Ly, Lz / 2, X, T(PI / 2))),
  ]

func patchNormal[T: SomeFloat](p: RadiativePatch[T]): Vec3[T] {.inline.} =
  normalize(rotate(p.worldXform.rotation, vec3(T(0), T(0), T(1))))

func vfParallelRects(a, b, c: float64): float64 =
  ## Howell catalog C-11: identical directly opposed parallel rectangles a x b, separation c.
  let X = a / c; let Y = b / c
  (2.0 / (PI * X * Y)) * (ln(sqrt((1 + X*X) * (1 + Y*Y) / (1 + X*X + Y*Y))) +
    X * sqrt(1 + Y*Y) * arctan(X / sqrt(1 + Y*Y)) + Y * sqrt(1 + X*X) * arctan(Y / sqrt(1 + X*X)) -
    X * arctan(X) - Y * arctan(Y))

# 16-point Gauss-Legendre nodes/weights on [-1, 1]
const
  GLX = [-0.9894009349916499, -0.9445750230732326, -0.8656312023878318, -0.7554044083550030,
         -0.6178762444026438, -0.4580167776572274, -0.2816035507792589, -0.0950125098376374,
          0.0950125098376374,  0.2816035507792589,  0.4580167776572274,  0.6178762444026438,
          0.7554044083550030,  0.8656312023878318,  0.9445750230732326,  0.9894009349916499]
  GLW = [0.0271524594117541, 0.0622535239386479, 0.0951585116824928, 0.1246289712555339,
         0.1495959888165767, 0.1691565193950025, 0.1826034150449236, 0.1894506104550685,
         0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
         0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541]

func parallelRectViewFactor(ax0, ax1, ay0, ay1, bx0, bx1, by0, by1, c: float64): float64 =
  ## View factor from rectangle A (z = 0) to parallel rectangle B (z = c), arbitrary lateral placement,
  ## by 16x16 x 16x16 Gauss-Legendre tensor quadrature of d^2F = c^2 / (pi r^4) dA1 dA2.
  let hax = 0.5 * (ax1 - ax0); let cax = 0.5 * (ax1 + ax0)
  let hay = 0.5 * (ay1 - ay0); let cay = 0.5 * (ay1 + ay0)
  let hbx = 0.5 * (bx1 - bx0); let cbx = 0.5 * (bx1 + bx0)
  let hby = 0.5 * (by1 - by0); let cby = 0.5 * (by1 + by0)
  var acc = 0.0
  for i1 in 0 ..< 16:
    let px = cax + hax * GLX[i1]
    for j1 in 0 ..< 16:
      let py = cay + hay * GLX[j1]
      let w1 = GLW[i1] * GLW[j1] * hax * hay
      for i2 in 0 ..< 16:
        let qx = cbx + hbx * GLX[i2]
        let dx2 = (px - qx) * (px - qx)
        for j2 in 0 ..< 16:
          let qy = cby + hby * GLX[j2]
          let r2 = dx2 + (py - qy) * (py - qy) + c * c
          acc += w1 * GLW[i2] * GLW[j2] * hbx * hby * c * c / (PI * r2 * r2)
  acc / ((ax1 - ax0) * (ay1 - ay0))

func mirrorImageCoord(len: float64; m: int): tuple[a, b: float64] =
  ## m-th lattice image of [0, len] in a mirror channel with walls at 0 and len.
  let a = float64(m) * len
  (a, a + len)

func imageMethodSpecularSides(Lx, Ly, Lz, rhoX, rhoY: float64; nImg: int): float64 =
  ## Bottom -> top exchange for a rectangular box with specular side walls (rhoX: x = 0/Lx walls,
  ## rhoY: y = 0/Ly walls) and non-specular top/bottom (image method; image (m,n) attenuated by
  ## rhoX^|m| rhoY^|n|).
  var acc = 0.0
  for m in -nImg .. nImg:
    let (bx0, bx1) = mirrorImageCoord(Lx, m)
    for n in -nImg .. nImg:
      let (by0, by1) = mirrorImageCoord(Ly, n)
      acc += pow(rhoX, float64(abs(m))) * pow(rhoY, float64(abs(n))) *
             parallelRectViewFactor(0.0, Lx, 0.0, Ly, bx0, bx1, by0, by1, Lz)
  acc

# ----------------------------------------------------------------------------------
# Deterministic specular ray chains on the live dynamic BVH
# ----------------------------------------------------------------------------------
type
  ChainHitCtx[T: SomeFloat] = object
    patches: ptr UncheckedArray[RadiativePatch[T]]
    orig, dir: Vec3[T]
    bestHit: int32
    bestT: T

  DepositMode = enum
    dmIncidence    ## Eckert-Sparrow specular exchange factor: add incident weight w at every hit
    dmTerminating  ## naive "Gebhart absorbed+diffuse" bookkeeping: add (1 - rho_s,j) w at every hit

  TruncMode = enum
    tmWeightCutoff  ## cure: deterministic extension while w > cutoff (hard bounce cap only as safety)
    tmDrop          ## trap: stop at D_max and discard residual specular weight
    tmDumpLastHit   ## trap: stop at D_max and dump residual weight onto the last hit surface

  MediaMode = enum
    mmVacuum
    mmAbsorbing     ## beam attenuated by kappa_a (direct exchange through absorbing gas)
    mmExtinction    ## beam attenuated by kappa_a + sigma_s (collimated/direct extinction incl. out-scattering)

  BandMedia[T: SomeFloat] = object
    grid*: ptr VoxelMediaGrid[T]
    mode*: MediaMode
    kappaA*: array[MaxWsggTotalBands, float64]  # per band absorption coefficient (1/m), index 0 = clear
    sigmaS*: array[MaxWsggTotalBands, float64]  # per band scattering coefficient (1/m)

  TraceStats = object
    segments*: int
    cutoffStops*: int
    capStops*: int
    residual*: float64        # weight still in flight when a chain stopped (lost or dumped)
    maxBounces*: int
    selfHits*: int

proc chainHitCb[T: SomeFloat](uid: int32; curMax: T; p: pointer): T {.nimcall, gcsafe.} =
  let ctx = cast[ptr ChainHitCtx[T]](p)
  let h = intersectPatch(ctx.patches[int(uid)], ctx.orig, ctx.dir, T(0), curMax)
  if h.hit:
    ctx.bestHit = uid
    ctx.bestT = h.t
    return h.t
  curMax

func ddaSegmentBands[T: SomeFloat](bm: BandMedia[T]; orig, dir: Vec3[T]; tHit: T; nBands: int;
    bandTrans: var array[MaxWsggTotalBands, float64];
    zoneAbs: var array[MaxWsggTotalBands, array[MaxNz, float64]];
    zoneSca: var array[MaxWsggTotalBands, array[MaxNz, float64]]; nz: int) {.inline.} =
  ## Single-pass multi-band Amanatides-Woo DDA along one chain segment.
  ## bandTrans[b]: transmittance of the beam entering the segment that exits it (multiplicative).
  ## zoneAbs / zoneSca: fractions of the beam ENTERING this segment absorbed / out-scattered per zone.
  for b in 0 ..< nBands:
    bandTrans[b] = 1.0
    for z in 0 ..< nz: zoneAbs[b][z] = 0.0; zoneSca[b][z] = 0.0
  if bm.grid == nil or bm.mode == mmVacuum: return
  let g = bm.grid[]
  let invDx = if abs(dir.x) > T(1e-12): T(1) / dir.x else: T(1e12)
  let invDy = if abs(dir.y) > T(1e-12): T(1) / dir.y else: T(1e12)
  let invDz = if abs(dir.z) > T(1e-12): T(1) / dir.z else: T(1e12)
  let tx1 = (g.bMin.x - orig.x) * invDx
  let tx2 = (g.bMax.x - orig.x) * invDx
  var t0 = max(T(0), min(tx1, tx2))
  var t1 = min(tHit, max(tx1, tx2))
  let ty1 = (g.bMin.y - orig.y) * invDy
  let ty2 = (g.bMax.y - orig.y) * invDy
  t0 = max(t0, min(ty1, ty2))
  t1 = min(t1, max(ty1, ty2))
  let tz1 = (g.bMin.z - orig.z) * invDz
  let tz2 = (g.bMax.z - orig.z) * invDz
  t0 = max(t0, min(tz1, tz2))
  t1 = min(t1, max(tz1, tz2))
  if t1 <= t0: return
  let p0 = orig + dir * t0
  var ix = clamp(int(floor((p0.x - g.bMin.x) * g.invCell.x)), 0, g.nx - 1)
  var iy = clamp(int(floor((p0.y - g.bMin.y) * g.invCell.y)), 0, g.ny - 1)
  var iz = clamp(int(floor((p0.z - g.bMin.z) * g.invCell.z)), 0, g.nz - 1)
  let stepX = if dir.x >= T(0): 1 else: -1
  let stepY = if dir.y >= T(0): 1 else: -1
  let stepZ = if dir.z >= T(0): 1 else: -1
  let cellX = T(1) / g.invCell.x
  let cellY = T(1) / g.invCell.y
  let cellZ = T(1) / g.invCell.z
  let nbx = g.bMin.x + T(ix + (if stepX > 0: 1 else: 0)) * cellX
  let nby = g.bMin.y + T(iy + (if stepY > 0: 1 else: 0)) * cellY
  let nbz = g.bMin.z + T(iz + (if stepZ > 0: 1 else: 0)) * cellZ
  var tMaxX = if abs(dir.x) > T(1e-12): t0 + (nbx - p0.x) * invDx else: T(1e30)
  var tMaxY = if abs(dir.y) > T(1e-12): t0 + (nby - p0.y) * invDy else: T(1e30)
  var tMaxZ = if abs(dir.z) > T(1e-12): t0 + (nbz - p0.z) * invDz else: T(1e30)
  let tDeltaX = if abs(dir.x) > T(1e-12): cellX * abs(invDx) else: T(1e30)
  let tDeltaY = if abs(dir.y) > T(1e-12): cellY * abs(invDy) else: T(1e30)
  let tDeltaZ = if abs(dir.z) > T(1e-12): cellZ * abs(invDz) else: T(1e30)
  var tCur = t0
  while tCur < t1:
    let tNext = min(t1, min(tMaxX, min(tMaxY, tMaxZ)))
    let ds = float64(tNext - tCur)
    if ds > 0.0:
      let cIdx = (iz * g.ny + iy) * g.nx + ix
      let pLoc = float64(g.kappa[cIdx])  # local participating density (partial-pressure sum, atm)
      if pLoc > 0.0:
        let zid = int(g.zoneId[cIdx])
        let pDs = pLoc * ds
        for b in 0 ..< nBands:
          let ka = bm.kappaA[b]
          let sc = if bm.mode == mmExtinction: bm.sigmaS[b] else: 0.0
          let be = ka + sc
          if be > 0.0:
            let tr = bandTrans[b]
            let aSeg = float64(absorptanceSafe(T(be * pDs)))
            let removed = tr * aSeg
            if zid >= 0 and zid < nz:
              zoneAbs[b][zid] += removed * ka / be
              zoneSca[b][zid] += removed * sc / be
            bandTrans[b] = max(0.0, tr - removed)
    tCur = tNext
    if tCur >= t1: break
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX
      if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY
      if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ
      if iz < 0 or iz >= g.nz: break

type ChainAccum = object
  ## Per-source-ray accumulators for all bands (stack resident).
  surf: array[MaxWsggTotalBands, array[MaxNs, float64]]      # incidence (or terminating) on surfaces
  gasA: array[MaxWsggTotalBands, array[MaxNz, float64]]      # absorbed in gas zones
  gasS: array[MaxWsggTotalBands, array[MaxNz, float64]]      # out-scattered in gas zones (extinction mode)
  escape: array[MaxWsggTotalBands, float64]

proc traceSpecularChain[T: SomeFloat](
    enc: var DynamicRadiativeEnclosure[T]; optics: openArray[SurfOptics];
    orig0, nrm0: Vec3[T]; u2, u3: float64; nBands: int; bm: BandMedia[T];
    dep: DepositMode; trunc: TruncMode; dMax: int; offsetAbs: T; ns, nz: int;
    acc: var ChainAccum; st: var TraceStats) =
  ## One cosine-weighted diffuse-emission ray followed through deterministic specular reflections.
  ## Weight attenuation is deterministic: w <- w * rho_s,k (no Russian roulette).
  let rad = sqrt(max(0.0, u2))
  let ang = 2.0 * PI * u3
  let (t1, t2) = vfBuildOnb(nrm0)
  var dir = normalize(t1 * T(rad * cos(ang)) + t2 * T(rad * sin(ang)) + nrm0 * T(sqrt(max(0.0, 1.0 - u2))))
  var orig = orig0 + nrm0 * offsetAbs
  var w = 1.0
  var bounces = 0
  var wBand: array[MaxWsggTotalBands, float64]
  for b in 0 ..< nBands: wBand[b] = 1.0
  let patchesPtr = cast[ptr UncheckedArray[RadiativePatch[T]]](unsafeAddr enc.patches[0])
  var segT: array[MaxWsggTotalBands, float64]
  var zA, zS: array[MaxWsggTotalBands, array[MaxNz, float64]]
  while true:
    var ctx = ChainHitCtx[T](patches: patchesPtr, orig: orig, dir: dir, bestHit: -1'i32, bestT: T(1e6))
    raycastNoAlloc(enc.bvh, orig, dir, T(1e6), chainHitCb[T], addr ctx)
    inc st.segments
    let tHit = if ctx.bestHit < 0: T(1e6) else: ctx.bestT
    ddaSegmentBands(bm, orig, dir, tHit, nBands, segT, zA, zS, nz)
    # deposit gas absorption / scattering of the weight carried into this segment, attenuate
    for b in 0 ..< nBands:
      for z in 0 ..< nz:
        acc.gasA[b][z] += wBand[b] * zA[b][z]
        acc.gasS[b][z] += wBand[b] * zS[b][z]
      wBand[b] *= segT[b]
    if ctx.bestHit < 0:
      for b in 0 ..< nBands: acc.escape[b] += wBand[b]
      break
    let j = int(ctx.bestHit)
    let rs = optics[j].rhoS
    for b in 0 ..< nBands:
      if dep == dmIncidence: acc.surf[b][j] += wBand[b]
      else: acc.surf[b][j] += wBand[b] * (1.0 - rs)
    # continue specularly with attenuated weight (band 0 governs the geometric cutoff)
    var wMax = 0.0
    for b in 0 ..< nBands:
      wBand[b] *= rs
      wMax = max(wMax, wBand[b])
    w = wMax
    if w <= SpecWeightCutoff:
      inc st.cutoffStops
      break
    if bounces >= dMax and trunc != tmWeightCutoff:
      inc st.capStops
      st.residual += w
      if trunc == tmDumpLastHit:
        for b in 0 ..< nBands: acc.surf[b][j] += wBand[b]
      break
    inc bounces
    st.maxBounces = max(st.maxBounces, bounces)
    if bounces >= MaxChainBounces:
      inc st.capStops
      st.residual += w
      break
    # specular reflection
    let hitP = orig + dir * ctx.bestT
    let nrm = patchNormal(enc.patches[j])
    let dn = dot(dir, nrm)
    var rdir = dir - nrm * (T(2) * dn)
    rdir = normalize(rdir)
    let side = if dot(rdir, nrm) >= T(0): T(1) else: T(-1)
    orig = hitP + nrm * (side * offsetAbs)
    dir = rdir

# ----------------------------------------------------------------------------------
# Exchange-factor assembly (fixed-size, allocation only at setup)
# ----------------------------------------------------------------------------------
type SpecExchange = object
  ns, nz, nBands: int
  surf: array[MaxWsggTotalBands, array[MaxNs, array[MaxNs, float64]]]  # [b][i][j] F^s_ij (per emitted ray)
  gasA: array[MaxWsggTotalBands, array[MaxNs, array[MaxNz, float64]]]  # [b][i][m] fraction of i's emission absorbed in zone m
  gasS: array[MaxWsggTotalBands, array[MaxNs, array[MaxNz, float64]]]
  escape: array[MaxWsggTotalBands, array[MaxNs, float64]]
  areas: array[MaxNs, float64]
  st: TraceStats

proc qmcSample(r, i: int; u: var array[4, float64]) {.inline.} =
  ## 4D Halton (bases 2,3,5,7) with per-patch Cranley-Patterson shift (deterministic).
  var seed = uint64(i + 1) * 0x9e3779b97f4a7c15'u64
  let k = r + 1
  u[0] = vfFrac1(vfRadicalInverse(k, 2) + vfU64ToUnit(vfSplitMix64(seed)))
  u[1] = vfFrac1(vfRadicalInverse(k, 3) + vfU64ToUnit(vfSplitMix64(seed)))
  u[2] = vfFrac1(vfRadicalInverse(k, 5) + vfU64ToUnit(vfSplitMix64(seed)))
  u[3] = vfFrac1(vfRadicalInverse(k, 7) + vfU64ToUnit(vfSplitMix64(seed)))

proc buildSpecularExchange[T: SomeFloat](enc: var DynamicRadiativeEnclosure[T];
    optics: openArray[SurfOptics]; nRays: int; nBands: int; bm: BandMedia[T];
    dep = dmIncidence; trunc = tmWeightCutoff; dMax = MaxChainBounces;
    offsetScale: float64 = -1.0; nz = 0): SpecExchange =
  let ns = enc.patches.len
  result.ns = ns; result.nz = nz; result.nBands = nBands
  var acc: ChainAccum
  var u: array[4, float64]
  for i in 0 ..< ns:
    let pi = enc.patches[i]
    result.areas[i] = float64(pi.area)
    let nrm = patchNormal(pi)
    let off = if offsetScale < 0.0: (when T is float32: 1e-4 else: 1e-7) else: offsetScale * sqrt(float64(pi.area))
    for b in 0 ..< nBands:
      for j in 0 ..< ns: acc.surf[b][j] = 0.0
      for z in 0 ..< nz: acc.gasA[b][z] = 0.0; acc.gasS[b][z] = 0.0
      acc.escape[b] = 0.0
    for r in 0 ..< nRays:
      qmcSample(r, i, u)
      var orig: Vec3[T]
      case pi.kind
      of rpkQuad:
        let lx = T((2.0 * u[0] - 1.0) * float64(pi.hx))
        let ly = T((2.0 * u[1] - 1.0) * float64(pi.hy))
        orig = pi.worldXform.translation + rotate(pi.worldXform.rotation, vec3(lx, ly, T(0)))
      else:
        orig = pi.worldXform.translation
      traceSpecularChain(enc, optics, orig, nrm, u[2], u[3], nBands, bm, dep, trunc, dMax, T(off), ns, nz, acc, result.st)
    for b in 0 ..< nBands:
      for j in 0 ..< ns: result.surf[b][i][j] = acc.surf[b][j] / float64(nRays)
      for z in 0 ..< nz:
        result.gasA[b][i][z] = acc.gasA[b][z] / float64(nRays)
        result.gasS[b][i][z] = acc.gasS[b][z] / float64(nRays)
      result.escape[b][i] = acc.escape[b] / float64(nRays)

func reciprocityViolation(ex: SpecExchange; b: int): float64 =
  for i in 0 ..< ex.ns:
    for j in 0 ..< ex.ns:
      result = max(result, abs(ex.areas[i] * ex.surf[b][i][j] - ex.areas[j] * ex.surf[b][j][i]))

func weightedClosureViolation(ex: SpecExchange; b: int; optics: openArray[SurfOptics]; nz: int): float64 =
  ## max_i | sum_j (1 - rho_s,j) F^s_ij + sum_m G_{i m} + escape_i - 1 |  (incidence convention)
  for i in 0 ..< ex.ns:
    var s = ex.escape[b][i]
    for j in 0 ..< ex.ns: s += (1.0 - optics[j].rhoS) * ex.surf[b][i][j]
    for m in 0 ..< nz: s += ex.gasA[b][i][m]
    result = max(result, abs(s - 1.0))

func plainClosureViolation(ex: SpecExchange; b: int; nz: int): float64 =
  for i in 0 ..< ex.ns:
    var s = ex.escape[b][i]
    for j in 0 ..< ex.ns: s += ex.surf[b][i][j]
    for m in 0 ..< nz: s += ex.gasA[b][i][m]
    result = max(result, abs(s - 1.0))

# ----------------------------------------------------------------------------------
# EXP A
# ----------------------------------------------------------------------------------
proc expA[T: SomeFloat](label: string; h: var StateHasher) =
  echo fmt"=== [{label}] EXP A: Specular-Diffuse Exchange Factors on the Live Dynamic BVH ==="
  let Lx = 1.0; let Ly = 1.0; let Lz = 0.5
  var patches = makeBox[T](T(Lx), T(Ly), T(Lz))
  var enc = initDynamicRadiativeEnclosure[T](patches, closedEnclosure = true, raysPerPatch = 1024)
  let ns = 6
  var vac: BandMedia[T]
  vac.mode = mmVacuum
  let nRays = 65536

  # optics
  var optMix = newSeq[SurfOptics](ns)   # diffuse ends, partially specular sides (rho_s = 0.9)
  optMix[0] = makeSurf(0.8, 0.0); optMix[1] = makeSurf(0.6, 0.0)
  for j in 2 .. 5: optMix[j] = makeSurf(0.05, 0.90)
  var optPure = optMix                    # perfect mirror sides rho_s = 1
  for j in 2 .. 5: optPure[j] = makeSurf(0.0, 1.0)
  var optDiff = optMix                    # all-diffuse (rho_s = 0): must reduce to plain view factors
  for j in 2 .. 5: optDiff[j] = makeSurf(0.05, 0.0)
  var optAsym = optMix                    # unequal specularities: x-walls 0.9, y-walls 0.5
  optAsym[2] = makeSurf(0.05, 0.9); optAsym[3] = makeSurf(0.05, 0.9)
  optAsym[4] = makeSurf(0.3, 0.5); optAsym[5] = makeSurf(0.3, 0.5)
  # make rho_s different per surface also on ends: bottom rho_s=0.3, top rho_s = 0
  optAsym[0] = makeSurf(0.5, 0.3)

  let refDirect = vfParallelRects(Lx, Ly, Lz)
  let refMix = imageMethodSpecularSides(Lx, Ly, Lz, 0.9, 0.9, 64)
  let refPure = imageMethodSpecularSides(Lx, Ly, Lz, 1.0, 1.0, 256)
  let refAsym = imageMethodSpecularSides(Lx, Ly, Lz, 0.9, 0.5, 64)
  let gaussCheck = parallelRectViewFactor(0.0, Lx, 0.0, Ly, 0.0, Lx, 0.0, Ly, Lz)
  echo fmt"  Gauss-quadrature direct F_bt = {gaussCheck:.9f} vs Howell C-11 closed form {refDirect:.9f} (diff {abs(gaussCheck-refDirect):.2e})"

  # A1: diffuse reduction
  let exD = buildSpecularExchange(enc, optDiff, nRays, 1, vac)
  echo fmt"  [rho_s=0 all diffuse] QMC F_bt = {exD.surf[0][0][1]:.6f} vs C-11 {refDirect:.6f} (err {abs(exD.surf[0][0][1]-refDirect):.3e}); reciprocity viol = {reciprocityViolation(exD,0):.3e}; closure viol = {plainClosureViolation(exD,0,0):.3e}"

  # A2: mixed specular sides, incidence convention
  let exM = buildSpecularExchange(enc, optMix, nRays, 1, vac)
  let fBT = exM.surf[0][0][1]
  echo fmt"  [mixed rho_s=0.9 sides] incidence F^s_bt = {fBT:.6f} vs image-method {refMix:.6f} (err {abs(fBT-refMix):.3e})"
  echo fmt"    reciprocity viol = {reciprocityViolation(exM,0):.3e}; weighted closure max|sum_j (1-rhoS_j) F_ij - 1| = {weightedClosureViolation(exM,0,optMix,0):.3e}; unweighted sum_j F_ij - 1 (row 0) = {plainClosureViolation(exM,0,0):.3e}; maxBounces={exM.st.maxBounces} segments={exM.st.segments}"

  # A3: pure mirror sides
  let exP = buildSpecularExchange(enc, optPure, nRays, 1, vac)
  echo fmt"  [pure mirror rho_s=1 sides] incidence F^s_bt = {exP.surf[0][0][1]:.6f} vs image-method(N=256) {refPure:.6f} (err {abs(exP.surf[0][0][1]-refPure):.3e}); analytic limit = 1"
  var mirrorInc = 0.0
  for j in 2 .. 5: mirrorInc += exP.surf[0][0][j]
  echo fmt"    sum of incidences on pure-mirror sides from bottom = {mirrorInc:.4f} (unbounded-looking incidence; NOT absorption); weighted closure viol = {weightedClosureViolation(exP,0,optPure,0):.3e}; reciprocity viol = {reciprocityViolation(exP,0):.3e}; maxBounces={exP.st.maxBounces}; cutoffStops={exP.st.cutoffStops} capStops={exP.st.capStops}"

  # A4: asymmetric specularities, both conventions
  let exAI = buildSpecularExchange(enc, optAsym, nRays, 1, vac, dmIncidence)
  let exAT = buildSpecularExchange(enc, optAsym, nRays, 1, vac, dmTerminating)
  let exMT = buildSpecularExchange(enc, optMix, nRays, 1, vac, dmTerminating)
  echo fmt"  [asym rho_s: bottom 0.3, x-walls 0.9, y-walls 0.5] image ref bottom->top (bottom non-specular? bottom rho_s=0.3 -> image method assumes non-specular ends; informational)"
  echo fmt"    incidence convention:   reciprocity viol = {reciprocityViolation(exAI,0):.3e}, weighted closure viol = {weightedClosureViolation(exAI,0,optAsym,0):.3e}"
  echo fmt"    terminating convention: reciprocity viol = {reciprocityViolation(exAT,0):.3e}, plain closure viol = {plainClosureViolation(exAT,0,0):.3e}"
  echo fmt"    symmetric mixed sides (rho_s equal on sides, ends rho_s=0): terminating reciprocity viol = {reciprocityViolation(exMT,0):.3e}"
  # show worst pair for terminating asym
  var worst = 0.0; var wi = 0; var wj = 0
  for i in 0 ..< ns:
    for j in 0 ..< ns:
      let d = abs(exAT.areas[i]*exAT.surf[0][i][j] - exAT.areas[j]*exAT.surf[0][j][i])
      if d > worst: worst = d; wi = i; wj = j
  echo fmt"    terminating asym worst pair ({wi},{wj}): A_i F_ij = {exAT.areas[wi]*exAT.surf[0][wi][wj]:.5f}, A_j F_ji = {exAT.areas[wj]*exAT.surf[0][wj][wi]:.5f}"
  echo fmt"    asym incidence F^s_bt = {exAI.surf[0][0][1]:.6f} vs image-method (rhoX=0.9, rhoY=0.5) {refAsym:.6f} (err {abs(exAI.surf[0][0][1]-refAsym):.3e})"

  # A5: truncation traps with perfect mirror sides
  echo "  [truncation traps, pure mirror sides, D_max cap]"
  for dMax in [2, 8, 32]:
    let eDrop = buildSpecularExchange(enc, optPure, nRays div 4, 1, vac, dmIncidence, tmDrop, dMax)
    let eDump = buildSpecularExchange(enc, optPure, nRays div 4, 1, vac, dmIncidence, tmDumpLastHit, dMax)
    let eExt = buildSpecularExchange(enc, optPure, nRays div 4, 1, vac, dmIncidence, tmWeightCutoff, dMax)
    echo fmt"    D_max={dMax}: drop: weighted-closure deficit={weightedClosureViolation(eDrop,0,optPure,0):.3e} residual/ray={eDrop.st.residual/float64(ns*(nRays div 4)):.3e} | dump-on-last-hit: weighted closure viol={weightedClosureViolation(eDump,0,optPure,0):.3e} recip viol={reciprocityViolation(eDump,0):.3e} F_bt={eDump.surf[0][0][1]:.5f} | extend(weight cutoff): weighted closure viol={weightedClosureViolation(eExt,0,optPure,0):.3e} F_bt={eExt.surf[0][0][1]:.6f} maxBounces={eExt.st.maxBounces}"
  # partial mirror truncation: rho_s = 0.9
  for dMax in [2, 8, 32]:
    let eDrop = buildSpecularExchange(enc, optMix, nRays div 4, 1, vac, dmIncidence, tmDrop, dMax)
    let eDump = buildSpecularExchange(enc, optMix, nRays div 4, 1, vac, dmIncidence, tmDumpLastHit, dMax)
    let eExt = buildSpecularExchange(enc, optMix, nRays div 4, 1, vac, dmIncidence, tmWeightCutoff, dMax)
    echo fmt"    rho_s=0.9 D_max={dMax}: drop weighted-closure viol={weightedClosureViolation(eDrop,0,optMix,0):.3e} F_bt={eDrop.surf[0][0][1]:.5f} | dump weighted-closure viol={weightedClosureViolation(eDump,0,optMix,0):.3e} recip viol={reciprocityViolation(eDump,0):.3e} F_bt={eDump.surf[0][0][1]:.5f} | extend viol={weightedClosureViolation(eExt,0,optMix,0):.3e} F_bt={eExt.surf[0][0][1]:.6f}"

  # A6: self-intersection offset
  for sc in [0.0, 1e-9, 1e-7, 1e-5, 1e-3, 1e-2]:
    let eo = buildSpecularExchange(enc, optMix, nRays div 4, 1, vac, dmIncidence, tmWeightCutoff, MaxChainBounces, sc)
    echo fmt"  origin offset = {sc:.0e} * sqrt(A): F_bt={eo.surf[0][0][1]:.6f} weighted closure viol={weightedClosureViolation(eo,0,optMix,0):.3e} escape={eo.escape[0][0]:.3e} recip={reciprocityViolation(eo,0):.3e}"
  h.update(fBT)
  h.update(exP.surf[0][0][1])
  h.update(reciprocityViolation(exAI, 0))

# ----------------------------------------------------------------------------------
# EXP B: anisotropic scattering
# ----------------------------------------------------------------------------------
proc p1SlabFluxPureScattering(eb1, eb2, betaTr, L: float64): float64 =
  ## Exact P1 (Eddington) solution for a non-absorbing scattering slab between black walls, Marshak BCs:
  ## q = 4 (Eb1 - Eb2) / (4 + 3 beta_tr L)
  4.0 * (eb1 - eb2) / (4.0 + 3.0 * betaTr * L)

proc p1SlabSolve(eb1, eb2, ebGas, ka, betaTr, L: float64): tuple[q0, qL, g0, gL: float64] =
  ## Exact P1 solution for an absorbing/scattering slab with uniform gas emission EbGas.
  ## dG/dz = -3 beta_tr q ; dq/dz = -kappa_a (G - 4 EbGas)
  ## Marshak: z=0: G + 2q = 4 Eb1 ; z=L: G - 2q = 4 Eb2.
  if ka <= 0.0:
    let q = p1SlabFluxPureScattering(eb1, eb2, betaTr, L)
    let g0 = 4.0 * eb1 - 2.0 * q
    return (q, q, g0, g0 - 3.0 * betaTr * q * L)
  let gam = sqrt(3.0 * betaTr * ka)
  let c = gam / (3.0 * betaTr)  # q = -c (A sinh + B cosh)
  # unknowns A, B: G = 4 EbGas + A cosh + B sinh
  # z=0: 4Ebg + A + 2 (-c B) = 4 Eb1  => A - 2c B = 4(Eb1 - Ebg)
  # z=L: 4Ebg + A ch + B sh - 2(-c (A sh + B ch)) = 4 Eb2
  #      A (ch + 2c sh) + B (sh + 2c ch) = 4(Eb2 - Ebg)
  let ch = cosh(gam * L); let sh = sinh(gam * L)
  let a11 = 1.0; let a12 = -2.0 * c; let r1 = 4.0 * (eb1 - ebGas)
  let a21 = ch + 2.0 * c * sh; let a22 = sh + 2.0 * c * ch; let r2 = 4.0 * (eb2 - ebGas)
  let det = a11 * a22 - a12 * a21
  let A = (r1 * a22 - a12 * r2) / det
  let B = (a11 * r2 - r1 * a21) / det
  result.g0 = 4.0 * ebGas + A
  result.q0 = -c * B
  result.gL = 4.0 * ebGas + A * ch + B * sh
  result.qL = -c * (A * sh + B * ch)

proc expB[T: SomeFloat](label: string; h: var StateHasher) =
  echo fmt"=== [{label}] EXP B: Anisotropic Scattering (Delta-Eddington / Transport P1 / DDA split) ==="
  # B1: Delta-Eddington identity
  var maxIdent = 0.0
  for g in [-0.5, -0.2, 0.0, 0.3, 0.7, 0.85, 0.95]:
    for om in [0.1, 0.5, 0.9, 0.99]:
      let ka = 1.0 - om; let ss = om
      let de = deltaEddingtonScale(ka, ss, g)
      maxIdent = max(maxIdent, abs(de.betaTr - transportBeta(ka, ss, g)))
      maxIdent = max(maxIdent, abs((1.0 - de.gP) * (1.0 - g*g) - (1.0 - g)))
  echo fmt"  Delta-Eddington identity max |beta_tr(delta-scaled) - (kappa_a + (1-g) sigma_s)| and |(1-g')(1-g^2)-(1-g)| = {maxIdent:.3e}"
  let de85 = deltaEddingtonScale(0.1, 0.9, 0.85)
  echo fmt"  g=0.85, omega=0.9: f=g^2={de85.f:.4f} tauScale={de85.tauScale:.4f} omega'={de85.omegaP:.4f} g'={de85.gP:.4f} beta_tr={de85.betaTr:.4f}"

  # B2: P1 conductivity scaling and error of ignoring g
  let temp = T(1200)
  let kNoG = float64(evalRosselandRadConductivity(temp, T(1.0)))  # beta = kappa_a + sigma_s = 1 (normalized)
  echo "  P1 radiative conductivity k_rad = 16 sigma T^3 / (3 beta_tr) at T=1200 K, sigma_s = 1, kappa_a = 0 (normalized units):"
  for g in [0.0, 0.7, 0.85, -0.5]:
    let kt = radConductivityTransport(temp, 0.0, 1.0, g)
    echo fmt"    g={g:5.2f}: beta_tr={transportBeta(0.0,1.0,g):.3f}  k_rad/k_rad(g=0) = {kt / kNoG:.4f}  (underprediction factor if raw beta used = {1.0/(1.0-g):.4f})"
  # optically thick slab flux ratio
  let eb1 = eblack(1500.0); let eb2 = eblack(500.0)
  for tauS in [0.1, 1.0, 10.0, 100.0]:
    let qTrue = p1SlabFluxPureScattering(eb1, eb2, transportBeta(0.0, 1.0, 0.85) * tauS, 1.0)
    let qIgn = p1SlabFluxPureScattering(eb1, eb2, 1.0 * tauS, 1.0)
    let qIso = p1SlabFluxPureScattering(eb1, eb2, 1.0 * tauS, 1.0)
    echo fmt"    pure-scattering slab tau_s={tauS:6.1f}: q(g=0.85)/q(g=0) = {qTrue/qIso:.4f}; ignoring g underpredicts flux by factor {qTrue/qIgn:.4f}  (optically thick limit 1/(1-g) = {1.0/0.15:.4f})"

  # B3: limits
  let qTransparent = p1SlabFluxPureScattering(eb1, eb2, transportBeta(0.0, 1.0, 0.999999), 1.0)
  echo fmt"  g -> 1 transparent limit: q = {qTransparent:.6f}, Eb1-Eb2 = {eb1-eb2:.6f}, rel diff = {abs(qTransparent-(eb1-eb2))/(eb1-eb2):.3e}"
  # absorbing slab: gas energy balance q(0) - q(L) = integral kappa (G - 4 Ebg) dz
  let ka = 0.4; let ss = 1.6; let L = 1.0; let ebg = eblack(900.0)
  for g in [-0.5, 0.0, 0.85]:
    let s = p1SlabSolve(eb1, eb2, ebg, ka, transportBeta(ka, ss, g), L)
    # numerical integral of kappa (G - 4 Ebg) via Simpson on analytic G: use flux difference identity
    let absorbed = s.q0 - s.qL
    echo fmt"  absorbing/scattering slab kappa_a={ka} sigma_s={ss} g={g:5.2f}: q(0)={s.q0:.4f} q(L)={s.qL:.4f} gas net absorption q(0)-q(L)={absorbed:.4f} W/m^2"
  # pure scattering: gas decoupled
  for g in [-0.5, 0.0, 0.85]:
    let s = p1SlabSolve(eb1, eb2, ebg, 0.0, transportBeta(0.0, ss, g), L)
    echo fmt"  pure-scattering (kappa_a=0) slab g={g:5.2f}: q(0)={s.q0:.4f} q(L)={s.qL:.4f} |q(0)-q(L)|={abs(s.q0-s.qL):.3e} (gas adiabatic: zero net absorption independent of EbGas={ebg:.1f})"

  # B4: finite-volume P1 slab vs closed form (validates discretization used for DDA zones)
  block:
    let n = 200
    let dz = L / float64(n)
    var maxErr = 0.0
    for g in [-0.5, 0.0, 0.85]:
      let btr = transportBeta(ka, ss, g)
      # unknowns G at cell centers, solve tridiagonal P1 with Marshak boundaries
      var a = newSeq[float64](n); var b = newSeq[float64](n); var c = newSeq[float64](n); var d = newSeq[float64](n)
      let dFace = 1.0 / (3.0 * btr)  # conductivity for G: q = -dFace dG/dz
      for i in 0 ..< n:
        b[i] = ka * dz
        d[i] = ka * dz * 4.0 * ebg
        if i > 0:
          let kf = dFace / dz
          b[i] += kf; a[i] = -kf
        if i < n - 1:
          let kf = dFace / dz
          b[i] += kf; c[i] = -kf
      # Marshak boundaries: flux into slab at z=0: q_in = (4 Eb1 - G_wall)/2 with G_wall extrapolated
      # Use boundary conductance: q_boundary = (4 Eb_w - G_cell) / (2 + 3 beta_tr dz/2)
      let hb = 1.0 / (2.0 + 1.5 * btr * dz)
      b[0] += hb; d[0] += hb * 4.0 * eb1
      b[n-1] += hb; d[n-1] += hb * 4.0 * eb2
      # Thomas
      for i in 1 ..< n:
        let m = a[i] / b[i-1]
        b[i] -= m * c[i-1]
        d[i] -= m * d[i-1]
      var G = newSeq[float64](n)
      G[n-1] = d[n-1] / b[n-1]
      for i in countdown(n - 2, 0): G[i] = (d[i] - c[i] * G[i+1]) / b[i]
      let q0 = hb * (4.0 * eb1 - G[0])
      let qL = -hb * (4.0 * eb2 - G[n-1])
      let ex = p1SlabSolve(eb1, eb2, ebg, ka, btr, L)
      let err = max(abs(q0 - ex.q0) / abs(ex.q0), abs(qL - ex.qL) / abs(ex.qL))
      maxErr = max(maxErr, err)
      echo fmt"    FV P1 slab n=200 g={g:5.2f}: q(0)={q0:.4f} (exact {ex.q0:.4f}) q(L)={qL:.4f} (exact {ex.qL:.4f}) rel err={err:.3e}"
    h.update(maxErr)

  # B5: single-pass multi-band DDA beam split: direct extinction vs absorption, albedo-conservative
  block:
    var grid = initVoxelMediaGrid[T](8, 8, 16, 2, vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)))
    for iz in 0 ..< 16:
      for iy in 0 ..< 8:
        for ix in 0 ..< 8:
          let idx = (iz * 8 + iy) * 8 + ix
          grid.kappa[idx] = T(1.0)
          grid.zoneId[idx] = int32(if iz < 8: 0 else: 1)
    # band properties: (kappa_a, sigma_s) per band, density pLoc = 1
    let kas = [0.0, 0.3, 0.05, 1.5]
    let sss = [0.0, 0.2, 1.2, 0.5]
    var bm: BandMedia[T]
    bm.grid = addr grid
    bm.mode = mmExtinction
    for b in 0 ..< 4: bm.kappaA[b] = kas[b]; bm.sigmaS[b] = sss[b]
    var segT: array[MaxWsggTotalBands, float64]
    var zA, zS: array[MaxWsggTotalBands, array[MaxNz, float64]]
    let orig = vec3(T(0.5), T(0.5), T(0.0))
    let dir = vec3(T(0), T(0), T(1))
    ddaSegmentBands(bm, orig, dir, T(1.0), 4, segT, zA, zS, 2)
    var maxClose = 0.0
    for b in 0 ..< 4:
      let absTot = zA[b][0] + zA[b][1]
      let scaTot = zS[b][0] + zS[b][1]
      let exactT = exp(-(kas[b] + sss[b]) * 1.0)
      maxClose = max(maxClose, abs(segT[b] + absTot + scaTot - 1.0))
      let heatFrac = absTot
      echo fmt"    band {b}: kappa_a={kas[b]:.2f} sigma_s={sss[b]:.2f} beam T={segT[b]:.6f} (exact exp(-beta L)={exactT:.6f}) absorbed(heats gas)={heatFrac:.6f} out-scattered={scaTot:.6f} sum={segT[b]+absTot+scaTot:.12f}"
    echo fmt"    albedo-conservative split closure max |T + absorbed + scattered - 1| = {maxClose:.3e}"
    h.update(maxClose)

  # B6: droplet plume: forward vs isotropic vs back scattering, collimated transmission & diffuse slab flux
  block:
    echo "  droplet plume (tau_ext = 2, omega = 0.95):"
    let tau = 2.0; let om = 0.95
    for g in [0.85, 0.0, -0.5]:
      let de = deltaEddingtonScale(1.0 - om, om, g)
      let directT = exp(-tau)  # collimated beam transmittance depends on extinction only, independent of g
      let q = p1SlabFluxPureScattering(1.0, 0.0, transportBeta((1.0 - om) * tau, om * tau, g), 1.0)
      echo fmt"    g={g:5.2f}: collimated direct transmittance exp(-tau)={directT:.5f}; delta-Eddington scaled tau'={de.tauScale*tau:.4f}, omega'={de.omegaP:.4f}, g'={de.gP:.4f}; transport optical depth tau_tr={transportBeta((1-om)*tau, om*tau, g):.4f}; diffuse P1 slab flux (Eb1=1,Eb2=0) = {q:.5f}"
  h.update(p1SlabFluxPureScattering(eb1, eb2, 0.15, 1.0))

# ----------------------------------------------------------------------------------
# EXP C: coupled multi-band WSGGM + specular-diffuse BVH + anisotropic scattering
#        monolithic SPD thermal PCG
# ----------------------------------------------------------------------------------
type
  BandExchange = object
    # symmetric exchange areas (m^2), indexed by thermal node 0..<ns surfaces, ns..<ns+nz gas
    w: array[MaxNt, array[MaxNt, float64]]
    emit: array[MaxNt, float64]   # emission area coefficient: emitted_p = emit_p * E_band(T_p)
    selfAbs: array[MaxNt, float64]

  CoupledSystem[T: SomeFloat] = object
    ns, nz, nt, nBands: int
    model: WsggModel[T]
    bands: array[MaxWsggTotalBands, BandExchange]
    cap: array[MaxNt, float64]
    fixedT: array[MaxNt, float64]
    isFixed: array[MaxNt, bool]
    # PCG scratch (preallocated, fixed size)
    A: array[MaxNt, array[MaxNt, float64]]
    b, x, r, z, p, Ap, diagInv: array[MaxNt, float64]

func gaussSolve(Kin: array[MaxNt, array[MaxNt, float64]]; rhs: array[MaxNt, float64]; n: int;
    sol: var array[MaxNt, float64]): bool =
  var K = Kin
  var y = rhs
  for c in 0 ..< n:
    var piv = c
    for rr in c + 1 ..< n:
      if abs(K[rr][c]) > abs(K[piv][c]): piv = rr
    if abs(K[piv][c]) < 1e-300: return false
    if piv != c:
      swap(K[piv], K[c]); swap(y[piv], y[c])
    for rr in c + 1 ..< n:
      let f = K[rr][c] / K[c][c]
      if f != 0.0:
        for cc in c ..< n: K[rr][cc] -= f * K[c][cc]
        y[rr] -= f * y[c]
  for rr in countdown(n - 1, 0):
    var s = y[rr]
    for cc in rr + 1 ..< n: s -= K[rr][cc] * sol[cc]
    sol[rr] = s / K[rr][rr]
  true

proc buildBandExchange(ex: SpecExchange; b: int; optics: openArray[SurfOptics];
    ns, nz: int; p1w: array[MaxNz, array[MaxNz, float64]]; bx: var BandExchange) =
  ## Symmetric Gebhart-Eckert-Sparrow total exchange areas for one band.
  ## Net power absorbed by node p:  Q_p = sum_q W_pq E_q - emit_p E_p.
  let nt = ns + nz
  for p in 0 ..< nt:
    for q in 0 ..< nt: bx.w[p][q] = 0.0
  # symmetrized incidence exchange areas S^s_ij = 1/2 (A_i F_ij + A_j F_ji)
  var ss: array[MaxNs, array[MaxNs, float64]]
  var sg: array[MaxNs, array[MaxNz, float64]]
  for i in 0 ..< ns:
    for j in 0 ..< ns:
      ss[i][j] = 0.5 * (ex.areas[i] * ex.surf[b][i][j] + ex.areas[j] * ex.surf[b][j][i])
    for m in 0 ..< nz:
      sg[i][m] = ex.areas[i] * ex.gasA[b][i][m]
  # radiosity system: K J = rhs
  # surface i: J_i = eps_i E_i + rho_d,i H_i,  A_i H_i = sum_j S^s_ij J_j + sum_m SG_im E_m
  # => A_i J_i - rho_d,i sum_j S^s_ij J_j = A_i eps_i E_i + rho_d,i sum_m SG_im E_m
  var K: array[MaxNt, array[MaxNt, float64]]
  for i in 0 ..< ns:
    for j in 0 ..< ns:
      K[i][j] = (if i == j: ex.areas[i] else: 0.0) - optics[i].rhoD * ss[i][j]
  # response matrix: columns = unit emission of each node q (surface q: E_q, gas: E_m)
  var respJ: array[MaxNt, array[MaxNs, float64]]  # [q][i]
  for q in 0 ..< nt:
    var rhs: array[MaxNt, float64]
    for i in 0 ..< ns:
      rhs[i] = 0.0
      if q < ns:
        if i == q: rhs[i] = ex.areas[i] * optics[i].eps
      else:
        rhs[i] = optics[i].rhoD * sg[i][q - ns]
    var sol: array[MaxNt, float64]
    discard gaussSolve(K, rhs, ns, sol)
    for i in 0 ..< ns: respJ[q][i] = sol[i]
  # net absorbed power of each node for each unit source
  var absorbed: array[MaxNt, array[MaxNt, float64]]  # [q][p]
  for q in 0 ..< nt:
    # irradiation on surface i
    for i in 0 ..< ns:
      var inc = 0.0
      for j in 0 ..< ns: inc += ss[i][j] * respJ[q][j]
      for m in 0 ..< nz:
        if q == ns + m: inc += sg[i][m]
      absorbed[q][i] = optics[i].eps * inc
    for m in 0 ..< nz:
      var a = 0.0
      for i in 0 ..< ns: a += sg[i][m] * respJ[q][i]
      absorbed[q][ns + m] = a
  # W_pq = absorbed[q][p] for p != q ; emission coefficient
  for p in 0 ..< nt:
    for q in 0 ..< nt:
      if p != q: bx.w[p][q] = absorbed[q][p]
  # symmetrize
  for p in 0 ..< nt:
    for q in p + 1 ..< nt:
      let s = 0.5 * (bx.w[p][q] + bx.w[q][p])
      bx.w[p][q] = s; bx.w[q][p] = s
  # Record self-absorption (diffuse-return + specular-return of a node's own emission): A_self,p
  # Net loss of p = (emit_p - A_self,p) E_p - sum_{q!=p} absorbed[q][p] E_q, and isothermal balance gives
  # emit_p - A_self,p = sum_{q!=p} W_pq, so the pairwise form is exact without storing A_self.
  for p in 0 ..< nt: bx.selfAbs[p] = absorbed[p][p]
  # emission coefficient: emitted_p = A_p eps_p for surfaces; for gas zone m: sum_i SG_im (1 - rho_s,i)
  for i in 0 ..< ns: bx.emit[i] = ex.areas[i] * optics[i].eps
  for m in 0 ..< nz:
    var c = 0.0
    for i in 0 ..< ns: c += sg[i][m] * (1.0 - optics[i].rhoS)
    bx.emit[ns + m] = c
  # add P1 gas-gas exchange (symmetric)
  for m in 0 ..< nz:
    for n in 0 ..< nz:
      if m != n:
        bx.w[ns + m][ns + n] += p1w[m][n]
        bx.emit[ns + m] += p1w[m][n]   # P1 link is an additional emission/absorption channel of the zone

func bandAsym(bx: BandExchange; nt: int): float64 =
  for p in 0 ..< nt:
    for q in 0 ..< nt:
      result = max(result, abs(bx.w[p][q] - bx.w[q][p]))

func emissionConsistency(bx: BandExchange; nt: int): float64 =
  ## max_p |emit_p - A_self,p - sum_{q!=p} W_pq| / emit_p : isothermal balance (incl. re-absorption of own
  ## emission returned by diffuse/specular reflections).
  for p in 0 ..< nt:
    var s = 0.0
    for q in 0 ..< nt:
      if q != p: s += bx.w[p][q]
    if bx.emit[p] > 0.0:
      result = max(result, abs(bx.emit[p] - bx.selfAbs[p] - s) / bx.emit[p])

type StepStats = object
  picard*: int
  pcg*: int
  nonMono*: int
  spdOk*: bool
  relFirstLaw*: float64
  maxIsoFlux*: float64

proc pcgSolve(cs: var CoupledSystem; nt: int; tol: float64; maxIt: int): tuple[iters: int, ok: bool] =
  # Jacobi-preconditioned CG on cs.A x = cs.b, warm start cs.x
  for i in 0 ..< nt:
    var ax = 0.0
    for j in 0 ..< nt: ax += cs.A[i][j] * cs.x[j]
    cs.r[i] = cs.b[i] - ax
    cs.diagInv[i] = 1.0 / cs.A[i][i]
    cs.z[i] = cs.diagInv[i] * cs.r[i]
    cs.p[i] = cs.z[i]
  var rz = 0.0
  var bnorm = 0.0
  for i in 0 ..< nt:
    rz += cs.r[i] * cs.z[i]
    bnorm += cs.b[i] * cs.b[i]
  bnorm = sqrt(bnorm)
  var rn = 0.0
  for i in 0 ..< nt: rn += cs.r[i] * cs.r[i]
  if sqrt(rn) <= tol * bnorm: return (0, true)
  for it in 1 .. maxIt:
    for i in 0 ..< nt:
      var ax = 0.0
      for j in 0 ..< nt: ax += cs.A[i][j] * cs.p[j]
      cs.Ap[i] = ax
    var pAp = 0.0
    for i in 0 ..< nt: pAp += cs.p[i] * cs.Ap[i]
    if not (pAp > 0.0): return (it, false)
    let alpha = rz / pAp
    rn = 0.0
    for i in 0 ..< nt:
      cs.x[i] += alpha * cs.p[i]
      cs.r[i] -= alpha * cs.Ap[i]
      rn += cs.r[i] * cs.r[i]
    if sqrt(rn) <= tol * bnorm: return (it, true)
    var rzNew = 0.0
    for i in 0 ..< nt:
      cs.z[i] = cs.diagInv[i] * cs.r[i]
      rzNew += cs.r[i] * cs.z[i]
    let beta = rzNew / rz
    rz = rzNew
    for i in 0 ..< nt: cs.p[i] = cs.z[i] + beta * cs.p[i]
  (maxIt, false)

proc choleskySpd(cs: CoupledSystem; nt: int): bool =
  var L: array[MaxNt, array[MaxNt, float64]]
  for i in 0 ..< nt:
    for j in 0 .. i:
      var s = cs.A[i][j]
      for k in 0 ..< j: s -= L[i][k] * L[j][k]
      if i == j:
        if not (s > 0.0): return false
        L[i][j] = sqrt(s)
      else: L[i][j] = s / L[j][j]
  true

proc thermalStep[T: SomeFloat](cs: var CoupledSystem[T]; temps: var array[MaxNt, float64]; dt: float64;
    picardMax: int): StepStats =
  let nt = cs.nt
  var tOld = temps
  var tCur = temps
  result.spdOk = true
  for pic in 1 .. picardMax:
    result.picard = pic
    for i in 0 ..< nt:
      for j in 0 ..< nt: cs.A[i][j] = 0.0
      cs.b[i] = 0.0
      if cs.isFixed[i]:
        cs.A[i][i] = 1.0
        cs.b[i] = cs.fixedT[i]
      else:
        cs.A[i][i] = cs.cap[i] / dt
        cs.b[i] = cs.cap[i] / dt * tOld[i]
    for p in 0 ..< nt:
      for q in p + 1 ..< nt:
        # collapse bands into one nonnegative conductance + antisymmetric defect
        var wBand: array[MaxWsggTotalBands, float64]
        var any = false
        for b in 0 .. cs.nBands:
          wBand[b] = cs.bands[b].w[p][q]
          if wBand[b] > 0.0: any = true
        if not any: continue
        let lin = evalWsggEdgeLinearization(cs.model, wBand, tCur[p], tCur[q])
        result.nonMono += lin.nonMono
        let g = lin.gEff
        let d = lin.defectIJ
        # equation for node p: ... + g (Tp - Tq) = -d ...; fixed nodes keep identity rows
        if not cs.isFixed[p]:
          cs.A[p][p] += g; cs.A[p][q] -= g; cs.b[p] -= d
        if not cs.isFixed[q]:
          cs.A[q][q] += g; cs.A[q][p] -= g; cs.b[q] += d
    if not choleskySpd(cs, nt): result.spdOk = false
    for i in 0 ..< nt: cs.x[i] = tCur[i]
    let pr = pcgSolve(cs, nt, 1e-13, 200)
    result.pcg += pr.iters
    if not pr.ok: result.spdOk = false
    var md = 0.0
    for i in 0 ..< nt:
      md = max(md, abs(cs.x[i] - tCur[i]))
      tCur[i] = cs.x[i]
    if md < 1e-11: break
  # First law: sum over non-fixed nodes of cap*(Tnew - Told) + dt * net radiative loss = 0
  # Evaluate exact nonlinear net power at converged state for non-fixed nodes, plus boundary exchange.
  var e0 = 0.0; var e1 = 0.0
  for i in 0 ..< nt:
    if not cs.isFixed[i]:
      e0 += cs.cap[i] * tOld[i]
      e1 += cs.cap[i] * tCur[i]
  # net radiative power into non-fixed nodes
  var netIn = 0.0
  for p in 0 ..< nt:
    if cs.isFixed[p]: continue
    var qp = 0.0
    for q in 0 ..< nt:
      if q == p: continue
      var wBand: array[MaxWsggTotalBands, float64]
      for b in 0 .. cs.nBands: wBand[b] = cs.bands[b].w[p][q]
      let lin = evalWsggEdgeLinearization(cs.model, wBand, tCur[p], tCur[q])
      qp += lin.exactFluxIJ
    netIn -= qp
  let scale = max(1e-300, abs(e0))
  result.relFirstLaw = abs((e1 - e0) - dt * netIn) / scale
  # Note: if fixed nodes exchange with free nodes, netIn includes that exchange, and energy of free nodes changes accordingly.
  for i in 0 ..< nt: temps[i] = tCur[i]

proc setupCoupled[T: SomeFloat](cs: var CoupledSystem[T]; enc: var DynamicRadiativeEnclosure[T];
    optics: openArray[SurfOptics]; grid: var VoxelMediaGrid[T]; nRays: int;
    sigmaS: array[MaxWsggTotalBands, float64]; gAsym: float64; enableP1: bool; verbose: bool): SpecExchange =
  ## Builds per-band symmetric total exchange matrices.
  let ns = 6
  let nz = 2
  cs.ns = ns; cs.nz = nz; cs.nt = ns + nz
  cs.model = initWsggH2O1Atm[T]()
  cs.nBands = cs.model.nAbsBands
  var bm: BandMedia[T]
  bm.grid = addr grid
  bm.mode = mmAbsorbing
  for b in 1 .. cs.nBands: bm.kappaA[b] = float64(cs.model.kPress[b - 1]) * 0.3  # P_wc = 0.3 atm
  bm.kappaA[0] = 0.0
  let ex = buildSpecularExchange(enc, optics, nRays, cs.nBands + 1, bm, dmIncidence, tmWeightCutoff, MaxChainBounces, -1.0, nz)
  # P1 gas-gas exchange weights (area units): conductance G_mn = k_rad * A_mn / d_mn / (4 sigma T^3) = A_mn / (3 beta_tr d)
  var p1: array[MaxWsggTotalBands, array[MaxNz, array[MaxNz, float64]]]
  if enableP1 and nz == 2:
    let aInt = 1.0 * 1.0      # interface area between the two half-box zones
    let dZ = 0.25            # centroid distance (zone height 0.25 each)
    for b in 1 .. cs.nBands:
      let btr = transportBeta(bm.kappaA[b], sigmaS[b], gAsym)
      let wRaw = aInt / (3.0 * btr * dZ)
      # Levermore-Pomraning style cap: exchange area cannot exceed the interface area (blackbody limit)
      let wLim = wRaw * aInt / (wRaw + aInt)
      p1[b][0][1] = wLim; p1[b][1][0] = wLim
      if verbose:
        echo fmt"    P1 band {b}: kappa_a={bm.kappaA[b]:.4f} sigma_s={sigmaS[b]:.3f} g={gAsym:.2f} beta_tr={btr:.4f} W_raw={wRaw:.5f} W_lim={wLim:.5f}"
  for b in 0 .. cs.nBands:
    buildBandExchange(ex, b, optics, ns, nz, p1[b], cs.bands[b])
    if verbose:
      echo fmt"    band {b}: W symmetry viol={bandAsym(cs.bands[b], cs.nt):.2e} isothermal balance max rel |emit_p - A_self,p - sum_(q!=p) W_pq| = {emissionConsistency(cs.bands[b], cs.nt):.3e}"
  ex

proc expC[T: SomeFloat](label: string; h: var StateHasher) =
  echo fmt"=== [{label}] EXP C: Coupled Multi-Band WSGGM + Specular-Diffuse BVH + Anisotropic Scattering SPD Thermal PCG ==="
  var patches = makeBox[T](T(1), T(1), T(0.5))
  var enc = initDynamicRadiativeEnclosure[T](patches, closedEnclosure = true, raysPerPatch = 1024)
  var grid = initVoxelMediaGrid[T](8, 8, 8, 2, vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(0.5)))
  for iz in 0 ..< 8:
    for iy in 0 ..< 8:
      for ix in 0 ..< 8:
        let idx = (iz * 8 + iy) * 8 + ix
        grid.kappa[idx] = T(1.0)
        grid.zoneId[idx] = int32(if iz < 4: 0 else: 1)
  var optics = newSeq[SurfOptics](6)
  optics[0] = makeSurf(0.8, 0.0); optics[1] = makeSurf(0.6, 0.0)
  for j in 2 .. 5: optics[j] = makeSurf(0.05, 0.90)
  var sigmaS: array[MaxWsggTotalBands, float64]
  sigmaS = [0.0, 0.4, 0.4, 0.4, 0.0]
  var cs: CoupledSystem[T]
  let ex = setupCoupled(cs, enc, optics, grid, 16384, sigmaS, 0.85, true, true)
  # gas closure check per band: surface absorbed fractions + gas absorption
  for b in 0 .. cs.nBands:
    var worst = 0.0
    for i in 0 ..< 6:
      var s = ex.escape[b][i]
      for j in 0 ..< 6: s += (1.0 - optics[j].rhoS) * ex.surf[b][i][j]
      for m in 0 ..< 2: s += ex.gasA[b][i][m]
      worst = max(worst, abs(s - 1.0))
    echo fmt"    band {b}: specular-chain weighted closure (surfaces + gas) viol = {worst:.3e}; reciprocity viol = {reciprocityViolation(ex, b):.3e}; gas absorbed frac from bottom = {ex.gasA[b][0][0] + ex.gasA[b][0][1]:.5f}"

  # transient
  for i in 0 ..< cs.nt: cs.cap[i] = 2000.0
  cs.cap[6] = 300.0; cs.cap[7] = 300.0
  var temps: array[MaxNt, float64]
  temps[0] = 2200.0; temps[1] = 600.0
  for j in 2 .. 5: temps[j] = 1200.0
  temps[6] = 1800.0; temps[7] = 900.0
  var e0 = 0.0
  for i in 0 ..< cs.nt: e0 += cs.cap[i] * temps[i]
  var maxFL = 0.0
  var totPic = 0; var totPcg = 0; var nonMono = 0
  var spdAll = true
  const nSteps = 40
  for step in 0 ..< nSteps:
    let st = thermalStep(cs, temps, 0.5, 30)
    maxFL = max(maxFL, st.relFirstLaw)
    totPic += st.picard; totPcg += st.pcg; nonMono += st.nonMono
    if not st.spdOk: spdAll = false
  var e1 = 0.0
  for i in 0 ..< cs.nt: e1 += cs.cap[i] * temps[i]
  var line = ""
  for i in 0 ..< cs.nt: line &= fmt"{temps[i]:8.2f}"
  echo fmt"  transient {nSteps} steps: T ={line}"
  echo fmt"    energy drift |E_end-E_start|/E_start = {abs(e1-e0)/e0:.3e}; max per-step residual relFirstLaw = {maxFL:.3e}; picard total={totPic} pcg total={totPcg} nonMono={nonMono} SPD all={spdAll}"

  when defined(nimAllocStats):
    let a0 = getAllocStats()
  for step in 0 ..< 20:
    discard thermalStep(cs, temps, 0.5, 30)
  when defined(nimAllocStats):
    let a1 = getAllocStats()
    echo fmt"  steady-state heap allocations over 20 further thermal steps: {a1 - a0}"
  # isothermal
  var iso: array[MaxNt, float64]
  for i in 0 ..< cs.nt: iso[i] = 1500.0
  var csIso = cs
  let stI = thermalStep(csIso, iso, 0.5, 30)
  var maxDev = 0.0
  for i in 0 ..< cs.nt: maxDev = max(maxDev, abs(iso[i] - 1500.0))
  echo fmt"  isothermal 1500 K: max |dT| = {maxDev:.3e}, residual relFirstLaw = {stI.relFirstLaw:.3e}"
  for i in 0 ..< cs.nt: h.update(temps[i])

proc expM[T: SomeFloat](label: string; h: var StateHasher) =
  echo fmt"=== [{label}] EXP M: Participating-Media Specular Chains (pure-mirror side walls) ==="
  var patches = makeBox[T](T(1), T(1), T(0.5))
  var enc = initDynamicRadiativeEnclosure[T](patches, closedEnclosure = true, raysPerPatch = 1024)
  var grid = initVoxelMediaGrid[T](8, 8, 8, 2, vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(0.5)))
  for iz in 0 ..< 8:
    for iy in 0 ..< 8:
      for ix in 0 ..< 8:
        let idx = (iz * 8 + iy) * 8 + ix
        grid.kappa[idx] = T(1.0)
        grid.zoneId[idx] = int32(if iz < 4: 0 else: 1)
  var optics = newSeq[SurfOptics](6)
  optics[0] = makeSurf(0.8, 0.0); optics[1] = makeSurf(0.6, 0.0)
  for j in 2 .. 5: optics[j] = makeSurf(0.0, 1.0)
  var bm: BandMedia[T]
  bm.grid = addr grid
  bm.mode = mmExtinction
  bm.kappaA = [0.0, 0.2, 0.0, 0.0, 0.0]
  bm.sigmaS = [0.0, 0.8, 1.5, 0.0, 0.0]
  let ex = buildSpecularExchange(enc, optics, 16384, 3, bm, dmIncidence, tmWeightCutoff, MaxChainBounces, -1.0, 2)
  for b in 0 ..< 3:
    var worst = 0.0
    var worstNoSca = 0.0
    var scaTot = 0.0
    var absTot = 0.0
    for i in 0 ..< 6:
      var s = ex.escape[b][i]
      var s2 = ex.escape[b][i]
      for j in 0 ..< 6:
        s += (1.0 - optics[j].rhoS) * ex.surf[b][i][j]
        s2 += (1.0 - optics[j].rhoS) * ex.surf[b][i][j]
      for m in 0 ..< 2:
        s += ex.gasA[b][i][m] + ex.gasS[b][i][m]
        s2 += ex.gasA[b][i][m]
        scaTot += ex.gasS[b][i][m]
        absTot += ex.gasA[b][i][m]
      worst = max(worst, abs(s - 1.0))
      worstNoSca = max(worstNoSca, abs(s2 - 1.0))
    echo fmt"  band {b}: kappa_a={bm.kappaA[b]:.2f} sigma_s={bm.sigmaS[b]:.2f}: gas+surface closure incl. out-scattered channel viol={worst:.3e}; if scattered energy dropped={worstNoSca:.3e}; reciprocity viol={reciprocityViolation(ex,b):.3e}; mean gas-absorbed fraction={absTot/6.0:.4f}; mean out-scattered fraction={scaTot/6.0:.4f}"
    h.update(worst)
    h.update(absTot)

proc runAll[T: SomeFloat](label: string) =
  var h = initStateHasher()
  expA[T](label, h)
  expB[T](label, h)
  expM[T](label, h)
  expC[T](label, h)
  echo fmt"  Hash[{label}]: 0x{h.finish():016x}"

runAll[float64]("f64")
runAll[float32]("f32")
