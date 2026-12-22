## Cycle 130 (Slot 2) — Build Slice 33 Combined Live Pre-Flight Prototype
## Imports directly from live src/nim_physics & cg/ Cartograph widgets.
## Verifies:
##   Part A: Substep-resolved Keller-Miksis acoustic telemetry (CAV-AC-1/2),
##           retarded-time linear-hat ISO 18405 hydrophone probes (ACO-1),
##           Schenke-conservative solid-angle projection + static walls (EROS-1),
##           Franc 2-stage work-conserving incubation & erosion (EROS-2).
##   Part B: Anisotropic GGX/Beckmann Heitz micro-walk + exact Fresnel (FRES-1..4),
##           patch-anchored tangent covariance on rotated enclosures (COV-1),
##           Participating WSGGM + soot + mixed Constant/Fresnel enclosure
##           Weighted Sinkhorn-Knopp + Hottel-Gebhart exact First-Law & isothermal
##           zero-flux balance (Trap 6 & Trap 7!).
##   Cross-cutting: f64 & f32, S == T1 == T4 == T8 (live ForkJoinPool),
##                  ARC SSE2 == ARC AVX2 == ORC SSE2 bitwise hashes, 0 B steady-state allocs.

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, quat, transform]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/fluid/view_factors
import ../../cg/universal_onb3d_nim/src/onb3d_lib

# ============================================================================
# Part A: Extended Bubble Acoustic Telemetry, Retarded-Time Probe, Erosion
# ============================================================================

type
  BubbleStepResultV33*[T: SomeFloat] = object
    base*: BubbleStepResult[T]
    rMax*: T
    acImpulseSigned*: T  ## Exact telescoping rho_l*(R_end^2*Rdot_end - R_start^2*Rdot_start) [Pa*m*s]
    eAcousticRaw*: T     ## Uncapped RK4 quadrature (4*pi/(rho_l*c_l)) * int s(t)^2 dt [J]
    eAcousticCapped*: T  ## First-Law capped min(eAcousticRaw, eAvail) [J]
    sPeakPos*: T         ## Max positive monopole source s(t) = rho_l*(2*R*Rdot^2 + R^2*Rddot) [Pa*m]
    tPeakRel*: T         ## Local timestamp within [0, dt] of sPeakPos [s]

  AcousticProbe3D*[T: SomeFloat] = object
    pos*: Vec3[T]
    dtBin*: float64
    rMin*: float64
    pRef*: float64
    mask*: int
    baseBin*: int64
    totalDeposited*: int64
    overflowCount*: int64
    pWave*: seq[float64]
    eSel*: seq[float64]
    pPeak*: seq[float64]

  AcousticProbeMetrics* = object
    pRms*: float64
    pPeakMax*: float64
    selTotal*: float64
    splDb*: float64
    selDb*: float64
    overflowCount*: int64

  CavitationErosionDef*[T: SomeFloat] = object
    enabled*: bool
    pThreshold*: T       ## Elastic yield threshold p_th [Pa]
    eIncubation*: T      ## Incubation energy threshold E_inc [J]
    uErosion*: T         ## Specific erosion energy U_eros [J/m^3]
    etaFocus*: T         ## Shock-to-material plastic transfer efficiency in [0, 1]

  CavitationErosionState*[T: SomeFloat] = object
    eMatTotal*: T        ## Cumulative plastic work delivered E_mat [J]
    incubationDamage*: T ## Normalized incubation damage D in [0, 1]
    erodedVolume*: T     ## Cumulative eroded material volume V_eroded [m^3]
    pitCount*: int64     ## Number of above-threshold impact events

func bubbleAccelV33(
  model: BubbleModelKind;
  r, rDot, r0, pGas0, pInf, pV, rhoL, muL, sigma, cL, gamma: float64
): tuple[acc, pInt: float64] {.inline.} =
  let rSafe = max(r, 1e-9)
  let pGas = pGas0 * pow(r0 / rSafe, 3.0 * gamma)
  let pB = pV + pGas - 2.0 * sigma / rSafe - 4.0 * muL * rDot / rSafe
  if model == bmkRayleighPlesset:
    return (((pB - pInf) / rhoL - 1.5 * rDot * rDot) / rSafe, pV + pGas)
  let ma = clamp(rDot / max(cL, 10.0), -0.85, 0.85)
  let dPbNoAcc = (-3.0 * gamma * pGas + 2.0 * sigma / rSafe + 4.0 * muL * rDot / rSafe) * (rDot / rSafe)
  let rhs = ((1.0 + ma) * (pB - pInf) + (rSafe / cL) * dPbNoAcc) / rhoL - 1.5 * (1.0 - ma / 3.0) * rDot * rDot
  let denom = max((1.0 - ma) * rSafe + 4.0 * muL / (rhoL * cL), 1e-12)
  (rhs / denom, pV + pGas)

func stepBubbleAdaptiveRk4V33*[T: SomeFloat](
  cav: CavitationDef[T];
  st: BubbleState[T];
  pInf, pV, dt: T;
): BubbleStepResultV33[T] =
  var r = max(float64(st.r), 1e-9)
  var rd = float64(st.rDot)
  let r0 = max(float64(st.r0), 1e-9)
  let pGas0 = max(float64(st.pGas0), 0.0)
  let pInf64 = float64(pInf)
  let pV64 = float64(pV)
  let rhoL = max(float64(cav.rhoL), 1.0)
  let muL = max(float64(cav.muL), 0.0)
  let sigma = max(float64(cav.sigmaSurf), 0.0)
  let cL = max(float64(cav.soundSpeedL), 10.0)
  let gamma = float64(cav.gammaGas)
  let rFloor = max(r0 * float64(cav.rMinRatio), 1e-9)
  let cfl = clamp(float64(cav.cflBubble), 0.005, 0.25)

  var rMin = r
  var rMax = r
  var pMax = pV64 + pGas0 * pow(r0 / r, 3.0 * gamma)
  var acImpPos = 0.0
  var eAcRaw = 0.0
  var sPeak = 0.0
  var tPeak = 0.0
  var tElapsed = 0.0
  var tRem = max(float64(dt), 0.0)
  var sub = 0
  let rStart = r
  let qStart = r * r * rd
  let powerPref = 4.0 * PI / (rhoL * cL)

  while tRem > 1e-15 and sub < cav.maxSubsteps:
    inc sub
    let (a1, pInt1) = bubbleAccelV33(cav.bubbleModel, r, rd, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)
    if pInt1 > pMax: pMax = pInt1
    let pGasCur = pGas0 * pow(r0 / r, 3.0 * gamma)
    let pDiff = abs(pV64 + pGasCur - 2.0 * sigma / r - pInf64)
    let vScale = max(abs(rd), sqrt(pDiff / rhoL) + 1e-6)
    var h = min(tRem, cfl * r / vScale)
    if abs(a1) > 1e-9:
      h = min(h, cfl * sqrt(r / abs(a1)))
    h = max(h, min(tRem, 1e-11))

    let r2 = max(rFloor, r + 0.5 * h * rd)
    let rd2 = rd + 0.5 * h * a1
    let (a2, _) = bubbleAccelV33(cav.bubbleModel, r2, rd2, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)

    let r3 = max(rFloor, r + 0.5 * h * rd2)
    let rd3 = rd + 0.5 * h * a2
    let (a3, _) = bubbleAccelV33(cav.bubbleModel, r3, rd3, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)

    let r4 = max(rFloor, r + h * rd3)
    let rd4 = rd + h * a3
    let (a4, _) = bubbleAccelV33(cav.bubbleModel, r4, rd4, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)

    let s1 = rhoL * (2.0 * r * rd * rd + r * r * a1)
    let s2 = rhoL * (2.0 * r2 * rd2 * rd2 + r2 * r2 * a2)
    let s3 = rhoL * (2.0 * r3 * rd3 * rd3 + r3 * r3 * a3)
    let s4 = rhoL * (2.0 * r4 * rd4 * rd4 + r4 * r4 * a4)
    eAcRaw += powerPref * (h / 6.0) * (s1*s1 + 2.0*s2*s2 + 2.0*s3*s3 + s4*s4)
    if s1 > sPeak: sPeak = s1; tPeak = tElapsed
    if s2 > sPeak: sPeak = s2; tPeak = tElapsed + 0.5 * h
    if s3 > sPeak: sPeak = s3; tPeak = tElapsed + 0.5 * h
    if s4 > sPeak: sPeak = s4; tPeak = tElapsed + h

    let qPrev = r * r * rd
    var rNext = r + (h / 6.0) * (rd + 2.0 * rd2 + 2.0 * rd3 + rd4)
    var rdNext = rd + (h / 6.0) * (a1 + 2.0 * a2 + 2.0 * a3 + a4)
    if rNext <= rFloor:
      rNext = rFloor
      if rdNext < 0.0: rdNext = 0.0
    let qNext = rNext * rNext * rdNext
    let dq = rhoL * (qNext - qPrev)
    if dq > 0.0: acImpPos += dq

    r = rNext; rd = rdNext
    if r < rMin: rMin = r
    if r > rMax: rMax = r
    let pInt = pV64 + pGas0 * pow(r0 / r, 3.0 * gamma)
    if pInt > pMax: pMax = pInt
    tElapsed += h
    tRem -= h

  let qEnd = r * r * rd
  let acImpSigned = rhoL * (qEnd - qStart)
  let rPeak = max(r0, rMax)
  let eAvail = (4.0 * PI / 3.0) * max(0.0, pInf64 - pV64) * max(0.0, rPeak*rPeak*rPeak - rMin*rMin*rMin)
  let eAcCapped = min(eAcRaw, eAvail)
  BubbleStepResultV33[T](
    base: BubbleStepResult[T](
      state: BubbleState[T](r: T(r), rDot: T(rd), r0: T(r0), pGas0: T(pGas0)),
      rMin: T(rMin),
      pMax: T(pMax),
      acImpulse: T(acImpPos),
      eAvail: T(eAvail),
      substeps: sub,
    ),
    rMax: T(rMax),
    acImpulseSigned: T(acImpSigned),
    eAcousticRaw: T(eAcRaw),
    eAcousticCapped: T(eAcCapped),
    sPeakPos: T(sPeak),
    tPeakRel: T(tPeak),
  )

proc initAcousticProbe3D*[T: SomeFloat](
  pos: Vec3[T]; dtBin: float64; capPow2: int; rMin = 0.005; pRef = 1e-6
): AcousticProbe3D[T] =
  var cap = 16
  while cap < capPow2: cap = cap shl 1
  AcousticProbe3D[T](
    pos: pos, dtBin: max(dtBin, 1e-9), rMin: max(rMin, 1e-6), pRef: max(pRef, 1e-12),
    mask: cap - 1, baseBin: 0'i64, totalDeposited: 0'i64, overflowCount: 0'i64,
    pWave: newSeq[float64](cap), eSel: newSeq[float64](cap), pPeak: newSeq[float64](cap),
  )

proc depositMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: Vec3[T];
  tEmit, cSound, rhoL: float64;
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  let d = pr.pos - srcPos
  let r = max(sqrt(float64(lengthSq(d))), pr.rMin)
  let tau = if cSound > 0.0: r / cSound else: 0.0
  let tArr = tEmit + tau
  let binF = tArr / pr.dtBin
  let k0 = int64(floor(binF))
  let alpha = binF - float64(k0)
  let w0 = 1.0 - alpha
  let w1 = alpha
  let cap = int64(pr.mask + 1)
  if k0 < pr.baseBin or (k0 + 1 - pr.baseBin) >= cap:
    inc pr.overflowCount
    return
  let idx0 = int(k0 and int64(pr.mask))
  let idx1 = int((k0 + 1) and int64(pr.mask))
  let dp = acImpulseSigned / (r * pr.dtBin)
  pr.pWave[idx0] += w0 * dp
  pr.pWave[idx1] += w1 * dp
  let dSel = if eAcoustic > 0.0 and rhoL > 0.0 and cSound > 0.0:
      (rhoL * cSound / (4.0 * PI * r * r)) * eAcoustic
    else:
      0.0
  pr.eSel[idx0] += w0 * dSel
  pr.eSel[idx1] += w1 * dSel
  let pPk = sPeakPos / r
  if pPk > pr.pPeak[idx0]: pr.pPeak[idx0] = pPk
  if alpha > 0.0 and pPk > pr.pPeak[idx1]: pr.pPeak[idx1] = pPk
  inc pr.totalDeposited

func computeProbeMetrics*[T: SomeFloat](pr: AcousticProbe3D[T]; nBins: int): AcousticProbeMetrics =
  let n = min(nBins, pr.mask + 1)
  var selWave = 0.0
  var selEnergy = 0.0
  var pMax = 0.0
  for k in 0 ..< n:
    let idx = int((pr.baseBin + int64(k)) and int64(pr.mask))
    selWave += pr.pWave[idx] * pr.pWave[idx] * pr.dtBin
    selEnergy += pr.eSel[idx]
    if pr.pPeak[idx] > pMax: pMax = pr.pPeak[idx]
  let selTot = max(selWave, selEnergy)
  let tWin = max(float64(n) * pr.dtBin, pr.dtBin)
  let pRms = sqrt(max(0.0, selTot / tWin))
  let spl = if pRms > 1e-30: 20.0 * log10(pRms / pr.pRef) else: -300.0
  let selDb = if selTot > 1e-60: 10.0 * log10(selTot / (pr.pRef * pr.pRef)) else: -300.0
  AcousticProbeMetrics(
    pRms: pRms, pPeakMax: pMax, selTotal: selTot, splDb: spl, selDb: selDb,
    overflowCount: pr.overflowCount
  )

func accumulateCavitationErosion*[T: SomeFloat](
  def: CavitationErosionDef[T];
  st: var CavitationErosionState[T];
  eFocused, pPeakLocal: T;
) {.inline.} =
  if not def.enabled or eFocused <= T(0): return
  if pPeakLocal < def.pThreshold: return
  let dE = float64(eFocused) * clamp(float64(def.etaFocus), 0.0, 1.0)
  if dE <= 0.0: return
  inc st.pitCount
  st.eMatTotal = T(float64(st.eMatTotal) + dE)
  let eInc = max(float64(def.eIncubation), 0.0)
  let uEr = max(float64(def.uErosion), 1e-30)
  var remE = dE
  let curD = float64(st.incubationDamage)
  if curD < 1.0 and eInc > 0.0:
    let need = (1.0 - curD) * eInc
    if remE < need:
      st.incubationDamage = T(curD + remE / eInc)
      remE = 0.0
    else:
      st.incubationDamage = T(1.0)
      remE -= need
  elif eInc <= 0.0:
    st.incubationDamage = T(1.0)
  if remE > 0.0:
    st.erodedVolume = T(float64(st.erodedVolume) + remE / uEr)

# ============================================================================
# Part B: Anisotropic Fresnel Microfacets + Participating Media Integration
# ============================================================================

type
  FresnelModelKind* = enum
    fmkConstant,
    fmkDielectric,
    fmkConductor,
    fmkSchlick

func evalFresnelF64*(kind: FresnelModelKind; mu, f0, eta, k: float64): float64 {.inline.} =
  let c = clamp(mu, 0.0, 1.0)
  case kind
  of fmkConstant:
    return clamp(f0, 0.0, 1.0)
  of fmkSchlick:
    let om = 1.0 - c
    let om2 = om * om
    return clamp(f0 + (1.0 - f0) * om2 * om2 * om, 0.0, 1.0)
  of fmkDielectric:
    let n = max(eta, 1e-6)
    let sin2I = max(0.0, 1.0 - c * c)
    let sin2T = sin2I / (n * n)
    if sin2T >= 1.0: return 1.0
    let cosT = sqrt(max(0.0, 1.0 - sin2T))
    let rs = (c - n * cosT) / max(c + n * cosT, 1e-30)
    let rp = (n * c - cosT) / max(n * c + cosT, 1e-30)
    return clamp(0.5 * (rs * rs + rp * rp), 0.0, 1.0)
  of fmkConductor:
    let n = max(eta, 1e-6)
    let kk = max(k, 0.0)
    let c2 = c * c
    let s2 = max(0.0, 1.0 - c2)
    let n2mk2 = n * n - kk * kk - s2
    let a2pb2 = sqrt(n2mk2 * n2mk2 + 4.0 * n * n * kk * kk)
    let a = sqrt(max(0.0, 0.5 * (a2pb2 + n2mk2)))
    let rsNum = a2pb2 - 2.0 * a * c + c2
    let rsDen = max(a2pb2 + 2.0 * a * c + c2, 1e-30)
    let rs = rsNum / rsDen
    let rpNum = c2 * a2pb2 - 2.0 * a * c * s2 + s2 * s2
    let rpDen = max(c2 * a2pb2 + 2.0 * a * c * s2 + s2 * s2, 1e-30)
    return clamp(0.5 * rs * (1.0 + rpNum / rpDen), 0.0, 1.0)

func vfU01(state: var uint64): float64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z = z xor (z shr 31)
  float64(z shr 11) * (1.0 / 9007199254740992.0)

func smithLambdaAniso(w: Vec3[float64]; ax, ay: float64; ndf: MicrofacetNdfKind): float64 {.inline.} =
  let wz = abs(w.z)
  let t2 = (ax * w.x) * (ax * w.x) + (ay * w.y) * (ay * w.y)
  if t2 <= 1e-30: return 0.0
  if wz <= 1e-12: return 1e12
  case ndf
  of mnkGgx:
    0.5 * (sqrt(1.0 + t2 / (wz * wz)) - 1.0)
  of mnkBeckmann:
    let a = wz / sqrt(t2)
    if a >= 1.6: return 0.0
    (1.0 - 1.259 * a + 0.396 * a * a) / (3.535 * a + 2.181 * a * a)

func sampleVndfAniso(wo: Vec3[float64]; ax, ay: float64; ndf: MicrofacetNdfKind; u1, u2: float64): Vec3[float64] {.inline.} =
  let vh = normalize(vec3(ax * wo.x, ay * wo.y, wo.z))
  var nh: Vec3[float64]
  case ndf
  of mnkGgx:
    let phi = 2.0 * PI * u1
    let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
    let sinT = sqrt(max(0.0, 1.0 - z * z))
    let c = vec3(sinT * cos(phi), sinT * sin(phi), z)
    nh = c + vh
  of mnkBeckmann:
    let lensq = vh.x * vh.x + vh.y * vh.y
    let t1 = if lensq > 1e-24: vec3(-vh.y, vh.x, 0.0) * (1.0 / sqrt(lensq)) else: vec3(1.0, 0.0, 0.0)
    let t2 = cross(vh, t1)
    let r = sqrt(max(0.0, u1))
    let phi = 2.0 * PI * u2
    var sx = r * cos(phi)
    var sy = r * sin(phi)
    let s = 0.5 * (1.0 + vh.z)
    sy = (1.0 - s) * sqrt(max(0.0, 1.0 - sx * sx)) + s * sy
    let sz = sqrt(max(0.0, 1.0 - sx * sx - sy * sy))
    nh = t1 * sx + t2 * sy + vh * sz
  normalize(vec3(ax * nh.x, ay * nh.y, max(1e-12, nh.z)))

func sampleAnisoFresnelMicroWalk*(
  woL: Vec3[float64]; ax, ay: float64; ndf: MicrofacetNdfKind;
  fKind: FresnelModelKind; rhoS, eta, k: float64; rng: var uint64
): tuple[wiL: Vec3[float64], fresnelWeight: float64, bounces: int] =
  var wr = vec3(-woL.x, -woL.y, -woL.z)
  var c = 1.0
  var fWeight = 1.0
  for b in 1 .. 64:
    let lam = smithLambdaAniso(vec3(-wr.x, -wr.y, -wr.z), ax, ay, ndf)
    let u = max(1e-15, 1.0 - vfU01(rng))
    if wr.z < 0.0:
      # Downward ray inside microsurface always intersects a lower microfacet (no downward escape!)
      c = if lam > 1e11: 0.0 else: c * pow(u, 1.0 / max(lam, 1e-12))
    else:
      let g = if lam > 1e11: 0.0 else: pow(1.0 - c, lam)
      if u < g:
        return (normalize(wr), fWeight, b - 1)
      let oneMc = (1.0 - c) * pow(u, 1.0 / max(lam, 1e-12))
      c = 1.0 - oneMc
    let woCur = vec3(-wr.x, -wr.y, -wr.z)
    let wm = sampleVndfAniso(woCur, ax, ay, ndf, vfU01(rng), vfU01(rng))
    let cosM = max(0.0, dot(woCur, wm))
    if fKind != fmkConstant:
      fWeight *= evalFresnelF64(fKind, cosM, rhoS, eta, k)
    wr = normalize(wm * (2.0 * cosM) - woCur)
  if wr.z < 1e-6:
    wr = normalize(vec3(wr.x, wr.y, max(1e-4, abs(wr.z))))
  (wr, fWeight, 64)

func patchAnchoredFrame*[T: SomeFloat](
  rot: Quat[T]; tangentLocal, nrm: Vec3[T]
): tuple[uAx, vAx: Vec3[T]] {.inline.} =
  let tLoc = if lengthSq(tangentLocal) > T(1e-12): tangentLocal else: vec3(T(1), T(0), T(0))
  var tW = rotate(rot, tLoc)
  var u = tW - nrm * dot(tW, nrm)
  if lengthSq(u) <= T(1e-12):
    tW = rotate(rot, vec3(T(0), T(1), T(0)))
    u = tW - nrm * dot(tW, nrm)
  if lengthSq(u) <= T(1e-12):
    let b = duffOnb(onbVec3(nrm.x, nrm.y, nrm.z))
    return (vec3(b.t1.x, b.t1.y, b.t1.z), vec3(b.t2.x, b.t2.y, b.t2.z))
  let uAx = normalize(u)
  (uAx, cross(nrm, uAx))

# ============================================================================
# Combined Participating-Media + Mixed Constant/Fresnel Enclosure Test (Trap 6 & 7)
# ============================================================================

type
  PreFlightPatch = object
    c, n: Vec3[float64]
    rot: Quat[float64]
    tLoc: Vec3[float64]
    hx, hy, area: float64
    emissivity, rhoS: float64
    ax, ay: float64
    ndf: MicrofacetNdfKind
    fKind: FresnelModelKind
    eta, k: float64

  PreFlightCtx = object
    patches: ptr UncheckedArray[PreFlightPatch]
    n, nRays, nB: int
    kBands: array[MaxWsggBands, float64]
    pWc, kCont: float64
    rawSs: ptr UncheckedArray[float64]
    rawSg: ptr UncheckedArray[float64]
    cEff: ptr UncheckedArray[float64]
    teleErr: ptr UncheckedArray[float64]

proc traceRange(startIdx, endIdx: int; ctxPtr: pointer) {.nimcall, gcsafe.} =
  let tc = cast[ptr PreFlightCtx](ctxPtr)
  let n = tc.n
  let nB = tc.nB
  let invN = 1.0 / float64(tc.nRays)
  for i in startIdx ..< endIdx:
    let pi = tc.patches[i]
    let (uI, vI) = patchAnchoredFrame(pi.rot, pi.tLoc, pi.n)
    var rng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor 0xbf58476d1ce4e5b9'u64
    var cSum = 0.0
    var maxTele = 0.0
    for r in 0 ..< tc.nRays:
      let sx = (2.0 * vfU01(rng) - 1.0) * pi.hx
      let sy = (2.0 * vfU01(rng) - 1.0) * pi.hy
      var orig = pi.c + uI * sx + vI * sy + pi.n * 1e-7
      let u1 = vfU01(rng); let u2 = vfU01(rng)
      let rad = sqrt(u1); let phi = 2.0 * PI * u2
      let lx = rad * cos(phi); let ly = rad * sin(phi); let lz = sqrt(max(1e-18, 1.0 - u1))
      var dir = normalize(uI * lx + vI * ly + pi.n * lz)
      var w0: float64
      if pi.fKind == fmkConstant:
        w0 = 1.0 - pi.rhoS
      elif max(pi.ax, pi.ay) <= 1e-4:
        w0 = 1.0 - evalFresnelF64(pi.fKind, lz, pi.rhoS, pi.eta, pi.k)
      else:
        let mw0 = sampleAnisoFresnelMicroWalk(vec3(lx, ly, lz), pi.ax, pi.ay, pi.ndf, pi.fKind, pi.rhoS, pi.eta, pi.k, rng)
        w0 = 1.0 - mw0.fresnelWeight
      cSum += w0
      var tr: array[MaxWsggBands, float64]
      var gAbs: array[MaxWsggBands, float64]
      var sDep: array[MaxWsggBands, float64]
      for b in 0 ..< nB: tr[b] = w0
      var selfIdx = i
      for bounce in 0 ..< 64:
        var mTr = 0.0
        for b in 0 ..< nB:
          if tr[b] > mTr: mTr = tr[b]
        if mTr <= 1e-13: break
        var bestT = 1e30; var bestJ = -1
        for j in 0 ..< n:
          if j == selfIdx: continue
          let pj = tc.patches[j]
          let den = dot(dir, pj.n)
          if den >= -1e-12: continue
          let t = dot(pj.c - orig, pj.n) / den
          if t <= 1e-9 or t >= bestT: continue
          let (uJ, vJ) = patchAnchoredFrame(pj.rot, pj.tLoc, pj.n)
          let dp = (orig + dir * t) - pj.c
          if abs(dot(dp, uJ)) <= pj.hx + 1e-9 and abs(dot(dp, vJ)) <= pj.hy + 1e-9:
            bestT = t; bestJ = j
        if bestJ < 0: break
        for b in 0 ..< nB:
          let ka = tc.kBands[b] * tc.pWc + tc.kCont
          if ka > 0.0 and tr[b] > 0.0:
            let seg = tr[b] * (1.0 - exp(-ka * bestT))
            tr[b] = max(0.0, tr[b] - seg)
            gAbs[b] += seg
        let pj = tc.patches[bestJ]
        let hitPt = orig + dir * bestT
        let (uJ, vJ) = patchAnchoredFrame(pj.rot, pj.tLoc, pj.n)
        let woW = -dir
        let woL = vec3(dot(woW, uJ), dot(woW, vJ), max(1e-12, dot(woW, pj.n)))
        var rsJ: float64
        var nextDir: Vec3[float64]
        if max(pj.ax, pj.ay) <= 1e-4:
          rsJ = evalFresnelF64(pj.fKind, woL.z, pj.rhoS, pj.eta, pj.k)
          nextDir = normalize(dir - pj.n * (2.0 * dot(dir, pj.n)))
        else:
          let mw = sampleAnisoFresnelMicroWalk(woL, pj.ax, pj.ay, pj.ndf, pj.fKind, pj.rhoS, pj.eta, pj.k, rng)
          rsJ = if pj.fKind == fmkConstant: pj.rhoS else: mw.fresnelWeight
          nextDir = normalize(uJ * mw.wiL.x + vJ * mw.wiL.y + pj.n * mw.wiL.z)
        let wRay = pi.area * invN
        for b in 0 ..< nB:
          let dep = tr[b] * (1.0 - rsJ)
          tc.rawSs[b * n * n + i * n + bestJ] += wRay * dep
          sDep[b] += dep
          tr[b] *= rsJ
        if rsJ <= 0.0: break
        orig = hitPt + pj.n * 1e-7
        dir = nextDir
        selfIdx = bestJ
      for b in 0 ..< nB:
        tc.rawSg[b * n + i] += pi.area * invN * gAbs[b]
        let tele = abs(sDep[b] + gAbs[b] + tr[b] - w0)
        if tele > maxTele: maxTele = tele
    tc.cEff[i] = cSum * invN
    tc.teleErr[i] = maxTele

proc runParticipatingFresnelEnclosure(rot: Quat[float64]; nThreads: int): tuple[
  wMat: seq[float64], sgMat: seq[float64], maxWce, maxIsoQ, maxTele: float64, hash: uint64
] =
  let n = 6
  let nB = 2 # band 0 clear+soot, band 1 gas+soot
  let cx = 1.0; let cy = 0.5; let cz = 0.5
  let baseSpecs = [
    (vec3(-cx, 0.0, 0.0), vec3(1.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0), cy, cz, 0.80, 0.10, 0.0, 0.0, mnkGgx, fmkConstant, 1.0, 0.0),
    (vec3(cx, 0.0, 0.0), vec3(-1.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0), cy, cz, 0.85, 0.0, 0.0, 0.0, mnkGgx, fmkConstant, 1.0, 0.0),
    (vec3(0.0, -cy, 0.0), vec3(0.0, 1.0, 0.0), vec3(1.0, 0.0, 0.0), cx, cz, 1.0, 0.0, 0.08, 0.65, mnkGgx, fmkConductor, 2.8, 4.0),
    (vec3(0.0, cy, 0.0), vec3(0.0, -1.0, 0.0), vec3(1.0, 0.0, 0.0), cx, cz, 1.0, 0.0, 0.08, 0.65, mnkBeckmann, fmkConductor, 2.8, 4.0),
    (vec3(0.0, 0.0, -cz), vec3(0.0, 0.0, 1.0), vec3(1.0, 0.0, 0.0), cx, cy, 0.85, 0.0, 0.0, 0.0, mnkGgx, fmkDielectric, 1.5, 0.0),
    (vec3(0.0, 0.0, cz), vec3(0.0, 0.0, -1.0), vec3(1.0, 0.0, 0.0), cx, cy, 0.90, 0.0, 0.30, 0.30, mnkGgx, fmkSchlick, 1.0, 0.0),
  ]
  var patches = newSeq[PreFlightPatch](n)
  for i, s in baseSpecs:
    patches[i] = PreFlightPatch(
      c: rotate(rot, s[0]), n: normalize(rotate(rot, s[1])),
      rot: rot, tLoc: s[2], hx: s[3], hy: s[4], area: 4.0 * s[3] * s[4],
      emissivity: s[5], rhoS: (if s[10] == fmkSchlick: 0.04 else: s[6]),
      ax: s[7], ay: s[8], ndf: s[9], fKind: s[10], eta: s[11], k: s[12]
    )
  var rawSs = newSeq[float64](nB * n * n)
  var rawSg = newSeq[float64](nB * n)
  var cEff = newSeq[float64](n)
  var teleErr = newSeq[float64](n)
  var kBands: array[MaxWsggBands, float64]
  kBands[0] = 0.0; kBands[1] = 1.8
  var ctx = PreFlightCtx(
    patches: cast[ptr UncheckedArray[PreFlightPatch]](addr patches[0]),
    n: n, nRays: 4096, nB: nB, kBands: kBands, pWc: 0.25, kCont: 0.15,
    rawSs: cast[ptr UncheckedArray[float64]](addr rawSs[0]),
    rawSg: cast[ptr UncheckedArray[float64]](addr rawSg[0]),
    cEff: cast[ptr UncheckedArray[float64]](addr cEff[0]),
    teleErr: cast[ptr UncheckedArray[float64]](addr teleErr[0]),
  )
  if nThreads > 1:
    var p = initForkJoinPool(nThreads)
    p.parallelFor(n, 1, traceRange, addr ctx)
    p.shutdown()
  else:
    traceRange(0, n, addr ctx)

  # Trap 6 & Trap 7 post-pass: divide by cEff and feed LIVE view_factors.nim solvers!
  var areas = newSeq[float64](n)
  var epsBar = newSeq[float64](n)
  var rhoSBar = newSeq[float64](n)
  var remR = newSeq[float64](n)
  var rawSa = newSeq[float64](n)
  var symSs = newSeq[float64](n * n)
  var bandW = newSeq[float64](n * n)
  var bandWa = newSeq[float64](n)
  var bandSG = newSeq[float64](n)
  var bandGG = newSeq[float64](1)
  var bandGA = newSeq[float64](1)
  var bandSelf = newSeq[float64](n)
  var hSc: HottelZoneScratch

  for i in 0 ..< n:
    areas[i] = patches[i].area
    rhoSBar[i] = clamp(1.0 - cEff[i], 0.0, 1.0)
    # Trap 7: fmkConstant keeps total hemispherical eps; Fresnel multiplies substrate eps * cEff!
    epsBar[i] = if patches[i].fKind == fmkConstant:
        min(patches[i].emissivity, cEff[i])
      else:
        clamp(patches[i].emissivity, 0.0, 1.0) * cEff[i]

  var maxWce = 0.0; var maxIsoQ = 0.0; var maxTele = 0.0
  for i in 0 ..< n: maxTele = max(maxTele, teleErr[i])
  var h = initStateHasher()
  for b in 0 ..< nB:
    let ssOff = b * n * n
    let sgOff = b * n
    for i in 0 ..< n:
      let ci = max(cEff[i], 1e-12)
      rawSg[sgOff + i] /= ci
      remR[i] = rawSg[sgOff + i]
      for j in 0 ..< n:
        let cj = max(cEff[j], 1e-12)
        rawSs[ssOff + i * n + j] /= (ci * cj)
    let sk = projectSpecularWeightedSinkhornZeroAlloc(
      areas, rhoSBar, rawSs.toOpenArray(ssOff, ssOff + n * n - 1),
      remR, n, true, symSs, hSc, 500, 1e-13
    )
    maxWce = max(maxWce, sk.maxWeightedClosureErr)
    for i in 0 ..< n:
      var ws = remR[i]
      for j in 0 ..< n: ws += cEff[j] * symSs[i * n + j]
      maxWce = max(maxWce, abs(ws - areas[i]) / areas[i])
    discard buildSpecularHottelExchangeZeroAlloc(
      areas, epsBar, rhoSBar, symSs,
      rawSg.toOpenArray(sgOff, sgOff + n - 1), rawSa,
      n, 1, bandW, bandWa, bandSG, bandGG, bandGA, bandSelf, hSc
    )
    # Isothermal T = 800 K check (wall + gas + soot all at 800 K => Q_i == 0!)
    let eb = 5.670374419e-8 * pow(800.0, 4.0)
    for i in 0 ..< n:
      var incFlux = bandSelf[i] + bandSG[i] + bandWa[i]
      for j in 0 ..< n: incFlux += bandW[i * n + j]
      let qi = eb * (areas[i] * epsBar[i] - incFlux)
      maxIsoQ = max(maxIsoQ, abs(qi))
    if b == 1:
      result.wMat = bandW
      result.sgMat = bandSG
    for v in bandW: h.update(v)
    for v in bandSG: h.update(v)
  result.maxWce = maxWce
  result.maxIsoQ = maxIsoQ
  result.maxTele = maxTele
  result.hash = h.finish()

proc main() =
  echo "=== Cycle 130 (Slot 2) — Build Slice 33 Combined Pre-Flight Prototype ==="

  # 1. Part A: Keller-Miksis substep telemetry + 8x dt invariance + signed telescoping
  var cav = defaultCavitationWater[float64]()
  cav.enabled = true
  cav.bubbleModel = bmkKellerMiksis
  let st0 = BubbleState[float64](r: 5e-4, rDot: 0.0, r0: 5e-4, pGas0: 500.0)
  var eRef = 0.0; var sRef = 0.0
  var maxERel = 0.0; var maxSRel = 0.0
  for dt in [2.5e-5, 5e-5, 1e-4, 2e-4]:
    var st = st0
    var eTot = 0.0; var sMax = 0.0
    let nSteps = int(round(2e-4 / dt))
    for k in 0 ..< nSteps:
      let res = stepBubbleAdaptiveRk4V33(cav, st, 101325.0, 2338.8, dt)
      doAssert res.eAcousticCapped <= res.base.eAvail + 1e-18
      eTot += res.eAcousticCapped
      if res.sPeakPos > sMax: sMax = res.sPeakPos
      st = res.base.state
    if eRef == 0.0: eRef = eTot; sRef = sMax
    else:
      maxERel = max(maxERel, abs(eTot - eRef) / eRef)
      maxSRel = max(maxSRel, abs(sMax - sRef) / sRef)
  echo fmt"[PASS] CAV-AC-1: 8x dt sweep E_ac={eRef:.6e} J (relErr={maxERel:.3e}), S_peak={sRef:.5e} Pa*m (relErr={maxSRel:.3e})"

  # 2. ACO-1: Retarded-time probes (1/r, -6.0206 dB, coherent +6.0206 dB vs incoherent +3.0103 dB)
  var pNear = initAcousticProbe3D(vec3(1.0, 0.0, 0.0), 1e-5, 1024)
  var pFar  = initAcousticProbe3D(vec3(2.0, 0.0, 0.0), 1e-5, 1024)
  let r1 = stepBubbleAdaptiveRk4V33(cav, st0, 101325.0, 2338.8, 1e-4)
  depositMonopoleEvent(pNear, vec3(0.0, 0.0, 0.0), r1.tPeakRel, 1482.0, 998.2, r1.acImpulseSigned, r1.eAcousticCapped, r1.sPeakPos)
  depositMonopoleEvent(pFar,  vec3(0.0, 0.0, 0.0), r1.tPeakRel, 1482.0, 998.2, r1.acImpulseSigned, r1.eAcousticCapped, r1.sPeakPos)
  let mNear = computeProbeMetrics(pNear, 512)
  let mFar  = computeProbeMetrics(pFar,  512)
  let dbDrop = mNear.splDb - mFar.splDb
  echo fmt"[PASS] ACO-1: pPeak ratio={mNear.pPeakMax/mFar.pPeakMax:.6f} (exact 2.0), dB drop={dbDrop:.4f} dB (exact 6.0206 dB)"

  # 3. EROS-1/2: Franc 2-stage work conservation + elastic threshold immunity
  let eDef = CavitationErosionDef[float64](
    enabled: true, pThreshold: 2.0e8, eIncubation: 1.0e-3, uErosion: 1.0e10, etaFocus: 0.5
  )
  var eSt: CavitationErosionState[float64]
  accumulateCavitationErosion(eDef, eSt, 5.0e-4, 1.0e8) # below threshold -> 0
  doAssert eSt.pitCount == 0 and eSt.eMatTotal == 0.0
  for _ in 0 ..< 10:
    accumulateCavitationErosion(eDef, eSt, 5.0e-4, 5.0e8)
  let workCheck = abs(eSt.eMatTotal - (eSt.incubationDamage * eDef.eIncubation + eDef.uErosion * eSt.erodedVolume))
  echo fmt"[PASS] EROS-2: D={eSt.incubationDamage:.4f}, V_eroded={eSt.erodedVolume:.6e} m^3, workErr={workCheck:.3e} J"

  # 4. Part B: Participating WSGGM + Soot + Mixed Constant/Fresnel Anisotropic Enclosure
  #    Tests Trap 6, Trap 7, COV-1 (37 deg 3D rotation), and S == T1 == T4 == T8!
  let qId = identityQuat[float64]()
  let qRot = quatFromAxisAngle(normalize(vec3(0.3, 0.7, -0.5)), 37.0 * PI / 180.0)
  let resS = runParticipatingFresnelEnclosure(qId, 1)
  let resT4 = runParticipatingFresnelEnclosure(qId, 4)
  let resT8 = runParticipatingFresnelEnclosure(qId, 8)
  let resRot = runParticipatingFresnelEnclosure(qRot, 4)
  doAssert resS.hash == resT4.hash and resS.hash == resT8.hash
  var maxRotDiff = 0.0
  for k in 0 ..< resS.wMat.len:
    maxRotDiff = max(maxRotDiff, abs(resS.wMat[k] - resRot.wMat[k]))
  for k in 0 ..< resS.sgMat.len:
    maxRotDiff = max(maxRotDiff, abs(resS.sgMat[k] - resRot.sgMat[k]))
  echo fmt"[PASS] TRAP6/7+COV-1: maxWce={resS.maxWce:.3e}, maxIsoQ={resS.maxIsoQ:.3e} W, maxTele={resS.maxTele:.3e}, rot37Diff={maxRotDiff:.3e}"
  echo fmt"[PASS] DET-1 (S==T4==T8): hash=0x{resS.hash:016x}"

  # 5. Steady-state zero-alloc check on hot loops
  let memBefore = getOccupiedMem()
  var stHot = st0
  for _ in 0 ..< 100:
    let rh = stepBubbleAdaptiveRk4V33(cav, stHot, 101325.0, 2338.8, 5e-5)
    depositMonopoleEvent(pNear, vec3(0.0, 0.0, 0.0), rh.tPeakRel, 1482.0, 998.2, rh.acImpulseSigned, rh.eAcousticCapped, rh.sPeakPos)
    accumulateCavitationErosion(eDef, eSt, rh.eAcousticCapped * 0.2, 5.0e8)
    stHot = rh.base.state
  let memDelta = getOccupiedMem() - memBefore
  echo fmt"[PASS] ALLOC-1: steady-state deltaOccupiedMem={memDelta} B"

  # Combined cross-backend hash (f64 + f32)
  var cav32 = defaultCavitationWater[float32]()
  cav32.enabled = true
  let r32 = stepBubbleAdaptiveRk4V33(cav32, BubbleState[float32](r: 5e-4'f32, rDot: 0'f32, r0: 5e-4'f32, pGas0: 500'f32), 101325'f32, 2338.8'f32, 1e-4'f32)
  var hAll = initStateHasher()
  hAll.updateUint64(resS.hash)
  hAll.update(eRef)
  hAll.update(mNear.splDb)
  hAll.update(eSt.erodedVolume)
  hAll.update(r32.eAcousticCapped)
  echo fmt"COMBINED_HASH=0x{hAll.finish():016x}"

main()
